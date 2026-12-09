# SPDX-License-Identifier: GPL-3.0-or-later
"""The population test (set): the population test of sets of spectra (docs/ANALYSIS.md "The
population test").

A set is a species at one time point or control (run, sample, peptide, modification, residues,
point): its replicates and charge states, the spectra of the molecules at that point. The run
tested every spectrum (:mod:`hxex.population_test`); a set adds up its spectra's statistics and
the moments of their nulls, step by step (plus the covariance of the stored null draws of the
replicates of one ion, which share the run's misfit draw: :func:`_ion_covariance`, HISTORY
461), and has K + 1 populations when the step's p-value is
below ``significance`` and the added population's mean share is at least ``min_population``,
or at least the fit's own minimum with the median of its spectra's own peaks over the noise at
least ``min_peak_sd`` (the run's settings; :func:`hxex.population_test.large_enough`), up to the
first step that does not reject. A spectrum's added population counts in that mean (and its
peak in that median) only when it sits at least :data:`MIN_SEPARATION` (0.5 D) from the nearest
other population of its K + 1 fit (else both count as 0): one replicate splitting one envelope
in two close halves would otherwise carry the mean of a set past the limit on its own (HISTORY
457: control sets at two 5-7 % -> about 1 %, nothing lost on known truth).

Which spectra count: the ones the analysis keeps (not rejected, not left out by
``[analysis.filters]``, :func:`hxex.analysis.left_out_spectra`). Spectra kept at one
population leave the test (they neither add nor take away evidence): those the spectrum quality
screens keep at one population, those the review set to ``review_K = 1``, and, from the step
whose K + 1 fit it is, a spectrum with a population above full deuteration (corrected fD above
``[analysis.filters] max_fD``, 1.1: about the 99th to 99.5th percentile of genuine fully
deuterated single populations; such a population cannot be a deuterated form of the peptide,
HISTORY 178-179), the review's accepted spectra excepted. A set whose spectra were all kept at
one population has one; a set left with no spectrum to test for any other reason (every
spectrum not tested by the run's test, or with a population above ``max_fD``) is not tested:
its number of populations is not known (``K`` 0, :data:`NOT_TESTED_K`), and its values come
from the K = 1 fits.

A flag by default (owner, 2026-10-26, HISTORY 175): ``undeuterated_two``, every set of a peptide
(in every sample of the run) whose undeuterated set has two populations or more. An
undeuterated sample has one, so the extra one is another species; whether the labelled spectra
share it is not known (it can move out of the bins as they take up deuterium), so their tests
are not changed. With ``undeuterated_cap`` (off by default) the labelled and fully deuterated
spectra of such a peptide leave the test as well (kept at one population), except those the
review accepted.
"""
# evidence: docs/HISTORY.md items 139, 161-162, 168-175

from __future__ import annotations

import dataclasses
import logging
import math
import weakref
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from ..population_test import (
    NOT_TESTED,
    PopulationTestConfig,
    decided_and_flag,
    decided_steps,
    gamma_tail,
)
from ..spectra import UNDEUT
from .screening import Screening, screening

log = logging.getLogger(__name__)

# the number of populations of a set whose spectra the test held out, every one: not known
# (``set_test_K`` 0 in species_uptake.csv, ``set_K`` 0 in spectra.csv, "not tested")
NOT_TESTED_K = 0

# a spectrum's added population counts in the set's mean share only this far (D, uncorrected) from
# the nearest other population of its K + 1 fit (owner, 2026-12-03: fixed, sets only)
MIN_SEPARATION = 0.5


@dataclass(frozen=True)
class SetTest:
    """The test of one set: ``K`` (:data:`NOT_TESTED_K`, 0, when the test held out every
    spectrum of the set), the p-value, the mean added population and the median of its
    spectra's own peaks over the noise (noise sd) of each step (``p``, ``added``, ``peak``; NaN
    where the step was not tested or the peaks not measured), ``n_spectra`` (the set's spectra),
    ``n_tested`` (those tested at the first step), ``undeuterated_two`` (a flag: the peptide's
    undeuterated set, in some sample of the run, has two populations or more), ``reason``
    (for people), ``n_decided`` (the steps that decide K: those up to ``decide_up_to``; the
    p-values of the others come from the chi-square null) and ``more_populations_possible``
    (a flag: the steps above them would add a population)."""

    K: int
    p: tuple[float, ...]
    added: tuple[float, ...]
    n_spectra: int
    n_tested: int
    undeuterated_two: bool
    reason: str
    n_decided: int | None = None  # None: every step
    more_populations_possible: bool = False
    peak: tuple[float, ...] = ()


def run_tests(results) -> list:
    """The population tests of ``results`` (one run, or a :class:`hxex.analysis.RunSet`), None
    for a run without one."""
    from .runs import RunSet

    runs = results.runs.values() if isinstance(results, RunSet) else [results]
    return [getattr(r, "population_test", None) for r in runs]


def has_test(results) -> bool:
    """Whether every run of ``results`` has the population test."""
    tests = run_tests(results)
    return bool(tests) and all(t is not None for t in tests)


@dataclass
class _Run:
    """One run's spectra for the sets: the test, the rows used, the rows kept at one
    population (all steps), and each row's set key and peptide."""

    name: str
    test: Any
    use: np.ndarray
    one: np.ndarray
    accepted: np.ndarray
    unphysical: np.ndarray
    keys: list
    peptide: list
    undeut: np.ndarray
    separation: np.ndarray  # (M, S): the added population's distance (D) from the nearest other
    # each row's ion (its set key with the charge state): the replicates of one ion share the
    # misfit's draw in the run's null, so their stored draws are correlated (hxex.misfit)
    ion: list = None


def _separation(fit, steps) -> np.ndarray:
    """``(M, S)``: for each step's K + 1 fit, the distance (deuterons, uncorrected) of its smallest
    population from the nearest other; NaN where there is no K + 1 fit."""
    M = len(fit)
    out = np.full((M, len(steps)), np.nan)
    rows = np.arange(M)
    for s, k in enumerate(steps):
        f = fit.fits.get(k + 1)
        if f is None:
            continue
        pos = np.asarray(f.n, float) * np.asarray(f.p, float)
        A = np.nan_to_num(np.asarray(f.A, float), nan=np.inf)
        j = np.argmin(A, axis=1)
        d = np.abs(pos - pos[rows, j][:, None])
        d[rows, j] = np.inf
        out[:, s] = np.where(np.isfinite(A[rows, j]), d.min(axis=1), np.nan)
    return out


def _run_rows(name: str, r, state, filters, exclude_flagged: bool, controls) -> _Run:
    from .species import (
        _analysis_roles,
        _kept,
        _points,
        _screened_controls,
        left_out_spectra,
        review_one,
    )

    fit, b = r.fit, r.binned
    if b is None:
        raise ValueError("the population test (set) needs the picked table (results.binned)")
    test = r.population_test
    if test is None:
        raise ValueError(f"run {name or '(the run)'} has no population test: add "
                         "[run.population_test] and run again, or set [analysis] populations "
                         "= \"best_set\"")
    use = _kept(r, exclude_flagged)
    if filters is not None:
        gone = set(map(str, left_out_spectra(r, filters, exclude_flagged=exclude_flagged,
                                             controls=controls)["spectrum_id"]))
        use &= np.array([str(s) not in gone for s in fit.spectrum_id], dtype=bool)
    screen = (screening(r, filters.spectrum_quality_filtering, filters.off_mz,
                             filters.other_ion)
              if filters is not None else Screening.nothing(len(fit)))
    one = screen.one_population | review_one(r)
    index = {str(s): j for j, s in enumerate(b.spectrum_id)}
    rows = [index[str(s)] for s in fit.spectrum_id]
    # the roles the tables use: time points [analysis.controls] promotes are controls here too
    ctl, _ = _screened_controls(r, controls, screen, _kept(r, exclude_flagged), quiet=True)
    role = _analysis_roles(fit, ctl)
    points = _points(fit, role)
    keys, peptide, ion = [], [], []
    for i, j in enumerate(rows):
        run, sample = state(name, str(b.sample[j]))
        keys.append((run, sample, str(b.peptide[j]), str(b.modification[j]),
                     int(b.start_seq[j]), int(b.end_seq[j]), points[i]))
        peptide.append((name, str(b.peptide[j]), str(b.modification[j]), int(b.start_seq[j]),
                        int(b.end_seq[j])))
        ion.append((*keys[-1], int(b.charge[j])))
    unphysical = (above_max_fd(r, filters, controls, screen, _kept(r, exclude_flagged))
                  if filters is not None
                  else np.zeros(test.statistic.shape, dtype=bool))
    return _Run(name, test, use, one, np.asarray(r.review_status) == "accepted", unphysical,
                keys, peptide, role == UNDEUT, _separation(fit, test.steps), ion)


def above_max_fd(r, filters, controls=None, screen=None, use=None) -> np.ndarray:
    """``(M, S)``: whether the K + 1 fit of each step has a population above ``filters.max_fD``
    (fD corrected for back-exchange as the tables correct it, measured deuterons over amides
    for an uncorrected series), carried to the later steps."""
    from ..controls import correct_means
    from .species import _kept, _screened_controls, _site_counts

    fit, test = r.fit, r.population_test
    if screen is None:
        screen = screening(r, filters.spectrum_quality_filtering, filters.off_mz,
                             filters.other_ion)
    if use is None:
        use = _kept(r, False)
    ctl, _ = _screened_controls(r, controls, screen, use, quiet=True)
    out = np.zeros(test.statistic.shape, dtype=bool)
    for s, k in enumerate(test.steps):
        means = np.asarray(fit.fits[k + 1].means, dtype=float)
        if ctl is not None:
            means = correct_means(ctl, fit.data_id, means).mean
            amides = np.asarray(ctl.n_amides, dtype=float)[ctl.rows(fit.data_id)]
        else:
            amides = _site_counts(r)
        with np.errstate(invalid="ignore", divide="ignore"):
            fd = np.where(amides[:, None] > 0, means / amides[:, None], np.nan)
            out[:, s] = np.nan_to_num(fd, nan=-np.inf).max(axis=1) > filters.max_fD
    return np.logical_or.accumulate(out, axis=1)


def set_k_spectra(results, *, filters=None, exclude_flagged: bool = False,
                  averages: Mapping[tuple, int] | None = None,
                  fragment_flags: Sequence[str] | None = None
                  ) -> tuple[dict[str, tuple[int, ...]], int]:
    """The bootstraps ``[run.bootstrap] set_k`` wants for the labelled sets of one run's
    ``results`` (spectrum id -> K values), with the number of such sets: every spectrum of a
    set at the K its values come from. That is the number of populations the population test
    gives the set (its description, and from three its average,
    :func:`hxex.analysis.species.set_average_ks`), and K = 1 for a set at one. A set at two
    averages its K = 1 means unless its two positions lie far apart, a choice the errors at
    K = 2 can change, so it is decided in a second pass: with ``averages`` (the sets whose
    average is not the K = 1 mean, ``set_average_ks`` of a species table made with the first
    pass's bootstraps), a set at two not among them wants K = 1 as well. A spectrum the review
    or the screens keep at one population gives its K = 1 mean: K = 1 only. Not the spectra the
    review rejected or the filters leave out, nor the controls. ``filters`` and
    ``exclude_flagged`` as in :func:`set_tests`. With ``averages``, the fragment and precursor
    ions under a parent whose average comes from K = 2 want K = 2 too: their means are their
    own K = 2 population-weighted means (:func:`hxex.analysis.fragment_k2_spectra`, those the
    fragment analysis keeps with ``fragment_flags``; None: its default flags)."""
    tests = set_tests(results, filters=filters, exclude_flagged=exclude_flagged, quiet=True)
    run = _run_rows("", results, lambda _r, s: ("", s), filters, exclude_flagged, None)
    out: dict[str, tuple[int, ...]] = {}
    sets = set()
    for i, key in enumerate(run.keys):
        t = tests.get(key)
        if t is None or key[6].role or not run.use[i]:
            continue
        sets.add(key)
        k = int(t.K)
        if run.one[i] or k <= 1:
            ks: tuple[int, ...] = (1,)
        elif k == 2 and averages is not None and (
                averages.get(key[:6] + (float(key[6].time),)) != 2):
            ks = (1, 2)
        else:
            ks = (k,)
        out[str(results.fit.spectrum_id[i])] = ks
    if averages:
        from .fragments import FRAGMENT_LEAVE_OUT_FLAGS, fragment_k2_spectra

        flags = FRAGMENT_LEAVE_OUT_FLAGS if fragment_flags is None else tuple(fragment_flags)
        for sid in fragment_k2_spectra(results, averages, flags):
            out[sid] = tuple(sorted({*out.get(sid, ()), 2}))
    return out, len(sets)


def set_tests(results, *, filters=None, exclude_flagged: bool = False,
              controls: Mapping[str, Any] | None = None, undeuterated_cap: bool = False,
              quiet: bool = False) -> dict[tuple, SetTest]:
    """The test of every set of ``results`` (one run, or a :class:`hxex.analysis.RunSet`;
    merged samples pool their runs' spectra), by ``(run, sample, peptide, modification, start,
    end, point)`` as the species table's sets (:func:`hxex.analysis.species.best_set`).
    ``filters`` (:class:`hxex.analysis.SpeciesFilters`) and ``controls`` decide the spectra
    kept, as in the tables; ``undeuterated_cap`` as in the module docstring. Every run must have
    the population test, made with the same settings."""
    return _tests_and_runs(results, filters=filters, exclude_flagged=exclude_flagged,
                           controls=controls, undeuterated_cap=undeuterated_cap,
                           quiet=quiet)[0]


def _tests_and_runs(results, *, filters=None, exclude_flagged: bool = False,
                    controls: Mapping[str, Any] | None = None, undeuterated_cap: bool = False,
                    quiet: bool = False) -> tuple[dict[tuple, SetTest], list[_Run]]:
    """:func:`set_tests`, with each run's spectra (:class:`_Run`: their set keys and which
    of them the sets use)."""
    from .runs import RunSet

    if isinstance(results, RunSet):
        named = list(results.runs.items())
        state = results.state
    else:
        named = [("", results)]

        def state(_run, sample):
            return ("", sample)

    runs = [_run_rows(name, r, state, filters, exclude_flagged, controls) for name, r in named]
    first = runs[0].test
    for run in runs[1:]:
        if run.test.config != first.config or run.test.steps != first.steps:
            raise ValueError("the runs' population tests were made with different settings "
                             "([run.population_test], [run.fit] k_max): their sets cannot be "
                             "pooled")
    config, steps = first.config, first.steps

    members: dict[tuple, list[tuple[int, int]]] = {}
    for g, run in enumerate(runs):
        for i in np.flatnonzero(run.use):
            members.setdefault(run.keys[i], []).append((g, int(i)))
    result = {key: _one_set(rows, runs, config, steps) for key, rows in members.items()}
    # the flag: peptides whose undeuterated set, in some sample, has two populations or more
    flagged = {runs[g].peptide[i] for key, rows in members.items() if result[key].K >= 2
               for g, i in rows if runs[g].undeut[i]}
    if flagged and undeuterated_cap:
        result = {key: _one_set(rows, runs, config, steps, capped=flagged)
                  for key, rows in members.items()}
    if flagged:
        for key, rows in members.items():
            if any(runs[g].peptide[i] in flagged for g, i in rows):
                result[key] = dataclasses.replace(result[key], undeuterated_two=True)
    if not quiet:
        n_two = sum(t.K >= 2 for t in result.values())
        n_not = sum(t.K == NOT_TESTED_K for t in result.values())
        log.info("population test (set): %d of %d sets have two populations or more%s", n_two,
                 len(result), f"; {n_not} not tested (every spectrum held out of the test: "
                 "set_test_K 0 in species_uptake.csv)" if n_not else "")
        n_more = sum(t.more_populations_possible for t in result.values())
        if n_more:
            log.info("population test (set): %d sets may hold more populations than the %d the "
                     "test decides (more_populations_possible in species_uptake.csv; a flag only: "
                     "a run with a larger decide_up_to decides)", n_more, config.decide_up_to)
        if flagged:
            log.warning("population test (set): %d peptides have two populations or more in an "
                        "undeuterated set (another species: undeuterated_two in "
                        "species_uptake.csv); %s", len(flagged),
                        "their labelled and fully deuterated spectra are kept at one "
                        "population ([analysis.filters] undeuterated_cap)" if undeuterated_cap
                        else "their other sets are tested as they are")
    return result, runs


# the sets of each spectrum, by results (weakly held) and the analysis settings that decide
# them: the window asks for them at every selection
_SPECTRUM_SETS: dict[tuple, tuple[weakref.ref, list | None]] = {}


def spectrum_sets(results, config=None) -> list[SetTest | None] | None:
    """The test of the set each spectrum of ``results`` (one run) belongs to (:class:`SetTest`,
    :func:`set_tests`), one entry per row of the fit, as ``hxex analyse`` decides the sets with
    the analysis settings ``config`` (:class:`hxex.analysis.AnalysisConfig`; its defaults when
    None): ``filters``, ``exclude_flagged``, ``controls`` and ``exclude_times``. None for a
    spectrum in no set (rejected by the review, left out by the filters, at a time left out);
    None for the whole run when its analysis does not decide the sets by the population test
    (the run has no test, ``populations`` names another rule, or there is no picked table).
    Information only (owner, 2026-11-17): a spectrum's own K never changes with its set's.
    Worked out once per results and settings."""
    from . import AnalysisConfig
    from .runs import RunSet
    from .settings import population_rule

    if isinstance(results, RunSet) or getattr(results, "binned", None) is None:
        return None
    config = config if config is not None else AnalysisConfig()
    try:
        if population_rule(config.populations, results) != "population_test":
            return None
    except ValueError:
        return None
    filters = config.filters
    key = (id(results), repr(filters), bool(config.exclude_flagged),
           repr(sorted((str(k), repr(v)) for k, v in (config.controls or {}).items())),
           tuple(config.exclude_times))
    held = _SPECTRUM_SETS.get(key)
    if held is not None and held[0]() is results:
        return held[1]
    tests, runs = _tests_and_runs(
        results, filters=filters, exclude_flagged=config.exclude_flagged,
        controls=config.controls,
        undeuterated_cap=filters is not None and filters.undeuterated_cap, quiet=True)
    run = runs[0]
    out: list[SetTest | None] = [tests.get(k) if used else None
                                 for k, used in zip(run.keys, run.use, strict=True)]
    time = np.asarray(results.fit.time, dtype=float)
    for t in config.exclude_times:  # a time the analysis leaves out has no sets
        for i in np.flatnonzero(np.isclose(time, t, rtol=1e-9, atol=1e-6)):
            out[i] = None
    for k, (ref, _) in list(_SPECTRUM_SETS.items()):  # a copy: other threads may add
        if ref() is None:
            _SPECTRUM_SETS.pop(k, None)
    _SPECTRUM_SETS[key] = (weakref.ref(results), out)
    return out


def set_ks(sets: list[SetTest | None] | None, n: int) -> np.ndarray:
    """The number of populations of each spectrum's set (:func:`spectrum_sets`), 0 where it
    is in none (or ``sets`` is None); ``n``: the number of spectra."""
    if sets is None:
        return np.zeros(n, dtype=np.int64)
    return np.array([t.K if t is not None else 0 for t in sets], dtype=np.int64)


def set_step(t: SetTest) -> tuple[float, float]:
    """The p-value and mean added population of the step that decided ``t``: the step that
    added its last population, else the first (NaN where untested)."""
    at = max(t.K - 2, 0)
    if at >= len(t.p):
        return math.nan, math.nan
    return float(t.p[at]), float(t.added[at])


def set_peak(t: SetTest) -> float:
    """The median own peak over the noise (noise sd) of the added population at the step that
    decided ``t`` (:func:`set_step`; NaN where not measured)."""
    at = max(t.K - 2, 0)
    return float(t.peak[at]) if at < len(t.peak) else math.nan


def set_words(t: SetTest, significance: float | None = None) -> str:
    """``2 populations (p 1.0e-85)``: a set's number of populations and the p-value of the
    step that decided it (:func:`set_step`); a set at one whose first step passed the
    significance (``significance``) names the share that was too small; ``(not tested)``
    when nothing was tested."""
    if t.K == NOT_TESTED_K:
        return "not tested"
    p, added = set_step(t)
    head = f"{t.K} population{'s' if t.K != 1 else ''}"
    if not np.isfinite(p):
        return f"{head} (not tested)"
    text = (f"p {p:.2g}" if p >= 1e-3 else f"p {p:.1e}" if p > 0
            else "p < 1e-300")  # below the smallest number a float holds
    if t.K == 1 and significance is not None and p < significance and np.isfinite(added):
        text += f", population {100 * added:.0f} %"
        peak = set_peak(t)
        if np.isfinite(peak):
            text += f", peak {peak:.0f} sd"
    return f"{head} ({text})"


def _held_words(held: Mapping[str, int]) -> str:
    """Why the spectra of a set were held out of its test, in words (:func:`_one_set`)."""
    parts = []
    if held["above"]:
        n = held["above"]
        parts.append(f"{n} spectr{'um' if n == 1 else 'a'} with a population above full "
                     "deuteration ([analysis.filters] max_fD) in the two-population fit")
    if held["untested"]:
        n = held["untested"]
        parts.append(f"{n} spectr{'um' if n == 1 else 'a'} the run's population test did not "
                     "test")
    return "no spectrum to test (" + "; ".join(parts) + ")"


def _ion_covariance(draws: Mapping[Any, list]) -> float:
    """The sum over the pairs of spectra of one ion of the covariance of their stored null
    draws (draw by draw, clipped at 0 as the moments are, over the draws finite in both; at
    least 3): what the set's null variance gains over the independent sum because the
    replicates of one ion share the misfit's draw. Spectra of different ions are
    independent, so their pairs add nothing."""
    total = 0.0
    for members in draws.values():
        for a in range(len(members)):
            for b in range(a + 1, len(members)):
                x, y = members[a], members[b]
                n = min(len(x), len(y))
                x, y = np.clip(x[:n], 0.0, None), np.clip(y[:n], 0.0, None)
                both = np.isfinite(x) & np.isfinite(y)
                if int(both.sum()) >= 3:
                    total += float(np.cov(x[both], y[both], ddof=1)[0, 1])
    return total


def _one_set(rows, runs, config: PopulationTestConfig, steps, capped=frozenset()) -> SetTest:
    n_steps = len(steps)
    t_sum, m_sum, v_sum = np.zeros(n_steps), np.zeros(n_steps), np.zeros(n_steps)
    added: list[list[float]] = [[] for _ in range(n_steps)]
    peaks: list[list[float]] = [[] for _ in range(n_steps)]
    floor = 0.0  # the fit's own minimum population (the largest of the set's runs)
    n_live = np.zeros(n_steps, dtype=np.int64)
    n_close = np.zeros(n_steps, dtype=np.int64)  # added populations not counted: too close
    is_capped = False
    held = {"above": 0, "untested": 0}  # the spectra held out of the first step, by cause
    # the stored null draws of the spectra that entered each step, by ion: the replicates of
    # one ion share the misfit's draw (hxex.misfit), so their draws covary
    draws: list[dict] = [{} for _ in range(n_steps)]
    for g, i in rows:
        run = runs[g]
        test = run.test
        floor = max(floor, float(getattr(test, "floor", 0.05)))
        if run.one[i]:
            continue
        if run.peptide[i] in capped and not run.undeut[i] and not run.accepted[i]:
            is_capped = True
            continue
        for s in range(n_steps):
            above = bool(run.unphysical[i, s]) and not run.accepted[i]
            if test.null_kind[i, s] in NOT_TESTED or above:
                if s == 0:
                    held["above" if above else "untested"] += 1
                break  # not tested at this step (or a population above max_fD): nor after
            t_sum[s] += test.statistic[i, s]
            m_sum[s] += test.null_mean[i, s]
            v_sum[s] += test.null_var[i, s]
            if run.ion is not None and getattr(test, "null_draws", None) is not None:
                d = np.asarray(test.null_draws[i, s], dtype=np.float64)
                if d.ndim == 1 and np.isfinite(d).sum() >= 3:
                    draws[s].setdefault(run.ion[i], []).append(d)
            if np.isfinite(test.added_population[i, s]):
                a = float(test.added_population[i, s])
                own = getattr(test, "added_peak", None)  # None: a test made before the peaks
                pk = math.nan if own is None else float(own[i, s])
                if run.separation[i, s] < MIN_SEPARATION:  # one envelope split in two: not counted
                    a, pk, n_close[s] = 0.0, 0.0, n_close[s] + 1
                added[s].append(a)
                if np.isfinite(pk):
                    peaks[s].append(pk)
            n_live[s] += 1
    for s in range(n_steps):
        v_sum[s] = max(v_sum[s] + 2.0 * _ion_covariance(draws[s]), 0.0)
    tested = n_live > 0
    p = np.where(tested, gamma_tail(t_sum, m_sum, v_sum), np.nan)
    mean_added = np.array([np.mean(a) if a else np.nan for a in added])
    # the peaks only where every counted spectrum has one (tests made before them have none)
    median_peak = np.array([np.median(pk) if pk and len(pk) == len(a) else np.nan
                            for pk, a in zip(peaks, added, strict=True)])
    n_decided = decided_steps(config, steps)
    k, more = decided_and_flag(p[None, :], mean_added[None, :], tested[None, :], config,
                               n_decided, peak=median_peak[None, :], floor=floor)
    k, more = int(k[0]), bool(more[0])
    words = {1: "one", 2: "two", 3: "three"}
    if not tested[0] and (held["above"] or held["untested"]):
        # the test held its spectra out: the set's number is not known (PLAN Next steps 40;
        # it read "one population" before 2026-11-20)
        k, more = NOT_TESTED_K, False
        reason = "population test (set): not tested: " + _held_words(held)
    elif not tested[0]:
        reason = ("kept at one population: the peptide's undeuterated set has two or more "
                  "(undeuterated_cap)" if is_capped else
                  "kept at one population: every spectrum is kept at one (review_K = 1, or the "
                  "spectrum quality screens)")
    else:
        at = max(k - 2, 0)  # the last step that added a population, else the first
        reason = (f"population test (set): {words.get(k, str(k))} (p = {p[at]:.2g}, added "
                  f"population {mean_added[at]:.2f}"
                  + (f", its peak {median_peak[at]:.0f} noise sd" if np.isfinite(median_peak[at])
                     else "") + ")")
        if n_close[at]:
            reason += (f"; {n_close[at]} spectr{'um' if n_close[at] == 1 else 'a'} with the added "
                       f"population under {MIN_SEPARATION:g} D from the other not counted")
        if more:
            reason += (f"; more populations possible (the chi-square reference above "
                       f"decide_up_to {config.decide_up_to}: a flag only)")
    return SetTest(K=k, p=tuple(float(x) for x in p), added=tuple(float(x) for x in mean_added),
                   n_spectra=len(rows), n_tested=int(n_live[0]), undeuterated_two=False,
                   reason=reason, n_decided=n_decided, more_populations_possible=more,
                   peak=tuple(float(x) for x in median_peak))
