# SPDX-License-Identifier: GPL-3.0-or-later
"""The population test: whether a spectrum, or a set of spectra, holds K + 1 populations rather
than K (docs/ANALYSIS.md "The population test"). The run makes the population test (self), of
each spectrum alone, here; the analysis the population test (set), of every replicate and charge
state of a peptide in one sample at one time (:mod:`hxex.analysis.set_test`).

The statistic of a spectrum at step K (K against K + 1) is ``T = 2 (nll_K - nll_K+1)`` from its
own fits, 0 where negative or below the precision of the losses (:func:`statistic_of`). Its
null is simulated: data drawn from the spectrum's K-population fit with the fit's noise (the
noise-scaled curve plus unit Gaussian noise, as the bootstrap draws it) and, where the run
measured its shape misfit, with the smooth, correlated misfit and per-bin leftover its
controls show at the spectrum's brightness (:mod:`hxex.misfit`, HISTORY 461), and refitted at
1 to K + 1 as the run fits, ``simulations`` times; each spectrum keeps the mean and variance
of its null draws, and the draws. A set of spectra adds up their statistics and the moments
of their nulls, with the covariance of the stored draws of the replicates of one ion (which
share the misfit's draw), and a gamma with those moments gives its p-value
(:func:`gamma_tail`; a chi-square null is a gamma too). A spectrum or set has at least K + 1
populations when ``p < significance`` and the added population (the smallest share of the
K + 1 fits, averaged over the set) is at least ``min_population``, or, smaller than that but at
least the fit's own minimum (``[run.fit] min_population``), stands out of the noise: the tallest
bin of its own component of the K + 1 fit is at least ``min_peak_sd`` noise sd (the median over the
set's spectra; :func:`added_peaks`); the steps run from K = 1 and stop at the first that does not
reject. Re-evaluated under the noise model of HISTORY 461 (HISTORY 469): with no strays in the
data the null is calibrated and a share limit only loses real populations; in real controls the
significant small components it stops are both small and faint, while a real minor population is
either at least 0.10 or stands out of the noise, so a step is held back only when its population
is both below ``min_population`` and below ``min_peak_sd``.

The width check, a flag only (owner, 2026-10-26: not yet justified as a rule; HISTORY 175): a
population of mean mu deuterons whose amides each hold at most the D2O fraction r of the
labelling buffer has a variance of at least mu (1 - r). A K + 1 fit with a component of at
least ``WIDTH_MIN_MEAN`` D and ``WIDTH_MIN_SHARE`` narrower than ``WIDTH_FACTOR``
sqrt(mu (1 - r)) may hold something other than deuterium (a co-eluting species on the isotope
grid, a single-bin spike); the spectrum is flagged (``narrow``), and its test is unchanged.

With :attr:`hxex.fit.FitConfig.screen` the run fits K + 1 only where the loss floor leaves the
statistic room to reach 1 (:func:`hxex.fit.screen.can_exceed`); a skipped spectrum enters
with T = 0 and the chi-square null of 3 degrees of freedom (the three parameters a population
adds) instead of a simulation. ``null = 'chi_square'`` gives every spectrum that null (no
simulation): a quick look, not the results (HISTORY 162, 169).

``decide_up_to`` (PLAN Next steps 28, the bimodal preset; owner, 2026-11-10) caps the number of
populations the test decides: the steps above it are made with the chi-square null (no
simulation) and decide nothing; where they would add a population, the spectrum or set is
flagged ``more_populations_possible``, a pointer to a run that decides further. Measured on the
complete bundles, the chi-square step from two to three agreed with the simulated one on 4 of
4 (tutorial) and 14 of 16 (benchmark) sets at three, plus 0 and 5 others.
"""
# evidence: docs/HISTORY.md items 139, 161-162, 168-173

from __future__ import annotations

import contextlib
import dataclasses
import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, fields
from typing import Any

import numpy as np
from scipy.stats import gamma

from .fit import FitConfig, FitError, FitResult, Measurements, fit_models
from .fit.screen import TOLERANCE_ABS, TOLERANCE_REL
from .hooks import CancelHook, ProgressHook, check_cancel, report
from .model import MixtureBatch, PaddedBatch, shape_weights
from .noise import NoiseConfig, bin_noise
from .spectra import ScanCut

log = logging.getLogger(__name__)

NULLS = ("simulated", "chi_square")
CHI_SQUARE_DF = 3  # the parameters one more population adds: amplitude, n, p
WIDTH_FACTOR = 0.3
WIDTH_MIN_MEAN = 1.0  # D
WIDTH_MIN_SHARE = 0.10
DEFAULT_D2O_FRACTION = 0.9  # [run.controls] d2o_fraction's default, for runs without controls
MIN_DRAWS = 0.5  # share of the simulations that must give a statistic for a spectrum's null
# a statistic below the precision of the losses is 0 (float32 losses are not exact; the same
# tolerance as the screen's, hxex.fit.screen): an exact fit at K and K + 1 otherwise gives
# rounding noise against rounding noise, and an arbitrary p-value (HISTORY 176)
LOSS_TOLERANCE_ABS, LOSS_TOLERANCE_REL = TOLERANCE_ABS, TOLERANCE_REL  # one copy (Low 61)


def statistic_of(nll_k, nll_k1) -> np.ndarray:
    """``2 (nll_K - nll_K+1)``, 0 where it is negative or below the precision of the losses."""
    nll_k, nll_k1 = np.asarray(nll_k, dtype=float), np.asarray(nll_k1, dtype=float)
    t = 2.0 * (nll_k - nll_k1)
    tol = 2.0 * (LOSS_TOLERANCE_ABS + LOSS_TOLERANCE_REL * np.abs(nll_k))
    with np.errstate(invalid="ignore"):
        return np.where(t > tol, t, np.where(np.isnan(t), np.nan, 0.0))

# kinds of a spectrum's null at a step
SIMULATED, CHI_SQUARE, SCREENED, UNTESTED = "simulated", "chi_square", "screened", ""
FLAT = "flat"  # simulated, but every draw the same: no p-value (not tested at that step)
NOT_TESTED = (UNTESTED, FLAT)


@dataclass(frozen=True)
class PopulationTestConfig:
    """Settings of the population test (the ``[run.population_test]`` table; the table turns
    the stage on).

    - ``simulations``: null simulations per spectrum and step (20: at 20 the sets' verdicts
      agree with 100 simulations on 97-99 % of sets).
    - ``significance``: a step adds a population when its p-value is below this (0.01).
    - ``min_population``: ... and the added population's share is at least this (0.10),
    - ``min_peak_sd``: ... or, smaller but at least ``[run.fit] min_population``, the tallest bin of
      its own component is at least this many noise sd (10; None: the share alone decides).
    - ``null``: ``'simulated'`` (each spectrum's own null) or ``'chi_square'`` (no
      simulation: a quick look, about 96 % of the sets' verdicts of the simulated null).
    - ``seed``: of the null simulations.
    - ``decide_up_to``: the most populations the test decides (None: up to ``k_max``, every
      step); the steps above it use the chi-square null and only flag
      (``more_populations_possible``).
    """
    # the test and its numbers: docs/ANALYSIS.md "The population test"

    simulations: int = 20
    significance: float = 0.01
    min_population: float = 0.10
    min_peak_sd: float | None = 10.0
    null: str = "simulated"
    seed: int = 0
    decide_up_to: int | None = None

    def __post_init__(self):
        if self.simulations < 2:
            raise ValueError("simulations must be at least 2")
        if not 0.0 < self.significance < 1.0:
            raise ValueError("significance must be between 0 and 1")
        if not 0.0 <= self.min_population < 0.5:
            raise ValueError("min_population must be in [0, 0.5)")
        if self.min_peak_sd is not None and (isinstance(self.min_peak_sd, bool)
                                          or not float(self.min_peak_sd) >= 0.0):
            raise ValueError("min_peak_sd must be a number of noise sd, at least 0 (false: the "
                             "share alone decides)")
        if self.null not in NULLS:
            raise ValueError(f"null must be one of {', '.join(NULLS)}")
        if self.seed < 0:
            raise ValueError("seed must be non-negative")
        if self.decide_up_to is not None and (isinstance(self.decide_up_to, bool)
                                              or int(self.decide_up_to) < 1):
            raise ValueError("decide_up_to must be a number of populations, at least 1")

    def to_dict(self) -> dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> PopulationTestConfig:
        unknown = set(data) - {f.name for f in fields(cls)}
        if unknown:
            raise ValueError(f"unknown population test setting(s): {', '.join(sorted(unknown))}")
        return cls(**data)


def check_fit_config(fit: FitConfig) -> None:
    """Raise ValueError if the fit settings cannot carry the test."""
    if fit.k_min != 1:
        raise ValueError("the population test needs [run.fit] k_min = 1 (it tests one "
                         "population against two first)")
    if fit.k_max < 2:
        raise ValueError("the population test needs [run.fit] k_max of 2 or more")
    if fit.noise.model != "gaussian":
        raise ValueError("the population test needs the Gaussian noise model (its null draws "
                         "the fit's Gaussian noise)")


@dataclass(frozen=True)
class PopulationTest:
    """The test of every spectrum of a fit (rows in the fit's order) at each step
    (``steps``: K = 1, 2, ... against K + 1; columns of the ``(M, S)`` arrays).

    ``statistic`` is T (NaN where untested), ``null_mean`` and ``null_var`` the moments of its
    null, ``null_kind`` how the null was made (``'simulated'``, ``'chi_square'``,
    ``'screened'``: the screen skipped the K + 1 fit, T = 0 with the chi-square null;
    ``'flat'``: simulated, but every draw the same (no p-value: not tested); ``''``:
    untested, the fits missing or failed), ``null_draws`` the simulated statistics ``(M, S,
    simulations)`` (NaN for the others), ``added_population`` the smallest share of the K + 1
    fit, ``added_peak`` the tallest bin of that population's own component over its noise sd
    (:func:`added_peaks`; NaN where not measured, as in tests made before it), ``narrow`` the
    width check's flag (the K + 1 fit has a component narrower than deuterium allows; a flag
    only), ``p`` the spectrum's own p-value. ``selected_K`` is each
    spectrum's K by the test (tested as a set of one), ``criterion_K`` the K the fit's
    criterion chose. ``d2o_fraction`` is the r of the width check, ``floor`` the fit's own
    minimum population (``[run.fit] min_population``), the least a population that stands out of
    the noise may be."""

    config: PopulationTestConfig
    steps: tuple[int, ...]
    statistic: np.ndarray
    null_mean: np.ndarray
    null_var: np.ndarray
    null_kind: np.ndarray
    null_draws: np.ndarray
    added_population: np.ndarray
    narrow: np.ndarray
    p: np.ndarray
    selected_K: np.ndarray
    criterion_K: np.ndarray
    d2o_fraction: float
    added_peak: np.ndarray | None = None
    floor: float = 0.05

    def __post_init__(self):
        if self.added_peak is None:
            object.__setattr__(self, "added_peak", np.full(np.shape(self.added_population),
                                                           np.nan))

    def __len__(self) -> int:
        return len(self.selected_K)

    def column(self, k: int) -> int:
        """The column of step K (K against K + 1)."""
        return self.steps.index(k)

    def tested(self) -> np.ndarray:
        """``(M, S)``: whether each spectrum has a statistic and a null at each step."""
        return ~np.isin(self.null_kind, NOT_TESTED)

    def more_populations_possible(self) -> np.ndarray:
        """``(M,)``: whether the steps above ``decide_up_to`` would add a population to each
        spectrum (a flag; False everywhere when every step decides)."""
        n_decided = decided_steps(self.config, self.steps)
        if n_decided >= len(self.steps):
            return np.zeros(len(self), dtype=bool)
        return decided_and_flag(self.p, self.added_population, self.tested(), self.config,
                                n_decided, peak=self.added_peak, floor=self.floor)[1]

    @classmethod
    def merge(cls, parts: Sequence[PopulationTest], rows: Sequence[Sequence[int]]
              ) -> PopulationTest:
        """One result from the tests of separate groups of measurements (as
        :meth:`hxex.fit.FitResult.merge`)."""
        first = parts[0]
        if any(p.config != first.config or p.steps != first.steps
               or p.d2o_fraction != first.d2o_fraction or p.floor != first.floor
               for p in parts):
            raise ValueError("the parts were tested with different settings")
        positions = np.concatenate([np.asarray(r, dtype=np.int64) for r in rows])
        order = np.argsort(positions)
        arrays = {name: np.concatenate([getattr(p, name) for p in parts])[order]
                  for name in _ARRAYS}
        return dataclasses.replace(first, **arrays)

    def select(self, rows) -> PopulationTest:
        rows = np.asarray(rows, dtype=np.int64)
        return dataclasses.replace(self, **{name: getattr(self, name)[rows]
                                            for name in _ARRAYS})


_ARRAYS = ("statistic", "null_mean", "null_var", "null_kind", "null_draws", "added_population",
           "added_peak", "narrow", "p", "selected_K", "criterion_K")


def gamma_tail(t, mean, var) -> np.ndarray:
    """The p-value of statistics ``t`` under nulls with these moments: the upper tail of the
    gamma with that mean and variance (a chi-square null is one). NaN where the moments are not
    finite; where the null has no spread, 1 if ``t`` is at most its mean, else 0."""
    t, mean, var = (np.asarray(x, dtype=float) for x in (t, mean, var))
    t, mean, var = np.broadcast_arrays(t, mean, var)
    out = np.full(t.shape, np.nan)
    ok = np.isfinite(t) & np.isfinite(mean) & np.isfinite(var)
    spread = ok & (mean > 0) & (var > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        out[spread] = gamma.sf(np.maximum(t[spread], 0.0), a=mean[spread] ** 2 / var[spread],
                               scale=var[spread] / mean[spread])
    flat = ok & ~spread
    out[flat] = np.where(t[flat] <= mean[flat], 1.0, 0.0)
    return out


def chi_square_moments() -> tuple[float, float]:
    """Mean and variance of the chi-square null of one spectrum and step."""
    return float(CHI_SQUARE_DF), float(2 * CHI_SQUARE_DF)


def narrow_components(fit: FitResult, k: int, d2o_fraction: float) -> np.ndarray:
    """``(M,)``: whether the K-population fit of each spectrum has a component of at least
    ``WIDTH_MIN_MEAN`` D and ``WIDTH_MIN_SHARE`` narrower than ``WIDTH_FACTOR`` times the
    narrowest a deuterated population of its mean can be (sd ``sqrt(mu (1 - r))``)."""
    f = fit.fits[k]
    n, p, share = (np.asarray(x, dtype=float) for x in (f.n, f.p, f.populations))
    mu = n * p
    with np.errstate(invalid="ignore"):
        sd = np.sqrt(np.clip(n * p * (1.0 - p), 0.0, None))
        bound = WIDTH_FACTOR * np.sqrt(np.clip(mu, 0.0, None) * (1.0 - d2o_fraction))
        hit = (sd < bound) & (mu >= WIDTH_MIN_MEAN) & (share >= WIDTH_MIN_SHARE)
    return np.asarray(hit.any(axis=1), dtype=bool)


def large_enough(added, peak, config: PopulationTestConfig, floor: float) -> np.ndarray:
    """Whether an added population counts by its size: at least ``min_population``, or at least
    ``floor`` (the fit's own minimum) with its own component's tallest bin at least ``min_peak_sd``
    noise sd (``peak``; NaN: not measured, the share alone decides)."""
    added = np.asarray(added, dtype=float)
    with np.errstate(invalid="ignore"):
        out = added >= config.min_population
        if config.min_peak_sd is not None and peak is not None:
            peak = np.broadcast_to(np.asarray(peak, dtype=float), added.shape)
            out = out | ((added >= floor) & (peak >= float(config.min_peak_sd)))
    return out


def steps_K(p: np.ndarray, added: np.ndarray, usable: np.ndarray,
            config: PopulationTestConfig, *, peak: np.ndarray | None = None,
            floor: float = 0.05) -> np.ndarray:
    """The number of populations of each row from its steps (``(N, S)`` p-values, added
    populations, and whether the step can be used; ``peak`` the added populations' own peaks
    over the noise, ``floor`` the fit's own minimum): one, plus one for every step in order that
    rejects (``p < significance``, and the added population large enough,
    :func:`large_enough`), up to the first that does not."""
    n_rows, n_steps = p.shape
    k = np.ones(n_rows, dtype=np.int64)
    going = np.ones(n_rows, dtype=bool)
    for s in range(n_steps):
        with np.errstate(invalid="ignore"):
            rejects = (usable[:, s] & (p[:, s] < config.significance)
                       & large_enough(added[:, s], None if peak is None else peak[:, s],
                                      config, floor))
        going &= rejects
        k += going
    return k


def decided_steps(config: PopulationTestConfig, steps: Sequence[int]) -> int:
    """How many of ``steps`` (K against K + 1, in order) decide the number of populations: those
    whose K + 1 is at most ``decide_up_to`` (every step without it)."""
    if config.decide_up_to is None:
        return len(steps)
    return sum(int(k) + 1 <= config.decide_up_to for k in steps)


def decided_and_flag(p: np.ndarray, added: np.ndarray, usable: np.ndarray,
                     config: PopulationTestConfig, n_decided: int, *,
                     peak: np.ndarray | None = None, floor: float = 0.05
                     ) -> tuple[np.ndarray, np.ndarray]:
    """The number of populations of each row from its decided steps (the first ``n_decided``;
    :func:`steps_K`) and whether the steps above them would add one
    (``more_populations_possible``)."""
    k = steps_K(p[:, :n_decided], added[:, :n_decided], usable[:, :n_decided], config,
                peak=None if peak is None else peak[:, :n_decided], floor=floor)
    more = steps_K(p, added, usable, config, peak=peak, floor=floor) > k
    return k, more


def population_test(
    data: Measurements,
    fit: FitResult,
    config: PopulationTestConfig = PopulationTestConfig(),  # noqa: B008
    *,
    d2o_fraction: float = DEFAULT_D2O_FRACTION,
    test_screen: bool = False,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    previous: PopulationTest | None = None,
) -> PopulationTest:
    """Test every spectrum of ``fit`` (made from ``data``) at each step from K = 1 to
    ``k_max - 1`` (see the module docstring). A fit made with the screen must have been made
    with the test's screen (``fit_models(..., test_screen=True)``; say so with
    ``test_screen``): the criterion's screen skips fits whose small gains the sets add up.
    ``progress(done, total)`` counts simulations; ``cancel`` raises
    :class:`~hxex.hooks.Cancelled`.

    ``previous`` (an earlier test of the same spectra, :meth:`PopulationTest.select`ed to them)
    gives the simulated nulls it holds: a step it simulated with the same ``simulations`` and
    ``seed`` keeps them for every spectrum whose statistic there is unchanged (its K and K + 1
    fits are the same), and only the others are simulated. Each null is seeded by the step and
    the spectrum, so the result is the one simulating them all gives (``hxex resume`` moving to
    a preset that decides more steps, or decides them with simulations)."""
    if len(data) != len(fit) or not np.array_equal(data.spectrum_id, fit.spectrum_id):
        raise ValueError("data must be the measurements the fit was made from")
    check_fit_config(fit.config)
    if fit.config.screen and not test_screen:
        raise ValueError("the fit was made with the criterion's screen: fit with "
                         "fit_models(..., test_screen=True) for the population test")
    steps = tuple(range(1, fit.config.k_max))
    m, n_sim, n_steps = len(fit), config.simulations, len(steps)
    if config.null == "simulated" and n_sim < 10:  # audit 2026-11-01 Low 63
        log.warning("population test: %d simulations per spectrum leave its null's variance on "
                    "few values (the p-values are rough); 20, the default, is recommended", n_sim)
    shape = (m, n_steps)
    statistic, null_mean, null_var = np.full(shape, np.nan), np.full(shape, np.nan), np.full(
        shape, np.nan)
    kind = np.full(shape, UNTESTED, dtype=object)
    draws = np.full((m, n_steps, n_sim), np.nan, dtype=np.float32)
    added = np.full(shape, np.nan)
    peak = np.full(shape, np.nan)
    narrow = np.zeros(shape, dtype=bool)
    chi_mean, chi_var = chi_square_moments()
    n_decided = decided_steps(config, steps)
    plans = []
    for s, k in enumerate(steps):
        lo, hi = fit.fits[k].nll, fit.fits[k + 1].nll
        both = np.isfinite(lo) & np.isfinite(hi)
        # the screen skipped K + 1 (or K): the loss floor bounds T below 1
        screened = fit.config.screen & (np.isnan(hi) | np.isnan(lo)) & ~(np.isinf(lo)
                                                                         | np.isinf(hi))
        statistic[both, s] = statistic_of(lo[both], hi[both])
        statistic[screened, s] = 0.0
        kind[screened, s] = SCREENED
        null_mean[screened, s], null_var[screened, s] = chi_mean, chi_var
        added[both, s] = np.nanmin(fit.fits[k + 1].populations[both], axis=1)
        peak[both, s] = added_peaks(data, fit, k + 1, np.flatnonzero(both))
        narrow[:, s] = both & narrow_components(fit, k + 1, d2o_fraction)
        if config.null == "simulated" and s < n_decided:
            plans.append((s, k, np.flatnonzero(both)))
        else:
            if s >= n_decided and both.any():
                log.info("population test (self), %d against %d: the chi-square reference for %d "
                         "spectra (above decide_up_to %d: a flag only, "
                         "more_populations_possible)", k, k + 1, int(both.sum()),
                         config.decide_up_to)
            kind[both, s] = CHI_SQUARE
            null_mean[both, s], null_var[both, s] = chi_mean, chi_var
    for j, (s, k, rows) in enumerate(plans):  # nulls simulated before: kept
        kept = _kept_nulls(previous, config, k, rows, statistic[:, s])
        if kept is None or not kept.any():
            continue
        at, ps = rows[kept], previous.column(k)
        null_mean[at, s], null_var[at, s] = previous.null_mean[at, ps], previous.null_var[at, ps]
        kind[at, s], draws[at, s] = previous.null_kind[at, ps], previous.null_draws[at, ps]
        log.info("population test (self), %d against %d: the null simulations of %d spectra "
                 "kept from the earlier test", k, k + 1, len(at))
        plans[j] = (s, k, rows[~kept])
    total = sum(len(rows) for _, _, rows in plans) * n_sim
    done = 0
    for s, k, rows in plans:
        if not len(rows):
            continue
        log.info("population test (self), %d against %d: %d null simulations of %d spectra",
                 k, k + 1, n_sim, len(rows))

        def tick(n: int) -> None:
            nonlocal done
            done += n
            report(progress, done, total)

        sim = simulate_null(data, fit, rows, k, n_sim, seed=config.seed, cancel=cancel,
                            on_simulation=lambda: tick(len(rows)))  # noqa: B023
        draws[rows, s] = sim
        enough = np.isfinite(sim).sum(axis=1) >= max(MIN_DRAWS * n_sim, 2)
        clipped = np.clip(sim, 0.0, None)
        with np.errstate(invalid="ignore"), _warnings_off():
            mean, var = np.nanmean(clipped, axis=1), np.nanvar(clipped, axis=1, ddof=1)
        # a null without spread (every draw the same, usually 0) cannot give a p-value: the
        # gamma has no shape, and p would be 0 for any statistic above it
        flat = enough & ~(var > 0)
        if flat.any():
            log.info("population test (self), %d against %d: the null simulations of %d spectra "
                     "have no spread; they are not tested at this step", k, k + 1,
                     int(flat.sum()))
        kind[rows[flat], s] = FLAT  # said so in spectra.csv (audit 2026-11-01 Low 58)
        enough &= ~flat
        good = rows[enough]
        null_mean[good, s], null_var[good, s] = mean[enough], var[enough]
        kind[good, s] = SIMULATED
        if (~enough & ~flat).any():
            log.warning("population test (self), %d against %d: the null simulations failed for %d "
                        "spectra, which are not tested at this step", k, k + 1,
                        int((~enough & ~flat).sum()))
    tested = ~np.isin(kind.astype(str), NOT_TESTED)
    p = np.where(tested, gamma_tail(statistic, null_mean, null_var), np.nan)
    added = np.where(kind == SCREENED, np.nan, added)  # no K + 1 fit to say
    peak = np.where(kind == SCREENED, np.nan, peak)
    usable = tested
    floor = float(fit.config.min_population)
    selected, more = decided_and_flag(p, added, usable, config, n_decided, peak=peak,
                                      floor=floor)
    criterion = np.asarray(fit.selected_K, dtype=np.int64)
    if narrow.any():
        log.info("population test (self): %d spectra have a component narrower than deuterium "
                 "allows (narrow_component in spectra.csv; a flag only)",
                 int(narrow.any(axis=1).sum()))
    log.info("population test (self): %d spectra read one population, %d two%s (the criterion: %d, "
             "%d)", int((selected == 1).sum()), int((selected == 2).sum()),
             "" if n_steps < 2 else f", {int((selected >= 3).sum())} three or more",
             int((criterion == 1).sum()), int((criterion == 2).sum()))
    if n_decided < n_steps:
        log.info("population test (self): %d spectra may hold more populations than the %d "
                 "the test decides (more_populations_possible in spectra.csv; a flag only)",
                 int(more.sum()), config.decide_up_to)
    return PopulationTest(
        config=config, steps=steps, statistic=statistic, null_mean=null_mean, null_var=null_var,
        null_kind=kind.astype(str), null_draws=draws, added_population=added, narrow=narrow,
        p=p, selected_K=selected, criterion_K=criterion, d2o_fraction=float(d2o_fraction),
        added_peak=peak, floor=floor,
    )


def added_peaks(data: Measurements, fit: FitResult, k: int, rows) -> np.ndarray:
    """``(len(rows),)``: how far the smallest population of each measurement's K = ``k`` fit
    stands out of the noise: the tallest bin of its own component (the fitted curve of that
    population alone, :func:`hxex.report.curves.component_curves`) over the bin's noise sd,
    the spectrum's per-bin noise where the fit has a curve (:func:`hxex.noise.bin_variances`,
    which describes the spectrum alone), else the one sd the spectrum was fitted with. NaN
    where the fit is missing."""
    from .noise import bin_variances
    from .report.curves import component_curves

    rows = np.asarray(rows, dtype=np.int64)
    out = np.full(len(rows), np.nan)
    if not len(rows):
        return out
    f = fit.fits[k]
    if fit.noise_curve is not None:
        var = bin_variances([data.observed[i] for i in rows], data.charges()[rows],
                            fit.noise_curve, files=data.files()[rows])
    else:
        var = [np.full(len(data.bins[i]), float(fit.obs_scale[i]) ** 2) for i in rows]
    for j, i in enumerate(rows):
        A = np.asarray(f.A[i], dtype=float)
        if not np.all(np.isfinite(A)) or not np.all(np.isfinite(f.n[i])):
            continue
        curve = component_curves(np.asarray(data.bins[i], dtype=float), A, f.n[i], f.p[i],
                                 np.asarray(data.shapes[i], dtype=float))[int(np.argmin(A))]
        with np.errstate(divide="ignore", invalid="ignore"):
            out[j] = float(np.nanmax(curve / np.sqrt(var[j])))
    return out


def _kept_nulls(previous: PopulationTest | None, config: PopulationTestConfig, k: int,
                rows: np.ndarray, statistic: np.ndarray) -> np.ndarray | None:
    """Which of ``rows`` keep ``previous``'s simulated null at step ``k`` (None: none can):
    it simulated that step (it decided it, with the simulated null) with the same simulations
    and seed, and the spectrum's statistic there is the same (the same fits)."""
    if previous is None or previous.config.null != SIMULATED or k not in previous.steps:
        return None
    old = previous.config
    if (old.simulations, old.seed) != (config.simulations, config.seed):
        return None
    ps = previous.column(k)
    if ps >= decided_steps(old, previous.steps):  # a flag step: chi-square, nothing simulated
        return None
    same = previous.statistic[rows, ps] == statistic[rows]
    return same & (previous.null_kind[rows, ps] != SCREENED)


@contextlib.contextmanager
def _warnings_off():
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        yield


@contextlib.contextmanager
def _quiet_fits():
    """The fit's per-K log lines, once per simulation, kept out of the log."""
    logger = logging.getLogger("hxex.fit.models")
    level = logger.level
    logger.setLevel(max(level, logging.WARNING))
    try:
        yield
    finally:
        logger.setLevel(level)


def scaled_prediction(data: Measurements, fit: FitResult, rows: np.ndarray, k: int
                      ) -> list[np.ndarray]:
    """The noise-scaled fitted curve at K = k of the measurements at ``rows`` (through the
    instrument's per-scan cut where the measurement has one, as the fit read it)."""
    backend = fit.config.backend
    kf = fit.fits[k]
    bins = [data.bins[i] for i in rows]
    cuts = _scaled_cuts(data, fit, rows)
    batch = PaddedBatch.from_arrays(bins, [np.zeros(len(b)) for b in bins], data.n_max[rows],
                                    backend, cut=None if cuts is None
                                    else [None if c is None else c.scaled(1.0) for c in cuts])
    shape_w = shape_weights([data.shapes[i] for i in rows], k, backend)
    model = MixtureBatch(batch, shape_w, backend.tensor(kf.log_A[rows]),
                         backend.tensor(kf.n_raw[rows]), backend.tensor(kf.logit_p[rows]),
                         [str(fit.noise_kind[i]) for i in rows])
    pred = model.predict().detach().cpu().numpy()
    return [pred[: len(b), j].astype(np.float64) for j, b in enumerate(bins)]


def _scaled_cuts(data: Measurements, fit: FitResult, rows: np.ndarray
                 ) -> list[ScanCut | None] | None:
    """The per-scan cut of the measurements at ``rows`` in the fit's noise-scaled units (None
    when none of them has one)."""
    if data.scan_cut is None or not data.cut[rows].any():
        return None
    return [None if data.scan_cut[i] is None
            else ScanCut(data.scan_cut[i].weights,
                         np.asarray(data.scan_cut[i].noise, dtype=np.float64) / fit.obs_scale[i],
                         data.scan_cut[i].half, data.scan_cut[i].steepness)
            for i in rows]


def simulate_null(
    data: Measurements, fit: FitResult, rows: np.ndarray, k: int, n_sim: int, *, seed: int = 0,
    cancel: CancelHook | None = None, on_simulation=None,
) -> np.ndarray:
    """``(len(rows), n_sim)`` null statistics ``2 (nll_K - nll_K+1)`` of the measurements at
    ``rows``: data drawn from their K-population fit (noise-scaled curve plus unit Gaussian
    noise, or with per-bin noise (:attr:`FitResult.noise_curve`) each bin's own sd at the
    fitted curve, the simulations refitted with the same noise, :class:`hxex.noise.BinNoise`),
    refitted at 1 to K + 1 with the run's fit settings (no screen). A measurement fitted
    through the instrument's per-scan cut draws from its fitted curve read through its own
    cut (:func:`hxex.model.mixture.cut_reading`, the per-bin noise at that reading) and its
    draws are refitted through the same cut at every K (PLAN Next steps 24 step 2), so the
    statistic is distributed as the real fits' is. With the run's shape
    misfit measured (:attr:`hxex.noise.ControlsNoise.shape`) each draw's curve is first
    multiplied by a smooth, correlated misfit of the size the run's controls show at the
    spectrum's brightness, plus the per-bin leftover they show beyond it
    (:func:`hxex.misfit.misfit_draw`): what a real one-population envelope does beyond the
    noise, so that the test does not read it as a population (HISTORY 461). The replicates of
    one ion draw that misfit from one generator by the measured shared share (the ion: the
    measurement's identity without its replicate, :func:`hxex.fit.measurements.ion_identity`),
    so the stored draws of a set's spectra are correlated draw by draw, which the population
    test (set) reads (:mod:`hxex.analysis.set_test`). Each draw is seeded by ``seed``, the
    simulation and what the spectrum is (``random_id``), so the result does not depend on the
    other spectra or the project's name. The refits' k-means jitter and random restarts are
    seeded by the null spectrum's own id (``null{K}.{s}:...``), so every draw is independent
    of the others and of the real fit's starts: a null statistic cannot be recovered from the
    real fit's seed alone (audit 2026-11-01 Low 62). NaN where a refit failed (that draw is
    left out; a warning says so)."""
    from .fit.measurements import ion_identity
    from .fit.optimise import stable_keys
    from .misfit import misfit_draw

    rows = np.asarray(rows, dtype=np.int64)
    cfg = dataclasses.replace(fit.config, k_min=1, k_max=k + 1, screen=False,
                              noise=NoiseConfig(model="gaussian", sd=1.0, percent=None,
                                                    estimate=None))
    pred = scaled_prediction(data, fit, rows, k)
    keys = data.random_keys()[rows]
    ion_keys = stable_keys([ion_identity(r) for r in data.random_id[rows]])
    bins = [data.bins[i] for i in rows]
    shapes = [data.shapes[i] for i in rows]
    n_max = data.n_max[rows]
    cuts = _scaled_cuts(data, fit, rows)
    sd = [np.ones(len(b)) for b in bins]  # noise sd of every bin, in the scaled units
    noise = None
    library = None
    if fit.noise_curve is not None:
        noise = bin_noise([data.observed[i] for i in rows], data.charges()[rows],
                          fit.noise_curve, files=data.files()[rows]).scaled(fit.obs_scale[rows])
        sd = [np.sqrt(v) for v in noise.variances(pred)]
        library = fit.noise_curve.shape
    tops = [float(np.max(data.observed[i], initial=0.0)) for i in rows]
    out = np.full((len(rows), n_sim), np.nan)
    for s in range(n_sim):
        check_cancel(cancel)
        observed = []
        for curve, key, ion, w, top in zip(pred, keys, ion_keys, sd, tops, strict=True):
            g = np.random.default_rng([seed, 11, k, s, int(key)])
            e = g.standard_normal(len(curve))
            misfit = None
            if library is not None:
                misfit = misfit_draw(curve, library, top, g,
                                     np.random.default_rng([seed, 12, k, s, int(ion)]))
            observed.append((curve if misfit is None else curve * misfit) + w * e)
        # a draw of a nearly empty spectrum may have no signal at all: no K can be judged on
        # it, so that draw is left out for it (NaN), as a failed refit is
        live = np.array([bool(np.any(o > 0)) for o in observed])
        if not live.any():
            if on_simulation is not None:
                on_simulation()
            continue
        at = np.flatnonzero(live)
        ids = [f"null{k}.{s}:{sid}" for sid in data.spectrum_id[rows][at]]
        rids = [f"null{k}.{s}:{rid}" for rid in data.random_id[rows][at]]
        sim = Measurements.from_arrays([bins[j] for j in at], [observed[j] for j in at],
                                       [shapes[j] for j in at], n_max[at], spectrum_id=ids,
                                       random_id=rids,
                                       scan_cut=None if cuts is None else [cuts[j] for j in at])
        try:
            with _quiet_fits():
                res = fit_models(sim, cfg, cancel=cancel,
                                 noise=None if noise is None else noise.select(at),
                                 cut_k_max=k + 1)
        except FitError as exc:  # every refit of the draw failed: that draw is NaN, as the
            # bootstrap drops a failed resample (audit 2026-11-01 Engine 29)
            log.warning("null simulation %d at K = %d failed for %d spectra (%s): left out",
                        s + 1, k, len(rows), exc)
        else:
            lo, hi = res.fits[k].nll, res.fits[k + 1].nll
            out[at, s] = np.where(np.isfinite(lo) & np.isfinite(hi), statistic_of(lo, hi),
                                  np.nan)
        if on_simulation is not None:
            on_simulation()
    return out
