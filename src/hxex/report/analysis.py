# SPDX-License-Identifier: GPL-3.0-or-later
"""Write a whole post-fitting analysis (docs/ANALYSIS.md) from results: the tables as CSV files and
the figures, as :class:`hxex.analysis.AnalysisConfig` says (what ``hxex analyse`` runs).

Tables: ``species_uptake.csv``, ``residues.csv``, ``coverage.csv``, ``left_out_spectra.csv``
(the spectra ``[analysis.filters]`` left out whole, with the reason), ``populations.csv`` (the
choice between one and two populations; with K=2), and with a reference sample
``compare_peptides.csv`` (K=1 fD, and with K=2 each rank's fD and the rank-1 population),
``compare_residues.csv``, ``compare_populations.csv``, ``compare_choices.csv`` and
``compare_population_counts.csv`` (each sample's number of populations against the
reference's), with regions ``regions.csv`` and ``compare_regions.csv``, and for several runs (a
:class:`hxex.analysis.RunSet`) ``run_settings.csv``
(where their settings differ) and ``run_identity.csv`` (species whose identity differs).
Figures: ``coverage_<sample>``, ``redundancy_resolution``, ``choice_<sample>_<time>`` (or
``profile_<sample>_<time>`` without K=2), ``population_tiers`` (with the population test: the
residue tiers, :func:`hxex.report.plot_population_tiers`), and with a reference
``overlay_residues_<time>`` (the values of ``config.overlay``,
:func:`hxex.report.residue_overlay_figure`), ``overlay_populations_<time>``,
``residue_significance`` (which residues differ from the reference,
:func:`hxex.report.plot_residue_significance`), ``region_significance`` (with regions,
:func:`hxex.report.plot_region_significance`), ``residue_significance_K2_<sample>``
(:func:`hxex.report.plot_residue_significance_k2`, one per sample),
``woods_<sample>_<time>`` (K=1, and where the number of populations differs),
``woods_K2_<sample>_<time>`` (the K=2 comparisons), ``butterfly_<sample>`` and
``regions_<time>``. For a run with fragment series (:class:`hxex.analysis.FragmentAnalysis`;
those series are left out of the above): ``fragment_uptake.csv``, ``fragment_coverage.csv``
(which fragment series kept enough spectra to fit), ``fragment_left_out.csv``
(the fragment spectra ``leave_out_flags`` left out), ``closure.csv`` and per
parent ``fragment_coverage_<sample>_<range>_z<charge>``,
``ladder_<sample>_<range>_z<charge>_<ion>_z<fragment charge>``,
``fragments_..._<condition>_<ion>_z<fragment charge>`` and ``closure_..._<n ion>+<c ion>``;
with ``fit_rates`` (opt-in) also ``ladder_rates.csv``,
``ladder_residues.csv``, ``residue_rates_...`` and the fits on the ladder figures. With
``protection`` (opt-in, :mod:`hxex.analysis.protection`): ``protection.csv``,
``protection_by_time.csv`` and the figures ``protection_<sample>``, and with a reference
``compare_protection.csv`` and ``protection_difference_<sample>``. The ``<sample>`` of a
figure is its display label (:func:`hxex.analysis.display_labels`: ``run:sample`` where the
sample's name is in several runs of a :class:`hxex.analysis.RunSet`); characters a file name
cannot hold (that ``:``) become ``_``. The tables name the run in a ``run`` column instead.
"""

from __future__ import annotations

import dataclasses
import logging
import re
from collections.abc import Mapping
from dataclasses import fields
from pathlib import Path

import numpy as np

from ..analysis import (
    AnalysisConfig,
    RunSet,
    best_sets,
    check_identity,
    choose_populations,
    compare_choices,
    compare_peptides,
    compare_population_counts,
    compare_populations,
    compare_regions,
    compare_residues,
    compare_settings,
    concat_tables,
    coverage_table,
    gated_by_peptides,
    judged_on_shared,
    left_out_spectra,
    left_out_summary,
    paired_residue_maps,
    region_composition,
    region_summary,
    residue_map,
    set_average_ks,
    set_pvalues,
    species_uptake,
)
from ..analysis.residues import NoPeptideAtTime, residue_level_states
from ..analysis.residues import states as _states
from ..analysis.runs import display_labels, label, resolve_sample, shared_measurements
from ..analysis.settings import (
    ALL_REFERENCES,
    OVERLAY_VALUES,
    UNDEUTERATED,
    population_rule,
    resolve_match,
)
from ..hooks import CancelHook, ProgressHook, check_cancel, report
from ..io.outputs import replace_outputs
from ..io.times import format_time
from ..spectra import UNDEUT
from .compare import (
    plot_butterfly,
    plot_region_bars,
    plot_residue_samples,
    residue_overlay_figure,
    woods_figure,
    woods_populations_figure,
)
from .coverage import coverage_figure, plot_redundancy_resolution
from .fragments import fragment_outputs
from .protection import (
    protection_difference_figure,
    protection_figure,
)
from .residues import plot_population_choice, plot_residue_profile
from .results import mark_provisional, provisional_note
from .significance import (
    plot_region_composition,
    plot_region_significance,
    plot_residue_significance,
    plot_residue_significance_k2,
)
from .summary import dataset_summary, summary_markdown
from .tables import write_csv
from .tiers import plot_population_tiers

log = logging.getLogger(__name__)


def _columns(table) -> dict[str, np.ndarray]:
    cols = {f.name: getattr(table, f.name) for f in fields(table)
            if isinstance(getattr(table, f.name), np.ndarray) and f.name != "run"}
    return {"run": table.run, **cols}


def _display(table, labels: dict, reference=None):
    """A copy of a table for the figures, its ``sample`` replaced by the display label of each
    row's ``(run, sample)`` (``labels``, :func:`hxex.analysis.display_labels`), so that every
    state has one name, and its ``reference`` by the reference's label if given."""
    shown = np.array([labels.get((str(r), str(s)), label(str(r), str(s))) for r, s in
                      zip(table.run, table.sample, strict=True)], dtype=object)
    changes = {"sample": shown}
    if reference is not None:
        changes["reference"] = reference
    return dataclasses.replace(table, **changes)


def _time_scale(results) -> str:
    """:attr:`hxex.report.Results.time_scale` of a run or a RunSet (seconds for results that
    do not say, such as the fragment readers' stand-ins)."""
    return getattr(results, "time_scale", "seconds")


def _time_label(time: float, scale: str = "seconds") -> str:
    """A time for a file name: ``5min``, ``20h``, ``4s``, ``1p5min`` (``undeuterated`` for a
    control without a time, NaN; the number alone when the times only order the points)."""
    from .figures import name_part

    return "undeuterated" if not np.isfinite(time) else name_part(format_time(time, scale))


MAP_ROW = 0.2  # inches per row of a significance or tier map
OVERLAY_PANEL = 3.0  # inches per sample of an overlay figure
COVERAGE_CELL = (4.2, 3.2)  # inches per panel of a coverage figure


def _pages(items: list, per_page: int) -> list[list]:
    """``items`` in pages of ``per_page`` (at least one each; one empty page for none)."""
    per_page = max(1, int(per_page))
    return [items[i:i + per_page] for i in range(0, len(items), per_page)] or [[]]


def _page_stem(stem: str, n: int) -> str:
    """Page ``n`` (from 0) of a figure: its own name first, then ``NAME_2``, ``NAME_3``."""
    return stem if n == 0 else f"{stem}_{n + 1}"


def _map_pages(page: tuple[float, float], times: list, rows_per_time: int,
               overhead: float) -> list[list]:
    """The times of a map in pages of ``page`` (width, height in inches): each time takes
    ``rows_per_time`` rows of :data:`MAP_ROW`, the title, axis and legend ``overhead``."""
    rows = max(1, int(round((page[1] - overhead) / MAP_ROW, 6)))
    return _pages(times, rows // max(1, rows_per_time))


def _stem(name: str) -> str:
    """``name`` as a file name on every system."""
    return re.sub(r'[<>:"/\\|?*\s]', "_", name)


def _ranked(by_rank: dict) -> dict[str, np.ndarray]:
    """One table of residue comparisons at K = 2 (rank -> comparison), with a ``rank``
    column (1: the low-D population's position, 2: the high-D one) after ``residue``."""
    out: dict[str, list] = {}
    for rank, comparison in by_rank.items():
        for name, values in comparison.columns().items():
            out.setdefault(name, []).append(values)
            if name == "residue":
                out.setdefault("rank", []).append(np.full(len(comparison), rank))
    return {name: np.concatenate(values) for name, values in out.items()}


def _has_overlay(residues, sample: str, time: float, show, choice=None) -> bool:
    """Whether ``sample`` has a residue value at ``time`` among the overlay values ``show``
    (the K=2 ones only where ``choice``, if given, keeps two populations; the populations
    from ``choice``)."""
    for value in show:
        if value.startswith("pop_"):  # the populations come from the choice
            if choice is not None and (choice.where(sample=sample, time=time)
                                       & np.asarray(choice.two_populations, dtype=bool)
                                       & np.isfinite(choice.population_low)).any():
                return True
            continue
        k, rank = OVERLAY_VALUES[value]
        rows = residues.where(sample=sample, time=time, K=k, rank=rank) & np.isfinite(residues.fD)
        if choice is not None and k >= 2:
            two = choice.where(sample=sample, time=time) & np.asarray(choice.two_populations,
                                                                      dtype=bool)
            rows &= np.isin(residues.residue, choice.residue[two])
        if rows.any():
            return True
    return False


def _without_times(results, times):
    """``results`` (a run or a RunSet) with ``times`` left out of the analysis
    (:meth:`hxex.report.Results.without_times`); the time of a control that is only a control
    (a time point serving as a control as well may be left out) is refused."""
    runs = results.runs if isinstance(results, RunSet) else {"": results}
    clash = set()
    for r in runs.values():
        fit = r.fit
        only = (np.asarray(fit.role, dtype=str) != "") & np.isfinite(np.asarray(fit.time, float))
        for t in times:
            if np.any(only & np.isclose(np.asarray(fit.time, float), t)):
                clash.add(float(t))
    scale = _time_scale(results)
    if clash:
        raise ValueError(f"exclude_times {', '.join(format_time(t, scale) for t in sorted(clash))}"
                         ": a control's time (the controls are set by the run)")
    out = {name: r.without_times(times) for name, r in runs.items()}
    n = sum(int(r.excluded.sum()) for r in out.values())
    if n:
        log.info("[analysis] exclude_times: %d measurement(s) at %s left out of the analysis", n,
                 ", ".join(format_time(t, scale) for t in times))
    else:
        log.warning("[analysis] exclude_times: no measurement at %s",
                    ", ".join(format_time(t, scale) for t in times))
    return RunSet(out, merge=results.merge) if isinstance(results, RunSet) else out[""]


def _fitted_ks(config: AnalysisConfig, runs: Mapping) -> AnalysisConfig:
    """``config`` with ``ks`` cut to the Ks every run fitted, when ``ks`` is left at its
    default (a run fitted with ``[run.fit] k_max = 1`` is analysed at K = 1, and a default
    ``overlay`` keeps only the K = 1 average); a K set in ``ks`` that a run did not fit is
    refused, naming the settings."""
    fitted = set.intersection(*(set(r.fit.fits) for r in runs.values()))
    missing = [k for k in config.ks if k not in fitted]
    if not missing:
        return config
    default = AnalysisConfig()
    most = max(fitted) if fitted else 0
    if config.ks != default.ks:
        raise ValueError(f"[analysis] ks = {list(config.ks)}: K = {missing} were not fitted "
                         f"(the run tried K up to {most}, [run.fit] k_max): leave ks out, "
                         "remove those Ks, or run again with a larger k_max")
    ks = tuple(k for k in config.ks if k in fitted)
    overlay = (tuple(v for v in config.overlay if OVERLAY_VALUES[v][0] in ks)
               if config.overlay == default.overlay else config.overlay)
    log.info("the run tried K up to %d ([run.fit] k_max), so the analysis uses K = %s",
             most, ", ".join(map(str, ks)))
    return dataclasses.replace(config, ks=ks, overlay=overlay)


def _sample_states(results) -> list[tuple[str, str]] | None:
    """Every ``(run, sample)`` of the results as the analysis names them (merged samples
    under their label), sorted as the analysis orders them; None when the results do not say
    (no binned spectra)."""
    runs = results.runs if isinstance(results, RunSet) else {"": results}
    states = []
    for name, r in runs.items():
        if r.binned is None:
            return None
        for sample in dict.fromkeys(np.asarray(r.binned.sample).astype(str)):
            states.append(results.state(name, sample) if isinstance(results, RunSet)
                          else ("", sample))
    return sorted(dict.fromkeys(states))


def _check_names(results, config: AnalysisConfig) -> None:
    """Refuse a ``reference`` (each of several) or a ``samples`` entry that names no sample of
    the results, before anything is computed (so the message is not lost after the filters'
    lines)."""
    states = _sample_states(results)
    if states is None:
        return  # nothing to check against (the tables say what they have)
    run_names, sample_names = [s[0] for s in states], [s[1] for s in states]
    for ref in config.references:
        if ref != ALL_REFERENCES:
            resolve_sample(run_names, sample_names, ref, "reference sample")
    for s in config.samples or ():
        resolve_sample(run_names, sample_names, s)


def setting_key_warnings(results, config: AnalysisConfig) -> list[str]:
    """The keys of per-sample settings (``[analysis.fasta]``, ``[analysis.labelling]``,
    ``[analysis.summary]`` tables, ``[analysis.fragments.exchange]``) that name no sample of the
    results, and those of ``[analysis.fragments.labels]`` that name no fragment condition, so
    their values are never used (:func:`hxex.analysis.unknown_setting_keys`): one warning each,
    for ``hxex analyse`` and the window. Empty for results that do not list their samples."""
    from ..analysis import unknown_setting_keys

    states = _sample_states(results)
    if states is None:
        return []
    runs: dict[str, set[str]] = {}
    for run, sample in states:
        if run:
            runs.setdefault(run, set()).add(sample)
    each = results.runs if isinstance(results, RunSet) else {"": results}
    labels = getattr(config.fragments, "labels", None)
    found = ({name: _fragment_conditions(r) for name, r in each.items()}
             if isinstance(labels, Mapping) and labels else {})  # read only when needed
    known = None if not found or any(c is None for c in found.values()) else found
    return unknown_setting_keys(
        config, {s for _, s in states}, runs,
        None if known is None else set().union(*known.values()),
        None if known is None else {n: c for n, c in known.items() if n})


def _fragment_conditions(results) -> set[str] | None:
    """The conditions of the fragment series of ``results`` (empty without fragments); None
    when its read record does not list its series."""
    from ..analysis.fragments import _condition
    from ..io.mzml import SCAN_READERS, mzml_series_targets

    source = results.settings.spectra_source if results.settings is not None else None
    if not source or source.get("reader") not in SCAN_READERS:
        return set()
    if "series" not in source:
        return None
    return {_condition(t) for t in mzml_series_targets(source).values()
            if "fragment" in dict(t.entry.extra)}


def ungrouped_samples(results, config: AnalysisConfig) -> list[str]:
    """The samples of ``results`` in none of ``config``'s groups (``[analysis.groups]``):
    not analysed. Empty without groups, or for results that do not list their samples."""
    states = _sample_states(results)
    if not config.groups or states is None:
        return []
    run_names, sample_names = [s[0] for s in states], [s[1] for s in states]
    grouped = set()
    for group in config.groups.values():
        for name in group.samples:
            try:
                grouped.add(resolve_sample(run_names, sample_names, name))
            except ValueError:
                continue
    return [label(*state) for state in states if tuple(state) not in grouped]


def analysis_references(results, config: AnalysisConfig) -> list[str]:
    """The analyses ``config`` makes, one each, by name: with ``[analysis.groups]`` the groups
    (each group's reference and samples checked against the results first); else the
    references: ``['']`` with none, the one or the several named, or with ``'all'`` every
    sample of the results in the order of ``[analysis] samples`` (else the analysis's own
    order), named as the settings name them (``run:sample`` for one run's sample of several
    runs)."""
    if config.by_group:
        for name in config.groups:
            try:
                _check_names(results, config.with_group(name))
            except ValueError as exc:
                raise ValueError(f"[analysis.groups.{name}] {exc}") from None
        return list(config.groups)
    refs = config.references
    if not refs:
        return [""]
    if ALL_REFERENCES not in refs:
        _check_names(results, config)
        return list(refs)
    if config.samples:
        return list(config.samples)
    states = _sample_states(results)
    if states is None:
        raise ValueError('[analysis] reference = "all": these results do not list their samples; '
                         "name the references")
    return [label(*state) for state in states]


def _sample_styles(up, labels: dict, shown: list, colours) -> dict:
    """Each sample's style for every figure of the analysis (by display label), so a sample
    keeps its colour whichever samples a figure shows, and whichever sample is the reference:
    ``[analysis.colours]`` (a sample's name, ``run:sample``, or a modified state's label) for
    those it names, the defaults for the rest, in the order ``shown`` (``[analysis] samples``'
    order: the first black). A name that is no sample of the analysis is left out with a
    warning."""
    from .coverage import sample_styles

    chosen = {}
    for name, colour in (colours or {}).items():
        if name in shown:
            chosen[name] = colour
            continue
        try:
            state = resolve_sample(up.run, up.sample, name, "sample")
        except ValueError as exc:
            if "several runs" in str(exc):
                raise ValueError(f"[analysis.colours] {exc}") from None
            log.warning("[analysis.colours] %s: no such sample in this analysis; left out",
                        name)
            continue
        chosen[labels[state]] = colour
    return sample_styles(shown, None, chosen)  # not the reference first (owner, 2026-11-04)


def _labelled(up, wanted: list, reference) -> list:
    """``wanted`` without the samples that have no labelled time point in the species table
    ``up`` (controls only, or every labelled spectrum left out), each named in a warning; a
    reference without one is refused."""
    timed = {(str(r), str(s)) for r, s, role in zip(up.run, up.sample, up.role, strict=True)
             if not role}
    labels = display_labels([s[0] for s in wanted], [s[1] for s in wanted])
    if reference is not None and reference not in timed:
        raise ValueError(f"the reference sample {labels[reference]!r} has no labelled time "
                         "point (controls only, or every labelled spectrum left out): set "
                         "[analysis] reference to a sample with labelled time points")
    for s in wanted:
        if s not in timed:
            log.warning("%s has no labelled time points (controls only, or every labelled "
                        "spectrum left out): left out of the analysis", labels[s])
    return [s for s in wanted if s in timed]


def fragment_series_ids(results) -> tuple[set[int], bool]:
    """The series (``data_id``) read from fragment lists (the precursor M read with them
    included), and whether every series is one."""
    from ..io.mzml import SCAN_READERS, mzml_series_targets

    source = results.settings.spectra_source if results.settings is not None else None
    if not source or source.get("reader") not in SCAN_READERS or "series" not in source:
        return set(), False
    targets = mzml_series_targets(source)
    series = {d for d, t in targets.items() if "fragment" in t.entry.extra}
    return series, bool(targets) and len(series) == len(targets)


def parent_set_averages(results, config: AnalysisConfig | None = None) -> dict[tuple, int]:
    """The peptide sets of ``results`` (one run, or a :class:`hxex.analysis.RunSet`) whose
    average comes from K = 2 or more (:func:`hxex.analysis.species.set_average_ks`), as the
    analysis settings ``config`` (its defaults when None) decide them on the peptides alone,
    the fragment series left out as ``hxex analyse`` leaves them: what the fragments follow
    (:func:`hxex.analysis.fragment_uptake` ``averages``). Empty without K = 2 fits or without
    peptides read from MS1 spectra. For the window, which draws the fragments without an
    analysis; ``hxex analyse`` takes the same from its own species table."""
    cfg = config if config is not None else AnalysisConfig()
    runs = results.runs if isinstance(results, RunSet) else {"": results}
    cfg = _fitted_ks(cfg, runs)
    if 2 not in cfg.ks:
        return {}
    split = {name: fragment_series_ids(r) for name, r in runs.items()}
    if all(only for _, only in split.values()):
        return {}
    peptides = {name: r.without_series(split[name][0]) if split[name][0] else r
                for name, r in runs.items()}
    pep = (RunSet(peptides, merge=results.merge) if isinstance(results, RunSet)
           else peptides[""])
    up = species_uptake(pep, ks=cfg.ks, exclude_flagged=cfg.exclude_flagged,
                        filters=cfg.filters, controls=cfg.controls,
                        min_population=cfg.choice_limits.min_population,
                        populations=population_rule(cfg.populations, pep))
    return set_average_ks(up) if len(up) else {}


def _peptide_outputs(results, config: AnalysisConfig, base, up, cancel=None, shared=None,
                     window: dict | None = None):
    """The tables (name -> columns) and figures (stem -> drawing function) of the peptide
    analysis of the species table ``up``; ``shared`` (:class:`hxex.analysis.shared.
    SharedPeptides`) marks the peptides another protein of a sample's vial also has on its
    Woods and butterfly plots."""
    # the samples are states (run, sample); the settings name them by sample (run:sample for
    # one run's), and the figures by their display label
    present = _states(up)
    wanted = []
    for s in config.samples or ():
        try:
            wanted.append(resolve_sample(up.run, up.sample, s))
        except ValueError:
            if s == config.reference or not any(
                    state[1] == s or label(*state) == s
                    for state in (_sample_states(results) or ())):
                raise
            # in the results, but the analysis left every spectrum out (a filter, or
            # shared_sequences = "leave_out"): said, not an error
            log.warning("%s: every spectrum was left out (left_out_spectra.csv says why), so "
                        "it is not in the analysis", s)
    wanted = wanted if config.samples else present
    ref_state = (resolve_sample(up.run, up.sample, config.reference, "reference sample")
                 if config.reference else None)
    if ref_state is None and len(wanted) >= 2:  # (owner, 2026-11-13: easy to miss)
        log.warning("reference needed for comparison plots and tables: hxex set hxex.toml "
                    "analysis.reference %s (or \"all\")", wanted[0][1])
    listed = list(wanted)  # the settings' order, for the figures that compare nothing
    if ref_state is not None:
        wanted = [ref_state] + [s for s in wanted if s != ref_state]
    wanted = _labelled(up, wanted, ref_state)
    pairs = list(zip(up.run.astype(str), up.sample.astype(str), strict=True))
    up = up.select(np.array([p in set(wanted) for p in pairs], dtype=bool))
    sequences = config.sequences(base)
    # residue-level outputs only for a sample whose peptides make one protein (owner,
    # 2026-11-08: pooled unrelated peptides have no residues to resolve)
    level = residue_level_states(up, config.residue_level, sequences=sequences)
    # a pooled sample with candidates is several proteins: its residue-level outputs are those
    # of each form of the pool's minimum set (owner, 2026-11-09), never one map of the mixture
    pools = _pool_forms(results, up)
    pooled = {s for s in level if s[0] in pools}
    forms_on = config.residue_level is not False
    for state, why in level.items():
        if why and config.residue_level == "auto" and state not in pooled:
            log.info("%s: no residue-level outputs (%s); [analysis] residue_level = true makes "
                     "them", label(*state), why)
    if pooled and forms_on:
        log.info("pooled samples (%s): residue-level outputs for each form of the pool "
                 "(pooled_forms.csv), not for the mixture", ", ".join(label(*s) for s in
                                                                         sorted(pooled)))
    on = {state for state, why in level.items() if not why and state not in pooled}
    res_up = up.select(np.array([p in on for p in zip(
        up.run.astype(str), up.sample.astype(str), strict=True)], dtype=bool))
    # K=2 residue values from the peptides whose sets are best described by two populations,
    # with the share of the weight they carry (HISTORY 137)
    # else the bootstrap rule (HISTORY 139)
    gate = config.populations in ("best_set", "population_test")
    residues = (residue_map(res_up, sequences=sequences,
                            weight_exponent=config.weight_exponent,
                            modified=config.modified_peptides,
                            two_population_peptides=gate and 2 in config.ks,
                            population_test=config.populations == "population_test")
                if on else None)
    check_cancel(cancel)
    # modified forms kept apart are states of their own (e.g. 'WT pS12'), after their sample
    state_pairs = ([s for s in _states(residues) if s not in wanted]
                   if residues is not None else [])
    all_states = wanted + state_pairs
    labels = display_labels([s[0] for s in all_states], [s[1] for s in all_states])
    samples = [labels[s] for s in wanted]  # display labels, the reference first
    # the figures that compare nothing keep [analysis] samples' order (the reference where it
    # is listed, first when it is not), so they are the same against every reference (owner)
    in_order = [labels[s] for s in wanted if s not in listed] + [
        labels[s] for s in listed if s in set(wanted)]
    states_shown = [labels[s] for s in state_pairs]
    reference = labels[ref_state] if ref_state is not None else ""
    ref_name = label(*ref_state) if ref_state is not None else ""  # names it for the analyses
    styles = _sample_styles(up, labels, in_order + states_shown, config.colours)
    # each sample's peptides another protein of its vial also has, by display label
    strips: dict[str, set[str]] = {}
    for run, sample, peptide in (shared.shared if shared is not None else ()):
        strips.setdefault(labels.get((run, sample), label(run, sample)), set()).add(peptide)
    # the display labels of the samples with residue-level outputs, in the figures' order
    res_order = [labels[s] for s in wanted if s in on]
    res_order = [x for x in in_order if x in set(res_order)]
    coverage = choice = None
    length = None
    if residues is not None:
        coverage_time = (None if config.coverage_times == UNDEUTERATED
                         else config.coverage_times)
        try:
            coverage = coverage_table(res_up, sequences=sequences, count=config.redundancy,
                                      time=coverage_time)
        except NoPeptideAtTime as exc:
            log.warning("%s: coverage_times = \"all\" is used instead (set [analysis] "
                        "coverage_times to choose the times coverage is judged on)", exc)
            coverage = coverage_table(res_up, sequences=sequences, count=config.redundancy,
                                      time="all")
        choice = (choose_populations(residues, config.choice_limits,
                                     tiers=config.populations == "population_test")
                  if 2 in config.ks else None)
        length = int(residues.residue.max())
    check_cancel(cancel)
    # the per-time figures: every time point (the controls are not times; a control that is
    # also a time point is one)
    times = list(config.times) or sorted({float(t) for t in up.time if np.isfinite(t)})
    scale = _time_scale(results)
    when = {"time_scale": scale}  # the figures label their time by the scale
    ann = config.annotations
    marks = ann.marks()
    tables: dict[str, dict] = {"species_uptake": up.columns()}
    if residues is not None:
        tables["residues"] = residues.columns()
        tables["coverage"] = coverage.columns()
    if choice is not None:
        tables["populations"] = choice.columns()
    if config.filters is not None:  # the spectra [analysis.filters] left out whole, and why
        tables["left_out_spectra"] = left_out_spectra(
            results, config.filters, exclude_flagged=config.exclude_flagged,
            controls=config.controls)
    # the figures take the tables with each state's display label as its sample
    up_d = _display(up, labels)
    residues_d = _display(residues, labels) if residues is not None else None
    coverage_d = _display(coverage, labels) if coverage is not None else None
    choice_d = _display(choice, labels) if choice is not None else None
    shared_measurements(results)  # the same files read twice: warned, never refused
    if isinstance(results, RunSet):
        tables["run_settings"] = compare_settings(results).columns()
        # the identity check compares the runs, so merged samples are looked at run by run
        unmerged = up if not results.merge else species_uptake(
            results.unmerged(), ks=config.ks, exclude_flagged=config.exclude_flagged,
            filters=config.filters, controls=config.controls,
            min_population=config.choice_limits.min_population, populations="best_set")
        tables["run_identity"] = check_identity(unmerged).columns()
    check_cancel(cancel)
    comparisons = {}
    raw_comparisons: dict = {}
    counts_raw = None
    k1_raw = None
    pop_cmp = counts_d = None
    choices_cmp = shared_choices = k2_positions = reg_cmp = composition = None
    k2_tested = False
    if config.reference:
        ref = ref_name
        best = best_sets(up)  # each species' number of populations (best_set_K)
        kw = {"exclude_flagged": config.exclude_flagged, "filters": config.filters,
              "alpha": config.alpha, "samples": [label(*s) for s in wanted],
              "match": config.peptide_match, "controls": config.controls, "best_sets": best,
              "two_population_sets": gate,
              # the averages of sets with two populations far apart (HISTORY 210) or three
              # and more
              "set_averages": set_average_ks(up)}
        comparisons["K=1 fD"] = compare_peptides(results, ref, **kw)
        k1_raw = comparisons["K=1 fD"]
        _say_dissimilar(up, ref, config.peptide_match)
        if 2 in config.ks:
            comparisons["K=2 rank 1 (low D) fD"] = compare_peptides(results, ref, K=2, rank=1,
                                                                    **kw)
            comparisons["K=2 rank 2 (high D) fD"] = compare_peptides(results, ref, K=2, rank=2,
                                                                     **kw)
            comparisons["K=2 rank 1 (low D) population"] = compare_peptides(
                results, ref, K=2, rank=1, quantity="population",
                choice=config.choice_limits, comparisons=list(comparisons.values()), **kw)
        rows = {}
        for title, c in comparisons.items():
            cols = c.columns()
            cols = {"comparison": np.array([title] * len(c)), **cols}
            for name, values in cols.items():
                rows.setdefault(name, []).append(values)
        tables["compare_peptides"] = {name: np.concatenate(v) for name, v in rows.items()}
        check_cancel(cancel)
        if 2 in config.ks and gate:
            test_p = None
            if config.populations == "population_test":
                from ..analysis.set_test import run_tests

                test_p = dict(significance=run_tests(results)[0].config.significance,
                              set_p=set_pvalues(up))
            counts = compare_population_counts(best, ref, samples=kw["samples"],
                                               match=config.peptide_match,
                                               evidence=config.borderline_evidence,
                                               **(test_p or {}))
            tables["compare_population_counts"] = counts.columns()
            counts_raw = counts
            counts_d = _display(counts, labels, reference)
        res_cmp = None
        # the residues compared only where the reference has residue-level outputs
        if residues is not None and ref_state in on:
            # each sample's own values; whether a difference is significant is judged from the
            # peptides both samples measured at that time (owner, 2026-10-31; HISTORY 202), so a
            # peptide only one of them has cannot make one
            crit = comparisons["K=1 fD"].delta_crit
            pairs = paired_residue_maps(
                res_up, ref, match=config.peptide_match, sequences=sequences,
                weight_exponent=config.weight_exponent, modified=config.modified_peptides,
                two_population_peptides=gate and 2 in config.ks,
                population_test=config.populations == "population_test")
            pair_choice = ({s: choose_populations(m, config.choice_limits,
                                                  tiers=config.populations == "population_test")
                            for s, m in pairs.items()} if choice is not None else {})
            # and only where a covering peptide carries it: a safeguard against wrong error bars;
            # the residue test's other calls stay visible as residue_test_only (HISTORY 206)
            nterm = up.nterm_subtract
            res_cmp = gated_by_peptides(judged_on_shared(
                compare_residues(residues, ref, alpha=config.alpha, delta_crit=crit, choice=choice),
                concat_tables([compare_residues(m, ref, alpha=config.alpha, delta_crit=crit,
                                                choice=pair_choice.get(s))
                               for s, m in pairs.items()])), comparisons["K=1 fD"],
                nterm_subtract=nterm, modified=config.modified_peptides)
            tables["compare_residues"] = res_cmp.columns()
            if ann.regions:  # the regions compared from their residues, with the same gate
                reg_cmp = compare_regions(res_cmp, ann, comparisons["K=1 fD"], nterm_subtract=nterm,
                                          modified=config.modified_peptides)
                tables["compare_regions"] = reg_cmp.columns()
            if choice is not None:
                # K = 2 differences between samples are tested only with a bootstrap at K = 2 in
                # every run: without one most residues have no error and the few calls do not
                # reproduce the bootstrapped ones (owner, 2026-10-31; HISTORY 204)
                k2_tested = all(r.bootstraps_every_spectrum(2) for r in (
                    results.runs.values() if isinstance(results, RunSet) else [results]))
                k2_positions, pop_cmp, choices_cmp, shared_choices = _population_comparisons(
                    residues, pairs, choice, pair_choice, ref, comparisons, config, crit=crit,
                    k2_tested=k2_tested, nterm_subtract=nterm, modified=config.modified_peptides)
                if k2_positions is not None:
                    tables["compare_residues_K2"] = _ranked(k2_positions)
                tables["compare_populations"] = _population_columns(pop_cmp, k2_tested)
                if not k2_tested:
                    log.info("K=2 differences between samples (population share, positions) not "
                             "tested: no bootstrap of every spectrum at K=2 ([run.bootstrap] "
                             "ks = [2], then hxex run hxex.toml adds it); "
                             "residue_significance_K2 shows where the number of populations "
                             "differs")
                tables["compare_choices"] = choices_cmp.columns()
            if ann.regions:  # what each region contains: its residues by class on the maps
                parts = {"fD": (res_cmp, True)}
                if k2_tested and k2_positions is not None:
                    parts.update({"low-D position": (k2_positions.get(1), True),
                                  "high-D position": (k2_positions.get(2), True)})
                composition = region_composition(
                    ann, parts, residues=residues, choices=shared_choices,
                    population=pop_cmp if k2_tested else None)
                tables["region_composition"] = composition.columns()
        check_cancel(cancel)
        raw_comparisons = dict(comparisons)  # the forms take them by their own names
        if pooled and 2 in config.ks and gate:  # the forms' K=2 tests need every spectrum
            k2_tested = all(r.bootstraps_every_spectrum(2) for r in (
                results.runs.values() if isinstance(results, RunSet) else [results]))
        comparisons = {title: _display(c, labels, reference) for title, c in comparisons.items()}
        if res_cmp is not None:
            res_cmp = _display(res_cmp, labels, reference)
        if reg_cmp is not None:
            reg_cmp = _display(reg_cmp, labels, reference)
        if composition is not None:
            composition = composition.with_samples(
                [labels.get((str(r), str(s)), label(str(r), str(s))) for r, s in zip(
                    composition.run, composition.sample, strict=True)], reference)
        if choices_cmp is not None:
            choices_cmp = _display(choices_cmp, labels, reference)
            if shared_choices is not None:
                shared_choices = _display(shared_choices, labels, reference)
            pop_cmp = _display(pop_cmp, labels, reference) if k2_tested else None
            if k2_positions is not None:
                k2_positions = {r: _display(c, labels, reference)
                                for r, c in k2_positions.items()}
    protection = prot_cmp = None
    if config.protection:
        check_cancel(cancel)
        if scale == "order":
            raise ValueError("[analysis] protection needs real labelling times, and [input] "
                             "time_scale = \"order\" says the times only order the points")
        from ..analysis.protection import (
            compare_protection,
            peptide_protection,
        )

        protection, by_time = peptide_protection(up, config.labelling, sequences=sequences,
                                                 exclude_times=(), alpha=config.alpha)
        tables["protection"] = protection.columns()
        tables["protection_by_time"] = by_time.columns()
        if config.reference:
            prot_cmp = compare_protection(protection, ref_name, alpha=config.alpha,
                                          match=config.peptide_match)
            tables["compare_protection"] = prot_cmp.columns()
            prot_cmp = _display(prot_cmp, labels, reference)
        protection = _display(protection, labels)
    regions = None
    if ann.regions and residues is not None:
        regions = region_summary(residues, ann)
        tables["regions"] = _columns(regions)
        regions = _display(regions, labels)
    runs_read = results.runs.values() if isinstance(results, RunSet) else [results]
    booted = all(r.bootstrap is not None or r.bootstrap_by_k for r in runs_read)
    pooled_order = [s for s in in_order if any(labels[p] == s for p in pooled)]
    # the forms pages and the head-to-head pages share one y axis (owner, 2026-11-09): up to
    # the highest residue or peptide fD with its error (errors of max_fD_se or more left out)
    on_pooled = np.array([(str(u), str(s)) in pooled for u, s in zip(up.run, up.sample,
                                                                       strict=True)], dtype=bool)
    peptide_top = (_highest(up_d.select(on_pooled & (up.role == "")), times,
                            config.choice_limits.max_fD_se)
                   if pooled and config.head_to_head is not False else None)
    form_jobs, form_top = (_pooled_form_outputs(
        pools, up, pooled, tables, config, labels=labels, styles=styles, order=pooled_order,
        ref_state=ref_state, k1=k1_raw, times=times, scale=scale, floor=peptide_top,
        comparisons=raw_comparisons, k2_tested=k2_tested, booted=booted, marks=marks,
        counts=counts_raw, window=window)
        if pooled and forms_on else ([], peptide_top))
    if pooled:  # a coverage map per form of the pool: peptide-level, whatever residue_level
        form_jobs += _pooled_coverage_jobs(pools, up, pooled, config, labels=labels,
                                           order=pooled_order, times=times, scale=scale)
    if pooled and config.head_to_head is not False:
        form_jobs += _head_to_head_outputs(
            results, pools, up, up_d, pooled, tables, config, labels=labels, styles=styles,
            order=pooled_order, times=times, scale=scale, top=form_top)
    check_cancel(cancel)  # the tables made: the figures planned next
    up, residues, coverage, choice = up_d, residues_d, coverage_d, choice_d
    states = states_shown

    jobs = []  # (file stem, function drawing the figure)
    page = config.page_size
    per_row = max(1, int((page[0] - 0.8) // COVERAGE_CELL[0]))
    per_page = per_row * max(1, int(page[1] // COVERAGE_CELL[1]))
    # coverage: peptide-level, so every sample (owner, 2026-11-09), but a pooled sample, whose
    # peptides belong to several proteins: those get a map per form (pooled_coverage)
    pooled_shown = {labels[s] for s in pooled}
    for s in [x for x in in_order if x not in pooled_shown]:
        # the undeuterated control, then the times, wrapped and paged
        points = (["UN"] if up.where(sample=s, role=UNDEUT).any() else []) + list(times)
        for n, chunk in enumerate(_pages(points, per_page)):
            jobs.append((_page_stem(f"coverage_{s}", n), lambda s=s, chunk=chunk: coverage_figure(
                up, samples=[s], times=[t for t in chunk if t != "UN"], length=length,
                columns=per_row, undeuterated="UN" in chunk, cell=COVERAGE_CELL, **when)))
    if coverage is not None:
        jobs.append(("redundancy_resolution", lambda: plot_redundancy_resolution(
            coverage, samples=res_order, marks=marks, styles=styles)))
    for s in (res_order + states if residues is not None else []):
        for t in times:
            when_ = _time_label(t, scale)
            if choice is not None and choice.where(sample=s, time=t).any():
                jobs.append((f"choice_{s}_{when_}", lambda s=s, t=t: plot_population_choice(
                    choice, s, t, marks=marks, length=length, bootstrap=booted, **when)))
            elif residues.where(sample=s, time=t).any():
                jobs.append((f"profile_{s}_{when_}", lambda s=s, t=t: plot_residue_profile(
                    residues, s, t, marks=marks, length=length, bootstrap=booted, **when)))
    # the bands: +-delta_crit / 2 of the peptide comparisons (one value for every pair of
    # samples), so two samples' bands part where they differ by more (owner); without a
    # reference, +-1 standard error
    k1_crit = comparisons["K=1 fD"].delta_crit if "K=1 fD" in comparisons else None
    # every sample's fD by residue on one axis, none a reference (owner), one y axis for every
    # time so the figures compare (owner, 2026-11-04)
    k1 = (residues.where(K=1, rank=1) & np.isin(residues.time, list(times))
          if residues is not None else np.zeros(0, dtype=bool))
    k1 &= np.isfinite(residues.fD) if residues is not None else k1
    highest = (float(np.max(residues.fD[k1] + np.nan_to_num(residues.fD_se[k1])))
               if k1.any() else None)
    for t in (times if residues is not None else []):
        with_values = [s for s in res_order + states
                       if residues.where(sample=s, time=t, K=1, rank=1).any()]
        if with_values:
            jobs.append((f"residues_all_{_time_label(t, scale)}",
                         lambda t=t, w=with_values: plot_residue_samples(
                             residues, w, t, styles=styles, annotations=ann, length=length,
                             top=highest, delta_crit=k1_crit, **when)))
    if (config.populations == "population_test" and residues is not None
            and (residues.population_tier != "").any()):
        tiered = (residues.K == 1) & (residues.population_tier != "")
        points = [np.nan] + sorted({float(t) for t in residues.time[tiered]
                                    if np.isfinite(t)})  # NaN: the controls' rows
        for n, chunk in enumerate(_map_pages(config.page_size, points,
                                             len(res_order + states), 2.2)):
            jobs.append((_page_stem("population_tiers", n), lambda chunk=chunk:
                         plot_population_tiers(residues, res_order + states, length=length,
                                               times=chunk, **when)))
    if config.reference:
        others = [s for s in samples if s != reference]
        # the residue comparisons: the samples with residue-level outputs, and the states,
        # against a reference that has them
        residue_others = ([s for s in others if s in set(res_order)] + states
                          if res_cmp is not None else [])
        # the Woods plot: page 1, K=1 and where the number of populations differs; page 2,
        # the K=2 comparisons (made only where both have two populations), the population in
        # fD units: its difference times the separation, judged by the K=1 delta_crit
        # (HISTORY 135, 137), drawn as the high-D share so that above zero (red) is more D,
        # as on the fD panels (HISTORY 221)
        short = {"K=2 rank 1 (low D) fD": "K=2 low-D fD", "K=2 rank 2 (high D) fD":
                 "K=2 high-D fD", "K=2 rank 1 (low D) population": "K=2 high-D population"}
        k2_stack = [(short.get(title, title), c.scaled_by_separation().as_high_share())
                    for title, c in comparisons.items() if title != "K=1 fD"]
        # the population first, then the positions: the order of the K=2 significance map
        k2_stack.sort(key=lambda panel: not panel[0].endswith("population"))
        for t in times:
            when_ = _time_label(t, scale)
            only = choice if config.overlay_two_only else None
            shown = [s for s in residue_others
                     if _has_overlay(residues, s, t, config.overlay, only)]
            per_page = int(config.page_size[1] // OVERLAY_PANEL)  # samples on a page
            if shown and _has_overlay(residues, reference, t, config.overlay, only):
                for n, part in enumerate(_pages(shown, per_page)):
                    jobs.append((_page_stem(f"overlay_residues_{when_}", n),
                                 lambda t=t, part=part, only=only: residue_overlay_figure(
                                     residues, reference, part, t, show=config.overlay,
                                     choice=only, annotations=ann, length=length,
                                     styles=styles, **when)))
            # the populations, drawn as the K=2 values are: each sample where it keeps two; the
            # high-D share, as the Woods plot draws it (above = more D; owner, 2026-11-02)
            ref_pop = choice is not None and _has_overlay(residues, reference, t, ("pop_high",),
                                                          choice)
            with_pop = [s for s in residue_others if choice is not None and (
                ref_pop or _has_overlay(residues, s, t, ("pop_high",), choice))]
            for n, part in enumerate(_pages(with_pop, per_page) if with_pop else []):
                jobs.append((_page_stem(f"overlay_populations_{when_}", n),
                             lambda t=t, part=part: residue_overlay_figure(
                                 residues, reference, part, t, show=("pop_high",),
                                 choice=choice, annotations=ann, length=length, styles=styles,
                                 **when)))
            for s in (o for o in others if o in residue_others):  # Woods: on the residues
                k1_rows = comparisons["K=1 fD"].where(sample=s, time=t).any()
                if k1_rows and counts_d is not None:
                    jobs.append((f"woods_{s}_{when_}", lambda s=s, t=t: woods_populations_figure(
                        comparisons["K=1 fD"], counts_d, s, t, annotations=ann,
                        length=length, shared=strips.get(s), **when)))
                elif k1_rows:
                    jobs.append((f"woods_{s}_{when_}", lambda s=s, t=t: woods_figure(
                        [("K=1 fD", comparisons["K=1 fD"])], s, t, annotations=ann,
                        length=length, shared=strips.get(s), **when)))
                if k2_stack and all(c.where(sample=s, time=t).any() for _, c in k2_stack):
                    jobs.append((f"woods_K2_{s}_{when_}", lambda s=s, t=t: woods_figure(
                        k2_stack, s, t, annotations=ann, length=length, shared=strips.get(s),
                        note=("compared where both samples have two populations" if gate
                              else "every K=2 description compared"), **when)))
        if window is not None:  # each compared sample alone against the reference
            _compared_sample_jobs(window.setdefault("compared", {}), residues, res_cmp,
                                  reference, residue_others, choice, config, times=times,
                                  scale=scale, styles=styles, length=length, annotations=ann)
        # which residues differ from the reference, judged on the shared peptides (HISTORY 203)
        compared = [s for s in residue_others if res_cmp.where(sample=s).any()]
        if compared:
            map_times = sorted({float(t) for t in res_cmp.time[res_cmp.where(sample=compared)]})
            for n, chunk in enumerate(_map_pages(config.page_size, map_times, len(compared),
                                                 2.4)):
                jobs.append((_page_stem("residue_significance", n),
                             lambda compared=compared, chunk=chunk: plot_residue_significance(
                                 res_cmp, compared, length=length, times=chunk, **when)))
        if reg_cmp is not None and len(reg_cmp):
            in_regions = [s for s in residue_others if reg_cmp.where(sample=s).any()]
            region_times = sorted({float(t) for t in reg_cmp.time[reg_cmp.where(
                sample=in_regions)]})
            for n, chunk in enumerate(_map_pages(config.page_size, region_times,
                                                 len(in_regions), 2.8)):
                jobs.append((_page_stem("region_significance", n),
                             lambda in_regions=in_regions, chunk=chunk: plot_region_significance(
                                 reg_cmp, in_regions, times=chunk, composition=composition,
                                 **when)))
        if composition is not None and composition.where(quantity="fD").any():
            in_regions = [s for s in residue_others
                          if composition.where(sample=s, quantity="fD").any()]
            region_times = sorted({float(t) for t in composition.time[composition.where(
                sample=in_regions, quantity="fD")]})
            for n, chunk in enumerate(_map_pages(config.page_size, region_times,
                                                 len(in_regions), 2.8)):
                jobs.append((_page_stem("region_composition", n),
                             lambda in_regions=in_regions, chunk=chunk: plot_region_composition(
                                 composition, in_regions, times=chunk, **when)))
            k2_parts = ("populations", "low-D position", "high-D position")
            for s in residue_others:  # one figure per sample, as residue_significance_K2
                mine = composition.where(sample=s, quantity=list(k2_parts))
                if not mine.any():
                    continue
                shown = [q for q in k2_parts if composition.where(sample=s, quantity=q).any()]
                k2_times = sorted({float(t) for t in composition.time[mine]})
                for n, chunk in enumerate(_map_pages(config.page_size, k2_times, len(shown),
                                                     2.8 + MAP_ROW * len(shown))):
                    jobs.append((_page_stem(f"region_composition_K2_{s}", n),
                                 lambda s=s, shown=shown, chunk=chunk: plot_region_composition(
                                     composition, [s], quantities=shown, times=chunk, **when)))
        with_two = [s for s in residue_others
                    if shared_choices is not None and shared_choices.where(sample=s).any()]
        positions = k2_positions or {}
        sections = 1 + sum(positions.get(r) is not None and len(positions[r]) > 0
                           for r in (1, 2))
        for s in with_two:  # one figure per sample: five samples on one page overwhelm (owner)
            k2_times = sorted({float(t) for t in shared_choices.time[
                shared_choices.where(sample=s)]})
            for n, chunk in enumerate(_map_pages(config.page_size, k2_times, sections,
                                                 2.4 + MAP_ROW * sections)):
                jobs.append((_page_stem(f"residue_significance_K2_{s}", n),
                             lambda s=s, positions=positions, chunk=chunk:
                             plot_residue_significance_k2(
                                 shared_choices, pop_cmp, positions.get(1), positions.get(2),
                                 [s], length=length, blocks=res_cmp, own_choices=choices_cmp,
                                 times=chunk, **when)))
        k1 = comparisons["K=1 fD"]
        drawn = list(times)
        for s in (o for o in others if o not in pooled_shown):  # a pool's: per form
            if drawn and k1.where(sample=s, time=drawn).any():
                jobs.append((f"butterfly_{s}", lambda s=s: plot_butterfly(
                    k1, s, times=[t for t in drawn if k1.where(sample=s, time=t).any()],
                    shared=strips.get(s), **when)))
    if protection is not None:
        for s in in_order:
            if protection.where(sample=s).any():
                jobs.append((f"protection_{s}", lambda s=s: protection_figure(
                    protection, s, length=length)))
    if prot_cmp is not None:
        for s in samples:
            if prot_cmp.where(sample=s).any():
                jobs.append((f"protection_difference_{s}", lambda s=s:
                             protection_difference_figure(prot_cmp, s, length=length)))
    if regions is not None:
        for t in times:
            if (regions.time == t).any():
                jobs.append((f"regions_{_time_label(t, scale)}", lambda t=t: plot_region_bars(
                    regions, t, samples=in_order, styles=styles, **when)))
    if window is not None:
        window["samples"] = [x for x in in_order if x not in pooled_shown] + list(states)
        window["reference"] = reference
        _single_sample_jobs(window.setdefault("single", {}), residues, coverage, regions,
                            res_order + states, in_order, config, times=times, scale=scale,
                            styles=styles, length=length, top=highest, marks=marks)
    jobs.extend(form_jobs)
    check_cancel(cancel)
    # the HDX data summary table of Masson et al. 2019, one column per sample (the reference
    # first): from the tables above and [analysis.summary]
    tables["summary"] = dataset_summary(
        results, up, wanted, labels, config=config, sequences=sequences, tables=tables,
        time_scale=scale, set_averages=set_average_ks(up))
    return tables, jobs


def _single_sample_jobs(single: dict, residues, coverage, regions, on_residues: list,
                        samples: list, config: AnalysisConfig, *, times, scale: str, styles,
                        length, top, marks) -> None:
    """The figures the window draws for one sample alone (owner, 2026-11-22: its "Single
    samples" branch), added to ``single`` (sample -> ``(stem, draw)``): the residue fD of the
    every-sample figure with this sample's line only (the same y axis, its own +-1 standard
    error), its redundancy and resolution, its rows of the population tiers, and its region
    bars. ``hxex analyse`` writes none of them (the window's own; files of one sample are the
    report's scope, PLAN report step 2)."""
    when = {"time_scale": scale}
    tiered = (np.zeros(0, dtype=bool) if residues is None else
              (residues.K == 1) & (residues.population_tier != ""))
    for s in on_residues:
        mine = single.setdefault(s, [])
        for t in times:
            if residues is not None and residues.where(sample=s, time=t, K=1, rank=1).any():
                mine.append((f"residues_all_{s}_{_time_label(t, scale)}",
                             lambda s=s, t=t: plot_residue_samples(
                                 residues, [s], t, styles=styles,
                                 annotations=config.annotations, length=length, top=top,
                                 **when)))
        if coverage is not None and (np.asarray(coverage.sample) == s).any():
            mine.append((f"redundancy_resolution_{s}", lambda s=s: plot_redundancy_resolution(
                coverage, samples=[s], marks=marks, styles=styles)))
        mine_tiered = tiered & (residues.sample == s) if len(tiered) else tiered
        if config.populations == "population_test" and mine_tiered.any():
            points = [np.nan] + sorted({float(t) for t in residues.time[mine_tiered]
                                        if np.isfinite(t)})
            for n, chunk in enumerate(_map_pages(config.page_size, points, 1, 2.2)):
                mine.append((_page_stem(f"population_tiers_{s}", n), lambda s=s, chunk=chunk:
                             plot_population_tiers(residues, [s], length=length, times=chunk,
                                                   **when)))
    for s in (samples if regions is not None else []):
        mine = single.setdefault(s, [])
        for t in times:
            if ((regions.time == t) & (np.asarray(regions.sample) == s)).any():
                mine.append((f"regions_{s}_{_time_label(t, scale)}", lambda s=s, t=t:
                             plot_region_bars(regions, t, samples=[s], styles=styles, **when)))


def _say_dissimilar(up, reference: str, match: str) -> None:
    """A warning naming the samples whose peptides over a range the ``reference`` also has are
    another protein's (more than a third of positions differ): left unpaired by ``'similar'``
    (``peptide_match = "auto"``), compared by position under ``'range'`` (set by hand)."""
    if match not in ("similar", "range"):
        return
    from ..analysis.compare import dissimilar_ranges

    found = dissimilar_ranges(up, reference)
    if not found:
        return
    counts = ", ".join(f"{s} {len(r)}" for s, r in found.items())
    start, end, a, b = next(iter(found.values()))[0]
    example = f"e.g. {start}-{end} {a} / {b}"
    if match == "similar":
        log.warning("peptides of other proteins than the reference %s's are not compared at "
                    "the same residues (more than a third of positions differ; %s): ranges "
                    "left out per sample: %s. [analysis] peptide_match = \"range\" compares "
                    "them by position", reference, example, counts)
    else:
        log.warning("[analysis] peptide_match = \"range\" compares peptides of other "
                    "proteins than the reference %s's by position (more than a third of "
                    "positions differ; %s): ranges per sample: %s", reference, example, counts)


def _compared_sample_jobs(compared: dict, residues, res_cmp, reference: str, others: list,
                          choice, config: AnalysisConfig, *, times, scale: str, styles, length,
                          annotations) -> None:
    """The comparison figures the window draws for each compared sample alone (owner,
    2026-11-23), added to ``compared`` (sample -> ``(stem, draw)``): its panel of the residue fD
    and population overlays, its rows of the residue significance map, and the population
    tiers of the reference and that sample. ``hxex analyse`` writes none of them (it writes the
    figures of every sample; files of one sample are the report's scope, PLAN report step 2).
    """
    when = {"time_scale": scale}
    only = choice if config.overlay_two_only else None
    tiered = (np.zeros(0, dtype=bool) if residues is None or config.populations
              != "population_test" else (residues.K == 1) & (residues.population_tier != ""))
    for s in others:
        mine = compared.setdefault(s, [])
        for t in times:
            when_ = _time_label(t, scale)
            if (_has_overlay(residues, s, t, config.overlay, only)
                    and _has_overlay(residues, reference, t, config.overlay, only)):
                mine.append((f"overlay_residues_{s}_{when_}", lambda s=s, t=t:
                             residue_overlay_figure(
                                 residues, reference, [s], t, show=config.overlay, choice=only,
                                 annotations=annotations, length=length, styles=styles,
                                 **when)))
            if choice is not None and (
                    _has_overlay(residues, reference, t, ("pop_high",), choice)
                    or _has_overlay(residues, s, t, ("pop_high",), choice)):
                mine.append((f"overlay_populations_{s}_{when_}", lambda s=s, t=t:
                             residue_overlay_figure(
                                 residues, reference, [s], t, show=("pop_high",),
                                 choice=choice, annotations=annotations, length=length,
                                 styles=styles, **when)))
        if res_cmp is not None and res_cmp.where(sample=s).any():
            map_times = sorted({float(t) for t in res_cmp.time[res_cmp.where(sample=s)]})
            for n, chunk in enumerate(_map_pages(config.page_size, map_times, 1, 2.4)):
                mine.append((_page_stem(f"residue_significance_{s}", n),
                             lambda s=s, chunk=chunk: plot_residue_significance(
                                 res_cmp, [s], length=length, times=chunk, **when)))
        pair = [reference, s]
        both = tiered & np.isin(residues.sample, pair) if len(tiered) else tiered
        if both.any() and (tiered & (residues.sample == s)).any():
            points = [np.nan] + sorted({float(t) for t in residues.time[both]
                                        if np.isfinite(t)})
            for n, chunk in enumerate(_map_pages(config.page_size, points, 2, 2.2)):
                mine.append((_page_stem(f"population_tiers_{reference}_{s}", n),
                             lambda pair=pair, chunk=chunk: plot_population_tiers(
                                 residues, pair, length=length, times=chunk, **when)))


def _population_comparisons(residues, pairs: dict, choice, pair_choice: dict, ref: str,
                            comparisons: dict, config: AnalysisConfig, *, crit: float,
                            k2_tested: bool, nterm_subtract: int, modified: str):
    """The K = 2 comparisons of ``residues`` (with its population ``choice``) against the
    sample ``ref``, judged on the peptides both measured (``pairs``, their maps;
    ``pair_choice``, their choices) and gated by the peptide ``comparisons`` (title ->
    :class:`hxex.analysis.PeptideComparison`, the K = 1 and K = 2 ones): the two positions
    (rank -> comparison; None without a bootstrap of every spectrum at K = 2, ``k2_tested``),
    the population share, the choices and the choices on the shared peptides. Returns
    ``(positions, populations, choices, shared_choices)``."""
    k2_positions = None
    if k2_tested:  # the two positions, each with its own K=2 threshold
        k2_positions = {}
        for rank, title in ((1, "K=2 rank 1 (low D) fD"), (2, "K=2 rank 2 (high D) fD")):
            k2_crit = comparisons[title].delta_crit
            k2_positions[rank] = gated_by_peptides(judged_on_shared(
                compare_residues(residues, ref, K=2, rank=rank, alpha=config.alpha,
                                 delta_crit=k2_crit, choice=choice),
                concat_tables([compare_residues(m, ref, K=2, rank=rank, alpha=config.alpha,
                                                delta_crit=k2_crit, choice=pair_choice[s])
                               for s, m in pairs.items()])), comparisons[title],
                nterm_subtract=nterm_subtract, modified=modified)
    # where the map shows no position difference the states are the same, and the
    # populations are compared on positions shared by both samples (HISTORY 281)
    shown = list(k2_positions.values()) if k2_positions is not None else None
    pop_cmp = judged_on_shared(  # the K=1 threshold, divided by each separation
        compare_populations(choice, ref, alpha=config.alpha, delta_crit=crit, positions=shown),
        concat_tables([compare_populations(pair_choice[s], ref, alpha=config.alpha,
                                           delta_crit=crit, positions=shown) for s in pairs]))
    if k2_tested:
        pop_cmp = gated_by_peptides(pop_cmp, comparisons["K=2 rank 1 (low D) population"],
                                    nterm_subtract=nterm_subtract, modified=modified)
    choices_cmp = compare_choices(choice, ref)
    # the K = 2 map decides one or two on the shared peptides too, as its test does
    shared_choices = concat_tables([compare_choices(pair_choice[s], ref) for s in pairs])
    return k2_positions, pop_cmp, choices_cmp, shared_choices


def _population_columns(pop_cmp, k2_tested: bool) -> dict:
    """The ``compare_populations`` table of ``pop_cmp``: without a bootstrap of every
    spectrum at K = 2 the same columns as the tested case, the test's empty (HISTORY 204)."""
    cols = pop_cmp.columns()
    if not k2_tested:
        cols["z"] = np.full(len(pop_cmp), np.nan)
        cols["significant"] = np.full(len(pop_cmp), np.nan, dtype=object)
        cols["peptide_support"] = np.full(len(pop_cmp), np.nan)
        cols["residue_test_only"] = np.full(len(pop_cmp), np.nan, dtype=object)
    return cols


def _pool_forms(results, up) -> dict:
    """The minimum set of every pooled run with candidates (``[input] pooled_fasta``) whose
    samples are in ``up``: run -> :class:`hxex.analysis.pooled.PooledForms`, from the peptides
    of all its samples."""
    from ..analysis.pooled import pooled_forms
    from ..io.pooled import CANDIDATES_RECORD

    runs = results.runs if isinstance(results, RunSet) else {"": results}
    out = {}
    pep = up.kind == "peptide"
    for name, r in runs.items():
        settings = getattr(r, "settings", None)
        record = ((settings.spectra_source or {}).get(CANDIDATES_RECORD)
                  if settings is not None else None)
        rows = np.flatnonzero(pep & (up.run.astype(str) == name))
        if not record or not len(rows):
            continue
        keys = list(zip(up.peptide[rows].astype(str), up.start[rows].astype(int),
                        up.end[rows].astype(int), up.modification[rows].astype(str),
                        strict=True))
        forms = pooled_forms(keys, record, run=name, registry=settings.registry)
        if forms.alternatives:
            log.warning("%s: the pool's minimum set is not unique (also: %s); the forms of the "
                        "first are used", label(name, "") or "the run",
                        "; ".join(", ".join(a) for a in forms.alternatives))
        if not forms.exact:
            log.warning("%s: too many candidates to search every minimum set; the set was "
                        "found one form at a time and may not be the smallest",
                        label(name, "") or "the run")
        out[name] = (forms, record, settings.registry)
    return out


def _joined(first: dict | None, second: dict) -> dict:
    """Two tables' columns one after the other (a column one lacks: empty there)."""
    if not first:
        return second
    n1, n2 = len(next(iter(first.values()))), len(next(iter(second.values())))
    out = {}
    for name in dict.fromkeys([*first, *second]):
        a = first.get(name, np.full(n1, np.nan, dtype=object))
        b = second.get(name, np.full(n2, np.nan, dtype=object))
        out[name] = np.concatenate([np.asarray(a, dtype=object) if a.dtype != b.dtype else a,
                                    np.asarray(b, dtype=object) if a.dtype != b.dtype else b])
    return out


def _highest(table, times, max_se: float) -> float | None:
    """The highest K=1 fD plus its error of ``table`` (a species table or a residue map) at
    ``times``; None without any. A value whose error is ``max_se`` or more counts by its fD
    alone (owner, 2026-11-10): it stays on the axis, but its error bar does not stretch every
    panel (one fD of 1.2 with an error of 1.0 had set the top to 2.3)."""
    k1 = ((table.K == 1) & (table.rank == 1) & np.isfinite(table.fD)
          & np.isin(table.time, list(times)))
    if not k1.any():
        return None
    se = np.nan_to_num(table.fD_se[k1])
    return float(np.max(table.fD[k1] + np.where(se < max_se, se, 0.0)))


def _pooled_form_outputs(pools: dict, up, pooled: set, tables: dict, config: AnalysisConfig, *,
                         labels: dict, styles: dict, order: list, ref_state, k1, times,
                         scale: str, floor: float | None = None, comparisons: dict | None = None,
                         k2_tested: bool = False, booted: bool = False,
                         marks=(), counts=None,
                         window: dict | None = None) -> tuple[list, float | None]:
    """The residue-level outputs of the pooled samples (owner, 2026-11-09): the forms of each
    pool's minimum set (``pooled_forms`` table), each form's residue values (rows of the
    ``residues`` table, the sample named ``'<sample> <form>'``), each form compared with the
    same form of the reference (rows of ``compare_residues``: judged on the peptides both
    measured, then gated by the peptide comparison of the form's peptides), and one figure
    page per class of forms and time (:func:`hxex.report.pooled.plot_pooled_forms`). With
    K = 2 (owner, 2026-11-10, provisional): each form's population choice (rows of
    ``populations``), its residue profile with the choice per sample and time, the population
    tiers per class, and against the same form of the reference the K = 2 comparisons
    (``compare_choices``, ``compare_populations``, ``compare_residues_K2`` rows; the
    population overlay and the K = 2 significance map), every page marked provisional and the
    residues of the form's own peptides marked; ``comparisons``: the peptide comparisons by
    title (K = 1 and K = 2), ``k2_tested``: whether every spectrum has a bootstrap at K = 2.
    Adds the tables to ``tables``; returns the figure jobs and the top of their y axis (the
    head-to-head figure shares it)."""
    from ..analysis.pooled import form_class, form_comparison, form_sequences, form_uptake
    from .pooled import FORM_PANEL, name_forms, own_spans, plot_pooled_forms

    forms = {run: f for run, (f, _, _) in pools.items()}
    rows = np.array([(str(u), str(s)) in pooled for u, s in zip(up.run, up.sample,
                                                                  strict=True)], dtype=bool)
    fu, base = form_uptake(up.select(rows & (up.kind == "peptide")), forms)
    sequences: dict[str, str] = {}
    for f, record, registry in pools.values():
        sequences.update(form_sequences(f, record, base, registry))
    gate = config.populations in ("best_set", "population_test")
    rm = residue_map(fu, sequences=sequences or None, weight_exponent=config.weight_exponent,
                     modified="combined", two_population_peptides=gate and 2 in config.ks,
                     population_test=config.populations == "population_test")
    tables["pooled_forms"] = _joined(None, {})
    for f, _, _ in pools.values():
        tables["pooled_forms"] = _joined(tables["pooled_forms"], f.columns())
    tables["residues"] = _joined(tables.get("residues"), rm.columns())
    tiers = config.populations == "population_test"
    choice = (choose_populations(rm, config.choice_limits, tiers=tiers)
              if 2 in config.ks and len(rm) else None)
    if choice is not None:
        tables["populations"] = _joined(tables.get("populations"), choice.columns())
    # the display label of each form state: its sample's, then the form
    form_labels = {state: f"{labels.get((state[0], s), label(state[0], s))} "
                          f"{state[1][len(s) + 1:]}" for state, s in base.items()}
    k2_found = {}
    k1_found: dict = {}  # form -> (the reference form's label, its K=1 residue comparison)
    k1_forms = k2_forms = None
    if k1 is not None and ref_state in pooled:
        crit = k1.delta_crit
        k1_forms = form_comparison(k1, forms)
        nterm = up.nterm_subtract
        found = []
        # the K=2 peptide comparisons, each form's rows (only with the population choice)
        k2_forms = ({title: form_comparison(c, forms) for title, c in (comparisons or {}).items()}
                    if choice is not None and len(comparisons or {}) > 1 else {})
        ref_forms = forms[ref_state[0]].forms
        for f in ref_forms:
            ref_f = (ref_state[0], f"{ref_state[1]} {f.name}")
            mine = [s for s in base if s[1][len(base[s]) + 1:] == f.name]
            if ref_f not in mine or len(mine) < 2:
                continue
            keep = np.array([(str(u), str(s)) in set(mine) for u, s in zip(fu.run, fu.sample,
                                                                            strict=True)])
            fu_f = fu.select(keep)
            in_map = np.array([(str(u), str(s)) in set(mine) for u, s in zip(rm.run, rm.sample,
                                                                              strict=True)])
            rm_f = dataclasses.replace(rm, **{x.name: getattr(rm, x.name)[in_map]
                                              for x in fields(rm)})
            name = label(*ref_f)
            pairs = paired_residue_maps(
                fu_f, name, match="sequence", modified="combined", sequences=sequences or None,
                weight_exponent=config.weight_exponent,
                two_population_peptides=gate and 2 in config.ks,
                population_test=config.populations == "population_test")
            choice_f = (choose_populations(rm_f, config.choice_limits, tiers=tiers)
                        if choice is not None else None)
            pair_choice = ({x: choose_populations(m, config.choice_limits, tiers=tiers)
                            for x, m in pairs.items()} if choice is not None else {})
            res_f = gated_by_peptides(judged_on_shared(
                compare_residues(rm_f, name, alpha=config.alpha, delta_crit=crit,
                                 choice=choice_f),
                concat_tables([compare_residues(m, name, alpha=config.alpha, delta_crit=crit,
                                                choice=pair_choice.get(x))
                               for x, m in pairs.items()])), k1_forms, nterm_subtract=nterm,
                modified="combined")
            found.append(res_f)
            k1_found[f.name] = (form_labels[ref_f], res_f)
            if choice_f is not None and k2_forms:
                k2_found[f.name] = (form_labels[ref_f], res_f, *_population_comparisons(
                    rm_f, pairs, choice_f, pair_choice, name, k2_forms, config, crit=crit,
                    k2_tested=k2_tested, nterm_subtract=nterm, modified="combined"))
        if found:
            tables["compare_residues"] = _joined(tables.get("compare_residues"),
                                                 concat_tables(found).columns())
        k2_tables = list(k2_found.values())
        if any(t[2] is not None for t in k2_tables):
            tables["compare_residues_K2"] = _joined(tables.get("compare_residues_K2"), _ranked({
                r: concat_tables([t[2][r] for t in k2_tables if t[2] is not None])
                for r in (1, 2)}))
        if k2_tables:
            tables["compare_populations"] = _joined(
                tables.get("compare_populations"),
                _population_columns(concat_tables([t[3] for t in k2_tables]), k2_tested))
            tables["compare_choices"] = _joined(tables.get("compare_choices"),
                                                concat_tables([t[4] for t in k2_tables]).columns())
    # the figures: one page per class of forms (forms of no single class last) and time
    shown = _display(rm, form_labels)
    tops = [x for x in (_highest(shown, times, config.choice_limits.max_fD_se), floor)
            if x is not None]
    top = max(tops) if tops else None
    first, record, registry = next(iter(pools.values()))
    groups: dict[str, list] = {}
    for f in first.forms:
        groups.setdefault(form_class(f, record), []).append(f)
    groups = dict(sorted(groups.items(), key=lambda g: (g[0] == "", g[0])))
    per_page = max(1, int((config.page_size[1] - 0.7) // FORM_PANEL))
    crit = k1.delta_crit if k1 is not None else None
    jobs = []
    for t in times:
        when_ = _time_label(t, scale)
        for cls, members in groups.items():
            with_values = [f for f in members if any(
                shown.where(sample=f"{s} {f.name}", time=t, K=1, rank=1).any() for s in order)]
            for n, part in enumerate(_pages(with_values, per_page)):
                stem = _page_stem(f"pooled_forms_{_stem(cls or 'other')}_{when_}", n)
                jobs.append((stem, lambda t=t, part=part: plot_pooled_forms(
                    shown, part, order, t, styles=styles, nterm_subtract=up.nterm_subtract,
                    top=top, delta_crit=crit, time_scale=scale, registry=registry)))
    if k1_found:
        jobs += _form_comparison_jobs(
            k1_found, k1_forms, k2_forms or {}, counts, forms, form_labels, config,
            order=order, times=times, scale=scale, gate=gate,
            own={f.name: set(f.own) for f in first.forms})
    # redundancy and resolution, one figure per form (every sample a row)
    coverage_time = None if config.coverage_times == UNDEUTERATED else config.coverage_times
    try:
        form_coverage = coverage_table(fu, sequences=sequences or None, count=config.redundancy,
                                       time=coverage_time)
    except NoPeptideAtTime:
        form_coverage = coverage_table(fu, sequences=sequences or None, count=config.redundancy,
                                       time="all")
    form_coverage_d = _display(form_coverage, form_labels)
    for f in first.forms:
        states_f = [f"{s} {f.name}" for s in order
                    if (form_coverage_d.sample == f"{s} {f.name}").any()]
        if states_f:
            jobs.append((f"redundancy_resolution_{_stem(f.name)}",
                         lambda states_f=states_f: plot_redundancy_resolution(
                             form_coverage_d, samples=states_f, marks=marks)))
    if choice is not None:
        jobs += _pooled_population_jobs(
            shown, _display(choice, form_labels), groups, k2_found, config, order=order,
            times=times, scale=scale, booted=booted, marks=marks, form_labels=form_labels,
            spans={f.name: own_spans(f, up.nterm_subtract, registry) for f in first.forms},
            styles={f"{s} {f.name}": styles[s] for f in first.forms for s in order
                    if s in styles})
    # every form figure's rows name the sample the results know and the form beside it, so a
    # peptide clicked there leads to its spectra (owner, 2026-11-10)
    states = {}
    for state, sample in base.items():
        form = state[1][len(sample) + 1:]  # the state is '<sample> <form>'
        shown_as = form_labels[state]  # '<the sample's display label> <form>'
        states[shown_as] = (shown_as[:len(shown_as) - len(form) - 1], form)
    if window is not None:  # the window's tree: each class's forms as a group's samples
        window["pools"] = [{"class": cls, "stem": _stem(cls or "other"),
                            "forms": {f.name: _stem(f.name) for f in members},
                            "states": [f"{s} {f.name}" for f in members for s in order]}
                           for cls, members in groups.items()]
        single: dict = {}
        _single_sample_jobs(single, shown, None, None,
                            [st for pool in window["pools"] for st in pool["states"]], [],
                            config, times=times, scale=scale, styles={}, length=None, top=top,
                            marks=marks)
        named = window.setdefault("single", {})
        for state, mine in single.items():
            named[state] = [(stem, lambda draw=draw: name_forms(draw(), states))
                            for stem, draw in mine]
    return [(stem, lambda draw=draw: name_forms(draw(), states)) for stem, draw in jobs], top


def _form_comparison_jobs(k1_found: dict, k1_forms, k2_forms: dict, counts, forms: dict,
                          form_labels: dict, config: AnalysisConfig, *, order: list, times,
                          scale: str, gate: bool, own: Mapping[str, set] | None = None) -> list:
    """The comparisons of each form of a pool with the reference's same form, drawn as a
    sample's are (owner, 2026-11-10): the Woods plot (K = 1, and where the number of
    populations differs), the Woods plot at K = 2, the butterfly plot, and the residue
    significance map (K = 1), one map per form. ``k1_found``: form -> (the reference form's
    label, the form's K = 1 residue comparison); ``k1_forms``, ``k2_forms``: the peptide
    comparisons with each form's rows (:func:`hxex.analysis.pooled.form_comparison`);
    ``counts``: the comparison of the numbers of populations (None without one); ``own``:
    each form's own peptides ``(peptide, start, end)``, outlined on its Woods plots and
    marked on its butterflies."""
    from ..analysis.pooled import form_comparison
    from .pooled import outline_own

    when = {"time_scale": scale}
    if counts is not None and counts.run is None:
        counts = dataclasses.replace(counts, run=np.full(len(counts.sample), "", dtype=object))
    counts_forms = form_comparison(counts, forms) if counts is not None else None
    short = {"K=2 rank 1 (low D) fD": "K=2 low-D fD", "K=2 rank 2 (high D) fD":
             "K=2 high-D fD", "K=2 rank 1 (low D) population": "K=2 high-D population"}
    jobs = []
    for form, (reference, res) in k1_found.items():
        mine = set((own or {}).get(form, ()))
        others = [f"{s} {form}" for s in order if f"{s} {form}" != reference]
        k1_d = _display(k1_forms, form_labels, reference)
        counts_d = (_display(counts_forms, form_labels, reference)
                    if counts_forms is not None else None)
        k2_stack = sorted(((short.get(t, t), _display(c, form_labels, reference)
                            .scaled_by_separation().as_high_share())
                           for t, c in k2_forms.items() if t != "K=1 fD"),
                          key=lambda panel: not panel[0].endswith("population"))
        for s in others:
            drawn = [t for t in times if k1_d.where(sample=s, time=t).any()]
            for t in drawn:
                when_ = _time_label(t, scale)
                if counts_d is not None:
                    jobs.append((f"woods_{s}_{when_}", lambda s=s, t=t, k1_d=k1_d,
                                 counts_d=counts_d, mine=mine: outline_own(
                                     woods_populations_figure(k1_d, counts_d, s, t, **when),
                                     mine)))
                else:
                    jobs.append((f"woods_{s}_{when_}", lambda s=s, t=t, k1_d=k1_d, mine=mine:
                                 outline_own(woods_figure([("K=1 fD", k1_d)], s, t, **when),
                                             mine)))
                if k2_stack and all(c.where(sample=s, time=t).any() for _, c in k2_stack):
                    jobs.append((f"woods_K2_{s}_{when_}", lambda s=s, t=t, k2_stack=k2_stack,
                                 mine=mine: outline_own(woods_figure(
                                     k2_stack, s, t, note=(
                                         "compared where both samples have two populations"
                                         if gate else "every K=2 description compared"),
                                     **when), mine)))
            if drawn:
                jobs.append((f"butterfly_{s}", lambda s=s, k1_d=k1_d, drawn=drawn, mine=mine:
                             plot_butterfly(k1_d, s, times=drawn, own=mine, **when)))
        res_d = _display(res, form_labels, reference)
        compared = [s for s in others if res_d.where(sample=s).any()]
        if compared:
            map_times = sorted({float(t) for t in res_d.time[res_d.where(sample=compared)]})
            for n, chunk in enumerate(_map_pages(config.page_size, map_times, len(compared),
                                                 2.4)):
                jobs.append((_page_stem(f"residue_significance_{_stem(form)}", n),
                             lambda res_d=res_d, compared=compared, chunk=chunk:
                             plot_residue_significance(res_d, compared, times=chunk, **when)))
    return jobs


def _pooled_population_jobs(shown, choice, groups: dict, k2_found: dict, config, *,
                            order: list, times, scale: str, booted: bool, marks,
                            form_labels: dict, spans: dict, styles: dict) -> list:
    """The provisional K = 2 figures of the forms of a pool (owner, 2026-11-10): each form's
    residue profile with its population choice per sample and time, the population tiers
    per class of forms, and, against the same form of the reference (``k2_found``: form ->
    the reference's label and the comparisons), the population overlay and the K = 2
    significance map. ``shown``, ``choice``: the forms' residue map and choice with display
    labels; ``spans``: the residues of each form's own peptides, marked on the profiles."""
    from .pooled import provisional

    when = {"time_scale": scale}
    jobs = []
    for cls, members in groups.items():
        for f in members:
            states = [f"{s} {f.name}" for s in order]
            for s in states:
                for t in times:
                    when_ = _time_label(t, scale)
                    if choice.where(sample=s, time=t).any():
                        jobs.append((f"choice_{s}_{when_}", lambda s=s, t=t, f=f: provisional(
                            plot_population_choice(choice, s, t, marks=marks, bootstrap=booted,
                                                   **when), spans[f.name])))
                    elif shown.where(sample=s, time=t).any():
                        jobs.append((f"profile_{s}_{when_}", lambda s=s, t=t, f=f: provisional(
                            plot_residue_profile(shown, s, t, marks=marks, bootstrap=booted,
                                                 **when), spans[f.name])))
        rows = [f"{s} {f.name}" for f in members for s in order]
        tiered = ((shown.K == 1) & (shown.population_tier != "")
                  & np.isin(shown.sample, rows))
        if config.populations == "population_test" and tiered.any():
            rows = [r for r in rows if (tiered & (shown.sample == r)).any()]
            points = [np.nan] + sorted({float(t) for t in shown.time[tiered]
                                        if np.isfinite(t)})
            for n, chunk in enumerate(_map_pages(config.page_size, points, len(rows), 2.6)):
                jobs.append((_page_stem(f"population_tiers_{_stem(cls or 'other')}", n),
                             lambda rows=rows, chunk=chunk: provisional(plot_population_tiers(
                                 shown, rows, times=chunk, **when), strip=False)))
    per_page = int(config.page_size[1] // OVERLAY_PANEL)
    for form, (reference, res, positions, pop_cmp, choices_cmp, shared) in k2_found.items():
        others = [f"{s} {form}" for s in order if f"{s} {form}" != reference]
        # the share's test needs every spectrum at K = 2, as the positions' do (HISTORY 204)
        pop_d = _display(pop_cmp, form_labels, reference) if positions is not None else None
        pos_d = ({r: _display(c, form_labels, reference) for r, c in positions.items()}
                 if positions is not None else {})
        choices_d = _display(choices_cmp, form_labels, reference)
        shared_d = _display(shared, form_labels, reference) if shared is not None else None
        blocks = _display(res, form_labels, reference)
        for t in times:
            when_ = _time_label(t, scale)
            ref_pop = _has_overlay(shown, reference, t, ("pop_high",), choice)
            with_pop = [s for s in others
                        if ref_pop or _has_overlay(shown, s, t, ("pop_high",), choice)]
            for n, part in enumerate(_pages(with_pop, per_page) if with_pop else []):
                jobs.append((_page_stem(f"overlay_populations_{_stem(form)}_{when_}", n),
                             lambda t=t, part=part, reference=reference, form=form: provisional(
                                 residue_overlay_figure(shown, reference, part, t,
                                                        show=("pop_high",), choice=choice,
                                                        styles=styles, **when), spans[form])))
        if shared_d is None:
            continue
        sections = 1 + sum(len(pos_d.get(r, ())) > 0 for r in (1, 2))
        for s in others:
            if not shared_d.where(sample=s).any():
                continue
            k2_times = sorted({float(t) for t in shared_d.time[shared_d.where(sample=s)]})
            for n, chunk in enumerate(_map_pages(config.page_size, k2_times, sections,
                                                 2.4 + MAP_ROW * sections)):
                jobs.append((_page_stem(f"residue_significance_K2_{s}", n),
                             lambda s=s, chunk=chunk, shared_d=shared_d, pop_d=pop_d,
                             pos_d=pos_d, blocks=blocks, choices_d=choices_d,
                             form=form: provisional(
                                 plot_residue_significance_k2(
                                     shared_d, pop_d, pos_d.get(1), pos_d.get(2), [s],
                                     blocks=blocks, own_choices=choices_d, times=chunk,
                                     **when), spans[form], strip=False)))
    return jobs


def _pooled_coverage_jobs(pools: dict, up, pooled: set, config: AnalysisConfig, *,
                          labels: dict, order: list, times, scale: str) -> list:
    """One coverage map per form of each pool's minimum set (owner, 2026-11-09): the peptides
    the form may have given, every pooled sample a row, the undeuterated control and the
    times as columns (paged as the samples' maps), the form's own peptides outlined in black
    and white;
    file ``pooled_coverage_<form>``."""
    from ..analysis.pooled import form_uptake
    from .pooled import name_forms

    forms = {run: f for run, (f, _, _) in pools.items()}
    rows = np.array([(str(u), str(s)) in pooled for u, s in zip(up.run, up.sample,
                                                                  strict=True)], dtype=bool)
    fu, base = form_uptake(up.select(rows & (up.kind == "peptide")), forms)
    form_labels = {state: f"{labels.get((state[0], s), label(state[0], s))} "
                          f"{state[1][len(s) + 1:]}" for state, s in base.items()}
    shown = _display(fu, form_labels)
    page = config.page_size
    per_row = max(1, int((page[0] - 0.8) // COVERAGE_CELL[0]))
    per_page = per_row * max(1, int(page[1] // (COVERAGE_CELL[1] * max(len(order), 1))))
    jobs = []
    first = next(iter(pools.values()))[0]
    for form in first.forms:
        samples = [f"{s} {form.name}" for s in order
                   if shown.where(sample=f"{s} {form.name}").any()]
        if not samples:
            continue
        has_un = any(shown.where(sample=s, role=UNDEUT).any() for s in samples)
        points = (["UN"] if has_un else []) + list(times)
        own = set(form.own)
        for n, chunk in enumerate(_pages(points, per_page)):
            jobs.append((_page_stem(f"pooled_coverage_{_stem(form.name)}", n),
                         lambda samples=samples, chunk=chunk, own=own, form=form: name_forms(
                         coverage_figure(
                             shown, samples=samples, times=[t for t in chunk if t != "UN"],
                             columns=per_row, undeuterated="UN" in chunk, cell=COVERAGE_CELL,
                             outlined=own, time_scale=scale,
                             title=f"{form.name}: its own peptides outlined in black and white"),
                         {f"{s} {form.name}": (s, form.name) for s in order})))
    return jobs


def _head_to_head_outputs(results, pools: dict, up, up_d, pooled: set, tables: dict,
                          config: AnalysisConfig, *, labels: dict, styles: dict, order: list,
                          times, scale: str, top: float | None) -> list:
    """The pooled sequences measured over one range, head to head (owner, 2026-11-09):
    ``compare_sequences`` (each panel's sequences against its first, per sample and time)
    and figure pages ``head_to_head_<time>`` (:func:`hxex.report.pooled.plot_head_to_head`),
    their y axis from 0 to ``top`` (shared with the forms pages). ``[analysis] head_to_head``
    chooses the ranges. Adds the table to ``tables``; returns the figure jobs."""
    from ..analysis.compare import compare_sequences
    from ..analysis.pooled import head_to_head_panels
    from .pooled import HEAD_TO_HEAD_COLUMNS, HEAD_TO_HEAD_PANEL, plot_head_to_head

    _, record, registry = next(iter(pools.values()))
    rows = np.flatnonzero([(str(u), str(s)) in pooled and k == "peptide" and not r
                           for u, s, k, r in zip(up.run, up.sample, up.kind, up.role,
                                                 strict=True)])
    peptides = [(str(up.peptide[i]), int(up.start[i]), int(up.end[i])) for i in rows
                if not str(up.modification[i])]
    panels = head_to_head_panels(peptides, record, config.head_to_head, registry=registry)
    if not panels:
        log.info("head to head: no range with sequences to show ([analysis] head_to_head = "
                 "%r)", config.head_to_head)
        return []
    comparison = compare_sequences(
        results, panels, alpha=config.alpha, exclude_flagged=config.exclude_flagged,
        filters=config.filters, controls=config.controls, set_averages=set_average_ks(up))
    tables["compare_sequences"] = comparison.columns()
    pale = {}  # per time: the sequences corrected by stand-ins, drawn pale
    for (run, sample, peptide, start, end, t), own in comparison.own_controls.items():
        if not own:
            pale.setdefault(t, set()).add((labels.get((str(run), str(sample)),
                                                      label(str(run), str(sample))),
                                           peptide, start, end))
    rows_per_page = max(1, int((config.page_size[1] - 0.4) // HEAD_TO_HEAD_PANEL[1]))
    per_page = HEAD_TO_HEAD_COLUMNS * rows_per_page
    jobs = []
    for t in times:
        when_ = _time_label(t, scale)
        for n, part in enumerate(_pages(panels, per_page)):
            jobs.append((_page_stem(f"head_to_head_{when_}", n), lambda t=t, part=part:
                         plot_head_to_head(up_d, part, order, t, styles=styles, top=top,
                                           time_scale=scale, stand_ins=pale.get(t, ()))))
    return jobs


@dataclasses.dataclass(frozen=True)
class AnalysisOutputs:
    """What an analysis computes before anything is written: its ``tables`` (name -> columns),
    its ``figures`` (file stem -> a function drawing the figure, called when wanted), and the
    ``config`` used (``ks`` cut to the K values fitted, the populations rule decided)."""

    tables: dict
    figures: list
    config: AnalysisConfig
    # what the window's Analysis tree needs beside the figures, never written: "samples"
    # (the display labels in order, the reference first when it is one), "reference",
    # "pools" (each class of a pool's forms: its name, file-name part, forms, and states),
    # "single" (sample or state -> the figures of it alone, (stem, draw))
    window: dict = dataclasses.field(default_factory=dict)


def analysis_outputs(results, config: AnalysisConfig, *, base: str | Path = ".", review=None,
                     cancel: CancelHook | None = None) -> AnalysisOutputs:
    """Compute the analysis :func:`write_analysis` writes, without writing it (the window draws
    its figures one at a time, from the same list): ``review`` and ``config.exclude`` applied
    first, in memory, as there. ``cancel`` is asked between the steps (raising
    :class:`hxex.hooks.Cancelled`), so the window stops a computation nobody wants any more."""
    if not config.single_reference:
        raise ValueError(f"one analysis at a time: {', '.join(config.analysis_names)} make an "
                         "analysis each (analysis_references, AnalysisConfig.one; hxex analyse "
                         "writes a folder for each)")
    if config.exclude or review:  # rejected in memory, the bundle's fits kept
        from ..exclusions import exclude_from_results
        from ..review_table import apply_view, refuse_unfitted

        def view(r):
            r = exclude_from_results(apply_view(r, review), config.exclude)
            refuse_unfitted(r)
            return r

        if isinstance(results, RunSet):
            results = RunSet({name: view(r) for name, r in results.runs.items()},
                             merge=results.merge)
        else:
            results = view(results)
    if config.exclude_times:
        results = _without_times(results, config.exclude_times)
    check_cancel(cancel)  # the window stops a computation nobody wants any more
    config = _fitted_ks(config, results.runs if isinstance(results, RunSet) else {"": results})
    _check_names(results, config)
    rule = population_rule(config.populations, results)
    if config.populations is None:
        log.info("the number of populations: %s", "the population test (set)"
                 if rule == "population_test" else "best_set_K (the run has no population test)")
    config = dataclasses.replace(config, populations=rule)
    runs = results.runs if isinstance(results, RunSet) else {"": results}
    match = resolve_match(config.peptide_match, runs)
    if config.peptide_match == "auto" and match == "sequence":
        log.info("peptides compared by sequence: pooled data, where two sequences at one range "
                 "are different proteins ([analysis] peptide_match)")
    config = dataclasses.replace(config, peptide_match=match)
    frag_tables, frag_jobs = {}, []
    # fragment series (and precursor ions read with them) are not peptides: the peptide
    # branch leaves them out by series (a peptide read from MS1 too has the same sequence)
    runs = results.runs if isinstance(results, RunSet) else {"": results}
    split = {name: fragment_series_ids(r) for name, r in runs.items()}
    any_fragments = any(series for series, _ in split.values())
    only_fragments = all(only for _, only in split.values())
    if config.fragments is not None and any_fragments and _time_scale(results) == "order":
        raise ValueError("the fragment analysis (ladder kinetics) needs real times, and "
                         "[input] time_scale = \"order\" says the times only order the "
                         "points (fragments = false leaves it out)")
    everything = results  # the peptide branch below keeps the peptides alone
    averages = None  # the peptide sets whose average comes from K = 2 or more
    tables, jobs = {}, []
    window: dict = {}  # what the window's tree needs beside the figures (never written)
    if not only_fragments:
        if any_fragments:
            peptides = {name: r.without_series(split[name][0]) if split[name][0] else r
                        for name, r in runs.items()}
            results = (RunSet(peptides, merge=results.merge) if isinstance(results, RunSet)
                       else peptides[""])
        shared = _shared_peptides(results, config, base)
        if config.shared_sequences == "leave_out" and shared.shared:
            config = dataclasses.replace(config, filters=dataclasses.replace(
                config.filters, shared=shared.left_out()))
        up = species_uptake(results, ks=config.ks, exclude_flagged=config.exclude_flagged,
                            filters=config.filters, controls=config.controls,
                            min_population=config.choice_limits.min_population,
                            populations=config.populations)
        check_cancel(cancel)
        if len(up):
            averages = set_average_ks(up)  # the fragments follow their parent's
            tables, jobs = _peptide_outputs(results, config, base, up, cancel=cancel,
                                            window=window,
                                            shared=shared)
            if config.group:
                _add_shared_with(tables, shared, config)
            # what was left out on the way, step by step, for people
            tables["left_out_summary"] = left_out_summary(
                results, config.filters, ks=config.ks, exclude_flagged=config.exclude_flagged,
                controls=config.controls, left_out=tables.get("left_out_spectra"),
                exclude_times=config.exclude_times,
                population_test=config.populations == "population_test")
            found = _flags_found(tables, config, runs)
            if len(found["name"]):
                tables["flags"] = found
    if config.fragments is not None and any_fragments:
        check_cancel(cancel)
        frag_tables, frag_jobs = fragment_outputs(everything, config.fragments,
                                                  page_size=config.page_size, cancel=cancel,
                                                  averages=averages)
    tables.update(frag_tables)
    jobs += frag_jobs
    return AnalysisOutputs(_with_pooled_identities(tables, runs), jobs, config, window)


def _shared_peptides(results, config: AnalysisConfig, base):
    """A group's peptides that another protein in the same vial also has
    (:func:`hxex.analysis.shared.shared_peptides`), said in the log: how many, and the
    partners whose sequence is unknown (the check is not made against those)."""
    from ..analysis.shared import SharedPeptides, shared_peptides

    if not config.group:
        return SharedPeptides()
    found = shared_peptides(results, config, config.sequences(base))
    for sample, group, partner in found.unknown:
        log.warning("%s: the sequence of %s (group %s, the same vial) is not known, so its "
                    "peptides sharing a sequence with it cannot be found: name its FASTA in "
                    "[analysis.fasta]", sample, partner, group)
    if found.shared:
        by_sample: dict[str, int] = {}
        for _, sample, _ in found.shared:
            by_sample[sample] = by_sample.get(sample, 0) + 1
        what = ("left out ([analysis] shared_sequences = \"leave_out\")"
                if config.shared_sequences == "leave_out" else
                "kept and marked (shared_with; shared_sequences = \"leave_out\" leaves them "
                "out)")
        log.info("peptides whose sequence another protein in the same vial also has, %s: %s",
                 what, ", ".join(f"{n} in {s}" for s, n in by_sample.items()))
    return found


def _add_shared_with(tables: dict, shared, config: AnalysisConfig) -> None:
    """The ``shared_with`` column (after ``end``) of the peptide tables of a group's analysis:
    the other groups whose protein in the same vial also has the row's peptide ('' for none;
    in ``compare_peptides`` for either side, the sample's or the reference's)."""
    ref = config.reference

    def add(name: str, values) -> None:
        table = tables.get(name)
        if not table or "peptide" not in table:
            return
        cols = list(table)
        at = cols.index("end") + 1 if "end" in cols else len(cols)
        column = np.array(values, dtype=object).astype(str)
        tables[name] = {**{k: table[k] for k in cols[:at]}, "shared_with": column,
                        **{k: table[k] for k in cols[at:]}}

    for name in ("species_uptake", "compare_peptides"):
        table = tables.get(name)
        if not table or "peptide" not in table:
            continue
        runs = np.asarray(table.get("run", [""] * len(table["peptide"]))).astype(str)
        values = []
        for run, sample, peptide in zip(runs, np.asarray(table["sample"]).astype(str),
                                        np.asarray(table["peptide"]).astype(str), strict=True):
            names = [g for g in shared.groups_of(run, sample, peptide).split(", ") if g]
            if name == "compare_peptides" and ref:
                names += [g for g in shared.groups_of(run, ref, peptide).split(", ")
                          if g and g not in names]
            values.append(", ".join(names))
        add(name, values)


def _flags_found(tables: Mapping, config: AnalysisConfig, runs: Mapping) -> dict:
    """``flags.csv`` of an analysis: what each left-out reason and population-test flag found
    in its tables means (:mod:`hxex.flags`), with how often, and the thresholds of this
    analysis and of the (first) run read."""
    from .. import flags

    counts, units = flags.analysis_counts(tables)
    first = next(iter(runs.values()), None)
    settings = getattr(first, "settings", None)
    values = flags.setting_values(settings.run if settings is not None else None, config)
    level = config.filters.spectrum_quality_filtering if config.filters is not None else None
    return flags.table(counts, values, level=level, units=units)


def _with_pooled_identities(tables: dict, runs: Mapping) -> dict:
    """The analysis tables of pooled results with candidates (``[input] pooled_fasta``), each
    table naming peptides (``peptide`` and ``start``) gaining the identity columns after
    ``end`` (:data:`hxex.report.tables.IDENTITY_COLUMNS`), from its run's candidates (a merged
    row, with an empty run, from the first run that has them); other tables unchanged."""
    from ..io.pooled import identities

    records = {name: (r.settings.spectra_source or {}) for name, r in runs.items()
               if getattr(r, "settings", None) is not None
               and (r.settings.spectra_source or {}).get("pooled_candidates")}
    if not records:
        return tables
    registry = next(iter(runs.values())).settings.registry
    fallback = next(iter(records))
    out = {}
    for name, cols in tables.items():
        if not ({"peptide", "start", "end"} <= set(cols)) or not len(cols["peptide"]):
            out[name] = cols
            continue
        run = (cols["run"].astype(str) if "run" in cols
               else np.full(len(cols["peptide"]), "", dtype=object))
        keys = [(str(r) if str(r) in records else fallback, str(p), int(s))
                for r, p, s in zip(run, cols["peptide"], cols["start"], strict=True)]
        found = {name_: identities(records[name_], {(p, s) for n, p, s in keys if n == name_},
                                   registry=registry) or {}
                 for name_ in {k[0] for k in keys}}
        rows = [found[n].get((p, s)) for n, p, s in keys]
        new = {
            "identity": [x.identity if x else "" for x in rows],
            "identity_level": [x.level if x else "" for x in rows],
            "candidates": [";".join(x.candidates) if x else "" for x in rows],
            "classes": [";".join(x.classes) if x else "" for x in rows],
            "position_offset": [x.offset_text if x else "" for x in rows],
        }
        table = {}
        for col, values in cols.items():
            table[col] = values
            if col == "end":
                table.update({n: np.array(v, dtype=str) for n, v in new.items()})
        out[name] = table
    return out


def dependability_warnings(results) -> list[tuple[str, str]]:
    """The states of the runs' noise records that change how the comparisons' p-values and
    errors should be read (``(run name, sentence)``; :func:`hxex.dependability.flagged_states`): the
    proportional noise term that could not be measured, and control sets reading two
    populations more often than expected. The window's Analysis page and ``hxex analyse``
    repeat them once."""
    from ..dependability import flagged_states

    runs = getattr(results, "runs", results)
    items = runs.items() if isinstance(runs, Mapping) else [("", runs)]
    out = []
    for name, r in items:
        curve = getattr(getattr(r, "fit", None), "noise_curve", None)
        if curve is None:
            continue
        flagged = set(flagged_states(curve.dependability))
        for check in curve.dependability:
            if ((check.name == "proportional_noise" and "proportional_noise_fallback" in flagged)
                    or (check.name == "control_sets" and "controls_two_raised" in flagged)):
                out.append((name, check.text))
    return out


def write_analysis(
    results,
    config: AnalysisConfig,
    directory: str | Path,
    *,
    base: str | Path = ".",
    record_paths: str = "path",
    review=None,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    before_writing=None,
    computed: list | None = None,
) -> list[Path]:
    """Compute the analysis of ``results`` (:class:`hxex.report.Results`, or a
    :class:`hxex.analysis.RunSet` to compare separate runs) and write its tables and figures into
    ``directory``; returns the files. Relative FASTA paths are taken from
    ``base``. ``progress(done, total)`` counts the files.

    ``review`` (:class:`hxex.review_table.ReviewSettings`, a project's ``[review]`` table: the
    user review table and its exclusion rules) and ``config.exclude`` are applied first, in
    memory: their rejected spectra are left out.

    With them go the settings used, for people (not read back): ``analysis_settings_used.toml``
    (every setting of ``config`` written out; its paths recorded as ``record_paths`` says, as
    ``[input] record_paths``) and the run settings of the results read
    (``run_settings_used.toml``, or ``run_settings_used_RUN.toml`` per run of a
    :class:`~hxex.analysis.RunSet`), written from their bundles' records, so the folder keeps
    them when a bundle is replaced. Nothing is written when there is no table or figure. The
    folder's listing records the results read (:func:`hxex.io.made_from`), so ``hxex info``
    can tell when the folder no longer matches its bundle. ``before_writing`` (no arguments) is
    called once everything is computed, just before the first file is written (``hxex
    analyse --keep-previous`` moves the earlier folder then, so that a refusal moves
    nothing). ``computed``: a list the :class:`AnalysisOutputs` is appended to (``hxex
    analyse`` joins the groups' region tables across them, :mod:`hxex.report.groups`)."""
    from ..config import settings_records

    directory = Path(directory)
    read = results.runs if isinstance(results, RunSet) else results  # as read, for the records
    outputs = analysis_outputs(results, config, base=base, review=review, cancel=cancel)
    tables, jobs, config = outputs.tables, outputs.figures, outputs.config
    if computed is not None:
        computed.append(outputs)

    total = len(tables) + len(jobs)
    names = [f"{name}.csv" for name in tables] + [f"{_stem(stem)}.{config.format}"
                                                   for stem, _ in jobs]
    if "summary" in tables:
        names.append("summary.md")
        total += 1
    records = settings_records(read, config, record_paths, review) if total else {}
    names += list(records)
    total += len(records)
    # as the tables and figures folders: the files of the earlier analysis go, yours stay
    made = {name: str(getattr(getattr(r, "settings", None), "created", "") or "")
            for name, r in (read.items() if isinstance(read, Mapping) else [("", read)])}
    if total and before_writing is not None:
        before_writing()
    note = provisional_note(read)
    if note and total:
        log.warning("%s", note)
    if total:  # what the noise stage could not measure, or measured as raised (HISTORY 461)
        for name, line in dependability_warnings(read):
            log.warning("%snoise: %s", f"{name}: " if name else "", line)
    with replace_outputs(directory, names, made=made) as written:
        for name, cols in tables.items():
            check_cancel(cancel)
            written.append(write_csv(cols, directory / f"{name}.csv"))
            report(progress, len(written), total)
            if name == "summary":  # also as a Markdown table, for a manuscript
                md = directory / "summary.md"
                md.write_text(summary_markdown(cols), encoding="utf-8")
                written.append(md)
                report(progress, len(written), total)
        for stem, draw in jobs:
            check_cancel(cancel)
            path = directory / f"{_stem(stem)}.{config.format}"
            mark_provisional(draw(), note).savefig(path, dpi=150, bbox_inches="tight")
            written.append(path)
            report(progress, len(written), total)
        for name, text in records.items():
            (directory / name).write_text(text, encoding="utf-8")
            written.append(directory / name)
            report(progress, len(written), total)
    log.info("analysis: %d tables and %d figures in %s", len(tables), len(jobs), directory)
    return written
