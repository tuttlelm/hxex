# SPDX-License-Identifier: GPL-3.0-or-later
"""Running a whole data set: pick, drop, fit, bootstrap, controls, quality flags, bundle.

:func:`run` takes raw spectra (or already picked ones), drops the spectra the picker flagged,
fits the rest in chunks of whole series, and returns a :class:`RunResult` (and writes a results
bundle if asked). A chunk holds whole series because the noise estimate and the control
references work within a series; each measurement is seeded from its own id, so its starts do not
depend on how the data was split (tests/test_run.py). The fit itself is not bit for bit the same in
another split: the loss of a batch is reduced in another order, and the optimiser amplifies that
rounding (in float32 a loss differs by up to about 0.03 between splits, in float64 by about 1e-3;
audit 2026-11-01 Engine 28), which can change K where two K are that close. So the chunks are a
function of the data and the settings only: the chunk size is set by a memory budget (by default
a share of the GPU's total memory, the same whatever else holds memory, or a fixed amount on the
CPU) and can be capped, the plan is recorded in the bundle (``chunk_plan``), and ``hxex resume``
fits and tests in the recorded chunks. ``dtype = "float64"`` makes the remaining differences
(between machines and devices) about thirty times smaller.

Progress is reported as ``progress(done, 1000)``: picking, the fit and the bootstrap each take a
share of the 1000 units (about 5, 30 and 65 with a bootstrap; 5 and 95 without; the last 10 are
the controls, the quality flags, writing and figures), divided between chunks by their number of
measurements. It is an estimate of the time, not a count of work.
A hook with a ``start_stage`` method, such as :class:`~hxex.hooks.ProgressLog`, is also told the
stages and their units (see :func:`~hxex.hooks.start_stage`): ``envelope``, ``pick``,
``estimating noise``, ``fit``, ``controls and quality before the test``, ``write fits before
the test``, ``population test (self)``, ``controls and quality``, ``write fits``,
``bootstrap``, ``write`` and ``figures``. ``cancel`` is polled
throughout and raises :class:`~hxex.hooks.Cancelled`.

With a bundle (``out``) and a bootstrap, the bundle is first written as soon as the fits, the
controls and the quality flags are done, marked as waiting for its bootstrap
(:attr:`~hxex.io.Bundle.pending`), and written again, complete, at the end. A run stopped or
failed during the bootstrap leaves that bundle, and :func:`resume_bootstrap` adds the bootstrap
without fitting again. With the population test and one chunk, the bundle is also written
before the test, with the fits (K by the criterion), the controls and the quality flags, marked
as waiting for the test (and the bootstrap); a run stopped during the test leaves that bundle,
and the next run makes the test. Stopped before, nothing is written. The window shows each of
these as it is written (owner, 2026-12-08).
"""

from __future__ import annotations

import contextlib
import dataclasses
import json
import logging
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, fields
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np

from . import chem, commit
from .bootstrap import (
    BootstrapConfig,
    BootstrapResult,
    added_settings,
    bootstrap,
    bootstrap_by_k,
    fixed_ks,
    same_values,
    scatter,
    selected_from,
)
from .controls import (
    AUTO,
    ControlConfig,
    ControlsChoice,
    ControlTable,
    apply_control_roles,
    charge_groups,
    choose_controls,
    fit_controls,
    fragment_ids,
    series_groups,
    series_rates,
    series_residues,
    series_rt,
)
from .fit import FitConfig, FitResult, Measurements, fit_models
from .fit.result import _KFIT_ARRAYS
from .hooks import CancelHook, ProgressHook, check_cancel, report, start_stage
from .picking import (
    DEFAULT_PICKER_CONFIG,
    BinnedSet,
    EnvelopeConfig,
    EnvelopeTable,
    PeakMeasure,
    PickerConfig,
    choose_measure,
    copies_in_one_series,
    pick_spectra,
    same_measurement,
    series_envelopes,
)
from .population_test import (
    DEFAULT_D2O_FRACTION,
    PopulationTest,
    PopulationTestConfig,
    check_fit_config,
    decided_steps,
    population_test,
)
from .quality import QualityConfig, QualityFlags, assess_quality, injection_keys
from .review_table import merge_choices
from .spectra import UNDEUT, SpectrumSet

if TYPE_CHECKING:
    from .report.figures import PlotConfig
    from .report.series import Reference

log = logging.getLogger(__name__)

UNITS = 1000  # the ``total`` of the progress hook
_FINISH = 10  # the last units: controls, quality flags, writing
# the units a bootstrap added at the end (set K, a review's chosen K, a fixed K added by resume)
# reports its percent on, so that its progress and time left are said (owner, 2026-11-11: it
# said only "still working")
_EXTRA = (UNITS - _FINISH, UNITS - _FINISH // 2)
CPU_BUDGET = 4 * 2**30  # bytes per chunk on the CPU unless set
GPU_SHARE = 0.5  # share of the GPU's total memory used by one chunk unless set
# memory of the fit (the bootstrap needs less) in units of one pmf array (shape points x bins x
# components per measurement). Bins that are whole numbers (every picked spectrum) use the
# integer convolution: peaks of 7.6 to 9.2 arrays measured on the CPU and the GPU for 945 and
# 3,727 measurements (docs/HISTORY.md item 46), so 12. Other bins evaluate the pmf at every
# shifted bin: 5.2 to 5.9 times 12 arrays on the GPU for 94 to 542 Bimodal measurements, so 75.
WORK_FACTOR = 12.0


@dataclass(frozen=True)
class RunConfig:
    """Settings of :func:`run`: the ``[run]`` table of a project file, one stage per sub-table.

    - ``picker``: peak picking (:class:`~hxex.picking.PickerConfig`).
    - ``fit``: the fit of one to several populations (:class:`~hxex.fit.FitConfig`).
    - ``bootstrap``: standard errors and intervals (:class:`~hxex.bootstrap.BootstrapConfig`);
      None: no bootstrap.
    - ``population_test``: the population test
      (:class:`~hxex.population_test.PopulationTestConfig`); None: none, each spectrum's K is
      the fit criterion's. With it, each spectrum's K is the test's, and ``fit.screen`` is the
      test's screen (:func:`hxex.fit.screen.can_exceed`).
    - ``controls``: the back-exchange correction from the undeuterated and fully deuterated
      controls (:class:`~hxex.controls.ControlConfig`); None: no correction, the means stay in
      measured deuterons; ``"auto"`` (a project file's default, ``[run] controls`` left out):
      :func:`run` decides from the spectra, the correction with the default settings when they
      hold undeuterated and fully deuterated controls of the peptides, else none
      (:func:`resolve_controls`). The controls are the K=1 fits, made for the control spectra
      whatever ``fit.k_min`` is (:func:`hxex.fit.fit_models`).
    - ``quality``: the quality flags (:class:`~hxex.quality.QualityConfig`); None: none.
    - ``registry``: the modified residues a sequence may name, as modX labels
      (:class:`~hxex.chem.ModificationRegistry`).
    - ``envelope``: the isotope envelope that places the bins and shapes the fit
      (:class:`~hxex.picking.EnvelopeConfig`).
    - ``envelope_fallback_time`` (s): the spectra at this time are the envelope references of a
      series whose own (its undeuterated controls) are missing or poor; None: none.
    - ``n_max_factor``: the fit's ``n`` (exchangeable sites) may be up to this times the amide
      count.
    - ``drop_no_signal``: drop the spectra the picker found no signal in (``empty`` ones are
      always dropped).
    - ``memory_budget_bytes``: the memory of one chunk of the fit; None: automatic (see the
      module docstring).
    - ``max_chunk``: the most measurements in one chunk; None: no cap.
    """

    picker: PickerConfig = DEFAULT_PICKER_CONFIG
    fit: FitConfig = FitConfig()  # noqa: RUF009
    bootstrap: BootstrapConfig | None = None
    population_test: PopulationTestConfig | None = None
    controls: ControlConfig | str | None = None
    quality: QualityConfig | None = QualityConfig()  # noqa: RUF009
    registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS
    envelope: EnvelopeConfig = EnvelopeConfig()  # noqa: RUF009
    envelope_fallback_time: float | None = None
    n_max_factor: float = 1.2
    drop_no_signal: bool = True
    memory_budget_bytes: int | None = None
    max_chunk: int | None = None

    def __post_init__(self):
        if not self.n_max_factor > 0:
            raise ValueError("n_max_factor must be positive")
        if self.memory_budget_bytes is not None and self.memory_budget_bytes <= 0:
            raise ValueError("memory_budget_bytes must be positive")
        if self.max_chunk is not None and self.max_chunk < 1:
            raise ValueError("max_chunk must be at least 1")
        if isinstance(self.controls, str) and self.controls != AUTO:
            raise ValueError(f"controls = {self.controls!r}: expected {AUTO!r}, the control "
                             "settings, or None")
        if self.population_test is not None:
            check_fit_config(self.fit)
        if self.bootstrap is not None and not isinstance(self.bootstrap.ks, str):
            missing = [k for k in self.bootstrap.ks if k not in self.fit.k_values]
            if missing:
                raise ValueError(f"bootstrap.ks {missing} are outside the fitted K values")

    def to_dict(self) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for f in fields(self):
            v = getattr(self, f.name)
            out[f.name] = v.to_dict() if hasattr(v, "to_dict") else v
        return out

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> RunConfig:
        unknown = set(data) - {f.name for f in fields(cls)}
        if "undeut_time" in unknown:
            raise ValueError("run setting undeut_time no longer exists: the undeuterated "
                             "controls (the noise references) are the spectra with the role "
                             "undeut, set by the formats' control labels or role in "
                             "[[input.runs]]")
        unknown.discard("plots")  # bundles from before the run stopped drawing figures
        if unknown:
            raise ValueError(f"unknown run setting(s): {', '.join(sorted(unknown))}")
        parts = {
            "picker": PickerConfig, "fit": FitConfig,
            "bootstrap": BootstrapConfig, "population_test": PopulationTestConfig,
            "controls": ControlConfig, "quality": QualityConfig,
            "registry": chem.ModificationRegistry, "envelope": EnvelopeConfig,
        }
        kwargs = {
            k: (parts[k].from_dict(v) if k in parts and v is not None and v != AUTO else v)
            for k, v in data.items() if k != "plots"
        }
        return cls(**kwargs)


@dataclass(frozen=True)
class RunResult:
    """What a run produced. ``binned`` is every picked spectrum (flags included); the spectra
    where ``kept`` is False were dropped and are not in ``measurements`` or ``fit``;
    ``dropped_reason`` says why (``empty``, ``no_signal``, or ``no_bins``: nothing to fit, a
    peptide without a bin). ``bootstrap`` is at each
    measurement's selected K; ``bootstrap_by_k`` (when ``BootstrapConfig.ks`` asks for it) has
    the fixed-K bootstrap of every measurement at each K requested. ``population_test`` is the
    test of every measurement (with it, ``fit.selected_K`` is the test's K).
    ``spectra_source`` is how the raw spectra were read (their
    :attr:`~hxex.spectra.SpectrumSet.source`), written to the bundle even when the spectra are
    not. ``peak_measure`` is whether the bins took heights or areas, and why
    (:class:`~hxex.picking.PeakMeasure`; None for a set picked before the run)."""

    config: RunConfig
    binned: BinnedSet
    kept: np.ndarray
    dropped_reason: np.ndarray
    measurements: Measurements
    fit: FitResult
    bootstrap: BootstrapResult | None
    bootstrap_by_k: dict[int, BootstrapResult] | None
    controls: ControlTable | None
    quality: QualityFlags | None
    envelopes: EnvelopeTable | None = None
    spectra_source: dict | None = None
    review: Any = None  # the hxex.io.bundle.ReviewTable carried over to the bundle, if any
    excluded: dict | None = None  # the run-level exclusions (hxex.exclusions.exclusion_record)
    view_exclude: tuple = ()  # [[review.exclude]] rules applied to the run's figures
    project_file: dict | None = None  # the project file's other settings (config.project_record)
    population_test: PopulationTest | None = None
    peak_measure: PeakMeasure | None = None
    # the ``created`` stamp of the bundle the run wrote ("" before it is written): figures and
    # tables drawn from this result then say they were made from that bundle
    created: str = ""
    chunk_plan: dict | None = None  # the chunks fitted (chunk_record), reused by a resume
    # the software that made the fits, test and bootstrap (None: the one writing; a resume by
    # other software records {"mixed": True}); hxex.reuse compares it
    fitted_with: dict | None = None
    # whether the back-exchange correction is on and why (hxex.controls.ControlsChoice
    # .to_dict(): chosen automatically from the spectra, or set; None: not recorded)
    controls_choice: dict | None = None
    # the fingerprints of the code that made the picking and the correction ({"pick": ...,
    # "correction": ...}; None: this hxex's), recorded in the manifest's stages block
    stage_code: dict | None = None

    @property
    def dropped_ids(self) -> np.ndarray:
        return self.binned.spectrum_id[~self.kept]

    def write_figures(
        self,
        directory: str | Path,
        *,
        spectra: SpectrumSet | None = None,
        reference: Reference | None = None,
        progress: ProgressHook | None = None,
        cancel: CancelHook | None = None,
        plots: PlotConfig | None = None,
    ) -> list[Path]:
        """Write the series figures described by ``plots`` (default: the default settings) with
        the run's review applied; ``spectra`` adds the raw layer. Returns the files. (A run
        draws no figures itself; this is the run's equivalent of ``hxex report --figures``.)"""
        from .exclusions import exclude_from_results
        from .report import Results
        from .report.figures import PlotConfig, write_figures

        return write_figures(
            exclude_from_results(Results.from_run(self, spectra=spectra), self.view_exclude),
            directory,
            plots or PlotConfig(),
            reference=reference, progress=progress, cancel=cancel,
        )

    def write(
        self,
        path: str | Path,
        *,
        spectra: SpectrumSet | None = None,
        project: str | None = None,
        notes: str = "",
        overwrite: bool = False,
        pending: Sequence[str] = (),
        review=None,
        provenance=None,
    ) -> Path:
        """Write the results bundle (see :mod:`hxex.io.bundle`); ``spectra`` adds the raw data,
        ``pending``, ``review`` and ``provenance`` are as for :func:`~hxex.io.write_bundle`."""
        from .io.bundle import write_bundle

        return write_bundle(
            path, measurements=self.measurements, fit=self.fit, bootstrap=self.bootstrap,
            bootstrap_by_k=self.bootstrap_by_k, binned=self.binned, spectra=spectra,
            picker_config=self.config.picker,
            controls=self.controls, quality=self.quality, envelopes=self.envelopes,
            population_test=self.population_test, run_config=self.config.to_dict(),
            spectra_source=self.spectra_source if spectra is None or spectra.source is None
            else spectra.source,
            project=project, notes=notes, overwrite=overwrite, pending=pending, review=review,
            provenance=provenance, excluded=self.excluded, project_file=self.project_file,
            peak_measure=self.peak_measure, chunk_plan=self.chunk_plan,
            fitted_with=self.fitted_with, controls_choice=self.controls_choice,
            stage_code=self.stage_code,
        )


def chunk_bytes(n_bins: int, shape_len: int, k_max: int, n: int, itemsize: int,
                factor: float = WORK_FACTOR) -> float:
    """Estimated memory of a chunk of ``n`` measurements with ``n_bins`` bins and shapes of
    ``shape_len`` entries: the array of the binomial pmf of every shape position, bin and
    population, times the number of such arrays alive at once (``factor``: ``WORK_FACTOR``,
    a measured peak, which grows linearly with the chunk)."""
    return float(itemsize) * factor * n_bins * shape_len * k_max * n


def default_budget(config: RunConfig) -> int:
    """The chunk memory budget of a run (see the module docstring)."""
    if config.memory_budget_bytes is not None:
        return config.memory_budget_bytes
    device = config.fit.backend.torch_device()
    if device.type == "cuda":
        import torch

        # of the total, not of the free memory: the plan (and so the fits, by their rounding)
        # must not change with what other processes hold at run time (audit 2026-11-01 Engine 28)
        free, total = torch.cuda.mem_get_info(device)
        budget = int(GPU_SHARE * total)
        if free < budget:
            log.warning("the GPU has %.1f GiB free, less than the chunk budget of %.1f GiB (other "
                        "processes hold memory): the fit may run out of memory; set "
                        "memory_budget_bytes, or free the GPU", free / 2**30, budget / 2**30)
        return budget
    return CPU_BUDGET


def plan_chunks(
    data: Measurements, k_max: int, itemsize: int, budget: float, max_chunk: int | None = None
) -> list[np.ndarray]:
    """Groups of measurement positions, each made of whole series (``data_id``), that fit in
    ``budget`` bytes by :func:`chunk_bytes` (a series larger than that is a chunk of its own).
    Series are ordered by their widest spectrum so that a chunk has similar widths, which keeps
    the padding small; the groups cover every measurement once."""
    shape_len = max(len(s) for s in data.shapes)
    factor = WORK_FACTOR
    widths = np.array([len(b) for b in data.bins])
    series = [np.flatnonzero(data.data_id == s) for s in np.unique(data.data_id)]
    series.sort(key=lambda rows: -int(widths[rows].max()))
    chunks: list[list[np.ndarray]] = []
    current: list[np.ndarray] = []
    count = 0
    for rows in series:
        if current:
            width = max(int(widths[r].max()) for r in [*current, rows])
            fits = chunk_bytes(width, shape_len, k_max, count + len(rows), itemsize,
                               factor) <= budget
            if max_chunk is not None and count + len(rows) > max_chunk:
                fits = False
            if not fits:
                chunks.append(current)
                current, count = [], 0
        current.append(rows)
        count += len(rows)
    if current:
        chunks.append(current)
    out = [np.sort(np.concatenate(group)) for group in chunks]
    for rows in out:
        need = chunk_bytes(int(widths[rows].max()), shape_len, k_max, len(rows), itemsize,
                           factor)
        if need > budget:
            log.warning(
                "a chunk of %d measurements needs about %.1f GiB, over the budget of %.1f GiB "
                "(it is one series that cannot be split)", len(rows), need / 2**30, budget / 2**30,
            )
    return out


class _Span:
    """A progress hook that maps (done, total) of one step onto a range of the overall units."""

    def __init__(self, hook: ProgressHook | None, start: float, end: float):
        self.hook, self.start, self.end = hook, start, end

    def __call__(self, done: int, total: int) -> None:
        if self.hook is not None:
            frac = done / total if total else 1.0
            report(self.hook, int(round(self.start + (self.end - self.start) * frac)), UNITS)


class _FitSpan(_Span):
    """The progress of :func:`~hxex.fit.fit_models` (one call per optimiser restart, K by K) on a
    range of the overall units, each restart weighted by its cost: K times its Adam steps (a
    K = 3 restart takes longer than a K = 1 one, so counting restarts alike made the time left
    far too short; audit 2026-11-01, Part 2 M1). When the calls do not match the schedule
    expected from the settings, they count alike."""

    def __init__(self, hook: ProgressHook | None, start: float, end: float, config, data):
        super().__init__(hook, start, end)
        k_values = config.k_values
        role = data.role
        if 1 not in k_values and role is not None and any(r not in ("", None) for r in role):
            k_values = (1, *k_values)  # the controls' K = 1 (fit_models)
        weights: list[float] = []
        for k in k_values:
            warm = config.nested_init and config.kmeans_after_warm and (k - 1) in config.k_values
            weights += [float(k * config.adam_steps_for(k))] * (config.n_restarts + int(warm))
        total = sum(weights)
        self.cumulative = (np.cumsum(weights) / total) if total > 0 else np.zeros(0)

    def __call__(self, done: int, total: int) -> None:
        if self.hook is None:
            return
        if total == len(self.cumulative) and 0 < done <= total:
            frac = float(self.cumulative[done - 1])
        else:
            frac = done / total if total else 1.0
        report(self.hook, int(round(self.start + (self.end - self.start) * frac)), UNITS)


def _bootstrap_ks(config: RunConfig, fit: FitResult) -> list[int]:
    """The Ks of the fixed-K bootstrap the run was asked for (none for ``'selected'``)."""
    if config.bootstrap is None or config.bootstrap.ks == "selected":
        return []
    # "all": the Ks chosen from, not the controls' extra K = 1 (fit.k_values may hold it)
    return (list(config.fit.k_values) if config.bootstrap.ks == "all"
            else list(config.bootstrap.ks))


@dataclass
class _Plan:
    """The chunks of an analysis and its progress units: the share of ``progress_range`` of
    the fit and the population test (``fit_share``), the test's share of that (``test_share``)
    and, per chunk, its edges (fraction of the measurements before it)."""

    chunks: list[np.ndarray]
    subs: list[Measurements]
    edges: np.ndarray
    lo: float
    hi: float
    fit_share: float
    test_share: float = 0.0
    record: dict | None = None  # the plan as the bundle records it (chunk_plan)


# time of the population test's null and of a bootstrap, against the fit's: at 20 simulations
# step K took 11 + 7 (K - 1) times the fits on a CPU (the tutorial data, HISTORY 174)
_TEST_WEIGHT, _TEST_WEIGHT_STEP = 11.0, 7.0
_BOOTSTRAP_WEIGHT = 7.0 / 3.0


_MEASURE = object()  # _fit_part's noise_curve when none was measured before it


def bundle_noise(picked, meas: Measurements, config: RunConfig, measurement=None,
                 rejected=None, source=None, cancel=None):
    """The bundle's per-bin noise (``[run.fit.noise] estimate = "controls"``): for spectra
    summed from scan files (``source``, the read record), one curve per file from its own scans
    (:func:`hxex.noise.file_noise`: the halves of every spectrum's scans, or a kinetics run's
    neighbouring scans; every spectrum of the file, whatever its role or review status), the
    bundle's ``b1`` being their median; a warning names the files whose own ``b1`` differs from
    it (more than three standard errors). For pre-summed spectra (and a bundle with no file
    curve) ``b1`` comes from the undeuterated controls' residuals
    (:func:`hxex.noise.controls_noise`): the controls that every picker screen passes at the
    loose level (a control not assessed counts as passing) and the review does not reject
    (``rejected``, per measurement, :func:`hxex.review_table.rejected_spectra`: left out of
    ``b1`` and of the onset, and named in the curve's ``left_out``), with ``b1`` per sample and
    a warning for a sample whose own ``b1`` differs from the bundle's. None when the setting is
    off or nothing measures a curve (the fit then uses one sd per spectrum). ``measurement``
    (:func:`hxex.picking.same_measurement`; computed from ``picked`` when not given): a file read
    for several samples counts once.

    With a curve, the run's controls then give the rest of the noise stage
    (:func:`_shape_part`, HISTORY 461): one K = 1 fit of the usable undeuterated and fully
    deuterated controls with the curve's weights gives the pre-summed route its proportional
    term ``c`` (:func:`hxex.misfit.presummed_c`), the shape misfit by brightness band the
    population test's null draws (:func:`hxex.shape_library.shape_library`, measured beyond the
    full curve and sized as before the controls' fits) and the dependability record of what
    was measured and what stood in (:func:`hxex.dependability.dependability`)."""
    from .analysis.screening import THRESHOLDS
    from .io.mzml import kinetics_spectra, reduced_files, scan_spectrum_keys
    from .noise import ControlsNoise, controls_noise, file_noise, median_b1
    noise = config.fit.noise
    if noise.estimate != "controls":
        return None
    if measurement is None:
        measurement = same_measurement(picked)
    files, targets = scan_spectrum_keys(source, meas.spectrum_id)
    curves, why = [], {}
    if (files != "").any():
        offsets = np.asarray(picked.offsets, dtype=np.int64)

        def halves(name: str) -> list:
            flat = np.asarray(getattr(picked, name), dtype=np.float64)
            out = []
            for i in range(len(meas)):
                part = flat[offsets[i]:offsets[i + 1]]
                out.append(part if len(part) and np.isfinite(part).all() else None)
            return out

        curves, why = file_noise(
            meas.observed, halves("intensity_odd"), halves("intensity_even"), meas.charges(),
            files, bins=meas.bins, kinetics=kinetics_spectra(source, meas.spectrum_id),
            target=targets,
            time=meas.time, recorded_noise=picked.recorded_noise, reduced=reduced_files(source),
            measurement=measurement)
        if curves:
            routes = Counter(c.route for c in curves)
            log.info("per-bin noise measured per scan file from the files' own scans: %s"
                     "; b1 median %.3g (%.3g to %.3g)",
                     ", ".join(f"{n} file{'s' if n > 1 else ''} from "
                               + ("the odd and even halves of each spectrum's scans"
                                  if r == "split" else "neighbouring scans")
                               for r, n in sorted(routes.items())),
                     median_b1(curves)[0], min(c.b1 for c in curves), max(c.b1 for c in curves))
        for name, reason in sorted(why.items()):
            log.warning("per-bin noise: no curve for %s (%s): its spectra take the bundle's b1",
                        name, reason)
    controls = None
    if (files == "").any() or not curves:
        controls = _controls_route(picked, meas, config, measurement, rejected, THRESHOLDS,
                                   controls_noise)
    if not curves:
        if controls is None:
            log.info("per-bin noise not measured (fewer than 5 series of usable undeuterated "
                     "controls, or no counting term found): one sd per spectrum")
            return None
        curve = controls
    elif controls is not None:  # pre-summed spectra beside scan files: their b1 the controls'
        curve = dataclasses.replace(controls, by_file=tuple(curves),
                                    unmeasured=tuple(sorted(why.items())))
    else:
        b1, se = median_b1(curves)
        curve = ControlsNoise(b1=b1, onset=float("inf"), n_controls=0, n_series=0, b1_se=se,
                              by_file=tuple(curves), unmeasured=tuple(sorted(why.items())))
    odd = curve.disagreeing_files()
    if odd:
        log.warning("per-bin noise: %d of %d scan files' own counting scale differs from the "
                    "bundle's median (%.3g +- %.2g) by more than three standard errors and "
                    "10 %%: %s%s "
                    "(files recorded with other settings, or worth a look; hxex info shows "
                    "every file's)", len(odd), len(curve.by_file), curve.b1, curve.b1_se,
                    ", ".join(f"{f.file} {f.b1:.3g} +- {f.b1_se:.2g}" for f in odd[:4]),
                    ", ..." if len(odd) > 4 else "")
    return _shape_part(curve, picked, meas, config, files, measurement, rejected, THRESHOLDS,
                       cancel=cancel)


def _controls_route(picked, meas: Measurements, config: RunConfig, measurement, rejected,
                    THRESHOLDS, controls_noise):
    """The per-bin noise from the undeuterated controls' residuals (:func:`bundle_noise`);
    None when too few controls measure it."""
    usable = _screen_usable(picked, len(meas), THRESHOLDS)
    role = np.asarray(meas.role, dtype=object)
    out = (np.zeros(len(meas), dtype=bool) if rejected is None
           else np.asarray(rejected, dtype=bool) & (role == UNDEUT))
    if out.any():  # left out of the onset too: a rejected control is often another species
        role = np.where(out, "rejected", role)
        log.info("per-bin noise: %d undeuterated control%s the review rejects left out",
                 int(out.sum()), "" if out.sum() == 1 else "s")
    curve = controls_noise(meas.bins, meas.observed, meas.shapes, role.astype(str),
                           meas.charges(), meas.data_id,
                           usable=usable, sample=picked.sample, measurement=measurement)
    if curve is None:
        return None
    curve = dataclasses.replace(curve, left_out=tuple(sorted(
        str(s) for s in np.asarray(meas.spectrum_id, dtype=str)[out])))
    log.info("per-bin noise measured from %d series of undeuterated controls (b1 %.3g)",
             curve.n_series, curve.b1)
    for s in curve.disagreeing_samples():
        log.warning("per-bin noise: sample %s's own counting scale (%.3g +- %.2g, %d series) "
                    "differs from the bundle's (%.3g +- %.2g): are its spectra from another "
                    "instrument or setting? (hxex info shows every sample's)", s.sample, s.b1,
                    s.b1_se, s.n_series, curve.b1, curve.b1_se)
    return curve


def _screen_usable(picked, m: int, THRESHOLDS) -> np.ndarray:
    """Which of the ``m`` measurements pass every spectrum quality screen at the loose level (a
    spectrum not assessed counts as passing)."""
    usable = np.ones(m, dtype=bool)
    for rules in THRESHOLDS["loose"].values():
        for name, limit in rules:
            score = getattr(picked, name, None)
            if score is not None:
                usable &= ~(np.asarray(score, dtype=np.float64) >= limit)
    return usable


_SHAPE_CHUNK = 4000  # controls per K = 1 fit of the noise stage


def _shape_part(curve, picked, meas: Measurements, config: RunConfig, files, measurement,
                rejected, THRESHOLDS, *, cancel=None):
    """The rest of the noise stage, from the run's usable controls (:func:`bundle_noise`,
    HISTORY 461): the undeuterated and fully deuterated controls that pass every screen at the
    loose level, are not rejected, sit on their own m/z (the picker's m/z check) and on their
    own peaks (the claims), with signal, each measurement once. One K = 1 fit of them with the
    curve's weights (as the run fits, ``k_max`` 1) gives (1) for the spectra without a scan
    file's curve, the proportional term ``c`` of the pre-summed route from their residual
    beyond counting (:func:`hxex.misfit.presummed_c`; NaN, the ``c = 0`` fallback, when no
    group of bins is bright enough), (2) the shape misfit by brightness band measured beyond
    the full curve with that ``c`` (:func:`hxex.shape_library.shape_library`, allowing for the
    share of it the K = 1 fits and the smooth fit take), what the population
    test's null draws, and (3) the dependability record (:func:`hxex.dependability.dependability`);
    the sixth check, the control sets, is added at the run's end (:func:`_dependability_part`).
    The shape misfit is measured only when the population test simulates its null (its one
    use; HISTORY 472): otherwise the record names it as not needed, and only the controls
    without a scan file's curve are fitted, for ``c`` (none on scan-file data).
    ``curve`` with them."""
    from .dependability import dependability, not_needed
    from .fit import fit_models
    from .fit.measurements import ion_identity
    from .misfit import presummed_c
    from .noise import bin_noise
    from .population_test import scaled_prediction
    from .shape_library import k1_jacobian, shape_library
    from .spectra import FULLDEUT

    role = np.asarray(meas.role, dtype=object)
    rows = (role == UNDEUT) | (role == FULLDEUT)
    rows &= _screen_usable(picked, len(meas), THRESHOLDS)
    if rejected is not None:
        rows &= ~np.asarray(rejected, dtype=bool)
    off = getattr(picked, "envelope_offset_ppm", None)
    limit = getattr(picked, "envelope_offset_limit_ppm", None)
    if off is not None and limit is not None:  # off its m/z: often another species
        off, limit = np.asarray(off, dtype=np.float64), np.asarray(limit, dtype=np.float64)
        rows &= ~(np.isfinite(off) & np.isfinite(limit) & (np.abs(off) > limit))
    claim = getattr(picked, "claim", None)
    if claim is not None:  # on another ion's peaks, or peaks two ions share
        rows &= ~np.isin(np.asarray(claim, dtype=str), ("lost", "shared"))
    rows &= np.array([bool(np.any(np.asarray(o) > 0)) for o in meas.observed])
    if measurement is not None:  # one control file read for several samples: once
        seen: set[int] = set()
        first = np.zeros(len(meas), dtype=bool)
        for i in np.flatnonzero(rows):
            if int(measurement[i]) not in seen:
                seen.add(int(measurement[i]))
                first[i] = True
        rows = first
    idx = np.flatnonzero(rows)
    test = config.population_test
    # the shape misfit's one use is the population test's simulated null (HISTORY 472)
    library_needed = test is not None and test.null == "simulated"
    null = None if test is None else test.null
    names_all = np.asarray(files, dtype=str)
    if not library_needed:
        log.info("shape misfit %s", not_needed(null))
        # only the pre-summed route's proportional term needs the controls' fit: the spectra
        # without a scan file's curve
        idx = np.array([i for i in idx if not names_all[i]
                        or names_all[i] not in curve.file_curves()], dtype=int)
        if not len(idx) or not curve.n_controls:
            return dataclasses.replace(curve, dependability=dependability(curve, None, off=True,
                                                                          null=null))
    elif not len(idx):
        log.info("shape misfit not measured: no usable undeuterated or fully deuterated "
                 "control; the population test's null carries the counting noise alone")
        return dataclasses.replace(curve, dependability=dependability(curve, None))
    fit_cfg = dataclasses.replace(config.fit, k_min=1, k_max=1, screen=False)
    pred: list[np.ndarray] = []
    jac: list[np.ndarray] = []  # the K = 1 fits' derivatives: the library allows for their share
    for start in range(0, len(idx), _SHAPE_CHUNK):
        check_cancel(cancel)
        part = idx[start:start + _SHAPE_CHUNK]
        # without the noise references: with per-bin noise the reference only sets the units
        sub = meas.select(part, drop_references=True)
        fitted = fit_models(sub, fit_cfg, noise_curve=curve, cancel=cancel)
        for j, p in enumerate(scaled_prediction(sub, fitted, np.arange(len(sub)), 1)):
            pred.append(p * float(fitted.obs_scale[j]))
        if library_needed:
            jac += k1_jacobian(sub, fitted, np.arange(len(sub)))
    obs = [np.asarray(meas.observed[i], dtype=np.float64) for i in idx]
    charge = meas.charges()[idx]
    names = names_all[idx]
    plain = np.array([not f or f not in curve.file_curves() for f in names])
    if plain.any() and curve.n_controls:  # the pre-summed route's proportional term
        var0 = bin_noise(obs, charge, curve, files=names).variances(pred)
        c, c_se, n_groups = presummed_c([obs[j] for j in np.flatnonzero(plain)],
                                        [pred[j] for j in np.flatnonzero(plain)],
                                        [var0[j] for j in np.flatnonzero(plain)])
        if n_groups:
            curve = dataclasses.replace(curve, c2=c * c, c2_se=2.0 * c * c_se,
                                        c2_groups=n_groups)
            log.info("per-bin noise: proportional term c = %.2f %% +- %.2f from the controls' "
                     "residual beyond counting (%d groups of bright bins; this format has no "
                     "scans)", 100 * c, 100 * c_se, n_groups)
        else:
            curve = dataclasses.replace(curve, c2=float("nan"), c2_se=float("nan"), c2_groups=0)
            log.warning("per-bin noise: the proportional term cannot be measured (no scans, "
                        "and no group of control bins bright enough): c = 0 is used, named in "
                        "hxex info")
    if not library_needed:
        return dataclasses.replace(curve, dependability=dependability(curve, None, off=True,
                                                                      null=null))
    var = bin_noise(obs, charge, curve, files=names).variances(pred)
    # the counting expected at the fitted value (the weights take the proportional term at
    # the observed one): what the controls' residuals carry beside the misfit
    counting = bin_noise(pred, charge, curve, files=names).variances(pred)
    library = shape_library(obs, pred, var, [ion_identity(r) for r in meas.random_id[idx]],
                            jacobians=jac, counting=counting)
    checks = dependability(curve, library)
    sizes = [np.sqrt(sum(b.variances)) for b in library.bands if b.state == "measured"]
    log.info("shape misfit measured from %d controls in %d brightness band%s%s: applied to "
             "the population test's simulated one-population spectra", library.n_controls,
             len(library.bands), "s" if len(library.bands) != 1 else "",
             f" ({100 * min(sizes):.1f} to {100 * max(sizes):.1f} % of the envelope)"
             if sizes else "")
    for line in (c.text for c in checks if c.text):
        log.info("noise: %s", line)
    return dataclasses.replace(curve, shape=library, dependability=tuple(checks))


def _dependability_part(result: RunResult, review=None) -> RunResult:
    """The sixth check of the dependability record (:func:`hxex.dependability.controls_two_check`):
    the share of control sets the population test (set) reads at two populations or more,
    with the analysis's default filters; ``result`` with it in its noise curve's record (as
    it is without the test or the curve)."""
    curve = result.fit.noise_curve
    if curve is None or result.population_test is None:
        return result
    from .analysis import SpeciesFilters
    from .analysis.set_test import _tests_and_runs
    from .dependability import controls_two_check
    from .report.results import Results

    try:
        tests, _ = _tests_and_runs(Results.from_run(result, review=review),
                                   filters=SpeciesFilters(), quiet=True)
    except Exception as exc:  # noqa: BLE001 - the record says it was not assessed
        log.debug("control sets not counted for the dependability record: %s", exc)
        return result
    two: Counter = Counter()
    total: Counter = Counter()
    for key, t in tests.items():
        role = getattr(key[6], "role", "") or ""
        if not role or t.K <= 0:
            continue
        total[role] += 1
        two[role] += int(t.K >= 2)
    check = controls_two_check(two, total,
                               null=getattr(result.config.population_test, "null", "simulated"))
    if check.state == "raised":
        log.warning("noise: %s", check.text)
    checks = tuple(c for c in curve.dependability if c.name != "control_sets") + (check,)
    fit = dataclasses.replace(result.fit,
                              noise_curve=dataclasses.replace(curve, dependability=checks))
    return dataclasses.replace(result, fit=fit)


def _warn_own_reference(meas: Measurements, picked, config: RunConfig,
                        noise_curve=None) -> None:
    """Warn when series are fitted without an undeuterated control: each of their spectra is
    then its own noise reference, so its noise is usually set lower than its series' and the
    number of populations can be over-estimated (guide: Analysing part of a dataset). Not with
    per-bin noise (``noise_curve``): each bin's variance is in raw units, so the reference only
    sets the units and cancels from the loss."""
    from .noise import noise_reference_kinds

    if config.fit.noise.sd is not None or noise_curve is not None:  # the reference is not used
        return
    kinds = noise_reference_kinds(meas.data_id, meas.references, meas.role)
    own = sorted(s for s, k in kinds.items() if k == "own spectrum")
    if not own:
        return
    if len(own) == len(kinds) and len(meas.data_id) == 1:  # plainer (audit 2026-11-01, t02)
        log.warning("one spectrum and no undeuterated control: its noise is set from the "
                    "spectrum itself, so the number of populations cannot be judged; fit it with "
                    "its series and an undeuterated control (guide: Analysing part of a "
                    "dataset)")
        return
    if len(own) == len(kinds):
        log.warning("no series has an undeuterated control in this run, so every spectrum is its "
                    "own noise reference (its noise set from its own tallest peak): the number of "
                    "populations can be over-estimated (guide: Analysing part of a dataset)")
        return
    first = {int(d): i for i, d in reversed(list(enumerate(picked.data_id)))}
    names = [f"{picked.sample[first[s]]} {picked.peptide_range[first[s]]} "
             f"{int(picked.charge[first[s]])}+" for s in own[:5]]
    log.warning("%d of %d series have no undeuterated control in this run, so their spectra are "
                "their own noise reference (noise set from their own tallest peak; the number of "
                "populations can be over-estimated): %s%s; series.csv noise_reference lists them",
                len(own), len(kinds), ", ".join(names), ", ..." if len(own) > 5 else "")


def chunk_record(data: Measurements, chunks: Sequence[np.ndarray], budget: int) -> dict:
    """The chunk plan as a bundle records it: the budget and the series of each chunk."""
    ids = np.asarray(data.data_id)
    return {"budget_bytes": int(budget),
            "series": [sorted(int(d) for d in np.unique(ids[rows])) for rows in chunks]}


def recorded_chunks(data: Measurements, record: Mapping | None) -> list[np.ndarray] | None:
    """The chunks of ``record`` (:func:`chunk_record`, from a bundle) as measurement positions
    of ``data``, or None when it does not cover every series of ``data`` exactly once."""
    if not record or not record.get("series"):
        return None
    ids = np.asarray(data.data_id)
    chunks = [np.flatnonzero(np.isin(ids, np.asarray(series, dtype=ids.dtype)))
              for series in record["series"]]
    chunks = [rows for rows in chunks if len(rows)]
    covered = np.concatenate(chunks) if chunks else np.array([], dtype=np.int64)
    if len(covered) != len(ids) or len(np.unique(covered)) != len(ids):
        return None
    return chunks


def _plan(data: Measurements, config: RunConfig, progress_range,
          record: Mapping | None = None) -> _Plan:
    """The chunks of ``data`` (those of a bundle's ``record`` when it covers the data, so a
    resume fits and tests in the chunks of the run) with their progress units."""
    k_max = config.fit.k_max
    itemsize = config.fit.backend.torch_dtype().itemsize
    chunks = recorded_chunks(data, record)
    if chunks is not None:
        budget = int(record.get("budget_bytes") or 0)
    else:
        if record:
            log.info("the bundle's chunk plan does not cover these measurements: planned again")
        budget = default_budget(config)
        chunks = plan_chunks(data, k_max, itemsize, budget, config.max_chunk)
    log.info("%d measurements in %d chunk(s), fitted on %s", len(data), len(chunks),
             config.fit.backend.describe())
    sizes = np.array([len(c) for c in chunks], dtype=float)
    edges = np.concatenate([[0.0], np.cumsum(sizes) / sizes.sum()])
    lo, hi = progress_range
    test = config.population_test
    w_test = (0.0 if test is None or test.null != "simulated"
              else sum(_TEST_WEIGHT + _TEST_WEIGHT_STEP * (k - 1)
                       for k in range(1, config.fit.k_max)) * test.simulations / 20.0)
    w_boot = _BOOTSTRAP_WEIGHT if config.bootstrap is not None else 0.0
    return _Plan(chunks, [data.select(rows) for rows in chunks], edges, lo, hi,
                 (1.0 + w_test) / (1.0 + w_test + w_boot), w_test / (1.0 + w_test),
                 chunk_record(data, chunks, budget))


def _without(plan: _Plan, data: Measurements, rows) -> _Plan:
    """``plan`` without the measurements at ``rows`` (those the previous results give): each
    chunk keeps its other measurements, in order, and the empty ones go; the recorded plan is
    still the whole run's."""
    keep = ~np.isin(np.arange(len(data)), np.asarray(rows, dtype=np.int64))
    chunks = [c[keep[c]] for c in plan.chunks]
    chunks = [c for c in chunks if len(c)]
    sizes = np.array([len(c) for c in chunks], dtype=float)
    edges = (np.concatenate([[0.0], np.cumsum(sizes) / sizes.sum()]) if len(chunks)
             else np.array([0.0, 1.0]))
    return dataclasses.replace(plan, chunks=chunks, subs=[data.select(c) for c in chunks],
                               edges=edges)


def _d2o_fraction(config: RunConfig) -> float:
    """The labelling D2O fraction of the population test's width check."""
    return (config.controls.d2o_fraction if config.controls is not None
            else DEFAULT_D2O_FRACTION)


@contextlib.contextmanager
def _said_later(names=("hxex.controls", "hxex.deamidation", "hxex.quality", "hxex.pipeline")):
    """The loggers ``names`` quiet for a pass whose lines the run says again later (the
    controls and flags of the fits written before the population test: the run's own pass
    after the test says them once)."""
    loggers = [logging.getLogger(name) for name in names]
    before = [logger.disabled for logger in loggers]
    for logger in loggers:
        logger.disabled = True
    try:
        yield
    finally:
        for logger, was in zip(loggers, before, strict=True):
            logger.disabled = was


def _fit_part(
    data: Measurements, config: RunConfig, plan: _Plan, progress, cancel, mz_offset_ppm,
    rates=None, n_sites=None, rt=None, poor_envelope=None, groups=None, charges=None,
    fragments=(), envelope_offset=(None, None), noise_curve=_MEASURE, screened=None,
    claim=None, chosen=None, residues=None, deamidation=None, rt_found=None, drift_unclear=None,
    measurement=None,
    elution_cut=None, precursor=None, reused=None, injection=None, purity=None, early=None,
) -> tuple[list[FitResult], FitResult, ControlTable | None, QualityFlags | None,
           PopulationTest | None]:
    """Fit every chunk (and test it, with the population test: each measurement's K is then
    the test's), then the controls and the quality flags of the merged fit (which do not
    need the bootstrap). ``n_sites`` is the exchangeable sites of every measurement
    (:func:`site_counts`); without it they are read back from ``data.n_max`` (rounded; an ion
    without any site then counts one). ``poor_envelope``: the series whose envelope is poor;
    ``groups``: the molecule of each series (:func:`hxex.controls.series_groups`);
    ``charges``: the peptide of each series and its charge (:func:`hxex.controls.charge_groups`);
    ``envelope_offset``: the picker's m/z check of every measurement, (offset, limit) in ppm
    (:attr:`hxex.picking.BinnedSet.envelope_offset_ppm`); ``claim``: the claims' verdict of
    every measurement's series (:attr:`hxex.picking.BinnedSet.claim`). ``noise_curve``: the
    bundle's per-bin
    noise (:func:`bundle_noise`; None: one sd per spectrum, as measured there); with ``estimate
    = "controls"`` and nothing given it is measured here from every undeuterated control of
    ``data``, once for all the chunks (data without the picker's screens). ``screened``:
    the control spectra the spectrum quality screens remove at the loose level
    (:func:`hxex.analysis.screening.control_removal`), left out of the controls. ``chosen``
    (spectrum id -> K, a review table's choices): fitted whatever the screen says.
    ``deamidation``: the fully deuterated controls' deamidation
    (:func:`hxex.deamidation.deamidation_from_picked`), with ``[run.controls] deamidation``.
    ``measurement``: which spectra are one measurement read twice
    (:func:`hxex.picking.same_measurement`), counted once by the controls (and by the per-bin
    noise measured here). ``reused``
    (:class:`hxex.reuse.Reused`): the previous results' fits (and tests) of the measurements
    ``plan`` leaves out, merged with those fitted here. ``injection``: every
    measurement's injection for ``low_intensity`` (:func:`hxex.quality.injection_keys`)."""
    lo, hi, share, edges = plan.lo, plan.hi, plan.fit_share, plan.edges
    if noise_curve is _MEASURE:  # run() gives its own (None: its rule found too few controls)
        noise_curve = None
        if config.fit.noise.estimate == "controls":
            from .noise import controls_noise
            noise_curve = controls_noise(data.bins, data.observed, data.shapes, data.role,
                                         data.charges(), data.data_id,
                                         measurement=measurement)
    def tail(fits, tests):
        """The merged fit (and test), the controls and the quality flags of ``fits``."""
        nonlocal n_sites
        if reused is not None:
            fit = FitResult.merge([*fits, reused.fit], [*plan.chunks, reused.rows])
            test = (None if reused.test is None or len(tests) != len(plan.subs)
                    else PopulationTest.merge([*tests, reused.test],
                                              [*plan.chunks, reused.rows]))
        else:
            fit = fits[0] if len(fits) == 1 else FitResult.merge(fits, plan.chunks)
            test = None
            if tests:
                test = tests[0] if len(tests) == 1 else PopulationTest.merge(tests, plan.chunks)
        check_cancel(cancel)
        controls = None
        if config.controls is not None:
            if n_sites is None:
                n_sites = np.rint(np.asarray(data.n_max, dtype=float) / config.n_max_factor)
            controls = fit_controls(fit, n_sites, config.controls, rates=rates, rt=rt,
                                    groups=groups, charges=charges, uncorrected=fragments,
                                    screened=screened, residues=residues,
                                    deamidation=deamidation, measurement=measurement)
            if screened is not None and screened.any():
                log.info("controls: %d control spectra left out by the spectrum quality screens "
                         "(the loose level of [analysis.filters] spectrum_quality_filtering)",
                         int(screened.sum()))
        quality = None
        if config.quality is not None:
            from .quality import ion_overlaps, precursor_offsets

            offsets = None if precursor is None else precursor_offsets(fit, *precursor[:2])
            overlaps = None if precursor is None else ion_overlaps(
                data, fit, precursor[0], precursor[1], precursor[2], config.picker)
            quality = assess_quality(data, fit, config.quality, mz_offset_ppm=mz_offset_ppm,
                                     poor_envelope_series=poor_envelope,
                                     envelope_offset_ppm=envelope_offset[0],
                                     envelope_offset_limit_ppm=envelope_offset[1],
                                     rt_found_series=rt_found,
                                     drift_unclear_series=drift_unclear,
                                     elution_cut_spectra=elution_cut,
                                     precursor_offset=offsets, ion_overlap=overlaps,
                                     controls=controls, injection=injection,
                                     skip_series=fragments, purity=purity, claim=claim)
        return fit, controls, quality, test

    fits: list[FitResult] = []
    tests: list[PopulationTest] = []
    testing = config.population_test is not None
    # with the test, the fits and the test's null are stages of their own, each from 0 to 100 %
    # with its own time left: as one stage the fits were its first ~3 % (the null takes ~30
    # times as long), which read 0 % for minutes (owner, 2026-11-08)
    n = len(plan.subs)
    if not testing:
        start_stage(progress, "fit", lo, lo + (hi - lo) * share)
    for j, sub in enumerate(plan.subs):
        check_cancel(cancel)
        a = lo + (hi - lo) * share * edges[j]
        b = lo + (hi - lo) * share * edges[j + 1]
        mid = a + (b - a) * (1.0 - plan.test_share)
        chunk = f", chunk {j + 1} of {n}" if n > 1 else ""
        if testing:
            start_stage(progress, f"fit{chunk}", a, mid)
        required = (np.array([int(chosen.get(str(i), 0)) for i in sub.spectrum_id])
                    if chosen else None)
        part = fit_models(sub, config.fit, progress=_FitSpan(progress, a, mid, config.fit, sub),
                          cancel=cancel,
                          test_screen=testing, noise_curve=noise_curve, required_k=required,
                          cut_k_max=_cut_k_max(config))
        if testing and early is not None and n == 1:
            # the fits written before the test (owner, 2026-12-08): the window shows the
            # spectra while the test runs, K chosen by the criterion until it is done
            start_stage(progress, "controls and quality before the test", mid, mid)
            with _said_later():
                early(*tail([part], [])[:3], mid)
            check_cancel(cancel)
        if testing:
            start_stage(progress, f"population test (self){chunk}", mid, b)
            test = population_test(sub, part, config.population_test,
                                   d2o_fraction=_d2o_fraction(config), test_screen=True,
                                   progress=_Span(progress, mid, b), cancel=cancel)
            part = dataclasses.replace(part, selected_K=test.selected_K.copy())
            tests.append(test)
        fits.append(part)
    at = lo + (hi - lo) * share
    start_stage(progress, "controls and quality", at, at)
    fit, controls, quality, test = tail(fits, tests)
    return fits, fit, controls, quality, test


def _bootstrap_part(
    config: RunConfig, plan: _Plan, fits: Sequence[FitResult], progress, cancel, reused=None
) -> tuple[BootstrapResult | None, dict[int, BootstrapResult] | None]:
    """Bootstrap every chunk from its fit (``fits``, one per chunk) and merge (with the
    previous results' bootstrap of the measurements ``reused`` holds)."""
    if config.bootstrap is None:
        return None, None
    lo, hi, share, edges = plan.lo, plan.hi, plan.fit_share, plan.edges
    boots: list[BootstrapResult] = []
    fixed: list[dict[int, BootstrapResult]] = []
    ks = _bootstrap_ks(config, fits[0] if fits else reused.fit)
    skipped = [k for k in ks if not all(f.fitted(k).all() for f in fits)]
    if skipped:
        log.warning("the screen skipped K = %s for some spectra: the fixed-K bootstrap has no "
                    "values for them (fit without FitConfig.screen for a fixed-K analysis)",
                    ", ".join(map(str, skipped)))
    start_stage(progress, "bootstrap", lo + (hi - lo) * share, hi)
    for j, (sub, fit) in enumerate(zip(plan.subs, fits, strict=True)):
        check_cancel(cancel)
        a = lo + (hi - lo) * (share + (1 - share) * edges[j])
        b = lo + (hi - lo) * (share + (1 - share) * edges[j + 1])
        hook = _Span(progress, a, b)
        if not ks:
            boots.append(bootstrap(sub, fit, config.bootstrap, progress=hook, cancel=cancel))
            continue
        # every selected K must be covered: add the missing ones (not requested for output)
        extra = sorted(set(int(k) for k in fit.selected_K) - set(ks))
        done = bootstrap_by_k(sub, fit, [*ks, *extra], config.bootstrap, progress=hook,
                              cancel=cancel)
        boots.append(selected_from(fit, done))
        fixed.append({k: done[k] for k in ks})
    if reused is not None:
        boot = BootstrapResult.merge([*boots, reused.boot], [*plan.chunks, reused.rows])
        by_k = None
        if ks:
            by_k = {k: BootstrapResult.merge([*(f[k] for f in fixed), reused.by_k[k]],
                                             [*plan.chunks, reused.rows]) for k in ks}
        return boot, by_k
    boot = boots[0] if len(boots) == 1 else BootstrapResult.merge(boots, plan.chunks)
    by_k = None
    if fixed:
        by_k = {k: fixed[0][k] if len(fixed) == 1
                else BootstrapResult.merge([f[k] for f in fixed], plan.chunks) for k in ks}
    return boot, by_k


def _chosen_part(config: RunConfig, data: Measurements, fit: FitResult,
                 by_k: dict[int, BootstrapResult] | None, chosen: Mapping[str, int],
                 progress, cancel) -> dict[int, BootstrapResult] | None:
    """``by_k`` with a bootstrap added, at their chosen K, for the spectra of ``chosen``
    (spectrum id -> K: a review's chosen K) that have none there: a partial fixed-K bootstrap
    (:func:`hxex.bootstrap.scatter`), so a K chosen in the review is shown with errors made
    like every other spectrum's. Spectra the fit does not have, at their selected K, or at a K
    not fitted for them are passed over."""
    if config.bootstrap is None or not chosen:
        return by_k
    wanted = _missing_choices(fit, by_k, chosen)
    if not wanted:
        return by_k
    total = sum(len(r) for r in wanted.values())
    log.info("bootstrapping %d spectra at the K chosen for them in the review", total)
    start_stage(progress, "bootstrap chosen K", *_EXTRA)
    return _bootstrap_at(config, data, fit, by_k, wanted, cancel, progress=progress)


def _bootstrap_at(config: RunConfig, data: Measurements, fit: FitResult,
                  by_k: dict[int, BootstrapResult] | None, wanted: Mapping[int, Sequence[int]],
                  cancel, progress=None) -> dict[int, BootstrapResult]:
    """``by_k`` with the rows of ``wanted`` (K -> rows of ``fit``) bootstrapped at that K, as
    partial fixed-K bootstraps (:func:`hxex.bootstrap.scatter`); ``progress`` on the units
    :data:`_EXTRA`, each K's share by its spectra times K."""
    by_k = dict(by_k or {})
    weights = {k: len(r) * k for k, r in wanted.items()}
    total = float(sum(weights.values())) or 1.0
    at = 0.0
    for k, rows in sorted(wanted.items()):
        check_cancel(cancel)
        rows = np.sort(np.asarray(rows, dtype=np.int64))
        a = _EXTRA[0] + (_EXTRA[1] - _EXTRA[0]) * at / total
        at += weights[k]
        b = _EXTRA[0] + (_EXTRA[1] - _EXTRA[0]) * at / total
        part = bootstrap_by_k(data.select(rows, drop_references=True), fit.select(rows), [k],
                              config.bootstrap, cancel=cancel,
                              progress=None if progress is None else _Span(progress, a, b))[k]
        by_k[k] = scatter(part, rows, len(fit), k, base=by_k.get(k))
    return by_k


def _set_k_wanted(result: RunResult, by_k, review, analysis, averages=None
                  ) -> tuple[dict[int, list[int]], int, int]:
    """The rows of ``result`` that ``[run.bootstrap] set_k`` bootstraps (K -> rows): the
    spectra of the population test's sets that have no bootstrap at a K their set's values come
    from (:func:`hxex.analysis.set_test.set_k_spectra`, with the filters of ``analysis``, an
    :class:`hxex.analysis.AnalysisConfig`, or the defaults; ``averages`` for its second pass);
    with the number of such sets and of their spectra."""
    config = result.config
    if (config.bootstrap is None or not config.bootstrap.set_k
            or result.population_test is None):
        return {}, 0, 0
    from .analysis import SpeciesFilters
    from .analysis.set_test import set_k_spectra
    from .report.results import Results

    filters = getattr(analysis, "filters", None) or SpeciesFilters()
    spectra, n_sets = set_k_spectra(Results.from_run(result, review=review), filters=filters,
                                    exclude_flagged=bool(getattr(analysis, "exclude_flagged",
                                                                 False)), averages=averages,
                                    fragment_flags=_fragment_flags(analysis))
    return _set_k_missing(result.fit, by_k, spectra), n_sets, len(spectra)


def _fragment_flags(analysis) -> tuple[str, ...] | None:
    """The flags whose fragment spectra the analysis ``analysis`` leaves out
    (``[analysis.fragments] leave_out_flags``; None: the default ones)."""
    fragments = getattr(analysis, "fragments", None)
    flags = getattr(fragments, "leave_out_flags", None)
    return None if flags is None else tuple(flags)


def _set_averages(results, analysis) -> dict[tuple, int]:
    """The sets of ``results`` (:class:`hxex.report.Results`) whose average is not the K = 1
    mean, as the analysis ``analysis`` (an :class:`hxex.analysis.AnalysisConfig`; None: the
    defaults) makes them (:func:`hxex.analysis.species.set_average_ks`): the second pass of
    ``set_k``, once the first gave every set at two its K = 2 errors."""
    from .analysis import AnalysisConfig, species_uptake
    from .analysis.species import set_average_ks

    cfg = analysis if analysis is not None else AnalysisConfig()
    ks = tuple(k for k in cfg.ks if k in results.fit.fits)
    if 2 not in ks:
        return {}
    up = species_uptake(results, ks=ks, exclude_flagged=cfg.exclude_flagged,
                        filters=cfg.filters, controls=cfg.controls,
                        min_population=cfg.choice_limits.min_population,
                        populations=cfg.populations)
    return set_average_ks(up)


def _set_k_needed(result: RunResult, by_k, review, analysis) -> bool:
    """Whether ``[run.bootstrap] set_k`` has anything left to bootstrap in ``result`` with the
    bootstraps ``by_k`` (either pass)."""
    first, n_sets, _ = _set_k_wanted(result, by_k, review, analysis)
    if first or not n_sets:
        return bool(first)
    from .report.results import Results

    probe = dataclasses.replace(result, bootstrap_by_k=by_k)
    averages = _set_averages(Results.from_run(probe, review=review), analysis)
    return bool(_set_k_wanted(result, by_k, review, analysis, averages)[0])


def _fixed_part(config: RunConfig, data: Measurements, fit: FitResult,
                by_k: dict[int, BootstrapResult] | None, ks: Sequence[int], progress, cancel
                ) -> dict[int, BootstrapResult] | None:
    """``by_k`` with a bootstrap of every measurement at each K of ``ks`` (the K values
    ``[run.bootstrap] ks`` newly lists): the measurements fitted at it without a bootstrap
    there are bootstrapped (each seeded from its own id, as a run would); those a review's
    chosen K or ``set_k`` bootstrapped there already keep theirs."""
    wanted: dict[int, list[int]] = {}
    for k in ks:
        have = (by_k or {}).get(k)
        rows = [int(i) for i in np.flatnonzero(fit.fitted(k))
                if have is None or not have.covers(int(i))]
        if rows:
            wanted[k] = rows
    if not wanted:
        return by_k
    log.info("adding the bootstrap of every spectrum at %s (%s spectra); the bootstrap there is "
             "kept", ", ".join(f"K = {k}" for k in sorted(wanted)),
             ", ".join(str(len(r)) for _, r in sorted(wanted.items())))
    start_stage(progress, "bootstrap fixed K", *_EXTRA)
    return _bootstrap_at(config, data, fit, by_k, wanted, cancel, progress=progress)


def _set_k_missing(fit: FitResult, by_k, spectra: Mapping[str, Sequence[int]]
                   ) -> dict[int, list[int]]:
    """The rows of ``fit`` (K -> rows) of ``spectra`` (spectrum id -> the K values
    :func:`hxex.analysis.set_test.set_k_spectra` wants) without a bootstrap at one of them."""
    wanted: dict[int, list[int]] = {}
    for k in sorted({int(k) for ks in spectra.values() for k in ks}):
        at = {s: k for s, ks in spectra.items() if k in ks}
        for kk, rows in _missing_choices(fit, by_k, at).items():
            wanted.setdefault(kk, []).extend(rows)
    return wanted


def _set_k_part(result: RunResult, review, analysis, progress, cancel) -> RunResult:
    """``result`` with ``[run.bootstrap] set_k`` done (:func:`_set_k_wanted`): the spectra of
    the population test's sets bootstrapped at the K their set's values come from where they
    have no bootstrap there, in two passes (the sets' numbers; then K = 1 for the sets at two
    whose average, made with the first pass's K = 2 errors, is the K = 1 mean); the log says
    how many and why."""
    from .report.results import Results

    wanted, n_sets, n_spectra = _set_k_wanted(result, result.bootstrap_by_k, review, analysis)
    if not n_sets:
        return result
    total = 0
    start_stage(progress, "bootstrap set K", *_EXTRA)
    if wanted:
        total += sum(len(r) for r in wanted.values())
        log.info("bootstrapping %d spectra of the %d sets of the population test (set) at their "
                 "set's number of populations, where they were selected at another (%s): the "
                 "errors of every set's description and average ([run.bootstrap] set_k)",
                 total, n_sets, ", ".join(f"K={k}: {len(r)}" for k, r in sorted(wanted.items())))
        result = dataclasses.replace(result, bootstrap_by_k=_bootstrap_at(
            result.config, result.measurements, result.fit, result.bootstrap_by_k, wanted,
            cancel, progress=progress))
    averages = _set_averages(Results.from_run(result, review=review), analysis)
    second = _set_k_wanted(result, result.bootstrap_by_k, review, analysis, averages)[0]
    if second:
        total += sum(len(r) for r in second.values())
        if second.get(1):
            log.info("bootstrapping %d spectra of sets at two populations at K = 1: their "
                     "average is the one-population mean (their two positions lie close), "
                     "([run.bootstrap] set_k)", len(second[1]))
        if second.get(2):
            log.info("bootstrapping %d fragment and precursor-ion spectra at K = 2: their "
                     "parent's average comes from two populations far apart, so theirs is "
                     "their own K = 2 population-weighted mean ([run.bootstrap] set_k)",
                     len(second[2]))
        start_stage(progress, "bootstrap set K, at K = 1" if set(second) == {1}
                    else "bootstrap set K, second pass", *_EXTRA)
        result = dataclasses.replace(result, bootstrap_by_k=_bootstrap_at(
            result.config, result.measurements, result.fit, result.bootstrap_by_k, second,
            cancel, progress=progress))
    if not total:
        log.info("the %d spectra of the %d sets of the population test (set) have a bootstrap "
                 "at the K their set's values come from", n_spectra, n_sets)
    return result


def _missing_choices(fit: FitResult, by_k: Mapping[int, BootstrapResult] | None,
                     chosen: Mapping[str, int]) -> dict[int, list[int]]:
    """The rows of ``fit`` whose chosen K (``chosen``, spectrum id -> K) has no bootstrap in
    ``by_k``, by K (see :func:`_chosen_part`)."""
    by_k = by_k or {}
    index = {str(s): i for i, s in enumerate(fit.spectrum_id)}
    wanted: dict[int, list[int]] = {}
    for sid, k in chosen.items():
        i = index.get(str(sid))
        if (i is None or not k or k == fit.selected_K[i] or k not in fit.k_values
                or not fit.fitted(k)[i] or (k in by_k and by_k[k].covers(i))):
            continue
        wanted.setdefault(int(k), []).append(i)
    return wanted


def _unfitted_choices(fit: FitResult, chosen: Mapping[str, int]) -> np.ndarray:
    """For each row of ``fit``, the K chosen for it (``chosen``, spectrum id -> K) when that K,
    or a K between 2 and it, was not fitted for it (the screen skipped it); else 0. A K the
    run never tried is not counted (it cannot be fitted without the run's settings), nor a K
    above 1 for a spectrum fitted through the per-scan cut (K = 1 only: the choice is ignored,
    :meth:`hxex.io.bundle.ReviewTable.effective_K`)."""
    index = {str(s): i for i, s in enumerate(fit.spectrum_id)}
    need = np.zeros(len(fit), dtype=np.int64)
    for sid, k in chosen.items():
        i = index.get(str(sid))
        if i is None or not k or k not in fit.fits or (fit.cut[i] and k > fit.cut_k_max[i]):
            continue
        if any(not fit.fitted(j)[i] for j in fit.k_values if 1 < j <= k):
            need[i] = int(k)
    return need


def _fit_chosen(config: RunConfig, data: Measurements, fit: FitResult,
                chosen: Mapping[str, int], cancel) -> FitResult:
    """``fit`` with the K chosen in a review table (``chosen``) fitted for the spectra the screen
    skipped it for, and every K between 2 and it, as a run with the table would have fitted
    them: their whole series are fitted again without the screen (each measurement is seeded
    from its own id) and only the missing fits are taken; every other fit and the selected K
    stay as they were."""
    need = _unfitted_choices(fit, chosen)
    if not need.any():
        return fit
    rows = np.flatnonzero(np.isin(fit.data_id, np.unique(fit.data_id[need > 0])))
    log.info("fitting the K chosen in the review table for %d spectra the screen skipped it "
             "for (their %d series fitted again without the screen)", int((need > 0).sum()),
             len(np.unique(fit.data_id[rows])))
    sub = dataclasses.replace(config.fit, screen=False, k_max=int(need.max()))
    refit = fit_models(data.select(rows), sub, cancel=cancel, noise_curve=fit.noise_curve,
                       cut_k_max=int(fit.cut_k_max.max()) if len(fit) else 1)
    fits, score = dict(fit.fits), fit.score.copy()
    for k in fit.k_values:
        if k < 2 or k > need.max():
            continue
        cells = np.flatnonzero((k <= need[rows]) & ~fit.fitted(k)[rows])
        if not len(cells):
            continue
        new, at = refit.fits[k], rows[cells]
        arrays = {name: getattr(fits[k], name).copy() for name in _KFIT_ARRAYS}
        for name, values in arrays.items():
            values[at] = getattr(new, name)[cells]
        fits[k] = dataclasses.replace(fits[k], **arrays)
        criterion = getattr(new, fit.config.criterion)[cells]
        score[at, fit.k_values.index(k)] = np.where(new.passes_min_pop[cells], criterion,
                                                    np.inf)
    return dataclasses.replace(fit, fits=fits, score=score)


def _criterion_K(fit: FitResult) -> np.ndarray:
    """Each measurement's K by the fit's criterion (as :func:`hxex.fit.fit_models` chose it),
    whatever a population test made of it since."""
    chosen = [fit.k_values.index(k) for k in fit.config.k_values]
    return np.asarray(fit.config.k_values)[np.argmin(fit.score[:, chosen], axis=1)]


def _cut_k_max(config: RunConfig) -> int:
    """The highest K fitted for a measurement read through the instrument's per-scan cut: 1
    (the K = 1 only rule of HISTORY 308) unless the population test decides the steps above
    it with simulated nulls, which are drawn through the cut (PLAN Next steps 24 step 2):
    then the highest K it decides (the chi-square reference does not know the cut)."""
    test = config.population_test
    if test is None or test.null != "simulated":
        return 1
    return decided_steps(test, tuple(range(1, config.fit.k_max))) + 1


def _test_screened(data: Measurements, fit: FitResult, chosen: Mapping[str, int],
                   cancel) -> FitResult:
    """``fit`` as a run with the population test would have made it: a fit made with the
    criterion's screen (``[run.fit] screen``) skipped K + 1 fits the test's screen makes, and
    made some it skips (:func:`hxex.fit.screen.can_exceed`). The series where the two differ
    (with the K chosen in a review table, ``chosen``, fitted whatever the screen says) are
    fitted again with the test's screen, whole (each measurement is seeded from its own id);
    every other fit stays as it was."""
    from .fit.models import screen_floor
    from .fit.screen import can_exceed

    if not fit.config.screen:
        return fit
    index = {str(s): i for i, s in enumerate(fit.spectrum_id)}
    required = np.zeros(len(fit), dtype=np.int64)
    for sid, k in chosen.items():
        if (i := index.get(str(sid))) is not None and k:
            required[i] = int(k)
    floor = screen_floor(data, fit.config, noise_curve=fit.noise_curve)
    differ = np.zeros(len(fit), dtype=bool)
    for k in sorted(fit.k_values):
        if k < 2:
            continue
        passed = can_exceed(fit.fits[k - 1].nll, floor) | (required >= k)
        differ |= passed != fit.fitted(k)
    if not differ.any():
        return fit
    rows = np.flatnonzero(np.isin(fit.data_id, np.unique(fit.data_id[differ])))
    log.info("population test (self): the fits were made with the criterion's screen; %d "
             "series whose fits the test's screen makes differently are fitted again with it",
             len(np.unique(fit.data_id[rows])))
    refit = fit_models(data.select(rows), fit.config, test_screen=True, cancel=cancel,
                       noise_curve=fit.noise_curve,
                       required_k=required[rows] if required.any() else None,
                       cut_k_max=int(fit.cut_k_max.max()) if len(fit) else 1)
    others = np.setdiff1d(np.arange(len(fit)), rows)
    if not len(others):
        return refit
    return FitResult.merge([fit.select(others), refit], [others, rows])


def _fit_moves(stored: FitConfig, wanted: FitConfig, path) -> bool:
    """Whether ``hxex resume`` brings a bundle fitted with ``stored`` to ``wanted``'s
    ``k_max`` (False: the same K; ValueError: other fit settings differ, run again)."""
    def settings(c: FitConfig) -> dict:
        return {k: v for k, v in c.to_dict().items() if k not in ("k_max", "backend")}

    if settings(stored) != settings(wanted):
        differ = sorted(k for k, v in settings(wanted).items() if settings(stored).get(k) != v)
        raise ValueError(f"{path}: the bundle's fits were made with other [run.fit] settings "
                         f"({', '.join(differ)}); only more or fewer K (k_max) can be added to "
                         "them: run again with these settings")
    return stored.k_max != wanted.k_max


def _extended_fit(data: Measurements, config: RunConfig, fit: FitResult, progress, cancel,
                  progress_range: tuple[float, float]) -> tuple[FitResult, dict]:
    """``fit`` brought to ``config.fit``'s ``k_max`` (fitted with the same settings but
    another): the K it lacks fitted, in chunks planned for the new ``k_max``, those above
    dropped (:func:`hxex.fit.fit_models` with ``previous``); each K is fitted the same whatever
    ``k_max`` is, so the result is the one a run gives. ``(fit, chunk plan record)``."""
    plan = _plan(data, config, progress_range)
    start_stage(progress, "fit", plan.lo, plan.hi)
    testing = config.population_test is not None
    parts = []
    for j, (rows, sub) in enumerate(zip(plan.chunks, plan.subs, strict=True)):
        check_cancel(cancel)
        span = _Span(progress, plan.lo + (plan.hi - plan.lo) * plan.edges[j],
                     plan.lo + (plan.hi - plan.lo) * plan.edges[j + 1])
        parts.append(fit_models(sub, config.fit, progress=span, cancel=cancel,
                                test_screen=testing, noise_curve=fit.noise_curve,
                                previous=fit.select(rows), cut_k_max=_cut_k_max(config)))
    merged = parts[0] if len(parts) == 1 else FitResult.merge(parts, plan.chunks)
    return merged, plan.record


def _test_part(data: Measurements, config: RunConfig, fit: FitResult, progress, cancel,
               progress_range: tuple[float, float], record: Mapping | None = None,
               previous: PopulationTest | None = None
               ) -> tuple[FitResult, PopulationTest]:
    """The population test of ``fit`` (made from ``data`` as a run with the test makes it),
    in the run's chunks (``record``, a bundle's chunk plan, when it covers the data):
    ``(fit with the test's K selected, test)``. ``previous`` (the bundle's test of the same
    spectra) gives the null simulations it holds that the new test can keep
    (:func:`hxex.population_test.population_test`)."""
    plan = _plan(data, config, progress_range, record)
    fit = dataclasses.replace(fit, selected_K=_criterion_K(fit))
    start_stage(progress, "population test (self)", plan.lo, plan.hi)
    tests = []
    for j, (rows, sub) in enumerate(zip(plan.chunks, plan.subs, strict=True)):
        check_cancel(cancel)
        span = _Span(progress, plan.lo + (plan.hi - plan.lo) * plan.edges[j],
                     plan.lo + (plan.hi - plan.lo) * plan.edges[j + 1])
        tests.append(population_test(sub, fit.select(rows), config.population_test,
                                     d2o_fraction=_d2o_fraction(config), test_screen=True,
                                     progress=span, cancel=cancel,
                                     previous=None if previous is None
                                     else previous.select(rows)))
    test = tests[0] if len(tests) == 1 else PopulationTest.merge(tests, plan.chunks)
    return dataclasses.replace(fit, selected_K=test.selected_K.copy()), test


def _patched_bootstrap(config: RunConfig, data: Measurements, fit: FitResult,
                       boot: BootstrapResult | None,
                       by_k: Mapping[int, BootstrapResult] | None, cancel
                       ) -> BootstrapResult | None:
    """``boot`` (a bootstrap at each measurement's selected K) brought to the K of ``fit``:
    the measurements whose K changed take the fixed-K bootstrap at their new K where ``by_k``
    has one, else a bootstrap of their own at it (each measurement is seeded from its own id,
    so the values are those a run with this K gives); the others keep theirs."""
    if boot is None:
        return None
    changed = boot.selected_K != fit.selected_K
    if not changed.any():
        return boot
    keep = np.flatnonzero(~changed)
    parts, where = [boot.select(keep)], [keep]
    made = 0
    for k in sorted(set(int(k) for k in fit.selected_K[changed])):
        rows = np.flatnonzero(changed & (fit.selected_K == k))
        held = (by_k or {}).get(k)
        if held is not None and same_values(held.config, boot.config):
            covered = np.array([held.covers(int(i)) for i in rows], dtype=bool)
        else:
            covered = np.zeros(len(rows), dtype=bool)
        if covered.any():
            parts.append(held.select(rows[covered]))
            where.append(rows[covered])
        rest = rows[~covered]
        if len(rest):
            check_cancel(cancel)
            parts.append(bootstrap_by_k(data.select(rest, drop_references=True),
                                        fit.select(rest), [k], config.bootstrap,
                                        cancel=cancel)[k])
            where.append(rest)
            made += len(rest)
    log.info("bootstrap: %d spectra changed K; %d took the fixed-K "
             "bootstrap at their new K, %d were bootstrapped at it", int(changed.sum()),
             int(changed.sum()) - made, made)
    return BootstrapResult.merge(parts, where)


def _review_choices(review) -> dict[str, int]:
    """The K a (carried-over or stored) review layer chooses, by spectrum (current entries)."""
    if review is None:
        return {}
    return {str(s): int(k) for s, k, stale in zip(review.spectrum_id, review.k_override,
                                                  review.stale, strict=True)
            if k and not stale}


def analyse(
    data: Measurements,
    config: RunConfig,
    *,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    progress_range: tuple[float, float] = (0.0, float(UNITS)),
    mz_offset_ppm: np.ndarray | None = None,
    envelope_offset_ppm: np.ndarray | None = None,
    envelope_offset_limit_ppm: np.ndarray | None = None,
    claim: np.ndarray | None = None,
) -> tuple[
    FitResult,
    BootstrapResult | None,
    dict[int, BootstrapResult] | None,
    ControlTable | None,
    QualityFlags | None,
]:
    """Fit (and bootstrap) ``data`` in chunks of whole series, then the controls and the quality
    flags of the merged result (``mz_offset_ppm``, the picker's offset of every measurement,
    for the m/z screen; ``envelope_offset_ppm`` and ``envelope_offset_limit_ppm``, the
    picker's m/z check, for ``off_mz``; ``claim``, the picker's claims, for ``other_ion``,
    ``isomer_overlap`` and ``shared_cluster``). The chunking does not change the result."""
    plan = _plan(data, config, progress_range)
    fits, fit, controls, quality, _ = _fit_part(
        data, config, plan, progress, cancel, mz_offset_ppm,
        envelope_offset=(envelope_offset_ppm, envelope_offset_limit_ppm), claim=claim)
    boot, by_k = _bootstrap_part(config, plan, fits, progress, cancel)
    return fit, boot, by_k, controls, quality


def with_control_roles(data, config: RunConfig):
    """``data`` (a :class:`~hxex.spectra.SpectrumSet` or a :class:`~hxex.picking.BinnedSet`)
    with the spectra at the controls' ``undeut_at`` and ``fulldeut_at`` given that role as well
    (:func:`hxex.controls.apply_control_roles`); unchanged when neither is set."""
    c = config.controls
    if not isinstance(c, ControlConfig) or (c.undeut_at is None and c.fulldeut_at is None):
        return data
    return dataclasses.replace(data, role=apply_control_roles(data.role, data.time, c,
                                                              where="[run.controls]"))


def resolve_controls(config: RunConfig, data, source: Mapping | None = None
                     ) -> tuple[RunConfig, ControlsChoice]:
    """``config`` with its ``controls`` decided for ``data`` (a
    :class:`~hxex.spectra.SpectrumSet` or a :class:`~hxex.picking.BinnedSet`, after
    ``[[input.exclude]]``, with its control roles), and the choice
    (:func:`hxex.controls.choose_controls`): ``"auto"`` becomes the default control settings
    when the spectra hold undeuterated and fully deuterated controls of the peptides, else None
    (no correction); set controls stay as they are. ``source`` (the read record) names the
    fragment-scan series, which never count (default: ``data.source`` when it has one)."""
    from .io.mzml import fragment_series

    if source is None:
        source = getattr(data, "source", None)
    c = config.controls
    setting = AUTO if c == AUTO else ("off" if c is None else "on")
    choice = choose_controls(
        data.role, data.sample, data.peptide, data.modification, data.charge, data.data_id,
        fragments=fragment_series(source), setting=setting,
        d2o_fraction=c.d2o_fraction if isinstance(c, ControlConfig) else None)
    if setting == AUTO:
        config = dataclasses.replace(config, controls=ControlConfig() if choice.on else None)
    return config, choice


def bundle_controls(path: str | Path, controls) -> tuple[ControlConfig | None, ControlsChoice]:
    """The control settings ``controls`` (a run's: ``"auto"``, the settings, or None) give the
    bundle at ``path``, decided from its picked spectra as :func:`run` decides from the spectra
    it reads (:func:`resolve_controls`), and the choice. ValueError when the bundle has no
    picked spectra."""
    from .io.bundle import open_bundle

    with open_bundle(path) as b:
        binned, source = b.binned(), b.spectra_source()
    if binned is None:
        raise ValueError(f"{path}: the bundle has no picked spectra to decide its controls from")
    config, choice = resolve_controls(RunConfig(controls=controls), binned, source)
    return config.controls, choice


COPY_RULES_FILE = "duplicate_spectra_exclude.toml"
"""The file :func:`refuse_copies` writes beside the bundle: one ``[[input.exclude]]`` rule for
the copy of every pair, ready to paste into the project file."""


def copy_rules(picked: BinnedSet, pairs: Sequence[tuple[int, int]]) -> list[str]:
    """One ``[[input.exclude]]`` rule per pair (``(first, copy)``, :func:`hxex.picking.
    copies_in_one_series`) that leaves out the copy and keeps the first, as the lines of a
    project file: the ``spectrum_id`` and a note naming the spectrum it matches."""
    from .config import toml_value

    lines: list[str] = []
    for first, copy in pairs:
        note = f"same measurement as {picked.spectrum_id[first]}"
        lines += ["[[input.exclude]]", f"spectrum_id = {toml_value(str(picked.spectrum_id[copy]))}",
                  f"note = {toml_value(note)}", ""]
    return lines[:-1]


def refuse_copies(picked: BinnedSet, measurement=None, *, shown: int = 5,
                  out: str | Path | None = None, rules_shown: int = 20) -> None:
    """Refuse (:class:`hxex.io.ReadError`) spectra of one series (sample, ion, and condition)
    that are one measurement (:func:`hxex.picking.copies_in_one_series`: identical picked
    peaks): a file copied under another name, or one file read twice for a sample, would count
    as two replicates (or a replicate and a control) and shrink the errors. The message names
    the first ``shown`` pairs by spectrum id and file. One file read for several samples (a
    pooled project's shared controls), or one undeuterated file read for several conditions of
    a sample, is allowed: each counts once where those are pooled.

    The message ends with the ``[[input.exclude]]`` rules that leave out the copy of each pair
    (the first ``rules_shown`` pairs; every one when there are fewer), each on its own lines to
    paste into the project file, and every pair's rule is written to
    :data:`COPY_RULES_FILE` in the folder of ``out`` (the bundle) when that is given."""
    pairs = copies_in_one_series(picked, measurement)
    if not pairs:
        return
    from .io.errors import ReadError

    def name(i: int) -> str:
        file = str(picked.file[i])
        return f"{picked.spectrum_id[i]}" + (f" (file {file})" if file else "")

    lines = [f"  {name(i)} and {name(j)}" for i, j in pairs[:shown]]
    more = len(pairs) - shown
    samples = sorted({str(picked.sample[i]) for i, _ in pairs})
    rules = copy_rules(picked, pairs)
    written = ""
    if out is not None:
        target = Path(out).resolve().parent / COPY_RULES_FILE
        try:
            head = ("# One rule per pair of spectra that are the same measurement: it leaves\n"
                    "# out the copy and keeps the first. Paste into the project file, or\n"
                    "# delete a rule to keep that copy (it then counts as another replicate).\n")
            target.write_text(head + "\n".join(rules) + "\n", encoding="utf-8")
            written = str(target)
        except OSError:
            written = ""
    n_shown = min(len(pairs), rules_shown)
    leave = copy_rules(picked, pairs[:n_shown])
    raise ReadError(
        f"{len(pairs)} spectr{'um' if len(pairs) == 1 else 'a'} of sample "
        f"{', '.join(samples)} {'is' if len(pairs) == 1 else 'are'} the same measurement as "
        "another spectrum of the same series (the same ion and condition, with identical "
        "picked peaks): a file copied under another name, or one file read twice for a "
        "sample, as two replicates or a replicate and a control:\n" + "\n".join(lines)
        + (f"\n  and {more} more" if more > 0 else "")
        + "\nRemove the copy, list the file once for the sample, or leave one of each pair out "
        "with an [[input.exclude]] rule (one file read for several samples, or one "
        "undeuterated file for several conditions, is allowed).\n"
        "To leave out the copy of " + ("the pair" if len(pairs) == 1 else
                                       f"each of the {len(pairs)} pairs")
        + " and keep the first, add this to the project file:\n"
        + "\n".join(leave)
        + (f"\n(and {len(pairs) - n_shown} more pairs)" if len(pairs) > n_shown else "")
        + (f"\nThe rules for every pair are also in {written}" if written else ""))


def _control_inputs(picked: BinnedSet, measurements: Measurements, config: RunConfig,
                    source: Mapping | None, measurement=None) -> dict[str, Any]:
    """What :func:`hxex.controls.fit_controls` takes besides the fit, as :func:`run` makes it
    from the picked spectra (``picked``, those measured) and the read record (``source``):
    ``rates``, ``rt``, ``groups``, ``charges``, ``fragments``, ``residues``, ``screened``,
    ``deamidation`` and ``measurement`` (:func:`hxex.picking.same_measurement`; computed from
    ``picked`` when not given).
    :func:`resume_bootstrap` makes them again from a bundle to recompute its controls."""
    from .analysis.screening import control_removal
    from .io.mzml import fragment_series

    rates = control_rates(picked, config)
    scan_fragments = fragment_series(source)
    charges = charge_groups(picked.sample, picked.peptide, picked.modification, picked.charge,
                            picked.data_id, scan_fragments)
    fragments = fragment_ids(picked.modification, picked.data_id, scan_fragments)
    residues = series_residues(picked.peptide, picked.modification, picked.start_seq,
                               picked.data_id, nterm_subtract=config.picker.nterm_subtract,
                               rules=config.picker.amide_rules, registry=config.registry,
                               fragments=scan_fragments)
    screened = control_removal(picked, fragments)
    deamidation = None
    if config.controls is not None and config.controls.deamidation:
        from .deamidation import deamidation_from_picked
        deamidation = deamidation_from_picked(
            picked, measurements.spectrum_id, measurements.role, ~screened, charges, residues,
            min_share=config.controls.deamidation_min_share, registry=config.registry)
    return {"rates": rates,
            "rt": series_rt(picked.data_id, picked.rt) if rates is not None else None,
            "groups": series_groups(picked.peptide, picked.modification, picked.charge,
                                    picked.data_id),
            "charges": charges, "fragments": fragments, "residues": residues,
            "screened": screened, "deamidation": deamidation,
            "measurement": (same_measurement(picked) if measurement is None
                            else measurement)}


def site_counts(binned: BinnedSet, config: RunConfig) -> np.ndarray:
    """The exchangeable sites of every spectrum of ``binned``, ``(M,)`` integers: the backbone
    amides of its peptide and ion type plus its user ``Hex`` sites (they stand for exchangeable
    amides on a modification), as :meth:`hxex.fit.Measurements.from_binned` counts
    them for ``n_max`` (0 for an ion without any site, which the controls flag ``no_amides``)."""
    cache: dict[tuple[str, str], int] = {}
    out = np.zeros(len(binned), dtype=np.int64)
    for i, (pep, mod) in enumerate(zip(binned.peptide, binned.modification, strict=True)):
        key = (str(pep), str(mod))
        if key not in cache:
            spec = chem.parse_modification(key[1])
            cache[key] = chem.exchangeable_sites(
                key[0], mod=spec, ion_type=spec.ion_type,
                nterm_subtract=config.picker.nterm_subtract, rules=config.picker.amide_rules,
                registry=config.registry)
        out[i] = cache[key]
    return out


def control_rates(binned: BinnedSet, config: RunConfig) -> dict | None:
    """The intrinsic rates at the quench conditions of every series' amides, when the controls
    fall back to theoretical back-exchange (``fd_fallback='kint'``); else None."""
    c = config.controls
    if c is None or c.fd_mode != "kint":
        return None
    return series_rates(binned.peptide, binned.modification, binned.data_id, c.quench,
                        nterm_subtract=config.picker.nterm_subtract,
                        rules=config.picker.amide_rules, registry=config.registry)


def run(
    data: SpectrumSet | BinnedSet,
    config: RunConfig = RunConfig(),  # noqa: B008
    *,
    out: str | Path | None = None,
    project: str | None = None,
    notes: str = "",
    overwrite: bool = False,
    keep_previous: bool = False,
    keep_spectra: bool = True,
    exclude: Sequence = (),
    view_exclude: Sequence = (),
    project_file: Mapping | None = None,
    chosen_k: Mapping[str, int] | None = None,
    review_table: str | Path | None = None,
    reuse: bool = True,
    analysis=None,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
) -> RunResult:
    """Run the whole analysis on raw spectra (picked here) or on an already picked set.

    ``exclude`` (:class:`hxex.exclusions.Exclusion` rules, ``[[input.exclude]]``) leaves the
    spectra it matches out before anything else: they are stored with the raw spectra but not
    picked or fitted, and the bundle records the rules and the spectra they left out.
    ``view_exclude`` (``[[review.exclude]]``) treats its spectra as rejected in the figures
    of :meth:`RunResult.write_figures` (in memory; the fits are kept). A run draws no figures.
    The undeuterated controls the review rejects (the carried-over review, the project's review
    table ``review_table``, and ``view_exclude``) are left out of the per-bin noise.

    Spectra flagged ``empty`` (and ``no_signal`` if ``config.drop_no_signal``), and spectra without
    a bin, are dropped and recorded. With ``out`` the results bundle is written there (with the raw
    spectra if the input was a :class:`SpectrumSet` and ``keep_spectra``). An existing ``out`` is
    refused before anything is fitted unless ``overwrite`` or ``keep_previous``. With
    ``overwrite`` the bundle there is replaced (its files; files of your own in the directory
    stay) and its review layer carried over, with the entries this run cannot apply marked
    stale (see :class:`~hxex.io.ReviewTable`); with ``keep_previous`` it is first moved to its next
    generation (``name.N``, with its ``name_tables`` and ``name_figures`` folders; see
    :func:`hxex.io.keep_previous`) before anything is read or fitted, so that a folder that
    cannot be moved stops the run with nothing changed. Either way the new
    manifest records what was replaced, what changed and the review carried (its
    ``provenance``). ``project_file`` (:func:`hxex.config.project_record`) records the
    project file's other settings in the bundle, beside the run settings. With a bootstrap, the
    spectra shown at a K other than the fit's choice (``chosen_k``, spectrum id -> K, from a
    review table, and the carried-over review's chosen K) are bootstrapped at that K as well,
    so their errors are made like every other's. With ``reuse`` (the default), a run that
    replaces a bundle (``overwrite`` or ``keep_previous``) takes its fit, population test and
    bootstrap of every spectrum whose input is unchanged instead of fitting it again
    (:mod:`hxex.reuse`); everything that uses all the spectra is worked out again. With the
    population test and ``[run.bootstrap] set_k``, the spectra of its sets are bootstrapped at
    the K their set's values come from too (:func:`hxex.analysis.set_test.set_k_spectra`), the
    sets being those of ``analysis`` (an :class:`hxex.analysis.AnalysisConfig`: its filters;
    None: the defaults).
    Raises ValueError if nothing is left.
    """
    commit()  # the code this run starts with, not the checkout's state when it writes
    previous, review = (_previous(out, overwrite or keep_previous) if out is not None
                        else (None, None))
    moved = None
    # spectra taken from the bundle this run replaces (hxex run without a read: hxex.stored_read)
    where = (getattr(data, "source", None) or {}).get("stored_in")
    taken = bool(previous is not None and where
                 and Path(where).resolve() == Path(out).resolve())
    if previous is not None and keep_previous:
        # before anything is read or fitted (audit 2026-11-01 High 4): a folder that cannot be
        # moved stops the run with everything where it was, and a run that fails later leaves
        # the earlier results whole at their generation
        from .io.bundle import keep_previous as move_previous

        moved = move_previous(out)
        data = _stored_moved(data, out, moved)
    # every spectrum, for the bundle, with the readers' roles: the promotion of [run.controls]
    # undeut_at/fulldeut_at is applied again from the settings of every run
    stored = data if isinstance(data, SpectrumSet) else None
    data = with_control_roles(data, config)
    excluded = None
    if exclude:
        from .exclusions import exclusion_mask, exclusion_record

        reader = (data.source or {}).get("reader") if isinstance(data, SpectrumSet) else None
        read = (data.source or {}) if isinstance(data, SpectrumSet) else {}
        mask, counts = exclusion_mask(exclude, data, reader, "input.exclude",
                                      read_samples=read.get("samples"))
        excluded = exclusion_record(exclude, counts, np.asarray(data.spectrum_id)[mask])
        if mask.all():
            raise ValueError("[[input.exclude]] leaves no spectrum to fit")
        if mask.any():
            log.info("[[input.exclude]]: %d of %d spectra left out (stored, not fitted)",
                     int(mask.sum()), len(mask))
            data = data.select(~mask)
    # the back-exchange correction: "auto" (a project file without [run] controls) is decided
    # by the spectra read, and said either way (owner, 2026-11-09)
    config, choice = resolve_controls(config, data)
    log.info("back-exchange correction: %s", choice.describe())
    raw = data if isinstance(data, SpectrumSet) else None
    if raw is not None and raw.source and raw.source.get("stored_in"):
        _check_stored_windows(raw.source, config)
    if config.envelope.mode != "theory" and raw is None:
        raise ValueError(f"envelope mode {config.envelope.mode!r} needs the raw spectra "
                         "(a SpectrumSet), not a picked set")
    pick_share = 0.05 if raw is not None else 0.0
    envelope_share = 0.03 if raw is not None and config.envelope.mode != "theory" else 0.0
    envelopes, clusters, shapes = None, None, None
    measure = None
    stored_picking = _stored_picking(raw, config) if raw is not None else None
    if stored_picking is not None:  # the bundle's picking, as picking again would give it
        binned, measure, envelopes = stored_picking
        if envelopes is not None:
            shapes = {int(d): envelopes.fit_shape[envelopes.shape_offsets[i]:
                                                  envelopes.shape_offsets[i + 1]]
                      for i, d in enumerate(envelopes.data_id)}
        raw_for_picking = None
    else:
        raw_for_picking = raw
    if raw_for_picking is not None:
        measure = choose_measure(raw, config.picker, registry=config.registry)
        log.info("picking: the bins take %s", measure.describe())
    if raw_for_picking is not None and config.envelope.mode != "theory":
        groups = None
        if config.envelope.share:
            from .io.mzml import envelope_groups

            groups = envelope_groups(raw.source)
            if not groups:
                log.warning("envelope share: the spectra were not read from scan files, so "
                            "every series keeps its own envelope")
        start_stage(progress, "envelope", 0.0, UNITS * envelope_share)
        envelopes, by_series = series_envelopes(
            raw, config=config.envelope,
            fallback_time=config.envelope_fallback_time, picker=config.picker,
            registry=config.registry, groups=groups,
            progress=_Span(progress, 0.0, UNITS * envelope_share), cancel=cancel,
            measure=measure,
        )
        clusters = {d: e.clusters for d, e in by_series.items()}
        shapes = {d: e.fit_shape for d, e in by_series.items()}
        n_back = int(np.isin(envelopes.source, ("fallback", "theory")).sum())
        if n_back:
            log.warning("%d of %d series took their envelope from the fallback or the theory",
                        n_back, len(envelopes))
        if config.envelope.share:
            shared = envelopes.source == "shared"
            log.info("%d series share an envelope with another condition, %d without "
                     "references of their own", int(shared.sum()),
                     int((shared & (envelopes.n_reference == 0)).sum()))
        n_poor = int(envelopes.poor.sum())
        if n_poor:
            log.warning("%d of %d series have a poor envelope (flagged poor_envelope)", n_poor,
                        len(envelopes))
    if raw_for_picking is not None:
        start_stage(progress, "pick", UNITS * envelope_share,
                    UNITS * (envelope_share + pick_share))
        binned = pick_spectra(
            raw, config.picker, registry=config.registry, clusters=clusters,
            progress=_Span(progress, UNITS * envelope_share,
                           UNITS * (envelope_share + pick_share)), cancel=cancel,
            measure=measure,
        )
        pick_share += envelope_share
    elif stored_picking is None:
        binned = data
    drop_empty = np.asarray(binned.empty, dtype=bool)
    drop_nosig = np.asarray(binned.no_signal, dtype=bool) & config.drop_no_signal
    has_bins = np.diff(binned.offsets) > 0
    kept = ~drop_empty & ~drop_nosig & has_bins
    reason = _drop_reasons(binned, kept)
    if not kept.any():
        raise ValueError("every spectrum was dropped (empty, without signal or without bins)")
    if (~kept).any():
        log.warning("dropped %d of %d spectra: %d empty, %d without signal, %d without bins",
                    int((~kept).sum()), len(kept), int((reason == "empty").sum()),
                    int((reason == "no_signal").sum()), int((reason == "no_bins").sum()))
    picked = binned.select(kept)
    measurement = same_measurement(picked)
    refuse_copies(picked, measurement, out=out)
    from .io.mzml import kinetics_spectra, scan_file_names

    measurements = Measurements.from_binned(
        picked, n_max_factor=config.n_max_factor,
        nterm_subtract=config.picker.nterm_subtract,
        amide_rules=config.picker.amide_rules, registry=config.registry, shapes=shapes,
        kinetics=None if raw is None else kinetics_spectra(raw.source, picked.spectrum_id),
        file=None if raw is None else scan_file_names(raw.source, picked.spectrum_id),
    )
    if chosen_k:  # a review table naming scans this run no longer sums (a new window)
        from .review_table import moved_choices

        chosen_k = moved_choices(chosen_k, measurements.spectrum_id,
                                 None if raw is None else raw.source)
    from .review_table import ReviewSettings, rejected_spectra

    # the review's rejections (the replaced bundle's, the project's table, [[review.exclude]]):
    # rejected undeuterated controls are left out of the per-bin noise
    rejected = rejected_spectra(
        ReviewSettings(table=None if review_table is None else str(review_table),
                       exclude=tuple(view_exclude)),
        picked, stored=review, source=None if raw is None else raw.source)
    # a stage of its own in the progress (no units: it is quick next to the fits), so the
    # window's stage row can mark it (owner, 2026-12-08: other programs call it so too)
    start_stage(progress, "estimating noise", UNITS * pick_share, UNITS * pick_share)
    noise_curve = bundle_noise(picked, measurements, config, measurement, rejected,
                               source=None if raw is None else raw.source, cancel=cancel)
    if reuse and previous is not None:  # a curve hardly moved: the replaced bundle's kept
        from .reuse import kept_curve

        noise_curve = kept_curve(moved if moved is not None else out, noise_curve)
    _warn_own_reference(measurements, picked, config, noise_curve)
    plan = _plan(measurements, config, (UNITS * pick_share, float(UNITS - _FINISH)))
    reused, redone = None, []
    if reuse and previous is not None:
        from .reuse import describe, reused_fits

        reused = reused_fits(moved if moved is not None else out, measurements, config,
                             noise_curve, merge_choices(chosen_k))
        if reused is not None:
            log.info("%s", describe(reused, len(measurements)))
            reused, redone = _updated_part(
                measurements, config, reused, merge_choices(chosen_k), progress, cancel,
                (plan.lo, plan.lo + (plan.hi - plan.lo) * plan.fit_share))
            plan = _without(plan, measurements, reused.rows)
    from .io.drift_gate import unclear_series
    from .io.mzml import elution_cut_spectra
    from .io.retention_search import moved_series

    source = None if raw is None or raw.source is None else dict(raw.source)

    def provenance_for(review):
        """The provenance of the results written with ``review`` (None: a new bundle)."""
        provenance = None
        if previous is not None:
            from .io.bundle import provenance_of

            provenance = provenance_of(
                previous, out, moved_to=moved, review=review,
                new_configs={"run": config.to_dict(), "spectra_source": source})
            # how many spectra kept the replaced bundle's fits (hxex.reuse)
            provenance["fits_reused"] = 0 if reused is None else len(reused)
            provenance["spectra"] = len(measurements)
            if taken:  # the input was not read again: the replaced bundle's spectra were taken
                provenance["spectra_taken"] = True
            if reused is not None and reused.made_with:  # kept from other software, same engine
                provenance["fits_reused_made_with"] = list(reused.made_with)
            provenance["redone"] = list(redone)
            provenance["fresh"] = not reuse
            # one entry per update: the earlier ones, each as its manifest recorded it
            before = dict(previous.get("provenance") or {})
            provenance["history"] = [*before.pop("history", ()), *([before] if before else [])]
        return provenance

    spectra = stored if keep_spectra else None
    written = {"overwrite": overwrite}

    def result_of(fit, controls, quality, test) -> RunResult:
        return RunResult(
            config=config, binned=binned, kept=kept, dropped_reason=reason,
            measurements=measurements, fit=fit, bootstrap=None, bootstrap_by_k=None,
            controls=controls, quality=quality, envelopes=envelopes,
            spectra_source=None if source is None else dict(source),
            excluded=excluded, view_exclude=tuple(view_exclude),
            project_file=None if project_file is None else dict(project_file),
            population_test=test, peak_measure=measure, chunk_plan=plan.record,
            controls_choice=choice.to_dict(),
        )

    def early(fit, controls, quality, at) -> None:
        """The fits written before the population test (owner, 2026-12-08), marked as waiting
        for it (and the bootstrap): the window shows the spectra while the test runs."""
        if out is None:
            return
        first = result_of(fit, controls, quality, None)
        carried = _review_for(review, fit, first.spectra_source)
        start_stage(progress, "write fits before the test", at, at)
        first.write(out, spectra=spectra, project=project, notes=notes,
                    overwrite=written["overwrite"],
                    pending=("population_test",
                             *(("bootstrap",) if config.bootstrap is not None else ())),
                    review=carried, provenance=provenance_for(carried))
        written["overwrite"] = True

    record = {} if raw is None or raw.source is None else raw.source
    inputs = _control_inputs(picked, measurements, config,
                             None if raw is None else raw.source, measurement)
    poor = None if envelopes is None else envelopes.data_id[envelopes.poor]
    fits, fit, controls, quality, test = _fit_part(measurements, config, plan, progress, cancel,
                                             binned.mz_offset_ppm[kept], inputs["rates"],
                                             site_counts(picked, config), rt=inputs["rt"],
                                             poor_envelope=poor, groups=inputs["groups"],
                                             charges=inputs["charges"],
                                             fragments=inputs["fragments"],
                                             residues=inputs["residues"],
                                             deamidation=inputs["deamidation"],
                                             measurement=inputs["measurement"],
                                             screened=inputs["screened"],
                                             envelope_offset=(
                                                 binned.envelope_offset_ppm[kept],
                                                 binned.envelope_offset_limit_ppm[kept]),
                                             claim=binned.claim[kept],
                                             noise_curve=noise_curve,
                                             chosen=merge_choices(chosen_k),
                                             rt_found=moved_series(
                                                 record.get("retention_search")),
                                             drift_unclear=unclear_series(
                                                 record.get("drift_gate")),
                                             elution_cut=elution_cut_spectra(record),
                                             precursor=(record, binned.label[kept],
                                                        _bin_mz(binned, kept)),
                                             reused=reused,
                                             injection=injection_keys(
                                                 binned, np.flatnonzero(kept), record),
                                             purity=(None if binned.purity is None
                                                     else binned.purity[kept]),
                                             early=early)
    overwrite = written["overwrite"]
    result = result_of(fit, controls, quality, test)
    review = _review_for(review, fit, result.spectra_source)
    result = _dependability_part(result, review)
    provenance = provenance_for(review)
    checkpoint = out is not None and config.bootstrap is not None
    if checkpoint:  # the fits are kept if the bootstrap is stopped or fails
        check_cancel(cancel)
        at = plan.lo + (plan.hi - plan.lo) * plan.fit_share
        start_stage(progress, "write fits", at, at)
        result.write(out, spectra=spectra, project=project, notes=notes, overwrite=overwrite,
                     pending=("bootstrap",), review=review, provenance=provenance)
        overwrite = True
    try:
        boot, by_k = _bootstrap_part(config, plan, fits, progress, cancel, reused=reused)
    except BaseException:
        if checkpoint:
            log.warning("the bootstrap did not finish: the fits are in %s; the next 'hxex run' "
                        "(or hxex.pipeline.resume_bootstrap) adds the bootstrap to them", out)
        raise
    by_k = _chosen_part(config, measurements, fit, by_k,
                        merge_choices(_review_choices(review), chosen_k), progress, cancel)
    result = dataclasses.replace(result, bootstrap=boot, bootstrap_by_k=by_k)
    result = _set_k_part(result, review, analysis, progress, cancel)
    return _finish(result, out, spectra=spectra, project=project, notes=notes,
                   overwrite=overwrite, progress=progress, cancel=cancel, review=review,
                   provenance=provenance)


def _updated_part(data: Measurements, config: RunConfig, reused, chosen: Mapping[str, int],
                  progress, cancel, progress_range: tuple[float, float]):
    """The previous results' part a run keeps (:class:`hxex.reuse.Reused`) brought to the
    run's settings, as :func:`hxex.reuse.reused_fits` says it needs (docs/PLAN.md Next steps
    40: a run updates the results): the fits to another ``k_max`` (the K missing fitted, those
    above dropped), the population test made again (the null simulations of the steps it had
    with the same settings kept) or taken away, the bootstrap made again or the fixed-K
    bootstraps newly listed added, and the spectra whose K changed bootstrapped at their new K.
    Each measurement is seeded from its own id, so the result is the one a run gives.
    ``(reused, what was redone)``, the second for the log and the provenance."""
    sub = data.select(reused.rows)
    fit, test = reused.fit, reused.test
    redone: list[str] = []
    if reused.k_max is not None:
        log.info("the kept fits: fitting K = %s (k_max %d -> %d)",
                 ", ".join(str(k) for k in config.fit.k_values if k not in fit.k_values)
                 or "none", fit.config.k_max, config.fit.k_max)
        fit, _ = _extended_fit(sub, config, fit, progress, cancel, progress_range)
        fit = dataclasses.replace(fit, config=config.fit)
        redone.append(f"fits to K = {config.fit.k_max}")
        width = config.fit.k_max
        reused = dataclasses.replace(  # the bootstraps as wide as the new fits' populations
            reused, boot=None if reused.boot is None else reused.boot.with_width(width),
            by_k=None if reused.by_k is None else {
                k: v.with_width(width) for k, v in reused.by_k.items() if k <= width})
    if reused.retest:
        log.info("the kept fits: %s the population test", "making again"
                 if test is not None else "adding")
        fit = _test_screened(sub, fit, chosen or {}, cancel)
        fit, test = _test_part(sub, config, fit, progress, cancel, progress_range,
                               previous=test)
        redone.append("population test")
    elif reused.untest:
        fit, test = dataclasses.replace(fit, selected_K=_criterion_K(fit)), None
        redone.append("population test taken away")
    boot, by_k = reused.boot, reused.by_k
    if config.bootstrap is not None:
        if reused.rebootstrap:
            log.info("the kept fits: making the bootstrap (%d resamples)",
                     config.bootstrap.n_boot)
            plan = dataclasses.replace(_plan(sub, config, progress_range), fit_share=0.0)
            boot, by_k = _bootstrap_part(config, plan, [fit.select(r) for r in plan.chunks],
                                         progress, cancel)
            redone.append("bootstrap")
        else:
            if by_k is not None:  # a K no longer fitted goes with its fits
                by_k = {k: v for k, v in by_k.items() if k in fit.k_values}
            missing = [k for k in reused.new_ks if k in fit.k_values and (
                (by_k or {}).get(k) is None
                or not all(by_k[k].covers(int(i)) for i in np.flatnonzero(fit.fitted(k))))]
            by_k = _fixed_part(config, sub, fit, by_k, reused.new_ks, progress, cancel)
            if missing:
                redone.append("bootstrap at K = " + ", ".join(map(str, missing)))
            boot = _patched_bootstrap(config, sub, fit, boot, by_k, cancel)
    return dataclasses.replace(reused, fit=fit, test=test, boot=boot, by_k=by_k), redone


def _stored_picking(raw: SpectrumSet, config: RunConfig):
    """The picking of the bundle the raw spectra were taken from (``[input] spectra``), when
    picking them again would give it: ``(binned, peak measure, envelopes)``, or None. It is
    taken when the bundle's ``[run.picker]``, ``[run.envelope]`` (with its fallback time) and
    modification registry are the run's, its picked spectra are these (after
    ``[[input.exclude]]``, in this order) with these control roles (after ``undeut_at`` and
    ``fulldeut_at``), and it was picked by this hxex's picking code (the bundle's ``stages``
    record; a bundle written before it was recorded is picked again); otherwise the log says what
    differs and everything is picked again."""
    from ._engine import picking_fingerprint
    from .io.bundle import BundleError, _versions, open_bundle
    from .stages import recorded_code

    where = (raw.source or {}).get("stored_in")
    if not where or not Path(where).exists():
        return None
    try:
        with open_bundle(where) as b:
            if not b.has("binned"):
                return None
            stored = (b.manifest.get("configs") or {}).get("run") or {}
            now = json.loads(json.dumps(config.to_dict()))
            differ = [label for key, label in (
                ("picker", "[run.picker]"), ("envelope", "[run.envelope]"),
                ("envelope_fallback_time", "[run] envelope_fallback_time"),
                ("registry", "the modification registry"))
                if now.get(key) != stored.get(key)]
            written = (b.manifest.get("versions") or {}).get("hxex")
            if written != _versions()["hxex"]:
                differ.append(f"the hxex version ({written} then)")
            code = recorded_code(b.manifest, "pick")
            if code is None:  # the version number stays the same between commits
                differ.append("the picking code (not recorded by the hxex that picked them)")
            elif code != picking_fingerprint():
                differ.append("the picking code (another version of hxex)")
            binned = b.binned()
            if list(map(str, binned.spectrum_id)) != list(map(str, raw.spectrum_id)):
                differ.append("the spectra picked")
            elif list(map(str, binned.role)) != list(map(str, raw.role)):
                differ.append("the control roles")
            if differ:
                log.info("picking the stored spectra again: %s differ(s) from the picking "
                         "stored in %s", ", ".join(differ), where)
                return None
            measure, envelopes = b.peak_measure(), b.envelopes()
    except BundleError:
        return None
    # the per-scan cut's records are attached at picking from the raw spectra's and are not
    # stored with the picked spectra: without them every spectrum would be fitted again
    # without the cut (HISTORY 485)
    from .spectra import _objects

    binned = dataclasses.replace(binned, scan_cut=_objects([
        None if rec is None else rec.at(binned.mz[a:b])
        for rec, a, b in zip(raw.scans, binned.offsets[:-1], binned.offsets[1:], strict=True)]))
    if config.envelope.mode != "theory" and envelopes is None:
        return None
    log.info("the picking stored in %s is used (the same spectra and picking settings)",
             where)
    return binned, measure, envelopes


def _drop_reasons(binned, kept: np.ndarray) -> np.ndarray:
    """Why each spectrum not ``kept`` was dropped: ``empty`` (nothing picked), ``no_bins`` (no
    bin to fit: the peptide's plan has none), else ``no_signal``; empty for those kept."""
    empty = np.asarray(binned.empty, dtype=bool)
    no_bins = np.diff(binned.offsets) == 0
    return np.where(kept, "", np.where(empty, "empty", np.where(no_bins, "no_bins",
                                                                  "no_signal"))).astype(str)


def _stored_moved(data, out, moved):
    """``data`` whose spectra were taken from the bundle at ``out`` (``[input] spectra``) now
    pointing at ``moved``, the generation it was just moved to, so that its stored picking can
    still be reused."""
    source = getattr(data, "source", None) or {}
    where = source.get("stored_in")
    if moved is None or not where or Path(where).resolve() != Path(out).resolve():
        return data
    return dataclasses.replace(data, source={**source, "stored_in": str(moved)})


def _previous(out, replace: bool):
    """Refuse an existing ``out`` unless ``replace`` (before anything is fitted, as the CLI
    does); with it, ``(manifest, review)`` of the bundle there (``(None, None)`` when there is
    nothing there; a bundle without a review gives ``(manifest, None)``). Something that is
    not a bundle is refused: it is never replaced or moved."""
    from .io.bundle import BundleError, bundle_manifest, interrupted_review, open_bundle

    path = Path(out)
    if not path.exists():
        return None, None
    if not replace:
        raise BundleError(f"{path} exists (use overwrite=True to replace a bundle, or "
                          "keep_previous=True to keep it as an earlier generation)")
    manifest = bundle_manifest(path)
    if manifest is None:
        raise BundleError(f"{path} exists but is not a results bundle; not replacing it")
    try:
        with open_bundle(path) as b:
            review = b.review() if b.has("review") else None
    except BundleError:
        # an interrupted replacement: its review is read from its file, never dropped
        # silently (audit 2026-11-01 Medium 19)
        review = interrupted_review(path)
        if review is not None:
            log.warning("%s was interrupted while being replaced; its review (%d entries) is "
                        "carried over from %s", path, len(review), path / "review.parquet")
    return manifest, review


def _review_for(review, fit: FitResult, source: dict | None = None):
    """``review`` with the entries naming scans the new run no longer sums moved to their
    spectrum's new id (:func:`hxex.review_table.move_entries`; kinetics runs, told by the read
    record ``source``, never move), and those the new run cannot apply (spectra it does not
    have, a chosen K it did not fit) marked stale: their status and note stay on record, the
    chosen K is ignored (see :class:`~hxex.io.ReviewTable`). One log line with the counts (and
    one with the moves); None stays None."""
    if review is None or not len(review):
        return review
    import dataclasses

    from .io.mzml import kinetics_spectra
    from .review_table import move_entries

    moves = move_entries(review.spectrum_id, fit.spectrum_id,
                         kinetics_spectra(source, fit.spectrum_id))
    if moves:
        log.info("review entries naming scans the new run no longer sums (a new retention "
                 "window): %s (%s)", moves.describe(), moves.examples())
    if moves.moved:
        review = dataclasses.replace(review, spectrum_id=np.array(
            [moves.moved.get(str(s), str(s)) for s in review.spectrum_id], dtype=object))
    review = review.mark_stale(fit)
    log.info("carrying %d review entries over to the new bundle, %d stale (their spectrum was "
             "dropped or their K not fitted: status and note kept, chosen K ignored)",
             len(review), review.n_stale)
    return review


def _check_stored_windows(source: Mapping, config: RunConfig) -> None:
    """Warn when the picker's bins reach beyond the m/z the stored spectra were cut to."""
    from .io.mzml import stored_window_excess

    outside = stored_window_excess(source, config.picker, config.registry)
    if outside:
        log.warning("%d target(s) need m/z outside the window the stored spectra were cut to "
                    "(the picker's bins or margin grew since they were read): points outside "
                    "it cannot be recovered; read the files again for them, for example %s",
                    len(outside), outside[0])


def _finish(result: RunResult, out, *, spectra, project, notes, overwrite, progress, cancel,
            review=None, provenance=None) -> RunResult:
    """Write the bundle (if ``out``) with the carried-over ``review`` (kept on the result);
    ``provenance`` is recorded in the bundle."""
    result = dataclasses.replace(result, review=review)
    if out is not None:
        check_cancel(cancel)
        start_stage(progress, "write", UNITS - _FINISH, UNITS)
        result.write(out, spectra=spectra, project=project, notes=notes, overwrite=overwrite,
                     review=review, provenance=provenance)
        from .io.bundle import bundle_manifest

        result = dataclasses.replace(
            result, created=str((bundle_manifest(out) or {}).get("created", "")))
    report(progress, UNITS, UNITS)
    return result


def _quality_of(data: Measurements, fit: FitResult, config: RunConfig, binned: BinnedSet,
                kept: np.ndarray, envelopes: EnvelopeTable | None, source,
                controls=None) -> QualityFlags:
    """The quality flags of ``fit`` from what a bundle stores, as :func:`run` assesses them."""
    from .controls import fragment_ids
    from .io.drift_gate import unclear_series
    from .io.mzml import elution_cut_spectra, fragment_series
    from .io.retention_search import moved_series
    from .quality import ion_overlaps, precursor_offsets

    return assess_quality(
        data, fit, config.quality,
        injection=injection_keys(binned, np.flatnonzero(kept), source),
        mz_offset_ppm=None if binned.mz_offset_ppm is None else binned.mz_offset_ppm[kept],
        poor_envelope_series=None if envelopes is None else envelopes.data_id[envelopes.poor],
        envelope_offset_ppm=binned.envelope_offset_ppm[kept],
        envelope_offset_limit_ppm=binned.envelope_offset_limit_ppm[kept],
        rt_found_series=moved_series((source or {}).get("retention_search")),
        drift_unclear_series=unclear_series((source or {}).get("drift_gate")),
        elution_cut_spectra=elution_cut_spectra(source),
        precursor_offset=precursor_offsets(fit, source, binned.label[kept]),
        ion_overlap=ion_overlaps(data, fit, source, binned.label[kept], _bin_mz(binned, kept),
                                 config.picker),
        controls=controls,
        skip_series=fragment_ids(binned.modification[kept], binned.data_id[kept],
                                 fragment_series(source)),
        purity=None if binned.purity is None else binned.purity[kept],
        claim=binned.claim[kept])


def _bin_mz(binned: BinnedSet, kept: np.ndarray) -> list[np.ndarray]:
    """The bins' m/z of every kept spectrum (in the measurements' order)."""
    return [binned.spectrum(int(i))[0] for i in np.flatnonzero(kept)]


def _resumed(provenance: Mapping | None, added: str, project_file: bool) -> dict:
    """``provenance`` (a manifest's block, or None) with a resume that added ``added`` listed
    under ``resumed``: when, and whether the project file's record was replaced."""
    from datetime import UTC, datetime

    out = dict(provenance or {})
    out["resumed"] = [*out.get("resumed", ()), {
        "at": datetime.now(UTC).isoformat(timespec="seconds"), "added": added,
        "project_file_replaced": project_file}]
    return out


def _bundle_set_k_missing(b, bootstrap: BootstrapConfig | None, held, analysis) -> bool:
    """Whether the bundle ``b`` (open) has spectra ``[run.bootstrap] set_k`` would bootstrap
    (:func:`_set_k_wanted`), with the bootstrap settings ``bootstrap`` or its own."""
    stored = (b.manifest.get("configs", {}).get("run") or {}).get("bootstrap")
    cfg = bootstrap or (BootstrapConfig.from_dict(stored) if stored else None)
    if cfg is None or not cfg.set_k or not b.has("population_test") or b.bootstrap() is None:
        return False
    from .analysis import SpeciesFilters
    from .analysis.set_test import set_k_spectra
    from .report.results import Results

    filters = getattr(analysis, "filters", None) or SpeciesFilters()
    spectra, _ = set_k_spectra(Results.from_bundle(b), filters=filters,
                               exclude_flagged=bool(getattr(analysis, "exclude_flagged", False)))
    if _set_k_missing(b.fit(), held, spectra):
        return True
    results = dataclasses.replace(Results.from_bundle(b), bootstrap_by_k=dict(held or {}))
    averages = _set_averages(results, analysis)
    spectra, _ = set_k_spectra(results, filters=filters, averages=averages,
                               exclude_flagged=bool(getattr(analysis, "exclude_flagged", False)),
                               fragment_flags=_fragment_flags(analysis))
    return bool(_set_k_missing(b.fit(), held, spectra))


class NothingToResume(ValueError):
    """A complete bundle with every chosen K bootstrapped: :func:`resume_bootstrap` has nothing
    to add."""


def resume_bootstrap(
    path: str | Path,
    *,
    bootstrap: BootstrapConfig | None = None,
    device: str | None = None,
    add: bool = False,
    view_exclude: Sequence = (),
    chosen_k: Mapping[str, int] | None = None,
    population_test: PopulationTestConfig | None = None,
    run_controls: ControlConfig | None = None,
    controls_choice: Mapping | None = None,
    project_file: Mapping | None = None,
    analysis=None,
    fit_settings: FitConfig | None = None,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
) -> RunResult:
    """Add the bootstrap to the bundle a run wrote before its bootstrap (its ``pending`` is
    ``['bootstrap']``: the run was stopped or failed during the bootstrap), and rewrite it
    complete. The fits are not repeated, and the result is the one the run would have given
    (each measurement is seeded from its own id). The bootstrap settings are the run's unless
    ``bootstrap`` is given; ``device`` (``'cpu'``, ``'cuda'``, ...) replaces the run's, so a
    bundle fitted on a GPU can be resumed where there is none. The stored spectra, notes and
    review are kept. No figures are drawn; ``view_exclude`` (``[[review.exclude]]`` rules) is
    kept on the result for :meth:`RunResult.write_figures`.

    With ``add`` (and ``bootstrap``, its settings) a complete bundle takes a bootstrap too: one
    run without a bootstrap gets one, and a bundle that has one has it replaced (more
    resamples, other refit settings); the fits are kept and the bundle's run settings record
    the new bootstrap. Settings that only add to the bundle's (other ``ks`` or ``set_k``,
    :func:`hxex.bootstrap.added_settings`) need no ``add``: the bootstrap there is kept, each K
    ``ks`` newly lists is bootstrapped for every spectrum without one there, and the bundle
    records ``ks`` as the union (a fixed-K bootstrap is never dropped); other settings without
    ``add`` are refused (ValueError).

    Either way, and on its own for a complete bundle, the spectra shown at a K other than the
    fit's choice (``chosen_k``, spectrum id -> K, from a review table, and the bundle's own
    review) are bootstrapped at that K where they have no bootstrap there (:func:`run` does
    the same); a K a review table chose that the run's screen skipped for its spectrum is
    fitted first (as a run with the table fits it). A complete bundle with nothing to add is
    refused (ValueError).

    With ``population_test`` (its settings) the bundle takes the population test: added, or
    made again with these settings where it has one. The reading, the picking and the fits are
    kept (a fit made with the criterion's screen has the series where the test's screen fits
    differently fitted again with it), each spectrum's K becomes the test's, the quality flags
    are assessed again, and the spectra whose K changed take the bootstrap at their new K (from
    the fixed-K bootstrap where there is one); the result is the one a run with the test gives.
    The null draws the noise the bundle was fitted with. The bundle's fits must carry the test
    (``k_min`` 1, ``k_max`` at least 2, the Gaussian noise model), else ValueError: run again.

    With ``run_controls`` (``[run.controls]`` settings other than the bundle's) the controls are
    worked out again from the stored K = 1 fits with them, as a run with them would (no refit:
    the fits do not depend on the controls), the quality flags that use them are assessed again,
    and the bundle's run settings record them (owner, 2026-11-05: a D2O fraction corrected
    after the run). A bundle without controls takes them too (``hxex resume`` gives it the
    automatic choice when its spectra hold the controls, :func:`bundle_controls`).
    ``controls_choice`` (:class:`hxex.controls.ControlsChoice`, as a dict) records how
    ``run_controls`` were chosen; the bundle's own record is kept otherwise.

    Quality flags an earlier version of the checks assessed (:attr:`hxex.quality.QualityFlags
    .outdated`: a flag added since is empty) are assessed again with this version's, also on a
    bundle with nothing else to do (owner, 2026-11-08: flags added after a bundle's fits were
    otherwise never assessed for it).
    With ``[run.bootstrap] set_k`` (the default), the spectra of the population test's sets
    (with the filters of ``analysis``, an :class:`hxex.analysis.AnalysisConfig`; None: the
    defaults) are bootstrapped at the K their set's values come from where they have none
    there, as a run does; also on a bundle with nothing else to do.
    With ``fit_settings`` (``[run.fit]``) that differ from the bundle's in ``k_max`` alone
    (a preset that tries more, or fewer, populations: ``quick`` to ``bimodal``) the K the
    bundle lacks are fitted and those above dropped, the rest kept (each K is fitted the same
    whatever ``k_max`` is, :func:`hxex.fit.fit_models` with ``previous``); the population test,
    when there is one, is made again (keeping the null simulations of the steps it had, with
    the same settings), the quality flags assessed again, and the spectra whose K changed take
    the bootstrap at their new K: the result is the one a run with those settings gives. Other
    differences of the fit settings are refused (ValueError: run again).
    The manifest's provenance records the resume (``resumed``), and ``project_file``
    (:func:`hxex.config.project_record`), when given, replaces the bundle's record of the
    project file (its ``run_settings_used.toml``)."""
    from .io.bundle import open_bundle

    commit()  # the code this resume starts with, not the checkout's state when it writes
    path = Path(path)
    with open_bundle(path) as b:
        if chosen_k:  # a review table naming scans the bundle's run no longer sums
            from .review_table import moved_choices

            chosen_k = moved_choices(chosen_k, b.spectrum_ids(), b.spectra_source())
        redo = "bootstrap" in b.pending or add
        chosen = merge_choices(_review_choices(b.review() if b.has("review") else None),
                               chosen_k)
        held = None if redo else {k: b.bootstrap(k) for k in b.bootstrap_ks()}
        stored_settings = b.manifest["configs"].get("bootstrap")
        stored_settings = (BootstrapConfig.from_dict(stored_settings) if stored_settings
                           else None)
        new_fixed: tuple[int, ...] = ()
        if not redo and bootstrap is not None and stored_settings is not None and (
                bootstrap != stored_settings):
            merged = added_settings(stored_settings, bootstrap)
            if merged is None:
                differ = sorted(k for k, v in bootstrap.to_dict().items()
                                if k not in ("ks", "set_k", "keep_draws")
                                and stored_settings.to_dict()[k] != v)
                raise ValueError(f"{path}: these bootstrap settings ({', '.join(differ)}) change "
                                 "its values: make it again (add=True; hxex run does when the "
                                 "project file's [run.bootstrap] differs)")
            fitted = b.fit().k_values
            new_fixed = tuple(k for k in fixed_ks(merged, fitted)
                              if k not in fixed_ks(stored_settings, fitted))
            bootstrap = merged
        unfitted = _unfitted_choices(b.fit(), merge_choices(chosen_k)).any()
        stored_fit = b.fit().config
        extending = fit_settings is not None and _fit_moves(stored_fit, fit_settings, path)
        if extending and population_test is None and b.population_test() is not None:
            population_test = b.population_test().config  # made again over the new steps
        testing = population_test is not None
        stored_run = b.manifest["configs"].get("run") or {}
        stored_controls = (ControlConfig.from_dict(stored_run["controls"])
                           if stored_run.get("controls") else None)
        new_controls = run_controls is not None and run_controls != stored_controls
        # flags an earlier version of the checks assessed (a flag added since is empty)
        outdated = b.has("quality") and b.quality().outdated
        if not redo and not new_fixed and not unfitted and not testing and not new_controls and (
                not extending) and (
                not outdated) and (
                b.bootstrap() is None or not _missing_choices(b.fit(), held, chosen)) and (
                not _bundle_set_k_missing(b, bootstrap, held, analysis)):
            raise NothingToResume(f"{path}: no bootstrap is pending (the bundle is complete) and "
                             "every K chosen in the review has one; to add or redo the "
                             "bootstrap or the population test, or to work the controls out "
                             "again, give the project file with its [run.bootstrap], "
                             "[run.population_test] or changed [run.controls] "
                             "('hxex run hxex.toml' brings the results up to date)")
        if add and bootstrap is None:
            raise ValueError("adding a bootstrap needs its settings (bootstrap=)")
        if add and "bootstrap" not in b.pending:
            had = b.bootstrap() is not None
            log.info("%s: %s the bootstrap (%d resamples); the fits are kept", path,
                     "replacing" if had else "adding", bootstrap.n_boot)
        if b.manifest["configs"].get("run") is None:
            raise ValueError(f"{path}: the bundle does not record its run settings")
        config = RunConfig.from_dict(b.manifest["configs"]["run"])
        if extending:  # the project's k_max, on the bundle's device unless given
            config = dataclasses.replace(config, fit=dataclasses.replace(
                config.fit, k_max=fit_settings.k_max))
        if bootstrap is not None:
            config = dataclasses.replace(config, bootstrap=bootstrap)
        if testing:
            try:
                config = dataclasses.replace(config, population_test=population_test)
            except ValueError as err:
                raise ValueError(f"{path}: the bundle's fits cannot carry the population test "
                                 f"({err}): run again with the test") from None
        if new_controls:
            config = dataclasses.replace(config, controls=run_controls)
        if config.bootstrap is None and (redo or b.bootstrap() is not None):
            raise ValueError("the run had no bootstrap settings: give bootstrap=")
        measurements, fit, binned = b.measurements(), b.fit(), b.binned()
        if device is not None:  # the bootstrap takes its backend from the stored fit
            backend = dataclasses.replace(fit.config.backend, device=device)
            config = dataclasses.replace(
                config, fit=dataclasses.replace(config.fit, backend=backend))
            fit = dataclasses.replace(fit, config=dataclasses.replace(fit.config, backend=backend))
        if binned is None:
            raise ValueError(f"{path}: the bundle has no picked spectra")
        stored_controls_table, quality, envelopes = b.controls(), b.quality(), b.envelopes()
        spectra = b.spectra() if b.has("spectra") else None
        review = b.review() if b.has("review") else None
        source, project, notes = b.spectra_source(), b.project, b.manifest.get("notes", "")
        provenance = b.manifest.get("provenance")
        excluded = b.manifest.get("excluded")
        peak_measure = b.peak_measure()
        project_record = b.manifest["configs"].get("project_file")
        stored_boot = None if redo else b.bootstrap()
        test = b.population_test()
        chunk_plan = b.manifest.get("chunk_plan")  # the run's chunks (absent before 2026-11-02)
        choice_record = b.manifest.get("controls_choice")  # absent before 2026-11-09
        from .reuse import resumed_fitted_with

        fitted_with = resumed_fitted_with(b.manifest)
        from .stages import record as stage_record

        # the code that made the bundle's picking and correction, kept unless made again here
        made = stage_record(b.manifest)
        stage_code = {k: made[k]["code"] for k in ("pick", "correction")}
        stage_code["shape"] = made["population_test"].get("shape")  # the library is kept
    if testing:
        log.info("%s: %s the population test (%d simulations per spectrum and step); the "
                 "reading, the picking and the fits are kept", path,
                 "making again" if test is not None else "adding", population_test.simulations)
    kept = np.isin(binned.spectrum_id, measurements.spectrum_id)
    reason = _drop_reasons(binned, kept)
    ext_hi = 0.0
    if extending:
        log.info("%s: fitting K = %s (k_max %d -> %d); the fits at K = %s are kept", path,
                 ", ".join(map(str, [k for k in config.fit.k_values if k not in fit.k_values]))
                 or "none", stored_fit.k_max, config.fit.k_max,
                 ", ".join(map(str, [k for k in fit.k_values if k in config.fit.k_values])))
        ext_hi = float(UNITS - _FINISH) * (0.1 if testing else 0.5)
        fit, chunk_plan = _extended_fit(measurements, config, fit, progress, cancel,
                                        (0.0, ext_hi))
        fit = dataclasses.replace(fit, config=config.fit)
        if held:  # a fixed-K bootstrap at a K no longer fitted goes with its fits
            held = {k: v for k, v in held.items() if k in fit.k_values}
        provenance = _resumed(provenance, f"fits to K = {config.fit.k_max}",
                              project_file is not None)
        if project_file is not None:
            project_record = dict(project_file)
        if config.quality is not None and not testing:
            quality = _quality_of(measurements, fit, config, binned, kept, envelopes, source,
                                  stored_controls_table)
            outdated = False
        if review is not None:
            review = review.mark_stale(fit)
    refitted = _fit_chosen(config, measurements, fit, merge_choices(chosen_k), cancel)
    if refitted is not fit and review is not None:
        review = review.mark_stale(refitted)  # a chosen K now fitted is current again
    fit = refitted
    tested = 0.0
    if testing:
        tested = float(UNITS - _FINISH) * (0.6 if redo else 1.0)
        fit = _test_screened(measurements, fit, merge_choices(chosen_k), cancel)
        fit, test = _test_part(measurements, config, fit, progress, cancel,
                               (ext_hi, tested), record=chunk_plan, previous=test)
        if config.quality is not None:
            quality = _quality_of(measurements, fit, config, binned, kept, envelopes, source,
                                  stored_controls_table)
            outdated = False
        if review is not None:
            review = review.mark_stale(fit)
        provenance = _resumed(provenance, "population test", project_file is not None)
        if project_file is not None:
            project_record = dict(project_file)
    if new_controls:
        if controls_choice is not None:
            choice_record = dict(controls_choice)
            log.info("%s: back-exchange correction: %s", path,
                     ControlsChoice.from_dict(controls_choice).describe())
        from .stages import current_codes

        log.info("%s: %s the controls with the project's settings (the fits are kept)", path,
                 "working out" if stored_controls is None else "working out again")
        picked = binned.select(kept)
        inputs = _control_inputs(picked, measurements, config, source)
        controls_table = fit_controls(
            fit, site_counts(picked, config), config.controls,
            uncorrected=inputs["fragments"],
            **{k: v for k, v in inputs.items() if k != "fragments"})
        if config.quality is not None:
            quality = _quality_of(measurements, fit, config, binned, kept, envelopes, source,
                                  controls_table)
            outdated = False
        if test is not None and not testing and (stored_controls is None or (
                stored_controls.d2o_fraction != config.controls.d2o_fraction)):
            log.warning("%s: the narrow_component flags of the population test (self) used the "
                        "former d2o_fraction; add [run.population_test] to make the test again "
                        "with the new one", path)
        controls = controls_table
        stage_code["correction"] = current_codes()["correction"]
        provenance = _resumed(provenance, "controls", project_file is not None)
        if project_file is not None:
            project_record = dict(project_file)
    else:
        controls = stored_controls_table
    if outdated and config.quality is not None:  # assessed again by this version's checks
        log.info("%s: assessing the quality flags again: an earlier version of hxex assessed "
                 "them, before checks added since (the fits are kept)", path)
        quality = _quality_of(measurements, fit, config, binned, kept, envelopes, source,
                              controls)
        provenance = _resumed(provenance, "quality flags", False)
    if redo:
        plan = dataclasses.replace(
            _plan(measurements, config, (tested, float(UNITS - _FINISH)), record=chunk_plan),
            fit_share=0.0)
        boot, by_k = _bootstrap_part(config, plan, [fit.select(rows) for rows in plan.chunks],
                                     progress, cancel)
    else:
        if config.bootstrap is not None:  # what is kept takes the settings that add to it
            held = {k: dataclasses.replace(v, config=config.bootstrap)
                    for k, v in (held or {}).items()}
            if stored_boot is not None:
                stored_boot = dataclasses.replace(stored_boot, config=config.bootstrap)
        held = _fixed_part(config, measurements, fit, held, new_fixed, progress, cancel)
        boot = _patched_bootstrap(config, measurements, fit, stored_boot, held, cancel)
        by_k = held or None
    # the provenance says what the resume added (audit 2026-11-01 Low 39)
    if redo:
        provenance = _resumed(provenance, "bootstrap", False)
    elif new_fixed:
        provenance = _resumed(provenance, "bootstrap at K = " + ", ".join(map(str, new_fixed)),
                              project_file is not None)
        if project_file is not None:
            project_record = dict(project_file)
    elif chosen and _missing_choices(fit, by_k or {}, chosen):
        provenance = _resumed(provenance, "bootstrap at chosen K", False)
    by_k = _chosen_part(config, measurements, fit, by_k, chosen, progress, cancel)
    result = RunResult(
        config=config, binned=binned, kept=kept, dropped_reason=reason,
        measurements=measurements, fit=fit, bootstrap=boot, bootstrap_by_k=by_k,
        controls=controls, quality=quality, envelopes=envelopes, spectra_source=source,
        excluded=excluded, view_exclude=tuple(view_exclude), project_file=project_record,
        population_test=test, peak_measure=peak_measure,
        chunk_plan=chunk_plan or _plan(measurements, config, (0.0, 1.0)).record,
        fitted_with=fitted_with, controls_choice=choice_record, stage_code=stage_code,
    )
    if testing:  # the control sets' check of the dependability record follows the new test
        result = _dependability_part(result, review)
    if _set_k_needed(result, by_k, review, analysis):
        provenance = _resumed(provenance, "bootstrap at set K", False)
    result = _set_k_part(result, review, analysis, progress, cancel)
    return _finish(result, path, spectra=spectra, project=project, notes=notes, overwrite=True,
                   progress=progress, cancel=cancel, review=review, provenance=provenance)
