# SPDX-License-Identifier: GPL-3.0-or-later
"""Parametric bootstrap: uncertainties on the components, their populations and the curve.

For every measurement the fitted curve is resampled with the noise model of the fit (Gaussian
with unit sd on the noise-scaled spectrum, or Poisson) and refitted at the measurement's selected
K, starting from the original fit. Components are matched to the original fit by their mean
``n * p``, which identifies a population (the variance must not enter the matching: for components
of similar variance it swaps the labels). Standard errors and percentile intervals are reported for
the amplitude, ``n``, ``p``, the mean ``n * p`` and the population (share), plus a per-bin band of
the total fitted curve (which accounts for the correlation between components). For weakly
populated components ``n`` and ``p`` are strongly anticorrelated, so their intervals can be wide
while the mean and the population stay well determined.

Measurements are independent: a resample that fails for one measurement is dropped for that
measurement only (``n_success`` counts the ones that count; a measurement whose own fit failed is
not resampled at all), and every random number of a measurement comes from a generator seeded by
the seed, the iteration and what the measurement is (``Measurements.random_id``), not its spectrum
id, so the project's name does not change the draws.
"""

from __future__ import annotations

import dataclasses
import itertools
import logging
import warnings
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, fields
from typing import Any

import numpy as np
from scipy.optimize import linear_sum_assignment

from .fit import FitError, FitResult, Measurements, ScanCut, Start, fit_batch, prepare
from .hooks import CancelHook, ProgressHook, check_cancel, report
from .model import MixtureBatch, PaddedBatch, convolve, shape_weights
from .model.mixture import cut_reading
from .noise import bin_noise

log = logging.getLogger(__name__)

_PERMUTATION_LIMIT = 4  # up to this K all permutations are compared at once


@dataclass(frozen=True)
class BootstrapConfig:
    """Settings of :func:`bootstrap` (the ``[run.bootstrap]`` table): standard errors and
    intervals from resampled refits of every measurement.

    - ``n_boot``: resamples per measurement (20 by default: usable standard errors at about
      three times the fit's time; the 95 % percentile intervals are rough at 20, so raise it,
      to 100 or more, when the intervals themselves matter).
    - ``ci``: the interval width in percent (95.0), not a fraction.
    - ``n_restarts``: starting points per refit (the first is the original fit with
      ``warm_noise`` jitter); ``adam_steps`` Adam steps with a cosine learning rate from
      ``lr_adam`` to ``lr_adam_end``; ``polish_steps`` Levenberg-Marquardt iterations;
      ``grad_clip`` as in :class:`hxex.fit.FitConfig`; ``seed`` of the resampling and the
      restarts.
    - ``keep_draws``: keep the individual fits (``A``, ``n`` and ``p`` of every successful
      resample) in the bundle: the cloud of points the populations page draws (default true,
      owner 2026-11-13; about a tenth more bundle). It only says what is stored, so it never
      counts as a change of settings (:func:`same_values`).
    - ``curve_band``: also compute the band of the total uptake curve.
    - ``ks``: at which K a run bootstraps (:func:`hxex.pipeline.run`; :func:`bootstrap` itself
      always uses the selected K): ``'selected'`` (each measurement at its own selected K),
      ``'all'`` (also every K that was fitted, for every measurement, as a fixed-K analysis) or a
      list of K values (those, for every measurement; the analysis' choice between one and two
      populations wants 1 and 2). The cost grows with the number of Ks.
      ``hxex resume`` adds a K newly listed without redoing the others (:func:`added_settings`).
    - ``set_k``: with the population test, also bootstrap every spectrum of a set at the K the
      set's values come from, where it has no bootstrap there (:func:`hxex.pipeline.run`;
      :func:`hxex.analysis.set_test.set_k_spectra`): the set's number of populations, and
      K = 1 as well for sets at one or two (their average is the K = 1 mean unless their
      positions lie far apart, :func:`hxex.analysis.species.set_average_ks`). So every set's
      average, and every K = 1 comparison built on the averages, has a bootstrap error; without
      it the spectra not selected at that K add only the replicates' scatter. The K = 2
      comparisons between samples need more: a bootstrap of every spectrum at K = 2 (``ks``).
    """

    n_boot: int = 20
    ci: float = 95.0
    n_restarts: int = 3
    adam_steps: int = 400
    lr_adam: float = 0.02
    lr_adam_end: float = 0.002
    warm_noise: float = 0.10
    polish_steps: int = 40
    grad_clip: str = "per_measurement"
    seed: int = 42
    keep_draws: bool = True
    curve_band: bool = True
    ks: str | tuple[int, ...] = "selected"
    set_k: bool = True

    def __post_init__(self):
        if self.n_boot < 2:
            raise ValueError("n_boot must be at least 2")
        if not 0.0 < self.ci < 100.0:
            raise ValueError("ci must be between 0 and 100 (percent)")
        if self.ci < 1.0:
            raise ValueError(f"ci is a percentage (95.0 for 95 % intervals), not a fraction: "
                             f"{self.ci!r} would be a {self.ci} % interval")
        if self.n_restarts < 1 or self.adam_steps < 0 or self.polish_steps < 0:
            raise ValueError("n_restarts must be >= 1; adam_steps and polish_steps >= 0")
        if not self.lr_adam > 0 or not self.lr_adam_end > 0:
            raise ValueError("learning rates must be positive")
        if self.warm_noise < 0 or self.seed < 0:
            raise ValueError("warm_noise and seed must be non-negative")
        if self.grad_clip not in ("global", "per_measurement"):
            raise ValueError("grad_clip must be 'global' or 'per_measurement'")
        if not isinstance(self.ks, str):
            object.__setattr__(self, "ks", tuple(int(k) for k in self.ks))
            if not self.ks or min(self.ks) < 1 or len(set(self.ks)) != len(self.ks):
                raise ValueError("ks must be 'selected', 'all' or distinct K values >= 1")
        elif self.ks not in ("selected", "all"):
            raise ValueError("ks must be 'selected', 'all' or distinct K values >= 1")
        if not isinstance(self.set_k, bool):
            raise ValueError("set_k must be true or false")

    def to_dict(self) -> dict[str, Any]:
        return {f.name: getattr(self, f.name) for f in fields(self)}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> BootstrapConfig:
        unknown = set(data) - {f.name for f in fields(cls)}
        if unknown:
            raise ValueError(f"unknown bootstrap setting(s): {', '.join(sorted(unknown))}")
        return cls(**data)


@dataclass(frozen=True)
class BootstrapDraws:
    """The individual fits at the selected K: ``(M, n_boot, k_max)`` arrays padded with NaN beyond
    each measurement's K, in the component order of the original fit; ``ok`` is ``(M, n_boot)``."""

    A: np.ndarray
    n: np.ndarray
    p: np.ndarray
    ok: np.ndarray


@dataclass(frozen=True)
class BootstrapResult:
    """Standard errors (``*_se``, ``(M, k_max)``) and percentile intervals (``*_ci``,
    ``(M, k_max, 2)``) at each measurement's selected K, padded with NaN beyond that K, in the
    component order of the original fit. ``n_success`` counts the successful resamples of each
    measurement (statistics need at least 2). ``curve_lo`` and ``curve_hi`` are the band of the
    total fitted curve in intensity units: flat arrays, with spectrum ``i`` in
    ``curve_offsets[i]:curve_offsets[i + 1]``. ``component_lo`` and ``component_hi`` are the same
    band for each population separately (None in results made before they were stored): for
    spectrum ``i`` the slice ``component_offsets[i]:component_offsets[i + 1]`` holds ``K`` curves
    of ``len(bins)`` values each, population by population in the order of the original fit (see
    :meth:`curve_components`). ``average_se`` (``(M,)``; None in results made before it was
    stored, HISTORY 211): the standard error of each measurement's population-weighted mean
    deuteration (``sum`` of share times position over the populations) across the resamples."""

    config: BootstrapConfig
    selected_K: np.ndarray
    n_success: np.ndarray
    A_se: np.ndarray
    n_se: np.ndarray
    p_se: np.ndarray
    mean_se: np.ndarray
    population_se: np.ndarray
    A_ci: np.ndarray
    n_ci: np.ndarray
    p_ci: np.ndarray
    mean_ci: np.ndarray
    population_ci: np.ndarray
    curve_lo: np.ndarray
    curve_hi: np.ndarray
    curve_offsets: np.ndarray
    draws: BootstrapDraws | None = None
    component_lo: np.ndarray | None = None
    component_hi: np.ndarray | None = None
    component_offsets: np.ndarray | None = None
    average_se: np.ndarray | None = None

    def __len__(self) -> int:
        return len(self.selected_K)

    def with_width(self, width: int) -> BootstrapResult:
        """The same bootstrap with its per-population arrays ``width`` populations wide: padded
        with NaN, or cut (the populations beyond ``width`` of a measurement whose K is above it
        go; a run gives such a measurement another bootstrap). For fits brought to another
        ``k_max`` (an update of the results, docs/PLAN.md Next steps 40)."""
        have = self.A_se.shape[1]
        if width == have:
            return self

        def sized(x):
            if x is None:
                return None
            if width < have:
                return x[:, :width]
            pad = np.full((x.shape[0], width - have, *x.shape[2:]), np.nan, dtype=x.dtype)
            return np.concatenate([x, pad], axis=1)

        def sized_draws(x):
            if width < have:
                return x[:, :, :width]
            pad = np.full((*x.shape[:2], width - have), np.nan, dtype=x.dtype)
            return np.concatenate([x, pad], axis=2)

        draws = self.draws
        if draws is not None:
            draws = dataclasses.replace(draws, A=sized_draws(draws.A), n=sized_draws(draws.n),
                                        p=sized_draws(draws.p))
        return dataclasses.replace(self, draws=draws, **{
            name: sized(getattr(self, name)) for name in (
                "A_se", "n_se", "p_se", "mean_se", "population_se", "A_ci", "n_ci", "p_ci",
                "mean_ci", "population_ci")})

    @classmethod
    def merge(
        cls, parts: Sequence[BootstrapResult], rows: Sequence[Sequence[int]]
    ) -> BootstrapResult:
        """One result from bootstraps of separate groups of measurements (``rows[j]`` are the
        positions of ``parts[j]`` in the whole input, covering every position once)."""
        if not parts or len(parts) != len(rows):
            raise ValueError("merge needs one list of rows per part")
        positions = np.concatenate([np.asarray(r, dtype=np.int64) for r in rows])
        if any(len(part) != len(r) for part, r in zip(parts, rows, strict=True)):
            raise ValueError("each part needs one row position per measurement")
        if not np.array_equal(np.sort(positions), np.arange(len(positions))):
            raise ValueError("the rows of the parts must cover every measurement exactly once")
        if any(not same_values(p.config, parts[0].config) for p in parts):
            raise ValueError("the parts were made with different settings")
        order = np.argsort(positions)

        def cat(name: str) -> np.ndarray:
            return np.concatenate([getattr(p, name) for p in parts])[order]

        where = np.empty((len(positions), 2), dtype=np.int64)  # part and local row of each
        for j, r in enumerate(rows):
            where[np.asarray(r, dtype=np.int64)] = np.column_stack(
                [np.full(len(r), j), np.arange(len(r))]
            )
        lo, hi, offsets = [], [], [0]
        for j, local in where:
            a, b = parts[j].curve_offsets[local], parts[j].curve_offsets[local + 1]
            lo.append(parts[j].curve_lo[a:b])
            hi.append(parts[j].curve_hi[a:b])
            offsets.append(offsets[-1] + (b - a))
        draws = _merged_draws(parts, order)
        comp = _splice_components(parts, where)
        names = ("selected_K", "n_success", "A_se", "n_se", "p_se", "mean_se", "population_se",
                 "A_ci", "n_ci", "p_ci", "mean_ci", "population_ci")
        average = (cat("average_se") if all(p.average_se is not None for p in parts)
                   else None)
        config = dataclasses.replace(parts[0].config, keep_draws=draws is not None)
        return cls(
            config=config, **{name: cat(name) for name in names},
            curve_lo=np.concatenate(lo), curve_hi=np.concatenate(hi),
            curve_offsets=np.asarray(offsets, dtype=np.int64), draws=draws, **comp,
            average_se=average,
        )

    def curve_components(self, i: int) -> tuple[np.ndarray, np.ndarray] | None:
        """``(lo, hi)`` band of every population of spectrum ``i``, each ``(K, bins)``, in the
        component order of the original fit; None if the result does not hold them."""
        if self.component_lo is None:
            return None
        a, b = self.component_offsets[i], self.component_offsets[i + 1]
        n_bins = self.curve_offsets[i + 1] - self.curve_offsets[i]
        if b == a or n_bins == 0:
            return None
        k = (b - a) // n_bins
        return (self.component_lo[a:b].reshape(k, n_bins),
                self.component_hi[a:b].reshape(k, n_bins))

    def curve_band(self, i: int) -> tuple[np.ndarray, np.ndarray]:
        """``(lo, hi)`` of the total fitted curve of spectrum ``i``."""
        a, b = self.curve_offsets[i], self.curve_offsets[i + 1]
        return self.curve_lo[a:b], self.curve_hi[a:b]

    def select(self, rows) -> BootstrapResult:
        """The measurements at ``rows`` (positions, in that order)."""
        rows = np.asarray(rows, dtype=np.int64)
        lo, hi, offsets = [], [], [0]
        for i in rows:
            a, b = self.curve_offsets[i], self.curve_offsets[i + 1]
            lo.append(self.curve_lo[a:b])
            hi.append(self.curve_hi[a:b])
            offsets.append(offsets[-1] + (b - a))
        names = ("selected_K", "n_success", "A_se", "n_se", "p_se", "mean_se", "population_se",
                 "A_ci", "n_ci", "p_ci", "mean_ci", "population_ci")
        draws = None
        if self.draws is not None:
            draws = BootstrapDraws(*(getattr(self.draws, n)[rows] for n in ("A", "n", "p", "ok")))
        comp = _splice_components([self], np.column_stack([np.zeros(len(rows), dtype=np.int64),
                                                           rows]))
        return BootstrapResult(
            config=self.config, **{name: getattr(self, name)[rows] for name in names},
            curve_lo=np.concatenate(lo) if lo else np.empty(0),
            curve_hi=np.concatenate(hi) if hi else np.empty(0),
            curve_offsets=np.asarray(offsets, dtype=np.int64), draws=draws, **comp,
            average_se=None if self.average_se is None else self.average_se[rows],
        )

    def covers(self, i: int) -> bool:
        """Whether measurement ``i`` has a bootstrap here (a partial fixed-K bootstrap,
        :func:`scatter`, leaves the measurements it did not bootstrap empty)."""
        return bool(self.n_success[i] > 0)

    def table(self, fit: FitResult, selected_only: bool = True) -> dict[str, np.ndarray]:
        """``fit.table()`` with the interval columns added for the rows at this result's K (NaN
        for the other rows; the selected K, or the K of a fixed-K result): ``<name>_se``,
        ``<name>_ci_lo`` and ``<name>_ci_hi`` for ``amplitude``, ``n``, ``p``, ``mean`` and
        ``population``, and ``n_bootstrap``."""
        return interval_table(fit, [self], selected_only=selected_only)


def _splice_components(parts: Sequence[BootstrapResult], where: np.ndarray) -> dict:
    """The per-population band arrays of the measurements ``where[i] = (part, row)`` taken from
    ``parts`` (empty dict, i.e. None, unless every part has them)."""
    if any(p.component_lo is None for p in parts):
        return {}
    lo, hi, offsets = [], [], [0]
    for j, local in where:
        a, b = parts[j].component_offsets[local], parts[j].component_offsets[local + 1]
        lo.append(parts[j].component_lo[a:b])
        hi.append(parts[j].component_hi[a:b])
        offsets.append(offsets[-1] + (b - a))
    return {"component_lo": np.concatenate(lo) if lo else np.empty(0),
            "component_hi": np.concatenate(hi) if hi else np.empty(0),
            "component_offsets": np.asarray(offsets, dtype=np.int64)}


def interval_table(
    fit: FitResult, results: Sequence[BootstrapResult], selected_only: bool = False
) -> dict[str, np.ndarray]:
    """``fit.table()`` with the interval columns filled from ``results``: a row of K components
    of measurement ``m`` takes its values from the result whose ``selected_K[m]`` is K (the
    first such result if several, which agree). Rows without one are NaN."""
    base = fit.table(selected_only=selected_only)
    rows = len(base["measurement"])
    names = ("amplitude", "n", "p", "mean", "population")
    cols = {f"{name}_{suffix}": np.full(rows, np.nan)
            for name in names for suffix in ("se", "ci_lo", "ci_hi")}
    cols["n_bootstrap"] = np.full(rows, np.nan)
    for r in range(rows):
        m, c = int(base["measurement"][r]), int(base["component"][r]) - 1
        for res in results:
            if res.selected_K[m] != base["fit_K"][r] or not res.covers(m):
                continue
            sources = {
                "amplitude": (res.A_se, res.A_ci), "n": (res.n_se, res.n_ci),
                "p": (res.p_se, res.p_ci), "mean": (res.mean_se, res.mean_ci),
                "population": (res.population_se, res.population_ci),
            }
            cols["n_bootstrap"][r] = res.n_success[m]
            for name, (se, ci) in sources.items():
                cols[f"{name}_se"][r] = se[m, c]
                cols[f"{name}_ci_lo"][r], cols[f"{name}_ci_hi"][r] = ci[m, c]
            break
    return {**base, **cols}


def match_components(ref_means: np.ndarray, draw_means: np.ndarray) -> np.ndarray:
    """Component order of every draw that best matches the reference by the mean ``n * p``.

    ``ref_means`` is ``(M, K)``, ``draw_means`` ``(M, N, K)``. Returns ``perm`` ``(M, N, K)`` so
    that ``take_along_axis(draw, perm, axis=2)`` lists the draw's components in the reference
    order (minimum total squared difference of the means).
    """
    m, n, k = draw_means.shape
    if k <= _PERMUTATION_LIMIT:
        perms = np.array(list(itertools.permutations(range(k))))  # (P, K)
        picked = draw_means[:, :, perms]  # (M, N, P, K)
        cost = ((picked - ref_means[:, None, None, :]) ** 2).sum(axis=-1)  # (M, N, P)
        cost = np.where(np.isnan(cost), np.inf, cost)
        return perms[np.argmin(cost, axis=-1)]
    perm = np.zeros((m, n, k), dtype=np.int64)
    for i in range(m):
        for j in range(n):
            cost = (ref_means[i][:, None] - draw_means[i, j][None, :]) ** 2
            if not np.isfinite(cost).all():
                perm[i, j] = np.arange(k)
                continue
            rows, cols = linear_sum_assignment(cost)
            perm[i, j, rows] = cols
    return perm


def _nan_stats(x: np.ndarray, ok: np.ndarray, ci: float):
    """SE (ddof 1) and percentile interval of ``x`` (``(M, N, K)``) over the draws where ``ok``."""
    masked = np.where(ok[:, :, None], x, np.nan)
    enough = ok.sum(axis=1) >= 2
    lo, hi = (100.0 - ci) / 2.0, 100.0 - (100.0 - ci) / 2.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        se = np.nanstd(masked, axis=1, ddof=1)
    interval = np.stack(nan_percentiles(np.moveaxis(masked, 1, 0), (lo, hi)), axis=-1)  # (M, K, 2)
    se[~enough] = np.nan
    interval[~enough] = np.nan
    return se, interval


def bootstrap(
    data: Measurements,
    fit: FitResult,
    config: BootstrapConfig = BootstrapConfig(),  # noqa: B008
    *,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
) -> BootstrapResult:
    """Bootstrap every measurement of ``fit`` at its selected K (see the module docstring).

    ``data`` must be the measurements ``fit`` was made from. The noise model, the noise scale and
    the device come from the fit; with per-bin noise (:attr:`FitResult.noise_curve`) every bin is
    resampled with its own sd at the fitted curve (:class:`hxex.noise.BinNoise`) and refitted
    with the same noise as the fit.
    ``progress(done, total)`` counts resamples (the per-bin bands drawn after the last one
    take a moment: :func:`nan_percentiles`); ``cancel`` raises
    :class:`~hxex.hooks.Cancelled`.
    """
    if len(data) != len(fit) or not np.array_equal(data.spectrum_id, fit.spectrum_id):
        raise ValueError("data must be the measurements the fit was made from")
    backend, kinds = fit.config.backend, fit.noise_kind
    m_total, n_boot = len(fit), config.n_boot
    k_max = max(fit.k_values)
    scale, keys = fit.obs_scale, data.random_keys()
    noise = None  # per-bin noise in the scaled units, with estimate='controls'
    if fit.noise_curve is not None:
        noise = bin_noise(data.observed, data.charges(), fit.noise_curve,
                          files=data.files()).scaled(scale)
    # the per-scan cut in the scaled units (None: no measurement has one)
    cut = None if data.scan_cut is None or not data.cut.any() else [
        None if c is None else ScanCut(c.weights, np.asarray(c.noise, float) / scale[i],
                                       c.half, c.steepness)
        for i, c in enumerate(data.scan_cut)]
    # a measurement whose own fit failed (non-finite loss, placeholder parameters) is not resampled
    fit_ok = np.array([np.isfinite(fit.fits[int(k)].nll[i]) for i, k in enumerate(fit.selected_K)])
    groups = {
        int(k): np.flatnonzero((fit.selected_K == k) & fit_ok) for k in np.unique(fit.selected_K)
    }
    groups = {k: idx for k, idx in groups.items() if len(idx)}

    draw_a = np.full((m_total, n_boot, k_max), np.nan)
    draw_n, draw_p = draw_a.copy(), draw_a.copy()
    ok = np.zeros((m_total, n_boot), dtype=bool)

    # the fitted curve (noise-scaled) and the starting point of every group
    ref: dict[int, dict[str, Any]] = {}
    for k, idx in groups.items():
        kf = fit.fits[k]
        bins = [data.bins[i] for i in idx]
        batch = PaddedBatch.from_arrays(
            bins, [np.zeros(len(b)) for b in bins], data.n_max[idx], backend,
            cut=None if cut is None else [None if cut[i] is None else cut[i].scaled(1.0)
                                          for i in idx],
        )
        shape_w = shape_weights([data.shapes[i] for i in idx], k, backend)
        model = MixtureBatch(
            batch, shape_w, backend.tensor(kf.log_A[idx]), backend.tensor(kf.n_raw[idx]),
            backend.tensor(kf.logit_p[idx]), [str(kinds[i]) for i in idx],
        )
        pred = model.predict().detach().cpu().numpy()
        ref[k] = {
            "start": Start(kf.log_A[idx], kf.n_raw[idx], kf.logit_p[idx]),
            "pred": [pred[: len(b), j].astype(np.float64) for j, b in enumerate(bins)],
            "sd": None if noise is None else [np.sqrt(v) for v in noise.select(idx).variances(
                [pred[: len(b), j].astype(np.float64) for j, b in enumerate(bins)])],
            "means": kf.means[idx], "bins": bins, "batch": batch, "shape_w": shape_w,
        }

    for it in range(n_boot):
        check_cancel(cancel)
        for k, idx in groups.items():
            info = ref[k]
            observed = []
            for j, m in enumerate(idx):
                rng = np.random.default_rng([config.seed, 3, it, int(keys[m])])
                pred = info["pred"][j]
                if kinds[m] == "gaussian":
                    sd = 1.0 if info["sd"] is None else info["sd"][j]
                    observed.append(pred + sd * rng.standard_normal(len(pred)))
                else:
                    observed.append(rng.poisson(np.maximum(pred, 0.0)).astype(np.float64))
            prep = prepare(
                info["bins"], observed, [data.shapes[i] for i in idx], data.n_max[idx],
                np.ones(len(idx)), [str(kinds[i]) for i in idx], backend, keys=keys[idx],
                bin_noise=None if noise is None else noise.select(idx),
                scan_cut=None if cut is None else [cut[i] for i in idx],
            )
            try:
                model, nll = fit_batch(
                    prep, k, backend, n_restarts=config.n_restarts, adam_steps=config.adam_steps,
                    lbfgs_steps=0, lr_adam=config.lr_adam, lr_adam_end=config.lr_adam_end,
                    seed=config.seed + 1000 * (it + 1), warm=info["start"],
                    warm_noise=config.warm_noise, grad_clip=config.grad_clip,
                    polish_steps=config.polish_steps, cancel=cancel,
                )
            except FitError:
                log.warning("resample %d, K=%d: every measurement failed", it, k)
                continue
            par = model.parameters_numpy()
            amp = par["A"] * scale[idx][:, None]
            good = (
                np.isfinite(nll) & np.isfinite(amp).all(1)
                & np.isfinite(par["n"]).all(1) & np.isfinite(par["p"]).all(1)
            )
            draw_a[idx[good], it, :k] = amp[good]
            draw_n[idx[good], it, :k] = par["n"][good]
            draw_p[idx[good], it, :k] = par["p"][good]
            ok[idx[good], it] = True
        report(progress, it + 1, n_boot)

    # put the components of every draw in the order of the original fit
    for k, idx in groups.items():
        sub = (slice(None), slice(None), slice(0, k))
        a, n, p = draw_a[idx][sub], draw_n[idx][sub], draw_p[idx][sub]
        perm = match_components(ref[k]["means"], n * p)
        for arr, src in ((draw_a, a), (draw_n, n), (draw_p, p)):
            arr[idx, :, :k] = np.take_along_axis(src, perm, axis=2)

    mean_d = draw_n * draw_p
    frac_d = draw_a / np.maximum(np.nansum(draw_a, axis=2, keepdims=True), 1e-10)
    stats = {name: _nan_stats(x, ok, config.ci) for name, x in
             (("A", draw_a), ("n", draw_n), ("p", draw_p), ("mean", mean_d), ("frac", frac_d))}
    # the population-weighted mean of every draw: its scatter is the error of the average the
    # analysis takes from K = 2 where the populations are far apart; positions and shares trade
    # off within a draw, so this is smaller than their errors combined (HISTORY 211)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        average_d = np.nansum(frac_d * mean_d, axis=2, keepdims=True)
    average_se = _nan_stats(average_d, ok, config.ci)[0][:, 0]

    curve_lo, curve_hi, offsets, comp_lo, comp_hi, comp_offsets = _curve_band(
        data, fit, ref, groups, draw_a, draw_n, draw_p, ok, config, backend, scale, cut
    )
    draws = BootstrapDraws(draw_a, draw_n, draw_p, ok) if config.keep_draws else None
    return BootstrapResult(
        config=config, selected_K=fit.selected_K.copy(), n_success=ok.sum(axis=1),
        average_se=average_se,
        A_se=stats["A"][0], n_se=stats["n"][0], p_se=stats["p"][0], mean_se=stats["mean"][0],
        population_se=stats["frac"][0], A_ci=stats["A"][1], n_ci=stats["n"][1], p_ci=stats["p"][1],
        mean_ci=stats["mean"][1], population_ci=stats["frac"][1], curve_lo=curve_lo,
        curve_hi=curve_hi, curve_offsets=offsets, draws=draws, component_lo=comp_lo,
        component_hi=comp_hi, component_offsets=comp_offsets,
    )


def nan_percentiles(x: np.ndarray, qs) -> list[np.ndarray]:
    """``np.nanpercentile(x, q, axis=0)`` (method "linear") for each ``q`` of ``qs``, from one
    sort: the same values, bit for bit, without NumPy's per-column loop, which it takes whenever
    ``x`` holds a NaN (6 s per chunk of 400 spectra of the bands at K = 2; 2026-11-11). A column
    with no value gives NaN."""
    s = np.sort(x, axis=0)  # NaN sort last
    n = (~np.isnan(x)).sum(axis=0)
    last = np.maximum(n - 1, 0)
    out = []
    for q in qs:
        index = (n - 1) * (np.float64(q) / 100)
        below = np.floor(index)
        gamma = index - below
        i = np.clip(below.astype(np.int64), 0, last)
        a = np.take_along_axis(s, i[None], axis=0)[0]
        b = np.take_along_axis(s, np.minimum(i + 1, last)[None], axis=0)[0]
        diff = b - a  # NumPy's interpolation, both halves
        value = np.where(gamma >= 0.5, b - diff * (1 - gamma), a + diff * gamma)
        out.append(np.where(n == 0, np.nan, value))
    return out


def _curve_band(data, fit, ref, groups, draw_a, draw_n, draw_p, ok, config, backend, scale,
                cut=None):
    """Per-bin percentiles over the resamples (intensity units) of the total curve and of each
    population: ``(lo, hi, offsets, comp_lo, comp_hi, comp_offsets)``; the population arrays hold,
    for each spectrum, its ``K`` curves one after the other. ``cut`` (per measurement None or a
    :class:`ScanCut` in the scaled units): the curves are the readings through the cut."""
    sizes = np.array([len(b) for b in data.bins])
    offsets = np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64)
    ks = fit.selected_K.astype(np.int64)
    comp_offsets = np.concatenate([[0], np.cumsum(sizes * ks)]).astype(np.int64)
    lo_all = np.full(offsets[-1], np.nan)
    hi_all = np.full(offsets[-1], np.nan)
    comp_lo = np.full(comp_offsets[-1], np.nan)
    comp_hi = np.full(comp_offsets[-1], np.nan)
    if not config.curve_band:
        return lo_all, hi_all, offsets, comp_lo, comp_hi, comp_offsets
    lo_q, hi_q = (100.0 - config.ci) / 2.0, 100.0 - (100.0 - config.ci) / 2.0
    chunk = 400
    for k, idx in groups.items():
        for start in range(0, len(idx), chunk):
            rows = np.arange(start, min(start + chunk, len(idx)))
            members = idx[rows]
            bins = [ref[k]["bins"][r] for r in rows]
            batch = PaddedBatch.from_arrays(
                bins, [np.zeros(len(b)) for b in bins], data.n_max[members], backend,
                cut=None if cut is None else [None if cut[i] is None else cut[i].scaled(1.0)
                                              for i in members],
            )
            shape_w = shape_weights([data.shapes[i] for i in members], k, backend)
            curves = np.full((config.n_boot, batch.b.shape[0], len(members)), np.nan)
            parts_all = np.full((config.n_boot, batch.b.shape[0], len(members), k), np.nan)
            for it in range(config.n_boot):
                good = ok[members, it]
                if not good.any():
                    continue
                a = draw_a[members, it, :k] / scale[members][:, None]  # noise-scaled amplitudes
                comp = convolve(
                    batch.b, backend.tensor(np.nan_to_num(draw_n[members, it, :k], nan=1.0)),
                    backend.tensor(np.nan_to_num(draw_p[members, it, :k], nan=0.5)), shape_w,
                ).detach().cpu().numpy()  # (B, M, K)
                parts = np.nan_to_num(a, nan=0.0)[None] * comp  # (B, M, K)
                if batch.scan_w is not None:  # each bin scaled by the share read through the cut
                    total = parts.sum(axis=2)
                    read = cut_reading(backend.tensor(total), batch.scan_w, batch.scan_c,
                                       batch.cut_half, batch.cut_steep).detach().cpu().numpy()
                    parts = parts * (read / np.maximum(total, 1e-30))[:, :, None]
                curves[it][:, good] = parts.sum(axis=2)[:, good]
                parts_all[it][:, good] = parts[:, good]
            enough = ok[members].sum(axis=1) >= 2
            lo, hi = nan_percentiles(curves, (lo_q, hi_q))
            lo, hi = lo * scale[members][None, :], hi * scale[members][None, :]
            clo, chi = nan_percentiles(parts_all, (lo_q, hi_q))
            clo, chi = clo * scale[members][None, :, None], chi * scale[members][None, :, None]
            for j, m in enumerate(members):
                if enough[j]:
                    lo_all[offsets[m]:offsets[m + 1]] = lo[: sizes[m], j]
                    hi_all[offsets[m]:offsets[m + 1]] = hi[: sizes[m], j]
                    a, b = comp_offsets[m], comp_offsets[m + 1]
                    comp_lo[a:b] = clo[: sizes[m], j, :].T.ravel()  # population by population
                    comp_hi[a:b] = chi[: sizes[m], j, :].T.ravel()
    return lo_all, hi_all, offsets, comp_lo, comp_hi, comp_offsets


def bootstrap_by_k(
    data: Measurements,
    fit: FitResult,
    ks: Sequence[int],
    config: BootstrapConfig = BootstrapConfig(),  # noqa: B008
    *,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
) -> dict[int, BootstrapResult]:
    """Bootstrap every measurement at each K of ``ks`` (all of them must have been fitted): the
    fixed-K analysis. Each result is a :class:`BootstrapResult` with ``selected_K`` equal to K
    everywhere. A measurement's resamples depend only on its id and the draw, so the result at
    its selected K equals the one :func:`bootstrap` gives. ``progress`` counts resamples over
    all the Ks."""
    missing = [k for k in ks if k not in fit.fits]
    if missing:
        raise ValueError(f"K = {missing} was not fitted (fitted: {list(fit.k_values)})")
    out: dict[int, BootstrapResult] = {}
    for j, k in enumerate(ks):
        fixed = dataclasses.replace(
            fit, selected_K=np.full(len(fit), k, dtype=fit.selected_K.dtype)
        )

        def inner(done: int, each: int, j: int = j) -> None:  # each K's units, one after another
            report(progress, j * each + done, each * len(ks))

        out[k] = bootstrap(data, fixed, config, progress=inner, cancel=cancel)
    return out


def _empty_like(part: BootstrapResult, n: int, k: int) -> BootstrapResult:
    """``n`` measurements at K = ``k`` without a bootstrap (no successful resample, NaN values,
    no curve band), shaped like ``part``."""
    def nan(a: np.ndarray) -> np.ndarray:
        return np.full((n, *a.shape[1:]), np.nan)

    draws = None
    if part.draws is not None:
        draws = BootstrapDraws(nan(part.draws.A), nan(part.draws.n), nan(part.draws.p),
                               np.zeros((n, *part.draws.ok.shape[1:]), dtype=bool))
    comp = {}
    if part.component_lo is not None:
        comp = {"component_lo": np.empty(0), "component_hi": np.empty(0),
                "component_offsets": np.zeros(n + 1, dtype=np.int64)}
    return BootstrapResult(
        config=part.config, selected_K=np.full(n, k, dtype=np.int64),
        n_success=np.zeros(n, dtype=np.int64),
        **{name: nan(getattr(part, name)) for name in (
            "A_se", "n_se", "p_se", "mean_se", "population_se",
            "A_ci", "n_ci", "p_ci", "mean_ci", "population_ci")},
        curve_lo=np.empty(0), curve_hi=np.empty(0),
        curve_offsets=np.zeros(n + 1, dtype=np.int64), draws=draws, **comp,
        average_se=None if part.average_se is None else np.full(n, np.nan),
    )


def same_values(a: BootstrapConfig, b: BootstrapConfig) -> bool:
    """Whether bootstraps made with ``a`` and ``b`` hold the same values: every setting but
    ``keep_draws``, which only says whether the resamples are stored (owner, 2026-11-13: a
    bootstrap made without them is kept, not made again)."""
    return (dataclasses.replace(a, keep_draws=True)
            == dataclasses.replace(b, keep_draws=True))


def _merged_draws(parts: Sequence[BootstrapResult], order: np.ndarray
                  ) -> BootstrapDraws | None:
    """The draws of :meth:`BootstrapResult.merge`'s parts in ``order``; None when no part
    kept them. A part without draws (made before they were kept) has none for its
    measurements (``ok`` false), and the populations of every part fill the widest's (the
    parts' selected K may differ)."""
    have = [p.draws for p in parts if p.draws is not None]
    if not have:
        return None
    n_boot = have[0].ok.shape[1]
    width = max(d.A.shape[2] for d in have)

    def piece(part: BootstrapResult, name: str) -> np.ndarray:
        if part.draws is None:
            return (np.zeros((len(part), n_boot), dtype=bool) if name == "ok"
                    else np.full((len(part), n_boot, width), np.nan))
        values = getattr(part.draws, name)
        if name != "ok" and values.shape[2] < width:
            pad = np.full((*values.shape[:2], width - values.shape[2]), np.nan)
            values = np.concatenate([values, pad], axis=2)
        return values

    return BootstrapDraws(*(np.concatenate([piece(p, name) for p in parts])[order]
                            for name in ("A", "n", "p", "ok")))


def fixed_ks(config: BootstrapConfig, fitted: Sequence[int]) -> tuple[int, ...]:
    """The K values at which ``config`` bootstraps every measurement (``ks``), among those
    ``fitted``: none for ``'selected'``, every fitted K for ``'all'``."""
    if config.ks == "selected":
        return ()
    if config.ks == "all":
        return tuple(sorted(int(k) for k in fitted))
    return tuple(sorted(int(k) for k in config.ks if k in fitted))


def added_settings(held: BootstrapConfig, new: BootstrapConfig) -> BootstrapConfig | None:
    """The settings of a bundle whose bootstrap (made with ``held``) takes what ``new`` adds,
    or None when ``new`` needs it made again. When they differ only in ``ks`` and ``set_k``
    nothing already made changes (each measurement is seeded from its own id): the bootstrap
    is kept and only what is missing is added, ``ks`` the union of both (a fixed-K bootstrap is
    never dropped) and ``set_k`` as ``new``; ``keep_draws`` changes only what is stored from
    then on (:func:`same_values`). Any other difference (the resamples, the refits) changes the
    values: None."""
    if not same_values(dataclasses.replace(held, ks=new.ks, set_k=new.set_k), new):
        return None
    if "all" in (held.ks, new.ks):
        ks: str | tuple[int, ...] = "all"
    else:
        union = set(() if held.ks == "selected" else held.ks)
        union |= set(() if new.ks == "selected" else new.ks)
        ks = tuple(sorted(union)) or "selected"
    return dataclasses.replace(new, ks=ks)


def scatter(part: BootstrapResult, rows, n: int, k: int,
            base: BootstrapResult | None = None) -> BootstrapResult:
    """A fixed-K (``k``) bootstrap of ``n`` measurements with ``part`` (a bootstrap of the
    measurements at ``rows``) in place, and the others taken from ``base`` (an earlier fixed-K
    bootstrap at ``k``; it must have the same settings) or left without a bootstrap: a partial
    fixed-K bootstrap, for the measurements shown at a K other than their selected one."""
    rows = np.asarray(rows, dtype=np.int64)
    others = np.setdiff1d(np.arange(n), rows)
    if base is not None and not same_values(base.config, part.config):
        raise ValueError("the bootstrap there was made with other settings: redo it first")
    rest = base.select(others) if base is not None else _empty_like(part, len(others), k)
    return BootstrapResult.merge([part, rest], [rows, others])


def selected_from(fit: FitResult, by_k: Mapping[int, BootstrapResult]) -> BootstrapResult:
    """The bootstrap at each measurement's selected K, taken from fixed-K results (``by_k`` must
    cover every selected K); the same as :func:`bootstrap` would give."""
    needed = sorted(set(int(k) for k in fit.selected_K))
    if any(k not in by_k for k in needed):
        raise ValueError(f"by_k must cover the selected K values {needed}")
    rows = [np.flatnonzero(fit.selected_K == k) for k in needed]
    return BootstrapResult.merge([by_k[k].select(r) for k, r in zip(needed, rows, strict=True)],
                                 rows)
