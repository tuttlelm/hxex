# SPDX-License-Identifier: GPL-3.0-or-later
"""Peak picking at predicted deuterium positions.

Bin ``n`` is the isotope cluster of nominal mass +n. By default its position is the cluster's
abundance-weighted mass from the composition (the composition ladder); pyHXExpress's ExMS
spacing is an option and also gives the first pass that estimates the deuteration level. Each
bin takes the tallest peak whose apex lies inside a +/- ppm window (or, as pyHXExpress, the
tallest point in it; docs/PEAK_PICKING.md), its height or its area as the bin's value
(:mod:`hxex.picking.measure`), the window moved onto the
undeuterated envelope's peaks for a series off its m/z (:mod:`hxex.picking.mz_check`). Picking
covers every bin up to a limit set by the amide count and ends ``zero_filling`` bins after the
last bin that reaches the noise threshold, so a valley inside a multimodal envelope never ends
picking early.
"""

from __future__ import annotations

import dataclasses
import logging
from collections.abc import Callable, Mapping
from dataclasses import dataclass

import numpy as np
from scipy.stats import binom

from .. import chem
from ..hooks import CancelHook, ProgressHook, check_cancel, report
from ..spectra import SpectrumSet, _objects
from .binned import CLAIM_COLUMNS, BinnedSet
from .claims import Claims, claims
from .config import APEX_PICKS, DEFAULT_PICKER_CONFIG, PickerConfig
from .measure import PeakMeasure, _profile, area_values, choose_measure
from .mz_check import series_offsets
from .screen import RAW_SCORES, STICK_POINTS, off_position_scores, raw_scores

log = logging.getLogger(__name__)

GAP_SPACING = 2.5  # profile points further apart than this many median spacings: a gap
# ExMS isotope spacing (Da) for the first five steps; later steps repeat the last value.
EXMS_DELTA_M = (1.003355, 1.003355, 1.004816, 1.004816, 1.006277)


@dataclass(frozen=True)
class BinPlan:
    """Where the bins of one peptide are: predicted m/z for bins ``0..n`` (ExMS ladder), and the
    amide count; for the composition ladder also the undeuterated m/z, the charge, the number
    of exchangeable sites and the natural isotope clusters (abundance, mass offset in Da)."""

    pred_mz: np.ndarray
    max_namides: int
    undeut_mz: float = float("nan")
    charge: int = 0
    n_sites: int = 0
    clusters: tuple[np.ndarray, np.ndarray] | None = None


@dataclass(frozen=True)
class PickedSpectrum:
    """Result for one spectrum (see :class:`BinnedSet` for the meaning of the fields)."""

    mz: np.ndarray
    intensity: np.ndarray
    n_deut: np.ndarray
    peak_mz: np.ndarray
    mz_offset_ppm: float
    env_width: float
    env_symm: float
    max_namides: int
    threshold: float
    empty: bool
    no_signal: bool
    capped: bool
    screen: tuple[float, float, float, float] = (float("nan"),) * 4  # screen.raw_scores
    fit_offset_ppm: float = float("nan")  # the profile fit's (NaN: the pick)
    purity: float = float("nan")  # the profile fit's quality (profile.fit_quality)
    stray_share: float = float("nan")
    # the bin values of the two halves of the spectrum's scans summed, read at the positions
    # this pick found (odd, even; None: no halves; hxex.spectra.Spectrum)
    halves: tuple[np.ndarray, np.ndarray] | None = None


def predicted_mz(undeut_mz: float, charge: int, n_bins: int) -> np.ndarray:
    """Predicted m/z of bins ``0..n_bins`` (``n_bins + 1`` values), ExMS spacing."""
    steps = np.array(
        [EXMS_DELTA_M[k] if k < len(EXMS_DELTA_M) else EXMS_DELTA_M[-1] for k in range(n_bins)]
    )
    return np.concatenate([[0.0], np.cumsum(steps / charge)]) + undeut_mz


def plan_bins(
    peptide: str,
    charge: int,
    *,
    modification: str = "",
    config: PickerConfig = DEFAULT_PICKER_CONFIG,
    registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS,
    clusters: tuple[np.ndarray, np.ndarray] | None = None,
) -> BinPlan:
    """Predicted bin positions for a peptide.

    ``clusters`` replaces the ion's natural isotope clusters, for an ion-type mixture
    (:func:`hxex.chem.mixed_clusters`); bins then reach as far as the mixture does.

    The last bin is the highest possible deuteration plus the full natural-abundance envelope,
    plus the zero filling: ``amides + Hex + (natural-abundance peaks - 1) + zero_filling``. It
    only bounds the search, because picking ends ``zero_filling`` bins after the last bin that
    reaches the threshold. ``modification`` is the pyHXExpress modification string
    (``'H:1 Hex:1 ion_type:c undeut_mz:...'``).
    """
    spec = chem.parse_modification(modification)
    amides = chem.count_amides(
        peptide,
        ion_type=spec.ion_type,
        nterm_subtract=config.nterm_subtract,
        rules=config.amide_rules,
        registry=registry,
        parent_pos=spec.parent_pos,
        parent_nterm=spec.parent_nterm,
    )
    if clusters is None:
        clusters = chem.isotope_clusters(
            peptide,
            spec.ion_type,
            mod=spec,
            nterm_subtract=config.nterm_subtract,
            rules=config.amide_rules,
            registry=registry,
        )
    shape, offsets = clusters
    sites = chem.exchangeable_sites(
        peptide, mod=spec, ion_type=spec.ion_type, nterm_subtract=config.nterm_subtract,
        rules=config.amide_rules, registry=registry,
    )
    n_bins = amides + spec.hex + len(shape) - 1 + config.zero_filling
    undeut = chem.mz(peptide, charge, spec.ion_type, mod=spec, registry=registry)
    return BinPlan(predicted_mz(undeut, charge, n_bins), amides, undeut, charge, sites,
                   (shape, offsets))


COMPOSITION_PASSES = 2  # estimates of the deuteration level for the composition ladder
D_MINUS_H = 2.01410177812 - 1.00782503207  # mass of deuterium minus hydrogen (Da)


def composition_mz(plan: BinPlan, deuteration: float) -> np.ndarray:
    """Predicted m/z of every bin of ``plan`` from the composition: bin ``n`` is the cluster of
    nominal mass +n, the natural isotope clusters convolved with a binomial distribution of
    deuterium over the exchangeable sites with mean ``deuteration``, and sits at the cluster's
    abundance-weighted mass. Bins beyond the clusters' reach continue by one deuterium step."""
    shape, offsets = plan.clusters
    n = len(plan.pred_mz)
    s = plan.n_sites
    p = min(max(deuteration / s, 1e-9), 1 - 1e-9) if s > 0 else 0.0
    k = np.arange(s + 1)
    d = binom.pmf(k, s, p) if s > 0 else np.array([1.0])
    weight = np.zeros(n)
    mass = np.zeros(n)
    for j, (a, off) in enumerate(zip(shape, offsets, strict=True)):
        idx = j + k
        keep = idx < n
        w = d[keep] * a
        weight[idx[keep]] += w
        mass[idx[keep]] += w * (k[keep] * D_MINUS_H + off)
    known = weight > 1e-12 * weight.max()
    out = np.full(n, np.nan)
    out[known] = mass[known] / weight[known]
    first = int(np.flatnonzero(known)[0])
    out[:first] = out[first] - (first - np.arange(first)) * D_MINUS_H  # not reached in practice
    for i in range(first + 1, n):
        if not known[i]:
            out[i] = out[i - 1] + D_MINUS_H
    return plan.undeut_mz + out / plan.charge


def envelope(
    x: np.ndarray, y: np.ndarray, height: float
) -> tuple[float, float, float]:
    """Left and right m/z where the profile ``y(x)`` crosses ``height`` (linear interpolation),
    and the intensity at the left edge.

    The envelope runs from the first to the last point above ``height``. If the first (last)
    point is already above it, that point's m/z is the edge. Returns NaNs if ``height <= 0`` or
    no point is above it.
    """
    nan = (float("nan"),) * 3
    above = np.flatnonzero(y > height)
    if not height > 0 or len(above) == 0:
        return nan
    lower, upper = above[0], above[-1]
    if y[0] > height:
        left_mz, left_int = x[0], y[0]
    else:
        left_mz = x[lower] + (x[lower - 1] - x[lower]) * (height - y[lower]) / (
            y[lower - 1] - y[lower]
        )
        left_int = height
    if y[-1] > height:
        right_mz = x[-1]
    else:
        right_mz = x[upper] + (x[upper + 1] - x[upper]) * (height - y[upper]) / (
            y[upper + 1] - y[upper]
        )
    return float(left_mz), float(right_mz), float(left_int)


def _bin_values(
    mz: np.ndarray, y: np.ndarray, pred: np.ndarray, config: PickerConfig, charge: int,
    recorded: Mapping[str, float | None], peaks: tuple[np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Value for every bin (0 where its window holds nothing, or a rejected shoulder), and where
    it is (NaN where the value is 0). The window is ``config.half_width`` either side of the
    predicted m/z (``recorded``: the spectrum's recorded resolving power and its reference m/z).
    With ``config.pick = 'peak'`` the value is the height of the tallest of ``peaks`` (indices
    into the spectrum and their apex m/z, :func:`_peaks`) whose apex lies in the window, and
    where it is that apex; with ``'window_max'`` the tallest point in the window and its m/z,
    refined by a parabola through it and its two neighbours when they are lower."""
    lower, upper = config.window_edges(pred, charge, **recorded)
    values = np.zeros(len(pred))
    where = np.full(len(pred), np.nan)
    if config.pick in APEX_PICKS:
        index, apex = peaks if peaks is not None else _peaks(mz, y, charge)
        lo = np.searchsorted(apex, lower, side="left")
        hi = np.searchsorted(apex, upper, side="right")
        for i, (a, b) in enumerate(zip(lo, hi, strict=True)):
            if b > a:
                k = a + int(np.argmax(y[index[a:b]]))  # first maximum: ties resolved by m/z
                values[i] = y[index[k]]
                where[i] = apex[k]
        return values, where
    lo = np.searchsorted(mz, lower, side="left")
    hi = np.searchsorted(mz, upper, side="right")
    for i, (a, b) in enumerate(zip(lo, hi, strict=True)):
        window = y[a:b]
        if len(window) == 0:
            continue
        top = int(np.argmax(window))  # first maximum, so ties are resolved deterministically
        if len(window) >= config.shoulder_min_points and top in (0, len(window) - 1):
            continue  # the maximum is at the window edge: a shoulder of a neighbouring peak
        values[i] = window[top]
        if values[i] > 0:
            where[i] = _apex(mz, y, a + top, a, b)
    return values, where


def _peaks(mz: np.ndarray, y: np.ndarray, charge: int, span: tuple[float, float] | None = None
           ) -> tuple[np.ndarray, np.ndarray]:
    """The peaks of a spectrum (``mz`` sorted), within ``span`` (m/z) when given: their indices
    and apex m/z, in order of the apex. Profile data: every point above 0 whose neighbours on
    both sides are lower, a run of equal points (a flat, clipped top) counting as one point
    whose apex is the run's centre; a neighbour beyond a gap in the data (more than
    ``GAP_SPACING`` times the median spacing) counts as lower, but the first and last point of
    the spectrum have no neighbour on one side and are never peaks (a spectrum cut on a flank).
    The apex of a single point is the vertex of the parabola through it and its neighbours when
    both are lower, above 0 and evenly spaced, else the point. Centroided data (fewer than
    ``STICK_POINTS`` points per isotope step, ``1.00235 / charge``): every point above 0, at its
    own m/z."""
    a, b = 0, len(mz)
    if span is not None:
        a = max(int(np.searchsorted(mz, span[0], side="left")) - 1, 0)
        b = min(int(np.searchsorted(mz, span[1], side="right")) + 1, len(mz))
    x, v = mz[a:b], y[a:b]
    if len(x) == 0:
        return np.zeros(0, dtype=np.int64), np.zeros(0)
    d = np.diff(x)
    spacing = float(np.median(d[d > 0])) if (d > 0).any() else np.inf
    if len(x) < 3 or (1.00235 / charge) / spacing < STICK_POINTS:
        j = np.flatnonzero(v > 0)
        return a + j, x[j]
    gap = d > GAP_SPACING * spacing
    # runs of equal points (not across a gap): first and last index of each
    first = np.flatnonzero(np.r_[True, (v[1:] != v[:-1]) | gap])
    last = np.r_[first[1:] - 1, len(x) - 1]
    height = v[first]
    # the neighbour before the run: lower, or beyond a gap; outside the slice, the spectrum's
    lower_before = np.zeros(len(first), dtype=bool)
    inside = first > 0
    lower_before[inside] = gap[first[inside] - 1] | (v[first[inside] - 1] < height[inside])
    if first[0] == 0 and a > 0:
        lower_before[0] = (x[0] - mz[a - 1] > GAP_SPACING * spacing) or y[a - 1] < v[0]
    lower_after = np.zeros(len(first), dtype=bool)
    inside = last < len(x) - 1
    lower_after[inside] = gap[last[inside]] | (v[last[inside] + 1] < height[inside])
    if last[-1] == len(x) - 1 and b < len(mz):
        lower_after[-1] = (mz[b] - x[-1] > GAP_SPACING * spacing) or y[b] < v[-1]
    top = lower_before & lower_after & (height > 0)
    j, k = first[top], last[top]
    apex = 0.5 * (x[j] + x[k])  # a plateau's centre; a single point's own m/z
    single = np.flatnonzero((j == k) & (j > 0) & (j < len(x) - 1))
    if len(single):
        inner = j[single]
        x0, x1, x2 = x[inner - 1], x[inner], x[inner + 1]
        y0, y1, y2 = v[inner - 1], v[inner], v[inner + 1]
        even = np.maximum(x1 - x0, x2 - x1) < GAP_SPACING * np.minimum(x1 - x0, x2 - x1)
        ok = (y0 < y1) & (y2 < y1) & (y0 > 0) & (y2 > 0) & even
        with np.errstate(divide="ignore", invalid="ignore"):
            den = (x0 - x1) * (x0 - x2) * (x1 - x2)
            qa = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
            qb = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
            vertex = np.clip(-qb / (2 * qa), x0, x2)
        ok &= qa < 0
        apex[single[ok]] = vertex[ok]
    order = np.argsort(apex, kind="stable")
    return a + j[order], apex[order]


def _apex(mz: np.ndarray, y: np.ndarray, j: int, a: int, b: int) -> float:
    """The m/z of the local maximum at point ``j`` of the window ``a:b`` (its first maximum):
    the centre of the run of equal points it starts (a flat, clipped top) within the window,
    without a gap; else the vertex of the parabola through it and its neighbours when both are
    inside the window, lower and evenly spaced (profile data), else the point itself
    (centroided data, or an edge)."""
    e = j
    while (e + 1 < b and y[e + 1] == y[j]
           and mz[e + 1] - mz[e] < GAP_SPACING * (mz[j + 1] - mz[j])):
        e += 1
    if e > j:
        return float(0.5 * (mz[j] + mz[e]))
    if a < j < b - 1 and y[j - 1] < y[j] > y[j + 1] and y[j - 1] > 0 and y[j + 1] > 0:
        x0, x1, x2 = mz[j - 1], mz[j], mz[j + 1]
        if max(x1 - x0, x2 - x1) < GAP_SPACING * min(x1 - x0, x2 - x1):  # no gap in the profile
            y0, y1, y2 = y[j - 1], y[j], y[j + 1]
            den = (x0 - x1) * (x0 - x2) * (x1 - x2)
            a = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / den
            b = (x2 * x2 * (y0 - y1) + x1 * x1 * (y2 - y0) + x0 * x0 * (y1 - y2)) / den
            if a < 0:
                return float(min(max(-b / (2 * a), x0), x2))
    return float(mz[j])


def clean_profile(mz, intensity) -> tuple[np.ndarray, np.ndarray]:
    """``mz`` and ``intensity`` as float arrays sorted by m/z, without the points whose m/z is
    not finite (a NaN m/z cannot be placed, and would break the sort check), and with a
    non-finite intensity read as 0 (a NaN would win every window's maximum)."""
    mz = np.asarray(mz, dtype=np.float64)
    intensity = np.asarray(intensity, dtype=np.float64)
    if not np.isfinite(mz).all():
        keep = np.isfinite(mz)
        mz, intensity = mz[keep], intensity[keep]
    if not np.isfinite(intensity).all():
        intensity = np.where(np.isfinite(intensity), intensity, 0.0)
    if len(mz) > 1 and np.any(np.diff(mz) < 0):
        order = np.argsort(mz, kind="stable")
        mz, intensity = mz[order], intensity[order]
    return mz, intensity


def envelope_shape(mz: np.ndarray, values: np.ndarray, charge: int, env_threshold: float
                   ) -> tuple[float, float]:
    """The envelope's width (in mass units) at ``env_threshold`` of the tallest bin and its
    symmetry (2 minus the drop from the tallest to the left edge, relative to the tallest)."""
    if not len(values):
        return float("nan"), float("nan")
    ymax = float(values.max())
    left, right, left_int = envelope(mz, values, ymax * env_threshold)
    return charge * (right - left), (2.0 - (ymax - left_int) / ymax if ymax else float("nan"))


def clean_halves(mz, halves) -> tuple[np.ndarray, np.ndarray] | None:
    """The two halves of a spectrum's scans summed (:meth:`~hxex.spectra.SpectrumSet.halves`)
    cleaned as :func:`clean_profile` cleans the spectrum's ``mz``, so they stay parallel to
    its result; None for None."""
    if halves is None:
        return None
    mz = np.asarray(mz, dtype=np.float64)
    odd, even = (np.asarray(h, dtype=np.float64) for h in halves)
    if not np.isfinite(mz).all():
        keep = np.isfinite(mz)
        mz, odd, even = mz[keep], odd[keep], even[keep]
    odd = np.where(np.isfinite(odd), odd, 0.0)
    even = np.where(np.isfinite(even), even, 0.0)
    if len(mz) > 1 and np.any(np.diff(mz) < 0):
        order = np.argsort(mz, kind="stable")
        odd, even = odd[order], even[order]
    return odd, even


def half_values(mz: np.ndarray, halves, picked: PickedSpectrum, charge: int,
                measure: PeakMeasure | None) -> tuple[np.ndarray, np.ndarray] | None:
    """The bin values of ``halves`` (the odd and even scans' sums, cleaned with
    :func:`clean_halves`, parallel to the cleaned ``mz``) read where the pick found each bin's
    peak (``picked.peak_mz``: its value at that point of the grid, or the area about it with an
    area ``measure``, as the pick's own value was read); 0 for an empty bin. None without
    halves. The two see the same peptide at the same positions and differ only in their noise,
    which the noise stage measures from them (:func:`hxex.noise.file_noise`)."""
    if halves is None:
        return None
    where = np.asarray(picked.peak_mz, dtype=np.float64)
    at = np.full(len(where), -1, dtype=np.int64)
    found = np.isfinite(where)
    if found.any() and len(mz):
        j = np.clip(np.searchsorted(mz, where[found]), 1, max(len(mz) - 1, 1))
        left = np.abs(mz[j - 1] - where[found]) <= np.abs(mz[np.minimum(j, len(mz) - 1)]
                                                            - where[found])
        at[found] = np.where(left, j - 1, np.minimum(j, len(mz) - 1))
    out = []
    areas = measure is not None and measure.measure == "area" and _profile(mz, charge)[0]
    for h in halves:
        values = np.zeros(len(where))
        values[at >= 0] = h[at[at >= 0]]
        if areas:  # every bin the pick found, whatever the half holds at the apex itself
            values = area_values(mz, h, where, np.where(found, 1.0, 0.0), charge, measure)
        out.append(values)
    return out[0], out[1]


def mz_offset_ppm(peak_mz: np.ndarray, pred_mz: np.ndarray, intensity: np.ndarray,
                  threshold: float) -> float:
    """How far the picked peaks are from their predicted m/z: the intensity-weighted median of
    ``(peak - predicted) / predicted`` in ppm over the bins at or above ``threshold`` (NaN if
    there are none)."""
    keep = np.isfinite(peak_mz) & (intensity >= threshold) & (intensity > 0)
    if not keep.any():
        return float("nan")
    ppm = 1e6 * (peak_mz[keep] - pred_mz[keep]) / pred_mz[keep]
    w = intensity[keep]
    order = np.argsort(ppm)
    cum = np.cumsum(w[order])
    return float(ppm[order][np.searchsorted(cum, 0.5 * cum[-1])])


def pick_spectrum(
    mz: np.ndarray,
    intensity: np.ndarray,
    peptide: str,
    charge: int,
    *,
    modification: str = "",
    config: PickerConfig = DEFAULT_PICKER_CONFIG,
    registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS,
    plan: BinPlan | None = None,
    resolving_power: float | None = None,
    resolving_power_mz: float | None = None,
    window_shift_ppm: float = 0.0,
    measure: PeakMeasure | None = None,
    screen: bool = True,
) -> PickedSpectrum:
    """Pick one spectrum (arrays of m/z and intensity; sorted by m/z if they are not).
    ``resolving_power`` and ``resolving_power_mz`` are the spectrum's recorded values, used
    when ``config.resolving_power`` is ``'recorded'`` (:meth:`PickerConfig.half_width`).
    ``window_shift_ppm`` moves every window (and the screens' positions) by that many ppm from
    the predicted m/z; the bins keep their predicted m/z and the peaks' offset is measured
    from it. ``measure`` is the run's choice of bin value
    (:func:`~hxex.picking.measure.choose_measure`); None: heights (``config.measure`` is
    decided per run, not here). ``screen`` False leaves the screens' scores NaN (fragment ions
    are not screened)."""
    if not np.isfinite(window_shift_ppm):
        raise ValueError("window_shift_ppm must be finite")
    scale = 1.0 + float(window_shift_ppm) * 1e-6
    recorded = {"resolving_power": resolving_power, "resolving_power_mz": resolving_power_mz}
    plan = plan or plan_bins(
        peptide, charge, modification=modification, config=config, registry=registry
    )
    mz, intensity = clean_profile(mz, intensity)
    if config.noise_threshold:
        threshold = float(config.noise_threshold)
    elif len(intensity):
        threshold = config.noise_percent / 100.0 * float(intensity.max())
    else:
        threshold = float("nan")

    pred = plan.pred_mz
    peaks = None
    if config.pick in APEX_PICKS and len(pred):  # found once: the later passes only move windows
        reach = config.half_width(pred, charge, **recorded).max() + 1.00235 / charge
        span = (pred.min() * scale - reach, pred.max() * scale + reach)
        peaks = _peaks(mz, intensity, charge, span)
    values, where = _bin_values(mz, intensity, pred * scale, config, charge, recorded, peaks)
    if config.ladder == "composition" and plan.clusters is not None:
        # the deuteration level from a first pass with the ExMS ladder, then the composition
        # ladder; the level is estimated once more from those picks (a first pass that missed
        # peaks biases it), and the bins are picked again
        natural = float((np.arange(len(plan.clusters[0])) * plan.clusters[0]).sum())
        for _ in range(COMPOSITION_PASSES):
            strong = np.where(values >= threshold, values, 0.0)
            if strong.sum() <= 0:
                break
            centre = float((np.arange(len(strong)) * strong).sum() / strong.sum())
            level = min(max(centre - natural, 0.0), float(plan.n_sites))
            pred = composition_mz(plan, level)
            values, where = _bin_values(mz, intensity, pred * scale, config, charge, recorded,
                                        peaks)
    if measure is not None and measure.measure == "area":
        values = area_values(mz, intensity, where, values, charge, measure)
    n_last = len(pred) - 1
    # bins with intensity at or above the threshold (none if it is NaN; a zero threshold, from
    # noise_percent = 0 or an all-zero spectrum, does not make the empty bins signal)
    signal = np.flatnonzero((values > 0) & (values >= threshold))
    last = int(signal[-1]) if len(signal) else -1
    end = min(max(last, 0) + config.zero_filling, n_last)
    picked_mz, picked_y = pred[: end + 1], values[: end + 1]
    peak_mz = where[: end + 1]

    width, symm = envelope_shape(picked_mz, picked_y, charge, config.env_threshold)
    n_deut = np.arange(end + 1, dtype=np.int64)
    scores = PickedSpectrum.screen
    if screen and plan.clusters is not None and len(picked_y):
        scores = raw_scores(mz, intensity, picked_mz * scale, picked_y, n_deut, charge,
                            plan.clusters[0], plan.n_sites,
                            config.half_width(picked_mz * scale, charge, **recorded))
    return PickedSpectrum(
        mz=picked_mz,
        intensity=picked_y,
        n_deut=n_deut,
        peak_mz=peak_mz,
        mz_offset_ppm=mz_offset_ppm(peak_mz, picked_mz, picked_y, threshold),
        env_width=width,
        env_symm=symm,
        max_namides=plan.max_namides,
        threshold=threshold,
        empty=bool(picked_y.sum() == 0),
        no_signal=last < 0,
        capped=last >= 0 and last + config.zero_filling > n_last,
        screen=scores,
    )


def pick_spectra(
    spectra: SpectrumSet,
    config: PickerConfig = DEFAULT_PICKER_CONFIG,
    *,
    registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS,
    clusters: Mapping[int, tuple[np.ndarray, np.ndarray]] | None = None,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    measure: PeakMeasure | None = None,
    workers: int | None = None,
) -> BinnedSet:
    """Pick every spectrum of ``spectra``. Nothing is dropped; see the flags on the result.
    ``measure`` is the run's choice of bin value; None: decided here from ``spectra`` under
    ``config.measure`` (:func:`~hxex.picking.measure.choose_measure`).
    ``clusters`` gives the isotope clusters of some series (``data_id``), for example an
    ion-type mixture (:mod:`hxex.picking.envelope`); the others use their ion's natural ones.
    With ``config.off_mz_sd`` set, the series of peptide ions with undeuterated controls are
    checked for an envelope off its m/z first (:mod:`hxex.picking.mz_check`; flagged, the windows
    stay on the prediction), and their undeuterated clusters claimed by the listed ions with the
    same calibration (:mod:`hxex.picking.claims`). With ``pick = 'profile_fit'`` (a ``measure`` of
    ``'profile_fit'``) the profile fit then reads the bins (:mod:`hxex.picking.profile`), in up to
    ``workers`` processes (None: as many as it may use, up to eight). Otherwise, when the
    ``measure`` holds the run's peak shape, the profile fit gives the same spectra their ``purity``
    and ``stray_share`` only, fitted at each spectrum's own m/z offset (its pick's bright apexes)
    with no search: the bins keep the pick (docs/HISTORY.md, item 436)."""
    clusters = clusters or {}
    if measure is None:
        measure = choose_measure(spectra, config, registry=registry)
        log.info("picking: bins take %s", measure.describe())
    fitted = measure.measure == "profile_fit"
    purity_only = not fitted and measure.shape is not None
    parts = 10 if fitted else 3  # the pick's share of the stage: a tenth or a third
    # with the profile fit the pick seeds it: with areas (the closer start where weak peaks are
    # wider than tall ones; a Gaussian's when the run's area scale is unknown)
    seed = dataclasses.replace(measure, measure="area") if fitted else measure
    plans: dict[tuple, BinPlan] = {}
    picked: list[PickedSpectrum] = []
    n = len(spectra)
    off_rel, off_limit = np.full(n, np.nan), np.full(n, np.nan)
    claimed = Claims.none(n)
    from ..controls import fragment_ids
    from ..io.mzml import fragment_series

    # fragment ions: no m/z check, claims or screens (the screens' levels were set on peptides)
    skip = fragment_ids(spectra.modification, spectra.data_id,
                        fragment_series(spectra.source)) if n else set()
    if config.off_mz_sd is not None and n:
        checked = series_offsets(spectra, config, registry=registry, skip=skip,
                                 clusters=clusters)
        off_rel, off_limit = checked.per_spectrum(spectra.data_id)
        claimed = claims(spectra, config, checked, registry=registry, skip=skip)
        n_off = int(checked.off.sum())
        if n_off:
            log.warning("%d of %d series sit off their m/z in their undeuterated controls "
                        "(beyond %g times the run's scatter; flagged off_mz): most likely "
                        "another species, left out of the analysis ([analysis.filters] off_mz); "
                        "check their retention times", n_off, len(checked.data_id),
                        config.off_mz_sd)
    if config.uses_recorded:
        missing = int((~np.isfinite(spectra.resolving_power)).sum())
        if missing:
            log.warning("resolving_power = \"recorded\": %d of %d spectra have no recorded "
                        "resolving power (not read from Thermo raw files), so their window is "
                        "resolution_ppm = %g", missing, len(spectra), config.resolution_ppm)
    for i in range(len(spectra)):
        check_cancel(cancel)
        series = int(spectra.data_id[i])
        own = series if series in clusters else None
        key = (str(spectra.peptide[i]), int(spectra.charge[i]), str(spectra.modification[i]), own)
        if key not in plans:
            plans[key] = plan_bins(
                key[0], key[1], modification=key[2], config=config, registry=registry,
                clusters=None if own is None else clusters[own],
            )
        mz, y = spectra.spectrum(i)
        p = pick_spectrum(
            mz, y, key[0], key[1], modification=key[2], config=config, registry=registry,
            plan=plans[key], resolving_power=float(spectra.resolving_power[i]),
            resolving_power_mz=float(spectra.resolving_power_mz[i]), measure=seed,
            screen=series not in skip,
        )
        halves = clean_halves(mz, spectra.halves(i))
        if halves is not None:
            p = dataclasses.replace(p, halves=half_values(
                clean_profile(mz, y)[0], halves, p, key[1], seed))
        picked.append(p)
        if not (fitted or purity_only):
            report(progress, i + 1, len(spectra))
        elif i % 200 == 0:
            report(progress, i + 1, parts * len(spectra))
    binned = _assemble(spectra, picked)
    # the screens measure the pick (as without the fit: their limits were set on it)
    off_position = off_position_scores(binned, config, spectra.resolving_power,
                                       spectra.resolving_power_mz)
    if skip:
        off_position[np.isin(np.asarray(binned.data_id), list(skip))] = np.nan
    if fitted or purity_only:
        picked = _profile_fit(spectra, picked, plans, clusters, config, registry, measure,
                              progress=progress, cancel=cancel, workers=workers,
                              purity_only=purity_only, parts=parts)
        binned = _assemble(spectra, picked)
    return dataclasses.replace(
        binned, screen_off_position=off_position,
        envelope_offset_ppm=off_rel, envelope_offset_limit_ppm=off_limit,
        **{name: getattr(claimed, name) for name in CLAIM_COLUMNS})


def _profile_fit(spectra: SpectrumSet, picked: list[PickedSpectrum], plans: dict,
                 clusters: Mapping, config: PickerConfig, registry, measure: PeakMeasure, *,
                 progress=None, cancel=None, workers: int | None = None,
                 purity_only: bool = False, parts: int = 10,
                 ) -> list[PickedSpectrum]:
    """``picked`` with the profile fit's values (:mod:`hxex.picking.profile`) for the spectra
    it reads: peptide ions (ion type M, natural clusters) in profile mode, with signal; the
    others keep the pick. ``purity_only``: each of those spectra is fitted once at its own
    m/z offset (its injection's median where it has none) and takes only the fit's ``purity``
    and ``stray_share``; its bins, peak m/z, and ``fit_offset_ppm`` (NaN) stay the pick's.
    ``parts``: the progress reported so far was the pick's share, one ``parts``-th."""
    from ..controls import fragment_ids
    from ..io.mzml import SCAN_READERS, fragment_series
    from .measure import _profile
    from .mz_check import injection
    from .profile import (
        COARSE_EXPONENT,
        OffsetSearch,
        bin_positions,
        deuterium_distribution,
        fit_all,
        ion_moments,
        own_offset,
        search_offsets,
    )

    shape = measure.shape
    if shape is None:
        raise ValueError("the profile fit needs the run's peak shape (PeakMeasure.shape)")
    fragments = fragment_ids(spectra.modification, spectra.data_id,
                             fragment_series(spectra.source))
    scans = (spectra.source or {}).get("reader") in SCAN_READERS
    moments: dict[tuple, object] = {}
    rows, own, injections, kept_pick = [], [], [], {"fragment": 0, "ion type": 0,
                                                    "own envelope": 0, "centroided": 0}
    for i, p in enumerate(picked):
        series = int(spectra.data_id[i])
        mod = str(spectra.modification[i])
        if series in fragments:
            kept_pick["fragment"] += 1
            continue
        if chem.parse_modification(mod).ion_type != "M":
            kept_pick["ion type"] += 1
            continue
        if series in clusters:
            kept_pick["own envelope"] += 1
            continue
        if p.empty or not len(p.intensity):
            continue
        mz, _ = clean_profile(*spectra.spectrum(i))
        if not _profile(mz, int(spectra.charge[i]))[0]:
            kept_pick["centroided"] += 1
            continue
        key = (str(spectra.peptide[i]), int(spectra.charge[i]), mod, None)
        plan = plans[key]
        if key not in moments:
            moments[key] = ion_moments(key[0], modification=mod,
                                       nterm_subtract=config.nterm_subtract,
                                       rules=config.amide_rules, registry=registry)
        d = deuterium_distribution(p.intensity, plan.clusters[0], plan.n_sites)
        mean, _ = bin_positions(d, moments[key], len(p.intensity))
        own.append(own_offset(p.intensity, p.peak_mz, plan.undeut_mz + mean / plan.charge))
        injections.append(injection(spectra, i) if scans else (
            str(spectra.sample[i]), str(spectra.role[i]) if spectra.role is not None else "",
            float(np.nan_to_num(spectra.time[i], nan=-1.0)), str(spectra.rep[i])))
        rows.append((i, key))
    own = np.asarray(own, dtype=np.float64)
    search = search_offsets(own, injections)
    coarse = abs(measure.fwhm_exponent) < COARSE_EXPONENT
    if purity_only:  # one offset per spectrum: its own
        search = OffsetSearch(np.where(np.isfinite(own), own, search.centre), search.scatter,
                              0.0, 1.0)
        log.info("purity: %d spectra fitted at their own m/z offset (the bins keep the pick); "
                 "peak shape %s", len(rows), shape.describe())
    else:
        log.info("profile fit: %d spectra; m/z offsets searched %s%.1f ppm about their "
                 "injection's median (the run's scatter %.1f ppm), %s search; peak shape %s",
                 len(rows), "\u00b1", search.limit, search.scatter,
                 "coarse-then-fine" if coarse else "full-grid", shape.describe())
    others = ", ".join(f"{n} {what}" for what, n in kept_pick.items() if n)
    if others:
        log.info("%s: spectra that keep the pick%s: %s",
                 "purity" if purity_only else "profile fit",
                 " (no purity)" if purity_only else "", others)
    jobs = []
    for j, (i, key) in enumerate(rows):
        mz, y = clean_profile(*spectra.spectrum(i))
        jobs.append((i, mz, y, picked[i].intensity, plans[key], moments[key],
                     float(search.centre[j]),
                     None if purity_only else clean_halves(spectra.spectrum(i)[0],
                                                           spectra.halves(i))))
    span = None if progress is None else _Tail(progress, len(spectra), parts)
    fits = fit_all(jobs, measure, shape, search, coarse=coarse, workers=workers,
                   progress=span, cancel=cancel)
    out = list(picked)
    for i, fit in fits.items():
        if fit is None:
            continue
        p = picked[i]
        if purity_only:
            out[i] = dataclasses.replace(p, purity=fit.purity, stray_share=fit.stray_share)
            continue
        width, symm = envelope_shape(p.mz, fit.values, int(spectra.charge[i]),
                                     config.env_threshold)
        out[i] = dataclasses.replace(
            p, intensity=fit.values, peak_mz=fit.where,
            mz_offset_ppm=mz_offset_ppm(fit.where, p.mz, fit.values, p.threshold),
            env_width=width, env_symm=symm, empty=bool(fit.values.sum() == 0),
            fit_offset_ppm=fit.offset_ppm, purity=fit.purity,
            stray_share=fit.stray_share, halves=fit.halves)
    return out


class _Tail:
    """Progress of the profile fit as the rest of the picking stage after the pick, which was
    one ``parts``-th of it."""

    def __init__(self, progress, n: int, parts: int = 10):
        self.progress, self.n, self.parts = progress, n, parts

    def __call__(self, done: int, total: int) -> None:
        rest = (self.parts - 1) * self.n
        report(self.progress, self.n + int(rest * done / max(total, 1)), self.parts * self.n)


def _assemble(spectra: SpectrumSet, picked: list[PickedSpectrum]) -> BinnedSet:
    sizes = [len(p.mz) for p in picked]
    cat: Callable[[str, type], np.ndarray] = lambda name, dt: np.array(  # noqa: E731
        [getattr(p, name) for p in picked], dtype=dt
    )
    empty = np.empty(0)

    def half(k: int) -> np.ndarray:
        return np.concatenate([np.full(len(p.mz), np.nan) if p.halves is None
                               else np.asarray(p.halves[k], dtype=np.float64)[:len(p.mz)]
                               for p in picked]) if picked else empty

    return BinnedSet(
        mz=np.concatenate([p.mz for p in picked]) if picked else empty,
        intensity=np.concatenate([p.intensity for p in picked]) if picked else empty,
        intensity_odd=half(0), intensity_even=half(1),
        n_scans=np.asarray(spectra.n_scans, dtype=np.int64),
        recorded_noise=np.asarray(spectra.recorded_noise, dtype=np.float64),
        n_deut=np.concatenate([p.n_deut for p in picked]) if picked else empty.astype(np.int64),
        peak_mz=np.concatenate([p.peak_mz for p in picked]) if picked else empty,
        mz_offset_ppm=cat("mz_offset_ppm", np.float64),
        offsets=np.concatenate([[0], np.cumsum(sizes)]).astype(np.int64),
        env_width=cat("env_width", np.float64),
        env_symm=cat("env_symm", np.float64),
        max_namides=cat("max_namides", np.int64),
        threshold=cat("threshold", np.float64),
        empty=cat("empty", bool),
        no_signal=cat("no_signal", bool),
        capped=cat("capped", bool),
        fit_offset_ppm=cat("fit_offset_ppm", np.float64),
        purity=cat("purity", np.float64),
        stray_share=cat("stray_share", np.float64),
        **{name: np.array([p.screen[j] for p in picked], dtype=np.float64)
           for j, name in enumerate(RAW_SCORES)},
        sample=spectra.sample,
        peptide=spectra.peptide,
        peptide_range=spectra.peptide_range,
        file=spectra.file,
        label=spectra.label,
        spectrum_id=spectra.spectrum_id,
        start_seq=spectra.start_seq,
        end_seq=spectra.end_seq,
        charge=spectra.charge,
        rep=spectra.rep,
        data_id=spectra.data_id,
        time=spectra.time,
        modification=spectra.modification,
        rt=spectra.rt,
        role=spectra.role,
        rt_start=spectra.rt_start,
        rt_end=spectra.rt_end,
        drift_start=spectra.drift_start,
        drift_end=spectra.drift_end,
        mz_calibration_ppm=spectra.mz_calibration_ppm,
        scan_cut=_objects([None if rec is None else rec.at(p.mz)
                           for rec, p in zip(spectra.scans, picked, strict=True)]),
    )
