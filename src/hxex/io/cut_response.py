# SPDX-License-Identifier: GPL-3.0-or-later
"""The instrument's per-scan cut, measured from a dataset's own undeuterated spectra (PLAN Next
steps 24): the mean reading of a peak whose expected height in one scan is ``mu`` times the
noise the scan recorded is ``mu m(mu)``, ``m(mu) = plateau / (1 + (half / mu)^steepness)``.
The reader collects, for every undeuterated spectrum summed from scans that record their
noise, each scan's reading of each natural-abundance peak against its expected height (the
scan's tallest envelope peak as the reference, when it is at least :data:`REFERENCE_MIN` times
the noise there; the envelope's abundances give every other peak's expected height), binned by
the expected height in units of the noise (:data:`BANDS`), one set of bands per scan type (MS
level, activation, resolving power). :func:`fit_response` fits the curve to the band means;
a scan type without enough readings on both sides of the cut keeps the built-in response
(:data:`hxex.spectra.CUT_HALF`, :data:`hxex.spectra.CUT_STEEPNESS`, measured on one Orbitrap)
and the read says so. Each spectrum's scan record then carries its scan type's response, and
the fit reads the spectrum through it (:func:`hxex.model.mixture.cut_reading`)."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np

from ..spectra import CUT_HALF, CUT_STEEPNESS

BANDS = np.exp(np.linspace(np.log(0.05), np.log(1000.0), 41))  # expected height / noise
CENTRES = np.sqrt(BANDS[:-1] * BANDS[1:])
REFERENCE_MIN = 20.0  # the reference peak's height over the scan's noise
READ_PPM = 10.0  # the window about each peak's predicted m/z a scan's reading is taken in
MAX_READING = 2.5  # a reading above this is another ion's peak in the window, not this one's
MIN_BAND = 30  # readings a band needs to count
MIN_READINGS = 300  # readings a scan type needs for a response of its own
BUILT_IN_PLATEAU = 0.974


@dataclass(frozen=True)
class CutResponse:
    """One scan type's response: ``half`` (the expected height, in units of the scan's noise,
    at which half of a peak's signal is kept), ``steepness``, ``plateau`` (the share kept far
    above the noise; a scale the fitted amplitude takes up), from ``n_readings`` peak readings
    of ``n_spectra`` undeuterated spectra; ``measured`` False where the built-in response
    stands in (``reason`` says why)."""

    scan_type: str
    half: float
    steepness: float
    plateau: float
    n_readings: int
    n_spectra: int
    measured: bool
    reason: str = ""

    def to_dict(self) -> dict:
        return {"scan_type": self.scan_type, "half": round(float(self.half), 4),
                "steepness": round(float(self.steepness), 4),
                "plateau": round(float(self.plateau), 4), "n_readings": int(self.n_readings),
                "n_spectra": int(self.n_spectra), "measured": bool(self.measured),
                "reason": self.reason}

    @classmethod
    def from_dict(cls, d: Mapping) -> CutResponse:
        return cls(str(d["scan_type"]), float(d["half"]), float(d["steepness"]),
                   float(d.get("plateau", BUILT_IN_PLATEAU)), int(d.get("n_readings", 0)),
                   int(d.get("n_spectra", 0)), bool(d.get("measured", False)),
                   str(d.get("reason", "")))


def built_in(scan_type: str, reason: str, n_readings: int = 0, n_spectra: int = 0) -> CutResponse:
    """The built-in response standing in for a scan type."""
    return CutResponse(scan_type, CUT_HALF, CUT_STEEPNESS, BUILT_IN_PLATEAU, n_readings,
                       n_spectra, False, reason)


def scan_type_of(ms_level: int, activation: Sequence[str], resolution: float) -> str:
    """The name of a kind of scan: ``'ms1'``, ``'ms2 etd'``, with ``' R60000'`` when the
    resolving power is recorded."""
    name = f"ms{int(ms_level)}"
    if activation:
        name += " " + "+".join(str(a) for a in activation)
    if np.isfinite(resolution) and resolution > 0:
        name += f" R{int(round(float(resolution)))}"
    return name


def new_bands() -> np.ndarray:
    """Empty bands: ``(3, len(BANDS) - 1)``: the number of readings, their sum, the sum of
    their squares, per band of expected height over noise."""
    return np.zeros((3, len(BANDS) - 1))


def add_readings(bands: np.ndarray, mu: np.ndarray, reading: np.ndarray) -> None:
    """Add readings ``reading`` (observed over expected) of peaks of expected height ``mu``
    (over the scan's noise) to ``bands`` in place."""
    mu = np.asarray(mu, dtype=np.float64)
    r = np.asarray(reading, dtype=np.float64)
    # readings outside the bands (peaks expected far below any cut, or far above) say nothing
    ok = np.isfinite(mu) & np.isfinite(r) & (mu >= BANDS[0]) & (mu < BANDS[-1])
    if not ok.any():
        return
    k = np.clip(np.searchsorted(BANDS, mu[ok], side="right") - 1, 0, len(BANDS) - 2)
    np.add.at(bands[0], k, 1.0)
    np.add.at(bands[1], k, r[ok])
    np.add.at(bands[2], k, r[ok] ** 2)


def scan_readings(mz: np.ndarray, y: np.ndarray, pred: np.ndarray, half_width: np.ndarray,
                  shape: np.ndarray, noise_at: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """One scan's readings of an undeuterated ion's natural-abundance peaks: ``(mu, reading)``
    for every envelope position but the reference (the tallest expected, when its reading is
    at least :data:`REFERENCE_MIN` times the noise there; else nothing). ``mz``, ``y``: the
    scan's points (m/z sorted); ``pred``: the bins' predicted m/z; ``half_width``: the picking
    window's half-width at each; ``shape``: the envelope's abundances at the first bins;
    ``noise_at``: the noise the scan recorded at each bin. A position's reading is the tallest
    point within :data:`READ_PPM` of its m/z (or ``half_width`` when narrower; 0 when none):
    the picking window is wider than a scan's peak, and in a crowded scan it holds other
    ions' peaks, which a reading above :data:`MAX_READING` also gives away (left out)."""
    n = min(len(shape), len(pred))
    if n < 2 or not len(mz):
        return np.zeros(0), np.zeros(0)
    full = np.asarray(pred, dtype=np.float64)
    pred = full[:n]
    half_width = np.minimum(np.broadcast_to(half_width, full.shape)[:n], READ_PPM * 1e-6 * pred)
    shape = np.asarray(shape, dtype=np.float64)[:n]
    noise_at = np.asarray(noise_at, dtype=np.float64)[:n]
    a = np.searchsorted(mz, pred - half_width)
    z = np.searchsorted(mz, pred + half_width)
    top = np.array([float(y[i:j].max()) if j > i else 0.0 for i, j in zip(a, z, strict=True)])
    ref = int(np.argmax(shape))
    if not (noise_at[ref] > 0) or top[ref] < REFERENCE_MIN * noise_at[ref]:
        return np.zeros(0), np.zeros(0)
    expected = top[ref] * shape / shape[ref]
    keep = (np.arange(n) != ref) & (shape > 0) & (noise_at > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        mu = expected[keep] / noise_at[keep]
        reading = top[keep] / expected[keep]
    own = reading <= MAX_READING
    return mu[own], reading[own]


def _curve(mu: np.ndarray, half: float, steepness: float, plateau: float) -> np.ndarray:
    with np.errstate(over="ignore"):
        return plateau / (1.0 + (half / mu) ** steepness)


def fit_response(bands: np.ndarray, scan_type: str, n_spectra: int) -> CutResponse:
    """The response of one scan type from its bands (:func:`new_bands`): the curve fitted to
    the band means (each band of at least :data:`MIN_BAND` readings, weighted by its count)
    when the readings number at least :data:`MIN_READINGS` and cover both sides of the cut
    (bands below 1 and above 4 times the noise); else the built-in response with the reason."""
    from scipy.optimize import least_squares

    n, s1, s2 = np.asarray(bands, dtype=np.float64)
    total = int(n.sum())
    ok = n >= MIN_BAND
    low, high = ok & (CENTRES < 1.0), ok & (CENTRES > 4.0)
    if total < MIN_READINGS or not low.any() or not high.any():
        why = (f"{total} readings" if total < MIN_READINGS
               else "no band of readings " + ("below" if not low.any() else "above")
               + " the cut")
        return built_in(scan_type, why, total, n_spectra)
    mean = s1[ok] / n[ok]
    weight = np.sqrt(n[ok])
    centres = CENTRES[ok]

    def residual(theta):
        half, steep, plateau = np.exp(theta[0]), np.exp(theta[1]), theta[2]
        return weight * (_curve(centres, half, steep, plateau) - mean)

    start = np.array([np.log(CUT_HALF), np.log(CUT_STEEPNESS), BUILT_IN_PLATEAU])
    fit = least_squares(residual, start, bounds=([np.log(0.1), np.log(0.3), 0.2],
                                                  [np.log(50.0), np.log(10.0), 2.0]))
    half, steep, plateau = float(np.exp(fit.x[0])), float(np.exp(fit.x[1])), float(fit.x[2])
    return CutResponse(scan_type, half, steep, plateau, total, int(n_spectra), True)


def responses_text(responses: Sequence[Mapping | CutResponse]) -> str | None:
    """One sentence per scan type on the cut's response the read measured (for the warning
    and ``hxex info``); None without any."""
    if not responses:
        return None
    items = [r if isinstance(r, CutResponse) else CutResponse.from_dict(r) for r in responses]
    parts = []
    for r in items:
        if r.measured:
            parts.append(f"{r.scan_type}: half the signal kept at {r.half:.2f} x the noise, "
                         f"steepness {r.steepness:.2f} ({r.n_readings:,} peak readings of "
                         f"{r.n_spectra:,} undeuterated spectra)")
        else:
            parts.append(f"{r.scan_type}: the built-in response ({r.reason}; half at "
                         f"{r.half:.2f} x the noise, steepness {r.steepness:.2f})")
    return "per-scan cut response by scan type: " + "; ".join(parts)
