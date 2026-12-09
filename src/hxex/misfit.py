# SPDX-License-Identifier: GPL-3.0-or-later
"""The shape misfit of a run, measured from its controls, and what the population test's null
draws with it (docs/PLAN.md Next steps 43 and the noise study of 2026-12-01 to 2026-12-07;
docs/HISTORY.md items 460 and 461).

The fit weighs every bin by the file's own scan-to-scan noise alone (:mod:`hxex.noise`). What
a real envelope does beyond that noise, a flattened top, a tilt, a skew, a bin-to-bin
leftover, is reproducible from one replicate to the next and so is not noise; it belongs in
the test of how many populations a spectrum holds, not in the weights of the fit. This
module measures it from the run's own controls (undeuterated and fully deuterated, which hold
one population) and gives the population test's null its size:

- every usable control's K = 1 fit leaves a relative residual ``r = (observed - fit) / fit``
  on the bins at 5 % of the fit's top or more, each bin at its **envelope position** ``x``
  (the midpoint quantile of the fitted curve's cumulative sum, 0 at the light end and 1 at the
  heavy end), so that envelopes of different widths line up;
- ``r`` is projected on three orthonormal Legendre polynomials of ``x`` (a tilt, a flattened
  top or width, a skew: :func:`legendre_basis`); the coefficients carry a counting variance
  from the curve, which is taken out;
- the controls are pooled by **brightness band** (their tallest observed bin, bands a factor
  :data:`BAND_FACTOR` wide from the dimmest control up, widened where needed so that each holds
  at least :data:`MIN_BAND` controls where the controls allow: :func:`_band_edges`):
  per band the median coefficients (the mean shape every spectrum of that brightness
  carries), their robust variances beyond counting, the share of that variance the replicates
  of one ion have in common (the **shared share**), and the **per-bin leftover** after the
  smooth part, with its own shared share;
- the null of a spectrum at a step draws its fitted curve times ``1 + sum_k a_k c_k(x)``,
  ``a_k ~ N(mean_k, v_k)`` of its band, plus the per-bin leftover, plus the counting noise
  (:func:`misfit_draw`); the replicates of one ion in a set share the draw by the shared share
  (``a = sqrt(s) a_ion + sqrt(1 - s) a_spectrum``), so that the set test's null carries the
  covariance of a set's spectra (:mod:`hxex.analysis.set_test`).

A band with fewer than :data:`MIN_BAND` controls but at least :data:`MIN_TABLE` gives its
spectra an independent per-bin misfit of the band's measured excess instead (the smooth
components cannot be told from counting on so few); a band with fewer takes the nearest
measured band's draw; a run without controls draws the counting noise alone. Each state is
named in the dependability record (:func:`dependability`, ``hxex info``).

Pre-summed formats (SpecExport, HX-Express, pooled folders) have no scans to measure the
proportional noise term ``c`` from; :func:`presummed_c` reads it from the same controls'
residual beyond counting in the bright bins (the groups whose mean fit is :data:`C_FROM` or
more, where the fit on noise no longer adds to the residual), validated against the scan
halves of the same injections on a dataset recorded in both formats (3.2 against 3.6 %). A
run with no bright control group runs with ``c = 0``, named as a fallback.

Measured sizes (the private study, `analysis_examples/arm3s`): on two Q-TOF datasets the
controls' misfit beyond counting ramps from 0 to about 6 % of the envelope with brightness,
mostly a flattened top; a saturation-corrected dataset shows 0 to 1.4 %; an Orbitrap
dataset's is bin-to-bin (lag-1 correlation -0.3 to -0.5), which the per-bin leftover
carries. The replicates of a control ion share nearly all of it.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

log = logging.getLogger(__name__)

N_COMPONENTS = 3  # tilt, flattened top / width, skew
MIN_BAND = 20  # controls a band needs for its smooth components and shared share
MIN_TABLE = 5  # controls a band needs for its per-bin excess (the independent fallback)
MIN_REPLICATED = 5  # replicated control ions a band needs for a measured shared share
BAND_FACTOR = 3.0  # a brightness band's width in the tallest bin (edges at BAND_ANCHOR x powers)
BAND_ANCHOR = 1e3
MIN_BINS = 6  # bins at BIN_SHARE of the fit's top a control needs
BIN_SHARE = 0.05
# the controls' residual lag-1 correlation below the smooth draw's by more than this: the
# misfit is bin-to-bin (the per-bin leftover carries it), not a shape
LAG1_PER_BIN = 0.2
# the share of control sets reading two populations above which the measured misfit may hold
# real populations or another species (the study: 1-2 % on clean datasets, 5.7 % where the
# fully deuterated controls were ion-specifically wide)
TWO_RAISED = 0.05
C_FROM = 4e4  # mean fit of a group of bins from which the controls' leftover reads c
C_GROUP_FACTOR = 1.5  # log-spaced intensity groups of the bins
C_GROUP_MIN = 20  # bins a group needs
MEASURED, THIN, NONE, EMPTY = "measured", "thin", "none", "empty"

# the dependability states the flags dictionary explains (hxex.flags, family "population")
FLAG_STATES = ("proportional_noise_fallback", "controls_two_raised")


def legendre_basis(x, n: int = N_COMPONENTS) -> np.ndarray:
    """``(len(x), n)``: the orthonormal Legendre polynomials ``P_1`` to ``P_n`` on ``[0, 1]``
    (``sqrt(2k + 1) P_k(2x - 1)``): a tilt, a flattened top or width, a skew, shoulders."""
    t = 2.0 * np.asarray(x, dtype=np.float64) - 1.0
    cols = [np.sqrt(3) * t, np.sqrt(5) * 0.5 * (3 * t ** 2 - 1),
            np.sqrt(7) * 0.5 * (5 * t ** 3 - 3 * t),
            np.sqrt(9) * 0.125 * (35 * t ** 4 - 30 * t ** 2 + 3)]
    if n > len(cols):
        raise ValueError(f"at most {len(cols)} components")
    return np.stack(cols[:n], axis=1)


def envelope_positions(curve) -> np.ndarray:
    """Each bin's position in the fitted envelope: the midpoint quantile of the curve's
    cumulative sum (0 at the light end, 1 at the heavy end); evenly spaced for an empty
    curve."""
    c = np.clip(np.asarray(curve, dtype=np.float64), 0.0, None)
    total = c.sum()
    if not total > 0:
        return np.linspace(0.0, 1.0, len(c))
    cum = np.cumsum(c)
    return (cum - 0.5 * c) / total


def _num(x) -> float | None:
    x = float(x)
    return None if np.isnan(x) else x


def _nan(x) -> float:
    return float("nan") if x is None else float(x)


@dataclass(frozen=True)
class ShapeBand:
    """One brightness band of a :class:`ShapeLibrary`: controls whose tallest observed bin is
    in ``[low, high)``, ``n`` of them from ``n_replicated`` ions with two or more replicates;
    the ``mean`` coefficients of the smooth components (the shape every spectrum of that
    brightness carries), their ``variances`` beyond counting, the ``shared`` share of them
    within an ion (NaN: not measured, fewer than :data:`MIN_REPLICATED` replicated ions: every
    draw is shared); the per-bin leftover's sd ``perbin_sd`` and shared share
    ``perbin_shared`` (NaN likewise); ``excess_sd``, the whole misfit beyond counting per bin
    (the independent draw of a thin band); ``lag1_real`` and ``lag1_draw``, the controls'
    residuals' lag-1 correlation in bin space against the smooth draw's."""

    low: float
    high: float
    n: int
    n_replicated: int
    mean: tuple[float, ...]
    variances: tuple[float, ...]
    shared: float
    perbin_sd: float
    perbin_shared: float
    excess_sd: float
    lag1_real: float = float("nan")
    lag1_draw: float = float("nan")

    @property
    def state(self) -> str:
        """:data:`MEASURED` (the smooth components), :data:`THIN` (the per-bin excess alone)
        or :data:`NONE` (too few controls for either)."""
        if self.n >= MIN_BAND:
            return MEASURED
        return THIN if self.n >= MIN_TABLE else NONE

    @property
    def per_bin(self) -> bool:
        """Whether the controls' misfit is bin-to-bin rather than a shape (the per-bin leftover
        carries it): their lag-1 correlation below the smooth draw's by :data:`LAG1_PER_BIN`
        or more."""
        return (np.isfinite(self.lag1_real) and np.isfinite(self.lag1_draw)
                and self.lag1_real < self.lag1_draw - LAG1_PER_BIN)

    def _key(self) -> tuple:
        return (self.low, _num(self.high), self.n, self.n_replicated,
                tuple(round(m, 10) for m in self.mean),
                tuple(round(v, 12) for v in self.variances), _num(self.shared),
                round(self.perbin_sd, 10), _num(self.perbin_shared), round(self.excess_sd, 10))

    def to_dict(self) -> dict[str, Any]:
        return {"low": self.low, "high": None if np.isinf(self.high) else self.high,
                "n": self.n, "n_replicated": self.n_replicated, "mean": list(self.mean),
                "variances": list(self.variances), "shared": _num(self.shared),
                "perbin_sd": self.perbin_sd, "perbin_shared": _num(self.perbin_shared),
                "excess_sd": self.excess_sd, "lag1_real": _num(self.lag1_real),
                "lag1_draw": _num(self.lag1_draw)}

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> ShapeBand:
        return cls(float(d["low"]), float("inf") if d.get("high") is None else float(d["high"]),
                   int(d["n"]), int(d.get("n_replicated", 0)),
                   tuple(float(m) for m in d.get("mean", ())),
                   tuple(float(v) for v in d.get("variances", ())), _nan(d.get("shared")),
                   float(d.get("perbin_sd", 0.0)), _nan(d.get("perbin_shared")),
                   float(d.get("excess_sd", 0.0)), _nan(d.get("lag1_real")),
                   _nan(d.get("lag1_draw")))


@dataclass(frozen=True)
class ShapeLibrary:
    """A run's shape misfit by brightness band (:class:`ShapeBand`, in order of brightness),
    from ``n_controls`` controls."""

    bands: tuple[ShapeBand, ...]
    n_controls: int = 0

    def _key(self) -> tuple:
        return (tuple(b._key() for b in self.bands), self.n_controls)

    def __eq__(self, other) -> bool:
        if not isinstance(other, ShapeLibrary):
            return NotImplemented
        return self._key() == other._key()

    def __hash__(self) -> int:
        return hash(self._key())

    def band_of(self, top: float) -> ShapeBand | None:
        """The band of a spectrum whose tallest observed bin is ``top`` (beyond the ends: the
        nearest band); None without bands."""
        for b in self.bands:
            if b.low <= top < b.high:
                return b
        if not self.bands:
            return None
        return self.bands[0] if top < self.bands[0].low else self.bands[-1]

    def draw_band(self, top: float) -> tuple[ShapeBand | None, str]:
        """The band a null draw for a spectrum of brightness ``top`` uses and its state:
        ``(band, MEASURED)`` or ``(band, THIN)`` for the spectrum's own band, ``(nearest,
        NONE)`` when its own has too few controls (the nearest band with enough; its draw is
        made as that band's state says), or ``(None, EMPTY)`` when no band has."""
        own = self.band_of(top)
        if own is None:
            return None, EMPTY
        if own.state != NONE:
            return own, own.state
        usable = [b for b in self.bands if b.state != NONE]
        if not usable:
            return None, EMPTY
        mid = 0.5 * (own.low + min(own.high, 1e300))
        nearest = min(usable, key=lambda b: abs(np.log(max(0.5 * (b.low + min(b.high, 1e300)),
                                                            1.0)) - np.log(max(mid, 1.0))))
        return nearest, NONE

    def close_to(self, other: ShapeLibrary, share: float = 0.01, absolute: float = 1e-4
                 ) -> bool:
        """Whether this library and ``other`` would give the same null within ``share`` of
        each band's values (or ``absolute``, for values near 0): the same bands, and each
        band's mean, variances (as sd), shared shares, per-bin sd and excess within it, with
        the same state. The kept-library rule of :func:`hxex.reuse.kept_curve`."""
        if len(self.bands) != len(other.bands):
            return False

        def near(a: float, b: float) -> bool:
            if np.isnan(a) or np.isnan(b):
                return np.isnan(a) and np.isnan(b)
            return abs(a - b) <= max(share * max(abs(a), abs(b)), absolute)

        for mine, theirs in zip(self.bands, other.bands, strict=True):
            if mine.state != theirs.state or len(mine.mean) != len(theirs.mean):
                return False
            pairs = [*zip(mine.mean, theirs.mean, strict=True),
                     *zip(np.sqrt(mine.variances), np.sqrt(theirs.variances), strict=True),
                     (mine.shared, theirs.shared), (mine.perbin_sd, theirs.perbin_sd),
                     (mine.perbin_shared, theirs.perbin_shared),
                     (mine.excess_sd, theirs.excess_sd)]
            if not all(near(float(a), float(b)) for a, b in pairs):
                return False
        return True

    def to_dict(self) -> dict[str, Any]:
        return {"n_controls": self.n_controls, "bands": [b.to_dict() for b in self.bands]}

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> ShapeLibrary:
        return cls(tuple(ShapeBand.from_dict(b) for b in d.get("bands", ())),
                   int(d.get("n_controls", 0)))


def _band_edges(tops: np.ndarray) -> list[float]:
    """Bands of the tallest observed bin a factor :data:`BAND_FACTOR` wide (edges at 1,000
    times powers of the factor, whatever the instrument's units), from the dimmest control
    to the brightest; a band with fewer than :data:`MIN_BAND` controls is widened to take in
    the next brighter one (a short brightest band is taken in by the one below it), so that
    the bright end, where the misfit grows, keeps its own bands as long as it has the
    controls for them (bands of equal counts put every control above 134,000 of a dataset
    into one band and averaged the brightest controls' flattened top away; built check,
    2026-12-07)."""
    tops = np.asarray(tops, dtype=np.float64)
    lo, hi = float(max(tops.min(), 1.0)), float(tops.max())
    k0 = int(np.floor(np.log(lo / BAND_ANCHOR) / np.log(BAND_FACTOR)))
    edges = [0.0]
    k = k0 + 1
    while BAND_ANCHOR * BAND_FACTOR ** k <= hi:
        edges.append(float(BAND_ANCHOR * BAND_FACTOR ** k))
        k += 1
    edges.append(np.inf)
    counts = np.histogram(tops, bins=edges)[0]
    merged = [0.0]
    held = 0
    for count, high in zip(counts, edges[1:], strict=True):
        held += int(count)
        if held >= MIN_BAND or high == np.inf:
            if high == np.inf and held < MIN_BAND and len(merged) > 1:
                merged[-1] = np.inf  # the brightest leftover goes with the band below
            else:
                merged.append(float(high))
            held = 0
    if merged[-1] != np.inf:
        merged.append(np.inf)
    return merged


def _lag1(r: np.ndarray) -> float:
    if len(r) < 4 or np.ptp(r[:-1]) == 0 or np.ptp(r[1:]) == 0:
        return float("nan")
    return float(np.corrcoef(r[:-1], r[1:])[0, 1])


def _robust_sd(x: np.ndarray) -> float:
    return float(1.4826 * np.median(np.abs(x - np.median(x)))) if len(x) else float("nan")


def shape_library(
    observed: Sequence[np.ndarray], predicted: Sequence[np.ndarray],
    variances: Sequence[np.ndarray], ion: Sequence[str], *, edges: Sequence[float] | None = None,
    n_comp: int = N_COMPONENTS, seed: int = 0,
) -> ShapeLibrary:
    """The shape library of a run from its usable controls: per control its ``observed`` bins,
    its K = 1 fit's ``predicted`` curve (same units) and the counting ``variances`` at the fit
    (the file's full curve, or the pre-summed route's with its ``c``: the library holds only
    what is beyond them), and the ``ion`` the control measures (:func:`hxex.fit.measurements
    .ion_identity`: its replicates share it). ``edges``: the band edges (default the controls'
    own, :func:`_band_edges`). See the module."""
    coefs, coef_vars, lags, tops, residuals, used, rr, cv, xs = [], [], [], [], [], [], [], [], []
    ions: list[str] = []
    for o, p, v, name in zip(observed, predicted, variances, ion, strict=True):
        o, p, v = (np.asarray(a, dtype=np.float64) for a in (o, p, v))
        if not len(p) or not np.isfinite(p).all() or p.max() <= 0:
            continue
        use = p >= BIN_SHARE * p.max()
        if int(use.sum()) < MIN_BINS:
            continue
        x = envelope_positions(p)[use]
        r = ((o - p) / p)[use]
        c = (v / p ** 2)[use]
        X = legendre_basis(x, n_comp)
        H = np.linalg.pinv(X.T @ X) @ X.T
        coef = H @ r
        coefs.append(coef)
        coef_vars.append(np.einsum("kj,j,kj->k", H, c, H))
        lags.append(_lag1(r))
        tops.append(float(np.max(o)))
        residuals.append(r - X @ coef)
        used.append(np.flatnonzero(use))
        rr.append(r)
        cv.append(c)
        xs.append(x)
        ions.append(str(name))
    if not coefs:
        return ShapeLibrary((), 0)
    tops_a = np.asarray(tops)
    edges = list(edges) if edges is not None else _band_edges(tops_a)
    which = np.searchsorted(edges, tops_a, side="right") - 1
    rng = np.random.default_rng(seed)
    bands = []
    for bi in range(len(edges) - 1):
        items = np.flatnonzero(which == bi)
        low, high = float(edges[bi]), float(edges[bi + 1])
        if len(items) < MIN_TABLE:
            bands.append(ShapeBand(low, high, len(items), 0, (0.0,) * n_comp, (0.0,) * n_comp,
                                   float("nan"), 0.0, float("nan"), 0.0))
            continue
        A = np.array([coefs[i] for i in items])
        C = np.array([coef_vars[i] for i in items])
        mean = np.median(A, axis=0)  # robust: a few controls on another species must not size it
        spread = (1.4826 * np.median(np.abs(A - mean), axis=0)) ** 2
        v = np.clip(spread - np.median(C, axis=0), 0.0, None)
        by_ion: dict[str, list[int]] = {}
        for i in items:
            by_ion.setdefault(ions[i], []).append(i)
        own, own_pb = [], []
        for members in by_ion.values():
            if len(members) < 2:
                continue
            own.append(np.array([coefs[i] for i in members]).var(axis=0, ddof=1)
                       - np.array([coef_vars[i] for i in members]).mean(axis=0))
            common = set(used[members[0]].tolist())
            for i in members[1:]:
                common &= set(used[i].tolist())
            if len(common) >= 4:
                keep = sorted(common)
                vals = np.array([[residuals[i][np.searchsorted(used[i], k)] for k in keep]
                                 for i in members])
                cvs = np.array([[cv[i][np.searchsorted(used[i], k)] for k in keep]
                                for i in members])
                own_pb.append(float(np.median(vals.var(axis=0, ddof=1) - cvs.mean(axis=0))))
        n_rep = len(own)
        shared = float("nan")
        if n_rep >= MIN_REPLICATED:
            own_v = np.clip(np.median(np.array(own), axis=0), 0.0, None)
            with np.errstate(invalid="ignore", divide="ignore"):
                shared_k = np.where(v > 0, np.clip(1.0 - own_v / np.maximum(v, 1e-300), 0.0, 1.0),
                                    np.nan)
            if v.sum() > 0 and np.isfinite(shared_k).any():
                shared = float(np.nansum(shared_k * v) / v.sum())
            else:  # nothing varies beyond counting: nothing to share, and nothing drawn
                shared = 1.0
        # the per-bin leftover after the smooth part, beyond counting, and its shared share
        res_all = np.concatenate([residuals[i] for i in items])
        cv_all = np.concatenate([cv[i] for i in items])
        sd_res = _robust_sd(res_all)
        pb_var = max(sd_res ** 2 - float(np.median(cv_all)), 0.0)
        pb_shared = float("nan")
        if len(own_pb) >= MIN_REPLICATED and pb_var > 0:
            own_pb_v = max(float(np.median(own_pb)), 0.0)
            pb_shared = float(np.clip(1.0 - own_pb_v / pb_var, 0.0, 1.0))
        # the whole misfit beyond counting (the thin band's independent draw) and the lag-1
        # diagnostics: the controls' residuals against the smooth draw with counting noise
        sd_real = _robust_sd(np.concatenate([rr[i] for i in items]))
        sd_count = float(np.sqrt(np.median(cv_all)))
        excess = float(np.sqrt(max(sd_real ** 2 - sd_count ** 2, 0.0)))
        lag_draw = []
        for i in items:
            X = legendre_basis(xs[i], n_comp)
            draw = X @ (mean + rng.standard_normal(n_comp) * np.sqrt(v)) \
                + rng.standard_normal(len(rr[i])) * np.sqrt(cv[i])
            lag_draw.append(_lag1(draw))
        bands.append(ShapeBand(
            low, high, len(items), n_rep, tuple(float(m) for m in mean),
            tuple(float(x) for x in v), shared, float(np.sqrt(pb_var)), pb_shared, excess,
            float(np.nanmedian([lags[i] for i in items])) if items.size else float("nan"),
            float(np.nanmedian(lag_draw)) if lag_draw else float("nan")))
    return ShapeLibrary(tuple(bands), len(coefs))


def misfit_draw(curve: np.ndarray, library: ShapeLibrary | None, top: float,
                g_spectrum: np.random.Generator, g_ion: np.random.Generator | None
                ) -> np.ndarray | None:
    """The multiplicative misfit of one null draw for a spectrum of brightness ``top`` whose
    K-population fit is ``curve`` (``1 + shape``, clipped at 0; one value per bin), or None
    where there is nothing to draw (no library, or no band with enough controls:
    :meth:`ShapeLibrary.draw_band`). ``g_spectrum`` is the spectrum's own generator for this
    draw and ``g_ion`` its ion's (the replicates of one ion share it; None: no shared part).
    A measured band gives the smooth components with their mean, shared by the band's share,
    plus the per-bin leftover shared by its own; a thin band an independent per-bin misfit of
    the band's excess."""
    if library is None:
        return None
    band, state = library.draw_band(top)
    if band is None:
        return None
    n = len(curve)
    if band.state == THIN:
        if not band.excess_sd > 0:
            return None
        return np.clip(1.0 + band.excess_sd * g_spectrum.standard_normal(n), 0.0, None)
    n_comp = len(band.variances)
    sd = np.sqrt(np.clip(band.variances, 0.0, None))
    a_spec = g_spectrum.standard_normal(n_comp) * sd
    if g_ion is None:
        a = a_spec
    else:
        s = 1.0 if np.isnan(band.shared) else float(np.clip(band.shared, 0.0, 1.0))
        a = np.sqrt(s) * g_ion.standard_normal(n_comp) * sd + np.sqrt(1.0 - s) * a_spec
    a = a + np.asarray(band.mean[:n_comp], dtype=np.float64)
    shape = legendre_basis(envelope_positions(curve), n_comp) @ a
    if band.perbin_sd > 0:
        e_spec = g_spectrum.standard_normal(n)
        if g_ion is None:
            e = e_spec
        else:
            sp = 1.0 if np.isnan(band.perbin_shared) else float(np.clip(band.perbin_shared, 0, 1))
            e = np.sqrt(sp) * g_ion.standard_normal(n) + np.sqrt(1.0 - sp) * e_spec
        shape = shape + band.perbin_sd * e
    return np.clip(1.0 + shape, 0.0, None)


# --- the proportional term of pre-summed runs --------------------------------------------------

def presummed_c(observed: Sequence[np.ndarray], predicted: Sequence[np.ndarray],
                variances: Sequence[np.ndarray], *, start: float = C_FROM,
                n_resample: int = 20, seed: int = 0) -> tuple[float, float, int]:
    """The proportional noise term ``c`` (a share: 0.032 for 3.2 %) of a run whose spectra
    have no scans, from its controls' K = 1 residuals beyond the counting curve: ``(c, its
    standard error, the number of groups it rests on)``. Per control the bins at 5 % of the
    fit's top or more (at least :data:`MIN_BINS`), ``e = observed - predicted`` with the
    counting ``variances`` at the fit (no proportional term in them); the bins pooled in
    log-spaced intensity groups (factor :data:`C_GROUP_FACTOR` from 1,000, at least
    :data:`C_GROUP_MIN` bins each); per group the robust variance of ``e`` minus the mean
    counting variance is the excess; ``c^2`` is the bin-weighted mean over the groups whose
    mean fit is ``start`` or more of ``excess / mean(fit^2)`` (each group's own ``c^2`` under
    a proportional term; a group below counting pulls it down, so a run at the counting level
    reads 0). The dimmer groups are left out: their excess is the fit on noise. ``(nan, nan,
    0)`` with no such group: the run cannot measure ``c``. The error comes from
    ``n_resample`` resamplings of the controls."""
    rows = []
    for o, p, v in zip(observed, predicted, variances, strict=True):
        o, p, v = (np.asarray(a, dtype=np.float64) for a in (o, p, v))
        if not len(p) or not np.isfinite(p).all() or p.max() <= 0:
            continue
        use = p >= BIN_SHARE * p.max()
        if int(use.sum()) < MIN_BINS:
            continue
        rows.append((p[use], (o - p)[use], v[use]))
    if not rows:
        return float("nan"), float("nan"), 0
    edges = np.array([0.0, *(1e3 * C_GROUP_FACTOR ** k for k in range(0, 30)), np.inf])

    def estimate(which: Sequence[int]) -> tuple[float, int]:
        P = np.concatenate([rows[i][0] for i in which])
        E = np.concatenate([rows[i][1] for i in which])
        V = np.concatenate([rows[i][2] for i in which])
        group = np.searchsorted(edges, P, side="right") - 1
        ys, ns = [], []
        for g in np.unique(group):
            sel = group == g
            if int(sel.sum()) < C_GROUP_MIN:
                continue
            mp = P[sel].mean()
            if mp < start:
                continue
            sd = 1.4826 * np.median(np.abs(E[sel] - np.median(E[sel])))
            ys.append((sd ** 2 - V[sel].mean()) / np.mean(P[sel] ** 2))
            ns.append(int(sel.sum()))
        if not ys:
            return float("nan"), 0
        n = np.asarray(ns, dtype=np.float64)
        return float(np.sqrt(max(float((n * np.asarray(ys)).sum() / n.sum()), 0.0))), len(ys)

    c, n_groups = estimate(range(len(rows)))
    if not n_groups:
        return float("nan"), float("nan"), 0
    rng = np.random.default_rng(seed)
    draws = [estimate(rng.integers(0, len(rows), len(rows)))[0] for _ in range(n_resample)]
    draws = [d for d in draws if np.isfinite(d)]
    se = float(np.std(draws, ddof=1)) if len(draws) >= 2 else float("nan")
    return c, se, n_groups


# --- the dependability record -----------------------------------------------------------------

@dataclass(frozen=True)
class Check:
    """One check of the per-run dependability record: ``name``, its ``state``, a sentence for
    people (``text``; empty in the plain state, where nothing stood in) and the ``numbers``
    behind it."""

    name: str
    state: str
    text: str = ""
    numbers: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {"name": self.name, "state": self.state, "text": self.text,
                "numbers": dict(self.numbers)}

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> Check:
        return cls(str(d["name"]), str(d["state"]), str(d.get("text", "")),
                   dict(d.get("numbers") or {}))


def _pct(x: float) -> str:
    return f"{100 * x:.1f} %"


def _whole_run(b: ShapeBand) -> bool:
    return b.low <= 0 and np.isinf(b.high)


def _band_text(b: ShapeBand) -> str:
    """The controls of a band in words: every control of the run for a band without limits,
    else those whose tallest bin (in the run's intensity units) is within its edges."""
    if _whole_run(b):
        return "all of the run's controls"
    if np.isinf(b.high):
        return f"controls with a tallest bin of {b.low:,.0f} or more"
    if b.low <= 0:
        return f"controls with a tallest bin below {b.high:,.0f}"
    return f"controls with a tallest bin of {b.low:,.0f} or more and below {b.high:,.0f}"


def band_edges(b: ShapeBand) -> str:
    """A band's edges in short form (``hxex info``): a band holds the controls whose tallest
    bin is at least its lower edge and below its upper one."""
    if _whole_run(b):
        return "all controls"
    if np.isinf(b.high):
        return f">= {b.low:,.0f}"
    if b.low <= 0:
        return f"< {b.high:,.0f}"
    return f"{b.low:,.0f} to < {b.high:,.0f}"


def library_checks(library: ShapeLibrary | None, *, n_bright: int | None = None
                   ) -> list[Check]:
    """The checks of the shape library (the dependability record's first, second and fifth
    entries): the bands behind the null (measured / thin / none / empty), the shared share
    (measured / assumed) and whether the controls' misfit is a shape or bin-to-bin."""
    if library is None or not library.bands or library.n_controls == 0:
        return [Check("shape_bands", EMPTY,
                      "no shape misfit measured (no usable undeuterated or fully deuterated "
                      "control with a K = 1 fit): the population test's null carries the "
                      "counting noise alone, so a spectrum's departure from one population is "
                      "judged against noise only",
                      {"n_controls": 0 if library is None else library.n_controls}),
                Check("shared_share", EMPTY, "", {}), Check("misfit_kind", EMPTY, "", {})]
    bands = library.bands
    measured = [b for b in bands if b.state == MEASURED]
    thin = [b for b in bands if b.state == THIN]
    none = [b for b in bands if b.state == NONE]
    sizes = [np.sqrt(sum(b.variances)) for b in measured]
    main = ""
    if measured:
        parts = []
        for b in measured:
            k = int(np.argmax(b.variances)) if any(v > 0 for v in b.variances) else -1
            parts.append(("tilt", "flattened top", "skew", "shoulders")[k] if k >= 0 else "")
        kinds = {p for p in parts if p}
        main = (f", mostly a {sorted(kinds)[0]}" if len(kinds) == 1
                else f", mostly {' and '.join(sorted(kinds))}" if kinds else "")
    text = (f"shape misfit measured from {library.n_controls} controls in {len(bands)} "
            f"brightness band{'s' if len(bands) > 1 else ''}"
            + (f" (misfit {_pct(min(sizes))} to {_pct(max(sizes))} of the envelope{main})"
               if sizes else ""))
    state = MEASURED
    if thin or none:
        state = THIN if thin else NONE  # thin: some band draws the independent per-bin misfit
        if len(bands) == 1 and thin:  # every control of the run in one band, short of MIN_BAND
            text = (f"shape misfit: {bands[0].n} controls found, {MIN_BAND} needed to measure "
                    "its shape; the population test's simulated spectra carry an independent "
                    "bin-by-bin misfit of the measured size instead")
        else:
            for b in thin:
                text += (f"; {_band_text(b)}: {b.n} found, {MIN_BAND} needed to measure the "
                         "shape; the simulated spectra carry an independent bin-by-bin misfit "
                         "of the measured size instead")
        for b in none:
            text += (f"; {_band_text(b)}: {b.n} found, {MIN_TABLE} needed to measure any "
                     "misfit; spectra take the misfit of the nearest band that has one")
    checks = [Check("shape_bands", state, text if state != MEASURED else "",
                    {"bands": [{"low": b.low, "high": None if np.isinf(b.high) else b.high,
                                "n": b.n, "state": b.state,
                                "misfit_sd": float(np.sqrt(sum(b.variances)))} for b in bands],
                     "n_controls": library.n_controls})]
    with_share = [b for b in measured if np.isfinite(b.shared)]
    if not measured:
        checks.append(Check("shared_share", EMPTY, "", {}))
    elif with_share:
        lo, hi = min(b.shared for b in with_share), max(b.shared for b in with_share)
        assumed = [b for b in measured if not np.isfinite(b.shared)]
        text = (f"replicates share {lo:.2f}" + (f" to {hi:.2f}" if hi > lo + 0.005 else "")
                + f" of the misfit (from {min(b.n_replicated for b in with_share)} to "
                f"{max(b.n_replicated for b in with_share)} control ions with replicates per "
                "band)")
        for b in assumed:
            text += (f"; {_band_text(b)}: {b.n_replicated} ions with replicates found, "
                     f"{MIN_REPLICATED} needed to measure how much of the misfit replicates "
                     "share; every draw is taken as shared (the cautious side for sets)")
        checks.append(Check("shared_share", MEASURED if not assumed else THIN,
                            text if assumed else "",
                            {"shared": [_num(b.shared) for b in measured],
                             "n_replicated": [b.n_replicated for b in measured]}))
    else:
        checks.append(Check("shared_share", NONE,
                            f"the share of the misfit replicates have in common is not measured "
                            f"(fewer than {MIN_REPLICATED} control ions with replicates in any "
                            "band): the population test (set) draws every spectrum's misfit "
                            "shared, the cautious side",
                            {"n_replicated": [b.n_replicated for b in measured]}))
    per_bin = [b for b in measured if b.per_bin]
    if not measured:
        checks.append(Check("misfit_kind", EMPTY, "", {}))
    elif per_bin:
        lag = float(np.nanmedian([b.lag1_real for b in per_bin]))
        checks.append(Check("misfit_kind", "per_bin",
                            f"the controls' misfit is bin-to-bin, not a shape (lag-1 "
                            f"correlation {lag:+.2f} in "
                            + (f"{len(per_bin)} of {len(measured)} bands"
                               if len(per_bin) < len(measured) else "every band")
                            + "): the null's per-bin term carries it",
                            {"lag1_real": [_num(b.lag1_real) for b in measured],
                             "lag1_draw": [_num(b.lag1_draw) for b in measured]}))
    else:
        checks.append(Check("misfit_kind", "smooth", "",
                            {"lag1_real": [_num(b.lag1_real) for b in measured],
                             "lag1_draw": [_num(b.lag1_draw) for b in measured]}))
    return checks


def noise_checks(curve) -> list[Check]:
    """The checks of the noise curve itself (:class:`hxex.noise.ControlsNoise`): the
    proportional term (measured per file from the scan halves / from the controls' leftover /
    the ``c = 0`` fallback) and the files without a curve of their own."""
    checks = []
    files, unmeasured = curve.by_file, curve.unmeasured
    presummed = bool(curve.n_controls) or not files
    if files and not presummed:
        checks.append(Check("proportional_noise", "files", "",
                            {"c_median": float(np.median([np.sqrt(max(f.c2, 0.0))
                                                          for f in files]))}))
    elif np.isfinite(curve.c2):
        checks.append(Check("proportional_noise", "controls",
                            f"proportional noise {_pct(np.sqrt(curve.c2))} from "
                            f"{curve.c2_groups} group{'s' if curve.c2_groups != 1 else ''} of "
                            "bright control bins (this format has no scans to measure it "
                            "from)" + (" for the spectra not from a scan file" if files else ""),
                            {"c": float(np.sqrt(curve.c2)),
                             "c_se": _num(curve.c2_se / (2.0 * np.sqrt(curve.c2))
                                          if np.isfinite(curve.c2_se) and curve.c2 > 0
                                          else float("nan")),
                             "n_groups": curve.c2_groups}))
    else:
        checks.append(Check("proportional_noise", "fallback",
                            "proportional noise not measurable in this run (no scans, and no "
                            "group of control bins bright enough): the fit's errors carry the "
                            "floor and counting terms only (c = 0)"
                            + (" for the spectra not from a scan file" if files else ""),
                            {"c": 0.0, "n_groups": 0}))
    if unmeasured:
        checks.append(Check("file_curves", THIN,
                            f"{len(unmeasured)} scan file{'s' if len(unmeasured) > 1 else ''} "
                            "without a curve of their own (too few spectra or bins): their "
                            "spectra take the run's median curve",
                            {"unmeasured": [name for name, _ in unmeasured]}))
    else:
        checks.append(Check("file_curves", MEASURED, "", {"n_files": len(files)}))
    return checks


def controls_two_check(two: Mapping[str, int], total: Mapping[str, int]) -> Check:
    """The sixth check: the share of control sets (by role) the population test (set) reads at
    two populations or more after the 0.5 D rule; ``raised`` above :data:`TWO_RAISED` in
    either role (the measured misfit may then carry real populations or another species);
    ``not_assessed`` when no control set was tested."""
    words = {"undeut": "undeuterated", "fulldeut": "fully deuterated"}
    rates = {r: two.get(r, 0) / total[r] for r in total if total.get(r)}
    if not rates:
        return Check("control_sets", "not_assessed", "",
                     {"two": dict(two), "total": dict(total)})
    raised = {r: v for r, v in rates.items() if v > TWO_RAISED}
    numbers = {"two": dict(two), "total": dict(total),
               "rate": {r: float(v) for r, v in rates.items()}}
    if not raised:
        return Check("control_sets", "ok", "", numbers)
    text = ("; ".join(f"{_pct(v)} of {words.get(r, r)} control sets read two populations "
                      f"({two[r]} of {total[r]})" for r, v in raised.items())
            + " (expected 1 to 2 %): the measured misfit may include real populations or "
            "another species, so the population test is less strict than it should be")
    return Check("control_sets", "raised", text, numbers)


def dependability(curve, library: ShapeLibrary | None) -> tuple[Check, ...]:
    """The dependability record of a run's noise and misfit from the measurements alone (the
    sixth check, the control sets, is added once the population test exists:
    :func:`controls_two_check`)."""
    checks = library_checks(library)
    checks[1:1] = noise_checks(curve)
    return tuple(checks)


def dependability_lines(checks: Sequence[Check]) -> list[str]:
    """The sentences of a record that name something that stood in or looks off (the plain
    states say nothing), for ``hxex info`` and the window."""
    return [c.text for c in checks if c.text]


def flagged_states(checks: Sequence[Check]) -> list[str]:
    """The states of ``checks`` the flags dictionary explains (:data:`FLAG_STATES`)."""
    out = []
    for c in checks:
        if c.name == "proportional_noise" and c.state == "fallback":
            out.append("proportional_noise_fallback")
        if c.name == "control_sets" and c.state == "raised":
            out.append("controls_two_raised")
    return out
