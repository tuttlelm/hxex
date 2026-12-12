# SPDX-License-Identifier: GPL-3.0-or-later
"""How the shape misfit the population test's null draws is measured from a run's controls
(:class:`hxex.misfit.ShapeLibrary`; docs/HISTORY.md items 461 and 475).

What the library holds and how the null draws it is in :mod:`hxex.misfit`, which is part of
the engine (:mod:`hxex._engine`: a change to it fits every spectrum again). How the library is
*measured* is here, outside the engine, with its own code fingerprint
(:func:`hxex._engine.shape_fingerprint`): the library changes only the population test's
null, so a change to this module makes an update measure the library again and redraw the
nulls, keeping the fits (:mod:`hxex.stages`, :func:`hxex.reuse.kept_curve`).

**Each control's residual has been through two fits.** The control's K = 1 fit (made on every
bin, with the weights of the run's noise) and the library's own three-term Legendre fit (the
smooth part) each take part of the counting noise *and* part of any per-bin misfit. With ``J``
the K = 1 prediction's derivative in its three parameters (:func:`k1_jacobian`), ``V`` the
fit's variances, ``Ha = J (J' V^-1 J)^+ J' V^-1`` its hat matrix, ``Hs`` the smooth fit's and
``D = diag(p)``, a bin's relative residual after both, ``res = M (e + D g)`` with ``M = (I -
Hs) S D^-1 (I - Ha)`` (``S`` the bins used), has

    E[res^2] = d + s^2 m,   d = diag(M V_c M'),   m = diag(M D^2 M')

for counting noise ``e`` of variance ``V_c`` (the counting at the fitted value) and a per-bin
misfit ``g`` of sd ``s`` before the fits. On real controls ``d`` is 0.54 to 0.84 of the full
counting variance and ``m`` 0.47 to 0.68: subtracting the full counting variance and taking
the rest as the misfit read 0 on one dataset with a known 4 % per-bin misfit. The null draws
its misfit onto the fitted curve *before* refitting it, so its refits take the same share;
the library must hold the misfit's size before any fit:

- the per-bin leftover's sd ``s`` of a band: the ``s >= 0`` with which the standardised
  residuals ``res / sqrt(d + s^2 m)`` have a robust sd of 1 (0 when they have 1 or less
  already); robust, as before, so that a few controls on another species do not size it;
- its shared share: the replicates' own part ``s_own``, from each replicated ion's sample
  variance ``W`` (``k`` replicates) on their common bins, with ``median(W / (d + s_own^2 m) /
  q_k) = 1`` (``q_k`` the median of ``chi^2_{k-1} / (k-1)``: the median of a variance on one
  to three degrees of freedom sits far below its mean); the shared share is ``1 - s_own^2 /
  s^2``;
- a thin band's excess: the same on the residuals before the smooth fit (``T = S D^-1 (I -
  Ha)`` in place of ``M``).

On simulated controls (the stored fits of five study datasets redrawn with a known misfit and
refitted) these read 0.4 to 1.1 % with no misfit and 3.9 to 4.3 % with 4 %, the shared share
0 to 0.2, 0.3 to 0.5 and 0.9 to 1 with a true 0, 0.5 and 1 (the private study of 2026-12-10).
The smooth components' variances and mean are measured as before.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence

import numpy as np

from .misfit import (
    BAND_ANCHOR,
    BAND_FACTOR,
    BIN_SHARE,
    MIN_BAND,
    MIN_BINS,
    MIN_REPLICATED,
    MIN_TABLE,
    N_COMPONENTS,
    ShapeBand,
    ShapeLibrary,
    envelope_positions,
    legendre_basis,
)

_JACOBIAN_STEP = 1e-5  # central differences in the fit's parameters (float64)
_JACOBIAN_CHUNK = 2000


def k1_jacobian(data, fit, rows: Sequence[int]) -> list[np.ndarray]:
    """Per measurement at ``rows``, the derivative ``(n_bins, 3)`` of its K = 1 fit's
    prediction (in observed units, through the per-scan cut where it has one, as
    :func:`hxex.population_test.scaled_prediction` gives the prediction) in the fit's three
    parameters ``log_A``, ``n_raw`` and ``logit_p``: central differences in float64 on the
    fit's device."""
    from .model import MixtureBatch, PaddedBatch, shape_weights
    from .model.backend import Backend
    from .population_test import _scaled_cuts

    backend = dataclasses.replace(fit.config.backend or Backend(), dtype="float64")
    kf = fit.fits[1]
    rows = np.asarray(rows, dtype=int)
    out: list[np.ndarray] = []
    for start in range(0, len(rows), _JACOBIAN_CHUNK):
        part = rows[start:start + _JACOBIAN_CHUNK]
        bins = [data.bins[i] for i in part]
        cuts = _scaled_cuts(data, fit, part)
        batch = PaddedBatch.from_arrays(bins, [np.zeros(len(b)) for b in bins],
                                        data.n_max[part], backend,
                                        cut=None if cuts is None
                                        else [None if c is None else c.scaled(1.0) for c in cuts])
        shape_w = shape_weights([data.shapes[i] for i in part], 1, backend)
        base = {name: np.asarray(getattr(kf, name)[part], dtype=np.float64)
                for name in ("log_A", "n_raw", "logit_p")}
        kinds = [str(fit.noise_kind[i]) for i in part]

        def predict(params, batch=batch, shape_w=shape_w, kinds=kinds):
            model = MixtureBatch(batch, shape_w, backend.tensor(params["log_A"]),
                                 backend.tensor(params["n_raw"]),
                                 backend.tensor(params["logit_p"]), kinds)
            return model.predict().detach().cpu().numpy().astype(np.float64)

        cols = []
        for name in ("log_A", "n_raw", "logit_p"):
            up, down = dict(base), dict(base)
            up[name] = base[name] + _JACOBIAN_STEP
            down[name] = base[name] - _JACOBIAN_STEP
            cols.append((predict(up) - predict(down)) / (2 * _JACOBIAN_STEP))
        scale = np.asarray(fit.obs_scale[part], dtype=np.float64)
        for j, b in enumerate(bins):
            out.append(np.stack([c[:len(b), j] for c in cols], axis=1) * scale[j])
    return out


def _band_edges(tops: np.ndarray) -> list[float]:
    """Bands of the tallest observed bin a factor :data:`hxex.misfit.BAND_FACTOR` wide (edges
    at 1,000 times powers of the factor, whatever the instrument's units), from the dimmest
    control to the brightest; a band with fewer than :data:`hxex.misfit.MIN_BAND` controls is
    widened to take in the next brighter one (a short brightest band is taken in by the one
    below it), so that the bright end, where the misfit grows, keeps its own bands as long as
    it has the controls for them (bands of equal counts put every control above 134,000 of a
    dataset into one band and averaged the brightest controls' flattened top away; built
    check, 2026-12-07)."""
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


def _solve_up(f, hi: float = 0.25) -> float:
    """The root ``s2 >= 0`` of a function ``f`` that falls with ``s2`` (0 when ``f(0) <= 0``),
    by bisection; the bracket grows to at most ``s2 = 4`` (a misfit of 200 %)."""
    if not f(0.0) > 0:
        return 0.0
    low, high = 0.0, hi
    while f(high) > 0 and high < 4.0:
        high *= 4.0
    for _ in range(60):
        mid = 0.5 * (low + high)
        low, high = (mid, high) if f(mid) > 0 else (low, mid)
    return 0.5 * (low + high)


def _standardised(res: np.ndarray, d: np.ndarray, m: np.ndarray) -> float:
    """The variance ``s^2 >= 0`` of a per-bin misfit with which the residuals ``res``,
    expected to have variance ``d + s^2 m``, have a robust standardised sd of 1."""
    return _solve_up(lambda s2: _robust_sd(res / np.sqrt(np.maximum(d + s2 * m, 1e-300))) - 1.0)


def _own_standardised(groups: list[tuple[np.ndarray, np.ndarray, np.ndarray]]) -> float:
    """The replicates' own per-bin misfit variance (the part they do not share) from ``groups``
    ``(values (k, n), d (n,), m (n,))`` of each replicated ion on its replicates' common bins:
    the ``s^2 >= 0`` with which the median of ``W / (d + s^2 m) / q_k`` over every bin is 1, ``W``
    the replicates' sample variance and ``q_k`` the median of ``chi^2_{k-1} / (k-1)``."""
    from scipy.stats import chi2

    W = np.concatenate([v.var(axis=0, ddof=1) for v, _, _ in groups])
    d = np.concatenate([dd for _, dd, _ in groups])
    m = np.concatenate([mm for _, _, mm in groups])
    q = np.concatenate([np.full(v.shape[1], chi2.median(len(v) - 1) / (len(v) - 1))
                        for v, _, _ in groups])
    return _solve_up(lambda s2: float(np.median(W / np.maximum(d + s2 * m, 1e-300) / q)) - 1.0)


@dataclasses.dataclass
class _Control:
    top: float
    ion: str
    used: np.ndarray  # the bins used (indices)
    x: np.ndarray
    r: np.ndarray  # relative residual on the used bins
    res: np.ndarray  # after the smooth fit
    cv: np.ndarray  # the relative variance of the fit's noise (the smooth components' counting)
    coef: np.ndarray
    coef_var: np.ndarray
    d: np.ndarray  # counting left after both fits
    m: np.ndarray  # a unit per-bin misfit left after both fits
    d_t: np.ndarray  # after the K = 1 fit alone (a thin band's excess)
    m_t: np.ndarray


def _control(o, p, v, vc, J, name: str, n_comp: int) -> _Control | None:
    o, p, v, vc = (np.asarray(a, dtype=np.float64) for a in (o, p, v, vc))
    if not len(p) or not np.isfinite(p).all() or p.max() <= 0:
        return None
    use = p >= BIN_SHARE * p.max()
    if int(use.sum()) < MIN_BINS:
        return None
    ui = np.flatnonzero(use)
    x = envelope_positions(p)[use]
    r = ((o - p) / p)[use]
    cv = (v / p ** 2)[use]
    X = legendre_basis(x, n_comp)
    H = np.linalg.pinv(X.T @ X) @ X.T
    coef = H @ r
    Is = np.eye(len(ui)) - X @ H
    if J is None:  # no K = 1 fit to allow for: the smooth fit's leverage alone
        T = np.zeros((len(ui), len(p)))
        T[np.arange(len(ui)), ui] = 1.0 / p[ui]
    else:
        J = np.asarray(J, dtype=np.float64)
        Jw = J / np.maximum(v, 1e-300)[:, None]
        Ha = J @ np.linalg.pinv(J.T @ Jw) @ Jw.T
        T = (np.eye(len(p)) - Ha)[ui] / p[ui][:, None]
    M = Is @ T
    p2 = p ** 2
    return _Control(
        top=float(np.max(o)), ion=str(name), used=ui, x=x, r=r, res=r - X @ coef, cv=cv,
        coef=coef, coef_var=np.einsum("kj,j,kj->k", H, cv, H),
        d=np.einsum("ij,j,ij->i", M, vc, M), m=np.einsum("ij,j,ij->i", M, p2, M),
        d_t=np.einsum("ij,j,ij->i", T, vc, T), m_t=np.einsum("ij,j,ij->i", T, p2, T))


def shape_library(
    observed: Sequence[np.ndarray], predicted: Sequence[np.ndarray],
    variances: Sequence[np.ndarray], ion: Sequence[str], *,
    jacobians: Sequence[np.ndarray] | None = None, counting: Sequence[np.ndarray] | None = None,
    edges: Sequence[float] | None = None, n_comp: int = N_COMPONENTS, seed: int = 0,
) -> ShapeLibrary:
    """The shape library of a run from its usable controls: per control its ``observed`` bins,
    its K = 1 fit's ``predicted`` curve (same units), the ``variances`` the fit weighed its
    bins with (the file's full curve, or the pre-summed route's with its ``c``: the library
    holds only what is beyond them), the ``ion`` the control measures
    (:func:`hxex.fit.measurements.ion_identity`: its replicates share it), the fit's
    ``jacobians`` (:func:`k1_jacobian`; None: only the smooth fit's share is allowed for) and
    the ``counting`` variance at the fitted value (default ``variances``). ``edges``: the band
    edges (default the controls' own, :func:`_band_edges`). See the module."""
    controls: list[_Control] = []
    jacobians = [None] * len(predicted) if jacobians is None else jacobians
    counting = variances if counting is None else counting
    for o, p, v, vc, J, name in zip(observed, predicted, variances, counting, jacobians, ion,
                                    strict=True):
        c = _control(o, p, v, vc, J, name, n_comp)
        if c is not None:
            controls.append(c)
    if not controls:
        return ShapeLibrary((), 0)
    tops = np.array([c.top for c in controls])
    edges = list(edges) if edges is not None else _band_edges(tops)
    which = np.searchsorted(edges, tops, side="right") - 1
    rng = np.random.default_rng(seed)
    bands = []
    for bi in range(len(edges) - 1):
        items = [controls[i] for i in np.flatnonzero(which == bi)]
        low, high = float(edges[bi]), float(edges[bi + 1])
        if len(items) < MIN_TABLE:
            bands.append(ShapeBand(low, high, len(items), 0, (0.0,) * n_comp, (0.0,) * n_comp,
                                   float("nan"), 0.0, float("nan"), 0.0))
            continue
        A = np.array([c.coef for c in items])
        C = np.array([c.coef_var for c in items])
        mean = np.median(A, axis=0)  # robust: a few controls on another species must not size it
        spread = (1.4826 * np.median(np.abs(A - mean), axis=0)) ** 2
        v = np.clip(spread - np.median(C, axis=0), 0.0, None)
        by_ion: dict[str, list[_Control]] = {}
        for c in items:
            by_ion.setdefault(c.ion, []).append(c)
        own, groups = [], []
        for members in by_ion.values():
            if len(members) < 2:
                continue
            own.append(np.array([c.coef for c in members]).var(axis=0, ddof=1)
                       - np.array([c.coef_var for c in members]).mean(axis=0))
            common = set(members[0].used.tolist())
            for c in members[1:]:
                common &= set(c.used.tolist())
            if len(common) >= 4:
                keep = sorted(common)
                at = [np.searchsorted(c.used, keep) for c in members]
                groups.append((np.array([c.res[i] for c, i in zip(members, at, strict=True)]),
                               np.mean([c.d[i] for c, i in zip(members, at, strict=True)],
                                       axis=0),
                               np.mean([c.m[i] for c, i in zip(members, at, strict=True)],
                                       axis=0)))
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
        # the per-bin leftover after the smooth part, its size before both fits (see the module)
        pb_var = _standardised(np.concatenate([c.res for c in items]),
                               np.concatenate([c.d for c in items]),
                               np.concatenate([c.m for c in items]))
        pb_shared = float("nan")
        if len(groups) >= MIN_REPLICATED and pb_var > 0:
            pb_shared = float(np.clip(1.0 - _own_standardised(groups) / pb_var, 0.0, 1.0))
        # the whole misfit beyond counting before the smooth fit (the thin band's independent
        # draw), and the lag-1 diagnostics: the controls' residuals against the smooth draw
        # with counting noise
        excess = float(np.sqrt(_standardised(np.concatenate([c.r for c in items]),
                                             np.concatenate([c.d_t for c in items]),
                                             np.concatenate([c.m_t for c in items]))))
        lag_draw = []
        for c in items:
            X = legendre_basis(c.x, n_comp)
            draw = X @ (mean + rng.standard_normal(n_comp) * np.sqrt(v)) \
                + rng.standard_normal(len(c.r)) * np.sqrt(c.cv)
            lag_draw.append(_lag1(draw))
        bands.append(ShapeBand(
            low, high, len(items), n_rep, tuple(float(m) for m in mean),
            tuple(float(x) for x in v), shared, float(np.sqrt(pb_var)), pb_shared, excess,
            float(np.nanmedian([_lag1(c.r) for c in items])),
            float(np.nanmedian(lag_draw)) if lag_draw else float("nan")))
    return ShapeLibrary(tuple(bands), len(controls))
