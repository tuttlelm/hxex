# SPDX-License-Identifier: GPL-3.0-or-later
"""The binomial mixture: real-valued binomial components convolved with a known shape.

For one measurement, with bins ``b`` and a normalised shape ``D`` (the natural-abundance
envelope), the predicted intensity is ``I(b) = sum_k A_k * (B_k * D)[b]`` where ``B_k`` is a
binomial with real-valued ``n_k`` and ``p_k`` (defined through the gamma function).

Parameterisation (always inside their bounds): ``A_k = exp(log_A_k)``,
``n_k = n_max * sigmoid(n_raw_k)`` and ``p_k = sigmoid(logit_p_k) * min(1, d_cap / n_k)``, which
keeps every population's position ``n_k p_k`` at or below the measurement's highest bin
``d_cap`` (:func:`capped_p`). ``n`` has no lower bound other than 0, so small ``n`` with large
``p`` and large ``n`` with small ``p`` are both reachable.

Many measurements are fitted together: ragged bins are padded to ``(B_max, M)`` with a mask, and
padded positions are excluded from the loss. Losses (per measurement, on spectra already divided
by the noise scale, see :mod:`hxex.noise`): ``gaussian`` is ``0.5 * (pred - obs)^2`` (unit-sd
noise, i.e. least squares) and ``poisson`` is ``pred - obs * log(pred)`` (log-factorial dropped).
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

from ..spectra import CUT_HALF, CUT_STEEPNESS
from .backend import Backend

NOISE_KINDS = ("gaussian", "poisson")


def _log_binom(b, n, p, log_p=None, log_q=None):
    """Log of the generalised binomial, before normalisation, and the mask of the bins that
    have probability.

    ``b``, ``n`` and ``p`` broadcast together. A bin has probability for ``0 <= b < n + 1``. For
    ``b <= n`` this is the ordinary binomial written with gamma functions. For ``n < b < n + 1``
    the gamma function in ``Gamma(n - b + 1)`` is finite and positive, and ``1 / Gamma`` falls to
    0 as ``n`` decreases to ``b - 1``, so the pmf is continuous in ``n`` (a mask at ``b <= n``,
    used instead, makes the loss jump each time ``n`` crosses an integer,
    loses up to 15 % of the probability between integers at high ``p`` and biases the centre of
    the component low). For integer ``n`` the result is the ordinary binomial. For ``b >= n + 1``
    the gamma function of a negative argument would give negative values, so the bin is masked.

    At non-integer ``n`` the bins do not sum to 1 (the bin above ``n`` carries
    ``(1 - p)^(n - b)`` with a negative exponent, which grows without bound as ``p`` nears 1:
    the mass is 1.02 at ``n = 13.5, p = 0.9`` but 1.7 at ``p = 0.99`` and 5 at ``n = 0.5,
    p = 0.99``), so every user divides by :func:`log_binom_norm`. ``log_p`` and ``log_q`` are
    ``log p`` and ``log (1 - p)``; given (from the logit, see :func:`log_terms`) they keep
    ``log (1 - p)`` exact where ``sigmoid`` saturates in float32.
    """
    b_safe = b.clamp(min=0.0)
    rest = (n - b + 1.0).clamp(min=1e-12)  # argument of the third gamma, kept positive
    valid = (b >= 0) & (n - b + 1.0 > 0)
    if log_p is None:
        log_p = torch.log(p.clamp(min=1e-10))
    if log_q is None:
        log_q = torch.log((1.0 - p).clamp(min=1e-10))
    log_pmf = (
        torch.lgamma(n + 1)
        - torch.lgamma(b_safe + 1)
        - torch.lgamma(rest)
        + b_safe * log_p
        + (n - b_safe) * log_q
    )
    return log_pmf, valid


def log_terms(p: torch.Tensor, logit_p: torch.Tensor | None):
    """``(log p, log (1 - p))`` from the logit when it is given (``logsigmoid``, exact in
    float32 where ``sigmoid(logit_p)`` rounds to 1), else from ``p`` (clamped at 1e-10)."""
    if logit_p is None:
        return None, None
    return F.logsigmoid(logit_p), F.logsigmoid(-logit_p)


def _log_terms_of(p: torch.Tensor, log_p, log_q):
    """``(log p, log (1 - p))``: the given ones, or from ``p`` clamped at 1e-10."""
    if log_p is None:
        return torch.log(p.clamp(min=1e-10)), torch.log((1.0 - p).clamp(min=1e-10))
    return log_p, log_q


def _log_binom_integers(rows: int, n: torch.Tensor, log_p, log_q) -> torch.Tensor:
    """Unnormalised log pmf of :func:`_log_binom` at the integers ``0 .. rows-1``, ``(rows,) +
    n.shape``, and ``-inf`` at the integers without probability (``u >= n + 1``).

    Uses the ratio of successive terms, ``lgamma(n + 1) - lgamma(u + 1) - lgamma(n - u + 1) =
    sum_{i < u} log((n - i) / (i + 1))``: one ``log`` and a cumulative sum per point instead of an
    ``lgamma``. Masking before any ``exp`` keeps gradients finite where ``p`` is near 1 (the
    terms above the support are large there and overflowed, giving NaN gradients)."""
    shape = (1,) + tuple(n.shape)
    i = torch.arange(max(rows - 1, 0), dtype=n.dtype, device=n.device).view(-1, *([1] * n.dim()))
    diff = n.unsqueeze(0) - i  # n - i for i = 0 .. rows-2
    step = torch.log(diff.clamp(min=torch.finfo(n.dtype).tiny)) - torch.log1p(i)
    step = step.masked_fill(diff <= 0, float("-inf"))  # every u above it is outside the support
    comb = torch.cat([n.new_zeros(shape), torch.cumsum(step, dim=0)], dim=0)  # (rows, ...)
    u = torch.arange(rows, dtype=n.dtype, device=n.device).view(-1, *([1] * n.dim()))
    return comb + u * log_p.unsqueeze(0) + (n.unsqueeze(0) - u) * log_q.unsqueeze(0)


def _support_rows(n: torch.Tensor) -> int:
    """Number of integers ``0 .. ceil(n)`` that can carry probability, for the largest ``n``."""
    if n.numel() == 0:
        return 1
    return int(torch.nan_to_num(n.detach(), nan=0.0, posinf=0.0).max().ceil().item()) + 2


def _integer_log_pmf(rows: int, n: torch.Tensor, p: torch.Tensor, log_p=None, log_q=None):
    """Normalised log pmf at the integers ``0 .. rows-1`` (``(rows,) + n.shape``, ``-inf`` where
    there is no probability), the normaliser computed from the same evaluation."""
    log_p, log_q = _log_terms_of(p, log_p, log_q)
    log_pmf = _log_binom_integers(max(rows, _support_rows(n)), n, log_p, log_q)
    return (log_pmf - torch.logsumexp(log_pmf, dim=0, keepdim=True))[:rows]


def log_binom_norm(n: torch.Tensor, p: torch.Tensor, log_p=None, log_q=None) -> torch.Tensor:
    """``log`` of the total mass of the unnormalised pmf of :func:`_log_binom` over its valid
    bins ``0 .. ceil(n)``, with the shape of ``n`` (``n`` and ``p`` broadcast). Subtracting it
    makes every component sum to exactly 1 for any real ``n``, so the amplitudes are areas and
    the populations ``A_k / sum A`` are shares of the molecules. Differentiable in ``n`` and
    ``p``."""
    n_b, p_b = torch.broadcast_tensors(n, p)
    if n_b.numel() == 0:
        return torch.zeros_like(n_b)
    if log_p is not None:
        log_p, log_q = (t.expand(n_b.shape) for t in torch.broadcast_tensors(log_p, log_q))
    log_p, log_q = _log_terms_of(p_b, log_p, log_q)
    return torch.logsumexp(_log_binom_integers(_support_rows(n_b), n_b, log_p, log_q), dim=0)


def log_binom_pmf(
    b: torch.Tensor, n: torch.Tensor, p: torch.Tensor, logit_p: torch.Tensor | None = None
) -> torch.Tensor:
    """Log pmf of the real-valued binomial, normalised to sum to 1 over its bins. ``b`` is
    ``(B, M)``; ``n``, ``p`` and ``logit_p`` (optional, see :func:`log_terms`) are ``(M, K)``.
    Returns ``(B, M, K)``; bins without probability are set to -1e10 (see
    :func:`_log_binom`)."""
    log_p, log_q = log_terms(p, logit_p)
    lp = None if log_p is None else log_p.unsqueeze(0)
    lq = None if log_q is None else log_q.unsqueeze(0)
    log_pmf, valid = _log_binom(b.unsqueeze(2), n.unsqueeze(0), p.unsqueeze(0), lp, lq)
    log_pmf = log_pmf - log_binom_norm(n, p, log_p, log_q).unsqueeze(0)
    return torch.where(valid, log_pmf, torch.full_like(log_pmf, -1e10))


@dataclass(frozen=True)
class IntegerGrid:
    """Bins that are whole numbers (0 or more), prepared for :func:`convolve`: the integers
    ``0 .. U-1`` the pmf is needed at (``u``, ``(U, 1, 1)``), and for each shape point ``j`` and
    bin ``b`` the integer ``b - j`` (``index``, ``(L*B, M, 1)``, clamped at 0) and whether it
    is at least 0 (``inside``, ``(L, B, M, 1)``). ``consecutive`` is True when every
    measurement's bins are ``0, 1, 2, ...`` (then the shifts are slices, see :func:`convolve`),
    and ``real`` (``(B, M, 1)``) marks the bins that are not padding."""

    u: torch.Tensor
    index: torch.Tensor
    inside: torch.Tensor
    consecutive: bool = False
    real: torch.Tensor | None = None


def integer_grid(b: torch.Tensor, length: int) -> IntegerGrid:
    """The :class:`IntegerGrid` of the bins ``b`` (``(B, M)``) for shapes of ``length`` points.
    Bins are whole numbers of 0 or more (deuterons beyond natural abundance;
    :class:`hxex.fit.Measurements` checks them): any other bin is an error."""
    if b.numel() == 0 or not bool(torch.equal(b, b.round())) or bool((b < 0).any()):
        raise ValueError("bins must be whole numbers of 0 or more")
    n_bins, m = b.shape
    j = torch.arange(length, device=b.device).view(length, 1, 1)
    shifted = b.long().unsqueeze(0) - j  # (L, B, M)
    rows = torch.arange(n_bins, dtype=b.dtype, device=b.device).unsqueeze(1)
    # consecutive: each column is 0, 1, ..., n-1 and then zeros (the padding)
    real = (b == rows).long().cumprod(dim=0).bool()
    consecutive = bool(((b == rows) | (~real & (b == 0))).all())
    if consecutive:
        u = rows.view(-1, 1, 1)
    else:
        u = torch.arange(int(b.max()) + 1, dtype=b.dtype, device=b.device).view(-1, 1, 1)
    return IntegerGrid(u=u, index=shifted.clamp(min=0).reshape(length * n_bins, m, 1),
                       inside=(shifted >= 0).unsqueeze(3), consecutive=consecutive,
                       real=real.unsqueeze(2))


def convolve(
    b: torch.Tensor,
    n: torch.Tensor,
    p: torch.Tensor,
    shape_w: torch.Tensor,
    grid: IntegerGrid | None = None,
    logit_p: torch.Tensor | None = None,
) -> torch.Tensor:
    """Each binomial component convolved with its shape: ``sum_j D[j] * B(b - j; n, p)``.

    ``b`` is ``(B, M)``, ``n`` and ``p`` are ``(M, K)``, ``shape_w`` is ``(L, M, K)`` (see
    :func:`shape_weights`). Returns ``(B, M, K)``. The shape index is vectorised. Each
    component's pmf is normalised to sum to 1 (:func:`log_binom_norm`); ``logit_p`` (optional)
    gives exact log terms in float32 (:func:`log_terms`).

    The bins are whole numbers (``grid``, :func:`integer_grid` of ``b``, computed if not
    given): the pmf is evaluated once at each integer (:func:`_integer_log_pmf`) and gathered
    for every shifted bin, instead of once per shift and bin. When every measurement's bins
    are ``0, 1, 2, ...`` the shifted pmfs are windows of one padded array (no gather); padded
    positions (bin 0, masked out of every loss) get the value of bin 0. For the sum of the
    components use :func:`predict_mixture`, which convolves once instead of once per component.
    """
    if grid is None:
        grid = integer_grid(b, shape_w.shape[0])
    log_p, log_q = log_terms(p, logit_p)
    pmf = _integer_log_pmf(grid.u.shape[0], n, p, log_p, log_q).exp()  # (U, M, K)
    return _shift_sum(pmf, shape_w, grid, b.shape[0])


def _convolve_direct(b, n, p, shape_w, logit_p=None):
    """:func:`convolve` evaluated at every shifted bin (once per shift and bin, any real
    bins): the reference the fast path is tested against, not used by the fit."""
    length, m, k = shape_w.shape
    log_p, log_q = log_terms(p, logit_p)
    norm = log_binom_norm(n, p, log_p, log_q)  # (M, K)
    j = torch.arange(length, dtype=b.dtype, device=b.device).view(length, 1, 1, 1)
    bj = b.unsqueeze(0).unsqueeze(3) - j  # (L, B, M, 1)
    if log_p is not None:
        log_p, log_q = log_p.view(1, 1, m, k), log_q.view(1, 1, m, k)
    log_pmf, valid = _log_binom(bj, n.view(1, 1, m, k), p.view(1, 1, m, k), log_p, log_q)
    pmf = (log_pmf - norm).masked_fill(~valid, float("-inf")).exp()
    return (shape_w.unsqueeze(1) * pmf).sum(dim=0)


def _shift_sum(pmf: torch.Tensor, shape_w: torch.Tensor, grid: IntegerGrid, n_bins: int):
    """``sum_j D[j] * pmf[b - j]`` for values ``pmf`` at the grid's integers, ``(U, M, ...)``,
    with ``shape_w`` ``(L, M, ...)`` of the same trailing shape; returns ``(B, M, ...)``."""
    length, m = shape_w.shape[:2]
    rest = tuple(pmf.shape[2:])
    if grid.consecutive:
        padded = torch.cat([pmf.new_zeros((length - 1, m) + rest), pmf], dim=0)
        windows = padded.unfold(0, length, 1)  # (B, M, ..., L): pmf at b - (L-1) + i
        out = (windows * shape_w.flip(0).movedim(0, -1)).sum(dim=-1)
        real = grid.real.view((n_bins, m) + (1,) * len(rest))
        return torch.where(real, out, out[:1])  # padding is bin 0, as row 0
    index = grid.index.view((length * n_bins, m) + (1,) * len(rest)).expand((-1, m) + rest)
    shifted = pmf.gather(0, index).view((length, n_bins, m) + rest)
    inside = grid.inside.view((length, n_bins, m) + (1,) * len(rest))
    shifted = torch.where(inside, shifted, torch.zeros_like(shifted))
    return (shape_w.unsqueeze(1) * shifted).sum(dim=0)


def predict_mixture(
    b: torch.Tensor,
    log_A: torch.Tensor,
    n: torch.Tensor,
    p: torch.Tensor,
    shape: torch.Tensor,
    grid: IntegerGrid | None = None,
    logit_p: torch.Tensor | None = None,
) -> torch.Tensor:
    """The predicted spectrum ``sum_k A_k (B_k * D)[b]``, ``(B, M)``, for components that share
    their measurement's shape ``shape`` (``(L, M)``, normalised; :func:`shape_weights` gives every
    component the same one). The convolution is linear, so the amplitude-weighted mixture of
    the pmfs is convolved once (``sum_k A_k (B_k * D) = (sum_k A_k B_k) * D``). Equal to summing
    :func:`convolve` over the components, up to rounding."""
    if grid is None:
        grid = integer_grid(b, shape.shape[0])
    log_p, log_q = log_terms(p, logit_p)
    log_pmf = _integer_log_pmf(grid.u.shape[0], n, p, log_p, log_q)  # (U, M, K)
    mix = (log_pmf + log_A.unsqueeze(0)).exp().sum(dim=2)  # (U, M)
    return _shift_sum(mix, shape, grid, b.shape[0])


# The instrument's per-scan cut (reduced profile; PLAN Next steps 24): the mean reading of a peak
# whose expected height in one scan is mu times the noise the scan records is mu m(mu), with
# m(mu) = 1 / (1 + (half / mu)^steepness); the response (half, steepness) is each scan
# type's, measured from the dataset's undeuterated spectra (hxex.io.cut_response), else the
# built-in CUT_HALF and CUT_STEEPNESS (hxex.spectra).
_NO_CUT = 60.0  # log(mu) of a scan without a cut: m(mu) = 1


def cut_reading(pred: torch.Tensor, scan_w: torch.Tensor, scan_c: torch.Tensor,
                half=CUT_HALF, steepness=CUT_STEEPNESS) -> torch.Tensor:
    """The expected summed reading of predicted intensities ``pred`` (``(B, M)``) whose scans
    each cut the peaks below the noise: ``sum_s pred w_s m(pred w_s / sigma_s)``, with ``scan_w``
    (``(M, S)``) the scans' shares of the signal (summing to 1; padded scans 0) and ``scan_c``
    (``(B, M, S)``) ``log(w_s / sigma_s)`` at each bin, in the units of ``pred``, so that
    ``log mu = log pred + scan_c``. ``m(mu) = sigmoid(steepness (log mu - log half))``;
    ``half`` and ``steepness`` one value, or one per measurement (``(M,)`` tensors)."""
    log_pred = torch.log(pred.clamp(min=1e-30)).unsqueeze(2)
    if isinstance(half, torch.Tensor):
        log_half = torch.log(half).reshape(1, -1, 1)
    else:
        log_half = float(np.log(half))
    steep = steepness.reshape(1, -1, 1) if isinstance(steepness, torch.Tensor) else float(steepness)
    kept = torch.sigmoid(steep * (log_pred + scan_c - log_half))
    return pred * (scan_w.unsqueeze(0) * kept).sum(dim=2)


def normalise_shape(shape: np.ndarray | None) -> np.ndarray:
    """A shape scaled to sum to 1 (``None`` is the identity ``[1.0]``)."""
    if shape is None:
        return np.array([1.0])
    s = np.asarray(shape, dtype=np.float64)
    total = s.sum()
    return s / total if total > 0 else s


def shape_weights(shapes: Sequence[np.ndarray | None], n_components: int, backend: Backend):
    """Stack one normalised shape per measurement into an ``(L, M, K)`` tensor (zero-padded);
    every component of a measurement uses that measurement's shape."""
    normed = [normalise_shape(s) for s in shapes]
    length = max(len(s) for s in normed)
    w = np.zeros((length, len(normed), n_components))
    for m, s in enumerate(normed):
        w[: len(s), m, :] = s[:, None]
    return backend.tensor(w)


@dataclass
class PaddedBatch:
    """M measurements with different numbers of bins, padded to ``(B_max, M)`` tensors.

    Padded positions have ``b = 0`` (safe for the gamma function), ``obs = 0`` and
    ``mask = False``. ``n_max`` is the upper bound of ``n`` for each measurement.
    """

    b: torch.Tensor
    obs: torch.Tensor
    mask: torch.Tensor
    n_max: torch.Tensor
    weight: torch.Tensor | None = None  # per-bin inverse noise variance (None: all 1)
    # per-bin noise that follows the prediction (hxex.noise.BinNoise, in the batch's units):
    # variance max(base_var * prediction + offset_var, floor_var); None: ``weight``
    base_var: torch.Tensor | None = None
    offset_var: torch.Tensor | None = None
    floor_var: torch.Tensor | None = None
    # the per-scan cut (:func:`cut_reading`): ``scan_w`` ``(M, S)``, ``scan_c`` ``(B_max, M, S)``
    # in the batch's units, and each measurement's response ``cut_half``, ``cut_steep`` ``(M,)``;
    # None: no cut (measurements without one get w = (1, 0, ...) and a log ratio so large that
    # nothing is cut)
    scan_w: torch.Tensor | None = None
    scan_c: torch.Tensor | None = None
    cut_half: torch.Tensor | None = None
    cut_steep: torch.Tensor | None = None
    # the highest position ``n p`` a population may take, per measurement, in deuterons: the
    # measurement's highest bin (at least 0.5; :func:`capped_p`); None: no cap
    d_cap: torch.Tensor | None = None

    @classmethod
    def from_arrays(
        cls,
        bins: Sequence[np.ndarray],
        observed: Sequence[np.ndarray],
        n_max: Sequence[float],
        backend: Backend,
        weights: Sequence[np.ndarray] | None = None,
        noise=None,
        cut: Sequence | None = None,
    ) -> PaddedBatch:
        """``weights``: each bin's inverse noise variance (fixed); ``noise``
        (:class:`hxex.noise.BinNoise`, in the units of ``observed``): variances that follow the
        prediction instead (``weights`` is then not given). ``cut``: per measurement None or
        ``(w, c, half, steepness)``, the scans' shares of its signal ``(S,)``, ``log(w_s /
        sigma_s)`` at each bin ``(bins, S)`` in the units of ``observed``, and the response the
        cut is read with (:meth:`hxex.spectra.ScanCut.scaled`; :func:`cut_reading`; a pair
        ``(w, c)`` takes the built-in response).

        Every population's position ``n p`` is capped at the measurement's highest bin
        (``d_cap``): a population beyond the bins predicts no intensity there, so its amplitude
        (and share) would be free (HISTORY 335)."""
        m = len(bins)
        if not (len(observed) == len(n_max) == m):
            raise ValueError("bins, observed and n_max must have one entry per measurement")
        b_max = max(len(bc) for bc in bins)
        b = np.zeros((b_max, m))
        obs = np.zeros((b_max, m))
        mask = np.zeros((b_max, m), dtype=bool)
        for i, (bc, ob) in enumerate(zip(bins, observed, strict=True)):
            if len(bc) != len(ob):
                raise ValueError(f"measurement {i}: {len(bc)} bins but {len(ob)} intensities")
            b[: len(bc), i] = bc
            obs[: len(ob), i] = ob
            mask[: len(bc), i] = True
        weight = None
        if weights is not None:
            wt = np.ones((b_max, m))
            for i, w in enumerate(weights):
                wt[: len(w), i] = w
            weight = backend.tensor(wt)
        base = offset = floor = None
        if noise is not None:
            if weights is not None:
                raise ValueError("give either weights or noise, not both")
            bv, ov, fv = np.ones((b_max, m)), np.zeros((b_max, m)), np.ones((b_max, m))
            for i, (bb, oo, ff) in enumerate(zip(noise.base, noise.offset, noise.floor,
                                                 strict=True)):
                bv[: len(bb), i] = bb
                ov[: len(oo), i] = oo
                fv[: len(ff), i] = ff
            base, offset, floor = backend.tensor(bv), backend.tensor(ov), backend.tensor(fv)
        scan_w = scan_c = cut_half = cut_steep = None
        if cut is not None and any(c is not None for c in cut):
            if len(cut) != m:
                raise ValueError("cut must have one entry per measurement")
            s_max = max(len(c[0]) for c in cut if c is not None)
            sw = np.zeros((m, s_max))
            sc = np.full((b_max, m, s_max), _NO_CUT)
            half, steep = np.full(m, CUT_HALF), np.full(m, CUT_STEEPNESS)
            for i, c in enumerate(cut):
                if c is None:
                    sw[i, 0] = 1.0
                    continue
                w, lc = np.asarray(c[0], dtype=np.float64), np.asarray(c[1], dtype=np.float64)
                if lc.shape != (len(bins[i]), len(w)):
                    raise ValueError(f"measurement {i}: the cut needs one value per bin and scan")
                sw[i, : len(w)] = w
                sc[: len(bins[i]), i, : len(w)] = lc
                if len(c) > 2:
                    half[i], steep[i] = float(c[2]), float(c[3])
            scan_w, scan_c = backend.tensor(sw), backend.tensor(sc)
            cut_half, cut_steep = backend.tensor(half), backend.tensor(steep)
        return cls(
            b=backend.tensor(b),
            obs=backend.tensor(obs),
            mask=torch.tensor(mask, device=backend.torch_device()),
            n_max=backend.tensor(np.asarray(n_max, dtype=np.float64)),
            weight=weight, base_var=base, offset_var=offset, floor_var=floor,
            scan_w=scan_w, scan_c=scan_c, cut_half=cut_half, cut_steep=cut_steep,
            d_cap=backend.tensor(np.array([max(float(np.max(bc)), 0.5) if len(bc) else 0.5
                                           for bc in bins])),
        )

    @property
    def n_measurements(self) -> int:
        return self.b.shape[1]


def capped_p(n: torch.Tensor, logit_p: torch.Tensor, d_cap: torch.Tensor | None):
    """``p = sigmoid(logit_p) * min(1, d_cap / n)``, so that a population's position ``n p``
    stays at or below ``d_cap`` (``(M,)``, deuterons); returns ``(p, logit)``, the logit of the
    capped ``p`` for the exact log terms of :func:`predict_mixture`. The cap is smooth in the
    parameters (the optimiser's ``logit_p`` is unbounded as before). ``d_cap`` None: the plain
    sigmoid."""
    if d_cap is None:
        return torch.sigmoid(logit_p), logit_p
    s = torch.clamp(d_cap.unsqueeze(1) / n.clamp(min=1e-12), max=1.0)
    log_p = F.logsigmoid(logit_p) + torch.log(s)
    log_q_cap = torch.log(-torch.expm1(torch.clamp(log_p, max=-1e-6)))
    log_q = torch.where(s < 1.0, log_q_cap, F.logsigmoid(-logit_p))
    return torch.exp(log_p), log_p - log_q


def logit(x: np.ndarray, eps: float = 1e-4) -> np.ndarray:
    """``log(x / (1 - x))`` with ``x`` clipped to ``[eps, 1 - eps]``."""
    x = np.clip(x, eps, 1.0 - eps)
    return np.log(x / (1.0 - x))


def predicted_variance(pred: torch.Tensor, base: torch.Tensor, offset: torch.Tensor,
                       floor: torch.Tensor) -> torch.Tensor:
    """Per-bin noise variance at the prediction ``pred`` (:class:`hxex.noise.BinNoise`:
    ``max(base * pred + offset, floor)``), not differentiated through: the fit is iteratively
    reweighted, each step weighing the bins by the variances of the current prediction (the
    quasi-likelihood form, HISTORY 461)."""
    p = pred.detach().clamp(min=0.0)
    return torch.maximum(base * p + offset, floor)


def noise_loss(pred: torch.Tensor, obs: torch.Tensor, is_gaussian: torch.Tensor,
               weight: torch.Tensor | None = None) -> torch.Tensor:
    """Loss of every bin, ``(B, M)``: ``0.5 (pred - obs)^2`` (Gaussian, unit-sd noise) where
    ``is_gaussian`` is True (broadcast against ``(B, M)``, one flag per measurement) and
    ``pred - obs log pred`` (Poisson, log-factorial dropped) elsewhere. ``weight`` (same shape
    as ``pred``) multiplies the Gaussian term bin by bin: the inverse noise variance of the bin
    in the scaled units (None: 1, every bin with unit sd)."""
    gauss = 0.5 * ((pred - obs) ** 2 if weight is None else weight * (pred - obs) ** 2)
    if bool(is_gaussian.all()):
        return gauss
    pc = pred.clamp(min=1e-10)
    poisson = pc - obs * torch.log(pc)
    if not bool(is_gaussian.any()):
        return poisson
    return torch.where(is_gaussian, gauss, poisson)


class MixtureBatch(nn.Module):
    """K binomial components for each of M measurements (same K, variable bins).

    The parameters ``log_A``, ``n_raw`` and ``logit_p`` are ``(M, K)`` tensors. Amplitudes are in
    the units of the observed data the model is evaluated against (the fit works in scaled
    units; see :mod:`hxex.fit`).
    """

    def __init__(
        self,
        batch: PaddedBatch,
        shape_w: torch.Tensor,
        log_A: torch.Tensor,
        n_raw: torch.Tensor,
        logit_p: torch.Tensor,
        noise_kind: str | Sequence[str] = "gaussian",
    ):
        super().__init__()
        self.register_buffer("is_gaussian", torch.zeros(log_A.shape[0], dtype=torch.bool))
        self.register_buffer("n_max", batch.n_max)
        self.register_buffer("mask", batch.mask)
        self.register_buffer("b", batch.b)
        self.register_buffer("weight", batch.weight if batch.weight is not None
                             else torch.ones_like(batch.obs))
        # per-bin noise that follows the prediction (None: the fixed ``weight``)
        self.register_buffer("base_var", batch.base_var)
        self.register_buffer("offset_var", batch.offset_var)
        self.register_buffer("floor_var", batch.floor_var)
        self.frozen_var: torch.Tensor | None = None  # held fixed (L-BFGS: one objective)
        self.register_buffer("shape_w", shape_w)
        self.register_buffer("scan_w", batch.scan_w)
        self.register_buffer("scan_c", batch.scan_c)
        self.register_buffer("cut_half", batch.cut_half)
        self.register_buffer("cut_steep", batch.cut_steep)
        self.register_buffer("d_cap", batch.d_cap)
        self.log_A = nn.Parameter(log_A.clone())
        self.n_raw = nn.Parameter(n_raw.clone())
        self.logit_p = nn.Parameter(logit_p.clone())
        self.set_noise_kind(noise_kind)
        self.grid = integer_grid(batch.b, shape_w.shape[0])

    def set_noise_kind(self, noise_kind: str | Sequence[str]) -> None:
        """Change the noise model: one name for all measurements, or one per measurement."""
        m = self.log_A.shape[0]
        kinds = [noise_kind] * m if isinstance(noise_kind, str) else list(noise_kind)
        if len(kinds) != m or any(k not in NOISE_KINDS for k in kinds):
            raise ValueError(f"noise_kind must be one of {NOISE_KINDS}, one per measurement")
        self.noise_kinds = tuple(kinds)
        self.is_gaussian = torch.tensor([k == "gaussian" for k in kinds], device=self.log_A.device)

    @property
    def n_measurements(self) -> int:
        return self.log_A.shape[0]

    @property
    def n_components(self) -> int:
        return self.log_A.shape[1]

    @property
    def amplitudes(self) -> torch.Tensor:
        return torch.exp(self.log_A)

    @property
    def ns(self) -> torch.Tensor:
        return self.n_max.unsqueeze(1) * torch.sigmoid(self.n_raw)

    @property
    def ps(self) -> torch.Tensor:
        """Each population's ``p``, capped so that ``n p`` stays within the bins
        (:func:`capped_p`)."""
        return capped_p(self.ns, self.logit_p, self.d_cap)[0]

    def _p_logit(self) -> tuple[torch.Tensor, torch.Tensor]:
        return capped_p(self.ns, self.logit_p, self.d_cap)

    def predict(self) -> torch.Tensor:
        """Predicted intensity at every (padded) bin, ``(B_max, M)``: with a per-scan cut, the
        expected reading (:func:`cut_reading`)."""
        p, lp = self._p_logit()
        pred = predict_mixture(self.b, self.log_A, self.ns, p, self.shape_w[:, :, 0],
                               self.grid, lp)
        if self.scan_w is None:
            return pred
        return cut_reading(pred, self.scan_w, self.scan_c, self.cut_half, self.cut_steep)

    def components(self) -> torch.Tensor:
        """Predicted intensity of every component, ``(B_max, M, K)`` (with a per-scan cut, each
        scaled by its bin's share read, :meth:`predict` over the uncut prediction)."""
        p, lp = self._p_logit()
        comp = self.amplitudes.unsqueeze(0) * convolve(self.b, self.ns, p, self.shape_w,
                                                       self.grid, lp)
        if self.scan_w is None:
            return comp
        total = comp.sum(dim=2)
        read = cut_reading(total, self.scan_w, self.scan_c, self.cut_half, self.cut_steep)
        return comp * (read / total.clamp(min=1e-30)).unsqueeze(2)

    @property
    def follows_prediction(self) -> bool:
        """Whether the noise variances follow the prediction (:class:`hxex.noise.BinNoise`)."""
        return self.base_var is not None

    def variance(self, pred: torch.Tensor | None = None) -> torch.Tensor:
        """The per-bin noise variance at ``pred`` (default: the current prediction), or the held
        one (:meth:`hold_variance`)."""
        if self.frozen_var is not None:
            return self.frozen_var
        p = self.predict() if pred is None else pred
        return predicted_variance(p, self.base_var, self.offset_var, self.floor_var)

    @torch.no_grad()
    def hold_variance(self, hold: bool = True) -> None:
        """Hold the variances of the current prediction fixed (one objective for L-BFGS's line
        search), or let them follow the prediction again."""
        self.frozen_var = None
        if hold and self.follows_prediction:
            self.frozen_var = self.variance()

    def nll(self, obs: torch.Tensor) -> torch.Tensor:
        """Loss per measurement, ``(M,)``, against ``obs`` of shape ``(B_max, M)``. With noise that
        follows the prediction it is the weighted sum of squares ``0.5 sum r^2 / v`` with the
        variances ``v`` of the current prediction held fixed (iteratively reweighted: the
        quasi-likelihood of the noise study, HISTORY 461; no log-variance term, so a fit cannot
        lower its loss by predicting more noise and fits at other K compare on the same
        footing)."""
        pred = self.predict()
        if not self.follows_prediction:
            loss = noise_loss(pred, obs, self.is_gaussian.unsqueeze(0), self.weight)
            return loss.masked_fill(~self.mask, 0.0).sum(dim=0)
        var = self.variance(pred)
        loss = 0.5 * (pred - obs) ** 2 / var
        return loss.masked_fill(~self.mask, 0.0).sum(dim=0)

    @torch.no_grad()
    def parameters_numpy(self) -> dict[str, np.ndarray]:
        """``A``, ``n`` and ``p`` as ``(M, K)`` float64 arrays."""
        return {
            "A": self.amplitudes.cpu().numpy().astype(np.float64),
            "n": self.ns.cpu().numpy().astype(np.float64),
            "p": self.ps.cpu().numpy().astype(np.float64),
        }


def n_params(n_components: int) -> int:
    """Free parameters of a K-component model: A, n and p for each component."""
    return 3 * n_components


def bic(n_components: int, sample_size, nll):
    """BIC = ``3K ln(N) + 2 NLL`` (``N`` at least 2); works on scalars or arrays."""
    return n_params(n_components) * np.log(np.maximum(sample_size, 2.0)) + 2.0 * np.asarray(nll)


def aic(n_components: int, nll):
    """AIC = ``2 * 3K + 2 NLL``."""
    return 2.0 * n_params(n_components) + 2.0 * np.asarray(nll)
