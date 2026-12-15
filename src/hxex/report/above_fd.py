# SPDX-License-Identifier: GPL-3.0-or-later
"""Picked bins above the series' full deuteration (docs/PLAN.md Next steps 48, step 1; drawn
only: no flag, no filter, nothing in the tables).

A population of the peptide cannot hold more deuterium than the series' fully deuterated
control. The limit of a series is ``D_limit = m0 + MAX_FD x (mFD - m0)`` in deuterons, from the
controls the tables use (own or stand-in, named by the control flags); a series without
controls takes ``m0 = 0`` and ``mFD`` = its amide count. Fragment ions (which the controls
leave uncorrected, HISTORY 131) take ``MAX_FD x retention x the fragment's amides``, with the
retention of the fragment's own fully deuterated spectra where they were read, else the
parent's (the MS1 series at the precursor charge, else the mean of the parent's other charges).

A picked bin is *above full deuteration* when it is heavier than the tallest bin of the
limiting envelope (the natural pattern convolved with a binomial over the amides at
``D_limit``) and that envelope predicts less than ``EDGE`` of its tallest bin there. No fit
of the spectrum enters, so the marked bins do not depend on K. Step 0 of the plan measured
this rule (private study ``above_fd``): a real population at or below the limit puts little
or nothing there.
"""

from __future__ import annotations

import weakref
from dataclasses import dataclass
from typing import Any

import numpy as np

from ..picking.screen import SHAPE_SHARE
from .curves import log_binom

MAX_FD = 1.1  # [analysis.filters] max_fD's default (hxex.analysis.species.SpeciesFilters)
EDGE = SHAPE_SHARE  # 1 % of the limiting envelope's tallest bin

# the control flags that name a stand-in fully deuterated value, in the order they are named
_STAND_INS = (("fd_other_charge", "the peptide's other charge states"),
              ("fd_charges_combined", "the mean over the peptide's charge states"),
              ("fd_other_sample", "the peptide in another sample"),
              ("fd_map", "the retention map"),
              ("fd_median", "the run's median retention"),
              ("fd_kint", "the intrinsic-rate model"))


@dataclass(frozen=True)
class Limit:
    """The limit of one series: ``d_limit`` (deuterons), the ``m0`` and ``mfd`` it comes from,
    the ``n_amides`` of the limiting envelope, and ``source`` (where ``mfd`` comes from, in
    words)."""

    d_limit: float
    m0: float
    mfd: float
    n_amides: float
    source: str


_CACHE: dict[int, tuple[dict[int, Limit], dict[str, int]]] = {}


def _forget(key: int) -> None:
    _CACHE.pop(key, None)


def _tokens(flag: Any) -> set[str]:
    return set(str(flag).split(";")) - {""}


def _parents(results) -> dict[int, tuple[str, str, int]]:
    """``data_id`` -> (parent range, parent peptide, precursor charge) of every fragment series
    of a scan-file read (from the read record); empty otherwise."""
    settings = results.settings
    record = settings.spectra_source if settings is not None else None
    if not record or "series" not in record:
        return {}
    from ..io.mzml import SCAN_READERS, mzml_series_targets

    if record.get("reader") not in SCAN_READERS:
        return {}
    out = {}
    try:
        targets = mzml_series_targets(record)
    except Exception:  # noqa: BLE001 - a record this version cannot read: no parents
        return {}
    for d, target in targets.items():
        extra = dict(target.entry.extra)
        if "fragment" in extra:
            out[int(d)] = (str(extra.get("parent_range", "")), str(extra.get("parent_peptide", "")),
                           int(extra.get("parent_charge", 0) or 0))
    return out


def fd_limits(results) -> dict[int, Limit]:
    """The limit of every series of ``results`` (``data_id`` -> :class:`Limit`); a series with no
    amides, or a fragment without any retention to take, has none. Kept for as long as
    ``results`` lives."""
    return _cached(results)[0]


def _cached(results) -> tuple[dict[int, Limit], dict[str, int]]:
    key = id(results)
    if key in _CACHE:
        return _CACHE[key]
    limits = _limits(results)
    index = {str(s): j for j, s in enumerate(results.measurements.spectrum_id)}
    _CACHE[key] = (limits, index)
    weakref.finalize(results, _forget, key)
    return _CACHE[key]


def _limits(results) -> dict[int, Limit]:
    c, b = results.controls, results.binned
    out: dict[int, Limit] = {}
    if c is None:  # no controls: the amide count, as the analysis counts it
        from ..analysis.species import _site_counts

        n_sites, fit_ids = _site_counts(results), np.asarray(results.fit.data_id)
        for d in np.unique(fit_ids):
            n = float(n_sites[np.flatnonzero(fit_ids == d)[0]])
            if n > 0:
                out[int(d)] = Limit(MAX_FD * n, 0.0, n, n, "the amide count (no controls)")
        return out
    # the sample, range, peptide and charge of each series (for a fragment's parent)
    meta: dict[int, tuple[str, str, str, int]] = {}
    if b is not None:
        for j, d in enumerate(b.data_id):
            meta.setdefault(int(d), (str(b.sample[j]), str(b.peptide_range[j]),
                                     str(b.peptide[j]), int(b.charge[j])))
    uncorrected = np.asarray(c.uncorrected, dtype=bool)
    retention: dict[tuple[str, str, str], dict[int, float]] = {}
    for i, d in enumerate(c.data_id):
        m = meta.get(int(d))
        if m is not None and not uncorrected[i] and np.isfinite(c.retention[i]):
            retention.setdefault(m[:3], {})[m[3]] = float(c.retention[i])
    parents = _parents(results) if uncorrected.any() else {}
    for i, d in enumerate(c.data_id):
        d = int(d)
        n = float(c.n_amides[i])
        if not n > 0:
            continue
        if uncorrected[i]:
            m0 = 0.0
            if int(c.n_fd[i]) > 0 and np.isfinite(c.mfd_measured[i]):
                mfd, source = float(c.mfd_measured[i]), "its own fully deuterated spectra"
            else:
                m = meta.get(d)
                prange, ppep, pz = parents.get(d, (m[1], m[2], 0) if m else ("", "", 0))
                by_charge = retention.get((m[0], prange, ppep), {}) if m else {}
                if pz in by_charge:
                    mfd, source = by_charge[pz] * n, "the parent's retention"
                elif by_charge:
                    mfd = float(np.mean(list(by_charge.values()))) * n
                    source = "the parent's retention at its other charge states"
                else:
                    continue
        else:
            m0, mfd = float(c.m0[i]), float(c.mfd[i])
            flags = _tokens(c.flags[i])
            named = [text for flag, text in _STAND_INS if flag in flags]
            if named:
                source = named[0]
            elif "fd_missing" in flags or "no_amides" in flags:
                source = "the labelling buffer (no fully deuterated control)"
            else:
                source = "its own fully deuterated control"
        if not np.isfinite(mfd) or not np.isfinite(m0):
            continue
        out[d] = Limit(m0 + MAX_FD * (mfd - m0), m0, mfd, n, source)
    return out


def limiting_envelope(n_amides: float, d_limit: float, shape: np.ndarray, size: int) -> np.ndarray:
    """The limiting envelope over the deuterium bins ``0 .. size - 1``: a binomial over
    ``n_amides`` at ``d_limit`` convolved with the natural pattern ``shape``."""
    d = np.arange(size, dtype=float)
    p = min(max(d_limit / n_amides, 1e-12), 1.0)
    if p >= 1.0:
        pmf = np.zeros(size)
        k = int(round(n_amides))
        if k < size:
            pmf[k] = 1.0
    else:
        lp, ok = log_binom(d, float(n_amides), p)
        pmf = np.where(ok, np.exp(np.where(ok, lp, 0.0)), 0.0)
    return np.convolve(pmf, np.asarray(shape, dtype=float))[:size]


def marked_bins(bins: np.ndarray, n_amides: float, d_limit: float,
                shape: np.ndarray) -> np.ndarray:
    """Which of the picked ``bins`` (deuterium bins) are above full deuteration."""
    bins = np.asarray(bins, dtype=int)
    if not len(bins):
        return np.zeros(0, dtype=bool)
    size = int(max(bins.max() + 1, np.ceil(n_amides) + len(shape) + 1))
    env = limiting_envelope(n_amides, d_limit, shape, size)
    top = int(np.argmax(env))
    if not env[top] > 0:
        return np.zeros(len(bins), dtype=bool)
    rule = (np.arange(size) > top) & (env < EDGE * env[top])
    return rule[np.clip(bins, 0, size - 1)]


def above_fd(results, spectrum_id: str, bins: np.ndarray) -> tuple[np.ndarray, Limit] | None:
    """The marked picked bins of one spectrum and its series' limit, or None when its series has
    no limit or ``results`` lack the measurement."""
    limits, index = _cached(results)
    j = index.get(str(spectrum_id))
    if j is None:
        return None
    limit = limits.get(int(results.measurements.data_id[j]))
    if limit is None:
        return None
    shape = np.asarray(results.measurements.shapes[j], dtype=float)
    if not shape.sum() > 0:
        return None
    return marked_bins(bins, limit.n_amides, limit.d_limit, shape / shape.sum()), limit
