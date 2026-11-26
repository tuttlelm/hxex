# SPDX-License-Identifier: GPL-3.0-or-later
"""Arrow helpers shared by the results bundle and the standalone spectra file.

Light on purpose (numpy and pyarrow only), so that saving and loading spectra does not import
the fitting code or torch.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc

from ..spectra import CUT_HALF, CUT_STEEPNESS, ScanCut, ScanRecord, SpectrumSet, _objects


def _str(values) -> pa.Array:
    return pa.array([str(v) for v in values], type=pa.string())


# Arrow list columns index their values with int32 offsets
_MAX_LIST_VALUES = 2**31 - 1


def _list_offsets(offsets) -> pa.Array:
    """``offsets`` as the int32 offsets of a list column, refusing what would not fit."""
    offsets = np.asarray(offsets, dtype=np.int64)
    if len(offsets) and offsets[-1] > _MAX_LIST_VALUES:
        raise ValueError(f"a list column cannot hold {int(offsets[-1])} values (the limit is "
                         f"{_MAX_LIST_VALUES}); split the data into smaller sets")
    return pa.array(offsets.astype(np.int32), type=pa.int32())


def _ragged(arrays: Sequence[np.ndarray | None], value_type: pa.DataType) -> pa.Array:
    """A list column from one array per row (``None`` makes a null row)."""
    sizes = [0 if a is None else len(a) for a in arrays]
    offsets = _list_offsets(np.concatenate([[0], np.cumsum(sizes, dtype=np.int64)]))
    parts = [np.asarray(a) for a in arrays if a is not None]
    flat = np.concatenate(parts) if parts else np.empty(0)
    mask = pa.array([a is None for a in arrays]) if any(a is None for a in arrays) else None
    return pa.ListArray.from_arrays(offsets, pa.array(flat, type=value_type), mask=mask)


def _flat_ragged(flat: np.ndarray, offsets: np.ndarray, value_type: pa.DataType) -> pa.Array:
    return pa.ListArray.from_arrays(_list_offsets(offsets), pa.array(flat, type=value_type))


def _rows(array2d: np.ndarray) -> list[np.ndarray]:
    """The rows of an ``(M, ...)`` array as flat arrays (for a list column)."""
    return [np.asarray(row).reshape(-1) for row in array2d]


def _col(table: pa.Table, name: str) -> np.ndarray:
    return table.column(name).to_numpy(zero_copy_only=False)


def _strs(table: pa.Table, name: str) -> np.ndarray:
    """A text column as an array; a null cell (a file written by another program) is empty
    text, never the word ``None`` (audit 2026-11-01 Low 42)."""
    return np.array(["" if v is None else v for v in table.column(name).to_pylist()],
                    dtype=str)


def _ragged_read(table: pa.Table, name: str):
    """(flat values, offsets) of a list column; null rows count as empty."""
    col = table.column(name).combine_chunks()
    lengths = np.asarray(pc.fill_null(pc.list_value_length(col), 0).to_numpy(zero_copy_only=False))
    flat = col.flatten().to_numpy(zero_copy_only=False)
    return flat, np.concatenate([[0], np.cumsum(lengths)]).astype(np.int64)


def _split(flat: np.ndarray, offsets: np.ndarray) -> list[np.ndarray]:
    return [flat[offsets[i] : offsets[i + 1]] for i in range(len(offsets) - 1)]


def _matrix(table: pa.Table, name: str, width: int, dtype=np.float64) -> np.ndarray:
    """A list column whose rows all have ``width`` values, as an ``(M, width)`` array."""
    flat, _ = _ragged_read(table, name)
    if not width:
        return np.empty((table.num_rows, 0), dtype=dtype)
    try:
        return np.asarray(flat, dtype=dtype).reshape(table.num_rows, width)
    except ValueError as exc:  # a row with the wrong number of values: a damaged file
        from .bundle import BundleError

        raise BundleError(f"column {name}: {len(flat)} values for {table.num_rows} rows of "
                          f"{width}; the file is damaged (hxex info --verify checks a "
                          "bundle)") from exc


_INDEX = ("spectrum_id", "sample", "peptide", "peptide_range", "file", "label", "modification")
_INDEX_INT = ("start_seq", "end_seq", "charge", "rep", "data_id")
# float columns a reader may leave unknown (NaN); absent in files written before them
_OPTIONAL = ("rt", "resolving_power", "resolving_power_mz", "rt_start", "rt_end", "drift_start",
             "drift_end", "mz_calibration_ppm", "recorded_noise")
# the role column ("undeut", "fulldeut" or ""): absent in files written before the roles, where
# the controls were known by their times (the reader derives it, see hxex.io.bundle)
ROLE = "role"


def _index_table(obj, optional: Sequence[str] = _OPTIONAL) -> dict[str, pa.Array]:
    """The index columns of a spectrum-like table ``obj`` (``rt`` and the other ``optional``
    float columns written when the object has them, NaN where unknown; ``role`` likewise)."""
    cols: dict[str, pa.Array] = {name: _str(getattr(obj, name)) for name in _INDEX}
    for name in _INDEX_INT:
        cols[name] = pa.array(np.asarray(getattr(obj, name), dtype=np.int64))
    cols["time"] = pa.array(np.asarray(obj.time, dtype=np.float64))
    for name in optional:
        if not hasattr(obj, name):
            continue
        values = getattr(obj, name)
        cols[name] = pa.array(np.asarray(values if values is not None
                                         else np.full(len(obj.time), np.nan), dtype=np.float64))
    role = getattr(obj, ROLE, None)
    cols[ROLE] = _str(role if role is not None else [""] * len(obj.time))
    n_scans = getattr(obj, "n_scans", None)  # the scans summed into each spectrum (0: none)
    if n_scans is not None:
        cols["n_scans"] = pa.array(np.asarray(n_scans, dtype=np.int64))
    return cols


def _index_arrays(t: pa.Table, optional: Sequence[str] = _OPTIONAL) -> dict[str, np.ndarray]:
    """The index columns of ``t`` as arrays (the ``optional`` float columns NaN when a table
    written before them has none; ``role`` all ``''`` then)."""
    out: dict[str, np.ndarray] = {name: _strs(t, name) for name in _INDEX}
    for name in _INDEX_INT:
        out[name] = np.asarray(_col(t, name), dtype=np.int64)
    out["time"] = np.asarray(_col(t, "time"), dtype=np.float64)
    for name in optional:
        out[name] = (np.asarray(_col(t, name), dtype=np.float64) if name in t.column_names
                     else np.full(t.num_rows, np.nan))
    out[ROLE] = _strs(t, ROLE) if ROLE in t.column_names else np.full(t.num_rows, "", dtype="<U8")
    out["n_scans"] = (np.asarray(_col(t, "n_scans"), dtype=np.int64) if "n_scans" in t.column_names
                      else np.zeros(t.num_rows, dtype=np.int64))
    return out


# the two halves of each spectrum's scans summed (hxex.spectra.Spectrum): list columns parallel
# to the intensity, null rows where a spectrum has none; float32 (the noise they measure is
# percent-sized, and they double a scan file's spectra otherwise)
HALVES = ("intensity_odd", "intensity_even")


def _halves_columns(obj) -> dict[str, pa.Array]:
    """The :data:`HALVES` columns of a spectrum-like ``obj`` (flat arrays parallel to its
    ``intensity``, NaN where a spectrum has none); none when no spectrum has them."""
    out = {}
    offsets = np.asarray(obj.offsets, dtype=np.int64)
    for name in HALVES:
        flat = np.asarray(getattr(obj, name), dtype=np.float64)
        rows = [flat[offsets[i]:offsets[i + 1]] for i in range(len(offsets) - 1)]
        rows = [None if not len(r) or not np.isfinite(r).all() else r.astype(np.float32)
                for r in rows]
        if any(r is not None for r in rows):
            out[name] = _ragged(rows, pa.float32())
    return out


def _halves_arrays(t: pa.Table, offsets: np.ndarray) -> dict[str, np.ndarray]:
    """The :data:`HALVES` of every row of ``t`` as flat arrays parallel to its intensity (NaN
    where a row has none); nothing when the table has no such columns."""
    out = {}
    for name in HALVES:
        if name not in t.column_names:
            continue
        flat, own = _ragged_read(t, name)
        full = np.full(int(offsets[-1]) if len(offsets) else 0, np.nan)
        for i in range(len(offsets) - 1):
            if own[i + 1] > own[i]:
                full[offsets[i]:offsets[i + 1]] = flat[own[i]:own[i + 1]]
        out[name] = full
    return out


def _spectra_table(s: SpectrumSet) -> pa.Table:
    cols = _index_table(s)
    cols["mz"] = _flat_ragged(s.mz, s.offsets, pa.float64())
    cols["intensity"] = _flat_ragged(s.intensity, s.offsets, pa.float64())
    cols.update(_halves_columns(s))
    if any(r is not None for r in s.scans):  # the scans' record (scan_cut): absent otherwise
        cols.update(_record_columns(s.scans))
    return pa.table(cols)


# the scans' record of each spectrum (hxex.spectra.ScanRecord; [input.scans] scan_cut)
SCAN_RECORD = ("scan_weights", "scan_noise_mz", "scan_noise")
# the response the record's spectrum is read with (scan type, half, steepness; one value each)
SCAN_RESPONSE = ("scan_type", "scan_half", "scan_steepness")
# the same at the picked bins (hxex.spectra.ScanCut), in the measurements table
SCAN_CUT = ("cut_weights", "cut_noise")
CUT_RESPONSE = ("cut_half", "cut_steepness")


def _response_columns(items, names) -> dict[str, pa.Array]:
    """The scalar columns ``names`` (type, half, steepness; the type left out when ``names``
    has two) of the records or cuts ``items`` (null where there is none)."""
    out = {}
    if len(names) == 3:
        out[names[0]] = pa.array([None if r is None else str(r.scan_type) for r in items],
                                 pa.string())
    out[names[-2]] = pa.array([None if r is None else float(r.half) for r in items],
                              pa.float64())
    out[names[-1]] = pa.array([None if r is None else float(r.steepness) for r in items],
                              pa.float64())
    return out


def _response_read(t: pa.Table, names, n: int) -> tuple[list, np.ndarray, np.ndarray]:
    """The scan types, halves and steepnesses stored in ``t`` (the built-in response where the
    columns are absent: bundles made before the response was measured)."""
    types = ([""] * n if len(names) < 3 or names[0] not in t.column_names
             else [s or "" for s in t.column(names[0]).to_pylist()])

    def floats(name, default):
        if name not in t.column_names:
            return np.full(n, default)
        v = np.asarray(t.column(name).to_numpy(zero_copy_only=False), dtype=np.float64)
        return np.where(np.isfinite(v), v, default)

    return types, floats(names[-2], CUT_HALF), floats(names[-1], CUT_STEEPNESS)


def _record_columns(records) -> dict[str, pa.Array]:
    """The list columns of :data:`SCAN_RECORD` and the scalars of :data:`SCAN_RESPONSE` (null
    rows where nothing was recorded)."""
    def each(get):
        return [None if r is None else np.asarray(get(r), dtype=np.float64).reshape(-1)
                for r in records]
    return {"scan_weights": _ragged(each(lambda r: r.weights), pa.float64()),
            "scan_noise_mz": _ragged(each(lambda r: r.noise_mz), pa.float64()),
            "scan_noise": _ragged(each(lambda r: r.noise), pa.float64()),
            **_response_columns(records, SCAN_RESPONSE)}


def _records(t: pa.Table) -> np.ndarray | None:
    """The scans' record of every row of ``t`` (:data:`SCAN_RECORD`), None when not stored."""
    if "scan_weights" not in t.column_names:
        return None
    nulls = np.asarray(t.column("scan_weights").is_null().to_numpy(zero_copy_only=False))
    w, mz, noise = (_split(*_ragged_read(t, name)) for name in SCAN_RECORD)
    types, half, steep = _response_read(t, SCAN_RESPONSE, t.num_rows)
    return _objects([None if nulls[i] else ScanRecord(
        np.asarray(w[i], float), np.asarray(mz[i], float),
        np.asarray(noise[i], float).reshape(len(w[i]), len(mz[i])), types[i], float(half[i]),
        float(steep[i]))
        for i in range(t.num_rows)])


def _cut_columns(cuts) -> dict[str, pa.Array]:
    """The list columns of :data:`SCAN_CUT` and the scalars of :data:`CUT_RESPONSE` (null rows
    where there is no cut)."""
    return {"cut_weights": _ragged([None if c is None else np.asarray(c.weights, float)
                                    for c in cuts], pa.float64()),
            "cut_noise": _ragged([None if c is None else np.asarray(c.noise, float).reshape(-1)
                                  for c in cuts], pa.float64()),
            **_response_columns(cuts, CUT_RESPONSE)}


def _cuts(t: pa.Table, bins: Sequence[np.ndarray]) -> tuple | None:
    """The cut of every row of ``t`` (:data:`SCAN_CUT`; the noise one row per bin of
    ``bins``), None when the table has none."""
    if "cut_weights" not in t.column_names:
        return None
    nulls = np.asarray(t.column("cut_weights").is_null().to_numpy(zero_copy_only=False))
    w, noise = (_split(*_ragged_read(t, name)) for name in SCAN_CUT)
    _, half, steep = _response_read(t, CUT_RESPONSE, t.num_rows)
    return tuple(None if nulls[i] else ScanCut(
        np.asarray(w[i], float), np.asarray(noise[i], float).reshape(len(bins[i]), len(w[i])),
        float(half[i]), float(steep[i]))
        for i in range(t.num_rows))


def _spectra_from_table(t: pa.Table) -> SpectrumSet:
    """The :class:`SpectrumSet` of a table with the layout of :func:`_spectra_table`."""
    mz, offsets = _ragged_read(t, "mz")
    intensity, _ = _ragged_read(t, "intensity")
    return SpectrumSet(
        mz=np.asarray(mz, dtype=np.float64), intensity=np.asarray(intensity, dtype=np.float64),
        offsets=offsets, **_index_arrays(t), scans=_records(t), **_halves_arrays(t, offsets),
    )
