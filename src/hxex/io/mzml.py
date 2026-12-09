# SPDX-License-Identifier: GPL-3.0-or-later
"""mzML input: scans, summing, and spectra for peptides or fragments.

A small mzML 1.1 reader written with the standard library (no lxml): plain or indexed files,
uncompressed or zlib-compressed 32- or 64-bit arrays, profile or centroid scans. Numpress
compression is not supported and is reported. A scan written with its ion mobility bins
together (an ion mobility array beside the m/z and intensities, as msconvert's
``--combineIonMobilitySpectra`` writes Waters HDMS data) is summed over its drift time
(:func:`sum_mobility_bins`); a scan whose m/z are out of order without one is refused. Thermo
``.raw`` files are read directly by :mod:`hxex.io.thermo` (with Thermo's RawFileReader), or
converted first, for example with
ThermoRawFileParser (``mono ThermoRawFileParser.exe -i=FILE.raw -b=FILE.mzML -f=1 -p``; ``-f=1``
writes mzML and ``-p`` keeps profile data), which gives the same scans.

:class:`MzmlFile` gives the scan table (no arrays) and single scans; :func:`read_mzml` turns the
scans of several files into raw spectra (:class:`~hxex.spectra.SpectrumSet`) for a list of
targets (a peptide, the intact protein or a fragment ion, each a
:class:`~hxex.spectra.PeptideEntry`), in either of two layouts:

- a run **without** a fixed time (``MzmlRun.time`` None): every selected scan, or every group of
  scans (:class:`MzmlConfig`), is a time point whose time is the mean scan time plus the run's
  ``time_offset`` (labelling during the acquisition, as in continuous-labelling top-down work);
- a run **with** a fixed time (an LC-MS file per labelling time, or a control file): the selected
  scans of each target, within its retention-time window if it has one, are summed into one
  spectrum at that time.

Times are in seconds. Summing profile scans interpolates them onto one common m/z grid with the
scans' own spacing, without bridging the stretches a vendor left out (they are zero); summing
centroided scans merges peaks within ``sum_ppm``. On a real file, sums of 10 MS1 scans agree with
the same sums made by OpenMS.
"""
# the OpenMS comparison: docs/HISTORY.md item 33

from __future__ import annotations

import base64
import binascii
import json
import logging
import os
import re
import zlib
from collections.abc import Iterator, Mapping, Sequence
from contextlib import ExitStack
from dataclasses import asdict, dataclass, field, fields, replace
from functools import partial
from pathlib import Path, PureWindowsPath
from xml.etree import ElementTree as ET

import numpy as np

from .. import chem
from ..hooks import CancelHook, ProgressHook, check_cancel, report
from ..picking import DEFAULT_PICKER_CONFIG, PickerConfig, pick_spectrum, plan_bins
from ..spectra import (
    UNDEUT,
    PeptideEntry,
    ScanRecord,
    Spectrum,
    SpectrumSet,
    check_role,
    entry_drift_window,
    entry_rt,
    qualify_spectrum_id,
    split_spectrum_id,
    time_point,
)
from ._parallel import map_tasks, read_workers
from .cut_response import (
    CutResponse,
    add_readings,
    built_in,
    fit_response,
    new_bands,
    responses_text,
    scan_readings,
    scan_type_of,
)
from .drift_gate import (
    SECOND_PEAK,
    DriftProfiles,
    DriftRange,
    drift_key,
    drift_record,
    drift_times,
    isotope_peaks,
    scan_profile,
    unclear_series,
)
from .elution_windows import ElutionWindow, by_key, by_peptide, peptide_label, window_for
from .errors import ReadError
from .identity import CHANGE_ACTIONS, compare_identity, file_identity
from .times import format_time

log = logging.getLogger(__name__)

_NS = "{http://psi.hupo.org/ms/mzml}"
# controlled-vocabulary accessions used here
_MS_LEVEL = "MS:1000511"
_SCAN_TIME = "MS:1000016"
_FILTER = "MS:1000512"
_SELECTED_MZ = "MS:1000744"
_CHARGE = "MS:1000041"
_ISOLATION_TARGET = "MS:1000827"
_ISOLATION_LOWER = "MS:1000828"
_ISOLATION_UPPER = "MS:1000829"
_COLLISION_ENERGY = "MS:1000045"
_CENTROID = "MS:1000127"
_PROFILE = "MS:1000128"
_MZ_ARRAY = "MS:1000514"
_INT_ARRAY = "MS:1000515"
_FLOAT32 = "MS:1000521"
_FLOAT64 = "MS:1000523"
# the sampled noise ThermoRawFileParser writes with -N (m/z and intensity; HISTORY 302)
_NOISE_MZ_ARRAY = "MS:1002743"
_NOISE_ARRAY = "MS:1002744"
_ZLIB = "MS:1000574"
_NO_COMPRESSION = "MS:1000576"
_NUMPRESS = {"MS:1002312", "MS:1002313", "MS:1002314", "MS:1002746", "MS:1002747", "MS:1002748"}
_TIME_UNITS = {"UO:0000010": 1.0, "UO:0000031": 60.0, "UO:0000028": 1e-3, "UO:0000032": 3600.0}
# short names of the activation methods: the exact sets of activation cvParam names a scan of
# that kind has (Thermo writes EThcD as ETD plus supplemental beam-type CID; some converters use
# the single EThcD term)
ACTIVATIONS = {
    "ETD": ({"electron transfer dissociation"},),
    "ECD": ({"electron capture dissociation"},),
    "CID": ({"collision-induced dissociation"},),
    "HCD": ({"beam-type collision-induced dissociation"},),
    "ETHCD": ({"electron transfer dissociation",
               "supplemental beam-type collision-induced dissociation"},
              {"electron transfer/higher-energy collision dissociation"}),
    "ETCID": ({"electron transfer dissociation", "supplemental collision-induced dissociation"},),
    "UVPD": ({"ultraviolet photodissociation"},),
}


class StaleIndexError(ReadError):
    """An indexed mzML file whose index no longer matches its contents (the file was changed
    after it was indexed); the readers fall back to reading through the file."""

    def __init__(self, path, index: int, why: str):
        self.path, self.index, self.why = Path(path), int(index), why
        super().__init__(f"{path}: the file's index does not match its contents at scan "
                         f"{index} ({why}): the file was changed after it was converted; "
                         "convert it again")


class MzmlError(ReadError):
    """An mzML file that cannot be read."""


@dataclass(frozen=True)
class Stage:
    """One isolation and activation stage of an MSn scan: the precursor ``mz``, its isolation
    window ``isolation`` (absolute m/z, NaN when not stated), the ``activation`` names (lower
    case, as :attr:`Scan.activation`) and the ``energy`` of the stage's main activation (as the
    instrument states it; NaN when not stated)."""

    mz: float
    isolation: tuple[float, float] = (np.nan, np.nan)
    activation: tuple[str, ...] = ()
    energy: float = np.nan


@dataclass(frozen=True)
class Scan:
    """One scan: its position ``index`` and ``id`` in the file, ``ms_level``, ``time`` (s),
    ``filter`` (the vendor filter string, may be empty), ``precursor_mz`` and
    ``precursor_charge`` (NaN and 0 without a precursor), ``activation`` (names of the activation
    methods, lower case), ``centroid`` (True, False, or None if not stated), the arrays (empty
    when they were not read) and ``isolation``, the precursor isolation window as absolute m/z
    (lower, upper; NaN when the file does not state it).

    The precursor, activation and isolation are those of the last stage, the one that made the
    scan. ``stages`` lists every stage, first to last (empty for MS1): the first is the ion
    isolated from the full scan (the parent: for a bottom-up or top-down experiment, the peptide
    or protein), and the activations of the stages before the last are the pre-activation (an
    MS3 scan that heats the precursor with HCD, isolates it again and fragments it with ETD).
    An MSn scan whose earlier stages are not stated has fewer than ``ms_level - 1`` stages.

    A scan written with its ion mobility bins together has its arrays summed over drift time;
    read with ``drift=True`` it also keeps ``binned``, its points before that sum: m/z,
    intensity and drift time (ms), in the file's order (None otherwise). ``noise``: the noise
    the scan recorded, m/z and value (an mzML file converted with ThermoRawFileParser ``-N``; in
    the windows read, with a margin), None when the file has none."""

    index: int
    id: str
    ms_level: int
    time: float
    filter: str
    precursor_mz: float
    precursor_charge: int
    activation: tuple[str, ...]
    centroid: bool | None
    mz: np.ndarray
    intensity: np.ndarray
    isolation: tuple[float, float] = (np.nan, np.nan)
    stages: tuple[Stage, ...] = ()
    resolution: float = np.nan  # the instrument's resolving power for the scan, if recorded
    binned: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None
    noise: tuple[np.ndarray, np.ndarray] | None = None


# Thermo filter-string activation codes, as mzML activation names
_FILTER_ACTIVATIONS = {
    "cid": "collision-induced dissociation",
    "hcd": "beam-type collision-induced dissociation",
    "etd": "electron transfer dissociation",
    "ecd": "electron capture dissociation",
    "uvpd": "ultraviolet photodissociation",
    "pqd": "pulsed q dissociation",
}
_FILTER_STAGE = re.compile(r"(\d+(?:\.\d+)?)((?:@[a-z]+-?\d+(?:\.\d+)?)+)")
_FILTER_ACT = re.compile(r"@([a-z]+)(-?\d+(?:\.\d+)?)")


def filter_stages(filt: str) -> tuple[Stage, ...]:
    """The stages written in a Thermo filter string (``... ms3 313.0100@hcd15.00
    313.0000@etd25.00 [...]``): each precursor m/z with its activations and the energy of the
    first; a further activation of a stage is supplemental when the filter has ``sa`` (EThcD,
    ``etd50.00@hcd25.00``). The isolation windows are not in the filter (NaN). Empty when the
    filter states no stage."""
    m = re.search(r"\bms(\d+)\b(.*?)(\[|$)", filt)
    if not m or int(m.group(1)) < 2:
        return ()
    supplemental = bool(re.search(r"\bsa\b", filt[:m.start()]))
    stages = []
    for mz, acts in _FILTER_STAGE.findall(m.group(2)):
        codes = _FILTER_ACT.findall(acts)
        names = []
        for i, (code, _) in enumerate(codes):
            name = _FILTER_ACTIVATIONS.get(code, code)
            if i and supplemental and code in ("cid", "hcd"):
                name = "supplemental " + name
            names.append(name)
        stages.append(Stage(float(mz), activation=tuple(sorted(set(names))),
                            energy=float(codes[0][1])))
    return tuple(stages)


def _cv(elem, groups: Mapping[str, dict] | None = None) -> dict[str, tuple[str, str]]:
    """accession -> (value, unit accession) of the cvParams directly under ``elem``, and of the
    parameter groups it refers to (``referenceableParamGroupRef``; ``groups`` by id, as
    :func:`_param_groups` reads them); a parameter written directly takes precedence."""
    out = {}
    for ref in elem.findall(f"{_NS}referenceableParamGroupRef") if groups else ():
        out.update(groups.get(ref.get("ref", ""), {}))
    out.update({p.get("accession"): (p.get("value", ""), p.get("unitAccession", ""))
                for p in elem.findall(f"{_NS}cvParam")})
    return out


def _param_groups(path: Path) -> dict[str, dict]:
    """The file's ``referenceableParamGroup``s by id (mzML 1.1 lets a spectrum, or any element
    under it, give its parameters by reference); read from the file's head, before its run."""
    groups = {}
    try:
        for event, elem in ET.iterparse(path, events=("start", "end")):
            if event == "start" and elem.tag == f"{_NS}run":
                break
            if event == "end" and elem.tag == f"{_NS}referenceableParamGroup":
                groups[elem.get("id", "")] = _cv(elem)
    except ET.ParseError as exc:
        raise MzmlError(f"{path}: not readable as mzML ({exc})") from exc
    return groups


def _user_param(elem, name: str) -> str:
    """The value of the userParam ``name`` directly under ``elem`` ('' if there is none)."""
    for p in elem.findall(f"{_NS}userParam"):
        if p.get("name") == name:
            return p.get("value", "")
    return ""


def _decode(bda, n_expected: int, where: str, groups=None) -> tuple[str, np.ndarray]:
    """The array type (m/z or intensity accession) and the values of a binaryDataArray."""
    cv = _cv(bda, groups)
    kind = _MZ_ARRAY if _MZ_ARRAY in cv else _INT_ARRAY if _INT_ARRAY in cv else ""
    if _NUMPRESS & set(cv):
        raise MzmlError(f"{where}: numpress compression is not supported; convert the file "
                        "without it (for example ThermoRawFileParser's default zlib)")
    if _FLOAT64 in cv:
        dtype = "<f8"
    elif _FLOAT32 in cv:
        dtype = "<f4"
    else:
        raise MzmlError(f"{where}: an array is neither 32- nor 64-bit float")
    text = (bda.findtext(f"{_NS}binary") or "").strip()
    try:
        raw = base64.b64decode(text)
        if raw and _ZLIB in cv:  # an empty payload is an empty array, compressed or not
            raw = zlib.decompress(raw)
    except (binascii.Error, zlib.error) as exc:
        raise MzmlError(f"{where}: an array cannot be decoded ({exc})") from exc
    if len(raw) % np.dtype(dtype).itemsize:
        raise MzmlError(f"{where}: an array has {len(raw)} bytes, not a whole number of "
                        f"{np.dtype(dtype).itemsize}-byte values")
    values = np.frombuffer(raw, dtype=dtype).astype(np.float64)
    if n_expected and len(values) != n_expected:
        raise MzmlError(f"{where}: an array has {len(values)} values, expected {n_expected}")
    return kind, values


def merge_windows(windows: Sequence[tuple[float, float]]) -> tuple[np.ndarray, np.ndarray]:
    """The union of the m/z ranges ``windows`` (inclusive) as sorted, disjoint ranges: their
    lower and upper ends."""
    w = np.asarray(windows, dtype=np.float64).reshape(-1, 2)
    w = w[np.argsort(w[:, 0], kind="stable")]
    lows, highs = [], []
    for lo, hi in w:
        if highs and lo <= highs[-1]:
            highs[-1] = max(highs[-1], hi)
        else:
            lows.append(lo)
            highs.append(hi)
    return np.array(lows), np.array(highs)


def in_windows(mz: np.ndarray, merged: tuple[np.ndarray, np.ndarray]) -> np.ndarray:
    """Which of ``mz`` (in any order) lie inside the ranges ``merged`` (of
    :func:`merge_windows`)."""
    lows, highs = merged
    if not len(lows):
        return np.zeros(len(mz), dtype=bool)
    j = np.searchsorted(lows, mz, side="right") - 1  # the last range starting at or below
    return (j >= 0) & (mz <= highs[np.maximum(j, 0)])


def _number(value: str, what: str, index: int, sid: str) -> float:
    """A scan's cvParam value as a number; an empty or unreadable one (a damaged file) is an
    :class:`MzmlError` naming the scan."""
    try:
        return float(value)
    except (TypeError, ValueError):
        raise MzmlError(f"scan {index} ({sid}): its {what} is {value!r}, not a number (the "
                        "file is damaged or unusual: convert it again)") from None


def _scan_from(elem, read_arrays: bool, mz_windows, groups=None, drift: bool = False) -> Scan:
    """A :class:`Scan` from a ``spectrum`` element (``mz_windows`` merged, as
    :func:`merge_windows` returns them; ``groups``: the file's parameter groups; ``drift``: keep
    the points of a scan with ion mobility bins, :attr:`Scan.binned`)."""
    index = int(elem.get("index", -1))
    sid = elem.get("id", "")
    cv = _cv(elem, groups)
    ms_level = int(_number(cv.get(_MS_LEVEL, ("1", ""))[0], "ms level", index, sid))
    centroid = True if _CENTROID in cv else False if _PROFILE in cv else None
    time, filt = np.nan, ""
    scan = elem.find(f"{_NS}scanList/{_NS}scan")
    if scan is not None:
        scv = _cv(scan, groups)
        if _SCAN_TIME in scv:
            value, unit = scv[_SCAN_TIME]
            # mzML's default unit: minutes
            time = _number(value, "scan start time", index, sid) * _TIME_UNITS.get(unit, 60.0)
        filt = scv.get(_FILTER, ("", ""))[0] or _user_param(scan, "filter string")
    if not filt:
        filt = _user_param(elem, "filter string")  # OpenMS writes it on the spectrum
    pmz, pz, activation, isolation = np.nan, 0, (), (np.nan, np.nan)
    stages = []
    # several precursors (MSn written stage by stage) are taken as first to last
    for prec in elem.findall(f"{_NS}precursorList/{_NS}precursor"):
        pmz, pz, activation, isolation, energy = np.nan, 0, (), (np.nan, np.nan), np.nan
        window = prec.find(f"{_NS}isolationWindow")
        if window is not None:
            wcv = _cv(window, groups)
            if _ISOLATION_TARGET in wcv:
                centre = float(wcv[_ISOLATION_TARGET][0])
                isolation = (centre - float(wcv.get(_ISOLATION_LOWER, ("nan", ""))[0]),
                             centre + float(wcv.get(_ISOLATION_UPPER, ("nan", ""))[0]))
        ion = prec.find(f"{_NS}selectedIonList/{_NS}selectedIon")
        if ion is not None:
            icv = _cv(ion, groups)
            if _SELECTED_MZ in icv:
                pmz = float(icv[_SELECTED_MZ][0])
            if _CHARGE in icv:
                pz = int(float(icv[_CHARGE][0]))
        act = prec.find(f"{_NS}activation")
        if act is not None:
            params = act.findall(f"{_NS}cvParam")
            activation = tuple(sorted(p.get("name", "").lower() for p in params
                                      if not p.get("value")))
            energy = float(_cv(act, groups).get(_COLLISION_ENERGY, ("nan", ""))[0] or "nan")
        stages.append(Stage(pmz, isolation, activation, energy))
    if ms_level > 2 and 0 < len(stages) < ms_level - 1:
        # the earlier stages from the filter string (ThermoRawFileParser writes the last only)
        written = filter_stages(filt)
        if len(written) == ms_level - 1:
            stages = list(written[:ms_level - 1 - len(stages)]) + stages
    meta = Scan(index, sid, ms_level, time, filt, pmz, pz, activation, centroid, np.empty(0),
                np.empty(0), isolation, tuple(stages))
    return _with_arrays(meta, elem, mz_windows, groups, drift) if read_arrays else meta


def _with_arrays(meta: Scan, elem, mz_windows, groups=None, drift: bool = False) -> Scan:
    """``meta`` (a scan read without arrays from ``elem``) with its arrays decoded (only the
    points inside ``mz_windows``, merged, when given; ``drift``: a scan with ion mobility bins
    also keeps its points with their drift times, :attr:`Scan.binned`)."""
    where = f"scan {meta.index} ({meta.id})"
    n = int(elem.get("defaultArrayLength", 0))
    arrays = {}
    mobility, drift_times = False, np.empty(0)
    for bda in elem.findall(f"{_NS}binaryDataArrayList/{_NS}binaryDataArray"):
        cv = set(_cv(bda, groups))
        if cv & {_NOISE_MZ_ARRAY, _NOISE_ARRAY}:  # the sampled noise (-N), its own length
            arrays[_NOISE_MZ_ARRAY if _NOISE_MZ_ARRAY in cv else _NOISE_ARRAY] = _decode(
                bda, int(bda.get("arrayLength") or 0), where, groups)[1]
            continue
        if not cv & {_MZ_ARRAY, _INT_ARRAY} and not _is_mobility(bda):
            continue  # an array not read, with a length of its own (-N's baseline array)
        kind, values = _decode(bda, int(bda.get("arrayLength") or n), where, groups)
        if kind:
            arrays[kind] = values
        elif _is_mobility(bda):
            mobility = True
            drift_times = values
    if _MZ_ARRAY not in arrays or _INT_ARRAY not in arrays:
        raise MzmlError(f"{where}: the m/z or the intensity array is missing")
    mz, intensity = arrays[_MZ_ARRAY], arrays[_INT_ARRAY]
    noise = None
    if _NOISE_MZ_ARRAY in arrays and _NOISE_ARRAY in arrays:
        nm, nv = arrays[_NOISE_MZ_ARRAY], arrays[_NOISE_ARRAY]
        if len(nm) != len(nv):
            raise MzmlError(f"{where}: its noise arrays have {len(nm)} m/z and {len(nv)} values")
        if mz_windows is not None:
            keep = _around(nm, mz_windows)
            nm, nv = nm[keep], nv[keep]
        noise = (nm, nv)
    if mobility and len(drift_times) != len(mz):
        raise MzmlError(f"{where}: its ion mobility array has {len(drift_times)} values for "
                        f"{len(mz)} m/z values")
    if mz_windows is not None:
        keep = in_windows(mz, mz_windows)
        mz, intensity = mz[keep], intensity[keep]
        if mobility:
            drift_times = drift_times[keep]
    binned = None
    if mobility:
        if drift:
            binned = (mz, intensity, drift_times)
        mz, intensity = sum_mobility_bins(mz, intensity)
    elif len(mz) > 1 and bool((np.diff(mz) < 0).any()):
        raise MzmlError(f"{where}: its m/z values are not in increasing order (the file is "
                        "damaged or unusual: convert it again)")
    return replace(meta, mz=mz, intensity=intensity, binned=binned, noise=noise)


def _around(mz: np.ndarray, merged: tuple[np.ndarray, np.ndarray]) -> np.ndarray:
    """Which of the sorted ``mz`` lie inside the ranges ``merged`` or are the nearest outside
    either end of one (so that values there can be interpolated)."""
    lows, highs = merged
    out = np.zeros(len(mz) + 1, dtype=np.int64)
    if not len(lows) or not len(mz):
        return out[:-1].astype(bool)
    a = np.maximum(np.searchsorted(mz, lows) - 1, 0)
    b = np.minimum(np.searchsorted(mz, highs, side="right") + 1, len(mz))
    np.add.at(out, a, 1)
    np.add.at(out, b, -1)
    return np.cumsum(out)[:-1] > 0


def _is_mobility(bda) -> bool:
    """Whether a binaryDataArray holds ion mobility values (any of the PSI-MS ion mobility
    arrays: raw, mean or deconvoluted; drift times or inverse reduced mobilities)."""
    return any("ion mobility" in p.get("name", "") for p in bda.findall(f"{_NS}cvParam"))


def sum_mobility_bins(mz: np.ndarray, intensity: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """The spectrum of a scan written with its ion mobility bins together (msconvert's
    ``--combineIonMobilitySpectra``): the bins follow one another, so the m/z values are out of
    order and each m/z of the instrument's grid appears once per bin. Returns the sorted m/z
    with the intensity of equal m/z summed: the scan summed over its drift time. Centroided
    peaks are merged only where their m/z are equal."""
    grid, where = np.unique(mz, return_inverse=True)
    return grid, np.bincount(where, weights=intensity, minlength=len(grid))


def iter_scans(
    path: str | Path,
    *,
    read_arrays: bool = True,
    mz_windows: Sequence[tuple[float, float]] | None = None,
    keep=None,
    drift: bool = False,
) -> Iterator[Scan]:
    """Every scan of an mzML file in file order. ``mz_windows`` keeps only the points inside
    those m/z ranges (much less memory for a few targets); ``keep`` is an optional test on the
    scan's metadata (a :class:`Scan` without arrays) that decides whether its arrays are read and
    the scan is returned; ``drift`` keeps the points of scans with ion mobility bins
    (:attr:`Scan.binned`)."""
    path = Path(path)
    merged = None if mz_windows is None else merge_windows(mz_windows)
    groups = {}  # the parameter groups, listed before the run
    lists = (f"{_NS}spectrumList", f"{_NS}chromatogramList")
    parent = None  # the list being read: each finished element leaves it (memory stays flat)
    try:
        for event, elem in ET.iterparse(path, events=("start", "end")):
            if event == "start":
                if elem.tag in lists:
                    parent = elem
                continue
            if elem.tag == f"{_NS}spectrum":
                meta = _scan_from(elem, False, None, groups)  # the metadata, parsed once
                if keep is None or keep(meta):
                    yield (_with_arrays(meta, elem, merged, groups, drift) if read_arrays
                           else meta)
                _drop(elem, parent)
            elif elem.tag == f"{_NS}referenceableParamGroup":
                groups[elem.get("id", "")] = _cv(elem)
            elif elem.tag == f"{_NS}chromatogram":
                _drop(elem, parent)
    except ET.ParseError as exc:
        raise MzmlError(f"{path}: not a readable mzML file ({exc})") from exc


def _drop(elem, parent) -> None:
    """Free a finished ``spectrum`` or ``chromatogram``: its content, and the element itself
    from the list holding it."""
    elem.clear()
    if parent is not None:
        try:
            parent.remove(elem)
        except ValueError:  # not a direct child (a file of unusual layout): content freed
            pass


def _parent(s: Scan) -> Stage:
    """The first stage of ``s`` (its precursor for MS2; NaN when not stated or for MS1)."""
    if s.ms_level == 2:
        return Stage(s.precursor_mz, s.isolation)
    if s.ms_level > 2 and len(s.stages) == s.ms_level - 1:
        return s.stages[0]
    return Stage(np.nan)


def _preactivation(s: Scan) -> tuple[str, float]:
    """The activation names (joined with ``;``) and the energy of the stages of ``s`` before the
    last (``''`` for MS1 and MS2, ``'?'`` when the file does not state them)."""
    if s.ms_level <= 2:
        return "", np.nan
    if len(s.stages) != s.ms_level - 1:
        return "?", np.nan
    names = sorted({n for st in s.stages[:-1] for n in st.activation})
    return ";".join(names), s.stages[0].energy


@dataclass(frozen=True)
class ScanTable:
    """The scans of a file without their arrays, as columns: ``index``, ``id``, ``ms_level``,
    ``time`` (s), ``filter``, ``precursor_mz``, ``precursor_charge``, ``activation`` (names
    joined with ``;``), ``centroid`` (1, 0, or -1 if not stated) and the precursor isolation
    window, ``isolation_lower`` and ``isolation_upper`` (absolute m/z, NaN if not stated), all of
    the last stage; ``energy``, the energy of the last stage's main activation (NaN if not
    stated); the parent (the first stage, see :class:`Scan`): ``parent_mz``, ``parent_lower`` and
    ``parent_upper`` (the same as the precursor for MS2; NaN for MS1, for an MSn scan whose
    earlier stages are not stated, and for an isolation window not stated); and the
    pre-activation (the activations of the stages before the last): ``preactivation`` (their
    names joined with ``;``, empty for none, ``?`` when the file does not state them) and
    ``preactivation_energy`` (of the first stage, NaN for none); ``resolution``, the
    instrument's resolving power recorded for the scan (NaN when the file has none; mzML files
    have none, Thermo raw files record it)."""

    index: np.ndarray
    id: np.ndarray
    ms_level: np.ndarray
    time: np.ndarray
    filter: np.ndarray
    precursor_mz: np.ndarray
    precursor_charge: np.ndarray
    activation: np.ndarray
    centroid: np.ndarray
    isolation_lower: np.ndarray
    isolation_upper: np.ndarray
    energy: np.ndarray
    parent_mz: np.ndarray
    parent_lower: np.ndarray
    parent_upper: np.ndarray
    preactivation: np.ndarray
    preactivation_energy: np.ndarray
    resolution: np.ndarray | None = None

    def __post_init__(self):  # built without it: unknown
        if self.resolution is None:
            object.__setattr__(self, "resolution", np.full(len(self.index), np.nan))

    def __len__(self) -> int:
        return len(self.index)

    def _distinct(self, column: str) -> tuple[np.ndarray, np.ndarray]:
        """The distinct values of a text column and each row's position among them (computed
        once: a file has few distinct activations or filters, and every target tests them)."""
        cache = self.__dict__.setdefault("_distinct_cache", {})
        if column not in cache:
            cache[column] = np.unique(getattr(self, column), return_inverse=True)
        return cache[column]

    def _test(self, column: str, test) -> np.ndarray:
        """``test`` (on an array of distinct values, giving one bool each) for every row."""
        values, inverse = self._distinct(column)
        return np.asarray(test(values), dtype=bool)[inverse.reshape(-1)]

    @classmethod
    def from_scans(cls, rows: Sequence[Scan]) -> ScanTable:
        """The table of ``rows`` (their arrays are not kept)."""
        parents = [_parent(s) for s in rows]
        pre = [_preactivation(s) for s in rows]
        return cls(
            index=np.array([s.index for s in rows], dtype=np.int64),
            id=np.array([s.id for s in rows], dtype=str),
            ms_level=np.array([s.ms_level for s in rows], dtype=np.int64),
            time=np.array([s.time for s in rows], dtype=np.float64),
            filter=np.array([s.filter for s in rows], dtype=str),
            precursor_mz=np.array([s.precursor_mz for s in rows], dtype=np.float64),
            precursor_charge=np.array([s.precursor_charge for s in rows], dtype=np.int64),
            activation=np.array([";".join(s.activation) for s in rows], dtype=str),
            centroid=np.array([-1 if s.centroid is None else int(s.centroid) for s in rows],
                              dtype=np.int64),
            isolation_lower=np.array([s.isolation[0] for s in rows], dtype=np.float64),
            isolation_upper=np.array([s.isolation[1] for s in rows], dtype=np.float64),
            energy=np.array([s.stages[-1].energy if s.stages else np.nan for s in rows],
                            dtype=np.float64),
            parent_mz=np.array([p.mz for p in parents], dtype=np.float64),
            parent_lower=np.array([p.isolation[0] for p in parents], dtype=np.float64),
            parent_upper=np.array([p.isolation[1] for p in parents], dtype=np.float64),
            preactivation=np.array([p[0] for p in pre], dtype=str),
            preactivation_energy=np.array([p[1] for p in pre], dtype=np.float64),
            resolution=np.array([s.resolution for s in rows], dtype=np.float64),
        )

    def select(
        self,
        *,
        ms_level: int | None = None,
        activation: str | None = None,
        precursor_mz: float | None = None,
        precursor_tol: float = 1.0,
        precursor_charge: int | None = None,
        time_range: tuple[float, float] | None = None,
        filter_contains: str | None = None,
        filter_excludes: str | None = None,
        parent_mz: tuple[float, float] | None = None,
        preactivation: str | None = None,
        parent_precursor: float | None = None,
        parent_tol: float = 0.01,
    ) -> np.ndarray:
        """Positions (into this table) of the scans that match every condition given.
        ``activation`` is a short name, matched exactly (``ETD`` is ETD alone, not EThcD; ``HCD``,
        ``CID``, ``ECD``, ``EThcD``, ``ETciD``, ``UVPD``), or other text, found in any of the
        scan's activation names; ``time_range`` is in seconds, inclusive;
        ``filter_contains`` and ``filter_excludes`` test the vendor filter string (for example
        Thermo's ``sid=`` marks scans with in-source activation).

        ``parent_mz`` is the m/z range of the parent ion (lowest and highest m/z of its isotope
        envelope, undeuterated to fully deuterated): a scan matches when its parent's isolation
        window overlaps the range, or, when the window is not stated, when its parent m/z is
        within ``precursor_tol`` of it. ``preactivation`` is matched as ``activation`` against the
        activations before the last stage; ``'none'`` (or ``''``) asks for scans without one (MS2).
        ``parent_precursor`` is the m/z the parent was isolated at (a targeted method's value, as
        a peptide table's ``precursor_mz`` gives it): a scan matches when its parent m/z is within
        ``parent_tol`` of it. A scan whose earlier stages are not stated matches none of these
        three conditions."""
        keep = np.ones(len(self), dtype=bool)
        if ms_level is not None:
            keep &= self.ms_level == ms_level
        if activation is not None:
            keep &= self._test("activation", lambda v: _activation_match(v, activation))
        if precursor_mz is not None:
            keep &= np.abs(self.precursor_mz - precursor_mz) <= precursor_tol
        if precursor_charge is not None:
            keep &= self.precursor_charge == precursor_charge
        if time_range is not None:
            keep &= (self.time >= time_range[0]) & (self.time <= time_range[1])
        if filter_contains is not None:
            keep &= self._test("filter", lambda v: [filter_contains in str(f) for f in v])
        if filter_excludes is not None:
            keep &= self._test("filter", lambda v: [filter_excludes not in str(f) for f in v])
        if parent_mz is not None:
            lo, hi = parent_mz
            window = ~np.isnan(self.parent_lower) & ~np.isnan(self.parent_upper)
            with np.errstate(invalid="ignore"):
                overlap = (self.parent_lower <= hi) & (self.parent_upper >= lo)
                near = (self.parent_mz >= lo - precursor_tol) & (
                    self.parent_mz <= hi + precursor_tol)
            keep &= np.where(window, overlap, near)
        if preactivation is not None:
            known = self.preactivation != "?"
            if preactivation.strip().lower() in ("", "none"):
                keep &= self.preactivation == ""
            else:
                keep &= known & self._test(
                    "preactivation", lambda v: _activation_match(v, preactivation))
        if parent_precursor is not None:
            with np.errstate(invalid="ignore"):
                keep &= np.abs(self.parent_mz - parent_precursor) <= parent_tol
        return np.flatnonzero(keep)


def _activation_match(column: np.ndarray, activation: str) -> np.ndarray:
    """Which rows of an activation column (names joined with ``;``) match ``activation`` (see
    :meth:`ScanTable.select`)."""
    names = [set(filter(None, str(a).split(";"))) for a in column]
    activation = activation.strip()
    exact = ACTIVATIONS.get(activation.upper())
    if exact is not None:  # the scan's activation is exactly that method
        return np.array([any(n == e for e in exact) for n in names], dtype=bool)
    want = activation.lower()  # free text: found in any activation name
    return np.array([any(want in x for x in n) for n in names], dtype=bool)


# mzML analysers and detectors: orbitrap, FT-ICR, inductive detector (image current)
_FT_ANALYSERS = {"MS:1000484", "MS:1000079", "MS:1000624"}
# others: time-of-flight, quadrupole, ion traps, magnetic sector, and the counting detectors
_OTHER_ANALYSERS = {"MS:1000084", "MS:1000081", "MS:1000082", "MS:1000264", "MS:1000291",
                    "MS:1000083", "MS:1000080", "MS:1000114", "MS:1000116", "MS:1000253"}


class MzmlFile:
    """An mzML file: its scan table (read once, without arrays) and single scans by index (through
    the file's index when it has one, else by reading through the file)."""

    def __init__(self, path: str | Path):
        self.path = Path(path)
        if not self.path.is_file():
            raise MzmlError(f"{self.path}: no such file")
        self._table: ScanTable | None = None
        self._offsets: dict[int, int] | None = None
        self._ends: dict[int, int] | None = None  # spectrum offset -> the next one's
        self._groups: dict[str, dict] | None = None

    def scans(self) -> ScanTable:
        if self._table is None:
            self._table = ScanTable.from_scans(list(iter_scans(self.path, read_arrays=False)))
        return self._table

    @property
    def fourier_transform(self) -> bool | None:
        """Whether the file's instrument configuration names a Fourier-transform analyser (an
        orbitrap or FT-ICR analyser, or an inductive detector), from the header before the
        spectra; None when it names no analyser or detector (a Waters conversion names only
        the instrument model)."""
        head = []
        with self.path.open("rb") as fh:
            for _ in range(64):  # the header ends well within a few MB
                chunk = fh.read(1 << 16)
                if not chunk:
                    break
                head.append(chunk)
                if b"<run" in chunk:
                    break
        text = b"".join(head).split(b"<run", 1)[0].decode("utf-8", "replace")
        found = set(re.findall(r'accession="(MS:\d+)"', text))
        if found & _FT_ANALYSERS:
            return True
        return False if found & _OTHER_ANALYSERS else None

    @property
    def ion_mobility(self) -> bool:
        """Whether the file's scans carry ion mobility arrays (scans written with their drift
        bins together), from the header and its first spectrum."""
        head = b""
        with self.path.open("rb") as fh:
            while b"</spectrum>" not in head:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                head += chunk
        return b"ion mobility" in head.split(b"</spectrum>", 1)[0]

    def _index_offsets(self) -> dict[int, int]:
        """Byte offsets of the spectra from an indexedmzML index (empty if there is none)."""
        if self._offsets is None:
            self._offsets = {}
            size = self.path.stat().st_size
            with self.path.open("rb") as fh:
                fh.seek(max(0, size - 4096))
                tail = fh.read().decode("utf-8", "replace")
                m = re.search(r"<indexListOffset>(\d+)</indexListOffset>", tail)
                if m:
                    fh.seek(int(m.group(1)))
                    text = fh.read().decode("utf-8", "replace")
                    block = re.search(r'<index name="spectrum">(.*?)</index>', text, re.S)
                    if block:
                        found = re.findall(r"<offset[^>]*>(\d+)</offset>", block.group(1))
                        self._offsets = {n: int(off) for n, off in enumerate(found)}
        return self._offsets

    def read_scans(
        self, indices, mz_windows: Sequence[tuple[float, float]] | None = None,
        drift: bool = False,
    ) -> dict[int, Scan]:
        """The scans at the positions ``indices``, with their arrays (only the points inside
        ``mz_windows`` when given), by position; read in one pass through the file. ``drift``
        keeps the points of scans with ion mobility bins (:attr:`Scan.binned`)."""
        wanted = {int(i) for i in indices}
        offsets = self._index_offsets()
        if wanted and wanted <= offsets.keys():  # through the file's index: wanted scans only
            merged = None if mz_windows is None else merge_windows(mz_windows)
            try:
                return {i: self._indexed_scan(i, merged, drift) for i in sorted(wanted)}
            except StaleIndexError as exc:
                self._stale_index(exc)
        return {s.index: s for s in iter_scans(self.path, mz_windows=mz_windows,
                                               keep=lambda m: m.index in wanted, drift=drift)}

    def _stale_index(self, exc: StaleIndexError) -> None:
        """Give up the file's index (its offsets no longer point at its spectra) and read
        through the file instead, warning once per file."""
        log.warning("%s: %s; the file is read through instead of by its index (convert it "
                    "again to make it faster)", self.path, exc.why)
        self._offsets, self._ends = {}, None

    def _indexed_scan(self, index: int, merged, drift: bool = False) -> Scan:
        """The scan at ``index`` read at its offset in the file's index (``merged``: m/z windows
        as :func:`merge_windows` returns them, or None). :class:`StaleIndexError` when the
        bytes at the offset are not that spectrum (the file was changed after it was indexed:
        a line-ending conversion, a text-mode transfer, an edit by hand)."""
        offsets = self._index_offsets()
        start = offsets[index]
        if self._ends is None:  # each spectrum ends before the next one's offset
            starts = sorted(offsets.values())
            self._ends = dict(zip(starts, starts[1:], strict=False))
        end = self._ends.get(start)
        with self.path.open("rb") as fh:
            fh.seek(start)
            # the last spectrum has no next offset: read on to its end (the loop below)
            chunk = fh.read(end - start) if end is not None else fh.read(1 << 20)
            if not chunk.startswith((b"<spectrum ", b"<spectrum>")):
                raise StaleIndexError(self.path, index, "the index does not point at a spectrum")
            while b"</spectrum>" not in chunk:
                more = fh.read(1 << 20)
                if not more:
                    raise MzmlError(f"{self.path}: scan {index} is cut off")
                chunk += more
        try:
            text = chunk[: chunk.index(b"</spectrum>") + len(b"</spectrum>")].decode("utf-8")
            text = text.replace("<spectrum ", '<spectrum xmlns="http://psi.hupo.org/ms/mzml" ',
                                1)
            elem = ET.fromstring(text)
        except (UnicodeDecodeError, ET.ParseError) as exc:
            raise StaleIndexError(self.path, index, f"the spectrum at the indexed offset "
                                  f"cannot be parsed ({exc})") from None
        if elem.get("index") not in (None, str(index)):
            raise StaleIndexError(self.path, index, f"the index points at scan "
                                  f"{elem.get('index')}")
        if self._groups is None:
            self._groups = _param_groups(self.path)
        return _scan_from(elem, True, merged, self._groups, drift)

    def close(self) -> None:
        """Nothing to release (the file is opened for each read); as :class:`ThermoFile`."""

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def scan(self, index: int, mz_window: tuple[float, float] | None = None) -> Scan:
        """The scan at position ``index`` (as in the scan table), with its arrays."""
        windows = None if mz_window is None else [mz_window]
        if index in self._index_offsets():
            try:
                return self._indexed_scan(index,
                                          None if windows is None else merge_windows(windows))
            except StaleIndexError as exc:
                self._stale_index(exc)
        for s in iter_scans(self.path, mz_windows=windows, keep=lambda m: m.index == index):
            return s
        raise MzmlError(f"{self.path}: no scan {index}")


# --- summing scans ----------------------------------------------------------------------------

def _resample(mz: np.ndarray, y: np.ndarray, grid: np.ndarray, gap_factor: float) -> np.ndarray:
    """``y`` interpolated onto ``grid``, zero outside the scan and inside its gaps: an interval
    wider than ``gap_factor`` times both of its neighbouring intervals is a stretch the vendor
    left out (zero intensity), not a line to draw between two points."""
    if len(mz) < 2:
        return np.zeros(len(grid))
    out = np.interp(grid, mz, y, left=0.0, right=0.0)
    is_gap = _gaps(mz, gap_factor)
    if is_gap.any():
        j = np.searchsorted(mz, grid, side="right") - 1  # interval of each grid point
        inside = (j >= 0) & (j < len(mz) - 1)
        hit = np.zeros(len(grid), dtype=bool)
        hit[inside] = is_gap[j[inside]] & (grid[inside] > mz[j[inside]]) & (
            grid[inside] < mz[j[inside] + 1])
        out[hit] = 0.0
    return out


def _gaps(mz: np.ndarray, gap_factor: float) -> np.ndarray:
    """For each interval of ``mz``, whether it is a left-out stretch (see :func:`_resample`)."""
    step = mz[1:] - mz[:-1]
    if gap_factor <= 0:  # the first and last intervals can be gaps too (not a setting's value)
        before = np.concatenate([[np.inf], step[:-1]])
        after = np.concatenate([step[1:], [np.inf]])
        return (step > gap_factor * before) & (step > gap_factor * after)
    out = np.zeros(len(step), dtype=bool)  # the first and last have no neighbour on one side
    if len(step) > 2:
        mid = step[1:-1]
        out[1:-1] = (mid > gap_factor * step[:-2]) & (mid > gap_factor * step[2:])
    return out


def _common_grid(grids: Sequence[np.ndarray], gap_factor: float) -> np.ndarray:
    """One m/z grid for several profile scans: the points of the scan with the most points, plus
    the points of the others where it has no data (outside its range or inside its left-out
    stretches). Scans of one acquisition have the same spacing but grids offset by up to half a
    step, so the union of their points would be several times denser than any scan (which
    changes how many points a picking window holds); one grid keeps the original spacing.
    The grids are sorted (every reader gives sorted m/z)."""
    order = sorted(range(len(grids)), key=lambda i: -len(grids[i]))
    grid = np.asarray(grids[order[0]], float)
    gaps = None  # the grid's left-out stretches, measured again only when the grid grows
    for i in order[1:]:
        x = np.asarray(grids[i], float)
        if len(grid) < 2:
            grid = np.unique(np.concatenate([grid, x]))
            gaps = None
            continue
        if gaps is None:
            gaps = _gaps(grid, gap_factor)
        j = np.searchsorted(grid, x)
        inside = (j > 0) & (j < len(grid))
        covered = np.zeros(len(x), dtype=bool)
        covered[inside] = ~gaps[j[inside] - 1]
        on = j < len(grid)  # a point the grid has already (j is where it would go)
        covered[on] |= grid[j[on]] == x[on]
        if not covered.all():
            grid = np.unique(np.concatenate([grid, x[~covered]]))
            gaps = None
    return grid


def sum_profile(scans: Sequence[tuple[np.ndarray, np.ndarray]], gap_factor: float = 3.0):
    """The sum of profile scans on one common grid (:func:`_common_grid`), each scan
    interpolated there without bridging its left-out stretches (:func:`_resample`). Returns
    ``(mz, intensity)``."""
    scans = [(np.asarray(m, float), np.asarray(y, float)) for m, y in scans if len(m)]
    if not scans:
        return np.empty(0), np.empty(0)
    if len(scans) == 1:
        return scans[0]
    grid = _common_grid([m for m, _ in scans], gap_factor)
    total = np.zeros(len(grid))
    for m, y in scans:
        total += _resample(m, y, grid, gap_factor)
    return grid, total


def sum_centroid(scans: Sequence[tuple[np.ndarray, np.ndarray]], ppm: float = 10.0):
    """The sum of centroided scans: peaks closer than ``ppm`` (to their neighbour in m/z order)
    are merged, with summed intensity and intensity-weighted m/z. Returns ``(mz, intensity)``."""
    mz = np.concatenate([np.asarray(m, float) for m, _ in scans]) if scans else np.empty(0)
    y = np.concatenate([np.asarray(v, float) for _, v in scans]) if scans else np.empty(0)
    if len(mz) == 0:
        return mz, y
    order = np.argsort(mz, kind="stable")
    mz, y = mz[order], y[order]
    new = np.concatenate([[True], np.diff(mz) > mz[1:] * ppm / 1e6])
    group = np.cumsum(new) - 1
    total = np.bincount(group, weights=y)
    weight = np.where(total > 0, total, 1.0)
    centre = np.bincount(group, weights=mz * np.where(y > 0, y, 0.0))
    plain = np.bincount(group, weights=mz) / np.bincount(group)
    out_mz = np.where(total > 0, centre / weight, plain)
    return out_mz, total


# --- runs, targets and the spectra they give --------------------------------------------------

# a run's scan condition that is left to the targets
TARGET = "target"
SCAN_CONDITIONS = ("activation", "precursor_mz", "precursor_charge", "filter_contains",
                   "filter_excludes")


@dataclass(frozen=True)
class MzmlRun:
    """One mzML file of an experiment: its ``sample`` and replicate ``rep``. ``time`` is the
    labelling time of the whole file (an LC-MS file per time point), or None when every scan
    has its own time (the scan time plus ``time_offset``, in seconds). ``role`` marks a control
    file: ``'undeut'`` (undeuterated) or ``'fulldeut'`` (fully deuterated), whose scans are
    summed into one spectrum with that role and no time, unless the file is also a time point
    (``time`` given as well: a time point that serves as the reference). A file with neither
    ``time`` nor ``role`` is a kinetics run (:attr:`fixed` False).

    Two clocks: the **acquisition clock** is the scan time the file records (from the start of
    acquisition); the **exchange clock** is the time of the spectra, the scan time plus
    ``time_offset`` (when exchange started relative to acquisition, for example the dead time
    before the first scan). ``usable_from`` (seconds on the acquisition clock, set by the user
    for each file) leaves out the scans before it, for example spurious points while the
    infusion settles; it is not the same as ``time_offset``, which only moves the time axis.

    The scan conditions ``activation``, ``precursor_mz``, ``precursor_charge``,
    ``filter_contains`` and ``filter_excludes`` are the targets' (``'target'``, the default)
    unless set here, which replaces that condition of every target for this file only (None
    removes it). For example, a control file acquired with a constant ``sid=1.00`` takes
    ``filter_excludes=None`` while the kinetics files exclude ``sid``, and a file that records a
    wrong precursor charge takes ``precursor_charge=None``."""

    path: str | Path
    sample: str
    rep: int = 1
    time: float | None = None
    time_offset: float = 0.0
    usable_from: float | None = None
    activation: str | None = TARGET
    precursor_mz: float | str | None = TARGET
    precursor_charge: int | str | None = TARGET
    filter_contains: str | None = TARGET
    filter_excludes: str | None = TARGET
    role: str = ""

    def __post_init__(self):
        for name in ("precursor_mz", "precursor_charge"):
            if isinstance(getattr(self, name), str) and getattr(self, name) != TARGET:
                raise ValueError(f"{name} must be a number, None or {TARGET!r}")
        object.__setattr__(self, "role", check_role(self.role))
        if self.fixed and self.time_offset:
            raise ValueError("time_offset is for kinetics runs (every scan its own time): a run "
                             "with a time or a role is one spectrum at that time, so leave "
                             "time_offset out")

    @property
    def fixed(self) -> bool:
        """Whether the whole file is one spectrum (a time point or a control file: ``time`` or
        ``role`` given), as opposed to a kinetics run where every scan has its own time."""
        return self.time is not None or bool(self.role)

    @property
    def spectrum_time(self) -> float:
        """The time of the file's spectrum when it is :attr:`fixed`: ``time``, or NaN for a
        control file without one."""
        return float(self.time) if self.time is not None else float("nan")

    def conditions(self, target: MzmlTarget) -> dict:
        """The scan conditions of ``target`` in this file (this run's where it sets them)."""
        return {name: getattr(target, name) if getattr(self, name) == TARGET
                else getattr(self, name) for name in SCAN_CONDITIONS}

    def to_dict(self) -> dict:
        out = {"path": str(self.path), "sample": self.sample, "rep": int(self.rep),
               **({"usable_from": float(self.usable_from)} if self.usable_from is not None
                  else {}),
               "time": None if self.time is None else float(self.time),
               "time_offset": float(self.time_offset),
               **({"role": self.role} if self.role else {})}
        out.update({name: getattr(self, name) for name in SCAN_CONDITIONS
                    if getattr(self, name) != TARGET})  # only those set, as older records
        return out

    @classmethod
    def from_dict(cls, data: Mapping) -> MzmlRun:
        return cls(**_known(cls, data, "run"))


@dataclass(frozen=True)
class MzmlTarget:
    """What to extract: ``entry`` (peptide, charge, modification with the ion type, range) and
    which scans hold it: ``ms_level`` (1 for peptides and the intact protein, 2 for fragments),
    ``activation`` (for example ``ETD``), the precursor (``precursor_mz`` within the config's
    tolerance, ``precursor_charge``), the filter string (``filter_contains``,
    ``filter_excludes``) and ``rt_window`` (seconds; for a run with a fixed time the scans summed
    are those inside it). ``activation`` and the precursor are those of the last stage (the one
    that made the scan). For fragments, ``parent_mz`` is the m/z range of the parent ion (the
    peptide isolated from the full scan; see :meth:`ScanTable.select`), which ties the
    fragment's scans to its own parent when a file holds several precursors, and
    ``preactivation`` the activation before the last stage (``'HCD'`` for an MS3 scan that heats
    the precursor with HCD before ETD; ``'none'`` for none). ``parent_precursor``, the m/z the
    parent was isolated at (a peptide table's ``precursor_mz`` column: a targeted method), takes
    the place of ``parent_mz`` when given: the scans are those whose parent m/z is within the
    config's ``precursor_mz_tol`` of it."""

    entry: PeptideEntry
    ms_level: int = 1
    activation: str | None = None
    precursor_mz: float | None = None
    precursor_charge: int | None = None
    rt_window: tuple[float, float] | None = None
    filter_contains: str | None = None
    filter_excludes: str | None = None
    parent_mz: tuple[float, float] | None = None
    preactivation: str | None = None
    parent_precursor: float | None = None

    def __post_init__(self):
        if self.parent_precursor is not None:
            object.__setattr__(self, "parent_precursor", float(self.parent_precursor))
        if self.parent_mz is not None:
            lo, hi = (float(x) for x in self.parent_mz)
            if not lo <= hi:
                raise ValueError(f"parent_mz must be a range (low, high), got {self.parent_mz}")
            object.__setattr__(self, "parent_mz", (lo, hi))

    def to_dict(self) -> dict:
        out = {f.name: getattr(self, f.name) for f in fields(self)}
        e = self.entry
        out["entry"] = e.to_dict()
        out["rt_window"] = None if self.rt_window is None else list(self.rt_window)
        for name in ("parent_mz", "preactivation", "parent_precursor"):  # only when set
            if out[name] is None:
                del out[name]
        if self.parent_mz is not None:
            out["parent_mz"] = list(self.parent_mz)
        return out

    @classmethod
    def from_dict(cls, data: Mapping) -> MzmlTarget:
        values = _known(cls, data, "target")
        values["entry"] = PeptideEntry.from_dict(values["entry"])
        if values.get("rt_window") is not None:
            values["rt_window"] = tuple(float(x) for x in values["rt_window"])
        if values.get("parent_mz") is not None:
            values["parent_mz"] = tuple(float(x) for x in values["parent_mz"])
        return cls(**values)


@dataclass(frozen=True)
class MzmlConfig:
    """How scans become spectra (the ``[input.scans]`` table). Times are in seconds of scan time
    (the acquisition clock, before a run's ``time_offset``; see :class:`MzmlRun`, whose
    ``usable_from`` sets a start per file).

    - ``group``: for a run without a fixed time, ``'each'`` (one spectrum per scan), ``'every'``
      (``every`` consecutive selected scans summed) or ``'windows'`` (the scans inside each of
      the ``windows``, ``[start, end]`` pairs, summed). A run with a fixed time sums all its
      scans.
    - ``min_time``: in every run without a fixed time, leave out the scans before it; None: none.
      (The ``min_time`` of ``[analysis.fragments]`` is on the exchange clock.)
    - ``max_spectra``: the most spectra per target in such a run, spread over log time; None: all.
    - ``mz_margin``: the m/z kept on either side of a target's predicted bins.
    - ``sum_ppm``: centroided peaks closer than this (ppm) are merged when summed.
    - ``gap_factor``: in profile scans, a point spacing this many times both neighbours' is a
      stretch the instrument left out (it stays zero when summed).
    - ``precursor_tol`` (m/z): the tolerance matching a scan's precursor to a target's.
    - ``precursor_mz_tol`` (m/z): the tolerance matching a scan's parent m/z to a peptide
      table row's ``precursor_mz`` (a targeted method's isolation m/z).
    - ``find_peak``: in a run with a fixed time (an LC-MS time point or control), find each
      peptide's elution peak near its ``rt`` (the peptide table's column) and sum the scans of
      that peak only (:func:`find_peaks`; PLAN Next steps 10, HISTORY 164-165). Each run is
      searched at its own offset from the table's times, measured on its clear peaks (with a
      guard), and in files with ion mobility bins the peak is chosen on the trace in the ion's
      drift range, measured first around ``rt`` (HISTORY 427, 429). A peptide with its own
      ``rt_start``, ``rt_end`` keeps them; fragments keep their windows. Every peptide needs
      one or the other.
    - ``find_fragment_peak``: in a run with a fixed time, find each fragment channel's elution
      peak (a parent's fragments read from the same scans: one precursor, condition and MS
      level) on the trace of its whole ladder, near the parent's ``rt`` (else the middle of its
      window), and sum that peak's scans (:func:`find_fragment_peaks`; PLAN Next steps 25).
      The search covers the fragment's window (the parent's ``rt_start``, ``rt_end``) and
      ``peak_search`` either side of ``rt``. A fragment of a run's own peptide-table row (the
      ``run`` column) keeps that row's window. A found span that reaches the first or last scan
      the instrument recorded for the channel marks its spectrum ``elution_cut``.
    - ``fragment_peak_width``: as ``peak_width``, for the fragment channels. Wider by default
      (1.0): in reduced profile data the scans beside the peak add no noise, and on a targeted
      dataset half widths (0.5) kept a median 77 % of a fragment's signal, whole ones 97 %, with
      the uptake rising more cleanly (PLAN Next steps 25).
    - ``scan_cut``: record, for every spectrum of a file (MS1 peptides and fragment ions
      alike), the noise each of its scans recorded and each scan's share of the signal (a
      fragment's from its channel's whole ladder, as ``find_fragment_peak``; an MS1 peptide's
      from the trace of its own predicted peaks), so that the fit passes its prediction
      through the instrument's per-scan cut (reduced profile scans: the weak peaks of each scan
      deleted; PLAN Next steps 24). Such spectra are fitted at K = 1 only. Needs the noise the
      scans recorded: Thermo raw files, or mzML files converted from them with
      ThermoRawFileParser's ``-N``. ``'auto'`` (the default) does so for the files whose
      profile scans are reduced (:func:`profile_record`) and that record their scans' noise (a
      reduced file without it is named in the warning, its spectra fitted without allowing for
      the cut); ``True`` for every file, refusing one that records no noise; ``False`` never. A
      record written before the setting reads as ``False``; one written before 2026-11-25
      recorded fragment spectra alone (the file's ``scan_cut`` entry then covers all its
      spectra, which a run fits again).
    - ``peak_search`` (s): how far either side of ``rt`` (moved by the run's own offset, at
      most this far) the peak is looked for; a find_peak target's drift range is measured over
      half of it.
    - ``peak_smoothing`` (s): the chromatogram's running mean; None: half the run's typical peak
      width at half maximum, measured on its 50 tallest chromatograms (at least 3 scans).
    - ``peak_width``: the window is the apex +- this many widths at half maximum (ended at the
      valleys either side).
    - ``find_retention_time``: with ``find_peak``, look in the undeuterated controls for where
      the exact m/z of a series elutes when the m/z check flags it ``off_mz``, cannot assess it,
      or it has no undeuterated spectrum (:mod:`hxex.io.retention_search`): ``'suggest'``
      records what was found (``retention_suggestions.csv``), ``'automatic'`` also reads a series
      found clearly elsewhere at the time found (flagged ``rt_found``), ``'off'`` does not look.
    - ``rt_search_ppm``: how far (ppm) a peak top may sit from the calibrated prediction; None:
      1.25 times the m/z check's limit for the injection.
    - ``rt_search_tolerance`` (s): how far apart the undeuterated injections may put a peak;
      None: the larger of the run's typical peak width and the 99th percentile of the
      injections' disagreement over the series the m/z check passes.
    - ``drift_gate``: for scans written with their ion mobility bins, ``'auto'`` sums each
      peptide's scans over its own drift range, measured on its undeuterated controls
      (:mod:`hxex.io.drift_gate`; a peptide table's ``drift_start``, ``drift_end`` columns, ms,
      take its place); ``False`` sums every drift time. Files without drift times read the same
      either way. A record written before the setting reads as ``False`` (its spectra were
      summed over every drift time).
    - ``mz_calibration``: ``'auto'`` measures each file's m/z offset from its own MS1 peptide
      spectra (the median of the picker's offsets, :func:`file_offsets`) and divides those
      spectra's m/z by it, so every file is picked on the composition's m/z; ``False`` reads the
      m/z as the file gives it. Fragment ions are not calibrated. A record written before the
      setting reads as ``False``.
    """

    group: str = "each"
    every: int = 1
    windows: tuple[tuple[float, float], ...] = ()
    min_time: float | None = None
    max_spectra: int | None = None
    mz_margin: float = 2.0
    sum_ppm: float = 10.0
    gap_factor: float = 3.0
    precursor_tol: float = 1.0
    precursor_mz_tol: float = 0.01
    find_peak: bool = False
    find_fragment_peak: bool = False
    fragment_peak_width: float = 1.0
    scan_cut: str | bool = "auto"
    peak_search: float = 30.0
    peak_smoothing: float | None = None
    peak_width: float = 0.5
    find_retention_time: str = "suggest"
    rt_search_ppm: float | None = None
    rt_search_tolerance: float | None = None
    drift_gate: str | bool = "auto"
    mz_calibration: str | bool = "auto"

    def __post_init__(self):
        from .retention_search import MODES

        for name in ("drift_gate", "mz_calibration"):
            value = getattr(self, name)
            if not (value is False or value == "auto"):
                raise ValueError(f"{name} must be \"auto\" or false, not {value!r}")
        if not (self.scan_cut is True or self.scan_cut is False or self.scan_cut == "auto"):
            raise ValueError(f"scan_cut must be \"auto\", true or false, not {self.scan_cut!r}")

        if self.find_retention_time not in MODES:
            raise ValueError(f"find_retention_time must be one of {', '.join(MODES)}")
        if self.find_retention_time == "automatic" and not self.find_peak:
            raise ValueError("find_retention_time = 'automatic' needs find_peak (the elution "
                             "peaks are found near each peptide's rt)")
        for name in ("rt_search_ppm", "rt_search_tolerance"):
            value = getattr(self, name)
            if value is not None and (isinstance(value, bool) or not value > 0):
                raise ValueError(f"{name} must be positive (or unset: measured)")
        if self.peak_search <= 0 or self.peak_width <= 0 or self.fragment_peak_width <= 0 or (
                self.peak_smoothing is not None and self.peak_smoothing <= 0):
            raise ValueError("need peak_search > 0, peak_width > 0, fragment_peak_width > 0 and "
                             "peak_smoothing > 0 (or unset)")
        if self.group not in ("each", "every", "windows"):
            raise ValueError("group must be 'each', 'every' or 'windows'")
        if self.every < 1:
            raise ValueError("every must be at least 1")
        object.__setattr__(self, "windows", tuple((float(a), float(b)) for a, b in self.windows))
        if self.group == "windows" and not self.windows:
            raise ValueError("group='windows' needs windows")
        if any(b < a for a, b in self.windows):
            raise ValueError("a window must end after it starts")
        if self.max_spectra is not None and self.max_spectra < 2:
            raise ValueError("max_spectra must be at least 2")
        if (self.mz_margin < 0 or self.sum_ppm <= 0 or self.gap_factor <= 1
                or self.precursor_tol < 0 or self.precursor_mz_tol < 0):
            raise ValueError("need mz_margin >= 0, sum_ppm > 0, gap_factor > 1, "
                             "precursor_tol >= 0 and precursor_mz_tol >= 0")

    def to_dict(self) -> dict:
        out = asdict(self)
        out["windows"] = [list(w) for w in self.windows]
        return out

    @classmethod
    def from_dict(cls, data: Mapping) -> MzmlConfig:
        values = _known(cls, data, "mzML setting")
        values["windows"] = tuple(tuple(w) for w in values.get("windows", ()))
        values.setdefault("drift_gate", False)  # recorded before it: every drift time summed
        values.setdefault("mz_calibration", False)  # recorded before it: m/z as the files gave it
        values.setdefault("scan_cut", False)  # recorded before it: nothing fitted through a cut
        return cls(**values)


def _known(cls, data: Mapping, what: str) -> dict:
    unknown = set(data) - {f.name for f in fields(cls)}
    if unknown:
        raise ValueError(f"unknown {what} field(s): {', '.join(sorted(unknown))}")
    return dict(data)


def _groups(times: np.ndarray, config: MzmlConfig) -> list[np.ndarray]:
    """Positions (into the selected scans, in time order) of the scans of each spectrum."""
    n = len(times)
    if config.group == "each":
        return [np.array([i]) for i in range(n)]
    if config.group == "every":
        return [np.arange(i, min(i + config.every, n)) for i in range(0, n, config.every)]
    out = []
    for a, b in config.windows:
        inside = np.flatnonzero((times >= a) & (times <= b))
        if len(inside):
            out.append(inside)
    return out


def _sample_log(times: np.ndarray, n: int) -> np.ndarray:
    """Positions of at most ``n`` of the sorted ``times``, spaced evenly in log(time - first),
    always including the first and the last."""
    if len(times) <= n:
        return np.arange(len(times))
    rel = times - times[0]
    if not rel[-1] > 0:  # one time for every scan: nothing to space, so spread the positions
        return np.unique(np.linspace(0, len(times) - 1, n).round().astype(np.int64))
    step = np.median(np.diff(times)) if len(times) > 1 else 1.0
    goal = np.concatenate([[0.0], np.geomspace(max(step, 1e-9), rel[-1], n - 1)])
    picks = sorted({int(np.argmin(np.abs(rel - g))) for g in goal} | {0, len(times) - 1})
    return np.array(picks[:n] if len(picks) > n else picks, dtype=np.int64)


def _target_window(target: MzmlTarget, picker: PickerConfig, registry, margin: float,
                   plans: dict | None = None):
    """The m/z a target's scans are cut to: its predicted bins plus ``margin`` either side.
    ``plans``: the bin plans already made, by ion (kept for the next target)."""
    e = target.entry
    key = (e.peptide, e.charge, e.modification)
    plan = None if plans is None else plans.get(key)
    if plan is None:
        plan = plan_bins(e.peptide, e.charge, modification=e.modification, config=picker,
                         registry=registry)
        if plans is not None:
            plans[key] = plan
    return float(plan.pred_mz.min()) - margin, float(plan.pred_mz.max()) + margin


def stored_window_excess(source: Mapping, picker: PickerConfig,
                         registry: chem.ModificationRegistry) -> list[str]:
    """The targets (labels) whose bins under ``picker`` reach beyond the m/z their stored
    spectra were cut to (``source``: a record of :func:`read_mzml` or the Thermo reader with
    ``windows``; empty for other records): points outside that cut cannot be recovered from
    stored spectra, so a rerun with a wider picker must read the files again."""
    if source.get("reader") not in SCAN_READERS or "windows" not in source:
        return []
    margin = float(source.get("config", {}).get("mz_margin", MzmlConfig().mz_margin))
    out = []
    for t, (lo, hi) in zip(source["targets"], source["windows"], strict=True):
        target = MzmlTarget.from_dict(t)
        need_lo, need_hi = _target_window(target, picker, registry, margin)
        if need_lo < lo - 1e-9 or need_hi > hi + 1e-9:
            out.append(target_label(target))
    return out


def target_label(t: MzmlTarget) -> str:
    """The target in spectrum ids: the entry, then (for fragments) how the scans were chosen,
    for example ``1-5-RDKVQ-z1-ion_type:c@ETD-pz3``, or ``...-ms3-pre:HCD@ETD-pz3`` for MS3 scans
    with HCD before ETD (the parent's m/z range is not part of it: the entry names the parent)."""
    e = t.entry
    mod = f"-{e.modification.replace(' ', '_')}" if e.modification else ""
    scans = "".join([
        f"-ms{t.ms_level}" if t.ms_level > 2 else "",
        f"-pre:{t.preactivation}" if t.preactivation is not None else "",
        f"@{t.activation}" if t.activation else "",
        f"-p{t.precursor_mz:g}" if t.precursor_mz is not None else "",
        f"-pz{t.precursor_charge}" if t.precursor_charge is not None else "",
    ])
    condition = dict(e.extra).get("condition")
    return f"{e.peptide_range}-{e.peptide}-z{e.charge}{mod}{scans}" + (
        f"-{condition.replace(' ', '_')}" if condition else "")


PATH_MODES = ("path", "relative", "name")


def _recorded_path(path: Path, data_root: Path | None, mode: str) -> str:
    if mode == "name":
        return path.name
    if mode == "relative":
        try:
            return path.resolve().relative_to(data_root.resolve()).as_posix()
        except ValueError:
            raise ValueError(f"{path} is not inside the data root {data_root}") from None
    return str(path)


def read_mzml(
    runs: Sequence[MzmlRun],
    targets: Sequence[MzmlTarget],
    *,
    project: str,
    config: MzmlConfig = MzmlConfig(),  # noqa: B008
    picker: PickerConfig = DEFAULT_PICKER_CONFIG,
    registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS,
    data_root: str | Path | None = None,
    record_paths: str = "path",
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    elution_windows: Sequence | None = None,
    workers: int | None = None,
    again: tuple | None = None,
    converted: Mapping | None = None,
) -> SpectrumSet:
    """Raw spectra of every target in its runs (see the module docstring for the two layouts):
    a target whose entry names a sample is read from the runs of that sample only, one with an
    empty sample from every run (:func:`target_applies`); its spectra take the run's sample.

    Each run is read once, keeping only the points inside the targets' m/z windows (the
    predicted bins of ``picker`` plus ``config.mz_margin``); a file several runs list (a
    control file shared by the samples of a pooled project) is opened and its scans decoded
    once for all of them, with the same spectra as reading it for each. A series
    (``data_id``) is a sample and a target; replicate runs of a sample share it. A target with
    no matching scan in a run is skipped with a warning. ``spectrum_id`` is
    ``PROJECT:SAMPLE/FILE/TARGET/scan<i>`` (or ``scans<first>-<last>`` for a sum), where
    ``TARGET`` names the entry and, when given, the activation and the precursor
    (``@ETD-pz3``).

    The spectra's ``source`` records the arguments (runs, targets, ``config``, ``picker``,
    ``registry`` and ``project``), so that :func:`read_mzml_source` repeats the read, the target
    of every series (``series``: ``data_id`` to sample and target position; see
    :func:`mzml_series_targets`), which ties each result to its precursor and activation, and
    the identity of every file (``files``, see :func:`file_identity`), checked when the read is
    repeated.

    A relative run path is taken relative to ``data_root`` (when given). ``record_paths`` says
    how run paths are recorded: ``'path'`` as given, ``'relative'`` relative to ``data_root``
    (every file must be inside it), ``'name'`` the file name only (nothing about where the data
    lives, for results to be shared; the read is repeated with ``directory``).

    ``elution_windows`` (:class:`hxex.io.elution_windows.ElutionWindow`, the ``[input]
    rt_elution_windows`` table) gives a peptide (every ion of it: its charge states, and its
    fragments when it is a parent) or one ion its own retention window in one file (and an ion
    its drift range): those spectra sum the scans inside it, without find_peak or
    find_fragment_peak, and stay in their series. The rows used are recorded
    (``elution_windows``); a row that names no peptide or ion read from its file is warned
    about.

    ``workers``: how many processes read files at once (None: up to
    :data:`hxex.io._parallel.MAX_READ_WORKERS` when the files are large enough to be worth it;
    1: this process only). The spectra are the same whatever it is. ``again`` (stored spectra
    of this read, the names of the files to read again): only those files are read, the other
    runs' spectra taken from the stored ones, with the spectra and record of a full read
    (:func:`hxex.stored_read.stored_or_again`; a full read where that cannot be, logged).

    ``converted`` (a Waters ``.raw`` folder's resolved path to its mzML,
    :func:`hxex.io.msconvert.convert`): such a run is read from its mzML, and keeps its own
    path in the record and its own name in the spectrum ids; a ``.raw`` folder without one is
    refused (see :mod:`hxex.io.msconvert`).
    """
    opened, recorded = _run_paths(runs, data_root, record_paths)
    opened = _converted_paths(opened, converted)
    return _read_runs(_MZML, runs, opened, recorded, None, record_paths, targets,
                      project=project, config=config, picker=picker, registry=registry,
                      progress=progress, cancel=cancel, elution_windows=elution_windows,
                      workers=workers, again=again)


# the record's mark that targets are tied to runs by their entry's sample (reads recorded
# without it read every target from every run, and are repeated so)
SAMPLES_TIE = "samples_tie_targets"


def target_applies(target: MzmlTarget, run: MzmlRun, tie: bool = True) -> bool:
    """Whether ``target`` is read from ``run``: its entry names no sample, or the run's (always,
    when ``tie`` is False: a read recorded before targets were tied to samples); and its entry's
    ``run`` column, when given, names this run's file, while an entry without one is not read
    from the runs its peptide has a row of their own for (``not_runs``,
    :func:`hxex.config.scan_peptides`)."""
    if not (not tie or not target.entry.sample or target.entry.sample == run.sample):
        return False
    extra = dict(target.entry.extra)
    name = run_name(run)
    own = str(extra.get("run", "") or "").strip()
    if own:
        return own == name
    return name not in str(extra.get("not_runs", "") or "").split(";")


def run_name(run: MzmlRun) -> str:
    """The name a peptide table's ``run`` column gives a run by: its file name (of a path
    recorded on any system: a Windows path read on POSIX still ends in its file name)."""
    return _run_file_name(run.path)


def _converted_paths(opened: Sequence[Path], converted: Mapping | None) -> list[Path]:
    """``opened`` with each Waters ``.raw`` folder replaced by its converted mzML."""
    from .msconvert import THERMO_REFUSED, is_thermo_raw, is_waters_raw

    found = {Path(k).resolve(): Path(v) for k, v in (converted or {}).items()}
    out = []
    for p in opened:
        if is_thermo_raw(p):
            raise MzmlError(f"run {p} {THERMO_REFUSED}")
        if is_waters_raw(p):
            if p.resolve() not in found:
                raise MzmlError(f"run {p} is a Waters .raw folder: it is read after conversion "
                                "with msConvert (hxex run does it; see [input] msconvert)")
            p = found[p.resolve()]
        out.append(p)
    return out


def _run_paths(runs: Sequence[MzmlRun], data_root, record_paths: str):
    """The paths to open and the paths to record of ``runs`` (see :func:`read_mzml`)."""
    if record_paths not in PATH_MODES:
        raise ValueError(f"record_paths must be one of {', '.join(PATH_MODES)}")
    if record_paths == "relative" and data_root is None:
        raise ValueError("record_paths='relative' needs a data_root")
    root = None if data_root is None else Path(data_root)
    opened = [Path(r.path) if root is None else root / r.path for r in runs]
    recorded = [_recorded_path(p, root, record_paths) for p in opened]
    files_of: dict[str, set] = {}
    for p, name in zip(opened, recorded, strict=True):
        files_of.setdefault(name, set()).add(p.resolve())
    if clash := sorted(name for name, paths in files_of.items() if len(paths) > 1):
        raise ValueError(f"record_paths = {record_paths!r} records only the file name, and "
                         f"several files are named {', '.join(clash)}: a repeated read could "
                         "not tell them apart; record the path (\"path\" or \"relative\") or "
                         "rename the files")
    return opened, recorded


@dataclass(frozen=True)
class _ScanFormat:
    """A format of scan files read with runs and targets: the ``reader`` name recorded in the
    spectra's source, ``what`` (for messages), ``open`` (path -> a context manager with
    ``path``, ``scans()`` and ``read_scans()``, as :class:`MzmlFile`), the ``error`` raised, and
    ``extra`` (open file -> more for the record, called for the first file). ``spec`` (module,
    function name, arguments): how a process of a pool makes the format again, to read files in
    parallel (:mod:`hxex.io._parallel`); None: files are read in this process only."""

    reader: str
    what: str
    open: object
    error: type
    extra: object = None
    spec: tuple | None = None


def _mzml_format() -> _ScanFormat:
    return _MZML


_MZML = _ScanFormat("mzml", "an mzML", MzmlFile, MzmlError, spec=(__name__, "_mzml_format", ()))


def _format_from(spec: tuple) -> _ScanFormat:
    """The format a :attr:`_ScanFormat.spec` names (in a process of a pool)."""
    import importlib

    module, name, args = spec
    return getattr(importlib.import_module(module), name)(*args)


class _SharedFile:
    """An open scan file read for several runs (a control file listed by several samples of a
    pooled project): the scans read with the read's target windows are decoded once and kept
    for the file's other runs (by position and ``drift``), and ``memo`` keeps what is computed
    from the file's scans alone. Everything else is the file's own (``path``, ``scans()``,
    ``scan()`` and the rest). The scans returned are those asked for, as the file returns them:
    the same scan decoded twice is the same, so a run reads what it read on its own."""

    def __init__(self, f, windows):
        self._file = f
        self._windows = windows
        self._scans: dict[bool, dict[int, Scan]] = {}
        self.memo: dict = {}

    def __getattr__(self, name):
        return getattr(self._file, name)

    def read_scans(self, indices, mz_windows=None, drift: bool = False) -> dict[int, Scan]:
        if mz_windows is not self._windows:  # another read (the retention search): its own
            return self._file.read_scans(indices, mz_windows, drift=drift)
        kept = self._scans.setdefault(bool(drift), {})
        wanted = sorted({int(i) for i in indices})
        missing = [i for i in wanted if i not in kept]
        if missing:
            kept.update(self._file.read_scans(missing, mz_windows, drift=drift))
        return {i: kept[i] for i in wanted}


def _same_file(numbers: Sequence[int], opened: Sequence[Path]) -> list[list[int]]:
    """The run positions ``numbers`` grouped by the file they read (``opened``: the path of
    each run), each group in the order of ``numbers`` and the groups in the order of their
    first run."""
    groups: dict[Path, list[int]] = {}
    for n in numbers:
        groups.setdefault(Path(opened[n]), []).append(n)
    return list(groups.values())


# the readers whose spectra carry runs, targets and series (:func:`read_mzml` and
# :func:`hxex.io.read_thermo`)
SCAN_READERS = ("mzml", "thermo")


@dataclass
class _GroupRead:
    """What one file gives for its runs (:func:`_read_group`): per run position, its spectra
    before their series are numbered and its peak width (``made``); the file's record
    (instrument, profile scans, whether its spectra are fitted through the per-scan cut,
    whether it is reduced without recorded noise; None when only some targets were read
    again); the format's ``extra`` for the record when asked for; per run, what find_peak's
    search did (``aligned``); and the spectra whose fragment peak the acquisition cut."""

    made: dict = field(default_factory=dict)
    record: tuple | None = None
    extra: dict | None = None
    aligned: dict = field(default_factory=dict)
    elution_cut: set = field(default_factory=set)
    # the per-scan cut's readings of the file's undeuterated spectra, by scan type
    # (:mod:`hxex.io.cut_response`: bands and the number of spectra)
    response: dict = field(default_factory=dict)
    offsets: dict = field(default_factory=dict)  # the m/z calibration's, by spectrum


def _read_group(f, members, runs, member_targets, windows, common, *, only=None,
                scan_cuts=None, extra=None, each=None, calibrate=None) -> _GroupRead:
    """The spectra of the runs ``members`` (positions; ``runs`` and ``member_targets`` theirs),
    which all read the open file ``f`` (a :class:`_SharedFile` made with ``windows``):
    :func:`_run_spectra` of each, in order, with ``common`` (its keyword arguments shared by
    every run). With ``only`` (per run, the target positions read again) the file's record is
    not taken and each run's scan cut is ``scan_cuts``'s; else the record is taken first.
    ``extra``: the format's, called on the file. ``each(n, stage)``: called before
    (``'start'``) and after (``'done'``) each run. ``calibrate`` (the read's targets, with
    ``mz_calibration = "auto"``): each MS1 peptide spectrum's m/z offset is measured as the
    file is read (:func:`_spectrum_offset`, for :func:`file_offsets`)."""
    config = common["config"]
    out = _GroupRead()
    if extra is not None:
        out.extra = extra(f)
    cut = None
    profile = profile_record(f)  # a reduced file's spectra take their scans' recorded noise
    if only is None:
        instrument = instrument_record(f)
        cut, unrecorded = config.scan_cut is True, False
        if config.scan_cut == "auto" and (profile or {}).get("reduced"):
            cut = records_noise(f)
            unrecorded = not cut
        out.record = (instrument, profile, cut, unrecorded)
    for n, run, targets in zip(members, runs, member_targets, strict=True):
        if each is not None:
            each(n, "start")
        alignment = {} if only is None and config.find_peak else None
        out.made[n] = _run_spectra(
            f, run, targets, windows, only=None if only is None else only[n],
            scan_cut=cut if only is None else scan_cuts[n], memo=f.memo, alignment=alignment,
            response=out.response if only is None and cut else None,
            reduced=bool((profile or {}).get("reduced")),
            elution_cut=out.elution_cut if config.find_fragment_peak else None, **common)
        if alignment is not None:
            out.aligned[n] = alignment
        if calibrate is not None:
            picker, registry = common["picker"], common["registry"]
            plans: dict[tuple, object] = {}
            measured: dict[tuple, float | None] = {}
            for key, _, mine in out.made[n][0]:
                if _gated_kind(calibrate[key[1]]):
                    for make in mine:
                        spectrum = make(data_id=-1)
                        out.offsets[_offset_key(spectrum)] = _spectrum_offset(
                            spectrum, picker, registry, plans, measured)
        if each is not None:
            each(n, "done")
    return out


def _read_group_task(task) -> _GroupRead:
    """:func:`_read_group` in a process of a pool: ``task`` is the format's spec, the file's
    path, and the arguments (with ``want_extra``: whether to call the format's ``extra``)."""
    spec, path, args, kwargs = task
    fmt = _format_from(spec)
    want = kwargs.pop("want_extra")
    with fmt.open(path) as opened_file:
        return _read_group(_SharedFile(opened_file, args[3]), *args,
                           extra=fmt.extra if want else None, **kwargs)


def _search_group_task(task) -> tuple[_GroupRead, dict]:
    """:func:`_read_group_task` for undeuterated controls that the retention search
    (``find_retention_time = "suggest"``) looks at, followed by the search of the file while it
    is open: each run's spectra numbered on their own, as the search takes them; returns what
    the file gave and, per run position, what the search found (``task``: the read task and
    the search)."""
    spec, path, args, kwargs, search = task
    fmt = _format_from(spec)
    want = kwargs.pop("want_extra")
    with fmt.open(path) as opened_file:
        got = _read_group(_SharedFile(opened_file, args[3]), *args,
                          extra=fmt.extra if want else None, **kwargs)
        members, member_runs = args[0], args[1]
        controls = []
        for n, run in zip(members, member_runs, strict=True):
            own: list = []
            _number_series(got.made[n][0], {}, own)
            controls.append((run, own, got.made[n][1]))
        found = search.search_file(opened_file, controls)
    return got, dict(zip(members, found, strict=True))


def _drift_group(f, members, runs, member_targets, windows, gated, kwargs, each=None) -> dict:
    """:func:`_drift_found` of each undeuterated control ``members`` (positions; ``runs`` and
    ``member_targets`` theirs) in the open file ``f`` (a :class:`_SharedFile` made with
    ``windows``), in order; ``each(n)`` is called before each."""
    out = {}
    for n, run, targets in zip(members, runs, member_targets, strict=True):
        if each is not None:
            each(n)
        out[n] = _drift_found(f, run, targets, windows, gated, **kwargs)
    return out


def _stored_spectrum(stored: SpectrumSet, i: int, data_id: int) -> Spectrum:
    """Spectrum ``i`` of the stored spectra ``stored`` as the read made it, in series
    ``data_id`` (:meth:`SpectrumSet.from_spectra` gives back what it took)."""
    a, b = int(stored.offsets[i]), int(stored.offsets[i + 1])
    halves = stored.halves(i)
    entry = PeptideEntry(str(stored.file[i]), str(stored.sample[i]), str(stored.peptide[i]),
                         str(stored.peptide_range[i]), int(stored.start_seq[i]),
                         int(stored.end_seq[i]), int(stored.charge[i]),
                         str(stored.modification[i]))
    return Spectrum(
        stored.mz[a:b], stored.intensity[a:b], entry, float(stored.time[i]),
        int(stored.rep[i]), data_id=data_id, label=str(stored.label[i]),
        spectrum_id=str(stored.spectrum_id[i]), rt=float(stored.rt[i]),
        resolving_power=float(stored.resolving_power[i]),
        resolving_power_mz=float(stored.resolving_power_mz[i]), role=str(stored.role[i]),
        rt_start=float(stored.rt_start[i]), rt_end=float(stored.rt_end[i]),
        drift_start=float(stored.drift_start[i]), drift_end=float(stored.drift_end[i]),
        mz_calibration_ppm=float(stored.mz_calibration_ppm[i]), scans=stored.scans[i],
        intensity_odd=None if halves is None else halves[0],
        intensity_even=None if halves is None else halves[1],
        n_scans=int(stored.n_scans[i]), recorded_noise=float(stored.recorded_noise[i]))


def _stored_runs(stored: SpectrumSet, runs, opened, keep) -> dict | None:
    """Per run position in ``keep``: the spectra the stored ``stored`` hold for it, as
    :func:`_run_spectra` makes them (``(series key, unclear, makers)`` in the order read, each
    maker giving the spectrum in the series it is called with), and the run's peak width (NaN:
    not needed again). None when the stored spectra cannot be told apart by run (a spectrum
    whose sample and file name no run or two runs give) or a series holds no spectrum (its
    place in the numbering is not known)."""
    source = stored.source or {}
    series_of = {int(r["data_id"]): (str(r["sample"]), int(r["target"]))
                 for r in source.get("series") or ()}
    if set(series_of) != {int(d) for d in np.unique(stored.data_id)}:
        return None
    unclear = set(unclear_series(source.get("drift_gate")))
    by_sample: dict[str, list[int]] = {}
    for n, run in enumerate(runs):
        by_sample.setdefault(run.sample, []).append(n)
    owner = np.full(len(stored), -1)
    for i, sid in enumerate(stored.spectrum_id):
        local = split_spectrum_id(str(sid))[1]
        sample = str(stored.sample[i])
        found = [n for n in by_sample.get(sample, ())
                 if local.startswith(f"{sample}/{run_name(runs[n])}/")]
        if len(found) != 1:
            return None
        owner[i] = found[0]
    out: dict[int, tuple[list, float]] = {}
    for n in keep:
        made: list = []
        for i in np.flatnonzero(owner == n):
            d = int(stored.data_id[i])
            maker = partial(_stored_spectrum, stored, int(i))  # called with data_id=
            if made and made[-1][0] == series_of[d]:
                made[-1][2].append(maker)
            else:
                made.append((series_of[d], d in unclear, [maker]))
        out[n] = (made, float("nan"))
    return out


def _kept_part(again: tuple, runs, opened, recorded, search, gates, config
               ) -> tuple[dict | None, dict]:
    """For a read of only some files (:func:`_read_runs`' ``again``: the stored spectra and the
    names of the files to read again): the stored runs kept (:func:`_stored_runs`; None: every
    file is read, logged with the reason) and the stored read record."""
    stored, names = again
    source = dict(stored.source or {})
    reading = [n for n in range(len(runs))
               if Path(opened[n]).name in names or Path(recorded[n]).name in names]
    why = None
    needed = ("runs", "files", "series", "instruments", "profile") + (
        ("mz_calibration",) if config.mz_calibration == "auto" else ())
    if not reading:
        why = "none of the files named is read by a run"
    elif any(k not in source for k in needed) or any(
            len(source[k]) != len(runs) for k in ("runs", "files", "instruments", "profile")):
        why = "the stored record does not say what each file gave"
    elif search is not None and search.mode == "automatic":
        why = 'find_retention_time = "automatic" decides from every undeuterated control'
    elif search is not None and any(search.reads(runs[n]) for n in reading):
        why = "find_retention_time searches an undeuterated control read again"
    elif (gates is None) != ("drift_gate" not in source):
        why = "the drift ranges were not found the same way"
    elif gates is not None and json.dumps(drift_record(gates, ())["ranges"], sort_keys=True) != (
            json.dumps(source["drift_gate"].get("ranges"), sort_keys=True)):  # NaN as text
        why = "the drift ranges measured again differ from the stored ones"
    if why is None:
        kept = _stored_runs(stored, runs, opened,
                            [n for n in range(len(runs)) if n not in reading])
        if kept is None:
            why = "the stored spectra cannot be told apart by file"
    if why is not None:
        log.info("reading every file: %s", why)
        return None, source
    shown = sorted({Path(recorded[n]).name for n in reading})
    log.info("reading again %d of %d files (%s%s); the other files' spectra are those stored",
             len(set(map(str, (opened[n] for n in reading)))), len(set(map(str, opened))),
             ", ".join(shown[:4]), ", ..." if len(shown) > 4 else "")
    return kept, source


def _drift_group_task(task) -> dict:
    """:func:`_drift_group` in a process of a pool (``task``: the format's spec, the file's
    path, and the arguments)."""
    spec, path, args = task
    with _format_from(spec).open(path) as opened_file:
        return _drift_group(_SharedFile(opened_file, args[3]), *args)


def _read_runs(
    fmt: _ScanFormat,
    runs: Sequence[MzmlRun],
    opened: Sequence[Path],
    recorded: Sequence[str],
    identities: Sequence[dict] | None,
    record_paths: str,
    targets: Sequence[MzmlTarget],
    *,
    project: str,
    config: MzmlConfig,
    picker: PickerConfig,
    registry: chem.ModificationRegistry,
    progress: ProgressHook | None,
    cancel: CancelHook | None,
    tie: bool = True,
    elution_windows: Sequence | None = None,
    workers: int | None = None,
    again: tuple | None = None,
) -> SpectrumSet:
    """:func:`read_mzml` (or another format's read) with the files to open (``opened``), the
    paths to record, and the file identities when they are already known (else they are
    computed). ``tie``: targets are read from their sample's runs only (:func:`target_applies`).
    ``workers``: the processes that read files at once (:func:`hxex.io._parallel.read_workers`;
    None: as many as are worth it, 1: this process only); the spectra are the same.
    ``again`` (stored spectra of this read, the names of the files to read again; PLAN Next
    steps 39): only those files are read, every other run's spectra taken from the stored ones,
    and the series numbered over every run as a full read numbers them, so the spectra and the
    record are a full read's. A full read is made instead (logged) when a file read again is an
    undeuterated control searched by ``find_retention_time``, the search is "automatic", the
    drift ranges measured again differ from the stored ones, or the stored spectra cannot be
    told apart by run."""
    qualify_spectrum_id(project, "")
    if not runs or not targets:
        raise ValueError(f"read_{fmt.reader} needs at least one run and one target")
    try:
        number_replicates(runs)  # two replicates of one sample and point with one rep
    except ValueError as exc:
        raise fmt.error(str(exc)) from None
    window_plans: dict[tuple, object] = {}
    windows = [_target_window(t, picker, registry, config.mz_margin, window_plans)
               for t in targets]
    series: dict[tuple[str, int], int] = {}  # (sample, series target) -> data_id
    joins = series_targets(targets, runs, tie)
    per_run: list[list[Spectrum]] = [[] for _ in runs]
    extra: dict = {}
    instruments: list = [None] * len(runs)  # per file: the instrument, where it quotes its R
    profiles: list = [None] * len(runs)  # per file: its profile scans reduced or not
    cut_by_run: dict[int, bool] = {}  # per file: its fragments fitted through the per-scan cut
    no_noise: list[str] = []  # reduced files that record no noise (scan_cut "auto")
    common = dict(project=project, config=config, tie=tie, picker=picker, registry=registry,
                  joins=joins)
    from .retention_search import RetentionSearch, with_rt

    # the runs' targets with their windows from the rt_elution_windows table (and, once the
    # retention search has run, its found times): the drift ranges below are measured on them
    moved: dict[tuple[str, int], float] = {}
    edited = by_key(elution_windows)  # (sample, file, peptide, ion) -> an ion's own window
    edited_peptides = by_peptide(elution_windows)  # (sample, file, peptide) -> all its ions'
    used: set[tuple] = set()

    def targets_of(run):
        out = [with_rt(t, moved[(run.sample, i)]) if (run.sample, i) in moved else t
               for i, t in enumerate(targets)]
        if (edited or edited_peptides) and run.fixed:
            name = run_name(run)
            for i, t in enumerate(out):
                if not target_applies(t, run, tie):
                    continue
                window, drift, rows = window_for(target_label(t), peptide_label(t.entry),
                                                 run.sample, name, edited, edited_peptides)
                if rows:
                    out[i] = _with_elution_window(t, window, drift)
                    used.update(w.key for w in rows)
        return out

    # drift ranges (drift_gate): measured on the undeuterated controls before anything is read,
    # when the files have ion mobility bins
    gates = None
    if config.drift_gate == "auto" and fmt.reader == "mzml" and any(
            MzmlFile(p).ion_mobility for p in dict.fromkeys(opened)):
        gates, gate_notes = _drift_profiles(fmt, runs, opened, targets, windows, config=config,
                                            tie=tie, picker=picker, registry=registry,
                                            cancel=cancel, targets_of=targets_of,
                                            workers=workers)
    unclear: set[int] = set()
    unclear_of = None  # the set the series without a clear drift range are added to
    if gates is not None:
        common.update(gates=gates)
        unclear_of = unclear
    elution_cut: set[str] = set()  # the spectra whose fragment peak the acquisition cut
    # the m/z calibration's offsets, measured as each file is read (file_offsets)
    calibrate = list(targets) if config.mz_calibration == "auto" else None
    known_offsets: dict[tuple, float | None] = {}
    # finding retention times from the exact m/z (find_retention_time): the undeuterated
    # controls are read first and searched while they are open, wherever the project lists
    # them; "automatic" then reads the other runs' series found elsewhere at their found time
    # and numbers the series in that order, "suggest" numbers them in the runs' order (the
    # numbers of a read without the search)
    search = RetentionSearch.start(config, picker, registry, targets, runs, tie)
    automatic = search is not None and search.mode == "automatic"
    order = list(range(len(runs)))
    if search is not None:
        order.sort(key=lambda n: not search.reads(runs[n]))
    def by_target():
        """The series by (sample, target position), whichever row of its peptide a target is."""
        return {(sample, i): series[(sample, joins.get((sample, i), i))]
                for sample in {r.sample for r in runs} for i in range(len(targets))
                if (sample, joins.get((sample, i), i)) in series}

    def decide():
        undeut = [s for n, run in enumerate(runs) if search.reads(run) for s in per_run[n]]
        return search.decide(undeut, by_target())

    def read(numbers, only=None, kept=None, files=None, searched=None):
        """Per run in ``numbers``: its spectra before their series are numbered, and its peak
        width (:func:`_run_spectra`). Each file is opened once and its scans decoded once for
        all of its runs (:class:`_SharedFile`: a control file listed by several samples). With
        ``only`` (per run, the target positions read again) nothing else is taken; else each
        file's record (instrument, profile scans, scan cut) is taken for each of its runs.
        ``kept`` (an ExitStack): the files are left open in it (their scans not kept), each
        in ``files`` under the position of every run that reads it. Files are read in
        parallel (``workers``) when nothing is kept open and every target is read.
        ``searched`` (a dict): the undeuterated controls are read in parallel and each file
        searched by the retention search ("suggest") in its process, what it found added to
        ``searched`` by run position; returns None when they cannot be (one process): the caller
        then reads them with ``kept``."""
        nonlocal done
        out = {}
        groups = _same_file(numbers, opened)
        member_targets = [[targets_of(runs[n]) for n in members] for members in groups]
        scan_cuts = (None if only is None
                     else {n: cut_by_run.get(n, config.scan_cut is True) for n in numbers})

        def take(members, got):
            nonlocal extra
            if got.extra is not None and not extra:
                extra = got.extra
            if got.record is not None:
                instrument, profile, cut, unrecorded = got.record
                for n in members:
                    instruments[n], profiles[n], cut_by_run[n] = instrument, profile, cut
                    if unrecorded:
                        no_noise_runs.add(n)
            out.update(got.made)
            aligned.update(got.aligned)
            elution_cut.update(got.elution_cut)
            known_offsets.update(got.offsets)
            for kind, item in got.response.items():
                mine = response_bands.setdefault(kind, {"bands": new_bands(), "n_spectra": 0})
                mine["bands"] += item["bands"]
                mine["n_spectra"] += item["n_spectra"]

        def each(n, stage):
            nonlocal done
            if stage == "start":
                check_cancel(cancel)
            elif only is None:
                done += 1
                report(progress, done, len(runs))

        n_workers = (1 if kept is not None or only is not None else
                     read_workers([opened[m[0]] for m in groups], workers, fmt.spec is not None))
        if searched is not None and n_workers <= 1:
            return None
        if searched is not None:
            def got_searched(i, result):
                nonlocal done
                take(groups[i], result[0])
                searched.update(result[1])
                done += len(groups[i])
                report(progress, done, len(runs))

            map_tasks(_search_group_task, [
                (fmt.spec, opened[members[0]],
                 (members, [runs[n] for n in members], member_targets[i], windows, common),
                 dict(want_extra=fmt.extra is not None and not extra and i == 0,
                      calibrate=calibrate), search)
                for i, members in enumerate(groups)], n_workers, got_searched, cancel)
            return out
        if n_workers > 1:
            def got(i, result):
                nonlocal done
                take(groups[i], result)
                done += len(groups[i])
                report(progress, done, len(runs))

            map_tasks(_read_group_task, [
                (fmt.spec, opened[members[0]],
                 (members, [runs[n] for n in members], member_targets[i], windows, common),
                 dict(want_extra=fmt.extra is not None and not extra and i == 0,
                      calibrate=calibrate))
                for i, members in enumerate(groups)], n_workers, got, cancel)
            return out
        for i, members in enumerate(groups):
            with ExitStack() as group:
                opened_file = (kept or group).enter_context(fmt.open(opened[members[0]]))
                if files is not None:
                    files.update(dict.fromkeys(members, opened_file))
                take(members, _read_group(
                    _SharedFile(opened_file, windows), members, [runs[n] for n in members],
                    member_targets[i], windows, common, only=only, scan_cuts=scan_cuts,
                    extra=(fmt.extra if fmt.extra is not None and not extra and only is None
                           else None), each=each, calibrate=calibrate))
        return out

    aligned: dict[int, dict] = {}  # per run: what find_peak's search did (find_peaks)
    response_bands: dict[str, dict] = {}  # the per-scan cut's readings, by scan type

    def number(numbers, made):
        """Number the series of the runs ``numbers`` in this order (the order a run-by-run
        read numbers them in)."""
        for n in numbers:
            _number_series(made[n][0], series, per_run[n], unclear_of)
            if n in no_noise_runs:
                no_noise.append(Path(recorded[n]).name)

    def search_controls(numbers, made, files, spectra_of):
        """The retention search over the undeuterated controls ``numbers`` (all searched; their
        files still open, ``files``; their numbered spectra, ``spectra_of``), each file's scans
        read once for all of its runs; what each run found kept in run order."""
        found = {}
        for members in _same_file(numbers, opened):
            found.update(zip(members, search.search_file(
                files[members[0]], [(runs[n], spectra_of[n], made[n][1]) for n in members],
                cancel), strict=True))
        search.files.extend(found[n] for n in numbers if found[n] is not None)

    def reread(found):
        """Read the undeuterated controls' series in ``found`` again at their found time."""
        of_data = {d: key for key, d in series.items()}
        mine_of = {}
        for n, run in enumerate(runs):
            mine = {i for (sample, i) in found if sample == run.sample
                    and target_applies(targets[i], run, tie)}
            if search.reads(run) and mine:
                mine_of[n] = mine
        made = read(list(mine_of), only=mine_of)
        for n, mine in mine_of.items():
            run = runs[n]
            joined = {joins.get((run.sample, i), i) for i in mine}
            again: list[Spectrum] = []
            _number_series(made[n][0], series, again, unclear_of)
            per_run[n] = [s for s in per_run[n]
                          if of_data.get(int(s.data_id), (None, -1))[1] not in joined
                          or of_data[int(s.data_id)][0] != run.sample] + again

    # the searched undeuterated controls first, then the others: each part read file by
    # file; "automatic" numbers each part's series in its run order before the next part,
    # "suggest" all series in the runs' order once everything is read (the search only needs
    # the controls' spectra grouped by series, so it takes them numbered on their own)
    done = 0
    no_noise_runs: set[int] = set()
    kept_runs, stored_source = None, {}
    if again is not None:
        kept_runs, stored_source = _kept_part(again, runs, opened, recorded, search, gates,
                                              config)
    if kept_runs is not None:
        # only the files read again; the other runs as the stored spectra hold them
        for n in kept_runs:
            targets_of(runs[n])  # the elution-window rows they use
            instruments[n] = stored_source["instruments"][n]
            profiles[n] = stored_source["profile"][n]
            cut = stored_source.get("scan_cut") or {}
            cut_by_run[n] = Path(recorded[n]).name in (cut.get("files") or ())
            if Path(recorded[n]).name in (cut.get("no_noise") or ()):
                no_noise_runs.add(n)
            if config.find_peak:
                aligned[n] = ((stored_source.get("find_peak") or {}).get("runs") or {})[n]
        made = read([n for n in range(len(runs)) if n not in kept_runs])
        made.update(kept_runs)
        number(range(len(runs)), made)
        report(progress, len(runs), len(runs))
        kept_ids = {s.spectrum_id for n in kept_runs for s in per_run[n]}
        elution_cut.update(i for i in ((stored_source.get("fragment_peaks") or {})
                                       .get("elution_cut") or ()) if i in kept_ids)
    else:
        first = 0 if search is None else sum(map(search.reads, runs))
        found_by_run: dict[int, object] = {}
        # "suggest": each control file read and searched in its own process, when they are
        # read in parallel (each run's spectra numbered on their own either way)
        made = (read(order[:first], searched=found_by_run)
                if search is not None and not automatic and first else None)
        if made is not None:
            search.files.extend(found_by_run[n] for n in order[:first]
                                if found_by_run[n] is not None)
        else:
            with ExitStack() as kept:
                files: dict[int, object] = {}  # the searched controls' files, open until
                made = read(order[:first], kept=kept, files=files)  # searched
                if search is None or automatic:
                    number(order[:first], made)
                    spectra_of = per_run
                else:
                    spectra_of = {n: [] for n in order[:first]}
                    for n in order[:first]:
                        _number_series(made[n][0], {}, spectra_of[n])
                if search is not None:
                    search_controls(order[:first], made, files, spectra_of)
        if automatic:
            moved = decide()
            if moved:
                reread(moved)
        rest = read(order[first:])
        if search is None or automatic:
            number(order[first:], rest)
        else:
            made.update(rest)
            number(range(len(runs)), made)
            decide()
    table_rows = [*edited.values(), *edited_peptides.values()]
    unused = [w for w in table_rows if w.key not in used]
    if unused:
        w = unused[0]
        log.warning("rt_elution_windows: %d row(s) name no peptide or ion read from their file "
                    "(a run with a time; the sample, file, and peptide or ion as the spectrum "
                    "ids name them), for example %s in %s (%s): not used", len(unused), w.name,
                    w.file, w.sample)
    calibration = None
    if config.mz_calibration == "auto":
        if kept_runs is None:
            calibration = file_offsets(per_run, targets, series, picker=picker,
                                       registry=registry, known=known_offsets)
        else:  # the stored spectra were calibrated when they were read
            read_again = [n for n in range(len(runs)) if n not in kept_runs]
            found = dict(zip(read_again, file_offsets(
                [per_run[n] for n in read_again], targets, series, picker=picker,
                registry=registry, known=known_offsets), strict=True))
            stored_calibration = stored_source.get("mz_calibration") or []
            calibration = [found[n] if n in found else (
                float("nan") if stored_calibration[n]["offset_ppm"] is None
                else float(stored_calibration[n]["offset_ppm"]),
                int(stored_calibration[n]["n_spectra"])) for n in range(len(runs))]
        _calibration_text(calibration, recorded, picker)
    spectra = [s for part in per_run for s in part]
    responses = _cut_responses(response_bands, spectra, stored_source.get("cut_response")
                               if kept_runs is not None else None)
    if responses:
        spectra = [_with_response(s, responses) for s in spectra]
    origin = [n for n, part in enumerate(per_run) for _ in part]  # the run of each spectrum
    elution_cut &= {s.spectrum_id for s in spectra}  # a reread replaces a spectrum
    if not spectra:
        raise fmt.error("no spectra: no scan matched any target in any run")
    _check_unique_ids(fmt, spectra, origin, runs, opened)
    if kept_runs is not None:  # the stored identities of the files not read again
        identities = [stored_source["files"][n] if n in kept_runs else file_identity(p)
                      for n, p in enumerate(opened)]
        if fmt.extra is not None and not extra:
            extra = {k: stored_source[k] for k in ("thermo_reader",) if k in stored_source}
    source = {
        "reader": fmt.reader,
        "project": project,
        "runs": [replace(r, path=p).to_dict() for r, p in zip(runs, recorded, strict=True)],
        "record_paths": record_paths,
        "files": list(identities) if identities is not None else [
            file_identity(p) for p in opened],
        "targets": [t.to_dict() for t in targets],
        "windows": [list(w) for w in windows],  # the m/z each target's scans were cut to
        # the rt_elution_windows rows used (a peptide's or one ion's window in one file)
        "elution_windows": [w.to_dict() for w in table_rows if w.key in used],
        "config": config.to_dict(),
        "picker": picker.to_dict(),
        "registry": registry.to_dict(),
        "series": [{"data_id": d, "sample": sample, "target": t_i}
                   for (sample, t_i), d in sorted(series.items(), key=lambda kv: kv[1])],
        "instruments": instruments,
        "profile": profiles,
        "scan_cut": {"files": [Path(recorded[n]).name for n in sorted(cut_by_run)
                               if cut_by_run[n]], "no_noise": no_noise},
        "cut_response": [r.to_dict() for r in responses.values()],
        **({SAMPLES_TIE: True} if tie else {}),
        **extra,
    }
    if text := reduced_profile_text(profiles, cut=source["scan_cut"], setting=config.scan_cut):
        log.warning("%s", text)
    if kept_runs is not None and "retention_search" in stored_source:
        source["retention_search"] = stored_source["retention_search"]  # the controls' own
    elif search is not None and search.record is not None:
        found = by_target()
        for row in search.record["series"]:  # a series first read at its found time
            if row["data_id"] is None:
                row["data_id"] = found.get((row["sample"], row["target"]))
        source["retention_search"] = search.record
    if config.find_fragment_peak:
        source["fragment_peaks"] = {"elution_cut": sorted(elution_cut)}
        if elution_cut:
            log.warning("%d fragment spectra have an elution peak that reaches the first or "
                        "last scan the instrument recorded for their precursor (the "
                        "acquisition cut it): flagged elution_cut", len(elution_cut))
    if config.find_peak:
        # per run, in the order of "runs": where find_peak searched (None: no peak searched)
        source["find_peak"] = {"runs": [aligned.get(n) or None for n in range(len(runs))]}
        searched = [a for a in aligned.values() if a]
        unaligned = sum(a["offset_s"] is None for a in searched)
        if unaligned:
            log.warning("find_peak: %d of %d runs have fewer than %d clear peaks and are searched "
                        "at the peptide table's times only (no offset of their own)",
                        unaligned, len(searched), MIN_ANCHORS)
    if calibration is not None:
        source["mz_calibration"] = [  # per run, in the order of "runs"
            {"offset_ppm": None if not np.isfinite(o) else round(o, 3), "n_spectra": n}
            for o, n in calibration]
    if gates is not None:
        source["drift_gate"] = drift_record(gates, unclear, gate_notes["position"],
                                            gate_notes["offsets"])
        if unclear:
            log.warning("%d series read from scans with ion mobility bins have no clear drift "
                        "range (no undeuterated control with signal, a second drift peak, or "
                        "another drift peak on the ion's m/z): "
                        "flagged drift_unclear", len(unclear))
    # as stored (tuples become lists), so a record read back from a file compares equal
    return SpectrumSet.from_spectra(spectra, source=json.loads(json.dumps(source)))


# the fields of a peptide-table row that say which runs it is read from and when, not what is
# read: a run's own row (the run column) and the general row it overrides differ in these only
RUN_ROW_FIELDS = ("run", "not_runs", "rt", "rt_start", "rt_end", "drift_start", "drift_end")


def series_targets(targets: Sequence[MzmlTarget], runs: Sequence[MzmlRun], tie: bool = True
                   ) -> dict[tuple[str, int], int]:
    """Per (sample, target position), the position of the target whose series the target's
    spectra join, where that is another target: a peptide's rows of its own for some runs (the
    peptide table's ``run`` column, :func:`hxex.config.scan_peptides`) and its general row are
    one series in each sample, so that its runs stay replicates of one series with one set of
    controls whichever row each run was read by. The series is recorded under the general row
    when the sample reads one, else under the first own row. Rows are the same peptide when
    their peptide, range, charge and modification and the scans they select (MS level,
    activation, precursor, filters; not the retention window a row sets, nor the table's other
    columns; a fragment's own fields, its ion, parent and condition, count); targets without
    such rows are their own series."""
    names: dict[str, set[str]] = {}  # run file name -> the samples of its runs
    for r in runs:
        names.setdefault(run_name(r), set()).add(r.sample)
    every = {r.sample for r in runs}
    first: dict[tuple, int] = {}
    out: dict[tuple[str, int], int] = {}
    rows = [(i, t, dict(t.entry.extra)) for i, t in enumerate(targets)]
    rows = [(i, t, e) for i, t, e in rows if "run" in e or "not_runs" in e]
    # general rows first, so that a sample reading one records its series under it
    for i, t, extra in sorted(rows, key=lambda row: bool(str(row[2].get("run") or "").strip())):
        own = str(extra.get("run") or "").strip()
        samples = names.get(own, set()) if own else every
        if tie and t.entry.sample:
            samples = samples & {t.entry.sample}
        e = t.entry
        # a peptide is its peptide, range, charge and modification (as the table checks them):
        # its other columns (a note, a per-run value) do not make another series; a fragment
        # keeps the fields it was made with (ion, parent, condition)
        made = ({k: v for k, v in sorted(extra.items()) if k not in RUN_ROW_FIELDS}
                if "fragment" in extra else {})
        key = (e.peptide, e.start_seq, e.end_seq, e.charge, e.modification,
               json.dumps({**t.to_dict(), "rt_window": None,  # the row's rt_start, rt_end
                           "entry": made}, sort_keys=True, default=str))
        for sample in sorted(samples):
            joined = first.setdefault((sample, key), i)
            if joined != i:
                out[(sample, i)] = joined
    return out


def _run_point(run: MzmlRun) -> str:
    """The point a run's spectra are measured at, for numbering its replicates: its time (or
    control role), or ``kinetics`` for a run whose scans have their own times."""
    if not run.fixed:
        return "kinetics"
    return str(time_point([run.spectrum_time], [run.role or ""])[0])


def _point_text(run: MzmlRun) -> str:
    if not run.fixed:
        return "a time course"
    if run.time is not None:
        return f"time {format_time(run.time)}"
    return f"the {run.role} control"


def number_replicates(runs: Sequence[MzmlRun], given: Sequence[bool] | None = None
                      ) -> list[MzmlRun]:
    """``runs`` with the replicates of each sample at each point told apart: the runs whose
    ``rep`` is not ``given`` are numbered 1, 2, ... in the order listed among the runs of their
    sample at their point (the same time, the same control role, or the kinetics runs of the
    sample), skipping the numbers given to the others (logged where several are numbered).
    Raises ValueError when two runs of one sample at one time or control role have the same
    ``rep``; kinetics runs may share one (a time course split over files). ``given`` None:
    every rep is as given (the Python interface). Raises ValueError when one file is listed
    twice for one sample: its spectra would be replicates of one injection (one file in two
    samples is allowed, as one injection of two proteins with a peptide table tying each
    peptide to its sample)."""
    listed: set[tuple[str, str]] = set()
    for run in runs:
        key = (run.sample, os.path.normcase(os.path.normpath(str(run.path))))
        if key in listed:
            raise ValueError(
                f"{run.path} is listed twice for sample {run.sample}: each file is one run, "
                "and two listings of one file would make replicates of one injection. List it "
                "once")
        listed.add(key)
    given = [True] * len(runs) if given is None else list(given)
    groups: dict[tuple[str, str], list[int]] = {}
    for n, run in enumerate(runs):
        groups.setdefault((run.sample, _run_point(run)), []).append(n)
    out = list(runs)
    for (sample, point), members in groups.items():
        taken = {out[n].rep for n in members if given[n]}
        free = (k for k in range(1, len(members) + len(taken) + 1) if k not in taken)
        numbered = [n for n in members if not given[n]]
        for n in numbered:
            out[n] = replace(out[n], rep=next(free))
        if len(numbered) > 1 or (numbered and taken):
            log.info("sample %s, %s: replicates numbered in the order listed (%s)", sample,
                     _point_text(out[members[0]]),
                     ", ".join(f"rep {out[n].rep} {_run_file_name(out[n].path)}"
                               for n in members))
        if point == "kinetics":
            continue
        seen: dict[int, int] = {}
        for n in members:
            if out[n].rep in seen:
                first = out[seen[out[n].rep]]
                raise ValueError(
                    f"{first.path} and {out[n].path} are both rep {out[n].rep} of sample "
                    f"{sample} at {_point_text(out[n])}: give each replicate its own rep (or "
                    "leave rep out, and the runs are numbered in the order listed)")
            seen[out[n].rep] = n
    return out


def _check_unique_ids(fmt: _ScanFormat, spectra, origin, runs, opened) -> None:
    """Raise the format's error when two spectra got the same id: the ids name the sample, the
    file name, the target and the scans, so two runs with one sample and file name (replicates
    in sibling directories) clash, as do time windows that select the same scans twice."""
    first: dict[str, int] = {}
    clashes: dict[str, set[int]] = {}
    for s, n in zip(spectra, origin, strict=True):
        if s.spectrum_id in first:
            clashes.setdefault(s.spectrum_id, {first[s.spectrum_id]}).add(n)
        else:
            first[s.spectrum_id] = n
    if not clashes:
        return
    involved = sorted({n for ns in clashes.values() for n in ns})
    named = ", ".join(f"run {n} ({runs[n].sample}, rep {runs[n].rep}, {opened[n]})"
                      for n in involved)
    example = next(iter(clashes))
    if len(involved) == 1:
        why = ("the same scans are selected more than once (time windows that overlap, or two "
               "targets with the same entry and scan conditions)")
    else:
        why = ("the runs have the same sample and file name; give the files distinct names "
               "or the runs distinct samples")
    raise fmt.error(f"{len(clashes)} spectrum id(s) are not unique, for example {example!r} "
                    f"from {named}: {why}")


def _run_file_name(path: str | Path) -> str:
    """The file name of a recorded run path, whichever system recorded it (a Windows path
    read on POSIX still ends in its file name)."""
    text = str(path)
    return PureWindowsPath(text).name if "\\" in text else Path(text).name


def kinetics_spectra(source: Mapping | None, spectrum_id: Sequence[str]) -> np.ndarray:
    """Whether each spectrum (by ``spectrum_id``) came from a kinetics run, one without a fixed
    ``time`` (each scan its own time), by the read record ``source`` of :func:`read_mzml` or
    :func:`~hxex.io.read_thermo`. All False without a record or for other readers."""
    out = np.zeros(len(spectrum_id), dtype=bool)
    if not source or source.get("reader") not in ("mzml", "thermo"):
        return out
    runs = list(source.get("runs", ()))
    files = list(source.get("files") or [])
    files += [None] * (len(runs) - len(files))
    prefixes = tuple(
        f"{r['sample']}/{(known or {}).get('name') or _run_file_name(r['path'])}/"
        for r, known in zip(runs, files, strict=True)
        if r.get("time") is None and not r.get("role"))
    if not prefixes:
        return out
    for i, sid in enumerate(spectrum_id):
        out[i] = split_spectrum_id(str(sid))[1].startswith(prefixes)
    return out


def scan_spectrum_keys(source: Mapping | None, spectrum_id: Sequence[str]
                       ) -> tuple[np.ndarray, np.ndarray]:
    """The scan file each spectrum (by ``spectrum_id``) was summed from and its target's label,
    by the read record ``source`` of :func:`read_mzml` or :func:`~hxex.io.read_thermo` (the
    file's name, as the record's ``files`` name it: one name per file whatever runs read it;
    the label as :func:`target_label` gives it); both ``''`` for every spectrum without a record
    or of another reader. The noise stage fits one curve per file, and a kinetics run's from
    the consecutive scans of one target (:func:`hxex.noise.file_noise`)."""
    files = np.full(len(spectrum_id), "", dtype=object)
    targets = np.full(len(spectrum_id), "", dtype=object)
    if not source or source.get("reader") not in SCAN_READERS:
        return files.astype(str), targets.astype(str)
    runs = list(source.get("runs", ()))
    known_files = list(source.get("files") or [])
    known_files += [None] * (len(runs) - len(known_files))
    prefixes = {}
    for r, known in zip(runs, known_files, strict=True):
        name = (known or {}).get("name") or _run_file_name(r["path"])
        prefixes[f"{r['sample']}/{name}/"] = name
    for i, sid in enumerate(spectrum_id):
        local = split_spectrum_id(str(sid))[1]
        for prefix, name in prefixes.items():
            if local.startswith(prefix):
                files[i] = name
                targets[i] = local[len(prefix):].rsplit("/", 1)[0]
                break
    return files.astype(str), targets.astype(str)


def scan_file_names(source: Mapping | None, spectrum_id: Sequence[str]) -> np.ndarray:
    """The scan file each spectrum was summed from (:func:`scan_spectrum_keys`)."""
    return scan_spectrum_keys(source, spectrum_id)[0]


def reduced_files(source: Mapping | None) -> set[str]:
    """The names of the scan files whose profile scans are reduced (:func:`profile_record`),
    by the read record ``source``; empty without a record."""
    if not source or source.get("reader") not in SCAN_READERS:
        return set()
    runs = list(source.get("runs", ()))
    files = list(source.get("files") or [])
    files += [None] * (len(runs) - len(files))
    profiles = list(source.get("profile") or [])
    profiles += [None] * (len(runs) - len(profiles))
    return {(known or {}).get("name") or _run_file_name(r["path"])
            for r, known, p in zip(runs, files, profiles, strict=True) if (p or {}).get("reduced")}


def target_scans(table: ScanTable, run: MzmlRun, target: MzmlTarget,
                 config: MzmlConfig, unstated: list | None = None) -> np.ndarray:
    """Positions (in ``table``, one file's scans) of the scans of ``target`` in ``run``, as
    :func:`read_mzml` chooses them: the MS level and the scan conditions (the run's where it sets
    them), within the retention window for a run with a fixed time, or from ``config.min_time``
    otherwise, and from the run's ``usable_from`` (all on the acquisition clock: scan times).
    A run whose scans of the target's MS level lack a scan time is refused (every run: a
    kinetics run takes the scan times as its exchange times, and a run with a fixed time would
    drop or keep such scans by its retention window without saying so). ``unstated`` (a list)
    collects the label of a target that found no scan only because every scan it would take
    does not state its precursor charge."""
    if run.fixed:
        time_range = target.rt_window
    else:
        time_range = None if config.min_time is None else (config.min_time, np.inf)
    if run.usable_from is not None:
        lo, hi = time_range if time_range is not None else (-np.inf, np.inf)
        time_range = (max(lo, run.usable_from), hi)
    untimed = (table.ms_level == target.ms_level) & np.isnan(table.time)
    if untimed.any():  # a file that records no time for a scan: never passed over
        raise MzmlError(f"{run.path}: {int(untimed.sum())} MS{target.ms_level} scans have no "
                        "scan start time; every scan needs one (a run without a time takes "
                        "each scan's time as its exchange time, and retention windows select "
                        "scans by it)")
    conditions = run.conditions(target)
    rows = table.select(ms_level=target.ms_level, precursor_tol=config.precursor_tol,
                        time_range=time_range, parent_mz=target.parent_mz,
                        preactivation=target.preactivation,
                        parent_precursor=target.parent_precursor,
                        parent_tol=config.precursor_mz_tol, **conditions)
    if (unstated is not None and not len(rows) and target.ms_level >= 2
            and conditions["precursor_charge"] is not None):
        any_charge = table.select(ms_level=target.ms_level, precursor_tol=config.precursor_tol,
                                  time_range=time_range, parent_mz=target.parent_mz,
                                  preactivation=target.preactivation,
                                  parent_precursor=target.parent_precursor,
                                  parent_tol=config.precursor_mz_tol,
                                  **{**conditions, "precursor_charge": None})
        if len(any_charge) and (table.precursor_charge[any_charge] == 0).all():
            unstated.append(target_label(target))
    if target.ms_level > 2 and (target.parent_mz is not None or target.preactivation is not None
                                or target.parent_precursor is not None):
        unknown = (table.ms_level == target.ms_level) & (table.preactivation == "?")
        if unknown.any():
            log.warning("%d MS%d scans do not state their earlier stages and are left out of %s",
                        int(unknown.sum()), target.ms_level, target_label(target))
    return rows


def unmatched_precursors(table: ScanTable, targets, applies, found) -> list[str]:
    """The peptide table rows with a ``precursor_mz`` (their fragment targets' ``parent_precursor``)
    none of whose fragment targets in this run (``applies``) finds a scan (``found``): the method
    did not isolate that m/z in this file (or not inside the row's retention window), or the
    value is not the isolation m/z the scan headers record (the monoisotopic m/z given in its
    place, for example). Empty for a file without MS2 or higher scans (nothing to match)."""
    if not (table.ms_level >= 2).any():
        return []
    rows: dict[tuple, bool] = {}
    for t, a, f in zip(targets, applies, found, strict=True):
        if a and t.parent_precursor is not None:
            e = dict(t.entry.extra)
            key = (e.get("parent_range"), e.get("parent_peptide"), e.get("parent_charge"),
                   t.parent_precursor)
            rows[key] = rows.get(key, False) or bool(f)
    return [f"{r} {p} {z}+ (precursor_mz {mz:.4f})" for (r, p, z, mz), f in rows.items()
            if not f]


UNMATCHED_TEXT = ("no fragment condition finds a scan isolated at the precursor_mz of "
                  "{n} peptide table row(s): {rows} (not isolated in this file, or not inside "
                  "the row's retention window; the column takes the isolation m/z the scan "
                  "headers record, not the monoisotopic m/z)")


def _plans(table: ScanTable, run: MzmlRun, targets, config: MzmlConfig, tie: bool = True):
    """Whether each target applies to the run, and the scans of each of its spectra: per
    target ``(order, groups)`` (positions in ``table`` by scan time, and the groups of them
    that make one spectrum each) or None (not this run's, or no scans), from the scan table
    alone."""
    applies = [target_applies(t, run, tie) for t in targets]
    unstated: list[str] = []
    chosen = [target_scans(table, run, t, config, unstated) if a else None
              for t, a in zip(targets, applies, strict=True)]
    if unstated:
        log.warning("%s: %d target(s) (%s) find no scan because the scans they would take do "
                    "not state their precursor charge while the target asks for one; "
                    "precursor_charge = false (for the run or the fragments) accepts scans of "
                    "any charge", run.path, len(unstated),
                    ", ".join(unstated[:3]) + (", ..." if len(unstated) > 3 else ""))
    if run.fixed and run.usable_from is not None:
        cut = [target_label(t) for t, a in zip(targets, applies, strict=True)
               if a and t.rt_window is not None and t.rt_window[0] < run.usable_from]
        if cut:
            log.warning("%s: usable_from = %s cuts the retention window of %d target(s) (%s): "
                        "this run has a fixed time, so its scans before %s are left out of "
                        "their spectra", run.path, format_time(run.usable_from), len(cut),
                        ", ".join(cut[:3]) + (", ..." if len(cut) > 3 else ""),
                        format_time(run.usable_from))
    plans: list[tuple[np.ndarray, list[np.ndarray]] | None] = []
    for rows in chosen:
        if rows is None or not len(rows):
            plans.append(None)
            continue
        order = rows[np.argsort(table.time[rows], kind="stable")]
        groups = [np.arange(len(order))] if run.fixed else _groups(table.time[order], config)
        if not run.fixed and config.max_spectra is not None and len(groups) > 1:
            centre = np.array([table.time[order][g].mean() for g in groups])
            groups = [groups[i] for i in _sample_log(centre, config.max_spectra)]
        plans.append((order, groups))
    return applies, plans


def _scan_text(table: ScanTable, order: np.ndarray, group: np.ndarray) -> str:
    first, last = table.index[order[group[0]]], table.index[order[group[-1]]]
    return f"scan{first}" if len(group) == 1 else f"scans{first}-{last}"


def scan_index_rows(table: ScanTable, file_name: str, run: MzmlRun, targets, *,
                    project: str, config: MzmlConfig, tie: bool = True) -> list[dict]:
    """The spectra :func:`read_mzml` would make of one run's file, without reading any scan:
    one mapping per spectrum with the fields of :class:`hxex.exclusions.SpectrumIndex` (the
    same ids, times and labels as the read). With ``find_peak`` the peaks are not known before
    the scans are read: such a target is planned over its search range, so its scan numbers
    (in the ids) are those of the range, not of the peak."""
    planned = [_search_target(t, config) if config.find_peak and run.fixed and _finds_peak(t)
               else t for t in targets]
    if config.find_fragment_peak and run.fixed:
        rts = _parent_rts(targets)
        planned = [_fragment_search_target(t, config, rts) if _finds_fragment_peak(t) else p
                   for t, p in zip(targets, planned, strict=True)]
    _, plans = _plans(table, run, planned, config, tie)
    rows = []
    for target, plan in zip(targets, plans, strict=True):
        if plan is None:
            continue
        order, groups = plan
        entry = target.entry
        for g in groups:
            text = _scan_text(table, order, g)
            time = (run.spectrum_time if run.fixed
                    else float(np.mean(table.time[order[g]])) + run.time_offset)
            local = f"{run.sample}/{file_name}/{target_label(target)}/{text}"
            rows.append({"spectrum_id": qualify_spectrum_id(project, local),
                         "sample": run.sample, "start_seq": entry.start_seq,
                         "end_seq": entry.end_seq, "charge": entry.charge,
                         "time": float("nan") if time is None else float(time),
                         "role": run.role, "rep": run.rep, "label": f"{file_name} {text}",
                         "file": entry.file})
    return rows


def _run_scans(f, run: MzmlRun, targets, windows, *, config, tie: bool = True,
               picker: PickerConfig = DEFAULT_PICKER_CONFIG,
               registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS,
               only: set[int] | None = None, drift: bool = False, quiet: bool = False,
               cut: set[int] | None = None, memo: dict | None = None,
               gates: Mapping[tuple, DriftRange] | None = None, alignment: dict | None = None,
               drift_search: bool = False):
    """The scans of every target of this run (:func:`target_applies`; with ``only``, of the
    targets at these positions) in the open file ``f``: the scan table, whether each target's
    peak is found (``find_peak``), the plans (:func:`_plans`, narrowed to the peaks found), the
    scans read by index (``drift``: with their drift times, :attr:`Scan.binned`) and the run's
    typical peak width (s; NaN when not measured); None when no scan matches. ``quiet``: no
    warnings or log lines (a second look at the same file). With ``find_fragment_peak`` the
    fragment channels' plans are narrowed to their peaks too, and ``cut`` (a set) collects the
    targets whose peak the acquisition cut (:func:`find_fragment_peaks`). ``memo`` (a dict
    kept while the file's runs are read): what is computed from the file's scans alone (the
    peptides' chromatograms), for its other runs. ``gates`` and ``alignment``: passed to
    :func:`find_peaks`. ``drift_search``: the scans where find_peak's targets' drift ranges are
    measured (:func:`_drift_found`): ``rt`` +- :data:`DRIFT_SEARCH` ``peak_search``, no peak
    found first."""
    table = f.scans()
    # the targets whose peak is found (find_peak): planned over their search range first,
    # with room for the run's own offset (find_peaks)
    find = [bool(config.find_peak and run.fixed and _finds_peak(t)) for t in targets]
    half = (DRIFT_SEARCH if drift_search else SEARCH_PLAN) * config.peak_search
    planned = [_search_target(t, config, half) if fnd else t for t, fnd in zip(targets, find,
                                                                                 strict=True)]
    frag = [bool(config.find_fragment_peak and run.fixed and _finds_fragment_peak(t))
            for t in targets]
    if any(frag):
        rts = _parent_rts(targets)
        planned = [_fragment_search_target(t, config, rts) if fr else p
                   for t, p, fr in zip(targets, planned, frag, strict=True)]
    # the scans of every spectrum, per target, before anything is read (so that sampling a
    # large file reads only the scans it keeps)
    applies, plans = _plans(table, run, planned, config, tie)
    if only is not None:
        applies = [a and i in only for i, a in enumerate(applies)]
        plans = [p if i in only else None for i, p in enumerate(plans)]
    needed = {int(table.index[p[0][i]]) for p in plans if p is not None for g in p[1]
              for i in g}
    if not needed:
        if only is None and not quiet:
            log.warning("%s: no scan matches any target", f.path.name)
        return None
    missing = [target_label(t) for t, p, a in zip(targets, plans, applies, strict=True)
               if a and p is None]
    if missing and not quiet:
        # one line per file: in a targeted method each target has scans in some files only
        log.warning("%s: no scan for %d of %d targets, for example %s", f.path.name,
                    len(missing), sum(applies), missing[0])
        for label in missing:
            log.debug("%s: no scan for target %s", f.path.name, label)
    unmatched = unmatched_precursors(table, targets, applies, [p is not None for p in plans])
    if unmatched and not quiet:
        log.warning("%s: " + UNMATCHED_TEXT.format(
            n=len(unmatched), rows=", ".join(unmatched[:5])
            + (f", and {len(unmatched) - 5} more" if len(unmatched) > 5 else "")), f.path.name)
    by_index = (f.read_scans(sorted(needed), windows, drift=True) if drift
                else f.read_scans(sorted(needed), windows))
    width = float("nan")
    if any(find) and not drift_search:
        plans, width = find_peaks(f, table, run, targets, plans, find, by_index, config, picker,
                                  registry, quiet=quiet, memo=memo, gates=gates,
                                  alignment=alignment, windows=windows)
    if any(frag):
        plans, edges = find_fragment_peaks(f, table, run, targets, plans, frag, by_index, config,
                                           picker, registry, quiet=quiet)
        if cut is not None:
            cut.update(edges)
    return table, find, plans, by_index, width


def _run_spectra(f, run: MzmlRun, targets, windows, *, project, config,
                 tie: bool = True, picker: PickerConfig = DEFAULT_PICKER_CONFIG,
                 registry: chem.ModificationRegistry = chem.DEFAULT_MODIFICATIONS,
                 only: set[int] | None = None,
                 joins: Mapping[tuple[str, int], int] | None = None,
                 gates: Mapping[tuple, DriftRange] | None = None,
                 elution_cut: set[str] | None = None, scan_cut: bool = False,
                 response: dict | None = None,
                 memo: dict | None = None, alignment: dict | None = None,
                 reduced: bool = False) -> tuple[list, float]:
    """The spectra of every target of this run (:func:`target_applies`; with ``only``, those
    of the targets at these positions) in the open file ``f``, before their series are numbered
    (:func:`_number_series`): per target with spectra, ``(series key, unclear, spectra)``, the
    series key being the sample and the target (or the target it joins,
    :func:`series_targets`), ``unclear`` whether the series is to be flagged ``drift_unclear``,
    and each spectrum made by calling it with its ``data_id``. With ``gates`` (the drift ranges
    found, :mod:`hxex.io.drift_gate`; None: drift_gate off), a peptide's scans with ion
    mobility bins are summed over its drift range only, and the series without a clear one are
    to be flagged. The spectra whose found fragment peak the acquisition cut
    (``find_fragment_peak``) are added to ``elution_cut`` (spectrum ids). ``scan_cut``: record
    every spectrum's scans for the per-scan cut (decided per file, ``[input.scans]
    scan_cut``). ``memo``: the file's results kept for its other runs (:func:`_run_scans`).
    ``alignment``: filled with what find_peak's search did in this run (:func:`find_peaks`).
    ``reduced``: the file's profile scans are reduced (:func:`profile_record`), so each
    spectrum also takes the noise its scans recorded at its window, summed in quadrature
    (:attr:`~hxex.spectra.Spectrum.recorded_noise`; the floor of the file's noise curve, which the
    per-scan cut hides from the halves of the sum). Every spectrum summed from two or more
    scans carries the two halves of that sum (:func:`_summed`).
    Also returns the run's typical peak width (s) when find_peak measured it, else NaN."""
    cut: set[int] = set()
    scanned = _run_scans(f, run, targets, windows, config=config, tie=tie, picker=picker,
                         registry=registry, only=only, drift=gates is not None, cut=cut,
                         memo=memo, gates=gates, alignment=alignment)
    if scanned is None:
        return [], float("nan")
    table, find, plans, by_index, width = scanned
    traces = (_scan_records(f, table, targets, plans, by_index, windows, picker, registry)
              if scan_cut else {})
    noise_cache: dict[int, tuple] = {}
    response_plans: dict[tuple, tuple] = {}  # each ion's bins and envelope, for the readings
    parent_rt: dict[tuple, float] = {}  # a parent's retention time, for its fragments
    no_spectrum_type: set[Path] = set()  # files warned about scans without a spectrum type
    made: list[tuple[tuple[str, int], bool, list]] = []
    for t_i, (target, plan) in enumerate(zip(targets, plans, strict=True)):
        if plan is None:
            continue
        lo, hi = windows[t_i]
        key = (run.sample, (joins or {}).get((run.sample, t_i), t_i))
        mine: list = []
        unclear = False
        entry = replace(target.entry, sample=run.sample)
        gate = None if gates is None else _drift_gate(target, gates)
        order, groups = plan
        for g in groups:
            positions = tuple(int(table.index[order[i]]) for i in g)
            scans = [by_index[i] for i in positions]
            if response is not None and run.role == UNDEUT and t_i in traces and scans:
                _response_readings(f, scans, positions, entry, picker, registry, noise_cache,
                                   by_index, response, response_plans)
            summed = (None if memo is None
                      else memo.get(("spectrum", lo, hi, gate, positions)))
            if summed is None:
                summed = _summed(scans, lo, hi, gate, config)
                if memo is not None:
                    memo[("spectrum", lo, hi, gate, positions)] = summed
            mz, y, weight, gated, halves = summed
            mz, y = mz.copy(), y.copy()  # each spectrum its own arrays
            if halves is not None:
                halves = (halves[0].copy(), halves[1].copy())
            recorded_noise = (_window_noise(f, positions, by_index, lo, hi, noise_cache)
                              if reduced else float("nan"))
            if (gates is not None and _gated_kind(target)
                    and any(s.binned is not None for s in scans)
                    and (gate is None or gate[2])):
                unclear = True
            if any(s.centroid is None for s in scans) and f.path not in no_spectrum_type:
                no_spectrum_type.add(f.path)
                log.warning("%s: its scans do not say whether they are centroided or profile "
                            "(no spectrum type); several scans are summed as profile data",
                            f.path)
            scan_text = _scan_text(table, order, g)
            time = (run.spectrum_time if run.fixed
                    else float(np.mean([s.time for s in scans])) + run.time_offset)
            # the run's own file name (a Waters .raw folder read through its converted mzML keeps
            # its own name, hxex.io.msconvert)
            local = f"{run.sample}/{run_name(run)}/{target_label(target)}/{scan_text}"
            # retention time (minutes): the scans' acquisition times weighted by their signal in
            # the window, for a run with a fixed exchange time (in a kinetics run the scan time
            # is the exchange time and no spectrum has one); a peptide table's rt column, when
            # given, wins. A fragment takes its parent's (the back-exchange happened to the
            # parent on the column) when the parent was read before it (as the targets of a
            # project are ordered), else its own scans'
            extra = dict(entry.extra)
            parent_key = (extra.get("parent_peptide"), extra.get("parent_range"),
                          extra.get("parent_charge"))
            # a found peak's own time wins over the table's rt (the time it was found near)
            rt = float("nan") if find[t_i] else entry_rt(entry)
            if not np.isfinite(rt) and "fragment" in extra and parent_key in parent_rt:
                rt = parent_rt[parent_key]
            elif not np.isfinite(rt) and run.fixed:
                times = np.array([s.time for s in scans], dtype=float)
                rt = float(np.average(times, weights=weight) if weight.sum() > 0
                           else times.mean()) / 60.0
            if "fragment" not in extra:
                parent_rt[(entry.peptide, entry.peptide_range, str(entry.charge))] = rt
            # the resolving power the scans were recorded with (one value as a rule; the
            # median when the summed scans differ) and the m/z the instrument quotes it at
            resolutions = np.array([s.resolution for s in scans], dtype=float)
            resolutions = resolutions[np.isfinite(resolutions)]
            scan_times = np.array([s.time for s in scans], dtype=float) / 60.0
            if t_i in cut and elution_cut is not None:
                elution_cut.add(qualify_spectrum_id(project, local))
            mine.append(partial(
                Spectrum, mz, y, entry, time, run.rep,
                label=f"{run_name(run)} {scan_text}",
                spectrum_id=qualify_spectrum_id(project, local), rt=rt,
                resolving_power=float(np.median(resolutions)) if len(resolutions) else np.nan,
                resolving_power_mz=float(getattr(f, "resolving_power_mz", np.nan)),
                role=run.role,
                rt_start=float(scan_times.min()) if run.fixed else np.nan,
                rt_end=float(scan_times.max()) if run.fixed else np.nan,
                drift_start=gate[0] if gated else np.nan,
                drift_end=gate[1] if gated else np.nan,
                scans=(_scan_record(f, table, order, g, traces[t_i], windows[t_i], noise_cache,
                                    by_index) if t_i in traces else None),
                intensity_odd=None if halves is None else halves[0],
                intensity_even=None if halves is None else halves[1],
                n_scans=len(scans), recorded_noise=recorded_noise,
            ))
        made.append((key, unclear, mine))
    return made, width


def _summed(scans, lo: float, hi: float, gate, config: MzmlConfig):
    """One spectrum of :func:`_run_spectra`: the points of ``scans`` from ``lo`` to ``hi``
    (m/z; a scan with ion mobility bins over the drift range ``gate`` only, when given) summed,
    m/z sorted, with each scan's signal there (the weights of its retention time), whether a
    drift range was applied, and the two interleaved halves of the sum (the odd and the even
    scans, on the same grid, so that odd + even is the sum; None for one scan: the noise stage
    measures each scan file's noise from them, :func:`hxex.noise.file_noise`)."""
    parts = []
    gated = False
    for s in scans:
        if s.binned is not None and gate is not None:  # its drift range only
            m, y, d = s.binned
            near = np.flatnonzero((m >= lo) & (m <= hi))
            dn = drift_times(d[near])
            inside = near[(dn >= gate[0]) & (dn <= gate[1])]
            parts.append(sum_mobility_bins(m[inside], y[inside]))
            gated = True
            continue
        cut = _between(s.mz, lo, hi)
        parts.append((s.mz[cut], s.intensity[cut]))
    centroid = all(s.centroid for s in scans)
    halves = None
    if len(parts) == 1:
        mz, y = parts[0]
    elif centroid:
        mz, y, halves = _sum_centroid_halves(parts, config.sum_ppm)
    else:
        mz, y, halves = _sum_profile_halves(parts, config.gap_factor)
    order_mz = np.argsort(mz, kind="stable")
    mz, y = np.asarray(mz, float)[order_mz], np.asarray(y, float)[order_mz]
    if halves is not None:
        halves = (np.asarray(halves[0], float)[order_mz], np.asarray(halves[1], float)[order_mz])
    weight = np.array([float(np.sum(p[1])) for p in parts])
    return mz, y, weight, gated, halves


def _sum_profile_halves(parts, gap_factor: float):
    """:func:`sum_profile` of ``parts`` (two or more scans) with the sums of its odd and even
    scans on the same grid: ``(mz, total, (odd, even))``."""
    scans = [(np.asarray(m, float), np.asarray(y, float)) for m, y in parts if len(m)]
    if not scans:
        return np.empty(0), np.empty(0), None
    if len(scans) == 1:
        return scans[0][0], scans[0][1], None
    grid = _common_grid([m for m, _ in scans], gap_factor)
    odd, even = np.zeros(len(grid)), np.zeros(len(grid))
    for k, (m, y) in enumerate(scans):
        (odd if k % 2 == 0 else even).__iadd__(_resample(m, y, grid, gap_factor))
    return grid, odd + even, (odd, even)


def _sum_centroid_halves(parts, ppm: float):
    """:func:`sum_centroid` of ``parts`` (two or more scans) with the sums of its odd and even
    scans on the same merged peaks: ``(mz, total, (odd, even))``."""
    mz = np.concatenate([np.asarray(m, float) for m, _ in parts]) if parts else np.empty(0)
    y = np.concatenate([np.asarray(v, float) for _, v in parts]) if parts else np.empty(0)
    parity = np.concatenate([np.full(len(m), k % 2) for k, (m, _) in enumerate(parts)]) \
        if parts else np.empty(0, dtype=int)
    if len(mz) == 0:
        return mz, y, None
    order = np.argsort(mz, kind="stable")
    mz, y, parity = mz[order], y[order], parity[order]
    new = np.concatenate([[True], np.diff(mz) > mz[1:] * ppm / 1e6])
    group = np.cumsum(new) - 1
    total = np.bincount(group, weights=y)
    weight = np.where(total > 0, total, 1.0)
    centre = np.bincount(group, weights=mz * np.where(y > 0, y, 0.0))
    plain = np.bincount(group, weights=mz) / np.bincount(group)
    out_mz = np.where(total > 0, centre / weight, plain)
    n = len(total)
    odd = np.bincount(group, weights=np.where(parity == 0, y, 0.0), minlength=n)
    even = np.bincount(group, weights=np.where(parity == 1, y, 0.0), minlength=n)
    return out_mz, total, (odd, even)


def _between(mz: np.ndarray, lo: float, hi: float) -> slice:
    """The points of the sorted ``mz`` from ``lo`` to ``hi`` (inclusive) as a slice: the
    points ``(mz >= lo) & (mz <= hi)`` selects, compared in ``mz``'s own type as that is."""
    lo, hi = mz.dtype.type(lo), mz.dtype.type(hi)
    return slice(int(np.searchsorted(mz, lo, side="left")),
                 int(np.searchsorted(mz, hi, side="right")))


def _number_series(made, series: dict[tuple[str, int], int], spectra: list,
                   unclear: set[int] | None = None) -> None:
    """Add a run's spectra (:func:`_run_spectra`) to ``spectra``, each in its series: a new
    series takes the next ``data_id`` (``series``: series key -> data_id), so that the runs
    numbered in reading order give the series the numbers of a run-by-run read; the series to
    be flagged are added to ``unclear``."""
    for key, flagged, mine in made:
        data_id = series.setdefault(key, len(series))
        spectra.extend(make(data_id=data_id) for make in mine)
        if flagged and unclear is not None:
            unclear.add(data_id)


def _drift_found(f: _SharedFile, run: MzmlRun, targets, windows, gated: set[int], *, config,
                 tie, picker, registry) -> tuple[list[tuple[tuple, tuple]], float]:
    """The drift profiles of one undeuterated control (:func:`_drift_profiles`): per target
    with scans with drift times and signal, its peptide ion and :func:`scan_profile`'s
    profile with the m/z positions (kept in ``f.memo`` for the file's other runs); and the
    file's m/z offset the profiles were measured with (ppm; NaN: not measured, the m/z as read).
    A find_peak target's profile sums the scans at its ``rt`` +- :data:`DRIFT_SEARCH`
    ``peak_search``, before any peak is chosen: the peak is then chosen on the trace in the
    drift range found (:func:`find_peaks`; HISTORY 429).

    With ``mz_calibration = "auto"`` the offset is measured first, as :func:`file_offsets`
    measures it later on the gated spectra, but on each target's scans summed over every drift
    time (the drift range is not known yet): the median of the picker's offsets, from at least
    :data:`MIN_CALIBRATION_SPECTRA` spectra with signal. Files 16 to 38 ppm off moved the
    profile's peaks enough to choose another species' drift peak (HISTORY 376)."""
    scanned = _run_scans(f, run, targets, windows, config=config, tie=tie, picker=picker,
                         registry=registry, only=gated, drift=True, quiet=True, memo=f.memo,
                         drift_search=True)
    if scanned is None:
        return [], float("nan")
    table, _, plans, by_index, _ = scanned
    r_mz = float(getattr(f, "resolving_power_mz", np.nan))
    items = []
    for t_i, plan in enumerate(plans):
        if plan is None:
            continue
        order, groups = plan
        positions = [int(table.index[order[i]]) for g in groups for i in g]
        scans = [by_index[i] for i in positions]
        if not any(s.binned is not None for s in scans):
            continue
        items.append((t_i, positions, scans))
    offset = (_scans_offset(f, items, targets, windows, config=config, picker=picker,
                            registry=registry, memo=f.memo)
              if config.mz_calibration == "auto" else float("nan"))
    out = []
    for t_i, positions, scans in items:
        e = targets[t_i].entry
        bins = plan_bins(e.peptide, e.charge, modification=e.modification,
                         config=picker, registry=registry)
        peaks = isotope_peaks(bins)
        recorded = np.array([s.resolution for s in scans], dtype=float)
        recorded = recorded[np.isfinite(recorded)]
        half = picker.half_width(
            peaks, e.charge, resolving_power=float(np.median(recorded))
            if len(recorded) else None, resolving_power_mz=r_mz)
        known = ("drift profile", tuple(positions), np.asarray(peaks, dtype=float).tobytes(),
                 np.asarray(half, dtype=float).tobytes(), offset)
        if known not in f.memo:
            f.memo[known] = scan_profile(scans, peaks, half, offset, positions=True)
        if f.memo[known] is not None:
            out.append((drift_key(e), f.memo[known]))
    return out, offset


def _scans_offset(f, items, targets, windows, *, config, picker, registry,
                  memo: dict | None) -> float:
    """A file's m/z offset (ppm) before its spectra are read: the median of the picker's offsets
    of ``items`` (target position, scan positions, scans), each target's scans summed over every
    drift time, from at least :data:`MIN_CALIBRATION_SPECTRA` with signal; NaN with fewer.
    ``memo``: the offsets already picked (by the scans and the target), kept for the file's
    other runs and passes (:func:`_drift_found`, :func:`find_peaks`)."""
    memo = {} if memo is None else memo
    r_mz = float(getattr(f, "resolving_power_mz", np.nan))
    measured = []
    for t_i, positions, scans in items:
        e = targets[t_i].entry
        lo, hi = windows[t_i]
        known = ("drift offset", lo, hi, tuple(positions), e.peptide, e.charge, e.modification)
        if known not in memo:
            mz, y, _, _, _ = _summed(scans, lo, hi, None, config)
            recorded = np.array([s.resolution for s in scans], dtype=float)
            recorded = recorded[np.isfinite(recorded)]
            picked = pick_spectrum(
                mz, y, e.peptide, e.charge, modification=e.modification, config=picker,
                registry=registry,
                resolving_power=float(np.median(recorded)) if len(recorded) else None,
                resolving_power_mz=r_mz, screen=False)
            memo[known] = (None if picked.no_signal or not np.isfinite(picked.mz_offset_ppm)
                           else float(picked.mz_offset_ppm))
        if memo[known] is not None:
            measured.append(memo[known])
    return (float(np.median(measured)) if len(measured) >= MIN_CALIBRATION_SPECTRA
            else float("nan"))


def _drift_profiles(fmt: _ScanFormat, runs: Sequence[MzmlRun], opened: Sequence[Path],
                    targets, windows, *, config, tie, picker, registry, cancel,
                    targets_of=None, workers: int | None = None
                    ) -> tuple[dict[tuple, DriftRange], dict]:
    """The drift range of every peptide ion with an undeuterated control and signal
    (``drift_gate``, :mod:`hxex.io.drift_gate`): its scans in every undeuterated control (a run
    with a fixed time), as its spectra would take them, read with their drift times, on m/z
    corrected by each file's own offset (:func:`_drift_found`). A file listed by several
    samples is read once for all of them (:class:`_SharedFile`), and the profiles are added in
    the order of the runs. ``targets_of(run)`` gives a run's targets as its spectra take them
    (with a window of the ``rt_elution_windows`` table where one is given), so a profile sums
    the scans of the window the spectrum is read with (a find_peak target's: those around its
    ``rt``, :func:`_drift_found`); None: ``targets`` as they are. Also
    returns what the read record keeps beside the ranges: the run's
    position scatter and the files' offsets (:func:`hxex.io.drift_gate.drift_record`).
    ``workers``: as :func:`_read_runs`'s (the files are read in parallel when it is worth it)."""
    gated = {i for i, t in enumerate(targets) if _gated_kind(t)}
    profiles = DriftProfiles()
    controls = [n for n, run in enumerate(runs) if run.role == UNDEUT and run.fixed]
    found_in: dict[int, list] = {}  # per run: (key, profile) in the order of its targets
    offsets: dict[str, float] = {}
    groups = _same_file(controls, opened)
    kwargs = dict(config=config, tie=tie, picker=picker, registry=registry)
    args = [(members, [runs[n] for n in members],
             [targets if targets_of is None else targets_of(runs[n]) for n in members],
             windows, gated, kwargs) for members in groups]

    def take(i, got):
        for n in groups[i]:
            found_in[n], offsets[_run_file_name(opened[n])] = got[n]

    n_workers = read_workers([opened[m[0]] for m in groups], workers, fmt.spec is not None)
    if n_workers > 1:
        map_tasks(_drift_group_task, [(fmt.spec, opened[m[0]], a) for m, a in
                                      zip(groups, args, strict=True)], n_workers, take, cancel)
    else:
        for i, members in enumerate(groups):
            with fmt.open(opened[members[0]]) as opened_file:
                take(i, _drift_group(_SharedFile(opened_file, windows), *args[i],
                                     each=lambda n: check_cancel(cancel)))
    for n in controls:
        for key, found in found_in[n]:
            profiles.add(key, *found, file=str(opened[n]))
    ranges = profiles.ranges()
    n_ions = len({drift_key(targets[i].entry) for i in gated})
    two = sum(r.second >= SECOND_PEAK and not r.decided for r in ranges.values())
    told = sum(r.decided for r in ranges.values())
    better = [(k, r) for k, r in ranges.items() if r.better is not None]
    log.info("drift ranges found for %d of %d peptide ions from the undeuterated controls "
             "(median %.3g ms wide)%s%s", len(ranges), n_ions,
             float(np.median([r.end - r.start for r in ranges.values()])) if ranges else 0.0,
             f"; {told} with a second drift peak told apart by the ion's isotope spacing"
             if told else "",
             f"; {two} with a second drift peak (flagged drift_unclear)" if two else "")
    if better:
        log.warning("%d peptide ion(s) are summed over the drift peak on their m/z, not their "
                    "tallest drift peak, which sits off it (flagged drift_unclear; to use another "
                    "range, give it in the peptide table's drift_start and drift_end): %s",
                    len(better), "; ".join(
                        f"{k[2]}-{k[3]} {k[0]} {k[4]}+ at {r.start:.3g}-{r.end:.3g} ms "
                        f"(tallest at {r.tallest[0]:.3g}-{r.tallest[1]:.3g} ms)"
                        for k, r in better[:5]) + ("; ..." if len(better) > 5 else ""))
    return ranges, {"position": profiles.position, "offsets": offsets}


MIN_CALIBRATION_SPECTRA = 10  # a file with fewer MS1 peptide spectra with signal is not moved
NEAR_WINDOW_EDGE = 0.9  # an offset beyond this share of the picker's window may be cut short


def _offset_key(s: Spectrum) -> tuple:
    """A spectrum as :func:`file_offsets` knows it: its id and its points' count and sums."""
    return (s.spectrum_id, len(s.mz), float(np.sum(s.mz)), float(np.sum(s.intensity)))


def _spectrum_offset(s: Spectrum, picker: PickerConfig, registry, plans: dict,
                     measured: dict) -> float | None:
    """One MS1 peptide spectrum's m/z offset for :func:`file_offsets` (None: not measured):
    the picker's, with the bin plans already made (``plans``, by ion) and the spectra already
    picked (``measured``: the same spectrum read for several samples, a shared file, is picked
    once)."""
    e = s.entry
    key = (e.peptide, e.charge, e.modification)
    if key not in plans:
        plans[key] = plan_bins(e.peptide, e.charge, modification=e.modification,
                               config=picker, registry=registry)
    same = (key, np.array([s.resolving_power, s.resolving_power_mz]).tobytes(),
            np.asarray(s.mz).tobytes(), np.asarray(s.intensity).tobytes())
    if same not in measured:
        picked = pick_spectrum(
            s.mz, s.intensity, e.peptide, e.charge, modification=e.modification,
            config=picker, registry=registry, plan=plans[key],
            resolving_power=s.resolving_power, resolving_power_mz=s.resolving_power_mz,
            screen=False)
        measured[same] = (None if picked.no_signal or not np.isfinite(picked.mz_offset_ppm)
                          else picked.mz_offset_ppm)
    return measured[same]


def file_offsets(per_run: list[list[Spectrum]], targets: Sequence[MzmlTarget],
                 series: Mapping[tuple[str, int], int], *, picker: PickerConfig,
                 registry: chem.ModificationRegistry, known: Mapping | None = None
                 ) -> list[tuple[float, int]]:
    """Each file's m/z offset (``mz_calibration``), taken out of its MS1 peptide spectra in
    place (``per_run``: the spectra read from each file): the median, over the file's spectra
    with signal, of the picker's offset (:func:`hxex.picking.pick.mz_offset_ppm`: the
    intensity-weighted median of the picked peaks' distance from their predicted m/z). The
    spectra's m/z are divided by ``1 + offset``. Per file ``(offset ppm, spectra measured)``;
    NaN, and nothing moved, below :data:`MIN_CALIBRATION_SPECTRA`.

    The offset is measured within the picker's window, so a file further off than the window
    cannot be measured fully (:func:`_calibration_text` warns). Measured on an intact-peptide
    dataset of Q-TOF files (HISTORY 306): within 0.5 ppm of the per-file correction HDExaminer
    applied plus what remained on its axis, alike for undeuterated, labelled and fully
    deuterated files. ``known``: offsets measured as the files were read
    (:func:`_read_group`), by :func:`_offset_key`; the others are measured here."""
    of_data = {d: t_i for (_, t_i), d in series.items()}
    plans: dict[tuple, object] = {}
    measured: dict[tuple, float | None] = {}  # a spectrum's offset (None: not measured)
    known = known or {}
    out = []
    for part in per_run:
        mine = [k for k, s in enumerate(part) if _gated_kind(targets[of_data[int(s.data_id)]])]
        offsets = []
        for k in mine:
            s = part[k]
            key = _offset_key(s)
            offset = (known[key] if key in known
                      else _spectrum_offset(s, picker, registry, plans, measured))
            if offset is not None:
                offsets.append(offset)
        if len(offsets) < MIN_CALIBRATION_SPECTRA:
            out.append((float("nan"), len(offsets)))
            continue
        offset = float(np.median(offsets))
        factor = 1.0 + offset * 1e-6
        for k in mine:
            part[k] = replace(part[k], mz=np.asarray(part[k].mz, dtype=np.float64) / factor,
                              mz_calibration_ppm=offset)
        out.append((offset, len(offsets)))
    return out


def _calibration_text(calibration, recorded, picker: PickerConfig) -> None:
    """Log the files' m/z offsets; note files not calibrated, and warn about offsets near
    the edge of the picker's window (they cannot be measured beyond it; offsets up to 0.8 of
    the window were measured correctly on the benchmark of HISTORY 306)."""
    found = np.array([o for o, _ in calibration if np.isfinite(o)])
    if len(found):
        log.info("m/z calibration: each file's offset from its own peptide spectra, median "
                 "%+.1f ppm (%+.1f to %+.1f) over %d files", float(np.median(found)),
                 float(found.min()), float(found.max()), len(found))
    left = [_run_file_name(p) for p, (o, _) in zip(recorded, calibration, strict=True)
            if not np.isfinite(o)]
    if left:
        log.info("m/z calibration: %d files have fewer than %d peptide spectra with signal "
                    "and keep their m/z as read: %s", len(left), MIN_CALIBRATION_SPECTRA,
                    ", ".join(left[:5]) + (", ..." if len(left) > 5 else ""))
    limit = NEAR_WINDOW_EDGE * picker.resolution_ppm
    far = [_run_file_name(p) for p, (o, _) in zip(recorded, calibration, strict=True)
           if np.isfinite(o) and abs(o) > limit]
    if far and picker.resolving_power is None:
        log.warning("m/z calibration: %d files are more than %.0f ppm off, near the edge of "
                    "the picker's window ([run.picker] resolution_ppm = %g); an offset is "
                    "measured inside the window, so these may be further off than measured: "
                    "widen resolution_ppm to check (%s)", len(far), limit,
                    picker.resolution_ppm, ", ".join(far[:5]) + (", ..." if len(far) > 5 else ""))


def _gated_kind(target: MzmlTarget) -> bool:
    """Whether a target is read over its drift range (:mod:`hxex.io.drift_gate`): an MS1
    peptide; a fragment keeps every drift time."""
    return target.ms_level == 1 and "fragment" not in dict(target.entry.extra)


def _drift_gate(target: MzmlTarget, gates: Mapping[tuple, DriftRange]):
    """The drift range a target is summed over: ``(start, end, unclear)`` (ms; the peptide
    table's own ``drift_start``, ``drift_end``, else the range found), or None (every drift
    time: a fragment, or a peptide ion without a range)."""
    if not _gated_kind(target):
        return None
    own = entry_drift_window(target.entry)
    if own is not None:
        return float(drift_times(own[0])), float(drift_times(own[1])), False
    found = gates.get(drift_key(target.entry))
    return None if found is None else (found.start, found.end, found.unclear)


# an entry's mark that its window in this file comes from the rt_elution_windows table
EDITED_WINDOW = "elution_window"


def _with_elution_window(target: MzmlTarget, window: tuple[float, float] | None,
                         drift: tuple[float, float] | None = None) -> MzmlTarget:
    """``target`` as one file reads it with the window the ``rt_elution_windows`` table gives
    it there (:func:`hxex.io.elution_windows.window_for`): the scans inside ``window``
    (minutes) and no peak search (its entry's ``rt_start``, ``rt_end`` and mark); the ``drift``
    range (ms) when given. A drift range alone leaves the window as the reader would choose
    it."""
    extra = dict(target.entry.extra)
    if drift is not None:
        extra.update(drift_start=repr(float(drift[0])), drift_end=repr(float(drift[1])))
    if window is None:
        return replace(target, entry=replace(target.entry, extra=extra))
    extra.update(rt_start=repr(float(window[0])), rt_end=repr(float(window[1])))
    extra[EDITED_WINDOW] = "edited"
    return replace(target, rt_window=(60.0 * window[0], 60.0 * window[1]),
                   entry=replace(target.entry, extra=extra))


def _finds_peak(target: MzmlTarget) -> bool:
    """Whether find_peak applies to ``target``: an MS1 peptide (not a fragment) without its own
    ``rt_start``, ``rt_end``."""
    from ..spectra import entry_rt_window

    extra = dict(target.entry.extra)
    return target.ms_level == 1 and "fragment" not in extra and entry_rt_window(
        target.entry) is None


# find_peak (PLAN Next steps 33 step 4, HISTORY 429): the scans are planned over rt +- this
# many peak_search (room for the search to follow the file's own offset); the drift ranges of
# its targets are measured over rt +- this share of peak_search, before any peak is chosen
SEARCH_PLAN = 2.0
DRIFT_SEARCH = 0.5
ALIGN_HALF = 90.0  # s: the clear peaks within this of a time give the file's offset there
MIN_ANCHORS = 10  # a run with fewer clear peaks keeps the table's times (offset 0)
GUARD = 0.5  # the moved window is kept when its trace sums to at least this share of the first


def _search_target(target: MzmlTarget, config: MzmlConfig, half: float | None = None
                   ) -> MzmlTarget:
    """``target`` with its retention window set to its search range: ``rt`` +- ``half`` (s;
    None: ``peak_search``), inside the project's ``rt_window`` when one is set."""
    rt = entry_rt(target.entry)
    if not np.isfinite(rt):
        raise MzmlError(f"find_peak: {target_label(target)} has no rt (the peptide table's rt "
                        "column, minutes), and no rt_start, rt_end")
    half = config.peak_search if half is None else half
    lo, hi = 60.0 * rt - half, 60.0 * rt + half
    if target.rt_window is not None:
        lo, hi = max(lo, target.rt_window[0]), min(hi, target.rt_window[1])
    return replace(target, rt_window=(lo, max(lo, hi)))


def _chromatogram(scans, pred: np.ndarray, half: np.ndarray, gate=None) -> np.ndarray:
    """Per scan, the sum over the predicted bins of the tallest point within ``half`` (m/z).
    With ``gate`` (a drift range, ms), a scan with ion mobility bins counts only its points in
    that range, summed over the drift bins as its spectrum is (:func:`_summed`)."""
    out = np.zeros(len(scans))
    low = np.asarray(pred - half, dtype=float)
    high = np.asarray(pred + half, dtype=float)
    if not len(low):
        return out
    span = (float(low.min()), float(high.max()))
    margin = 1e-6 * max(1.0, abs(span[1]))  # wider than any rounding of the bins' edges
    for n, s in enumerate(scans):
        mz, y = s.mz, s.intensity
        if gate is not None and s.binned is not None:
            m, v, d = s.binned
            near = np.flatnonzero((m >= span[0] - margin) & (m <= span[1] + margin))
            dn = drift_times(d[near])
            inside = near[(dn >= gate[0]) & (dn <= gate[1])]
            mz, y = sum_mobility_bins(m[inside], v[inside])
        if not len(mz):
            continue
        a = np.searchsorted(mz, low)
        z = np.searchsorted(mz, high)
        full = z > a
        if not full.any():
            continue
        a, z = a[full], z[full]
        first, last = int(a.min()), int(z.max())
        part = np.empty(last - first + 1, dtype=np.asarray(y).dtype)
        part[:-1] = y[first:last]
        part[-1] = 0  # never inside a bin: only lets the last bin end be an index
        edges = np.empty(2 * len(a), dtype=np.intp)
        edges[0::2], edges[1::2] = a - first, z - first
        tallest = np.maximum.reduceat(part, edges)[0::2]
        out[n] = sum(tallest.tolist())
    return out


def _half_max_span(v: np.ndarray, apex: int) -> tuple[int, int]:
    lo = apex
    while lo > 0 and v[lo - 1] > v[apex] / 2:
        lo -= 1
    hi = apex
    while hi < len(v) - 1 and v[hi + 1] > v[apex] / 2:
        hi += 1
    return lo, hi


def _peak(times: np.ndarray, smooth: np.ndarray, given: float, width: float):
    """The window (s) of the peak nearest ``given`` (s) in the smoothed chromatogram: the
    local maxima at least 10 % of its tallest, the nearest one's width at half maximum, apex +-
    ``width`` such widths, ended at the valleys either side; None without signal."""
    found = _peak_choice(times, smooth, given, width)
    return None if found is None else found[:3]


def _peak_choice(times: np.ndarray, smooth: np.ndarray, given: float, width: float):
    """:func:`_peak`'s window (start, end, width at half maximum) with the apex's time and
    whether the peak is clear: the only local maximum of at least 10 % of the tallest (a flat
    top, equal values in neighbouring scans, counts once, its apex the point nearest
    ``given``; a flat step on a rising or falling side is no maximum), its
    half-maximum span inside the trace and its apex at least two scans from either end (a trace
    rising towards an end has one maximum there: not a peak)."""
    if not len(smooth) or smooth.max() <= 0:
        return None
    top = smooth.max()
    # a run of equal values (a flat top) is one maximum when it is higher than the nearest
    # unequal value either side; the apex is the point of a maximum nearest ``given``
    starts = np.flatnonzero(np.r_[True, smooth[1:] != smooth[:-1]])
    ends = np.r_[starts[1:], len(smooth)]
    level = smooth[starts]
    higher = np.ones(len(starts), dtype=bool)
    higher[1:] &= level[1:] > level[:-1]
    higher[:-1] &= level[:-1] > level[1:]
    maxima = np.flatnonzero(higher & (level >= 0.1 * top))
    apex = min((j for k in maxima for j in range(starts[k], ends[k])),
               key=lambda j: abs(times[j] - given))
    lo, hi = _half_max_span(smooth, apex)
    spacing = float(np.median(np.diff(times))) if len(times) > 1 else 0.0
    fwhm = max(float(times[hi] - times[lo]), spacing)
    left = apex
    while left > 0 and smooth[left - 1] <= smooth[left]:
        left -= 1
    right = apex
    while right < len(smooth) - 1 and smooth[right + 1] <= smooth[right]:
        right += 1
    clear = (len(maxima) == 1 and lo > 0 and hi < len(smooth) - 1
             and 2 <= apex <= len(smooth) - 3)
    return (max(times[apex] - width * fwhm, times[left]),
            min(times[apex] + width * fwhm, times[right]), fwhm, float(times[apex]), clear)


def file_offset(anchors: np.ndarray, at: float) -> float:
    """The file's retention offset (s) at the table time ``at`` (s), from its clear peaks
    ``anchors`` (rows of table time, apex minus table time): the median of the anchors within
    :data:`ALIGN_HALF` of ``at``, or of the :data:`MIN_ANCHORS` nearest when fewer lie there;
    0 with fewer than :data:`MIN_ANCHORS` anchors in all."""
    if len(anchors) < MIN_ANCHORS:
        return 0.0
    d = np.abs(anchors[:, 0] - at)
    near = d <= ALIGN_HALF
    if near.sum() < MIN_ANCHORS:
        near = d <= np.sort(d)[MIN_ANCHORS - 1]
    return float(np.median(anchors[near, 1]))


def find_peaks(f, table: ScanTable, run: MzmlRun, targets, plans, find, by_index,
               config: MzmlConfig, picker: PickerConfig, registry, quiet: bool = False,
               memo: dict | None = None, gates: Mapping[tuple, DriftRange] | None = None,
               alignment: dict | None = None, windows=None):
    """The plans of the ``find`` targets narrowed to their elution peak (``find_peak``): per
    peptide (its charge states share one chromatogram, the sum of theirs: retention belongs to
    the peptide), the scans of the window :func:`_peak` finds, smoothed over ``peak_smoothing``
    (or half the run's typical half-maximum width). A peptide without signal gets no spectrum in
    this run. Logs the run's peak width and smoothing (not ``quiet``). Returns the plans and the
    run's typical width at half maximum (s; NaN when there is nothing to measure).

    Where each peptide is looked for (PLAN Next steps 33 step 4, HISTORY 427 and 429): a first
    pass searches ``rt`` +- ``peak_search``; the peptides whose peak there is clear
    (:func:`_peak_choice`) give the run's offset from the table's times along the gradient
    (:func:`file_offset`); a second pass searches ``rt`` plus that offset (at most
    ``peak_search``) +- ``peak_search``, and its window is taken when the trace sums over it to
    at least :data:`GUARD` of the first window's sum (else the first is kept). A run with fewer
    than :data:`MIN_ANCHORS` clear peaks is searched at the table's times only. With ``gates``
    (the drift ranges, :mod:`hxex.io.drift_gate`) each ion's chromatogram counts only its drift
    range (:func:`_chromatogram`): another species at the same m/z that drifts at another time
    is not in the trace. With ``mz_calibration = "auto"`` and ``windows`` (each target's m/z
    window) the trace follows the predicted m/z moved by the file's own m/z offset, measured
    first on the targets' scans at ``rt`` +- :data:`DRIFT_SEARCH` ``peak_search``
    (:func:`_scans_offset`): files 20-30 ppm off read the peptide's peaks off centre otherwise
    (HISTORY 429). ``alignment`` (a dict): filled with what the run's search did (clear peaks,
    offsets at the quartiles of the table times, windows moved, kept by the guard, the m/z
    offset).
    ``memo``: chromatograms already computed from the same scans of the file (by the scans,
    the predicted m/z, the half-widths and the drift range), shared by the file's runs."""
    plans = list(plans)
    chroms: dict[tuple, list] = {}  # peptide -> [(target position, order, chromatogram)]
    r_mz = float(getattr(f, "resolving_power_mz", np.nan))
    mz_offset = float("nan")
    if config.mz_calibration == "auto" and windows is not None:
        near = config.peak_search * DRIFT_SEARCH
        items = []
        for t_i, plan in enumerate(plans):
            if not find[t_i] or plan is None:
                continue
            order = plan[0]
            rt = 60.0 * entry_rt(targets[t_i].entry)
            times = table.time[order]
            positions = [int(table.index[k]) for k in
                         order[(times >= rt - near) & (times <= rt + near)]]
            if positions:
                items.append((t_i, positions, [by_index[k] for k in positions]))
        mz_offset = _scans_offset(f, items, targets, windows, config=config, picker=picker,
                                  registry=registry, memo=memo)
    for t_i, (target, plan) in enumerate(zip(targets, plans, strict=True)):
        if not find[t_i] or plan is None:
            continue
        e = target.entry
        bins = plan_bins(e.peptide, e.charge, modification=e.modification, config=picker,
                         registry=registry)
        pred = np.asarray(bins.pred_mz, dtype=float)
        if np.isfinite(mz_offset):
            pred = pred * (1.0 + mz_offset * 1e-6)
        order = plan[0]
        scans = [by_index[int(table.index[k])] for k in order]
        recorded = np.array([s.resolution for s in scans], dtype=float)
        recorded = recorded[np.isfinite(recorded)]
        half = picker.half_width(pred, e.charge,
                                 resolving_power=float(np.median(recorded)) if len(recorded)
                                 else None, resolving_power_mz=r_mz)
        gate = None if gates is None else _drift_gate(target, gates)
        gate = None if gate is None else (gate[0], gate[1])
        key = (e.peptide, e.modification, e.start_seq, e.end_seq)
        if memo is None:
            chrom = _chromatogram(scans, pred, half, gate)
        else:
            known = ("chromatogram", np.asarray(order).tobytes(), pred.tobytes(),
                     np.asarray(half, dtype=float).tobytes(), gate)
            if known not in memo:
                memo[known] = _chromatogram(scans, pred, half, gate)
            chrom = memo[known]
        chroms.setdefault(key, []).append((t_i, order, chrom))
    if not chroms:
        return plans, float("nan")
    groups = []  # (target positions, order, summed chromatogram, given rt in s)
    for members in chroms.values():
        by_order: dict[bytes, list] = {}
        for t_i, order, c in members:  # charge states read from the same scans add up
            by_order.setdefault(np.asarray(order).tobytes(), []).append((t_i, order, c))
        for same in by_order.values():
            groups.append(([m[0] for m in same], same[0][1], np.sum([m[2] for m in same], 0),
                           60.0 * entry_rt(targets[same[0][0]].entry)))
    search = config.peak_search

    def reach(order, c, centre):
        """The scans' times and trace within ``peak_search`` of ``centre`` (s)."""
        times = table.time[order]
        keep = (times >= centre - search - 1e-9) & (times <= centre + search + 1e-9)
        return times[keep], c[keep]

    reached = [reach(order, c, given) for _, order, c, given in groups]
    all_times = np.concatenate([tt for tt, _ in reached])
    spacing = float(np.median(np.diff(np.unique(all_times)))) if len(all_times) > 1 else 1.0
    # the run's typical width at half maximum (its tallest chromatograms, raw)
    widths = []
    for tt, c in sorted(reached, key=lambda g: -(g[1].max() if len(g[1]) else 0.0))[:50]:
        if len(c) > 2 and c.max() > 0:
            lo, hi = _half_max_span(c, int(np.argmax(c)))
            widths.append(float(tt[hi] - tt[lo]))
    run_width = float(np.median(widths)) if widths else 3.0 * spacing
    if config.peak_smoothing is not None:
        n_smooth = max(1, int(round(config.peak_smoothing / spacing)))
    else:  # half the run's typical width
        n_smooth = max(3, int(round(0.5 * run_width / spacing)))

    def choose(tt, c, centre):
        smooth = np.convolve(c, np.ones(n_smooth) / n_smooth, mode="same") if len(c) >= 3 else c
        return _peak_choice(tt, smooth, centre, config.peak_width)

    def summed(order, c, window):
        times = table.time[order]
        return float(c[(times >= window[0] - 1e-9) & (times <= window[1] + 1e-9)].sum())

    # first pass, at the table's times; its clear peaks give the run's offset
    first = [choose(tt, c, given) for (tt, c), (_, _, _, given) in zip(reached, groups,
                                                                        strict=True)]
    anchors = np.array([(given, found[3] - given) for found, (_, _, _, given)
                        in zip(first, groups, strict=True) if found is not None and found[4]],
                       dtype=float).reshape(-1, 2)
    moved = guarded = clipped = 0
    chosen = list(first)
    if len(anchors) >= MIN_ANCHORS:
        anchors = anchors[np.argsort(anchors[:, 0], kind="stable")]
        for g_i, (_, order, c, given) in enumerate(groups):
            offset = file_offset(anchors, given)
            if abs(offset) > search:
                clipped += 1
                offset = float(np.clip(offset, -search, search))
            if offset == 0.0:
                continue
            again = choose(*reach(order, c, given + offset), given + offset)
            was = first[g_i]
            if again is None or (was is not None and abs(again[0] - was[0]) < 1e-9
                                 and abs(again[1] - was[1]) < 1e-9):
                continue
            if was is not None and summed(order, c, again) < GUARD * summed(order, c, was):
                guarded += 1
                continue
            chosen[g_i] = again
            moved += 1
    missing = 0
    for (members, order, _c, _given), found in zip(groups, chosen, strict=True):
        if found is None:
            missing += 1
            for t_i in members:
                plans[t_i] = None
            continue
        times = table.time[order]
        start, end = found[0], found[1]
        inside = np.flatnonzero((times >= start - 1e-9) & (times <= end + 1e-9))
        for t_i in members:
            plans[t_i] = (order, [inside]) if len(inside) else None
    aligned = len(anchors) >= MIN_ANCHORS
    if alignment is not None:
        given_times = np.array([g[3] for g in groups])
        alignment.update({
            "clear_peaks": int(len(anchors)),
            "offset_s": ([round(file_offset(anchors, float(q)), 2)
                          for q in np.percentile(given_times, [25, 50, 75])]
                         if aligned else None),
            "moved": moved, "kept_by_guard": guarded, "clipped": clipped,
            "mz_offset_ppm": round(mz_offset, 2) if np.isfinite(mz_offset) else None})
    (log.debug if quiet else log.info)(
        "%s: peaks found for %d peptides%s; typical peak width %.1f s, smoothing over %d "
        "scans (%.1f s); %s", Path(f.path).name, len(groups) - missing,
        f" ({missing} without signal: no spectrum)" if missing else "", run_width,
        n_smooth, n_smooth * spacing,
        (f"searched at the file's own offset ({len(anchors)} clear peaks; median "
         f"{np.median(anchors[:, 1]):+.1f} s): {moved} windows moved, {guarded} kept by the "
         "guard" + (f", {clipped} offsets beyond peak_search clipped" if clipped else ""))
        if aligned else f"searched at the table's times (only {len(anchors)} clear peaks)")
    return plans, run_width


def _finds_fragment_peak(target: MzmlTarget) -> bool:
    """Whether find_fragment_peak applies to ``target``: a fragment, not of a run's own
    peptide-table row (the ``run`` column: that row's window is kept), nor given its own window
    in this file (``rt_elution_windows``)."""
    extra = dict(target.entry.extra)
    return ("fragment" in extra and target.ms_level >= 2
            and not str(extra.get("run", "") or "").strip()
            and not extra.get(EDITED_WINDOW))


def _channel(target: MzmlTarget) -> tuple:
    """A fragment's channel: its parent, condition, MS level and scan conditions (the
    fragments of one channel are read from the same scans)."""
    extra = dict(target.entry.extra)
    return (extra.get("parent_peptide"), extra.get("parent_range"), extra.get("parent_charge"),
            extra.get("condition"), target.ms_level, target.activation, target.preactivation,
            target.precursor_charge)


def _parent_rts(targets) -> dict[tuple, float]:
    """The peptide table's ``rt`` (minutes) of every parent among ``targets``, by the key its
    fragments name it with."""
    out = {}
    for t in targets:
        e = t.entry
        if "fragment" not in dict(e.extra):
            rt = entry_rt(e)
            if np.isfinite(rt):
                out[(e.peptide, e.peptide_range, str(e.charge))] = rt
    return out


def _fragment_rt(target: MzmlTarget, parent_rts: Mapping[tuple, float]) -> float:
    """The time (s) a fragment's peak is looked for near: its parent's ``rt``, else the middle
    of its window; NaN without either."""
    extra = dict(target.entry.extra)
    rt = parent_rts.get((extra.get("parent_peptide"), extra.get("parent_range"),
                         str(extra.get("parent_charge"))), float("nan"))
    if np.isfinite(rt):
        return 60.0 * rt
    if target.rt_window is not None:
        return 0.5 * (target.rt_window[0] + target.rt_window[1])
    return float("nan")


def _fragment_search_target(target: MzmlTarget, config: MzmlConfig,
                            parent_rts: Mapping[tuple, float]) -> MzmlTarget:
    """``target`` with its retention window set to its search range: its window (the parent's
    ``rt_start``, ``rt_end``) widened to ``peak_search`` either side of its ``rt``."""
    given = _fragment_rt(target, parent_rts)
    if not np.isfinite(given):
        raise MzmlError(f"find_fragment_peak: {target_label(target)} has no rt to look near "
                        "(its parent's rt, or rt_start, rt_end, in the peptide table)")
    lo, hi = given - config.peak_search, given + config.peak_search
    if target.rt_window is not None:
        lo, hi = min(lo, target.rt_window[0]), max(hi, target.rt_window[1])
    return replace(target, rt_window=(lo, hi))


def _ladder_trace(scans, pred: np.ndarray, half: np.ndarray) -> np.ndarray:
    """Per scan, the sum over ``pred`` (m/z, any order, may repeat) of the tallest point within
    ``half`` (as :func:`_chromatogram`, for the many positions of a whole ladder)."""
    out = np.zeros(len(scans))
    half = np.broadcast_to(np.asarray(half, dtype=float), pred.shape)
    for n, s in enumerate(scans):
        mz, y = s.mz, np.asarray(s.intensity, dtype=float)
        if not len(mz):
            continue
        a = np.searchsorted(mz, pred - half)
        z = np.searchsorted(mz, pred + half)
        size = np.maximum(z - a, 0)
        total = int(size.sum())
        if not total:
            continue
        seg = np.repeat(np.arange(len(pred)), size)
        start = np.repeat(a, size)
        offset = np.arange(total) - np.repeat(np.cumsum(size) - size, size)
        top = np.zeros(len(pred))
        np.maximum.at(top, seg, y[start + offset])
        out[n] = float(top.sum())
    return out


def _channels(targets, plans, which, by_plan: bool = True) -> list[list[int]]:
    """The positions of the ``which`` targets (with a plan) grouped by channel
    (:func:`_channel`) and, with ``by_plan``, by planned scans (else a channel stays one group
    when one of its ions has a window of its own, ``rt_elution_windows``). A target that is no
    fragment ion (an MS1 peptide, each charge state its own target) is a channel of its own:
    its scans are weighed by the trace of its own predicted peaks (PLAN Next steps 24)."""
    channels: dict[tuple, list] = {}
    for t_i, (target, plan) in enumerate(zip(targets, plans, strict=True)):
        if which[t_i] and plan is not None:
            key = ((_channel(target) if _is_fragment(target) else ("own", t_i)),
                   np.asarray(plan[0]).tobytes() if by_plan else b"")
            channels.setdefault(key, []).append(t_i)
    return list(channels.values())


def _channel_traces(table: ScanTable, targets, plans, channels, by_index, picker: PickerConfig,
                    registry, r_mz: float):
    """``(members, order, trace)`` of every channel (target positions sharing one channel, and
    planned scans unless :func:`_channels` grouped them by channel alone): the sum of every
    member's predicted bins, scan by scan over ``order``, every scan any member plans to read
    (by scan time; :func:`_ladder_trace`)."""
    out = []
    for members in channels:
        order = np.unique(np.concatenate([np.asarray(plans[t_i][0]) for t_i in members]))
        order = order[np.argsort(table.time[order], kind="stable")]
        # a run without a fixed time reads only the scans of its groups (group = "windows"):
        # the others have no share (no spectrum sums them)
        read = np.array([int(table.index[k]) in by_index for k in order], dtype=bool)
        scans = [by_index[int(table.index[k])] for k, r in zip(order, read, strict=True) if r]
        recorded = np.array([s.resolution for s in scans], dtype=float)
        recorded = recorded[np.isfinite(recorded)]
        preds, halves = [], []
        for t_i in members:
            e = targets[t_i].entry
            pred = np.asarray(plan_bins(e.peptide, e.charge, modification=e.modification,
                                        config=picker, registry=registry).pred_mz, dtype=float)
            preds.append(pred)
            halves.append(np.broadcast_to(np.asarray(picker.half_width(
                pred, e.charge, resolving_power=float(np.median(recorded)) if len(recorded)
                else None, resolving_power_mz=r_mz), dtype=float), pred.shape))
        trace = np.zeros(len(order))
        if scans:
            trace[read] = _ladder_trace(scans, np.concatenate(preds), np.concatenate(halves))
        out.append((members, order, trace))
    return out


def _scan_records(f, table: ScanTable, targets, plans, by_index, windows, picker: PickerConfig,
                  registry) -> dict[int, np.ndarray]:
    """For ``scan_cut``: the trace of every target's channel over its planned scans (target
    position -> trace, aligned with the plan's scan order; every target with a plan, MS1
    peptides included). A fragment's channel is the whole ladder read from the same scans: an
    ion given a window of its own (``rt_elution_windows``) stays in it, so its scans are
    weighed by the whole channel's trace, and its siblings' by the same trace as before
    (measured on the private targeted dataset, 2026-11-08: one ion's edited window had moved
    the weights of 557 sibling series by about 0.5 %). An MS1 peptide's channel is itself
    (:func:`_channels`)."""
    which = [p is not None for p in plans]
    if not any(which):
        return {}
    r_mz = float(getattr(f, "resolving_power_mz", np.nan))
    traces = {}
    for members, order, trace in _channel_traces(
            table, targets, plans, _channels(targets, plans, which, by_plan=False), by_index,
            picker, registry, r_mz):
        at = {int(k): i for i, k in enumerate(order)}
        for t_i in members:
            traces[t_i] = trace[[at[int(k)] for k in plans[t_i][0]]]
    return traces


_NOISE_POINTS = 5  # m/z points across a spectrum's window where each scan's noise is kept


_NO_NOISE = ("scan_cut needs the noise each scan recorded: Thermo raw files (format = "
             "\"thermo\"), or mzML files converted from them with ThermoRawFileParser's -N "
             "(its sampled noise arrays)")


def records_noise(f) -> bool:
    """Whether a scan file records the noise of its scans (Thermo raw, or mzML converted with
    ThermoRawFileParser's ``-N``): looked for in up to three scans of any MS level spread
    through the file (an MS1-only file records it in its MS1 scans)."""
    table = f.scans()
    idx = np.flatnonzero(table.ms_level >= 1)
    for i in idx[np.linspace(0, len(idx) - 1, min(3, len(idx))).astype(int)]:
        got = _scan_noise(f, f.scan(int(i)), int(i))
        if got is not None and np.any(np.asarray(got[1], dtype=float) > 0):
            return True
    return False


def _is_fragment(target) -> bool:
    """Whether a target is a fragment ion read in MSn scans (else an MS1 peptide)."""
    return "fragment" in dict(target.entry.extra) and target.ms_level >= 2


def _scan_noise(f, scan: Scan, index: int) -> tuple[np.ndarray, np.ndarray] | None:
    """The noise a scan recorded (m/z, value): from its own arrays (mzML ``-N``) or the raw
    file; None when there is none."""
    if scan.noise is not None:
        return scan.noise
    get = getattr(f, "scan_noise", None)
    return None if get is None else get(index)


def _scan_record(f, table: ScanTable, order, g, trace, window, noise_cache,
                 by_index) -> ScanRecord:
    """The scans' record of one spectrum (the scans ``order[g]``): each scan's share of the
    channel's trace (equal shares when the trace is empty there; scans without signal left
    out) and the noise each recorded at :data:`_NOISE_POINTS` m/z across ``window``."""
    w = np.asarray(trace, dtype=float)[g]
    keep = np.ones(len(g), dtype=bool) if not (w > 0).any() else w > 0
    w = np.where(keep, w, 0.0)[keep]
    w = w / w.sum() if w.sum() > 0 else np.full(len(w), 1.0 / max(len(w), 1))
    grid = np.linspace(window[0], window[1], _NOISE_POINTS)
    noise = np.full((len(w), len(grid)), np.nan)
    kept_index = [int(table.index[order[i]]) for i in np.asarray(g)[keep]]
    for j, index in enumerate(kept_index):
        got = _noise_arrays(f, by_index, index, noise_cache)
        if got is None:
            raise MzmlError(f"{Path(f.path).name}: scan {index} records no noise; "
                            + _NO_NOISE)
        nm, nv = got
        if len(nm):
            noise[j] = np.interp(grid, nm, nv)
    if np.isnan(noise).all():
        raise MzmlError(f"{Path(f.path).name}: scans {int(table.index[order[g[0]]])}-"
                        f"{int(table.index[order[g[-1]]])} record no noise (scan_cut)")
    # a scan without a centroid stream (nothing recorded): the median of the others
    fill = np.nanmedian(noise, axis=0)
    noise = np.where(np.isnan(noise), fill[None, :], noise)
    first = by_index[kept_index[0]]
    return ScanRecord(w, grid, noise,
                      scan_type_of(first.ms_level, first.activation, first.resolution))


def _noise_arrays(f, by_index, index: int, noise_cache: dict) -> tuple | None:
    """The noise scan ``index`` recorded, ``(m/z, value)`` sorted and positive only, cached in
    ``noise_cache``; None when the scan records none."""
    if index not in noise_cache:
        got = _scan_noise(f, by_index[index], index)
        if got is None:
            noise_cache[index] = None
        else:
            nm, nv = got
            ok = np.isfinite(nv) & (np.asarray(nv) > 0)
            nm, nv = np.asarray(nm, float)[ok], np.asarray(nv, float)[ok]
            srt = np.argsort(nm)
            noise_cache[index] = (nm[srt], nv[srt])
    return noise_cache[index]


def _response_readings(f, scans, positions, entry, picker: PickerConfig, registry, noise_cache,
                       by_index, response: dict, plans: dict) -> None:
    """Add one undeuterated spectrum's scans' readings of its natural-abundance peaks to
    ``response`` (by scan type; :mod:`hxex.io.cut_response`): the ion's predicted bins and
    envelope from :func:`plan_bins` (kept in ``plans``), the picking window's half-width at
    them, and each scan's recorded noise there."""
    key = (entry.peptide, entry.charge, entry.modification)
    if key not in plans:
        plan = plan_bins(entry.peptide, entry.charge, modification=entry.modification,
                         config=picker, registry=registry)
        plans[key] = (np.asarray(plan.pred_mz, dtype=float),
                      np.asarray(plan.clusters[0], dtype=float))
    pred, shape = plans[key]
    recorded = np.array([s.resolution for s in scans], dtype=float)
    recorded = recorded[np.isfinite(recorded)]
    half = np.broadcast_to(np.asarray(picker.half_width(
        pred, entry.charge, resolving_power=float(np.median(recorded)) if len(recorded) else None,
        resolving_power_mz=float(getattr(f, "resolving_power_mz", np.nan))), dtype=float),
        pred.shape)
    first = scans[0]
    kind = scan_type_of(first.ms_level, first.activation, first.resolution)
    item = response.setdefault(kind, {"bands": new_bands(), "n_spectra": 0})
    n = min(len(shape), len(pred))
    counted = False
    for s, index in zip(scans, positions, strict=True):
        got = _noise_arrays(f, by_index, int(index), noise_cache)
        if got is None or not len(got[0]) or not len(s.mz):
            continue
        noise_at = np.interp(pred[:n], got[0], got[1])
        mu, reading = scan_readings(np.asarray(s.mz, dtype=float),
                                    np.asarray(s.intensity, dtype=float), pred, half, shape,
                                    noise_at)
        if len(mu):
            add_readings(item["bands"], mu, reading)
            counted = True
    if counted:
        item["n_spectra"] += 1


def _cut_responses(bands: Mapping[str, dict], spectra, stored: Sequence[Mapping] | None
                   ) -> dict[str, CutResponse]:
    """The per-scan cut's response of every scan type among the records of ``spectra``:
    fitted from ``bands`` (the dataset's undeuterated spectra's readings), else taken from
    ``stored`` (an earlier read's, when the runs were not read again), else the built-in
    response; logged (a warning where the built-in one stands in). Empty without records."""
    kinds = sorted({s.scans.scan_type for s in spectra if s.scans is not None})
    if not kinds:
        return {}
    earlier = {r["scan_type"]: CutResponse.from_dict(r) for r in (stored or ())}
    out = {}
    for kind in kinds:
        if kind in bands:
            item = bands[kind]
            out[kind] = fit_response(item["bands"], kind, item["n_spectra"])
        elif kind in earlier:
            out[kind] = earlier[kind]
        else:
            out[kind] = built_in(kind, "no undeuterated spectra summed from scans of this "
                                 "type in the data read")
    measured = [r for r in out.values() if r.measured]
    missing = [r for r in out.values() if not r.measured]
    if measured:
        log.info("%s", responses_text(measured))
    if missing:
        log.warning("%s (the response measured on one Orbitrap stands in: the cut model may "
                    "not match this instrument's)", responses_text(missing))
    return out


def _with_response(spectrum, responses: Mapping[str, CutResponse]):
    """``spectrum`` with its scans' record carrying its scan type's response."""
    rec = spectrum.scans
    if rec is None or rec.scan_type not in responses:
        return spectrum
    r = responses[rec.scan_type]
    if rec.half == r.half and rec.steepness == r.steepness:
        return spectrum
    return replace(spectrum, scans=replace(rec, half=float(r.half), steepness=float(r.steepness)))


def _window_noise(f, positions, by_index, lo: float, hi: float, noise_cache: dict) -> float:
    """The noise the scans at ``positions`` recorded at the window ``lo``-``hi`` (its middle;
    the recorded noise varies slowly with m/z), summed over them in quadrature (the scans add
    independently); NaN when none records any. ``noise_cache`` (per scan index, as
    :func:`_scan_record` fills it) is shared by the file's spectra."""
    at = 0.5 * (lo + hi)
    total = 0.0
    found = False
    for index in positions:
        if index not in noise_cache:
            got = _scan_noise(f, by_index[index], index)
            if got is None:
                noise_cache[index] = (np.empty(0), np.empty(0))
            else:
                nm, nv = got
                ok = np.isfinite(nv) & (np.asarray(nv) > 0)
                nm, nv = np.asarray(nm, float)[ok], np.asarray(nv, float)[ok]
                srt = np.argsort(nm)
                noise_cache[index] = (nm[srt], nv[srt])
        nm, nv = noise_cache[index]
        if len(nm):
            total += float(np.interp(at, nm, nv)) ** 2
            found = True
    return float(np.sqrt(total)) if found else float("nan")


def find_fragment_peaks(f, table: ScanTable, run: MzmlRun, targets, plans, find, by_index,
                        config: MzmlConfig, picker: PickerConfig, registry, quiet: bool = False):
    """The plans of the ``find`` targets (fragments) narrowed to their channel's elution peak
    (``find_fragment_peak``; PLAN Next steps 25). A channel (:func:`_channel`) is the fragments
    of one parent read from the same scans; its trace is the sum of every one's predicted bins,
    scan by scan (the whole ladder: on a targeted dataset it followed the parent's MS1 peak
    within a second where a single ion could follow another species). The peak is that of
    :func:`_peak` nearest the parent's ``rt`` (``fragment_peak_width`` widths at half maximum
    either side of the apex), the trace smoothed over half the typical width
    at half maximum of the run's fragment channels (or ``peak_smoothing``). A channel without
    signal gets no spectrum in this run. Returns the plans and the targets whose peak the
    acquisition cut: the peak's span at half maximum reaches the first or last scan the
    instrument recorded for the channel (no scan of it before or after, in the whole file)."""
    plans = list(plans)
    rts = _parent_rts(targets)
    r_mz = float(getattr(f, "resolving_power_mz", np.nan))
    channels = _channels(targets, plans, find)
    if not channels:
        return plans, set()
    groups = [(members, order, trace, _fragment_rt(targets[members[0]], rts))
              for members, order, trace in _channel_traces(
                  table, targets, plans, channels, by_index, picker, registry, r_mz)]
    # the typical width at half maximum of the run's fragment channels (their tallest, raw)
    widths = []
    for _, order, c, _given in sorted(groups, key=lambda g: -g[2].max())[:50]:
        if c.max() > 0 and len(c) > 2:
            lo, hi = _half_max_span(c, int(np.argmax(c)))
            widths.append(float(table.time[order][hi] - table.time[order][lo]))
    spacings = [float(np.median(np.diff(table.time[g[1]]))) for g in groups if len(g[1]) > 1]
    spacing = float(np.median(spacings)) if spacings else 1.0
    run_width = float(np.median(widths)) if widths else 3.0 * spacing
    missing = 0
    cut: set[int] = set()
    for members, order, c, given in groups:
        times = table.time[order]
        step = float(np.median(np.diff(times))) if len(times) > 1 else spacing
        n_smooth = (max(1, int(round(config.peak_smoothing / step)))
                    if config.peak_smoothing is not None
                    else max(3, int(round(0.5 * run_width / step))))
        smooth = np.convolve(c, np.ones(n_smooth) / n_smooth, mode="same") if len(c) >= 3 else c
        found = _peak(times, smooth, given, config.fragment_peak_width)
        if found is None:
            missing += 1
            for t_i in members:
                plans[t_i] = None
            continue
        inside = np.flatnonzero((times >= found[0] - 1e-9) & (times <= found[1] + 1e-9))
        for t_i in members:
            plans[t_i] = (order, [inside]) if len(inside) else None
        # cut by the acquisition: the half-maximum span reaches a scan with no scan of the
        # channel before (after) it in the whole file
        apex = int(np.argmax(np.where((times >= found[0] - 1e-9) & (times <= found[1] + 1e-9),
                                      smooth, -np.inf)))
        lo, hi = _half_max_span(smooth, apex)
        every = target_scans(table, replace(run, usable_from=None), replace(
            targets[members[0]], rt_window=None), config)
        all_times = table.time[every]
        if len(all_times) and ((lo == 0 and times[0] <= all_times.min() + 1e-9)
                               or (hi == len(times) - 1 and times[-1] >= all_times.max() - 1e-9)):
            cut.update(members)
    (log.debug if quiet else log.info)(
        "%s: fragment peaks found for %d channels%s; typical peak width %.1f s",
        Path(f.path).name, len(groups) - missing,
        f" ({missing} without signal: no spectrum)" if missing else "", run_width)
    return plans, cut


def instrument_record(f) -> dict | None:
    """What a scan file says about its instrument: ``model`` and ``resolving_power_mz`` (the
    m/z its resolving power is quoted at; NaN when the model is unknown) plus the distinct
    recorded resolving powers per MS level (``resolving_power``, level -> value, or the values
    joined with ``/`` when they vary); None when the file records nothing (mzML)."""
    model = getattr(f, "instrument", None)
    table = f.scans()
    resolution = getattr(table, "resolution", None)
    known = resolution is not None and bool(np.isfinite(resolution).any())
    if not model and not known:
        return None
    from ..picking.config import reference_mz

    by_level: dict[str, float | str] = {}
    if known:
        for level in sorted(set(table.ms_level.tolist())):
            values = sorted({float(v) for v in resolution[table.ms_level == level]
                             if np.isfinite(v)})
            if values:
                by_level[str(level)] = (values[0] if len(values) == 1
                                        else "/".join(f"{v:g}" for v in values))
    return {"model": model or None, "resolving_power_mz": reference_mz(model),
            "resolving_power": by_level}


REDUCED_ZERO_SHARE = 0.2  # profile scans with this share of their points exactly 0 are reduced
_PROFILE_SAMPLE = 10  # profile scans looked at per MS level


def _run_tops(mz: np.ndarray, y: np.ndarray, noise_mz: np.ndarray,
              noise: np.ndarray) -> list[float]:
    """The top of each run of non-zero profile points divided by the recorded noise there."""
    nonzero = y > 0
    edges = np.flatnonzero(np.diff(np.r_[0, nonzero.astype(int), 0]))
    keep = noise > 0
    noise_mz, noise = noise_mz[keep], noise[keep]
    if len(noise) < 2:
        return []
    out = []
    for a, b in zip(edges[::2], edges[1::2], strict=True):
        k = a + int(np.argmax(y[a:b]))
        out.append(float(y[k] / np.interp(mz[k], noise_mz, noise)))
    return out


def profile_record(f) -> dict | None:
    """Whether a scan file's profile scans are reduced: stored with the points below the
    instrument's noise threshold set to 0, so that in each scan a peak whose top is below it
    is deleted (Orbitrap "reduced profile"; docs/HISTORY.md items 299 and 300). Per MS level,
    over up to ten profile scans spread through the file (a Thermo raw file's ``FTMS`` scans
    only): the median share of points exactly 0 (``zero_share``) and, when the file records each
    scan's noise (Thermo raw), the 1st percentile of the tops of the runs of non-zero points over
    the recorded noise there (``cut``: the weakest peaks kept). ``fourier_transform``: the
    file's analyser (``f.fourier_transform``; None when the file does not say). ``reduced``: a
    Fourier-transform file with a level's share at :data:`REDUCED_ZERO_SHARE` or more; other
    files' zeros (an ion-counting detector's empty channels, on a Q-TOF 40 % of the points) are
    not this cut. None without profile scans."""
    table = f.scans()
    noise_of = getattr(f, "scan_noise", None)
    ft = getattr(f, "fourier_transform", None)
    thermo_raw = noise_of is not None
    ion_trap = np.array([thermo_raw and not str(s).startswith("FTMS") for s in table.filter],
                        dtype=bool)
    levels: dict[str, dict] = {}
    for level in sorted(set(table.ms_level.tolist())):
        idx = np.flatnonzero((table.ms_level == level) & (table.centroid != 1) & ~ion_trap)
        if not len(idx):
            continue
        shares, tops = [], []
        for i in idx[np.linspace(0, len(idx) - 1, min(_PROFILE_SAMPLE, len(idx))).astype(int)]:
            scan = f.scan(int(i))
            y = np.asarray(scan.intensity, dtype=np.float64)
            if len(y) < 10:
                continue
            shares.append(float(np.mean(y <= 0)))
            if noise_of is not None:
                tops += _run_tops(np.asarray(scan.mz, dtype=np.float64), y, *noise_of(int(i)))
        if shares:
            levels[str(level)] = {"zero_share": round(float(np.median(shares)), 3),
                                  "scans": len(shares)}
            if tops:
                levels[str(level)]["cut"] = round(float(np.quantile(tops, 0.01)), 2)
    if not levels:
        return None
    return {"reduced": bool(ft) and any(v["zero_share"] >= REDUCED_ZERO_SHARE
                                        for v in levels.values()),
            "fourier_transform": ft, "levels": levels}


def reduced_profile_text(records: Sequence[dict | None], *, cut: Mapping | None = None,
                         setting: str | bool = False) -> str | None:
    """One sentence on the reduced profile scans among a dataset's files (``records``: one
    :func:`profile_record` per file) and what hxex does about them: ``cut`` (the read record's
    ``scan_cut``: the files whose spectra were fitted through the cut, and the reduced files
    without recorded noise; None: all files with ``setting`` True, none otherwise) and
    ``setting`` (``[input.scans] scan_cut``). None when no file's are reduced."""
    reduced = [r for r in records if r and r.get("reduced")]
    if not reduced:
        return None
    at = [(level, v) for r in reduced for level, v in r["levels"].items()
          if v["zero_share"] >= REDUCED_ZERO_SHARE]
    levels = "/".join(sorted({level for level, _ in at}, key=int))
    share = float(np.median([v["zero_share"] for _, v in at]))
    cuts = [v["cut"] for _, v in at if "cut" in v]
    cut_text = (f"; the weakest peaks kept are about {np.median(cuts):.1f} x the noise the "
                "files record" if cuts else "")
    return (f"{len(reduced)} of {len(records)} files hold reduced profile scans (MS{levels}: "
            f"{share:.0%} of the points are 0{cut_text}): the instrument deleted, in each scan, "
            "the peaks below its noise threshold, so weak isotope peaks (the heavy side of dim "
            "envelopes, weak fragments) read low or 0 once scans are summed; "
            f"{_correction_text(reduced, cut, setting)} "
            "(guide: Inputs, Reduced profile data)")


def _files(n: int, of: int) -> str:
    """``'the reduced file'``, ``'the 17 reduced files'`` or ``'3 of the 17 reduced files'``."""
    if of == 1:
        return "the reduced file"
    return f"the {of} reduced files" if n == of else f"{n} of the {of} reduced files"


def _correction_text(reduced, cut: Mapping | None, setting) -> str:
    """What hxex does about the reduced files' cut, for :func:`reduced_profile_text` (every
    spectrum of a file alike, MS1 peptides and fragment ions: PLAN Next steps 24)."""
    if setting is False:
        return "hxex fits without allowing for this cut ([input.scans] scan_cut = false)"
    n_cut = len(cut["files"]) if cut is not None else (len(reduced) if setting is True else 0)
    n_none = len(cut.get("no_noise", ())) if cut is not None else 0
    parts = []
    if n_cut:
        parts.append(f"hxex fits the spectra of {_files(n_cut, len(reduced))} through this cut "
                     "([input.scans] scan_cut)")
    if n_none:
        verb = "records" if n_none == 1 else "record"
        parts.append(f"{_files(n_none, len(reduced))} {verb} no noise, so the spectra of "
                     "those files are fitted without allowing for it (read the Thermo raw "
                     "files, or convert them with ThermoRawFileParser's -N)")
    if not parts:
        parts.append("hxex fits without allowing for this cut")
    return "; ".join(parts)


def mzml_series_targets(source: Mapping) -> dict[int, MzmlTarget]:
    """The target (entry, MS level, activation, precursor) of every series (``data_id``) of
    spectra read by :func:`read_mzml` or :func:`hxex.io.read_thermo`, from their ``source`` (or
    a bundle's ``spectra_source``)."""
    if source.get("reader") not in SCAN_READERS:
        raise ValueError(f"not an mzML or Thermo read: reader {source.get('reader')!r}")
    targets = [MzmlTarget.from_dict(t) for t in source["targets"]]
    return {int(s["data_id"]): targets[int(s["target"])] for s in source["series"]}


def envelope_groups(source: Mapping | None) -> dict[int, tuple]:
    """The conditions of one ion, for a shared envelope (``EnvelopeConfig.share``): every series
    (``data_id``) of a read by :func:`read_mzml` or :func:`hxex.io.read_thermo` mapped to a key
    that series share when they differ only in their scan filters (``filter_contains``,
    ``filter_excludes``) or the fragment list's label: the same sample, ion (peptide, ion type
    and modifications), charge, parent, MS level, activation, pre-activation, precursor and
    retention window. Empty for other reads (each series then has its own envelope)."""
    if not source or source.get("reader") not in SCAN_READERS:
        return {}
    targets = [MzmlTarget.from_dict(t) for t in source["targets"]]
    out: dict[int, tuple] = {}
    for s in source["series"]:
        t = targets[int(s["target"])]
        e = t.entry
        out[int(s["data_id"])] = (
            str(s["sample"]), e.peptide, e.modification, int(e.charge),
            e.extra.get("parent_peptide"), e.extra.get("parent_range"), t.ms_level,
            t.activation, t.preactivation, t.precursor_mz, t.precursor_charge, t.parent_mz,
            t.rt_window, t.parent_precursor,
        )
    return out


def elution_cut_spectra(source: Mapping | None) -> list[str]:
    """The spectra (ids) flagged ``elution_cut`` in a read record (``find_fragment_peak``)."""
    return list(((source or {}).get("fragment_peaks") or {}).get("elution_cut", ()))


def fragment_series(source: Mapping | None) -> set[int]:
    """The series (``data_id``) of a read by :func:`read_mzml` or :func:`hxex.io.read_thermo`
    that are fragment ions (their target made by :func:`hxex.fragments.fragment_targets`,
    including the parent-type ions seen in the fragment scans). Empty for other reads."""
    if not source or source.get("reader") not in SCAN_READERS:
        return set()
    return {d for d, t in mzml_series_targets(source).items() if "fragment" in t.entry.extra}


def read_mzml_source(
    source: Mapping,
    *,
    directory: str | Path | None = None,
    data_root: str | Path | None = None,
    on_change: str = "warn",
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    workers: int | None = None,
    converted: str | Path | None = None,
) -> SpectrumSet:
    """Repeat the read recorded in the ``source`` of spectra made by :func:`read_mzml` (from the
    spectra themselves, a spectra file or a results bundle).

    A file is looked up by name in ``directory`` when given (for data that has moved, or a
    record of names only), else at its recorded path, relative paths being taken relative to
    ``data_root`` (or the working directory). Each file's size and checksum
    (:func:`file_identity`) are compared with the record. A file that changed (data updated
    between runs) is read with a warning (``on_change='warn'``, the default) or refused
    (``'error'``, :class:`MzmlError`); either way the new spectra's ``source`` records the file
    as it is now, with the identity it had before under ``previous``, so the change stays
    visible in their spectra files and bundles. Unchanged, the record stays as it was.
    ``workers``: as :func:`read_mzml`'s. A Waters ``.raw`` folder is read from the mzML it was
    converted to (the record's ``converted`` folder, or ``converted`` when given); it is not
    converted again here."""
    return _repeat_read(_MZML, source, directory=directory, data_root=data_root,
                        on_change=on_change, progress=progress, cancel=cancel, workers=workers,
                        converted=converted)


def _repeat_read(
    fmt: _ScanFormat,
    source: Mapping,
    *,
    directory: str | Path | None,
    data_root: str | Path | None,
    on_change: str,
    progress: ProgressHook | None,
    cancel: CancelHook | None,
    workers: int | None = None,
    converted: str | Path | None = None,
) -> SpectrumSet:
    """:func:`read_mzml_source` for the format ``fmt``."""
    from .msconvert import recorded_mzml

    if source.get("reader") != fmt.reader:
        raise ValueError(f"not {fmt.what} read: reader {source.get('reader')!r}")
    if on_change not in CHANGE_ACTIONS:
        raise ValueError(f"on_change must be one of {', '.join(CHANGE_ACTIONS)}")
    runs = [MzmlRun.from_dict(r) for r in source["runs"]]  # "series" is derived, not an input
    files = list(source.get("files") or [])[:len(runs)]
    files += [None] * (len(runs) - len(files))  # a record (edited by hand) short of entries
    root = None if data_root is None else Path(data_root)
    opened, identities = [], []
    for r, known in zip(runs, files, strict=True):
        check_cancel(cancel)
        p = Path(r.path)
        mzml = recorded_mzml(source, str(r.path), converted)
        if directory is not None:
            p = Path(directory) / ((known or {}).get("name") or _run_file_name(r.path))
        elif mzml is not None:  # a Waters .raw folder: the mzML it was converted to
            p = mzml if mzml.is_absolute() or root is None else root / mzml
        elif not p.is_absolute() and root is not None:
            p = root / p
        if not p.is_file():
            raise fmt.error(f"{p} not found (give the directory that holds the data files"
                            + ("; a Waters .raw folder's mzML is converted again by hxex run"
                               if mzml is not None else "") + ")")
        now = compare_identity(p, known, on_change, fmt.error)
        opened.append(p)
        identities.append(now)
    recorded = [str(r.path) for r in runs]  # as the original read recorded them
    runs_of: dict[Path, set] = {}
    for p, was in zip(opened, recorded, strict=True):
        runs_of.setdefault(p.resolve(), set()).add(was)
    for p, was in runs_of.items():
        if len(was) > 1:  # one file for runs that read different files
            raise fmt.error(f"{p} would be read for the runs of {', '.join(sorted(was))}, which "
                            "were different files: give a directory that holds them apart, or "
                            "read the input again")
    spectra = _read_runs(
        fmt, runs, opened, recorded, identities, source.get("record_paths", "path"),
        [MzmlTarget.from_dict(t) for t in source["targets"]],
        project=source["project"], config=MzmlConfig.from_dict(source["config"]),
        picker=PickerConfig.from_dict(source["picker"]),
        registry=chem.ModificationRegistry.from_dict(source["registry"]),
        progress=progress, cancel=cancel, tie=bool(source.get(SAMPLES_TIE, False)),
        elution_windows=[ElutionWindow.from_dict(w) for w in source.get("elution_windows")
                         or []],
        workers=workers,
    )
    if "converted" in source:  # the Waters .raw folders read through their mzML
        spectra = replace(spectra, source={**(spectra.source or {}),
                                           "converted": source["converted"]})
    return spectra
