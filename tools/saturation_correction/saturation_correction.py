# SPDX-License-Identifier: GPL-3.0-or-later
"""Detector saturation in Waters ion-mobility HDX runs: recognise it (check) and undo it (correct).

Not part of the hxex package: a standalone tool in the hxex repository (tools/saturation_correction;
its README says what it does, why, and what it was checked against). It uses hxex (its isotope
envelopes and, for a project file, its read stage): run it with the Python that has hxex installed.

Input: an hxex project file (format = "mzml") that reads the plain files, or, compatible, an
HDExaminer All Results table with the folder of mzML files. The mzML files are written by msconvert
with --combineIonMobilitySpectra (a "raw ion mobility array" beside m/z and intensity).

  check    The scan-to-scan variance of each drift-bin point against its level, per file, and the
           undeuterated controls' response (reading over natural-abundance prediction) by predicted
           height per drift bin: compression (saturation), gain, or neither. Writes response.json
           (read by correct) and response.png.
  correct  Only after check found compression. Per ion and file, the (scan, drift bin) cells are
           inverted through the measured response below the onset (20,000 per drift bin) and fitted
           as brightness x envelope (rank 1); points at or above the onset take the fitted value.
           The raw points under each corrected position are rescaled in a copy of the mzML, which
           hxex reads like the original. Writes OUT/<file>.mzML (same names), corrections.csv,
           corrections.json.

usage:
  saturation_correction.py check   hxex.toml [--all] [--out response.json] [-j N]
  saturation_correction.py correct hxex.toml --response response.json --out OUTDIR
                                   [--only FILE ...] [--onset 20000] [-j N]
  (or --table ALLRESULTS.csv --mzml DIR [--files MAP] in place of the project file)
"""

import argparse
import base64
import csv
import hashlib
import json
import multiprocessing as mp
import os
import re
import time
import zlib
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

if __name__ in ("__main__", "__mp_main__"):  # the tool's own processes: one thread each
    for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(_k, "1")

import numpy as np  # noqa: E402

VERSION = "1"
FWHM_PPM = 45.0  # Waters peak width used for the areas (measured 37-45 ppm per drift bin)
K_AREA = 1.5  # area window +- K_AREA x FWHM
EXTRA_BINS = 3  # drift bins added each side of the ion's range
EDGES = np.logspace(np.log10(2e3), np.log10(1e6), 25)  # bands of predicted height per drift bin
FLAT_BELOW = (
    6e3  # g is taken as 1 below this predicted height (A1: the curve's low end moves dim points)
)
ONSET = 2e4  # A3's onset: points at or above it are not used, they take the fitted value
REF_LO, REF_HI, REF_MIN = (
    0.02,
    0.12,
    200.0,
)  # far-tail reference positions (share of the tallest), min area
VAR_MIN, VAR_FIT_MAX = 20.0, 2e3  # variance check: counting fit on points 20-2,000
VAR_SIGN = (5e3, 3e4)  # the sign is read here: where correct works (the onset is 2e4)
VAR_EDGES = np.logspace(1, 5.5, 28)
MIN_BAND = 200  # readings needed in a band

_SPECTRUM = re.compile(rb"<spectrum ")
_ARRAY = re.compile(rb"<binaryDataArray\b.*?</binaryDataArray>", re.S)
_BINARY = re.compile(rb"<binary>(.*?)</binary>", re.S)


# --- mzML -----------------------------------------------------------------------------------------
_FLOAT64 = b'accession="MS:1000523"'  # 64-bit float (else 32-bit, MS:1000521)
_ZLIB = b'accession="MS:1000574"'  # zlib compression (else none, MS:1000576)
_NUMPRESS = (b"MS:1002312", b"MS:1002313", b"MS:1002314")  # MS-Numpress: not read


def _decode(block):
    if any(m in block for m in _NUMPRESS):
        raise ValueError("MS-Numpress compression is not read (convert without it)")
    raw = base64.b64decode(_BINARY.search(block).group(1))
    if _ZLIB in block:
        raw = zlib.decompress(raw)
    return np.frombuffer(raw, dtype="<f8" if _FLOAT64 in block else "<f4")


def _encode_into(block, values):
    """``block`` (one binaryDataArray) with its values replaced, same precision and compression."""
    dtype = "<f8" if _FLOAT64 in block else "<f4"
    raw = np.asarray(values, dtype=dtype).tobytes()
    if _ZLIB in block:
        raw = zlib.compress(raw)
    data = base64.b64encode(raw)
    out = _BINARY.sub(lambda _: b"<binary>" + data + b"</binary>", block, count=1)
    return re.sub(rb'encodedLength="\d+"', b'encodedLength="%d"' % len(data), out, count=1)


# each array by its PSI-MS accession or its name: m/z, intensity, raw ion mobility (drift time)
_KINDS = {
    b"m/z array": (b"MS:1000514", b'name="m/z array"'),
    b"intensity array": (b"MS:1000515", b'name="intensity array"'),
    b"raw ion mobility array": (b"MS:1003007", b'name="raw ion mobility array"'),
}


def _named_arrays(block):
    named = {}
    for a in _ARRAY.findall(block):
        for key, marks in _KINDS.items():
            if any(m in a for m in marks):
                named[key] = a
    return named


def read_scans(path, targets):
    """The MS1 scans of a combined ion-mobility mzML, keeping only the points that can belong to a
    target (inside one of its widened time windows and m/z ranges). Returns (bytes, blocks, scans,
    drifts): blocks = (start, end) of every <spectrum>; scans = dicts with time, block number, kept
    original indices, m/z, intensity and drift index (sorted by m/z)."""
    data = open(path, "rb").read()
    if not any(m in data[:2_000_000] for m in _KINDS[b"raw ion mobility array"]):
        raise SystemExit(
            f"{path}: no ion mobility array (convert with msconvert --combineIonMobilitySpectra)"
        )
    corrected = b'id="saturation_correction"' in data[: data.find(b"<spectrum ")]
    tw = (
        np.array([(t["w0"], t["w1"], t["lo"], t["hi"]) for t in targets])
        if targets
        else np.zeros((0, 4))
    )
    blocks, scans, drift_parts, bad = [], [], [], 0
    pos = 0
    end_list = data.find(b"</spectrumList>")
    while True:
        s = data.find(b"<spectrum ", pos, end_list)
        if s < 0:
            break
        e = data.index(b"</spectrum>", s) + len(b"</spectrum>")
        blocks.append((s, e))
        pos = e
        blk = data[s:e]
        if b'ms level" value="1"' not in blk:
            continue
        t = float(blk.split(b'name="scan start time" value="')[1].split(b'"')[0])
        act = tw[(tw[:, 0] <= t) & (tw[:, 1] >= t)] if len(tw) else tw
        if not len(act):
            # drift values of every MS1 scan, so the drift bins are numbered as in the whole file
            try:
                drift_parts.append(
                    np.unique(_decode(_named_arrays(blk)[b"raw ion mobility array"]))
                )
            except Exception:
                pass
            continue
        try:
            named = _named_arrays(blk)
            m = _decode(named[b"m/z array"]).astype(float)
            d = _decode(named[b"raw ion mobility array"])
            y = _decode(named[b"intensity array"])
        except Exception as err:  # a corrupt scan in the raw file: left as it is, said so
            print(
                f"{os.path.basename(path)}: scan at {t:.3f} min unreadable "
                f"({type(err).__name__}), left as is"
            )
            bad += 1
            continue
        lo, hi = act[:, 2], act[:, 3]
        o = np.argsort(lo)
        lo, hi = lo[o], np.maximum.accumulate(hi[o])
        k = np.searchsorted(lo, m, side="right") - 1
        keep = (k >= 0) & (m <= hi[np.clip(k, 0, None)])
        idx = np.flatnonzero(keep).astype(np.int64)  # zeros kept: they bound the areas
        oo = np.argsort(m[idx], kind="stable")
        idx = idx[oo]
        scans.append(
            dict(
                t=t,
                block=len(blocks) - 1,
                idx=idx,
                m=m[idx],
                y=y[idx].astype(float),
                d=d[idx],
                n=len(m),
            )
        )
        drift_parts.append(np.unique(d))
    drifts = np.unique(np.concatenate(drift_parts)) if drift_parts else np.zeros(0)
    for sc in scans:
        sc["b"] = np.searchsorted(drifts, sc.pop("d")).astype(np.int32)
    return data, blocks, scans, drifts, bad, corrected


# --- inputs ---------------------------------------------------------------------------------------
# Every source gives, per scan file, one row per ion: seq, z, start, state, time (label), role (UN /
# FD / labelled), t0, t1 (retention window, min), drift (("bins", first, last) or ("ms", start, end)
# or None = every bin), shift (m/z added to the prediction), inty (brightness, to pick ions for the
# axis offset).


def load_source(args):
    """{file name: (path, [ion rows])} and a description of the source."""
    if args.project and (args.table or args.mzml):
        raise SystemExit("give an hxex project file, or --table with --mzml, not both")
    if args.project:
        return from_project(args.project), os.path.abspath(args.project)
    if not (args.table and args.mzml):
        raise SystemExit(
            'give an hxex project file (format = "mzml"), '
            "or --table and --mzml (an HDExaminer All Results table)"
        )
    return from_hdexaminer(args.table, args.mzml, args.files), os.path.abspath(args.table)


def from_project(path):
    """An hxex project file reading combined ion-mobility mzML: its peptide table,
    rt_elution_windows table and [[input.runs]]. The files are read by hxex's own read stage, so
    each ion's retention window and drift range are the ones hxex reads, including the ones it finds
    itself (drift_gate "auto", find_peak)."""
    import logging

    from hxex.config import load_project, read_input

    logging.basicConfig(level=logging.WARNING, format="%(message)s")
    project = load_project(path)
    inp = project.input
    if inp.format != "mzml":
        raise SystemExit(
            f"{path}: [input] format is {inp.format!r}; the tool reads combined ion-mobility mzML"
        )
    if inp.fragments:
        raise SystemExit(
            f"{path}: a project with fragment ions; the tool corrects MS1 peptides only"
        )
    root = Path(inp.data_root) if inp.data_root is not None else Path(path).resolve().parent
    where = {}
    for run in inp.runs:
        p = Path(run.path)
        where[(run.sample, p.name)] = str(p if p.is_absolute() else root / p)
    print(
        f"{path}: reading the project's {len(inp.runs)} runs with hxex (windows and drift ranges "
        f"as hxex finds them)"
    )
    s = read_input(project)
    by, seen, skipped = defaultdict(list), set(), 0
    for i, sid in enumerate(s.spectrum_id):
        name = str(sid).split(":", 1)[-1].split("/")[1]
        file = where.get((str(s.sample[i]), name))
        t0, t1, d0, d1 = (float(a[i]) for a in (s.rt_start, s.rt_end, s.drift_start, s.drift_end))
        if file is None or not (np.isfinite(t0) and np.isfinite(t1)):
            skipped += 1
            continue
        drift = ("ms", d0, d1) if np.isfinite(d0) and np.isfinite(d1) else None
        r = str(s.role[i]) if s.role is not None else ""
        role = {"undeut": "UN", "fulldeut": "FD"}.get(r, "labelled")
        key = (file, str(s.peptide[i]), int(s.charge[i]), t0, t1, drift)
        if key in seen:  # a file shared by samples: its ion once
            continue
        seen.add(key)
        y = s.intensity[s.offsets[i] : s.offsets[i + 1]]
        by[os.path.basename(file)].append(
            dict(
                seq=str(s.peptide[i]),
                z=int(s.charge[i]),
                start=int(s.start_seq[i]),
                state=str(s.sample[i]),
                time=r if role != "labelled" else f"{float(s.time[i]):g} s",
                role=role,
                t0=t0,
                t1=t1,
                drift=drift,
                shift=0.0,
                inty=float(np.sum(y)),
                path=file,
            )
        )
    if skipped:
        print(f"{path}: {skipped} spectra without a file or a retention window left out")
    return {name: (rows[0]["path"], rows) for name, rows in by.items()}


def from_hdexaminer(table, mzml, files=None):
    """An HDExaminer All Results table (compatible input): Experiment, Sequence, Charge, Deut Time,
    Actual RT, IMS Range (drift bins counted from 0); optional m/z Shift, Max Inty, Start, Protein
    State. A file is MZML/<Experiment>.mzML unless FILES maps experiments to files (two columns, tab
    or comma)."""
    with open(table, encoding="latin-1", newline="") as fh:
        rows = list(csv.DictReader(fh))
    need = {"Experiment", "Sequence", "Charge", "Deut Time", "Actual RT", "IMS Range"}
    missing = need - set(rows[0]) if rows else need
    if missing:
        raise SystemExit(
            f"{table}: not an HDExaminer All Results table (missing {', '.join(sorted(missing))})"
        )
    names = {}
    if files:
        for line in open(files):
            parts = re.split(r"[\t,]", line.strip())
            if len(parts) >= 2:
                names[parts[0]] = parts[1] if parts[1].endswith(".mzML") else parts[1] + ".mzML"
    by, absent, skipped = defaultdict(list), set(), 0
    num = lambda v: float(v) if v not in ("", "n/a", None) else 0.0  # noqa: E731
    for r in rows:
        file = os.path.join(mzml, names.get(r["Experiment"], r["Experiment"] + ".mzML"))
        if not os.path.exists(file):
            absent.add(r["Experiment"])
            continue
        try:
            t0, t1 = (float(v) for v in r["Actual RT"].split("-"))
            b0, b1 = (int(v) for v in r["IMS Range"].split("-"))
        except ValueError:
            skipped += 1
            continue
        by[os.path.basename(file)].append(
            dict(
                seq=r["Sequence"],
                z=int(r["Charge"]),
                start=r.get("Start", ""),
                state=r.get("Protein State", ""),
                time=r["Deut Time"],
                role=role_of(r["Deut Time"]),
                t0=t0,
                t1=t1,
                drift=("bins", b0, b1),
                shift=num(r.get("m/z Shift")),
                inty=num(r.get("Max Inty")),
                path=file,
            )
        )
    if absent or skipped:
        print(
            f"{table}: {len(absent)} experiments without a file, {skipped} rows without a window "
            f"left out"
        )
    return {name: (rows[0]["path"], rows) for name, rows in by.items()}


def role_of(deut_time):
    t = str(deut_time).strip()
    if t.upper().startswith("FD") or t.lower().startswith("full"):
        return "FD"
    try:
        return "UN" if float(t.rstrip("sS")) == 0 else "labelled"
    except ValueError:
        return "labelled"


def targets_of(rows):
    from hxex import chem
    from hxex.picking.config import PickerConfig
    from hxex.picking.pick import plan_bins

    cfg = PickerConfig()
    out, skipped = [], 0
    for ri, r in enumerate(rows):
        try:
            plan = plan_bins(r["seq"], r["z"], config=cfg, registry=chem.DEFAULT_MODIFICATIONS)
        except Exception:
            skipped += 1
            continue
        mz = np.asarray(plan.pred_mz, float) + r["shift"]
        shape = np.asarray(plan.clusters[0], float)[: len(mz)]
        t0, t1 = r["t0"], r["t1"]
        w = t1 - t0
        out.append(
            dict(
                row=ri,
                seq=r["seq"],
                z=r["z"],
                start=r["start"],
                state=r["state"],
                time=r["time"],
                role=r["role"],
                t0=t0,
                t1=t1,
                w0=t0 - w / 2,
                w1=t1 + w / 2,
                drift=r["drift"],
                mz0=mz,
                shape=shape,
                lo=mz[0] * (1 - 200e-6) - 1.0,
                hi=mz[-1] * (1 + 200e-6) + 1.0,
                inty=r["inty"],
            )
        )
    return out, skipped


def resolve_bins(targets, drifts):
    """Drift ranges as the file's bin numbers (b0, b1): ms ranges take every bin whose drift time is
    inside."""
    last = max(len(drifts) - 1, 0)
    for t in targets:
        d = t["drift"]
        if d is None:
            t["b0"], t["b1"] = 0, last
        elif d[0] == "bins":
            t["b0"], t["b1"] = d[1], d[2]
        else:
            t["b0"] = int(np.searchsorted(drifts, d[1] - 1e-9, side="left"))
            t["b1"] = int(np.searchsorted(drifts, d[2] + 1e-9, side="right")) - 1


# --- extraction -----------------------------------------------------------------------------------
def axis_offset(targets, scans):
    """The file's m/z axis offset (ppm): median best offset of the 25 brightest ions, inside their
    windows."""
    times = np.array([s["t"] for s in scans])
    best = []
    for tg in sorted(targets, key=lambda t: -t["inty"])[:25]:
        M, Y = [], []
        for si in np.flatnonzero((times >= tg["t0"]) & (times <= tg["t1"])):
            sc = scans[si]
            i0, i1 = np.searchsorted(sc["m"], [tg["mz0"][0] - 1, tg["mz0"][-1] + 1])
            k = slice(i0, i1)
            bb = sc["b"][k]
            sel = (bb >= tg["b0"]) & (bb <= tg["b1"])
            M.append(sc["m"][k][sel])
            Y.append(sc["y"][k][sel])
        if not M:
            continue
        m, y = np.concatenate(M), np.concatenate(Y)
        if y.sum() <= 0:
            continue
        trial = np.arange(-150, 150.01, 1.0)
        mz0 = tg["mz0"]
        score = [
            y[np.abs(m[:, None] - mz0[None, :] * (1 + q * 1e-6)).min(1) <= 15e-6 * m].sum()
            for q in trial
        ]
        best.append(trial[int(np.argmax(score))])
    return (float(np.median(best)) if best else 0.0), len(best)


def extract(tg, scans, times, ppm, keep_points=False):
    """A[scan, drift bin, position] over the widened window; with keep_points the raw points under
    each (scan, drift bin, position) as (scan number, original indices)."""
    mz = tg["mz0"] * (1 + ppm * 1e-6)
    z, npos = tg["z"], len(mz)
    d0, d1 = max(tg["b0"] - EXTRA_BINS, 0), tg["b1"] + EXTRA_BINS
    nd = d1 - d0 + 1
    half = np.minimum(K_AREA * FWHM_PPM * 1e-6 * mz, 0.45 / z)
    lo, hi = mz[0] - 1.0, mz[-1] + 1.0
    sel = np.flatnonzero((times >= tg["w0"]) & (times <= tg["w1"]))
    A = np.zeros((len(sel), nd, npos))
    pts = {}
    for j, si in enumerate(sel):
        sc = scans[si]
        i0, i1 = np.searchsorted(sc["m"], [lo, hi])
        m, y, b = sc["m"][i0:i1], sc["y"][i0:i1], sc["b"][i0:i1]
        kb = (b >= d0) & (b <= d1)
        for d in np.unique(b[kb]):
            q = np.flatnonzero(b == d)
            mm, yy = m[q], y[q]
            g, inv = np.unique(mm, return_inverse=True)
            summed = np.bincount(inv, weights=yy, minlength=len(g))
            if len(g) > 1:
                trapezoids = 0.5 * (summed[1:] + summed[:-1]) * np.diff(g)
                cum = np.concatenate([[0.0], np.cumsum(trapezoids)])
                A[j, d - d0] = np.interp(mz + half, g, cum) - np.interp(mz - half, g, cum)
            if keep_points:
                for p in range(npos):
                    w = q[np.abs(mm - mz[p]) <= half[p]]
                    if len(w):
                        pts[(j, d - d0, p)] = (si, sc["idx"][i0:i1][w])
    A /= 1.0645 * FWHM_PPM * 1e-6 * mz
    tt = times[sel]
    inside_t = (tt >= tg["t0"]) & (tt <= tg["t1"])
    inside_d = (np.arange(d0, d1 + 1) >= tg["b0"]) & (np.arange(d0, d1 + 1) <= tg["b1"])
    return A, inside_t, inside_d, sel, pts


def natural(tg, npos):
    t = np.zeros(npos)
    n = min(npos, len(tg["shape"]))
    t[:n] = tg["shape"][:n]
    return t / t.max()


# --- check ----------------------------------------------------------------------------------------
def variance_sums(A_list):
    """Second differences of neighbouring scans per drift-bin point: sums by band of the three
    scans' mean."""
    nb = len(VAR_EDGES) - 1
    num, den, cnt = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    for A in A_list:
        if A.shape[0] < 3:
            continue
        d = A[1:-1] - 0.5 * (A[:-2] + A[2:])
        m = (A[1:-1] + A[:-2] + A[2:]) / 3
        ok = (A[1:-1] > 0) & (A[:-2] > 0) & (A[2:] > 0)
        j = np.digitize(m[ok], VAR_EDGES) - 1
        k = (j >= 0) & (j < nb)
        np.add.at(num, j[k], d[ok][k] ** 2 / 1.5)
        np.add.at(den, j[k], m[ok][k])
        np.add.at(cnt, j[k], 1)
    return num, den, cnt


def variance_table(num, den, cnt):
    from scipy.optimize import nnls

    use = (
        (cnt >= MIN_BAND)
        & (den / np.maximum(cnt, 1) >= VAR_MIN)
        & (den / np.maximum(cnt, 1) <= VAR_FIT_MAX)
    )
    out = dict(
        bands=[],
        b=None,
        a2=None,
        c=None,
        verdict="too dim to tell",
        bright_ratio=None,
        departs=None,
    )
    if use.sum() < 3:
        return out
    var, mean = num[use] / cnt[use], den[use] / cnt[use]
    X = np.c_[np.ones(use.sum()), mean, mean**2]
    w = np.sqrt(cnt[use]) / var
    (a2, b, c2), _ = nnls(X * w[:, None], var * w)
    out.update(a2=float(a2), b=float(b), c=float(np.sqrt(c2)))
    bright = []
    for i in np.flatnonzero(cnt >= MIN_BAND):
        mm, vv = den[i] / cnt[i], num[i] / cnt[i]
        fv = a2 + b * mm + c2 * mm**2
        out["bands"].append(
            dict(mean=float(mm), var=float(vv), fit=float(fv), ratio=float(vv / fv), n=int(cnt[i]))
        )
        if VAR_SIGN[0] <= mm <= VAR_SIGN[1]:
            bright.append((mm, vv / fv, cnt[i]))
    if bright:
        r = float(
            np.exp(np.average(np.log([x[1] for x in bright]), weights=[x[2] for x in bright]))
        )
        out["bright_ratio"] = r
        out["verdict"] = "compression" if r < 0.7 else "gain" if r > 1.15 else "no clear distortion"
        # where it departs: first band from the counting range up whose ratio leaves 1 by 15 % for
        # good
        rs = [(x["mean"], x["ratio"]) for x in out["bands"] if x["mean"] > VAR_FIT_MAX / 2]
        for i, (mm, _) in enumerate(rs):
            if all(abs(q - 1) > 0.15 for _, q in rs[i:]):
                out["departs"] = mm
                break
    return out


def curve_sums(ions):
    """Natural-abundance response by predicted height per drift bin (bins_recover2.py curve())."""
    num, den, cnt = np.zeros(len(EDGES) - 1), np.zeros(len(EDGES) - 1), np.zeros(len(EDGES) - 1)
    for A, t in ions:
        ref = (t >= REF_LO) & (t <= REF_HI)
        if not ref.any():
            continue
        s = A[:, :, ref].sum(2)
        C = np.where(s >= REF_MIN, s / t[ref].sum(), np.nan)
        use = (t >= REF_LO) & ~ref
        P = C[:, :, None] * t[None, None, :]
        ok = np.isfinite(P) & use[None, None, :]
        j = np.digitize(P[ok], EDGES) - 1
        k = (j >= 0) & (j < len(num))
        np.add.at(num, j[k], A[ok][k])
        np.add.at(den, j[k], P[ok][k])
        np.add.at(cnt, j[k], 1)
    return num, den, cnt


def check_file(job):
    """One file: axis offset, variance check over every ion, and (undeuterated rows) the ions'
    inside cells."""
    exp, path, rows = job
    t_start = time.time()
    targets, skipped = targets_of(rows)
    data, blocks, scans, drifts, bad, corrected = read_scans(path, targets)
    del data
    resolve_bins(targets, drifts)
    times = np.array([s["t"] for s in scans])
    ppm, n_off = axis_offset(targets, scans)
    A_all, un_ions, tops = [], [], defaultdict(list)
    for tg in targets:
        A, it, idd, sel, _ = extract(tg, scans, times, ppm)
        if not A.size:
            continue
        A = np.clip(A, 0, None)
        A_all.append(A.reshape(A.shape[0], -1))
        inner = A[it][:, idd]
        if inner.size and inner.sum() > 0:
            tops[tg["role"]].append(float(inner.max()))
            if tg["role"] == "UN":
                un_ions.append((inner.astype(np.float32), natural(tg, A.shape[2])))
    vs = variance_sums(A_all)
    return dict(
        experiment=exp,
        path=path,
        ppm=ppm,
        offset_ions=n_off,
        ions=len(targets),
        skipped_rows=skipped,
        unreadable_scans=bad,
        already_corrected=corrected,
        var_sums=[v.tolist() for v in vs],
        un_ions=un_ions,
        tops=dict(tops),
        seconds=time.time() - t_start,
    )


def curve_from(ions):
    num, den, cnt = curve_sums(ions)
    good = cnt >= MIN_BAND
    cen = np.sqrt(EDGES[:-1] * EDGES[1:])
    return cen, np.where(good, num / np.where(den > 0, den, 1), np.nan), cnt


def inversion_grid(cen, g):
    """Predicted <-> observed height per drift bin for the correction (as make_specexport.py: g = 1
    below FLAT_BELOW, never above 1, observed height made non-decreasing, flat steps dropped)."""
    ok = np.isfinite(g)
    c, gg = cen[ok], g[ok]
    gg = np.where(c < FLAT_BELOW, 1.0, np.minimum(gg, 1.0))
    obs = np.maximum.accumulate(gg * c)
    pg, og = np.r_[0.0, c], np.r_[0.0, obs]
    keep = np.r_[True, np.diff(og) > 0]
    return pg[keep], og[keep]


def cmd_check(args):
    by_file, source = load_source(args)
    exps = sorted(by_file)
    roles = {e: {r["role"] for r in by_file[e][1]} for e in exps}
    if not args.all:
        exps = [e for e in exps if roles[e] & {"UN", "FD"}]
    if not any("UN" in roles[e] for e in exps):
        raise SystemExit("no undeuterated control file found: the response curve needs them")
    print(f"check: {len(exps)} files ({'every file' if args.all else 'controls'}) from {source}")
    jobs = [(e, by_file[e][0], by_file[e][1]) for e in exps]
    results = []
    with ProcessPoolExecutor(
        args.jobs, mp_context=mp.get_context("spawn"), initializer=_one_thread
    ) as ex:
        for r in ex.map(check_file, jobs):
            vt = variance_table(*(np.array(v) for v in r["var_sums"]))
            r["variance"] = vt
            print(
                f"  {r['experiment']}: axis {r['ppm']:+.1f} ppm, {r['ions']} ions, one ion = "
                f"{vt['b'] or float('nan'):.1f}, variance/counting at 5e3-3e4 "
                f"{vt['bright_ratio'] or float('nan'):.2f}: "
                f"{vt['verdict']} ({r['seconds']:.0f} s)"
            )
            if r["already_corrected"]:
                print(f"    {r['experiment']} was corrected by this tool already")
            results.append(r)
    # undeuterated controls together: the response curve, all ions and halves
    ions = [x for r in results for x in r["un_ions"]]
    cen, g_all, n_all = curve_from(ions)
    _, g_a, _ = curve_from(ions[0::2])
    _, g_b, _ = curve_from(ions[1::2])
    band = (cen >= 1e4) & (cen <= 1e5) & np.isfinite(g_all)
    g_mid = float(np.average(g_all[band], weights=n_all[band])) if band.any() else None
    curve_verdict = (
        "too dim to tell"
        if g_mid is None
        else "compression"
        if g_mid < 0.85
        else "gain"
        if g_mid > 1.15
        else "no clear distortion"
    )
    ctl = [r for r in results if roles[r["experiment"]] & {"UN", "FD"}]
    pooled = variance_table(
        *(np.sum([np.array(r["var_sums"][i]) for r in ctl], 0) for i in range(3))
    )
    # the curve decides; the controls' variance must not point the other way (below 1 = fluctuations
    # squashed)
    r = pooled["bright_ratio"]
    if curve_verdict == "compression":
        verdict = "compression" if r is None or r < 1 else "unclear"
    elif curve_verdict == "gain":
        verdict = "gain" if r is None or r > 1 else "unclear"
    else:
        verdict = (
            curve_verdict
            if pooled["verdict"] in (curve_verdict, "too dim to tell", "no clear distortion")
            else "unclear"
        )
    pg, og = inversion_grid(cen, g_all)
    leaves = next(
        (
            float(c)
            for c, x in zip(cen, g_all, strict=True)
            if np.isfinite(x) and abs(x - 1) > 0.05 and c >= FLAT_BELOW
        ),
        None,
    )
    tops = defaultdict(list)
    for r in results:
        for k, v in r["tops"].items():
            tops[k] += v
    bright = {
        k: dict(
            n=len(v),
            above_1e4=float(np.mean(np.array(v) >= 1e4)),
            above_2e4=float(np.mean(np.array(v) >= 2e4)),
        )
        for k, v in tops.items()
    }
    b_ion = pooled["b"]
    out = dict(
        tool="saturation_correction.py",
        version=VERSION,
        made=time.strftime("%Y-%m-%d %H:%M"),
        source=source,
        settings=dict(
            fwhm_ppm=FWHM_PPM, k_area=K_AREA, extra_bins=EXTRA_BINS, flat_below=FLAT_BELOW
        ),
        verdict=verdict,
        curve_verdict=curve_verdict,
        curve_mid=g_mid,
        variance_verdict=pooled["verdict"],
        one_ion=b_ion,
        curve_leaves_1=leaves,
        curve=dict(
            predicted=cen.tolist(),
            g=_nan(g_all),
            g_half1=_nan(g_a),
            g_half2=_nan(g_b),
            n=n_all.tolist(),
            undeuterated_ions=len(ions),
        ),
        inversion=dict(predicted=pg.tolist(), observed=og.tolist()),
        controls_variance=pooled,
        brightest_drift_bin_point=bright,
        files={
            r["experiment"]: dict(
                path=os.path.abspath(r["path"]),
                roles=sorted(roles[r["experiment"]]),
                axis_ppm=r["ppm"],
                ions=r["ions"],
                skipped_rows=r["skipped_rows"],
                unreadable_scans=r["unreadable_scans"],
                variance=r["variance"],
            )
            for r in results
        },
    )
    with open(args.out, "w") as fh:
        json.dump(out, fh, indent=1)
    _report_check(out)
    _figure_check(out, os.path.splitext(args.out)[0] + ".png")


def _nan(a):
    return [None if not np.isfinite(x) else float(x) for x in a]


def _report_check(out):
    c = out["curve"]
    print(
        f"\nundeuterated controls: {c['undeuterated_ions']} ions; response g by predicted height "
        f"per drift bin"
        " (all / half 1 / half 2):"
    )
    columns = (c["predicted"], c["g"], c["g_half1"], c["g_half2"], c["n"])
    for p, g, a, b, n in zip(*columns, strict=True):
        if g is not None:
            f = lambda x: f"{x:.2f}" if x is not None else "  - "  # noqa: E731
            print(f"  {p:9.3g}  {f(g)} / {f(a)} / {f(b)}  ({int(n)})")
    v = out["controls_variance"]
    print(
        f"controls' scan-to-scan variance: one ion = {v['b'] or float('nan'):.1f} units, "
        f"variance/counting at 5e3-3e4 "
        f"{v['bright_ratio'] or float('nan'):.2f} ({v['verdict']}), departs from "
        f"~{v['departs'] or float('nan'):.3g}"
    )
    for role, x in sorted(out["brightest_drift_bin_point"].items()):
        print(
            f"  {role}: {x['n']} measurements, brightest drift-bin point >= 1e4 in "
            f"{100 * x['above_1e4']:.0f} %, "
            f">= 2e4 in {100 * x['above_2e4']:.0f} %"
        )
    msg = {
        "compression": "COMPRESSION (saturation): correct can undo it from these raw files",
        "gain": "GAIN (bright points read high): not correctable (measured); keep the brightest "
        "drift-bin point "
        "below ~2e4 for multimodal work",
        "no clear distortion": "no clear distortion in the measured brightness range: nothing to "
        "correct",
        "too dim to tell": "too few bright points to tell: nothing to correct",
        "unclear": "the curve and the variance disagree: not corrected; look at response.png",
    }[out["verdict"]]
    print(f"verdict: {msg} (curve {out['curve_verdict']}, variance {out['variance_verdict']})")


def _figure_check(out, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    c = out["curve"]
    p = np.array(c["predicted"])
    for key, style, lab in (
        ("g", "-o", "all ions"),
        ("g_half1", ":", "half 1"),
        ("g_half2", "--", "half 2"),
    ):
        g = np.array([np.nan if x is None else x for x in c[key]])
        a1.plot(p, g, style, color="k" if key == "g" else "0.5", ms=3, label=lab)
    a1.axhline(1, color="0.8", lw=0.8)
    a1.set_xscale("log")
    a1.set_xlabel("predicted height per drift bin")
    a1.set_ylabel("reading / natural-abundance prediction")
    a1.set_title(f"undeuterated controls ({c['undeuterated_ions']} ions)")
    a1.legend(frameon=False)
    for f in out["files"].values():
        bands = f["variance"]["bands"]
        if bands:
            a2.plot(
                [b["mean"] for b in bands],
                [b["ratio"] for b in bands],
                lw=0.8,
                color="C0" if "UN" in f["roles"] else "C1" if "FD" in f["roles"] else "C2",
                alpha=0.6,
            )
    a2.axhline(1, color="0.8", lw=0.8)
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_xlabel("drift-bin point (mean of three scans)")
    a2.set_ylabel("scan-to-scan variance / counting fit")
    a2.set_title("per file: undeuterated (blue), FD (orange), labelled (green)")
    fig.suptitle(f"verdict: {out['verdict']}")
    fig.savefig(path, dpi=150)
    print(f"wrote {path}")


# --- correct --------------------------------------------------------------------------------------
def rank1(X, keep, rounds=100):
    p = np.where(keep, X, 0).sum(0) + 1e-9
    b = np.ones(X.shape[0])
    for _ in range(rounds):
        b = np.where(keep, X, 0).sum(1) / np.maximum((keep * p).sum(1), 1e-12)
        p = np.where(keep, X, 0).sum(0) / np.maximum((keep * b[:, None]).sum(0), 1e-12)
    return p, b


def correct_cells(A, inside_t, inside_d, pg, og, onset):
    """Corrected areas for every (scan, drift bin, position) of one ion, and its bookkeeping."""
    C = A.copy()
    inv = lambda X: np.interp(X, og, pg)  # noqa: E731
    below = A < onset
    # outside the ion's window: invert below the onset, leave the rest
    C = np.where(below, inv(A), A)
    info = dict(
        cells=0, modelled_share=0.0, dead_positions=0, cells_without_kept=0, left_bright_outside=0
    )
    ii = np.ix_(np.flatnonzero(inside_t), np.flatnonzero(inside_d))
    X3 = A[ii]
    if X3.size:
        X = X3.reshape(-1, X3.shape[2])
        live_rows = X.sum(1) > 0
        Xl = X[live_rows]
        if len(Xl):
            keep = Xl < onset
            Xc = np.where(keep, inv(Xl), 0.0)
            p, b = rank1(Xc, keep)
            Cl = np.where(keep, Xc, b[:, None] * p[None, :])
            dead = keep.sum(0) == 0
            nokeep = (keep & (Xl > 0)).sum(1) == 0
            if dead.any() or nokeep.any():
                live = ~dead & (Xl.sum(0) > 0)
                good = ~nokeep
                k = (
                    np.median(Cl[good][:, live].sum(0) / Xl[good][:, live].sum(0))
                    if live.any() and good.any()
                    else 1.0
                )
                Cl[:, dead] = Xl[:, dead] * k
                Cl[nokeep] = Xl[nokeep] * k
            info.update(
                cells=int(len(Xl)),
                modelled_share=float(Xl[~keep].sum() / Xl.sum()),
                dead_positions=int(dead.sum()),
                cells_without_kept=int(nokeep.sum()),
            )
            Cf = np.zeros_like(X)
            Cf[live_rows] = Cl
            C[ii] = Cf.reshape(X3.shape)
    outside = np.ones(A.shape[:2], bool)
    outside[ii] = False
    info["left_bright_outside"] = int(((~below) & outside[:, :, None]).sum())
    return C, info


def correct_file(job):
    exp, path, rows, pg, og, onset, out_dir = job
    t_start = time.time()
    targets, skipped = targets_of(rows)
    data, blocks, scans, drifts, bad, corrected = read_scans(path, targets)
    if corrected:
        raise SystemExit(
            f"{path} was corrected already (saturation_correction): correct the original file"
        )
    resolve_bins(targets, drifts)
    times = np.array([s["t"] for s in scans])
    ppm, _ = axis_offset(targets, scans)
    # per scan: original index -> (factor, weight); the brighter claim wins where two ions share a
    # point
    fac = defaultdict(dict)
    rec, conflicts = [], 0
    for tg in targets:
        A, it, idd, sel, pts = extract(tg, scans, times, ppm, keep_points=True)
        if not A.size:
            continue
        A = np.clip(A, 0, None)
        C, info = correct_cells(A, it, idd, pg, og, onset)
        F = np.where(A > 0, C / np.where(A > 0, A, 1), 1.0)
        for (j, d, p), (si, idx) in pts.items():
            f = F[j, d, p]
            if f == 1.0 or not np.isfinite(f):
                continue
            w = A[j, d, p]
            book = fac[si]
            for i in idx.tolist():
                old = book.get(i)
                if old is not None:
                    conflicts += 1
                    if old[1] >= w:
                        continue
                book[i] = (f, w)
        inner = A[it][:, idd]
        Ci = C[it][:, idd]
        rec.append(
            dict(
                experiment=exp,
                sequence=tg["seq"],
                charge=tg["z"],
                start=tg["start"],
                state=tg["state"],
                time=tg["time"],
                role=tg["role"],
                brightest=float(inner.max()) if inner.size else 0.0,
                plain=inner.sum((0, 1)).round(1).tolist() if inner.size else [],
                corrected=Ci.sum((0, 1)).round(1).tolist() if inner.size else [],
                **info,
            )
        )
    # write: every spectrum copied, intensity arrays of touched scans rescaled
    by_block = {scans[si]["block"]: si for si in fac}
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, os.path.basename(path))
    indexed = b"<indexList" in data
    body_end = data.index(b"<indexList") if indexed else len(data)
    head_end = blocks[0][0] if blocks else body_end
    head = _processing_note(data[:head_end], onset)
    sha = hashlib.sha1()
    offsets, chrom = [], []
    touched_points = 0
    with open(out_path + ".part", "wb") as fh:

        def put(b):
            fh.write(b)
            sha.update(b)

        put(head)
        pos = head_end
        for bi, (s, e) in enumerate(blocks):
            put(data[pos:s])
            blk = data[s:e]
            sid = re.search(rb'id="([^"]*)"', blk).group(1)
            offsets.append((sid, fh.tell()))
            si = by_block.get(bi)
            if si is not None:
                blk, n = _rescale(blk, fac[si])
                touched_points += n
            put(blk)
            pos = e
        tail = data[pos:body_end]
        base = fh.tell()
        for m in re.finditer(rb'<chromatogram [^>]*id="([^"]*)"', tail):
            chrom.append((m.group(1), base + m.start()))
        put(tail)
    if indexed:
        _write_index(out_path + ".part", sha, offsets, chrom)
    os.replace(out_path + ".part", out_path)
    return dict(
        experiment=exp,
        out=out_path,
        ppm=ppm,
        ions=len(rec),
        skipped_rows=skipped,
        unreadable_scans=bad,
        scans_touched=len(fac),
        points_touched=touched_points,
        conflicts=conflicts,
        records=rec,
        seconds=time.time() - t_start,
    )


def _write_index(path, sha, offsets, chrom):
    """The index list, its offset and the file's SHA-1 appended to an indexed mzML being written."""
    with open(path, "ab") as fh:

        def put(b):
            fh.write(b)
            sha.update(b)

        index_at = fh.tell()
        idx = [b'<indexList count="%d">\n    <index name="spectrum">\n' % (2 if chrom else 1)]
        idx += [b'      <offset idRef="%s">%d</offset>\n' % (sid, off) for sid, off in offsets]
        idx.append(b"    </index>\n")
        if chrom:
            idx.append(b'    <index name="chromatogram">\n')
            idx += [b'      <offset idRef="%s">%d</offset>\n' % (cid, off) for cid, off in chrom]
            idx.append(b"    </index>\n")
        idx.append(b"  </indexList>\n")
        put(b"".join(idx))
        put(b"  <indexListOffset>%d</indexListOffset>\n  <fileChecksum>" % index_at)
        fh.write(sha.hexdigest().encode() + b"</fileChecksum>\n</indexedmzML>\n")


def _rescale(blk, book):
    named = _named_arrays(blk)
    arr = named[b"intensity array"]
    y = _decode(arr).astype(float).copy()
    idx = np.fromiter(book.keys(), dtype=np.int64, count=len(book))
    f = np.fromiter((v[0] for v in book.values()), dtype=float, count=len(book))
    y[idx] *= f
    new = blk.replace(arr, _encode_into(arr, y), 1)
    if len(y):
        top = int(np.argmax(y))
        mzs = _decode(named[b"m/z array"])
        for name, value in (
            (b"base peak m/z", mzs[top]),
            (b"base peak intensity", y[top]),
            (b"total ion current", y.sum()),
        ):
            new = re.sub(
                rb'(name="%s" value=")[^"]*' % name,
                lambda m, v=value: m.group(1) + (b"%.6g" % v),
                new,
                count=1,
            )
    return new, len(idx)


def _processing_note(head, onset):
    note = (
        b'  <software id="saturation_correction" version="%s">\n'
        b'        <cvParam cvRef="MS" accession="MS:1000799" name="custom unreleased software tool"'
        b' value="saturation_correction.py" />\n      </software>\n    </softwareList>'
        % VERSION.encode()
    )
    if b"</softwareList>" in head:
        head = head.replace(b"</softwareList>", note, 1)
        head = re.sub(
            rb'<softwareList count="(\d+)"',
            lambda m: b'<softwareList count="%d"' % (int(m.group(1)) + 1),
            head,
            count=1,
        )
    proc = (
        b'  <dataProcessing id="saturation_correction">\n'
        b'        <processingMethod order="1" softwareRef="saturation_correction">\n'
        b'          <userParam name="detector saturation" value="undone per drift bin for the '
        b"ions of the table:"
        b' inverted through the measured response below %d, rank-1 fitted at or above it" />\n'
        b"        </processingMethod>\n      </dataProcessing>\n    </dataProcessingList>"
        % int(onset)
    )
    if b"</dataProcessingList>" not in head:  # a file without the lists mzML asks for: add them
        lists = (
            b'<softwareList count="1">'
            + note.replace(b"\n    </softwareList>", b"</softwareList>")
            + b'<dataProcessingList count="1">'
            + proc.replace(b"\n    </dataProcessingList>", b"</dataProcessingList>")
        )
        return head.replace(b"<run ", lists + b"<run ", 1)
    head = head.replace(b"</dataProcessingList>", proc, 1)
    return re.sub(
        rb'<dataProcessingList count="(\d+)"',
        lambda m: b'<dataProcessingList count="%d"' % (int(m.group(1)) + 1),
        head,
        count=1,
    )


def cmd_correct(args):
    resp = json.load(open(args.response))
    if resp.get("verdict") != "compression":
        raise SystemExit(
            f"{args.response}: verdict '{resp.get('verdict')}': only compression (saturation) is "
            "corrected; gain is not correctable and an unclear or undistorted run needs nothing"
        )
    pg, og = (np.array(resp["inversion"][k]) for k in ("predicted", "observed"))
    onset = args.onset
    if og[-1] < onset:
        raise SystemExit(
            f"the measured response reaches only {og[-1]:.0f} per drift bin, below the onset "
            f"{onset:.0f}: give a lower --onset"
        )
    by_file, source = load_source(args)
    if source != resp.get("source"):
        print(f"note: the response was measured from {resp.get('source')}")
    exps = sorted(by_file)
    if args.only:
        want = {x if x.endswith(".mzML") else x + ".mzML" for x in args.only}
        unknown = want - set(exps)
        if unknown:
            raise SystemExit(f"not in the source: {', '.join(sorted(unknown))}")
        exps = sorted(want)
    os.makedirs(args.out, exist_ok=True)
    clash = [e for e in exps if os.path.exists(os.path.join(args.out, e))]
    if clash:
        raise SystemExit(
            f"{args.out} already holds {len(clash)} of these files (e.g. {clash[0]}): "
            "choose another folder or remove them"
        )
    print(
        f"correct: {len(exps)} files -> {args.out}; onset {onset:.0f} per drift bin"
        + (f" (~{onset / resp['one_ion']:.0f} ions)" if resp.get("one_ion") else "")
    )
    jobs = [(e, by_file[e][0], by_file[e][1], pg, og, onset, args.out) for e in exps]
    summary, records = [], []
    with ProcessPoolExecutor(
        args.jobs, mp_context=mp.get_context("spawn"), initializer=_one_thread
    ) as ex:
        for r in ex.map(correct_file, jobs):
            records += r.pop("records")
            summary.append(r)
            print(
                f"  {r['experiment']}: {r['ions']} ions, {r['scans_touched']} scans, "
                f"{r['points_touched']} points "
                f"rescaled, {r['conflicts']} shared points ({r['seconds']:.0f} s)"
            )
    keys = [
        "experiment",
        "state",
        "time",
        "role",
        "start",
        "sequence",
        "charge",
        "brightest",
        "cells",
        "modelled_share",
        "dead_positions",
        "cells_without_kept",
        "left_bright_outside",
    ]
    with open(os.path.join(args.out, "corrections.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["file"] + keys[1:] + ["plain", "corrected"])
        for r in records:
            w.writerow(
                [r[k] if not isinstance(r[k], float) else f"{r[k]:.4g}" for k in keys]
                + [
                    " ".join(f"{x:g}" for x in r["plain"]),
                    " ".join(f"{x:g}" for x in r["corrected"]),
                ]
            )
    with open(os.path.join(args.out, "corrections.json"), "w") as fh:
        json.dump(
            dict(
                tool="saturation_correction.py",
                version=VERSION,
                made=time.strftime("%Y-%m-%d %H:%M"),
                response=os.path.abspath(args.response),
                source=source,
                onset=onset,
                files=summary,
            ),
            fh,
            indent=1,
        )
    n_dead = sum(1 for r in records if r["dead_positions"])
    print(
        f"wrote {len(summary)} files, corrections.csv ({len(records)} ions; {n_dead} with a "
        f"position above the "
        "onset in every cell, scaled from the rest)"
    )


def _one_thread():
    """Each worker: one thread, a lower priority."""
    for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = "1"
    os.nice(5)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("check", "correct"):
        p = sub.add_parser(name)
        p.add_argument(
            "project", nargs="?", help="hxex project file (hxex.toml) reading the plain mzML files"
        )
        p.add_argument("--table", help="or: an HDExaminer All Results table (CSV), with --mzml")
        p.add_argument("--mzml", help="folder of the mzML files (with --table)")
        p.add_argument(
            "--files", help="with --table: experiment-to-file map (two columns, tab or comma)"
        )
        p.add_argument(
            "-j", "--jobs", type=int, default=4, help="files at a time (default 4; ~3 GB each)"
        )
    c = sub.choices["check"]
    c.add_argument("--all", action="store_true", help="every file, not only the controls")
    c.add_argument("--out", default="response.json")
    c = sub.choices["correct"]
    c.add_argument("--response", required=True, help="response.json from check")
    c.add_argument("--out", required=True, help="folder for the corrected files")
    c.add_argument("--only", nargs="+", help="only these files (names, .mzML optional)")
    c.add_argument("--onset", type=float, default=ONSET, help="per drift bin (default 20,000)")
    args = ap.parse_args()
    {"check": cmd_check, "correct": cmd_correct}[args.cmd](args)


if __name__ == "__main__":
    main()
