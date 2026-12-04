# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/saturation_correction: the standalone tool for detector saturation in Waters ion-mobility
runs. It is not part of the package, but it uses hxex (envelopes, the read stage), so these tests
keep it working as hxex changes: a known compression of one peptide's drift-bin cells undone in a
written mzML that hxex reads, the response measured and recognised from cells, the project-file
route through hxex's read stage, and the refusal of a run that does not compress."""
import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from hxex.io import MzmlFile
from hxex.picking import plan_bins
from test_mzml import CHARGE, PEPTIDE, write_mzml

TOOL = Path(__file__).resolve().parents[1] / "tools" / "saturation_correction"
_spec = importlib.util.spec_from_file_location("saturation_correction",
                                               TOOL / "saturation_correction.py")
sc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sc)

PLAN = plan_bins(PEPTIDE, CHARGE)
MZ = np.asarray(PLAN.pred_mz, float)
_SHAPE = np.asarray(PLAN.clusters[0], float)[: len(MZ)]
NATURAL = np.zeros(len(MZ))  # the positions beyond the natural envelope hold room for deuterium
NATURAL[: len(_SHAPE)] = _SHAPE / _SHAPE.max()
DRIFT = 0.0692 * np.arange(12)  # ms, one value per drift bin
TIMES = 0.5 + 0.01 * np.arange(24)  # minutes
OTHER = 400.0  # an ion no row names: never touched


def compress(x):
    """A saturating response of a drift-bin point to its own height (as the compressing
    acquisitions show): exact below 6,000, flattening above."""
    x = np.asarray(x, float)
    u = np.clip(x - 6000.0, 0, None)
    return np.where(x < 6000.0, x, 6000.0 + u / (1 + u / 30000.0))


def gain(x):
    x = np.asarray(x, float)
    return x * (1 + 0.6 * np.clip(x - 6000.0, 0, None) / (x + 20000.0))


def _peak(center, height):
    """A Gaussian of 45 ppm FWHM sampled at half-sigma steps, zero at +-5 sigma (its area over
    1.0645 FWHM is its height, the tool's unit)."""
    sd = 45e-6 * center / 2.3548
    x = center + sd * np.r_[-5.0, np.arange(-4.0, 4.01, 0.5), 5.0]
    y = height * np.exp(-0.5 * ((x - center) / sd) ** 2)
    y[[0, -1]] = 0.0
    return x, y


def _scans(response, top=120000.0):
    """The peptide eluting over the scans and drifting over bins 2-10, each isotope position of
    each (scan, drift bin) cell read through ``response``; a constant unrelated ion beside it."""
    scans = []
    for k, t in enumerate(TIMES):
        mz, y, d = [], [], []
        for b in range(2, 11):
            cell = top * np.exp(-0.5 * ((k - 12) / 3) ** 2) * np.exp(-0.5 * ((b - 6) / 1.5) ** 2)
            for pmz, share in zip(MZ, NATURAL, strict=True):
                if cell * share < 1:
                    continue
                x, v = _peak(pmz, float(response(cell * share)))
                mz.append(x)
                y.append(v)
                d.append(np.full(len(x), DRIFT[b]))
            x, v = _peak(OTHER, 5e4)
            mz.append(x)
            y.append(v)
            d.append(np.full(len(x), DRIFT[b]))
        scans.append({"mz": np.concatenate(mz), "intensity": np.concatenate(y),
                      "mobility": np.concatenate(d), "time": float(t)})
    return scans


def _row(path):
    return dict(seq=PEPTIDE, z=CHARGE, start=1, state="S", time="0s", role="UN", t0=TIMES[4],
                t1=TIMES[20], drift=("ms", DRIFT[2] - 0.01, DRIFT[10] + 0.01), shift=0.0,
                inty=1.0, path=str(path))


def _grid(response):
    cen = np.sqrt(sc.EDGES[:-1] * sc.EDGES[1:])
    return sc.inversion_grid(cen, response(cen) / cen)


def _envelope(path):
    """The summed envelope inside the window, read back with the tool's own extraction."""
    rows = [_row(path)]
    targets, _ = sc.targets_of(rows)
    _, _, scans, drifts, _, _ = sc.read_scans(str(path), targets)
    sc.resolve_bins(targets, drifts)
    times = np.array([s["t"] for s in scans])
    a, inside_t, inside_d, _, _ = sc.extract(targets[0], scans, times, 0.0)
    return np.clip(a, 0, None)[inside_t][:, inside_d].sum((0, 1))


def _tv(s):
    return 0.5 * np.abs(s / s.sum() - NATURAL / NATURAL.sum()).sum()


@pytest.mark.parametrize("indexed", [True, False])
def test_a_known_compression_is_undone_in_a_file_hxex_reads(tmp_path, indexed):
    plain = write_mzml(tmp_path / "a.mzML", _scans(compress), indexed=indexed)
    pg, og = _grid(compress)
    out = tmp_path / "out"
    result = sc.correct_file(("a.mzML", str(plain), [_row(plain)], pg, og, 2e4, str(out)))
    fixed = out / "a.mzML"
    assert result["points_touched"] > 0 and result["records"][0]["modelled_share"] > 0
    # the compressed envelope is far from natural abundance, the corrected one on it
    assert _tv(_envelope(plain)) > 0.03
    assert _tv(_envelope(fixed)) < 0.01
    # hxex reads the corrected file (index rebuilt): the same scans, the same m/z, the
    # unrelated ion untouched, the peptide brighter
    a, b = MzmlFile(plain), MzmlFile(fixed)
    assert len(a.scans()) == len(b.scans())
    for i in (0, 12, 23):
        sa, sb = a.scan(i), b.scan(i)
        np.testing.assert_array_equal(sa.mz, sb.mz)
        near = np.abs(sa.mz - OTHER) < 0.1
        np.testing.assert_allclose(sa.intensity[near], sb.intensity[near], rtol=1e-6)
    assert b.scan(12).intensity.sum() > a.scan(12).intensity.sum()
    # a corrected file is not corrected again
    with pytest.raises(SystemExit, match="corrected already"):
        sc.correct_file(("a.mzML", str(fixed), [_row(fixed)], pg, og, 2e4,
                         str(tmp_path / "again")))


def _cells(response, n_ions=12, seed=0):
    """Undeuterated ions as the check sees them: (scan, drift bin, position) areas read through
    ``response``, over a wide range of brightness."""
    rng = np.random.default_rng(seed)
    ions = []
    for _ in range(n_ions):
        top = 10 ** rng.uniform(3.3, 5.3, size=(30, 10))
        ions.append((response(top[:, :, None] * NATURAL[None, None, :]), NATURAL))
    return ions


@pytest.mark.parametrize("response, sign", [(compress, "compression"), (gain, "gain")])
def test_the_response_is_measured_and_its_sign_read(response, sign):
    cen, g, n = sc.curve_from(_cells(response))
    band = (cen >= 1e4) & (cen <= 1e5) & np.isfinite(g)
    mid = np.average(g[band], weights=n[band])
    assert (mid < 0.85) if sign == "compression" else (mid > 1.15)
    if sign == "compression":  # the grid inverts the response where correct uses it
        pg, og = sc.inversion_grid(cen, g)
        x = np.array([3e3, 1e4, 2e4])
        np.testing.assert_allclose(np.interp(compress(x), og, pg), x, rtol=0.05)


def test_a_project_file_gives_hxex_windows_and_drift_ranges(tmp_path):
    write_mzml(tmp_path / "un1.mzML", _scans(compress, top=3e4), indexed=True)
    (tmp_path / "peptides.csv").write_text(
        "peptide,peptide_range,start_seq,end_seq,charge,rt_start,rt_end\n"
        f"{PEPTIDE},0001-0010,1,10,{CHARGE},{TIMES[4]:.4f},{TIMES[20]:.4f}\n")
    (tmp_path / "hxex.toml").write_text('project = "p"\n\n[input]\nformat = "mzml"\n'
                                        'peptides = "peptides.csv"\n\n[[input.runs]]\n'
                                        'path = "un1.mzML"\nsample = "S"\nrole = "undeut"\n')
    by_file = sc.from_project(tmp_path / "hxex.toml")
    path, rows = by_file["un1.mzML"]
    assert Path(path) == tmp_path / "un1.mzML" and len(rows) == 1
    r = rows[0]
    assert (r["seq"], r["z"], r["role"]) == (PEPTIDE, CHARGE, "UN")
    assert r["t0"] == pytest.approx(TIMES[4], abs=0.01) and r["t1"] == pytest.approx(TIMES[20],
                                                                                    abs=0.01)
    # the drift range hxex measured covers the peptide's drift peak (bin 6)
    assert r["drift"][0] == "ms" and r["drift"][1] <= DRIFT[6] <= r["drift"][2]


def test_a_run_that_does_not_compress_is_not_corrected(tmp_path):
    response = tmp_path / "response.json"
    response.write_text(json.dumps({"verdict": "gain"}))
    args = argparse.Namespace(response=str(response), project=None, table=None, mzml=None,
                              files=None, out=str(tmp_path / "out"), only=None, onset=2e4,
                              jobs=1)
    with pytest.raises(SystemExit, match="gain is not correctable"):
        sc.cmd_correct(args)
    assert not (tmp_path / "out").exists()
