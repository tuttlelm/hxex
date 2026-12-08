# SPDX-License-Identifier: GPL-3.0-or-later
"""The instrument's per-scan cut measured from the dataset's own undeuterated spectra
(hxex.io.cut_response; PLAN Next steps 24): the response fitted from readings, a read that
measures it and carries it in every spectrum's record (the built-in response, with a warning,
where it cannot), the bundle's columns, and the fit reading each measurement through its own
response."""

import dataclasses

import numpy as np
import pyarrow as pa
import pytest
import torch
from scipy.special import expit

from hxex.fit import Measurements, ScanCut
from hxex.io._arrow import _cut_columns, _cuts, _record_columns, _records
from hxex.io.cut_response import (
    CutResponse,
    add_readings,
    fit_response,
    new_bands,
    responses_text,
    scan_readings,
    scan_type_of,
)
from hxex.model.mixture import cut_reading
from hxex.spectra import CUT_HALF, CUT_STEEPNESS, UNDEUT, ScanRecord


def _readings(rng, half, steepness, n=4000):
    """Readings drawn from a response: peaks of expected height mu over the noise, each kept
    with probability m(mu) and read with 10 % scatter."""
    mu = np.exp(rng.uniform(np.log(0.1), np.log(300.0), n))
    kept = rng.random(n) < 1.0 / (1.0 + (half / mu) ** steepness)
    return mu, np.where(kept, 1.0 + 0.1 * rng.standard_normal(n), 0.0)


def test_the_response_is_fitted_from_the_readings_and_falls_back_without_enough():
    rng = np.random.default_rng(0)
    bands = new_bands()
    add_readings(bands, *_readings(rng, 3.0, 2.5))
    r = fit_response(bands, "ms1 R60000", 40)
    assert r.measured and r.scan_type == "ms1 R60000" and r.n_spectra == 40
    assert r.half == pytest.approx(3.0, rel=0.15) and r.steepness == pytest.approx(2.5, rel=0.3)
    assert r.plateau == pytest.approx(1.0, abs=0.05)
    assert CutResponse.from_dict(r.to_dict()).to_dict() == r.to_dict()
    # too few readings, or none on one side of the cut: the built-in response, with the reason
    few = new_bands()
    add_readings(few, *_readings(rng, 3.0, 2.5, n=100))
    fallback = fit_response(few, "ms2 etd", 3)
    assert not fallback.measured and (fallback.half, fallback.steepness) == (
        CUT_HALF, CUT_STEEPNESS)
    assert "readings" in fallback.reason and fallback.n_readings == int(few[0].sum())
    bright = new_bands()
    mu = np.exp(rng.uniform(np.log(10.0), np.log(300.0), 2000))
    add_readings(bright, mu, np.ones_like(mu))
    assert "below the cut" in fit_response(bright, "ms1", 9).reason
    text = responses_text([r, fallback])
    assert "ms1 R60000: half the signal kept at" in text and "built-in response" in text
    assert scan_type_of(2, ("electron transfer dissociation",), 30000.4) == (
        "ms2 electron transfer dissociation R30000")
    assert scan_type_of(1, (), float("nan")) == "ms1"


def test_one_scans_readings_take_the_tallest_envelope_peak_as_the_reference():
    shape = np.array([1.0, 0.6, 0.3, 0.1])
    pred = 500.0 + 0.5 * np.arange(6)
    tops = np.array([100.0, 60.0, 0.0, 10.0, 5.0, 5.0])  # the third peak deleted
    points = np.concatenate([p + np.array([-0.002, 0.0, 0.002]) for p in pred])
    heights = np.concatenate([t * np.array([0.9, 1.0, 0.9]) for t in tops])
    order = np.argsort(points)
    mz, y = points[order], heights[order]
    noise = np.full(6, 2.0)
    mu, reading = scan_readings(mz, y, pred, 0.01, shape, noise)
    np.testing.assert_allclose(mu, [30.0, 15.0, 5.0])  # expected over the noise, no reference
    np.testing.assert_allclose(reading, [1.0, 0.0, 1.0])
    # a reference under 20 x the noise gives nothing
    assert scan_readings(mz, y, pred, 0.01, shape, np.full(6, 10.0))[0].size == 0


def test_the_cut_reading_takes_each_measurements_own_response():
    pred = torch.tensor([[10.0, 10.0], [3.0, 3.0]], dtype=torch.float64)  # (B, M)
    w = torch.tensor([[1.0], [1.0]], dtype=torch.float64)
    c = torch.zeros(2, 2, 1, dtype=torch.float64)  # sigma 1 in every scan
    same = cut_reading(pred, w, c)
    per = cut_reading(pred, w, c, torch.tensor([CUT_HALF, 3.0], dtype=torch.float64),
                      torch.tensor([CUT_STEEPNESS, 4.0], dtype=torch.float64))
    np.testing.assert_allclose(per[:, 0].numpy(), same[:, 0].numpy())
    expect = pred[:, 1].numpy() * expit(4.0 * (np.log(pred[:, 1].numpy()) - np.log(3.0)))
    np.testing.assert_allclose(per[:, 1].numpy(), expect)
    # a batch made from cuts carries the responses, and the fit's curves read through them
    bins = [np.arange(3, dtype=float)] * 2
    cuts = [ScanCut(np.array([1.0]), np.ones((3, 1)), 3.0, 4.0),
            ScanCut(np.array([1.0]), np.ones((3, 1)))]
    data = Measurements.from_arrays(bins, [np.ones(3)] * 2, [None] * 2, [4.0] * 2, scan_cut=cuts)
    assert data.scan_cut[0].scaled(1.0)[2:] == (3.0, 4.0)
    assert data.scan_cut[1].scaled(2.0)[2:] == (CUT_HALF, CUT_STEEPNESS)


def test_the_bundle_columns_carry_the_response_and_old_bundles_take_the_built_in_one():
    rec = ScanRecord(np.array([0.5, 0.5]), np.array([500.0, 501.0]), np.ones((2, 2)),
                     "ms1 R60000", 2.5, 3.5)
    t = pa.table({**_record_columns([rec, None]), "spectrum_id": ["a", "b"]})
    back = _records(t)
    assert back[1] is None and (back[0].scan_type, back[0].half, back[0].steepness) == (
        "ms1 R60000", 2.5, 3.5)
    assert back[0].at(np.array([500.5])).half == 2.5
    cuts = [ScanCut(np.array([1.0]), np.ones((2, 1)), 2.5, 3.5), None]
    bins = [np.arange(2.0), np.arange(2.0)]
    t = pa.table({**_cut_columns(cuts), "spectrum_id": ["a", "b"]})
    got = _cuts(t, bins)
    assert got[1] is None and (got[0].half, got[0].steepness) == (2.5, 3.5)
    # columns written before the response was measured: the built-in response
    old = t.drop_columns(["cut_half", "cut_steepness"])
    assert _cuts(old, bins)[0].half == CUT_HALF and _cuts(old, bins)[0].steepness == (
        CUT_STEEPNESS)
    old_rec = pa.table({k: v for k, v in _record_columns([rec]).items()
                        if k in ("scan_weights", "scan_noise_mz", "scan_noise")})
    assert _records(old_rec)[0].scan_type == "" and _records(old_rec)[0].half == CUT_HALF


def _cut_scans(scans, level, noise):
    """``scans`` as an instrument that deletes every point below ``level`` times the recorded
    ``noise`` stores them (reduced profile: zeros around what is kept)."""
    out = []
    for s in scans:
        y = np.asarray(s["intensity"], float)
        out.append({**s, "intensity": np.where(y >= level * noise, y, 0.0)})
    from test_thermo import _reduced

    return _reduced(out)


def _ms1_run(apex, sigma=6.0, step=0.1, end=60.0, charges=(2, 3)):
    """MS1 scans of the undeuterated test peptide eluting at ``apex`` s at ``charges``: its
    natural-abundance envelope at every scan's height."""
    from hxex.picking import plan_bins
    from test_mzml import PEPTIDE, _peaks_at

    ions = []
    for z in charges:
        plan = plan_bins(PEPTIDE, z)
        shape = np.asarray(plan.clusters[0], dtype=float)
        ions.append((np.asarray(plan.pred_mz, dtype=float)[: len(shape)], shape / shape.max()))
    scans = []
    for t in np.arange(0.0, end + 1e-9, step):
        h = 1e5 * np.exp(-0.5 * ((t - apex) / sigma) ** 2)
        mz, y = [], []
        for pred, shape in ions:
            a, b = _peaks_at(pred, h * shape)
            mz += a
            y += b
        mz = np.concatenate(mz) if mz else np.array([ions[0][0][0]])
        y = np.concatenate(y) if y else np.array([0.0])
        order = np.argsort(mz)
        scans.append({"mz": mz[order], "intensity": y[order], "time": t / 60.0,  # minutes
                      "filter": "FTMS + p ESI Full ms", "resolution": 60000.0})
    return scans


def test_a_read_measures_the_response_from_its_undeuterated_spectra(tmp_path, monkeypatch,
                                                                     caplog):
    """A dataset whose undeuterated spectra are summed from reduced scans gives each scan type
    its own response (here an instrument deleting every peak below 3 times the noise): every
    spectrum of that scan type, labelled runs included, carries it; the read record lists it;
    a dataset without undeuterated spectra keeps the built-in response and warns."""
    from hxex.io import thermo
    from hxex.io.mzml import MzmlRun, MzmlTarget
    from hxex.io.thermo import read_thermo
    from test_mzml import ENTRY, _with_rt
    from test_thermo import NoiseReader

    noise = 1e3

    class Cut3(NoiseReader):
        noise_level = noise

    scans = _cut_scans(_ms1_run(30.0), 3.0, noise)
    files = {}
    for name in ("un.raw", "lab.raw"):
        files[name] = tmp_path / name
        files[name].write_bytes(b"not really a raw file")
    monkeypatch.setattr(thermo, "_open_reader", lambda path, thermo_dir: Cut3(scans))
    targets = [MzmlTarget(_with_rt(ENTRY, 30.0 / 60, z), rt_window=(10.0, 50.0))
               for z in (2, 3)]
    runs = [MzmlRun(path=str(files["un.raw"]), sample="S", role=UNDEUT),
            MzmlRun(path=str(files["lab.raw"]), sample="S", time=60.0)]
    with caplog.at_level("INFO", logger="hxex.io.mzml"):
        read = read_thermo(runs, targets, project="p", thermo_dir="dlls")
    got = read.source["cut_response"]
    assert len(got) == 1 and got[0]["measured"] and got[0]["scan_type"] == "ms1 R60000"
    assert 2.4 < got[0]["half"] < 3.6 and got[0]["n_spectra"] == 2
    assert got[0]["n_readings"] >= 300
    assert all(r is not None and r.half == pytest.approx(got[0]["half"], abs=1e-4)
               and r.scan_type == "ms1 R60000" for r in read.scans)  # the record rounds
    assert any("half the signal kept at" in r.getMessage() for r in caplog.records)
    # the labelled run alone: nothing to measure from, the built-in response, a warning
    caplog.clear()
    with caplog.at_level("WARNING", logger="hxex.io.mzml"):
        alone = read_thermo(runs[1:], targets, project="p", thermo_dir="dlls")
    got = alone.source["cut_response"]
    assert len(got) == 1 and not got[0]["measured"] and got[0]["half"] == CUT_HALF
    assert all(r.half == CUT_HALF for r in alone.scans)
    assert any("built-in response" in r.getMessage() and "stands in" in r.getMessage()
               for r in caplog.records)
    assert dataclasses.replace(alone.scans[0], half=2.0).at(np.array([500.0])).half == 2.0


def test_the_polish_keeps_each_measurements_response_when_others_are_done():
    """The polish takes converged measurements out every five iterations; the rest keep their
    own response (the narrowing once dropped it for the built-in one)."""
    from hxex.fit.polish import lm_polish
    from hxex.model import Backend, MixtureBatch, PaddedBatch, shape_weights

    cpu = Backend("cpu", "float64")
    bins = np.arange(12, dtype=float)
    shape = np.array([0.6, 0.3, 0.1])
    lc = np.zeros((len(bins), 1))  # sigma 1 in the one scan
    cut = [(np.array([1.0]), lc, 2.0, 3.0), (np.array([1.0]), lc, 6.0, 4.5)]

    def model(obs, start):
        batch = PaddedBatch.from_arrays([bins, bins], obs, [10.0, 10.0], cpu, cut=cut)
        return MixtureBatch(batch, shape_weights([shape, shape], 1, cpu),
                            cpu.tensor([[start[0][0]], [start[1][0]]]),
                            cpu.tensor([[start[0][1]], [start[1][1]]]),
                            cpu.tensor([[start[0][2]], [start[1][2]]])), batch.obs

    truth = [(np.log(400.0), 0.0, -1.0), (np.log(300.0), 0.5, 0.0)]
    exact, _ = model([np.zeros(len(bins))] * 2, truth)
    obs = exact.predict().detach().numpy()
    obs = [obs[: len(bins), 0], obs[: len(bins), 1] + np.random.default_rng(0).normal(0, 2, 12)]
    # the first starts at its exact answer (done at the first check), the second away from it
    m, o = model(obs, [truth[0], (np.log(60.0), -1.5, 1.5)])
    losses = lm_polish(m, o, 60, max_step=0.05)  # small steps: still moving after the first is out
    with torch.no_grad():
        np.testing.assert_allclose(losses, m.nll(o).numpy(), rtol=1e-9, atol=1e-9)
