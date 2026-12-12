# SPDX-License-Identifier: GPL-3.0-or-later
"""The shape misfit of a run (hxex.misfit, hxex.shape_library, HISTORY 461 and 475): the
library measured from the controls by brightness band (its per-bin leftover sized as before the
controls' fits), the population test's null drawn with it (smooth, shared per
ion), the set test's covariance term, the pre-summed proportional term, the dependability
record, and the retired model-error setting."""

import dataclasses

import numpy as np
import pytest
from scipy.stats import binom

from hxex.analysis.set_test import _ion_covariance
from hxex.config import run_config_from
from hxex.dependability import (
    Check,
    band_edges,
    controls_two_check,
    dependability,
    dependability_lines,
    flagged_states,
    library_checks,
    noise_checks,
)
from hxex.fit import FitConfig, Measurements, fit_models
from hxex.fit.measurements import ion_identity
from hxex.misfit import (
    EMPTY,
    MEASURED,
    NONE,
    THIN,
    ShapeBand,
    ShapeLibrary,
    envelope_positions,
    legendre_basis,
    misfit_draw,
    presummed_c,
)
from hxex.model import Backend
from hxex.noise import ControlsNoise, NoiseConfig
from hxex.population_test import simulate_null
from hxex.shape_library import _band_edges, shape_library
from hxex.stages import noise_notes

CPU = Backend("cpu", "float64")
BINS = np.arange(14, dtype=float)
ENVELOPE = binom.pmf(BINS, 13, 0.4)
ENVELOPE = ENVELOPE / ENVELOPE.max()


def test_the_basis_is_orthonormal_and_the_positions_span_the_envelope():
    x = (np.arange(4000) + 0.5) / 4000  # the midpoint rule: exact enough for polynomials
    X = legendre_basis(x, 4)
    np.testing.assert_allclose(X.T @ X / len(x), np.eye(4), atol=1e-5)
    pos = envelope_positions(ENVELOPE)
    assert pos[0] < 0.05 and pos[-1] > 0.95 and np.all(np.diff(pos) > 0)
    np.testing.assert_allclose(envelope_positions(np.zeros(5)), np.linspace(0, 1, 5))


def synthetic_controls(n_ions=30, n_rep=3, top=1e5, b1=5.0, z=2.0, sd_top=0.04, mean_top=-0.01,
                       shared=0.6, seed=0):
    """Controls whose K = 1 fit is the envelope exactly, with a flattened-top misfit (the
    second Legendre component) of sd ``sd_top`` about ``mean_top``, a share ``shared`` of it
    common to an ion's replicates, plus counting noise ``z b1 I``."""
    rng = np.random.default_rng(seed)
    observed, predicted, variances, ions, drawn = [], [], [], [], []
    x = envelope_positions(ENVELOPE)
    basis = legendre_basis(x)
    for ion in range(n_ions):
        a_ion = rng.standard_normal()
        for _ in range(n_rep):
            a = mean_top + sd_top * (np.sqrt(shared) * a_ion
                                     + np.sqrt(1 - shared) * rng.standard_normal())
            pred = top * ENVELOPE
            var = z * b1 * pred
            obs = pred * (1.0 + a * basis[:, 1]) + rng.standard_normal(len(pred)) * np.sqrt(var)
            observed.append(obs)
            predicted.append(pred)
            variances.append(var)
            ions.append(f"ion{ion}")
            drawn.append(a)
    return observed, predicted, variances, ions, drawn


def test_the_library_recovers_the_components_their_sharing_and_the_states():
    obs, pred, var, ions, drawn = synthetic_controls()
    dim = synthetic_controls(n_ions=4, top=1e3, seed=1)  # 12 controls: a thin band
    lib = shape_library(obs + dim[0], pred + dim[1], var + dim[2], ions + dim[3],
                        edges=[0.0, 1e2, 1e4, np.inf])
    assert lib.n_controls == 102 and [b.state for b in lib.bands] == [NONE, THIN, MEASURED]
    bright = lib.bands[2]
    assert bright.n == 90 and bright.n_replicated == 30
    sd = np.sqrt(bright.variances)
    assert sd[1] == pytest.approx(0.04, abs=0.012)  # the flattened top
    assert sd[0] < 0.012 and sd[2] < 0.012  # no tilt, no skew
    # the mean shape: the median of what was drawn (the ions cluster, so it is not -0.01)
    assert bright.mean[1] == pytest.approx(np.median(drawn), abs=0.004)
    assert bright.shared == pytest.approx(0.6, abs=0.25)
    assert bright.perbin_sd < 0.01  # nothing beyond the smooth part but counting
    assert np.isfinite(bright.lag1_real) and np.isfinite(bright.lag1_draw)
    assert not bright.per_bin
    thin = lib.bands[1]
    assert thin.n == 12 and thin.excess_sd >= 0 and np.isnan(thin.shared)
    # which band a spectrum draws from: its own, or the nearest with enough controls
    assert lib.draw_band(5e5) == (bright, MEASURED)
    assert lib.draw_band(2e3) == (thin, THIN)
    assert lib.draw_band(50.0) == (thin, NONE)  # the empty dim band: the nearest
    assert lib.band_of(1e7) is bright
    # the record round-trips; the kept rule
    back = ShapeLibrary.from_dict(lib.to_dict())
    assert back == lib and hash(back) == hash(lib)
    assert lib.close_to(back) and not lib.close_to(ShapeLibrary(lib.bands[:2], 20))
    moved = dataclasses.replace(bright, variances=tuple(v * 1.5 for v in bright.variances))
    assert not lib.close_to(ShapeLibrary((*lib.bands[:2], moved), lib.n_controls))
    # without edges the bands are a factor of three wide from the dimmest control up, thin
    # ones merged: every control here has one top, so one band; spread over two decades the
    # bands follow the powers of three and the dimmest, thin ones merge upwards
    own = shape_library(obs, pred, var, ions)
    assert len(own.bands) == 1 and own.bands[0].n == 90
    rng = np.random.default_rng(1)
    edges = _band_edges(10 ** rng.uniform(3.5, 5.5, 200))
    assert edges[0] == 0.0 and edges[-1] == np.inf
    assert all(abs(np.log(e / 1e3) / np.log(3) - round(np.log(e / 1e3) / np.log(3))) < 1e-9
               for e in edges[1:-1])
    counts = np.histogram(10 ** rng.uniform(3.5, 5.5, 200), bins=edges)[0]
    assert len(edges) >= 4 and (counts >= 20).sum() >= len(counts) - 1
    assert _band_edges(np.array([1e4, 1e4, 1e4])) == [0.0, np.inf]
    assert _band_edges(np.array([1e3] * 25 + [1e6] * 3)) == [0.0, np.inf]
    # controls with too few bins at 5 % of the top are not used
    assert shape_library([np.ones(3)], [np.ones(3)], [np.ones(3)], ["a"]).n_controls == 0


def test_the_null_draw_is_smooth_shared_per_ion_and_falls_back():
    band = ShapeBand(0.0, np.inf, 40, 10, (0.0, -0.01, 0.0), (0.0, 0.05 ** 2, 0.0), 1.0,
                     0.0, float("nan"), 0.05)
    lib = ShapeLibrary((band,), 40)
    curve = 1e5 * ENVELOPE
    g_ion = np.random.default_rng(7)
    one = misfit_draw(curve, lib, 1e5, np.random.default_rng(1), np.random.default_rng(7))
    two = misfit_draw(curve, lib, 1e5, np.random.default_rng(2), g_ion)
    np.testing.assert_allclose(one, two)  # shared 1: the replicates draw the same misfit
    assert np.all(one >= 0) and abs(one.mean() - 1.0) < 0.1
    # smooth: a quadratic in the envelope position (the second component)
    x = envelope_positions(curve)
    fit = np.polyfit(x, one - 1.0, 2)
    np.testing.assert_allclose(np.polyval(fit, x), one - 1.0, atol=1e-9)
    # shared 0: independent
    own = ShapeLibrary((dataclasses.replace(band, shared=0.0),), 40)
    a = misfit_draw(curve, own, 1e5, np.random.default_rng(1), np.random.default_rng(7))
    b = misfit_draw(curve, own, 1e5, np.random.default_rng(2), np.random.default_rng(7))
    assert not np.allclose(a, b)
    # the per-bin leftover adds an independent part
    perbin = ShapeLibrary((dataclasses.replace(band, perbin_sd=0.02, perbin_shared=1.0),), 40)
    c = misfit_draw(curve, perbin, 1e5, np.random.default_rng(1), np.random.default_rng(7))
    assert np.polyfit(x, c - 1.0, 2) is not None and np.std(c - one) > 0.005
    # a thin band: an independent per-bin misfit of its excess
    thin = ShapeLibrary((dataclasses.replace(band, n=8, excess_sd=0.03),), 8)
    d = misfit_draw(curve, thin, 1e5, np.random.default_rng(1), np.random.default_rng(7))
    assert abs(np.std(d) - 0.03) < 0.02
    # nothing to draw
    assert misfit_draw(curve, None, 1e5, np.random.default_rng(1), None) is None
    assert misfit_draw(curve, ShapeLibrary((), 0), 1e5, np.random.default_rng(1), None) is None
    assert misfit_draw(curve, ShapeLibrary((dataclasses.replace(band, n=2),), 2), 1e5,
                       np.random.default_rng(1), None) is None


GAUSS_BINS = np.arange(24, dtype=float)


def _fitted_controls(per_bin, shared, *, n_ions=60, n_rep=3, top=2e4, b1=5.0, z=2.0, seed=0):
    """Controls on a Gaussian envelope with counting noise ``z b1 I`` and a per-bin misfit of sd
    ``per_bin`` (a share ``shared`` of it common to an ion's replicates), each "fitted" by the
    weighted least-squares projection on its three parameters (amplitude, centre, width) as a
    K = 1 fit linearised at the truth: the residuals carry the fit's leverage, as real ones do.
    Returns observed, fitted, variances, ions and the fits' derivatives."""
    rng = np.random.default_rng(seed)
    out = ([], [], [], [], [])
    for ion in range(n_ions):
        g_ion = rng.standard_normal(len(GAUSS_BINS))
        centre, width = 11.0 + rng.uniform(-1, 1), rng.uniform(1.5, 2.0)
        u = (GAUSS_BINS - centre) / width
        p = top * np.exp(-0.5 * u ** 2)
        J = np.stack([p, p * u / width, p * u ** 2 / width], axis=1)
        var = z * b1 * np.maximum(p, 1.0)
        for _ in range(n_rep):
            g = np.sqrt(shared) * g_ion + np.sqrt(1 - shared) * rng.standard_normal(len(p))
            o = p * (1 + per_bin * g) + rng.standard_normal(len(p)) * np.sqrt(var)
            Jw = J / var[:, None]
            fitted = p + J @ np.linalg.solve(J.T @ Jw, Jw.T @ (o - p))
            for box, value in zip(out, (o, fitted, var, f"ion{ion}", J), strict=True):
                box.append(value)
    return out


@pytest.mark.parametrize("per_bin", [0.0, 0.02, 0.04])
def test_the_per_bin_leftover_is_sized_as_before_the_fits(per_bin):
    """The controls' K = 1 fit and the smooth fit each take part of the counting noise and of a
    per-bin misfit: subtracting the full counting variance read a known 4 % as nothing on real
    data, and reads these controls' 4 % as 2.2 to 2.9 %. Allowing for both fits (the K = 1
    fit's derivatives) recovers it, and reads near 0 without one."""
    obs, fit, var, ions, jac = _fitted_controls(per_bin, 0.0)
    band = shape_library(obs, fit, var, ions, jacobians=jac).bands[0]
    assert band.state == MEASURED and band.n == 180
    if per_bin == 0:  # the estimate's floor: its sampling error, clipped at 0
        assert band.perbin_sd < 0.015 and band.excess_sd < 0.015
    else:
        # the estimate's own sampling error is about half a point on 180 controls
        assert band.perbin_sd == pytest.approx(per_bin, abs=0.008)
        assert band.excess_sd == pytest.approx(per_bin, abs=0.008)


@pytest.mark.parametrize(("shared", "low", "high"), [(0.0, 0.0, 0.3), (1.0, 0.8, 1.0)])
def test_the_per_bin_leftovers_shared_share(shared, low, high):
    obs, fit, var, ions, jac = _fitted_controls(0.04, shared, seed=2)
    band = shape_library(obs, fit, var, ions, jacobians=jac).bands[0]
    assert band.perbin_sd == pytest.approx(0.04, abs=0.008)
    assert low <= band.perbin_shared <= high


def test_presummed_c_reads_the_proportional_term_from_bright_controls():
    rng = np.random.default_rng(3)
    obs, pred, var = [], [], []
    for _ in range(300):
        top = 10 ** rng.uniform(5.0, 6.0)
        p = top * ENVELOPE
        counting = 2 * 5.0 * p
        obs.append(p + rng.standard_normal(len(p)) * np.sqrt(counting + (0.03 * p) ** 2))
        pred.append(p)
        var.append(counting)
    c, se, n_groups = presummed_c(obs, pred, var)
    assert c == pytest.approx(0.03, abs=0.008) and n_groups >= 3 and 0 < se < 0.01
    # no group bright enough: not measurable
    dim = [(o * 1e-3, p * 1e-3, v * 1e-3) for o, p, v in zip(obs, pred, var, strict=True)]
    assert presummed_c([d[0] for d in dim], [d[1] for d in dim], [d[2] for d in dim]) == (
        pytest.approx(float("nan"), nan_ok=True), pytest.approx(float("nan"), nan_ok=True), 0)
    # at the counting level the term reads 0
    plain = [p + rng.standard_normal(len(p)) * np.sqrt(v) for p, v in zip(pred, var, strict=True)]
    assert presummed_c(plain, pred, var)[0] < 0.01


def test_the_set_test_adds_the_covariance_of_an_ions_draws():
    d = np.arange(20, dtype=float)
    assert _ion_covariance({"ion": [d, d]}) == pytest.approx(np.var(d, ddof=1))
    assert _ion_covariance({"a": [d], "b": [d]}) == 0.0
    e = d.copy()
    e[:5] = np.nan
    assert _ion_covariance({"ion": [d, e]}) == pytest.approx(np.var(d[5:], ddof=1))
    assert _ion_covariance({"ion": [d, np.full(20, np.nan)]}) == 0.0


def test_the_ion_of_a_measurement_drops_the_replicate_and_the_label():
    fields = ["S", "PEPTIDE", "", "1", "8", "2", "3", "60.0", "", "f1.xlsx"]
    assert ion_identity("\x1f".join(fields)) == "\x1f".join(fields[:6] + fields[7:9])
    assert ion_identity("\x1f".join(fields[:-1] + ["f2.xlsx#1"])) == ion_identity(
        "\x1f".join(fields))
    assert ion_identity("s12") == "s12"


def test_the_null_shares_the_misfit_between_an_ions_replicates():
    """Four bright one-population spectra, two replicates of each of two ions: with the
    misfit shared (share 1) the replicates' null statistics move together, draw by draw,
    and the ions' do not."""
    rng = np.random.default_rng(0)
    curve = 1e5 * ENVELOPE
    obs = [curve + rng.standard_normal(len(curve)) * np.sqrt(2 * 1.0 * curve) for _ in range(4)]
    ids = []
    for charge, rep in ((2, 1), (2, 2), (3, 1), (3, 2)):
        ids.append("\x1f".join(["S", "PEP", "", "1", "14", str(charge), str(rep), "60.0", "",
                                f"f{rep}"]))
    data = Measurements.from_arrays([BINS] * 4, obs, [None] * 4, [13.0] * 4,
                                    spectrum_id=[f"s{i}" for i in range(4)], random_id=ids,
                                    charge=np.array([2.0, 2.0, 3.0, 3.0]))
    assert ion_identity(ids[0]) == ion_identity(ids[1]) != ion_identity(ids[2])
    band = ShapeBand(0.0, np.inf, 40, 10, (0.0, 0.0, 0.0), (0.0, 0.08 ** 2, 0.0), 1.0, 0.0,
                     float("nan"), 0.08)
    noise = ControlsNoise(b1=1.0, onset=np.inf, n_controls=40, n_series=20,
                          shape=ShapeLibrary((band,), 40))
    cfg = FitConfig(k_max=2, adam_steps=150, n_restarts=2, backend=CPU,
                    noise=NoiseConfig(estimate="controls"))
    fit = fit_models(data, cfg, noise_curve=noise)
    stats = simulate_null(data, fit, np.arange(4), 1, 6)
    assert np.isfinite(stats).all() and stats.shape == (4, 6)
    within = np.corrcoef(stats[0], stats[1])[0, 1]
    between = np.corrcoef(stats[0], stats[2])[0, 1]
    assert within > 0.8 and within > between + 0.3
    # without a library the null is the counting noise alone: no such correlation
    plain = fit_models(data, cfg, noise_curve=dataclasses.replace(noise, shape=None))
    stats = simulate_null(data, plain, np.arange(4), 1, 6)
    assert np.isfinite(stats).all()


def test_the_dependability_record_names_each_state():
    assert [c.state for c in library_checks(None)] == [EMPTY, EMPTY, EMPTY]
    assert "counting noise alone" in library_checks(None)[0].text
    measured = ShapeBand(1e4, np.inf, 40, 12, (0.0, -0.01, 0.0), (0.0, 0.04 ** 2, 0.0), 0.9,
                         0.01, 1.0, 0.04, -0.1, 0.2)
    thin = ShapeBand(0.0, 1e4, 8, 2, (0.0,) * 3, (0.0,) * 3, float("nan"), 0.0, float("nan"),
                     0.03)
    checks = library_checks(ShapeLibrary((thin, measured), 48))
    assert [c.state for c in checks] == [THIN, MEASURED, "per_bin"]
    assert "20 needed to measure" in checks[0].text and "bin-to-bin" in checks[2].text
    assert ("; controls with a tallest bin below 10,000: 8 found, 20 needed to measure the "
            "shape;" in checks[0].text)
    # one band holding every control of the run: named as the run's, the count first
    alone = library_checks(ShapeLibrary((dataclasses.replace(thin, high=np.inf, n=14),), 14))
    assert alone[0].text.startswith("shape misfit: 14 controls found, 20 needed to measure its "
                                    "shape;")
    # a band short of replicated ions: counted as ions, not controls
    few = dataclasses.replace(measured, n_replicated=3, shared=float("nan"))
    checks = library_checks(ShapeLibrary((dataclasses.replace(measured, high=1e5),
                                          dataclasses.replace(few, low=1e5)), 80))
    assert ("controls with a tallest bin of 100,000 or more: 3 ions with replicates found, 5 needed"
            in checks[1].text)
    # hxex info's short names: a band holds its lower edge, not its upper one
    assert [band_edges(b) for b in (thin, measured, dataclasses.replace(measured, high=1e5),
                                    dataclasses.replace(thin, high=np.inf))] == [
        "< 10,000", ">= 10,000", "10,000 to < 100,000", "all controls"]
    smooth = ShapeLibrary((dataclasses.replace(measured, lag1_real=0.15),), 40)
    checks = library_checks(smooth)
    assert [c.state for c in checks] == [MEASURED, MEASURED, "smooth"]
    assert dependability_lines(checks) == []
    unshared = ShapeLibrary((dataclasses.replace(measured, shared=float("nan"),
                                                 n_replicated=2),), 40)
    assert library_checks(unshared)[1].state == NONE
    # the noise curve's own checks
    pre = ControlsNoise(b1=8.0, onset=np.inf, n_controls=30, n_series=10)
    assert noise_checks(pre)[0].state == "fallback"
    with_c = dataclasses.replace(pre, c2=0.03 ** 2, c2_se=2 * 0.03 * 0.004, c2_groups=5)
    assert noise_checks(with_c)[0].state == "controls"
    assert noise_checks(with_c)[0].numbers["c_se"] == pytest.approx(0.004)
    record = dependability(with_c, smooth)
    assert [c.name for c in record] == ["shape_bands", "proportional_noise", "file_curves",
                                        "shared_share", "misfit_kind"]
    assert all(Check.from_dict(c.to_dict()) == c for c in record)
    # the control sets
    assert controls_two_check({"undeut": 10}, {"undeut": 100}).state == "raised"
    assert controls_two_check({"undeut": 1}, {"undeut": 100, "fulldeut": 50}).state == "ok"
    assert controls_two_check({}, {}).state == "not_assessed"
    raised = controls_two_check({"fulldeut": 6}, {"fulldeut": 50})
    assert "12.0 % of fully deuterated control sets" in raised.text
    assert flagged_states((*dependability(pre, None), raised)) == [
        "proportional_noise_fallback", "controls_two_raised"]
    # the run tab's notes read the record (the measured c is named: an assumption of the
    # pre-summed route, so its sentence stays)
    assert noise_notes({"noise_curve": {"dependability": [c.to_dict() for c in record]}}) == [
        record[1].text]
    assert noise_notes({"noise_curve": {"dependability": [raised.to_dict()]}}) == [raised.text]
    assert noise_notes({}) == []


def test_the_retired_model_error_setting_is_dropped_with_a_warning(caplog):
    caplog.set_level("WARNING")
    config = run_config_from({"fit": {"noise": {"model_error": 9.0}}})
    assert not hasattr(config.fit.noise, "model_error")
    assert any("model_error = 9.0: no longer a setting" in r.getMessage()
               for r in caplog.records)


def test_the_records_words_are_outside_the_engine(tmp_path, monkeypatch):
    """The dependability record's wording lives outside the engine's files (HISTORY 471): a
    change to it leaves the engine fingerprint, and so every bundle's fits, as they are."""
    import shutil

    import hxex
    from hxex import _engine

    root = tmp_path / "hxex"
    shutil.copytree(hxex.__path__[0], root)
    monkeypatch.setattr(_engine, "__file__", str(root / "_engine.py"))
    def engine():  # engine_fingerprint() is cached for the process
        return _engine._fingerprint(_engine.ENGINE)

    before = engine()
    record = root / "dependability.py"
    record.write_text(record.read_text().replace("expected 1 to 2 %", "expected 1-2 %"))
    assert engine() == before
    misfit = root / "misfit.py"
    misfit.write_text(misfit.read_text() + "\n# a change\n")
    assert engine() != before
