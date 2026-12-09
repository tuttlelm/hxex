# SPDX-License-Identifier: GPL-3.0-or-later
"""Per-bin noise from the undeuterated controls (``[run.fit.noise] estimate = "controls"``):
the curve z b1 I + (m I)^2, its use in the fit, the screen, the bootstrap and the population
test's null, and its record in the bundle."""

import dataclasses

import numpy as np
import pytest

from hxex import chem
from hxex.bootstrap import BootstrapConfig, bootstrap
from hxex.cli import _noise_curve_text
from hxex.fit import FitConfig, FitResult, Measurements, fit_models
from hxex.io import open_bundle
from hxex.model import Backend
from hxex.noise import (
    ControlsNoise,
    NoiseConfig,
    SampleNoise,
    bin_noise,
    bin_variances,
    controls_noise,
    distortion_onset,
)
from hxex.picking import PickerConfig, plan_bins
from hxex.pipeline import RunConfig, run
from hxex.population_test import PopulationTestConfig, simulate_null
from hxex.spectra import PeptideEntry, Spectrum, SpectrumSet
from test_picking import sticks

CPU = Backend("cpu", "float64")
SHAPE = np.array([0.45, 0.33, 0.15, 0.05, 0.02])  # a natural-abundance envelope


def controls(n_series=40, b1=8.0, a2=0.0, charges=(1, 2, 3), seed=0, sample=None,
             b1_of=None):
    """Undeuterated controls (three per series) whose noise variance is a2 + z b1 I (``b1_of``:
    a series' own b1; no floor by default, as the model has none)."""
    rng = np.random.default_rng(seed)
    bins, observed, shapes, role, charge, data_id, samples = [], [], [], [], [], [], []
    for s in range(n_series):
        z = charges[s % len(charges)]
        for _ in range(3):
            h = 10 ** rng.uniform(3, 5)
            mean = h * SHAPE / SHAPE.max()
            bins.append(np.arange(len(SHAPE), dtype=float))
            scale = b1 if b1_of is None else b1_of(s)
            observed.append(mean + rng.standard_normal(len(mean)) * np.sqrt(a2 + z * scale * mean))
            shapes.append(SHAPE)
            role.append("undeut")
            charge.append(z)
            data_id.append(s)
            samples.append("A" if sample is None else sample(s))
    return bins, observed, shapes, role, charge, data_id, samples


def test_the_counting_scale_is_recovered_with_charge():
    bins, observed, shapes, role, charge, data_id, _ = controls(n_series=120)
    curve = controls_noise(bins, observed, shapes, role, charge, data_id)
    assert curve is not None
    assert curve.b1 == pytest.approx(8.0, rel=0.15)  # about 5 % high on average
    assert curve.n_series == 120 and curve.n_controls == 360 and np.isinf(curve.onset)
    assert np.isfinite(curve.b1_se) and curve.b1_se < 0.25 * curve.b1
    # without the charges the scale would be off: the variance grows with z
    flat = controls_noise(bins, observed, shapes, role, np.ones(len(bins)), data_id)
    assert flat.b1 > 1.5 * curve.b1


def test_too_few_series_gives_none():
    bins, observed, shapes, role, charge, data_id, _ = controls(n_series=4)
    assert controls_noise(bins, observed, shapes, role, charge, data_id) is None


def test_a_sample_with_another_counting_scale_is_named():
    def sample(s):
        return "B" if s >= 30 else "A"

    # sample B: eight times the counting noise of sample A
    data = controls(n_series=60, sample=sample, b1_of=lambda s: 64.0 if s >= 30 else 8.0)
    bins, observed, shapes, role, charge, data_id, samples = data
    curve = controls_noise(bins, observed, shapes, role, charge, data_id, sample=samples)
    by = {s.sample: s for s in curve.by_sample}
    assert set(by) == {"A", "B"} and by["B"].b1 > 2 * by["A"].b1
    assert [s.sample for s in curve.disagreeing_samples()] == ["B"] or \
        {s.sample for s in curve.disagreeing_samples()} == {"A", "B"}


def test_bright_distorted_controls_are_left_out_above_the_onset():
    bins, observed, shapes, role, charge, data_id, _ = controls(n_series=30)
    rng = np.random.default_rng(2)
    for _ in range(15):  # bright controls whose tallest peak reads low (compression)
        mean = 3e6 * SHAPE / SHAPE.max()
        mean[0] *= 0.7
        bins.append(np.arange(len(SHAPE), dtype=float))
        observed.append(mean + rng.standard_normal(len(mean)) * np.sqrt(8 * mean))
        shapes.append(SHAPE)
        role.append("undeut")
        charge.append(2)
        data_id.append(100)
    assert distortion_onset(bins, observed, shapes, role) == 2e6
    curve = controls_noise(bins, observed, shapes, role, charge, data_id)
    assert curve.onset == 2e6 and curve.n_controls == 90



def test_a_control_read_for_several_samples_counts_once_in_the_curve():
    """One file of undeuterated controls read for three samples (a pooled project's shared
    controls): with ``measurement`` the bundle's curve, its error, its counts, and its onset
    are those of the controls read once; each sample's own curve keeps its own controls."""
    bins, observed, shapes, role, charge, data_id, _ = controls(n_series=40)
    once = controls_noise(bins, observed, shapes, role, charge, data_id)
    m = len(bins)
    copies = [list(x) * 3 for x in (bins, observed, shapes, role, charge)]
    ids = [d + 1000 * k for k in range(3) for d in data_id]  # each sample its own series
    samples = [name for name in "ABC" for _ in range(m)]
    measurement = [i for _ in range(3) for i in range(m)]
    curve = controls_noise(*copies, ids, sample=samples, measurement=measurement)
    assert curve.b1 == pytest.approx(once.b1) and curve.b1_se == pytest.approx(once.b1_se)
    assert (curve.n_controls, curve.n_series) == (once.n_controls, once.n_series) == (120, 40)
    assert [(s.sample, s.n_series) for s in curve.by_sample] == [("A", 40), ("B", 40),
                                                                  ("C", 40)]
    assert all(s.b1 == pytest.approx(once.b1) for s in curve.by_sample)
    # counted three times, the copies would claim three times the series and a smaller error
    thrice = controls_noise(*copies, ids)
    assert (thrice.n_controls, thrice.n_series) == (360, 120)
    # a band of bright, compressed controls made of 5 controls read 3 times: no onset once
    # they count once (a band needs 10 controls)
    rng = np.random.default_rng(5)
    bright = []
    for _ in range(5):
        mean = 3e6 * SHAPE / SHAPE.max()
        mean[0] *= 0.7
        bright.append(mean + rng.standard_normal(len(mean)) * np.sqrt(8 * mean))
    dim = [observed[i] for i in range(12)]
    obs = dim + bright * 3
    n = len(obs)
    args = ([np.arange(len(SHAPE), dtype=float)] * n, obs, [SHAPE] * n, ["undeut"] * n)
    assert distortion_onset(*args) == 2e6
    same = list(range(12)) + [12 + j for _ in range(3) for j in range(5)]
    assert np.isinf(distortion_onset(*args, same))


def test_dim_controls_that_read_flattened_are_no_onset():
    # picked noise lifts a dim control's small heavy-side peaks: the dimmest band departs, but
    # distortion cannot start at no brightness, so only a departure above a matching band counts
    def band(top, heavy=1.0, n=12):
        mean = top * SHAPE / SHAPE.max()
        mean[2:] *= heavy
        return [[np.arange(len(SHAPE), dtype=float)] * n, [mean.copy() for _ in range(n)],
                [SHAPE] * n, ["undeut"] * n]

    def join(*parts):
        return [sum((list(p[j]) for p in parts), []) for j in range(4)]

    assert np.isinf(distortion_onset(*join(band(1e4, heavy=1.5), band(2e5))))
    bright = band(3e6)
    bright[1] = [m * np.array([0.7, 1, 1, 1, 1]) for m in bright[1]]  # compression above
    assert distortion_onset(*join(band(1e4, heavy=1.5), band(2e5), bright)) == 2e6
    assert np.isinf(distortion_onset(*join(band(1e4, heavy=1.5), bright)))  # nothing matched

def test_bin_variances_follow_the_curve_with_a_floor():
    """The pre-summed route's variance ``z b1 I + c2 I^2`` at the observed intensity, smoothed
    over three bins, with the relative floor; a curve without a measured ``c`` uses 0."""
    curve = ControlsNoise(b1=5.0, onset=np.inf, n_controls=10, n_series=5, b1_se=0.5,
                          c2=0.1 ** 2, c2_se=0.001, c2_groups=3)
    y = np.array([0.0, 0.0, 1000.0, 1000.0, 1000.0, 0.0, 0.0])
    (var,) = bin_variances([y], [2.0], curve)
    at = np.convolve(y, np.ones(3) / 3, mode="same")
    expect = np.maximum(2 * 5 * at + (0.1 * at) ** 2, (0.005 * 1000) ** 2)
    np.testing.assert_allclose(var, expect)
    assert var[0] == pytest.approx(25.0)  # an empty bin keeps the floor, 0.5 % of the top
    # the edge bins are smoothed over the two bins there are (audit 2026-10-28 Medium 20)
    (var,) = bin_variances([np.array([1000.0, 300.0, 50.0, 5.0, 0.0])], [2.0], curve)
    assert var[0] == pytest.approx(2 * 5 * 650 + (0.1 * 650) ** 2)
    assert ControlsNoise.from_dict(curve.to_dict()) == curve
    # not measurable (the fallback): the counting term alone
    plain = dataclasses.replace(curve, c2=float("nan"), c2_groups=0)
    assert plain.c2_used == 0.0
    (var,) = bin_variances([y], [2.0], plain)
    np.testing.assert_allclose(var, np.maximum(2 * 5 * at, 25.0))
    assert ControlsNoise.from_dict(plain.to_dict()) == plain


def test_noise_config_checks_the_new_settings():
    with pytest.raises(ValueError, match="gaussian"):
        NoiseConfig("poisson", percent=3.0, estimate="controls")
    with pytest.raises(ValueError, match="estimate"):
        NoiseConfig(estimate="pairs")
    cfg = NoiseConfig(estimate="controls")
    assert NoiseConfig.from_dict(cfg.to_dict()) == cfg
    # the model-error allowance is no longer a setting (HISTORY 461): a record that still
    # gives it is read without it, and the class has no such field
    assert not hasattr(cfg, "model_error")
    assert NoiseConfig.from_dict({**cfg.to_dict(), "model_error": 9.0}) == cfg
    with pytest.raises(TypeError):
        NoiseConfig(estimate="controls", model_error=7.0)


def spectra(n=24, seed=0):
    """Labelled spectra (one or two populations) plus undeuterated controls, as Measurements."""
    rng = np.random.default_rng(seed)
    shape = chem.isotope_clusters("RDKVQKEYAL")[0]
    bins, observed, shapes, role, data_id = [], [], [], [], []
    for s in range(n):
        x = np.arange(16, dtype=float)
        for r in ("undeut", ""):
            if r == "undeut":
                mean = 2e4 * np.convolve(np.r_[1.0, np.zeros(15)], shape)[:16]
            else:
                one = np.exp(-0.5 * ((x - 5) / 1.3) ** 2)
                two = np.exp(-0.5 * ((x - 11) / 1.3) ** 2) if s % 2 else 0 * x
                mean = 2e4 * np.convolve(one + 0.8 * two, shape)[:16]
            observed.append(np.clip(mean + rng.standard_normal(16) * np.sqrt(9 * mean + 100),
                                    0, None))
            bins.append(x)
            shapes.append(shape)
            role.append(r)
            data_id.append(s)
    return Measurements.from_arrays(bins, observed, shapes, np.full(len(bins), 12.0),
                                    data_id=data_id, role=role, charge=np.full(len(bins), 2.0))


def fit_config(**noise):
    return FitConfig(k_max=2, adam_steps=80, n_restarts=2, backend=CPU,
                     noise=NoiseConfig(**noise))


def test_a_curve_with_the_constant_sd_reproduces_that_fit():
    data = spectra()
    sd = 500.0
    variances = [np.full(len(o), sd ** 2) for o in data.observed]
    plain = fit_models(data, fit_config(sd=sd, percent=None, estimate=None))
    per_bin = fit_models(data, fit_config(estimate="controls"), bin_variance=variances)
    np.testing.assert_array_equal(plain.selected_K, per_bin.selected_K)
    for k in (1, 2):
        np.testing.assert_allclose(per_bin.fits[k].nll, plain.fits[k].nll, rtol=1e-6)
    assert plain.noise_curve is None


def test_the_screen_skips_nothing_it_should_not_with_per_bin_noise():
    data = spectra()
    full = fit_models(data, fit_config(estimate="controls"))
    screened = fit_models(data, dataclasses.replace(fit_config(estimate="controls"),
                                                    screen=True))
    assert full.noise_curve is not None
    np.testing.assert_array_equal(full.selected_K, screened.selected_K)


def test_the_curve_follows_the_fit_through_merge_select_bootstrap_and_null():
    data = spectra()
    fit = fit_models(data, fit_config(estimate="controls"))
    rows = [np.arange(0, len(data), 2), np.arange(1, len(data), 2)]
    merged = FitResult.merge([fit.select(r) for r in rows], rows)
    assert merged.noise_curve == fit.noise_curve
    boot = bootstrap(data, fit, BootstrapConfig(n_boot=3, n_restarts=1, adam_steps=30,
                                                polish_steps=0))
    labelled = data.role == ""
    assert np.isfinite(boot.mean_se[labelled, 0]).all()
    stats = simulate_null(data, fit, np.flatnonzero(labelled)[:4], 1, 2)
    assert np.isfinite(stats).all()


PICK = PickerConfig(zero_filling=3, noise_threshold=100.0)
PEPTIDE = "RDKVQKEYAL"


def raw_with_counting_noise(n_series=6, **kw):
    return SpectrumSet.from_spectra(counting_spectra(n_series, **kw))


def counting_spectra(n_series=6, lo=3.5, hi=4.5, c=0.0, peptide=PEPTIDE):
    """Pre-summed spectra of one peptide: ``n_series`` series of three undeuterated controls and
    two labelled spectra, tops ``10 ** uniform(lo, hi)``, counting noise (and a proportional
    term ``c``)."""
    plan = plan_bins(peptide, 2, config=PICK)
    shape = chem.isotope_clusters(peptide)[0]
    shape = shape / shape.max()
    spectra_, rng = [], np.random.default_rng(0)
    for s in range(n_series):
        n = len(peptide)
        entry = PeptideEntry(f"f{s}.xlsx", "S", peptide, f"0001-{n:04d}", 1, n, 2)
        for k, (t, rep) in enumerate([(0.0, 1), (0.0, 2), (0.0, 3), (60.0, 1), (60.0, 2)]):
            height = 10 ** rng.uniform(lo, hi)
            if t == 0.0:
                peaks = {i: height * shape[i] for i in range(min(len(shape), len(plan.pred_mz)))
                         if height * shape[i] > 20}
            else:
                peaks = {i: height * np.exp(-0.5 * ((i - 3.0) / 1.2) ** 2)
                         for i in range(len(plan.pred_mz))}
            mz, y = sticks(plan, peaks)
            y = np.clip(y + rng.standard_normal(len(y)) * np.sqrt(4 * y + 25 + (c * y) ** 2),
                        0, None)
            spectra_.append(Spectrum(mz, y, entry, np.nan if t == 0.0 else t, rep, data_id=s,
                                     label=f"s{s}c{k}", spectrum_id=f"p:f{s}.xlsx#{k + 1}",
                                     role="undeut" if t == 0.0 else ""))
    return spectra_


def test_a_run_measures_the_curve_once_and_the_bundle_keeps_it(tmp_path):
    raw = raw_with_counting_noise()
    fit = FitConfig(k_max=2, adam_steps=60, n_restarts=2, backend=CPU,
                    noise=NoiseConfig("gaussian", percent=3.0, estimate="controls"))
    cfg = RunConfig(picker=PICK, fit=fit, bootstrap=BootstrapConfig(
        n_boot=2, n_restarts=1, adam_steps=30, polish_steps=0), controls=None)
    res = run(raw, cfg, out=tmp_path / "b")
    curve = res.fit.noise_curve
    assert curve is not None and curve.b1 > 0 and curve.n_series == 6
    assert [s.sample for s in curve.by_sample] == ["S"]
    # fitting in parts uses the one curve of the whole bundle
    parts = run(raw, dataclasses.replace(cfg, max_chunk=1, bootstrap=None))
    assert parts.fit.noise_curve == curve
    np.testing.assert_array_equal(parts.fit.selected_K, res.fit.selected_K)
    with open_bundle(tmp_path / "b") as b:
        stored = b.fit().noise_curve
        assert stored == curve
        text = _noise_curve_text(b.fit())
        assert text.startswith("per bin, z x b1 x I at the fit, with b1 = ") and "S " in text
        # the noise stage's other measurements (HISTORY 461) are in the record: without the
        # population test no shape misfit is measured (HISTORY 472), and no group of control
        # bins is bright enough for the pre-summed proportional term (the named fallback)
        assert stored.shape is None and stored.dependability == curve.dependability
        assert b.manifest["noise_curve"]["shape"] is None
    assert "no proportional term (not measurable" in text
    assert curve.c2_groups == 0 and curve.c2_used == 0.0
    states = {c.name: c.state for c in curve.dependability}
    assert states["shape_bands"] == "off" and states["proportional_noise"] == "fallback"
    from hxex.cli import _noise_checks_text, _shape_text
    from hxex.dependability import flagged_states

    assert flagged_states(curve.dependability) == ["proportional_noise_fallback"]
    assert _noise_checks_text(res.fit).startswith("proportional noise not measurable")
    assert "shape misfit" not in _noise_checks_text(res.fit)
    assert _shape_text(res.fit) == "not measured: not needed (population test is off)"
    # with the population test: these short undeuterated envelopes have fewer than six bins at
    # 5 % of the top, so no control measures the shape misfit (the null then carries the
    # counting noise alone, named), the rest as without it
    tested = run(raw, dataclasses.replace(cfg, bootstrap=None,
                                          population_test=PopulationTestConfig(simulations=4)))
    on = tested.fit.noise_curve
    assert on == curve and on.c2_groups == 0
    assert on.shape is not None and on.shape.bands == ()
    assert {c.name: c.state for c in on.dependability}["shape_bands"] == "empty"
    assert "no shape misfit measured" in _noise_checks_text(tested.fit)
    assert _shape_text(tested.fit).startswith("none measured")


def test_a_copied_replicate_is_refused_and_shared_controls_count_once(tmp_path):
    """A replicate copied under another name in one series is refused after picking, naming
    both spectra; a second sample that reads the first's files (one file listed for both) is
    allowed, and the per-bin noise counts its undeuterated controls once."""
    from hxex.io import ReadError

    cfg = RunConfig(picker=PICK, fit=FitConfig(k_max=1, adam_steps=30, n_restarts=1,
                                               backend=CPU), bootstrap=None, controls=None)
    spectra_ = counting_spectra(6)
    copy = dataclasses.replace(spectra_[3], rep=3, label="copy", spectrum_id="p:copy.xlsx#1")
    with pytest.raises(ReadError) as err:
        run(SpectrumSet.from_spectra([*spectra_, copy]), cfg, out=tmp_path / "bundle")
    text = str(err.value)
    rules = ('[[input.exclude]]\nspectrum_id = "p:f0.xlsx#4"\n'
             'note = "same measurement as p:copy.xlsx#1"')   # the later id goes, the first stays
    assert "\n" + rules in text                       # the rule, on its own lines
    written = (tmp_path / "duplicate_spectra_exclude.toml").read_text()
    assert rules in written and "duplicate_spectra_exclude.toml" in text
    assert text.startswith("1 spectrum of sample S is the same measurement as another")
    assert "p:copy.xlsx#1 (file f0.xlsx) and p:f0.xlsx#4 (file f0.xlsx)" in text
    assert "[[input.exclude]]" in text
    # the same files read for a second sample: allowed, the controls counted once
    other = [dataclasses.replace(
        x, entry=dataclasses.replace(x.entry, sample="T"), data_id=x.data_id + 6,
        spectrum_id=x.spectrum_id.replace("p:", "q:")) for x in spectra_]
    alone = run(SpectrumSet.from_spectra(spectra_), cfg).fit.noise_curve
    both = run(SpectrumSet.from_spectra([*spectra_, *other]), cfg).fit.noise_curve
    assert (both.n_series, both.n_controls) == (alone.n_series, alone.n_controls) == (6, 18)
    assert both.b1 == pytest.approx(alone.b1)
    assert [s.sample for s in both.by_sample] == ["S", "T"]


def test_per_bin_noise_is_the_default_and_needs_no_noise_reference(tmp_path, caplog):
    """The default (HISTORY 213): a series without its undeuterated control is fitted as with
    it, since each bin's variance is in raw units, so the run does not warn about it and
    series.csv says every series' noise is per bin."""
    import logging

    from hxex import load_results
    from hxex.cli import _noise_reference_text
    from hxex.report import series_table

    assert NoiseConfig().estimate == "controls" and FitConfig().noise.estimate == "controls"
    raw = raw_with_counting_noise(n_series=7)
    raw = raw.select(~((raw.data_id == 6) & (raw.role == "undeut")))
    cfg = RunConfig(picker=PICK, fit=FitConfig(k_max=2, adam_steps=60, n_restarts=2,
                                               backend=CPU), bootstrap=None, controls=None)
    with caplog.at_level(logging.WARNING, logger="hxex.pipeline"):
        res = run(raw, cfg, out=tmp_path / "b")
    assert res.fit.noise_curve is not None and res.fit.noise_curve.n_series == 6
    assert "no undeuterated control" not in caplog.text
    loaded = load_results(tmp_path / "b")
    assert set(series_table(loaded)["noise_reference"]) == {"per bin"}
    assert _noise_reference_text(loaded.measurements, loaded.fit).startswith("none needed")


def test_records_without_the_setting_read_as_one_sd_per_spectrum():
    """Bundles written before the setting existed were fitted without an estimate."""
    old = {"model": "gaussian", "sd": None, "percent": 3.0, "n_eff": None, "min_replicated": 3,
           "min_share": 0.005, "outlier_score": 4.0}
    assert NoiseConfig.from_dict(old).estimate is None
    assert NoiseConfig.from_dict({**old, "estimate": "controls"}).estimate == "controls"
    with pytest.raises(ValueError, match="estimate=None"):
        NoiseConfig("poisson", percent=3.0)


def test_info_describes_the_constant_noise_and_unmeasured_samples():
    data = spectra(n=4)
    fit = fit_models(data, fit_config(percent=3.0, estimate=None))
    assert _noise_curve_text(fit) == "one sd per spectrum, 3 % of its reference's tallest peak"
    few = fit_models(data, fit_config(estimate="controls"))  # four series: too few
    assert few.noise_curve is None
    assert "too few undeuterated controls" in _noise_curve_text(few)
    curve = ControlsNoise(b1=8.0, onset=np.inf, n_controls=30, n_series=10,
                          b1_se=0.5, by_sample=(SampleNoise("A", 8.2, 0.7, 6),
                                                SampleNoise("B", np.nan, np.nan, 4)))
    text = _noise_curve_text(dataclasses.replace(fit, noise_curve=curve))
    assert text.endswith("b1 by sample: A 8.2 +- 0.7, B not measured (4 series)")
    assert "no proportional term (not measurable" in text
    assert curve.disagreeing_samples() == []
    # with the pre-summed proportional term measured
    with_c = dataclasses.replace(curve, c2=0.032 ** 2, c2_se=2 * 0.032 * 0.004, c2_groups=5)
    text = _noise_curve_text(dataclasses.replace(fit, noise_curve=with_c))
    assert text.startswith("per bin, z x b1 x I + (3.2 % of I)^2 at the fit, with b1 = 8")
    assert "c = 3.2 % +- 0.4 from 5 groups of bright control bins" in text


def test_curves_with_unmeasured_values_are_equal_across_instances():
    """b1_se or a sample's b1 not measured (NaN): two instances of one curve are equal, so
    FitResult.merge accepts chunks that carry separate copies."""
    from hxex.noise import ControlsNoise, SampleNoise

    def curve():
        nan = float("nan")
        return ControlsNoise(b1=2.0, onset=float("inf"), n_controls=30, n_series=12,
                             b1_se=nan, by_sample=(SampleNoise("S", nan, nan, 3),))

    a, b = curve(), curve()
    assert a == b and hash(a) == hash(b) and a == ControlsNoise.from_dict(a.to_dict())
    assert a != ControlsNoise(b1=2.5, onset=float("inf"), n_controls=30, n_series=12)
    # the shape misfit and the dependability record do not change a fit: not compared
    from hxex.dependability import Check
    from hxex.misfit import ShapeLibrary

    c = dataclasses.replace(a, shape=ShapeLibrary((), 0), dependability=(Check("x", "y"),))
    assert c == a and c != dataclasses.replace(a, c2=0.001)


def test_the_weights_follow_the_fit_and_a_tall_envelope_is_not_missed():
    """HISTORY 291's case (owner, 2026-11-05: "the fit is clearly wrong") under the counting-only
    weights of HISTORY 461: an undeuterated spectrum with a tall envelope at 0 D and a far
    smaller one at 7 D over as many bins. The variance follows the fit's own prediction (held
    fixed within a step), so a bin the fit misses costs its full height over the floor: K = 1
    sits on the tall envelope. No model-error term, no log-variance term; a record of a bundle
    made before, with those keys, is read without them."""
    # the spectrum and its peptide's natural-abundance shape as measured (owner's case)
    observed = np.array([32802, 19024, 6862, 1307, 568, 30, 31, 6394, 4264, 1661, 425,
                         0, 0, 0, 0], dtype=float)
    shape = np.array([0.541, 0.3162, 0.1086, 0.0275, 0.0056, 0.001, 0.0001])
    n_bins = len(observed)
    bins = np.arange(n_bins, dtype=float)
    data = Measurements.from_arrays([bins], [observed], [shape], np.array([9.6]),
                                    spectrum_id=["u"], role=np.array(["undeut"], dtype=object),
                                    charge=np.array([2.0]))
    curve = ControlsNoise(b1=8.08, onset=np.inf, n_controls=40, n_series=20)
    cfg = FitConfig(k_max=1, backend=CPU, noise=NoiseConfig(estimate="controls"))
    fit = fit_models(data, cfg, noise_curve=curve)
    assert fit.fits[1].means[0, 0] < 0.5  # the tall, undeuterated envelope
    # the loss of one population at 0 D and at 7 D (best amplitude each): the tall one wins
    from scipy.optimize import minimize_scalar

    from hxex.report.curves import component_curves

    noise = bin_noise([observed], [2.0], curve)

    def best(n, p):
        unit = component_curves(bins, np.array([1.0]), np.array([n]), np.array([p]), shape)[0]

        def loss(log_a):
            pred = np.exp(log_a) * unit
            return 0.5 * np.sum((observed - pred) ** 2 / noise.variances([pred])[0])

        return minimize_scalar(loss, bounds=(0.0, 15.0), method="bounded").fun

    assert best(9.6, 1e-6) < best(7.0, 0.99999)
    # the variances: the curve at the prediction, floored; nothing of the observed intensity
    # but the proportional term's anchor (none here)
    flat = noise.variances([np.zeros(n_bins)])[0]
    np.testing.assert_allclose(flat, noise.floor[0])
    full = noise.variances([observed])[0]
    np.testing.assert_allclose(full, np.maximum(2 * 8.08 * observed, noise.floor[0]))
    assert len(noise.offset) == 1 and not noise.offset[0].any()
    # the fit's loss is the weighted sum of squares at the fitted curve's variances
    from hxex.population_test import scaled_prediction

    pred = scaled_prediction(data, fit, np.array([0]), 1)[0] * float(fit.obs_scale[0])
    var = noise.variances([pred])[0]
    assert fit.fits[1].nll[0] == pytest.approx(0.5 * np.sum((observed - pred) ** 2 / var),
                                               rel=1e-3)
    # a record made before HISTORY 461 (its model-error keys) is read without them
    record = {**curve.to_dict(), "model_error": 0.09, "model_error_at": "prediction"}
    assert ControlsNoise.from_dict(record) == curve
    assert ControlsNoise.from_dict(curve.to_dict()) == curve


def test_a_pre_summed_run_measures_c_whether_or_not_the_test_needs_the_shape_misfit(tmp_path):
    """Without the population test only the controls' fit for the proportional term is made
    (HISTORY 472): ``c`` is the one a run with the test measures, the shape misfit absent."""
    # a long peptide: a control needs six bins at 5 % of its top
    raw = raw_with_counting_noise(n_series=20, lo=4.3, hi=5.3, c=0.02,
                                  peptide="RDKVQKEYALGGHHKKLLMFPEPTIDEKKWAL")
    fit = FitConfig(k_max=2, adam_steps=60, n_restarts=2, backend=CPU,
                    noise=NoiseConfig("gaussian", percent=3.0, estimate="controls"))
    cfg = RunConfig(picker=PICK, fit=fit, bootstrap=None, controls=None)
    off = run(raw, cfg).fit.noise_curve
    on = run(raw, dataclasses.replace(
        cfg, population_test=PopulationTestConfig(simulations=4))).fit.noise_curve
    assert off.c2_groups > 0 and on.c2_groups == off.c2_groups
    assert off.c2 == on.c2 and off.c2_se == on.c2_se and off == on
    assert off.shape is None and on.shape is not None
    assert {c.name: c.state for c in off.dependability}["proportional_noise"] == "controls"
    assert [c for c in off.dependability if c.name == "proportional_noise"] == \
        [c for c in on.dependability if c.name == "proportional_noise"]
