# SPDX-License-Identifier: GPL-3.0-or-later
"""The population test (hxex.population_test): the p-value of a null's moments, the steps, the
width check, the test of each spectrum and its place in the run and the bundle."""

import dataclasses

import numpy as np
import pytest
from scipy.stats import binom, chi2

from hxex.fit import FitConfig, Measurements, fit_models
from hxex.fit.result import KFit
from hxex.io import open_bundle
from hxex.model import Backend
from hxex.noise import NoiseConfig
from hxex.pipeline import RunConfig, resume_bootstrap, run
from hxex.population_test import (
    CHI_SQUARE,
    SCREENED,
    SIMULATED,
    PopulationTest,
    PopulationTestConfig,
    gamma_tail,
    narrow_components,
    population_test,
    steps_K,
)

CPU = Backend("cpu", "float64")
FIT = FitConfig(k_max=2, adam_steps=300, n_restarts=4, backend=CPU,
                noise=NoiseConfig("gaussian", sd=0.01, percent=None))
TEST = PopulationTestConfig(simulations=8)
N_MAX = 20


def spectrum(populations, noise=0.01, seed=0):
    """A deuterium distribution on 0..N_MAX: a mixture of binomials ((share, n, p), ...) with
    Gaussian noise, the natural envelope a single peak."""
    x = np.arange(N_MAX + 1, dtype=float)
    y = sum(a * binom.pmf(x, n, p) for a, n, p in populations)
    return x, y + np.random.default_rng(seed).normal(0.0, noise, len(x))


@pytest.fixture(scope="module")
def mixed():
    """Six spectra of one population and six of two well separated ones."""
    one = [spectrum([(1.0, 18, 0.3)], seed=s) for s in range(6)]
    two = [spectrum([(0.5, 18, 0.15), (0.5, 18, 0.8)], seed=10 + s) for s in range(6)]
    pairs = one + two
    data = Measurements.from_arrays([x for x, _ in pairs], [y for _, y in pairs],
                                    [None] * len(pairs), [N_MAX] * len(pairs),
                                    spectrum_id=[f"s{i}" for i in range(len(pairs))])
    fit = fit_models(data, FIT)
    return data, fit, population_test(data, fit, TEST)


def test_the_gamma_tail_of_the_chi_square_moments_is_the_chi_square_tail():
    t = np.array([0.0, 1.0, 3.0, 7.8, 20.0])
    np.testing.assert_allclose(gamma_tail(t, 3.0, 6.0), chi2.sf(t, 3), rtol=1e-10)
    # a null without spread: 1 at or below its mean, 0 above; NaN moments give NaN
    np.testing.assert_array_equal(gamma_tail([1.0, 2.0, 3.0], 2.0, 0.0), [1.0, 1.0, 0.0])
    assert np.isnan(gamma_tail(1.0, np.nan, 1.0))


def test_steps_stop_at_the_first_that_does_not_add_a_population():
    cfg = PopulationTestConfig(significance=0.01, min_population=0.1)
    p = np.array([[0.001, 0.001], [0.001, 0.5], [0.5, 0.001], [0.001, 0.001], [0.001, 0.001]])
    added = np.array([[0.3, 0.2], [0.3, 0.2], [0.3, 0.2], [0.05, 0.2], [0.3, 0.2]])
    usable = np.ones_like(p, dtype=bool)
    usable[4, 1] = False  # the width check left the second step
    np.testing.assert_array_equal(steps_K(p, added, usable, cfg), [3, 2, 1, 1, 2])


def test_the_width_check_finds_a_component_narrower_than_deuterium_allows():
    # component 2: mean 7 D at p = 0.995 (sd 0.19 D) against at least 0.3 sqrt(7 x 0.1) = 0.25
    n = np.array([[20.0, 7.035], [20.0, 20.0], [20.0, 0.5]])
    p = np.array([[0.2, 0.995], [0.2, 0.6], [0.2, 0.999]])
    a = np.array([[0.8, 0.2], [0.8, 0.2], [0.8, 0.2]])
    nan = np.full(3, np.nan)
    kf = KFit(k=2, A=a, n=n, p=p, log_A=a, n_raw=n, logit_p=p, nll=nan, bic=nan, aic=nan,
              passes_min_pop=np.ones(3, dtype=bool))

    class Fit:
        fits = {2: kf}

    # the third is narrow too, but under 1 D: a tail, not a species
    np.testing.assert_array_equal(narrow_components(Fit, 2, 0.9), [True, False, False])
    # with a lower D2O fraction the bound is wider, so the same component is narrower still
    assert narrow_components(Fit, 2, 0.5)[0]


def test_one_and_two_populations_are_told_apart(mixed):
    _, fit, test = mixed
    assert test.steps == (1,)
    assert (test.null_kind[:, 0] == SIMULATED).all()
    np.testing.assert_array_equal(test.selected_K, [1] * 6 + [2] * 6)
    assert (test.p[6:, 0] < 1e-6).all() and (test.p[:6, 0] > 0.01).all()
    np.testing.assert_array_equal(test.criterion_K, fit.selected_K)
    assert (test.null_draws[:, 0] > -1e-6).sum() >= 0.9 * test.null_draws[:, 0].size
    # the moments are those of the draws, clipped at 0
    np.testing.assert_allclose(test.null_mean[:, 0],
                               np.clip(test.null_draws[:, 0], 0, None).mean(axis=1), rtol=1e-5)
    np.testing.assert_allclose(test.null_var[:, 0],  # the sample variance (audit 2026-10-28)
                               np.clip(test.null_draws[:, 0], 0, None).var(axis=1, ddof=1),
                               rtol=1e-4)


def test_a_null_without_spread_leaves_the_spectrum_untested(mixed, monkeypatch):
    """Audit 2026-10-28 Medium 21: when every draw of a spectrum's null is the same (0), the
    null cannot give a p-value (it read 0 for any statistic above it): the spectrum is not
    tested at that step."""
    import hxex.population_test as module

    data, fit, test = mixed
    real = module.simulate_null

    def flat_first(data, fit, rows, *args, **kwargs):
        out = real(data, fit, rows, *args, **kwargs)
        out[rows == 7] = 0.0
        return out

    monkeypatch.setattr(module, "simulate_null", flat_first)
    again = population_test(data, fit, TEST)
    # named apart from an untested spectrum (audit 2026-11-01 Low 58), and still not tested
    assert again.null_kind[7, 0] == "flat" and np.isnan(again.p[7, 0]) and again.selected_K[7] == 1
    assert not again.tested()[7, 0]
    others = np.arange(len(fit)) != 7
    np.testing.assert_array_equal(again.selected_K[others], test.selected_K[others])


def test_a_failed_null_draw_is_left_out_not_the_run(mixed, monkeypatch, caplog):
    """Audit 2026-11-01 Engine 29: a null simulation whose refits all fail (FitError) leaves
    that draw NaN, with a warning; the other draws stand. Low 63: few simulations warn."""
    import logging

    import hxex.population_test as module
    from hxex.fit import FitError

    data, fit, _ = mixed
    real, calls = module.fit_models, []

    def fail_first(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            raise FitError("all restarts were non-finite for K=1")
        return real(*args, **kwargs)

    monkeypatch.setattr(module, "fit_models", fail_first)
    rows = np.arange(3)
    with caplog.at_level(logging.WARNING):
        sim = module.simulate_null(data, fit, rows, 1, 4)
    assert np.isnan(sim[:, 0]).all() and np.isfinite(sim[:, 1:]).all()
    assert "null simulation 1 at K = 1 failed for 3 spectra" in caplog.text
    monkeypatch.undo()
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        population_test(data, fit, dataclasses.replace(TEST, simulations=3))
    assert "3 simulations per spectrum" in caplog.text


def test_a_null_draw_without_signal_is_left_out_for_that_spectrum(mixed, monkeypatch):
    """A draw of a nearly empty spectrum may come out with no bin above 0 (with the noise at the
    fitted curve, HISTORY 291, it did on the benchmark): no K can be judged on it, so it is NaN
    for that spectrum; the others are fitted, and the run goes on."""
    import hxex.population_test as module

    data, fit, _ = mixed
    real = module.scaled_prediction

    def empty_first(*args, **kwargs):
        pred = real(*args, **kwargs)
        return [np.full(len(pred[0]), -1e9), *pred[1:]]  # every draw below 0

    monkeypatch.setattr(module, "scaled_prediction", empty_first)
    sim = module.simulate_null(data, fit, np.arange(3), 1, 3)
    assert np.isnan(sim[0]).all() and np.isfinite(sim[1:]).all()


def test_a_spectrum_is_tested_alone_whatever_else_is_in_the_batch(mixed):
    data, fit, test = mixed
    rows = np.array([7, 2, 9])
    part = population_test(data.select(rows), fit.select(rows), TEST)
    np.testing.assert_allclose(part.null_draws, test.null_draws[rows], rtol=1e-4, atol=1e-4)
    np.testing.assert_array_equal(part.selected_K, test.selected_K[rows])
    merged = PopulationTest.merge([test.select([0, 1]), test.select(np.arange(2, 12))],
                                  [[0, 1], list(range(2, 12))])
    np.testing.assert_array_equal(merged.null_draws, test.null_draws)


def test_the_chi_square_null_needs_no_simulation(mixed):
    data, fit, _ = mixed
    quick = population_test(data, fit, dataclasses.replace(TEST, null="chi_square"))
    assert (quick.null_kind == CHI_SQUARE).all() and np.isnan(quick.null_draws).all()
    np.testing.assert_allclose(quick.null_mean, 3.0)
    np.testing.assert_array_equal(quick.selected_K, [1] * 6 + [2] * 6)


def test_the_test_screen_skips_only_what_cannot_reach_the_bound():
    # one population almost without noise: no mixture can gain 1 on it; two populations can
    pairs = ([spectrum([(1.0, 18, 0.3)], noise=1e-4, seed=s) for s in range(3)]
             + [spectrum([(0.5, 18, 0.15), (0.5, 18, 0.8)], seed=10 + s) for s in range(3)])
    data = Measurements.from_arrays([x for x, _ in pairs], [y for _, y in pairs], [None] * 6,
                                    [N_MAX] * 6, spectrum_id=[f"s{i}" for i in range(6)])
    full = fit_models(data, FIT)
    screened = fit_models(data, dataclasses.replace(FIT, screen=True), test_screen=True)
    skipped = ~screened.fitted(2)
    np.testing.assert_array_equal(skipped, [True] * 3 + [False] * 3)
    # where it fitted, the fits are those of fitting everything
    np.testing.assert_allclose(screened.fits[2].nll[~skipped], full.fits[2].nll[~skipped],
                               rtol=1e-6)
    # a skipped spectrum's statistic was below 1 in the full fit
    assert (2 * (full.fits[1].nll - full.fits[2].nll))[skipped].max() < 1.0
    with pytest.raises(ValueError, match="criterion's screen"):
        population_test(data, screened, TEST)
    test = population_test(data, screened, TEST, test_screen=True)
    assert (test.null_kind[skipped, 0] == SCREENED).all()
    assert (test.statistic[skipped, 0] == 0).all()
    np.testing.assert_array_equal(test.selected_K, [1] * 3 + [2] * 3)


def test_settings_are_checked_and_round_trip():
    with pytest.raises(ValueError, match="k_min = 1"):
        RunConfig(fit=FitConfig(k_min=2, k_max=3), population_test=TEST)
    with pytest.raises(ValueError, match="k_max of 2"):
        RunConfig(fit=FitConfig(k_max=1), population_test=TEST)
    with pytest.raises(ValueError, match="Gaussian"):
        RunConfig(fit=FitConfig(k_max=2, noise=NoiseConfig("poisson", percent=3.0, estimate=None)),
                  population_test=TEST)
    with pytest.raises(ValueError, match="null must be"):
        PopulationTestConfig(null="exact")
    with pytest.raises(ValueError, match="unknown"):
        PopulationTestConfig.from_dict({"sims": 3})
    c = RunConfig(fit=FitConfig(k_max=3), population_test=TEST)
    assert RunConfig.from_dict(c.to_dict()) == c


def test_the_run_takes_each_spectrum_k_from_the_test_and_stores_it(tmp_path):
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    cfg = config(population_test=PopulationTestConfig(simulations=4))

    class Stages:  # a progress hook that follows the stages
        def __init__(self):
            self.names, self.spans = [], []

        def start_stage(self, name, start, end):
            self.names.append(name)
            self.spans.append((start, end))

        def __call__(self, done, total):
            pass

    stages = Stages()
    res = run(raw, cfg, out=tmp_path / "b", progress=stages)
    # the fits and the test's null are stages of their own, one after the other (one stage,
    # the fits were its first few percent: 0 % for minutes)
    at = stages.names.index("fit")
    tested = stages.names.index("population test (self)")
    assert stages.spans[at][1] == stages.spans[tested][0]
    # one chunk, with a bundle: the fits are written before the test (owner, 2026-12-08)
    assert stages.names[at + 1:tested] == ["controls and quality before the test",
                                           "write fits before the test"]
    test = res.population_test
    assert test is not None and len(test) == len(res.fit)
    np.testing.assert_array_equal(res.fit.selected_K, test.selected_K)
    np.testing.assert_array_equal(res.bootstrap.selected_K, test.selected_K)
    with open_bundle(tmp_path / "b") as b:
        stored = b.population_test()
        assert b.manifest["configs"]["population_test"] == cfg.population_test.to_dict()
    for name in ("statistic", "null_mean", "null_var", "added_population", "p", "null_draws"):
        np.testing.assert_allclose(getattr(stored, name), getattr(test, name), rtol=1e-6,
                                   equal_nan=True)
    for name in ("null_kind", "narrow", "selected_K", "criterion_K"):
        np.testing.assert_array_equal(getattr(stored, name), getattr(test, name))
    assert stored.steps == test.steps and stored.d2o_fraction == cfg.controls.d2o_fraction
    # chunking does not change it
    stages = Stages()
    small = run(raw, dataclasses.replace(cfg, max_chunk=1), progress=stages)
    chunks = [x for x in stages.names
              if x.startswith(("fit, chunk", "population test (self), chunk"))]
    n = len(chunks) // 2
    assert n > 1 and chunks[:2] == [f"fit, chunk 1 of {n}",
                                    f"population test (self), chunk 1 of {n}"]
    np.testing.assert_allclose(small.population_test.null_draws, test.null_draws, rtol=1e-3,
                               atol=1e-3)
    np.testing.assert_array_equal(small.population_test.selected_K, test.selected_K)
    # a resumed bootstrap keeps the test
    again = resume_bootstrap(tmp_path / "b", bootstrap=cfg.bootstrap, add=True)
    np.testing.assert_array_equal(again.population_test.selected_K, test.selected_K)
    with open_bundle(tmp_path / "b") as b:
        assert b.population_test() is not None


def test_a_run_stopped_during_the_test_leaves_its_fits_and_the_next_finishes_it(tmp_path):
    """A run writes its fits before the population test, marked as waiting for the test and
    the bootstrap (the window shows them meanwhile; owner, 2026-12-08); stopped during the
    test, they stay, and the next run makes the test, as an uninterrupted run would."""
    from hxex.hooks import Cancelled
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    cfg = config(population_test=PopulationTestConfig(simulations=4))

    class StopAtTheTest:
        stop = False

        def start_stage(self, name, start, end):
            self.stop = self.stop or name.startswith("population test")

        def __call__(self, done, total):
            pass

    hook = StopAtTheTest()
    with pytest.raises(Cancelled):
        run(raw, cfg, out=tmp_path / "b", progress=hook, cancel=lambda: hook.stop)
    with open_bundle(tmp_path / "b") as b:
        assert b.pending == ["population_test", "bootstrap"]
        assert b.population_test() is None and len(b.fit()) > 0
        stages = b.manifest["stages"]  # stopped partway: the next run does them
        assert stages["population_test"]["state"] == stages["bootstrap"]["state"] == "pending"
    finished = run(raw, cfg, out=tmp_path / "b", overwrite=True)  # as hxex run updates
    whole = run(raw, cfg, out=tmp_path / "whole")
    np.testing.assert_array_equal(finished.population_test.selected_K,
                                  whole.population_test.selected_K)
    with open_bundle(tmp_path / "b") as b:
        assert b.pending == [] and b.population_test() is not None


def test_the_controls_lines_are_said_once_with_the_fits_written_before_the_test(
        tmp_path, monkeypatch, caplog):
    """The controls and the flags are worked out twice in a run that writes its fits before
    the population test; their log lines come once, from the pass after the test."""
    import logging

    from hxex import pipeline
    from test_run import config, raw_spectra

    said = pipeline.fit_controls

    def fit_controls(*args, **kwargs):
        logging.getLogger("hxex.controls").warning("controls worked out")
        return said(*args, **kwargs)

    monkeypatch.setattr(pipeline, "fit_controls", fit_controls)
    cfg = config(population_test=PopulationTestConfig(simulations=4))
    with caplog.at_level("WARNING", logger="hxex"):
        run(raw_spectra(n_series=2), cfg, out=tmp_path / "b")
    assert [r.getMessage() for r in caplog.records].count("controls worked out") == 1
    assert not logging.getLogger("hxex.controls").disabled


def test_the_project_file_turns_the_test_on(tmp_path):
    from hxex.config import run_config_from, template

    cfg = run_config_from({"fit": {"k_max": 2}, "population_test": {"simulations": 10}})
    assert cfg.population_test == PopulationTestConfig(simulations=10)
    assert run_config_from({"fit": {"k_max": 2}, "population_test": True}).population_test \
        == PopulationTestConfig()
    assert run_config_from({}).population_test is None
    assert "# [run.population_test]" in template("specexport")


@pytest.fixture(scope="module")
def tested_run():
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    return run(raw, config(population_test=PopulationTestConfig(simulations=4)))


def _forced(results, rows, statistic=1000.0, added=0.3, narrow=False):
    """``results`` with the test of ``rows`` (fit rows) reading two populations, strongly."""
    test = results.population_test
    st, ad, nw = test.statistic.copy(), test.added_population.copy(), test.narrow.copy()
    st[rows, 0], ad[rows, 0], nw[rows, 0] = statistic, added, narrow
    test = dataclasses.replace(test, statistic=st, added_population=ad, narrow=nw)
    return dataclasses.replace(_apart(results, rows, (2,)), population_test=test)


def _apart(results, rows, ks):
    """``results`` with the smallest population of the K-population fits (``ks``) of ``rows`` put
    1 D from its nearest neighbour: a second form, not one envelope split in two halves (a split
    the set does not count, ``set_test.MIN_SEPARATION``). The synthetic spectra are one
    population, so their own K + 1 fits are such splits (the undeuterated ones at 0 D)."""
    fit = results.fit
    fits = dict(fit.fits)
    for k in ks:
        f = fits[k]
        n, p = f.n.copy(), f.p.copy()
        A = np.nan_to_num(f.A, nan=np.inf)
        for i in np.atleast_1d(rows):
            j = int(np.argmin(A[i]))
            pos = n[i] * p[i]
            others = np.delete(pos, j)
            if np.min(np.abs(others - pos[j])) >= 1.0:
                continue
            # below the others where there is room (stays under full deuteration), else above
            low, high = float(np.min(others)), float(np.max(others))
            target = low - 1.0 if low >= 1.0 else high + 1.0
            n[i, j] = max(n[i, j], target, 1.0)
            p[i, j] = target / n[i, j]
        fits[k] = dataclasses.replace(f, n=n, p=p)
    return dataclasses.replace(results, fit=dataclasses.replace(fit, fits=fits))


def _set_k(up, role, time=None):
    rows = up.where(role=role, K=1, rank=1)
    if time is not None:
        rows &= up.time == time
    return up.best_set_K[rows], up.best_set_reason[rows]


def test_the_sets_take_their_k_from_the_test(tested_run):
    from hxex.analysis import species_uptake
    from hxex.analysis.settings import population_rule
    from hxex.report import Results

    res = Results.from_run(tested_run)
    assert population_rule(None, res) == "population_test"
    up = species_uptake(res, populations="population_test")
    assert np.isfinite(up.set_p_1).all() and np.isnan(up.set_p_2).all()
    assert (up.best_set_K == 1).all()
    assert all(r.startswith("population test (set): one") for r in up.best_set_reason)
    # the labelled spectra reading two make their sets two
    labelled = np.flatnonzero(res.fit.role == "")
    up = species_uptake(_forced(res, labelled), populations="population_test")
    k, reason = _set_k(up, "", 60.0)
    assert (k == 2).all() and all(r.startswith("population test (set): two") for r in reason)
    assert (_set_k(up, "undeut")[0] == 1).all()
    # the width check is a flag only: the sets keep their two
    up = species_uptake(_forced(res, labelled, narrow=True), populations="population_test")
    assert (_set_k(up, "", 60.0)[0] == 2).all()
    # without the test, best_set_K is the criterion's and the rule says so
    bare = dataclasses.replace(res, population_test=None)
    assert population_rule(None, bare) == "best_set"
    with pytest.raises(ValueError, match=r"\[run.population_test\]"):
        population_rule("population_test", bare)


def test_a_peptide_whose_undeuterated_set_reads_two_is_flagged_or_capped(tested_run):
    from hxex.analysis import SpeciesFilters, species_uptake
    from hxex.report import Results

    res = Results.from_run(tested_run)
    role = np.asarray(res.fit.role)
    # series 0's undeuterated spectra and every labelled spectrum read two
    series0 = np.asarray(res.fit.data_id) == 0
    forced = _forced(res, np.flatnonzero((role == "undeut") & series0 | (role == "")))
    up = species_uptake(forced, populations="population_test")  # by default: flagged, not capped
    assert (_set_k(up, "undeut")[0] == 2).all()  # one peptide, both series in its sets
    assert (_set_k(up, "", 60.0)[0] == 2).all() and up.undeuterated_two.all()
    capped = species_uptake(forced, populations="population_test",
                            filters=SpeciesFilters(undeuterated_cap=True))
    k, reason = _set_k(capped, "", 60.0)
    assert (k == 1).all() and all("undeuterated_cap" in r for r in reason)
    assert not species_uptake(Results.from_run(tested_run),
                              populations="population_test").undeuterated_two.any()


def test_a_time_point_promoted_to_a_control_keeps_its_test(tested_run):
    """Audit 2026-11-01 Analysis 34: [analysis.controls] fulldeut_at / undeut_at promote a time
    point; its sets are keyed as the tables key them, so they keep the test's verdict."""
    from hxex.analysis import SpeciesFilters, species_uptake
    from hxex.report import Results

    res = Results.from_run(tested_run)
    labelled = np.flatnonzero(res.fit.role == "")
    forced = _forced(res, labelled)
    # a labelled point as the undeuterated control reads high: keep the series to look at it
    keep = SpeciesFilters(stand_in_controls="include")
    # the undeuterated control is then the point alone (undeut_marked = false): beside the
    # marked ones, its spectra read above m0_max and are left out of it (HISTORY 286)
    alone = {"undeut_at": 60.0, "undeut_marked": False}
    for change, role in (({"fulldeut_at": 60.0}, "fulldeut"), (alone, "undeut")):
        up = species_uptake(forced, populations="population_test", controls=change,
                            filters=keep)
        rows = up.where(K=1, rank=1) & (up.time == 60.0)
        assert rows.any() and set(up.role[rows]) == {role}
        assert np.isfinite(up.set_p_1[rows]).all()
        assert all(r.startswith("population test (set): two") for r in up.best_set_reason[rows])
    # a promoted undeuterated set reading two is the peptide's undeuterated_two
    up = species_uptake(forced, populations="population_test", controls=alone, filters=keep)
    assert up.undeuterated_two.all()


def test_narrow_component_is_the_flag_of_the_fit_at_the_spectrums_k():
    from types import SimpleNamespace

    from hxex.report.tables import _test_columns

    # steps one and two: the K = 2 and K = 3 fits' flags
    narrow = np.array([[True, False], [True, False], [False, True], [False, True]])
    test = SimpleNamespace(criterion_K=np.ones(4), steps=(1, 2), p=np.zeros((4, 2)),
                           narrow=narrow, null_kind=np.full((4, 2), "simulated"), config=TEST,
                           added_peak=np.full((4, 2), np.nan))
    cols = _test_columns(SimpleNamespace(population_test=test,
                                         effective_K=np.array([1, 2, 2, 3])))
    # K = 1 never; K = 2 the first step's flag; K = 3 the second's
    np.testing.assert_array_equal(cols["narrow_component"], [False, True, False, True])


def test_the_residue_tiers_follow_the_rule():
    from hxex.analysis.residues import population_tiers

    s2 = np.array([0.001, 0.001, 0.001, 0.5, 0.5, 0.001, 0.001, np.nan])
    a2 = np.array([0.6, 0.4, 0.1, 0.4, 0.1, 0.6, 0.6, 0.5])
    s3 = np.array([0.5, 0.5, 0.5, 0.5, 0.5, 0.001, 0.001, 0.5])
    a3 = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.4, 0.7, 0.0])
    assert list(population_tiers(s2, a2, s3, a3)) == [
        "two, localised", "two", "undecided", "undecided", "no sign", "three",
        "three, localised", ""]
    # three needs two first
    assert population_tiers([0.5], [0.1], [0.001], [0.7])[0] == "no sign"


def test_sets_never_tested_take_no_part_in_the_residue_levels():
    """Audit 2026-10-28 question 16: a set without a p-value at step one (never tested) leaves
    the residue's strength and agreement; one tested at step one that read one still enters
    step two with z = 0."""
    from scipy.stats import norm

    from hxex.analysis.residues import _test_levels

    z = np.ones((3, 1))  # three sets covering one residue with equal weight
    p1 = np.array([0.002, 0.5, np.nan])
    tested = np.isfinite(p1)
    s, a = _test_levels(z, p1, np.array([True, False, False]), 1.0, tested)
    zs = norm.isf([0.002, 0.5])
    assert a[0] == pytest.approx(0.5)
    assert s[0] == pytest.approx(norm.sf(zs.sum() / np.sqrt(2)))
    p2 = np.array([0.2, np.nan, np.nan])  # the second set read one: z = 0 at step two
    s, a = _test_levels(z, p2, np.array([False, False, False]), 1.0, tested)
    assert a[0] == 0 and s[0] == pytest.approx(norm.sf(norm.isf(0.2) / np.sqrt(2)))


def test_the_residues_carry_the_tiers(tested_run):
    from hxex.analysis import residue_map, species_uptake
    from hxex.report import Results

    res = Results.from_run(tested_run)
    labelled = np.flatnonzero(res.fit.role == "")
    up = species_uptake(_forced(res, labelled), populations="population_test")
    rm = residue_map(up, population_test=True)
    one = rm.where(K=1, time=60.0) & ~rm.no_amide
    assert set(rm.population_tier[one]) == {"two, localised"}
    assert (rm.test_agreement_2[one] == 1).all() and (rm.test_strength_2[one] < 0.01).all()
    un = rm.where(K=1, role="undeut") & ~rm.no_amide
    assert set(rm.population_tier[un]) == {"no sign"}
    assert (rm.population_tier[rm.K == 2] == "").all()
    assert set(residue_map(up, population_test=False).population_tier) == {""}
    # the rule travels with the tables: the species table records it, the residue map and the
    # choice follow it, and the results' own rule is the default (as in hxex analyse)
    assert up.populations == "population_test"
    assert list(residue_map(up).population_tier) == list(rm.population_tier)
    from hxex.analysis import choose_populations

    assert np.array_equal(choose_populations(rm).two_populations,
                          choose_populations(rm, tiers=True).two_populations)
    assert species_uptake(res).populations == "population_test"
    assert species_uptake(res, populations="best_set").populations == "best_set"


def test_the_analysis_uses_the_test_and_draws_the_tiers(tested_run, tmp_path):
    import csv

    from hxex.analysis import AnalysisConfig
    from hxex.report import Results, write_analysis

    files = write_analysis(Results.from_run(tested_run),
                           AnalysisConfig(fragments=None, residue_level=True), tmp_path / "a")
    names = {p.name for p in files}
    assert "population_tiers.pdf" in names
    # the tier map's data table: a row per sample, point and residue with a tier
    from hxex.analysis import residue_map, species_uptake
    from hxex.gui.figures import figure_rows
    from hxex.report.tiers import plot_population_tiers

    rm = residue_map(species_uptake(Results.from_run(tested_run),
                                    populations="population_test"))
    columns, table = figure_rows(plot_population_tiers(rm))
    assert columns[:7] == ["sample", "time", "time_label", "residue", "population_tier",
                           "test_strength_2", "test_agreement_2"]
    assert table and all(r["population_tier"] for r in table)
    # a page of a long time course: NaN stands for the controls' rows, else the times given
    labels = [t.get_text() for t in plot_population_tiers(rm, times=[np.nan]).axes[0]
              .get_yticklabels()]
    assert labels and all("deuterated" in label for label in labels)
    later = plot_population_tiers(rm, times=[60.0])
    assert {r["time"] for r in figure_rows(later)[1]} == {60.0}
    # each row outlines the residue blocks of its residues (the resolution), as the
    # significance maps do; every residue of a block shares its tier
    k1 = (rm.K == 1) & (rm.population_tier != "") & ~rm.no_amide
    wanted = {(str(s), int(a), int(b)) for s, a, b in
              zip(rm.sample[k1], rm.block_start[k1], rm.block_end[k1], strict=True)}
    assert wanted
    for s, a, _ in wanted:
        inside = k1 & (rm.sample == s) & (rm.block_start == a)
        for t in set(rm.time[inside].tolist()):
            same = inside & (np.isnan(rm.time) if np.isnan(t) else rm.time == t)
            assert len(set(rm.population_tier[same & (rm.role == rm.role[same][0])])) == 1
    outlined = set()
    for p in plot_population_tiers(rm).axes[0].patches:
        gid = p.get_gid() or ""
        if gid.startswith("block:"):
            first, last = gid.rsplit(":", 1)[1].split("-")
            outlined.add((gid.split(":")[1].split()[0], int(first), int(last)))
    assert outlined == wanted
    plain = plot_population_tiers(rm, block_outline=None)
    assert not any((p.get_gid() or "").startswith("block:") for p in plain.axes[0].patches)
    with open(tmp_path / "a" / "species_uptake.csv") as fh:
        row = next(csv.DictReader(fh))
    assert row["set_p_1"] != "" and row["best_set_reason"].startswith("population test (set)")
    with open(tmp_path / "a" / "residues.csv") as fh:
        tiers = {r["population_tier"] for r in csv.DictReader(fh) if r["K"] == "1"}
    assert "no sign" in tiers
    settings = (tmp_path / "a" / "analysis_settings_used.toml").read_text()
    assert 'populations = "population_test"' in settings


def test_a_second_step_tests_two_against_three(mixed, tmp_path):
    from hxex.io import write_bundle

    data, _, _ = mixed
    rows = np.array([0, 6, 7])
    sub = data.select(rows)
    fit = fit_models(sub, dataclasses.replace(FIT, k_max=3))
    test = population_test(sub, fit, dataclasses.replace(TEST, simulations=3))
    assert test.steps == (1, 2) and test.null_draws.shape == (3, 2, 3)
    assert (test.null_kind == SIMULATED).all() and np.isfinite(test.p).all()
    assert test.selected_K[0] == 1 and (test.selected_K[1:] >= 2).all()
    fit = dataclasses.replace(fit, selected_K=test.selected_K.copy())
    write_bundle(tmp_path / "b", measurements=sub, fit=fit, population_test=test)
    with open_bundle(tmp_path / "b") as b:
        stored = b.population_test()
    np.testing.assert_allclose(stored.null_draws, test.null_draws, rtol=1e-6)
    np.testing.assert_array_equal(stored.null_kind, test.null_kind)
    np.testing.assert_allclose(stored.added_peak, test.added_peak)
    assert stored.floor == test.floor == FIT.min_population
    assert stored.config == test.config and stored.config.min_peak_sd == 10.0


def test_a_small_population_that_stands_out_of_the_noise_counts():
    """The test's minimum: an added population counts at 0.10 or more, or, between the fit's own
    minimum (``floor``) and 0.10, when its own component's tallest bin is at least ``min_peak_sd``
    noise sd; ``min_peak_sd`` None (false) leaves the share alone, and a peak not measured (NaN)
    never counts."""
    from hxex.population_test import large_enough, steps_K

    cfg = PopulationTestConfig()
    assert cfg.min_peak_sd == 10.0
    added = np.array([0.30, 0.08, 0.08, 0.04, 0.08])
    peak = np.array([2.0, 12.0, 6.0, 40.0, np.nan])
    np.testing.assert_array_equal(large_enough(added, peak, cfg, 0.05),
                                  [True, True, False, False, False])
    off = dataclasses.replace(cfg, min_peak_sd=None)
    np.testing.assert_array_equal(large_enough(added, peak, off, 0.05),
                                  [True, False, False, False, False])
    np.testing.assert_array_equal(large_enough(added, peak, cfg, 0.03),
                                  [True, True, False, True, False])
    p = np.full((5, 1), 1e-9)
    ks = steps_K(p, added[:, None], np.ones((5, 1), bool), cfg, peak=peak[:, None], floor=0.05)
    np.testing.assert_array_equal(ks, [2, 2, 1, 1, 1])
    with pytest.raises(ValueError, match="min_peak_sd"):
        PopulationTestConfig(min_peak_sd=-1.0)


def test_a_test_stored_before_the_peaks_reads_with_the_share_alone(mixed, tmp_path):
    """A bundle whose test has no peak columns (made before them) reads with NaN peaks and
    min_peak_sd None, so its decisions stay those of the share alone and a run sees the setting
    changed (it then redecides the test, keeping the null simulations)."""
    import pyarrow.parquet as pq

    from hxex.io import write_bundle
    from hxex.io.bundle import _read_population_test

    data, _, _ = mixed
    sub = data.select(np.array([0, 6, 7]))
    fit = fit_models(sub, FIT)
    test = population_test(sub, fit, dataclasses.replace(TEST, simulations=3))
    assert np.isfinite(test.added_peak).all()
    write_bundle(tmp_path / "b", measurements=sub, fit=fit, population_test=test)
    table = pq.read_table(tmp_path / "b" / "population_test.parquet")
    old_table = table.drop([c for c in table.column_names if c.startswith("added_peak_")])
    old = _read_population_test(old_table, {k: v for k, v in test.config.to_dict().items()
                                            if k != "min_peak_sd"}, test.steps, test.d2o_fraction)
    assert old.config.min_peak_sd is None and np.isnan(old.added_peak).all()
    np.testing.assert_array_equal(old.selected_K, test.selected_K)


def test_a_set_at_three_keeps_its_k_beside_the_described_two(tested_run):
    from hxex.analysis import species_uptake
    from hxex.analysis.set_test import SetTest
    from hxex.analysis.species import _set_key, test_set
    from hxex.report import Results

    up = species_uptake(Results.from_run(tested_run))
    cols = up.columns()
    keys = {_set_key(*(cols[n][i] for n in ("run", "sample", "peptide", "modification", "start",
                                             "end", "time", "role"))) for i in range(len(up))}
    three = SetTest(K=3, p=(1e-9, 1e-5), added=(0.3, 0.2), n_spectra=3, n_tested=3,
                    undeuterated_two=False, reason="population test (set): three")
    out = test_set(cols, {key: three for key in keys})
    assert (out["set_test_K"] == 3).all() and (out["best_set_K"] == 2).all()
    assert all("K = 3 not kept" in r for r in out["best_set_reason"])
    # a set the test never saw reads 0, as without the test (audit 2026-11-01 Low 68)
    none = test_set(cols, {})
    assert (none["set_test_K"] == 0).all() and (none["best_set_K"] == 1).all()
    assert set(none["best_set_reason"]) == {"not tested: one population"}


def test_borderline_follows_the_test_when_it_is_on():
    from hxex.analysis.compare import compare_population_counts

    key = ("PEPTIDE", "", 1, 7, 60.0)
    best = {("", "WT", *key): (1, 5.0), ("", "A", *key): (2, -50.0),
            ("", "B", *key): (2, -50.0)}
    # A: clear by the criterion and by the test; B: clear by the criterion, borderline by p
    set_p = {("", "WT", *key): (0.5, np.nan), ("", "A", *key): (1e-6, np.nan),
             ("", "B", *key): (0.005, np.nan)}
    by_criterion = compare_population_counts(best, "WT")
    assert not by_criterion.borderline.any() and np.isnan(by_criterion.p).all()
    by_test = compare_population_counts(best, "WT", set_p=set_p, significance=0.01)
    order = list(by_test.sample)
    assert list(by_test.borderline[[order.index("A"), order.index("B")]]) == [False, True]
    assert by_test.p_reference[0] == 0.5


def test_a_statistic_below_the_loss_precision_is_zero():
    from hxex.population_test import statistic_of

    # an exact fit at K and K + 1: rounding noise is no evidence (it gave arbitrary p-values)
    np.testing.assert_array_equal(statistic_of([1.8e-4, 20.0, 20.0, np.nan],
                                               [1.8e-4 - 1e-17, 19.0, 20.5, 1.0]),
                                  [0.0, 2.0, 0.0, np.nan])
    assert statistic_of([1000.0], [1000.0 - 0.05])[0] == 0.0  # below 1e-4 of the loss


def test_the_residue_choice_follows_the_tiers(tested_run):
    from hxex.analysis import residue_map, species_uptake
    from hxex.analysis.populations import ChoiceConfig, choose_populations
    from hxex.report import Results

    res = Results.from_run(tested_run)
    labelled = np.flatnonzero(res.fit.role == "")
    up = species_uptake(_forced(res, labelled), populations="population_test")
    rm = residue_map(up, two_population_peptides=True, population_test=True)
    choice = choose_populations(rm, tiers=True)
    at = choice.where(time=60.0) & np.isfinite(choice.fD_low)
    assert at.any() and choice.two_populations[at].all()
    assert (choose_populations(rm, ChoiceConfig(tier="localised"), tiers=True)
            .two_populations[at].all())
    plain = choose_populations(residue_map(species_uptake(res, populations="population_test"),
                                           two_population_peptides=True,
                                           population_test=True), tiers=True)
    some = np.isfinite(plain.fD_avg) & np.isfinite(plain.fD_low)
    assert not plain.two_populations.any()
    assert set(plain.reason[some]) <= {"tier: no sign", "tier: undecided"}
    with pytest.raises(ValueError, match="tier"):
        ChoiceConfig(tier="three")
    # audit 2026-11-01 Low 65: a tier the localised setting does not draw says so
    for tier in ("two", "three"):
        forced = dataclasses.replace(rm, population_tier=np.where(
            np.asarray(rm.population_tier, dtype=object) != "", tier, ""))
        local = choose_populations(forced, ChoiceConfig(tier="localised"), tiers=True)
        assert not local.two_populations[at].any()
        assert set(local.reason[at]) == {f"tier: {tier}, not localised: one drawn"}


def test_spectra_above_full_deuteration_leave_the_test(tested_run):
    from hxex.analysis import SpeciesFilters, left_out_summary, species_uptake
    from hxex.report import Results

    res = Results.from_run(tested_run)
    forced = _forced(res, np.flatnonzero(res.fit.role == ""))
    assert (_set_k(species_uptake(forced, populations="population_test"), "", 60.0)[0] == 2).all()
    # every two-population fit above a (deliberately low) limit: the sets are not tested, not
    # one population (PLAN Next steps 40); their values come from the K = 1 fits
    low = SpeciesFilters(max_fD=0.01)
    up = species_uptake(forced, populations="population_test", filters=low)
    k, reason = _set_k(up, "", 60.0)
    rows = up.where(role="", K=1, rank=1) & (up.time == 60.0)
    assert (k == 1).all() and (up.set_test_K[rows] == 0).all()
    assert np.isnan(np.asarray(up.set_p_1[rows], float)).all()
    assert all(r.startswith("population test (set): not tested: no spectrum to test (")
               and "above full deuteration" in r for r in reason)
    from hxex.analysis.set_test import set_tests, set_words

    tests = set_tests(forced, filters=low, quiet=True)
    held = [t for t in tests.values() if t.K == 0]
    assert held and {set_words(t) for t in held} == {"not tested"}
    summary = left_out_summary(forced, low, population_test=True)
    row = [i for i, w in enumerate(summary["what"]) if w.startswith("held out of the test")]
    assert len(row) == 1 and summary["count"][row[0]] > 0


def _same_arrays(a, b, names=None):
    """Every array field of two results (or those ``names``) equal, NaN where NaN (numbers to
    rounding: a bootstrap of a few spectra adds up in another order than one of the chunk)."""
    for name in names or [f.name for f in dataclasses.fields(a)]:
        x, y = getattr(a, name), getattr(b, name)
        if isinstance(x, np.ndarray) and x.dtype.kind == "f":
            np.testing.assert_allclose(x, y, rtol=1e-9, atol=0, equal_nan=True, err_msg=name)
        elif isinstance(x, np.ndarray):
            np.testing.assert_array_equal(x, y, err_msg=name)


# a permissive test, so that the test's K differs from the criterion's (and the bootstrap of
# the spectra whose K changed is patched)
LOOSE = PopulationTestConfig(simulations=4, significance=0.99, min_population=0.0)


@pytest.mark.parametrize("screen", [False, True])
def test_resume_adds_the_test_as_a_run_with_it_would(tmp_path, screen):
    """hxex resume with [run.population_test] keeps the bundle's fits and gives the test, the
    K, the quality flags and the bootstrap of a run with the test: from the fixed-K bootstrap
    where there is one, else a bootstrap of the spectra whose K changed. A fit made with the
    criterion's screen has the series the test's screen fits differently fitted again."""
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    base = config()
    base = dataclasses.replace(
        base, fit=dataclasses.replace(base.fit, screen=screen),
        bootstrap=dataclasses.replace(base.bootstrap, ks="selected" if screen else (1, 2)))
    plain = run(raw, base, out=tmp_path / "b")
    fresh = run(raw, dataclasses.replace(base, population_test=LOOSE))
    assert (fresh.fit.selected_K != plain.fit.selected_K).any()
    res = resume_bootstrap(tmp_path / "b", population_test=LOOSE, project_file={"project": "p"})
    np.testing.assert_array_equal(res.fit.selected_K, fresh.fit.selected_K)
    _same_arrays(res.population_test, fresh.population_test)
    _same_arrays(res.bootstrap, fresh.bootstrap)
    _same_arrays(res.quality, fresh.quality)
    for k in fresh.fit.k_values:
        _same_arrays(res.fit.fits[k], fresh.fit.fits[k])
    with open_bundle(tmp_path / "b") as b:
        np.testing.assert_array_equal(b.population_test().selected_K, fresh.fit.selected_K)
        assert b.manifest["configs"]["run"]["population_test"] == LOOSE.to_dict()
        assert b.manifest["configs"]["project_file"] == {"project": "p"}
        [entry] = b.manifest["provenance"]["resumed"]
        assert entry["added"] == "population test" and entry["project_file_replaced"]
    if screen:
        return
    # a test with other settings is made again, as a run with them makes it
    other = PopulationTestConfig(simulations=4)
    again = resume_bootstrap(tmp_path / "b", population_test=other)
    fresh = run(raw, dataclasses.replace(base, population_test=other))
    np.testing.assert_array_equal(again.fit.selected_K, fresh.fit.selected_K)
    _same_arrays(again.population_test, fresh.population_test)
    _same_arrays(again.bootstrap, fresh.bootstrap)
    with open_bundle(tmp_path / "b") as b:
        assert len(b.manifest["provenance"]["resumed"]) == 2


def test_resume_refuses_the_test_for_fits_that_cannot_carry_it(tmp_path):
    from test_run import config, raw_spectra

    base = config(bootstrap=None)
    run(raw_spectra(n_series=1), dataclasses.replace(
        base, fit=dataclasses.replace(base.fit, k_max=1)), out=tmp_path / "b")
    with pytest.raises(ValueError, match="cannot carry the population test.*k_max.*run again"):
        resume_bootstrap(tmp_path / "b", population_test=TEST)


def test_sets_with_three_populations_are_bootstrapped_at_their_number(tmp_path, monkeypatch,
                                                                       caplog):
    """[run.bootstrap] set_k (on by default): with the population test, the spectra of the sets
    it puts at three populations or more are bootstrapped at the set's number where they have
    no bootstrap there (their average comes from that description); the log says so, and
    hxex resume adds it to a bundle without it, records it, and then has nothing left to add."""
    import logging

    from hxex.analysis import set_test
    from hxex.pipeline import NothingToResume
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    base = config()
    cfg = config(fit=dataclasses.replace(base.fit, k_max=3),
                 population_test=PopulationTestConfig(simulations=4))
    assert cfg.bootstrap.set_k
    off = dataclasses.replace(cfg, bootstrap=dataclasses.replace(cfg.bootstrap, set_k=False))
    plain = run(raw, off, out=tmp_path / "b")
    labelled = np.flatnonzero(np.asarray(plain.fit.role) == "")
    first = np.asarray(plain.fit.time, dtype=float)[labelled].min()
    rows = labelled[np.asarray(plain.fit.time, dtype=float)[labelled] == first]
    ids = [str(plain.fit.spectrum_id[i]) for i in rows]
    calls = []

    def three(results, **kw):  # one set at three populations: the first time's spectra
        calls.append(kw)
        return dict.fromkeys(ids, (3,)), 1

    monkeypatch.setattr(set_test, "set_k_spectra", three)
    with caplog.at_level(logging.INFO, logger="hxex"):
        res = run(raw, cfg)
    assert ("of the 1 sets of the population test (set) at their set's number of populations"
            in caplog.text)
    assert calls and calls[0]["filters"] is not None  # the analysis's default filters
    want = [i for i in rows if res.fit.selected_K[i] != 3]  # K = 3 chosen: its own bootstrap
    assert want
    by3 = res.bootstrap_by_k[3]
    assert all(by3.covers(i) for i in want)
    assert not any(by3.covers(i) for i in range(len(res.fit)) if i not in want)
    assert 3 not in (plain.bootstrap_by_k or {})

    # resume adds it to the bundle made without it, as the run made it
    again = resume_bootstrap(tmp_path / "b", bootstrap=cfg.bootstrap)
    np.testing.assert_allclose(again.bootstrap_by_k[3].mean_se[want], by3.mean_se[want])
    with open_bundle(tmp_path / "b") as b:
        assert [e["added"] for e in b.manifest["provenance"]["resumed"]] == [
            "bootstrap at set K"]
        assert b.bootstrap(3).covers(want[0])
    with pytest.raises(NothingToResume):
        resume_bootstrap(tmp_path / "b", bootstrap=cfg.bootstrap)


def test_the_set_k_spectra_are_those_the_average_takes_at_that_k(monkeypatch):
    """set_k_spectra names the spectra of a set at the set's K: not those the review rejected
    (or the filters leave out); one kept at one population gives its K = 1 mean, so K = 1."""
    from hxex.analysis import SpeciesFilters
    from hxex.analysis import set_test as st
    from hxex.io.bundle import ReviewTable
    from hxex.report.results import Results
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    res = Results.from_run(run(raw, config(population_test=PopulationTestConfig(simulations=4))))
    real = st.set_tests

    def all_three(results, **kw):  # every set read as three populations
        return {key: dataclasses.replace(t, K=3) for key, t in real(results, **kw).items()}

    monkeypatch.setattr(st, "set_tests", all_three)
    labelled = [str(s) for s, r in zip(res.fit.spectrum_id, res.fit.role, strict=True) if r == ""]
    every, n_sets = st.set_k_spectra(res, filters=SpeciesFilters(replicate_outlier=None))
    assert n_sets and set(every) <= set(labelled) and set(every.values()) == {(3,)}
    rejected, one = sorted(every)[:2]
    review = ReviewTable(
        spectrum_id=np.array([rejected, one], dtype=object),
        status=np.array(["rejected", "unreviewed"], dtype=object),
        k_override=np.array([0, 1], dtype=np.int64), note=np.array(["", ""], dtype=object),
        updated=np.array(["", ""], dtype=object))
    fewer, n = st.set_k_spectra(res.with_review(review),
                                filters=SpeciesFilters(replicate_outlier=None))
    # the one kept at one population gives its K = 1 mean: bootstrapped at K = 1
    assert set(fewer) == set(every) - {rejected} and fewer[one] == (1,) and n == n_sets


def test_set_k_bootstraps_each_spectrum_at_the_k_its_sets_values_come_from(monkeypatch):
    """[run.bootstrap] set_k (owner, 2026-11-10: "every spectrum gets a bootstrap at the K its
    set's average takes"): the spectra of a set at two are bootstrapped at K = 2 (its
    description), and, once those errors exist, at K = 1 where the set's average is the K = 1
    mean (its positions close: a second pass), each at the K it was not selected at. Those
    partial bootstraps do not open the K = 2 comparisons between samples, which need every
    spectrum."""
    from hxex import pipeline
    from hxex.analysis import SpeciesFilters
    from hxex.analysis import set_test as st
    from hxex.report.results import Results
    from test_run import config, raw_spectra

    real = st.set_tests

    def all_two(results, **kw):  # every set read as two populations
        return {key: dataclasses.replace(t, K=2) for key, t in real(results, **kw).items()}

    monkeypatch.setattr(st, "set_tests", all_two)

    class Stages:  # what a progress log is told: the stages and the units in each
        def __init__(self):
            self.stages, self.units = [], {}

        def start_stage(self, name, start, end):
            self.stages.append((name, start, end))

        def __call__(self, done, total):
            self.units.setdefault(self.stages[-1][0] if self.stages else "", []).append(done)

    seen = Stages()
    res = run(raw_spectra(n_series=2), config(population_test=PopulationTestConfig(simulations=4)),
              progress=seen)
    # the set-K bootstrap reports its units, so its percent and time left are said (owner,
    # 2026-11-11: it said only "still working" for minutes)
    span = next(s for s in seen.stages if s[0] == "bootstrap set K")
    assert span[2] > span[1]
    assert max(seen.units["bootstrap set K"]) > span[1]
    first, n_sets = st.set_k_spectra(Results.from_run(res), filters=SpeciesFilters())
    assert n_sets and set(first.values()) == {(2,)}
    averages = pipeline._set_averages(Results.from_run(res), None)
    wanted, _ = st.set_k_spectra(Results.from_run(res), filters=SpeciesFilters(),
                                 averages=averages)
    assert set(wanted) == set(first) and set(wanted.values()) <= {(1, 2), (2,)}
    assert (1, 2) in set(wanted.values())  # close positions: the average is the K = 1 mean
    index = {str(s): i for i, s in enumerate(res.fit.spectrum_id)}
    for sid, ks in wanted.items():
        i = index[sid]
        for k in ks:
            assert (res.fit.selected_K[i] == k and res.bootstrap.covers(i)) or (
                res.bootstrap_by_k[k].covers(i)), (sid, k)
    r = Results.from_run(res)
    assert r.bootstrap_by_k and not any(r.bootstraps_every_spectrum(k) for k in (1, 2))
    every = dataclasses.replace(r.bootstrap_by_k[min(r.bootstrap_by_k)], config=dataclasses.replace(
        res.config.bootstrap, ks=(1, 2)))
    assert dataclasses.replace(r, bootstrap_by_k={min(r.bootstrap_by_k): every}
                               ).bootstraps_every_spectrum(min(r.bootstrap_by_k))


def test_resume_adds_a_k_to_ks_without_making_the_bootstrap_again(tmp_path, monkeypatch):
    """Settings that only add to a bundle's bootstrap (ks gains a K) keep what is there and
    bootstrap every spectrum at the new K alone, as a run with it gives (each spectrum is
    seeded from its own id); the bundle records the union and has nothing left to add;
    settings that change the values are refused without add=True."""
    from hxex import pipeline
    from hxex.pipeline import NothingToResume
    from test_run import config, raw_spectra

    raw = raw_spectra(n_series=2)
    cfg = config()
    first = run(raw, cfg, out=tmp_path / "b")
    with_two = dataclasses.replace(cfg.bootstrap, ks=(2,))
    fresh = run(raw, config(bootstrap=with_two))

    def again(*_a, **_k):
        raise AssertionError("the bootstrap was made again")

    monkeypatch.setattr(pipeline, "_bootstrap_part", again)
    added = resume_bootstrap(tmp_path / "b", bootstrap=with_two)
    np.testing.assert_array_equal(added.bootstrap.mean_se, first.bootstrap.mean_se)
    fitted = added.fit.fitted(2)
    assert fitted.any() and all(added.bootstrap_by_k[2].covers(int(i))
                                for i in np.flatnonzero(fitted))
    np.testing.assert_allclose(added.bootstrap_by_k[2].mean_se[fitted],
                               fresh.bootstrap_by_k[2].mean_se[fitted])
    with open_bundle(tmp_path / "b") as b:
        assert b.manifest["configs"]["bootstrap"]["ks"] == [2]
        assert b.manifest["provenance"]["resumed"][-1]["added"] == "bootstrap at K = 2"
    with pytest.raises(NothingToResume):  # back to "selected": the K = 2 bootstrap stays
        resume_bootstrap(tmp_path / "b", bootstrap=cfg.bootstrap)
    with pytest.raises(ValueError, match=r"\(n_boot\) change its values"):
        resume_bootstrap(tmp_path / "b", bootstrap=dataclasses.replace(cfg.bootstrap, n_boot=4))


def test_the_steps_above_decide_up_to_only_flag():
    from hxex.population_test import decided_and_flag, decided_steps

    config = PopulationTestConfig(decide_up_to=2)
    assert decided_steps(config, (1, 2, 3)) == 1 and decided_steps(TEST, (1, 2, 3)) == 3
    p = np.array([[1e-6, 1e-6], [1e-6, 0.5], [0.5, 1e-6], [1e-6, np.nan]])
    added = np.full((4, 2), 0.3)
    usable = np.isfinite(p)
    k, more = decided_and_flag(p, added, usable, config, 1)
    np.testing.assert_array_equal(k, [2, 2, 1, 2])
    np.testing.assert_array_equal(more, [True, False, False, False])
    # every step deciding: the first row reads three, nothing is flagged
    k, more = decided_and_flag(p, added, usable, TEST, 2)
    np.testing.assert_array_equal(k, [3, 2, 1, 2])
    assert not more.any()
    with pytest.raises(ValueError, match="decide_up_to"):
        PopulationTestConfig(decide_up_to=0)
    c = RunConfig(fit=FitConfig(k_max=3), population_test=config)
    assert RunConfig.from_dict(c.to_dict()) == c
    from hxex.config import run_config_from

    read = run_config_from({"fit": {"k_max": 3}, "population_test": {"decide_up_to": 2}})
    assert read.population_test.decide_up_to == 2
    read = run_config_from({"fit": {"k_max": 3}, "population_test": {"decide_up_to": False}})
    assert read.population_test.decide_up_to is None


def test_a_three_population_spectrum_is_flagged_when_the_test_decides_two(mixed):
    """With ``decide_up_to = 2`` the step from two to three uses the chi-square reference (no
    simulation) and flags the spectra it would take to three; their K stays at two."""
    data, _, _ = mixed
    three = [spectrum([(0.33, 18, 0.08), (0.33, 18, 0.5), (0.34, 18, 0.92)], noise=0.002,
                      seed=30 + s) for s in range(2)]
    xs = [np.arange(N_MAX + 1, dtype=float)] * 4
    ys = [np.asarray(data.bins[0], float), np.asarray(data.bins[6], float)] + [y for _, y in three]
    sub = Measurements.from_arrays(xs, ys, [None] * 4, [N_MAX] * 4,
                                   spectrum_id=["one", "two", "three_a", "three_b"])
    fit = fit_models(sub, dataclasses.replace(FIT, k_max=3))
    full = population_test(sub, fit, dataclasses.replace(TEST, simulations=4))
    capped = population_test(sub, fit, dataclasses.replace(TEST, simulations=4, decide_up_to=2))
    assert (full.selected_K[2:] == 3).all()
    assert (capped.null_kind[:, 0] == SIMULATED).all()
    assert (capped.null_kind[:, 1] == CHI_SQUARE).all() and np.isnan(capped.null_draws[:, 1]).all()
    # the decided step is the same test (same simulations): K is the full test's, capped at two
    np.testing.assert_array_equal(capped.selected_K, np.minimum(full.selected_K, 2))
    np.testing.assert_allclose(capped.p[:, 0], full.p[:, 0])
    # the chi-square reference flags the three-population spectra (it is looser than the
    # simulated null, so a clean two may be flagged too: a flag, never a decision)
    assert capped.more_populations_possible()[2:].all()
    assert not full.more_populations_possible().any()


def test_sets_above_decide_up_to_are_flagged_and_keep_their_decided_k(tmp_path):
    """A set whose spectra would read three is put at two with ``decide_up_to = 2``, flagged
    ``more_populations_possible`` in species_uptake.csv, and its two-against-three p-value is
    left empty (it decides nothing, so the residue tiers stop at two); spectra.csv carries the
    spectrum's flag."""
    from hxex.analysis import species_uptake
    from hxex.report import Results
    from hxex.report.tables import spectra_table
    from test_run import config, raw_spectra

    base = config()
    res = run(raw_spectra(n_series=2),
              config(fit=dataclasses.replace(base.fit, k_max=3),
                     population_test=PopulationTestConfig(simulations=4, decide_up_to=2)))
    r = Results.from_run(res)
    test = r.population_test
    labelled = np.flatnonzero(r.fit.role == "")
    r = _apart(r, labelled, (2, 3))
    st, ad = test.statistic.copy(), test.added_population.copy()
    st[labelled, :], ad[labelled, :] = 1000.0, 0.3
    forced = dataclasses.replace(r, population_test=dataclasses.replace(
        test, statistic=st, added_population=ad))
    up = species_uptake(forced, populations="population_test")
    rows = up.where(role="", K=1, rank=1) & (up.time == 60.0)
    assert (up.set_test_K[rows] == 2).all() and up.more_populations_possible[rows].all()
    assert np.isfinite(up.set_p_1[rows]).all() and np.isnan(up.set_p_2[rows]).all()
    assert all("more populations possible" in x for x in up.best_set_reason[rows])
    assert not up.more_populations_possible[up.role != ""].any()
    # every step deciding: the same sets read three, nothing flagged
    open_test = dataclasses.replace(test, statistic=st, added_population=ad,
                                    config=dataclasses.replace(test.config, decide_up_to=None))
    up = species_uptake(dataclasses.replace(r, population_test=open_test),
                        populations="population_test")
    assert (up.set_test_K[rows] == 3).all() and not up.more_populations_possible.any()
    table = spectra_table(r)
    assert "more_populations_possible" in table


def test_the_fits_at_each_k_say_what_the_test_decided(tested_run):
    from hxex.report import Results
    from hxex.report.overview import k_comparison_data, k_comparison_notes, plot_k_comparison
    from test_run import raw_spectra

    results = Results.from_run(tested_run, spectra=raw_spectra(n_series=2))
    i = 0
    sid = str(results.fit.spectrum_id[i])

    def notes(p, added, kind="simulated", peak=np.nan):
        test = results.population_test
        ps, ad, kd = test.p.copy(), test.added_population.copy(), test.null_kind.copy()
        pk = test.added_peak.copy()
        ps[i, 0], ad[i, 0], kd[i, 0], pk[i, 0] = p, added, kind, peak
        ks = test.selected_K.copy()  # the test's K follows the forced step
        ks[i] = 2 if p < 0.01 and (added >= 0.1 or (added >= 0.05 and peak >= 10)) else 1
        changed = dataclasses.replace(results, population_test=dataclasses.replace(
            test, p=ps, added_population=ad, null_kind=kd, selected_K=ks, added_peak=pk))
        d = k_comparison_data(sid, changed)
        d = {**d, "passes": np.ones(len(d["k_values"]), dtype=bool)}  # the fit's rule apart
        return k_comparison_notes(d, 2)

    # the case that hid its reason: significant, but the share below the test's minimum
    assert notes(1e-21, 0.08) == ["population 8 % < test minimum 10 %",
                                  "population test (self) p-value 1.0e-21 < 0.01 not selected"]
    assert notes(1e-21, 0.3) == ["population test (self) p-value 1.0e-21 < 0.01 selected"]
    # smaller than the test's minimum, but standing out of the noise: counts (min_peak_sd 10)
    assert notes(1e-21, 0.08, peak=4.0) == [
        "population 8 % < test minimum 10 % and peak 4 < 10 noise sd",
        "population test (self) p-value 1.0e-21 < 0.01 not selected"]
    assert notes(1e-21, 0.08, peak=15.0) == [
        "population test (self) p-value 1.0e-21 < 0.01 selected"]
    # below the fit's own minimum (0.05) no peak is enough, and none is named
    assert notes(1e-21, 0.03, peak=40.0) == [
        "population 3 % < test minimum 10 %",
        "population test (self) p-value 1.0e-21 < 0.01 not selected"]
    assert notes(0.2, 0.3) == ["population test (self) p-value 0.2 ≥ 0.01 not selected"]
    assert notes(np.nan, np.nan, kind="") == ["population test (self): not tested"]
    # a passing step below the K the test chose says passed, not selected
    d = k_comparison_data(sid, results)
    steps = {2: {**d["test"]["steps"][2], "p": 1e-9, "added": 0.3, "kind": "simulated",
                 "adds": True, "reached": True, "decides": True}}
    three = {**d, "passes": np.ones(len(d["k_values"]), dtype=bool),
             "test": {**d["test"], "k": 3, "steps": steps}}
    assert k_comparison_notes(three, 2) == ["population test (self) p-value 1.0e-09 < 0.01 passed"]
    assert k_comparison_notes({**three, "test": {**three["test"], "k": 2}}, 2) == [
        "population test (self) p-value 1.0e-09 < 0.01 selected"]
    d = k_comparison_data(sid, results)
    assert d["test"]["by"] and set(d["test"]["steps"]) == {2}
    title = plot_k_comparison(sid, results).axes[d["k_values"].index(d["selected"])].get_title()
    assert title.startswith("selected by the population test (self)")
    assert title.splitlines()[-1].startswith(f"K={d['selected']}")


def test_an_added_population_close_to_the_other_does_not_count_in_the_sets_share():
    """One replicate splitting one envelope into two close halves (0.1 D apart) carried the mean
    added population of its set past min_population on its own; it counts as 0 now (fixed
    0.5 D, sets only), and the reason says how many were not counted. The same split 2 D apart
    still counts."""
    from types import SimpleNamespace

    from hxex.analysis.set_test import MIN_SEPARATION, _one_set, _Run

    def one_set(separation):
        n = 4
        test = SimpleNamespace(
            statistic=np.array([[0.5], [0.5], [0.5], [60.0]]),
            null_mean=np.ones((n, 1)), null_var=np.full((n, 1), 2.0),
            null_kind=np.full((n, 1), "simulated"),
            added_population=np.array([[0.01], [0.01], [0.01], [0.40]]))
        run = _Run("", test, np.ones(n, bool), np.zeros(n, bool), np.zeros(n, bool),
                   np.zeros((n, 1), bool), [("k",)] * n, [("p",)] * n, np.zeros(n, bool),
                   np.array([[3.0], [3.0], [3.0], [separation]]))
        return _one_set([(0, i) for i in range(n)], [run], PopulationTestConfig(), (1,))

    assert MIN_SEPARATION == 0.5
    far = one_set(2.0)
    assert far.K == 2 and far.added[0] == pytest.approx(0.1075)
    assert "not counted" not in far.reason
    close = one_set(0.1)
    assert close.K == 1 and close.added[0] == pytest.approx(0.0075)
    assert close.p == far.p  # the summed statistic is unchanged
    assert "1 spectrum with the added population under 0.5 D from the other not counted" \
        in close.reason


def test_a_set_counts_a_small_population_by_the_median_of_its_peaks():
    """A set's added population below 0.10 counts when it is at least the fit's own minimum and
    the median of its spectra's own peaks is at least min_peak_sd; a spectrum whose added
    population is too close to the other counts with a peak of 0 (as its share counts 0)."""
    from types import SimpleNamespace

    from hxex.analysis.set_test import _one_set, _Run

    def one_set(peaks, separation=3.0, floor=0.05):
        n = 4
        test = SimpleNamespace(
            statistic=np.full((n, 1), 30.0), null_mean=np.ones((n, 1)),
            null_var=np.full((n, 1), 2.0), null_kind=np.full((n, 1), "simulated"),
            added_population=np.full((n, 1), 0.07), added_peak=np.asarray(peaks)[:, None],
            floor=floor)
        sep = np.full((n, 1), 3.0)
        sep[0, 0] = separation
        run = _Run("", test, np.ones(n, bool), np.zeros(n, bool), np.zeros(n, bool),
                   np.zeros((n, 1), bool), [("k",)] * n, [("p",)] * n, np.zeros(n, bool), sep)
        return _one_set([(0, i) for i in range(n)], [run], PopulationTestConfig(), (1,))

    bright = one_set([12.0, 14.0, 9.0, 20.0])
    assert bright.K == 2 and bright.peak[0] == pytest.approx(13.0)
    assert "its peak 13 noise sd" in bright.reason
    assert one_set([4.0, 6.0, 9.0, 20.0]).K == 1  # median 7.5
    assert one_set([12.0, 14.0, 9.0, 20.0], floor=0.08).K == 1  # below the fit's minimum
    # the first spectrum's population too close: share and peak count as 0, median 11.5
    close = one_set([30.0, 14.0, 9.0, 20.0], separation=0.1)
    assert close.peak[0] == pytest.approx(11.5) and close.added[0] == pytest.approx(0.0525)
    assert close.K == 2  # 0.0525 is at least the fit's minimum, 11.5 at least 10
    assert one_set([30.0, 4.0, 9.0, 20.0], separation=0.1).K == 1  # median 6.5
