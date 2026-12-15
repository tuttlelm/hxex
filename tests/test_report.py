# SPDX-License-Identifier: GPL-3.0-or-later
"""Report: the NumPy curves equal the PyTorch model, plot layers and component selection,
and a loaded bundle plots exactly like the run that wrote it."""

import csv
import dataclasses
import logging

import matplotlib.pyplot
import numpy as np
import pytest
from matplotlib.figure import Figure

from hxex import chem
from hxex.io import ReviewTable, open_bundle, write_bundle
from hxex.model import Backend
from hxex.model.mixture import MixtureBatch, PaddedBatch, shape_weights
from hxex.picking.binned import CLAIM_COLUMNS, MZ_CHECK_COLUMNS, PROFILE_COLUMNS
from hxex.picking.screen import SCREEN_SCORES
from hxex.pipeline import RunConfig, run
from hxex.report import (
    PlotConfig,
    Reference,
    Results,
    Settings,
    component_curves,
    components_table,
    load_reference,
    plot_populations,
    plot_series_spectra,
    plot_spectrum,
    plot_uptake,
    population_data,
    select_series,
    series_info,
    series_table,
    spectra_table,
    spectrum_data,
    uptake_data,
    uptake_table,
    write_figures,
    write_tables,
)
from test_run import boot_config, config, raw_spectra


@pytest.fixture(scope="module")
def written(tmp_path_factory):
    raw = raw_spectra(n_series=2)
    path = tmp_path_factory.mktemp("rep") / "b"
    res = run(raw, config(bootstrap=boot_config(ks="all", keep_draws=False)), out=path)
    return raw, res, path


@pytest.fixture(scope="module")
def results(written):
    raw, res, _ = written
    return Results.from_run(res, spectra=raw)


def gids(fig):
    return {a.get_gid() for ax in fig.axes for a in ax.get_children() if a.get_gid()}


def test_numpy_curves_equal_the_torch_model(results):
    be = Backend("cpu", "float64")
    m, fit = results.measurements, results.fit
    for k in fit.k_values:
        idx = np.flatnonzero(fit.selected_K == k)
        if not len(idx):
            continue
        kf = fit.fits[k]
        batch = PaddedBatch.from_arrays(
            [m.bins[i] for i in idx], [np.zeros(len(m.bins[i])) for i in idx], m.n_max[idx], be)
        model = MixtureBatch(batch, shape_weights([m.shapes[i] for i in idx], k, be),
                             be.tensor(kf.log_A[idx]), be.tensor(kf.n_raw[idx]),
                             be.tensor(kf.logit_p[idx]), "gaussian")
        pred = model.predict().detach().numpy() * fit.obs_scale[idx][None, :]
        for j, i in enumerate(idx):
            ours = component_curves(m.bins[i], kf.A[i], kf.n[i], kf.p[i], m.shapes[i]).sum(axis=0)
            np.testing.assert_allclose(ours, pred[: len(ours), j], rtol=1e-6,
                                       atol=1e-6 * ours.max())


def test_every_subset_of_layers_can_be_drawn(results, written):
    raw, res, _ = written
    sid = str(results.fit.spectrum_id[3])
    for show in (("raw",), ("picked",), ("fit",), ("raw", "picked"), ("picked", "fit"),
                 ("raw", "picked", "fit")):
        fig = plot_spectrum(sid, results, show=show)
        assert isinstance(fig, Figure) and gids(fig) & {"raw", "picked", "fit"} == set(show)
    # without any results: raw spectra alone, or picked peaks alone
    assert gids(plot_spectrum(sid, spectra=raw, show=("raw",))) == {"raw"}
    assert gids(plot_spectrum(sid, binned=res.binned, show=("picked",))) == {"picked"}


def test_a_missing_layer_is_left_out_and_nothing_to_draw_is_an_error(results, written):
    raw, res, _ = written
    sid = str(results.fit.spectrum_id[0])
    d = spectrum_data(sid, binned=res.binned, show=("raw", "picked", "fit"))
    assert set(d["missing"]) == {"raw", "fit"} and "picked" in d
    with pytest.raises(ValueError, match="nothing to draw"):
        plot_spectrum(sid, show=("fit",))
    with pytest.raises(ValueError, match="subset"):
        plot_spectrum(sid, results, show=("raw", "nonsense"))
    with pytest.raises(ValueError, match="nothing to draw"):
        plot_spectrum("proj:nope#1", results)


def test_axes_rules(results):
    sid = str(results.fit.spectrum_id[3])
    nodeut = Results(measurements=results.measurements, fit=results.fit)  # no picked table
    fig = plot_spectrum(sid, nodeut, show=("picked", "fit"))
    assert fig.axes[0].get_xlabel() == "deuterium level (bin)"  # no predicted m/z available
    with pytest.raises(ValueError, match="m/z axis"):
        plot_spectrum(sid, results, xaxis="n_deut")  # raw is drawn too
    drawn = plot_spectrum(sid, results, show=("picked", "fit"), xaxis="n_deut")
    assert drawn.axes[0].get_xlabel() == "deuterium level (bin)"
    with pytest.raises(ValueError, match="needs the picked table"):
        plot_spectrum(sid, nodeut, show=("fit",), xaxis="mz")
    with pytest.raises(ValueError, match="residuals need"):
        plot_spectrum(sid, results, show=("fit",), residual=True)
    with pytest.raises(ValueError, match="xaxis"):
        plot_spectrum(sid, results, xaxis="time")


def test_component_selection_and_k(results):
    sid = str(results.fit.spectrum_id[8])  # a 60 s spectrum; fitted at K=1 and 2
    full = plot_spectrum(sid, results, k=2, show=("picked", "fit"))
    assert {"component:1", "component:2", "fit", "band"} <= gids(full)
    only2 = plot_spectrum(sid, results, k=2, show=("picked", "fit"), components=[2])
    assert "showing pop 2" in only2.axes[0].get_title()
    assert "showing" not in full.axes[0].get_title()
    g = gids(only2)
    assert "component:2" in g and "component:1" not in g and "fit" in g and "band" in g
    d = spectrum_data(sid, results, show=("fit",), k=2, components=[2])["fit"]
    assert d["shown"] == [2] and d["components"].shape[0] == 2  # data keeps every population
    np.testing.assert_allclose(d["components"].sum(axis=0), d["total"])
    assert np.all(np.diff(d["mean"]) >= 0)  # ranked by mean
    with pytest.raises(ValueError, match="ranks"):
        plot_spectrum(sid, results, k=1, components=[2], show=("fit",))
    with pytest.raises(ValueError, match="not fitted"):
        plot_spectrum(sid, results, k=3, show=("fit",))


def test_the_fit_line_has_no_markers_and_the_picked_bins_have_circles(results):
    sid = str(results.fit.spectrum_id[3])
    fig = plot_spectrum(sid, results, show=("picked", "fit"))
    fit_line = [a for a in fig.axes[0].get_lines() if a.get_gid() == "fit"][0]
    assert fit_line.get_marker() in ("None", None, "")
    d = spectrum_data(sid, results, show=("picked",))["picked"]
    circles = [a for a in fig.axes[0].collections if a.get_gid() == "picked"
               and len(a.get_offsets()) == len(d["mz"])]
    assert circles  # one circle on top of each picked bin


def test_residuals_normalise_and_corrected_labels(results):
    sid = str(results.fit.spectrum_id[3])
    fig = plot_spectrum(sid, results, show=("picked", "fit"), residual=True, normalize=True)
    assert len(fig.axes) == 2 and "residual" in gids(fig)
    assert max(ax.get_ylim()[1] for ax in fig.axes[:1]) <= 1.6
    # a figure of its own: the legend outside the axes (the figure's), covering none of it
    text = " ".join(t.get_text() for t in plot_spectrum(sid, results, show=("fit",)).legends[0]
                    .get_texts())
    assert " corrected)" in text and "±" in text
    plain = plot_spectrum(sid, results, show=("fit",), corrected=False).legends[0]
    assert "corrected" not in " ".join(t.get_text() for t in plain.get_texts())


def test_a_loaded_bundle_plots_the_same_data(written, results):
    raw, res, path = written
    with open_bundle(path) as b:
        loaded = Results.from_bundle(b)
        for sid in map(str, results.fit.spectrum_id[[0, 3, 8, 12]]):
            a = spectrum_data(sid, results)
            c = spectrum_data(sid, loaded)  # the raw spectrum comes from the open bundle
            assert a.keys() == c.keys() and not c["missing"]
            for layer in ("raw", "picked", "fit"):
                for key, value in a[layer].items():
                    other = c[layer][key]
                    if isinstance(value, np.ndarray):
                        np.testing.assert_array_equal(value, other)
                    elif value is not None and not isinstance(value, (list, int)):
                        assert value == other
        fig = plot_spectrum(str(results.fit.spectrum_id[3]), loaded)
        assert {"raw", "picked", "fit"} <= gids(fig)


def test_the_review_layer_changes_the_k_without_touching_the_fit(results):
    sid = str(results.fit.spectrum_id[3])
    base = spectrum_data(sid, results, show=("fit",))["fit"]
    other_k = 2 if base["k"] == 1 else 1
    review = ReviewTable.empty().update(sid, status="rejected", k_override=other_k)
    changed = results.with_review(review)
    assert changed.fit is results.fit and changed.review is review and results.review is None
    assert spectrum_data(sid, changed, show=("fit",))["fit"]["k"] != base["k"]
    assert "rejected" in plot_spectrum(sid, changed, show=("fit",)).axes[0].get_title()


# --- series plots ---------------------------------------------------------------------------

def test_series_info_orders_by_time_then_replicate(results):
    info = series_info(results, 1)
    assert list(info["roles"]) == ["undeut"] * 3 + [""] * 3 + ["fulldeut"] * 2
    assert np.isnan(info["times"][[0, 1, 2, 6, 7]]).all() and list(info["times"][3:6]) == [60] * 3
    assert list(info["reps"]) == [1, 2, 3, 1, 2, 3, 1, 2]
    assert list(info["time_index"]) == [0, 0, 0, 1, 1, 1, 2, 2]
    assert info["n_amides"] == results.controls.n_amides[1] and "RDKVQKEYAL" in info["label"]
    assert (results.fit.data_id[info["rows"]] == 1).all()
    with pytest.raises(KeyError):
        series_info(results, 9)


def test_spectra_sharing_a_time_and_replicate_are_drawn_apart(written, caplog):
    """Two spectra of one series at one time with the same replicate number (an input that did
    not number them): the pages fall back to the time-ordered grid, warned, instead of drawing
    one panel over the other."""
    import dataclasses

    raw, res, _ = written
    results = Results.from_run(res, spectra=raw)
    info = series_info(results, 0)
    rows, b = info["rows"], results.binned
    at = [int(i) for i, t in enumerate(info["times"]) if t == 60.0]
    rep = np.array(b.rep, copy=True)
    rep[b.find(str(results.fit.spectrum_id[rows[at[1]]]))] = rep[
        b.find(str(results.fit.spectrum_id[rows[at[0]]]))]
    clash = dataclasses.replace(results, binned=dataclasses.replace(b, rep=rep))
    with caplog.at_level(logging.WARNING, logger="hxex.report.series"):
        fig = plot_series_spectra(clash, 0)
    assert "share a time and a replicate number" in caplog.text
    places = {tuple(np.round(ax.get_position().bounds, 3)) for ax in fig.axes}
    assert len(places) == len(fig.axes) == len(rows)
    pops = plot_populations(clash, 0)
    titles = [ax.get_title() for ax in pops.axes if ax.get_visible()]
    assert len(titles) == len(rows)


def test_uptake_data_corrected_and_raw(results):
    raw = uptake_data(results, 0, corrected=False)
    cor = uptake_data(results, 0)
    assert cor["corrected"] and not raw["corrected"] and len(raw["mean"]) == len(cor["mean"])
    m0, mfd, n = cor["m0"], cor["mfd"], cor["n_amides"]
    np.testing.assert_allclose(cor["mean"], np.maximum((raw["mean"] - m0) / (mfd - m0) * n, 0))
    assert not cor["control_fallback"] and list(cor["role"][-2:]) == ["FD", "FD"]
    nocontrols = Results(measurements=results.measurements, fit=results.fit,
                         bootstrap=results.bootstrap, bootstrap_by_k=results.bootstrap_by_k)
    d = uptake_data(nocontrols, 0)
    assert not d["corrected"] and d["m0"] is None and list(d["role"][:3]) == ["UN"] * 3
    np.testing.assert_allclose(d["mean"], raw["mean"])


def test_uptake_components_and_k(results):
    both = uptake_data(results, 0, k=2)
    assert set(both["rank"]) == {1, 2} and len(both["rank"]) == 2 * 8
    assert set(uptake_data(results, 0, k=2, components=[2])["rank"]) == {2}
    assert np.isfinite(both["mean_se"]).all()  # fixed-K bootstrap covers every K


def test_plot_uptake_axes(results):
    by_index = plot_uptake(results, 0, x="index")
    ax = by_index.axes[0]
    assert [t.get_text() for t in ax.get_xticklabels()] == ["UN", "1 min", "FD"]
    assert {"rep:1", "rep:2", "rep:3", "limits"} <= gids(by_index)
    assert ax.get_ylabel().endswith("corrected)")
    by_time = plot_uptake(results, 0, x="time", corrected=False)
    pts = [a for a in by_time.axes[0].get_children() if a.get_gid() == "rep:1"][0]
    # the controls at the axis ends (UN before the only time point, FD after it), labelled
    assert pts.get_offsets()[:, 0].tolist() == [30.0, 60.0, 90.0]
    # UN and FD on the axis itself, and no time tick beyond the times (owner, 2026-11-03)
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    FigureCanvasAgg(by_time).draw()
    axis = by_time.axes[0]
    labels = {t.get_text(): t.get_position()[0] for t in axis.get_xticklabels()}
    assert labels["UN"] == 30.0 and labels["FD"] == 90.0
    assert all(45.0 <= x <= 75.0 for name, x in labels.items() if name not in ("UN", "FD"))
    legend = " ".join(t.get_text() for t in by_time.legends[0].get_texts())
    assert "UN, FD: control spectra" in legend
    logged = plot_uptake(results, 0, x="time", scale="log")
    pts = [a for a in logged.axes[0].get_children() if a.get_gid() == "rep:1"][0]
    assert (pts.get_offsets()[:, 0] > 0).all() and logged.axes[0].get_xscale() == "log"
    for bad in ({"x": "date"}, {"scale": "sqrt"}):
        with pytest.raises(ValueError):
            plot_uptake(results, 0, **bad)


def test_reference_overlay_and_loader(results, tmp_path):
    path = tmp_path / "sol.tsv"
    path.write_text("time\tfd1\tfd2\tp1\tp2\n0\t0\t#N/A\t1\t0\n60\t25\t100\t0.5\t0.5\n"
                    "1.00E+06\t100\t#N/A\t1\t0\n")
    ref = load_reference(path)
    means, fractions = ref.at(60, 8.0)
    np.testing.assert_allclose(means, [2.0, 8.0])
    np.testing.assert_allclose(fractions, [0.5, 0.5])
    assert ref.at(1e6, 8.0)[0].tolist() == [8.0] and ref.at(5, 8.0) is None
    assert "reference" in gids(plot_uptake(results, 0, x="index", reference=ref))
    assert "reference" in gids(plot_populations(results, 0, reference=ref))
    assert isinstance(ref, Reference)


def test_population_plots_and_components(results):
    sid = str(results.fit.spectrum_id[8])
    d = population_data(results, sid, k=2)
    assert d["draws"] is None  # this run did not keep the draws
    assert d["corrected"] and np.isclose(d["centroid"], (d["mean"] * d["population"]).sum())
    fig = plot_populations(results, 0, k=2, components=[2])
    assert {"pop:2", "centroid", "limits"} <= gids(fig) and "pop:1" not in gids(fig)
    n_cells = sum(ax.get_visible() for ax in fig.axes)
    assert n_cells == 8 + 3  # eight spectra and an overlay for each of the three time points
    assert sum(ax.get_visible() for ax in plot_populations(results, 0, overlay=False).axes) == 8
    # the replicate overlay has the same dashed guides at 0 and at n_amides as the single cells
    overlays = [ax for ax in fig.axes if ax.get_visible() and "replicates" in ax.get_title()]
    assert len(overlays) == 3
    for ax in fig.axes:
        if ax.get_visible():
            guides = [c for c in ax.collections if c.get_gid() == "limits"]
            assert len(guides) == 1 and ax.get_xlim() == (-1, results.controls.n_amides[0] + 1)


def test_series_spectra_grid_and_blank_cells(results):
    fig = plot_series_spectra(results, 0, show=("picked", "fit"), components=[1])
    shown = [ax for ax in fig.axes if ax.get_visible()]
    assert len(shown) == 8 and "component:1" in gids(fig) and "component:2" not in gids(fig)
    nobinned = Results(measurements=results.measurements, fit=results.fit)
    text = plot_series_spectra(nobinned, 0, show=("raw",))  # nothing can be drawn: blank cells
    assert all(not ax.get_lines() and ax.texts for ax in text.axes if ax.get_visible())


def test_uptake_and_populations_match_after_loading(written, results):
    raw, res, path = written
    with open_bundle(path) as b:
        loaded = Results.from_bundle(b)
    for kw in ({}, {"corrected": False}, {"k": 1}):
        a, c = uptake_data(results, 1, **kw), uptake_data(loaded, 1, **kw)
        for key, value in a.items():
            if isinstance(value, np.ndarray):
                np.testing.assert_array_equal(value, c[key])
            else:
                assert value == c[key]


# --- tables, figure files and the run option ------------------------------------------------



def test_tables_have_the_documented_columns_and_values(results):
    comp, spec, up = components_table(results), spectra_table(results), uptake_table(results)
    # the wide table carries every rank's errors beside its values (audit 2026-11-01, Report 73)
    assert {"mean_se_1", "mean_corrected_se_1", "population_se_1"} <= set(spec)
    np.testing.assert_array_equal(spec["mean_se_1"][spec["K"] == 1],
                                  comp["mean_se"][comp["K"] == 1])
    # the flags column is there without quality flags too (empty), so the columns never change
    bare = spectra_table(Results(measurements=results.measurements, fit=results.fit))
    assert "flags" in bare and set(bare["flags"]) == {""}
    ks = results.effective_K
    assert len(comp["rank"]) == ks.sum() and len(spec["K"]) == len(results)
    assert {"mean", "mean_corrected", "mean_corrected_se", "population", "review_status", "flags",
            "peptide", "rep"} <= set(comp)
    assert (comp["peptide"] == "RDKVQKEYAL").all() and set(comp["rep"]) == {1, 2, 3}
    k_max = int(ks.max())
    assert f"mean_{k_max}" in spec and f"population_se_{k_max}" in spec
    # the screens, one column each, the series' m/z check, the purity (profile-mode spectra:
    # every pick), the spectrum's own m/z check, then the claims of the series' cluster, last
    assert list(spec)[-19:] == [*SCREEN_SCORES, *MZ_CHECK_COLUMNS, *PROFILE_COLUMNS,
                                "spectrum_offset_ppm", "spectrum_offset_limit_ppm",
                                *CLAIM_COLUMNS, "same_measurement_as"]
    # one peptide: every series an isomer of the others (the same sequence under other labels)
    assert set(spec["claim"]) <= {"own", "isomer", ""}
    assert np.isfinite(spec["purity"]).any() and np.isnan(spec["fit_offset_ppm"]).all()
    assert set(spec["same_measurement_as"]) == {""}  # no spectrum read twice here
    # the set's K beside the spectrum's: empty without the population test
    assert list(spec)[list(spec).index("K") + 1] == "set_K" and set(spec["set_K"]) == {""}
    i = 8
    sel = comp["spectrum_id"] == spec["spectrum_id"][i]
    assert np.isclose(spec["centroid"][i], (comp["mean"][sel] * comp["population"][sel]).sum())
    assert np.isclose(spec["mean_corrected_1"][i], comp["mean_corrected"][sel][0])
    # the replicate average: three replicates at 60 s
    row = (up["data_id"] == 0) & (up["time"] == 60) & (up["rank"] == 1)
    assert up["n_replicates"][row][0] == 3 and np.isfinite(up["replicate_sd"][row][0])
    mine = (comp["data_id"] == 0) & (comp["time"] == 60) & (comp["rank"] == 1)
    assert np.isclose(up["mean"][row][0], comp["mean_corrected"][mine].mean())


def test_a_rejected_spectrum_leaves_the_uptake_average(results):
    rows = np.flatnonzero((results.fit.data_id == 0) & (results.fit.time == 60))
    sid = str(results.fit.spectrum_id[rows[0]])
    rejected = results.with_review(ReviewTable.empty().update(sid, status="rejected"))
    up = uptake_table(rejected)
    row = (up["data_id"] == 0) & (up["time"] == 60) & (up["rank"] == 1)
    assert up["n_replicates"][row][0] == 2
    assert components_table(rejected)["review_status"].tolist().count("rejected") >= 1


def test_uptake_averages_only_spectra_at_the_same_k(results):
    """Audit 2026-10-28 Medium 16: a K = 1 mean and a K = 2 low-population mean are never
    averaged into one row."""
    rows = np.flatnonzero((results.fit.data_id == 0) & (results.fit.time == 60))
    k = int(results.effective_K[rows[0]])
    other = 2 if k == 1 else 1
    sid = str(results.fit.spectrum_id[rows[0]])
    chosen = results.with_review(ReviewTable.empty().update(sid, k_override=other))
    up = uptake_table(chosen)
    here = (up["data_id"] == 0) & (up["time"] == 60) & (up["description"] != "centroid")
    assert set(up["K"][here]) == {k, other}
    alone = here & (up["K"] == other)
    assert (up["n_replicates"][alone] == 1).all() and len(up["rank"][alone]) == other
    assert (up["n_replicates"][here & (up["K"] == k)] == 2).all()


def test_the_uptake_centroid_row_averages_every_replicate_whatever_its_k(results):
    """The centroid row of a time averages each replicate's centroid (spectra.csv), at the K
    each one chose, and counts the replicates at each K; the K rows say what they hold."""
    rows = np.flatnonzero((results.fit.data_id == 0) & (results.fit.time == 60))
    k = int(results.effective_K[rows[0]])
    other = 2 if k == 1 else 1
    sid = str(results.fit.spectrum_id[rows[0]])
    chosen = results.with_review(ReviewTable.empty().update(sid, k_override=other))
    up, spec = uptake_table(chosen), spectra_table(chosen)
    here = (up["data_id"] == 0) & (up["time"] == 60)
    centre = here & (up["description"] == "centroid")
    assert centre.sum() == 1 and np.flatnonzero(here)[0] == np.flatnonzero(centre)[0]
    (c,) = np.flatnonzero(centre)
    mine = (spec["data_id"] == 0) & (spec["time"] == 60)
    assert up["n_replicates"][c] == 3
    assert np.isclose(up["mean"][c], spec["centroid_corrected"][mine].mean())
    assert up[f"n_K{k}"][c] == 2 and up[f"n_K{other}"][c] == 1
    assert np.isnan(up["K"][c]) and np.isnan(up["rank"][c]) and np.isnan(up["population"][c])
    sd = spec["centroid_corrected"][mine].std(ddof=1)
    assert np.isclose(up["replicate_sd"][c], sd) and np.isclose(up["mean_se"][c], sd / np.sqrt(3))
    assert np.isclose(up["fD"][c], up["mean"][c] / up["n_amides"][c])
    assert up["start"][c] == 1 and up["end"][c] == 10 and up["charge"][c] == 2
    assert up["time_label"][c] == "1 min"
    named = set(up["description"][here & ~centre])
    assert named == {"K=1", "K=2 low-D", "K=2 high-D"}
    assert np.isnan(up["n_K1"][here & ~centre]).all()
    controls = up["role"] != ""
    assert set(up["time_label"][controls]) == {"UN", "FD"}


def test_uptake_descriptions_name_each_population():
    from hxex.report.tables import _description

    assert [_description(k, r) for k, r in ((0, 0), (1, 1), (2, 1), (2, 2))] == [
        "centroid", "K=1", "K=2 low-D", "K=2 high-D"]
    assert [_description(3, r) for r in (1, 2, 3)] == ["K=3 low-D", "K=3 mid-D", "K=3 high-D"]
    assert [_description(4, r) for r in (1, 4)] == ["K=4 rank 1", "K=4 rank 4"]


def test_uptake_leaves_fd_empty_for_a_series_the_controls_leave_uncorrected(results):
    nocontrols = Results(measurements=results.measurements, fit=results.fit,
                         binned=results.binned)
    up = uptake_table(nocontrols)
    assert np.isnan(up["fD"]).all() and (up["n_amides"] == 9).all()


def test_csv_files(results, tmp_path):
    files = write_tables(results, tmp_path / "t")
    names = ["series.csv", "spectra.csv", "components.csv", "uptake.csv"]
    # flags.csv when anything is flagged: what each flag found means (hxex.flags)
    from hxex.flags import run_counts

    flagged = any(run_counts(results)[0].values())
    assert [f.name for f in files] == names + (["flags.csv"] if flagged else [])
    with files[2].open() as fh:
        rows = list(csv.DictReader(fh))
    comp = components_table(results)
    assert len(rows) == len(comp["rank"]) and rows[0]["spectrum_id"] == comp["spectrum_id"][0]
    assert float(rows[0]["mean"]) == pytest.approx(comp["mean"][0], rel=1e-5)  # 6 digits
    nocontrols = Results(measurements=results.measurements, fit=results.fit)
    with write_tables(nocontrols, tmp_path / "n")[2].open() as fh:
        assert next(csv.DictReader(fh))["mean_corrected"] == ""  # NaN is an empty cell


def test_select_series(results):
    assert select_series(results, "all") == [0, 1]
    assert select_series(results, [1]) == [1]
    assert select_series(results) == []  # nothing is flagged in this clean run
    with pytest.raises(ValueError, match=r"data_id \[7\] that the results do not have"):
        select_series(results, [7])
    with pytest.raises(ValueError):
        select_series(results, "some")
    rejected = results.with_review(
        ReviewTable.empty().update(str(results.fit.spectrum_id[12]), status="rejected"))
    assert select_series(rejected) == [1]


def test_figure_files(results, tmp_path):
    from hxex.report import series_kinds
    from hxex.report.series import series_rows

    cfg = PlotConfig(series="all", overview=False)
    files = write_figures(results, tmp_path / "pdf", cfg)
    assert len(files) == 2 and all(f.suffix == ".pdf" and f.stat().st_size > 5000 for f in files)
    assert files[0].stem.startswith("S_0001_0010_") and "hxex" not in files[0].stem
    for f, d in zip(files, select_series(results, "all"), strict=True):
        kinds = series_kinds(results, d, cfg)  # one page for each kind drawn
        assert f"/Count {len(kinds)}".encode() in f.read_bytes()
        multi = bool((results.effective_K[series_rows(results, d)] > 1).any())
        assert ("populations" in kinds) == multi  # no populations page at K = 1 throughout
    png = write_figures(results, tmp_path / "png",
                        PlotConfig(series=(1,), kinds=("uptake",), format="png", dpi=50,
                                   overview=False))
    assert [f.name.endswith("_uptake.png") for f in png] == [True]
    only_overview = write_figures(results, tmp_path / "none", PlotConfig())  # nothing flagged
    assert [f.name for f in only_overview] == ["overview.pdf"]
    # corrected = true without controls is a sentence naming the setting, before anything is drawn
    import dataclasses

    with pytest.raises(ValueError, match=r"\[figures\] corrected = true: the results have no "
                                         "controls"):
        write_figures(dataclasses.replace(results, controls=None), tmp_path / "c",
                      PlotConfig(series="all", corrected=True))
    assert not (tmp_path / "c").exists()
    seen = []
    write_figures(results, tmp_path / "p",
                  PlotConfig(series="all", kinds=("uptake",), overview=False),
                  progress=lambda d, t: seen.append((d, t)))
    assert seen == [(1, 2), (2, 2)]


def test_plot_config_checks_and_round_trips():
    c = PlotConfig(series=[3, 4], kinds=["uptake"], show=["fit"], x="index", format="svg")
    assert c.series == (3, 4) and PlotConfig.from_dict(c.to_dict()) == c
    for bad in ({"series": "some"}, {"kinds": ()}, {"kinds": ("pie",)}, {"show": ("x",)},
                {"x": "date"}, {"scale": "sqrt"}, {"format": "gif"}, {"dpi": 0}):
        with pytest.raises(ValueError):
            PlotConfig(**bad)
    with pytest.raises(ValueError, match="unknown"):
        PlotConfig.from_dict({"bogus": 1})


def test_a_run_draws_no_figures_and_its_results_draw_them(tmp_path):
    """A run writes the bundle only; its figures come from RunResult.write_figures (hxex
    report), at each spectrum's own K or, with k, at one K for every series."""
    from hxex.pipeline import RunConfig

    raw = raw_spectra(n_series=2)
    cfg = config(bootstrap=None)
    result = run(raw, cfg, out=tmp_path / "bundle")
    assert not (tmp_path / "bundle_figures").exists()
    plots = PlotConfig(series="all", kinds=("uptake", "populations"))
    result.write_figures(tmp_path / "f", plots=plots)
    assert len([p for p in (tmp_path / "f").glob("*.pdf") if p.stem != "overview"]) == 2
    assert (tmp_path / "f" / "overview.pdf").exists()
    at_one = dataclasses.replace(plots, k=1)
    assert result.write_figures(tmp_path / "k1", plots=at_one)
    with pytest.raises(ValueError, match="K = 9 was not fitted"):
        result.write_figures(tmp_path / "k9", plots=dataclasses.replace(plots, k=9))
    with pytest.raises(ValueError, match="k must be a whole number"):
        PlotConfig(k=0)
    # the plot settings a bundle recorded before the run stopped drawing figures are ignored
    assert RunConfig.from_dict({**cfg.to_dict(), "plots": {"series": "all"}}) == cfg
    with open_bundle(tmp_path / "bundle") as b:
        assert "plots" not in b.manifest["configs"]["run"]


def test_grid_layout_wraps_a_single_replicate_time_course():
    from hxex.report.series import _layout

    def info(n_times, n_reps):
        times = np.repeat(np.arange(n_times, dtype=float), n_reps)
        reps = np.tile(np.arange(1, n_reps + 1), n_times)
        return {"rows": np.arange(len(times)), "times": times, "reps": reps,
                "time_index": np.repeat(np.arange(n_times), n_reps)}

    nrows, ncols, pos, by_rep = _layout(info(24, 1), None)  # a near square, at most 6 across
    assert (nrows, ncols, by_rep) == (5, 5, False)
    assert pos[:6] == [(0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (1, 0)]
    assert len(set(pos)) == 24 and pos[-1] == (4, 3)
    assert _layout(info(48, 1), None)[:2] == (8, 6)  # a full page of a kinetics run
    nrows, ncols, pos, by_rep = _layout(info(3, 2), None)  # replicates: a row per time
    assert (nrows, ncols, by_rep) == (3, 2, True)
    assert pos == [(0, 0), (0, 1), (1, 0), (1, 1), (2, 0), (2, 1)]
    assert _layout(info(3, 2), 3)[:2] == (2, 3) and not _layout(info(3, 2), 3)[3]  # forced wrap
    assert _layout(info(2, 1), None)[:2] == (1, 2)  # few spectra: no empty columns
    with pytest.raises(ValueError, match="columns"):
        _layout(info(3, 1), 0)


def test_the_series_title_stays_above_a_tall_grid(results):
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = plot_series_spectra(results, 0, show=("picked", "fit"), columns=1)  # one tall column
    renderer = FigureCanvasAgg(fig).get_renderer()
    title = fig._suptitle.get_window_extent(renderer)
    top = max(max(ax.get_window_extent(renderer).y1, ax.title.get_window_extent(renderer).y1)
              for ax in fig.axes)
    height = fig.get_figheight() * fig.dpi
    # inside the band kept at the top (0.45 in), above every panel and its title
    assert fig.get_figheight() > 20 and title.y0 > top
    assert (height - title.y0) / fig.dpi < 0.45


def test_fragment_series_are_named_by_their_fragment(results, tmp_path):
    import dataclasses

    from hxex.fragments import fragment_targets
    from hxex.io import MzmlTarget
    from hxex.report.figures import PlotConfig, write_figures
    from hxex.spectra import PeptideEntry

    peptide = series_info(results, 0)["label"]
    # a peptide's file label is its label with the charge as z2 (owner, 2026-11-12)
    assert series_info(results, 0)["file_label"] == peptide.replace(" z=", " z")
    parent = PeptideEntry("f", "S", "GSHPLVFKAEDLR", "11-23", 11, 23, 3)
    (frag,) = fragment_targets(parent, "z-dot:7:2", activation="ETD", label="gentle")
    source = {"reader": "mzml", "targets": [frag.to_dict(), MzmlTarget(parent).to_dict()],
              "series": [{"data_id": 0, "sample": "S", "target": 0},
                         {"data_id": 1, "sample": "S", "target": 1}]}
    settings = dataclasses.replace(results.settings, configs={
        **results.settings.configs, "spectra_source": source})
    named = dataclasses.replace(results, settings=settings)
    info = series_info(named, 0)
    assert info["label"].endswith("z-dot:7 z=2, parent 11-23 z=3, gentle")
    assert info["file_label"].endswith("z-dot:7 z2 parent z3 gentle")
    assert series_info(named, 1)["label"] == series_info(results, 1)["label"]  # the parent
    files = write_figures(named, tmp_path, PlotConfig(series=[0], kinds=("spectra",),
                                                      format="png", overview=False))
    assert files[0].name.endswith("_z_dot_7_z2_parent_z3_gentle_spectra.png")


def test_series_panels_share_the_expected_mz_range(results):
    fig = plot_series_spectra(results, 0, show=("raw", "picked", "fit"))
    limits = {tuple(np.round(ax.get_xlim(), 6)) for ax in fig.axes if ax.has_data()}
    assert len(limits) == 1  # one range for every panel, whatever each spectrum covers
    b = results.binned
    ids = results.fit.spectrum_id[results.fit.data_id == 0]
    mz = np.concatenate([b.spectrum(b.find(str(s)))[0] for s in ids])
    lo, hi = mz.min(), mz.max()
    (got,) = limits
    np.testing.assert_allclose(got, (lo - 0.1 * (hi - lo), hi + 0.1 * (hi - lo)), rtol=1e-6)
    wide = plot_series_spectra(results, 0, show=("picked",), padding=0.5)
    assert wide.axes[0].get_xlim()[0] < got[0]


def test_a_taller_ion_beyond_the_shown_range_does_not_set_the_y_axis(results):
    """The raw profile reaches beyond the m/z shown (the read's margin): a taller ion there left
    the spectrum flat at the bottom of its panel (owner, 2026-12-09). The y axis is fitted to
    what the panel shows, on a spectrum figure and on the series page."""
    s = results.spectra
    mz, y, odd, even, offsets = [], [], [], [], [0]
    for i in range(len(s)):
        lo, hi = s.offsets[i], s.offsets[i + 1]
        mz += [s.mz[lo:hi], [s.mz[lo:hi].max() + 200.0]]  # an ion far above, 100 times taller
        y += [s.intensity[lo:hi], [100 * s.intensity[lo:hi].max()]]
        odd += [s.intensity_odd[lo:hi], [np.nan]]
        even += [s.intensity_even[lo:hi], [np.nan]]
        offsets.append(offsets[-1] + hi - lo + 1)
    taller = dataclasses.replace(
        s, mz=np.concatenate(mz), intensity=np.concatenate(y),
        intensity_odd=np.concatenate(odd), intensity_even=np.concatenate(even),
        offsets=np.asarray(offsets, dtype=np.int64))
    tall = dataclasses.replace(results, spectra=taller)
    sid = str(results.fit.spectrum_id[results.fit.data_id == 0][0])
    i = int(np.flatnonzero(s.spectrum_id == sid)[0])
    own = s.intensity[s.offsets[i]:s.offsets[i + 1]].max()
    b = results.binned
    pmz = b.spectrum(b.find(sid))[0]
    fig = plot_spectrum(sid, tall, show=("raw", "picked", "fit"),
                        mz_range=(pmz.min() - 1, pmz.max() + 1))
    top = fig.axes[0].get_ylim()[1]
    assert own <= top < 2 * own
    page = plot_series_spectra(tall, 0, show=("raw", "picked", "fit"))
    series = np.flatnonzero(np.isin(s.spectrum_id, results.fit.spectrum_id[
        results.fit.data_id == 0]))
    every = max(float(s.intensity[s.offsets[j]:s.offsets[j + 1]].max()) for j in series)
    for ax in (a for a in page.axes if a.has_data()):
        assert ax.get_ylim()[1] < 2 * every  # not the other ion's height


def test_the_panels_start_just_under_the_page_legend(results):
    """matplotlib's layout padded the top of the panels' area as well: half an inch between the
    page's legend and the panels' titles (owner, 2026-12-09). Now a fixed small gap, one row or
    several, with or without residuals."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    for kwargs in ({}, {"residual": True}, {"columns": 1}):
        fig = plot_series_spectra(results, 0, show=("raw", "picked", "fit"), **kwargs)
        FigureCanvasAgg(fig)
        renderer = fig.canvas.get_renderer()
        legend = fig.legends[0].get_window_extent(renderer).y0
        titles = max(ax.title.get_window_extent(renderer).y1 for ax in fig.axes
                     if ax.get_title())
        gap = (legend - titles) / fig.dpi  # inches
        assert 0 < gap < 0.3, (kwargs, gap)


def test_columns_option_on_the_series_plots(results):
    fig = plot_series_spectra(results, 0, show=("picked", "fit"), columns=3)
    shown = [ax for ax in fig.axes if ax.get_visible()]
    assert len(shown) == 8 and len(fig.axes) == 8  # three rows of three; the unused cell is empty
    rows = sorted({round(ax.get_position().y0, 3) for ax in fig.axes})
    assert len(rows) == 3
    pops = plot_populations(results, 0, columns=2)
    assert sum(ax.get_visible() for ax in pops.axes) == 8 and len(pops.axes) == 8  # no overlay


def test_the_raw_line_is_not_drawn_across_gaps(results, written):
    from hxex.report.spectrum import _break_gaps

    mz = np.array([1.0, 1.001, 1.002, 5.0, 5.001, 5.002, 9.0])
    y = np.arange(7, dtype=float)
    bx, by = _break_gaps(mz, y)
    assert len(bx) == 9 and np.isnan(bx).sum() == 2 and np.isnan(by).sum() == 2
    assert list(bx[:3]) == [1.0, 1.001, 1.002] and np.isnan(bx[3]) and bx[4] == 5.0
    dense = np.linspace(0, 1, 100)  # evenly spaced profile data is untouched
    assert len(_break_gaps(dense, dense)[0]) == 100
    assert _break_gaps(mz[:2], y[:2])[0].tolist() == [1.0, 1.001]
    raw, res, _ = written
    sid = str(results.fit.spectrum_id[3])
    fig = plot_spectrum(sid, results, show=("raw",))
    line = [a for a in fig.axes[0].get_children() if a.get_gid() == "raw"][0]
    assert np.isnan(line.get_xdata()).any()  # the synthetic spectrum has three points per bin
    assert spectrum_data(sid, results, show=("raw",))["raw"]["mz"].size == len(
        raw.spectrum(raw.find(sid))[0])  # the data itself is not altered


# --- settings stored with the results and the picking window --------------------------------

def test_the_modification_registry_round_trips_and_compares_by_mass():
    d = chem.DEFAULT_MODIFICATIONS
    assert chem.ModificationRegistry.from_dict(d.to_dict()) == d
    custom = d.with_modification("meK", "K", "CH2")
    assert custom != d and chem.ModificationRegistry.from_dict(custom.to_dict()) == custom
    other = d.with_modification("meK", "K", "C2H4")
    assert other != custom  # the same label with another mass is another registry
    assert hash(custom) == hash(chem.ModificationRegistry.from_dict(custom.to_dict()))
    with pytest.raises(ValueError, match="unknown"):
        chem.ModificationRegistry.from_dict({"bogus": 1})


def test_a_run_stores_its_settings_and_results_read_them_back(tmp_path):
    raw = raw_spectra(n_series=1)
    custom = chem.DEFAULT_MODIFICATIONS.with_modification("meK", "K", "CH2")
    cfg = config(bootstrap=None, registry=custom)
    res = run(raw, cfg, out=tmp_path / "b", project="proj", notes="a note")
    assert RunConfig.from_dict(cfg.to_dict()) == cfg
    fresh = Results.from_run(res, spectra=raw)
    assert fresh.settings.run == cfg and fresh.settings.registry == custom
    assert fresh.settings.picker == cfg.picker and fresh.settings.versions["hxex"]
    with open_bundle(tmp_path / "b") as b:
        loaded = Results.from_bundle(b)
    s = loaded.settings
    assert (s.project, s.notes) == ("proj", "a note") and s.created and s.versions["numpy"]
    assert s.run == cfg and s.picker == cfg.picker and s.registry == custom
    assert s.configs["fit"]["k_max"] == cfg.fit.k_max and s.configs["quality"] is not None
    assert Settings().picker is None and Settings().run is None
    assert Settings().registry == chem.DEFAULT_MODIFICATIONS
    only_run = Settings(configs={"run": cfg.to_dict()})  # picker found in the run settings
    assert only_run.picker == cfg.picker


def test_a_bundle_written_without_settings_says_so(tmp_path, results, caplog):
    with caplog.at_level(logging.WARNING, logger="hxex.io.bundle"):
        write_bundle(tmp_path / "x", measurements=results.measurements, fit=results.fit)
    assert "no picker settings" in caplog.text and "no run settings" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="hxex.io.bundle"):
        settings = results.settings
        write_bundle(tmp_path / "y", measurements=results.measurements, fit=results.fit,
                     picker_config=settings.picker, run_config=settings.run.to_dict())
    assert caplog.text == ""


def test_picked_bins_are_drawn_as_the_pickers_window(results, written):
    from matplotlib.patches import Rectangle

    sid = str(results.fit.spectrum_id[3])
    ppm = results.settings.picker.resolution_ppm
    d = spectrum_data(sid, results, show=("picked",))["picked"]
    np.testing.assert_allclose(d["window"], d["mz"] * ppm / 1e6)
    assert d["resolution_ppm"] == ppm
    fig = plot_spectrum(sid, results, show=("picked",))
    bars = [a for a in fig.axes[0].patches if a.get_gid() == "picked"]
    assert len(bars) == len(d["mz"]) and all(isinstance(b, Rectangle) for b in bars)
    np.testing.assert_allclose([b.get_width() for b in bars], 2 * d["window"])
    np.testing.assert_allclose([b.get_x() + b.get_width() / 2 for b in bars], d["mz"])
    assert "50 ppm window" in " ".join(t.get_text() for t in fig.legends[0].get_texts())
    assert fig.axes[0].get_legend() is None  # outside the axes
    # a window from the resolving power is drawn as picked, per m/z and charge
    import dataclasses

    configs = results.settings.configs
    picker = {**configs["run"]["picker"], "pick": "window_max", "resolving_power": 60000.0}
    settings = dataclasses.replace(results.settings, configs={
        **configs, "run": {**configs["run"], "picker": picker}})
    wide = dataclasses.replace(results, settings=settings)
    e = spectrum_data(sid, wide, show=("picked",))["picked"]
    charge = int(results.binned.charge[results.binned.find(sid)])
    np.testing.assert_allclose(e["window"], settings.picker.half_width(e["mz"], charge))
    assert not np.allclose(e["window"], d["window"])
    legend = " ".join(t.get_text() for t in plot_spectrum(sid, wide, show=("picked",))
                      .legends[0].get_texts())
    assert "ppm window" not in legend and "window" in legend
    assert all(b.get_linewidth() >= 1.0 for b in bars)  # a window is never thinner than this
    assert all(b.get_edgecolor() == b.get_facecolor() for b in bars)  # shaded, no outline
    circles = [a for a in fig.axes[0].collections if a.get_gid() == "picked"]
    assert len(circles) == 1 and len(circles[0].get_offsets()) == len(d["mz"])
    np.testing.assert_allclose(circles[0].get_offsets()[:, 0], d["mz"])
    np.testing.assert_allclose(circles[0].get_offsets()[:, 1], d["intensity"])
    stick = plot_spectrum(sid, results, show=("picked",), picked_style="stick")
    assert any(len(a.get_offsets()) == len(d["mz"]) for a in stick.axes[0].collections
               if a.get_gid() == "picked")  # sticks have the circles too
    assert not stick.axes[0].patches and "picked" in gids(stick)
    deut = plot_spectrum(sid, results, show=("picked", "fit"), xaxis="n_deut")
    assert not deut.axes[0].patches  # no window on the deuterium axis: sticks
    with pytest.raises(ValueError, match="needs the m/z axis"):
        plot_spectrum(sid, results, show=("picked", "fit"), xaxis="n_deut", picked_style="window")
    with pytest.raises(ValueError, match="picked_style"):
        plot_spectrum(sid, results, picked_style="fat")


def test_the_window_needs_the_picker_setting_or_an_argument(written):
    raw, res, _ = written
    sid = str(res.fit.spectrum_id[3])
    bare = plot_spectrum(sid, binned=res.binned, show=("picked",))  # no results: sticks
    assert not bare.axes[0].patches
    given = plot_spectrum(sid, binned=res.binned, show=("picked",), resolution_ppm=100.0)
    assert len(given.axes[0].patches) > 0
    with pytest.raises(ValueError, match="resolution_ppm"):
        plot_spectrum(sid, binned=res.binned, show=("picked",), picked_style="window")


# --- bands of the populations, and the colours -----------------------------------------------

def test_the_bootstrap_holds_a_band_for_every_population(results):
    boot = results.bootstrap_by_k[2]
    for i in (0, 5, 12):
        comp = boot.curve_components(i)
        n_bins = len(results.measurements.bins[i])
        assert comp is not None and comp[0].shape == (2, n_bins) == comp[1].shape
        assert np.all(comp[0] <= comp[1] + 1e-9) and np.all(comp[0] >= -1e-9)
        lo, hi = boot.curve_band(i)  # the total band is wider than any one population's band
        assert np.all(comp[1] <= hi + 1e-6)
    sub = boot.select([3, 1])
    assert np.array_equal(sub.curve_components(0)[0], boot.curve_components(3)[0])
    assert np.array_equal(sub.curve_components(1)[1], boot.curve_components(1)[1])
    one = results.bootstrap_by_k[1].curve_components(0)
    assert one[0].shape[0] == 1


def test_results_without_population_bands_still_plot(results):
    import dataclasses

    old = dataclasses.replace(results.bootstrap_by_k[2], component_lo=None, component_hi=None,
                              component_offsets=None)
    assert old.curve_components(0) is None
    legacy = dataclasses.replace(results, bootstrap_by_k={2: old}, bootstrap=None)
    sid = str(results.fit.spectrum_id[8])
    fig = plot_spectrum(sid, legacy, k=2, show=("picked", "fit"))
    assert "band" in gids(fig) and not any(g.startswith("component_band") for g in gids(fig))
    assert spectrum_data(sid, legacy, k=2, show=("fit",))["fit"]["component_band"] is None


def test_the_bundle_keeps_the_population_bands(written, results):
    raw, res, path = written
    with open_bundle(path) as b:
        for k in (1, 2):
            got, want = b.bootstrap(k), results.bootstrap_by_k[k]
            for name in ("component_lo", "component_hi", "component_offsets"):
                np.testing.assert_array_equal(getattr(got, name), getattr(want, name))
        sel = b.bootstrap()
        np.testing.assert_array_equal(sel.component_lo, results.bootstrap.component_lo)


def test_the_fit_has_its_own_colour_and_populations_keep_theirs(results):
    import matplotlib.colors as mc

    from hxex.report.spectrum import COLORS, FIT_COLOR

    assert FIT_COLOR not in COLORS and len(set(COLORS)) == len(COLORS)
    sid = str(results.fit.spectrum_id[8])
    fig = plot_spectrum(sid, results, k=2, show=("picked", "fit"))
    ax = fig.axes[0]
    fit_line = [a for a in ax.get_lines() if a.get_gid() == "fit"][0]
    assert mc.same_color(fit_line.get_color(), FIT_COLOR)
    for rank in (1, 2):
        line = [a for a in ax.get_lines() if a.get_gid() == f"component:{rank}"][0]
        band = [a for a in ax.collections if a.get_gid() == f"component_band:{rank}"][0]
        assert mc.same_color(line.get_color(), COLORS[rank - 1])
        assert mc.same_color(band.get_facecolor()[0][:3], COLORS[rank - 1])
    total = [a for a in ax.collections if a.get_gid() == "band"][0]
    assert mc.same_color(total.get_facecolor()[0][:3], FIT_COLOR)  # the total band follows the fit
    only = plot_spectrum(sid, results, k=2, show=("picked", "fit"), component_band=False)
    assert "band" in gids(only) and not any(g.startswith("component_band") for g in gids(only))
    one = plot_spectrum(sid, results, k=2, show=("picked", "fit"), components=[2])
    assert "component_band:2" in gids(one) and "component_band:1" not in gids(one)
    d = spectrum_data(sid, results, k=2, show=("fit",))["fit"]["component_band"]
    assert d.shape[:2] == (2, 2) and np.all(d[:, 0] <= d[:, 1] + 1e-9)
    # at K = 1 the population is the fit: one band, the fit's (two would blend to grey)
    single = plot_spectrum(sid, results, k=1, show=("picked", "fit"))
    assert "band" in gids(single) and not any(g.startswith("component_band")
                                             for g in gids(single))


def test_the_replicate_overlay_keeps_the_population_colours(results):
    import matplotlib.colors as mc

    from hxex.report.spectrum import COLORS

    fig = plot_populations(results, 0, k=2)
    overlay = [ax for ax in fig.axes if ax.get_visible() and "replicates" in ax.get_title()][1]
    points = [a for a in overlay.get_lines() if (a.get_gid() or "").startswith("overlay:")
              and a.get_marker() != "None"]
    assert {a.get_marker() for a in points} == {"o", "s", "^"}  # one shape per replicate
    assert {mc.to_hex(a.get_color()) for a in points} == {mc.to_hex(c) for c in COLORS[:2]}


def test_populations_beyond_the_palette_change_line_style(results, monkeypatch):
    import matplotlib.colors as mc

    from hxex.report import spectrum as sp

    n = len(sp.COLORS)
    first, again, third = sp.population_style(1), sp.population_style(n + 1), sp.population_style(
        2 * n + 1)
    assert first["color"] == again["color"] == third["color"] == sp.COLORS[0]
    assert len({first["linestyle"], again["linestyle"], third["linestyle"]}) == 3
    assert (first["fillstyle"], again["fillstyle"]) == ("full", "none")
    styles = {(sp.population_style(r)["color"], str(sp.population_style(r)["linestyle"]))
              for r in range(1, 4 * n + 1)}
    assert len(styles) == 4 * n  # every population up to K = 24 looks different
    # with a palette of one colour, K = 2 already needs the fallback
    monkeypatch.setattr(sp, "COLORS", ("#000000",))
    sid = str(results.fit.spectrum_id[8])
    ax = plot_spectrum(sid, results, k=2, show=("fit",)).axes[0]
    one, two = (next(a for a in ax.get_lines() if a.get_gid() == f"component:{r}") for r in (1, 2))
    assert mc.same_color(one.get_color(), two.get_color())
    assert one.get_linestyle() != two.get_linestyle()
    cells = plot_populations(results, 0, k=2, overlay=False).axes
    hollow = [a for ax in cells for a in ax.get_lines() if a.get_gid() == "pop:2"]
    assert hollow and all(a.get_fillstyle() == "none" for a in hollow)


def test_controls_are_recognised_at_any_time_as_in_a_reverse_experiment(results):
    """Deuterated first, then exchanged into H2O: the fully deuterated reference measured
    first and the undeuterated end state last. The controls are known by their role, so the
    plots find them whatever their order; by index the undeuterated control always comes
    first and the fully deuterated last."""
    import dataclasses

    from hxex.controls import ControlConfig, fit_controls

    fit = results.fit
    swapped_role = np.where(fit.role == "undeut", "fulldeut",
                            np.where(fit.role == "fulldeut", "undeut", ""))
    rev_fit = dataclasses.replace(fit, role=swapped_role)
    swapped = fit_controls(rev_fit, results.measurements.n_max / 1.2, ControlConfig())
    rev = Results(measurements=results.measurements, fit=rev_fit, controls=swapped,
                  binned=results.binned)
    by_index = plot_uptake(rev, 0, x="index")
    assert [t.get_text() for t in by_index.axes[0].get_xticklabels()] == ["UN", "1 min", "FD"]
    d = uptake_data(rev, 0)  # in point order: the (new) undeuterated controls come first
    assert list(d["role"][:2]) == ["UN", "UN"] and list(d["role"][-3:]) == ["FD"] * 3
    assert list(d["index"][:2]) == [6, 7]  # the spectra that were the fully deuterated ones
    by_time = plot_uptake(rev, 0, x="time", corrected=False)
    pts = [a for a in by_time.axes[0].get_children() if a.get_gid() == "rep:1"][0]
    # the controls have no time: drawn at the axis ends, the undeuterated ones (the spectra
    # that were the fully deuterated ones) before the time point
    assert sorted(pts.get_offsets()[:, 0]) == [30.0, 60.0, 90.0]
    titles = [ax.get_title() for ax in plot_series_spectra(rev, 0, show=("picked",)).axes]
    assert any(t.startswith("FD, rep") for t in titles)
    assert any(t.startswith("UN, rep") for t in titles)


def test_series_table_and_finding_series(results):
    from hxex.report import find_series, format_table, series_table

    t = series_table(results)
    assert list(t["data_id"]) == [0, 1] and list(t["n_spectra"]) == [8, 8]
    assert set(t["peptide"]) == {"RDKVQKEYAL"} and list(t["charge"]) == [2, 2]
    assert list(t["controls"]) == ["measured", "measured"] and not t["control_fallback"].any()
    np.testing.assert_allclose(t["retention"], results.controls.retention)
    assert list(t["noise_reference"]) == ["undeuterated control"] * 2
    assert list(t["n_multi"]) == [int((results.effective_K[results.fit.data_id == d] > 1).sum())
                                  for d in (0, 1)]
    assert find_series(results) == [0, 1] and find_series(results, samples=["S"]) == [0, 1]
    assert find_series(results, samples=["other"]) == [] and find_series(results, charges=[3]) == []
    assert find_series(results, flagged=True) == []
    rejected = results.with_review(
        ReviewTable.empty().update(str(results.fit.spectrum_id[12]), status="rejected"))
    assert series_table(rejected)["n_rejected"].tolist() == [0, 1]
    assert find_series(rejected, flagged=True) == [1] == select_series(rejected)
    text = format_table(t)
    assert text.splitlines()[0].split()[:3] == ["data_id", "sample", "peptide_range"]
    assert len(text.splitlines()) == 3
    assert format_table(t, limit=1).splitlines()[-1] == "... and 1 more"
    assert len(format_table(t, rows=[1]).splitlines()) == 2
    bare = series_table(Results(measurements=results.measurements, fit=results.fit))
    assert list(bare["sample"]) == ["", ""] and np.isnan(bare["retention"]).all()
    assert list(bare["controls"]) == ["", ""]



def _same_column(got, expected) -> bool:
    got, expected = np.asarray(got), np.asarray(expected)
    if got.dtype.kind == "f" and expected.dtype.kind == "f":
        return np.array_equal(got, expected, equal_nan=True)
    return got.shape == expected.shape and np.array_equal(got.astype(str), expected.astype(str))


@pytest.mark.parametrize("few", [32, 0])  # spectra looked up one by one, or by one dictionary
def test_tables_of_a_few_rows_are_those_rows_of_the_whole_tables(results, monkeypatch, few):
    """The window's data tab asks for one spectrum's or one series' rows: they are made for
    those rows alone (audit of 2026-11-15, M-1), each spectrum's populations for a whole K at
    once (M-2), and are the whole tables' rows, column for column, value for value."""
    from hxex.report import tables

    monkeypatch.setattr(tables, "_FEW", few)
    fit = results.fit
    sid = str(fit.spectrum_id[3])
    reviewed = results.with_review(ReviewTable.empty().update(sid, k_override=2).update(
        str(fit.spectrum_id[4]), status="rejected"))
    for res in (results, reviewed):
        whole = spectra_table(res)
        assert np.isfinite(whole["mean_corrected_1"]).any()  # the correction is compared too
        picked = [5, 0, 3, len(fit) - 1]
        few_rows = spectra_table(res, rows=picked)
        assert list(few_rows) == list(whole)
        assert all(_same_column(few_rows[n], np.asarray(whole[n])[picked]) for n in whole)
        comp, part = components_table(res), components_table(res, rows=picked)
        at = np.concatenate([np.flatnonzero(comp["spectrum_id"] == fit.spectrum_id[i])
                             for i in picked])
        assert list(part) == list(comp)
        assert all(_same_column(part[n], np.asarray(comp[n])[at]) for n in comp)
        d = int(fit.data_id[-1])
        for make in (series_table, uptake_table):
            every, one = make(res), make(res, data_ids=[d])
            keep = every["data_id"] == d
            assert list(one) == list(every) and keep.any() and not keep.all()
            assert all(_same_column(one[n], np.asarray(every[n])[keep]) for n in every)
    assert spectra_table(reviewed, rows=[3])["K"][0] == 2

# --- K comparison and run overviews -------------------------------------------------------------

def test_k_comparison(results):
    from hxex.report import k_comparison_data, plot_k_comparison
    from hxex.report.overview import k_comparison_notes

    sid = str(results.fit.spectrum_id[8])
    d = k_comparison_data(sid, results)
    assert d["k_values"] == (1, 2) and d["criterion"] == "bic"
    assert np.nanmin(d["delta"][np.isfinite(d["delta"])]) == 0.0
    assert d["selected"] == results.fit.selected_K[8] == d["effective"]
    np.testing.assert_array_equal(d["bic"], [results.fit.fits[k].bic[8] for k in (1, 2)])
    fig = plot_k_comparison(sid, results)
    assert len(fig.axes) == 2 and "component:2" in gids(fig)
    sel = fig.axes[d["k_values"].index(d["selected"])].get_title()
    assert "selected (lowest ΔBIC)" in sel and "ΔBIC +0.0" in sel
    assert d["test"] is None and sel.splitlines()[-1].startswith("K=")
    # a K the fit's minimum rules out says so, and keeps its criterion difference
    ruled = {**d, "passes": np.array([True, False]),
             "smallest": np.array([1.0, 0.03])}
    assert k_comparison_notes(ruled, 2) == ["population 3 % < fit minimum 5 %"]
    assert k_comparison_notes(ruled, 1) == []
    assert len(plot_k_comparison(sid, results, ks=[2]).axes) == 1
    with pytest.raises(ValueError, match="not fitted"):
        plot_k_comparison(sid, results, ks=[4])
    other = 2 if d["selected"] == 1 else 1
    reviewed = results.with_review(ReviewTable.empty().update(sid, k_override=other))
    titles = [ax.get_title() for ax in plot_k_comparison(sid, reviewed).axes]
    assert any("reviewer's choice" in t for t in titles)
    # a K the screen skipped: the spectrum alone, said in the title (it raised)
    raw = raw_spectra(n_series=1)
    cfg = config(bootstrap=None)
    screened = Results.from_run(run(raw, dataclasses.replace(
        cfg, fit=dataclasses.replace(cfg.fit, screen=True))), spectra=raw)
    skipped = np.flatnonzero(~screened.fit.fitted(2))
    assert len(skipped)
    fig = plot_k_comparison(str(screened.fit.spectrum_id[skipped[0]]), screened)
    assert fig.axes[1].get_title() == "K=2 not fitted (screened)"
    assert "component:2" not in {a.get_gid() for a in fig.axes[1].get_children()}


def test_controls_overview(results):
    from hxex.report import controls_overview_data, plot_controls_overview

    d = controls_overview_data(results)
    assert d["n_series"] == 2 and d["measured"] == 2 and sum(d["reasons"].values()) == 0
    c = results.controls  # each series' own measured retention, the one used (each charge
    # state keeps its own: combine_charges is off by default)
    np.testing.assert_allclose(d["retention"], (c.mfd_measured - c.m0) / c.n_amides)
    np.testing.assert_allclose(c.retention, d["retention"])
    fig = plot_controls_overview(results)
    assert {"retention", "m0", "reasons", "limits", "limit_label"} <= gids(fig)
    # the limits are named beside their lines, the bars in short words (owner: not verbose)
    a1, a2, a3 = fig.axes
    named = [t.get_text() for t in a1.texts]
    assert "max 0.9 (d2o_fraction)" in named
    assert any(t.startswith(("outlier limit", "no outlier limit", "min", "no lower"))
               for t in named)
    assert [t.get_text() for t in a2.texts] == ["max 0.5 D"]
    assert "m0" not in a2.get_xlabel()
    assert [t.get_text() for t in a3.get_yticklabels()] == ["both measured"]
    assert a3.get_legend() is None
    with pytest.raises(ValueError, match="no controls"):
        plot_controls_overview(Results(measurements=results.measurements, fit=results.fit))


def test_overview_labels_name_every_flag_in_words():
    from hxex.controls import CONTROL_NOTES
    from hxex.quality import FLAG_NAMES
    from hxex.report.overview import (
        CONTROL_LABELS,
        FALLBACK_REASONS,
        QUALITY_LABELS,
        retention_limit_labels,
    )

    # every bar the overview can draw has a label, and no label is a flag name
    assert set(CONTROL_LABELS) == {"measured", "uncorrected", *FALLBACK_REASONS, *CONTROL_NOTES}
    assert set(QUALITY_LABELS) == {*FLAG_NAMES, "any"}
    for name, text in (*CONTROL_LABELS.items(), *QUALITY_LABELS.items()):
        assert text and "_" not in text, name
    # notes, which leave the control in use, say so: good news must not read as a warning
    assert all(CONTROL_LABELS[n].endswith("(note)") for n in CONTROL_NOTES)
    assert not any(CONTROL_LABELS[r].endswith("(note)") for r in FALLBACK_REASONS)
    assert CONTROL_LABELS["fd_retention_agrees"] == "agrees with other samples (note)"
    # short: no label longer than a few words
    assert max(len(s) for s in (*CONTROL_LABELS.values(), *QUALITY_LABELS.values())) <= 40

    # the lower retention limit says how it was set
    from hxex.controls import ControlConfig

    class Controls:  # what retention_limit_labels reads
        def __init__(self, limits=None, **kw):
            self.config, self.limits = ControlConfig(**kw), limits

    run = {"retention_floor": 0.23, "median": 0.5, "robust_sd": 0.07, "n_series": 50}
    assert retention_limit_labels(Controls(run)) == ("outlier limit 0.23", "max 0.9 (d2o_fraction)")
    few = {"retention_floor": 0.0, "median": None, "robust_sd": None, "n_series": 3}
    assert retention_limit_labels(Controls(few))[0] == "no outlier limit (< 10 controls)"
    assert retention_limit_labels(Controls(retention_min=0.3))[0] == "min 0.30"


def test_quality_overview(results):
    from hxex.report import plot_quality_overview, quality_overview_data

    d = quality_overview_data(results)
    assert d["n"] == len(results.fit) and d["n_flagged"] == int(results.quality.flagged.sum())
    assert d["samples"] == ["S"] and d["flagged_share"].shape == (1,)
    fig = plot_quality_overview(results)
    assert {"counts", "spectra", "samples", "limits", "limit_label"} <= gids(fig)
    flagged = [c for c in fig.axes[1].collections if c.get_gid() == "flagged"]
    assert flagged and len(flagged[0].get_facecolors()) == 0  # open circles
    from hxex.report.overview import QUALITY_LABELS

    a1, a2 = fig.axes[:2]
    assert [t.get_text() for t in a1.get_yticklabels()][::-1] == [
        QUALITY_LABELS[n] for n in (*d["counts"], "any")]
    # the misfit panel: short axes, both limits named
    assert a2.get_xlabel() == "intensity / replicates' mean"
    assert a2.get_ylabel().endswith("/ series median")
    labels = [t.get_text() for t in a2.texts if t.get_gid() == "limit_label"]
    assert any(t.startswith("poor fit ") for t in labels)
    assert any(t.startswith("low intensity ") for t in labels)
    assert [t.get_text() for t in a2.get_legend().texts] == [
        "spectrum (sparse cell)", "flagged (sparse cell)"]
    with pytest.raises(ValueError, match="no quality"):
        quality_overview_data(Results(measurements=results.measurements, fit=results.fit))


def test_k_selection_overview(results):
    from hxex.report import k_selection_data, plot_k_selection

    d = k_selection_data(results)
    assert d["selected"].sum() == len(results.fit) == d["effective"].sum()
    assert d["time_labels"] == ["UN", "1 min", "FD"] and not d["reviewed"]
    np.testing.assert_allclose(d["share"].sum(axis=1), 1.0)
    assert {"selected", "share:1", "share:2"} <= gids(plot_k_selection(results))
    sid = str(results.fit.spectrum_id[3])
    other = 2 if results.fit.selected_K[3] == 1 else 1
    reviewed = results.with_review(ReviewTable.empty().update(sid, k_override=other))
    d2 = k_selection_data(reviewed)
    assert d2["reviewed"] and not np.array_equal(d2["selected"], d2["effective"])
    assert d2["rejected"] == 0 and "rejected" not in plot_k_selection(reviewed).axes[1].get_title()
    # a rejected spectrum leaves the after-review counts and the shares (the analysis never
    # uses it), and the figure says so
    rej = results.with_review(ReviewTable.empty().update(sid, status="rejected"))
    d3 = k_selection_data(rej)
    assert d3["rejected"] == 1 and d3["effective"].sum() == len(results.fit) - 1
    assert d3["selected"].sum() == len(results.fit)
    fig = plot_k_selection(rej)
    assert "rejected spectra left out" in fig.axes[1].get_title()
    assert "1 rejected left out" in fig.axes[0].get_legend().texts[1].get_text()
    assert "effective" in gids(plot_k_selection(reviewed))
    assert plot_k_selection(results).axes[1].get_xlabel() == "time point"  # ticks carry units


def test_overviews_are_written_with_the_figures(results, tmp_path):
    from hxex.report import overview_figures, write_overview

    assert set(overview_figures(results)) == {"k_selection", "controls", "quality"}
    bare = Results(measurements=results.measurements, fit=results.fit)
    assert set(overview_figures(bare)) == {"k_selection"}
    pdf = write_overview(results, tmp_path / "o.pdf")
    assert pdf == [tmp_path / "o.pdf"] and b"/Count 3" in pdf[0].read_bytes()
    pngs = write_overview(results, tmp_path / "o.png", dpi=40)
    assert sorted(p.name for p in pngs) == ["o_controls.png", "o_k_selection.png", "o_quality.png"]
    files = write_figures(results, tmp_path / "f", PlotConfig(series=(0,), kinds=("uptake",)))
    assert [f.name for f in files][0] == "overview.pdf" and len(files) == 2
    none = write_figures(results, tmp_path / "n", PlotConfig(overview=False))
    assert none == []
    # a file of your own named like a PNG overview is refused before anything is written
    from hxex.io import OutputError

    (tmp_path / "p").mkdir()
    (tmp_path / "p" / "overview_quality.png").write_text("mine")
    with pytest.raises(OutputError, match="overview_quality.png"):
        write_figures(results, tmp_path / "p", PlotConfig(series=(), format="png", dpi=40))
    assert (tmp_path / "p" / "overview_quality.png").read_text() == "mine"


def test_flagged_share_grid():
    from hxex.report.overview import flagged_share_grid

    rng = np.random.default_rng(0)
    x = 10 ** rng.normal(0, 0.3, 2000)
    y = 10 ** rng.normal(0, 0.3, 2000)
    flagged = x < 0.5  # flagged exactly in the low-intensity corner
    g = flagged_share_grid(np.append(x, [np.nan, -1.0]), np.append(y, [1.0, 1.0]),
                           np.append(flagged, [True, True]), bins=10, min_count=5)
    assert g["count"].sum() == 2000  # the non-finite and negative values are left out
    assert g["count"].shape == g["share"].shape == (10, 10)
    full = g["count"] >= 5
    shares = g["share"][full]
    assert np.all((shares >= 0) & (shares <= 1)) and shares.max() > 0.9 and shares.min() == 0
    assert np.nansum(g["share"] * g["count"]) == pytest.approx(flagged.sum())
    assert g["sparse_in_grid"] == len(g["sparse_x"]) == int(g["count"][~full].sum())
    assert flagged_share_grid([np.nan], [1.0], [True]) is None


def test_residual_panels_in_the_grid_and_the_plot_config(results, tmp_path):
    fig = plot_series_spectra(results, 0, show=("picked", "fit"), residual=True)
    assert len(fig.axes) == 16  # a residual panel under each of the eight spectra
    assert sum("residual" in {a.get_gid() for a in ax.get_children()} for ax in fig.axes) == 8
    sid = str(results.fit.spectrum_id[3])
    from matplotlib.figure import Figure as F
    ax, rax = F().subplots(2, 1)
    plot_spectrum(sid, results, show=("picked", "fit"), ax=ax, rax=rax, residual=True)
    assert "residual" in {a.get_gid() for a in rax.get_children()}
    with pytest.raises(ValueError, match="pass rax"):
        plot_spectrum(sid, results, show=("picked", "fit"), ax=F().subplots(), residual=True)
    assert PlotConfig().dpi == 300 and PlotConfig().residual is False
    cfg = PlotConfig(series=(0,), kinds=("spectra",), residual=True, overview=False, dpi=60)
    assert PlotConfig.from_dict(cfg.to_dict()) == cfg
    from hxex.report import series_figures
    with_res = series_figures(results, 0, cfg)["spectra"]
    assert len(with_res.axes) == 16
    # without the fit layer there is nothing to subtract: the residual setting is ignored
    no_fit = series_figures(results, 0, PlotConfig(kinds=("spectra",), show=("picked",),
                                                   residual=True))["spectra"]
    assert len(no_fit.axes) == 8
    assert write_figures(results, tmp_path / "r", cfg)[0].stat().st_size > 5000


def test_a_series_page_reads_its_raw_spectra_once(results):
    import dataclasses

    calls = []

    def loader(ids):
        calls.append(list(ids))
        return results.spectra

    lazy = dataclasses.replace(results, spectra=None, loader=loader)
    fig = plot_series_spectra(lazy, 0, show=("raw", "picked", "fit"))
    n_spectra = int((results.fit.data_id == 0).sum())
    assert len(calls) == 1 and len(calls[0]) == n_spectra  # one read for the whole page
    assert "raw" in gids(fig)
    plot_series_spectra(lazy, 0, show=("picked", "fit"))  # no raw layer: nothing read
    assert len(calls) == 1


def test_the_reference_overlay_follows_the_units_of_the_plot(results):
    ref = Reference(np.array([60.0]), np.array([[0.25, 1.0]]), np.array([[0.5, 0.5]]))
    d = uptake_data(results, 0)
    n, m0, mfd = d["n_amides"], d["m0"], d["mfd"]

    def overlay(fig):
        return np.sort(np.concatenate([a.get_offsets()[:, 1] for a in fig.axes[0].collections
                                       if a.get_gid() == "reference"]))

    np.testing.assert_allclose(overlay(plot_uptake(results, 0, x="index", reference=ref)),
                               [0.25 * n, n])
    raw = plot_uptake(results, 0, x="index", corrected=False, reference=ref)
    np.testing.assert_allclose(overlay(raw), [m0 + 0.25 * (mfd - m0), mfd])


def test_csv_cells_are_utf8_with_nan_empty_and_inf_kept(tmp_path):
    from hxex.report.tables import csv_cell, format_table, write_csv

    cols = {"name": np.array(["µ-peptide"]), "x": np.array([np.inf]), "y": np.array([np.nan]),
            "z": np.array([-np.inf])}
    path = write_csv(cols, tmp_path / "c.csv")
    assert path.read_bytes().decode("utf-8").splitlines()[1] == "µ-peptide,inf,,-inf"
    assert csv_cell(np.float64("nan")) == "" and csv_cell(float("inf")) == "inf"
    assert format_table(cols).splitlines()[1].split() == ["µ-peptide", "inf", "-inf"]
    ref = tmp_path / "r.tsv"
    ref.write_bytes("temps (µs)\tfd1\tp1\n60\t25\t1\n".encode())
    np.testing.assert_allclose(load_reference(ref).at(60.0, 8.0)[0], [2.0])


def _controls_for(c, data_ids):
    import dataclasses

    keep = np.isin(c.data_id, data_ids)
    return dataclasses.replace(c, **{f.name: getattr(c, f.name)[keep]
                                     for f in dataclasses.fields(c)
                                     if isinstance(getattr(c, f.name), np.ndarray)})


def test_a_series_without_controls_is_uncorrected_or_an_error(results):
    import dataclasses

    partial = dataclasses.replace(results, controls=_controls_for(results.controls, [0]))
    sid = str(results.fit.spectrum_id[8])  # series 1
    assert int(results.fit.data_id[8]) == 1
    d = population_data(partial, sid)
    assert not d["corrected"] and d["n_amides"] is None
    assert population_data(partial, str(results.fit.spectrum_id[0]))["corrected"]
    with pytest.raises(ValueError, match="series 1"):
        population_data(partial, sid, corrected=True)
    assert not uptake_data(partial, 1)["corrected"] and series_info(partial, 1)["n_amides"] is None
    comp = components_table(partial)
    assert np.isnan(comp["mean_corrected"][comp["data_id"] == 1]).all()
    assert np.isfinite(comp["mean_corrected"][comp["data_id"] == 0]).all()


def test_an_uncorrected_series_keeps_its_measured_values(results):
    """A series the controls leave uncorrected (fragment ions): uptake.csv carries its measured
    means (not blanks), and corrected = True draws it uncorrected, the axis saying so."""
    import dataclasses

    ctrl = results.controls
    flags = np.array([("uncorrected" if d == 1 else str(f)) for d, f in
                      zip(ctrl.data_id, ctrl.flags, strict=True)], dtype=object)
    partial = dataclasses.replace(results, controls=dataclasses.replace(ctrl, flags=flags))
    up, comp = uptake_table(partial), components_table(partial)
    one = up["data_id"] == 1
    assert one.any() and np.isfinite(up["mean"][one]).all()
    first = (comp["data_id"] == 1) & (comp["rank"] == 1) & (comp["review_status"] != "rejected")
    times = up["time"][one & (up["rank"] == 1)]
    assert np.isfinite(times).any()
    t = times[np.isfinite(times)][0]
    at = first & (comp["time"] == t)
    assert up["mean"][one & (up["rank"] == 1) & (up["time"] == t)][0] == pytest.approx(
        comp["mean"][at].mean())
    assert np.isfinite(up["mean"][up["data_id"] == 0]).all()  # the corrected series as before
    sid = str(results.fit.spectrum_id[8])
    d = population_data(partial, sid, corrected=True)
    assert not d["corrected"] and d["uncorrected_series"] and d["n_amides"] is None
    fig = plot_populations(partial, 1, corrected=True)
    assert {ax.get_xlabel() for ax in fig.axes if ax.get_visible() and ax.get_xlabel()} == {
        "deuterium (uncorrected series)"}
    fig = plot_uptake(partial, 1, corrected=True)
    assert fig.axes[0].get_ylabel() == "deuterium (uncorrected series)"
    assert plot_uptake(partial, 0, corrected=True).axes[0].get_ylabel() == (
        "deuterium (back-exchange corrected)")
    # series.csv and the controls overview do not call it measured (audit 2026-10-28 Medium 17)
    from hxex.report.overview import controls_overview_data, plot_controls_overview

    st = series_table(partial)
    assert st["controls"][st["data_id"] == 1].tolist() == ["uncorrected"]
    over, before = controls_overview_data(partial), controls_overview_data(results)
    assert over["uncorrected"] == 1 and over["measured"] == before["measured"] - (
        0 if ctrl.fallback[int(ctrl.rows([1])[0])] else 1)
    fig = plot_controls_overview(partial)
    from hxex.report.overview import CONTROL_LABELS

    assert CONTROL_LABELS["uncorrected"] in [t.get_text() for t in fig.axes[2].get_yticklabels()]


def test_effective_k_and_review_status_are_computed_once(results):
    assert results.effective_K is results.effective_K
    assert results.review_status is results.review_status
    assert set(results.review_status.tolist()) == {"unreviewed"}
    sid = str(results.fit.spectrum_id[3])
    changed = results.with_review(ReviewTable.empty().update(sid, status="rejected", k_override=2))
    assert changed.effective_K[3] == 2 and changed.review_status[3] == "rejected"
    assert changed.review_status[0] == "unreviewed"
    assert results.effective_K[3] == results.fit.selected_K[3]  # the original is untouched
    assert spectra_table(changed)["review_status"][3] == "rejected"


def ordered(results):
    """``results`` whose times only order the points ([input] time_scale = "order")."""
    import dataclasses

    settings = dataclasses.replace(results.settings, configs={
        **results.settings.configs, "spectra_source": {"time_scale": "order"}})
    return dataclasses.replace(results, settings=settings)


def test_times_that_only_order_the_points_are_drawn_by_index(results, tmp_path, caplog):
    from hxex.io import format_time
    from hxex.report.figures import PlotConfig, uptake_axis, write_figures
    from hxex.report.overview import k_selection_data

    assert results.time_scale == "seconds"
    by_order = ordered(results)
    assert by_order.time_scale == "order"
    ax = plot_uptake(by_order, 0).axes[0]  # the default axis: by index, the numbers as given
    assert [t.get_text() for t in ax.get_xticklabels()] == ["UN", "60", "FD"]
    assert ax.get_xlabel() == "time point"
    with pytest.raises(ValueError, match="only order the points"):
        plot_uptake(by_order, 0, x="time")
    assert plot_uptake(results, 0).axes[0].get_xlabel() == "time (s)"  # the default: time
    assert PlotConfig().x is None and uptake_axis(results, PlotConfig(x="time")) == "time"
    assert uptake_axis(by_order, PlotConfig(x="time")) is None
    assert format_time(90, "order") == "90" and format_time(90) == "1.5 min"
    assert k_selection_data(by_order)["time_labels"] == ["UN", "60", "FD"]
    # the series titles (audit 2026-10-28 Medium 14): "point 60", not "1 min"
    for fig in (plot_series_spectra(by_order, 0), plot_populations(by_order, 0)):
        titles = {ax.get_title() for ax in fig.axes if ax.get_visible()}
        assert any(t.startswith("point 60, ") for t in titles), titles
        assert not any("1 min" in t for t in titles)
        matplotlib.pyplot.close(fig)
    with caplog.at_level(logging.WARNING):
        write_figures(by_order, tmp_path, PlotConfig(x="time", series=[0], format="png",
                                                     overview=False))
    assert any("drawn by index" in r.message for r in caplog.records)


def test_rejected_spectra_are_drawn_hollow_and_grey(results):
    """A spectrum the review rejects (or a [[review.exclude]] rule excludes) stays visible in
    the uptake and population figures, hollow and grey, and out of its replicate's points."""
    from hxex.exclusions import Exclusion, exclude_from_results

    rows = series_info(results, 0)["rows"]
    gone = str(results.fit.spectrum_id[rows[4]])  # the 1 min point of replicate 2
    out = exclude_from_results(results, [Exclusion(spectrum_id=gone, note="test")])
    d = uptake_data(out, 0)
    assert d["rejected"].sum() == np.sum(results.fit.spectrum_id[d["index"]] == gone) > 0
    fig = plot_uptake(out, 0, x="index")
    ax = fig.axes[0]
    hollow = [a for a in ax.get_children() if a.get_gid() == "rejected"][0]
    assert len(hollow.get_offsets()) == d["rejected"].sum()
    assert hollow.get_facecolors().size == 0 or (hollow.get_facecolors()[:, 3] == 0).all()
    rep2 = [a for a in ax.get_children() if a.get_gid() == "rep:2"][0]
    assert len(rep2.get_offsets()) == np.sum((d["rep"] == 2) & ~d["rejected"])
    assert "rejected / excluded" in [t.get_text() for t in fig.legends[0].get_texts()]
    assert "rejected" not in gids(plot_uptake(results, 0, x="index"))
    pops = plot_populations(out, 0)
    assert any("rejected" in a.get_title() for a in pops.axes)
    assert any(str(g).endswith(":rejected") for g in gids(pops))


def test_notebook_helpers_load_and_draw_a_series(written, tmp_path):
    from hxex.report import find_series, load_results, series_table, show_series

    _, _, path = written
    loaded = load_results(path)
    t = series_table(loaded)
    sample, rng, charge = str(t["sample"][0]), str(t["peptide_range"][0]), int(t["charge"][0])
    assert find_series(loaded, samples=[sample], peptide_ranges=[rng]) == [0, 1]
    figures = show_series(loaded, sample, rng, charge, kinds=["spectra", "uptake"])
    assert len(figures) == 4 and all(isinstance(f, Figure) for f in figures)  # two series
    assert len(show_series(loaded, sample, rng, k=1)) == 4  # K = 1: no populations page
    with pytest.raises(ValueError, match="no series"):
        show_series(loaded, sample, rng, charge=9)
    with pytest.raises(ValueError, match="K = 7 was not fitted"):
        show_series(loaded, sample, rng, k=7)  # refused before anything is drawn
    # a project file: its bundle, with its [review] rules applied
    project = tmp_path / "hxex.toml"
    project.write_text(f'project = "p"\n[analysis]\n[output]\nbundle = "{path.as_posix()}"\n'
                       f'[[review.exclude]]\ncharge = {charge}\n')
    reviewed = load_results(project)
    assert series_table(reviewed)["n_rejected"].tolist() == [8, 8]
    # its [figures] settings come along, and show_series draws with them
    assert loaded.figures is None and reviewed.figures.scale == "linear"
    project.write_text(project.read_text() + '[figures]\nscale = "log"\n')
    logged = load_results(project)
    assert logged.figures.scale == "log"
    (uptake,) = show_series(logged, sample, rng, charge, kinds=["uptake"])[:1]
    assert uptake.axes[0].get_xscale() == "log"
    (linear,) = show_series(logged, sample, rng, charge, kinds=["uptake"], scale="linear")[:1]
    assert linear.axes[0].get_xscale() == "linear"
    project.write_text('project = "p"\n[analysis]\n')
    with pytest.raises(ValueError, match="no \\[output\\] bundle"):
        load_results(project)


def test_results_loaded_from_a_zip_read_their_raw_spectra(written, tmp_path):
    """load_results of a zipped bundle returns results whose raw spectra can still be read
    (the zip is opened again for each request); a loader that fails leaves a note in the
    panels instead of stopping the figure."""
    import dataclasses
    import shutil

    from hxex.report import load_results

    _, _, path = written
    zipped = shutil.make_archive(str(tmp_path / "zipped"), "zip", root_dir=path.parent,
                                 base_dir=path.name)
    loaded = load_results(zipped)
    assert loaded.loader is not None
    sid = str(loaded.fit.spectrum_id[0])
    assert loaded.raw_spectrum(sid) is not None
    fig = plot_series_spectra(loaded, 0, show=("raw", "picked"))
    assert "raw_unread" not in gids(fig)

    def broken(ids):
        raise OSError("the disk is gone")

    fig = plot_series_spectra(dataclasses.replace(loaded, loader=broken), 0,
                              show=("raw", "picked"))
    assert "raw_unread" in gids(fig)


def test_notebook_images_are_sharp_png_or_svg(results):
    pytest.importorskip("IPython")
    from IPython.display import SVG, Image

    from hxex.report import series_table, show_series
    from hxex.report.notebook import notebook_image

    t = series_table(results)
    (fig,) = show_series(results, str(t["sample"][0]), str(t["peptide_range"][0]),
                         int(t["charge"][0]), kinds=["uptake"])[:1]
    png = notebook_image(fig, dpi=50)
    assert isinstance(png, Image) and png.retina
    assert png.width == fig.get_size_inches()[0] * 50  # shown at dpi, drawn at twice it
    assert isinstance(notebook_image(fig, "svg"), SVG)
    with pytest.raises(ValueError, match="format"):
        show_series(results, "S", "1-2", format="pdf")


# --- third audit, Session C: figure styles, titles, legends, names --------------------------


def test_no_compared_sample_takes_the_references_style():
    from hxex.report.coverage import SAMPLE_STYLES, sample_hatch, sample_style

    styles = [sample_style(n) for n in range(57)]
    assert styles[0] == SAMPLE_STYLES[0]
    # ten samples (the audit's case): the ninth and tenth are not the reference's black or
    # the first sample's blue circle again
    assert all(s[0] != SAMPLE_STYLES[0][0] for s in styles[1:])
    pairs = [(c, m) for c, m, _ in styles]
    assert len(set(pairs)) == len(pairs)  # colour and marker together never repeat
    assert [sample_hatch(n) for n in range(8)] == [None] * 8 and sample_hatch(8) is not None
    from hxex.report.compare import _style

    assert _style(8) != _style(0) and _style(9) != _style(1)


def test_spectra_panels_keep_the_k_status_and_flags(results):
    i = int(np.flatnonzero(results.fit.data_id == 0)[3])
    sid = str(results.fit.spectrum_id[i])
    flags = np.zeros(len(results.fit), dtype=bool)
    flags[i] = True
    quality = dataclasses.replace(results.quality, poor_fit=flags, bright=flags)
    review = ReviewTable.empty().update(sid, status="rejected", note="test")
    marked = dataclasses.replace(results, quality=quality).with_review(review)
    fig = plot_series_spectra(marked, 0, show=("picked", "fit"))
    titles = [ax.get_title() for ax in fig.axes]
    k = int(marked.effective_K[i])
    d = " / ".join(f"{m:.2f}" for m in np.sort(marked.fit.fits[k].means[i]))
    assert sum(f"(K={k}, D {d}, rejected; poor_fit, bright)" in " ".join(t.split())
               for t in titles) == 1
    assert all("(K=" in t and ", D " in " ".join(t.split()) for t in titles)  # K and D
    pops = plot_populations(marked, 0)
    assert any("rejected; poor_fit, bright" in ax.get_title() for ax in pops.axes)
    assert not any(", D " in " ".join(ax.get_title().split()) for ax in pops.axes)


def test_the_picked_marker_and_the_legend_say_heights_or_areas(results):
    from matplotlib.markers import MarkerStyle

    from hxex.report.spectrum import MEASURE_LABELS

    sid = str(results.fit.spectrum_id[3])

    def marker_vertices(fig):
        pts = [a for a in fig.axes[0].collections if a.get_gid() == "picked"
               and a.get_label() in MEASURE_LABELS.values()][0]
        return pts.get_paths()[0].vertices, pts.get_label()

    def expected(name):
        m = MarkerStyle(name)
        return m.get_path().transformed(m.get_transform()).vertices

    heights = plot_spectrum(sid, results, show=("picked", "fit"))
    verts, label = marker_vertices(heights)
    assert label == "picked values: heights" and np.allclose(verts, expected("o"))
    areas = dataclasses.replace(results, settings=dataclasses.replace(results.settings,
                                                                      peak_measure="area"))
    verts, label = marker_vertices(plot_spectrum(sid, areas, show=("picked", "fit")))
    assert label == "picked values: areas (height-equivalent)"
    assert np.allclose(verts, expected("^"))
    # one legend for the page of spectra, naming every layer
    page = plot_series_spectra(areas, 0)
    texts = [t.get_text() for t in page.legends[0].get_texts()]
    assert texts[0] == "fit" and "picked values: areas (height-equivalent)" in texts
    assert "raw profile" in texts and "picking window" in texts
    assert all(ax.get_legend() is None for ax in page.axes)
    # no settings (a bundle without them): heights
    bare = dataclasses.replace(results, settings=None)
    assert marker_vertices(plot_spectrum(sid, bare, show=("picked", "fit")))[1] == \
        "picked values: heights"


def test_the_populations_page_names_its_symbols_and_its_title_stays_clear(results):
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    fig = plot_populations(results, 0, k=2)
    texts = [t.get_text() for t in fig.legends[0].get_texts()]
    assert {"population 1 (± se)", "population 2 (± se)", "population-weighted mean",
            "rep 1 (replicates column)"} <= set(texts)
    renderer = FigureCanvasAgg(fig).get_renderer()
    title = fig._suptitle.get_window_extent(renderer)
    legend = fig.legends[0].get_window_extent(renderer)
    panels = max(ax.title.get_window_extent(renderer).y1 for ax in fig.axes if ax.get_visible())
    assert title.y0 > legend.y1 - 1 and legend.y0 > panels  # title, legend, then the panels


def test_the_population_axis_reaches_the_largest_component(results):
    c = results.controls
    low = dataclasses.replace(results, controls=dataclasses.replace(
        c, mfd=c.m0 + 0.6 * (c.mfd - c.m0)))  # a lower FD level: corrected values above it
    fig = plot_populations(low, 0, k=2)
    top = 0.0
    for i in series_info(low, 0)["rows"]:
        d = population_data(low, str(low.fit.spectrum_id[i]), k=2)
        top = max(top, np.nanmax(d["mean"] + np.nan_to_num(d["mean_se"])))
    assert top > c.n_amides[0] + 1  # the case the fixed axis clipped
    assert max(ax.get_xlim()[1] for ax in fig.axes if ax.get_visible()) >= top
    # an uncorrected page is not cut either
    raw = plot_populations(low, 0, k=2, corrected=False)
    lines = [(ax, a) for ax in raw.axes for a in ax.get_lines()
             if (a.get_gid() or "").startswith("pop:")]
    assert lines
    for ax, a in lines:
        assert ax.get_xlim()[0] <= a.get_xdata()[0] <= ax.get_xlim()[1]


def test_replicates_past_six_change_marker_too(results):
    from hxex.report.series import REP_MARKERS, rep_style

    styles = [rep_style(r) for r in range(1, 37)]
    assert len(set(styles)) == 36 and styles[6][0] == styles[0][0]
    assert styles[6][1] != styles[0][1]
    assert len(set(REP_MARKERS)) == len(REP_MARKERS) == 12
    fig = plot_uptake(results, 0)
    handles = fig.legends[0].legend_handles
    shown = [(h.get_color(), h.get_marker()) for h in handles
             if h.get_label().startswith("rep ")]
    assert len(shown) == len(set(shown)) == 3


def test_figure_stems_keep_any_letters_and_shorten_the_sample(results, monkeypatch):
    from hxex.report import figures

    labels = {0: ("α-syn Müller", "α-syn Müller 0001-0010 PEP z2"),
              1: ("a" * 70, "a" * 70 + " 0001-0010 PEP z2"),
              2: ("a" * 70, "a" * 70 + " 0001-0010 PEP z3"),
              3: ("WT", "WT 0001-0010 PEP z2"),
              4: ("WT", "WT 0001-0010 PEP z2")}
    monkeypatch.setattr(figures, "series_info", lambda r, d: {
        "file_label": labels[d][1], "sample": labels[d][0]})
    stems = figures.figure_stems(results, list(labels))
    assert stems[0] == "α_syn_Müller_0001_0010_PEP_z2"
    assert stems[1] == "a" * 30 + "_0001_0010_PEP_z2" and stems[2].endswith("_z3")
    assert stems[3] == "WT_0001_0010_PEP_z2_id3" and stems[4].endswith("_id4")
    # ASCII names without a collision are as before
    monkeypatch.undo()
    assert figures.figure_stems(results, [0])[0] == "S_0001_0010_RDKVQKEYAL_z2"


def test_the_controls_histograms_have_fixed_edges(results):
    from matplotlib.patches import Rectangle

    from hxex.report import plot_controls_overview

    fig = plot_controls_overview(results)
    for gid in ("retention", "m0"):
        bars = [a for ax in fig.axes for a in ax.get_children()
                if isinstance(a, Rectangle) and a.get_gid() == gid]
        assert len(bars) == 44  # 45 edges over the drawn range, whatever the run's size
        assert sum(b.get_height() for b in bars) == 2
        span = bars[-1].get_x() + bars[-1].get_width() - bars[0].get_x()
        assert span >= (1.1 if gid == "retention" else results.controls.config.m0_max)


def test_n_multi_leaves_rejected_spectra_out(results):
    sid = str(results.fit.spectrum_id[4])
    two = ReviewTable.empty().update(sid, k_override=2)
    before = series_table(results.with_review(two))
    after = series_table(results.with_review(two.update(sid, status="rejected")))
    row = int(np.flatnonzero(before["data_id"] == results.fit.data_id[4])[0])
    assert before["n_multi"][row] >= 1 and before["n_rejected"][row] == 0
    assert after["n_multi"][row] == before["n_multi"][row] - 1 and after["n_rejected"][row] == 1


def test_the_uptake_page_draws_the_controls_and_names_a_stand_in(results):
    d = uptake_data(results, 0)
    controls = d["role"] != ""
    fig = plot_uptake(results, 0, x="time", scale="log")
    ax = fig.axes[0]
    xs = np.concatenate([a.get_offsets()[:, 0] for a in ax.get_children()
                         if (a.get_gid() or "").startswith("rep:")])
    assert len(xs) == len(d["time"])  # every spectrum, the controls included
    assert xs.min() < 60 < xs.max()  # UN before the time point, FD after it, on a log axis
    texts = [t.get_text() for t in fig.legends[0].get_texts()]
    assert any(t.startswith("UN level (0)") and "FD level (amide count)" in t for t in texts)
    assert "stand-in" not in " ".join(texts)
    # a stand-in level is named; a rejected control is drawn hollow and grey at its end
    c = results.controls
    flags = np.array(c.flags, dtype=object)
    flags[0] = "fd_missing;fd_median"
    stand_in = dataclasses.replace(results, controls=dataclasses.replace(
        c, flags=flags, fallback=np.array([True] + [False] * (len(c) - 1))))
    sid = str(results.fit.spectrum_id[d["index"][controls][-1]])
    marked = stand_in.with_review(ReviewTable.empty().update(sid, status="rejected"))
    fig = plot_uptake(marked, 0, x="time")
    texts = " ".join(t.get_text() for t in fig.legends[0].get_texts())
    assert "FD level (amide count): median stand-in" in texts
    hollow = [a for a in fig.axes[0].get_children() if a.get_gid() == "rejected"][0]
    assert hollow.get_offsets()[:, 0].max() > 60
    from hxex.report.series import control_sources

    assert control_sources(stand_in.controls, 0) == ("measured", "median stand-in")


@pytest.mark.parametrize("rows", [2, 6, 20])
@pytest.mark.parametrize("columns", [None, ("N-term", "middle", "C-term")])
def test_the_significance_legend_never_meets_the_axis_labels(rows, columns):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.patches import Patch

    from hxex.report.significance import _draw, _graded_legend

    n = 40 if columns is None else len(columns)
    legend = _graded_legend("more D", "less D") + [
        Patch(color="grey", label=f"an entry with a long name {j}") for j in range(9)]
    section = ("", [f"S {j} min" for j in range(rows)], [True] + [False] * (rows - 1),
               [np.zeros(n) for _ in range(rows)], [{} for _ in range(rows)],
               [[] for _ in range(rows)],
               # a border of no information on residue maps: the legend gains an entry
               [[5.0]] + [[] for _ in range(rows - 1)] if columns is None
               else [[] for _ in range(rows)])
    fig = _draw([section], n, legend, "a title", columns=columns)
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    box = fig.legends[0].get_window_extent(renderer)
    ax = fig.axes[0]
    lowest = min([ax.xaxis.label.get_window_extent(renderer).y0]
                 + [t.get_window_extent(renderer).y0 for t in ax.get_xticklabels()
                    if t.get_text()])
    assert box.y1 < lowest and box.y0 >= 0


def test_several_spectra_fitted_at_each_k_one_row_each(results):
    """The replicates of a time point at each K (owner: the single spectrum's version at the
    time point): a row per spectrum, its label in its titles, its chosen K framed."""
    from hxex.report.overview import plot_k_comparisons

    ids = [str(s) for s in results.fit.spectrum_id[3:6]]
    fig = plot_k_comparisons(ids, results, labels=["rep 1", "rep 2", "rep 3"], title="1 min")
    n_k = len(results.fit.k_values)
    assert len(fig.axes) == 3 * n_k
    # the K line is each title's last (marks such as "selected" above it)
    assert fig.axes[0].get_title().splitlines()[-1].startswith("rep 1: K=")
    assert fig.axes[n_k].get_title().splitlines()[-1].startswith("rep 2: K=")
    selected = [ax.get_title() for ax in fig.axes if "selected" in ax.get_title()]
    assert selected and all(t.splitlines()[0].startswith("selected") for t in selected)
    assert fig.get_suptitle() == "1 min"
    framed = [ax for ax in fig.axes if max(s.get_linewidth() for s in ax.spines.values()) >= 2]
    assert len(framed) == 3  # each row's chosen K
    with pytest.raises(ValueError, match="no spectra"):
        plot_k_comparisons([], results)


def test_fits_at_each_k_with_their_residuals(results):
    """A residual panel under each fit (owner, 2026-11-17): it shares its fit's m/z axis, and
    the residual panels of a spectrum share one scale, so that the K's misfits compare."""
    from hxex.report.overview import plot_k_comparison, plot_k_comparisons

    sid = str(results.fit.spectrum_id[8])
    n_k = len(results.fit.k_values)
    fig = plot_k_comparison(sid, results, residual=True)
    assert len(fig.axes) == 2 * n_k
    spectra, residuals = fig.axes[0::2], fig.axes[1::2]
    assert all("residual" in {a.get_gid() for a in ax.get_children()} for ax in residuals)
    assert all(r.get_shared_x_axes().joined(r, s) for s, r in zip(spectra, residuals, strict=True))
    assert residuals[0].get_shared_y_axes().joined(residuals[0], residuals[-1])
    assert not residuals[0].get_shared_y_axes().joined(residuals[0], spectra[0])
    assert residuals[0].get_ylabel() == "residual" and residuals[-1].get_ylabel() == ""
    # the legend under the residuals names the fit's layers
    legend = residuals[0].get_legend()
    assert legend is not None and "fit" in [t.get_text() for t in legend.get_texts()]
    # residuals need the picked and fit layers: without them, none
    assert len(plot_k_comparison(sid, results, show=("fit",), residual=True).axes) == n_k
    ids = [str(s) for s in results.fit.spectrum_id[3:5]]
    fig = plot_k_comparisons(ids, results, labels=["rep 1", "rep 2"], residual=True)
    assert len(fig.axes) == 2 * 2 * n_k
    first, second = fig.axes[1], fig.axes[2 * n_k + 1]  # each row's first residual panel
    assert not first.get_shared_y_axes().joined(first, second)  # each spectrum its own scale


def test_the_residue_axis_spaces_its_labels_for_the_length():
    """Coverage maps: the residue numbers are spaced for the axis's width (owner, 2026-11-05:
    every 25 crowded them, and met the next panel's at the joins)."""
    from hxex.report.coverage import LABELS_PER_INCH, residue_step

    assert residue_step(175, 3.6) == 50  # the tutorial's protein in one coverage panel
    assert residue_step(175, 6.0) == 20  # a wider panel keeps more numbers
    assert residue_step(600, 3.6) == 200
    assert residue_step(60, 3.6) == 20
    width = 3.6
    for last in (100, 175, 400, 900, 3000):
        assert last / residue_step(last, width) <= max(3, int(width * LABELS_PER_INCH))


def test_a_chosen_k_the_screen_skipped_waits_for_a_run():
    """The review choosing a K the screen skipped for a spectrum: the results show the fit's K
    until hxex run fits it (in the window the choice raised at every look, 2026-11-09); it
    counts as waiting for a run, and an analysis refuses it with hxex run named."""
    from hxex.review_table import missing_bootstraps, refuse_unfitted

    raw = raw_spectra(n_series=1)
    cfg = config(bootstrap=None)
    screened = Results.from_run(run(raw, dataclasses.replace(
        cfg, fit=dataclasses.replace(cfg.fit, screen=True))), spectra=raw)
    i = int(np.flatnonzero(~screened.fit.fitted(2))[0])
    sid = str(screened.fit.spectrum_id[i])
    review = ReviewTable.empty().update(sid, k_override=2)
    with pytest.raises(ValueError, match="was not fitted"):  # the bundle's own check
        review.effective_K(screened.fit)
    waiting = screened.with_review(review)
    np.testing.assert_array_equal(waiting.effective_K, screened.fit.selected_K)
    assert waiting.unfitted_choices == {sid: 2}
    assert missing_bootstraps(waiting) == {sid: 2}  # no bootstrap at all: still waiting
    with pytest.raises(ValueError, match="hxex run fits it"):
        refuse_unfitted(waiting)
    refuse_unfitted(screened)  # nothing chosen: nothing refused


def test_a_review_k_above_one_is_ignored_for_a_spectrum_fitted_through_the_cut(tmp_path,
                                                                                caplog):
    """A spectrum fitted through the instrument's per-scan cut is fitted at K = 1 only (PLAN
    Next steps 24), so a review K above 1 for it can never be fitted: the bundle's review layer
    ignores it (the fit's K stays, nothing waits for a run, the stage check sees nothing to
    fit), a review table choosing it warns, naming the cut, and keeps the row's status and
    note; the fit's `cut` column goes through the bundle (absent in older bundles: false)."""
    from hxex.io import open_bundle, write_bundle
    from hxex.pipeline import _unfitted_choices
    from hxex.review_table import apply_review_table, read_review_table

    raw = raw_spectra(n_series=1)
    plain = Results.from_run(run(raw, config(bootstrap=None)), spectra=raw)
    cut = np.zeros(len(plain.fit), dtype=bool)
    cut[2] = True
    fit = dataclasses.replace(plain.fit, cut=cut)
    results = dataclasses.replace(plain, fit=fit)
    sid, other = (str(fit.spectrum_id[i]) for i in (2, 3))
    review = ReviewTable.empty().update(sid, k_override=2).update(other, k_override=2)
    effective = review.effective_K(fit)  # the bundle's own check: nothing raised
    assert effective[2] == fit.selected_K[2] and effective[3] == 2
    assert review.unfitted(fit) == {}
    viewed = results.with_review(review)
    assert viewed.unfitted_choices == {} and viewed.effective_K[2] == fit.selected_K[2]
    assert not _unfitted_choices(fit, {sid: 2, other: 2}).any()
    path = tmp_path / "t.csv"
    path.write_text("spectrum_id,review_status,review_K,note\n"
                    f"{sid},accepted,2,looked\n{other},,2,\n")
    with caplog.at_level("WARNING", logger="hxex.review_table"):
        view = apply_review_table(results, read_review_table(path))
    assert any("fitted through the instrument's per-scan cut" in r.getMessage()
               and sid in r.getMessage() for r in caplog.records)
    assert view.review.get(sid)["k_override"] == 0 and view.review.get(sid)["note"] == "looked"
    assert view.review_status[2] == "accepted" and view.review.get(other)["k_override"] == 2
    # the cut column in the bundle
    bundle = write_bundle(tmp_path / "b", measurements=results.measurements, fit=fit)
    with open_bundle(bundle) as b:
        np.testing.assert_array_equal(b.fit().cut, cut)
    assert not plain.fit.cut.any() and fit.select([2, 0]).cut.tolist() == [True, False]
    merged = type(fit).merge([fit.select([2]), fit.select([0, 1])], [[2], [0, 1]])
    assert merged.cut.tolist() == [False, False, True]


def test_a_legend_above_a_panel_wraps_rather_than_squeezing_it():
    """legend_columns gives every entry its own column while they fit across the panel, else
    fewer, balanced over the rows (ten samples and modified forms had squeezed the residue
    figure to a sliver; owner, 2026-11-09)."""
    from matplotlib.figure import Figure

    from hxex.report.coverage import legend_columns

    ax = Figure(figsize=(8.0, 3.4)).add_subplot()
    assert legend_columns(ax, ["WT", "D109H"]) == 2
    many = [f"sample_{name} acK40" for name in ("one", "two", "three", "four", "five",
                                                  "six", "seven", "eight", "nine", "ten")]
    ncol = legend_columns(ax, many, fontsize=7.5)
    assert 1 < ncol < 10
    rows = -(-10 // ncol)
    assert ncol == -(-10 // rows)  # balanced: no nearly empty last row
    assert legend_columns(ax, []) == 1


def test_the_uptake_page_labels_a_time_point_serving_as_control_and_a_file_set_aside(results):
    """``[run.controls] fulldeut_at`` with ``fulldeut_marked = false`` (owner, 2026-11-18): the
    time point serving as the control stays at its time, labelled with its time over FD; the
    marked file set aside is drawn hollow at the end, labelled "FD file" and named in the
    legend, on the time axis (linear and log) and on the index axis."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    run = results.settings.run
    controls = dataclasses.replace(run.controls, fulldeut_at=60.0, fulldeut_marked=False)
    configs = {**results.settings.configs,
               "run": dataclasses.replace(run, controls=controls).to_dict()}
    fit = results.fit
    role = np.array(fit.role, dtype="<U8")
    role[(fit.data_id == 0) & (fit.time == 60.0)] = "fulldeut"
    aside = dataclasses.replace(results, fit=dataclasses.replace(fit, role=role),
                                settings=dataclasses.replace(results.settings, configs=configs))
    d = uptake_data(aside, 0)
    assert d["serves"][(d["role"] == "FD") & (d["time"] == 60.0)].all()
    assert not d["serves"][(d["role"] == "FD") & np.isnan(d["time"])].any()
    assert d["serves"][d["role"] == "UN"].all() and not d["serves"][d["role"] == ""].any()
    for scale in ("linear", "log"):
        fig = plot_uptake(aside, 0, x="time", scale=scale)
        FigureCanvasAgg(fig).draw()
        ax = fig.axes[0]
        labels = {t.get_text(): t.get_position()[0] for t in ax.get_xticklabels() if t.get_text()}
        assert labels["1 min\nFD"] == 60.0 and labels["FD file"] > 60.0 and "FD" not in labels
        hollow = [a for a in ax.get_children() if a.get_gid() == "not_used"][0]
        assert set(hollow.get_offsets()[:, 0].tolist()) == {labels["FD file"]}
        points = np.concatenate([a.get_offsets()[:, 0] for a in ax.get_children()
                                 if (a.get_gid() or "").startswith("rep:")])
        assert labels["FD file"] not in points.tolist()  # the set-aside file is not a replicate
        legend = " ".join(t.get_text() for t in fig.legends[0].get_texts())
        assert "marked FD file, not used\n(fulldeut_marked = false)" in legend
    index = plot_uptake(aside, 0, x="index")
    assert [t.get_text() for t in index.axes[0].get_xticklabels()] == ["UN", "FD (1 min)",
                                                                       "FD file"]
    # the marked controls serve as before when fulldeut_marked is true
    assert uptake_data(results, 0)["serves"][uptake_data(results, 0)["role"] != ""].all()


def test_bins_above_full_deuteration_are_drawn_apart(results):
    """PLAN 48 step 1 (drawn only): with the series' fully deuterated value lowered, its heavy
    bins are above full deuteration: drawn again in their own colour, with a legend entry in
    the run's own marker right after the picked values; nothing changes otherwise."""
    from hxex.report.above_fd import MAX_FD, fd_limits, marked_bins
    from hxex.report.spectrum import ABOVE_FD, ABOVE_FD_LABEL, MEASURE_LABELS

    sid = str(results.fit.spectrum_id[3])
    plain = spectrum_data(sid, results, show=("picked",))["picked"]
    assert plain["fd_limit"] is not None and not plain["above_fd"].any()
    assert "above_fd" not in gids(plot_spectrum(sid, results))
    c = results.controls
    low = dataclasses.replace(results, controls=dataclasses.replace(c, mfd=c.mfd * 0.3))
    limit = fd_limits(low)[int(results.measurements.data_id[3])]
    assert limit.d_limit == pytest.approx(limit.m0 + MAX_FD * (limit.mfd - limit.m0))
    d = spectrum_data(sid, low, show=("picked",))["picked"]
    marked = d["above_fd"]
    assert marked.any() and not marked.all()
    assert np.all(np.asarray(d["bins"])[marked] > np.asarray(d["bins"])[~marked].min())
    fig = plot_spectrum(sid, low)
    ax = fig.axes[0]
    dots = [a for a in ax.collections if a.get_gid() == "above_fd"]
    assert len(dots) == 1 and len(dots[0].get_offsets()) == marked.sum()
    assert matplotlib.colors.to_hex(dots[0].get_facecolors()[0]) == ABOVE_FD
    _, labels = ax.get_legend_handles_labels()
    measure = [i for i, t in enumerate(labels) if t in MEASURE_LABELS.values()][0]
    assert labels[measure + 1] == ABOVE_FD_LABEL
    # the same rule from its parts: a heavier bin is marked once the limiting envelope is thin
    shape = np.array([1.0, 0.5, 0.1])
    got = marked_bins(np.arange(16), 9.0, 4.0, shape / shape.sum())
    assert not got[:6].any() and got[-1]
