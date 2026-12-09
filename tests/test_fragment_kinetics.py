# SPDX-License-Identifier: GPL-3.0-or-later
"""Fragment kinetics: the uptake table, ladder steps, scan-matched differences, decay fits,
per-residue least squares and the ladder figure, on synthetic ladders with known rates."""

import dataclasses
from types import SimpleNamespace

import numpy as np
import pytest

from hxex import chem
from hxex.analysis import (
    FragmentUptake,
    closure_table,
    closure_trace,
    difference_trace,
    fit_decay,
    fit_residues,
    fragment_trace,
    fragment_uptake,
    ladder_steps,
)
from hxex.fragments import fragment_amides, fragment_targets
from hxex.picking import PickerConfig
from hxex.report import ladder_kinetics_figure
from hxex.spectra import PeptideEntry

PARENT = PeptideEntry("f", "S", "GSHPLVFK", "11-18", 11, 18, 3)  # proline at residue 14
RATES = {12: 0.05, 13: 0.02, 15: 0.01, 16: 0.004, 17: 0.002, 18: 0.008}  # per residue, 1/s
TIMES = np.geomspace(5.0, 900.0, 120)


def residue_d(t, residue):
    return 0.9 * np.exp(-RATES[residue] * t) if residue in RATES else 0.0 * t


def synthetic(labels=("M:8", "c:1", "c:2", "c:4", "c:5", "c:6", "c:7", "z:1", "z:2", "z:3",
                      "z:4", "z:6", "z:7"), conditions=("gentle",), noise=0.0, seed=0):
    """A FragmentUptake whose fragments are the sums of their residues' decays."""
    rng = np.random.default_rng(seed)
    cols = {name: [] for name in ("sample", "condition", "parent", "parent_start",
                                  "parent_charge", "fragment", "ion_type", "length", "charge",
                                  "activation", "data_id", "rep", "time", "mean", "mean_se",
                                  "n_amides", "flagged", "spectrum_id")}
    for c_i, cond in enumerate(conditions):
        for d_i, label in enumerate(labels):
            held = fragment_amides(PARENT, label)
            ion, _, length = label.rpartition(":")
            for t in TIMES:
                cols["sample"].append("S")
                cols["condition"].append(cond)
                cols["parent"].append(PARENT.peptide)
                cols["parent_start"].append(PARENT.start_seq)
                cols["parent_charge"].append(3)
                cols["fragment"].append(label)
                cols["ion_type"].append(ion)
                cols["length"].append(int(length))
                cols["charge"].append(1)
                cols["activation"].append("ETD")
                cols["data_id"].append(c_i * 100 + d_i)
                cols["rep"].append(1)
                cols["time"].append(t)
                cols["mean"].append(sum(residue_d(t, r) for r in held) + noise * rng.normal())
                cols["mean_se"].append(0.01)
                cols["n_amides"].append(len(held))
                cols["flagged"].append(False)
                cols["spectrum_id"].append(f"p:S/f/{cond}/{label}/{t:.3f}")
    kinds = {"time": float, "mean": float, "mean_se": float, "flagged": bool}
    return FragmentUptake(**{k: np.array(v, dtype=kinds.get(k)) for k, v in cols.items()},
                          nterm_subtract=1)


def test_ladder_steps_name_each_residue_or_say_why_not():
    c = ladder_steps(PARENT, "c", [1, 2, 4, 5, 6, 7])
    got = [(s.larger, s.smaller, s.span, s.residues, s.note) for s in c]
    assert got == [
        ("c:1", None, (11, 12), (12,), ""),          # c1 holds residue 12's amide (c: next N-H)
        ("c:2", "c:1", (13, 13), (13,), ""),
        ("c:4", "c:2", (14, 15), (15,), ""),         # no c3 (before a proline): c4 - c2 adds
                                                     # P14 (no amide H) and L15
        ("c:5", "c:4", (16, 16), (16,), ""),
        ("c:6", "c:5", (17, 17), (17,), ""),
        ("c:7", "c:6", (18, 18), (18,), ""),
    ]
    z = ladder_steps(PARENT, "z", [1, 2, 3, 4, 6, 7])
    got = [(s.larger, s.smaller, s.span, s.residues, s.note) for s in z]
    assert got == [
        (None, None, (11, 11), (), "N-terminal"),
        (None, None, (12, 12), (), "no ion"),        # residue 12's amide is in no z ion
        ("z:7", "z:6", (13, 13), (13,), ""),
        ("z:6", "z:4", (14, 15), (15,), ""),         # z6 - z4: P14 and L15, one amide
        ("z:4", "z:3", (16, 16), (16,), ""),
        ("z:3", "z:2", (17, 17), (17,), ""),
        ("z:2", "z:1", (18, 18), (18,), ""),
    ]
    block = ladder_steps(PARENT, "c", [2, 5])
    assert (block[1].larger, block[1].residues, block[1].note) == ("c:5", (15, 16), "block")
    assert not block[1].single and block[0].single is False  # c2 alone holds 12 and 13
    with pytest.raises(ValueError):
        ladder_steps(PARENT, "M", [8])


def test_differences_follow_one_residue_and_its_rate_is_recovered():
    u = synthetic(noise=0.01)
    for step in ladder_steps(PARENT, "c", [1, 2, 4, 5, 6, 7]) + ladder_steps(
            PARENT, "z", [1, 2, 3, 4, 6, 7]):
        if not step.single or step.smaller is None:
            continue
        tr = difference_trace(u, step.larger, step.smaller, condition="gentle")
        assert len(tr) == len(TIMES)
        (residue,) = step.residues
        exact = difference_trace(synthetic(), step.larger, step.smaller)
        assert np.allclose(exact.mean, residue_d(exact.time, residue), atol=1e-12)
        f = fit_decay(tr, min_time=10.0)
        assert f.ok and f.resolved and f.n == int(np.sum(TIMES >= 10.0))
        assert f.rate == pytest.approx(RATES[residue], rel=0.15), (step, f)
        assert f.rate_se > 0 and np.all(np.isfinite(f.curve([10.0, 100.0])))
    # the standard errors add in quadrature; the difference with nothing is the fragment
    tr = difference_trace(u, "c:5", "c:4")
    assert np.allclose(tr.mean_se, np.hypot(0.01, 0.01))
    single = difference_trace(u, "c:5", None)
    assert np.allclose(single.mean, fragment_trace(u, "c:5").mean)


def test_differences_match_scans_within_their_condition():
    u = synthetic(conditions=("gentle", "harsh"))
    shifted = u.select(np.ones(len(u), dtype=bool))
    harsh = shifted.condition == "harsh"
    shifted.mean[harsh] += 1.0  # harsh fragments all 1 D higher: their differences unchanged
    for cond in ("gentle", "harsh"):
        tr = difference_trace(shifted, "c:5", "c:4", condition=cond)
        assert np.allclose(tr.mean, residue_d(tr.time, 16))
    # without a condition, scans pair only within their own condition (both averaged)
    both = difference_trace(shifted, "c:5", "c:4")
    assert len(both) == len(TIMES) and np.allclose(both.mean, residue_d(both.time, 16))
    # nor across parents: fragments of another parent with the other keys equal are not paired
    shifted.parent[harsh & (shifted.fragment == "c:4")] = "OTHERPEPTIDE"
    assert len(difference_trace(shifted, "c:5", "c:4", condition="harsh")) == 0


def test_decay_fit_edge_cases():
    t = np.geomspace(1, 1000, 50)
    rise = SimpleNamespace(time=t, mean=-0.8 * np.exp(-0.01 * t) + 0.8, mean_se=t * 0)
    from hxex.analysis import Trace

    f = fit_decay(Trace(rise.time, rise.mean, rise.mean_se))
    assert f.ok and f.rate == pytest.approx(0.01, rel=1e-4) and f.amplitude < 0
    few = fit_decay(Trace(t[:3], t[:3], t[:3]))
    assert not few.ok and np.isnan(few.rate)
    slow = fit_decay(Trace(t, 2.0 - 1e-4 * t, t * 0))  # a straight line: no decay in range
    assert slow.ok and not slow.resolved
    fast = fit_decay(Trace(t[10:], 0.5 * np.exp(-1.0 * t[10:]), t[10:] * 0))
    assert not fast.resolved  # over before the first point
    assert not fit_decay(Trace(t, t * 0, t * 0), min_time=2000.0).ok


def test_decay_fit_weights_points_by_their_errors():
    """A dim point far off the curve, with an error to match, barely moves the fit; without
    the weights it pulls the rate. A point without an error takes the others' median."""
    from hxex.analysis import Trace

    t = np.geomspace(5, 5000, 14)
    y = 0.9 * (1 - np.exp(-0.003 * t))
    se = np.full(len(t), 0.02)
    y_off = y.copy()
    y_off[3] += 2.0  # a dim spectrum's reading, 2 D off
    se_off = se.copy()
    se_off[3] = 2.0
    weighted = fit_decay(Trace(t, y_off, se_off))
    equal = fit_decay(Trace(t, y_off, se))
    assert weighted.rate == pytest.approx(0.003, rel=0.05)
    assert abs(equal.rate - 0.003) > 3 * abs(weighted.rate - 0.003)
    # the floor: errors of 0 are the floor's, not infinite weights
    assert fit_decay(Trace(t, y, t * 0)).rate == pytest.approx(0.003, rel=1e-4)
    # an unknown error weighs as the median one, not as a NaN that breaks the fit
    se_nan = se_off.copy()
    se_nan[3] = np.nan
    unknown = fit_decay(Trace(t, y_off, se_nan))
    assert unknown.ok and unknown.rate == pytest.approx(equal.rate, rel=1e-6)
    all_unknown = fit_decay(Trace(t, y_off, np.full(len(t), np.nan)))
    assert all_unknown.rate == pytest.approx(equal.rate, rel=1e-6)


def test_a_rate_the_data_cannot_fix_has_an_unknown_error_not_zero(monkeypatch):
    """curve_fit's pseudo-inverse gives such a parameter a variance of 0 (seen on four time
    points): the error is unknown, so the step is never precise."""
    import scipy.optimize

    from hxex.analysis import Trace

    real = scipy.optimize.curve_fit

    def degenerate(*args, **kwargs):
        p, cov = real(*args, **kwargs)
        cov = cov.copy()
        cov[1, :] = cov[:, 1] = 0.0
        return p, cov

    monkeypatch.setattr(scipy.optimize, "curve_fit", degenerate)
    t = np.geomspace(1, 1000, 50)
    f = fit_decay(Trace(t, -0.8 * np.exp(-0.01 * t) + 0.8, t * 0))
    assert f.ok and f.resolved and f.rate == pytest.approx(0.01, rel=1e-4)
    assert np.isnan(f.rate_se) and np.isnan(f.amplitude_se) and np.isnan(f.curve_se(t)).all()


def test_residues_by_least_squares():
    values = {label: sum(0.7 if r in (12, 15) else 0.2 for r in fragment_amides(PARENT, label))
              for label in ("c:1", "c:2", "c:4", "c:5", "M:8")}
    fit = fit_residues(PARENT, values)
    by = dict(zip(fit.residue.tolist(), fit.value.tolist(), strict=True))
    assert by[12] == pytest.approx(0.7) and by[13] == pytest.approx(0.2)
    assert by[15] == pytest.approx(0.7) and by[16] == pytest.approx(0.2)
    ident = dict(zip(fit.residue.tolist(), fit.identifiable.tolist(), strict=True))
    assert ident == {12: True, 13: True, 15: True, 16: True, 17: False, 18: False}
    assert by[17] + by[18] == pytest.approx(0.4)  # only their sum is determined
    assert np.allclose(fit.residual, 0.0, atol=1e-6)
    over = fit_residues(PARENT, {"c:1": 1.5})  # bounded: at most 1 per amide
    assert over.value[0] == pytest.approx(1.0) and over.residual[0] == pytest.approx(0.5)


class _Fit:
    def __init__(self, means, data_id, time, ids, role=None):
        self.fits = {1: SimpleNamespace(means=np.asarray(means, float)[:, None])}
        self.data_id, self.time, self.spectrum_id = data_id, time, ids
        self.role = np.full(len(ids), "", dtype="<U8") if role is None else np.asarray(role)

    def __len__(self):
        return len(self.time)


def test_fragment_uptake_from_a_run():
    """From a run's records: the targets' fragment labels, conditions and parents."""
    targets = (fragment_targets(PARENT, "M c:2,4 z:3", activation="ETD", label="gentle")
               + fragment_targets(PARENT, "c:4", activation="ETD", filter_contains="sid"))
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    n = len(targets)
    ids = np.array([f"p:S/x/{i}" for i in range(n)])
    results = SimpleNamespace(
        settings=SimpleNamespace(spectra_source=source, picker=PickerConfig(nterm_subtract=1)),
        fit=_Fit(np.arange(n) * 0.5, np.arange(n), np.full(n, 30.0), ids),
        binned=SimpleNamespace(spectrum_id=ids, sample=np.full(n, "S"), rep=np.ones(n, int),
                               charge=np.array([t.entry.charge for t in targets])),
        review=None, quality=None, bootstrap_for=lambda i, k: None)
    u = fragment_uptake(results)
    assert len(u) == n and set(u.condition) == {"gentle", "ETD +sid"}
    assert list(u.fragment[:4]) == ["M:8", "M:8", "M:8", "c:2"]
    c4 = u.where(fragment="c:4", condition="gentle", charge=1)
    assert u.n_amides[c4][0] == len(fragment_amides(PARENT, "c:4")) == 3
    assert np.isnan(u.mean_se).all() and u.parent_entry().start_seq == 11
    assert u.select(c4).time.tolist() == [30.0]
    # an undeuterated control set by role carries no time: it is the start, time 0
    results.fit.role = np.full(n, "undeut")
    results.fit.time = np.full(n, np.nan)
    assert fragment_uptake(results).time.tolist() == [0.0] * n
    # the fully deuterated control is not a point of the kinetics
    results.fit.role = np.full(n, "fulldeut")
    assert len(fragment_uptake(results)) == 0
    with pytest.raises(ValueError, match="mzML"):
        fragment_uptake(SimpleNamespace(settings=SimpleNamespace(spectra_source=None)))


def test_ladder_figure_has_a_row_per_step():
    u = synthetic(conditions=("gentle", "harsh"))
    fig = ladder_kinetics_figure(u, "c", labels={"gentle": "G"}, min_time=10.0)
    axes = fig.axes
    steps = ladder_steps(PARENT, "c", [1, 2, 4, 5, 6, 7])
    assert len(axes) == 2 * (len(steps) + 1)
    titles = [ax.get_title() for ax in axes[::2]]
    assert titles[0] == "S 11-18 (Z3)  ETD M_z1"  # every title names the parent
    assert titles[1].endswith("G(S)-12") and titles[3].endswith("GSHP(L)-15")
    rate_labels = [t.get_text() for t in axes[2 * 4 + 1].get_legend().get_texts()]
    assert rate_labels[0].startswith("Δ G, rate: 4.00e-03")  # residue 16 (V), exact data
    assert all(ax.get_xscale() == "log" for ax in axes)
    assert len({ax.get_xlim() for ax in axes}) == 1
    # a long ladder over pages (owner, 2026-11-04): the steps that fit under the precursor
    # row, which every page repeats; 9 inches hold the precursor and two steps
    from hxex.report.fragments import ladder_pages

    pages = ladder_pages(u, "c", page_height=9.0)
    assert pages[0] == (0, 2) and pages[-1][1] == len(steps)
    assert sum(b - a for a, b in pages) == len(steps)
    assert ladder_pages(u, "c") == [(0, len(steps))]
    second = ladder_kinetics_figure(u, "c", labels={"gentle": "G"}, min_time=10.0,
                                    steps_shown=pages[1], note=f"page 2 of {len(pages)}")
    page_titles = [ax.get_title() for ax in second.axes[::2]]
    assert page_titles[0] == f"S 11-18 (Z3)  ETD M_z1  (page 2 of {len(pages)})"
    assert page_titles[1:] == titles[3:5] and len(second.axes) == 6
    # traces of one's own in the right column, alone
    seen = []

    def extra(step):
        seen.append(None if step is None else step.larger)
        if step is None:
            return [("ratio", fragment_trace(u, "c:5", condition="gentle"), False)]
        if step.single and step.smaller is not None:
            tr = difference_trace(u, step.larger, step.smaller, condition="gentle")
            return [("mine", tr, True)]
        return []

    fig = ladder_kinetics_figure(u, "c", min_time=10.0, right_traces=extra,
                                 right_defaults=False)
    assert seen[0] is None and "c:5" in seen
    right = fig.axes[1::2]
    assert [t.get_text() for t in right[0].get_legend().get_texts()] == ["ratio"]
    texts = [t.get_text() for t in right[4].get_legend().get_texts()]
    assert texts == ["mine, rate: 4.00e-03±0.00e+00 s⁻¹"] or (
        len(texts) == 1 and texts[0].startswith("mine, rate: 4.00e-03"))
    with pytest.raises(ValueError, match="choose one"):
        both = synthetic()
        both = both.select(np.ones(len(both), dtype=bool))
        both.sample[: len(both) // 2] = "T"
        ladder_kinetics_figure(both, "c")
    assert chem.ion_terminus("c") == "N"


def test_every_fragment_of_a_series_on_one_panel():
    """One condition's fragments of one ion series on one panel, light (shortest) to dark
    (longest), each with a +-1 se band and its points as data-table rows (owner, 2026-11-17)."""
    from matplotlib.colors import to_rgb

    from hxex.gui.figures import figure_rows
    from hxex.report import fragment_traces_figure

    u = synthetic(conditions=("gentle", "harsh"))
    fig = fragment_traces_figure(u, "c", condition="gentle", labels={"gentle": "G"})
    (ax,) = fig.axes
    assert ax.get_title() == "S 11-18 (Z3)  G  ETD c_z1"  # the parent's range, as named
    assert ax.get_xscale() == "log"
    names = [t.get_text() for t in ax.get_legend().get_texts()]
    assert names == [f"c_{n}_z1" for n in (1, 2, 4, 5, 6, 7)]
    light = [sum(to_rgb(line.get_color())) for line in ax.lines]
    assert light == sorted(light, reverse=True)  # shortest lightest
    assert len(ax.collections) == len(ax.lines)  # a band each (the points have errors)
    assert all(line.get_marker() in ("None", None, "") for line in ax.lines)  # 120 points
    few = u.select(np.isin(u.time, TIMES[:10]))
    marked = fragment_traces_figure(few, "c", condition="gentle").axes[0].lines
    assert all(line.get_marker() == "o" for line in marked)  # a time course's few points
    first = ax.lines[0]
    assert np.allclose(first.get_xdata(), [t for t in TIMES if t > 0])
    assert np.allclose(first.get_ydata(), fragment_trace(u, "c:1", condition="gentle").mean)
    columns, rows = figure_rows(fig)
    assert {"fragment", "length", "time", "mean", "mean_se", "condition"} <= set(columns)
    assert len(rows) == 6 * len(TIMES) and rows[0]["condition"] == "G"
    # a kinetics run's on a linear time axis; the condition must be chosen
    assert fragment_traces_figure(u, "z", condition="harsh",
                                  scale="linear").axes[0].get_xscale() == "linear"
    # or the time points evenly spaced and named, as the uptake page can (owner, 2026-11-17);
    # the data rows keep the times
    even = fragment_traces_figure(few, "c", condition="gentle", scale="index").axes[0]
    later = [t for t in TIMES[:10] if t > 0]
    assert np.allclose(even.lines[0].get_xdata(), range(len(later)))
    assert even.get_xlabel() == "time point" and len(even.get_xticklabels()) == len(later)
    assert figure_rows(even.figure)[1][0]["time"] == later[0]
    with pytest.raises(ValueError, match="scale must be"):
        fragment_traces_figure(u, "c", condition="gentle", scale="order")
    with pytest.raises(ValueError, match="choose one condition"):
        fragment_traces_figure(u, "c")
    with pytest.raises(ValueError, match="no y fragments"):
        fragment_traces_figure(u, "y", condition="gentle")


def test_the_fragment_traces_of_a_kinetics_run_have_linear_time():
    """hxex analyse draws a kinetics run's traces (every scan its own time) on a linear axis:
    the run is told by its read record."""
    from hxex.analysis import FragmentAnalysis
    from hxex.report.fragments import _kinetics_rows, fragment_outputs

    run = stub_run()
    u = fragment_uptake(run)
    assert not _kinetics_rows(run, u).any()  # no runs recorded: not kinetics
    run.settings.spectra_source["runs"] = [{"sample": "S", "path": "f", "time": None,
                                            "role": None}]
    assert _kinetics_rows(run, u).all()
    _, jobs = fragment_outputs(run, FragmentAnalysis(min_time=10.0))
    traces = {name: draw for name, draw in jobs if name.startswith("fragments_")}
    assert sorted(traces) == sorted(f"fragments_S_11-18_z3_{c}_{ion}_z1"
                                    for c in ("gentle", "harsh") for ion in ("c", "z"))
    assert traces["fragments_S_11-18_z3_gentle_c_z1"]().axes[0].get_xscale() == "linear"


def test_no_closure_figure_for_pairs_seen_only_in_the_undeuterated_controls():
    """With the flagged spectra left out, a parent may keep its complementary pairs only in its
    undeuterated controls (a real targeted run, 2026-11-18): the closure figure draws labelled
    times only, so hxex analyse plans none for it instead of stopping."""
    from hxex.analysis import FragmentAnalysis
    from hxex.report.fragments import fragment_outputs

    run = stub_run(conditions=("gentle",))
    run.fit.time[run.fit.time == TIMES[0]] = 0.0  # the first point: the undeuterated control
    u0 = fragment_uptake(run)
    by_id = {str(s): i for i, s in enumerate(run.fit.spectrum_id)}
    m = len(run.fit.spectrum_id)
    below = np.zeros(m, bool)
    c_labelled = (u0.ion_type == "c") & (u0.time > 0)
    below[[by_id[str(s)] for s in u0.spectrum_id[c_labelled]]] = True
    run.quality = SimpleNamespace(below_noise=below, poor_envelope=np.zeros(m, bool),
                                  mz_shift=np.zeros(m, bool), overlapping_ion=np.zeros(m, bool),
                                  flagged=below)
    _, jobs = fragment_outputs(run, FragmentAnalysis())
    assert not [name for name, _ in jobs if name.startswith("closure_")]
    _, everything = fragment_outputs(run, FragmentAnalysis(leave_out_flags=[]))
    assert [name for name, _ in everything if name.startswith("closure_")]


def test_the_windows_fragment_page_draws_left_out_spectra_apart():
    """The Results tab's page (owner, 2026-11-17): every fragment of the parent, a row per ion
    type and charge, a column per condition; the spectra the review rejected stay in, as a
    faded dashed line without a band, the analysis's own table leaves them out; the selected
    fragment is thicker and named in bold; a name's gid is its series."""
    from hxex.analysis import fragment_uptake_with_left_out
    from hxex.gui.figures import figure_rows
    from hxex.report.fragments import SERIES_GID, fragment_traces_page

    run = stub_run()
    u0 = fragment_uptake(run)
    gone = u0.where(fragment="c:5", condition="gentle")
    rejected = set(u0.spectrum_id[gone].tolist())
    status = np.array(["rejected" if str(i) in rejected else "unreviewed"
                       for i in run.fit.spectrum_id], dtype=object)
    run.review = SimpleNamespace(status_of=lambda fit: status)
    errors = SimpleNamespace(mean_se=np.full((len(status), 1), 0.02))
    run.bootstrap_for = lambda i, k: errors  # every point with an error: a band each
    assert not fragment_uptake(run).where(fragment="c:5", condition="gentle").any()
    u, why = fragment_uptake_with_left_out(run)
    assert len(u) == len(u0) and len(why) == len(u)
    assert set(why[u.where(fragment="c:5", condition="gentle")]) == {"rejected"}
    assert set(why[~u.where(fragment="c:5", condition="gentle")]) == {""}

    fig = fragment_traces_page(u, left_out=why, highlight="c:6", labels={"gentle": "G"})
    axes = np.array(fig.axes).reshape(2, 2)  # c and z rows, gentle and harsh columns
    assert [ax.get_title() for ax in axes[:, 0]] == ["S 11-18 (Z3)  G  ETD c_z1",
                                                     "S 11-18 (Z3)  G  ETD z_z1"]
    gentle_c = axes[0, 0]
    dashed = [line for line in gentle_c.lines if line.get_linestyle() == "--"]
    assert len(dashed) == 1 and dashed[0].get_alpha() < 1  # c:5, faded
    assert len(gentle_c.collections) == len(gentle_c.lines) - 1  # no band for it
    texts = gentle_c.get_legend().get_texts()
    assert [t.get_text() for t in texts] == [f"c_{n}_z1" for n in (1, 2, 4, 5, 6, 7)]
    bold = [t.get_text() for t in texts if t.get_fontweight() == "bold"]
    assert bold == ["c_6_z1"]
    widths = {line.get_label(): line.get_linewidth() for line in gentle_c.lines}
    assert widths["c_6_z1"] > widths["c_7_z1"]
    ids = u.data_id[u.where(fragment="c:1", condition="gentle")]
    assert texts[0].get_gid() == f"{SERIES_GID}{int(ids[0])}"
    assert not any(line.get_linestyle() == "--" for line in axes[0, 1].lines)  # harsh kept
    _, rows = figure_rows(fig)
    out = [r for r in rows if r["left_out"]]
    assert out and {r["fragment"] for r in out} == {"c:5"} and {r["left_out"] for r in out} == {
        "rejected"}
    assert all(np.isnan(r["mean_se"]) for r in out)


def test_fragments_follow_their_parents_k2_average():
    """Where the parent's set averages two populations far apart (set_average_ks gives it
    K = 2), its fragments, precursor ions and MS1 spectrum take their own K = 2
    population-weighted means with that bootstrap's errors (average_K 2); a spectrum without a
    K = 2 fit keeps its K = 1 mean, as does every fragment of a parent averaged at three
    populations, and the undeuterated control (time 0) never switches; set_k then wants those
    fragments at K = 2 (fragment_k2_spectra)."""
    from hxex.analysis import fragment_k2_spectra, k2_average, parent_uptake
    from hxex.io.mzml import MzmlTarget

    frags = fragment_targets(PARENT, "M c:2,4 z:3", activation="ETD")
    targets = [MzmlTarget(PARENT)] + frags
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    nt = len(targets)
    times = [0.0, 30.0, 60.0]
    data_id = np.array([d for _ in times for d in range(nt)])
    time = np.array([t for t in times for _ in range(nt)])
    n = len(data_id)
    ids = np.array([f"p:S/x/{d}/{t:g}" for d, t in zip(data_id, time, strict=True)])
    role = np.where(time == 0, "undeut", "").astype("<U8")
    means1 = np.full(n, 1.0)
    shares = np.array([[0.7, 0.3]] * n)
    positions = np.array([[0.5, 4.0]] * n)
    c4 = next(d for d, t in enumerate(targets) if dict(t.entry.extra).get("fragment") == "c:4")
    positions[(data_id == c4) & (time == 30.0)] = np.nan  # no K = 2 fit for this c:4 spectrum
    fit = _Fit(means1, data_id, np.where(time == 0, np.nan, time), ids, role=role)
    fit.fits[2] = SimpleNamespace(A=shares, means=positions)

    class Boot:
        def __init__(self, k):
            self.k = k
            self.mean_se = np.full((n, 2), 0.01 * k)
            self.average_se = np.full(n, 0.07)

        def covers(self, i):
            return True

    boots = {1: Boot(1), 2: Boot(2)}
    results = SimpleNamespace(
        settings=SimpleNamespace(spectra_source=source, picker=PickerConfig(nterm_subtract=1)),
        fit=fit, review=None, quality=None, bootstrap_for=lambda i, k: boots[k],
        binned=SimpleNamespace(spectrum_id=ids, sample=np.full(n, "S"), rep=np.ones(n, int),
                               charge=np.array([targets[d].entry.charge for d in data_id])))
    assert k2_average(results, 1 + nt) == (pytest.approx(0.7 * 0.5 + 0.3 * 4.0), 0.07)
    key = ("", "S", PARENT.peptide, "", 11, 18)
    averages = {(*key, 30.0): 2, (*key, 60.0): 3}
    u0, u = fragment_uptake(results), fragment_uptake(results, averages=averages)
    assert (u0.average_K == 1).all() and np.allclose(u0.mean, 1.0)
    at30 = u.time == 30.0
    no_k2 = at30 & (u.data_id == c4)
    switched = at30 & ~no_k2
    assert (u.average_K[switched] == 2).all() and np.allclose(u.mean[switched], 1.55)
    assert np.allclose(u.mean_se[switched], 0.07)
    assert (u.average_K[~switched] == 1).all() and np.allclose(u.mean[~switched], 1.0)
    assert np.allclose(u.mean_se[~switched], 0.01)
    assert "average_K" in u.columns() and u.select(switched).average_K.tolist() == [2] * int(
        switched.sum())
    assert sorted(fragment_k2_spectra(results, averages)) == sorted(u.spectrum_id[switched])
    assert fragment_k2_spectra(results, None) == []
    p0, p = parent_uptake(results), parent_uptake(results, averages)
    assert np.allclose(p0.mean, 1.0)
    assert p.mean[p.time == 30.0].tolist() == [pytest.approx(1.55)]
    assert np.allclose(p.mean[p.time != 30.0], 1.0)


def test_closure_of_complementary_ions():
    """c_k + z_(n-k) and a_k + x_(n-k) hold the precursor's amides between them: the synthetic
    ladder closes exactly, and a fragment fitted 0.4 D too high is flagged."""
    u = synthetic(conditions=("gentle", "harsh"))
    tr = closure_trace(u, "c:4", "z:4", precursor_charge=1, condition="gentle")
    assert len(tr) == len(TIMES) and np.allclose(tr.mean, 0.0, atol=1e-12)
    assert np.allclose(tr.mean_se, np.sqrt(3) * 0.01)
    # the default precursor is the unreacted one (charge 3), which this table does not have
    assert len(closure_trace(u, "c:4", "z:4", condition="gentle")) == 0
    off = u.select(np.ones(len(u), dtype=bool))
    off.mean[(off.fragment == "z:3") & (off.condition == "harsh")] += 0.4
    table = closure_table(off, "c", "z", precursor_charge=1, min_time=10.0)
    pairs = {(c, k) for c, k in zip(table.condition, table.k, strict=True)}
    assert pairs == {(c, k) for c in ("gentle", "harsh") for k in (1, 2, 4, 5, 6, 7)}
    flagged = {(c, int(k)) for c, k, f in zip(table.condition, table.k, table.flagged,
                                              strict=True) if f}
    assert flagged == {("harsh", 5)}  # c5 + z3
    assert np.all(table.n == np.sum(TIMES >= 10.0))
    worst = table.median[table.flagged][0]
    assert worst == pytest.approx(0.4) and table.spread[table.flagged][0] == pytest.approx(0.0)
    ax = synthetic(labels=("M:8", "a:3", "x:5", "b:5", "y:3"))
    assert np.allclose(closure_trace(ax, "a:3", "x:5", precursor_charge=1).mean, 0.0)
    assert np.allclose(closure_trace(ax, "b:5", "y:3", precursor_charge=1).mean, 0.0)
    for bad in [("c:4", "y:4"), ("z:4", "c:4"), ("c:3", "z:4")]:
        with pytest.raises(ValueError):
            closure_trace(u, *bad)


def test_closure_against_the_parents_ms1_spectra():
    """Where the run read the parent's MS1 spectra (parent_uptake), the closure is measured
    against them: a precursor ion that reads another species (here 3 D too heavy) fails the test
    against M and passes against MS1; the table and the figure say which reference they used."""
    from hxex.analysis import ParentUptake, closure_reference
    from hxex.report import closure_figure

    u = synthetic()
    m = u.where(fragment="M:8")
    parents = ParentUptake(run=u.run[m], sample=u.sample[m], parent=u.parent[m],
                           parent_charge=u.parent_charge[m], rep=u.rep[m], time=u.time[m],
                           mean=u.mean[m].copy(), mean_se=u.mean_se[m])
    bad = u.select(np.ones(len(u), dtype=bool))
    bad.mean[m] += 3.0
    against_m = closure_table(bad, "c", "z", precursor_charge=1)
    assert set(against_m.reference) == {"M"} and against_m.flagged.all()
    against_ms1 = closure_table(bad, "c", "z", parents=parents)
    assert set(against_ms1.reference) == {"MS1"} and not against_ms1.flagged.any()
    assert np.allclose(against_ms1.median, 0.0, atol=1e-12)
    assert closure_reference(bad) == "M" and closure_reference(bad, parents) == "MS1"
    # another parent charge, or none: M
    other = dataclasses.replace(parents, parent_charge=parents.parent_charge + 1)
    assert set(closure_table(bad, "c", "z", precursor_charge=1, parents=other).reference) == {"M"}
    fig = closure_figure(bad, "c", "z", parents=parents)
    assert "MS1_z3" in fig.axes[0].get_ylabel()
    fig = closure_figure(bad, "c", "z", precursor_charge=1)
    assert "M_z1" in fig.axes[0].get_ylabel()


def test_parent_uptake_and_the_precursor_offset():
    """parent_uptake: the MS1 spectra of the fragments' parents (not of other peptides, not the
    fully deuterated control); precursor_offsets: the unreacted precursor ion minus its parent's
    MS1 spectrum in the same file, which flags precursor_off beyond max_precursor_offset."""
    from hxex.analysis import parent_uptake
    from hxex.io.mzml import MzmlTarget
    from hxex.quality import QualityConfig, precursor_offsets

    other = PeptideEntry("f", "S", "AKLMR", "30-34", 30, 34, 2)
    frags = fragment_targets(PARENT, "M:8:3 c:4:1", activation="ETD")  # unreacted M, one c
    targets = [MzmlTarget(PARENT), MzmlTarget(other)] + frags
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    # two files: a labelled one (M agrees with MS1) and one where M reads 2.5 D too heavy
    rows = [(d, f) for f in ("a.raw", "b.raw") for d in range(len(targets))]
    data_id = np.array([d for d, _ in rows])
    means = np.array([{0: 4.0, 1: 2.0, 2: 4.1, 3: 1.0}[d] + (2.5 if (f, d) == ("b.raw", 2)
                                                             else 0.0) for d, f in rows])
    ids = np.array([f"p:S/{f}/{d}/scans1-9" for d, f in rows])
    labels = np.array([f"{f} scans1-9" for _, f in rows])
    role = np.array(["" if f == "a.raw" else "fulldeut" for _, f in rows], dtype="<U8")
    fit = _Fit(means, data_id, np.where(role == "", 60.0, np.nan), ids, role=role)
    off = precursor_offsets(fit, source, labels)
    assert np.isfinite(off).sum() == 2  # the two M spectra only
    assert off[(data_id == 2) & (labels == "a.raw scans1-9")][0] == pytest.approx(0.1)
    assert off[(data_id == 2) & (labels == "b.raw scans1-9")][0] == pytest.approx(2.6)
    assert QualityConfig().max_precursor_offset == 1.0
    with pytest.raises(ValueError, match="max_precursor_offset"):
        QualityConfig(max_precursor_offset=0)
    assert np.isnan(precursor_offsets(fit, {"reader": "hxexpress"}, labels)).all()
    n = len(rows)
    results = SimpleNamespace(
        settings=SimpleNamespace(spectra_source=source), fit=fit, review=None,
        binned=SimpleNamespace(spectrum_id=ids, sample=np.full(n, "S"), rep=np.ones(n, int)),
        bootstrap_for=lambda i, k: None)
    p = parent_uptake(results)
    assert len(p) == 1 and p.parent[0] == PARENT.peptide and p.mean[0] == 4.0  # not the FD file
    assert p.lookup(PARENT.peptide, 3) == {("", "S", 3, 1, 60.0): (4.0, pytest.approx(np.nan,
                                                                                      nan_ok=True))}


def test_flagged_fragment_spectra_are_left_out_of_the_fragment_analysis(tmp_path):
    """[analysis.fragments] leave_out_flags (default below_noise, poor_envelope, mz_shift,
    overlapping_ion; owner, 2026-11-17): a fragment spectrum carrying one of them leaves every
    fragment output, listed with its flags in fragment_left_out.csv; the precursor's own ion
    and a spectrum the review accepted stay; [] keeps them all."""
    from hxex.analysis import (
        FRAGMENT_LEAVE_OUT_FLAGS,
        AnalysisConfig,
        FragmentAnalysis,
        fragment_left_out,
        fragment_uptake_with_left_out,
    )
    from hxex.report import write_analysis

    run = stub_run()
    u0 = fragment_uptake(run)
    by_id = {str(s): i for i, s in enumerate(run.fit.spectrum_id)}
    rows = lambda mask: np.array([by_id[str(s)] for s in u0.spectrum_id[mask]])  # noqa: E731
    m = len(run.fit.spectrum_id)
    below, envelope, other = np.zeros(m, bool), np.zeros(m, bool), np.zeros(m, bool)
    below[rows(u0.where(fragment="c:5", condition="gentle"))] = True
    c6 = rows(u0.where(fragment="c:6", condition="gentle"))
    envelope[c6] = True  # c:6 gentle: poor_envelope, but one spectrum accepted
    below[c6[0]] = True
    envelope[rows(u0.where(fragment="M:8"))] = True  # the precursor's own ion stays
    other[rows(u0.where(fragment="z:2"))] = True  # a flag not named: kept
    run.quality = SimpleNamespace(below_noise=below, poor_envelope=envelope,
                                  mz_shift=np.zeros(m, bool), overlapping_ion=np.zeros(m, bool),
                                  poor_fit=other, flagged=below | envelope | other)
    status = np.full(m, "unreviewed", dtype=object)
    status[c6[1]] = "accepted"
    run.review = SimpleNamespace(status_of=lambda fit: status)
    accepted = str(run.fit.spectrum_id[c6[1]])

    u = fragment_uptake(run, leave_out_flags=FRAGMENT_LEAVE_OUT_FLAGS)
    assert not u.where(fragment="c:5", condition="gentle").any()
    assert u.spectrum_id[u.where(fragment="c:6", condition="gentle")].tolist() == [accepted]
    assert u.where(fragment="M:8").sum() == u0.where(fragment="M:8").sum()
    assert u.where(fragment="z:2").sum() == u0.where(fragment="z:2").sum()
    assert len(fragment_uptake(run, leave_out_flags=())) == len(u0)
    full, why = fragment_uptake_with_left_out(run, leave_out_flags=FRAGMENT_LEAVE_OUT_FLAGS)
    assert len(full) == len(u0)
    reasons = dict(zip(full.spectrum_id.tolist(), why.tolist(), strict=True))
    assert reasons[str(run.fit.spectrum_id[c6[0]])] == "below_noise;poor_envelope"
    assert reasons[accepted] == ""
    left = fragment_left_out(run, leave_out_flags=FRAGMENT_LEAVE_OUT_FLAGS)
    n_c5 = int(u0.where(fragment="c:5", condition="gentle").sum())
    assert len(left["reason"]) == n_c5 + len(c6) - 1
    assert set(left["fragment"].tolist()) == {"c:5", "c:6"}
    assert fragment_left_out(run, leave_out_flags=())["reason"].tolist() == []
    # the window's "left out" column says why (the same rule: not M, not the accepted one)
    from hxex.analysis import fragment_flag_reasons, left_out_reasons
    from hxex.analysis.species import FRAGMENT_FLAG_REASON

    hits = fragment_flag_reasons(run, FRAGMENT_LEAVE_OUT_FLAGS)
    assert hits[c6[0]] == "below_noise;poor_envelope" and hits[c6[1]] == ""
    assert not hits[rows(u0.where(fragment="M:8"))].any()
    run.fit.role = np.full(m, "", dtype=object)
    run.review_status = status
    reasons = left_out_reasons(run, AnalysisConfig(filters=None))
    assert reasons[c6[0]] == f"{FRAGMENT_FLAG_REASON} (below_noise;poor_envelope)"
    assert sum(r.startswith(FRAGMENT_FLAG_REASON) for r in reasons) == len(left["reason"])
    assert not any(left_out_reasons(run, AnalysisConfig(
        filters=None, fragments=FragmentAnalysis(leave_out_flags=[]))))
    from hxex import flags as hxex_flags

    assert hxex_flags.entry(reasons[c6[0]]).name == FRAGMENT_FLAG_REASON

    assert FragmentAnalysis().leave_out_flags == FRAGMENT_LEAVE_OUT_FLAGS
    written = write_analysis(run, AnalysisConfig(format="png", fragments=FragmentAnalysis()),
                             tmp_path / "default")
    names = {p.name for p in written}
    assert "fragment_left_out.csv" in names
    import csv

    with open(tmp_path / "default" / "fragment_left_out.csv", encoding="utf-8") as f:
        table = list(csv.DictReader(f))
    assert len(table) == len(left["reason"]) and "reason" in table[0]
    off = write_analysis(run, AnalysisConfig(format="png",
                                             fragments=FragmentAnalysis(leave_out_flags=[])),
                         tmp_path / "off")
    assert "fragment_left_out.csv" not in {p.name for p in off}


def stub_run(conditions=("gentle", "harsh"), parent=None,
             spec="M c:1,2,4,5,6,7:1 z:1,2,3,4,6,7:1"):
    """A fitted fragment run (the objects fragment_uptake reads) whose fragments are the sums of
    their residues' decays, every fragment of one condition from the same scans."""
    from hxex.analysis import fragment_uptake as _  # noqa: F401 (the reader under test)

    targets = []
    for cond in conditions:
        targets += fragment_targets(parent or PARENT, spec, activation="ETD", label=cond)
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    data_id, time, means, ids, charge = [], [], [], [], []
    for i, t in enumerate(targets):
        label = t.entry.extra["fragment"]
        held = fragment_amides(PARENT, label)
        for x in TIMES:
            data_id.append(i)
            time.append(x)
            means.append(sum(residue_d(x, r) for r in held))
            ids.append(f"p:S/f/{i}/{x:.4f}")
            charge.append(t.entry.charge)
    n = len(time)
    ids = np.array(ids)
    return SimpleNamespace(
        settings=SimpleNamespace(spectra_source=source, picker=PickerConfig(nterm_subtract=1)),
        fit=_Fit(np.array(means), np.array(data_id), np.array(time), ids),
        binned=SimpleNamespace(spectrum_id=ids, sample=np.full(n, "S"), rep=np.ones(n, int),
                               charge=np.array(charge)),
        review=None, quality=None, bootstrap_for=lambda i, k: None)


def test_ladder_rates_recover_each_residue():
    from hxex.analysis import ladder_rates

    u = fragment_uptake(stub_run())
    rates = ladder_rates(u, min_time=10.0)
    assert set(rates.ion_type) == {"c", "z"} and set(rates.condition) == {"gentle", "harsh"}
    c = rates.where(ion_type="c", condition="gentle")
    assert rates.residue[c].tolist() == [12, 13, 15, 16, 17, 18]  # c1 alone is residue 12
    assert rates.smaller[c][0] == "" and rates.aa[c].tolist() == list("SHLVFK")
    for r, k, ok in zip(rates.residue, rates.rate, rates.resolved, strict=True):
        assert ok and k == pytest.approx(RATES[r], rel=1e-3)
    assert len(ladder_rates(u, ion_types=["z"], charges=(2,))) == 0
    assert rates.kint is None and "kint" not in rates.columns()
    # with the kinetics' solvent: the residue's intrinsic rate (from the parent) and kint / rate
    from hxex.kint import ExchangeConditions, intrinsic_rates

    cond = ExchangeConditions(7.0, 20.0, 0.05)
    with_k = ladder_rates(u, min_time=10.0, conditions=cond)
    parent = str(with_k.parent[0])
    ref = intrinsic_rates(parent, cond, start=int(with_k.parent_start[0]))
    assert np.allclose(with_k.kint, ref.rate[ref.at(with_k.residue)])
    assert np.allclose(with_k.protection, with_k.kint / with_k.rate)
    assert np.allclose(with_k.rate, rates.rate)
    assert "protection" in with_k.columns()
    # per sample: a sample without conditions gets NaN
    other = ladder_rates(u, min_time=10.0, conditions={"other": cond})
    assert np.all(np.isnan(other.kint))
    assert np.allclose(ladder_rates(u, min_time=10.0, conditions={"S": cond}).kint,
                       with_k.kint)


def test_fragment_analysis_settings():
    from hxex.analysis import AnalysisConfig, FragmentAnalysis

    cfg = AnalysisConfig.from_dict({"fragments": {"min_time": 20.0, "labels": {"gentle": "G"},
                                                  "ion_types": ["c-1"]}})
    assert cfg.fragments == FragmentAnalysis(ion_types=("c-1",), min_time=20.0,
                                             labels={"gentle": "G"})
    assert AnalysisConfig.from_dict(cfg.to_dict()) == cfg
    assert AnalysisConfig.from_dict({"fragments": False}).fragments is None
    assert AnalysisConfig().fragments == FragmentAnalysis()
    import tomllib
    from pathlib import Path

    from hxex.config import _analysis_from

    toml = tomllib.loads('[analysis.fragments]\ncharges = [1, 2]\nmin_time = 20.0\n'
                        '[analysis.fragments.labels]\ngentle = "G"\n')
    parsed = _analysis_from(toml["analysis"], Path("."))
    assert parsed.fragments.charges == (1, 2) and parsed.fragments.labels == {"gentle": "G"}
    assert parsed.fragments.exchange is None
    from hxex.kint import ExchangeConditions

    toml = tomllib.loads('[analysis.fragments.exchange]\nph_read = 2.5\ntemperature = 0.0\n'
                        'd2o_fraction = 0.05\n[analysis.fragments.exchange.factors]\n'
                        'pS = [-0.9, -0.12, 0.69, 0.6]\n')
    parsed = _analysis_from(toml["analysis"], Path("."))
    assert parsed.fragments.exchange == ExchangeConditions(
        2.5, 0.0, 0.05, factors={"pS": (-0.9, -0.12, 0.69, 0.6)})
    assert not parsed.fragments.kint  # conditions alone compute nothing: kint is opt-in
    assert AnalysisConfig.from_dict(parsed.to_dict()) == parsed
    toml = tomllib.loads('[analysis.fragments]\nkint = true\n'
                        '[analysis.fragments.exchange.S]\nph_read = 2.8\ntemperature = 20\n'
                        'd2o_fraction = 0.05\ninitial_fraction = 0.9\n')
    parsed = _analysis_from(toml["analysis"], Path("."))
    assert parsed.fragments.kint and parsed.fragments.exchange == {
        "S": ExchangeConditions(2.8, 20.0, 0.05, initial_fraction=0.9)}
    assert AnalysisConfig.from_dict(parsed.to_dict()) == parsed
    with pytest.raises(ValueError, match="kint needs"):
        FragmentAnalysis(kint=True)
    from hxex.analysis import FRAGMENT_LEAVE_OUT_FLAGS

    assert FragmentAnalysis().leave_out_flags == FRAGMENT_LEAVE_OUT_FLAGS
    toml = tomllib.loads('[analysis.fragments]\nleave_out_flags = []\n')
    parsed = _analysis_from(toml["analysis"], Path("."))
    assert parsed.fragments.leave_out_flags == ()
    assert AnalysisConfig.from_dict(parsed.to_dict()) == parsed
    assert FragmentAnalysis(leave_out_flags=["poor_fit", "poor_fit"]).leave_out_flags == (
        "poor_fit",)
    with pytest.raises(ValueError, match="not a quality flag"):
        FragmentAnalysis(leave_out_flags=["noisy"])
    for bad in ({"ion_types": ["M"]}, {"charges": [0]}, {"tolerance": 0}, {"bogus": 1}):
        with pytest.raises(ValueError):
            FragmentAnalysis.from_dict(bad)


def test_write_analysis_of_a_fragment_run(tmp_path):
    from hxex.analysis import AnalysisConfig, FragmentAnalysis
    from hxex.report import closure_figure, residue_rates_figure, write_analysis

    run = stub_run()
    cfg = AnalysisConfig(format="png", page_size=(16, 40),  # a ladder a page
                         fragments=FragmentAnalysis(min_time=10.0, labels={"gentle": "G"},
                                                    fit_rates=True))
    written = write_analysis(run, cfg, tmp_path)
    names = sorted(p.name for p in written)
    assert names == sorted([
        "fragment_uptake.csv", "ladder_rates.csv", "ladder_residues.csv", "closure.csv",
        "fragment_coverage.csv", "fragment_coverage_S_11-18_z3.png",
        "ladder_S_11-18_z3_c_z1.png", "ladder_S_11-18_z3_z_z1.png",
        "closure_S_11-18_z3_c+z.png", "residue_rates_S_11-18_z3.png",
        *(f"fragments_S_11-18_z3_{c}_{ion}_z1.png" for c in ("gentle", "harsh")
          for ion in ("c", "z")),
        "analysis_settings_used.toml"])  # the stub has no run settings to copy
    assert all(p.stat().st_size > 0 for p in written)
    # without the fragment outputs a fragment-only run has nothing else to write
    assert write_analysis(run, AnalysisConfig(fragments=None), tmp_path / "none") == []

    u = fragment_uptake(run)
    fig = closure_figure(u, "c", "z", precursor_charge=None, tolerance=0.1, min_time=10.0)
    assert [ax.get_title() for ax in fig.axes] == ["S 11-18 (Z3)  gentle", "S 11-18 (Z3)  harsh"]
    # the stub's precursor ion is read at charge 1, so give it as the precursor's charge
    fig = closure_figure(u, "c", "z", precursor_charge=1)
    pts = fig.axes[0].collections
    assert pts and np.allclose(np.concatenate([c.get_offsets()[:, 1] for c in pts]), 0.0)
    from hxex.analysis import ladder_rates

    rates = ladder_rates(u, min_time=10.0)
    fig = residue_rates_figure(rates, labels={"gentle": "G"})
    top, bottom = fig.axes
    assert [t.get_text() for t in top.get_legend().get_texts()] == [
        "G c z1", "G z z1", "harsh c z1", "harsh z z1"]
    assert bottom.get_xticklabels()[1].get_text() == "S12"
    with pytest.raises(ValueError, match="no c and y"):
        closure_figure(u, "c", "y")
    # the data tab of each (owner, 2026-11-23): the rates' rows of ladder_rates.csv, the
    # closure's points by split, the ladder's points by step and its fits
    from hxex.gui.figures import figure_rows

    columns, rows = figure_rows(fig)
    assert len(rows) == len(rates.rate) and {"residue", "rate", "amplitude"} <= set(columns)
    columns, rows = figure_rows(closure_figure(u, "c", "z", precursor_charge=1))
    assert rows and {"split", "condition", "time", "mean"} <= set(columns)
    columns, rows = figure_rows(ladder_kinetics_figure(u, "c", min_time=10.0))
    assert {"step", "trace", "time", "mean", "rate", "amplitude"} <= set(columns)
    assert any(r["step"] == "precursor" for r in rows)
    assert any(str(r.get("trace", "")).startswith("Δ") and "rate" in r for r in rows)


def test_every_fragment_charge_is_analysed_unless_some_are_listed(tmp_path):
    """[analysis.fragments] charges unset analyses every fragment charge read (it was 1+ only,
    which left the other charges out without a word); listed charges are used as given."""
    from hxex.analysis import AnalysisConfig, FragmentAnalysis, ladder_rates
    from hxex.report import write_analysis

    run = stub_run(conditions=("gentle",), spec="M c:1,2,4,5,6,7:1,2 z:1,2,3,4,6,7:1")
    assert FragmentAnalysis().charges == ()
    u = fragment_uptake(run)
    assert set(ladder_rates(u, min_time=10.0).charge.tolist()) == {1, 2}
    assert set(ladder_rates(u, charges=(1,), min_time=10.0).charge.tolist()) == {1}

    def written(**settings):
        cfg = AnalysisConfig(format="png", page_size=(16, 40),
                             fragments=FragmentAnalysis(min_time=10.0, **settings))
        folder = tmp_path / ("listed" if settings else "every")  # names legal on Windows
        return {p.name for p in write_analysis(run, cfg, folder)}

    every = written()
    assert {"ladder_S_11-18_z3_c_z1.png", "ladder_S_11-18_z3_c_z2.png",
            "ladder_S_11-18_z3_z_z1.png", "fragments_S_11-18_z3_gentle_c_z1.png",
            "fragments_S_11-18_z3_gentle_c_z2.png"} <= every
    assert "ladder_S_11-18_z3_z_z2.png" not in every  # no z ion read at 2+
    listed = written(charges=(1,))
    assert not any(n.endswith("_z2.png") for n in listed)
    assert listed < every


def test_intrinsic_rates_in_the_fragment_outputs(tmp_path):
    from hxex.analysis import AnalysisConfig, FragmentAnalysis, ladder_rates
    from hxex.kint import ExchangeConditions, intrinsic_rates
    from hxex.report import ladder_kinetics_figure, residue_rates_figure, write_analysis

    run = stub_run()
    cond = ExchangeConditions(2.8, 20.0, 0.05, initial_fraction=0.9)
    cfg = AnalysisConfig(format="png", page_size=(16, 40), fragments=FragmentAnalysis(
        min_time=10.0, kint=True, exchange={"S": cond}, fit_rates=True))
    written = write_analysis(run, cfg, tmp_path)
    header = (tmp_path / "ladder_rates.csv").read_text().splitlines()[0]
    assert header.endswith("kint,protection,log10_protection,log10_protection_se,merged")
    assert len(written) == 15  # 5 tables, 9 figures (4 of them traces), the settings
    # without the opt-in the same conditions change nothing
    off = AnalysisConfig(format="png", fragments=FragmentAnalysis(
        min_time=10.0, exchange={"S": cond}, fit_rates=True))
    write_analysis(run, off, tmp_path / "off")
    assert "kint" not in (tmp_path / "off" / "ladder_rates.csv").read_text().splitlines()[0]

    u = fragment_uptake(run)
    rates = ladder_rates(u, min_time=10.0, conditions=cond)
    fig = residue_rates_figure(rates)
    assert len(fig.axes) == 3 and fig.axes[2].get_ylabel() == "protection factor"
    kint = intrinsic_rates(str(u.parent[0]), cond, start=int(u.parent_start[0]))
    fig = ladder_kinetics_figure(u, "c", kint=kint)
    dashed = [line for ax in fig.axes for line in ax.get_lines() if line.get_linestyle() == "--"
              and line.get_label().startswith("intrinsic")]
    labels = [line.get_label() for line in dashed]
    assert "intrinsic, all amides" in labels and sum("k = " in x for x in labels) >= 5
    # without a starting fraction there is no curve
    bare = intrinsic_rates(str(u.parent[0]), ExchangeConditions(2.8, 20.0, 0.05),
                           start=int(u.parent_start[0]))
    fig = ladder_kinetics_figure(u, "c", kint=bare)
    assert not [line for ax in fig.axes for line in ax.get_lines()
                if line.get_label().startswith("intrinsic")]


def test_decay_fit_in_a_late_window_and_protection_only_when_resolved():
    from hxex.analysis import Trace, ladder_rates
    from hxex.kint import ExchangeConditions

    t = np.linspace(2000.0, 3000.0, 60)
    f = fit_decay(Trace(t, 0.7 * np.exp(-0.0012 * t) + 0.1, t * 0))
    assert f.ok and f.resolved and f.rate == pytest.approx(0.0012, rel=1e-4)
    assert f.amplitude == pytest.approx(0.7, rel=1e-3) and f.offset == pytest.approx(0.1, abs=1e-4)
    np.testing.assert_allclose(f.curve(t), 0.7 * np.exp(-0.0012 * t) + 0.1, atol=1e-6)
    # fitted late, a fast residue's decay is over before the first point: no protection factor
    u = fragment_uptake(stub_run(conditions=("gentle",)))
    late = ladder_rates(u, min_time=100.0, conditions=ExchangeConditions(7.0, 20.0, 0.05))
    assert (~late.resolved).any() and late.resolved.any()
    assert late.residue[~late.resolved].min() == 12
    assert np.isnan(late.protection[~late.resolved]).all()
    ok = late.resolved
    np.testing.assert_allclose(late.protection[ok], late.kint[ok] / late.rate[ok])


def test_fragment_outputs_say_why_they_are_missing(caplog):
    import logging

    from hxex.analysis import FragmentAnalysis
    from hxex.report.fragments import fragment_outputs

    run = stub_run(conditions=("gentle",))
    cfg = FragmentAnalysis(min_time=10.0, fit_rates=True)
    assert fragment_outputs(run, cfg)[0].keys() == {"fragment_uptake", "fragment_coverage",
                                                     "ladder_rates", "ladder_residues",
                                                     "closure"}
    no_source = SimpleNamespace(**{**vars(run), "settings": SimpleNamespace(
        spectra_source=None, picker=run.settings.picker)})
    assert fragment_outputs(no_source, cfg) == ({}, [])
    no_k1 = SimpleNamespace(**{**vars(run), "fit": SimpleNamespace(**{**vars(run.fit),
                                                                       "fits": {}})})
    with caplog.at_level(logging.WARNING, logger="hxex.report.fragments"):
        assert fragment_outputs(no_k1, cfg) == ({}, [])
    assert "needs the K = 1 fits" in caplog.text
    # a folder-format run in a RunSet has no fragments and is skipped, not an error
    from hxex.analysis import RunSet

    folder = SimpleNamespace(**{**vars(run), "settings": SimpleNamespace(
        spectra_source={"reader": "specexport"}, picker=run.settings.picker)})
    both = RunSet({"ms1": folder, "frag": run})
    assert set(fragment_uptake(both).run) == {"frag"}
    assert fragment_outputs(both, cfg)[0].keys() == {"fragment_uptake", "fragment_coverage",
                                                      "ladder_rates", "ladder_residues",
                                                      "closure"}
    assert fragment_outputs(RunSet({"ms1": folder}), cfg) == ({}, [])
    # once there are fragment series, any other error is raised, not swallowed
    other = stub_run(conditions=("gentle",))
    other.settings.picker = PickerConfig(nterm_subtract=2)
    with pytest.raises(ValueError, match="count fragment amides differently"):
        fragment_outputs(RunSet({"a": run, "b": other}), cfg)
    # the closure warning fires for a single run as well as for several
    from hxex.io.mzml import mzml_series_targets

    off = stub_run(conditions=("gentle",))
    targets = mzml_series_targets(off.settings.spectra_source)
    z3 = [i for i, d in enumerate(off.fit.data_id)
          if targets[int(d)].entry.extra["fragment"] == "z:3"]
    off.fit.fits[1].means[z3, 0] += 0.4
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="hxex.report.fragments"):
        fragment_outputs(off, cfg)
    assert "miss the precursor by more than" in caplog.text


def test_fragment_outputs_of_several_runs(tmp_path):
    """Runs of one sample (two activations, say) side by side, never pooled; unmerged runs
    each on their own."""
    from hxex.analysis import AnalysisConfig, FragmentAnalysis, RunSet, ladder_rates
    from hxex.report import residue_rates_figure, write_analysis

    runs = {"etd": stub_run(conditions=("gentle",)), "ethcd": stub_run(conditions=("gentle",))}
    # EThcD of the 2+ precursor: its own figures, but one residue-rate figure for both
    runs_z = {**runs, "ethcd": stub_run(conditions=("gentle",),
                                        parent=dataclasses.replace(PARENT, charge=2))}
    merged = RunSet(runs, merge={"etd:S": "S", "ethcd:S": "S"})
    u = fragment_uptake(merged)
    # the rows keep their run; the merged sample is one state (state_run ''), the condition
    # stays as recorded and the figures name it run:condition where both runs have it
    assert set(u.sample) == {"S"} and set(u.condition) == {"gentle"} and u.merged.all()
    assert set(u.run) == {"etd", "ethcd"} and len(u) == 2 * len(fragment_uptake(runs["etd"]))
    assert u.states() == [("", "S")]
    assert u.select(u.where(run="etd")).run.tolist() == ["etd"] * (len(u) // 2)
    rates = ladder_rates(u, min_time=10.0)
    single = ladder_rates(fragment_uptake(runs["etd"]), min_time=10.0)
    assert len(rates) == 2 * len(single)
    assert np.array_equal(rates.n[rates.where(run="etd")], single.n)  # not pooled
    fig = residue_rates_figure(rates)
    assert [t.get_text() for t in fig.axes[0].get_legend().get_texts()] == [
        "etd:gentle c z1", "etd:gentle z z1", "ethcd:gentle c z1", "ethcd:gentle z z1"]

    # a run's own labels under its name; a plain label is prefixed by the run where needed
    named = FragmentAnalysis(labels={"gentle": "G", "etd": {"gentle": "ETD G"}})
    fig = residue_rates_figure(rates, labels=named.labels)
    assert [t.get_text() for t in fig.axes[0].get_legend().get_texts()] == [
        "ETD G c z1", "ETD G z z1", "ethcd:G c z1", "ethcd:G z z1"]
    with pytest.raises(ValueError, match="'uvpd' is not a run"):
        AnalysisConfig(runs={"etd": "a"}, fragments=FragmentAnalysis(
            labels={"uvpd": {"gentle": "U"}}))

    cfg = AnalysisConfig(format="png", page_size=(16, 40),  # a ladder a page
                         fragments=FragmentAnalysis(min_time=10.0, fit_rates=True))
    written = write_analysis(merged, cfg, tmp_path / "merged")
    assert sorted(p.name for p in written) == sorted([
        "fragment_uptake.csv", "ladder_rates.csv", "ladder_residues.csv", "closure.csv",
        "fragment_coverage.csv", "fragment_coverage_S_11-18_z3.png",
        "ladder_S_11-18_z3_c_z1.png", "ladder_S_11-18_z3_z_z1.png",
        "closure_S_11-18_z3_c+z.png", "residue_rates_S_11-18_z3.png",
        # a merged sample's traces: one figure per run and condition, named by both
        *(f"fragments_S_11-18_z3_{r}_gentle_{ion}_z1.png" for r in ("etd", "ethcd")
          for ion in ("c", "z")),
        "analysis_settings_used.toml"])  # the stub has no run settings to copy
    for name in ("fragment_uptake", "fragment_coverage", "ladder_rates", "ladder_residues",
                 "closure"):
        head = (tmp_path / "merged" / f"{name}.csv").read_text().splitlines()[0]
        assert head.startswith("run,sample,"), head

    # unmerged: a state per run (shown as run:sample), the conditions as they are, figures
    # per run
    plain = fragment_uptake(RunSet(runs))
    assert set(plain.sample) == {"S"} and set(plain.condition) == {"gentle"}
    assert plain.states() == [("etd", "S"), ("ethcd", "S")] and not plain.merged.any()
    names = {p.name for p in write_analysis(RunSet(runs), cfg, tmp_path / "plain")}
    assert {"residue_rates_etd_S_11-18_z3.png", "residue_rates_ethcd_S_11-18_z3.png"} <= names

    both = RunSet(runs_z, merge={"etd:S": "S", "ethcd:S": "S"})
    names = {p.name for p in write_analysis(both, cfg, tmp_path / "charges")}
    assert {"ladder_S_11-18_z2_c_z1.png", "ladder_S_11-18_z3_c_z1.png",
            "residue_rates_S_11-18.png"} <= names
    assert not any(n.startswith("residue_rates_S_11-18_z") for n in names)
    fig = residue_rates_figure(ladder_rates(fragment_uptake(both), min_time=10.0))
    assert [t.get_text() for t in fig.axes[0].get_legend().get_texts()] == [
        "etd:gentle Z3 c z1", "etd:gentle Z3 z z1", "ethcd:gentle Z2 c z1", "ethcd:gentle Z2 z z1"]
    assert "(Z2/3)" in fig.axes[0].get_title()

    # runs that count amides differently cannot be compared
    other = stub_run(conditions=("gentle",))
    other.settings.picker = PickerConfig(nterm_subtract=2)
    with pytest.raises(ValueError, match="count fragment amides differently"):
        fragment_uptake(RunSet({"a": runs["etd"], "b": other}))


def test_the_fragment_analysis_refuses_times_that_only_order_the_points(tmp_path):
    from hxex.analysis import AnalysisConfig, FragmentAnalysis
    from hxex.report import write_analysis

    run = stub_run()
    run.time_scale = "order"  # as hxex.report.Results.time_scale reads it from the bundle
    with pytest.raises(ValueError, match="only order the points"):
        write_analysis(run, AnalysisConfig(fragments=FragmentAnalysis()), tmp_path)


def test_ladder_protection_errors_and_precise_steps():
    from hxex.analysis import ladder_rates
    from hxex.kint import ExchangeConditions

    u = synthetic(noise=0.01, seed=1)
    cond = ExchangeConditions(7.0, 20.0, 0.05)
    rates = ladder_rates(u, min_time=10.0, conditions=cond)
    ok = np.isfinite(rates.protection)
    assert np.allclose(rates.log10_protection[ok], np.log10(rates.protection[ok]))
    assert np.allclose(rates.log10_protection_se[ok],
                       rates.rate_se[ok] / (rates.rate[ok] * np.log(10)))
    assert np.array_equal(rates.precise, rates.resolved & (rates.rate_se / rates.rate <= 0.5))
    assert rates.max_rate_error == 0.5
    strict = ladder_rates(u, min_time=10.0, max_rate_error=1e-9)
    assert not strict.precise.any() and "log10_protection" not in strict.columns()
    with pytest.raises(ValueError, match="max_rate_error"):
        ladder_rates(u, max_rate_error=0)
    # the fitted curve's error: about the scatter over the square root of the points, and
    # in a band around the curve in the ladder figure
    from hxex.analysis import difference_trace, fit_decay

    tr = difference_trace(u, "c:5", "c:4", condition="gentle", charge=1)
    f = fit_decay(tr, min_time=10.0)
    se = f.curve_se(tr.time)
    assert np.all(np.isfinite(se)) and 0.001 < float(np.median(se)) < 0.01
    assert np.all(np.isnan(dataclasses.replace(f, covariance=None).curve_se(tr.time)))
    from matplotlib.collections import PolyCollection

    from hxex.report import ladder_kinetics_figure

    fig = ladder_kinetics_figure(u, "c", min_time=10.0)
    assert any(isinstance(c, PolyCollection) for ax in fig.axes for c in ax.collections)
    # the amplitude's error, and error bars in every panel of the residue-rates figure
    from matplotlib.container import ErrorbarContainer

    from hxex.report import residue_rates_figure

    assert np.all(np.isfinite(rates.amplitude_se[rates.resolved]))
    assert np.all(rates.amplitude_se[rates.resolved] < 0.1)
    fig = residue_rates_figure(rates)
    assert all(any(isinstance(c, ErrorbarContainer) for c in ax.containers) for ax in fig.axes)


def test_ladder_residues_combine_the_two_ladders_within_a_condition():
    from hxex.analysis import ladder_rates, ladder_residues
    from hxex.kint import ExchangeConditions

    u = synthetic(conditions=("gentle", "harsh"), noise=0.005, seed=2)
    cond = ExchangeConditions(7.0, 20.0, 0.05)
    rates = ladder_rates(u, min_time=10.0, conditions=cond)
    res = ladder_residues(rates)
    # gentle and harsh are never pooled: one row per condition and residue
    for c in ("gentle", "harsh"):
        rows = res.where(condition=c)
        assert sorted(res.residue[rows].tolist()) == sorted(
            set(rates.residue[rates.where(condition=c) & rates.precise].tolist()))
    both = res.n == 2
    assert both.any() and (res.n_ion[both] == "c").all() and (res.c_ion[both] == "z").all()
    for r, k in zip(res.residue, res.rate, strict=True):
        assert k == pytest.approx(RATES[r], rel=0.1)
    assert set(res.agreement[both]) <= {"agree", "disagree"}
    assert (res.agreement[res.n == 1] == "single").all()
    one = res.where(residue=12)  # c1 alone: no z step names residue 12
    assert res.c_ion[one].tolist() == ["", ""]
    assert np.allclose(res.log10_protection, np.log10(res.kint) - res.log10_rate)
    # a disagreement between the ladders
    i, j = np.flatnonzero(rates.where(condition="gentle", residue=16) & rates.precise)[:2]
    fast = rates.rate.copy()
    fast[j] = rates.rate[i] * 10.0
    bad = ladder_residues(dataclasses.replace(rates, rate=fast, rate_se=fast * 0.05))
    row = bad.where(condition="gentle", residue=16)
    assert bad.agreement[row].tolist() == ["disagree"] and bad.misfit[row][0] > 10
    # fragment charges are not combined; two ion types of one terminus are alternatives
    z2 = dataclasses.replace(rates, charge=np.where(rates.ion_type == "z", 2, rates.charge))
    split = ladder_residues(z2)
    assert (split.n == 1).all() and set(split.charge) == {1, 2}
    variant = dataclasses.replace(rates, ion_type=np.where(
        (rates.ion_type == "c") & (rates.condition == "harsh"), "c-1", rates.ion_type),
        condition=np.full(len(rates), "gentle"))
    rows = ladder_residues(variant).where(residue=16)
    pairs = sorted(zip(ladder_residues(variant).n_ion[rows], ladder_residues(variant).c_ion[rows],
                       strict=True))
    assert pairs == [("c", "z"), ("c-1", "z")]
    # without conditions: no kint columns
    plain = ladder_residues(ladder_rates(u, min_time=10.0))
    assert "kint" not in plain.columns() and len(plain) == len(res)


def test_a_trace_point_takes_the_larger_of_bootstrap_and_replicate_errors():
    """Audit 2026-11-01 Analysis 35: replicates without bootstrap errors give the scatter;
    with errors, the larger of the mean bootstrap variance and the scatter (the peptides'
    rule)."""
    from hxex.analysis.fragments import _average

    t = np.array([10.0, 10.0, 10.0])
    scatter = _average(t, np.array([3.0, 5.0, 4.0]), np.full(3, np.nan))
    np.testing.assert_allclose(scatter.mean_se, [np.sqrt(1.0 / 3)])  # var 1 over 3
    small = _average(t[:2], np.array([3.0, 5.0]), np.array([0.1, 0.1]))
    np.testing.assert_allclose(small.mean_se, [np.sqrt(2.0 / 2)])  # the scatter wins
    large = _average(t[:2], np.array([3.0, 3.2]), np.array([1.0, 1.0]))
    np.testing.assert_allclose(large.mean_se, [np.sqrt(1.0 / 2)])  # the bootstrap wins
    one = _average(t[:1], np.array([3.0]), np.array([0.2]))
    np.testing.assert_allclose(one.mean_se, [0.2])


def test_ladder_rates_of_a_run_with_its_undeuterated_control_by_role():
    """The undeuterated control (role, no time) enters the traces at time 0; it once made a
    NaN time whose replicates averaged to an empty group (a division by zero)."""
    from hxex.analysis import ladder_rates

    run = stub_run(conditions=("gentle",))
    fit = run.fit
    first = np.flatnonzero(fit.time == TIMES[0])  # one spectrum per fragment: the control
    fit.time = fit.time.copy()
    fit.time[first] = np.nan
    fit.fits[1].means[first] = 0.0
    fit.role = np.where(np.isin(np.arange(len(fit)), first), "undeut", "")
    u = fragment_uptake(run)
    assert np.isfinite(u.time).all() and (u.time == 0).sum() == len(first)
    rates = ladder_rates(u, min_time=10.0)
    assert len(rates) and set(rates.ion_type) == {"c", "z"}


def test_the_ladder_rate_fits_are_opt_in(tmp_path, monkeypatch):
    """Owner, 2026-11-05: the rate fits take minutes on a large run and most figures do not
    need them, so ``[analysis.fragments] fit_rates`` is off by default: no decay is fitted, no
    rate tables or residue-rates figures, and the ladder figures carry no fitted curves."""
    from matplotlib.collections import PolyCollection

    import hxex.analysis.fragments as analysis_fragments
    import hxex.report.fragments as report_fragments
    from hxex.analysis import AnalysisConfig, FragmentAnalysis
    from hxex.report import write_analysis
    from hxex.report.fragments import fragment_outputs

    assert FragmentAnalysis().fit_rates is False
    assert FragmentAnalysis.from_dict({"fit_rates": True}).fit_rates is True
    assert FragmentAnalysis.from_dict(FragmentAnalysis(fit_rates=True).to_dict()).fit_rates
    with pytest.raises(ValueError, match="fit_rates must be true or false"):
        FragmentAnalysis(fit_rates="yes")

    def fitted(fig):
        """The fitted curves and bands of a ladder figure."""
        return [a for ax in fig.axes for a in [*ax.get_lines(), *ax.collections]
                if isinstance(a, PolyCollection) or "rate" in str(a.get_label())]

    run = stub_run()
    on = dict(fragment_outputs(run, FragmentAnalysis(min_time=10.0, fit_rates=True))[1])
    ladder = next(name for name in on if name.startswith("ladder_"))
    assert fitted(on[ladder]())

    def refuse(*args, **kwargs):
        raise AssertionError("a decay was fitted with fit_rates off")

    monkeypatch.setattr(analysis_fragments, "fit_decay", refuse)
    monkeypatch.setattr(report_fragments, "fit_decay", refuse)
    tables, jobs = fragment_outputs(run, FragmentAnalysis(min_time=10.0))
    assert tables.keys() == {"fragment_uptake", "fragment_coverage", "closure"}
    jobs = dict(jobs)
    assert not any(name.startswith("residue_rates_") for name in jobs)
    assert ladder in jobs and not fitted(jobs[ladder]())

    cfg = AnalysisConfig(format="png", page_size=(16, 40),
                         fragments=FragmentAnalysis(min_time=10.0, labels={"gentle": "G"}))
    names = sorted(p.name for p in write_analysis(run, cfg, tmp_path))
    assert names == sorted([
        "fragment_uptake.csv", "closure.csv",
        "fragment_coverage.csv", "fragment_coverage_S_11-18_z3.png",
        "ladder_S_11-18_z3_c_z1.png", "ladder_S_11-18_z3_z_z1.png",
        "closure_S_11-18_z3_c+z.png", "analysis_settings_used.toml",
        *(f"fragments_S_11-18_z3_{c}_{ion}_z1.png" for c in ("gentle", "harsh")
          for ion in ("c", "z"))])


def test_an_ion_on_a_fragments_bins_flags_it():
    """ion_overlaps (overlapping_ion): another fragment of the same scans whose envelope falls on
    a fragment's bins (here two isotope steps below it) gives it the share of its picked
    intensity it puts there, measured by the other ion's bins away from the fragment's strong
    bins; the other way round the dim ion's mono sits on the bright one's third peak (a small
    share, below the flag); the parent, which is not read in the fragment scans, is not
    assessed."""
    from hxex.fit import Measurements
    from hxex.io.mzml import MzmlTarget
    from hxex.quality import QualityConfig, ion_overlaps
    from hxex.report.curves import component_curves

    frags = fragment_targets(PARENT, "c:4:1 c:5:1", activation="ETD")
    targets = [MzmlTarget(PARENT)] + frags
    assert len(targets) == 3
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    shape = np.array([1.0, 0.5, 0.2])
    bins = np.arange(6.0)
    amp = {1: 100.0, 2: 1000.0}  # the c:4 fragment is dim, the c:5 one bright
    curve = {d: component_curves(bins, [a], [1e-3], [0.5], shape)[0] for d, a in amp.items()}
    mz = {0: 400.0 + bins, 2: 500.0 + bins, 1: 502.0 + bins}  # c:4's bins 0.. on c:5's 2..
    rows = [(d, "a.raw") for d in (0, 1, 2)]
    observed = []
    for d, _ in rows:
        y = np.ones(6) if d == 0 else curve[d].copy()
        if d == 1:
            y[:4] += curve[2][2:]  # the bright ion's tail on the dim fragment's bins
        observed.append(y)
    data = Measurements.from_arrays([bins] * len(rows), observed, [shape] * len(rows),
                                    [5.0] * len(rows), data_id=[d for d, _ in rows],
                                    spectrum_id=[f"p:S/{f}/{d}" for d, f in rows])

    class Fit:
        data_id = np.array([d for d, _ in rows])
        selected_K = np.ones(len(rows), dtype=int)
        time = np.full(len(rows), 60.0)
        spectrum_id = data.spectrum_id
        fits = {1: SimpleNamespace(A=np.array([[amp.get(d, 1.0)] for d, _ in rows]),
                                   n=np.full((len(rows), 1), 1e-3),
                                   p=np.full((len(rows), 1), 0.5),
                                   nll=np.zeros(len(rows)))}

        def __len__(self):
            return len(rows)

    labels = np.array([f"{f} scans1-9" for _, f in rows])
    share, other = ion_overlaps(data, Fit(), source, labels, [mz[d] for d, _ in rows],
                                PickerConfig())
    dim_a = rows.index((1, "a.raw"))
    expect = np.minimum(curve[2][2:], observed[dim_a][:4]).sum() / observed[dim_a].sum()
    assert share[dim_a] == pytest.approx(expect) and expect > 0.5
    assert other[dim_a] == "c 11-15 1+"
    assert 0.0 < share[rows.index((2, "a.raw"))] < 0.2  # the dim one's mono on its third peak
    assert np.isnan(share[rows.index((0, "a.raw"))])  # the parent
    assert np.isnan(ion_overlaps(data, Fit(), {"reader": "hxexpress"}, labels,
                                 [mz[d] for d, _ in rows], PickerConfig())[0]).all()
    assert QualityConfig().max_ion_overlap == 0.2
    with pytest.raises(ValueError, match="max_ion_overlap"):
        QualityConfig(max_ion_overlap=0)


def test_an_ion_inside_a_fragments_reach_flags_it():
    """overlapping_ion: a bright ion whose whole envelope lies on a fragment's bins beyond the
    fragment's own envelope (inside its reachable range, so every bin of the ion is near one of
    the fragment's) counts: it is scaled by its bins away from the fragment's STRONG bins. Counted
    by all the fragment's bins it had no free bin and read 0 (HISTORY 309's rule)."""
    from hxex.fit import Measurements
    from hxex.io.mzml import MzmlTarget
    from hxex.quality import ion_overlaps
    from hxex.report.curves import component_curves

    frags = fragment_targets(PARENT, "c:4:1 c:5:1", activation="ETD")
    targets = [MzmlTarget(PARENT)] + frags
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    shape = np.array([1.0, 0.5, 0.2])
    wide, narrow = np.arange(12.0), np.arange(6.0)
    dim = component_curves(wide, [100.0], [1e-3], [0.5], shape)[0]
    bright = component_curves(narrow, [1000.0], [1e-3], [0.5], shape)[0]
    observed = {1: dim.copy(), 2: bright.copy()}
    observed[1][5:11] += bright  # the bright ion's envelope on the dim one's bins 5-10
    mz = {1: 500.0 + wide, 2: 505.0 + narrow}
    ids = (1, 2)
    data = Measurements.from_arrays([wide, narrow], [observed[d] for d in ids], [shape] * 2,
                                    [5.0, 5.0], data_id=list(ids),
                                    spectrum_id=[f"p:S/a.raw/{d}" for d in ids])

    class Fit:
        data_id = np.array(ids)
        selected_K = np.ones(2, dtype=int)
        time = np.full(2, 60.0)
        spectrum_id = data.spectrum_id
        fits = {1: SimpleNamespace(A=np.array([[100.0], [1000.0]]), n=np.full((2, 1), 1e-3),
                                   p=np.full((2, 1), 0.5), nll=np.zeros(2))}

        def __len__(self):
            return 2

    labels = np.array(["a.raw scans1-9"] * 2)
    share, other = ion_overlaps(data, Fit(), source, labels, [mz[d] for d in ids],
                                PickerConfig())
    expect = bright.sum() / observed[1].sum()
    assert share[0] == pytest.approx(expect) and expect > 0.8
    assert other[0] == "c 11-15 1+"
    assert share[1] == pytest.approx(0.0)  # the dim one's peaks lie off the bright one's bins


def test_an_ions_other_times_in_a_kinetics_run_are_not_other_ions():
    """overlapping_ion in a run whose scans are each their own time (kinetics): the same ion at
    two times of one file is two measurements of one channel, and was read as an ion lying on
    all of the other's bins (share 1: every fragment of the private kinetics files flagged,
    2026-11-17). Ions are compared within one time; another ion at the same time still counts."""
    from hxex.fit import Measurements
    from hxex.io.mzml import MzmlTarget
    from hxex.quality import ion_overlaps
    from hxex.report.curves import component_curves

    frags = fragment_targets(PARENT, "c:4:1 c:5:1", activation="ETD")
    targets = [MzmlTarget(PARENT)] + frags
    source = {"reader": "mzml", "targets": [t.to_dict() for t in targets],
              "series": [{"data_id": i, "sample": "S", "target": i}
                         for i in range(len(targets))]}
    shape = np.array([1.0, 0.5, 0.2])
    bins = np.arange(8.0)
    early = component_curves(bins, [1000.0], [1e-3], [0.5], shape)[0]
    late = np.concatenate([[0.0] * 2, early[:-2]])  # two deuterons more at the later time
    rows = [(1, 30.0), (1, 60.0)]  # c:4 at two scan times of one kinetics file
    data = Measurements.from_arrays([bins] * 2, [early, late], [shape] * 2, [5.0, 5.0],
                                    data_id=[d for d, _ in rows],
                                    spectrum_id=[f"p:S/k.raw/1-{t}" for _, t in rows])

    class Fit:
        data_id = np.array([d for d, _ in rows])
        time = np.array([t for _, t in rows])
        selected_K = np.ones(2, dtype=int)
        spectrum_id = data.spectrum_id
        fits = {1: SimpleNamespace(A=np.full((2, 1), 1000.0), n=np.array([[1e-3], [2.0]]),
                                   p=np.array([[0.5], [1.0]]), nll=np.zeros(2))}

        def __len__(self):
            return 2

    labels = np.array(["k.raw scan3", "k.raw scan9"])
    share, other = ion_overlaps(data, Fit(), source, labels, [500.0 + bins] * 2, PickerConfig())
    assert share.tolist() == [0.0, 0.0] and other.tolist() == ["", ""]
    # grouped as before (one time), the later envelope read as an ion on the earlier one's bins
    Fit.time = np.array([60.0, 60.0])
    share, other = ion_overlaps(data, Fit(), source, labels, [500.0 + bins] * 2, PickerConfig())
    assert share[0] > 0.1 and other[0] == "c 11-14 1+"



def test_the_fragment_outputs_stop_at_their_cancel_hook():
    """The window's Stop reaches the ladder rate fits (minutes on a large run): the hook is
    asked before the uptake, before each parent's fits and between the closure tables
    (audit of 2026-11-15, E open question 2)."""
    from hxex.analysis import FragmentAnalysis
    from hxex.hooks import Cancelled
    from hxex.report.fragments import fragment_outputs

    run = stub_run(conditions=("gentle",))
    cfg = FragmentAnalysis(min_time=10.0, fit_rates=True)
    with pytest.raises(Cancelled):
        fragment_outputs(run, cfg, cancel=lambda: True)
    asked = []

    def later():  # trips once the rate fits have started
        asked.append(1)
        return len(asked) > 2

    with pytest.raises(Cancelled):
        fragment_outputs(run, cfg, cancel=later)
    assert len(asked) == 3
    assert fragment_outputs(run, cfg, cancel=lambda: False)[0]


def _without_series(run, fragment: str):
    """``run`` with no spectrum of the series of ``fragment`` read (its target kept in the read
    record): a fragment targeted but never read."""
    from hxex.io.mzml import mzml_series_targets

    targets = mzml_series_targets(run.settings.spectra_source)
    gone = {d for d, t in targets.items() if t.entry.extra.get("fragment") == fragment}
    keep = ~np.isin(run.fit.data_id, list(gone))
    f, b = run.fit, run.binned
    run.fit = _Fit(f.fits[1].means[keep, 0], f.data_id[keep], f.time[keep],
                   f.spectrum_id[keep])
    run.binned = SimpleNamespace(spectrum_id=b.spectrum_id[keep], sample=b.sample[keep],
                                 rep=b.rep[keep], charge=b.charge[keep])
    return run


def test_the_fragment_coverage_says_which_fragments_have_data_to_fit(tmp_path):
    """fragment_coverage (owner, 2026-11-23; PLAN Next steps 41): per fragment series, the
    time points with a spectrum the fragment analysis keeps against those it could have, and
    a state from every point kept to never read; the figure draws a row per cut with the
    N-terminal ion left of it and its complement right of it, and a red P on a proline."""
    from hxex.analysis import (
        FRAGMENT_LEAVE_OUT_FLAGS,
        AnalysisConfig,
        FragmentAnalysis,
        RunSet,
        fragment_coverage,
    )
    from hxex.analysis.fragments import coverage_state
    from hxex.report import fragment_coverage_figure, write_analysis

    assert [coverage_state(k, 10) for k in (10, 4, 3, 0)] == ["all", "enough", "too_few",
                                                              "none"]
    assert coverage_state(0, 10, read=False) == "not_read"
    run = _without_series(stub_run(conditions=("gentle",)), "z:7")
    u0 = fragment_uptake(run)
    by_id = {str(s): i for i, s in enumerate(run.fit.spectrum_id)}
    m = len(run.fit.spectrum_id)
    below, envelope = np.zeros(m, bool), np.zeros(m, bool)
    for s in u0.spectrum_id[u0.where(fragment="c:5")]:
        below[by_id[str(s)]] = True  # every point of c:5 left out
    for s in u0.spectrum_id[u0.where(fragment="z:2")][3:]:
        envelope[by_id[str(s)]] = True  # z:2 keeps 3 points: too few to fit
    for s in u0.spectrum_id[u0.where(fragment="z:3")][:10]:
        envelope[by_id[str(s)]] = True  # z:3 loses 10: enough to fit
    run.quality = SimpleNamespace(below_noise=below, poor_envelope=envelope,
                                  mz_shift=np.zeros(m, bool), overlapping_ion=np.zeros(m, bool),
                                  flagged=below | envelope)
    cov = fragment_coverage(run, leave_out_flags=FRAGMENT_LEAVE_OUT_FLAGS)
    state = dict(zip(cov.fragment.tolist(), cov.state.tolist(), strict=True))
    kept = dict(zip(cov.fragment.tolist(), cov.kept.tolist(), strict=True))
    n = len(TIMES)
    assert set(cov.points.tolist()) == {n}
    assert state["c:1"] == "all" and kept["c:1"] == n
    assert state["c:5"] == "none" and kept["c:5"] == 0
    assert state["z:2"] == "too_few" and kept["z:2"] == 3
    assert state["z:3"] == "enough" and kept["z:3"] == n - 10
    assert state["z:7"] == "not_read" and kept["z:7"] == 0
    assert state["M:8"] == "all"
    row = cov.fragment.tolist().index("z:3")
    assert cov.reasons["poor_envelope"][row] == 10 and cov.reasons["below_noise"][row] == 0
    assert cov.columns()["left_out_below_noise"][cov.fragment.tolist().index("c:5")] == n
    # without the flags every read fragment keeps all its points
    plain = fragment_coverage(run)
    assert set(plain.state[plain.fragment != "z:7"].tolist()) == {"all"}

    fig = fragment_coverage_figure(cov)
    ax = fig.axes[0]
    left = [t.get_text() for t in ax.get_yticklabels()]
    ms = sorted(int(z) for z in cov.charge[cov.ion_type == "M"])
    assert left == [*(f"M {z}+" for z in ms), *(f"c:{k} 1+" for k in range(1, 8))]
    marks = [t for t in ax.texts if t.get_text() == "P"]  # GSHP: the cut before P14
    assert len(marks) == 1 and marks[0].get_position()[0] == 4  # on the proline
    right = next(a for a in ax.child_axes if a.get_yticklabels())
    assert [t.get_text() for t in right.get_yticklabels()] == [
        *([""] * len(ms)), *(f"z:{8 - k} 1+" for k in range(1, 8))]
    assert fig.get_suptitle() == "S  GSHPLVFK (11-18), precursor 3+"
    from hxex.gui.figures import figure_rows

    columns, rows = figure_rows(fig)
    assert {"fragment", "kept", "points", "state", "left_out_below_noise"} <= set(columns)
    assert len(rows) == len(cov)  # every series drawn once, M and the never-read one too
    # a kinetics run says the share of its points kept
    run.settings.spectra_source["runs"] = [{"sample": "S", "path": "f", "time": None,
                                            "role": None}]
    kinetic = fragment_coverage(run, leave_out_flags=FRAGMENT_LEAVE_OUT_FLAGS)
    assert kinetic.kinetics[kinetic.state != "not_read"].all()
    drawn = {t.get_text() for t in fragment_coverage_figure(kinetic).axes[0].texts}
    assert "100%" in drawn and f"{100 * 3 / n:.0f}%" in drawn
    del run.settings.spectra_source["runs"]
    # written by hxex analyse, and for several runs side by side
    names = {p.name for p in write_analysis(run, AnalysisConfig(
        format="png", fragments=FragmentAnalysis()), tmp_path / "one")}
    assert {"fragment_coverage.csv", "fragment_coverage_S_11-18_z3.png"} <= names
    both = fragment_coverage(RunSet({"a": run, "b": stub_run(conditions=("gentle",))}))
    assert set(both.run) == {"a", "b"} and both.where(run="b", state="not_read").sum() == 0
    assert fragment_coverage_figure(both, run="b").get_suptitle().startswith("b:S")
