# SPDX-License-Identifier: GPL-3.0-or-later
"""mzML reader: synthetic files written here (every encoding the reader supports), summing,
both experiment layouts, and an end-to-end run. A real file can be checked with
HXEX_MZML_EXAMPLE (an mzML file written by ThermoRawFileParser)."""

import base64
import dataclasses
import hashlib
import json
import logging
import os
import zlib

import numpy as np
import pytest

from hxex.io import (
    MzmlConfig,
    MzmlError,
    MzmlFile,
    MzmlRun,
    MzmlTarget,
    file_identity,
    iter_scans,
    read_mzml,
    sum_centroid,
    sum_profile,
)
from hxex.picking import plan_bins
from hxex.spectra import PeptideEntry

NS = "http://psi.hupo.org/ms/mzml"
PEPTIDE, CHARGE = "RDKVQKEYAL", 2
ENTRY = PeptideEntry("", "", PEPTIDE, "0001-0010", 1, 10, CHARGE)


def _array(values, accession, *, float64=True, compress=True, numpress=False, name="array"):
    raw = np.asarray(values, dtype="<f8" if float64 else "<f4").tobytes()
    if compress:
        raw = zlib.compress(raw)
    params = [f'<cvParam cvRef="MS" accession="{accession}" name="{name}" value=""/>',
              f'<cvParam cvRef="MS" accession="{"MS:1000523" if float64 else "MS:1000521"}" '
              'name="float" value=""/>',
              f'<cvParam cvRef="MS" accession="{"MS:1000574" if compress else "MS:1000576"}" '
              'name="compression" value=""/>']
    if numpress:
        params.append('<cvParam cvRef="MS" accession="MS:1002312" name="numpress" value=""/>')
    text = base64.b64encode(raw).decode()
    return (f'<binaryDataArray encodedLength="{len(text)}">{"".join(params)}'
            f"<binary>{text}</binary></binaryDataArray>")


def write_mzml(path, scans, *, indexed=False, float64=True, compress=True, numpress=False,
               param_groups=False):
    """scans: dicts with mz, intensity, time (minutes unless unit='s'), and optionally ms_level,
    filter, centroid (bool), precursor (m/z, charge, activation accession and name) or
    precursors (several, first stage to last), mobility (a drift time per point, written as
    msconvert's raw ion mobility array). ``param_groups``: the ms level and the spectrum
    type given by reference to a ``referenceableParamGroup`` (as the PSI example files do)."""
    parts, groups = [], {}
    for i, s in enumerate(scans):
        unit = ("UO:0000010", "second") if s.get("unit") == "s" else ("UO:0000031", "minute")
        kind = "MS:1000127" if s.get("centroid") else "MS:1000128"
        precursors = s.get("precursors") or ([s["precursor"]] if "precursor" in s else [])
        prec = ""
        for pmz, pz, acc, name in precursors:
            prec += (
                '<precursor><isolationWindow>'
                f'<cvParam cvRef="MS" accession="MS:1000827" value="{pmz}"/>'
                '<cvParam cvRef="MS" accession="MS:1000828" value="2.5"/>'
                '<cvParam cvRef="MS" accession="MS:1000829" value="1.5"/></isolationWindow>'
                '<selectedIonList count="1"><selectedIon>'
                '<cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" '
                f'value="{pmz}"/>'
                f'<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="{pz}"/>'
                "</selectedIon></selectedIonList><activation>"
                f'<cvParam cvRef="MS" accession="{acc}" name="{name}" value=""/>'
                '<cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="20"/>'
                "</activation></precursor>"
            )
        if precursors:
            prec = f'<precursorList count="{len(precursors)}">{prec}</precursorList>'
        common = ('<cvParam cvRef="MS" accession="MS:1000511" name="ms level" '
                  f'value="{s.get("ms_level", 1)}"/>'
                  f'<cvParam cvRef="MS" accession="{kind}" name="spectrum type" value=""/>')
        if param_groups:
            ref = f"MS{s.get('ms_level', 1)}{kind[-1]}"
            groups[ref] = f'<referenceableParamGroup id="{ref}">{common}</referenceableParamGroup>'
            common = f'<referenceableParamGroupRef ref="{ref}"/>'
        parts.append(
            f'<spectrum id="scan={i + 1}" index="{i}" defaultArrayLength="{len(s["mz"])}">'
            + common +
            '<scanList count="1"><scan>'
            '<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" '
            f'value="{s["time"]}" '
            f'unitAccession="{unit[0]}" unitName="{unit[1]}"/>'
            '<cvParam cvRef="MS" accession="MS:1000512" name="filter string" '
            f'value="{s.get("filter", "")}"/>'
            "</scan></scanList>" + prec +
            f'<binaryDataArrayList count="{3 if "mobility" in s else 2}">'
            + _array(s["mz"], "MS:1000514", float64=float64, compress=compress, numpress=numpress)
            + _array(s["intensity"], "MS:1000515", float64=float64, compress=compress,
                     numpress=numpress)
            + (_array(s["mobility"], "MS:1003007", name="raw ion mobility array")
               if "mobility" in s else "")
            + "</binaryDataArrayList></spectrum>"
        )
    listed = (f'<referenceableParamGroupList count="{len(groups)}">' + "".join(groups.values())
              + "</referenceableParamGroupList>") if groups else ""
    body = (f'<mzML xmlns="{NS}" version="1.1.0">{listed}<run id="r">'
            f'<spectrumList count="{len(scans)}">' + "".join(parts)
            + '</spectrumList><chromatogramList count="1"><chromatogram id="TIC" '
            'index="0" defaultArrayLength="0"/></chromatogramList></run></mzML>')
    if not indexed:
        path.write_text('<?xml version="1.0" encoding="utf-8"?>' + body)
        return path
    head = f'<?xml version="1.0" encoding="utf-8"?><indexedmzML xmlns="{NS}">'
    doc = (head + body).encode()
    offsets, start = [], 0
    while (pos := doc.find(b"<spectrum ", start)) >= 0:
        offsets.append(pos)
        start = pos + 1
    index = ('<indexList count="1"><index name="spectrum">'
             + "".join(f'<offset idRef="scan={i + 1}">{o}</offset>' for i, o in enumerate(offsets))
             + "</index></indexList>")
    index_offset = len(doc)
    # the file's own SHA-1, of everything up to and including the opening checksum tag
    doc += (index + f"<indexListOffset>{index_offset}</indexListOffset><fileChecksum>").encode()
    sha1 = hashlib.sha1(doc).hexdigest()
    path.write_bytes(doc + f"{sha1}</fileChecksum></indexedmzML>".encode())
    return path


def profile_envelope(center_bin, width, height, *, shift=0.0, gap_points=True):
    """A profile spectrum of the test peptide: a narrow Gaussian peak at each predicted bin, with
    nothing written between peaks (as Thermo leaves out zero stretches)."""
    plan = plan_bins(PEPTIDE, CHARGE)
    mz, y = [], []
    for b, pmz in enumerate(plan.pred_mz):
        h = height * np.exp(-0.5 * ((b - center_bin) / width) ** 2)
        if h < 1:
            continue
        x = pmz + shift + np.arange(-0.012, 0.0121, 0.002)
        mz.append(x)
        y.append(h * np.exp(-0.5 * ((x - pmz - shift) / 0.004) ** 2))
    return np.concatenate(mz), np.concatenate(y)


def time_course(n=6, start=0.5, step=0.5, ms2_every=0):
    """Scans whose deuteration grows with the scan time; optional ETD scans in between."""
    scans = []
    for k in range(n):
        mz, y = profile_envelope(1 + k, 1.0, 1e5, shift=1e-4 * k)
        scans.append({"mz": mz, "intensity": y, "time": start + step * k,
                      "filter": "FTMS + p ESI Full ms"})
        if ms2_every and k % ms2_every == 0:
            fmz, fy = profile_envelope(1 + k, 1.0, 5e4)
            scans.append({"mz": fmz, "intensity": fy, "time": start + step * k + 0.01,
                          "ms_level": 2, "filter": "FTMS + p ESI Full ms2 1012.0@etd20.00",
                          "precursor": (1012.0, 20, "MS:1000598",
                                        "electron transfer dissociation")})
    return scans


# --- the file ---------------------------------------------------------------------------------

def test_scan_table(tmp_path):
    scans = time_course(n=4, ms2_every=2)
    scans[0]["unit"] = "s"
    scans[0]["time"] = 30.0
    f = MzmlFile(write_mzml(tmp_path / "a.mzML", scans))
    t = f.scans()
    assert len(t) == 6 and list(t.ms_level) == [1, 2, 1, 1, 2, 1]
    assert t.time[0] == 30.0 and t.time[1] == pytest.approx((0.5 + 0.01) * 60)  # s and minutes
    assert t.precursor_charge[1] == 20 and t.precursor_mz[1] == 1012.0
    assert np.isnan(t.precursor_mz[0]) and t.precursor_charge[0] == 0
    assert (t.isolation_lower[1], t.isolation_upper[1]) == (1009.5, 1013.5)
    assert np.isnan(t.isolation_lower[0]) and np.isnan(t.isolation_upper[0])  # MS1: no window
    assert t.activation[1] == "electron transfer dissociation"  # collision energy is not one
    assert list(t.centroid) == [0] * 6 and "ms2" in t.filter[1]
    assert list(t.select(ms_level=2)) == [1, 4]
    assert list(t.select(activation="ETD")) == [1, 4] and list(t.select(activation="HCD")) == []
    assert list(t.select(activation="transfer")) == [1, 4]  # free text: part of a name
    assert list(t.select(precursor_mz=1012.4, precursor_tol=0.5, precursor_charge=20)) == [1, 4]
    assert list(t.select(precursor_mz=1013.0, precursor_tol=0.5)) == []
    assert list(t.select(ms_level=1, time_range=(0, 60))) == [0, 2]
    assert list(t.select(filter_contains="@etd")) == [1, 4]


def test_filter_string_as_a_user_param(tmp_path):
    """OpenMS writes the filter string as a userParam of the spectrum."""
    path = write_mzml(tmp_path / "o.mzML", time_course(n=1))
    cv = ('<cvParam cvRef="MS" accession="MS:1000512" name="filter string" '
          'value="FTMS + p ESI Full ms"/>')
    text = path.read_text().replace(cv, "")
    text = text.replace("<scanList", '<userParam name="filter string" type="xsd:string" '
                        'value="FTMS + p ESI Full ms"/><scanList', 1)
    path.write_text(text)
    assert MzmlFile(path).scans().filter[0] == "FTMS + p ESI Full ms"


@pytest.mark.parametrize("float64", [True, False])
@pytest.mark.parametrize("compress", [True, False])
def test_arrays_in_every_supported_encoding(tmp_path, float64, compress):
    scans = time_course(n=2)
    path = write_mzml(tmp_path / "e.mzML", scans, float64=float64, compress=compress)
    got = list(iter_scans(path))
    for s, want in zip(got, scans, strict=True):
        tol = 0 if float64 else 1e-6
        np.testing.assert_allclose(s.mz, want["mz"], rtol=tol)
        np.testing.assert_allclose(s.intensity, want["intensity"], rtol=tol)
        assert s.mz.dtype == np.float64


def test_unsupported_and_broken_files(tmp_path):
    with pytest.raises(MzmlError, match="numpress"):
        list(iter_scans(write_mzml(tmp_path / "n.mzML", time_course(n=1), numpress=True)))
    bad = tmp_path / "bad.mzML"
    bad.write_text("<mzML><run><spectrumList>")
    with pytest.raises(MzmlError, match="not a readable mzML"):
        list(iter_scans(bad))
    with pytest.raises(MzmlError, match="no such file"):
        MzmlFile(tmp_path / "missing.mzML")


@pytest.mark.parametrize("indexed", [True, False])
def test_parameters_given_by_reference(tmp_path, indexed):
    """mzML 1.1 lets a spectrum give its parameters through a referenceableParamGroup (the PSI
    example files put the ms level there): they are read as if written directly, in the scan
    table and in single scans read through the index."""
    scans = time_course(n=4, ms2_every=2)
    for s in scans:
        s["centroid"] = s.get("ms_level", 1) == 2
    f = MzmlFile(write_mzml(tmp_path / "g.mzML", scans, indexed=indexed, param_groups=True))
    assert "referenceableParamGroupRef" in f.path.read_text()
    table = f.scans()
    assert list(table.ms_level) == [s.get("ms_level", 1) for s in scans]
    assert list(table.centroid) == [s["centroid"] for s in scans]
    two = int(np.flatnonzero(table.ms_level == 2)[0])
    assert f.scan(two).ms_level == 2 and f.scan(two).centroid is True
    assert f.scan(0).ms_level == 1 and f.scan(0).centroid is False


@pytest.mark.parametrize("indexed", [True, False])
def test_single_scans_by_index(tmp_path, indexed, caplog):
    scans = time_course(n=5, ms2_every=2)
    f = MzmlFile(write_mzml(tmp_path / "i.mzML", scans, indexed=indexed))
    assert bool(f._index_offsets()) == indexed
    every = list(iter_scans(f.path))
    with caplog.at_level(logging.WARNING):
        for i in (len(scans) - 1, 0, 3):  # the last first: it has no next offset to stop at
            one = f.scan(i)
            assert one.index == i and one.time == every[i].time
            np.testing.assert_array_equal(one.mz, every[i].mz)
    assert caplog.text == "" and bool(f._index_offsets()) == indexed  # the index is kept
    lo, hi = every[0].mz[3], every[0].mz[10]
    cut = f.scan(0, mz_window=(lo, hi))
    assert cut.mz.min() >= lo and cut.mz.max() <= hi and len(cut.mz) == 8
    # several scans at once: through the index when there is one, the same scans either way
    got = f.read_scans([len(scans) - 1, 0, 3], [(lo, hi)])
    assert sorted(got) == [0, 3, len(scans) - 1]
    for i, one in got.items():
        keep = (every[i].mz >= lo) & (every[i].mz <= hi)
        np.testing.assert_array_equal(one.mz, every[i].mz[keep])
        np.testing.assert_array_equal(one.intensity, every[i].intensity[keep])
        assert one.time == every[i].time and one.filter == every[i].filter
    with pytest.raises(MzmlError, match="no scan"):
        MzmlFile(write_mzml(tmp_path / "j.mzML", scans)).scan(99)


# --- summing ----------------------------------------------------------------------------------

def test_profile_sum_keeps_gaps_empty():
    a = profile_envelope(2, 1.0, 1e4)
    b = profile_envelope(2, 1.0, 1e4, shift=0.001)  # the same peaks, sampled half a step off
    mz, y = sum_profile([a, b])
    # one grid with the scans' spacing, not the union of points: the shifted scan only adds a few
    # points at the end of each peak, where the first scan has no data
    n_peaks = len(a[0]) // 13
    assert len(a[0]) < len(mz) <= len(a[0]) + n_peaks < len(np.union1d(a[0], b[0]))
    assert y.max() == pytest.approx(2 * a[1].max(), rel=0.05)
    plan = plan_bins(PEPTIDE, CHARGE)
    for pmz in plan.pred_mz:  # every peak of the sum is about twice the peak of one scan
        near_a, near = np.abs(a[0] - pmz) < 0.01, np.abs(mz - pmz) < 0.01
        if near_a.any() and a[1][near_a].max() > 100:
            assert y[near].max() == pytest.approx(2 * a[1][near_a].max(), rel=0.05)
    # between two peaks (a stretch neither scan wrote) the sum stays zero
    middle = (plan.pred_mz[1] + plan.pred_mz[2]) / 2
    grid = np.linspace(middle - 0.1, middle + 0.1, 50)
    from hxex.io.mzml import _resample
    assert np.all(_resample(a[0], a[1], grid, 3.0) == 0)
    np.testing.assert_array_equal(sum_profile([a])[1], a[1])
    assert sum_profile([])[0].size == 0
    # where the scan with most points has no data, the other scan's points join the grid
    c = (a[0][: len(a[0]) // 2], a[1][: len(a[0]) // 2])
    d = (a[0] + 0.001, a[1])
    mz2, _ = sum_profile([d, c])
    assert len(d[0]) <= len(mz2) <= len(d[0]) + n_peaks  # c lies inside d's data (but its ends)
    outside = (a[0][-20:] + 5, a[1][-20:])
    assert sum_profile([c, outside])[0].size == len(c[0]) + 20  # beyond c's range: all added


def test_centroid_sum_merges_within_ppm():
    a = (np.array([500.0, 600.0]), np.array([10.0, 20.0]))
    b = (np.array([500.002, 600.5]), np.array([30.0, 5.0]))  # 4 ppm away, and a new peak
    mz, y = sum_centroid([a, b], ppm=10)
    np.testing.assert_allclose(mz, [500.0015, 600.0, 600.5])
    np.testing.assert_allclose(y, [40.0, 20.0, 5.0])
    assert len(sum_centroid([a, b], ppm=1)[0]) == 4


# --- spectra from runs ------------------------------------------------------------------------

def test_scan_time_layout_each_every_and_windows(tmp_path):
    path = write_mzml(tmp_path / "c.mzML", time_course(n=6, ms2_every=2))
    target = MzmlTarget(ENTRY)
    runs = [MzmlRun(path, "WT", rep=1, time_offset=5.0)]
    each = read_mzml(runs, [target], project="p")
    assert len(each) == 6 and list(each.time) == [5.0 + 60 * (0.5 + 0.5 * k) for k in range(6)]
    assert set(each.sample) == {"WT"} and set(each.rep) == {1} and set(each.data_id) == {0}
    assert len(set(each.spectrum_id)) == 6 and each.spectrum_id[0].startswith("p:WT/c.mzML/")
    assert np.isnan(each.rt).all()  # a kinetics run: the scan time is the exchange time
    plan = plan_bins(PEPTIDE, CHARGE)
    mz0, _ = each.spectrum(0)
    assert mz0.min() >= plan.pred_mz.min() - 2 and mz0.max() <= plan.pred_mz.max() + 2
    every = read_mzml(runs, [target], project="p", config=MzmlConfig(group="every", every=4))
    assert len(every) == 2
    assert every.time[0] == pytest.approx(5.0 + 60 * np.mean([0.5, 1, 1.5, 2]))
    # the file positions of the first and the last summed MS1 scan (ETD scans are in between)
    assert every.spectrum_id[0].endswith("scans0-5")
    windows = read_mzml(runs, [target], project="p",
                        config=MzmlConfig(group="windows", windows=[(0, 70), (80, 200)]))
    assert len(windows) == 2


def test_unstated_precursor_charges_and_scan_times(tmp_path, caplog):
    """A fragment target asking for a precursor charge finds no scan when the scans do not state
    one: said once per run, with the way out. A kinetics run whose scans lack a scan time is
    refused (each scan's time is its exchange time); a run with a fixed time is not."""
    scans = time_course(n=6, ms2_every=2)
    for s in scans:
        if "precursor" in s:
            s["precursor"] = (s["precursor"][0], 0, *s["precursor"][2:])  # charge not stated
    path = write_mzml(tmp_path / "u.mzML", scans)
    frag = MzmlTarget(ENTRY, ms_level=2, activation="ETD", precursor_mz=1012.0,
                      precursor_charge=20)
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):
        s = read_mzml([MzmlRun(path, "WT")], [frag, MzmlTarget(ENTRY)], project="p")
    assert not any("@" in i for i in s.spectrum_id)  # the peptide's spectra only
    said = [r.message for r in caplog.records if "do not state their precursor charge" in r.message]
    assert len(said) == 1 and "precursor_charge = false" in said[0]
    caplog.clear()
    any_charge = MzmlRun(path, "WT", precursor_charge=None)
    assert len(read_mzml([any_charge], [frag], project="p")) == 3
    assert not any("precursor charge" in r.message for r in caplog.records)
    scans = time_course(n=4)
    scans[1]["time"] = "nan"
    untimed = write_mzml(tmp_path / "t.mzML", scans)
    with pytest.raises(MzmlError, match="1 MS1 scans have no scan start time"):
        read_mzml([MzmlRun(untimed, "WT")], [MzmlTarget(ENTRY)], project="p")
    # a run with a fixed time or a control role too (owner, 2026-10-29: never passed over)
    for run in (MzmlRun(untimed, "WT", time=60.0), MzmlRun(untimed, "WT", role="undeut")):
        with pytest.raises(MzmlError, match="every scan needs one"):
            read_mzml([run], [MzmlTarget(ENTRY)], project="p")


def test_replicates_of_one_point_are_kept_apart(tmp_path, caplog):
    """Runs of one sample at one time (or control role, or kinetics runs) without a rep are
    numbered in the order listed, skipping a rep given to another; the same rep given twice
    at one time is refused with both files named, at the project file and at the Python
    interface; kinetics runs may share one."""
    from hxex.io.mzml import number_replicates

    runs = [MzmlRun("a.mzML", "WT", time=60.0), MzmlRun("b.mzML", "WT", time=60.0, rep=1),
            MzmlRun("c.mzML", "WT", time=60.0), MzmlRun("d.mzML", "KO", time=60.0),
            MzmlRun("u.mzML", "WT", role="undeut"), MzmlRun("v.mzML", "WT", role="undeut"),
            MzmlRun("k1.mzML", "WT"), MzmlRun("k2.mzML", "WT")]
    with caplog.at_level(logging.INFO, logger="hxex.io.mzml"):
        out = number_replicates(runs, [False, True, False, False, False, False, False, False])
    assert [r.rep for r in out] == [2, 1, 3, 1, 1, 2, 1, 2]
    assert "replicates numbered in the order listed" in caplog.text
    assert [r.rep for r in number_replicates(runs[6:])] == [1, 1]  # kinetics: may share
    with pytest.raises(ValueError, match="a.mzML and b.mzML are both rep 1 of sample WT at "
                                         "time 1 min"):
        number_replicates(runs[:2])
    path = write_mzml(tmp_path / "x.mzML", time_course(n=2))
    with pytest.raises(MzmlError, match="x.mzML is listed twice for sample WT"):
        read_mzml([MzmlRun(path, "WT", time=60.0), MzmlRun(path, "WT", time=120.0)],
                  [MzmlTarget(ENTRY)], project="p")


def test_one_file_is_listed_once_per_sample():
    """One file listed twice for one sample is refused (two replicates of one injection),
    however its path is written; one file in two samples (one injection of two proteins, each
    peptide tied to its sample) is accepted."""
    from hxex.io.mzml import number_replicates

    with pytest.raises(ValueError, match="listed twice for sample WT"):
        number_replicates([MzmlRun("x.mzML", "WT", role="undeut"),
                           MzmlRun("./x.mzML", "WT", time=60.0)])
    out = number_replicates([MzmlRun("x.mzML", "WT", time=60.0),
                             MzmlRun("x.mzML", "KO", time=60.0)])
    assert [(r.sample, r.rep) for r in out] == [("WT", 1), ("KO", 1)]


def test_kinetics_spectra_from_the_read_record(tmp_path):
    from hxex.io import kinetics_spectra

    kin = write_mzml(tmp_path / "kin.mzML", time_course(n=4, ms2_every=2))
    un = write_mzml(tmp_path / "un.mzML", time_course(n=2, ms2_every=2))
    runs = [MzmlRun(un, "WT", time=0.0), MzmlRun(kin, "WT")]
    s = read_mzml(runs, [MzmlTarget(ENTRY)], project="p")
    flags = kinetics_spectra(s.source, s.spectrum_id)
    assert flags.tolist() == [t != 0.0 for t in s.time] and flags.sum() == 4
    assert not kinetics_spectra(None, s.spectrum_id).any()
    assert not kinetics_spectra({"reader": "specexport"}, s.spectrum_id).any()


def test_fragment_targets_need_their_scans(tmp_path, caplog):
    path = write_mzml(tmp_path / "f.mzML", time_course(n=6, ms2_every=2))
    frag = MzmlTarget(ENTRY, ms_level=2, activation="ETD", precursor_mz=1012.0,
                      precursor_charge=20)
    s = read_mzml([MzmlRun(path, "WT")], [frag, MzmlTarget(ENTRY)], project="p")
    assert sorted(set(s.data_id)) == [0, 1]
    assert (s.data_id == 0).sum() == 3 and (s.data_id == 1).sum() == 6
    # the precursor and activation stay with every fragment spectrum and series
    assert all("@ETD-p1012-pz20/scan" in i for i in s.spectrum_id[s.data_id == 0])
    assert not any("@" in i for i in s.spectrum_id[s.data_id == 1])
    from hxex.io import load_spectra, mzml_series_targets, save_spectra
    saved = load_spectra(save_spectra(s, tmp_path / "f.parquet"))
    assert mzml_series_targets(saved.source) == {0: frag, 1: MzmlTarget(ENTRY)}
    hcd = MzmlTarget(ENTRY, ms_level=2, activation="HCD")
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):
        s2 = read_mzml([MzmlRun(path, "WT")], [hcd, MzmlTarget(ENTRY)], project="p")
    assert "no scan for 1 of 2 targets" in caplog.text and len(s2) == 6
    with pytest.raises(MzmlError, match="no spectra"):
        read_mzml([MzmlRun(path, "WT")], [hcd], project="p")


def test_fixed_time_layout_sums_the_retention_window(tmp_path):
    lc = time_course(n=6)  # an LC-MS file: the scans are an elution profile, not a time course
    runs = [MzmlRun(write_mzml(tmp_path / "t60.mzML", lc), "WT", rep=1, time=60.0),
            MzmlRun(write_mzml(tmp_path / "t60b.mzML", lc), "WT", rep=2, time=60.0),
            MzmlRun(write_mzml(tmp_path / "un.mzML", lc), "WT", rep=1, time=0.0)]
    target = MzmlTarget(ENTRY, rt_window=(60.0, 120.0))  # scans at 60, 90 and 120 s
    s = read_mzml(runs, [target], project="p")
    assert len(s) == 3 and list(s.time) == [60.0, 60.0, 0.0] and list(s.rep) == [1, 2, 1]
    assert set(s.data_id) == {0}  # one series: the same sample and target
    assert s.spectrum_id[0].endswith("scans1-3")
    # the retention time (minutes) of a fixed-time spectrum: its scans' times by signal
    assert 1.0 <= s.rt[0] <= 2.0 and s.rt[0] == s.rt[1]
    from dataclasses import replace as _replace
    given = MzmlTarget(_replace(ENTRY, extra={"rt": "7.5"}), rt_window=(60.0, 120.0))
    assert set(read_mzml(runs, [given], project="p").rt) == {7.5}  # the peptide table wins
    one = read_mzml(runs[:1], [MzmlTarget(ENTRY, rt_window=(60.0, 60.0))], project="p")
    whole = read_mzml(runs[:1], [MzmlTarget(ENTRY)], project="p")  # no window: every scan
    assert one.spectrum(0)[1].max() < s.spectrum(0)[1].max() < whole.spectrum(0)[1].max()


def test_config_and_arguments_are_checked(tmp_path):
    for bad in ({"group": "some"}, {"every": 0}, {"group": "windows"}, {"windows": [(5, 1)]},
                {"gap_factor": 1.0}, {"sum_ppm": 0}):
        with pytest.raises(ValueError):
            MzmlConfig(**bad)
    path = write_mzml(tmp_path / "x.mzML", time_course(n=1))
    with pytest.raises(ValueError, match="at least one"):
        read_mzml([], [MzmlTarget(ENTRY)], project="p")
    with pytest.raises(ValueError):
        read_mzml([MzmlRun(path, "WT")], [MzmlTarget(ENTRY)], project="bad:name")


def test_mzml_spectra_run_end_to_end(tmp_path):
    """Read, pick and fit: the fitted deuteration must grow along the scan time course."""
    from hxex.fit import FitConfig
    from hxex.model import Backend
    from hxex.noise import NoiseConfig
    from hxex.picking import PickerConfig
    from hxex.pipeline import RunConfig, run

    path = write_mzml(tmp_path / "e2e.mzML", time_course(n=6))
    spectra = read_mzml([MzmlRun(path, "WT")], [MzmlTarget(ENTRY)], project="p")
    cfg = RunConfig(picker=PickerConfig(zero_filling=3, noise_threshold=100.0),
                    fit=FitConfig(k_min=1, k_max=1, adam_steps=150, n_restarts=2,
                                  backend=Backend("cpu", "float64"),
                                  noise=NoiseConfig("gaussian", percent=3.0)),
                    quality=None)
    res = run(spectra, cfg, out=tmp_path / "b", keep_spectra=True)
    means = res.fit.fits[1].means[:, 0]
    assert len(means) == 6 and np.all(np.diff(means) > 0.5)
    # the spectra read from mzML survive a spectra file and a bundle, and run again the same way
    from hxex.io import load_spectra, open_bundle, save_spectra
    saved = load_spectra(save_spectra(spectra, tmp_path / "s.parquet"))
    with open_bundle(tmp_path / "b") as b:
        stored = b.spectra()
    for again in (saved, stored):
        assert list(again.spectrum_id) == list(spectra.spectrum_id)
        np.testing.assert_array_equal(again.mz, spectra.mz)
        np.testing.assert_array_equal(again.intensity, spectra.intensity)
        np.testing.assert_array_equal(again.time, spectra.time)
        np.testing.assert_allclose(run(again, cfg).fit.fits[1].means[:, 0], means, atol=1e-6)
        assert again.source == spectra.source


def test_the_read_is_recorded_and_repeated(tmp_path):
    """The runs, targets and settings of a read go with the spectra (and into spectra files and
    bundles, stored spectra or not), and read_mzml_source repeats the read from them."""
    from hxex.fit import FitConfig
    from hxex.io import load_spectra, open_bundle, read_mzml_source, save_spectra
    from hxex.model import Backend
    from hxex.noise import NoiseConfig
    from hxex.picking import PickerConfig
    from hxex.pipeline import RunConfig, run

    path = write_mzml(tmp_path / "a.mzML", time_course(n=6))
    picker = PickerConfig(zero_filling=3, noise_threshold=100.0)
    target = MzmlTarget(ENTRY, ms_level=1, filter_excludes="sid", rt_window=None)
    config = MzmlConfig(group="every", every=2, mz_margin=1.5)
    runs = [MzmlRun(path, "WT", rep=1, time_offset=30.0)]
    spectra = read_mzml(runs, [target], project="p", config=config, picker=picker)
    src = spectra.source
    assert src["reader"] == "mzml" and src["project"] == "p"
    assert MzmlTarget.from_dict(src["targets"][0]) == target
    assert MzmlConfig.from_dict(src["config"]) == config
    assert MzmlRun.from_dict(src["runs"][0]) == MzmlRun(str(path), "WT", time_offset=30.0)
    assert PickerConfig.from_dict(src["picker"]) == picker
    assert spectra.select(spectra.time > spectra.time.min()).source == src

    def same(a, b):
        assert list(a.spectrum_id) == list(b.spectrum_id) and a.source == b.source
        np.testing.assert_array_equal(a.mz, b.mz)
        np.testing.assert_array_equal(a.intensity, b.intensity)
        np.testing.assert_array_equal(a.time, b.time)

    same(read_mzml_source(src), spectra)
    same(read_mzml_source(load_spectra(save_spectra(spectra, tmp_path / "s.parquet")).source),
         spectra)
    moved = tmp_path / "moved"
    moved.mkdir()
    path.rename(moved / path.name)
    again = read_mzml_source(src, directory=moved)
    np.testing.assert_array_equal(again.intensity, spectra.intensity)

    cfg = RunConfig(picker=picker, quality=None,
                    fit=FitConfig(k_min=1, k_max=1, adam_steps=50, n_restarts=1,
                                  backend=Backend("cpu", "float64"),
                                  noise=NoiseConfig("gaussian", percent=3.0)))
    res = run(again, cfg, out=tmp_path / "b", keep_spectra=False)
    assert res.spectra_source == again.source
    with open_bundle(tmp_path / "b") as b:
        assert b.spectra() is None and b.spectra_source() == again.source
        same(read_mzml_source(b.spectra_source(), directory=moved), again)
    with pytest.raises(ValueError, match="not an mzML read"):
        read_mzml_source({"reader": "specexport"})
    with pytest.raises(ValueError, match="unknown"):
        MzmlConfig.from_dict({"bogus": 1})
    with pytest.raises(ValueError, match="unknown"):
        MzmlTarget.from_dict({**target.to_dict(), "bogus": 1})
    rt = MzmlTarget(ENTRY, rt_window=(60.0, 120.0), activation="ETD", precursor_charge=3)
    assert MzmlTarget.from_dict(json.loads(json.dumps(rt.to_dict()))) == rt
    w = MzmlConfig(group="windows", windows=((0, 10), (10, 30)), max_spectra=5)
    assert MzmlConfig.from_dict(json.loads(json.dumps(w.to_dict()))) == w


# --- a real file --------------------------------------------------------------------------------

REAL = os.environ.get("HXEX_MZML_EXAMPLE")


@pytest.mark.skipif(not REAL, reason="HXEX_MZML_EXAMPLE not set")
def test_a_real_thermo_file():
    f = MzmlFile(REAL)
    t = f.scans()
    assert len(t) > 0 and set(t.ms_level) <= {1, 2} and np.all(np.diff(t.time) >= 0)
    if (t.ms_level == 2).any():
        assert any("dissociation" in a for a in t.activation[t.ms_level == 2])
    one = f.scan(len(t) // 2)
    assert one.index == len(t) // 2 and len(one.mz) == len(one.intensity) > 0
    assert np.all(np.diff(one.mz) > 0)


def test_filter_exclusion_earliest_time_and_log_sampling(tmp_path):
    scans = time_course(n=12, start=0.1, step=0.25, ms2_every=1)
    for k, s in enumerate(scans):
        if s.get("ms_level") == 2 and k % 4 == 1:
            s["filter"] = s["filter"] + " sid=35.00"  # a second kind of ETD scan
    path = write_mzml(tmp_path / "k.mzML", scans)
    t = MzmlFile(path).scans()
    with_sid = t.select(filter_contains="sid")
    without = t.select(ms_level=2, filter_excludes="sid")
    assert len(with_sid) and len(without) and not set(with_sid) & set(without)
    assert len(with_sid) + len(without) == int((t.ms_level == 2).sum())
    frag = MzmlTarget(ENTRY, ms_level=2, activation="ETD", filter_excludes="sid")
    s = read_mzml([MzmlRun(path, "WT")], [frag], project="p")
    assert len(s) == len(without)
    # the earliest time: scans before it are left out
    late = read_mzml([MzmlRun(path, "WT")], [MzmlTarget(ENTRY)], project="p",
                     config=MzmlConfig(min_time=60.0))
    assert late.time.min() >= 60.0 and len(late) < 12
    # sampling: at most N spectra, the first and the last kept, denser early than late
    every = read_mzml([MzmlRun(path, "WT")], [MzmlTarget(ENTRY)], project="p")
    few = read_mzml([MzmlRun(path, "WT")], [MzmlTarget(ENTRY)], project="p",
                    config=MzmlConfig(max_spectra=5))
    assert 2 <= len(few) <= 5 and few.time[0] == every.time[0] and few.time[-1] == every.time[-1]
    gaps = np.diff(few.time)
    assert gaps[0] <= gaps[-1]
    with pytest.raises(ValueError, match="max_spectra"):
        MzmlConfig(max_spectra=1)
    # a run with a fixed time is not sampled (it gives one sum per target)
    fixed = read_mzml([MzmlRun(path, "WT", time=60.0)], [MzmlTarget(ENTRY)], project="p",
                      config=MzmlConfig(max_spectra=2))
    assert len(fixed) == 1


def test_activation_short_names_are_exact(tmp_path):
    """Thermo writes EThcD as ETD plus supplemental beam-type CID: 'ETD' must not select it."""
    etd = ("MS:1000598", "electron transfer dissociation")
    scans = time_course(n=2)
    mz, y = profile_envelope(2, 1.0, 1e4)
    scans += [{"mz": mz, "intensity": y, "time": 2.0, "ms_level": 2, "filter": "etd",
               "precursor": (777.4, 2, *etd)},
              {"mz": mz, "intensity": y, "time": 2.1, "ms_level": 2, "filter": "ethcd",
               "precursor": (777.4, 2, *etd)},
              {"mz": mz, "intensity": y, "time": 2.2, "ms_level": 2, "filter": "hcd",
               "precursor": (777.4, 2, "MS:1000422", "beam-type collision-induced dissociation")}]
    path = write_mzml(tmp_path / "a.mzML", scans)
    text = path.read_text()
    # give the second ETD scan the supplemental HCD that Thermo writes for EThcD
    extra = ('<cvParam cvRef="MS" accession="MS:1002678" '
             'name="supplemental beam-type collision-induced dissociation" value=""/>')
    first = text.index('name="electron transfer dissociation"', text.index('id="scan=4"'))
    end = text.index("/>", first) + 2
    path.write_text(text[:end] + extra + text[end:])
    t = MzmlFile(path).scans()
    assert list(t.select(activation="ETD")) == [2]
    assert list(t.select(activation="EThcD")) == [3]
    assert list(t.select(activation="HCD")) == [4]
    assert list(t.select(activation="dissociation")) == [2, 3, 4]


def test_files_are_identified_and_paths_recorded_as_asked(tmp_path, caplog):
    """Every file's size and checksum go with the spectra; a repeated read finds the files
    (by recorded path, relative to a data root, or by name in a directory) and flags a file
    that changed (data updated between runs)."""
    from hxex.io import read_mzml_source

    data = tmp_path / "data"
    data.mkdir()
    plain = write_mzml(data / "plain.mzML", time_course(n=4))
    indexed = write_mzml(data / "indexed.mzML", time_course(n=4), indexed=True)
    ident = file_identity(plain)
    assert ident == {"name": "plain.mzML", "size": plain.stat().st_size, "algorithm": "sha256",
                     "checksum": hashlib.sha256(plain.read_bytes()).hexdigest()}
    own = file_identity(indexed)  # the converter's checksum, read from the end of the file
    assert own["algorithm"] == "mzml-sha1" and len(own["checksum"]) == 40
    raw = indexed.read_bytes()
    assert own["checksum"] == hashlib.sha1(raw[: raw.index(b"<fileChecksum>") + 14]).hexdigest()

    runs = [MzmlRun("plain.mzML", "WT"), MzmlRun("indexed.mzML", "WT", rep=2)]
    s = read_mzml(runs, [MzmlTarget(ENTRY)], project="p", data_root=data,
                  record_paths="relative")
    assert [r["path"] for r in s.source["runs"]] == ["plain.mzML", "indexed.mzML"]
    assert s.source["files"] == [ident, own] and s.source["record_paths"] == "relative"
    assert read_mzml_source(s.source, data_root=data).source == s.source
    with pytest.raises(MzmlError, match="not found"):
        read_mzml_source(s.source)  # relative paths need the data root

    named = read_mzml([MzmlRun(plain, "WT")], [MzmlTarget(ENTRY)], project="p",
                      record_paths="name")
    assert named.source["runs"][0]["path"] == "plain.mzML"
    assert str(tmp_path) not in json.dumps(named.source)  # nothing about where the data lives
    np.testing.assert_array_equal(read_mzml_source(named.source, directory=data).intensity,
                                  named.intensity)

    full = read_mzml([MzmlRun(plain, "WT")], [MzmlTarget(ENTRY)], project="p")
    assert full.source["runs"][0]["path"] == str(plain)
    plain.write_bytes(plain.read_bytes().replace(b"</mzML>", b"</mzML>\n"))  # updated data
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):
        again = read_mzml_source(full.source)
    assert "has changed since it was read" in caplog.text
    assert again.source["files"] == [{**file_identity(plain), "previous": ident}]
    with pytest.raises(MzmlError, match="has changed"):
        read_mzml_source(full.source, on_change="error")
    with pytest.raises(ValueError, match="on_change"):
        read_mzml_source(full.source, on_change="ignore")
    with pytest.raises(ValueError, match="needs a data_root"):
        read_mzml(runs, [MzmlTarget(ENTRY)], project="p", record_paths="relative")
    with pytest.raises(ValueError, match="not inside the data root"):
        read_mzml([MzmlRun(plain, "WT")], [MzmlTarget(ENTRY)], project="p",
                  data_root=tmp_path / "elsewhere", record_paths="relative")
    with pytest.raises(ValueError, match="record_paths"):
        read_mzml(runs, [MzmlTarget(ENTRY)], project="p", record_paths="absolute")
    # two files of one name in two folders: their names alone cannot tell them apart, and a
    # repeated read from one directory would read one file for both runs
    for sample in ("A", "B"):
        (tmp_path / sample).mkdir()
        write_mzml(tmp_path / sample / "rep1.mzML", time_course(n=2))
    twins = [MzmlRun(tmp_path / x / "rep1.mzML", x) for x in ("A", "B")]
    with pytest.raises(ValueError, match="several files are named rep1.mzML"):
        read_mzml(twins, [MzmlTarget(ENTRY)], project="p", record_paths="name")
    both = read_mzml(twins, [MzmlTarget(ENTRY)], project="p")
    with pytest.raises(MzmlError, match="which were different files"):
        read_mzml_source(both.source, directory=tmp_path / "A")
    # one file in two runs is still one file
    one = read_mzml([MzmlRun(plain, "WT"), MzmlRun(plain, "KO")], [MzmlTarget(ENTRY)],
                    project="p", record_paths="name")
    assert len(read_mzml_source(one.source, directory=data)) == len(one)


def test_a_run_can_replace_the_targets_scan_conditions(tmp_path):
    """A control file acquired with sid=1.00 throughout and a wrong precursor charge, read with
    kinetics files that mark in-source activation with sid=: the run sets its own conditions."""
    etd = ("MS:1000598", "electron transfer dissociation")
    mz, y = profile_envelope(2, 1.0, 1e4)

    def ms2(t, filt, charge):
        return {"mz": mz, "intensity": y, "time": t, "ms_level": 2, "filter": filt,
                "precursor": (777.4, charge, *etd)}

    un = write_mzml(tmp_path / "un.mzML", [ms2(0.1 * k, "sid=1.00 etd", 3) for k in range(3)])
    kin = write_mzml(tmp_path / "kin.mzML", [ms2(0.5 + 0.1 * k, "sid=20.00 etd" if k % 2 else
                                                 "etd", 2) for k in range(6)])
    target = MzmlTarget(ENTRY, ms_level=2, activation="ETD", precursor_charge=2,
                        filter_excludes="sid")
    with pytest.raises(MzmlError, match="no spectra"):  # the target's conditions miss the control
        read_mzml([MzmlRun(un, "S", time=0.0)], [target], project="p")
    control = MzmlRun(un, "S", time=0.0, filter_excludes=None, precursor_charge=None)
    s = read_mzml([control, MzmlRun(kin, "S")], [target], project="p")
    assert list(s.time[:1]) == [0.0] and s.spectrum_id[0].endswith("scans0-2")  # all 3 summed
    assert len(s) == 1 + 3  # the kinetics file keeps the target's conditions: no sid scans
    assert control.conditions(target) == {
        "activation": "ETD", "precursor_mz": None, "precursor_charge": None,
        "filter_contains": None, "filter_excludes": None}
    # recorded with the read, and only the conditions that were set
    assert s.source["runs"][0] == {**MzmlRun(str(un), "S", time=0.0).to_dict(),
                                   "filter_excludes": None, "precursor_charge": None}
    assert "filter_excludes" not in s.source["runs"][1]
    assert MzmlRun.from_dict(s.source["runs"][0]) == dataclasses.replace(control, path=str(un))
    from hxex.io import read_mzml_source
    np.testing.assert_array_equal(read_mzml_source(s.source).intensity, s.intensity)
    with pytest.raises(ValueError, match="precursor_charge"):
        MzmlRun(un, "S", precursor_charge="any")


def test_result_tables_name_the_fragment_and_precursor(tmp_path):
    """Results of an mzML read carry how each measurement's scans were chosen."""
    from hxex.fit import FitConfig
    from hxex.io import open_bundle
    from hxex.model import Backend
    from hxex.noise import NoiseConfig
    from hxex.picking import PickerConfig
    from hxex.pipeline import RunConfig, run
    from hxex.report import Results, spectra_table

    path = write_mzml(tmp_path / "f.mzML", time_course(n=6, ms2_every=2))
    frag = MzmlTarget(dataclasses.replace(ENTRY, extra={"fragment": "c:10"}), ms_level=2,
                      activation="ETD", precursor_mz=1012.0, precursor_charge=20)
    spectra = read_mzml([MzmlRun(path, "WT")], [frag, MzmlTarget(ENTRY)], project="p")
    cfg = RunConfig(picker=PickerConfig(zero_filling=3, noise_threshold=100.0), quality=None,
                    fit=FitConfig(k_min=1, k_max=1, adam_steps=50, n_restarts=1,
                                  backend=Backend("cpu", "float64"),
                                  noise=NoiseConfig("gaussian", percent=3.0)))
    res = run(spectra, cfg, out=tmp_path / "b", keep_spectra=False)
    with open_bundle(tmp_path / "b") as b:
        from_bundle = Results.from_bundle(b)
    for results in (Results.from_run(res), from_bundle):
        t = spectra_table(results)
        ms2 = t["ms_level"] == 2
        assert ms2.sum() == 3 and (~ms2).sum() == 6
        assert set(t["fragment"][ms2]) == {"c:10"} and set(t["fragment"][~ms2]) == {""}
        assert set(t["activation"][ms2]) == {"ETD"} and set(t["precursor_charge"][ms2]) == {20}
        assert set(t["precursor_mz"][ms2]) == {1012.0} and np.isnan(t["precursor_mz"][~ms2]).all()
        assert set(t["ion_type"][ms2]) == {"c"} and set(t["ion_type"][~ms2]) == {""}
        assert set(t["condition"][ms2]) == {"ETD"} and set(t["condition"][~ms2]) == {""}
        # the window's tree names the fragment series by its ion, not by a series number, and
        # filters by MS level and ion type (results_tree has no Qt)
        from hxex.gui.results_tree import peptides, shown

        (pep,) = peptides(results)
        z = ENTRY.charge
        # grouped by precursor (owner, 2026-11-17): the parent at its charge, then its fragment
        assert pep.charge == z and pep.label.endswith(f" {z}+")
        assert [s.name for s in pep.series] == ["MS1", f"c:10  z={z}  ETD, MS2"]
        assert [s.ms_level for s in pep.series if shown(pep, s, ms_level=2)] == [2]
        assert [s.fragment for s in pep.series if shown(pep, s, ion_type="")] == [""]
        assert [s.fragment for s in pep.series if shown(pep, s, text="c:10")] == ["c:10"]
        # a fragment known only from its scan target is not screened (HISTORY 152)
        from hxex.analysis.screening import screening
        from hxex.picking.screen import SCREEN_SCORES

        flagged = dataclasses.replace(results, binned=dataclasses.replace(
            results.binned, **{n: np.full(len(results.binned), 0.9) for n in SCREEN_SCORES}))
        removed = screening(flagged, "loose").remove
        assert not removed[ms2].any() and removed[~ms2].all()
        # nor are its scores measured: a fragment's screens are empty (not assessed)
        b = results.binned
        frag_rows = np.isin(b.data_id, t["data_id"][ms2])
        for name in SCREEN_SCORES:
            assert np.isnan(getattr(b, name)[frag_rows]).all()
        assert np.isfinite(b.screen_beyond_reach[~frag_rows]).any()
        # uptake.csv names each series' ion and precursor as spectra.csv does
        from hxex.report import uptake_table

        u = uptake_table(results)
        frag_up = u["fragment"] == "c:10"
        assert frag_up.any() and (~frag_up).any()
        assert set(u["ion_type"][frag_up]) == {"c"} and set(u["ms_level"][frag_up]) == {2}
        assert set(u["precursor_charge"][frag_up]) == {20}
        assert set(u["ms_level"][~frag_up]) == {1}
        names = list(u)
        assert names.index("fragment") == names.index("charge") + 1


ETD = ("MS:1000598", "electron transfer dissociation")
HCD = ("MS:1000422", "beam-type collision-induced dissociation")


def test_msn_stages_parent_and_preactivation(tmp_path):
    """Every stage of an MS3 scan: from several precursors, or from the filter string when only
    the last stage is written (as ThermoRawFileParser does)."""
    def scan(t, level, precursors, filt=""):
        return {"mz": [100.0, 101.0], "intensity": [1.0, 2.0], "time": t, "ms_level": level,
                "precursors": precursors, "filter": filt}

    path = write_mzml(tmp_path / "ms3.mzML", [
        scan(0.1, 2, [(500.0, 2, *ETD)], "FTMS + p ESI Full ms2 500.0000@etd25.00 [100-900]"),
        scan(0.2, 3, [(500.0, 2, *ETD)],
             "FTMS + p ESI Full ms3 500.0100@hcd15.00 500.0000@etd25.00 [100-900]"),
        scan(0.3, 3, [(600.0, 2, "MS:1000598", "electron transfer dissociation")],
             "FTMS + p ESI sa Full ms3 600.0100@hcd20.00 600.0000@etd50.00@hcd25.00 [100-900]"),
        scan(0.4, 3, [(700.0, 2, *HCD), (650.0, 2, *ETD)]),  # written stage by stage
        scan(0.5, 3, [(500.0, 2, *ETD)]),  # earlier stage not stated
        {"mz": [100.0], "intensity": [1.0], "time": 0.6},
    ])
    t = MzmlFile(path).scans()
    assert list(t.parent_mz[:4]) == [500.0, 500.01, 600.01, 700.0]
    assert np.isnan(t.parent_mz[4:]).all() and list(t.preactivation[4:]) == ["?", ""]
    assert list(t.preactivation[:4]) == ["", HCD[1], HCD[1], HCD[1]]
    assert list(t.preactivation_energy[1:4]) == [15.0, 20.0, 20.0]
    assert list(t.energy[:2]) == [20.0, 20.0]  # the last stage's, as the precursor states it
    # the parent window: written for MS2 and for stage-by-stage MS3, not in a filter string
    assert (t.parent_lower[0], t.parent_upper[0]) == (497.5, 501.5)
    assert np.isnan(t.parent_lower[1]) and t.parent_lower[3] == 697.5
    assert list(t.select(ms_level=3, preactivation="HCD")) == [1, 2, 3]
    assert list(t.select(preactivation="none", ms_level=2)) == [0]
    assert list(t.select(preactivation="collision")) == [1, 2, 3]  # free text, as activation
    assert list(t.select(parent_mz=(499.5, 500.2))) == [0, 1]  # overlap, else within tolerance
    assert list(t.select(parent_mz=(699.0, 701.0))) == [3]
    assert list(t.select(parent_mz=(640.0, 660.0))) == []  # the last stage is not the parent
    assert MzmlFile(path).scan(3).stages[0].mz == 700.0


def test_filter_stages():
    from hxex.io.mzml import filter_stages

    st = filter_stages("FTMS + p ESI sa Full ms3 468.9100@hcd20.00 468.9000@etd50.00@hcd25.00 "
                       "[129.0000-948.0000]")
    assert [s.mz for s in st] == [468.91, 468.9] and [s.energy for s in st] == [20.0, 50.0]
    assert st[0].activation == (HCD[1],)
    assert st[1].activation == (ETD[1], "supplemental " + HCD[1])
    assert filter_stages("FTMS + p ESI Full ms [100.0000-2000.0000]") == ()
    assert len(filter_stages("ITMS + c ESI d Full ms2 445.12@cid35.00 [110.00-900.00]")) == 1


def test_fragments_take_the_scans_of_their_own_parent(tmp_path, caplog):
    """A bottom-up file with several precursors of the same charge: each fragment target selects
    the scans whose parent isolation overlaps its own parent's m/z range."""
    from hxex.fragments import fragment_targets, parent_mz_range
    from hxex.io.mzml import target_scans

    lo, hi = parent_mz_range(ENTRY)
    other = hi + 30.0

    def ms(t, level, pmz, filt=""):
        prec = [(pmz, CHARGE, *ETD)]
        return {"mz": [100.0], "intensity": [1.0], "time": t, "ms_level": level,
                "precursors": prec, "filter": filt}

    path = write_mzml(tmp_path / "bu.mzML", [
        ms(0.1, 2, lo + 0.5), ms(0.2, 2, other),
        ms(0.3, 3, lo + 0.5, f"FTMS + p ESI Full ms3 {lo + 0.51:.4f}@hcd10.00 "
                             f"{lo + 0.5:.4f}@etd25.00 [100-900]"),
        ms(0.4, 3, other, f"FTMS + p ESI Full ms3 {other:.4f}@hcd10.00 {other:.4f}@etd25.00 "
                          "[100-900]"),
        ms(0.5, 3, lo + 0.5),  # earlier stage not stated
    ])
    table, run, config = MzmlFile(path).scans(), MzmlRun(path, "S"), MzmlConfig()
    ms2 = fragment_targets(ENTRY, "c:3:1", activation="ETD")[0]
    assert ms2.parent_mz == (lo, hi)
    assert list(target_scans(table, run, ms2, config)) == [0]
    anyp = fragment_targets(ENTRY, "c:3:1", activation="ETD", parent_mz=None)[0]
    assert list(target_scans(table, run, anyp, config)) == [0, 1]  # any precursor of charge 2
    ms3 = fragment_targets(ENTRY, "c:3:1", ms_level=3, preactivation="HCD")[0]
    with caplog.at_level(logging.WARNING):
        assert list(target_scans(table, run, ms3, config)) == [2]
    assert "1 MS3 scans do not state their earlier stages" in caplog.text
    from hxex.io.mzml import target_label

    assert target_label(ms3).endswith("-ms3-pre:HCD-pz2") and "ms" not in target_label(ms2)
    assert MzmlTarget.from_dict(ms3.to_dict()) == ms3
    assert "parent_mz" not in MzmlTarget(ENTRY).to_dict()  # older records stay as they were
    with pytest.raises(ValueError, match="parent_mz"):
        fragment_targets(ENTRY, "c:3:1", parent_mz="own")
    with pytest.raises(ValueError, match="range"):
        MzmlTarget(ENTRY, parent_mz=(5.0, 1.0))


def test_a_rows_precursor_mz_takes_only_the_scans_isolated_at_it(tmp_path):
    """A targeted method's isolation m/z (the peptide table's ``precursor_mz``) in place of the
    overlap test: two precursors inside the parent's range are both taken by the overlap test,
    only the one isolated at the row's m/z by ``parent_precursor`` (within precursor_mz_tol);
    rows whose value finds no scan are named (HISTORY pending)."""
    from hxex.fragments import fragment_targets, parent_mz_range
    from hxex.io.mzml import target_scans, unmatched_precursors

    lo, hi = parent_mz_range(ENTRY)
    mine, near = round(lo + 0.5, 4), round(lo + 0.9, 4)  # both inside the parent's range

    def ms(t, level, pmz, filt=""):
        return {"mz": [100.0], "intensity": [1.0], "time": t, "ms_level": level,
                "precursors": [(pmz, CHARGE, *ETD)], "filter": filt}

    path = write_mzml(tmp_path / "t.mzML", [
        ms(0.1, 2, mine), ms(0.2, 2, near), ms(0.3, 2, mine + 0.008),
        ms(0.4, 3, mine, f"FTMS + p ESI Full ms3 {mine:.4f}@hcd5.00 {mine:.4f}@etd25.00 "
                         "[100-900]"),
        ms(0.5, 3, mine),  # earlier stage not stated: never taken by its parent
    ])
    table, run, config = MzmlFile(path).scans(), MzmlRun(path, "S"), MzmlConfig()
    overlap = fragment_targets(ENTRY, "c:3:1", activation="ETD")[0]
    assert list(target_scans(table, run, overlap, config)) == [0, 1, 2]
    ms2 = fragment_targets(ENTRY, "c:3:1", activation="ETD", parent_precursor=mine)[0]
    assert ms2.parent_mz is None and ms2.parent_precursor == mine
    assert list(target_scans(table, run, ms2, config)) == [0, 2]  # 0.008 m/z: within 0.01
    assert list(target_scans(table, run, ms2, MzmlConfig(precursor_mz_tol=0.005))) == [0]
    ms3 = fragment_targets(ENTRY, "c:3:1", ms_level=3, preactivation="HCD",
                           parent_precursor=mine)[0]
    assert list(target_scans(table, run, ms3, config)) == [3]
    assert MzmlTarget.from_dict(ms2.to_dict()) == ms2
    assert "parent_precursor" not in overlap.to_dict()  # older records stay as they were
    with pytest.raises(ValueError, match="precursor_mz_tol"):
        MzmlConfig(precursor_mz_tol=-1.0)
    # a row whose value finds no scan in any condition is named; one that finds some is not
    absent = fragment_targets(ENTRY, "c:3:1", activation="ETD", parent_precursor=lo - 3.0)
    targets = [ms2, *absent, overlap]
    found = [len(target_scans(table, run, t, config)) > 0 for t in targets]
    named = unmatched_precursors(table, targets, [True] * len(targets), found)
    assert len(named) == 1 and f"(precursor_mz {lo - 3.0:.4f})" in named[0]
    ms1_only = write_mzml(tmp_path / "ms1.mzML", time_course(n=2))
    assert unmatched_precursors(MzmlFile(ms1_only).scans(), absent, [True], [False]) == []


def test_usable_from_is_on_the_acquisition_clock(tmp_path, caplog):
    """A run's usable_from leaves out its scans before that scan time; time_offset moves only
    the spectra's times (the exchange clock); MzmlConfig.min_time is a scan time too."""
    path = write_mzml(tmp_path / "k.mzML", time_course(n=6))  # scans at 30 to 180 s
    target = MzmlTarget(ENTRY)
    run = MzmlRun(path, "WT", time_offset=100.0, usable_from=75.0)
    got = read_mzml([run], [target], project="p")
    assert list(got.time) == [190.0, 220.0, 250.0, 280.0]  # scans 90-180 s, plus 100 s
    both = read_mzml([run], [target], project="p", config=MzmlConfig(min_time=125.0))
    assert list(both.time) == [250.0, 280.0]  # the later of the two starts, both scan times
    assert got.source["runs"][0]["usable_from"] == 75.0
    assert MzmlRun.from_dict(run.to_dict()) == MzmlRun(str(path), "WT", time_offset=100.0,
                                                       usable_from=75.0)
    assert "usable_from" not in MzmlRun(path, "WT").to_dict()  # older records stay as they were
    # a run with a fixed time: the start applies within the retention window as well
    fixed = MzmlRun(path, "WT", time=60.0, usable_from=100.0)
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):
        summed = read_mzml([fixed], [MzmlTarget(ENTRY, rt_window=(50.0, 160.0))], project="p")
    assert len(summed) == 1 and summed.spectrum_id[0].endswith("scans3-4")  # 120 and 150 s
    assert "usable_from = 100 s cuts the retention window of 1 target(s)" in caplog.text
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):  # a window after it: silent
        read_mzml([fixed], [MzmlTarget(ENTRY, rt_window=(110.0, 160.0))], project="p")
    assert "usable_from" not in caplog.text


# --- audit fixes: arrays, ids, recorded names, charges, sampling ------------------------------

def test_empty_and_damaged_binary_arrays(tmp_path):
    scans = time_course(n=2)
    scans[1] = {"mz": [], "intensity": [], "time": 1.0}
    path = write_mzml(tmp_path / "e.mzML", scans)
    # an empty <binary></binary> with zlib declared (as some writers write an empty scan)
    empty = base64.b64encode(zlib.compress(b"")).decode()
    text = path.read_text()
    assert text.count(f"<binary>{empty}</binary>") == 2
    path.write_text(text.replace(f"<binary>{empty}</binary>", "<binary></binary>"))
    got = list(iter_scans(path))
    assert len(got) == 2 and len(got[1].mz) == 0 and len(got[1].intensity) == 0
    assert got[1].mz.dtype == np.float64
    # damaged payloads name the scan instead of escaping as zlib or base64 errors
    first = base64.b64encode(zlib.compress(np.asarray(scans[0]["mz"]).tobytes())).decode()
    assert text.count(first) == 1
    for bad in ("not base64!!", base64.b64encode(b"not zlib data").decode()):
        path.write_text(text.replace(first, bad))
        with pytest.raises(MzmlError, match=r"scan 0 \(scan=1\): an array cannot be decoded"):
            list(iter_scans(path))


def test_spectrum_ids_must_be_unique(tmp_path):
    """Two runs with one sample and file name (replicates in sibling directories) would give
    the same ids, as would time windows that select the same scans twice."""
    scans = time_course(n=3)
    (tmp_path / "rep1").mkdir()
    (tmp_path / "rep2").mkdir()
    a = write_mzml(tmp_path / "rep1" / "run.mzML", scans)
    b = write_mzml(tmp_path / "rep2" / "run.mzML", scans)
    with pytest.raises(MzmlError, match="not unique") as info:
        read_mzml([MzmlRun(a, "WT"), MzmlRun(b, "WT", rep=2)], [MzmlTarget(ENTRY)], project="p")
    message = str(info.value)
    assert "run 0 (WT, rep 1, " in message and "run 1 (WT, rep 2, " in message
    assert str(b) in message and "same sample and file name" in message
    ok = read_mzml([MzmlRun(a, "WT"), MzmlRun(b, "WT2")], [MzmlTarget(ENTRY)], project="p")
    assert len(ok) == 6 and len(set(ok.spectrum_id)) == 6
    twice = MzmlConfig(group="windows", windows=[(0, 1000), (0, 1000)])
    with pytest.raises(MzmlError, match="not unique.*run 0.*selected more than once"):
        read_mzml([MzmlRun(a, "WT")], [MzmlTarget(ENTRY)], project="p", config=twice)


def test_run_paths_recorded_on_windows_are_found_by_name(tmp_path):
    from hxex.io import kinetics_spectra, read_mzml_source

    kin = write_mzml(tmp_path / "kin.mzML", time_course(n=3))
    s = read_mzml([MzmlRun(kin, "WT")], [MzmlTarget(ENTRY)], project="p")
    src = json.loads(json.dumps(s.source))
    src["runs"][0]["path"] = r"C:\data\hdx\kin.mzML"  # the record of a read made on Windows
    assert kinetics_spectra(src, s.spectrum_id).all()
    again = read_mzml_source(src, directory=tmp_path)
    np.testing.assert_array_equal(again.intensity, s.intensity)
    assert again.source["runs"][0]["path"] == r"C:\data\hdx\kin.mzML"
    del src["files"]  # an older record without the file names: the name comes from the path
    assert kinetics_spectra(src, s.spectrum_id).all()
    assert len(read_mzml_source(src, directory=tmp_path)) == len(s)


def test_precursor_charge_is_that_of_its_own_stage(tmp_path):
    hcd = ("MS:1000422", "beam-type collision-induced dissociation")
    etd = ("MS:1000598", "electron transfer dissociation")
    scans = time_course(n=1)
    scans.append({"mz": scans[0]["mz"], "intensity": scans[0]["intensity"], "time": 0.6,
                  "ms_level": 3, "precursors": [(1012.0, 3, *hcd), (1012.0, 7, *etd)]})
    path = write_mzml(tmp_path / "ms3.mzML", scans)
    assert list(iter_scans(path))[1].precursor_charge == 7
    charge7 = '<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="7"/>'
    text = path.read_text()
    assert text.count(charge7) == 1
    path.write_text(text.replace(charge7, ""))  # the last stage states no charge
    scan = list(iter_scans(path))[1]
    assert scan.precursor_charge == 0 and scan.precursor_mz == 1012.0 and len(scan.stages) == 2


def test_sampling_scans_that_share_one_time(tmp_path):
    from hxex.io.mzml import _sample_log

    picks = _sample_log(np.full(10, 5.0), 4)
    assert picks[0] == 0 and picks[-1] == 9 and len(picks) <= 4 and len(set(picks)) == len(picks)
    assert list(_sample_log(np.full(3, 5.0), 4)) == [0, 1, 2]
    path = write_mzml(tmp_path / "same.mzML", time_course(n=6, step=0.0))
    s = read_mzml([MzmlRun(path, "WT")], [MzmlTarget(ENTRY)], project="p",
                  config=MzmlConfig(max_spectra=3))
    assert 2 <= len(s) <= 3 and s.spectrum_id[0].endswith("scan0")
    assert s.spectrum_id[-1].endswith("scan5")


def test_window_filter_and_distinct_tests_match_the_plain_ones():
    from hxex.io.mzml import ScanTable, _activation_match, in_windows, merge_windows

    rng = np.random.default_rng(0)
    windows = [(500.0, 502.0), (501.5, 503.0), (510.0, 510.0), (499.0, 499.5), (520.0, 521.0)]
    merged = merge_windows(windows)
    assert merged[0].tolist() == [499.0, 500.0, 510.0, 520.0]
    assert merged[1].tolist() == [499.5, 503.0, 510.0, 521.0]
    mz = np.concatenate([rng.uniform(495, 525, 2000), [499.0, 503.0, 510.0, 521.0, 521.01]])
    plain = np.zeros(len(mz), dtype=bool)
    for lo, hi in windows:
        plain |= (mz >= lo) & (mz <= hi)
    assert np.array_equal(in_windows(mz, merged), plain)  # any order, ends inclusive
    assert not in_windows(mz, merge_windows([])).any()
    # select's activation tests on distinct values give what the row-by-row test gives
    names = np.array(["electron transfer dissociation",
                      "electron transfer dissociation;supplemental beam-type collision-induced "
                      "dissociation", "beam-type collision-induced dissociation", ""])
    column = names[rng.integers(0, len(names), 50)]
    n = len(column)
    table = ScanTable(
        index=np.arange(n), id=np.array([f"s{i}" for i in range(n)]),
        ms_level=np.full(n, 2), time=np.arange(n, dtype=float),
        filter=np.array(["FTMS + p" if i % 3 else "FTMS + p sid=20" for i in range(n)]),
        precursor_mz=np.full(n, 500.0), precursor_charge=np.full(n, 2), activation=column,
        centroid=np.zeros(n, dtype=int), isolation_lower=np.full(n, np.nan),
        isolation_upper=np.full(n, np.nan), energy=np.full(n, np.nan),
        parent_mz=np.full(n, 500.0), parent_lower=np.full(n, np.nan),
        parent_upper=np.full(n, np.nan), preactivation=np.full(n, ""),
        preactivation_energy=np.full(n, np.nan))
    for act in ("ETD", "EThcD", "HCD", "beam-type"):
        assert np.array_equal(table.select(activation=act),
                              np.flatnonzero(_activation_match(column, act)))
    assert np.array_equal(table.select(filter_excludes="sid="), np.flatnonzero(np.arange(n) % 3))


def test_fragments_take_their_parents_retention_time(tmp_path):
    """In an LC run (a fixed time) a fragment's retention time is its parent's: the
    back-exchange happened to the parent on the column. In a kinetics run no spectrum has one."""
    from hxex.fragments import fragment_targets, parent_mz_range

    lo, _ = parent_mz_range(ENTRY)
    scans = time_course(n=4, start=1.0, step=0.5)  # MS1 at 60, 90, 120 and 150 s
    scans.append({"mz": np.linspace(100.0, 1500.0, 3000), "intensity": np.ones(3000),
                  "time": 2.45, "ms_level": 2, "precursors": [(lo + 0.5, CHARGE, *ETD)],
                  "filter": ""})  # the only MS2 scan, at 147 s
    path = write_mzml(tmp_path / "lc.mzML", scans)
    window = (60.0, 150.0)
    targets = ([MzmlTarget(ENTRY, rt_window=window)]
               + fragment_targets(ENTRY, "c:3:1", activation="ETD", rt_window=window))
    s = read_mzml([MzmlRun(path, "WT", time=60.0)], targets, project="p")
    assert len(s) == 2 and list(s.data_id) == [0, 1]
    assert np.isfinite(s.rt[0]) and s.rt[0] < 2.4 and s.rt[1] == s.rt[0]
    # the fragment first (a hand-made target list): its own scans' time
    backwards = read_mzml([MzmlRun(path, "WT", time=60.0)], targets[::-1], project="p")
    assert backwards.rt[0] == pytest.approx(2.45) and backwards.rt[1] == s.rt[0]
    kinetics = read_mzml([MzmlRun(path, "WT")], targets, project="p")
    assert np.isnan(kinetics.rt).all()


def test_a_control_run_has_a_role_and_no_time(tmp_path):
    from hxex.io import kinetics_spectra

    kin = write_mzml(tmp_path / "kin.mzML", time_course(n=4, ms2_every=2))
    un = write_mzml(tmp_path / "un.mzML", time_course(n=2, ms2_every=2))
    td = write_mzml(tmp_path / "td.mzML", time_course(n=2, ms2_every=2))
    runs = [MzmlRun(un, "WT", role="undeut"), MzmlRun(td, "WT", role="fulldeut", time=97200.0),
            MzmlRun(kin, "WT")]
    assert [r.fixed for r in runs] == [True, True, False]
    s = read_mzml(runs, [MzmlTarget(ENTRY)], project="p")
    assert list(s.role) == ["undeut", "fulldeut", "", "", "", ""]
    assert np.isnan(s.time[0]) and s.time[1] == 97200.0 and np.isfinite(s.time[2:]).all()
    assert kinetics_spectra(s.source, s.spectrum_id).tolist() == [False, False] + [True] * 4
    assert s.source["runs"][0]["role"] == "undeut" and "role" not in s.source["runs"][2]
    assert MzmlRun.from_dict(runs[1].to_dict()).to_dict() == runs[1].to_dict()
    with pytest.raises(ValueError, match="role must be"):
        MzmlRun(un, "WT", role="TD")


def test_targets_are_read_from_the_runs_of_their_sample(tmp_path):
    """A target whose entry names a sample is read from that sample's runs only; one without a
    sample from every run. A read recorded before targets were tied to samples is repeated as
    it was: every target from every run."""
    from hxex.io import read_mzml_source
    from hxex.io.mzml import SAMPLES_TIE

    a = write_mzml(tmp_path / "a.mzML", time_course(n=3))
    b = write_mzml(tmp_path / "b.mzML", time_course(n=3))
    runs = [MzmlRun(a, "WT"), MzmlRun(b, "M")]
    every = read_mzml(runs, [MzmlTarget(ENTRY)], project="p")
    assert set(every.sample) == {"WT", "M"} and every.source[SAMPLES_TIE] is True
    tied = read_mzml(runs, [MzmlTarget(dataclasses.replace(ENTRY, sample="WT"))], project="p")
    assert set(tied.sample) == {"WT"} and len(tied) == 3
    old = {k: v for k, v in tied.source.items() if k != SAMPLES_TIE}
    assert set(read_mzml_source(old).sample) == {"WT", "M"}
    assert len(read_mzml_source(tied.source)) == 3


def test_the_scan_index_is_what_the_read_makes(tmp_path):
    """hxex check counts exclusion matches on the spectra the read would make, from the scan
    table alone: the same ids, times, roles and labels, also when scans are grouped."""
    from hxex.exclusions import SpectrumIndex
    from hxex.io.mzml import MzmlFile, scan_index_rows

    kin = write_mzml(tmp_path / "c.mzML", time_course(n=6, ms2_every=2))
    un = write_mzml(tmp_path / "un.mzML", time_course(n=2, ms2_every=2))
    runs = [MzmlRun(un, "WT", role="undeut"), MzmlRun(kin, "WT", rep=1, time_offset=5.0)]
    target = MzmlTarget(ENTRY)
    for config in (MzmlConfig(), MzmlConfig(group="every", every=4),
                   MzmlConfig(min_time=50.0, max_spectra=3)):
        read = read_mzml(runs, [target], project="p", config=config)
        rows = []
        for run in runs:
            with MzmlFile(run.path) as f:
                rows += scan_index_rows(f.scans(), run.path.name, run, [target], project="p",
                                        config=config)
        index = SpectrumIndex.from_rows(rows)
        assert list(index.spectrum_id) == list(read.spectrum_id)
        for name in ("sample", "charge", "role", "rep", "label"):
            assert list(getattr(index, name)) == list(getattr(read, name)), name
        np.testing.assert_allclose(index.time, read.time)


# --- retention windows found from the data (find_peak) ------------------------------------------

def _envelope_at(charge, height, center_bin=1.0):
    """The test peptide's profile envelope at ``charge`` (as profile_envelope, any charge)."""
    plan = plan_bins(PEPTIDE, charge)
    mz, y = [], []
    for b, pmz in enumerate(plan.pred_mz):
        h = height * np.exp(-0.5 * ((b - center_bin) / 1.0) ** 2)
        if h < 1:
            continue
        x = pmz + np.arange(-0.012, 0.0121, 0.002)
        mz.append(x)
        y.append(h * np.exp(-0.5 * ((x - pmz) / 0.004) ** 2))
    return np.concatenate(mz), np.concatenate(y)


def lc_run(apex=30.0, other=45.0, sigma=2.0, step=0.25, end=60.0, charges=(2, 3), seed=0):
    """MS1 scans every ``step`` s: the peptide eluting at ``apex`` s (Gaussian, ``sigma``) at each
    of ``charges``, and a taller species on the same bins at ``other`` s (None: none), with a
    little noise."""
    rng = np.random.default_rng(seed)
    scans = []
    for t in np.arange(0.0, end + 1e-9, step):
        parts = []
        for z in charges:
            h = 1e5 * np.exp(-0.5 * ((t - apex) / sigma) ** 2) / z
            if other is not None:
                h += 3e5 * np.exp(-0.5 * ((t - other) / sigma) ** 2) / z
            mz, y = _envelope_at(z, max(h, 2.0))
            parts.append((mz, y * (1 + 0.02 * rng.standard_normal(len(y)))))
        mz = np.concatenate([p[0] for p in parts])
        y = np.concatenate([p[1] for p in parts])
        order = np.argsort(mz)
        scans.append({"mz": mz[order], "intensity": np.clip(y[order], 0, None), "time": t,
                      "unit": "s", "filter": "FTMS + p ESI Full ms"})
    return scans


def _with_rt(entry, rt_min, charge=CHARGE):
    return dataclasses.replace(entry, charge=charge, extra={**dict(entry.extra), "rt": str(rt_min)})


def test_find_peak_sums_the_peptides_own_peak(tmp_path):
    """find_peak (PLAN Next steps 10): near the peptide's rt, the peak nearest that time, not the
    taller species 15 s later on the same bins; the spectrum records its first and last scans'
    times (rt_start, rt_end) and its own retention time; both charge states take one window."""
    path = write_mzml(tmp_path / "lc.mzML", lc_run())
    run = MzmlRun(path=str(path), sample="S", time=60.0)
    targets = [MzmlTarget(_with_rt(ENTRY, 30.5 / 60, z)) for z in (2, 3)]
    found = read_mzml([run], targets, project="p",
                      config=MzmlConfig(find_peak=True, peak_search=30.0))
    assert len(found) == 2
    start, end = 60 * found.rt_start, 60 * found.rt_end
    assert np.all(start > 25) and np.all(end < 35)  # around 30 s, nowhere near 45 s
    assert start[0] == start[1] and end[0] == end[1]  # one window for both charges
    assert np.all(np.abs(60 * found.rt - 30.0) < 1.0)  # the peak's own time, not the table's
    # without find_peak the search range (here the whole run) is summed: the other species too
    plain = read_mzml([run], [MzmlTarget(ENTRY, rt_window=(0.0, 60.0))], project="p")
    assert plain.rt_start[0] == 0.0 and 60 * plain.rt_end[0] == pytest.approx(60.0)
    # the found peak's intensity is a small part of the whole run's (the other species is 3x)
    assert found.intensity[: found.offsets[1]].sum() < 0.25 * plain.intensity.sum()


def test_find_peak_width_smoothing_and_no_signal(tmp_path, caplog):
    """peak_width scales the window; peak_smoothing set in seconds replaces the measured one; a
    peptide with no signal in its search range gets no spectrum (logged); the settings check
    their values."""
    path = write_mzml(tmp_path / "lc.mzML", lc_run(other=None, charges=(2,)))
    run = MzmlRun(path=str(path), sample="S", time=60.0)
    target = MzmlTarget(_with_rt(ENTRY, 30.0 / 60))

    def width(**kw):
        s = read_mzml([run], [target], project="p", config=MzmlConfig(find_peak=True, **kw))
        return 60 * (s.rt_end[0] - s.rt_start[0])
    narrow, wide = width(peak_width=0.25), width(peak_width=1.0)
    assert wide > 1.5 * narrow  # sigma 2 s: half-maximum width about 4.7 s
    assert width(peak_smoothing=1.0) == pytest.approx(width(), abs=1.0)
    with caplog.at_level(logging.INFO, logger="hxex.io.mzml"):
        far = MzmlTarget(_with_rt(ENTRY, 120.0 / 60))  # nothing there (the run ends at 60 s)
        with pytest.raises(MzmlError, match="no spectra"):
            read_mzml([run], [far], project="p", config=MzmlConfig(find_peak=True))
    for bad in ({"peak_width": 0}, {"peak_search": -1}, {"peak_smoothing": 0}):
        with pytest.raises(ValueError):
            MzmlConfig(**bad)
    # a target without rt (and without its own window) cannot be searched for
    with pytest.raises(MzmlError, match="no rt"):
        read_mzml([run], [MzmlTarget(ENTRY)], project="p", config=MzmlConfig(find_peak=True))


# --- fragment channels find their own peak in each run (find_fragment_peak) ----------------

def _peaks_at(pred, heights):
    """Profile peaks of the given heights at the m/z ``pred`` (as _envelope_at)."""
    mz, y = [], []
    for pmz, h in zip(pred, heights, strict=True):
        if h < 1:
            continue
        x = pmz + np.arange(-0.012, 0.0121, 0.002)
        mz.append(x)
        y.append(h * np.exp(-0.5 * ((x - pmz) / 0.004) ** 2))
    return mz, y


def fragment_lc_run(fragments, apex=30.0, ms2_from=10.0, other=55.0, sigma=2.0, step=0.5,
                    end=60.0, scale=1.0):
    """MS1 scans of the test peptide and ETD MS2 scans of its precursor every ``step`` s (the
    MS2 ones from ``ms2_from`` on: the instrument's schedule), the peptide eluting at ``apex``
    s; in the MS2 scans its ``fragments`` (targets) at their first three bins, and a taller
    species on the first fragment's first bin at ``other`` s (None: none); ``scale`` multiplies
    the peptide's intensity (two runs of one sample must differ: copies are refused)."""
    from hxex.fragments import parent_mz_range

    lo, _ = parent_mz_range(ENTRY)
    preds = [plan_bins(t.entry.peptide, t.entry.charge, modification=t.entry.modification
                       ).pred_mz[:3] for t in fragments]
    scans = []
    for t in np.arange(0.0, end + 1e-9, step):
        h = scale * 1e5 * np.exp(-0.5 * ((t - apex) / sigma) ** 2)
        mz, y = _envelope_at(CHARGE, max(h, 2.0))
        scans.append({"mz": mz, "intensity": y, "time": t, "unit": "s",
                      "filter": "FTMS + p ESI Full ms"})
        if t < ms2_from - 1e-9:
            continue
        mz, y = [], []
        for k, pred in enumerate(preds):
            heights = h * np.array([1.0, 0.55, 0.2])
            if k == 0 and other is not None:
                heights[0] += 3e5 * np.exp(-0.5 * ((t - other) / sigma) ** 2)
            a, b = _peaks_at(pred, heights)
            mz += a
            y += b
        mz = np.concatenate(mz) if mz else np.array([100.0])
        y = np.concatenate(y) if y else np.array([0.0])
        order = np.argsort(mz)
        scans.append({"mz": mz[order], "intensity": y[order], "time": t + 0.01, "unit": "s",
                      "ms_level": 2, "filter": "FTMS + p ESI d Full ms2 etd",
                      "precursors": [(lo + 0.5, CHARGE, *ETD)]})
    return scans


def test_fragment_channels_find_their_peak_in_each_run(tmp_path, caplog):
    """find_fragment_peak (PLAN Next steps 25): the fragments of one precursor sum the scans of
    their channel's own elution peak, found on the whole ladder near the parent's rt, also where
    the peak lies outside the window the peptide table gives (retention moved in that run), and
    not the other species on one fragment's bin; a run whose MS2 schedule starts within the peak
    flags its spectra elution_cut; a run's own table row keeps its window; without the setting
    the window is summed."""
    from hxex.fragments import fragment_targets

    parent = dataclasses.replace(_with_rt(ENTRY, 36.0 / 60), extra={
        **dict(_with_rt(ENTRY, 36.0 / 60).extra), "rt_start": str(34.0 / 60),
        "rt_end": str(60.0 / 60)})
    frags = fragment_targets(parent, "c:2-4:1", activation="ETD", rt_window=(34.0, 60.0))
    targets = [MzmlTarget(parent, rt_window=(34.0, 60.0))] + frags
    moved = write_mzml(tmp_path / "moved.mzML", fragment_lc_run(frags))
    late = write_mzml(tmp_path / "late.mzML", fragment_lc_run(frags, ms2_from=29.5, scale=0.9))
    runs = [MzmlRun(path=str(moved), sample="S", time=60.0),
            MzmlRun(path=str(late), sample="S", time=120.0)]
    config = MzmlConfig(find_fragment_peak=True)
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):
        found = read_mzml(runs, targets, project="p", config=config)
    is_frag = np.array(["ion_type" in m for m in found.modification])
    start, end = 60 * found.rt_start, 60 * found.rt_end
    first = is_frag & (found.time == 60.0)
    assert first.sum() == 3
    assert np.all(start[first] > 24) and np.all(end[first] < 36)  # the peak at 30 s, not 55 s
    assert len(set(start[first])) == 1 and len(set(end[first])) == 1  # one window per channel
    assert np.all(start[~is_frag] == 34.0)  # the parent keeps its own window
    # fragment_peak_width scales the fragments' window (wider than peak_width by default)
    narrow = read_mzml(runs[:1], targets, project="p",
                       config=MzmlConfig(find_fragment_peak=True, fragment_peak_width=0.5))
    frag_narrow = np.array(["ion_type" in m for m in narrow.modification])
    assert (np.ptp([narrow.rt_start[frag_narrow][0], narrow.rt_end[frag_narrow][0]])
            < 0.7 * (found.rt_end[first][0] - found.rt_start[first][0]))
    with pytest.raises(ValueError, match="fragment_peak_width"):
        MzmlConfig(fragment_peak_width=0)
    # the acquisition cut the second run's peak: its fragment spectra only
    cut = set(found.source["fragment_peaks"]["elution_cut"])
    second = is_frag & (found.time == 120.0)
    assert cut == set(found.spectrum_id[second]) and len(cut) == 3
    assert "flagged elution_cut" in caplog.text
    from hxex.io.mzml import elution_cut_spectra

    assert elution_cut_spectra(found.source) == sorted(cut)
    # without the setting: the table's window
    plain = read_mzml(runs[:1], targets, project="p")
    assert np.all(60 * plain.rt_start == pytest.approx(34.0, abs=0.1))
    assert "fragment_peaks" not in plain.source
    # a run's own row keeps its window
    own = [dataclasses.replace(t, entry=dataclasses.replace(t.entry, extra={
        **dict(t.entry.extra), "run": "moved.mzML"})) for t in frags]
    kept = read_mzml(runs[:1], [targets[0]] + own, project="p", config=config)
    is_frag = np.array(["ion_type" in m for m in kept.modification])
    assert np.all(60 * kept.rt_start[is_frag] == pytest.approx(34.0, abs=0.1))
    # the checks of hxex check plan the channel over its search range
    from hxex.io.mzml import scan_index_rows

    rows = scan_index_rows(MzmlFile(moved).scans(), "moved.mzML", runs[0], targets,
                           project="p", config=config)
    assert len(rows) == 4
    # a fragment without a parent rt or window cannot be searched for
    bare = fragment_targets(ENTRY, "c:3:1", activation="ETD")
    with pytest.raises(MzmlError, match="no rt to look near"):
        read_mzml(runs[:1], bare, project="p", config=config)
    # the flag reaches the results and spectra.csv
    import csv

    from hxex import load_results
    from hxex.fit import FitConfig
    from hxex.model import Backend
    from hxex.noise import NoiseConfig
    from hxex.pipeline import RunConfig, run
    from hxex.report.tables import write_tables

    fit = FitConfig(k_max=1, adam_steps=40, n_restarts=1, backend=Backend("cpu", "float64"),
                    noise=NoiseConfig("gaussian", percent=3.0))
    run(found, RunConfig(fit=fit), out=tmp_path / "b")
    loaded = load_results(tmp_path / "b")
    flagged = set(np.asarray(loaded.quality.spectrum_id)[loaded.quality.elution_cut])
    assert flagged == cut
    write_tables(loaded, tmp_path / "t")
    rows = list(csv.DictReader(open(tmp_path / "t" / "spectra.csv")))
    assert {r["spectrum_id"] for r in rows if "elution_cut" in r["flags"]} == cut


# --- audit 2026-11-01, Session A: damaged or edited files, run settings --------------------

def test_a_stale_index_falls_back_to_reading_through(tmp_path, caplog):
    """An indexed file whose bytes shifted after it was indexed (an editor's line endings, a
    text-mode transfer) is read through the file with a warning, not a traceback
    (Readers 9)."""
    scans = time_course(n=4)
    path = write_mzml(tmp_path / "i.mzML", scans, indexed=True)
    raw = path.read_bytes()
    path.write_bytes(raw.replace(b"?>", b"?>\r\n<!-- edited by hand -->\r\n", 1))
    f = MzmlFile(path)
    assert f._index_offsets()  # the index is still there
    every = list(iter_scans(path))
    with caplog.at_level(logging.WARNING):
        got = f.read_scans([0, 2])
    assert "does not point at a spectrum" in caplog.text and "convert it again" in caplog.text
    assert sorted(got) == [0, 2]
    np.testing.assert_array_equal(got[2].mz, every[2].mz)
    assert not f._index_offsets()  # given up: later reads go through the file at once
    caplog.clear()
    one = f.scan(3)
    assert one.index == 3 and caplog.text == ""
    # a spectrum removed by hand: the offsets land on other spectra (the index list's own
    # offset kept right, as an editor that rewrites the index would)
    path = write_mzml(tmp_path / "j.mzML", scans, indexed=True)
    raw = path.read_bytes()
    first = raw.index(b"<spectrum ")
    second = raw.index(b"<spectrum ", first + 1)
    raw = raw[:first] + raw[second:]
    import re

    old = re.search(rb"<indexListOffset>(\d+)</indexListOffset>", raw).group(1)
    raw = raw.replace(b"<indexListOffset>" + old,
                      b"<indexListOffset>%d" % raw.index(b"<indexList "))
    path.write_bytes(raw)
    g = MzmlFile(path)
    assert g._index_offsets()
    with caplog.at_level(logging.WARNING):
        got = g.read_scans([0, 1])
    assert "the index points at scan 1" in caplog.text
    assert sorted(got) == [1] and list(got[1].mz) == list(every[1].mz)  # scan 0 is gone
    # a stale index list offset: no index is found, the file is read through at once
    path = write_mzml(tmp_path / "k.mzML", scans, indexed=True)
    raw = path.read_bytes()
    path.write_bytes(raw[:first] + raw[second:])
    assert not MzmlFile(path)._index_offsets()
    assert sorted(MzmlFile(path).read_scans([0, 1])) == [1]


def test_run_names_from_windows_paths(tmp_path):
    """A run recorded on Windows is named by its file name on any system, so the peptide
    table's run column still finds it (Readers 20)."""
    from hxex.io.mzml import run_name, target_applies

    run = MzmlRun(r"C:\data\hdx\D_60s_01.raw", "WT", time=60.0)
    assert run_name(run) == "D_60s_01.raw"
    own = MzmlTarget(dataclasses.replace(ENTRY, extra={"run": "D_60s_01.raw"}))
    assert target_applies(own, run)
    other = MzmlTarget(dataclasses.replace(ENTRY, extra={"not_runs": "D_60s_01.raw"}))
    assert not target_applies(other, run)


def test_activation_with_spaces_matches(tmp_path):
    """``activation = "ETD "`` (a space in the setting) selects the ETD scans (Readers 21)."""
    etd = ("MS:1000598", "electron transfer dissociation")
    mz, y = profile_envelope(2, 1.0, 1e4)
    scans = time_course(n=1) + [{"mz": mz, "intensity": y, "time": 2.0, "ms_level": 2,
                                 "precursor": (777.4, 2, *etd)}]
    t = MzmlFile(write_mzml(tmp_path / "a.mzML", scans)).scans()
    assert list(t.select(activation=" ETD ")) == list(t.select(activation="ETD")) == [1]
    assert list(t.select(activation=" transfer ")) == [1]


def test_scans_without_a_spectrum_type_are_warned_about(tmp_path, caplog):
    """Scans that do not say whether they are centroided or profile are summed as profile,
    with one warning per file (Readers 22)."""
    path = write_mzml(tmp_path / "u.mzML", time_course(n=4))
    text = path.read_text()
    assert text.count('name="spectrum type"') == 4
    import re

    path.write_text(re.sub(r'<cvParam cvRef="MS" accession="MS:10001\d\d" name="spectrum type" '
                           r'value=""/>', "", text))
    t = MzmlFile(path).scans()
    assert list(t.centroid) == [-1] * 4
    run = MzmlRun(path, "WT", time=60.0)
    with caplog.at_level(logging.WARNING):
        got = read_mzml([run], [MzmlTarget(ENTRY, rt_window=(0.0, 1e4))], project="p")
    assert len(got) == 1
    assert caplog.text.count("do not say whether they are centroided") == 1


def test_time_offset_is_refused_on_a_fixed_run(tmp_path):
    """``time_offset`` moves the exchange clock of a kinetics run; on a run with a time or a
    role it would be ignored, so it is refused (Readers 23)."""
    with pytest.raises(ValueError, match="time_offset is for kinetics runs"):
        MzmlRun("a.mzML", "WT", time=60.0, time_offset=5.0)
    with pytest.raises(ValueError, match="time_offset is for kinetics runs"):
        MzmlRun("a.mzML", "WT", role="undeut", time_offset=5.0)
    assert MzmlRun("a.mzML", "WT", time=60.0, time_offset=0.0).fixed  # records write 0.0
    assert MzmlRun("a.mzML", "WT", time_offset=5.0).time_offset == 5.0


def test_a_record_short_of_file_entries_is_read(tmp_path):
    """A read record whose ``files`` list is shorter than its runs (edited by hand) is read
    with the missing identities taken as unknown, not a zip error (Readers 33)."""
    from hxex.io import read_mzml_source

    a = write_mzml(tmp_path / "a.mzML", time_course(n=2))
    b = write_mzml(tmp_path / "b.mzML", time_course(n=2))
    s = read_mzml([MzmlRun(a, "WT"), MzmlRun(b, "WT", rep=2)], [MzmlTarget(ENTRY)], project="p")
    src = json.loads(json.dumps(s.source))
    src["files"] = src["files"][:1]
    again = read_mzml_source(src)
    assert len(again) == len(s) and len(again.source["files"]) == 2


def test_an_empty_scan_time_or_ms_level_names_the_scan(tmp_path):
    """A damaged file with an empty scan start time or ms level is an MzmlError naming the
    scan, not a ValueError from float() (Readers 34)."""
    path = write_mzml(tmp_path / "d.mzML", time_course(n=2))
    text = path.read_text()
    path.write_text(text.replace('name="scan start time" value="1.0"',
                                 'name="scan start time" value=""', 1))
    with pytest.raises(MzmlError, match=r"scan 1 \(scan=2\): its scan start time is ''"):
        MzmlFile(path).scans()
    path.write_text(text.replace('name="ms level" value="1"', 'name="ms level" value=""', 1))
    with pytest.raises(MzmlError, match="scan 0 .*its ms level is ''"):
        MzmlFile(path).scans()


def test_arrays_not_read_may_have_their_own_length(tmp_path):
    """ThermoRawFileParser's -N writes the sampled noise m/z, intensity and baseline arrays in
    each spectrum, shorter than its m/z and intensity arrays: they do not make the spectrum
    unreadable, and the noise is read with the scan (for scan_cut; read in m/z windows, the
    nearest point beyond each end is kept); an m/z or intensity array of the wrong length still
    is unreadable."""
    scans = time_course(n=2)
    path = write_mzml(tmp_path / "plain.mzML", scans)
    noise = (_array(np.linspace(300, 2000, 7), "MS:1002743", name="sampled noise m/z array")
             + _array(np.full(7, 1e3), "MS:1002744", name="sampled noise intensity array")
             + _array(np.zeros(7), "MS:1002745", name="sampled noise baseline array"))
    with_noise = tmp_path / "noise.mzML"
    with_noise.write_text(path.read_text().replace("</binaryDataArrayList>",
                                                   noise + "</binaryDataArrayList>"))
    a, b = MzmlFile(path), MzmlFile(with_noise)
    for i in range(2):
        np.testing.assert_array_equal(b.scan(i).mz, a.scan(i).mz)
        np.testing.assert_array_equal(b.scan(i).intensity, a.scan(i).intensity)
        assert a.scan(i).noise is None
        np.testing.assert_array_equal(b.scan(i).noise[0], np.linspace(300, 2000, 7))
        np.testing.assert_array_equal(b.scan(i).noise[1], np.full(7, 1e3))
    windowed = b.read_scans([0], [(900.0, 1000.0)])[0].noise[0]
    np.testing.assert_allclose(windowed, np.linspace(300, 2000, 7)[2:4])
    short = tmp_path / "short.mzML"
    first = _array(scans[0]["intensity"][:5], "MS:1000515", name="intensity array")
    text = path.read_text()
    start = text.index('<binaryDataArray encodedLength', text.index("MS:1000514") - 400)
    stop = text.index("</binaryDataArrayList>")
    short.write_text(text[:start] + _array(scans[0]["mz"], "MS:1000514", name="m/z array")
                     + first + text[stop:])
    with pytest.raises(MzmlError, match="expected"):
        MzmlFile(short).scan(0)


def test_ion_mobility_bins_are_summed(tmp_path):
    """A scan written with its drift bins one after another (msconvert's
    --combineIonMobilitySpectra on Waters HDMS data: m/z out of order, each m/z once per bin,
    a raw ion mobility array) is read as the scan summed over drift time; without an ion
    mobility array, m/z out of order is refused."""
    plain = time_course(n=3)
    binned = []
    for s in plain:
        mz, y = s["mz"], s["intensity"]
        # three bins on the same grid, the middle one holding most of the signal; each bin
        # writes only part of the grid, so the sum needs points from every bin
        parts = [(mz[::2], 0.25 * y[::2]), (mz, 0.5 * y), (mz[1::2], 0.25 * y[1::2])]
        binned.append({**s, "mz": np.concatenate([p[0] for p in parts]),
                       "intensity": np.concatenate([p[1] for p in parts]),
                       "mobility": np.concatenate([np.full(len(p[0]), t)
                                                   for p, t in zip(parts, (5.1, 5.2, 5.3),
                                                                    strict=True)])})
    for indexed in (False, True):
        f = MzmlFile(write_mzml(tmp_path / f"im{indexed}.mzML", binned, indexed=indexed))
        for i, s in enumerate(plain):
            one = f.scan(i)
            np.testing.assert_array_equal(one.mz, s["mz"])
            expect = 0.5 * s["intensity"]
            expect[::2] += 0.25 * s["intensity"][::2]
            expect[1::2] += 0.25 * s["intensity"][1::2]
            np.testing.assert_allclose(one.intensity, expect)
        lo, hi = plain[0]["mz"][3], plain[0]["mz"][10]
        cut = f.scan(0, mz_window=(lo, hi))
        np.testing.assert_array_equal(cut.mz, plain[0]["mz"][3:11])
    # read as spectra: the same as a file of the summed scans
    summed = [{**s, "intensity": MzmlFile(tmp_path / "imFalse.mzML").scan(i).intensity}
              for i, s in enumerate(plain)]
    a = read_mzml([MzmlRun(tmp_path / "imFalse.mzML", "WT")], [MzmlTarget(ENTRY)], project="p")
    b = read_mzml([MzmlRun(write_mzml(tmp_path / "sum.mzML", summed), "WT")],
                  [MzmlTarget(ENTRY)], project="p")
    for i in range(len(a)):
        np.testing.assert_array_equal(a.spectrum(i)[0], b.spectrum(i)[0])
        np.testing.assert_allclose(a.spectrum(i)[1], b.spectrum(i)[1])
    # out of order without an ion mobility array: refused, naming the scan
    bad = [{k: v for k, v in s.items() if k != "mobility"} for s in binned]
    with pytest.raises(MzmlError, match=r"scan 0 \(scan=1\): its m/z values are not in "
                                        "increasing order"):
        MzmlFile(write_mzml(tmp_path / "bad.mzML", bad)).scan(0)


def _drifting(scans, species):
    """``scans`` (dicts with a time) written with their drift bins together: ``species`` are
    ``(center_bin, height, {drift time (ms): share})``, each an envelope of the test peptide's
    m/z grid spread over its drift times, or ``(..., shift)`` moved by ``shift`` (m/z)."""
    out = []
    for s in scans:
        mz, y, d = [], [], []
        for center, height, drifts, *shift in species:
            m, v = profile_envelope(center, 0.6, height, shift=shift[0] if shift else 0.0)
            for t, share in drifts.items():
                mz.append(m)
                y.append(share * v)
                d.append(np.full(len(m), t))
        out.append({**s, "mz": np.concatenate(mz), "intensity": np.concatenate(y),
                    "mobility": np.concatenate(d)})
    return out


def test_the_drift_range_is_measured_in_the_window_the_spectrum_is_read_with(tmp_path):
    """The undeuterated control's first scans hold the peptide (drift 5.3 ms), its later ones a
    brighter ion on the same m/z grid at 5.75 ms. The peptide table's window covers both; the
    rt_elution_windows table keeps the first scans: the drift range is measured there (the
    peptide's), not over the table's window (2026-11-19: it was measured before the table was
    applied)."""
    from hxex.io.elution_windows import ElutionWindow, peptide_label

    early = [{"time": 1.0 + 0.1 * k, "filter": "Full ms"} for k in range(3)]
    late = [{"time": 1.3 + 0.1 * k, "filter": "Full ms"} for k in range(3)]
    peptide = {5.1: 0.02, 5.2: 0.4, 5.3: 1.0, 5.4: 0.5, 5.5: 0.05}
    other = {5.7: 1.0, 5.8: 0.6}
    un = write_mzml(tmp_path / "un.mzML", _drifting(early, [(1, 1e5, peptide)])
                    + _drifting(late, [(1, 3e5, other)]), indexed=True)
    lab = write_mzml(tmp_path / "lab.mzML", _drifting(early + late, [(4, 1e5, peptide)]))
    runs = [MzmlRun(un, "WT", role="undeut"), MzmlRun(lab, "WT", time=60.0)]
    target = MzmlTarget(ENTRY, rt_window=(60.0, 90.0))
    whole = read_mzml(runs, [target], project="p")
    np.testing.assert_allclose(whole.drift_start, 5.7)  # the table's window: the other ion's
    row = ElutionWindow("WT", "un.mzML", None, 1.0, 1.2, peptide=peptide_label(ENTRY))
    s = read_mzml(runs, [target], project="p", elution_windows=[row])
    np.testing.assert_allclose(s.drift_start, 5.2)
    np.testing.assert_allclose(s.drift_end, 5.4)
    assert s.source["elution_windows"] == [row.to_dict()]


def test_drift_gate_keeps_each_peptides_drift_range(tmp_path, caplog):
    """Scans with ion mobility bins: the peptide (drift 5.2-5.4 ms, apex 5.3) and another ion
    on the same m/z grid at a later drift time (5.7-5.8 ms, its envelope further up). The drift
    range is found on the undeuterated control and applied in every file; false sums every
    drift time; a table's own drift_start, drift_end win; without an undeuterated control the
    series is summed and flagged."""
    from dataclasses import replace as _replace

    from hxex.io import read_mzml_source
    from hxex.io.drift_gate import unclear_series

    lc = [{"time": 1.0 + 0.1 * k, "filter": "Full ms"} for k in range(3)]
    peptide = {5.1: 0.02, 5.2: 0.4, 5.3: 1.0, 5.4: 0.5, 5.5: 0.05}
    other = {5.7: 1.0, 5.8: 0.6}
    un = write_mzml(tmp_path / "un.mzML", _drifting(lc, [(1, 1e5, peptide), (7, 5e4, other)]),
                    indexed=True)
    lab = write_mzml(tmp_path / "lab.mzML", _drifting(lc, [(4, 1e5, peptide), (7, 5e4, other)]))
    assert MzmlFile(un).ion_mobility and not MzmlFile(write_mzml(
        tmp_path / "plain.mzML", time_course(n=2))).ion_mobility
    runs = [MzmlRun(un, "WT", role="undeut"), MzmlRun(lab, "WT", time=60.0)]
    target = MzmlTarget(ENTRY, rt_window=(60.0, 72.0))
    pred = plan_bins(PEPTIDE, CHARGE).pred_mz

    def at(s, i, b):  # the intensity near bin b of spectrum i
        mz, y = s.spectrum(i)
        return float(y[np.abs(mz - pred[b]) < 0.01].sum())

    with caplog.at_level(logging.INFO, logger="hxex.io.mzml"):
        gated = read_mzml(runs, [target], project="p")
    assert "drift ranges found for 1 of 1 peptide ions" in caplog.text
    summed = read_mzml(runs, [target], project="p", config=MzmlConfig(drift_gate=False))
    for i in range(2):
        assert at(gated, i, 9) == 0 and at(summed, i, 9) > 0  # the other ion is gone
    assert at(gated, 0, 1) == pytest.approx(at(summed, 0, 1) * 1.9 / 1.97)
    np.testing.assert_allclose(gated.drift_start, 5.2)
    np.testing.assert_allclose(gated.drift_end, 5.4)
    assert np.isnan(summed.drift_start).all() and "drift_gate" not in summed.source
    rec = gated.source["drift_gate"]
    assert rec["unclear"] == [] and len(rec["ranges"]) == 1
    assert rec["ranges"][0]["apex"] == 5.3 and rec["ranges"][0]["n_files"] == 1
    assert rec["ranges"][0]["second"] == pytest.approx(0.0)
    # one peptide: too few spectra for the file's own offset (the profile at the m/z as read)
    # or for the run's position scatter (no m/z position test); the drift peak's position kept
    assert rec["profile_offsets"] == {"un.mzML": None} and rec["position"] is None
    assert len(rec["ranges"][0]["peaks"]) == 1 and rec["ranges"][0]["better"] is None
    # the read is repeated from its record as it was made; a record from before reads summed
    again = read_mzml_source(gated.source)
    np.testing.assert_array_equal(again.intensity, gated.intensity)
    old = {**gated.source, "config": {k: v for k, v in gated.source["config"].items()
                                      if k != "drift_gate"}}
    np.testing.assert_array_equal(read_mzml_source(old).intensity, summed.intensity)
    # the table's own drift range: the other ion only
    own = MzmlTarget(_replace(ENTRY, extra={"drift_start": "5.7", "drift_end": "5.8"}),
                     rt_window=(60.0, 72.0))
    s = read_mzml(runs, [own], project="p")
    assert at(s, 0, 1) == 0 and at(s, 0, 9) > 0 and s.source["drift_gate"]["unclear"] == []
    # without an undeuterated control: every drift time, flagged
    alone = read_mzml(runs[1:], [target], project="p")
    np.testing.assert_array_equal(alone.intensity, summed.select(summed.role == "").intensity)
    assert unclear_series(alone.source["drift_gate"]) == [0]
    # two drift peaks of a similar height in the undeuterated control: flagged
    twin = write_mzml(tmp_path / "twin.mzML", _drifting(lc, [(1, 1e5, peptide),
                                                             (1, 7e4, {5.8: 1.0})]))
    s = read_mzml([MzmlRun(twin, "WT", role="undeut"), runs[1]], [target], project="p")
    assert s.source["drift_gate"]["unclear"] == [0]
    assert s.source["drift_gate"]["ranges"][0]["second"] == pytest.approx(0.7)
    assert not s.source["drift_gate"]["ranges"][0]["decided"]
    # a taller second drift peak of an ion at twice the charge (peaks on the peptide's and
    # half-way between): the isotope spacing takes the peptide's drift time, not flagged
    half = 1.00235 / (2 * CHARGE)
    double = write_mzml(tmp_path / "double.mzML", _drifting(lc, [
        (1, 1e5, peptide), (1, 1.2e5, {5.8: 1.0}), (1, 1.2e5, {5.8: 1.0}, half)]))
    with caplog.at_level(logging.INFO, logger="hxex.io.mzml"):
        s = read_mzml([MzmlRun(double, "WT", role="undeut"), runs[1]], [target], project="p")
    found = s.source["drift_gate"]["ranges"][0]
    assert (found["apex"], found["decided"], s.source["drift_gate"]["unclear"]) == (5.3, True, [])
    assert found["second"] > 1 and found["on_share"] > 0.9
    assert "1 with a second drift peak told apart by the ion's isotope spacing" in caplog.text
    with pytest.raises(ValueError, match="drift_gate must be"):
        MzmlConfig(drift_gate="on")
    with pytest.raises(ValueError, match="drift_start and drift_end"):
        from hxex.spectra import entry_drift_window
        entry_drift_window(_replace(ENTRY, extra={"drift_start": "5.7"}))


def test_drift_ranges_and_the_flag_reach_the_results(tmp_path):
    """The drift range of each spectrum is stored with the spectra and written in spectra.csv;
    a series without a clear range is flagged drift_unclear; without drift times neither
    column is written."""
    import csv

    from hxex import load_results
    from hxex.fit import FitConfig
    from hxex.io import load_spectra, save_spectra
    from hxex.model import Backend
    from hxex.noise import NoiseConfig
    from hxex.pipeline import RunConfig, run
    from hxex.report.tables import write_tables

    lc = [{"time": 1.0 + 0.1 * k, "filter": "Full ms"} for k in range(3)]
    peptide = {5.2: 0.4, 5.3: 1.0, 5.4: 0.5}
    other = {5.7: 1.0, 5.8: 0.6}

    def lab(name, center, rep):
        return MzmlRun(write_mzml(tmp_path / name, _drifting(
            lc, [(center, 1e5, peptide), (7, 5e4, other)])), "WT", rep=rep, time=60.0)

    runs = [MzmlRun(write_mzml(tmp_path / "un.mzML", _drifting(
                lc, [(1, 1e5, peptide), (7, 5e4, other)])), "WT", role="undeut"),
            lab("a.mzML", 4, 1), lab("b.mzML", 4.2, 2)]
    target = MzmlTarget(ENTRY, rt_window=(60.0, 72.0))
    spectra = read_mzml(runs, [target], project="p")
    save_spectra(spectra, tmp_path / "s.parquet")
    back = load_spectra(tmp_path / "s.parquet")
    np.testing.assert_array_equal(back.drift_start, spectra.drift_start)
    fit = FitConfig(k_max=1, adam_steps=40, n_restarts=1, backend=Backend("cpu", "float64"),
                    noise=NoiseConfig("gaussian", percent=3.0))
    run(spectra, RunConfig(fit=fit), out=tmp_path / "b")
    loaded = load_results(tmp_path / "b")
    assert not loaded.quality.drift_unclear.any()
    write_tables(loaded, tmp_path / "t")
    rows = list(csv.DictReader(open(tmp_path / "t" / "spectra.csv")))
    assert {(r["drift_start"], r["drift_end"]) for r in rows} == {("5.2", "5.4")}
    # without the undeuterated control: every drift time, flagged
    run(read_mzml(runs[1:], [target], project="p"), RunConfig(fit=fit), out=tmp_path / "c")
    loaded = load_results(tmp_path / "c")
    assert loaded.quality.drift_unclear.all()
    write_tables(loaded, tmp_path / "u")
    rows = list(csv.DictReader(open(tmp_path / "u" / "spectra.csv")))
    assert "drift_start" not in rows[0] and all("drift_unclear" in r["flags"] for r in rows)


def test_each_files_mz_offset_is_taken_out(tmp_path, caplog):
    """mz_calibration: a file whose peaks sit 30 ppm above the composition's m/z and one at
    -8 ppm each have their own offset measured from their peptide spectra and divided out, so
    the picker finds the peaks where the composition puts them; false reads the m/z as given,
    and so does a record made before the setting. Too few spectra: the file is left as it is."""
    import csv

    from hxex import load_results
    from hxex.fit import FitConfig
    from hxex.io import read_mzml_source
    from hxex.model import Backend
    from hxex.noise import NoiseConfig
    from hxex.picking import pick_spectra
    from hxex.pipeline import RunConfig, run
    from hxex.report.tables import write_tables

    pred = plan_bins(PEPTIDE, CHARGE).pred_mz

    def scans(ppm, n=12, scale=1.0):  # undeuterated envelopes (deuterated peaks further apart)
        shift = float(pred[0]) * ppm * 1e-6
        return [{"time": 0.5 + 0.5 * k, "filter": "Full ms",
                 **dict(zip(("mz", "intensity"),
                            profile_envelope(1, 1.0, scale * 1e5 * (1 + 0.1 * k), shift=shift),
                            strict=True))} for k in range(n)]

    runs = [MzmlRun(write_mzml(tmp_path / "a.mzML", scans(30.0)), "WT"),
            MzmlRun(write_mzml(tmp_path / "b.mzML", scans(-8.0, scale=1.07)), "WT", rep=2)]
    target = MzmlTarget(ENTRY)
    with caplog.at_level(logging.INFO, logger="hxex.io.mzml"):
        read = read_mzml(runs, [target], project="p")
    assert "m/z calibration: each file's offset from its own peptide spectra" in caplog.text
    rec = read.source["mz_calibration"]
    assert [r["n_spectra"] for r in rec] == [12, 12]
    assert rec[0]["offset_ppm"] == pytest.approx(30.0, abs=1.0)
    assert rec[1]["offset_ppm"] == pytest.approx(-8.0, abs=1.0)
    by_file = np.array([30.0 if "a.mzML" in s else -8.0 for s in read.spectrum_id])
    np.testing.assert_allclose(read.mz_calibration_ppm, by_file, atol=1.0)
    assert np.abs(pick_spectra(read).mz_offset_ppm).max() < 1.0
    plain = read_mzml(runs, [target], project="p", config=MzmlConfig(mz_calibration=False))
    assert "mz_calibration" not in plain.source and np.isnan(plain.mz_calibration_ppm).all()
    np.testing.assert_allclose(pick_spectra(plain).mz_offset_ppm, by_file, atol=1.0)
    # the read repeats from its record; a record from before the setting reads uncalibrated
    np.testing.assert_array_equal(read_mzml_source(read.source).mz, read.mz)
    old = {**read.source, "config": {k: v for k, v in read.source["config"].items()
                                     if k != "mz_calibration"}}
    np.testing.assert_array_equal(read_mzml_source(old).mz, plain.mz)
    # too few spectra: left as read
    few = read_mzml([MzmlRun(write_mzml(tmp_path / "c.mzML", scans(30.0, n=4)), "WT")],
                    [target], project="p")
    assert few.source["mz_calibration"] == [{"offset_ppm": None, "n_spectra": 4}]
    assert np.isnan(few.mz_calibration_ppm).all()
    with pytest.raises(ValueError, match="mz_calibration must be"):
        MzmlConfig(mz_calibration="on")
    from hxex.cli import _mz_calibration_info

    assert _mz_calibration_info(rec + few.source["mz_calibration"]) == (
        f"2 of 3 files, offsets {rec[1]['offset_ppm']:+.1f} to {rec[0]['offset_ppm']:+.1f} ppm "
        f"(median {np.median([r['offset_ppm'] for r in rec]):+.1f}); 1 with too few peptide "
        "spectra kept as read")
    # the offset taken out reaches spectra.csv
    fit = FitConfig(k_max=1, adam_steps=40, n_restarts=1, backend=Backend("cpu", "float64"),
                    noise=NoiseConfig("gaussian", percent=3.0))
    run(read, RunConfig(fit=fit), out=tmp_path / "bundle")
    write_tables(load_results(tmp_path / "bundle"), tmp_path / "tables")
    rows = list(csv.DictReader(open(tmp_path / "tables" / "spectra.csv")))
    written = np.array([float(r["mz_calibration_ppm"]) for r in rows])
    np.testing.assert_allclose(written, [30.0 if "a.mzML" in r["spectrum_id"] else -8.0
                                         for r in rows], atol=1.0)


def test_one_ion_with_its_own_window_stays_in_its_channel(tmp_path):
    """scan_cut weighs a fragment spectrum's scans by its channel's trace (the whole ladder
    read from the same scans). An ion given a window of its own (an ion row of
    rt_elution_windows) stays in that channel: its siblings' traces are as before, and its own
    is the channel's over its own scans, not a trace of its own ion alone."""
    from hxex import chem
    from hxex.fragments import fragment_targets
    from hxex.io.mzml import _plans, _scan_records
    from hxex.picking import PickerConfig

    frags = fragment_targets(ENTRY, "c:2-4:1", activation="ETD", rt_window=(10.0, 60.0))
    path = write_mzml(tmp_path / "frag.mzML", fragment_lc_run(frags, other=None))
    f = MzmlFile(path)
    table = f.scans()
    run = MzmlRun(path=str(path), sample="S", time=60.0)
    narrowed = [*frags]
    narrowed[1] = dataclasses.replace(frags[1], rt_window=(25.0, 35.0))
    traces = []
    for targets in (frags, narrowed):
        _, plans = _plans(table, run, targets, MzmlConfig())
        rows = np.unique(np.concatenate([p[0] for p in plans if p is not None]))
        by_index = f.read_scans(table.index[rows])
        traces.append((plans, _scan_records(f, table, targets, plans, by_index, None,
                                            PickerConfig(), chem.DEFAULT_MODIFICATIONS)))
    (plain_plans, plain), (own_plans, own) = traces
    for t_i in (0, 2):
        np.testing.assert_array_equal(own[t_i], plain[t_i])
    at = {int(k): i for i, k in enumerate(plain_plans[1][0])}
    assert len(own_plans[1][0]) < len(plain_plans[1][0])
    np.testing.assert_array_equal(own[1], plain[1][[at[int(k)] for k in own_plans[1][0]]])


# --- find_peak: each file's own offset, the guard, the drift-gated trace (HISTORY 429) -------

_ANCHOR_PEPTIDES = ("ACDEFGHIK", "LMNPQRSTVW", "GGSAALK", "VVDEPLLK", "YQSTWNR", "HHGFKK",
                    "PPLEQVAR", "IINDMSK", "WWAEGTR", "SSVFKDL", "MTLNQEK", "RRGYAVF")


def _envelope_of(peptide, charge, height):
    """``peptide``'s profile envelope at ``charge``, its first bins (as _envelope_at)."""
    plan = plan_bins(peptide, charge)
    mz, y = [], []
    for b, pmz in enumerate(plan.pred_mz[:4]):
        h = height * np.exp(-0.5 * ((b - 1.0) / 1.0) ** 2)
        x = pmz + np.arange(-0.012, 0.0121, 0.002)
        mz.append(x)
        y.append(h * np.exp(-0.5 * ((x - pmz) / 0.004) ** 2))
    return np.concatenate(mz), np.concatenate(y)


def _offset_run(n_anchors, neighbour, shift=-12.0, sigma=2.0, step=0.5, end=200.0, ppm=0.0):
    """An LC run eluting ``shift`` s from the peptide table's times: ``n_anchors`` peptides alone
    (table times 40, 50, ... s), and the test peptide (table time 100 s) at 100 + ``shift``,
    with a species on its bins at 103 s, ``neighbour`` times as tall; every m/z ``ppm`` off.
    Returns the scans and the targets (their table times in the rt column)."""
    peaks = [(p, 40.0 + 10 * i + shift, 1e5) for i, p in enumerate(_ANCHOR_PEPTIDES[:n_anchors])]
    peaks += [(PEPTIDE, 100.0 + shift, 1e5), (PEPTIDE, 103.0, neighbour * 1e5)]
    scans = []
    for t in np.arange(0.0, end + 1e-9, step):
        parts = [_envelope_of(p, CHARGE, max(h * np.exp(-0.5 * ((t - at) / sigma) ** 2), 2.0))
                 for p, at, h in peaks]
        mz = np.concatenate([p[0] for p in parts])
        y = np.concatenate([p[1] for p in parts])
        order = np.argsort(mz)
        scans.append({"mz": mz[order] * (1 + ppm * 1e-6), "intensity": y[order], "time": t,
                      "unit": "s", "filter": "FTMS + p ESI Full ms"})
    entries = [PeptideEntry("", "", p, f"{11 * i + 1:04d}-{11 * i + len(p):04d}", 11 * i + 1,
                            11 * i + len(p), CHARGE, extra={"rt": str((40.0 + 10 * i) / 60)})
               for i, p in enumerate(_ANCHOR_PEPTIDES[:n_anchors])]
    entries.append(_with_rt(ENTRY, 100.0 / 60))
    return scans, [MzmlTarget(e) for e in entries]


def test_find_peak_searches_at_the_files_own_offset(tmp_path, caplog):
    """A file eluting 12 s before the peptide table's times: its clear peaks (one peptide each)
    give its offset, and the test peptide's search, moved by it, takes the peptide's own peak
    (88 s) instead of the taller species 3 s from the table's time; the read record keeps what
    the search did. The guard keeps the first window when the moved one sums to less than half
    of it; with fewer than 10 clear peaks the table's times are searched (warned). A file 25 ppm
    off is followed at its own m/z (measured before the peaks are found)."""
    from hxex.io.mzml import file_offset

    def read(n_anchors, neighbour, name, ppm=0.0):
        scans, targets = _offset_run(n_anchors, neighbour, ppm=ppm)
        run = MzmlRun(path=str(write_mzml(tmp_path / name, scans)), sample="S", time=60.0)
        return read_mzml([run], targets, project="p", config=MzmlConfig(find_peak=True))

    def window(s):
        i = list(s.peptide).index(PEPTIDE)
        return 60 * s.rt_start[i], 60 * s.rt_end[i]

    moved = read(12, 1.5, "moved.mzML")
    lo, hi = window(moved)
    assert lo > 82 and hi < 94  # the peptide's own peak at 88 s, not the species at 103 s
    rec = moved.source["find_peak"]["runs"][0]
    assert rec["clear_peaks"] >= 10 and rec["moved"] >= 1 and rec["kept_by_guard"] == 0
    np.testing.assert_allclose(rec["offset_s"], -12.0, atol=0.6)
    assert abs(rec["mz_offset_ppm"]) < 2
    off = read(12, 1.5, "off.mzML", ppm=25.0)
    lo, hi = window(off)
    assert lo > 82 and hi < 94
    assert off.source["find_peak"]["runs"][0]["mz_offset_ppm"] == pytest.approx(25.0, abs=3)
    kept = read(12, 3.0, "kept.mzML")  # the species 3x as tall: the moved window sums < half
    lo, hi = window(kept)
    assert lo > 97 and hi < 109
    assert kept.source["find_peak"]["runs"][0]["kept_by_guard"] == 1
    with caplog.at_level(logging.WARNING, logger="hxex.io.mzml"):
        few = read(5, 1.5, "few.mzML")
    lo, hi = window(few)
    assert lo > 97 and hi < 109  # today's choice: the nearest peak to the table's time
    assert few.source["find_peak"]["runs"][0]["offset_s"] is None
    assert "fewer than 10 clear peaks" in caplog.text
    # the offset curve: the anchors near a time, at least the 10 nearest, none below 10
    anchors = np.column_stack([np.arange(20.0) * 10, np.r_[np.zeros(10), np.full(10, 6.0)]])
    assert file_offset(anchors[:9], 50.0) == 0.0
    assert file_offset(anchors, 20.0) == 0.0 and file_offset(anchors, 180.0) == 6.0
    assert file_offset(anchors, 95.0) == pytest.approx(3.0)


def test_a_flat_top_is_one_clear_peak():
    """A symmetric peak smoothed over an even number of scans has two equal points at its top;
    they are one maximum, so the peak is clear. Before, the two counted as two maxima when they
    came out exactly equal, which depends on the summation order of the platform's NumPy (CI
    found 9 clear peaks where this machine found 10)."""
    from hxex.io.mzml import _peak_choice

    times = np.arange(0.0, 30.0, 0.5)
    smooth = np.full(len(times), 2.0)
    smooth[26:34] = [10.0, 40.0, 80.0, 100.0, 100.0, 80.0, 40.0, 10.0]
    found = _peak_choice(times, smooth, 14.0, 1.0)
    assert found[3] == 14.5 and found[4]
    step = smooth.copy()
    step[27:29] = 60.0  # a flat step on the rising side: no maximum of its own
    assert _peak_choice(times, step, 14.0, 1.0)[4]
    smooth[30] = 99.0  # two maxima of their own: not clear
    assert not _peak_choice(times, np.r_[smooth[:31], 100.0, smooth[32:]], 14.0, 1.0)[4]


def test_find_peak_chooses_on_the_trace_in_the_ions_drift_range(tmp_path):
    """Ion mobility bins: the peptide elutes at 30 s at drift 5.3 ms, another ion on its m/z
    grid at 34 s at drift 5.75 ms, the table's time 33 s. The drift range is measured over the
    undeuterated control's scans around 33 s before any peak is chosen (the peptide, the
    brighter there), and the peak is chosen on the trace in that range: both files read the
    peptide's peak at 30 s in its drift range. Before (HISTORY 429), the nearest peak of the
    trace over every drift time was the other ion's (27.5-33.5 s)."""
    peptide = {5.1: 0.02, 5.2: 0.4, 5.3: 1.0, 5.4: 0.5, 5.5: 0.05}
    other = {5.7: 1.0, 5.8: 0.6}

    def lc(peak_height):
        scans = []
        for t in np.arange(0.0, 60.0 + 1e-9, 0.5):
            h_pep = max(peak_height * np.exp(-0.5 * ((t - 30.0) / 2.0) ** 2), 2.0)
            h_oth = max(4e4 * np.exp(-0.5 * ((t - 34.0) / 2.0) ** 2), 2.0)
            scans += _drifting([{"time": t, "unit": "s", "filter": "Full ms"}],
                               [(1, h_pep, peptide), (1, h_oth, other)])
        return scans

    un = write_mzml(tmp_path / "un.mzML", lc(1e5), indexed=True)
    lab = write_mzml(tmp_path / "lab.mzML", lc(1e5), indexed=True)
    runs = [MzmlRun(un, "WT", role="undeut"), MzmlRun(lab, "WT", time=60.0)]
    s = read_mzml(runs, [MzmlTarget(_with_rt(ENTRY, 33.0 / 60))], project="p",
                  config=MzmlConfig(find_peak=True))
    np.testing.assert_allclose(s.drift_start, 5.2)
    np.testing.assert_allclose(s.drift_end, 5.4)
    assert np.all(60 * s.rt_start > 25) and np.all(60 * s.rt_end < 33)
    assert s.source["find_peak"]["runs"][0]["offset_s"] is None  # one peptide: no offset
