# SPDX-License-Identifier: GPL-3.0-or-later
"""Waters .raw folders listed in an mzml project are converted with the user's msConvert and
read through the mzML (hxex.io.msconvert; PLAN Next steps 47). The tests use a stand-in
msconvert, a small Python script that "converts" a folder by copying the mzML kept inside it,
so no ProteoWizard is needed."""

import json
import os
import sys
import tomllib
from pathlib import Path

import numpy as np
import pytest

from hxex import cli
from hxex.config import ProjectError, load_project, msconvert_converter, project_from
from hxex.io import open_bundle
from hxex.io.msconvert import (
    BASE_OPTIONS,
    DOCKER,
    MS1_FILTER,
    Converter,
    MsconvertError,
    check_names,
    convert,
    converted_path,
    options,
    recorded_mzml,
    up_to_date,
)
from test_cli import FAST_RUN, PEPTIDE
from test_mzml import time_course, write_mzml

RELEASE = "9.9.1 (abc1234)"

_FAKE = '''
import os, shutil, sys, time
from pathlib import Path

here = Path(__file__).resolve().parent
args = sys.argv[1:]
if args and args[0] == "run":  # the Docker stand-in: docker run ... IMAGE wine msconvert ...
    mounts = {}
    for i, a in enumerate(args):
        if a == "-v":
            host, inside = args[i + 1].rsplit(":/", 1)
            mounts["/" + inside.split(":")[0]] = host
    args = args[args.index("msconvert") + 1:]
    args = [mounts["/in"] + a[3:] if a.startswith("/in/") else
            mounts["/out"] if a == "/out" else a for a in args]
if "--help" in args:
    print("Usage: msconvert [options] <input files>\\n\\nProteoWizard release: %s\\n" % RELEASE)
    sys.exit(0)
raw, out = Path(args[0]), Path(args[args.index("-o") + 1])
# one file per call: two calls at once appending to one file can lose a line on Windows
# (append there is a seek to the end, then a write)
(here / "calls").mkdir(exist_ok=True)
(here / "calls" / f"{time.time_ns():020d}_{os.getpid()}.txt").write_text(
    raw.name + " " + " ".join(args[1:]))
if (raw / "_fail").exists():
    print("Error: something about this folder went wrong")
    sys.exit(3)
shutil.copyfile(raw / "_inside.mzML", out / (raw.stem + ".mzML"))
'''


def fake_msconvert(folder: Path) -> Path:
    """A stand-in msconvert (and docker) program in ``folder``; one file per call in calls/."""
    folder.mkdir(parents=True, exist_ok=True)
    script = folder / "fake_msconvert.py"
    script.write_text(_FAKE.replace("%s\\n\" % RELEASE", RELEASE + "\\n\""))
    if sys.platform == "win32":
        program = folder / "msconvert.cmd"
        program.write_text(f'@"{sys.executable}" "{script}" %*\n')
    else:
        program = folder / "msconvert"
        program.write_text(f"#!{sys.executable}\n" + script.read_text())
        program.chmod(0o755)
    return program


def calls(program: Path) -> list[str]:
    folder = program.parent / "calls"
    return [f.read_text() for f in sorted(folder.glob("*.txt"))] if folder.is_dir() else []


def waters_folder(path: Path, n: int = 6) -> Path:
    """A stand-in Waters .raw folder: a few of the folder's usual files and the mzML the
    stand-in msconvert gives for it."""
    path.mkdir(parents=True)
    (path / "_HEADER.TXT").write_text("$$ Acquired Name: x\n")
    (path / "_FUNC001.DAT").write_bytes(b"\0" * 64)
    write_mzml(path / "_inside.mzML", time_course(n=n))
    return path


def raw_project(tmp_path, program, *, names=("run1", "run2"), extra=""):
    for k, name in enumerate(names, start=1):
        waters_folder(tmp_path / "data" / f"{name}.raw", n=4 + k)
    (tmp_path / "peptides.csv").write_text(
        "file,sample,peptide,peptide_range,start_seq,end_seq,charge\n"
        f"x,,{PEPTIDE},0001-0010,1,10,2\n")
    runs = "".join(f'\n[[input.runs]]\npath = "data/{name}.raw"\nsample = "WT"\n'
                   f'time = "{60 * k} s"\n' for k, name in enumerate(names, start=1))
    path = tmp_path / "hxex.toml"
    path.write_text(f"""
project = "cli"

[input]
format = "mzml"
peptides = "peptides.csv"
msconvert = "{Path(program).as_posix()}"
{extra}
{runs}
[output]
bundle = "out"
{FAST_RUN}
""")
    return path


def test_listed_waters_folders_are_converted_and_read_through_their_mzml(tmp_path, capsys):
    """hxex run converts each folder once into converted_mzml beside the project file; the
    spectra are those of the mzML read directly, the ids and the record name the folders, and
    the record names the mzML and msConvert's release."""
    program = fake_msconvert(tmp_path / "bin")
    path = raw_project(tmp_path, program)
    assert cli.main(["run", str(path)]) == 0
    assert sorted(c.split()[0] for c in calls(program)) == ["run1.raw", "run2.raw"]
    assert " ".join(MS1_FILTER[1:]) in calls(program)[0]  # no fragments: full scans only
    folder = tmp_path / "converted_mzml"
    assert (folder / "run1.mzML").is_file() and (folder / "run2.mzML").is_file()
    assert not [p for p in folder.iterdir() if p.name.startswith(".converting")]
    with open_bundle(tmp_path / "out") as b:
        raw = b.spectra()
    assert all("/run1.raw/" in s or "/run2.raw/" in s for s in raw.spectrum_id)
    block = raw.source["converted"]
    assert block["release"] == RELEASE and block["folder"] == str(folder)
    recorded = [r["path"] for r in raw.source["runs"]]  # the folders, as the runs are recorded
    assert [Path(r).name for r in recorded] == ["run1.raw", "run2.raw"]
    assert block["files"] == {recorded[0]: "run1.mzML", recorded[1]: "run2.mzML"}
    assert recorded_mzml(raw.source, recorded[0]) == folder / "run1.mzML"
    # the same spectra as listing the mzML files themselves
    text = path.read_text().replace("data/run1.raw", "converted_mzml/run1.mzML").replace(
        "data/run2.raw", "converted_mzml/run2.mzML").replace('bundle = "out"',
                                                             'bundle = "direct"')
    direct_path = tmp_path / "direct.toml"
    direct_path.write_text(text)
    assert cli.main(["run", str(direct_path)]) == 0
    with open_bundle(tmp_path / "direct") as b:
        direct = b.spectra()
    assert [s.replace(".raw/", ".mzML/") for s in raw.spectrum_id] == list(direct.spectrum_id)
    np.testing.assert_array_equal(raw.intensity, direct.intensity)
    np.testing.assert_array_equal(raw.mz, direct.mz)
    capsys.readouterr()
    assert cli.main(["info", str(path)]) == 0
    assert "2 Waters .raw folders read through mzML converted with msConvert " + RELEASE in (
        capsys.readouterr().out)


def test_a_folder_is_converted_again_only_when_it_changed(tmp_path, capsys, caplog):
    """A second run converts nothing and takes the stored spectra; a changed file in one folder
    converts that folder again and reads that file again only."""
    program = fake_msconvert(tmp_path / "bin")
    path = raw_project(tmp_path, program)
    assert cli.main(["run", str(path)]) == 0
    assert cli.main(["check", str(path)]) == 0
    assert "every one up to date" in capsys.readouterr().out
    n = len(calls(program))
    assert cli.main(["run", str(path)]) == 0
    assert len(calls(program)) == n
    dat = tmp_path / "data" / "run1.raw" / "_FUNC001.DAT"
    dat.write_bytes(b"\1" * 65)
    assert cli.main(["check", str(path)]) == 0
    assert "1 still to convert" in capsys.readouterr().out
    capsys.readouterr()
    assert cli.main(["run", str(path)]) == 0
    log = capsys.readouterr().err
    assert [c.split()[0] for c in calls(program)[n:]] == ["run1.raw"]
    assert "reading again 1 of 2 files (run1.raw)" in log


def test_check_names_what_conversion_needs(tmp_path, capsys):
    """hxex check counts the folders still to convert without converting them; without
    msConvert it is a problem naming the setting; a Thermo .raw file is refused."""
    program = fake_msconvert(tmp_path / "bin")
    path = raw_project(tmp_path, program)
    assert cli.main(["check", str(path)]) == 0
    out = capsys.readouterr().out
    assert ("2 Waters .raw folders with msConvert " + RELEASE) in out
    assert "2 still to convert (hxex run converts them)" in out
    assert "run run1.raw: sample WT, rep 1, time 1 min; not converted yet" in out
    assert calls(program) == []
    path.write_text(path.read_text().replace(Path(program).as_posix(), "nowhere/msconvert"))
    assert cli.main(["check", str(path)]) == 1
    assert '[input] msconvert = "' in capsys.readouterr().err
    (tmp_path / "thermo.raw").write_bytes(b"\0" * 16)
    text = path.read_text().replace("nowhere/msconvert", Path(program).as_posix())
    path.write_text(text.replace('path = "data/run2.raw"', 'path = "thermo.raw"'))
    assert cli.main(["check", str(path)]) == 1
    err = capsys.readouterr().err
    assert "is a Thermo .raw file" in err and 'format = "thermo"' in err


def test_a_failed_conversion_says_why_and_leaves_nothing(tmp_path):
    program = fake_msconvert(tmp_path / "bin")
    raw = waters_folder(tmp_path / "data" / "bad.raw")
    (raw / "_fail").write_text("")
    converter = Converter(str(program), tmp_path / "out")
    with pytest.raises(MsconvertError, match="exit 3.*something about this folder went wrong"):
        convert(converter, [raw])
    assert not converted_path(converter.folder, raw).exists()
    assert not [p for p in converter.folder.iterdir()]


def test_the_docker_route(tmp_path, monkeypatch):
    """msconvert = "docker": ProteoWizard's image, with the folder and the output mounted."""
    program = fake_msconvert(tmp_path / "bin")
    import hxex.io.msconvert as m

    monkeypatch.setattr(m.shutil, "which", lambda name: str(program) if name == "docker" else None)
    raw = waters_folder(tmp_path / "data" / "one.raw")
    converter = Converter(DOCKER, tmp_path / "out")
    made = convert(converter, [raw])
    assert made[raw].is_file() and up_to_date(converter, raw)
    assert converter.release() == RELEASE


def test_settings(tmp_path):
    """msconvert is a path from the project's folder, a program name, or "docker"; both keys are
    for mzml only; converted defaults to converted_mzml beside the project file."""
    def project(text, fmt="mzml"):
        return project_from(tomllib.loads(
            f'project = "p"\n[input]\nformat = "{fmt}"\npeptides = "p.csv"\n{text}\n'
            '[[input.runs]]\npath = "a.raw"\nsample = "WT"\n'), tmp_path)

    p = project("")
    assert p.input.msconvert is None and p.input.converted == tmp_path / "converted_mzml"
    assert project('msconvert = "msconvert"').input.msconvert == "msconvert"
    assert project('msconvert = "docker"').input.msconvert == DOCKER
    assert project('msconvert = "bin/msconvert"').input.msconvert == str(tmp_path / "bin" /
                                                                         "msconvert")
    assert project('converted = "conv"').input.converted == tmp_path / "conv"
    with pytest.raises(ProjectError, match="for mzml"):
        project('msconvert = "docker"', fmt="thermo")
    with pytest.raises(ProjectError, match="expected the full path of the msconvert program"):
        project("msconvert = 3")
    assert options(False) == BASE_OPTIONS + MS1_FILTER and options(True) == BASE_OPTIONS


def test_fragment_projects_keep_every_scan(tmp_path):
    program = fake_msconvert(tmp_path / "bin")
    path = raw_project(tmp_path, program, extra="")
    text = path.read_text().replace("[output]", '[[input.fragments]]\nions = "c:ALL"\n'
                                    'ms_level = 2\nactivation = "ETD"\n\n[output]')
    path.write_text(text)
    assert msconvert_converter(load_project(path)).options == BASE_OPTIONS


def test_two_folders_with_one_name_are_refused(tmp_path):
    a = waters_folder(tmp_path / "a" / "run.raw")
    b = waters_folder(tmp_path / "b" / "run.raw")
    with pytest.raises(MsconvertError, match="rename one"):
        check_names([a, b])


def test_the_trace_reader_opens_the_converted_mzml(tmp_path):
    from hxex.io.retention_trace import TraceReader

    program = fake_msconvert(tmp_path / "bin")
    path = raw_project(tmp_path, program, names=("run1",))
    assert cli.main(["run", str(path)]) == 0
    with open_bundle(tmp_path / "out") as b:
        source = b.spectra().source
    reader = TraceReader(source, data_root=tmp_path)
    assert reader.path(0) == tmp_path / "converted_mzml" / "run1.mzML"
    elsewhere = tmp_path / "moved"
    elsewhere.mkdir()
    os.replace(tmp_path / "converted_mzml" / "run1.mzML", elsewhere / "run1.mzML")
    assert TraceReader(source, data_root=tmp_path, converted=elsewhere).path(0) == (
        elsewhere / "run1.mzML")
    assert json.dumps(source["converted"])  # plain data in the record
