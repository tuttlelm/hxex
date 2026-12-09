# SPDX-License-Identifier: GPL-3.0-or-later
"""Waters ``.raw`` folders converted to mzML with the user's msConvert (ProteoWizard).

*hxex* reads no Waters files itself: a project with ``format = "mzml"`` may list Waters ``.raw``
folders in ``[[input.runs]]``, and each is converted once with msConvert into the folder
``[input] converted`` (default ``converted_mzml`` beside the project file), then read as the mzML
it gives. The runs keep naming the ``.raw`` folder (spectrum ids, the peptide table's ``run``
column, the elution-window table, the record); the read record also names the mzML and the
msConvert release (:func:`record`).

msConvert is ``[input] msconvert``: a program (unset: ``msconvert`` on the program path), or
``"docker"`` for ProteoWizard's Docker image, which runs the Windows msConvert under Wine (the
route on macOS). The options are *hxex*'s own (:func:`options`). A converted file is kept between
runs and converted again only when its ``.raw`` folder changed (the names, sizes, and times of its
files), or the msConvert release or the options did: a small record beside the mzML
(``NAME.mzML.hxex.json``) holds what it was made from.

Only Waters folders are converted: a Thermo ``.raw`` file (a file, not a folder) is refused,
since msConvert writes no per-scan noise, which the per-scan cut fit and the per-file noise floor
need (``format = "thermo"`` reads it directly; ThermoRawFileParser ``-p -N`` writes mzML with it).
"""

from __future__ import annotations

import json
import logging
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from ..hooks import CancelHook, Cancelled, check_cancel
from .errors import ReadError

log = logging.getLogger(__name__)

CONVERTED_DEFAULT = "converted_mzml"  # [input] converted, beside the project file
DOCKER = "docker"  # [input] msconvert = "docker"
DOCKER_IMAGE = "proteowizard/pwiz-skyline-i-agree-to-the-vendor-licenses"
BASE_OPTIONS = ("--mzML", "--64", "--zlib", "--ignoreCalibrationScans",
                "--combineIonMobilitySpectra")
MS1_FILTER = ("--filter", "msLevel 1")
RECORD_SUFFIX = ".hxex.json"  # beside each converted mzML: what it was made from
GUIDE = "the guide's inputs page, \"Waters .raw folders\""
_WAIT = 0.5  # s between looks at the cancel hook while msConvert runs
_RELEASE = re.compile(r"ProteoWizard release:\s*(\S+(?:\s*\([0-9a-fA-F]+\))?)")
_releases: dict[tuple, str] = {}  # command -> release, once per process
_lock = threading.Lock()


class MsconvertError(ReadError):
    """msConvert was not found, failed, or a file cannot be converted."""


def is_waters_raw(path: str | Path) -> bool:
    """Whether ``path`` is a Waters ``.raw`` folder (a directory whose name ends in ``.raw``)."""
    p = Path(path)
    return p.suffix.lower() == ".raw" and p.is_dir()


def is_thermo_raw(path: str | Path) -> bool:
    """Whether ``path`` is a Thermo ``.raw`` file (a file whose name ends in ``.raw``)."""
    p = Path(path)
    return p.suffix.lower() == ".raw" and p.is_file()


THERMO_REFUSED = ("is a Thermo .raw file: msConvert would drop the noise each scan records, "
                  "which hxex needs for Orbitrap data; read it with format = \"thermo\", or "
                  "convert it with ThermoRawFileParser (-p -N) and list the mzML")


def options(fragments: bool) -> tuple[str, ...]:
    """msConvert's options: :data:`BASE_OPTIONS`, and only the full scans (``msLevel 1``) unless
    the project reads fragment ions."""
    return BASE_OPTIONS if fragments else BASE_OPTIONS + MS1_FILTER


@dataclass(frozen=True)
class Converter:
    """How ``.raw`` folders are converted: ``program`` (a path, :data:`DOCKER`, or None for
    ``msconvert`` on the program path), ``folder`` (where the mzML files go) and ``options``."""

    program: str | None
    folder: Path
    options: tuple[str, ...] = BASE_OPTIONS + MS1_FILTER

    @property
    def docker(self) -> bool:
        return self.program == DOCKER

    def command(self) -> list[str]:
        """The program to run (the Docker command line for :data:`DOCKER`); raises
        :class:`MsconvertError` when it is not found."""
        if self.docker:
            found = shutil.which("docker")
            if found is None:
                raise MsconvertError('[input] msconvert = "docker": Docker was not found on '
                                     "this computer (install Docker, or give msConvert's path)")
            return [found]
        if self.program is None:
            found = shutil.which("msconvert")
            if found is None:
                raise MsconvertError(
                    "the runs list Waters .raw folders, and msconvert was not found: install "
                    "ProteoWizard and set [input] msconvert to the full path of its msconvert "
                    "program (or to \"docker\"); see " + GUIDE)
            return [found]
        if not set(self.program) & set("/\\"):  # a program name: on the program path
            found = shutil.which(self.program)
            if found is None:
                raise MsconvertError(f'[input] msconvert = "{self.program}": no program of that '
                                     f"name found (give its full path; see {GUIDE})")
            return [found]
        p = Path(self.program).expanduser()
        if not p.is_file():
            raise MsconvertError(f'[input] msconvert = "{self.program}": no such program '
                                 f"(see {GUIDE})")
        return [str(p)]

    def release(self) -> str:
        """msConvert's ProteoWizard release (as its help text gives it), once per process."""
        cmd = self.command()
        key = tuple(cmd) + (("docker",) if self.docker else ())
        with _lock:
            if key in _releases:
                return _releases[key]
        argv = (cmd + ["run", "--rm", DOCKER_IMAGE, "wine", "msconvert", "--help"]
                if self.docker else cmd + ["--help"])
        try:
            done = subprocess.run(argv, capture_output=True, text=True, timeout=600,
                                  **_no_window())
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise MsconvertError(f"msConvert could not be started ({' '.join(argv[:1])}): "
                                 f"{exc}") from exc
        m = _RELEASE.search((done.stdout or "") + (done.stderr or ""))
        if m is None:
            tail = ((done.stdout or "") + (done.stderr or "")).strip().splitlines()[-3:]
            raise MsconvertError(f"{' '.join(argv)} did not give ProteoWizard's release; is it "
                                 f"msConvert? ({' / '.join(tail) or 'no output'})")
        with _lock:
            _releases[key] = m.group(1)
        return m.group(1)


def converted_path(folder: str | Path, raw: str | Path) -> Path:
    """Where the mzML of the ``.raw`` folder ``raw`` goes: ``folder/NAME.mzML``."""
    return Path(folder) / (Path(raw).stem + ".mzML")


def raw_state(raw: str | Path) -> list[list]:
    """The files of a ``.raw`` folder: relative path, size, and modification time (ns), sorted;
    a changed, added, or removed file changes it."""
    raw = Path(raw)
    out = []
    for f in sorted(p for p in raw.rglob("*") if p.is_file()):
        st = f.stat()
        out.append([f.relative_to(raw).as_posix(), st.st_size, st.st_mtime_ns])
    return out


def _made_from(converter: Converter, raw: Path, release: str) -> dict:
    return {"raw": str(raw.resolve()), "state": raw_state(raw), "release": release,
            "options": list(converter.options)}


def up_to_date(converter: Converter, raw: str | Path, release: str | None = None) -> bool:
    """Whether ``raw``'s mzML exists and was made from the folder as it is now, with this
    msConvert release (asked for when not given) and these options."""
    raw = Path(raw)
    out = converted_path(converter.folder, raw)
    note = out.with_name(out.name + RECORD_SUFFIX)
    if not out.is_file() or not note.is_file():
        return False
    try:
        was = json.loads(note.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    release = release if release is not None else converter.release()
    return was == _made_from(converter, raw, release)


def check_names(raws: Sequence[Path]) -> None:
    """Refuse two different ``.raw`` folders with one name: their mzML files would clash."""
    seen: dict[str, Path] = {}
    for raw in raws:
        name = converted_path(".", raw).name
        if name in seen and seen[name].resolve() != raw.resolve():
            raise MsconvertError(f"{seen[name]} and {raw} would both be converted to {name}: "
                                 "rename one of the folders")
        seen.setdefault(name, raw)


def pending(converter: Converter, raws: Sequence[str | Path]) -> list[Path]:
    """The ``.raw`` folders of ``raws`` whose mzML is missing or out of date (each once)."""
    release = converter.release()
    out, seen = [], set()
    for raw in map(Path, raws):
        key = raw.resolve()
        if key in seen:
            continue
        seen.add(key)
        if not up_to_date(converter, raw, release):
            out.append(raw)
    return out


def convert(
    converter: Converter,
    raws: Sequence[str | Path],
    *,
    cancel: CancelHook | None = None,
    workers: int | None = None,
) -> dict[Path, Path]:
    """Convert every ``.raw`` folder of ``raws`` whose mzML is missing or out of date, several at
    once (``workers``, None: as many as the read uses), and give each folder's mzML. One log line
    per file; a failed conversion stops with the end of msConvert's output; ``cancel`` stops the
    conversions running (their partial files are removed)."""
    from ._parallel import MAX_READ_WORKERS, usable_cpus

    raws = [Path(r) for r in raws]
    for raw in raws:
        if is_thermo_raw(raw):
            raise MsconvertError(f"run {raw} {THERMO_REFUSED}")
        if not is_waters_raw(raw):
            raise MsconvertError(f"run {raw}: no such Waters .raw folder")
    check_names(raws)
    out = {raw: converted_path(converter.folder, raw) for raw in raws}
    todo = pending(converter, raws)
    if not todo:
        return out
    release = converter.release()
    converter.folder.mkdir(parents=True, exist_ok=True)
    n = len(todo)
    workers = workers if workers is not None else min(MAX_READ_WORKERS, usable_cpus())
    workers = max(1, min(workers, n))
    log.info("converting %d Waters .raw folder%s with msConvert %s%s into %s (%d at once)", n,
             "" if n == 1 else "s", release, " (Docker)" if converter.docker else "",
             converter.folder, workers)
    stop = threading.Event()
    done_count = [0]

    def stopped() -> bool:
        if stop.is_set():
            return True
        if cancel is not None and cancel():
            stop.set()
            return True
        return False

    def one(raw: Path) -> None:
        if stopped():
            raise Cancelled()
        start = time.monotonic()
        _convert_one(converter, raw, release, stopped)
        with _lock:
            done_count[0] += 1
            k = done_count[0]
        log.info("converted %d of %d: %s (%.0f s)", k, n, raw.name, time.monotonic() - start)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(one, raw) for raw in todo]
        error = None
        for f in futures:
            try:
                f.result()
            except Cancelled:
                stop.set()
                error = error or Cancelled()
            except BaseException as exc:  # noqa: BLE001 - stop the others, raise the first
                stop.set()
                error = error if error is not None and not isinstance(error, Cancelled) else exc
    if error is not None:
        raise error
    check_cancel(cancel)
    return out


def _no_window() -> dict:
    """No console window for msConvert on Windows (the window runs commands without one)."""
    if sys.platform == "win32":
        return {"creationflags": getattr(subprocess, "CREATE_NO_WINDOW", 0)}
    return {}


def _convert_one(converter: Converter, raw: Path, release: str, stopped) -> None:
    """Convert one folder into a fresh folder beside the result, then move the mzML into place
    and write its record (a file Docker's root made can still be moved and replaced, as the
    folders are the user's)."""
    final = converted_path(converter.folder, raw)
    work = converter.folder / f".converting-{raw.stem}-{os.getpid()}-{threading.get_ident()}"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    name = f"hxex-msconvert-{os.getpid()}-{threading.get_ident()}"
    cmd = converter.command()
    if converter.docker:
        argv = cmd + ["run", "--rm", "--name", name, "-e", "WINEDEBUG=-all",
                      "-v", f"{raw.resolve().parent}:/in:ro", "-v", f"{work.resolve()}:/out",
                      DOCKER_IMAGE, "wine", "msconvert", f"/in/{raw.name}",
                      *converter.options, "-o", "/out"]
    else:
        argv = cmd + [str(raw), *converter.options, "-o", str(work)]
    output = work / "msconvert.log"
    try:
        with output.open("w", encoding="utf-8", errors="replace") as fh:
            proc = subprocess.Popen(argv, stdout=fh, stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL, **_no_window())
            while True:
                try:
                    code = proc.wait(timeout=_WAIT)
                    break
                except subprocess.TimeoutExpired:
                    if stopped():
                        if converter.docker:
                            subprocess.run(cmd + ["kill", name], capture_output=True,
                                           **_no_window())
                        proc.kill()
                        proc.wait()
                        raise Cancelled() from None
        made = work / final.name
        if code != 0 or not made.is_file():
            tail = output.read_text(encoding="utf-8", errors="replace").strip().splitlines()
            raise MsconvertError(f"msConvert could not convert {raw} (exit {code}): "
                                 + " / ".join(tail[-4:] or ["no output"]))
        os.replace(made, final)
        note = final.with_name(final.name + RECORD_SUFFIX)
        note.write_text(json.dumps(_made_from(converter, raw, release), indent=1),
                        encoding="utf-8")
    finally:
        shutil.rmtree(work, ignore_errors=True)


def record(converter: Converter, mapping: Mapping[str, Path]) -> dict:
    """The read record's ``converted`` block: the folder, msConvert's release and options, and
    each run's recorded path with its mzML's name."""
    return {"folder": str(converter.folder), "release": converter.release(),
            "docker": converter.docker, "options": list(converter.options),
            "files": {str(k): Path(v).name for k, v in mapping.items()}}


def recorded_mzml(source: Mapping | None, recorded: str, converted: str | Path | None = None
                  ) -> Path | None:
    """The mzML a read recorded in ``source`` read for the run recorded as ``recorded`` (in the
    record's folder, or ``converted`` when given); None when that run was not converted."""
    block = (source or {}).get("converted") or {}
    name = (block.get("files") or {}).get(str(recorded))
    if not name:
        return None
    folder = converted if converted is not None else block.get("folder")
    return None if folder is None else Path(folder) / name
