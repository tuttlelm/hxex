# SPDX-License-Identifier: GPL-3.0-or-later
"""Command-line entry point (``hxex``).

::

    hxex init [--format F] [-o hxex.toml]   write a project file with every default
    hxex set PROJECT SETTING VALUE          change one setting of the project file
    hxex check PROJECT                      check it and show what would be read
    hxex run PROJECT                        read, pick, fit, bootstrap: the bundle and tables, or
                                            bring them up to date (only what changed)
    hxex report PROJECT|BUNDLE [--figures]  the tables (and the figures) from a saved bundle
    hxex info PROJECT|BUNDLE                what a bundle holds
    hxex analyse PROJECT|BUNDLE...          the post-fitting analysis: tables and figures
    hxex explain [NAME] [--project PROJECT] what a flag, control note or left-out reason means

The project file is described in :mod:`hxex.config`. Progress and messages go to stderr through
``logging`` (``-q`` for warnings only, ``-v`` for more); results and summaries go to stdout.
Ctrl-C stops a run cleanly after the current step (a second Ctrl-C aborts at once); a run
stopped during its bootstrap keeps the bundle of its fits, which ``hxex run`` completes.
Exit status: 0 done, 1 an error (its message is logged), 2 a usage error, 130 stopped.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import logging
import os
import signal
import sys
import threading
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

log = logging.getLogger("hxex.cli")

EXIT_ERROR, EXIT_STOPPED = 1, 130


def build_parser() -> argparse.ArgumentParser:
    from .config import FORMATS

    parser = argparse.ArgumentParser(
        prog="hxex",
        description="Multimodal binomial-mixture analysis of HDX-MS spectra.",
        epilog="Paths given on the command line are relative to the folder you run the command "
               "from; paths in the project file are relative to the project file's folder.",
    )
    parser.add_argument("--version", action=_Version, nargs=0,
                        help="show hxex's version, with the commit it was installed from")
    noise = parser.add_mutually_exclusive_group()
    noise.add_argument("-q", "--quiet", action="store_true", help="warnings and errors only")
    noise.add_argument("-v", "--verbose", action="store_true", help="more messages")
    parser.add_argument("--progress-every", type=_seconds, default=30.0, metavar="SECONDS",
                        help="seconds between progress lines (default 30)")
    parser.add_argument("--progress-format", choices=("text", "json"), default="text",
                        help="json: also a line '@hxex-progress {...}' with the stage, the share "
                             "done and the time left, for a program to read (hxex's window "
                             "draws its progress bar from them); text (default): the progress "
                             "lines only")
    parser.add_argument("--stop-from-input", action="store_true",
                        help="for a program running hxex (hxex's window): a line 'stop' on the "
                             "input stops after the current step, as Ctrl-C does, a second "
                             "aborts at once; the input closing stops too")
    sub = parser.add_subparsers(dest="command", metavar="COMMAND")

    p = sub.add_parser("init", help="write a project file with every default")
    p.add_argument("--format", choices=FORMATS, default="specexport",
                   help="the input format (default specexport)")
    p.add_argument("--project", default="my_project", help="the project name")
    p.add_argument("-o", "--output", default="hxex.toml",
                   help="the file to write (default hxex.toml; '-' for stdout)")
    p.add_argument("--force", action="store_true",
                   help="replace an existing file (without it, init refuses to write over one)")

    p = sub.add_parser("set", help="change one setting of a project file (no text editor "
                       "needed)")
    p.add_argument("project_file", metavar="hxex.toml",
                   help="the project file (hxex.toml, written by hxex init)")
    p.add_argument("setting", metavar="SETTING",
                   help="the setting as table.name, e.g. run.controls.d2o_fraction (the "
                        "settings page of the guide lists them)")
    p.add_argument("value", nargs="*", metavar="VALUE",
                   help='its new value: a number, true or false, text (no quotes needed: 20 '
                        'min, controls), or a list in quotes ("[1, 2]")')
    p.add_argument("--default", action="store_true",
                   help="switch the setting off again (a # in front), so that it takes its "
                        "default; give no value")

    p = sub.add_parser("check", help="check a project file and show what would be read, and where "
                                     "its results stand, stage by stage")
    p.add_argument("project_file", metavar="hxex.toml",
                   help="the project file (hxex.toml, written by hxex init)")
    _spectra_option(p)

    p = sub.add_parser("run", help="run a project, or bring its results up to date (only what "
                                   "changed is done again; hxex check shows what): read, pick, "
                                   "fit, bootstrap, write the bundle and tables (figures: hxex "
                                   "report)")
    p.add_argument("project_file", metavar="hxex.toml",
                   help="the project file (hxex.toml, written by hxex init)")
    p.add_argument("--bundle", help="the results bundle (instead of output.bundle; relative "
                                    "to the current folder, not to the project file's)")
    p.add_argument("--fresh", action="store_true",
                   help="start again: read, pick and fit everything anew instead of bringing "
                        "the existing results up to date (with [output] keep_previous = true "
                        "the earlier results are first moved to NAME.N)")
    p.add_argument("--keep-previous", action="store_true",
                   help="move the existing bundle (with its tables, figures and analysis "
                        "folders) to the next generation, NAME.N, first, and update from it "
                        "(to compare the two)")
    p.add_argument("--overwrite", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--refit", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--reread", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--device", help="cpu, cuda, cuda:1, ... (instead of run.fit.backend)")
    _spectra_option(p)
    _threads_option(p)

    p = sub.add_parser("resume", help="retired: hxex run continues a stopped stage and brings "
                                      "the results up to date")
    p.add_argument("bundle", metavar="hxex.toml|BUNDLE", help=argparse.SUPPRESS)
    p.add_argument("--device", help=argparse.SUPPRESS)
    p.add_argument("--threads", help=argparse.SUPPRESS)
    p.add_argument("--tables", nargs="?", const=True, default=None, help=argparse.SUPPRESS)

    p = sub.add_parser("report", help="write the tables again (with the review applied), and "
                                      "with --figures draw the figures, from the results; fits "
                                      "nothing")
    p.add_argument("bundle", metavar="hxex.toml|BUNDLE",
                   help="the project file (hxex.toml): its [output] bundle, with its [review] "
                        "decisions applied and its [figures] settings; or a results bundle (a "
                        "folder, or .zip)")
    _threads_option(p)
    p.add_argument("--tables", nargs="?", const=True, default=None, metavar="DIR",
                   help="where the tables go (default: beside the bundle, NAME_tables, or the "
                        "project file's [output] tables); they are always written, and with "
                        "[output] tables = false only when --tables is given")
    p.add_argument("--figures", nargs="?", const=True, default=None, metavar="DIR",
                   help="also draw the figures (default: beside the bundle, NAME_figures)")
    _output_options(p, "the tables and figures folders")
    p.add_argument("--series", choices=("flagged", "all"),
                   help="which series to draw (default: [figures] series, else flagged)")
    p.add_argument("--k", type=int, metavar="K",
                   help="draw every series at this number of populations (default: [figures] "
                        "k, else each spectrum's own)")
    p.add_argument("--format", dest="fig_format", choices=("pdf", "png", "svg"),
                   help="figure file format")

    p = sub.add_parser("analyse", aliases=["analyze"],
                       help="the post-fitting analysis of a bundle: tables and figures")
    p.add_argument("source", metavar="hxex.toml|BUNDLE", nargs="+",
                   help="the project file, hxex.toml (its [analysis] settings, and "
                        "[analysis.runs] or output.bundle; a file with only [analysis] is "
                        "enough), a bundle, or several bundles to compare as separate runs "
                        "(NAME=BUNDLE, or BUNDLE named after its file; the tables get a run "
                        "column)")
    p.add_argument("--bundle", help="the bundle (instead of the project's output.bundle; "
                                    "relative to the current folder, not to the project file's)")
    p.add_argument("--out", help="the output directory (default: [analysis] out, else the "
                                 "bundle's name + _analysis + _REFERENCE when there is a "
                                 "reference, e.g. results_analysis_WT, or + _GROUP for each "
                                 "group of [analysis.groups])")
    _output_options(p, "the analysis folder")
    p.add_argument("--reference", help="the reference sample (instead of [analysis] reference; "
                                       "RUN:sample when the sample is in several runs); "
                                       "several, separated by commas, or all (every sample): "
                                       "a folder each")
    p.add_argument("--group", help="the group(s) of [analysis.groups] to analyse, separated by "
                                   "commas (default: every group)")
    p.add_argument("--format", dest="fig_format", choices=("pdf", "png", "svg"),
                   help="figure file format")
    _threads_option(p)

    p = sub.add_parser("info", help="what the results hold, and where they stand, stage by "
                                    "stage")
    p.add_argument("bundle", metavar="hxex.toml|BUNDLE",
                   help="the project file (hxex.toml): its [output] bundle, and what its "
                        "[review] table decides; or a results bundle (a folder, or .zip)")
    p.add_argument("--verify", action="store_true", help="also check every file's checksum")

    p = sub.add_parser("figures", help="which figures report --figures and analyse would draw "
                                       "with the project's settings, and why the others not")
    p.add_argument("project", metavar="hxex.toml",
                   help="the project file; its results are read when they exist (counts, and "
                        "what only the results can tell)")
    p.add_argument("--settings-only", action="store_true",
                   help="judge by the settings alone, without reading the results")

    p = sub.add_parser("explain", help="what a flag, control note, population-test flag, "
                                       "spectrum quality score, or left-out reason means "
                                       "(every one, without a name)")
    p.add_argument("name", nargs="*", metavar="NAME",
                   help="the word as the tables write it (off_mz, fd_median, "
                        "\"stand-in control\"); none: list them all")
    p.add_argument("--project", metavar="hxex.toml",
                   help="give the thresholds with this project's settings (default: the "
                        "defaults)")

    p = sub.add_parser("gui", help="open hxex's window (needs the gui extra: pip install "
                                   "\"hxex[gui]\")")
    p.add_argument("path", nargs="?", metavar="PATH",
                   help="what to open: a GUI session file (.hxexgui), a project file "
                        "(hxex.toml, with its results), or a results bundle")
    from .gui import add_scheme_arguments

    add_scheme_arguments(p)
    return parser


class _Version(argparse.Action):
    """``--version``: the version and the commit (asked of git only when wanted)."""

    def __call__(self, parser, namespace, values, option_string=None):
        from . import version_text

        sys.stdout.write(version_text() + "\n")
        parser.exit()


def _spectra_option(p) -> None:
    p.add_argument("--spectra", metavar="PATH",
                   help="take the raw spectra stored in this bundle (or spectra file) instead "
                        "of reading the input (as input.spectra)")


def _output_options(p, folder: str) -> None:
    """--keep-previous (and the retired --overwrite) for a command that writes an output
    folder: hxex's folders are written again without being asked."""
    holds = "they hold" if folder.endswith("folders") else "it holds"
    p.add_argument("--overwrite", action="store_true", help=argparse.SUPPRESS)
    p.add_argument("--keep-previous", action="store_true",
                   help=f"move {folder} to NAME.N first when {holds} earlier output, instead "
                        "of writing it again")


def _threads_option(p) -> None:
    p.add_argument("--threads", type=_positive_int, metavar="N",
                   help="CPU threads (default: the project file's threads, else PyTorch's)")


def _positive_int(text: str) -> int:
    try:
        value = int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a whole number of at least 1, not "
                                         f"'{text}'") from None
    if value < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return value


def _seconds(text: str) -> float:
    try:
        value = float(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"must be a number of seconds, not '{text}'") from None
    if value < 0:
        raise argparse.ArgumentTypeError("must be 0 or more")
    return value


@contextlib.contextmanager
def _threads(n: int | None):
    """PyTorch's CPU threads set to ``n`` while a command runs (restored afterwards; None leaves
    PyTorch's choice). The setting is the process's, which the command line owns."""
    if n is None:
        yield
        return
    import torch

    before = torch.get_num_threads()
    torch.set_num_threads(n)
    log.info("using %d CPU thread(s)", n)
    try:
        yield
    finally:
        torch.set_num_threads(before)


@contextlib.contextmanager
def _logging_to_stderr(args):
    """hxex's messages on stderr while a command runs (the logger is restored afterwards, for
    programs and tests that call :func:`main`)."""
    level = logging.WARNING if args.quiet else logging.DEBUG if args.verbose else logging.INFO
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(logging.Formatter("%(asctime)s %(message)s", datefmt="%H:%M:%S"))
    logger = logging.getLogger("hxex")
    saved = logger.handlers[:], logger.level, logger.propagate
    logger.handlers[:] = [handler]
    logger.setLevel(level)
    logger.propagate = False
    try:
        yield
    finally:
        logger.handlers[:], logger.level, logger.propagate = saved


def _say(text: str = "") -> None:
    """A line of a result or summary, on stdout."""
    sys.stdout.write(text + "\n")


class _Stop:
    """The cancel hook of a command: True after Ctrl-C (a second Ctrl-C aborts at once), or
    after a line 'stop' on the input with ``--stop-from-input`` (:func:`_stop_from_input`)."""

    active: _Stop | None = None  # the hook of the command running, for the input's stop
    early = False  # a stop from the input before the command was ready: taken when it is

    def __init__(self):
        self.asked = False

    def __call__(self) -> bool:
        return self.asked

    def _on_interrupt(self, signum, frame):
        if self.asked:  # a second stop (from the input, which cannot reset this handler)
            raise KeyboardInterrupt
        self.asked = True
        log.warning("stopping after the current step (Ctrl-C again to abort now)")
        signal.signal(signal.SIGINT, signal.default_int_handler)

    @contextlib.contextmanager
    def installed(self):
        _Stop.active = self
        if _Stop.early:  # taken once: a process running two commands in turn stops only the
            # one the stop was for (audit of 2026-11-15, A open question 5)
            _Stop.early = False
            self.asked = True
            log.warning("stopping after the current step (Stop again to abort now)")
        try:
            try:
                previous = signal.signal(signal.SIGINT, self._on_interrupt)
            except ValueError:  # not the main thread: no handler, Ctrl-C raises as usual
                yield self
                return
            try:
                yield self
            finally:
                signal.signal(signal.SIGINT, previous)
        finally:
            _Stop.active = None


def _input_stop() -> None:
    """A 'stop' from the input: the running command stops after its current step; a second
    (or a command without a cancel hook) aborts at once, as a second Ctrl-C does."""
    import _thread

    active = _Stop.active
    if active is not None and not active.asked:
        active.asked = True
        log.warning("stopping after the current step (Stop again to abort now)")
    elif active is None and not _Stop.early:  # not ready yet: stop when it is
        _Stop.early = True
    else:
        _thread.interrupt_main()


def _stop_from_input(stream=None) -> threading.Thread:
    """``--stop-from-input``: a thread that reads the input line by line; 'stop' stops the
    command (:func:`_input_stop`), and so does the input closing (the program that started
    hxex is gone), once."""
    stream = stream if stream is not None else sys.stdin
    lines = _windows_pipe_lines(stream) if os.name == "nt" else None

    def watch():
        try:
            for line in (lines if lines is not None else stream):
                if line.strip().lower() == "stop":
                    _input_stop()
        except (OSError, ValueError):
            pass
        active = _Stop.active
        if not _Stop.early and (active is None or not active.asked):
            _input_stop()

    thread = threading.Thread(target=watch, name="hxex-stop-from-input", daemon=True)
    thread.start()
    return thread


def _windows_pipe_lines(stream):
    """The input's lines on Windows, read only once they have arrived: a thread blocked reading
    a pipe there blocks other uses of the same pipe, and a command run by a program stalled so
    (CI, 2026-11-03). None when the input is not a pipe (a console: read as usual)."""
    import ctypes
    import msvcrt
    import time
    from ctypes import wintypes

    try:
        handle = wintypes.HANDLE(msvcrt.get_osfhandle(stream.fileno()))
    except (OSError, ValueError, AttributeError):
        return None
    peek = ctypes.windll.kernel32.PeekNamedPipe
    available = wintypes.DWORD()
    if not peek(handle, None, 0, None, ctypes.byref(available), None):
        return None  # not a pipe

    def lines():
        fd, pending = stream.fileno(), b""
        while True:
            if not peek(handle, None, 0, None, ctypes.byref(available), None):
                return  # the pipe closed: the end of the input
            if available.value:
                pending += os.read(fd, available.value)
                *done, pending = pending.split(b"\n")
                for line in done:
                    yield line.decode("utf-8", errors="replace")
            else:
                time.sleep(0.1)

    return lines()


def _progress(args, **kwargs):
    """The progress hook of a command: lines every ``--progress-every`` seconds, and with
    ``--progress-format json`` a line for a program as well (:func:`_progress_json`)."""
    from .hooks import ProgressLog

    report = _progress_json if getattr(args, "progress_format", "text") == "json" else None
    return ProgressLog(interval=args.progress_every, report=report, **kwargs)


PROGRESS_PREFIX = "@hxex-progress "


def _progress_json(record: dict) -> None:
    """One progress record as a line on stderr: ``@hxex-progress`` and the record as JSON."""

    sys.stderr.write(PROGRESS_PREFIX + json.dumps(record) + "\n")
    sys.stderr.flush()


def _beside(bundle: Path, value, suffix: str) -> Path | None:
    if value is None:
        return None
    return bundle.with_name(bundle.name + suffix) if value is True else Path(value)


# --- commands -----------------------------------------------------------------------------------

def cmd_init(args) -> int:
    from .config import template

    if not args.project or ":" in args.project:
        log.error("--project must be a name (non-empty text without ':'), not %r", args.project)
        return EXIT_ERROR
    text = template(args.format, args.project)
    if args.output == "-":
        sys.stdout.write(text)
        return 0
    out = Path(args.output)
    if out.exists() and not args.force:
        log.error("%s exists (use --force to replace it)", out)
        return EXIT_ERROR
    out.write_text(text, encoding="utf-8")
    log.info("wrote %s (format %s): edit the input paths (in a text editor, or with 'hxex set "
             "%s SETTING VALUE'), then 'hxex check %s'. The output "
             "bundle and the folders named after it (NAME_tables, NAME_figures, NAME_analysis_..., "
             "NAME.N) are "
             "hxex's: later runs replace or rename them", out, args.format, out, out)
    return 0


def cmd_set(args) -> int:
    from .project_edit import set_setting

    if args.default == bool(args.value):
        log.error("give the new value of %s, or --default to return it to its default (not "
                  "both)", args.setting)
        return 2
    change = set_setting(args.project_file, args.setting,
                         None if args.default else " ".join(args.value))
    _say(change.describe())
    return 0


def _project(args, *, analysis_only: bool = False, warn: bool = True):
    """The project of ``args.project_file``, with ``--spectra`` in place of input.spectra
    (``analysis_only``: a file with only an ``[analysis]`` table is accepted)."""
    from .config import load_project

    project = load_project(args.project_file, analysis_only=analysis_only,
                           spectra=getattr(args, "spectra", None) or None)
    if warn:  # hxex check says it in its preset line
        _preset_warning(project)
    return project


def _preset_warning(project) -> None:
    """Log the settings the project file sets otherwise than its preset (they win)."""
    from .config import preset_warning

    if (text := preset_warning(project)) is not None:
        log.warning(text)


def _pooled_identity_lines(project, entries) -> list[str]:
    """``hxex check``'s lines on a pooled project's possible identities: how many peptide
    sequences are isoform, class, ambiguous or none against ``[input] pooled_fasta``, with the
    unmatched ones and those numbered differently in a candidate named. Returns the problems
    (a FASTA that cannot be read); unmatched peptides are only listed."""
    from .io import ReadError
    from .io.pooled import LEVELS, candidates_record, identities

    inp = project.input
    if inp.pooled_fasta is None:
        _say(f"{'identities':14s} none: [input] pooled_fasta names what may be in the sample")
        return []
    try:
        record = candidates_record(inp.pooled_fasta, inp.pooled_classes or ())
    except ReadError as exc:
        return [str(exc)]
    found = identities({"pooled_candidates": record},
                       {(e.peptide, e.start_seq) for e in entries},
                       registry=project.run.registry) or {}
    counts = Counter(x.level for x in found.values())
    classes = record["classes"]
    _say(f"{'identities':14s} {len(found)} peptide sequences against {record['file']} "
         f"({len(record['records'])} records"
         + (f"; classes {', '.join(classes)}" if classes else "; no classes named") + "): "
         + ", ".join(f"{counts.get(level, 0)} {level}" for level in LEVELS))
    for title, keys in (
            ("no candidate", sorted(k for k, x in found.items() if x.level == "none")),
            ("numbered differently in a candidate",
             sorted(k for k, x in found.items() if x.offset_text))):
        if keys:
            shown = ", ".join(f"{pep} ({start})" for pep, start in keys[:5])
            _say(f"  {title}: {len(keys)}: {shown}" + (", ..." if len(keys) > 5 else ""))
    from .analysis.pooled import pooled_forms

    forms = pooled_forms([(e.peptide, e.start_seq, e.end_seq, e.modification) for e in entries],
                         record, registry=project.run.registry)
    _say(f"{'forms':14s} {len(forms.forms)}, the fewest candidates that explain every peptide "
         "(own peptides in brackets): "
         + ", ".join(f"{f.name} ({len(f.own)})" for f in forms.forms))
    for alternative in forms.alternatives:
        _say(f"  also a minimum set: {', '.join(alternative)}")
    if not forms.exact:
        _say("  found one form at a time (too many candidates to search every set)")
    return []


def cmd_check(args) -> int:
    """Print what the project would read, then every problem found (each a line; the exit
    status says whether there were any)."""

    from .config import (
        FOLDER_FORMATS,
        ProjectError,
        describe,
        folder_entries,
        stored_spectra_source,
    )

    project = _project(args, analysis_only=True, warn=False)
    lines = describe(project)
    problems: list[str] = _check_review_ids(project, lines)
    for key, value in lines.items():
        _say(f"{key:14s} {value}")
    inp = project.input
    peptide_roles: dict | None = None  # the control roles of each peptide (folder formats)
    read_samples: list[str] | None = None  # the samples the project reads, where known
    if inp is None:
        _say(f"{'input':14s} none (a project file for hxex analyse)")
    elif inp.spectra is not None:
        try:
            source = stored_spectra_source(inp.spectra) or {}
        except ProjectError as exc:
            problems.append(str(exc))
        else:
            _say(f"{'spectra':14s} stored in {inp.spectra} (read by "
                 f"{source.get('reader', 'unknown')}, project {source.get('project', 'unknown')}"
                 "); the input files are not read")
    elif inp.format in FOLDER_FORMATS:
        from .io import ReadError
        from .io.entries import filter_entries

        before = len(problems)
        if inp.peptides is not None and not inp.peptides.is_file():
            problems.append(f"input.peptides {inp.peptides}: no such file")
        if not inp.data_dir.is_dir():
            problems.append(f"input.data_dir {inp.data_dir}: no such directory")
        if len(problems) == before:
            # as the read takes them: only [input] samples (their warnings and refusals, not
            # those of samples the project does not read: owner, 2026-11-13), a peptide
            # table's rows filtered by samples, peptide_ranges and peptide_region (scan
            # filters by itself)
            try:
                found = folder_entries(project)
            except ReadError as exc:  # the FASTA against the folder names, a repeated row
                problems.append(str(exc))
        if len(problems) == before:
            entries = filter_entries(found, samples=inp.samples,
                                     peptide_ranges=inp.peptide_ranges,
                                     peptide_region=inp.peptide_region)
            samples = Counter(e.sample for e in entries)
            read_samples = sorted(s for s in samples if s)
            _say(f"{'entries':14s} {len(entries)} in {inp.data_dir}")
            peptide_roles = {}
            roles = _folder_control_files(inp, entries, peptide_roles)
            if roles is None:
                peptide_roles = None
            for s, n in sorted(samples.items()):
                _say(f"  {s or '(no sample)'}: {n}" + _control_file_text(roles, s))
            if roles is None:
                _say(f"{'controls':14s} the column labels of each sheet mark them (undeut, TD)")
            have = {e.sample for e in found if e.sample}
            missing = [s for s in inp.samples or () if s not in have]
            if missing:  # a misspelt sample is otherwise silently absent: name every sample
                every = ", ".join(_every_sample(project)) or "none"
                for s in missing:
                    problems.append(f"[input] samples: no sample {s!r} in {inp.data_dir} "
                                    f"(samples found: {every})")
            if not entries:
                problems.append(f"no spectra of format {inp.format} in {inp.data_dir}"
                                + _format_hint(project))
            if inp.format == "specexport" and (project.analysis is None
                                               or project.analysis.fasta is None):
                from .io.specexport import _fasta_files

                wanted = {s.lower() for s in inp.samples} if inp.samples else None
                _say(f"{'sequences':14s} "
                     + _fasta_note(inp.data_dir, ({"file": p.name}
                                                  for p in _fasta_files(inp.data_dir)
                                                  if wanted is None
                                                  or p.stem.lower() in wanted)))
            if inp.format == "pooled":
                problems += _pooled_identity_lines(project, entries)
            problems += _check_peptides(project, entries)
            problems += _check_folder_files(project, entries)
            problems += _check_copied_files(project, entries)
            problems += _check_controls_present(project, roles)
            if len(problems) == before and _has_rules(project):
                from .io import spectrum_index

                try:
                    index = spectrum_index(
                        entries, inp.data_dir, inp.format, project=project.project,
                        samples=inp.samples, peptide_ranges=inp.peptide_ranges,
                        peptide_region=inp.peptide_region)
                except ReadError as exc:
                    problems.append(str(exc))
                else:
                    problems += _check_exclusions(project, index, inp.format)
    else:
        rows: list[dict] = []
        before = len(problems)
        read_samples = sorted({str(r.sample) for r in inp.runs if r.sample
                               and (not inp.samples or r.sample in inp.samples)})
        problems += _check_scan_files(project, rows)
        problems += _check_copied_runs(project)
        if inp.pooled_fasta is not None and inp.peptides.is_file():  # raw files of a pool
            from .io import read_peptide_table
            from .io.entries import SCAN_REQUIRED

            problems += _pooled_identity_lines(
                project, read_peptide_table(inp.peptides, required=SCAN_REQUIRED))
        problems += _check_controls_present(project, None)
        if len(problems) == before and _has_rules(project):
            from .exclusions import SpectrumIndex

            problems += _check_exclusions(project, SpectrumIndex.from_rows(rows), inp.format)
    if inp is not None:
        _say(f"{'correction':14s} {_correction_text(project, peptide_roles)}")
    if project.analysis is not None and project.analysis.groups:
        problems += _group_lines(project.analysis, read_samples)
        _shared_check_line(project)
    if inp is not None and inp.retention_times is not None and not inp.retention_times.is_file():
        problems.append(f"input.retention_times {inp.retention_times}: no such file")
    if inp is not None and inp.rt_elution_windows is not None:
        from .config import elution_window_problems

        found = elution_window_problems(project)
        problems += found
        if not found:
            from .io.elution_windows import read_elution_windows

            rows = read_elution_windows(inp.rt_elution_windows)
            peptides = sum(w.is_peptide for w in rows)
            _say(f"{'elution windows':14s} {peptides} for a whole peptide, {len(rows) - peptides} "
                 f"for one ion, in {len({w.file for w in rows})} file(s), from "
                 f"{inp.rt_elution_windows}")
    problems += _check_ks(project)
    if inp is not None and project.run.picker.pick == "profile_fit":
        _say(f"{'bin values':14s} fitted to the profile (pick = \"profile_fit\"; measure and "
             "area_fwhm not used): peptide ions in profile mode; fragment ions and centroided "
             "spectra keep the pick")
        quality = project.run.quality
        level = None if quality is None else quality.min_purity
        _say(f"{'purity':14s} " + (f"low_purity below {level:g} ([run.quality] min_purity)"
                                    if level is not None else "low_purity off"))
    if inp is not None and getattr(project.run.fit, "noise", None) is not None \
            and project.run.fit.noise.estimate == "controls":
        _say(f"{'noise':14s} {_noise_plan_text(inp.format, project.run.population_test)}")
    if inp is not None:
        device, problem = _device_text(project)
        _say(f"{'fits on':14s} {device}")
        if problem:
            problems.append(problem)
    for n, line in enumerate(output_lines(project)):
        _say(f"{'' if n else 'outputs':14s} {line}")
    if project.output.bundle is not None:
        for key, text in _stage_rows(project, project.output.bundle):
            _say(f"{key:14s} {text}")
    warned = _setting_key_lines(project)
    if warned:  # warnings, not problems (owner, 2026-11-19): the values are only unused
        sys.stdout.flush()
        for line in warned:
            log.warning("%s", line)
        sys.stderr.flush()
    if problems:  # after the status block, and the verdict last, whatever the terminal buffers
        sys.stdout.flush()
        for p in problems:
            log.error("%s", p)
        sys.stderr.flush()
        _say(f"not ok: {len(problems)} problem(s) found (listed above)")
        return EXIT_ERROR
    _say("ok")
    return 0


def _setting_key_lines(project) -> list[str]:
    """The keys of per-sample settings that name no sample of the data (or, for
    ``[analysis.fragments.labels]``, no condition of ``[[input.fragments]]``), so their values
    are never used (:func:`hxex.analysis.unknown_setting_keys`). Every sample of the data counts,
    whatever ``[input] samples`` says (a key for a sample not read now is not a mistake). None
    checked for a project without input, or comparing runs (``[analysis.runs]``: their bundles
    hold the samples, and ``hxex analyse`` checks against them)."""
    from types import SimpleNamespace

    from .analysis import unknown_setting_keys
    from .analysis.fragments import _condition
    from .config import data_samples

    config, inp = project.analysis, project.input
    if config is None or inp is None or config.runs or inp.spectra is not None:
        return []
    samples = data_samples(project)
    if not samples:
        return []  # the data do not say (a message about them comes from the read)
    conditions = {_condition(SimpleNamespace(
        entry=SimpleNamespace(extra={"condition": f.label}), activation=f.activation,
        preactivation=f.preactivation, filter_contains=f.filter_contains,
        filter_excludes=f.filter_excludes)) for f in inp.fragments}
    return unknown_setting_keys(config, samples, conditions=conditions)


def _group_lines(analysis, read: list[str] | None) -> list[str]:
    """``hxex check``'s ``groups`` lines (one per group of ``[analysis.groups]``: its
    reference, its samples by label, and whether its regions and sites are its own or the
    shared ones) and the samples read in no group; returned: the problems (a group's sample
    that the project does not read). ``read``: the samples read, None where unknown (stored
    spectra, an analysis-only file). Separate runs (``[analysis.runs]``) name their samples
    by run, so they are not checked here (``hxex analyse`` does)."""
    shared = analysis.annotations
    problems = []
    for n, (name, group) in enumerate(analysis.groups.items()):
        samples = ", ".join(s if label == s else f"{label} = {s}"
                            for label, s in zip(group.labels, group.samples, strict=True))
        own = []
        for kind in ("regions", "sites"):
            items = getattr(group, kind)
            count = len(getattr(shared, kind)) if items is None else len(items)
            own.append(f"{count} {kind}" + (" (shared)" if items is None and count else
                                            "" if items is None else " (its own)"))
        _say(f"{'' if n else 'groups':14s} {name}: reference {group.reference}; samples "
             f"{samples}; {', '.join(own)}")
        if read is not None and not analysis.runs:
            problems += [f"[analysis.groups.{name}] samples: no sample {s!r} among those read "
                         f"({', '.join(read) or 'none'})" for s in group.samples
                         if s not in read]
    if read is not None and not analysis.runs:
        grouped = {s for g in analysis.groups.values() for s in g.samples}
        if left := [s for s in read if s not in grouped]:
            _say(f"{'':14s} in no group, so not analysed: {', '.join(left)}")
    return problems


def _sequence_sources(project) -> tuple[bool, set[str]]:
    """Whose protein sequence the shared-sequence check of ``[analysis.groups]`` will know:
    (every sample's, the samples named), from ``[analysis.fasta]``, a SpecExport folder's FASTA
    files, and the sequences a bundle stored."""
    from .io.bundle import bundle_manifest

    analysis, inp = project.analysis, project.input
    if isinstance(analysis.fasta, str):
        return True, set()
    known = {str(k) for k in (analysis.fasta or {})}
    if inp is not None and inp.format == "specexport" and inp.spectra is None \
            and inp.data_dir.is_dir():
        from .io.specexport import _fasta_files

        known |= {p.stem for p in _fasta_files(inp.data_dir)}
    bundle = project.output.bundle
    if bundle is not None and Path(bundle).exists():
        try:
            source = ((bundle_manifest(bundle) or {}).get("configs") or {}).get(
                "spectra_source") or {}
        except Exception:  # noqa: BLE001 - a bundle that does not read: said elsewhere
            source = {}
        known |= {str(k) for k in (source.get("sequences") or {})}
    return False, {k.lower() for k in known}


def _shared_check_line(project) -> None:
    """``hxex check``'s line on the peptides another protein in the same vial may share: for
    each vial (label) two groups or more hold, whether every partner's protein sequence is
    known, so that the check can be made (``[analysis] shared_sequences``)."""
    analysis = project.analysis
    vials: dict[str, list[tuple[str, str]]] = {}
    for name, group in analysis.groups.items():
        for label, sample in zip(group.labels, group.samples, strict=True):
            vials.setdefault(label, []).append((name, sample))
    from .analysis.shared import vial_groups

    # a vial two groups hold: a label in both that names both ("A+B"; "alone" names none)
    shared = {label: [(g, smp) for g, smp in v if g in vial_groups(label)]
              for label, v in vials.items()
              if len({g for g, _ in v} & set(vial_groups(label))) > 1}
    if not shared:
        _say(f"{'shared':14s} no vial in two groups (a label shared by groups must name them, "
             "\"A+B\" in groups A and B), so no peptide is checked for a shared sequence")
        return
    every, known = _sequence_sources(project)
    missing = sorted({s for v in shared.values() for _, s in v
                      if not every and s.lower() not in known})
    what = ("peptides another protein of the vial also has are "
            + ("left out" if analysis.shared_sequences == "leave_out"
               else "kept and marked (shared_with)"))
    _say(f"{'shared':14s} vials in several groups: {', '.join(shared)}; {what}"
         + (f"; no sequence known for {', '.join(missing)}, so their partners' peptides are "
            "not checked against them (name their FASTA in [analysis.fasta])" if missing
            else ""))


def _device_text(project) -> tuple[str, str | None]:
    """Where ``hxex run`` would fit, with this Python's PyTorch: the GPU
    or the CPU (and its threads), from ``[run.fit.backend] device`` ("auto" resolved), and
    the PyTorch and Python it was found with (a CPU-only PyTorch makes "auto" the CPU; owner,
    2026-11-08). The problem: a CUDA device asked for where there is none. The window's device
    choice and ``--device`` replace the setting for one command."""
    import sys

    import torch

    setting = project.run.fit.backend.device
    found = (f"PyTorch {torch.__version__} in {sys.prefix}"
             + ("" if torch.cuda.is_available() else ", which has no CUDA"))
    if setting.startswith("cuda") and not torch.cuda.is_available():
        return (f"none: [run.fit.backend] device = \"{setting}\" ({found})",
                f"[run.fit.backend] device = \"{setting}\", but this Python's PyTorch has no "
                "CUDA: use device = \"auto\" or \"cpu\", or run hxex from a Python whose "
                "PyTorch has CUDA (see the guide's install page)")
    device = project.run.fit.backend.torch_device()
    if device.type == "cuda" and (device.index or 0) >= torch.cuda.device_count():
        return (f"none: [run.fit.backend] device = \"{setting}\" ({found})",
                f"[run.fit.backend] device = \"{setting}\", but this computer has "
                f"{torch.cuda.device_count()} CUDA device(s) (cuda:0 to "
                f"cuda:{torch.cuda.device_count() - 1})")
    where = project.run.fit.backend.describe(threads=project.threads)
    return f"{where}: [run.fit.backend] device = \"{setting}\" ({found})", None


def _format_hint(project) -> str:
    """When a folder format finds nothing, whether another folder format's layout fits the
    folder: ``; the folder holds ... (format = "specexport"?)``, else empty."""
    import dataclasses

    from .config import FOLDER_FORMATS, folder_entries

    layouts = {"specexport": "sample folders with peptide folders",
               "hxexpress": "HX-Express spreadsheets", "pooled": "spectra of one sample"}
    for other in FOLDER_FORMATS:
        if other == project.input.format:
            continue
        try:
            n = len(folder_entries(dataclasses.replace(
                project, input=dataclasses.replace(project.input, format=other,
                                                   peptides=None))))
        except Exception:  # noqa: BLE001 - a layout that does not fit: no hint
            continue
        if n:
            return (f" (the folder holds {layouts[other]}, {n} spectra: format = "
                    f"\"{other}\"?)")
    return ""


EDITED_NOTE = "changed since hxex wrote"  # in output_lines: a folder the commands now refuse


def _edited_note(folder: Path, edited: list[str] | None = None) -> str:
    """``; 2 files changed since hxex wrote them (spectra.csv, uptake.csv): ...`` for a folder
    holding files hxex wrote that were changed since (``edited``, default looked up; the
    commands refuse to write it again: :func:`hxex.io.outputs.edited_refusal`); "" when none
    was."""
    if edited is None:
        from .io import edited_outputs

        edited = edited_outputs(folder)
    if not edited:
        return ""
    one = len(edited) == 1
    names = ", ".join(edited[:5]) + (", ..." if len(edited) > 5 else "")
    return (f"; {len(edited)} file{'' if one else 's'} {EDITED_NOTE} "
            f"{'it' if one else 'them'} ({names}): writing the folder again is refused until "
            f"{'it is' if one else 'they are'} moved out (or --keep-previous)")


def output_lines(project) -> list[str]:
    """What ``hxex check`` says of the project's output folders (:func:`hxex.stages.
    output_states`): which exist, which command writes each again, whether each was made from
    the results in the bundle now, and the files hxex wrote there that were changed since
    (:data:`EDITED_NOTE`)."""
    from .stages import NOT_DONE, output_states

    out = project.output
    bundle = out.bundle
    if bundle is None:
        return ["no [output] bundle"]

    def writes(command: str) -> str:
        return f"({command} {'write' if ' and ' in command else 'writes'} it)"

    lines = []
    if bundle.exists():
        lines.append(f"{bundle.name} exists {writes('hxex run')}")
    for state in output_states(project):
        if state.state == NOT_DONE:
            continue
        command = f" {writes(state.command)}" if state.command else ""
        lines.append(f"{state.folder.name}: {state.text}{command}"
                     f"{_edited_note(state.folder, state.edited)}")
    if not lines:
        return [f"none yet: hxex run writes {bundle.name}"]
    # said once for the block
    lines.append("each command writes its folder again (hxex run brings the bundle up to date); "
                 "--keep-previous keeps the earlier one as NAME.N"
                 + ("; [output] keep_previous = true moves the bundle with its folders first "
                    "when hxex run --fresh starts again" if out.keep_previous else ""))
    return lines


def _has_rules(project) -> bool:
    """Whether the project has exclusion rules for ``hxex check`` to count."""
    return bool(project.input.exclude or _view_exclude(project))


def _check_exclusions(project, index, reader: str) -> list[str]:
    """Count the spectra each exclusion rule matches among those the read would make
    (``index``, :class:`hxex.exclusions.SpectrumIndex`; the control roles of ``undeut_at`` and
    ``fulldeut_at`` applied first, as the run does): one line per rule, and a problem for each
    rule that matches nothing. ``[[review.exclude]]`` rules count among the spectra the
    ``[[input.exclude]]`` rules leave."""
    import dataclasses

    from .controls import ControlConfig, apply_control_roles
    from .exclusions import matches, unread_sample, unread_text, why_nothing

    controls = project.run.controls
    if isinstance(controls, ControlConfig) and (controls.undeut_at is not None
                                                or controls.fulldeut_at is not None):
        try:
            role = apply_control_roles(index.role, index.time, controls,
                                       where="[run.controls]")
        except ValueError as exc:
            return [str(exc)]
        index = dataclasses.replace(index, role=role.astype(object))
    problems = []
    left = np.ones(len(index), dtype=bool)
    for where, rules, within in (("input.exclude", project.input.exclude, None),
                                 ("review.exclude", _view_exclude(project), left)):
        for i, rule in enumerate(rules, start=1):
            hit = matches(rule, index, reader)
            if within is not None:
                hit &= within
            n = int(hit.sum())
            if where == "input.exclude":
                left &= ~hit
            text = f"[[{where}]] #{i} ({rule.describe()})"
            if n:
                _say(f"{'matched':14s} {text}: {n} of {len(index)} spectra")
                continue
            if unread_sample(rule, project.input.samples):  # shared with a project that does
                _say(f"{'not read':14s} {unread_text(where, i, rule)}")
                continue
            why = why_nothing(rule, index, reader) or (
                "each key matches some spectrum, but no spectrum matches them all")
            problems.append(f"{text} matches no spectrum: {why}. Correct the rule, or delete "
                            "it if this dataset has no such spectra")
    return problems


def _check_review_ids(project, lines: dict) -> list[str]:
    """A problem when the project's review table names spectra the results in its bundle do not
    have (``hxex report`` and the analysis would skip those rows), and the ``review table`` line
    of ``lines`` counting only the rows they have; nothing without a review table or a bundle
    (a table that cannot be read is :func:`hxex.config.describe`'s problem)."""
    import dataclasses

    from .io import open_bundle
    from .io.bundle import bundle_manifest
    from .io.mzml import kinetics_spectra
    from .review_table import move_entries, moved_sheet, read_review_table

    review, bundle = project.review, project.output.bundle
    if (review is None or not review.table or bundle is None or not bundle.exists()
            or bundle_manifest(bundle) is None):
        return []
    problems: list[str] = []
    sheet = read_review_table(review.table)
    with open_bundle(bundle) as b:
        ids = b.spectrum_ids()
        moves = move_entries(sheet.spectrum_id, ids, kinetics_spectra(b.spectra_source(), ids))
    known = set(map(str, ids))
    if moves:
        lines["review moves"] = (
            f"rows naming scans {bundle.name} no longer sums (a new retention window): "
            f"{moves.describe()}" + (f" ({moves.examples()})" if moves.examples() else ""))
    sheet = moved_sheet(sheet, moves)
    keep = [i for i, sid in enumerate(sheet.spectrum_id) if sid in known]
    unknown = [sid for sid in sheet.spectrum_id if sid not in known
               and sid not in moves.superseded]
    if not unknown:
        return problems
    matched = dataclasses.replace(sheet, **{name: tuple(getattr(sheet, name)[i] for i in keep)
                                            for name in ("spectrum_id", "status", "k", "note")})
    lines["review table"] = (f"{review.table}: {matched.describe()} (and {len(unknown)} row(s) "
                             f"naming spectra {bundle.name} does not have)")
    more = f", and {len(unknown) - 3} more" if len(unknown) > 3 else ""
    return problems + [
        f"[review] table {review.table}: {len(unknown)} row(s) name spectra the results in "
        f"{bundle.name} do not have ({', '.join(unknown[:3])}{more}); those rows would be "
        "skipped: copy each spectrum_id from spectra.csv, or delete the rows"]


def _check_folder_files(project, entries) -> list[str]:
    """One problem per entry of a SpecExport or pooled folder that the read would refuse from
    its file names (no file of the entry's charge, two files for one point; no file is
    opened), and one per peptide-table row whose sequence or residues differ from its folder's
    name (the run uses the table's and warns)."""
    inp = project.input
    if inp.format == "hxexpress":
        return []
    from .io import ReadError
    from .io.read import _input_path, folder_name_disagreements
    from .io.specexport import specexport_points

    problems = []
    for entry in entries:
        folder = inp.data_dir / _input_path(inp.format, entry)
        if not folder.is_dir():
            problems.append(f"{folder} not found (the peptide table's file column names the "
                            "peptide folder)")
            continue
        try:
            specexport_points(folder, entry)
        except ReadError as exc:
            problems.append(str(exc))
    if inp.peptides is not None:
        problems += folder_name_disagreements(entries, inp.format,
                                              registry=project.run.registry,
                                              data_dir=inp.data_dir)
    return problems


def _same_content(paths: list[Path]) -> list[tuple[Path, Path]]:
    """The pairs ``(first, copy)`` of ``paths`` whose files are identical byte for byte (a copy,
    a link, or one file reached by two names); only files of equal size are read, and empty
    files are never copies."""
    import hashlib

    def digest(path: Path) -> bytes:
        h = hashlib.blake2b(digest_size=16)
        with open(path, "rb") as f:
            while chunk := f.read(1 << 22):
                h.update(chunk)
        return h.digest()

    by_size: dict[int, list[Path]] = {}
    for p in paths:
        try:
            size = p.stat().st_size
        except OSError:  # a missing file is another check's problem
            continue
        if size:  # an empty file holds no spectrum
            by_size.setdefault(size, []).append(p)
    out = []
    for group in by_size.values():
        if len(group) < 2:
            continue
        first: dict[bytes, Path] = {}
        for p in group:
            try:
                other = first.setdefault(digest(p), p)
            except OSError:
                continue
            if other is not p:
                out.append((other, p))
    return out


_COPY_FIX = ("two replicates (or a replicate and a control) of one injection; remove the copy, or "
             "leave one out with an [[input.exclude]] rule (one file read for several samples "
             "is allowed)")


def _check_copied_files(project, entries) -> list[str]:
    """One problem per spectrum file of a SpecExport or pooled folder that is a copy of another
    file of the same peptide, charge, and sample (identical bytes; a time point or replicate
    copied under another name), which hxex run refuses after picking
    (:func:`hxex.pipeline.refuse_copies`). Only files of equal size are read. HX-Express sheets
    (spectra are columns of one file) are not assessed here."""
    inp = project.input
    if inp.format == "hxexpress":
        return []
    from .io import ReadError
    from .io.read import _input_path
    from .io.specexport import specexport_points

    problems = []
    for entry in entries:
        folder = inp.data_dir / _input_path(inp.format, entry)
        if not folder.is_dir():
            continue
        try:
            points = specexport_points(folder, entry)
        except ReadError:  # _check_folder_files says so
            continue
        for a, b in _same_content([p[3] for p in points]):
            problems.append(f"{b} is a copy of {a} (identical files for sample "
                            f"{entry.sample or '(no sample)'}, charge {entry.charge}): "
                            + _COPY_FIX)
    return problems


def _check_copied_runs(project) -> list[str]:
    """One problem per scan file listed for a sample that is a copy of another file of that
    sample (identical bytes, or one file under two names): its spectra would be replicates of
    one injection (hxex run refuses those it reads alike, :func:`hxex.pipeline.refuse_copies`;
    a copy read with another window would get through it).
    Only files of equal size are read; a file read as one spectrum (a time point or a control)
    is compared only with other such files, and a kinetics run (every scan its own time) with
    other kinetics runs, since only those give the same spectra. Two conditions whose scan
    filters select the same scans of one file are found by the run only."""
    inp = project.input
    by_sample: dict[tuple[str, bool], list[Path]] = {}
    for run in inp.runs:
        path = Path(run.path)
        path = path if path.is_absolute() else inp.data_root / path
        if path.is_dir():  # a Waters .raw folder: the run refuses copies it reads alike
            continue
        paths = by_sample.setdefault((run.sample, run.fixed), [])
        if path not in paths:  # the same name twice: the read says so
            paths.append(path)
    problems = []
    for (sample, _), paths in sorted(by_sample.items()):
        for a, b in _same_content(paths):
            problems.append(f"run {b} is a copy of {a} (identical files for sample {sample}): "
                            + _COPY_FIX)
    return problems


def _check_controls_present(project, roles: dict | None) -> list[str]:
    """A problem when ``[run.controls]`` is on but the input has no control of either kind:
    no control file counted (``roles``, SpecExport and pooled; None for the others), no run
    with a role (mzML and Thermo), and neither ``undeut_at`` nor ``fulldeut_at`` set. The run
    would take 0 D and d2o_fraction as every series' ends: no correction worth the name.
    HX-Express sheets (their labels are inside) and stored spectra are not assessed."""
    from .controls import ControlConfig

    controls, inp = project.run.controls, project.input
    if (not isinstance(controls, ControlConfig) or inp.spectra is not None
            or inp.format == "hxexpress"):
        return []  # "auto" is off without controls, and says so
    if controls.undeut_at is not None or controls.fulldeut_at is not None:
        return []
    if roles is not None:
        if any(roles.values()):
            return []
        where = "no Non- or Full- spectrum file was found"
    else:
        if any(run.role for run in inp.runs):
            return []
        where = "no [[input.runs]] has a role"
    return [f"[run.controls] is on, but the input has no control: {where}, and neither "
            "undeut_at nor fulldeut_at is set; every series would take 0 D and d2o_fraction "
            "as its ends (no back-exchange correction). Mark the control runs (role = "
            "\"undeut\" or \"fulldeut\"), set undeut_at / fulldeut_at, or delete "
            "[run.controls]"]


def _check_ks(project) -> list[str]:
    """A problem when ``[analysis] ks`` sets a K that ``[run.fit]`` does not try (``hxex
    analyse`` would refuse); left at its default, the analysis uses the Ks the run fits, which
    is said in a line."""
    from .analysis import AnalysisConfig

    analysis = project.analysis
    if analysis is None or project.input is None:
        return []
    tried = project.run.fit.k_values
    missing = [k for k in analysis.ks if k not in tried]
    if not missing:
        return []
    if analysis.ks == AnalysisConfig().ks:
        _say(f"{'analysis':14s} K = {', '.join(str(k) for k in analysis.ks if k in tried)} "
             f"(the run tries K up to {max(tried)})")
        return []
    return [f"[analysis] ks = {list(analysis.ks)}: K = {missing} are not tried by the run "
            f"([run.fit] k_max = {project.run.fit.k_max}): remove them from ks, or raise k_max"]


def _check_peptides(project, entries) -> list[str]:
    """One problem per peptide of ``entries`` (in table order) that does not tokenise with the
    project's registry: file and line (of the peptide table) or file name (entries found by
    scanning), the sequence and the reason, with a reminder of the modX labels."""
    from .chem import ChemistryError, parse_sequence

    inp = project.input
    problems = []
    for n, entry in enumerate(entries):
        try:
            parse_sequence(entry.peptide, project.run.registry)
        except ChemistryError as exc:
            where = (f"{inp.peptides} line {n + 2}" if inp.peptides is not None
                     else f"{entry.file}")
            problems.append(f"{where}: peptide {entry.peptide!r}: {exc} (modified residues "
                            "are modX labels such as acK or pS; unknown ones go in "
                            "[run.registry])")
    return problems


def _instrument_text(record: dict) -> str:
    """One line on a scan file's instrument and recorded resolving power, for ``hxex check``."""
    parts = [f"instrument {record['model']}" if record.get("model") else "instrument unknown"]
    powers = record.get("resolving_power") or {}
    if powers:
        at = record.get("resolving_power_mz")
        at_text = f" (quoted at m/z {at:g})" if at is not None and np.isfinite(at) else ""
        parts.append("resolving power " + ", ".join(
            f"{v if isinstance(v, str) else f'{v:g}'} at MS{level}" for level, v in powers.items())
            + at_text)
    return "; ".join(parts)


def _profile_text(record: dict) -> str:
    """One line on a scan file's profile scans, reduced or not, for ``hxex check``."""
    from .io.mzml import REDUCED_ZERO_SHARE

    parts = []
    for level, v in record["levels"].items():
        cut = f", weakest peaks kept {v['cut']:.1f} x the recorded noise" if "cut" in v else ""
        kind = "reduced" if v["zero_share"] >= REDUCED_ZERO_SHARE else "not reduced"
        parts.append(f"MS{level} {kind} ({v['zero_share']:.0%} of the points 0{cut})")
    return "profile scans: " + "; ".join(parts)


def _check_scan_files(project, index_rows: list | None = None) -> list[str]:
    """List each run's scans per target; the problems found. ``index_rows`` (a list) receives
    the spectra the read would make (:func:`hxex.io.mzml.scan_index_rows`), for the exclusion
    counts."""
    from .config import fragment_parent_problems, scan_targets, shared_precursors
    from .io import read_peptide_table
    from .io.entries import SCAN_REQUIRED
    from .io.mzml import (
        UNMATCHED_TEXT,
        MzmlFile,
        instrument_record,
        profile_record,
        records_noise,
        reduced_profile_text,
        scan_index_rows,
        target_applies,
        target_label,
        target_scans,
        unmatched_precursors,
    )

    inp = project.input
    if not inp.peptides.is_file():
        return [f"input.peptides {inp.peptides}: no such file"]
    if inp.format == "thermo" and inp.thermo_dir is not None and not inp.thermo_dir.is_dir():
        return [f"input.thermo_dir {inp.thermo_dir}: no such directory"]
    entries = read_peptide_table(inp.peptides, required=SCAN_REQUIRED)
    problems = _check_peptides(project, entries)
    if problems:
        return problems
    problems = fragment_parent_problems(project, entries)
    if problems:
        return problems
    targets = scan_targets(project)
    _say(f"{'targets':14s} {len(targets)} from {inp.peptides}")
    for text in shared_precursors(project):
        _say(f"{'precursors':14s} warning: {text}")
    profiles = []
    cut = {"files": [], "no_noise": []}  # what scan_cut would do, as the read decides it
    converter, to_convert = _check_conversion(project, problems)
    for run in inp.runs:
        path = Path(run.path)
        path = path if path.is_absolute() else inp.data_root / path
        name = path.name  # the run's own name (a Waters .raw folder keeps it)
        if inp.format == "mzml" and path.is_file() and path.suffix.lower() == ".raw":
            continue  # a Thermo .raw file: refused above (_check_conversion)
        if converter is not None and path in to_convert:
            _say(f"run {name}: sample {run.sample}, rep {run.rep}, {_run_time_text(run)}; "
                 "not converted yet (hxex run converts it with msConvert)")
            continue
        if converter is not None and path.is_dir() and path.suffix.lower() == ".raw":
            from .io.msconvert import converted_path

            path = converted_path(converter.folder, path)
        if not path.is_file():
            if not (converter is None and path.is_dir() and path.suffix.lower() == ".raw"):
                problems.append(f"run {path}: no such file")
            continue
        if inp.format == "thermo":
            from .io import ThermoFile

            opened = ThermoFile(path, thermo_dir=inp.thermo_dir)
        else:
            opened = MzmlFile(path)
        with opened as f:
            table = f.scans()
            mine = [t for t in targets if target_applies(t, run)]  # its sample's, and blank
            counts = [len(target_scans(table, run, t, inp.scans)) for t in mine]
            instrument = instrument_record(f)
            profiles.append(profile_record(f))
            if inp.scans.scan_cut is True or (
                    inp.scans.scan_cut == "auto" and (profiles[-1] or {}).get("reduced")):
                cut["files" if inp.scans.scan_cut is True or records_noise(f)
                    else "no_noise"].append(path.name)
            if index_rows is not None and _has_rules(project):
                index_rows += scan_index_rows(table, name, run, targets,
                                              project=project.project, config=inp.scans)
        none = [target_label(t) for t, n in zip(mine, counts, strict=True) if n == 0]
        _say(f"run {name}: sample {run.sample}, rep {run.rep}, {_run_time_text(run)}, "
             f"{len(table)} scans; {len(mine) - len(none)} of {len(mine)} targets have "
             "scans")
        if instrument is not None:
            _say("  " + _instrument_text(instrument))
        if profiles[-1] is not None:
            _say("  " + _profile_text(profiles[-1]))
        if getattr(getattr(project.run, "fit", None), "noise", None) is not None \
                and project.run.fit.noise.estimate == "controls":
            _say("  noise: this file's own curve, from "
                 + ("each scan against its neighbours" if run.time is None and not run.role
                    else "the odd and even halves of each spectrum's scans")
                 + _shape_plan_clause(project.run.population_test))
        unmatched = unmatched_precursors(table, mine, [True] * len(mine),
                                         [n > 0 for n in counts])
        if unmatched:
            _say("  warning: " + UNMATCHED_TEXT.format(n=len(unmatched),
                                                       rows=", ".join(unmatched)))
        for label in none[:10]:
            _say(f"  no scans: {label}")
        if len(none) > 10:
            _say(f"  ... and {len(none) - 10} more")
        if not mine:
            problems.append(f"run {name}: no peptide of the table is for sample "
                            f"{run.sample} (a peptide is read from the runs of its sample, or "
                            "from every run when its sample is empty)")
        elif len(none) == len(mine):
            problems.append(f"run {name}: no target has scans")
    if text := reduced_profile_text(profiles, cut=cut, setting=inp.scans.scan_cut):
        _say(f"{'profile':14s} warning: {text}")
    return problems


def _check_conversion(project, problems: list[str]):
    """For an mzml project: the Thermo ``.raw`` files listed (a problem each), and for the
    Waters ``.raw`` folders the converter and the folders still to convert (a line saying so);
    ``(None, set())`` when no folder is listed or msConvert is not found (a problem)."""
    from .config import msconvert_converter, run_path, waters_runs
    from .io.msconvert import THERMO_REFUSED, MsconvertError, check_names, is_thermo_raw, pending

    inp = project.input
    if inp.format != "mzml":
        return None, set()
    for run in inp.runs:
        if is_thermo_raw(run_path(project, run)):
            problems.append(f"run {run_path(project, run)} {THERMO_REFUSED}")
    raws = waters_runs(project)
    if not raws:
        return None, set()
    converter = msconvert_converter(project)
    try:
        check_names(raws)
        release = converter.release()
        todo = set(pending(converter, raws))
    except MsconvertError as exc:
        problems.append(str(exc))
        return None, set()
    how = " (Docker)" if converter.docker else ""
    _say(f"{'converted':14s} {len(raws)} Waters .raw folder{'s' if len(raws) != 1 else ''} with "
         f"msConvert {release}{how} into {converter.folder}: "
         + (f"{len(todo)} still to convert (hxex run converts them)" if todo
            else "every one up to date"))
    return converter, todo


_ROLE_NAMES = {"undeut": "undeuterated", "fulldeut": "fully deuterated"}


def _converted_info(block: dict) -> str:
    """``hxex info``'s line on the Waters ``.raw`` folders read through mzML converted by
    msConvert (the read record's ``converted`` block, :mod:`hxex.io.msconvert`)."""
    n = len(block.get("files") or {})
    return (f"{n} Waters .raw folder{'s' if n != 1 else ''} read through mzML converted with "
            f"msConvert {block.get('release', '(release unknown)')}"
            + (" (Docker)" if block.get("docker") else "") + f" in {block.get('folder')}")


def _run_time_text(run) -> str:
    """What a scan-format run's spectra are: its time, its control role, both, or scan times."""
    from .io import format_time

    parts = [] if run.time is None else [f"time {format_time(run.time)}"]
    if run.role:
        parts.append(f"{_ROLE_NAMES[run.role]} control")
    return ", ".join(parts) if parts else "scan times"


def _folder_control_files(inp, entries, peptides: dict | None = None) -> dict | None:
    """The control files of a SpecExport or pooled folder by (sample, role), counted from the
    file names (the data are not read); None for HX-Express sheets, whose labels are inside.
    ``peptides``, when given, is filled with the control roles of each peptide (sample,
    peptide, modification: its charge states together, as :func:`hxex.controls.choose_controls`
    counts them), every peptide of ``entries`` a key."""
    if inp.format == "hxexpress":
        return None
    from .io.read import _input_path
    from .io.specexport import parse_specexport_filename, parse_specexport_token

    counts: Counter = Counter()
    for entry in entries:
        key = (entry.sample, entry.peptide, " ".join(
            x for x in str(entry.modification).split() if not x.startswith("undeut_mz:")))
        if peptides is not None:
            peptides.setdefault(key, set())
        folder = inp.data_dir / _input_path(inp.format, entry)
        if not folder.is_dir():
            continue
        for path in folder.glob("*.csv"):
            parsed = parse_specexport_filename(path.name)
            if parsed is not None and parsed[2] == entry.charge:
                role = parse_specexport_token(parsed[0])[1]
                if role:
                    counts[(entry.sample, role)] += 1
                    if peptides is not None:
                        peptides[key].add(role)
    return counts


def _correction_text(project, peptides: dict | None = None) -> str:
    """Whether the run will correct for back-exchange, and why, for ``hxex check``: counted by
    peptide from the control files (``peptides``, from :func:`_folder_control_files`), by run
    for the scan formats ([[input.runs]] role), and left to the read for HX-Express sheets and
    stored spectra (whose roles are inside the data)."""
    from .controls import AUTO, ControlConfig, ControlsChoice

    controls, inp = project.run.controls, project.input
    setting = AUTO if controls == AUTO else ("off" if controls is None else "on")
    d2o = (controls.d2o_fraction if isinstance(controls, ControlConfig)
           else ControlConfig.d2o_fraction)
    if peptides is not None:
        with_fd = sum("fulldeut" in r for r in peptides.values())
        with_un = sum("undeut" in r for r in peptides.values())
        on = setting == "on" or (setting == AUTO and with_fd > 0 and with_un > 0)
        return ControlsChoice(setting, on, len(peptides), with_fd, with_un,
                              d2o if on else None).describe()
    if setting == "on":
        return "on ([run.controls])"
    if setting == "off":
        return ControlsChoice(setting, False).describe()
    note = (f" d2o_fraction is {'the default ' if d2o == ControlConfig.d2o_fraction else ''}"
            f"{d2o:g}: set [run.controls] d2o_fraction if the labelling buffer's D fraction "
            "differs; [run] controls = false turns the correction off")
    if inp.spectra is None and inp.format not in ("hxexpress",) and inp.runs:
        n_fd = sum(r.role == "fulldeut" for r in inp.runs)
        n_un = sum(r.role == "undeut" for r in inp.runs)
        runs = (f"{n_fd} run(s) marked fulldeut and {n_un} marked undeut in [[input.runs]]")
        if inp.parents is False:
            return ("off, automatically: only fragment ions are read (parents = false), and "
                    "they are never corrected")
        if n_fd and n_un:
            return (f"on, automatically: {runs} (the run's log counts the peptides they "
                    f"hold).{note}")
        return (f"off, automatically: {runs}, so the values stay in measured deuterons; a "
                "[run.controls] table turns the correction on")
    where = ("stored spectra" if inp.spectra is not None
             else "sheets (their labels mark the controls)" if inp.format == "hxexpress"
             else "spectra")
    return (f"automatic: decided when the {where} are read: on when they hold undeuterated "
            "and fully deuterated controls of the peptides (the run's log says which; [run] "
            "controls = false turns it off)")


def _control_file_text(roles: dict | None, sample: str) -> str:
    """``, N undeuterated and M fully deuterated control files`` for a sample's line."""
    if roles is None:
        return ""
    n_un, n_fd = roles.get((sample, "undeut"), 0), roles.get((sample, "fulldeut"), 0)
    return (f" entries, {n_un} undeuterated and {n_fd} fully deuterated control files"
            if n_un or n_fd else " entries, no control files")


def cmd_run(args) -> int:
    import dataclasses

    from .config import check_table_choices, project_record, read_input
    from .model import Backend
    from .pipeline import run
    from .review_table import table_choices

    project = _project(args)
    out = project.output
    bundle = Path(args.bundle) if args.bundle else out.bundle
    if bundle is None:
        log.error("no bundle: set output.bundle or give --bundle")
        return EXIT_ERROR
    if project.input is None:
        log.error("%s has no [input]: hxex run needs the project file the results are made "
                  "from (a file with only [analysis] is for hxex analyse)", args.project_file)
        return EXIT_ERROR
    stored = project.input.spectra
    if stored is not None and bundle.resolve() == stored.resolve():
        log.error("%s holds the spectra this run takes: write the results to another bundle",
                  bundle)
        return EXIT_ERROR
    if stored is not None:
        from .config import stored_spectra_source

        stored_spectra_source(stored)  # a path that cannot be read: refused before anything
    fresh = bool(args.fresh or args.refit or args.reread)
    if args.overwrite:
        log.warning("--overwrite is no longer needed: hxex run brings existing results up to "
                    "date (--fresh starts again)")
    if args.refit or args.reread:
        log.warning("--%s is replaced by --fresh (starts again: reads, picks and fits "
                    "everything)", "refit" if args.refit else "reread")
    from .io.bundle import bundle_manifest

    if bundle.exists() and bundle_manifest(bundle) is None:  # refused before the read
        log.error("%s exists but is not a results bundle; it is never replaced or moved: "
                  "write to another output.bundle", bundle)
        return EXIT_ERROR
    chosen_k = table_choices(project.review)  # before anything is read
    check_table_choices(chosen_k, project.run.fit.k_values)
    exists = bundle.exists()
    # an update, or a fresh start replacing the results there; [output] keep_previous moves
    # them first only when starting again, --keep-previous before an update too
    keep_previous = exists and bool(args.keep_previous or (fresh and out.keep_previous))
    overwrite = exists
    if exists and not fresh:
        from .stages import lines, standing

        st = standing(dataclasses.replace(project, output=dataclasses.replace(
            out, bundle=bundle)), bundle)
        for key, text in lines(st, run=False):
            log.info("%-14s %s", key, text)
        if st.up_to_date and not keep_previous:
            return _up_to_date(project, bundle, args)
        log.info("hxex run: %s", st.run)
    from .io import check_output, holds_output, prepare_output
    from .report.tables import TABLE_NAMES

    tables = _beside(bundle, out.tables, "_tables") if out.tables is not False else None
    if tables is not None and _same_folder(tables, bundle):
        log.error("[output] tables (%s) is the results bundle itself (--bundle %s): the tables "
                  "go in a folder of their own", tables, bundle)
        return EXIT_ERROR
    # the tables folder follows the bundle's rule (refused before anything is fitted); a
    # bundle kept as its previous generation takes its own tables folder along
    moves_along = (keep_previous and bundle.exists() and tables is not None
                   and tables == bundle.with_name(bundle.name + "_tables"))
    if tables is not None and not moves_along:
        prepare_output(tables, overwrite=True, keep_previous=keep_previous, move=False,
                       what="tables of earlier results",
                       elsewhere="another output.bundle (or output.tables)")
        if not (keep_previous and holds_output(tables)):  # stays: its files must be hxex's
            check_output(tables, TABLE_NAMES)
    config = project.run
    if args.device:
        b = config.fit.backend
        config = dataclasses.replace(config, fit=dataclasses.replace(
            config.fit, backend=Backend(args.device, b.dtype)))
    stop = _Stop()
    threads = args.threads if args.threads is not None else project.threads
    with stop.installed(), _threads(threads):
        spectra = again = entries = None
        if stored is None and not fresh and exists:
            # the spectra of the bundle being replaced, when a read would give them again, or
            # those of the files whose part of the read did not change (hxex.stored_read;
            # owner, 2026-11-16 and 2026-11-23)
            from .config import FOLDER_FORMATS, folder_entries
            from .stored_read import stored_or_again

            if project.input.format in FOLDER_FORMATS:
                # one scan of the folder for the comparison and the read: its warnings once
                try:
                    entries = folder_entries(project)
                except Exception:  # noqa: BLE001 - the read says what is wrong
                    entries = None
            taken = stored_or_again(project, bundle, entries=entries)
            if taken is not None and taken[1] is None:
                spectra = taken[0]
            elif taken is not None:
                again = taken
        if spectra is None:
            if stored is None:
                log.info("reading the %s input of %s", project.input.format, project.project)
            with _progress(args, name="read") as progress:
                spectra = read_input(project, progress=progress, cancel=stop, again=again,
                                     entries=entries)
            log.info("%d spectra read", len(spectra))
        with _progress(args) as progress:
            result = run(
                spectra, config, out=bundle, project=project.project, notes=out.notes,
                overwrite=overwrite, keep_previous=keep_previous, keep_spectra=out.keep_spectra,
                exclude=project.input.exclude, view_exclude=_view_exclude(project),
                chosen_k=chosen_k, reuse=not fresh, analysis=project.analysis,
                review_table=project.review.table if project.review else None,
                project_file=project_record(dataclasses.replace(
                    project, threads=threads, output=dataclasses.replace(
                        out, bundle=bundle))),
                progress=progress, cancel=stop,
            )
    if tables is not None:
        from .io.bundle import bundle_manifest
        from .report import Results, write_tables
        from .review_table import apply_view

        if keep_previous:  # not moved along with a bundle: kept on its own
            prepare_output(tables, keep_previous=True)
        write_tables(apply_view(Results.from_run(result), project.review), tables,
                     created=(bundle_manifest(bundle) or {}).get("created", ""),
                     analysis=project.analysis)
    _summary(result.fit, bundle, tables=tables)
    _warn_stale_outputs(bundle, args.project_file)
    return 0


def _up_to_date(project, bundle: Path, args) -> int:
    """``hxex run`` on results that are up to date: nothing is fitted or written; their tables
    are written when they are missing or of other results (as ``hxex report`` writes them)."""
    from .io import holds_output, made_from
    from .io.bundle import bundle_manifest

    _say(f"{bundle}: the results are up to date, nothing to do (hxex run --fresh starts "
         "again)")
    out = project.output
    tables = _beside(bundle, out.tables, "_tables") if out.tables is not False else None
    created = (bundle_manifest(bundle) or {}).get("created", "")
    if tables is not None and (not holds_output(tables)
                               or (made_from(tables) or {}).get("") != created):
        from .io import open_bundle
        from .report import Results, write_tables
        from .review_table import apply_view

        log.info("writing the tables of the results to %s", tables)
        with open_bundle(bundle) as b:
            write_tables(apply_view(Results.from_bundle(b), project.review), tables,
                         created=created, analysis=project.analysis)
        _say(f"tables: {tables}")
    _warn_stale_outputs(bundle, args.project_file)
    return 0


def _warn_not_up_to_date(project, bundle: Path, project_file) -> None:
    """Warn when the results in ``bundle`` are not up to date with ``project`` (a command that
    reads them as they are: report, analyse), naming what is out of date and ``hxex run``."""
    from .stages import standing

    try:
        st = standing(project, bundle)
    except Exception as exc:  # noqa: BLE001 - a warning only; hxex check reports problems
        log.debug("where the results stand not worked out: %s", exc)
        return
    if st.up_to_date or not st.stages:
        return
    late = [s.text() for s in st.stages if s.state not in ("done", "off")]
    log.warning("the results in %s are not up to date with %s (%s): they are used as they are; "
                "'hxex run %s' brings them up to date (hxex check shows what it would do)",
                bundle, project_file, "; ".join(late), project_file)


def _warn_stale_outputs(bundle: Path, project_file) -> None:
    """Warn about the bundle's figures and analysis folders made from other results than the
    ones there now (after a run, however the earlier bundle went), naming the command that
    brings each up to date."""
    from .io import holds_output, made_from
    from .io.bundle import analysis_states, bundle_manifest

    created = (bundle_manifest(bundle) or {}).get("created", "")
    flag = ""
    figures = bundle.with_name(bundle.name + "_figures")
    if holds_output(figures) and (made_from(figures) or {}).get("") != created:
        log.warning("%s holds figures of other results than the ones in %s now: 'hxex report "
                    "%s --figures%s' draws them again", figures, bundle, project_file, flag)
    for folder, state in analysis_states(bundle):
        if state is not None:
            log.warning("%s holds an analysis of other results than the ones in %s now: "
                        "'hxex analyse %s%s' brings it up to date", folder, bundle,
                        project_file, flag)


def _view_exclude(project) -> tuple:
    """The project's [[review.exclude]] rules (none without a [review] table)."""
    return tuple(project.review.exclude) if project.review is not None else ()


def _summary(fit, bundle: Path, *, tables: Path | None = None) -> None:
    ks = Counter(int(k) for k in fit.selected_K)
    _say(f"{len(fit)} measurements; selected K: "
         + ", ".join(f"{k}: {n}" for k, n in sorted(ks.items())))
    _say(f"bundle: {bundle}")
    if tables is not None:
        _say(f"tables: {tables}")


RESUME_RETIRED = ("hxex resume is retired: hxex run continues a stage that stopped partway and "
                  "brings the results up to date, doing again only what changed (hxex check "
                  "hxex.toml shows what it would do)")


def cmd_resume(args) -> int:
    """``hxex resume``, retired (docs/PLAN.md Next steps 40): refused, naming ``hxex run``."""
    target = Path(args.bundle)
    if target.suffix == ".toml":
        log.error("%s: hxex run %s", RESUME_RETIRED, args.bundle)
    else:
        log.error("%s: give the project file the results were made from to hxex run",
                  RESUME_RETIRED)
    return EXIT_ERROR


def cmd_report(args) -> int:
    """The tables (always, unless a project file's ``[output] tables = false``; ``--tables DIR``
    chooses the folder) and, with ``--figures``, the figures too, from a bundle."""
    import dataclasses

    from .io import (
        OutputError,
        check_output,
        edited_outputs,
        holds_output,
        made_from,
        open_bundle,
        prepare_output,
    )
    from .io.bundle import bundle_manifest
    from .io.outputs import edited_refusal
    from .report import Results, write_tables
    from .report.figures import PlotConfig, write_figures
    from .report.tables import TABLE_NAMES

    bundle, review, plots = Path(args.bundle), None, PlotConfig()
    analysis = None  # the [analysis] settings that decide spectra.csv's set_K (defaults)
    # the tables and figures folders are hxex's: written again (made from the bundle);
    # --keep-previous moves them to NAME.N first
    overwrite, keep_previous = True, args.keep_previous
    if args.overwrite:
        log.warning("--overwrite is no longer needed: report writes its tables and figures "
                    "folders again")
    own_tables: Path | bool = True  # the project's [output] tables (a bundle alone: beside it)
    if problem := _bundle_problem(bundle, "report"):
        log.error("%s", problem)
        return EXIT_ERROR
    if bundle.suffix == ".toml" and bundle.is_file():  # a project file: its bundle, rules, figures
        from .config import load_project

        project = load_project(bundle, analysis_only=True)
        if project.output.bundle is None:
            log.error("%s names no [output] bundle to report on", bundle)
            return EXIT_ERROR
        bundle, review = project.output.bundle, project.review
        analysis = project.analysis
        plots = project.figures or plots
        own_tables = project.output.tables
        if problem := _bundle_problem(bundle, "report"):  # the bundle itself, before its folders
            log.error("%s", problem)
            return EXIT_ERROR
        _warn_not_up_to_date(project, bundle, args.bundle)
    figures = _beside(bundle, args.figures, "_figures")
    tables = _beside(bundle, args.tables if args.tables is not None
                     else None if own_tables is False else own_tables, "_tables")
    if tables is None and figures is None:
        _say(f"nothing to write: {args.bundle} has [output] tables = false (--tables writes "
             "the tables all the same, --figures draws the figures)")
        return 0
    outputs = [(folder, what, option) for folder, what, option in (
        (tables, "tables", "--tables DIR"), (figures, "figures", "--figures DIR"))
        if folder is not None]
    for folder, what, option in outputs:
        if _same_folder(folder, bundle):
            log.error("%s is the results bundle itself: the %s go in a folder of their own "
                      "(%s)", folder, what, option)
            return EXIT_ERROR
    # tables made from these same results (hxex run wrote them, or an earlier report) hold
    # nothing the bundle and the project file do not: written again in place, so that
    # 'hxex report hxex.toml --figures' after a run writes them again
    created = (bundle_manifest(bundle) or {}).get("created", "")
    same = (tables is not None and bool(created) and holds_output(tables)
            and (made_from(tables) or {}).get("") == created)
    # ... unless one was changed after hxex wrote it (opened and saved in a spreadsheet, say):
    # then the rule applies after all: refused, naming the files, or moved with --keep-previous
    # (owner, 2026-11-02, 2026-11-20)
    edited = edited_outputs(tables) if same else []
    if edited and not keep_previous:
        raise OutputError(edited_refusal(tables))
    same = same and not edited
    ruled = [(folder, what, option) for folder, what, option in outputs
             if not (what == "tables" and same)]
    for folder, what, option in ruled:  # the bundle's rule, before anything is opened
        prepare_output(folder, overwrite=overwrite, keep_previous=keep_previous, move=False,
                       what=what, elsewhere=f"another folder with {option}")
    if tables is not None and not (keep_previous and not same and holds_output(tables)):
        check_output(tables, TABLE_NAMES)  # a file of your own there: refused before drawing
    stop = _Stop()
    with open_bundle(bundle) as b, stop.installed(), _threads(args.threads):
        if b.pending:
            log.warning("%s is waiting for its %s ('hxex run' continues it)", bundle,
                        ", ".join(b.pending))
        from .review_table import apply_view, missing_bootstraps

        results = apply_view(Results.from_bundle(b), review)  # a K not fitted: ValueError
        missing = missing_bootstraps(results)
        if missing:
            log.error("%d spectra are shown at a K chosen in the review that has no bootstrap "
                      "or was not fitted for them (the screen skipped it; for example %s), so "
                      "their values or errors would not compare with the others': hxex run "
                      "%s fits and bootstraps them (only those), then report again",
                      len(missing), ", ".join(f"{s} at K = {k}"
                                              for s, k in list(missing.items())[:2]),
                      args.bundle)
            return EXIT_ERROR
        if keep_previous:  # moved only now that nothing more can refuse the report
            for folder, _, _ in ruled:
                prepare_output(folder, keep_previous=True)
        said = []
        if tables is not None:
            written = write_tables(results, tables, created=b.manifest.get("created", ""),
                                   analysis=analysis)
            said.append(f"{len(written)} table(s) in {tables}{_review_text(results)}")
        if figures is not None:
            if args.k is not None:
                plots = dataclasses.replace(plots, k=args.k)
            if args.series:
                plots = dataclasses.replace(plots, series=args.series)
            if args.fig_format:
                plots = dataclasses.replace(plots, format=args.fig_format)
            with _progress(args, name="figures") as progress:
                written = write_figures(results, figures, plots, progress=progress, cancel=stop)
            said.append(f"{len(written)} figure file(s) in {figures}")
            if tables is None:
                said.append("no tables ([output] tables = false)")
        _say("; ".join(said))
    return 0


def _review_text(results) -> str:
    """`` (review: 1 rejected, 1 accepted, 2 with a chosen K)`` for the closing line of a
    report, or empty without review decisions."""
    review = results.review
    if review is None or not len(review):
        return ""
    status = np.asarray(results.review_status)
    rejected, accepted = int((status == "rejected").sum()), int((status == "accepted").sum())
    chosen = sum(int(k) > 0 and not stale for k, stale in zip(review.k_override, review.stale,
                                                               strict=True))
    parts = [f"{rejected} rejected"] if rejected else []
    parts += [f"{accepted} accepted"] if accepted else []
    parts += [f"{chosen} with a chosen K"] if chosen else []
    return f" (review: {', '.join(parts)})" if parts else ""


def _bundle_problem(path: Path, command: str) -> str | None:
    """Why ``path`` cannot be the results ``command`` reads, before anything is opened: a
    project file that does not exist, no results yet, or a folder that is not a bundle. None
    when it may be one (or is a project file to read)."""
    if path.suffix == ".toml":
        if not path.is_file():
            return f"no such project file: {path}"
        return None
    if not path.exists():
        return (f"no results yet at {path}: run 'hxex run hxex.toml' first (it writes the "
                f"bundle this command reads)")
    if path.is_dir() and not (path / "manifest.json").is_file():
        from .io.bundle import REPLACING

        if (path / REPLACING).exists():
            return None  # open_bundle says that its writing was interrupted
        return (f"{path} is not a results bundle (it has no manifest.json): a bundle is the "
                "whole folder hxex run wrote")
    return None


def _same_folder(a: Path, b: Path) -> bool:
    try:
        return Path(a).resolve() == Path(b).resolve()
    except OSError:
        return Path(a) == Path(b)


def _every_sample(project) -> list[str]:
    """Every sample of the project's data, whatever ``[input] samples`` says, for the message
    naming a sample that is not there (:func:`hxex.config.data_samples`)."""
    from .config import data_samples

    return data_samples(project)


def _fasta_note(folder, sequences) -> str:
    """The one line saying that a SpecExport project's analysis has no sequence of its own:
    the reader's FASTA files are used to read the peptides, the analysis only those named in
    ``[analysis] fasta`` (owner, 2026-11-04: the analysis stays explicit)."""
    files = [str(v["file"]) for v in sequences if v.get("file")]
    where = Path(str(folder)).name or str(folder)
    example = f'fasta = {{ {Path(files[0]).stem} = "{where}/{files[0]}", ... }}' if files else ""
    return ("[analysis] fasta is not set: the analysis takes the sequence from the peptides"
            + (f"; to give it the sequences the peptides were read against, name "
               f"{', '.join(files)} there ({example})" if files else ""))


def _sequences_text(sequences: Mapping) -> str:
    """The ``hxex info`` line of the sequences a SpecExport read recorded: each sample's
    residue range and FASTA file, samples with the same sequence on one entry."""
    import re

    groups: dict[tuple, list[str]] = {}
    for sample, v in sequences.items():
        n = len(re.findall(r"[a-z]*[A-Z]", str(v["sequence"])))  # by residues (modX labels)
        first = int(v.get("first", 1))
        groups.setdefault((str(v["sequence"]), first, first + n - 1), []).append(
            f"{sample} ({v['file']})" if v.get("file") else str(sample))
    return "; ".join(f"{', '.join(names)}: residues {lo}-{hi}"
                     for (_, lo, hi), names in groups.items())


def _peak_measure_text(measure) -> str:
    """What the bins took (heights or areas) and why, for ``hxex info``."""
    if measure is None:
        return "heights (written before hxex chose between heights and areas)"
    return measure.describe()


def _shape_plan_clause(test) -> str:
    """The shape misfit's clause of ``hxex check``'s noise lines: measured from the run's
    controls when the population test (``test``) simulates its null, its one use (HISTORY
    472), else not measured."""
    if test is not None and test.null == "simulated":
        return ("; the shape misfit the population test allows for, from the run's "
                "undeuterated and fully deuterated controls")
    return ("; no shape misfit (it is measured only for the population test's simulated null, "
            "which this project does not use)")


def _noise_plan_text(fmt: str, test=None) -> str:
    """What the noise stage will measure for a project of format ``fmt`` (``hxex check``),
    before any spectrum is read: the route of the counting curve, where the proportional term
    comes from and what stands in without it, and the shape misfit (with the population test
    ``test``'s simulated null only)."""
    from .config import SCAN_FORMATS

    if fmt in SCAN_FORMATS:
        route = ("each scan file's own curve (floor, counting and proportional terms) from "
                 "its scans")
    else:
        route = ("one counting scale from the undeuterated controls' residuals, and a "
                 "proportional term from their residual beyond counting in the bright bins "
                 "(this format has no scans; with no control group bright enough, 0, named "
                 "in hxex info)")
    shape = _shape_plan_clause(test)
    if test is not None and test.null == "simulated":
        shape += " (hxex info shows what was measured)"
    return route + shape


def _noise_curve_text(fit) -> str:
    """The per-bin noise of the fit, with every sample's counting scale (``hxex info``)."""
    curve, noise = fit.noise_curve, fit.config.noise
    if curve is None:
        if noise.model == "poisson":
            text = "poisson"
        elif noise.sd is not None:
            text = "one sd per spectrum, set directly"
        else:
            text = f"one sd per spectrum, {noise.percent:g} % of its reference's tallest peak"
        if noise.estimate == "replicates":
            text += " (estimated from replicates where a series has enough)"
        elif noise.estimate == "controls":
            text += " (too few undeuterated controls for the per-bin noise)"
        return text
    onset = ("" if not np.isfinite(curve.onset)
             else f", controls with tops of {curve.onset:,.0f} or more left out")
    if curve.left_out:
        n = len(curve.left_out)
        onset += f", {n} the review rejects left out"
    c_text = (f" + ({100 * np.sqrt(curve.c2):.2g} % of I)^2" if np.isfinite(curve.c2)
              and curve.c2 > 0 else "")
    c_se = (curve.c2_se / (2.0 * np.sqrt(curve.c2)) if c_text and np.isfinite(curve.c2_se)
            else float("nan"))  # the error of c from that of c^2
    c_from = (f" and c = {100 * np.sqrt(curve.c2):.2g} % +- {100 * c_se:.2g}"
              f" from {curve.c2_groups} group{'s' if curve.c2_groups != 1 else ''} of bright "
              "control bins" if c_text
              else " and no proportional term (not measurable: no scans, no control group "
              "bright enough)" if curve.n_controls else "")
    if curve.by_file:
        text = _file_curves_text(curve)
        if curve.n_controls:
            text += (f"; spectra not from a scan file: z x b1 x I{c_text} with b1 = "
                     f"{curve.b1:.3g} +- {curve.b1_se:.2g} (from {curve.n_controls} "
                     f"undeuterated controls of {curve.n_series} series{onset}){c_from}")
        return text
    text = (f"per bin, z x b1 x I{c_text} at the fit, with b1 = "
            f"{curve.b1:.3g} +- {curve.b1_se:.2g} (from {curve.n_controls} undeuterated "
            f"controls of {curve.n_series} series{onset}){c_from}")
    if curve.by_sample:
        odd = {s.sample for s in curve.disagreeing_samples()}
        text += "; b1 by sample: " + ", ".join(
            (f"{s.sample} {s.b1:.3g} +- {s.b1_se:.2g}{' (differs)' if s.sample in odd else ''}"
             if np.isfinite(s.b1) else f"{s.sample} not measured ({s.n_series} series)")
            for s in curve.by_sample)
    return text


def _file_curves_text(curve) -> str:
    """The per-file part of the noise line: the files' curves summarised (named when few)."""
    files = curve.by_file
    b = np.array([f.b1 for f in files])
    a = np.sqrt(np.array([f.a2 for f in files]))
    c = 100 * np.sqrt(np.array([f.c2 for f in files]))
    routes = {"split": "the odd and even halves of each spectrum's scans",
              "scans": "neighbouring scans"}
    counts = Counter(f.route for f in files)
    how = ", ".join(f"{n} from {routes[r]}" for r, n in sorted(counts.items()))
    text = (f"per bin, a2 + z x b1 x I + c2 x I^2 at the fit, "
            f"one curve per scan file ({len(files)} file{'s' if len(files) > 1 else ''}: {how}); "
            f"b1 median {curve.b1:.3g} +- {curve.b1_se:.2g} ({b.min():.3g} to {b.max():.3g}), "
            f"a median {np.median(a):.3g} ({a.min():.3g} to {a.max():.3g}"
            + (f"; {sum(f.floor_recorded for f in files)} from the recorded scan noise"
               if any(f.floor_recorded for f in files) else "")
            + f"), c median {np.median(c):.2g} % ({c.min():.2g} to {c.max():.2g} %)")
    odd = {f.file for f in curve.disagreeing_files()}
    if len(files) <= 6:
        text += "; by file: " + ", ".join(
            f"{f.file} b1 {f.b1:.3g} +- {f.b1_se:.2g}{' (differs)' if f.file in odd else ''}"
            for f in files)
    elif odd:
        text += f"; {len(odd)} differ: " + ", ".join(sorted(odd)[:5]) + (
            ", ..." if len(odd) > 5 else "")
    if curve.unmeasured:
        text += (f"; {len(curve.unmeasured)} file{'s' if len(curve.unmeasured) > 1 else ''} "
                 "without a curve (take the median): "
                 + ", ".join(f"{name} ({why})" for name, why in curve.unmeasured[:3])
                 + (", ..." if len(curve.unmeasured) > 3 else ""))
    return text


def _shape_text(fit) -> str:
    """The run's shape misfit by brightness band, as the population test's null draws it
    (``hxex info``); empty without a per-bin noise curve."""
    curve = fit.noise_curve
    if curve is None:
        return ""
    from hxex.dependability import NOT_NEEDED, not_needed, off_check

    off = off_check(curve.dependability)
    if off is not None:  # the run's population test did not need it (HISTORY 472)
        null = off.numbers.get("null")
        return not_needed(null if null in NOT_NEEDED else None)
    library = curve.shape
    if library is None or not library.bands or not library.n_controls:
        return ("none measured (no usable control with a K = 1 fit): the population test's "
                "null carries the counting noise alone")
    from hxex.dependability import band_edges
    from hxex.misfit import MIN_BAND, MIN_TABLE

    parts = []
    for b in library.bands:
        edges = band_edges(b)
        if b.state == "measured":
            sd = 100 * np.sqrt(np.clip(b.variances, 0, None))
            parts.append(f"{edges}: {b.n} controls, tilt {sd[0]:.1f} %, top "
                         f"{sd[1]:.1f} %, skew {sd[2]:.1f} %"
                         + (f", per bin {100 * b.perbin_sd:.1f} %" if b.perbin_sd > 0 else "")
                         + (f", shared {b.shared:.2f}" if np.isfinite(b.shared) else ""))
        elif b.state == "thin":
            parts.append(f"{edges}: {b.n} controls, {MIN_BAND} needed for the shape; per bin "
                         f"{100 * b.excess_sd:.1f} % independent")
        else:
            parts.append(f"{edges}: {b.n} controls, {MIN_TABLE} needed; the nearest band's "
                         "misfit")
    return (f"from {library.n_controls} controls, the null's misfit by the tallest bin "
            "(sd of each component): " + "; ".join(parts))


def _noise_checks_text(fit) -> str:
    """What the noise stage could not measure, or measured as raised (``hxex info``): the
    dependability record's sentences (:func:`hxex.dependability.dependability_lines`); empty when
    everything was measured and looks as expected."""
    from .dependability import dependability_lines

    curve = fit.noise_curve
    if curve is None or not curve.dependability:
        return ""
    lines = dependability_lines(curve.dependability)
    return "; ".join(lines) if lines else "everything measured, nothing stood in"


def _noise_reference_text(meas, fit) -> str:
    """What the series' noise levels come from, counted (``hxex info``)."""
    from .noise import noise_reference_kinds

    if fit.noise_curve is not None:
        return "none needed: every bin has its own noise (see noise)"
    kinds = Counter(noise_reference_kinds(meas.data_id, meas.references, meas.role).values())
    parts = [f"{kinds[k]} series {name}" for k, name in (
        ("undeuterated control", "from their undeuterated controls"),
        ("run's scans", "from the run's own scans"),
        ("own spectrum", "from their own spectra (no undeuterated control fitted: see series.csv "
                         "noise_reference)")) if kinds[k]]
    return "; ".join(parts) or "none"


def _role_counts_text(fit) -> str:
    """``N undeuterated (S series), M fully deuterated (T series)`` from the fit's roles."""
    from .io import format_time

    if fit.role is None:
        return "none"
    role = np.asarray(fit.role, dtype=str)
    parts = []
    for key, name in _ROLE_NAMES.items():
        sel = role == key
        if sel.any():
            series = len(set(fit.data_id[sel].tolist()))
            timed = np.asarray(fit.time, dtype=float)[sel]
            timed = timed[np.isfinite(timed)]
            also = (f", at {', '.join(format_time(t) for t in sorted(set(timed.tolist())))}"
                    if len(timed) else "")
            parts.append(f"{int(sel.sum())} {name} ({series} series{also})")
    return "; ".join(parts) if parts else "none"


def _promotion_text(controls: dict | None) -> str:
    """``; undeut_at = 5 min`` and the like from a run's recorded control settings."""
    from .io import format_time

    if not controls:
        return ""
    parts = [f"{name} = {format_time(float(controls[name]))}"
             for name in ("undeut_at", "fulldeut_at") if controls.get(name) is not None]
    parts += [f"{name} = false" for name in ("undeut_marked", "fulldeut_marked")
              if controls.get(name) is False]
    return "; " + ", ".join(parts) if parts else ""


def _choice_text(record: dict | None) -> str:
    """``; the correction on, automatically: ...`` from a bundle's ``controls_choice`` (empty
    for a bundle made before it was recorded)."""
    from .controls import ControlsChoice

    if not record:
        return ""
    return f"; the correction {ControlsChoice.from_dict(record).describe()}"


def _bootstrap_text(bundle, m: int) -> str:
    """What the bundle's bootstraps cover (owner, 2026-11-04: "yes" did not say whether a K was
    bootstrapped for every spectrum, as the residue level's K = 2 comparisons need): the one
    at each spectrum's chosen K, and each fixed K with the spectra it covers."""
    configs = bundle.manifest.get("configs", {})
    n_boot = (configs.get("bootstrap") or {}).get("n_boot")
    parts = []
    chosen = bundle.bootstrap()
    if chosen is not None:
        covered = int((np.asarray(chosen.n_success) > 0).sum())
        parts.append("at each spectrum's chosen K" + (f", {n_boot} resamples" if n_boot else "")
                     + ("" if covered == m else f" ({covered} of {m} spectra)"))
    from .bootstrap import BootstrapConfig, fixed_ks

    settings = configs.get("bootstrap")
    full = fixed_ks(BootstrapConfig.from_dict(settings), bundle.bootstrap_ks()) if settings else ()
    for k in bundle.bootstrap_ks():
        fixed = bundle.bootstrap(k)
        covered = int((np.asarray(fixed.n_success) > 0).sum()) if fixed is not None else 0
        parts.append(f"at K = {k} for " + (
            "every spectrum" if k in full else
            f"{covered} of {m} spectra (chosen in the review, or of sets whose values come from "
            "that K: [run.bootstrap] set_k)"))
    if not parts:
        return "none"
    if 2 not in full:
        parts.append("not for every spectrum at K = 2 ([run.bootstrap] ks: the K = 2 comparisons "
                     "between samples need it)")
    return "; ".join(parts)


def _injection_text(quality) -> str | None:
    """The injections ``low_intensity`` found much brighter or dimmer than those they share
    replicates with (None: none, or flags assessed before the injection scale)."""
    from .quality import INJECTION_SCALE_WARN, injection_summary

    far = injection_summary(quality.injection, quality.injection_scale)
    if not far:
        return None
    lo, hi = INJECTION_SCALE_WARN
    return (", ".join(f"{name} {s:.2f}x" for name, s in far)
            + f" (outside {lo:g}-{hi:g}x of the injections they share replicates with; "
              "low_intensity allows for it)")


def cmd_info(args) -> int:
    from .io import generations, open_bundle

    bundle, project = Path(args.bundle), None
    if problem := _bundle_problem(bundle, "info"):
        log.error("%s", problem)
        return EXIT_ERROR
    if bundle.suffix == ".toml":  # a project file: its bundle, and its own review decisions
        from .config import load_project

        project = load_project(bundle, analysis_only=True)
        _preset_warning(project)
        if project.output.bundle is None:
            log.error("%s names no [output] bundle", bundle)
            return EXIT_ERROR
        bundle = project.output.bundle
        if problem := _bundle_problem(bundle, "info"):
            log.error("%s", problem)
            return EXIT_ERROR
    with open_bundle(bundle) as b:
        m = b.manifest
        fit = b.fit()
        ks = Counter(int(k) for k in fit.selected_K)
        source = b.spectra_source() or {}
        review = b.review()
        run_config = m.get("configs", {}).get("run") or {}
        rows = [
            ("bundle", str(b.path)),
            ("project", b.project or "(none)"),
            ("created", m.get("created", "")),
            ("hxex", m.get("versions", {}).get("hxex", "")
             + (f" ({m['versions']['hxex_commit']})"
                if m.get("versions", {}).get("hxex_commit") else "")),
            *([("preset", _preset_info(m))] if _preset_info(m) else []),
            ("input", source.get("reader", source.get("format", "(not recorded)"))),
            *([("sequences", _sequences_text(source["sequences"]))]
              if source.get("sequences") else []),
            ("bin values", _peak_measure_text(b.peak_measure())),
            ("measurements", str(len(fit))),
            *([("shared spectra", _same_measurement_text(b))]
              if _same_measurement_text(b) else []),
            ("series", str(len(set(fit.data_id.tolist())))),
            ("K tried", ", ".join(str(k) for k in fit.config.k_values)
             + (" (and K = 1 for the controls, for the back-exchange correction)"
                if 1 in fit.k_values and 1 not in fit.config.k_values else "")),
            ("selected K", ", ".join(f"{k}: {n}" for k, n in sorted(ks.items()))),
            ("bootstrap", _bootstrap_text(b, len(fit))),
            ("controls", ("yes" if b.has("controls") else "no")
             + _promotion_text(run_config.get("controls"))
             + _choice_text(b.manifest.get("controls_choice"))),
            ("roles", _role_counts_text(fit)),
            ("noise reference", _noise_reference_text(b.measurements(), fit)),
            ("noise", _noise_curve_text(fit)),
            *([("shape misfit", _shape_text(fit))] if _shape_text(fit) else []),
            *([("noise checks", _noise_checks_text(fit))] if _noise_checks_text(fit) else []),
            ("times", "seconds" if source.get("time_scale", "seconds") == "seconds"
             else "order: the times only order the points"),
            *([("converted", _converted_info(source["converted"]))]
              if (source or {}).get("converted") else []),
            *([("profile", _reduced_profile_info(source))]
              if _reduced_profile_info(source) else []),
            *([("cut response", _cut_response_info(source))]
              if _cut_response_info(source) else []),
            *([("m/z calibration", _mz_calibration_info(source["mz_calibration"]))]
              if source.get("mz_calibration") else []),
            *([("elution peaks", _find_peak_info(source["find_peak"]))]
              if _find_peak_info((source or {}).get("find_peak")) else []),
            ("quality flags", ("no" if not b.has("quality") else
                               "assessed by an earlier version of hxex, before checks added "
                               "since: hxex run assesses them again" if b.quality().outdated
                               else "yes")),
            *([("injection brightness", _injection_text(b.quality()))]
              if b.has("quality") and _injection_text(b.quality()) else []),
            ("raw spectra", "stored" if b.has("spectra") else "not stored"),
            ("pending", ", ".join(b.pending) or "nothing (complete)"),
            ("review", (f"{len(review)} entries" + (f" ({review.n_stale} stale)"
                                                    if review.n_stale else "")
                        if len(review) else "none") + " stored in the bundle"),
        ]
        if project is not None:
            rows += _project_review_rows(project, Path(args.bundle))
        if m.get("notes"):
            rows.append(("notes", m["notes"]))
        if m.get("excluded"):
            ex = m["excluded"]
            rows.append(("excluded", f"{len(ex.get('spectrum_ids', []))} spectra left out "
                                     "before fitting ([[input.exclude]], stored, not fitted)"))
            for rule in ex.get("rules", []):
                matched = rule.get("matched", 0)
                text = ", ".join(f"{k.replace('_', ' ')} {v}" for k, v in rule.items()
                                 if k not in ("note", "matched"))
                rows.append(("", f"  {text}: {matched}"
                             + (f" ({rule['note']})" if rule.get("note") else "")))
        rows += _stage_rows(project, b.path)
        rows += _provenance_rows(m.get("provenance"))
        earlier = generations(b.path)
        if earlier:
            rows.append(("generations", ", ".join(p.name for _, p in earlier)))
        rows += _output_rows(b.path)
        rows += _analysis_rows(b.path)
        for key, value in rows:
            _say(f"{key:14s} {value}")
        if args.verify:
            b.verify()
            _say(f"{'checksums':14s} ok")
    return 0


def _stage_rows(project, bundle) -> list[tuple[str, str]]:
    """The ``stages`` lines of ``hxex check`` and ``hxex info``: where the results stand, stage
    by stage, against ``project`` (None: the bundle alone, judged on the code that made it),
    and what ``hxex run`` would do now (:mod:`hxex.stages`; docs/PLAN.md Next steps 40)."""
    from .stages import lines, standing

    try:
        return lines(standing(project, bundle))
    except Exception as exc:  # noqa: BLE001 - information only: never stop check or info
        log.debug("stages not worked out", exc_info=True)
        return [("stages", f"not worked out ({exc})")]


def _same_measurement_text(bundle) -> str | None:
    """``hxex info``'s line on spectra that are one measurement read more than once
    (:func:`hxex.picking.same_measurement`): how many, and how many of them are controls; None
    when there are none, or without a picked table."""
    from .picking import same_measurement

    if not bundle.has("binned"):
        return None
    b = bundle.binned()
    group = same_measurement(b)
    shared = np.bincount(group, minlength=len(group))[group] > 1
    if not shared.any():
        return None
    role = np.asarray(b.role if b.role is not None else [""] * len(b), dtype=str)
    return (f"{int(shared.sum())} spectra are the same measurement as another sample's or "
            "condition's (the same file read for each; "
            f"{int((shared & (role != '')).sum())} of them controls, which the controls count "
            "once; spectra.csv same_measurement_as names them)")


def _preset_info(manifest) -> str | None:
    """``hxex info``'s preset line: the run's preset, provisional or not, and the settings the
    file set otherwise (None: no preset)."""
    from .presets import value_text

    preset = ((manifest.get("configs") or {}).get("project_file") or {}).get("preset")
    if not preset:
        return None
    text = str(preset.get("name"))
    if preset.get("provisional"):
        text += (" (provisional: a first look; a complete preset, bimodal or multimodal, "
                 "gives the results to report)")
    overridden = preset.get("overridden") or {}
    if overridden:
        text += "; the file set " + ", ".join(
            f"{k} = {value_text(v[0])} (preset: {value_text(v[1])})"
            for k, v in overridden.items())
    return text


def _mz_calibration_info(records) -> str:
    """The files' m/z offsets taken out (``[input.scans] mz_calibration``), in one line."""
    found = [r["offset_ppm"] for r in records if r.get("offset_ppm") is not None]
    text = (f"{len(found)} of {len(records)} files, offsets {min(found):+.1f} to "
            f"{max(found):+.1f} ppm (median {float(np.median(found)):+.1f})" if found
            else f"none of {len(records)} files")
    left = len(records) - len(found)
    return text + (f"; {left} with too few peptide spectra kept as read" if left and found
                   else "")


def _find_peak_info(record) -> str | None:
    """``hxex info``'s line on where find_peak searched (the read record's ``find_peak``;
    HISTORY 429): the runs searched at their own offset and the offsets' range, the runs with
    too few clear peaks, the windows moved and kept by the guard."""
    runs = [r for r in (record or {}).get("runs", ()) if r]
    if not runs:
        return None
    own = [r for r in runs if r.get("offset_s") is not None]
    offsets = [o for r in own for o in r["offset_s"]]
    text = (f"{len(own)} of {len(runs)} runs searched at their own offset ({min(offsets):+.1f} "
            f"to {max(offsets):+.1f} s), {sum(r['moved'] for r in runs)} windows moved, "
            f"{sum(r['kept_by_guard'] for r in runs)} kept by the guard" if own
            else f"no run with enough clear peaks for its own offset ({len(runs)} searched at "
            "the peptide table's times)")
    left = len(runs) - len(own)
    return text + (f"; {left} with too few clear peaks searched at the table's times"
                   if left and own else "")


def _cut_response_info(source) -> str | None:
    """``hxex info``'s line on the per-scan cut's response by scan type (the read record's
    ``cut_response``; none: no spectrum fitted through the cut, or a read before it was
    measured)."""
    from .io.cut_response import responses_text

    records = (source or {}).get("cut_response")
    if not records:
        return None
    text = responses_text(records)
    return None if text is None else text.split(": ", 1)[1]


def _reduced_profile_info(source) -> str | None:
    """``hxex info``'s line on the reduced profile scans of the files read (a read record,
    ``spectra_source``; none recorded: results read before the check existed, or formats without
    scans) and what the read did about them."""
    from .io.mzml import MzmlConfig, reduced_profile_text

    records = (source or {}).get("profile")
    if not records:
        return None
    setting = MzmlConfig.from_dict(source.get("config") or {}).scan_cut
    return reduced_profile_text(records, cut=source.get("scan_cut"), setting=setting)


def _project_review_rows(project, path: Path) -> list[tuple[str, str]]:
    """The ``hxex info`` lines of a project file's own review decisions (its ``[review]``
    table and rules, counted as ``hxex check`` counts them), which hxex report, hxex analyse
    and the run's tables apply, apart from the review stored in the bundle."""
    from .config import describe

    lines = describe(project)
    _check_review_ids(project, lines)  # counts only the rows the bundle has
    rows = []
    if "review table" in lines:
        rows.append(("review table", f"{lines['review table']} (from {path.name}; applied by "
                                     "hxex report and hxex analyse)"))
    if "review moves" in lines:
        rows.append(("review moves", lines["review moves"]))
    if "excluded later" in lines:
        rows.append(("excluded later", f"{lines['excluded later']} (from {path.name})"))
    return rows or [("review table", f"none in {path.name}")]


def _output_rows(bundle: Path) -> list[tuple[str, str]]:
    """The ``hxex info`` lines of the bundle's tables and figures folders: whether each was made
    from the results there now (none without such folders)."""
    from .io import holds_output, made_from
    from .io.bundle import bundle_manifest

    created = (bundle_manifest(bundle) or {}).get("created", "")
    rows = []
    for suffix, command in (("_tables", "report"), ("_figures", "report --figures")):
        folder = bundle.with_name(bundle.name + suffix)
        if not holds_output(folder):
            continue
        stamp = (made_from(folder) or {}).get("")
        text = (f"{folder.name}: up to date" if stamp == created else
                f"{folder.name}: not known (written before hxex recorded it)" if not stamp else
                f"{folder.name}: made from earlier results (created {stamp}); hxex {command} "
                "writes it again")
        rows.append(("" if rows else "outputs", text))
    return rows


def _analysis_rows(bundle: Path) -> list[tuple[str, str]]:
    """The ``hxex info`` lines of the bundle's analysis folders: whether each was made from the
    results there now (none without analysis folders)."""
    from .io.bundle import analysis_states

    rows = []
    for folder, state in analysis_states(bundle):
        text = (f"{folder.name}: up to date" if state is None else
                f"{folder.name}: not known (written before hxex recorded it)" if not state else
                f"{folder.name}: made from earlier results (created {state}); run hxex "
                "analyse again")
        rows.append(("" if rows else "analyses", text))
    return rows


def _stale_analyses(bundle: Path, out: Path, written: Sequence[Path] = ()) -> None:
    """Warn about the bundle's other analysis folders made from earlier results (``hxex
    analyse`` has just brought ``out``, and the folders ``written`` with it, up to date)."""
    from .io.bundle import analysis_states

    done = {p.resolve() for p in [out, *written]}
    for folder, state in analysis_states(bundle):
        if state and folder.resolve() not in done:
            log.warning("%s was made from earlier results (created %s): run hxex analyse for "
                        "it again", folder, state)


def _provenance_rows(prov) -> list[tuple[str, str]]:
    """The ``hxex info`` lines of a manifest's provenance block (none without one)."""
    if not prov:
        return []
    rows = [("earlier", _update_line(entry)) for entry in prov.get("history") or ()]
    if prov.get("replaced"):
        created = prov.get("replaced_created")
        where = prov.get("moved_to")
        how = ("started again" if prov.get("fresh") else "updated" if "redone" in prov
               else "replaced")
        rows.append((how, f"{prov.get('replaced')} (created {created or 'unknown'}) on "
                          f"{prov.get('at', '')}" + (f", kept as {where}" if where else "")))
        if prov.get("redone"):
            rows.append(("redone", ", ".join(prov["redone"])))
        changed = prov.get("settings_changed") or []
        rows.append(("changed", "nothing" if not changed else
                     f"{len(changed)} setting(s): " + ", ".join(changed[:8])
                     + (", ..." if len(changed) > 8 else "")))
        if prov.get("spectra_taken"):
            rows.append(("read", "not repeated: the raw spectra stored in the replaced bundle "
                                 "were taken (the same input settings and files)"))
        if "fits_reused" in prov:
            other = prov.get("fits_reused_made_with") or []
            rows.append(("fits reused", f"{prov['fits_reused']} of {prov.get('spectra', '?')} "
                                        "spectra kept the replaced bundle's fits (the same "
                                        "input)" + (f", made with other software ("
                                                    f"{'; '.join(other)}; the same fitting "
                                                    "code)" if other else "")))
        review = prov.get("review") or {}
        if review.get("carried"):
            rows.append(("carried", f"{review['carried']} review entries, "
                                    f"{review.get('stale', 0)} stale"))
    for entry in prov.get("resumed") or ():
        rows.append(("resumed", f"{entry.get('added')} added by hxex resume on "
                                f"{entry.get('at', '')}"
                     + (", with the project file's settings" if entry.get("project_file_replaced")
                        else "")))
    return rows


def _update_line(entry: Mapping) -> str:
    """One earlier update of the results (a provenance block kept in ``history``), in words."""
    how = ("started again" if entry.get("fresh") else "updated" if "redone" in entry
           else "replaced")
    text = f"{how} on {entry.get('at', 'an unknown date')}"
    changed = entry.get("settings_changed") or []
    if changed:
        text += f"; {len(changed)} setting(s) changed: " + ", ".join(changed[:4]) + (
            ", ..." if len(changed) > 4 else "")
    if entry.get("redone"):
        text += "; redone: " + ", ".join(entry["redone"])
    if "fits_reused" in entry:
        text += f"; {entry['fits_reused']} of {entry.get('spectra', '?')} fits kept"
    for resumed in entry.get("resumed") or ():
        text += f"; {resumed.get('added')} added by hxex resume on {resumed.get('at', '')}"
    return text


def _is_bundle(path: Path) -> bool:
    return path.suffix == ".zip" or (path.is_dir() and (path / "manifest.json").is_file())


def _named(text: str) -> bool:
    """Whether a source argument is ``NAME=BUNDLE`` (not a path that holds ``=``)."""
    name, sep, _ = text.partition("=")
    return bool(sep and name) and not Path(text).exists()


def _run_source(text: str) -> tuple[str, Path]:
    """``(name, bundle)`` of a ``NAME=BUNDLE`` or ``BUNDLE`` argument."""
    if _named(text):
        name, _, path = text.partition("=")
        return name, Path(path)
    path = Path(text)
    return (path.name if path.is_dir() else path.stem), path


def cmd_analyse(args) -> int:
    import contextlib
    import dataclasses

    from .analysis import AnalysisConfig, RunSet
    from .io import open_bundle
    from .report import Results, write_analysis

    threads = args.threads
    record_paths = "path"  # the analysis settings file records its paths as the input does
    review = None  # the project's [review] decisions
    # the analysis folders are hxex's: made again from the results; --keep-previous moves one
    # to NAME.N first
    overwrite, keep_previous = True, args.keep_previous
    if args.overwrite:
        log.warning("--overwrite is no longer needed: analyse makes its folders again")
    first = Path(_run_source(args.source[0])[1])
    if len(args.source) == 1 and first.suffix != ".toml" and (
            problem := _bundle_problem(first, "analyse")):
        log.error("%s", problem)
        return EXIT_ERROR
    if len(args.source) > 1 or _is_bundle(first):
        runs = dict(_run_source(s) for s in args.source)
        if len(runs) < len(args.source):
            log.error("two runs have the same name: give NAME=BUNDLE")
            return EXIT_ERROR
        if len(args.source) == 1 and not _named(args.source[0]):
            runs = {"": first}  # one bundle, not named: its samples keep their names
        config, base = AnalysisConfig(), Path(".")
        if args.bundle:
            if len(runs) > 1:
                log.error("--bundle takes the place of a single bundle")
                return EXIT_ERROR
            runs = {"": Path(args.bundle)}
    else:
        from .config import load_project

        project = load_project(first, analysis_only=True)
        _preset_warning(project)
        config = project.analysis if project.analysis is not None else AnalysisConfig()
        base = first.resolve().parent
        threads = threads if threads is not None else project.threads
        if project.input is not None:
            record_paths = project.input.record_paths
        review = project.review
        if config.runs and not args.bundle:
            runs = {name: Path(path) for name, path in config.runs.items()}
        else:
            bundle = Path(args.bundle) if args.bundle else project.output.bundle
            if bundle is None:
                log.error("no bundle: set output.bundle, [analysis.runs] or give --bundle")
                return EXIT_ERROR
            runs = {"": bundle}
            if bundle.exists():
                _warn_not_up_to_date(project, bundle, first)
    changes = {}
    if config.groups and args.reference:
        log.error("--reference: with [analysis.groups] each group names its reference; "
                  "choose groups with --group NAME")
        return EXIT_ERROR
    chosen = [n.strip() for n in (args.group or "").split(",") if n.strip()]
    if chosen and not config.groups:
        log.error("--group: the project has no [analysis.groups]")
        return EXIT_ERROR
    if unknown := [n for n in chosen if n not in config.groups]:
        log.error("--group %s: no such group (the groups: %s)", ", ".join(unknown),
                  ", ".join(config.groups))
        return EXIT_ERROR
    if args.reference:  # one, several (commas), or all
        names = [n.strip() for n in args.reference.split(",") if n.strip()]
        changes["reference"] = names[0] if len(names) == 1 else tuple(names)
    if args.fig_format:
        changes["format"] = args.fig_format
    if changes:
        config = dataclasses.replace(config, **changes)
    several = len(runs) > 1 or "" not in runs
    lead = next(iter(runs.values()))
    from .analysis.settings import ALL_REFERENCES
    from .io import prepare_output
    from .io.bundle import analysis_folder_name

    for path in runs.values():
        if problem := _bundle_problem(Path(path), "analyse"):
            log.error("%s", problem)
            return EXIT_ERROR
    named = Path(args.out) if args.out else Path(config.out) if config.out else None
    names = chosen or list(config.analysis_names)
    if named is not None and config.by_group and len(names) > 1:
        log.error("%s: the groups (%s) make a folder each, named after the group "
                  "(results_analysis_GROUP); leave out --out and [analysis] out, or give one "
                  "group with --group NAME", named, ", ".join(names))
        return EXIT_ERROR
    if named is not None and not config.by_group and not config.single_reference:
        log.error("%s: several references (%s) make a folder each, named after the reference "
                  "(results_analysis_NAME); leave out --out and [analysis] out, or give one "
                  "reference with --reference NAME", named, ", ".join(config.references))
        return EXIT_ERROR

    def folder(ref: str) -> Path:
        # the default folder is named after the reference, so analyses against different
        # references never write into one folder
        return named if named is not None else lead.with_name(
            analysis_folder_name("runs" if several else lead.name, ref))

    def prepared(outs: dict[str, Path]) -> bool:
        """The folders checked and made ready, before anything is computed."""
        by_folder: dict[Path, list[str]] = {}
        for name, out in outs.items():
            by_folder.setdefault(out.resolve(), []).append(name)
        if same := [v for v in by_folder.values() if len(v) > 1]:
            log.error("%s would write into one folder (their names differ only in characters "
                      "a folder name cannot hold): rename one", " and ".join(same[0]))
            return False
        for out in outs.values():
            for name, path in runs.items():
                if _same_folder(out, path):
                    log.error("%s is the results bundle itself%s: the analysis goes in a "
                              "folder of its own (--out DIR, or [analysis] out)", out,
                              f" ({name})" if name else "")
                    return False
            prepare_output(out, overwrite=overwrite, keep_previous=keep_previous,
                           what="analysis",
                           elsewhere="another folder with --out DIR (or [analysis] out)",
                           move=False)
        return True

    # with "all" the references are the results' samples, known once they are open
    outs = ({} if ALL_REFERENCES in config.references
            else {name: folder(name) for name in (names or ("",))})
    # across the groups (cross_group_regions.csv): once every group is analysed, when two
    # groups or more have a region of one name
    cross = None
    if config.by_group and len(config.groups) > 1:
        from .report.groups import CROSS_GROUPS, shared_region_names

        if not shared_region_names(config):
            log.info("across the groups: no region name in two groups or more, so no "
                     "results_analysis_%s", CROSS_GROUPS)
        elif set(names) != set(config.groups):
            log.info("across the groups: written when every group is analysed (not with "
                     "--group for some)")
        else:
            cross = folder(CROSS_GROUPS)
    if outs and not prepared({**outs, **({"": cross} if cross is not None else {})}):
        return EXIT_ERROR
    stop = _Stop()
    said = []
    with contextlib.ExitStack() as stack:
        stack.enter_context(stop.installed())
        stack.enter_context(_threads(threads))
        opened = {}
        for name, path in runs.items():
            b = stack.enter_context(open_bundle(path))
            if b.pending:
                log.warning("%s is waiting for its %s; the analysis uses what it holds",
                            path, ", ".join(b.pending))
            opened[name] = Results.from_bundle(b)
        if config.fasta is None:
            for r in opened.values():
                if (src := r.settings.spectra_source or {}).get("reader") == "specexport":
                    log.info("%s", _fasta_note(src.get("data_dir", "the data folder"),
                                               (src.get("sequences") or {}).values()))
                    break
        results = RunSet(opened, merge=config.merge) if several else opened[""]
        from .report import setting_key_warnings

        for line in setting_key_warnings(results, config):  # a misspelt sample: else silent
            log.warning("%s", line)
        if not outs:
            from .report import analysis_references

            outs = {ref: folder(ref) for ref in analysis_references(results, config)}
            log.info('[analysis] reference = "all": %d analyses, against %s', len(outs),
                     ", ".join(outs))
            if not prepared(outs):
                return EXIT_ERROR
        if config.by_group:
            from .report import analysis_references, ungrouped_samples

            analysis_references(results, config)  # every group's samples named in the results
            if left := ungrouped_samples(results, config):
                log.info("in no group of [analysis.groups], so not analysed: %s",
                         ", ".join(left))
        computed: dict = {}  # each group's analysis (config, tables), for across the groups
        across_line = ""
        for ref, out in outs.items():
            one = config.one(ref)
            what = f"group {ref}" if config.by_group else f"against {ref}"
            if len(outs) > 1 or config.by_group:
                log.info("the analysis %s", "of " + what if config.by_group else what)
            with _progress(args, name=f"analysis {'of ' if config.by_group else ''}{what}"
                           if len(outs) > 1 or config.by_group else "analysis") as progress:
                written = write_analysis(
                    results, one, out, base=base, record_paths=record_paths, review=review,
                    progress=progress, cancel=stop,
                    # moved only once nothing more can refuse the analysis
                    before_writing=(lambda out=out: prepare_output(out, keep_previous=True))
                    if keep_previous else None,
                    computed=(kept := []) if cross is not None else None)
            if cross is not None and kept:
                computed[ref] = (one, kept[0].tables)
            tables = sum(1 for p in written if p.suffix == ".csv")
            figures = sum(1 for p in written if p.suffix == f".{config.format}")
            said.append(f"{tables} table(s) and {figures} figure(s) in {out}")
        if cross is not None and len(computed) > 1:
            from .report.groups import write_cross_groups

            if keep_previous:
                prepare_output(cross, keep_previous=True)
            made = {name: str(getattr(getattr(r, "settings", None), "created", "") or "")
                    for name, r in opened.items()}
            from .report.analysis import _time_scale
            from .report.results import provisional_note

            across = write_cross_groups(
                computed, cross, made=made, figure_format=config.format,
                time_scale=_time_scale(results), page_width=config.page_size[0],
                note=provisional_note(opened if several else opened[""]))
            if across:
                n_figures = sum(1 for p in across if p.suffix != ".csv")
                across_line = (f"1 table and {n_figures} figure(s) across the groups in "
                               f"{cross}")
    if not several:  # said once, for every folder not just written
        _stale_analyses(lead, next(iter(outs.values())), written=list(outs.values()))
    for line in said:
        _say(line + ", with the settings used")
    if cross is not None and across_line:
        _say(across_line)
    return 0


def cmd_figures(args) -> int:
    """Which figures ``hxex report --figures`` and ``hxex analyse`` would draw with the project's
    settings (:func:`hxex.report.catalogue.plan`), and the setting that rules out each of the
    others; nothing is drawn."""
    from .config import load_project
    from .io import open_bundle
    from .report import Results, analysis_references
    from .report.catalogue import ANALYSE, REPORT, Situation, plan

    path = Path(args.project)
    if path.suffix != ".toml" or not path.exists():
        log.error("%s: give the project file (hxex.toml)", path)
        return EXIT_ERROR
    project = load_project(path, analysis_only=True)
    bundle = project.output.bundle
    read = (not args.settings_only and bundle is not None
            and _bundle_problem(Path(bundle), "figures") is None)
    counts: dict[str, tuple[str, str]] = {}
    try:
        if read:
            from .review_table import apply_view

            with open_bundle(bundle) as b:
                results = apply_view(Results.from_bundle(b), project.review)
                situation = Situation.of(project.figures, project.analysis, results)
                counts = _figure_counts(results, situation.figures)
        else:
            situation = Situation.of(project.figures, project.analysis)
    except ValueError as exc:  # settings these results refuse: the commands would refuse too
        log.error("%s", exc)
        return EXIT_ERROR
    _say(f"Figures with the settings of {path}"
         + (f" and the results in {bundle}" if read else
            " (settings only: " + ("--settings-only" if args.settings_only else
                                   "no results yet") + ")"))
    analysis = situation.analysis
    if analysis.by_group:  # one analysis per group, the same figures each
        _say(f"hxex analyse makes one analysis per group of [analysis.groups], a folder each: "
             f"{', '.join(analysis.groups)}")
    elif not analysis.single_reference:  # one analysis per reference, the same figures each
        names = (analysis_references(results, analysis) if read else analysis.references)
        _say(f"hxex analyse makes one analysis per reference, a folder each: "
             f"{', '.join(names)}" + ("" if read or "all" not in names else
                                      " (every sample, named once there are results)"))
    planned = plan(situation)
    for command, heading in ((REPORT, f"hxex report {path.name} --figures  ([figures])"),
                             (ANALYSE, f"hxex analyse {path.name}  ([analysis])")):
        _say()
        _say(heading)
        width = max(len(p.kind.title) for p in planned if p.kind.command == command)
        for p in planned:
            if p.kind.command != command:
                continue
            state = p.state
            if state == "off":
                detail = p.reason or "needs " + "; ".join(
                    f"{n.setting} {n.words}" for n in p.missing)
            elif p.kind.name in counts:  # the results tell
                state, detail = counts[p.kind.name]
            else:
                detail = p.reason
            _say(f"  {state:8s} {p.kind.title:{width}s}  {detail}".rstrip())
    _say()
    _say("off: a setting rules it out; depends: the results decide where it is drawn. "
         "What each figure shows: docs/guide/figures.md")
    return 0


def _figure_counts(results, figures) -> dict[str, tuple[str, str]]:
    """What the results say of the run's figures, as (state, detail): the overview's pages,
    and how many series ``[figures] series`` chooses for each page."""
    from .report.figures import select_series, series_kinds
    from .report.overview import overview_kinds

    total = len(np.unique(results.fit.data_id))
    chosen = select_series(results, figures.series)
    which = (f'"{figures.series}"' if isinstance(figures.series, str)
             else "a list of data_id")
    out = {"overview": ("drawn", "pages: " + ", ".join(overview_kinds(results)))}
    for page in ("spectra", "populations", "uptake"):
        n = sum(page in series_kinds(results, d, figures) for d in chosen)
        detail = f"{n} of {total} series (series = {which})"
        if page == "populations" and n < len(chosen):
            detail += f"; {len(chosen) - n} with one population in every spectrum left out"
        out[f"series_{page}"] = ("drawn" if n else "none", detail)
    return out


def cmd_gui(args) -> int:
    from . import gui

    if not gui.available():
        log.error("%s", gui.MISSING)
        return EXIT_ERROR
    return gui.launch(args.path, scheme=args.scheme)


def cmd_explain(args) -> int:
    """What a flag, control note, population-test flag, spectrum quality score, or left-out
    reason means (:mod:`hxex.flags`), with the thresholds of the defaults or of ``--project``;
    without a name, every one, by family."""
    import textwrap

    from . import flags

    values, level = None, None
    if args.project:
        from .config import load_project

        path = Path(args.project)
        if path.suffix != ".toml" or not path.exists():
            log.error("%s: give the project file (hxex.toml)", path)
            return EXIT_ERROR
        project = load_project(path, analysis_only=True)
        values = flags.setting_values(project.run, project.analysis)
        filters = getattr(project.analysis, "filters", None)
        level = filters.spectrum_quality_filtering if filters is not None else None
    if level is None:
        from .analysis import AnalysisConfig

        level = AnalysisConfig().filters.spectrum_quality_filtering

    def wrapped(label: str, text: str) -> None:
        if text:
            _say(textwrap.fill(flags.plain(text), width=88, initial_indent=f"  {label:<14}",
                               subsequent_indent=" " * 16, break_on_hyphens=False,
                                break_long_words=False))

    name = " ".join(args.name).strip()
    if not name:
        for family, (title, _, words) in flags.FAMILIES.items():
            _say(title)
            _say(textwrap.fill(flags.plain(words), width=88, initial_indent="  ",
                               subsequent_indent="  ", break_on_hyphens=False))
            for e in flags.of_family(family):
                _say(textwrap.fill(flags.plain(flags.render(e.short, values, level=level)),
                                   width=88, initial_indent=f"    {e.name}: ",
                                   subsequent_indent="      ", break_on_hyphens=False))
            _say()
        _say("hxex explain NAME gives one in full (what hxex does, what to look at); the guide's "
             "flags.md has them all.")
        return 0
    e = flags.entry(name)
    if e is None:
        close = flags.near(name)
        log.error("%s: not a name hxex writes%s; hxex explain lists them all", name,
                  f" (did you mean {' or '.join(close)}?)" if close else "")
        return EXIT_ERROR
    d = flags.describe(e, values, level=level)
    _say(f"{e.name} ({flags.FAMILIES[e.family][1]}, per {e.level})")
    wrapped("where", d["where"])
    wrapped("meaning", d["meaning"])
    wrapped("hxex does", d["action"])
    wrapped("look at", d["check"])
    wrapped("settings", d["settings"] + (f" (from {args.project})" if args.project and
                                         d["settings"] else ""))
    wrapped("guide", f"docs/guide/{e.guide}" if e.guide else "")
    return 0


COMMANDS = {"init": cmd_init, "set": cmd_set, "check": cmd_check, "run": cmd_run,
            "resume": cmd_resume, "report": cmd_report, "info": cmd_info, "figures": cmd_figures,
            "explain": cmd_explain, "analyse": cmd_analyse, "analyze": cmd_analyse, "gui": cmd_gui}


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help(sys.stderr)
        return 2
    if not args.stop_from_input:
        with _logging_to_stderr(args):
            return _dispatch(args)
    _stop_from_input()
    with _logging_to_stderr(args):
        code = _dispatch(args)
    # the thread waiting on the input would hold the process open at shutdown on Windows (a
    # blocked read is not interrupted): end it here, once everything is written
    sys.stdout.flush()
    sys.stderr.flush()
    logging.shutdown()
    os._exit(code)


def _dispatch(args) -> int:
    from . import commit
    from .hooks import Cancelled
    from .io import OutputError, ReadError
    from .io.bundle import BundleError

    # read the commit now: a checkout that changes during a long command (another branch
    # merged) would otherwise be named in what the command writes at its end
    commit()
    try:
        return COMMANDS[args.command](args)
    except Cancelled:
        log.warning("stopped")
        return EXIT_STOPPED
    except KeyboardInterrupt:
        log.warning("aborted")
        return EXIT_STOPPED
    except (ReadError, BundleError, OutputError, ValueError, OSError, RuntimeError) as exc:
        if args.verbose:
            log.exception("failed")
        else:
            log.error("%s", exc)
        return EXIT_ERROR
    except Exception as exc:  # noqa: BLE001 - the boundary: the user never sees a traceback
        log.debug("internal error", exc_info=True)  # the traceback, shown with -v
        log.error("hxex stopped with an internal error (%s: %s); please report it with the "
                  "messages above and the output of the same command run with -v (which shows "
                  "where it stopped)", type(exc).__name__, exc)
        return EXIT_ERROR
