# SPDX-License-Identifier: GPL-3.0-or-later
"""The project file: one TOML file with everything a run needs (what ``hxex run`` reads).

::

    project = "name"            # prefixes every spectrum id
    threads = 12                # optional: CPU threads for the command (default: PyTorch's)

    [input]                     # what to read, by format
    format = "specexport"       # specexport, hxexpress, pooled, mzml or thermo
    ...

    [run]                       # the run settings (hxex.pipeline.RunConfig), section by section
    [run.fit]
    k_max = 3
    [run.bootstrap]             # a section turns its stage on; "bootstrap = false" turns it off

    [output]
    bundle = "results"          # the folder (or .zip) hxex creates for the results

    [analysis]                  # the post-fitting analysis (hxex analyse; hxex.analysis)
    reference = "WT"

A key left out keeps its default. TOML has no null: ``false`` stands for None where a setting
can be None (an optional stage, a scan condition a run removes, an unset limit) and is not a
switch; a switch (``drop_no_signal``, ``overview``) set to ``false`` is off. This holds in every
``[run]`` table and sub-table, by the type of each setting. Times are in seconds, written as a
number or as text with a unit (``"5 min"``, ``"20 h"``; :func:`hxex.io.parse_time`), in every
time setting (``[[input.runs]]`` ``time``, ``[analysis]`` ``times``, ...); the loader converts
them, so nothing after it sees a unit. The controls are the spectra with a role (``undeut``,
``fulldeut``): the folder formats' control labels, ``role`` in ``[[input.runs]]``, or the
spectra at ``undeut_at`` and ``fulldeut_at`` of ``[run.controls]``. Relative paths are taken
relative to the project file's directory.
:func:`load_project` reads and checks the file, :func:`read_input` reads the spectra it names,
and :func:`template` writes a project file with every default.
"""

from __future__ import annotations

import json
import logging
import math
import re
import textwrap
import tomllib
import types
import typing
from collections.abc import Mapping
from dataclasses import dataclass, field, fields, is_dataclass, replace
from pathlib import Path
from typing import Any

from . import presets
from .controls import AUTO as AUTO_CONTROLS
from .hooks import CancelHook, ProgressHook
from .io.errors import ReadError
from .io.msconvert import CONVERTED_DEFAULT, DOCKER
from .io.mzml import MzmlConfig, MzmlRun, MzmlTarget, _run_file_name, number_replicates
from .io.times import TIME_SCALES, parse_time
from .pipeline import RunConfig
from .presets import Expansion
from .presets import expand as expand_preset
from .spectra import SpectrumSet, check_role

log = logging.getLogger(__name__)

FORMATS = ("specexport", "hxexpress", "pooled", "mzml", "thermo")
FOLDER_FORMATS = ("specexport", "hxexpress", "pooled")
SCAN_FORMATS = ("mzml", "thermo")
# run settings that are None unless the file gives them, and their classes
_OPTIONAL_SECTIONS = ("bootstrap", "population_test", "controls", "quality")
# the figures moved out of the run (owner, 2026-10-20): hxex report draws them
FIGURES_MOVED = ("the figure settings are the [figures] table now, and hxex run draws no "
                 "figures: hxex report hxex.toml --figures draws them with those settings")


class ProjectError(ValueError):
    """A project file that cannot be used."""


def _did_you_mean(key: str, allowed) -> str:
    """`` (did you mean X?)`` for a key close to one of ``allowed``, else empty."""
    import difflib

    names = sorted(allowed)
    close = difflib.get_close_matches(key, names, n=1, cutoff=0.6)
    if not close and len(key) >= 2:  # a key cut short (ph for ph_read)
        close = [n for n in names if n.startswith(key.lower())]
    return f" (did you mean {close[0]}?)" if close else ""


def _check_keys(data: Mapping, allowed, where: str, tables=None) -> None:
    """Every key of ``data`` is one of ``allowed``, else a :class:`ProjectError` naming the
    unknown ones with the closest known name. An unknown key whose value is a table is named
    as a table (``[run.contrls]``), with ``tables`` (the names of ``allowed`` that are tables)
    listed when given."""
    unknown = sorted(set(data) - set(allowed))
    if not unknown:
        return
    prefix = where.strip("[]") + "." if where.startswith("[") else ""
    wrong_tables = [k for k in unknown if isinstance(data[k], Mapping)]
    if wrong_tables:
        named = ", ".join(f"[{prefix}{k}]" for k in wrong_tables)
        close = _did_you_mean(wrong_tables[0], tables if tables is not None else allowed)
        if close:
            close = f" (did you mean [{prefix}{close[15:-2]}]?)"
        listed = ("; the tables of " + where + " are "
                  + ", ".join(f"[{prefix}{k}]" for k in tables) if tables else "")
        raise ProjectError(f"unknown table {named} in {where}{close}{listed}")
    raise ProjectError(f"unknown key(s) in {where}: {', '.join(unknown)}"
                       f"{_did_you_mean(unknown[0], allowed)}")


def _items(value) -> list:
    """The items of a list of tables (``[[name]]``): a single table (``[name]``, one item
    written with single brackets) as a list of one."""
    if value is None:
        return []
    return [value] if isinstance(value, Mapping) else value


def _none(value):
    """TOML's stand-in for None (``false``) as None."""
    return None if value is False else value


def _hints(cls) -> dict[str, Any]:
    """The resolved field annotations of a config class."""
    from .report.figures import PlotConfig  # RunConfig names it for type checking only

    return typing.get_type_hints(cls, localns={"PlotConfig": PlotConfig})


def _union_members(hint) -> tuple:
    if typing.get_origin(hint) in (typing.Union, types.UnionType):
        return typing.get_args(hint)
    return (hint,)


def _config_class(hint) -> type | None:
    """The config dataclass a field's annotation names (``X`` or ``X | None``), else None."""
    for member in _union_members(hint):
        if isinstance(member, type) and is_dataclass(member):
            return member
    return None


def _false_to_none(data: Mapping, cls) -> dict:
    """``data`` (a TOML table of the config class ``cls``) with ``false`` as None in the keys
    whose field admits None and is not a switch (no bool in its type; the module's convention),
    recursively into the sub-tables of nested config classes. Keys the class does not know are
    kept as they are (its ``from_dict`` reports them)."""
    hints = _hints(cls)
    out = {}
    for key, value in data.items():
        members = _union_members(hints[key]) if key in hints else ()
        if value is False and type(None) in members and bool not in members:
            out[key] = None
        elif isinstance(value, Mapping) and (sub := _config_class(hints.get(key))) is not None:
            out[key] = _false_to_none(value, sub)
        else:
            out[key] = value
    return out


def _form(hint) -> tuple[str, Any] | None:
    """What a TOML value of a field annotated ``hint`` must look like: ``(words, accepts)``
    with ``accepts(value)`` True for a value of that form; None when any value will do (an
    untyped or ``Any`` field). A None (``false`` in the file) is checked by the caller."""
    forms: list[tuple[str, Any]] = []
    for member in _union_members(hint):
        if member is type(None):
            continue
        origin = typing.get_origin(member) or member
        if member is Any or origin is object or isinstance(origin, typing.TypeVar):
            return None
        if origin is bool:
            forms.append(("true or false", lambda v: isinstance(v, bool)))
        elif origin is int:
            forms.append(("a whole number", lambda v: isinstance(v, int)
                          and not isinstance(v, bool)))
        elif origin is float:
            forms.append(("a number", lambda v: isinstance(v, (int, float))
                          and not isinstance(v, bool)))
        elif origin is str or origin is Path:
            forms.append(("text", lambda v: isinstance(v, str)))
        elif isinstance(origin, type) and issubclass(origin, (tuple, list)) or (
                isinstance(origin, type) and issubclass(origin, typing.Sequence)
                and not issubclass(origin, str)):
            forms.append(("a list", lambda v: isinstance(v, list)))
        elif isinstance(origin, type) and (issubclass(origin, Mapping) or is_dataclass(origin)):
            forms.append(("a table", lambda v: isinstance(v, Mapping)))
        else:
            return None
    if not forms:
        return None
    words = " or ".join(dict.fromkeys(w for w, _ in forms))
    return words, lambda v: any(accepts(v) for _, accepts in forms)


def _check_types(data: Mapping, cls, where: str) -> None:
    """Every key of ``data`` (a TOML table of the config class ``cls``, ``false`` already
    read as None where the field admits it) has a value of the form its field's type says,
    recursively through the sub-tables of nested config classes; else a :class:`ProjectError`
    naming the table, the key, the value and the expected form. Unknown keys are left to the
    class (its ``from_dict`` reports them)."""
    hints = _hints(cls)
    for key, value in data.items():
        if key not in hints:
            continue
        hint = hints[key]
        form = _form(hint)
        if value is None:
            if form is not None and type(None) not in _union_members(hint):
                raise ProjectError(f"[{where}] {key} cannot be false (it has no unset state): "
                                   f"leave it out for the default")
            continue
        if form is not None and not form[1](value):
            shown = toml_value(value) if not isinstance(value, Mapping) else "a table"
            hint_text = (" (false stands for unset only where a setting can be unset)"
                         if value is False else "")
            raise ProjectError(f"[{where}] {key} = {shown}: expected {form[0]}{hint_text}")
        if isinstance(value, Mapping) and (sub := _config_class(hint)) is not None:
            _check_types(value, sub, f"{where}.{key}")


def _merge(base: dict, update: Mapping, where: str) -> dict:
    """``base`` (a config's ``to_dict``) with ``update`` laid over it, key by key into tables."""
    out = dict(base)
    for key, value in update.items():
        if isinstance(value, Mapping) and isinstance(base.get(key), Mapping):
            out[key] = _merge(base[key], value, f"{where}.{key}")
        else:
            out[key] = value
    return out


def _section_class(name: str) -> type:
    """The config class of a ``[run.NAME]`` table."""
    return _config_class(_hints(RunConfig)[name])


def _section_defaults(name: str) -> dict:
    return _section_class(name)().to_dict()


WINDOW_MAX_REMOVED = (
    'pyHXExpress\'s pick ("window_max": the tallest point in each window) was removed: the '
    'tallest peak whose apex lies in the window (pick = "peak", the default) was as good or '
    "better on every dataset measured, and with it the window is a mass tolerance "
    "(resolution_ppm), so the resolving-power window and the shoulder rule went with it. "
    "Results picked with it still load")


OVERWRITE_GONE = ("no longer a setting: hxex run brings the results up to date (only what changed "
                  "is done again; hxex check shows what it would do), and report and analyse "
                  "replace their own folders")


def _without_window_max(picker: Mapping) -> dict:
    """``[run.picker]`` without the settings of the removed ``pick = "window_max"``: refused
    when they ask for it, dropped with a note when they hold the value they had by default."""
    from .picking.config import PROJECT_PICKS, PickerConfig

    pick = picker.get("pick")
    if pick is not None and pick not in PROJECT_PICKS:
        if pick == "window_max":
            raise ProjectError(f"[run.picker] pick = \"window_max\": {WINDOW_MAX_REMOVED}. "
                               "Delete the setting")
        return dict(picker)  # PickerConfig names the choices
    defaults = PickerConfig().to_dict()
    given = [k for k in PickerConfig.NOT_SETTINGS if k in picker]
    asking = [k for k in given if picker[k] is not False and picker[k] != defaults[k]]
    if asking:
        raise ProjectError(f"[run.picker] {', '.join(asking)}: {WINDOW_MAX_REMOVED}. "
                           f"Delete the setting{'s' if len(asking) > 1 else ''}")
    if given:
        log.info("[run.picker] %s: no longer a setting (they went with pick = \"window_max\"); "
                 "the line%s can be deleted", ", ".join(given), "s" if len(given) > 1 else "")
    return {k: v for k, v in picker.items() if k not in given}


def run_config_from(data: Mapping) -> RunConfig:
    """The :class:`~hxex.pipeline.RunConfig` of a project file's ``[run]`` table (``false`` as None
    where a setting admits it; see the module docstring)."""
    merged = RunConfig().to_dict()
    if "plots" in data:
        raise ProjectError(f"[run.plots]: {FIGURES_MOVED}. Rename [run.plots] to [figures]")
    picker = data.get("picker")
    if isinstance(picker, Mapping) and "recentre" in picker:
        if picker["recentre"] is not False:
            raise ProjectError(
                "[run.picker] recentre: removed. Moving the windows of a series off its m/z "
                "onto the envelope found there read another peptide in most series: the "
                "retention time pointed at another species, and the peptide eluted elsewhere "
                "at its exact m/z. Such series are flagged off_mz and left out of the analysis "
                "([analysis.filters] off_mz); check their retention times. Delete the setting")
        log.info("[run.picker] recentre = false is no longer needed (the windows are never "
                 "moved): it can be deleted")
        data = {**data, "picker": {k: v for k, v in picker.items() if k != "recentre"}}
    if isinstance(data.get("picker"), Mapping):
        data = {**data, "picker": _without_window_max(data["picker"])}
    fit = data.get("fit")
    if isinstance(fit, Mapping) and isinstance(fit.get("noise"), Mapping) \
            and "model_error" in fit["noise"]:
        # the model-error allowance left the fit's weights (HISTORY 461): the file is read
        # without it, so that a project made before still runs
        log.warning("[run.fit.noise] model_error = %s: no longer a setting (the fit's weights "
                    "hold the scan-to-scan noise alone, and the population test allows for "
                    "the measured shape misfit instead); it is ignored. Delete the line",
                    toml_value(fit["noise"]["model_error"]))
        data = {**data, "fit": {**fit, "noise": {k: v for k, v in fit["noise"].items()
                                                 if k != "model_error"}}}
    if "undeut_time" in data:
        raise ProjectError("[run] undeut_time: the controls are no longer identified by a time; "
                           "the undeuterated controls (the noise references) are the spectra "
                           "with the role undeut (the control labels, or role in "
                           "[[input.runs]])")
    hints = _hints(RunConfig)
    _check_keys(data, set(hints), "[run]",
                tables=[k for k, h in hints.items() if _config_class(h) is not None])
    if isinstance(data.get("controls"), Mapping):
        _refuse_control_times(data["controls"], "[run.controls]",
                              "the controls are the spectra with a role (the control labels, "
                              "or role in [[input.runs]]); undeut_at and fulldeut_at make the "
                              "spectra at a time serve as a control as well")
        data = {**data, "controls": _times_in(data["controls"], ("undeut_at", "fulldeut_at"),
                                              "run.controls")}
    data = _times_in(data, ("envelope_fallback_time",), "run")
    registry = data.get("registry")
    if isinstance(registry, Mapping) and isinstance(registry.get("residues"), Mapping):
        data = {**data, "registry": {**registry, "residues": _items(registry["residues"])}}
    given = _false_to_none(data, RunConfig)
    # the back-exchange correction left out (or "auto"): the spectra decide when they are read
    # (hxex.pipeline.resolve_controls; owner, 2026-11-09)
    merged["controls"] = AUTO_CONTROLS
    for key, value in given.items():
        if key == "controls" and isinstance(value, str):
            if value != AUTO_CONTROLS:
                raise ProjectError(f"[run] controls = {toml_value(value)}: expected "
                                   f"{toml_value(AUTO_CONTROLS)} (the default: on when the "
                                   "data hold undeuterated and fully deuterated controls), "
                                   "true, false, or a [run.controls] table")
            merged[key] = AUTO_CONTROLS
        elif key in _OPTIONAL_SECTIONS:
            if value is None:
                merged[key] = None
            elif value is True:
                merged[key] = _section_defaults(key)
            elif isinstance(value, Mapping):
                merged[key] = _merge(_section_defaults(key), value, f"run.{key}")
            else:
                raise ProjectError(f"[run] {key} = {toml_value(value)}: expected a table, "
                                   "true or false")
        elif key in merged and isinstance(value, Mapping) and isinstance(merged[key], Mapping):
            merged[key] = _merge(merged[key], value, f"run.{key}")
        else:
            merged[key] = value
    _check_types({k: v for k, v in given.items() if not (k in _OPTIONAL_SECTIONS
                                                          and (v is True or v == AUTO_CONTROLS))},
                 RunConfig, "run")
    for key, value in merged.items():  # each table's own errors name it
        if isinstance(value, Mapping) and (cls := _section_class(key)) is not None:
            try:
                cls.from_dict(value)
            except (TypeError, ValueError) as exc:
                raise ProjectError(_section_message(f"run.{key}", exc)) from exc
    try:
        return RunConfig.from_dict(merged)
    except (TypeError, ValueError) as exc:
        raise ProjectError(_section_message("run", exc)) from exc


# the config classes of the tables nested under [run.fit], for naming them in a refusal
_NESTED_TABLES = {"Backend": "run.fit.backend", "NoiseConfig": "run.fit.noise"}
_UNEXPECTED = re.compile(r"(\w+)\.__init__\(\) got an unexpected keyword argument '(\w+)'")


def _section_message(where: str, exc: Exception) -> str:
    """A config class's own refusal as a line for people: ``[run.fit.backend] has no setting
    named foo`` for Python's unexpected-keyword error, and a nested table's value refusal
    named by its table (``[run.fit.backend] device must be ...``), not its parent's (the
    window showed Python's wording unchanged: audit of 2026-11-15, B-30)."""
    text = str(exc)
    if (m := _UNEXPECTED.fullmatch(text)) is not None:
        table = _NESTED_TABLES.get(m.group(1), where)
        return f"[{table}] has no setting named {m.group(2)}"
    for table in _NESTED_TABLES.values():
        cls = _nested_class(table)
        if cls is not None and table.startswith(where + ".") \
                and text.split(" ")[0] in {f.name for f in fields(cls)}:
            return f"[{table}] {text}"
    return f"[{where}]: {text}"


def _nested_class(table: str):
    """The config class of a table nested under [run.fit] (``run.fit.backend``)."""
    try:
        from .fit import FitConfig

        hints = _hints(FitConfig)
        return _config_class(hints[table.rsplit(".", 1)[1]])
    except (KeyError, ImportError, TypeError):
        return None


@dataclass(frozen=True)
class FragmentSettings:
    """Fragment targets made from every peptide of the table (one ``[[input.fragments]]`` table;
    a project may have several, for example the same ions with and without in-source
    activation).

    - ``ions``: the fragment list, space-separated ``TYPE:LENGTHS:CHARGES`` items such as
      ``'c-1:ALL z-dot:2-6,9'`` (:mod:`hxex.fragments`; ``ALL`` is the default for both).
    - ``label``: names the condition (``'gentle'``; kept with each entry as ``condition``).
    - ``ms_level``: 2, or 3 for MS3 scans; ``activation``: of the last stage;
      ``preactivation``: for MS3, the activation before the last stage (``'none'`` for none).
    - ``parent_mz``: ``'parent'`` (scans whose isolation overlaps the peptide's m/z range), an
      explicit ``[low, high]`` (m/z) or None (any parent); ``precursor_mz`` (m/z) and
      ``precursor_charge`` (``'parent'``, a charge, or None for any) match the scan's precursor.
    - ``filter_contains``, ``filter_excludes``: text the scan filter must or must not contain.
    - ``rt_window`` (s): ``[start, end]`` of the scans used, for runs with a fixed time (a
      peptide's own ``rt_start``, ``rt_end`` columns, in minutes, take its place).
    - ``limit_charge``: ``ALL`` fragment charges run from 1 to the parent's charge minus one
      (False: to the parent's charge); charges written out are used as given.
    """

    ions: str
    label: str | None = None
    ms_level: int = 2
    activation: str | None = None
    preactivation: str | None = None
    parent_mz: tuple[float, float] | str | None = "parent"
    precursor_mz: float | None = None
    precursor_charge: int | str | None = "parent"
    filter_contains: str | None = None
    filter_excludes: str | None = None
    rt_window: tuple[float, float] | None = None
    limit_charge: bool = True


# the scan conditions of the peptides themselves (MzmlTarget without its entry)
_TARGET_KEYS = ("ms_level", "activation", "precursor_mz", "precursor_charge", "rt_window",
                "filter_contains", "filter_excludes", "parent_mz", "preactivation")


@dataclass(frozen=True)
class InputSettings:
    """What to read (the ``[input]`` table); paths are absolute here.

    - ``format``: ``specexport``, ``hxexpress``, ``pooled`` (folder formats), ``mzml`` or
      ``thermo`` (scan formats).
    - Folder formats: ``data_dir``; ``samples`` and ``peptide_ranges`` (only these; a range
      ``START-END`` selects the peptide with those residues, however it is written) and
      ``peptide_region`` (``[first, last]``: every peptide wholly within those residues; with
      ``peptide_ranges`` too, a peptide that matches either);
      ``sample`` (the name given to a pooled folder's entries); ``peptides``, a table of the
      files instead of finding them by name. The control files (``Non``/``Full``,
      ``undeut``/``TD``) get their role from their label.
    - Scan formats: ``peptides`` (the peptide table, CSV), ``runs`` (one :class:`MzmlRun` per
      file), ``parents`` (read each peptide itself), ``target`` (how the peptides' scans are
      chosen), ``fragments`` (fragment targets), ``scans`` (how scans become spectra,
      :class:`MzmlConfig`), ``data_root`` (relative run paths start here) and ``thermo_dir``
      (Thermo's DLLs). mzml: ``msconvert`` (the program that converts Waters ``.raw`` folders
      the runs list, ``"docker"``, or None for ``msconvert`` on the program path) and
      ``converted`` (where their mzML files go; :mod:`hxex.io.msconvert`).
    - Every format: ``record_paths`` (``'path'``, ``'relative'`` or ``'name'``: how file paths
      are recorded), ``retention_times`` (a table of retention times, minutes), ``spectra``
      (take the raw spectra stored by an earlier run, a bundle or a spectra file, instead of
      reading the input) and ``time_scale``: ``'seconds'`` (the times are real labelling times)
      or ``'order'`` (the times only order the points, as with dummy labels: the uptake is drawn
      by index and the kinetics, decay and protection analyses refuse).
    """

    format: str
    # folder formats
    data_dir: Path | None = None
    samples: tuple[str, ...] | None = None
    peptide_ranges: tuple[str, ...] | None = None
    peptide_region: tuple[int, int] | None = None
    sample: str = ""
    record_paths: str = "path"
    time_scale: str = "seconds"
    # pooled: what may be in the sample (a FASTA of candidates) and the class names found in
    # its record ids (docs/ANALYSIS.md "Pooled samples: possible identities")
    pooled_fasta: Path | None = None
    pooled_classes: tuple[str, ...] | dict[str, tuple[str, ...]] | None = None
    # mzML and Thermo raw files
    peptides: Path | None = None
    runs: tuple[MzmlRun, ...] = ()
    parents: bool = True
    target: dict = field(default_factory=dict)
    fragments: tuple[FragmentSettings, ...] = ()
    scans: MzmlConfig = MzmlConfig()  # noqa: RUF009
    data_root: Path | None = None
    thermo_dir: Path | None = None
    # mzml: Waters .raw folders in the runs, converted with msConvert (hxex.io.msconvert)
    msconvert: str | None = None
    converted: Path | None = None
    # every format: a table of retention times (minutes)
    retention_times: Path | None = None
    # a peptide's (every ion of it) or one ion's own retention window in one file (scan
    # formats; hxex.io.elution_windows)
    rt_elution_windows: Path | None = None
    # every format: take the raw spectra stored by an earlier run (a bundle, or a spectra file)
    # instead of reading the input
    spectra: Path | None = None
    # every format: rules of spectra left out before fitting (stored, not fitted)
    exclude: tuple = ()


@dataclass(frozen=True)
class OutputSettings:
    """Where results go (the ``[output]`` table): the bundle and the tables (a directory, or
    True for the bundle's name plus ``_tables``). The bundle and the folders named after it
    (its tables, figures and analyses, and their earlier generations, ``name.N``) are hxex's: a
    later command brings them up to date, or moves them first (``keep_previous``, with
    ``hxex run --fresh``: the bundle with its folders to ``name.N``, see
    :func:`hxex.pipeline.run`; a figures, tables or
    analysis folder written alone to its own ``NAME.N``, :func:`hxex.io.prepare_output`), for
    ``hxex run``, ``report`` and ``analyse`` alike. A run draws no figures (``hxex report``
    does, into ``name_figures``)."""

    bundle: Path | None = None
    keep_previous: bool = False
    keep_spectra: bool = True
    tables: Path | bool = True
    notes: str = ""

    def tables_dir(self) -> Path | None:
        return _beside(self.bundle, self.tables, "_tables")


def _beside(bundle: Path | None, value: Path | bool, suffix: str) -> Path | None:
    if value is False:
        return None
    if value is True:
        if bundle is None:
            raise ProjectError(f"output: give a directory or a bundle for the {suffix[1:]}")
        return bundle.with_name(bundle.name + suffix)
    return value


@dataclass(frozen=True)
class Project:
    """A project file, checked: ``project`` (the spectrum-id prefix), ``input`` (None in a
    file read for analysis only, :func:`load_project`), ``run`` and ``output``; ``threads``,
    the CPU threads of a command that runs it (None: PyTorch's default; a setting of the
    process, so the command line applies it, not the library); ``path`` is the file itself."""

    project: str
    input: InputSettings | None
    run: RunConfig
    output: OutputSettings
    path: Path | None = None
    threads: int | None = None
    analysis: object = None  # hxex.analysis.AnalysisConfig, or None without an [analysis]
    figures: object = None  # hxex.report.PlotConfig of the [figures] table (None: defaults)
    review: object = None  # hxex.review_table.ReviewSettings of the [review] table (None: none)
    preset: Expansion | None = None  # the preset laid under the file (hxex.presets)

    @property
    def preset_name(self) -> str | None:
        return None if self.preset is None else self.preset.name


def _path(base: Path, value, where: str) -> Path | None:
    if value is None or value is False:
        return None
    if not isinstance(value, str):
        raise ProjectError(f"{where} must be a path (text)")
    if not value.strip():
        raise ProjectError(f"{where} = \"\": give a file or folder name, or leave the setting "
                           "out")
    p = Path(value).expanduser()
    return p if p.is_absolute() else base / p


def _strings(value, where: str) -> tuple[str, ...] | None:
    value = _none(value)
    if value is None:
        return None
    if isinstance(value, str):
        return (value,)
    if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
        raise ProjectError(f"{where} must be text or a list of text")
    return tuple(value)


def _exclude(data: Mapping) -> tuple:
    """``[[input.exclude]]``: the rules of spectra left out before fitting."""
    from .exclusions import read_exclusions

    try:
        return read_exclusions(data.get("exclude"), "input.exclude")
    except ValueError as exc:
        raise ProjectError(str(exc)) from None


def _ranges(value) -> tuple[str, ...] | None:
    """``[input] peptide_ranges``: each ``START-END`` (checked here, so hxex check reports it)."""
    from .io.entries import parse_range

    ranges = _strings(value, "input.peptide_ranges")
    for r in ranges or ():
        try:
            parse_range(r)
        except ValueError as exc:
            raise ProjectError(f"input.peptide_ranges: {exc}") from None
    return ranges


def _region(value) -> tuple[int, int] | None:
    """``[input] peptide_region``: ``[first, last]``, residue numbers, first <= last."""
    value = _none(value)
    if value is None:
        return None
    if (not isinstance(value, list) or len(value) != 2
            or not all(isinstance(v, int) and not isinstance(v, bool) for v in value)
            or not 1 <= value[0] <= value[1]):
        raise ProjectError(f"input.peptide_region = {value!r}: expected [first, last], two "
                           "residue numbers with first <= last (for example [1, 50])")
    return int(value[0]), int(value[1])


def _window(value, where: str, unit: str = "[start, end] in seconds"):
    value = _none(value)
    if value is None:
        return None
    if not isinstance(value, list) or len(value) != 2:
        raise ProjectError(f"{where} must be {unit}")
    if unit.endswith("seconds"):  # a time window: units allowed
        return (_time(value[0], where), _time(value[1], where))
    return (float(value[0]), float(value[1]))


def _time(value, where: str) -> float:
    """Seconds of a time setting written as a number or as text with units
    (:func:`hxex.io.parse_time`); a :class:`ProjectError` names ``where`` otherwise."""
    try:
        return parse_time(value, where)
    except ReadError as exc:
        raise ProjectError(str(exc)) from exc


def _times_in(data: Mapping, keys, where: str) -> dict:
    """``data`` with the time settings ``keys`` (a time, or a list of times) in seconds."""
    out = dict(data)
    for key in keys:
        value = out.get(key)
        if value is None or value is False:  # false: unset (the false rule, applied later)
            continue
        if isinstance(value, list):
            out[key] = [_time(v, f"{where}.{key}") for v in value]
        else:
            out[key] = _time(value, f"{where}.{key}")
    return out


CONTROL_WORDS = {"undeut": "undeut", "un": "undeut", "non": "undeut", "undeuterated": "undeut",
                 "td": "fulldeut", "fd": "fulldeut", "full": "fulldeut", "fulldeut": "fulldeut"}
_OLD_CONTROL_KEYS = ("undeut_time", "fulldeut_time", "fd_time", "atol")


def _time_scale(data: Mapping, record: Mapping | None = None) -> str:
    """``[input] time_scale``; when the file does not set it and stored spectra are taken,
    the scale their read record carries (``record``)."""
    scale = data.get("time_scale", (record or {}).get("time_scale", "seconds"))
    if scale not in TIME_SCALES:
        raise ProjectError(f"input.time_scale must be one of {', '.join(TIME_SCALES)}")
    return scale


def _refuse_control_times(data: Mapping, where: str, instead: str) -> None:
    """The control-time keys of project files written before the roles are refused with a
    message that names what took their place."""
    old = [k for k in _OLD_CONTROL_KEYS if k in data]
    if old:
        raise ProjectError(f"{where} {', '.join(old)}: the controls are no longer identified "
                           f"by a time; {instead}")


def _fragment_settings(block) -> FragmentSettings:
    """One ``[input.fragments]`` table."""
    if not isinstance(block, Mapping):
        raise ProjectError("input.fragments must be a table or an array of tables")
    frag = dict(block)
    _check_keys(frag, {f.name for f in fields(FragmentSettings)}, "[input.fragments]")
    if "ions" not in frag:
        raise ProjectError("input.fragments needs ions (for example \"c-1:ALL z-dot:ALL\")")
    frag = _false_to_none(frag, FragmentSettings)  # limit_charge = false stays a switch
    _check_types(frag, FragmentSettings, "input.fragments")
    if "rt_window" in frag:
        frag["rt_window"] = _window(frag["rt_window"], "input.fragments.rt_window")
    if frag.get("parent_mz") not in (None, "parent"):
        frag["parent_mz"] = _window(frag["parent_mz"], "input.fragments.parent_mz",
                                    "\"parent\", [low, high] (m/z) or false")
    return FragmentSettings(**frag)


def _input_from(data: Mapping, base: Path) -> InputSettings:
    """The ``[input]`` table. With ``spectra`` (stored raw spectra) the read is skipped; the
    rest of the table is checked as usual when it is there (the same project file can read the
    input or rerun from a bundle), but the format is that of the stored spectra's read record
    (logged when the file says otherwise, as is any other read setting the file gives that
    differs from the record: the record is what ``run_settings_used.toml`` keeps); with
    ``spectra`` alone (and at most ``retention_times`` and ``time_scale``) it comes from the
    record only."""
    names = {f.name for f in fields(InputSettings)}
    _refuse_control_times(data, "[input]", "the control labels (Non/Full, undeut/TD) give "
                          "their spectra a role; for a scan format set role in [[input.runs]]")
    _check_keys(data, names, "[input]")
    if "spectra" not in data:
        return _read_settings(data, base)
    data = dict(data)
    stored = _path(base, data.pop("spectra"), "input.spectra")
    try:  # the record only (the manifest); a missing or unusable path is reported when read
        source = stored_spectra_source(stored) or {}
    except ProjectError as exc:
        log.debug("input.spectra: %s (resolved when the spectra are read)", exc)
        source = None
    reader = (source or {}).get("reader")
    record = {"format": reader if reader in FORMATS else "stored"}
    if not (set(data) - {"retention_times", "time_scale", "exclude", "pooled_fasta",
                         "pooled_classes"}):
        return InputSettings(
            retention_times=_path(base, data.get("retention_times"), "input.retention_times"),
            time_scale=_time_scale(data, source), spectra=stored, exclude=_exclude(data),
            **_pooled_candidates(data, base, record["format"]), **record)
    inp = replace(_read_settings(data, base, stored=True), time_scale=_time_scale(data, source))
    if source is None:  # the file's own settings until the record can be read
        return replace(inp, spectra=stored)
    differs = {k: getattr(inp, k) for k, v in record.items() if getattr(inp, k) != v
               and (k == "format" or inp.format in FOLDER_FORMATS)}
    if differs:
        log.warning("input.spectra: the stored spectra were read with %s; the project file's "
                    "%s do(es) not apply to them", ", ".join(
                        f"{k} = {v!r}" for k, v in record.items() if k in differs),
                    ", ".join(f"{k} = {v!r}" for k, v in differs.items()))
    elif other := _read_differences(inp, source, set(data)):
        log.warning("input.spectra: the stored spectra were read with other %s than the "
                    "project file's [input] gives; they are recorded as read (in the bundle's "
                    "run_settings_used.toml), and the project file's do not apply",
                    ", ".join(other))
    return replace(inp, spectra=stored, **record)


def stored_read_settings(source: Mapping | None) -> dict[str, Any]:
    """The ``[input]`` read settings recorded in the read record of stored spectra, written as
    the reader recorded them (paths as ``record_paths`` said): ``format`` and, for a folder
    format, ``data_dir``, ``samples``, ``peptide_ranges`` and ``peptide_region``, or for a scan
    format the ``runs`` and ``scans``, with ``record_paths``. Empty without a record."""
    reader = (source or {}).get("reader")
    if reader not in FORMATS:
        return {}
    out: dict[str, Any] = {"format": reader}
    if reader in FOLDER_FORMATS:
        out.update({key: source.get(key) for key in ("data_dir", "samples", "peptide_ranges",
                                                     "peptide_region")})
    else:
        runs = []
        for r in source.get("runs") or []:
            item = dict(r)
            if item.get("time") is None:
                item.pop("time", None)  # each scan has its own time
            runs.append(_toml_ready(item))
        out.update(runs=runs, scans=source.get("config"))
    out["record_paths"] = source.get("record_paths", "path")
    return out


def _read_differences(inp: InputSettings, source: Mapping, given: set[str]) -> list[str]:
    """The read settings the project file gives (``given``: its ``[input]`` keys) that differ
    from those the stored spectra were read with (``source``, their read record)."""
    def names(paths):
        return [_run_file_name(p) for p in paths]

    out = []
    if inp.format in FOLDER_FORMATS:
        if "data_dir" in given and inp.data_dir is not None and source.get("data_dir"):
            recorded = Path(source["data_dir"])
            same = (recorded.name == inp.data_dir.name
                    if source.get("record_paths") == "name" or not recorded.is_absolute()
                    else recorded.resolve() == inp.data_dir.resolve())
            if not same:
                out.append("data_dir")
        for key in ("samples", "peptide_ranges", "peptide_region"):
            mine = getattr(inp, key)
            if key in given and (None if mine is None else list(mine)) != source.get(key):
                out.append(key)
        return out
    recorded = [MzmlRun.from_dict(r) for r in source.get("runs") or []]
    if "runs" in given and (
            [(r.sample, r.time, r.role) for r in inp.runs]
            != [(r.sample, r.time, r.role) for r in recorded]
            or names(r.path for r in inp.runs) != names(r.path for r in recorded)):
        out.append("runs")
    if "scans" in given and json.loads(json.dumps(inp.scans.to_dict())) != source.get("config"):
        out.append("scans")
    return out


def _record_paths(data: Mapping, allowed: tuple[str, ...], fmt: str) -> None:
    value = data.get("record_paths", "path")
    if value not in allowed:
        extra = ' ("relative" is for mzml and thermo, whose run paths it records relative to '\
                'data_root)' if value == "relative" else ""
        raise ProjectError(f"input.record_paths = {value!r}: expected "
                           f"{', '.join(repr(a) for a in allowed)} for {fmt}{extra}")


def _read_settings(data: Mapping, base: Path, stored: bool = False) -> InputSettings:
    """The read settings of ``[input]``; with ``stored`` (beside ``spectra``: they describe the
    stored spectra and are not used to read) the paths the read needs may be left out."""
    fmt = data.get("format")
    if fmt not in FORMATS:
        shown = f" = {toml_value(fmt)}" if fmt is not None else ""
        raise ProjectError(f"input.format{shown}: must be one of {', '.join(FORMATS)} (lower "
                           "case; specexport is HDExaminer's export, hxexpress the HX-Express "
                           "spreadsheets, pooled a folder of spectra, mzml and thermo scan "
                           "files)")
    if fmt in FOLDER_FORMATS:
        extra = set(data) & {"runs", "parents", "target", "fragments", "scans", "data_root",
                             "thermo_dir", "rt_elution_windows", "msconvert", "converted"}
        if extra:
            raise ProjectError(f"input key(s) {', '.join(sorted(extra))} are for mzml and "
                               f"thermo, not {fmt}")
        if _none(data.get("data_dir")) is None and not stored:
            raise ProjectError(f"input.data_dir is needed for {fmt}")
        if fmt == "pooled" and not str(_none(data.get("sample")) or "").strip() and not stored:
            _pooled_needs_sample(base, data.get("data_dir"))
        _record_paths(data, ("path", "name"), fmt)
        return InputSettings(
            format=fmt, data_dir=_path(base, data.get("data_dir"), "input.data_dir"),
            samples=_strings(data.get("samples"), "input.samples"),
            peptide_ranges=_ranges(data.get("peptide_ranges")),
            peptide_region=_region(data.get("peptide_region")),
            sample=str(data.get("sample", "")),
            record_paths=str(data.get("record_paths", "path")),
            time_scale=_time_scale(data),
            peptides=_path(base, data.get("peptides"), "input.peptides"),
            retention_times=_path(base, data.get("retention_times"), "input.retention_times"),
            exclude=_exclude(data),
            **_pooled_candidates(data, base, fmt),
        )
    extra = set(data) & {"data_dir", "samples", "peptide_ranges", "peptide_region", "sample"}
    if extra:
        raise ProjectError(f"input key(s) {', '.join(sorted(extra))} are not used by {fmt} "
                           "(the runs give the samples and times)")
    if "peptides" not in data and not stored:
        raise ProjectError("input.peptides (a peptide table, CSV) is needed for mzml and thermo")
    if fmt != "mzml" and (extra := sorted(set(data) & {"msconvert", "converted"})):
        raise ProjectError(f"input key(s) {', '.join(extra)} are for mzml (Waters .raw folders "
                           f"converted with msConvert), not {fmt}")
    msconvert = _none(data.get("msconvert"))
    if msconvert is not None and (not isinstance(msconvert, str) or not msconvert.strip()):
        raise ProjectError(f"[input] msconvert = {toml_value(msconvert)}: expected the full path "
                           "of the msconvert program, or the word \"docker\"")
    _record_paths(data, ("path", "relative", "name"), fmt)
    runs = _items(data.get("runs"))
    if not isinstance(runs, list) or (not runs and not stored):
        raise ProjectError("give at least one [[input.runs]] (path and sample)")
    run_names = {f.name for f in fields(MzmlRun)}
    parsed_runs = []
    for i, r in enumerate(runs, start=1):
        if not isinstance(r, Mapping):
            raise ProjectError(f"input.runs #{i} must be a table (path, sample, ...)")
        where = f"input.runs #{i}" + (f" ({r['path']})" if isinstance(r.get("path"), str)
                                      else "")
        _check_keys(r, run_names, where)
        needed = [k for k in ("path", "sample") if k not in r]
        if needed:
            raise ProjectError(f"{where}: needs {' and '.join(needed)} (the file, and the "
                               "sample it belongs to)")
        r = dict(r)
        time = r.get("time")
        if isinstance(time, str) and time.strip().lower() in CONTROL_WORDS:
            raise ProjectError(f"{where}: time = {toml_value(time)} names a control; write "
                               f"role = \"{CONTROL_WORDS[time.strip().lower()]}\" (and leave "
                               "time out, or give the file's labelling time as well)")
        if time is not None:
            try:
                r["time"] = parse_time(time, f"{where} time")
            except ReadError as exc:
                raise ProjectError(
                    f"{where}: time must be a number of seconds or text with a unit (\"60 s\", "
                    f"\"5 min\"), the labelling time of the whole file, or left out (each scan "
                    f"has its own time); got {time!r} ({exc})") from None
        for key in ("time_offset", "usable_from"):
            if r.get(key) is not None:
                r[key] = _time(r[key], f"{where} {key}")
        if "role" in r:
            try:
                r["role"] = check_role(_none(r["role"]), f"{where} role")
            except ValueError as exc:
                raise ProjectError(str(exc)) from exc
        rep = r.get("rep", 1)
        if isinstance(rep, bool) or not isinstance(rep, int) or rep < 1:
            raise ProjectError(f"{where}: rep must be a whole number of 1 or more, got {rep!r}")
        try:
            parsed_runs.append(MzmlRun.from_dict({k: _none(v) if k != "time" else v
                                                  for k, v in r.items()}))
        except (TypeError, ValueError) as exc:
            raise ProjectError(f"{where}: {exc}") from exc
    try:
        parsed_runs = number_replicates(parsed_runs, ["rep" in r for r in runs])
    except ValueError as exc:
        if not stored:  # a record of runs read before replicates were numbered
            raise ProjectError(f"[[input.runs]]: {exc}") from exc
    target = dict(data.get("target", {}))
    _check_keys(target, _TARGET_KEYS, "[input.target]")
    target = {k: _none(v) for k, v in target.items()}
    if "rt_window" in target:
        target["rt_window"] = _window(target["rt_window"], "input.target.rt_window")
    if target.get("parent_mz") is not None:
        target["parent_mz"] = _window(target["parent_mz"], "input.target.parent_mz",
                                      "[low, high] (m/z) or false")
    fragments = tuple(_fragment_settings(b) for b in _items(data.get("fragments")))
    parents = data.get("parents", True)
    if not isinstance(parents, bool):
        raise ProjectError(f"[input] parents = {toml_value(parents)}: expected true or false")
    if not parents and not fragments:
        raise ProjectError("parents = false needs [input.fragments]: there would be no target")
    scans = data.get("scans", {})
    if not isinstance(scans, Mapping):
        raise ProjectError(f"[input] scans = {toml_value(scans)}: expected a table")
    scans = _false_to_none(scans, MzmlConfig)
    scans = _times_in(scans, ("min_time", "peak_search", "peak_smoothing", "rt_search_tolerance"),
                      "input.scans")
    if isinstance(scans.get("windows"), list):
        scans["windows"] = [_window(w, "input.scans.windows") for w in scans["windows"]]
    _check_types(scans, MzmlConfig, "input.scans")
    try:
        scans = MzmlConfig.from_dict(_merge(MzmlConfig().to_dict(), scans, "input.scans"))
    except (TypeError, ValueError) as exc:
        raise ProjectError(f"[input.scans]: {exc}") from exc
    return InputSettings(
        format=fmt, peptides=_path(base, data.get("peptides"), "input.peptides"),
        runs=tuple(parsed_runs), parents=parents, target=target, fragments=fragments,
        scans=scans, record_paths=str(data.get("record_paths", "path")),
        time_scale=_time_scale(data),
        data_root=_path(base, data.get("data_root", "."), "input.data_root"),
        thermo_dir=_path(base, data.get("thermo_dir"), "input.thermo_dir"),
        # a bare program name is looked for on the program path, a path from the project's folder
        msconvert=(None if msconvert is None
                   else msconvert if msconvert == DOCKER or not set(msconvert) & set("/\\")
                   else str(_path(base, msconvert, "input.msconvert"))),
        converted=(_path(base, data.get("converted", CONVERTED_DEFAULT), "input.converted")
                   if fmt == "mzml" else None),
        retention_times=_path(base, data.get("retention_times"), "input.retention_times"),
        rt_elution_windows=_path(base, data.get("rt_elution_windows"),
                                 "input.rt_elution_windows"),
        exclude=_exclude(data),
        **_pooled_candidates(data, base, fmt),
    )


def _output_from(data: Mapping, base: Path) -> OutputSettings:
    if "figures" in data:  # every template before the move wrote figures = false
        if data["figures"] is not False:
            raise ProjectError(f"[output] figures: {FIGURES_MOVED}. Delete the line")
        log.info("[output] figures = false is no longer needed (hxex run draws no figures): "
                 "the line can go")
        data = {k: v for k, v in data.items() if k != "figures"}
    if "overwrite" in data:
        raise ProjectError(f"[output] overwrite = {toml_value(data['overwrite'])}: {OVERWRITE_GONE}"
                           "; delete the line")
    _check_keys(data, {f.name for f in fields(OutputSettings)}, "[output]")
    data = _false_to_none(data, OutputSettings)
    _check_types(data, OutputSettings, "output")
    if isinstance(data.get("tables"), str) and data["tables"].strip().lower() in ("true",
                                                                                  "false"):
        raise ProjectError(f"[output] tables = \"{data['tables']}\": write true or false "
                           f"without quotes (in quotes it names a folder)")

    def where(key, default):
        value = data.get(key, default)
        return value if isinstance(value, bool) else _path(base, value, f"output.{key}")

    out = OutputSettings(
        bundle=_path(base, data.get("bundle"), "output.bundle"),
        keep_previous=bool(data.get("keep_previous", False)),
        keep_spectra=bool(data.get("keep_spectra", True)),
        tables=where("tables", True), notes=str(data.get("notes", "")),
    )
    if (isinstance(out.tables, Path) and out.bundle is not None
            and _same_path(out.tables, out.bundle)):
        raise ProjectError(f"[output] tables = {toml_value(data['tables'])} names the results "
                           "bundle itself: the tables go in a folder of their own (leave tables "
                           "out for one beside the bundle, NAME_tables)")
    return out


def project_from(data: Mapping, base: str | Path = ".", path: Path | None = None, *,
                 analysis_only: bool = False, spectra: str | Path | None = None) -> Project:
    """A :class:`Project` from the parsed TOML ``data``; relative paths are taken relative to
    ``base``. With ``analysis_only`` the ``[input]`` table may be left out when there is an
    ``[analysis]`` one (comparing bundles needs no input): ``input`` is then None. ``spectra``
    (a path from the working directory) takes the place of ``[input] spectra``: the run takes
    the raw spectra stored there."""
    base = Path(base)
    if spectra is not None:
        data = {**data, "input": {**data.get("input", {}),
                                  "spectra": str(Path(spectra).resolve())}}
    tables = ("input", "run", "output", "analysis", "figures", "review")
    _check_keys(data, {"project", "threads", "preset", *tables}, "the project file",
                tables=tables)
    try:
        expansion = expand_preset(data)
    except ValueError as exc:
        raise ProjectError(str(exc)) from None
    data = expansion.data
    if isinstance(data.get("analysis"), list):
        raise ProjectError(
            "[[analysis]]: a project has one [analysis] table (single brackets). To compare "
            "with another reference too, run hxex analyse --reference NAME: each reference "
            "gets a folder of its own (results_analysis_NAME)")
    for key in tables:  # false does not turn a table off: the template's false rule is for settings
        if key in data and not isinstance(data[key], Mapping):
            off = {"analysis": "to run no analysis", "review": "to review nothing",
                   "figures": "for the default figures", "run": "for the default run settings",
                   "output": "for the default output"}.get(key)
            raise ProjectError(f"[{key}] must be a table (a heading with its settings under it)"
                               + (f"; {off}, delete the table" if off else ""))
    if "input" not in data and not (analysis_only and "analysis" in data):
        raise ProjectError("the project file needs an [input] table" + (
            " (or, for hxex analyse only, an [analysis] table)" if analysis_only else
            "; a file with only an [analysis] table is for hxex analyse"))
    data, review_data = _review_moved(data)
    only_analysis = analysis_only and "input" not in data and "analysis" in data
    name = data.get("project", "" if only_analysis else None)
    if not isinstance(name, str) or (not name and not only_analysis) or ":" in name:
        raise ProjectError("project must be a name (non-empty text without ':')"
                           + ("; a file with only an [analysis] table may leave it out"
                              if analysis_only else ""))
    run = run_config_from(data.get("run", {}))
    inp = None
    if "input" in data:
        inp = _input_from(data["input"], base)
    output = _output_from(data.get("output", {}), base)
    figures = _figures_from(data["figures"]) if "figures" in data else None
    if (inp is not None and figures is not None and figures.k is not None
            and figures.k not in run.fit.k_values):
        raise ProjectError(
            f"[figures] k = {figures.k} is a K the run does not try; [run.fit] tries K = "
            f"{', '.join(map(str, run.fit.k_values))}: change k_min or k_max, or choose "
            "another k")
    review = _review_from(review_data, base) if review_data is not None else None
    threads = data.get("threads")
    if threads is not None and (isinstance(threads, bool) or not isinstance(threads, int)
                                or threads < 1):
        raise ProjectError("threads must be a whole number of at least 1")
    analysis = _analysis_from(data["analysis"], base) if "analysis" in data else None
    if analysis is not None and analysis.out and output.bundle is not None and _same_path(
            analysis.out, output.bundle):
        raise ProjectError(f"[analysis] out = {toml_value(str(data['analysis']['out']))} "
                           "names the results bundle itself ([output] bundle): the analysis "
                           "goes in a folder of its own (leave out unset for one beside "
                           "the bundle)")
    return Project(name, inp, run, output, path, threads, analysis, figures, review,
                   expansion)


def _same_path(a, b) -> bool:
    """Whether two paths name one folder (resolved; a folder that does not exist yet too)."""
    try:
        return Path(a).resolve() == Path(b).resolve()
    except OSError:
        return Path(a) == Path(b)


def _review_moved(data: Mapping) -> tuple[Mapping, Mapping | None]:
    """``data`` without ``[[analysis.exclude]]``, and the ``[review]`` table with those rules in
    it: they were the after-fitting rules before ``[review]`` held them (owner, 2026-10-20)."""
    review = data.get("review")
    if review is not None and not isinstance(review, Mapping):
        raise ProjectError("[review] must be a table")
    analysis = data.get("analysis")
    if not isinstance(analysis, Mapping) or "exclude" not in analysis:
        return data, review
    if review is not None and "exclude" in review:
        raise ProjectError("[[analysis.exclude]] and [[review.exclude]]: the rules are "
                           "[[review.exclude]] now; move the [[analysis.exclude]] ones there")
    log.warning("[[analysis.exclude]] is called [[review.exclude]] now (the decisions made "
                "after looking at the results have a [review] table of their own); the old "
                "name still works: rename it to stop this message")
    data = {**data, "analysis": {k: v for k, v in analysis.items() if k != "exclude"}}
    return data, {**(review or {}), "exclude": analysis["exclude"]}


def _review_from(data: Mapping, base: Path):
    """The :class:`hxex.review_table.ReviewSettings` of the ``[review]`` table (its ``table``
    taken relative to ``base``)."""
    from .exclusions import read_exclusions
    from .review_table import ReviewSettings

    _check_keys(data, {"table", "exclude"}, "[review]")
    table = data.get("table")
    if table is not None and table is not False and not isinstance(table, str):
        raise ProjectError("[review] table must be the review table's file name (text)")
    if isinstance(table, str) and not table.strip():
        raise ProjectError("[review] table = \"\": give the review table's file name "
                           "(user_review_table.csv), or leave the setting out")
    try:
        rules = read_exclusions(data.get("exclude"), "review.exclude")
    except ValueError as exc:
        raise ProjectError(str(exc)) from None
    path = _path(base, table, "review.table")
    return ReviewSettings(table=None if path is None else str(path), exclude=rules)


def _figures_from(data) -> Any:
    """The :class:`hxex.report.PlotConfig` of the ``[figures]`` table."""
    from .report.figures import PlotConfig

    if not isinstance(data, Mapping):
        raise ProjectError("[figures] must be a table")
    values = _false_to_none(data, PlotConfig)
    _check_types(values, PlotConfig, "figures")
    try:
        return PlotConfig.from_dict(_merge(PlotConfig().to_dict(), values, "figures"))
    except (TypeError, ValueError) as exc:
        raise ProjectError(f"[figures]: {exc}") from exc


ANALYSIS_KEYS = ("reference", "samples", "times", "exclude_times", "ks", "residue_level", "fasta",
                 "coverage_times", "redundancy", "weight_exponent", "filters", "choice", "alpha",
                 "regions", "sites",
                 "exclude_flagged", "format", "page_size", "out", "runs", "overlay",
                 "overlay_two_only", "peptide_match", "head_to_head", "populations",
                 "borderline_evidence", "modified_peptides",
                 "controls", "merge", "colours",
                 "fragments", "protection", "labelling", "summary", "groups",
                 "shared_sequences")
# removed (owner, 2026-10-19; docs/HISTORY.md item 106): refused with the reason
_REMOVED_ANALYSIS_KEYS = ("protection_residues", "protection_r1", "protection_max_se")


def _analysis_from(data: Mapping, base: Path):
    """The :class:`hxex.analysis.AnalysisConfig` of an ``[analysis]`` table (relative paths from
    ``base``)."""
    from .analysis import AnalysisConfig

    removed = [k for k in _REMOVED_ANALYSIS_KEYS if k in data]
    if removed:
        raise ProjectError(
            f"[analysis] {', '.join(removed)}: residue-level protection factors from peptides "
            "were removed, because the factors that overlapping peptides give for single "
            "residues are unreliable. Peptide-level protection factors stay (protection = "
            "true); residue-level rates and protection factors come from fragment ladders "
            "([analysis.fragments], ladder_residues.csv). Delete the setting")
    _check_keys(data, ANALYSIS_KEYS, "[analysis]")
    data = _times_in(data, ("times", "exclude_times"), "analysis")
    if isinstance(data.get("coverage_times"), list):
        data = _times_in(data, ("coverage_times",), "analysis")
    if isinstance(data.get("controls"), Mapping):
        _refuse_control_times(data["controls"], "[analysis.controls]",
                              "the controls are the spectra with a role; undeut_at and "
                              "fulldeut_at make the spectra at a time serve as a control as "
                              "well")
        data = {**data, "controls": _times_in(data["controls"], ("undeut_at", "fulldeut_at"),
                                              "analysis.controls")}
    if isinstance(data.get("fragments"), Mapping):
        data = {**data, "fragments": _times_in(data["fragments"], ("min_time",),
                                               "analysis.fragments")}
    values = _false_to_none({k: v for k, v in data.items()
                             if k not in ("regions", "sites", "groups")}, AnalysisConfig)
    if values.get("labelling") is False:  # typed Any: the helper cannot tell
        values["labelling"] = None
    _check_conditions(values.get("labelling"), "[analysis.labelling]")
    if isinstance(values.get("fragments"), Mapping):
        _check_conditions(values["fragments"].get("exchange"), "[analysis.fragments.exchange]")
    if isinstance(values.get("controls"), Mapping):  # changes to [run.controls]: its false rule
        from .controls import ControlConfig

        values["controls"] = _false_to_none(values["controls"], ControlConfig)
    if isinstance(values.get("filters"), Mapping):
        from .analysis import SpeciesFilters

        _check_keys(values["filters"], {f.name for f in fields(SpeciesFilters)}
                    - set(SpeciesFilters.NOT_SETTINGS),
                    "[analysis.filters]")
    if values.get("choice") is None:
        values.pop("choice", None)  # false, or unset: the defaults of the populations rule
    elif isinstance(values["choice"], Mapping):
        from .analysis.populations import ChoiceConfig

        _check_keys(values["choice"], {f.name for f in fields(ChoiceConfig)},
                    "[analysis.choice]")
    _check_types(values, AnalysisConfig, "analysis")
    fasta = values.get("fasta")
    if isinstance(fasta, str):
        values["fasta"] = str(_path(base, fasta, "analysis.fasta"))
    elif isinstance(fasta, Mapping):  # per sample, or per run then sample
        values["fasta"] = {
            str(k): ({str(s): str(_path(base, w, f"analysis.fasta.{k}.{s}"))
                      for s, w in v.items()} if isinstance(v, Mapping)
                     else str(_path(base, v, f"analysis.fasta.{k}")))
            for k, v in fasta.items()}
    if "out" in values:
        values["out"] = str(_path(base, values["out"], "analysis.out"))
    if values.get("runs") is not None:
        if not isinstance(values["runs"], Mapping):
            raise ProjectError("[analysis.runs] must be a table of run name = bundle")
        values["runs"] = {str(k): str(_path(base, v, f"analysis.runs.{k}"))
                          for k, v in values["runs"].items()}
    values["annotations"] = {"regions": _annotation_items(data.get("regions"), "regions"),
                             "sites": _annotation_items(data.get("sites"), "sites")}
    if _none(data.get("groups")) is not None:
        values["groups"] = _groups_from(data["groups"])
    try:
        if isinstance(values.get("filters"), Mapping):
            from .analysis import SpeciesFilters

            values["filters"] = {**SpeciesFilters().__dict__, **values["filters"]}
        if "choice" in values:
            from .analysis.settings import choice_defaults

            # the keys not given take the defaults of the populations rule
            defaults = choice_defaults(values.get("populations", "best_set")).to_dict()
            values["choice"] = {**defaults, **values["choice"]}
        return AnalysisConfig.from_dict(values)
    except (TypeError, ValueError, AttributeError) as exc:
        raise ProjectError(f"[analysis]: {exc}") from exc


_CONDITION_KEYS = ("ph_read", "temperature", "d2o_fraction", "reference", "factors",
                   "initial_fraction")


def _check_conditions(data, where: str) -> None:
    """A table of exchange conditions (one set, or one per sample or run) whose keys are
    neither conditions nor tables is a mistyped condition, named with the closest one."""
    if not isinstance(data, Mapping) or "ph_read" in data:
        return
    for key, value in data.items():
        if not isinstance(value, Mapping) and key not in _CONDITION_KEYS:
            raise ProjectError(f"{where} {key} = {toml_value(value)}: unknown key {key}"
                               f"{_did_you_mean(key, _CONDITION_KEYS)}; the conditions are "
                               "ph_read, temperature and d2o_fraction (one table, or one per "
                               "sample)")


def _annotation_items(value, what: str, table: str = "analysis") -> list:
    """The items of ``[[analysis.regions]]`` or ``[[analysis.sites]]`` (false: none), or of a
    group's (``table`` = ``"analysis.groups.NAME"``), each with the keys and value forms of
    :class:`hxex.analysis.Region` or ``Site``."""
    from .analysis.compare import Region, Site

    cls, needed = (Region, ("name", "start", "end")) if what == "regions" else (Site,
                                                                                 ("residue",))
    items = _items(_none(value))
    if not isinstance(items, list):
        raise ProjectError(f"[[{table}.{what}]] must be tables (one per item), or false")
    for n, item in enumerate(items, start=1):
        where = f"[[{table}.{what}]] #{n}"
        if not isinstance(item, Mapping):
            raise ProjectError(f"{where} must be a table")
        _check_keys(item, {f.name for f in fields(cls)}, where)
        missing = [k for k in needed if k not in item]
        if missing:
            raise ProjectError(f"{where} needs {', '.join(missing)}")
        _check_types(item, cls, f"{table}.{what}")
    return list(items)


GROUP_KEYS = ("reference", "samples", "regions", "sites")  # of [analysis.groups.NAME]


def _groups_from(data) -> dict[str, dict]:
    """``[analysis.groups]``: one table per group (name -> its reference, samples, and its own
    regions and sites), checked; the values for :class:`hxex.analysis.AnalysisGroup`. A kind
    of annotation the group does not give is None (the group takes the shared ones); given as
    false, it has none."""
    if not isinstance(data, Mapping) or not data:
        raise ProjectError("[analysis.groups] holds one table per group: "
                           "[analysis.groups.NAME] with reference and samples")
    out = {}
    for name, item in data.items():
        where = f"[analysis.groups.{name}]"
        if not isinstance(item, Mapping):
            raise ProjectError(f"{where} must be a table (reference, samples, and the group's "
                               "own regions and sites)")
        _check_keys(item, GROUP_KEYS, where)
        missing = [k for k in ("reference", "samples") if k not in item]
        if missing:
            raise ProjectError(f"{where} needs {' and '.join(missing)}")
        if not isinstance(item["reference"], str):
            raise ProjectError(f"{where} reference = {toml_value(item['reference'])}: the "
                               "name of one of the group's samples, in quotes")
        samples = item["samples"]
        texts = samples.values() if isinstance(samples, Mapping) else samples
        if not isinstance(samples, (Mapping, list)) or not all(isinstance(v, str)
                                                                for v in texts):
            raise ProjectError(f"{where} samples: a list of sample names "
                               '(["B_alone", "B_in_AB"]), or a table of label = sample '
                               '({ alone = "B_alone", "A+B" = "B_in_AB" })')
        out[str(name)] = {
            "reference": item["reference"], "samples": samples,
            **{kind: _annotation_items(item[kind], kind, f"analysis.groups.{name}")
               for kind in ("regions", "sites") if kind in item}}
    return out


# the tables that hold a list of items (``[[name]]``; a single ``[name]`` is read as one item)
LIST_TABLES = ("input.runs", "input.fragments", "input.exclude", "analysis.regions",
               "analysis.sites", "analysis.exclude", "review.exclude", "run.registry.residues")


def _toml_hint(text: str, exc: Exception) -> str:
    """A hint for the commonest mistakes in a project file: a Windows path with backslashes
    between double quotes, where a backslash starts an escape ("C:\\Users" is an error), and
    a heading in single brackets written twice (several items of a list need double
    brackets; any other table's settings go under one heading)."""
    found = re.search(r"at line (\d+)", str(exc))
    lines = text.splitlines()
    if found is None or not 0 < int(found[1]) <= len(lines):
        return ""
    number = int(found[1])
    line = lines[number - 1]
    twice = re.search(r"Cannot declare \(([^)]*)\) twice", str(exc))
    if twice:
        name = ".".join(p for part in twice[1].split(",") if (p := part.strip(" '\"")))
        if name in LIST_TABLES:
            return (f"; a heading in single brackets, [{name}], may appear only once: for "
                    f"several items, write each under [[{name}]], with double brackets")
        return f"; [{name}] may appear only once: put all its settings under one heading"
    if "Cannot overwrite a value" in str(exc):
        key = re.match(r"\s*([\w.\"']+)\s*=", line)
        return (f"; the setting {key[1] if key else ''} at line {number} appears twice in its "
                "table: delete one of the two lines")
    if re.search(r'"[^"]*\\[^"]*"', line):
        return ("; a backslash between double quotes starts an escape: write the path with "
                "forward slashes (\"C:/Users/me/data\") or between single quotes "
                "('C:\\Users\\me\\data')")
    unquoted = re.match(r"\s*([\w.]+)\s*=\s*([A-Za-z_][\w./\\:-]*)\s*(#.*)?$", line)
    if unquoted and "Invalid value" in str(exc) and unquoted[2] not in ("true", "false",
                                                                         "inf", "nan"):
        return (f"; a value with letters or / needs quotes: {unquoted[1]} = "
                f"\"{unquoted[2]}\" (line {number})")
    return ""


# the messages of an unknown key: (table, keys), the table "" for the top of the file
_UNKNOWN_KEYS = (
    re.compile(r"unknown key\(s\) in (?:\[([^\]]+)\]|(the project file)): ([\w, ]+?)"
               r"(?: \(did you mean|$)"),
    re.compile(r"^\[([^\]]+)\]: unknown [a-z ]+ setting\(s\): ([\w, ]+)$"),
    re.compile(r"^\[([^\]]+)\] \w+ = .*: unknown key (\w+)"),
)
_LIVE_HEADING = re.compile(r"^\s*\[+\s*([^\]\s]+)\s*\]+")
_OFF_HEADING = re.compile(r"^\s*#\s*\[+\s*([A-Za-z0-9_.\"-]+)\s*\]+")


def _unknown_key_hint(text: str, message: str) -> str:
    """Where an unknown key of ``message`` is in the file ``text``: its line, and, when a
    heading still switched off (``# [name]``) stands between it and the live heading it was
    read under, that this is why (the template's tables are commented out, and a setting
    switched on without its heading lands in the table above; audit 2026-11-01, Part 2 B1).
    Empty when the key cannot be found."""
    for pattern in _UNKNOWN_KEYS:
        found = pattern.search(message)
        if found:
            groups = [g for g in found.groups()]
            break
    else:
        return ""
    if len(groups) == 3:  # the first form: [table] or the project file
        table = "" if groups[1] else groups[0]
        keys = groups[2]
    else:
        table, keys = groups
    keys = [k.strip() for k in keys.split(",") if k.strip()]
    lines = text.splitlines()
    parts = []
    for key in keys:
        current, heading_at = "", 0  # the live table and its heading's line (0: none)
        setting = re.compile(rf"^\s*{re.escape(key)}\s*=")
        for number, line in enumerate(lines, start=1):
            live = _LIVE_HEADING.match(line)
            if live:
                current, heading_at = live[1], number
                continue
            inside = current == table or (table and current.startswith(table + "."))
            if not (setting.match(line) and inside):
                continue
            off = next(((m, _OFF_HEADING.match(lines[m - 1])[1])
                        for m in range(number - 1, heading_at, -1)
                        if _OFF_HEADING.match(lines[m - 1])), None)
            under = (f"under [{current}]" if current
                     else "at the top of the file (outside any table)")
            if off is None:
                parts.append(f"`{key}` is on line {number}, {under}")
            else:
                parts.append(f"`{key}` on line {number} was read {under} because the heading "
                             f"above it, `# [{off[1]}]` on line {off[0]}, is still switched "
                             f"off: delete its `# ` too, or put the `# ` back in front of line "
                             f"{number}")
            break
    return ("; " if message.rstrip().endswith(")") else ". ") + "; ".join(parts) if parts else ""


def load_project(path: str | Path, *, analysis_only: bool = False,
                 spectra: str | Path | None = None) -> Project:
    """Read and check a project file (``analysis_only``: one that may have only an
    ``[analysis]`` table, for :func:`hxex.report.write_analysis`; ``spectra``: stored raw
    spectra in place of the input, :func:`project_from`)."""
    path = Path(path)
    if not path.exists():
        if path.suffix == ".toml" and not path.is_absolute() and path.parent == Path():
            raise ProjectError(f"no {path.name} in {Path.cwd()}: open the terminal in the "
                               "project folder, or run hxex init to write one")
        raise ProjectError(f"no such project file: {path}")
    try:
        text = path.read_text(encoding="utf-8-sig")  # a byte-order mark is not TOML
    except UnicodeDecodeError as exc:
        raise ProjectError(f"{path} is not UTF-8 text (byte {exc.object[exc.start]:#x} at "
                           f"offset {exc.start}): save it as UTF-8 (in Notepad, Save as, "
                           "Encoding UTF-8)") from exc
    except OSError as exc:
        raise ProjectError(f"cannot read {path}: {exc}") from exc
    try:
        data = tomllib.loads(text)
    except tomllib.TOMLDecodeError as exc:
        wrong_kind = ("" if path.suffix == ".toml" else
                      f"hxex needs the project file (hxex.toml, written by hxex init); "
                      f"{path.name} is not one: ")
        raise ProjectError(f"{wrong_kind}{path}: not valid TOML ({exc})"
                           f"{_toml_hint(text, exc)}") from exc
    try:
        return project_from(data, path.resolve().parent, path, analysis_only=analysis_only,
                            spectra=spectra)
    except ProjectError as exc:
        hint = _unknown_key_hint(text, str(exc))
        if not hint:
            raise
        raise ProjectError(f"{exc}{hint}") from exc


# --- reading the input --------------------------------------------------------------------------

def scan_peptides(project: Project):
    """The peptide table of an mzML or Thermo project, checked against its runs: a row's
    ``sample`` (empty: every run) must be the sample of a run, and a peptide (with its charge and
    modification) may be listed once per sample, or once with an empty sample. A row may also
    name one ``run`` (the file name of an ``[[input.runs]]`` path): it is read from that run
    only, and once per run; a run with a row of its own does not read the peptide's general row
    (the general row's entry gets ``not_runs``), so a run's row overrides it (its own
    ``rt_start``, ``rt_end``, say)."""
    from .io.entries import SCAN_REQUIRED, read_peptide_table
    from .io.mzml import run_name

    inp = project.input
    entries = read_peptide_table(inp.peptides, required=SCAN_REQUIRED)
    samples = sorted({r.sample for r in inp.runs})
    run_samples = {run_name(r): r.sample for r in inp.runs}
    seen: dict[tuple, list[str]] = {}
    own: dict[tuple, set[str]] = {}  # peptide key -> the runs with a row of their own
    for line, entry in enumerate(entries, start=2):
        name = f"{inp.peptides} line {line}: {entry.peptide} (charge {entry.charge})"
        if entry.sample and entry.sample not in samples:
            raise ProjectError(f"{name}: sample {entry.sample!r} is not the sample of any "
                               f"[[input.runs]] ({', '.join(samples)}); a peptide is read from "
                               "the runs of its sample, or from every run when its sample is "
                               "empty")
        key = (entry.peptide, entry.start_seq, entry.end_seq, entry.charge, entry.modification)
        run = str(dict(entry.extra).get("run", "") or "").strip()
        if run:
            if run not in run_samples:
                raise ProjectError(f"{name}: run {run!r} is not the file of any [[input.runs]]; "
                                   "the run column names a run by its file name")
            if entry.sample and run_samples[run] != entry.sample:
                raise ProjectError(f"{name}: run {run!r} is a run of sample "
                                   f"{run_samples[run]!r}, not {entry.sample!r}")
            if run in own.setdefault(key, set()):
                raise ProjectError(f"{name}: listed again for run {run!r}; list a peptide once "
                                   "per run")
            own[key].add(run)
            continue
        before = seen.setdefault(key, [])
        if entry.sample in before or (before and "" in (entry.sample, *before)):
            raise ProjectError(f"{name}: listed again for "
                               f"{'every run' if not entry.sample else 'sample ' + entry.sample}"
                               "; list a peptide once per sample (or once with an empty "
                               "sample for every run)")
        before.append(entry.sample)
    problems = fragment_parent_problems(project, entries)
    if problems:
        raise ProjectError("; ".join(problems))
    if own:  # the general rows step aside for the runs that have their own
        entries = [e if str(dict(e.extra).get("run", "") or "").strip() or not own.get(
            (e.peptide, e.start_seq, e.end_seq, e.charge, e.modification)) else
            replace(e, extra=tuple(dict(e.extra, not_runs=";".join(sorted(own[(
                e.peptide, e.start_seq, e.end_seq, e.charge, e.modification)]))).items()))
            for e in entries]
    return entries


def elution_window_problems(project: Project) -> list[str]:
    """What is wrong with the project's ``[input] rt_elution_windows`` table (none without
    one): a missing file, a row the reader refuses, or a row that names no run of the project, a
    run without a time, or a peptide or an ion not read from that file (the ion as the spectrum
    ids name it, :func:`hxex.io.mzml.target_label`; the peptide as
    :func:`hxex.io.elution_windows.peptide_label` names it). No data file is opened."""
    from .io import ReadError
    from .io.elution_windows import peptide_label, read_elution_windows
    from .io.mzml import run_name, target_applies, target_label

    inp = project.input
    path = None if inp is None else inp.rt_elution_windows
    if path is None:
        return []
    if not Path(path).is_file():
        return [f"input.rt_elution_windows {path}: no such file"]
    try:
        rows = read_elution_windows(path)
    except ReadError as exc:
        return [str(exc)]
    try:
        targets = scan_targets(project)
    except (ProjectError, ReadError, ValueError, OSError):
        targets = None  # the peptide table's own problems are reported for it
    runs = {(r.sample, run_name(r)): r for r in inp.runs}
    # (sample, file, peptide, ion) of every ion read, with "" for the peptide (an ion row
    # naming no peptide) and for the ion (a peptide row)
    read = set()
    for r in inp.runs if targets is not None else ():
        if not r.fixed:
            continue
        for t in targets:
            if target_applies(t, r):
                ion, pep = target_label(t), peptide_label(t.entry)
                read.update({(r.sample, run_name(r), pep, ion), (r.sample, run_name(r), "", ion),
                             (r.sample, run_name(r), pep, "")})
    problems = []
    for w in rows:
        run = runs.get((w.sample, w.file))
        if run is None:
            problems.append(f"{path}: {w.file} of sample {w.sample} is not a run of the project "
                            "(the sample and the file name as in [[input.runs]])")
        elif not run.fixed:
            problems.append(f"{path}: {w.file} has no time (a kinetics run): its scans are not "
                            "chosen by a retention window")
        elif targets is not None and w.key not in read:
            how = ("its range and sequence, as the spectrum ids begin" if w.is_peptide else
                   "the ion as the spectrum ids name it" + (
                       ", of the peptide as its range and sequence" if w.peptide else ""))
            problems.append(f"{path}: {w.name} is not read from {w.file} ({how})")
    return problems


def fragment_parent_problems(project: Project, entries) -> list[str]:
    """With ``[[input.fragments]]``: one problem per peptide of the table whose
    ``modification`` its fragments cannot take (:func:`hxex.fragments.passable_to_fragments`),
    the last followed by why and what to do; none without fragments. A row is both the peptide
    and the parent of its fragments, so the refusal covers its MS1 spectra too."""
    from .fragments import passable_to_fragments

    inp = project.input
    if not inp.fragments:
        return []
    problems = [f"{inp.peptides} line {line}: {e.peptide} (charge {e.charge}) has "
                f"modification {e.modification!r}"
                for line, e in enumerate(entries, start=2)
                if not passable_to_fragments(e.modification)]
    if problems:
        problems[-1] += (
            "\n  a project with [[input.fragments]] cannot read peptides with a modification "
            "(composition, Hex, undeut_mz or an ion type), at MS1 either: its fragments cannot "
            "take it. Write modified residues into the sequence as modX labels, or use two "
            "projects: one without [[input.fragments]] for the MS1 spectra with the "
            "modification, and one with [[input.fragments]] and parents = false, listing the "
            "peptide without it, for the fragments")
    return problems


def scan_targets(project: Project) -> list[MzmlTarget]:
    """The targets of an mzML or Thermo project: each peptide of the table (if ``parents``),
    and its fragments (one set per ``[input.fragments]`` table), each read from the runs of its
    sample (every run when the table gives none; :func:`scan_peptides`), the fragments from the
    runs their parent's row is read from (its ``run``, ``not_runs``). A peptide's ``rt_start``
    and ``rt_end`` columns set the retention window of its targets, in place of
    ``rt_window``."""
    from .fragments import fragment_targets
    from .spectra import entry_rt, entry_rt_window

    inp = project.input
    targets = []
    entries = scan_peptides(project)
    precursors = _row_precursors(project, entries)
    for line, entry in enumerate(entries, start=2):
        if (inp.scans.find_peak and inp.parents and entry_rt_window(entry) is None
                and not math.isfinite(entry_rt(entry))):
            raise ProjectError(f"{inp.peptides} line {line}: {entry.peptide} (charge "
                               f"{entry.charge}): [input.scans] find_peak needs each peptide's "
                               "rt (minutes) to look near, or its own rt_start, rt_end")
        # the peptide's own retention window (rt_start, rt_end) overrides the project's
        window = entry_rt_window(entry)
        if inp.parents:
            target = inp.target if window is None else {**inp.target, "rt_window": window}
            targets.append(MzmlTarget(entry, **target))
        # the fragments are read from the runs their parent's row is read from
        runs_of = {k: v for k, v in entry.extra.items() if k in ("run", "not_runs") and v}
        for f in inp.fragments:
            made = fragment_targets(
                entry, f.ions, ms_level=f.ms_level, activation=f.activation,
                preactivation=f.preactivation, parent_mz=f.parent_mz,
                precursor_mz=f.precursor_mz, precursor_charge=f.precursor_charge,
                filter_contains=f.filter_contains, filter_excludes=f.filter_excludes,
                rt_window=f.rt_window if window is None else window,
                limit_charge=f.limit_charge, label=f.label,
                picker=project.run.picker, registry=project.run.registry,
                parent_precursor=precursors[line - 2],
            )
            targets += [replace(t, entry=replace(t.entry, extra={**t.entry.extra, **runs_of}))
                        for t in made] if runs_of else made
    if not targets:
        raise ProjectError(f"{inp.peptides}: no peptides")
    return targets


def entry_precursor_mz(entry) -> float | None:
    """The m/z a peptide table row's ``precursor_mz`` column gives: the m/z its MS2 and higher
    scans isolated it at (a targeted method's isolation m/z, as the scan headers record it);
    None when the column is absent or empty. A value that is not a positive number is an
    error."""
    value = str(dict(entry.extra).get("precursor_mz", "") or "").strip()
    if not value:
        return None
    try:
        mz = float(value)
    except ValueError:
        mz = float("nan")
    if not 0 < mz < float("inf"):
        raise ValueError(f"precursor_mz {value!r} of {entry.sample} {entry.peptide} "
                         f"{entry.charge}+: not an m/z")
    return mz


def _row_precursors(project: Project, entries) -> list[float | None]:
    """Each peptide table row's ``precursor_mz`` (None for an empty cell or no such column).
    Refused: a value that is no m/z, and the column together with ``[[input.fragments]]
    precursor_mz`` (one value for every row): give one or the other."""
    inp = project.input
    out = []
    for line, entry in enumerate(entries, start=2):
        try:
            out.append(entry_precursor_mz(entry))
        except ValueError as exc:
            raise ProjectError(f"{inp.peptides} line {line}: {exc}") from None
    if any(v is not None for v in out):
        both = [f.label or f"table {i + 1}" for i, f in enumerate(inp.fragments)
                if f.precursor_mz is not None]
        if both:
            raise ProjectError(
                f"{inp.peptides} has a precursor_mz column and [[input.fragments]] "
                f"{', '.join(both)} sets precursor_mz: give the precursor in one place, the "
                "column (each row's own) or the fragments table (one m/z for every row)")
    return out


def shared_precursors(project: Project) -> list[str]:
    """Pairs of peptide table rows (different ions) whose ``precursor_mz`` values lie within
    ``[input.scans] precursor_mz_tol`` of each other and that can be read from the same scans
    (their samples, runs and retention windows overlap): co-isolated, so their fragments are
    read from the same scans. One text per pair; empty without the column. No data file is
    opened."""
    from .spectra import entry_rt_window

    inp = project.input
    if inp is None or inp.format in FOLDER_FORMATS or inp.spectra is not None:
        return []
    entries = scan_peptides(project)
    tol = inp.scans.precursor_mz_tol
    rows = []
    for line, e in enumerate(entries, start=2):
        mz = entry_precursor_mz(e)
        if mz is not None:
            run = str(dict(e.extra).get("run", "") or "").strip()
            rows.append((line, e, mz, run, entry_rt_window(e)))
    out = []
    for i, (la, a, ma, ra, wa) in enumerate(rows):
        for lb, b, mb, rb, wb in rows[i + 1:]:
            if abs(ma - mb) > tol:
                continue
            if (a.peptide, a.modification, a.charge) == (b.peptide, b.modification, b.charge):
                continue  # one ion listed per sample or per run
            if a.sample and b.sample and a.sample != b.sample:
                continue
            if ra and rb and ra != rb:
                continue
            if wa is not None and wb is not None and (wa[1] < wb[0] or wb[1] < wa[0]):
                continue
            out.append(f"{inp.peptides} lines {la} and {lb}: {a.peptide_range} {a.peptide} "
                       f"{a.charge}+ and {b.peptide_range} {b.peptide} {b.charge}+ give one "
                       f"precursor_mz ({ma:.4f}, {mb:.4f}): their fragments are read from the "
                       "same scans (co-isolated)")
    return out


# the formats a pool's candidates ([input] pooled_fasta) may be given with: a pooled folder, the
# scan files behind one, or spectra stored from either
POOLED_FORMATS = ("pooled", "mzml", "thermo", "stored")


def _pooled_candidates(data: Mapping, base: Path, fmt: str) -> dict:
    """``pooled_fasta`` and ``pooled_classes`` of ``[input]``: for pooled data, read from a
    pooled folder or from scan files (mzML, Thermo raw: the instrument files behind a pooled
    export; owner, 2026-11-10), or stored from such a read; classes need the FASTA they are
    found in."""
    given = [k for k in ("pooled_fasta", "pooled_classes") if _none(data.get(k)) is not None]
    if not given:
        return {}
    if fmt not in POOLED_FORMATS:
        raise ProjectError(f"input key(s) {', '.join(given)} are for pooled data (formats "
                           f"{', '.join(POOLED_FORMATS)}), not {fmt}")
    fasta = _path(base, _none(data.get("pooled_fasta")), "input.pooled_fasta")
    given_classes = _none(data.get("pooled_classes"))
    if isinstance(given_classes, Mapping):  # each class's record ids, named
        classes = {str(name): _strings(ids, f"input.pooled_classes.{name}") or ()
                   for name, ids in given_classes.items()}
    else:  # class names, each the text found in its records' ids
        classes = _strings(given_classes, "input.pooled_classes")
    if classes is not None and fasta is None:
        raise ProjectError("input.pooled_classes needs input.pooled_fasta (the classes are "
                           "made of its records)")
    return {"pooled_fasta": fasta, "pooled_classes": classes}


def _pooled_needs_sample(base, data_dir) -> None:
    """``input.sample`` is needed for a pooled folder of peptide folders (the label of its one
    sample), not for a folder of state folders (each named by its folder). Decided from the
    folder when it can be read; a folder that cannot is left to the read to report."""
    from .io import ReadError
    from .io.pooled import pooled_layout

    try:
        folder = _path(base, data_dir, "input.data_dir")
        layout = pooled_layout(folder) if folder is not None and folder.is_dir() else None
    except (ReadError, OSError):
        layout = None
    if layout == "peptides":
        raise ProjectError("input.sample is needed for pooled when data_dir holds peptide "
                           "folders (the label of every spectrum's sample; the template shows "
                           "sample = \"pool\"); a data_dir of state folders names each sample "
                           "by its folder")


def folder_entries(project: Project, *, warn: bool = True):
    """The entries of a folder-format project: those of the peptide table when it names one
    (pyHXExpress's metadf: file, sample, peptide, ...), else those found in ``data_dir`` by file
    name. ``warn`` False: the scan's warnings (folders and FASTA files that do not pair up, a
    mutant's substitutions, folders skipped) are not logged, for the scans that only compare
    what a read depends on (:func:`hxex.stored_read.read_plan`): one command says them once."""
    from .io import read_peptide_table, scan

    inp = project.input
    if inp.peptides is not None:
        entries = read_peptide_table(inp.peptides, warn=warn)
        if inp.format == "pooled" and inp.data_dir is not None:
            from .io.pooled import nest_table_entries
            entries = nest_table_entries(entries, inp.data_dir)
        return entries
    return scan(inp.data_dir, inp.format, samples=inp.samples,
                peptide_ranges=inp.peptide_ranges, peptide_region=inp.peptide_region,
                sample=inp.sample,
                registry=project.run.registry, warn=warn)



def data_samples(project: Project) -> list[str]:
    """Every sample the project's data hold, whatever ``[input] samples`` says, without reading
    any spectra: SpecExport, the state folders with their FASTA beside them (as the reader pairs
    them); HX-Express and pooled, the samples of the folder (or peptide table) read as the run
    reads it, its warnings silenced; mzML and Thermo, the ``sample`` of each ``[[input.runs]]``
    entry, in the file's order. None found (no data folder yet, one that does not read): an
    empty list. For ``hxex check``'s message about a sample that is not there, and the window's
    list of samples to choose from before there are results."""
    import dataclasses

    inp = project.input
    if inp is None:
        return []
    if inp.format in SCAN_FORMATS:
        return list(dict.fromkeys(r.sample for r in inp.runs if r.sample))
    if inp.data_dir is None or not inp.data_dir.is_dir():
        return []
    if inp.format == "specexport":
        from .io.specexport import _fasta_files

        dirs = {p.name for p in inp.data_dir.iterdir() if p.is_dir()}
        return sorted({p.stem for p in _fasta_files(inp.data_dir)} & dirs)
    whole = dataclasses.replace(project, input=dataclasses.replace(inp, samples=None))
    hxex_log = logging.getLogger("hxex")
    level = hxex_log.level
    hxex_log.setLevel(logging.CRITICAL)
    try:
        found = folder_entries(whole)
    except Exception:  # noqa: BLE001 - only a list of names to offer
        return []
    finally:
        hxex_log.setLevel(level)
    return sorted({e.sample for e in found if e.sample})

def _is_spectra_file(path: Path) -> bool:
    return path.is_file() and path.suffix.lower() == ".parquet"


def stored_spectra_source(path: str | Path) -> dict | None:
    """The read record of the raw spectra stored in ``path`` (a bundle, as a directory or
    ``.zip``, or a spectra file of :func:`hxex.io.save_spectra`), without reading the
    spectra; None when they have none. A bundle without raw spectra is an error."""
    from .io import BundleError, ReadError, open_bundle, spectra_info
    from .io.spectra_file import read_source

    path = Path(path)
    if not path.exists():
        raise ProjectError(f"input.spectra: {path} does not exist")
    try:
        if _is_spectra_file(path):
            return read_source(spectra_info(path), path)
        with open_bundle(path) as b:
            if not b.has("spectra"):
                raise ProjectError(f"input.spectra: the bundle {path} holds no raw spectra "
                                   "(it was written with keep_spectra = false)")
            return b.spectra_source()
    except (BundleError, ReadError) as exc:
        raise ProjectError(f"input.spectra: {exc}") from exc


def load_stored_spectra(path: str | Path) -> SpectrumSet:
    """The raw spectra stored in ``path`` (see :func:`stored_spectra_source`), with their read
    record, to which ``stored_in`` (the path they were taken from) is added."""
    from .io import BundleError, load_spectra, open_bundle

    path = Path(path)
    stored_spectra_source(path)  # exists and holds spectra
    try:
        if _is_spectra_file(path):
            spectra = load_spectra(path)
        else:
            with open_bundle(path) as b:
                spectra = b.spectra()
    except BundleError as exc:
        raise ProjectError(f"input.spectra: {exc}") from exc
    return replace(spectra, source={**(spectra.source or {}), "stored_in": str(path)})


def project_with_spectra(project: Project, path: str | Path) -> Project:
    """``project`` taking the raw spectra stored in ``path`` (as ``[input] spectra``; a
    relative path is taken from the working directory). The project is read again from its
    file, so the format, the control times and everything that follows from them are those of
    the stored spectra (:func:`load_project` with ``spectra``)."""
    if project.path is None:
        raise ProjectError("the project was not read from a file: give spectra in [input]")
    return load_project(project.path, spectra=path)


_READ_STAGE = ("format", "data_dir", "samples", "peptide_ranges", "peptide_region", "sample",
               "peptides",
               "runs", "parents", "target", "fragments", "scans", "data_root", "thermo_dir")


def read_input(
    project: Project,
    *,
    progress: ProgressHook | None = None,
    cancel: CancelHook | None = None,
    again: tuple | None = None,
    entries: list | None = None,
) -> SpectrumSet:
    """The raw spectra the project's ``[input]`` names (recorded, so the read can be
    repeated), with the retention times of ``retention_times`` when it names a table.
    ``entries`` (folder formats): the project's :func:`folder_entries`, when the command has
    them already (its warnings said once); else they are found here, once for the read and its
    plan.
    ``again`` (scan formats: stored spectra of this read and the names of the files to read
    again, :func:`hxex.stored_read.stored_or_again`): only those files are read. With
    ``spectra`` they are the spectra stored by an earlier run (:func:`load_stored_spectra`):
    the read is skipped, and the settings of the read itself (files, targets, scans) stay in
    the project file as the description of the data. The read record
    (``source``) carries ``time_scale``, so the results know whether the times are real."""
    inp = project.input
    if inp.spectra is not None:
        default = InputSettings(inp.format)
        base = project.path.resolve().parent if project.path is not None else Path.cwd()
        unused = [k for k in _READ_STAGE if k != "format"
                  and getattr(inp, k) != getattr(default, k)
                  and not (k == "data_root" and inp.data_root == base)]
        log.info("taking the raw spectra stored in %s: the read was skipped%s", inp.spectra,
                 f" (input {', '.join(unused)} describe the data, as read before)"
                 if unused else "")
        spectra = load_stored_spectra(inp.spectra)
    else:
        from .stored_read import PLAN_KEY, read_plan

        if entries is None and inp.format in FOLDER_FORMATS:
            entries = folder_entries(project)  # one scan (and its warnings) for both
        plan = read_plan(project, entries=entries)  # before the read: what it depends on
        spectra = _read_input(project, progress=progress, cancel=cancel, again=again,
                              entries=entries)
        if plan is not None:
            spectra = replace(spectra, source={**(spectra.source or {}), PLAN_KEY: plan})
    return after_read(spectra, inp, stored=inp.spectra is not None)


def after_read(spectra: SpectrumSet, inp: InputSettings, *, stored: bool) -> SpectrumSet:
    """The steps :func:`read_input` takes after the read, on the spectra read or taken from
    storage (``stored``: the log says when ``time_scale`` replaces theirs): the time scale, the
    retention times of ``retention_times``, and the candidates of ``pooled_fasta``."""
    if (spectra.source or {}).get("time_scale", "seconds") != inp.time_scale:
        if stored:
            log.info("input.time_scale = %r replaces the stored spectra's %r", inp.time_scale,
                     (spectra.source or {}).get("time_scale", "seconds"))
        spectra = replace(spectra, source={**(spectra.source or {}),
                                           "time_scale": inp.time_scale})
    if inp.retention_times is not None:
        from .io import apply_retention_times, read_retention_times

        spectra = apply_retention_times(spectra, read_retention_times(
            inp.retention_times))
    if inp.pooled_fasta is not None:
        spectra = _with_candidates(spectra, inp)
    return spectra


def _with_candidates(spectra: SpectrumSet, inp: InputSettings) -> SpectrumSet:
    """The spectra with the candidates of ``pooled_fasta`` in their read record (the current
    file's, also for stored spectra); refused for spectra not read as pooled or from scan
    files."""
    from .io import ReadError
    from .io.pooled import with_candidates

    reader = (spectra.source or {}).get("reader")
    if reader not in POOLED_FORMATS:
        raise ProjectError(f"input.pooled_fasta: the spectra were read as {reader or 'unknown'}"
                           ", not as pooled data or from scan files")
    try:
        return with_candidates(spectra, inp.pooled_fasta, inp.pooled_classes or ())
    except ReadError as exc:
        raise ProjectError(str(exc)) from exc


def _read_input(project: Project, *, progress=None, cancel=None, again=None,
                entries=None) -> SpectrumSet:
    inp = project.input
    if inp.format in FOLDER_FORMATS:
        from .io import read_spectra

        return read_spectra(
            folder_entries(project) if entries is None else entries, inp.data_dir,
            inp.format, project=project.project,
            samples=inp.samples,
            peptide_ranges=inp.peptide_ranges, peptide_region=inp.peptide_region,
            record_paths=inp.record_paths,
            progress=progress, cancel=cancel,
        )
    common = dict(project=project.project, config=inp.scans, picker=project.run.picker,
                  registry=project.run.registry, data_root=inp.data_root,
                  record_paths=inp.record_paths, progress=progress, cancel=cancel)
    if inp.rt_elution_windows is not None:
        from .io.elution_windows import read_elution_windows

        common["elution_windows"] = read_elution_windows(inp.rt_elution_windows)
    targets = scan_targets(project)
    for text in shared_precursors(project):
        log.warning("%s", text)
    if inp.format == "mzml":
        from .io import read_mzml

        converter, raws = msconvert_converter(project), waters_runs(project)
        if not raws:
            return read_mzml(list(inp.runs), targets, again=again, **common)
        from .io.msconvert import convert, record

        made = convert(converter, raws, cancel=cancel)
        spectra = read_mzml(list(inp.runs), targets, again=again, converted=made, **common)
        # each converted run's path as the record has it, with its mzML
        files = {str(rec["path"]): made[run_path(project, r)]
                 for r, rec in zip(inp.runs, spectra.source["runs"], strict=True)
                 if run_path(project, r) in made}
        block = record(converter, files)
        if inp.record_paths != "path":  # where the data live stays out of the record
            block["folder"] = Path(block["folder"]).name
        return replace(spectra, source={**(spectra.source or {}), "converted": block})
    from .io import read_thermo

    return read_thermo(list(inp.runs), targets, thermo_dir=inp.thermo_dir, again=again,
                       **common)


def run_path(project: Project, run) -> Path:
    """Where a run's file (or Waters ``.raw`` folder) is: its path, from ``data_root`` when
    relative."""
    p = Path(run.path)
    root = project.input.data_root
    return p if p.is_absolute() or root is None else root / p


def waters_runs(project: Project) -> list[Path]:
    """The Waters ``.raw`` folders the runs of an mzml project list (each once)."""
    from .io.msconvert import is_waters_raw

    if project.input is None or project.input.format != "mzml":
        return []
    return list(dict.fromkeys(p for p in (run_path(project, r) for r in project.input.runs)
                              if is_waters_raw(p)))


def msconvert_converter(project: Project):
    """How an mzml project converts its Waters ``.raw`` folders
    (:class:`hxex.io.msconvert.Converter`): ``[input] msconvert``, ``converted``, and the
    options, which keep the fragment scans when the project reads fragment ions."""
    from .io.msconvert import Converter, options

    inp = project.input
    base = project.path.resolve().parent if project.path is not None else Path.cwd()
    return Converter(program=inp.msconvert, folder=Path(inp.converted or base / CONVERTED_DEFAULT),
                     options=options(bool(inp.fragments)))


# --- the template -------------------------------------------------------------------------------

def toml_value(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(value)
    if isinstance(value, str):
        return '"' + value.replace("\\", "\\\\").replace('"', '\\"') + '"'
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(toml_value(v) for v in value) + "]"
    if isinstance(value, Mapping):
        return "{ " + ", ".join(f"{k} = {toml_value(v)}" for k, v in value.items()) + " }"
    raise TypeError(f"cannot write {value!r} as TOML")


_COMMENT_COLUMN = 34  # where a setting's trailing comment starts
_LINE_WIDTH = 96

# What each generated template line means, with its unit, keyed table.key. A setting whose
# default is None says what false means. Settings with the same name elsewhere cross-refer.
_COMMENTS: dict[str, str] = {
    "input.scans.group": 'one spectrum per scan ("each"), per "every" scans summed, or per '
                         'time window ("windows"); runs with a fixed time sum all their scans',
    "input.scans.every": 'scans summed per spectrum with group = "every"',
    "input.scans.windows": 'with group = "windows": [[start, end], ...] in s of scan time',
    "input.scans.min_time": "s of scan time: leave out every run's scans before it (false: "
                            "none); not the exchange-clock min_time of [analysis.fragments]",
    "input.scans.max_spectra": "most spectra per target in a run without a fixed time, spread "
                               "over log time (false: all)",
    "input.scans.mz_margin": "m/z kept on either side of a target's predicted bins",
    "input.scans.sum_ppm": "centroided peaks closer than this (ppm) are summed",
    "input.scans.gap_factor": "profile scans: a point spacing this many times its neighbours' "
                              "is a stretch the instrument left out",
    "input.scans.precursor_tol": "m/z tolerance matching a scan's precursor to a target's",
    "input.scans.precursor_mz_tol": "m/z tolerance matching a scan's parent m/z to a peptide "
                                    "table row's precursor_mz (targeted methods)",
    "input.scans.find_peak": "LC-MS runs with a fixed time: find each peptide's elution peak "
                             "near its rt (peptide table, minutes) and sum that peak's "
                             "scans; rows with rt_start, rt_end keep them",
    "input.scans.find_fragment_peak": "LC-MS runs with a fixed time: find each fragment "
                                      "channel's elution peak from its whole ladder near the "
                                      "parent's rt (the parent's window searched too) and sum "
                                      "that peak's scans; flags elution_cut",
    "input.scans.fragment_peak_width": "with find_fragment_peak: the window is the apex +- this "
                                       "many peak widths at half maximum (wider than peak_width:"
                                       " beside the peak, reduced profile scans add no noise)",
    "input.scans.scan_cut": "record each scan's noise and share of the signal and fit every "
                            "spectrum of the file (peptides and fragment ions) through the "
                            "instrument's per-scan cut (K = 1 only, unless the population "
                            "test decides more with simulated nulls; needs Thermo raw, or mzML "
                            "converted with -N); \"auto\": for the files whose profile scans "
                            "are reduced and record their noise",
    "input.scans.peak_search": "s either side of a peptide's rt (moved by the run's own offset "
                               "from the table's times) that its peak is looked for in",
    "input.scans.peak_smoothing": "s: the chromatogram's running mean (false: half the run's "
                                  "typical peak width, measured)",
    "input.scans.peak_width": "the window: the apex +- this many peak widths at half maximum",
    "input.scans.find_retention_time": 'with find_peak: "suggest" (look in the undeuterated '
                                       "controls for where the exact m/z of a series off its "
                                       "m/z, or without an undeuterated envelope, elutes: "
                                       'retention_suggestions.csv), "automatic" (also read a '
                                       "series found clearly elsewhere at that time, flagged "
                                       'rt_found) or "off"',
    "input.scans.rt_search_ppm": "how far (ppm) a peak top may sit from the calibrated m/z "
                                 "in the retention search (false: 1.25 times the m/z check's "
                                 "limit, measured)",
    "input.scans.rt_search_tolerance": "s: how far apart the undeuterated injections may put "
                                       "a peak in the retention search (false: the larger of "
                                       "the run's peak width and the injections' 99th "
                                       "percentile disagreement, measured)",
    "input.scans.drift_gate": 'scans with ion mobility bins: "auto" sums each peptide over its '
                              "own drift range, found from its undeuterated controls (a "
                              "peptide table's drift_start, drift_end columns, ms, take its "
                              "place); false sums every drift time",
    "input.scans.mz_calibration": '"auto" measures each file\'s m/z offset from its own peptide '
                                  "spectra and takes it out before picking (fragment ions keep "
                                  "their m/z); false reads the m/z as the file gives it",
    "run.envelope_fallback_time": "s: spectra at this time are the envelope references when a "
                                  "series' undeuterated controls are missing or poor (false: "
                                  "none)",
    "run.n_max_factor": "n (exchangeable sites) may be up to this times the amide count",
    "run.drop_no_signal": "drop spectra the picker found no signal in (empty ones always are)",
    "run.memory_budget_bytes": "memory of one chunk of the fit, bytes (false: automatic)",
    "run.max_chunk": "most measurements in one chunk (false: no cap)",
    "run.picker.resolution_ppm": "half-width (ppm) of the window a peak is picked in around "
                                 "its predicted m/z (never above half the isotope spacing); "
                                 "not a resolving power",
    "run.picker.zero_filling": "bins picked after the last one above the noise threshold",
    "run.picker.noise_threshold": "absolute intensity below which a point is noise (false: "
                                  "noise_percent of the tallest point instead)",
    "run.picker.noise_percent": "noise threshold as percent of the spectrum's tallest point",
    "run.picker.env_threshold": "fraction of the tallest bin at which the envelope width is "
                                "measured",
    "run.picker.nterm_subtract": "N-terminal residues without an exchanging amide (the amide "
                                 "count bounds the bins); none after an acetylated N-terminus "
                                 "(Ac-), whose residue 1 keeps its amide",
    "run.picker.pick": 'how a bin is read: "peak" (the tallest peak whose apex is in the window) '
                       'or "profile_fit" (opt-in: peaks of the run\'s measured shape fitted to '
                       "the profile around the whole envelope, with stray peaks for other "
                       "species; measured to help on Q-TOF data, measure and area_fwhm then "
                       "do not apply; peptide ions in profile mode only, fragments keep the "
                       "pick). pyHXExpress's \"window_max\" was removed",
    "run.picker.measure": 'the value a picked peak gives its bin (not with pick = "profile_fit"): '
                          '"auto" (areas when the run\'s '
                          "undeuterated controls show weak peaks wider than tall ones, as on "
                          "the Q-TOF data tested; heights otherwise, as on an Orbitrap; hxex "
                          'info says which), "height" (as pyHXExpress) or "area"',
    "run.picker.area_fwhm": "with areas: how far either side of a peak's apex its area is "
                            "taken, in peak widths at half maximum (measured from the run)",
    "run.picker.ladder": 'bin positions: "composition" (isotope clusters of the composition) '
                         'or "exms" (pyHXExpress\'s fixed steps)',
    "run.picker.mass_accuracy_ppm": "floor (ppm) of the spectrum quality screens' position "
                                    "tolerance (half the picking window, at least this)",
    "run.picker.off_mz_sd": "off_mz: a series whose undeuterated controls put its envelope "
                            "further than this many times the run's scatter from the run's "
                            "calibration (at least 3 ppm; needs five undeuterated controls "
                            "with a found offset, else no series is checked; peptide ions "
                            "only; most likely "
                            "another species, left out by [analysis.filters] off_mz; its "
                            "calibration also places the claims of other_ion, isomer_overlap, "
                            "shared_cluster; false: neither checked)",
    "run.fit.k_min": "fewest populations tried (must be 1 with screen; the controls are also "
                     "fitted at K = 1 for the back-exchange correction, whatever k_min)",
    "run.fit.k_max": "most populations tried (equal to k_min: that number only, no choice)",
    "run.fit.criterion": '"bic" or "aic": chooses K among those tried',
    "run.fit.min_population": "a K whose smallest population is below this is rejected (0: "
                              "off); [analysis.filters] and [analysis.choice] have their own",
    "run.fit.n_restarts": "starting points per K",
    "run.fit.adam_steps": "Adam steps per restart",
    "run.fit.k1_adam_steps": "Adam steps of the K=1 fit only (false: adam_steps); 200 is "
                             "enough and faster",
    "run.fit.lbfgs_steps": "L-BFGS iterations after Adam (0: none)",
    "run.fit.lr_adam": "Adam learning rate at the start",
    "run.fit.lr_adam_end": "Adam learning rate at the end (cosine schedule)",
    "run.fit.nested_init": "start each K from the K-1 fit with its heaviest population split",
    "run.fit.kmeans_after_warm": "also start from k-means when the nested start is used",
    "run.fit.split_delta": "logit shift between the halves of a split population",
    "run.fit.warm_noise": "sd of the jitter added to a warm start",
    "run.fit.grad_clip": '"per_measurement" (each fit on its own) or "global" gradient '
                         "clipping",
    "run.fit.polish_steps": "Levenberg-Marquardt iterations per measurement after the restarts "
                            "(0: none)",
    "run.fit.seed": "seed of everything random (each spectrum is also seeded by what it is: "
                    "sample, peptide, charge, replicate, time, role)",
    "run.fit.screen": "fit K > 1 only where it could be selected: about a third of the time, "
                      "but the skipped fits are missing from fixed-K analyses (with "
                      "[run.population_test]: only where the population test (self) could "
                      "find it)",
    "run.fit.noise.model": '"gaussian" or "poisson"',
    "run.fit.noise.sd": "gaussian: the sd in intensity units (false: percent instead)",
    "run.fit.noise.percent": "sd (or poisson scale) as percent of the tallest peak of the "
                             "series' undeuterated reference spectrum",
    "run.fit.noise.n_eff": "poisson: effective counts in the tallest peak (false: percent)",
    "run.fit.noise.estimate": '"controls" (the default): every bin its own noise, measured '
                              "from each scan file's own scans (pre-summed formats: from the "
                              "undeuterated controls), and the shape misfit the population "
                              "test allows for, from the controls (guide: The noise model); "
                              '"replicates": estimate each series\' noise from '
                              "its replicate spectra; false: one sd per spectrum, the level "
                              'above (needed with model = "poisson")',
    "run.fit.noise.min_replicated": "estimate: fewest time points with two or more replicates",
    "run.fit.noise.min_share": "estimate: smallest share of a spectrum's intensity a bin needs",
    "run.fit.noise.outlier_score": "estimate: a replicate scoring above this is left out and "
                                   "flagged noise_outlier",
    "run.fit.backend.device": '"auto" (CUDA if available, else CPU), "cpu", "cuda" or "cuda:N"',
    "run.fit.backend.dtype": '"auto" (float32), "float32" or "float64" (the last digits)',
    "run.bootstrap.n_boot": "resamples of every measurement: 20 gives usable standard errors; "
                            "raise it (100 or more) when the 95 % intervals matter",
    "run.bootstrap.ci": "interval width in percent (95.0), not a fraction",
    "run.bootstrap.n_restarts": "starting points per refit (the first is the original fit)",
    "run.bootstrap.adam_steps": "Adam steps per refit",
    "run.bootstrap.lr_adam": "Adam learning rate at the start of a refit",
    "run.bootstrap.lr_adam_end": "Adam learning rate at the end of a refit",
    "run.bootstrap.warm_noise": "sd of the jitter on the original fit",
    "run.bootstrap.polish_steps": "Levenberg-Marquardt iterations per refit (0: none)",
    "run.bootstrap.grad_clip": "as in [run.fit]",
    "run.bootstrap.seed": "seed of the resampling and the restarts",
    "run.bootstrap.keep_draws": "keep every resample's fit in the bundle (the cloud of "
                                "points on the populations page; about a tenth more bundle); "
                                "changing it never makes a bootstrap again: results made "
                                "without them keep their bootstrap",
    "run.bootstrap.curve_band": "also the band of the total uptake curve",
    "run.bootstrap.set_k": "with the population test, also bootstrap each spectrum at the K "
                           "its set's values come from (the number of populations the "
                           "population test (set) gives the set, and "
                           "1 for sets at one or two) where it was selected at another: the "
                           "error of every set's average (else the replicates' scatter); a "
                           "few spectra",
    "run.population_test.simulations": "simulated spectra per spectrum and step for the test's "
                                       "reference (20; time grows with it); used by both "
                                       "the population test (self) and (set)",
    "run.population_test.significance": "a further population counts when the chance of "
                                        "seeing the evidence without it is below this; used "
                                        "by both the population test (self) and (set)",
    "run.population_test.min_population": "... and the further population is at least this "
                                          "share of the molecules (for a set, its mean share), "
                                          "or a smaller one stands out of the noise (min_peak_sd); "
                                          "used by both the population test (self) and (set)",
    "run.population_test.min_peak_sd": "a further population smaller than min_population (but at "
                                    "least [run.fit] min_population) counts when the tallest "
                                    "bin of its own envelope is at least this many noise "
                                    "standard deviations (10; for a set, the median of its "
                                    "spectra; false: the share alone decides)",
    "run.population_test.null": '"simulated", or "chi_square" for a quick first look without '
                                "simulations (less exact)",
    "run.population_test.seed": "seed of the simulations",
    "run.population_test.decide_up_to": "the most populations the test decides (false: up to "
                                        "[run.fit] k_max); the steps above it use the "
                                        "chi-square reference without simulations and only "
                                        "flag more_populations_possible",
    "run.bootstrap.ks": '"selected" (each measurement at its own K), "all" fitted K, or a '
                        "list of K (fixed-K bootstraps for the analysis)",
    "run.controls": '"auto" (the default, the key left out): the back-exchange correction is '
                    "on, with the [run.controls] defaults, when the data hold undeuterated and "
                    "fully deuterated controls of the peptides, off otherwise (the run's log and "
                    "hxex check say which); false: off; true or a [run.controls] table: on",
    "run.controls.m0_max": "largest mean (D) of a good undeuterated control, and of each "
                           "undeuterated spectrum (undeut_high)",
    "run.controls.retention_min": "a fixed smallest deuterium retention of a good fully "
                                  "deuterated control, as a fraction (false: none; the "
                                  "controls are judged against the run, outlier_sd, or the "
                                  'kint prediction); not a retention time',
    "run.controls.retention_max": "largest deuterium retention of a good fully deuterated "
                                  "control, as a fraction (unset: d2o_fraction, as no control "
                                  "holds more deuterium than the labelling buffer gives; set "
                                  "it when the fully deuterated samples were made at a higher "
                                  "D fraction)",
    "run.controls.outlier_sd": "a fully deuterated control this many robust standard "
                               "deviations below the median retention of the run's controls "
                               "is rejected (without retention_min; needs ten controls that "
                               "pass the other checks, else not applied)",
    "run.controls.time_course_tolerance": "D per amide: a fully deuterated control below its "
                                          "series' highest time point by more than this is "
                                          "rejected (an undeuterated one above its lowest "
                                          "is flagged data_below_m0)",
    "run.controls.sample_tolerance": "an accepted fully deuterated control whose retention "
                                     "differs this much from the same peptide's accepted "
                                     "controls in the other samples is flagged fd_disagrees "
                                     "(still used)",
    "run.controls.combine_charges": "true: every charge state of a peptide (in one sample) "
                                    "takes the mean retention of its measured fully deuterated "
                                    "controls over all charge states, its own good one too "
                                    "(peptides only, not fragment ions); false (the default): "
                                    "each keeps its own, since charge states read different "
                                    "deuterium and each one's own control cancels it",
    "run.controls.replicate_outlier": "a control replicate this many typical replicate sd from "
                                      "its replicates' median (three or more) is left out of "
                                      "the control's mean (one above the amide count always "
                                      "is; the typical sd needs five replicated time points "
                                      "in the run, else only that rule; never within 0.02 D "
                                      "per amide of the median); unset: off",
    "run.controls.fd_other_charge": "a series without a good fully deuterated control takes "
                                    "the retention of the same peptide's at its other charge "
                                    "states, before the other stand-ins and fd_fallback",
    "run.controls.fd_other_sample": "a series without a good fully deuterated control at any "
                                    "charge takes the same peptide's retention in the run's "
                                    "other samples (fd_other_sample), before the retention map "
                                    "and fd_fallback",
    "run.controls.fd_retention_map": "next, the retention of the overlapping peptides with good "
                                     "controls, fitted residue by residue (fd_map), before "
                                     "fd_fallback; needs peptide positions",
    "run.controls.deamidation": "fully deuterated controls heated near neutral pH: where a "
                                "sample's Asn-Gly peptides read deamidated (from the peaks' "
                                "m/z), lower their controls by the share (fd_deamidated)",
    "run.controls.deamidation_min_share": "the deamidated share (0 to 1) from which a sample's "
                                          "Asn-Gly controls are corrected",
    "run.controls.d2o_fraction": "D atom fraction of the labelling buffer, for the "
                                 "back-exchange correction (0 to 1): the one to set; "
                                 "[analysis.controls] may change it for the analysis only",
    "run.controls.fd_fallback": 'retention of a series without a good fully deuterated control: '
                                '"d2o" (d2o_fraction), "median" (of the run\'s accepted '
                                'controls) or "kint" (predicted back-exchange; needs quench; '
                                'series it cannot predict take the median); false: "kint" with '
                                'quench, else "median"',
    "run.controls.undeut_at": 's (or "5 min"): the spectra at this time also serve as the '
                              "undeuterated control (false: only the files marked undeut)",
    "run.controls.fulldeut_at": 's (or "20 h"): the spectra at this time also serve as the '
                                "fully deuterated control, e.g. a plateaued late time point "
                                "(false: only the files marked fulldeut)",
    "run.controls.undeut_marked": "the files marked undeut serve as the control (false: only "
                                  "the spectra at undeut_at do)",
    "run.controls.fulldeut_marked": "the files marked fulldeut serve as the control (false: "
                                    "only the spectra at fulldeut_at do, e.g. when the "
                                    "measured file reads low)",
    "input.time_scale": '"seconds" (real times) or "order" (the times only order the points: '
                        "uptake drawn by index, kinetics and protection analyses refuse)",
    "run.controls.kint_tolerance": "kint: a measured control this far (D per amide) from the "
                                   "prediction is rejected",
    "run.controls.quench": "pH read, degrees Celsius and D fraction of the quench and LC "
                           "({ ph_read = 2.5, temperature = 0.0, d2o_fraction = 0.0 }), for "
                           'fd_fallback "kint" (unset: none)',
    "run.controls.kint_min_series": "kint: fewest usable controls to fit the prediction to "
                                    "(fewer: every series takes the median)",
    "run.quality.poor_fit_factor": "poor_fit: misfit this many times the series' median",
    "run.quality.min_deviance": "poor_fit: and a reduced deviance above this",
    "run.quality.min_series_fits": "poor_fit: fewest fitted spectra in a series to judge",
    "run.quality.min_intensity": "low_intensity: total intensity below this share of the other "
                                 "replicates' mean",
    "run.quality.max_mz_offset_ppm": "mz_shift: a series' m/z offset (ppm) beyond this, for "
                                     "series [run.picker] off_mz_sd does not check (fragment "
                                     "ions; false: screen off)",
    "run.quality.saturated_ratio": "saturated: an undeuterated control whose peaks beside the "
                                   "tallest read above this times natural abundance (false: off)",
    "run.quality.max_precursor_offset": "precursor_off: a precursor ion in the fragment scans "
                                        "(unreacted) reading further than this (D) from its "
                                        "parent's MS1 spectrum in the same file (false: off)",
    "run.quality.max_ion_overlap": "overlapping_ion: another ion of the same fragment scans puts "
                                   "at least this share of a fragment's picked intensity on its "
                                   "bins (false: off)",
    "run.quality.spectrum_off_mz_sd": "spectrum_off_mz: a spectrum whose peaks sit further from "
                                      "where its injection puts the peptides than this many "
                                      "times the run's scatter for spectra of its brightness "
                                      "(peptide ions only; false: off)",
    "run.quality.min_purity": "low_purity: a spectrum whose purity (the share of the profile "
                              "near its peaks that the peptide accounts for) is below this "
                              "(false: off)",
    "run.quality.min_signal_to_noise": "below_noise: a spectrum fitted through the per-scan "
                                       "cut whose tallest peak, in its largest scan, is below "
                                       "this times that scan's recorded noise: too dim for the "
                                       "fit to recover its deuteration (false: off)",
    "run.quality.tails_low_ratio": "tails_low: an undeuterated control whose tail peaks (1-10 % "
                                   "of the top) read below this times natural abundance "
                                   "(false: off)",
    "figures.series": '"flagged" (series with a flag, a rejection or a control fallback), '
                      '"all" or a list of data_id',
    "figures.kinds": "pages of a series' figure: spectra, populations, uptake",
    "figures.show": "layers of the spectra page: raw, picked, fit",
    "figures.x": 'uptake axis: "time" or "index" (unset: "time", or "index" when the '
                 'times only order the points, input.time_scale = "order")',
    "figures.scale": 'uptake axis: "linear" or "log"',
    "figures.corrected": "draw back-exchange corrected values (unset: when there are "
                         "controls; a series without correction, such as a fragment ion, is "
                         "drawn as measured)",
    "figures.format": '"pdf" (one file per series, a page per kind), "png" or "svg" (one '
                      "file per kind)",
    "figures.dpi": "resolution of PNG files and of raster images in PDF or SVG",
    "figures.overview": "also the run's overview (K selection, controls, quality flags)",
    "figures.residual": "a residual panel under every spectrum",
    "figures.k": "draw every series at this number of populations (unset: each spectrum at "
               "its own K, the fit's or the review's choice)",
    "figures.page_rows": "the most rows of a spectra page (and of the populations page, which "
                         "goes on over the same pages); more go on further pages",
    "figures.page_columns": "the most columns of a spectra or populations page (more "
                            "replicates of a time point go on over the next row)",
    "figures.max_points": "the most time points a series' spectra and populations pages draw, "
                          "spread over "
                          "log time (a kinetics run's hundreds thinned; every one is still "
                          "fitted); false: every time point",
    "run.envelope.mode": '"theory" (the ion type\'s isotope clusters), "mixed" (ion types a '
                         'hydrogen apart, weights fitted to the undeuterated spectra) or '
                         '"infer" (the undeuterated envelope itself)',
    "run.envelope.components": "mixed: number of ion types",
    "run.envelope.max_residual": "largest relative residual of a mixture that describes its "
                                 "references (else poor_envelope)",
    "run.envelope.iterations": "rounds of picking and fitting the weights",
    "run.envelope.share": "conditions of one ion that differ only in scan filters or label "
                          "share an envelope",
}

# comment lines written before a table's header
_SECTION_COMMENTS: dict[str, str] = {
    "run": "Run settings; times are in s, as the measurement times. The bootstrap and the "
           "population test are stages that their own tables turn on (run.bootstrap and "
           "run.population_test, with the settings a project changes first); the back-exchange "
           "correction (run.controls) is on by itself when the data hold undeuterated and fully "
           "deuterated controls. A stage's \"name = false\" here turns it off.",
    "run.picker": "Peak picking: the spectra become sticks at the predicted isotope positions "
                  "(guide: picking-window.md).",
    "run.picker.amide_rules": "Per fragment ion type, whether it keeps the amide N-H at its "
                              'cleavage site, e.g. "y-NH3" = false. Empty: the ion type\'s '
                              "composition decides (c, x, y keep it; a, b, z do not).",
    "run.fit": "The fit of k_min to k_max populations to every spectrum, the number chosen by "
               "the criterion; with k_min and k_max equal, that number only.",
    "run.fit.noise": "Noise model and level of the fit (guide: noise-model.md). The level "
                     "sets the loss scale and the model selection. By default (estimate = "
                     '"controls") every bin has its own noise, measured from each scan '
                     "file's scans or from the undeuterated controls, and the population "
                     "test allows for the shape misfit the controls show; estimate = false "
                     "gives one sd per spectrum.",
    "run.fit.backend": "Where the fit runs: the CPU, or a CUDA graphics card when there is one.",
    "run.bootstrap": "Standard errors and intervals from resampled refits of every "
                     "measurement (guide: statistics.md). Slow: most of a run's time.",
    "run.population_test": "Tests, against simulated spectra, how many populations each "
                           "spectrum holds alone, the population test (self) of the run, and "
                           "how many each set holds, every replicate and charge state of a "
                           "peptide in one sample at one time, the population test (set) of "
                           "hxex analyse (guide: population-test.md). Each spectrum's K is then "
                           "that of the population test (self); "
                           "needs k_min = 1. Slow: ten to twenty times the fit per step.",
    "run.controls": "Back-exchange correction from the undeuterated and fully deuterated "
                    "controls, fitted at K=1 (guide: back-exchange-correction.md). Without "
                    "this table it is automatic: on, with these defaults, when the data hold "
                    "undeuterated and fully deuterated controls of the peptides, off otherwise; "
                    "[run] controls = false turns it off. Deuterium retention here is the "
                    "fraction of deuterium kept, not a retention time.",
    "run.quality": "Quality flags on every spectrum (guide: outputs.md): poor_fit, "
                   "low_intensity, noise_outlier, mz_shift, off_mz (thresholds in "
                   "[run.picker]), poor_envelope, saturated, tails_low, low_purity, and "
                   "others. Nothing is "
                   "dropped; your review ([review]) takes the decisions.",
    "figures": "Figures, drawn by hxex report hxex.toml --figures from the results (hxex run "
               "draws none). Changing these needs no new run.",
    "run.registry": "Modified residues, written in sequences as modX labels (a lowercase "
                    "prefix plus the residue letter, e.g. acK, pS; a sequence is read residue "
                    "by residue). Each [[run.registry.residues]] adds delta to the base "
                    "residue's composition. The table itself stays empty.",
    "run.envelope": "The isotope envelope that places the bins and shapes the fit. Fragment "
                    "spectra can hold several ion types of one fragment a hydrogen apart (c-1, "
                    "c, c+1 in ETD).",
}


def _commented(line: str, comment: str | None, prefix: str = "") -> list[str]:
    """``line`` with ``comment`` after it at the comment column, wrapped onto continuation lines
    that start with ``prefix`` (``'# '`` inside a commented-out table)."""
    if not comment:
        return [line]
    parts = textwrap.wrap(comment, _LINE_WIDTH - _COMMENT_COLUMN - 2, break_on_hyphens=False)
    pad = (prefix.rstrip() or "").ljust(_COMMENT_COLUMN)
    if len(line) > _COMMENT_COLUMN - 2:  # too long for a trailing comment: comment lines after
        return [line] + [pad + "# " + p for p in parts]
    return [line.ljust(_COMMENT_COLUMN) + "# " + parts[0]] + [pad + "# " + p for p in parts[1:]]


def _section_comment(name: str) -> list[str]:
    text = _SECTION_COMMENTS.get(name)
    if not text:
        return []
    return textwrap.wrap(text, _LINE_WIDTH, initial_indent="# ", subsequent_indent="# ")


def _unset_line(key: str, hint, note: tuple[str, str] | None = None, table: str = "",
                prefix: str = "# ") -> list[str]:
    """The commented line of a setting at None: valid TOML once uncommented (``false``, the
    stand-in for None, or ``true`` for a switch that may also be unset) with a comment saying
    so, or ``note``'s value and comment instead."""
    if note is None:
        comment = _COMMENTS.get(f"{table}.{key}")
        value = "true" if bool in _union_members(hint) else "false"
        if comment is None:
            comment = ("not set; true or false sets it" if value == "true"
                       else "not set; false means unset")
        note = (value, comment)
    return _commented(f"# {key} = {note[0]}", note[1], prefix)


def _not_settings(cls: type | None) -> dict[str, Any]:
    """The fields of config class ``cls`` that are not project settings (its ``NOT_SETTINGS``),
    with their defaults."""
    names = getattr(cls, "NOT_SETTINGS", ())
    if not names:
        return {}
    instance = cls()
    defaults = (instance.to_dict() if hasattr(instance, "to_dict")
                else {f.name: getattr(instance, f.name) for f in fields(cls)})
    return {k: defaults[k] for k in names}

def _toml_table(name: str, data: Mapping, comment: bool = False, cls: type | None = None,
                notes: Mapping[str, tuple[str, str]] | None = None,
                quiet: frozenset[str] = frozenset()) -> list[str]:
    """``[name]`` with ``data``: scalars first (None as a commented line, it is the default),
    then sub-tables and arrays of tables, each line with its comment from ``_COMMENTS`` and
    the table preceded by its ``_SECTION_COMMENTS`` entry. ``cls`` is the table's config class
    (its types say how a None is written; sub-tables take theirs from it) and ``notes`` gives
    the value and comment written for the None settings it names. The settings ``quiet``
    names (``table.key``) are written commented out with their default (the template's
    settings that a preset sets: a line written out would win over the preset)."""
    c = "# " if comment else ""
    hints = _hints(cls) if cls is not None else {}
    notes = notes or {}
    lines = _section_comment(name) + [f"{c}[{name}]"]
    later: list[str] = []
    hidden = _not_settings(cls)
    for key, value in data.items():
        if key in hidden and value == hidden[key]:
            continue  # kept by the config class, not offered (written when a record differs)
        if isinstance(value, Mapping):
            later += [""] + _toml_table(f"{name}.{key}", value, comment,
                                        _config_class(hints.get(key)), quiet=quiet)
        elif f"{name}.{key}" in quiet and not comment and value is not None:
            lines += _commented(f"# {key} = {toml_value(value)}",
                                _COMMENTS.get(f"{name}.{key}"), "# ")
        elif isinstance(value, list) and value and all(isinstance(v, Mapping) for v in value):
            for item in value:
                later += ["", f"{c}[[{name}.{key}]]"]
                later += [f"{c}{k} = {toml_value(v)}" for k, v in item.items()]
        elif value is None:
            lines += _unset_line(key, hints.get(key), notes.get(key), name, c)
        else:
            lines += _commented(f"{c}{key} = {toml_value(value)}",
                                _COMMENTS.get(f"{name}.{key}"), c)
    return lines + later


_INPUT_TEMPLATES = {
    "specexport": """[input]
format = "specexport"
# spectra = "old/results"        # take the raw spectra stored in a bundle (or a spectra
#                                # file) instead of reading the files below
data_dir = "SpecExport"          # the HDExaminer SpecExport folder
# samples = ["WT", "mutant"]     # only these samples
# peptide_ranges = ["1-10"]      # only these peptides (by residues: "0001-0010" is the same)
# peptide_region = [1, 50]       # only peptides wholly within these residues
record_paths = "path"            # or "name": record file names only
time_scale = "seconds"           # or "order": the times only order the points
# retention_times = "rt.csv"     # retention times (minutes): rt and sample, start_seq,
#                                # end_seq, peptide, charge (or an rt column in peptides)""",
    "hxexpress": """[input]
format = "hxexpress"
# spectra = "old/results"        # take the raw spectra stored in a bundle (or a spectra
#                                # file) instead of reading the files below
data_dir = "data"                # the folder of HX-Express spreadsheets
# peptides = "metadf.csv"        # a table of the files (pyHXExpress's metadf) instead of
#                                # finding them by name (SAMPLE_START-END-PEPTIDE-zCHARGE-...)
# samples = ["WT"]
# peptide_ranges = ["1-10"]
# peptide_region = [1, 50]
record_paths = "path"
time_scale = "seconds\"""",
    "pooled": """[input]
format = "pooled"
# spectra = "old/results"        # take the raw spectra stored in a bundle (or a spectra
#                                # file) instead of reading the files below
data_dir = "pooled"              # a SpecExport folder with peptides of several proteins:
#                                # peptide folders, or state folders holding them
sample = "pool"                  # the sample name given to a folder of peptide folders
#                                # (state folders are named by their folders)
# samples = ["state 1"]          # with state folders: only these
# pooled_fasta = "pool.fasta"    # what may be in the sample: each peptide's possible identities
# pooled_classes = ["ALPHA", "BETA"]  # class names found in the FASTA's record ids, or
#                                # each class's records: [input.pooled_classes]
#                                # ALPHA = ["P00001", "P00002"]
# peptide_ranges = ["1-10"]
# peptide_region = [1, 50]
record_paths = "path"
time_scale = "seconds\"""",
}

_SCAN_TEMPLATE = """[input]
format = "{fmt}"
# spectra = "old/results"        # take the raw spectra stored in a bundle (or a spectra
#                                # file) instead of reading the files below
peptides = "peptides.csv"        # the peptide table (columns as pyHXExpress's metadf)
data_root = "."                  # relative run paths are taken from here
# retention_times = "rt.csv"     # retention times (minutes): rt and sample, start_seq,
#                                # end_seq, peptide, charge (else from the peptide table's
#                                # rt column, else from the scans of fixed-time runs)
# rt_elution_windows = "rt_elution_windows.csv"  # a peptide's (or one ion's) own window in
#                                # one file (the window's elution tab writes it: Edit window,
#                                # Save)
record_paths = "path"            # or "relative" (to data_root) or "name"{thermo}
time_scale = "seconds"           # or "order": the times only order the points
parents = true                   # read each peptide itself (set false for fragments only)

[input.target]                   # how the peptides' scans are chosen
ms_level = 1
# rt_window = [60.0, 180.0]      # seconds, for runs with a fixed time
#                                # (a peptide's own: rt_start, rt_end columns of the table, min)
# filter_excludes = "sid"        # leave out scans whose filter contains this

# [[input.fragments]]            # fragment ions of every peptide (repeat the table for
#                                # other conditions, e.g. with and without in-source activation)
# ions = "c-1:ALL z-dot:ALL"     # space-separated TYPE:LENGTHS:CHARGES; LENGTHS and CHARGES
#                                # are ALL (the default) or numbers and ranges ("2-6,9", "3-");
#                                # types as c, c-1, z-dot, y-NH3, M (the peptide itself)
# label = "gentle"               # names the condition in tables and figures
# ms_level = 2                   # 3 for MS3 scans
# activation = "ETD"             # of the last stage
# preactivation = "HCD"          # MS3: the activation before the last stage ("none" for none)
# parent_mz = "parent"           # scans whose parent isolation overlaps the peptide's m/z range
#                                # ([low, high] to set it, false for any parent)
# precursor_charge = "parent"    # or a charge, or false for any charge
# filter_excludes = "sid"

# How scans become spectra (guide: inputs.md).
{scans}

# one [[input.runs]] per file. "role" marks a control file: "undeut" (undeuterated) or
# "fulldeut" (fully deuterated); its scans are summed into one spectrum without a time. "time"
# is the labelling time of the whole file (seconds, or text with a unit: "60 s", "5 min",
# "20 h"); leave it out when each scan has its own time (continuous labelling). A file with
# both role and time is a time point that also serves as the control. Two clocks: the scan
# times (the acquisition clock) and the exchange clock, scan time + "time_offset" (when
# exchange began relative to acquisition). "usable_from" (acquisition clock) leaves out this
# file's scans before it (e.g. spurious early points): it does not move the time axis,
# time_offset does.
[[input.runs]]
path = "UN_01.{ext}"
sample = "WT"
rep = 1
role = "undeut"

[[input.runs]]
path = "D_60s_01.{ext}"
sample = "WT"
rep = 1
time = "60 s\""""


def _preset_template_lines() -> list[str]:
    """The template's commented ``preset`` line and what each preset does."""
    lines = ['# preset = "quick"                # how much work run and analyse do, in one line:']
    for name, text in presets.SUMMARIES.items():
        wrapped = textwrap.wrap(f'"{name}": {text}', _LINE_WIDTH - _COMMENT_COLUMN - 2,
                                break_on_hyphens=False)
        lines += [f"#{' ' * (_COMMENT_COLUMN - 1)}# {w}" for w in wrapped]
    lines += [f"#{' ' * (_COMMENT_COLUMN - 1)}# A setting written below wins over the preset's;",
              f"#{' ' * (_COMMENT_COLUMN - 1)}# hxex check shows both (unset: the defaults)"]
    return lines


_ADVANCED = [
    "# " + "=" * 94,
    "# Advanced settings: most projects never change these. The defaults are the tested ones;",
    "# the user guide's settings page (settings.md) explains each.",
    "# " + "=" * 94,
]


def template(fmt: str = "specexport", project: str = "my_project") -> str:
    """A project file for the format ``fmt`` with every run setting at its default (optional
    stages commented out), to edit. The settings a project usually changes come first (the
    input, the output, the review, the three stages, the analysis, and the figures); the rest
    follow an "Advanced settings" line."""
    if fmt not in FORMATS:
        raise ProjectError(f"format must be one of {', '.join(FORMATS)}")
    if fmt in SCAN_FORMATS:
        scans = "\n".join(_toml_table("input.scans", MzmlConfig().to_dict(), cls=MzmlConfig))
        thermo = ('\n# thermo_dir = "/path/to/ThermoRawFileParser"   # Thermo\'s DLLs, or set '
                  'HXEX_THERMO_DIR' if fmt == "thermo" else
                  '\n# msconvert = "/path/to/msconvert"  # Waters .raw folders in the runs: the '
                  'full path of\n#                                # ProteoWizard\'s msconvert '
                  '(installed separately), or "docker"\n#                                # '
                  '(just the word: needs Docker on this computer)'
                  '\n# converted = "converted_mzml"   # where their mzML files go')
        input_text = _SCAN_TEMPLATE.format(fmt=fmt, scans=scans, thermo=thermo,
                                           ext="raw" if fmt == "thermo" else "mzML")
    else:
        input_text = _INPUT_TEMPLATES[fmt]
    run = RunConfig().to_dict()
    quiet = presets.setting_names()
    lines = [
        "# hxex project file (TOML). A line starting with # is a comment: a setting or a",
        "# heading ([name]) with \"# \" in front is switched off. To switch one on, delete the",
        "# \"# \" in front of it, and in front of its heading: a setting belongs to the heading",
        "# above it. A setting left out keeps its default (or the preset's, below); false stands",
        "# for \"not set\" where a setting can be unset (a switch set to false is off). Relative",
        "# paths are relative to this file.",
        "",
        f'project = {toml_value(project)}'.ljust(34) + "# prefixes every spectrum id",
        "# threads = 4                     # CPU threads (unset: every core, right for most",
        "#                                 # computers; fewer leave cores free for other work)",
        *_preset_template_lines(),
        "",
        input_text,
        "",
        "# [[input.exclude]]               # spectra left out before fitting (stored, not",
        '# sample = "WT"                   # fitted): a spectrum matching every key is left out;',
        '# peptide_range = "45-60"         # repeat the table for each rule (keys: sample,',
        "# charge = 3                      # peptide_range, charge, time, role, rep, file,",
        '# note = "co-eluting species"     # spectrum_id, note)',
        "",
        "[output]",
        "# The bundle and the folders named after it (results_tables, results_figures,",
        "# results_analysis_..., and the earlier ones results.1, results_figures.1, ...) belong",
        "# to hxex: hxex run brings the results up to date (only what changed is done again;",
        "# hxex check shows what it would do), and report and analyse replace their folders.",
        "# Keep your own files elsewhere (files of yours inside them are kept, but one named",
        "# like an hxex file stops the command).",
        'bundle = "results"               # name of the folder (or .zip archive) hxex creates',
        "#                                 # for the results",
        "keep_previous = false            # hxex run --fresh: move the earlier results first,",
        "#                                 # the bundle with its folders to results.1",
        "keep_spectra = true              # store the raw spectra in the bundle",
        "tables = true                    # CSV tables beside the bundle, or a directory",
        'notes = ""',
        "",
        "# Decisions made after looking at the results, used by hxex run (its tables), hxex",
        "# report, and hxex analyse; the fits are kept. Switch on as described at the top.",
        "# [review]",
        '# table = "user_review_table.csv"  # a copy of spectra.csv with review_status,',
        "#                                 # review_K and note filled in (other columns are",
        "#                                 # ignored); a chosen review_K needs a bootstrap at",
        "#                                 # it: hxex run hxex.toml adds the missing ones",
        "# [[review.exclude]]              # spectra treated as rejected (their fits are kept);",
        '# sample = "WT"                   # the keys of [[input.exclude]]',
        '# time = "30 s"',
        "# rep = 2",
        "",
        "# The back-exchange correction below is automatic: on, with these settings, when the",
        "# data hold undeuterated and fully deuterated controls of the peptides (hxex check and",
        "# the run's log say which). Switch its heading on to change a setting (it is then always",
        "# on); write controls = false under [run] to turn it off. The bootstrap and the",
        "# population test below are off until their heading is switched on: delete the \"# \"",
        "# in front of the heading, and in front of each setting you change.",
    ]
    control_times = {
        "undeut_at": ('"5 min"', "the spectra at this time also serve as the undeuterated "
                                 "control (false: only the files marked undeut)"),
        "fulldeut_at": ('"20 h"', "the spectra at this time also serve as the fully "
                                  "deuterated control (false: only the files marked fulldeut)"),
        "quench": ('{ ph_read = 2.5, temperature = 0.0, d2o_fraction = 0.0 }',
                   "pH read, degrees Celsius and D fraction of the quench and LC, for "
                   'fd_fallback "kint" (false: none)'),
    }
    stages = ("controls", "bootstrap", "population_test")  # in the order a project meets them
    for key in stages:
        value = run[key]
        if value is None:
            lines += [""] + _toml_table(f"run.{key}", _section_defaults(key), comment=True,
                                        cls=_section_class(key),
                                        notes={"controls": control_times}.get(key))
        else:
            lines += [""] + _toml_table(f"run.{key}", value, cls=_section_class(key))
    lines += [
        "",
        "# The post-fitting analysis (hxex analyse): switch on as described at the top. Regions",
        "# and sites (advanced settings, at the end) are yours to define for the protein.",
        "# [analysis]",
        '# reference = "WT"                # the sample the others are compared with (the',
        '#                                 # reference of exchange and labelling is a rate set);',
        '#                                 # ["WT", "Mut"] or "all": an analysis (folder) each',
        '# samples = ["WT", "variant"]     # which samples, and their order in every figure',
        '#                                 # (default: all, alphabetical; comparisons put the',
        '#                                 # reference first)',
        "# times = [4.0, 60.0]             # time points of the per-time figures (default: all",
        "#                                 # but the fully deuterated control)",
        "# exclude_times = [0.1, 0.8]      # times left out of the whole analysis (unreliable;",
        "#                                 # the fits are kept)",
        '# fasta = "protein.fasta"         # or one per sample: [analysis.fasta] WT = "wt.fasta"',
        '#                                 # (for one run of [analysis.runs]: [analysis.fasta.A])',
        '# residue_level = "auto"          # residue-level outputs for samples whose peptides',
        "#                                 # make one protein (true: every sample; false: none)",
        '# coverage_times = "undeuterated" # or "all", or a list of times',
        '# redundancy = "peptides"         # or "spectra"',
        "# alpha = 0.05                    # significance of the comparisons",
        '# overlay = ["low", "high", "avg"]  # by-residue comparisons: K=2 low, high; K=1 avg',
        "# overlay_two_only = true         # K=2 values only where two populations are chosen",
        '# peptide_match = "auto"          # auto: the same residues when one protein\'s (or a',
        '#                                 # mutant); "range": the same residues even of another',
        '#                                 # protein; "sequence": identical sequences only',
        '# head_to_head = "auto"           # pooled data: sequences at one range side by side',
        '#                                 # (or a list of ranges, ["27-52"]; false: none)',
        '# populations = "best_set"        # how many populations: "population_test" (the',
        '#                                 # default with [run.population_test]), "best_set"',
        '#                                 # (each peptide\'s spectra together; the default',
        '#                                 # without), or "bootstrap" (the residue\'s K=2 values',
        '#                                 # and their errors, [analysis.choice])',
        '# modified_peptides = "separate"  # modified forms as their own states ("WT pS12") or',
        '#                                 # averaged with the sample ("combined")',
        '# format = "pdf"                  # or "png", "svg"',
        "# protection = true               # opt in to the peptides' protection factors (guide:",
        "#                                 # protection-factors.md); needs [analysis.labelling]",
        "",
    ]
    from .report.figures import PlotConfig

    lines += _toml_table("figures", PlotConfig().to_dict(), cls=PlotConfig,
                         notes={"x": ('"time"', _COMMENTS["figures.x"]),
                                "k": ("2", _COMMENTS["figures.k"])}, quiet=quiet)
    lines += [""] + _ADVANCED
    scalars = {k: v for k, v in run.items()
               if not isinstance(v, Mapping) and k not in _OPTIONAL_SECTIONS}
    lines += [""] + _toml_table("run", scalars, cls=RunConfig)
    for key, value in run.items():
        if key in stages:
            continue
        if key in _OPTIONAL_SECTIONS and value is None:
            lines += [""] + _toml_table(f"run.{key}", _section_defaults(key), comment=True,
                                        cls=_section_class(key))
        elif isinstance(value, Mapping):
            lines += [""] + _toml_table(f"run.{key}", value, cls=_section_class(key),
                                        quiet=quiet)
    lines += [
        "",
        "# More of the analysis: each table below belongs to [analysis] (switched on as described",
        "# at the top; [analysis] itself need not be).",
        "# [analysis.controls]             # control settings changed for the analysis only",
        "# d2o_fraction = 0.85             # analysis only: replaces [run.controls] d2o_fraction",
        "#                                 # (the controls are recomputed from the K=1 fits)",
        "# [analysis.colours]              # a sample's colour in every figure (others: defaults)",
        '# WT = "black"                    # any colour name, or a hex code such as "#1f77b4"',
        "# [analysis.filters]              # which spectra and K=2 descriptions are kept",
        '# spectrum_quality_filtering = "loose"  # or "strict", "none": spectra showing another',
        "#                                 # species (spectra.csv screen_* columns)",
        "# off_mz = true                   # leave out the series flagged off_mz (another",
        "#                                 # species: check their retention times)",
        "# other_ion = true                # leave out the series flagged other_ion (another",
        "#                                 # listed ion's peaks: check their retention times)",
        "# replicate_outlier = 6           # typical replicate sd from the other replicates",
        "# above_amides = true             # leave out a K=1 mean above the amide count",
        '# stand_in_controls = "exclude"   # series without a measured fully deuterated control,',
        "#                                 # or with an undeuterated control above m0_max",
        '#                                 # ("other_sample": keep those from another sample)',
        "# min_population = 0.05           # a K=2 description is kept with every population",
        "#                                 # at least this share, ...",
        "# max_fD_se = 0.25                # ... every population's fD error below this,",
        "# max_fD = 1.1                    # ... no population beyond this fraction of amides,",
        "# k1_between_ranks = true         # ... and the K=1 value between the two",
        "# undeuterated_cap = false        # population test (set): keep a peptide whose",
        "#                                 # undeuterated set has two populations at one in",
        "#                                 # every sample (off: flagged only, undeuterated_two)",
        "# [analysis.choice]               # the choice between one and two populations",
        '# confidence = 0.5                # 0.95 with populations = "bootstrap"',
        "# max_fD_se = 0.25",
        '# min_population = 0.05           # 0.10 with populations = "bootstrap"',
        '# tier = "two"                    # population_test: the least residue tier with two',
        '#                                 # populations ("two": a third of the weight agrees;',
        '#                                 # "localised": half); the three limits above unused',
        "# [[analysis.regions]]            # named stretches of the protein, for the figures",
        '# name = "N-terminal region"',
        "# start = 1",
        "# end = 63",
        "# [[analysis.sites]]              # marked residues, for the figures",
        "# residue = 19",
        '# label = "S12"',
        "# [analysis.groups.B]             # samples analysed apart, one folder per group",
        '# reference = "B_alone"           # (no [analysis] reference or samples then)',
        '# samples = { alone = "B_alone", "A+B" = "B_in_AB" }   # vial label = sample, or a list',
        "# [[analysis.groups.B.regions]]   # the group's own: replace [[analysis.regions]]",
        '# name = "N-terminal region"',
        "# start = 1",
        "# end = 64",
        "# [analysis.runs]                 # compare separate runs: the tables get a run column;",
        '# A = "runA.zip"                  # reference = "WT", or "A:WT" when WT is in several',
        '#                                 # runs; default: this project\'s bundle',
        '# B = "../other/runB.zip"',
        "# [analysis.merge]                # combine runs: these samples become one, pooled",
        '# "A:WT" = "WT"',
        '# "B:WT" = "WT"',
        "# [analysis.fragments]            # runs with fragment ions (written whenever there are",
        '# ion_types = ["c-1", "z-dot"]    # some; fragments = false turns them off); default:',
        "# charges = [1, 2]                # every fragment ion type, every fragment charge read",
        "# min_time = 20.0                 # s, exchange clock: earlier points drawn, not fitted",
        "#                                 # (not [input.scans] min_time, on the scan clock)",
        "# tolerance = 0.25                # closure: c + z - M beyond this is flagged (D)",
        '# leave_out_flags = ["below_noise", "poor_envelope", "mz_shift", "overlapping_ion"]',
        "#                                 # the default: fragment spectra with these flags are",
        "#                                 # left out (fragment_left_out.csv); [] for none",
        "# fit_rates = true                # opt in: fit each ladder step's decay rate",
        "#                                 # (ladder_rates.csv, ladder_residues.csv, the",
        "#                                 # residue_rates figures, the fitted curves on the",
        "#                                 # ladder figures); slow on a large run (minutes)",
        "# max_rate_error = 0.5            # ladder steps with rate_se / rate at most this",
        "#                                 # give the per-residue rates (ladder_residues.csv)",
        "# kint = true                     # opt in: intrinsic rates and theoretical curves,",
        "#                                 # with fit_rates protection factors (guide:",
        "#                                 # fragment-residues.md); needs",
        "#                                 # [analysis.fragments.exchange]",
        '# [analysis.fragments.labels]     # short condition names in the figures',
        '# gentle = "G"',
        "# [analysis.fragments.exchange]   # the kinetics' solvent, for every sample (or one",
        "# ph_read = 3.0                   # table per sample: [analysis.fragments.exchange.S],",
        "#                                 # or per run: [analysis.fragments.exchange.A.S])",
        "# temperature = 20.0              # degrees Celsius",
        "# d2o_fraction = 0.05             # fragment kinetics only: D atom fraction of the",
        "#                                 # kinetics' solvent (0 to 1); the labelling buffer's",
        "#                                 # is [run.controls] d2o_fraction",
        '# reference = "PDLA"              # intrinsic-rate set: "PDLA" or "3Ala"',
        "# initial_fraction = 0.9          # D fraction when the exchange began (curves)",
        "# [analysis.labelling]            # the labelling solvent, for every sample (or one",
        "# ph_read = 7.0                   # table per sample: [analysis.labelling.WT], or per",
        "#                                 # run of [analysis.runs]: [analysis.labelling.A.WT])",
        "# temperature = 20.0              # degrees Celsius",
        "# d2o_fraction = 0.9              # protection factors only: D atom fraction of the",
        "#                                 # labelling buffer, usually the value of",
        "#                                 # [run.controls] d2o_fraction",
        '# reference = "PDLA"              # intrinsic-rate set: "PDLA" or "3Ala"',
        "# initial_fraction = 0.9          # back-exchange only: the D fraction the amides",
        "#                                 # began with (above d2o_fraction: fD falls with",
        "#                                 # time); leave it out for labelling",
        "# [analysis.summary]              # for summary.csv/.md (Masson et al. 2019): what",
        '# "HDX reaction details" = "20 mM HEPES, 150 mM NaCl, pD 7.4, 20 C"  # only you know',
        '# Replicates = "technical: separate labelling reactions"  # added to that row',
        '# Protease = "pepsin column, 0 C"  # an item of its own: listed first',
    ]
    return "\n".join(lines) + "\n"


# --- the settings used: run_settings_used.toml and analysis_settings_used.toml --------------

RUN_SETTINGS_FILE = "run_settings_used.toml"  # in a bundle (and copied into its analyses)
ANALYSIS_SETTINGS_FILE = "analysis_settings_used.toml"  # in an analysis folder


def _recorded(path, mode: str) -> str | None:
    """``path`` as ``[input] record_paths`` records it: whole (``"path"``) or its name only."""
    if path is None:
        return None
    return str(path) if mode == "path" else Path(path).name


def _toml_ready(value):
    """``value`` for a TOML table: tuples as lists, None as ``false`` (the loader's None)."""
    if value is None:
        return False
    if isinstance(value, (list, tuple)):
        return [_toml_ready(v) for v in value]
    if isinstance(value, Mapping):
        return {str(k): _toml_ready(v) for k, v in value.items()}
    return value


def _input_record(inp: InputSettings, mode: str) -> dict[str, Any]:
    """The ``[input]`` table of ``inp`` with every setting written out (None where unset)."""
    data: dict[str, Any] = {"format": inp.format}
    if inp.spectra is not None:  # stored spectra: the read settings they were read with
        try:
            read = stored_read_settings(stored_spectra_source(inp.spectra))
        except ProjectError:
            read = {}
        own = (_input_record(replace(inp, spectra=None), mode)
               if read.get("format") == inp.format else {})
        # what the record does not hold (the peptide table, the targets) from the project file
        extra = {k: own[k] for k in ("peptides", "sample", "data_root", "thermo_dir", "parents",
                                     "target", "fragments") if own.get(k) not in (None, "", [], {})}
        return {**read, **extra, "spectra": _recorded(inp.spectra, mode),
                "time_scale": inp.time_scale,
                "retention_times": _recorded(inp.retention_times, mode),
                **({"exclude": [r.to_dict() for r in inp.exclude]} if inp.exclude else {})}
    if inp.format in FOLDER_FORMATS:
        data.update(
            data_dir=_recorded(inp.data_dir, mode),
            samples=None if inp.samples is None else list(inp.samples),
            peptide_ranges=None if inp.peptide_ranges is None else list(inp.peptide_ranges),
            peptide_region=None if inp.peptide_region is None else list(inp.peptide_region),
            sample=inp.sample, peptides=_recorded(inp.peptides, mode))
    else:
        from .io.mzml import _recorded_path

        root = inp.data_root
        runs = []
        for r in inp.runs:
            item = r.to_dict()
            path = Path(r.path) if root is None else root / r.path
            item["path"] = (str(r.path) if mode == "path"
                            else _recorded_path(path, root, mode))
            if item.get("time") is None:
                item.pop("time", None)  # each scan has its own time
            runs.append(_toml_ready(item))
        data.update(
            peptides=_recorded(inp.peptides, mode), data_root=_recorded(root, mode),
            thermo_dir=_recorded(inp.thermo_dir, mode), parents=inp.parents,
            msconvert=(inp.msconvert if inp.msconvert in (None, DOCKER)
                       or not set(inp.msconvert) & set("/\\")
                       else _recorded(Path(inp.msconvert), mode)),
            converted=_recorded(inp.converted, mode),
            rt_elution_windows=_recorded(inp.rt_elution_windows, mode),
            target=_toml_ready(inp.target), scans=inp.scans.to_dict(), runs=runs,
            fragments=[_toml_ready({f.name: getattr(frag, f.name) for f in fields(frag)})
                       for frag in inp.fragments])
    data.update(record_paths=inp.record_paths, time_scale=inp.time_scale,
                retention_times=_recorded(inp.retention_times, mode))
    if inp.exclude:
        data["exclude"] = [r.to_dict() for r in inp.exclude]
    return data


def project_record(project: Project) -> dict[str, Any]:
    """The settings of ``project`` beside its run settings, as used: the project's name and
    threads, its ``[input]`` table (every setting written out) and its ``[output]`` table. Paths
    are recorded as ``[input] record_paths`` says (``"name"`` and ``"relative"``: file names,
    and the run paths relative to ``data_root``), as the bundle records the files it read. A run
    keeps it in its bundle (the manifest's ``configs.project_file``), and the bundle's
    ``run_settings_used.toml`` is written from it (:func:`run_settings_text`)."""
    inp = project.input
    mode = "path" if inp is None else inp.record_paths
    out = project.output

    def folder(value):
        return value if isinstance(value, bool) else _recorded(value, mode)

    return {
        "project": project.project, "threads": project.threads,
        "preset": None if project.preset is None else project.preset.record(),
        "input": None if inp is None else _input_record(inp, mode),
        "output": {"bundle": _recorded(out.bundle, mode),
                   "keep_previous": out.keep_previous, "keep_spectra": out.keep_spectra,
                   "tables": folder(out.tables), "notes": out.notes},
    }


def _falsified(data: Mapping, defaults: Mapping | None) -> dict:
    """``data`` with ``false`` for a None whose default is not None (a table written out
    leaves a None default as a commented line; a setting turned off must be written)."""
    defaults = defaults or {}
    out = {}
    for key, value in data.items():
        default = defaults.get(key)
        if value is None and default is not None:
            value = False
        elif isinstance(value, Mapping) and isinstance(default, Mapping):
            value = _falsified(value, default)
        out[key] = value
    return out


def _record_header(title: str, lines: list[str]) -> list[str]:
    return [f"# {title}"] + textwrap.wrap(" ".join(lines), _LINE_WIDTH - 2, initial_indent="# ",
                                          subsequent_indent="# ") + [""]


def _made(manifest: Mapping) -> str:
    """When and with which hxex a bundle was written (for a header)."""
    versions = manifest.get("versions") or {}
    hxex_version = versions.get("hxex", "unknown")
    if versions.get("hxex_commit"):
        hxex_version += f" ({versions['hxex_commit']})"
    return f"created {manifest.get('created') or 'at an unknown time'} by hxex {hxex_version}"


def run_settings_text(manifest: Mapping) -> str:
    """``run_settings_used.toml`` of the bundle whose manifest (or :class:`hxex.report.Settings`
    as a mapping) is ``manifest``: every setting of the run written out, defaults included, as
    a project file. The ``[input]`` and ``[output]`` tables are those recorded with the bundle
    (``configs.project_file``); a bundle written from Python, or before they were recorded, has
    the run settings only."""
    configs = manifest.get("configs") or {}
    record = configs.get("project_file") or {}
    run = configs.get("run")
    name = record.get("project") or manifest.get("project") or ""
    lines = _record_header(f"{RUN_SETTINGS_FILE}: the settings of the run that wrote these "
                           "results", [
        f"Results {_made(manifest)}.",
        "Every setting is written out: one you did not set shows its default. hxex writes",
        "this file with the results and replaces it with them; it is a record, not read back",
        "(the bundle's manifest.json holds the same settings for hxex). Copied elsewhere, it",
        "is a project file that repeats the run. Paths are recorded as [input] record_paths",
        "says (\"name\": file names only).",
    ])
    if name:
        lines.append(f"project = {toml_value(name)}")
    if record.get("threads") is not None:
        lines.append(f"threads = {record['threads']}")
    if record.get("preset"):
        lines += _preset_record_lines(record["preset"])
    if record.get("input"):
        lines += [""] + _toml_table("input", record["input"], cls=InputSettings)
    elif record:
        lines += ["", "# [input]: none (the run took its spectra from Python)"]
    else:
        lines += ["", "# [input] and [output] were not recorded (results written from Python,",
                  "# or before hxex recorded them); manifest.json says how the spectra were "
                  "read",
                  "# (configs.spectra_source)."]
    if record.get("output"):  # results made before overwrite went recorded it: left out
        lines += [""] + _toml_table("output", {k: v for k, v in record["output"].items()
                                               if k != "overwrite"}, cls=OutputSettings)
    if run is None:
        lines += ["", "# [run]: the results do not record their run settings."]
    else:
        defaults = RunConfig().to_dict()
        data = {k: (False if v is None and k in _OPTIONAL_SECTIONS else v)
                for k, v in run.items()}
        table = _toml_table("run", _falsified(data, defaults), cls=RunConfig)
        intro = textwrap.wrap(  # the template's says how to turn the stages on
            "Run settings (hxex.pipeline.RunConfig); times are in s. A stage written \"name = "
            "false\" (bootstrap, population_test, controls, quality) was off.", _LINE_WIDTH,
            initial_indent="# ", subsequent_indent="# ")
        choice = manifest.get("controls_choice") or {}
        if choice.get("setting") == AUTO_CONTROLS:  # the spectra decided ([run] controls unset)
            from .controls import ControlsChoice

            intro += textwrap.wrap(
                "The project file left [run] controls out, so the spectra decided the "
                "back-exchange correction: " + ControlsChoice.from_dict(choice).describe()
                + ". The settings below are those the run used.", _LINE_WIDTH,
                initial_indent="# ", subsequent_indent="# ")
        lines += [""] + intro + table[len(_section_comment("run")):]
    return "\n".join(lines) + "\n"


def _preset_record_lines(preset: Mapping) -> list[str]:
    """The comment of ``run_settings_used.toml`` that names the run's preset: its settings are
    written out below with the file's own (a preset may change between versions, so the record
    holds what it set, not its name alone)."""
    overridden = preset.get("overridden") or {}
    text = (f'The project file chose preset = "{preset.get("name")}"; its settings are written '
            "out below (the record does not depend on what the preset means in later "
            "versions)")
    if overridden:
        text += "; the file set " + ", ".join(
            f"{k} = {presets.value_text(v[0])} (preset: {presets.value_text(v[1])})"
            for k, v in overridden.items())
    if preset.get("provisional"):
        text += ". Its results are provisional: a first look"
    return textwrap.wrap(text + ".", _LINE_WIDTH, initial_indent="# ",
                         subsequent_indent="# ")


def preset_line(project: Project) -> str:
    """The ``preset`` line of ``hxex check``: what the preset sets, and what the file sets
    otherwise."""
    expansion = project.preset
    if expansion is None or expansion.name is None:
        return ("none: every setting at its default (preset = "
                + ", ".join(f'"{n}"' for n in presets.names()) + " sets the effort at once)")
    text = f"{expansion.name}: {presets.SUMMARIES[expansion.name]}"
    if expansion.overridden:
        text += ("; the file's own settings win: " + ", ".join(
            f"{k} = {presets.value_text(a)} (preset: {presets.value_text(b)})"
            for k, (a, b) in expansion.overridden.items()))
    return text


def preset_warning(project: Project) -> str | None:
    """A warning for the log when the file sets one of its preset's settings otherwise (often a
    line an older template wrote, such as k_max = 3 under preset = "quick"); None: nothing to
    say."""
    expansion = project.preset
    if expansion is None or not expansion.overridden:
        return None
    return (f'preset = "{expansion.name}", but the project file sets '
            + ", ".join(f"{k} = {presets.value_text(a)} (the preset's: "
                        f"{presets.value_text(b)})" for k, (a, b) in expansion.overridden.items())
            + ": the file's settings are used. Delete those lines to take the preset's")


def _analysis_record(config, mode: str) -> dict[str, Any]:
    """The ``[analysis]`` table of ``config`` with every setting written out."""
    data = config.to_dict()
    data.pop("exclude")  # a project file gives the rules in [review] (analysis_settings_text)
    # a group's analysis is written as an analysis of its own (its reference, samples, regions
    # and sites), which repeats it; the header names the group (analysis_settings_text)
    data.pop("groups")
    data.pop("group")
    annotations = data.pop("annotations")
    data["regions"], data["sites"] = annotations["regions"], annotations["sites"]
    fasta = data.get("fasta")
    if isinstance(fasta, str):
        data["fasta"] = _recorded(fasta, mode)
    elif isinstance(fasta, Mapping):
        data["fasta"] = {k: ({s: _recorded(p, mode) for s, p in v.items()}
                             if isinstance(v, Mapping) else _recorded(v, mode))
                         for k, v in fasta.items()}
    data["out"] = _recorded(data.get("out"), mode)
    if data.get("runs"):
        data["runs"] = {k: _recorded(v, mode) for k, v in data["runs"].items()}
    return data


def analysis_settings_text(config, results: Mapping[str, Mapping], *,
                           record_paths: str = "path", review=None) -> str:
    """``analysis_settings_used.toml``: every setting of the analysis ``config``
    (:class:`hxex.analysis.AnalysisConfig`) written out, defaults included, as the
    ``[analysis]`` table of a project file. ``results`` names the results it read (run name,
    empty for a single bundle -> their manifest, or :class:`hxex.report.Settings` as a
    mapping), for the header. ``record_paths`` records its paths as ``[input] record_paths``
    does. ``review`` (:class:`hxex.review_table.ReviewSettings`) adds the ``[review]`` table the
    analysis applied."""
    from .analysis import AnalysisConfig

    read = [f"{'the results' if not run else f'run {run}'} ("
            + (_made(m) if m.get("configs") else "its settings not recorded") + ")"
            for run, m in results.items()]
    copies = (f"{RUN_SETTINGS_FILE}" if list(results) == [""] else
              "run_settings_used_RUN.toml, one per run")
    lines = _record_header(f"{ANALYSIS_SETTINGS_FILE}: the settings of this analysis", [
        f"It read {', '.join(read) or 'no results'}.",
        "Every setting is written out: one you did not set shows its default. The run",
        f"settings of the results it read are beside this file ({copies}). hxex writes this",
        "file with the analysis and replaces it with it; it is a record, not read back. To",
        "repeat the analysis, put the [analysis] table in a project file, or run",
        f"hxex analyse {ANALYSIS_SETTINGS_FILE} --bundle BUNDLE. Paths are recorded as",
        "[input] record_paths says (\"name\": file names only).",
    ])
    if config.group:
        group = config.groups[config.group]
        pairs = zip(group.labels, group.samples, strict=True)
        labels = ("" if group.labels == group.samples else " (vial labels: "
                  + ", ".join(f"{label} = {sample}" for label, sample in pairs) + ")")
        lines += _record_header(f"The analysis of group {config.group}", [
            f"[analysis.groups.{config.group}] of the project file, written as an analysis of",
            f"its own: its reference, its samples{labels}, and the regions and sites it was",
            "drawn with (the group's own of each kind it gives, else the shared ones)."])
    defaults = _analysis_record(AnalysisConfig(), "path")
    data = _falsified(_analysis_record(config, record_paths), defaults)
    lines += _toml_table("analysis", data, cls=AnalysisConfig)
    rules = [*(review.exclude if review else ()), *config.exclude]
    if rules or (review and review.table):
        table = {"table": _recorded(review.table if review else None, record_paths),
                 "exclude": [r.to_dict() for r in rules]}
        lines += ["", "# The review decisions the analysis applied (its rejections)."]
        lines += _toml_table("review", {k: v for k, v in table.items() if v})
    return "\n".join(lines) + "\n"


def run_settings_name(run: str = "") -> str:
    """The name of a run's settings file in an analysis folder: ``run_settings_used.toml`` for
    the one bundle read, ``run_settings_used_RUN.toml`` for each run of several."""
    if not run:
        return RUN_SETTINGS_FILE
    return f"run_settings_used_{re.sub(r'[^A-Za-z0-9._-]+', '_', run).strip('_') or 'run'}.toml"


def settings_records(results, config, record_paths: str = "path",
                     review=None) -> dict[str, str]:
    """The settings files of an analysis (file name -> text): ``analysis_settings_used.toml``
    for ``config`` and the run settings of each results read (``results``: a
    :class:`hxex.report.Results`, or run name -> Results), from what their bundles recorded."""
    import dataclasses

    def manifest(r) -> dict:
        settings = getattr(r, "settings", None)
        if dataclasses.is_dataclass(settings):
            return dataclasses.asdict(settings)
        return dict(settings) if isinstance(settings, Mapping) else {}

    runs = results if isinstance(results, Mapping) else {"": results}
    manifests = {name: manifest(r) for name, r in runs.items()}
    out = {ANALYSIS_SETTINGS_FILE: analysis_settings_text(config, manifests,
                                                          record_paths=record_paths,
                                                          review=review)}
    for name, m in manifests.items():
        if m.get("configs"):
            out[run_settings_name(name)] = run_settings_text(m)
    return out


def describe(project: Project) -> dict[str, Any]:
    """A short summary of a project's settings (for ``hxex check``)."""
    run = project.run
    inp = project.input
    if inp is None:  # a file for hxex analyse: no run settings to describe
        return {
            "project": project.project or "(none)",
            "format": "(none: analysis only)",
            "bundle": str(project.output.bundle) if project.output.bundle else "(none)",
            **_exclusion_lines("excluded later", () if project.review is None
                               else project.review.exclude,
                               "treated as rejected in the tables, figures and analysis"),
            **_review_table_line(project.review, project.run.fit.k_values),
        }
    return {
        "project": project.project,
        "preset": preset_line(project),
        "format": inp.format + ("" if inp.spectra is None else f" (stored in {inp.spectra})"),
        "K": (f"{run.fit.k_min} to {run.fit.k_max}" if run.fit.k_max > run.fit.k_min
              else str(run.fit.k_min)),
        "device": run.fit.backend.device,
        "bootstrap": ("off: no standard errors or intervals (a [run.bootstrap] table turns "
                      "it on)" if run.bootstrap is None else _bootstrap_summary(run)),
        "population test": ("off: K by the fit's criterion (a [run.population_test] table "
                            "turns it on)" if run.population_test is None
                            else f"on, {run.population_test.null} null"
                            + (f", {run.population_test.simulations} simulations"
                               if run.population_test.null == "simulated" else "")
                            + ("" if run.population_test.decide_up_to is None
                               or run.population_test.decide_up_to >= run.fit.k_max
                               else f", deciding up to {run.population_test.decide_up_to} "
                                    "(beyond: flagged only)")),
        "controls": ("automatic: the back-exchange correction is on when the data hold "
                     "undeuterated and fully deuterated controls of the peptides, off otherwise "
                     "(below; [run] controls = false: always off, a [run.controls] table: "
                     "always on)" if run.controls == AUTO_CONTROLS
                     else "off ([run] controls = false): no back-exchange correction, means in "
                     "measured deuterons" if run.controls is None
                     else "on" + _promotions(run.controls)),
        "quality flags": "off (quality = false)" if run.quality is None else "on",
        "times": ("seconds" if inp.time_scale == "seconds"
                  else "order: the times only order the points (uptake drawn by index; the "
                       "kinetics and protection analyses refuse)"),
        "bundle": str(project.output.bundle) if project.output.bundle else "(none)",
        **_exclusion_lines("excluded", inp.exclude,
                           "left out before fitting (stored, not fitted)"),
        **_exclusion_lines("excluded later", () if project.review is None
                           else project.review.exclude,
                           "treated as rejected in the tables, figures and analysis"),
        **_review_table_line(project.review, project.run.fit.k_values),
    }


def _bootstrap_summary(run) -> str:
    """The ``bootstrap`` line of ``hxex check``: resamples, and at which K."""
    boot = run.bootstrap
    text = f"{boot.n_boot} resamples, at each spectrum's K"
    ks = boot.ks
    if ks == "all":
        text += ", and at every K fitted for every spectrum"
    elif isinstance(ks, tuple) and ks:
        text += (f", and at K = {', '.join(map(str, ks))} for every spectrum")
    if boot.set_k and run.population_test is not None:
        text += ", and at each set's K (set_k)"
    return text


def _review_table_line(review, k_values) -> dict[str, str]:
    """The summary line of the review table (none without one); a table that cannot be read, or
    that chooses a K the run does not try (``k_values``), is a problem of the project
    (ProjectError)."""
    if review is None or not review.table:
        return {}
    from .review_table import read_review_table, table_choices

    try:
        sheet = read_review_table(review.table)
    except ValueError as exc:
        raise ProjectError(f"[review] table: {exc}") from None
    check_table_choices(table_choices(review), k_values)
    return {"review table": f"{review.table}: {sheet.describe()}"}


def check_table_choices(choices, k_values) -> None:
    """Refuse (ProjectError) review-table choices of a K the run does not try: no run or resume
    could fit it (checked before anything is read)."""
    from .review_table import choices_outside

    if outside := choices_outside(choices, k_values):
        raise ProjectError(
            f"[review] table chooses a K the run does not try for {len(outside)} spectra "
            f"({', '.join(outside[:3])}); [run.fit] tries K = {', '.join(map(str, k_values))}: "
            "change k_min or k_max, or choose another K")


def _exclusion_lines(key: str, rules, what: str) -> dict[str, str]:
    """The summary lines of exclusion rules (none without rules)."""
    if not rules:
        return {}
    return {key: f"{len(rules)} rule(s), {what}: "
                 + "; ".join(r.describe() for r in rules)}


def _promotions(controls) -> str:
    """The time points a control config promotes to controls (``undeut_at``, ``fulldeut_at``)
    and the marked files it sets aside (``*_marked = false``), for a summary line."""
    from .io.times import format_time

    parts = [f"{name} = {format_time(getattr(controls, name))} (the spectra at that time "
             f"serve as the {label} control)"
             for name, label in (("undeut_at", "undeuterated"), ("fulldeut_at", "fully deuterated"))
             if getattr(controls, name) is not None]
    parts += [f"{name} = false (the files marked {label} do not)"
              for name, label in (("undeut_marked", "undeut"), ("fulldeut_marked", "fulldeut"))
              if not getattr(controls, name)]
    return "; " + "; ".join(parts) if parts else ""
