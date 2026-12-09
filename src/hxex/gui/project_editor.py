# SPDX-License-Identifier: GPL-3.0-or-later
"""The project editor: the project file's settings as a form (docs/PLAN.md, "GUI", "Editing
what users edit").

The form is built from the settings reference (:func:`hxex._reference.tables`: each setting's
type, default and description, the text of the guide's settings page). A change is written at
once through :mod:`hxex.project_edit`, as ``hxex set`` writes it: the file keeps its comments and
layout, and a change that would make the file unusable is refused with the reason, the file left
as it was. Stages whose heading alone turns them on (``[run.bootstrap]``, ``[analysis]``, ...)
have a switch. The file is watched, so a change made in a text editor shows here too.

Lists of tables (``[[input.runs]]``, the exclusion rules, ...) are tables of entries, one row
each (:class:`ListEditor`; every entry changed in its own lines of the file), and tables of free
names (sample names, run names) are tables of names and values (:class:`NamesEditor`).
"""

from __future__ import annotations

import contextlib
import logging
import os
import re
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QColor, QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPushButton,
    QScrollArea,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .colours_editor import ColoursEditor
from .fonts import fixed_font
from .table_copy import block_text, install_copy, selection_text, set_clipboard
from .tips import ERROR_COLOUR, tip
from .watched_file import WatchedFile

log = logging.getLogger(__name__)

GROUP_GAP = 10  # pixels above each top-level table in the list of tables

# the input settings of each group of formats (the reference's ``formats`` tags)
_FORMAT_GROUPS = {"folder": ("specexport", "hxexpress", "pooled"), "scan": ("mzml", "thermo")}


def _choices() -> dict[str, tuple[str, ...]]:
    """Settings with a fixed set of text values, shown as a list to choose from."""
    from ..config import FORMATS
    from ..presets import names
    from ..report.figures import FORMATS as FIGURE_FORMATS

    return {"input.format": FORMATS, "figures.format": FIGURE_FORMATS,
            "preset": (NO_PRESET, *names())}


NO_PRESET = "(none: the defaults or user specified values)"  # the preset list's first item


def _shown(value) -> str:
    """A value as the form shows it: text without quotes, anything else as TOML (a value the
    writer has no form for, a date say, as Python prints it; audit of 2026-11-15, B-22)."""
    from ..config import toml_value

    if isinstance(value, str):
        return value
    try:
        return toml_value(value)
    except TypeError:
        return str(value)


def _default(text: str) -> str:
    """The reference's default (```0.85```, ``unset``, ``required``) as the form shows it."""
    if text.startswith("`") and text.endswith("`"):
        inner = text[1:-1]
        return inner[1:-1] if len(inner) > 1 and inner[0] == inner[-1] == '"' else inner
    return f"({text})"


def applies(setting, fmt: str) -> bool:
    """Whether an input setting applies to the format ``fmt`` (others are hidden)."""
    tag = setting.formats
    if tag in ("", "all"):
        return True
    return fmt in _FORMAT_GROUPS.get(tag, (tag,))


class NoWheelComboBox(QComboBox):
    """A list the mouse wheel does not change: turning it over the list scrolls the form (one
    notch over a list rewrote a setting while the form was being scrolled; owner, 2026-11-04).
    A click, or the keyboard once it has focus, still chooses."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)  # not focused by the wheel either

    def wheelEvent(self, event):  # noqa: N802 - Qt's name
        event.ignore()  # to the form, which scrolls


@dataclass
class Step:
    """One change the window made to the project file, for Undo and Redo: the file's bytes
    ``before`` and ``after``, and ``what`` changed, in words."""

    what: str
    before: bytes
    after: bytes


class SettingRow(QWidget):
    """One setting: its editor, a button back to the default, and its description. Emits
    :attr:`edited` with the setting's name and the value to write (TOML text as ``hxex set``
    takes it; None: back to the default)."""

    edited = Signal(str, object)

    def __init__(self, table: str, setting, project_dir: Path | None, parent=None,
                 names=None):
        super().__init__(parent)
        self.name = f"{table}.{setting.key}" if table else setting.key
        self.setting = setting
        self.kind = setting.kind
        self.project_dir = project_dir
        self.default = _default(setting.default)
        choices = _choices().get(self.name)

        self.label = QLabel(setting.key)
        self.label.setFont(fixed_font())
        self.label.setToolTip(tip(self.name))
        if self.name in ORDERED:  # a list whose order matters: its items, with up and down
            self.editor = OrderedList(names)
            self.editor.changed.connect(self._ordered)
        elif self.kind == "true/false":
            self.editor = QCheckBox()
            self.editor.stateChanged.connect(self._state_changed)
        elif choices:
            self.editor = NoWheelComboBox()
            self.editor.addItems(choices)
            self.editor.activated.connect(self._chosen)
        else:
            self.editor = QLineEdit()
            self.editor.setPlaceholderText(self.default)
            self.editor.editingFinished.connect(self._typed)
        self.reset = QPushButton("Default")
        self.reset.setToolTip(
            tip(f"back to the default ({self.default}): the line gets a # in front"))
        self.reset.clicked.connect(lambda: self.edited.emit(self.name, None))
        line = QHBoxLayout()
        line.setContentsMargins(0, 0, 0, 0)
        line.addWidget(self.editor, 1)
        if "path" in self.kind:
            browse = QToolButton()
            browse.setText("Browse…")
            browse.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
            menu = QMenu(browse)
            menu.addAction("A file…", lambda: self._browse(folder=False))
            menu.addAction("A folder…", lambda: self._browse(folder=True))
            browse.setMenu(menu)
            line.addWidget(browse)
        self.names = names
        if self.name in NAMED and isinstance(self.editor, QLineEdit):
            # one of the samples, chosen from a list (or typed: a group, run:sample, ...)
            pick = QToolButton()
            pick.setText("Samples ▾")
            pick.setToolTip(tip("choose one of the samples (those of the results open, else "
                                "[input] samples, else those the data hold); or type a name"))
            pick.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
            self.pick_menu = QMenu(pick)
            self.pick_menu.aboutToShow.connect(self._fill_pick)
            pick.setMenu(self.pick_menu)
            line.addWidget(pick)
        line.addWidget(self.reset)
        self.about = QLabel(plain(setting.text or ""))
        self.about.setWordWrap(True)
        self.about.setStyleSheet("color: palette(placeholder-text);")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 6)
        layout.addLayout(line)
        # where a file or folder setting points, in full: a short form is counted from the
        # project file's folder, which the page did not say (owner, 2026-11-13)
        self.where = None
        if "path" in self.kind and isinstance(self.editor, QLineEdit):
            self.where = QLabel()
            self.where.setWordWrap(True)
            self.where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            self.where.setToolTip(tip("the full location: a short form is counted from the "
                                      "folder that holds the project file"))
            self.editor.textEdited.connect(self._show_where)
            layout.addWidget(self.where)
        layout.addWidget(self.about)
        self._value = None

    def show_value(self, value, preset=None) -> None:
        """Show the file's value (None: not set, so the default, or the value of the file's
        ``preset`` where it sets this setting)."""
        from ..presets import NOT_SET, preset_value

        self._value = value
        is_set = value is not None
        inherited = preset_value(preset, self.name)
        if inherited is NOT_SET or isinstance(inherited, dict):
            fallback, where = self.default, "the default"
        else:
            fallback, where = _shown(inherited), f'the preset "{preset}"'
        font = self.label.font()
        font.setBold(is_set)
        self.label.setFont(font)
        self.reset.setEnabled(is_set)
        self.reset.setText("Default" if where == "the default" else "Preset")
        self.reset.setToolTip(tip(f"back to {where} ({fallback}): the line gets a # in front"))
        self.editor.blockSignals(True)
        if isinstance(self.editor, OrderedList):
            self.editor.set_items([str(v) for v in value] if isinstance(value, list) else [])
        elif isinstance(self.editor, QCheckBox):
            # a true/false setting whose default is neither (unset: decided from the data) is
            # a third state, half ticked, not an unticked box (audit of 2026-11-15, B-15)
            unset = fallback not in ("true", "false")
            self.editor.setTristate(unset)
            if is_set:
                self.editor.setCheckState(Qt.CheckState.Checked if value
                                          else Qt.CheckState.Unchecked)
            elif unset:
                self.editor.setCheckState(Qt.CheckState.PartiallyChecked)
            else:
                self.editor.setChecked(fallback == "true")
        elif isinstance(self.editor, QComboBox):
            text = value if is_set else fallback
            for i in range(self.editor.count() - 1, -1, -1):  # an earlier file's odd value
                if self.editor.itemData(i, Qt.ItemDataRole.UserRole) == "unknown":
                    self.editor.removeItem(i)
            index = self.editor.findText(str(text))
            if index < 0 and is_set:
                # the file's value is none of the choices (a misspelt format): shown as such,
                # not as the first choice (audit of 2026-11-15, B-12)
                self.editor.addItem(f"{text} (not one of the choices)")
                index = self.editor.count() - 1
                self.editor.setItemData(index, "unknown", Qt.ItemDataRole.UserRole)
            self.editor.setCurrentIndex(max(index, 0))
        else:
            self.editor.setPlaceholderText(
                fallback if where == "the default" else f"{fallback} (preset {preset})")
            self.editor.setText("" if not is_set else _shown(value))
        self.editor.blockSignals(False)
        if self.where is not None:
            self._show_where(self.editor.text())

    def _show_where(self, text: str) -> None:
        """The full location ``text`` (or the default, when empty) points to, under the box;
        nothing for a setting left unset, or true/false."""
        where = full_location(text.strip() or self.editor.placeholderText(), self.project_dir)
        self.where.setText("" if where is None else f"→ {where}")
        self.where.setHidden(where is None)

    def _fill_pick(self) -> None:
        """The samples to choose from, when the menu opens (the results or data may have
        changed since the page was shown)."""
        self.pick_menu.clear()
        names = self.names() if self.names else []
        if not names:
            self.pick_menu.addAction("no samples found yet: type a name").setEnabled(False)
        for name in names:
            self.pick_menu.addAction(name, lambda n=name: self._picked(n))

    def _picked(self, name: str) -> None:
        self.editor.setText(name)
        self.edited.emit(self.name, _quoted(name))

    def _ordered(self, items: list) -> None:
        from ..config import toml_value

        self.edited.emit(self.name, toml_value(list(items)) if items else None)

    def _state_changed(self, state: int) -> None:
        state = Qt.CheckState(state)
        if state == Qt.CheckState.PartiallyChecked:  # the third state: unset
            self.edited.emit(self.name, None)
            return
        self.edited.emit(self.name, "true" if state == Qt.CheckState.Checked else "false")

    def _chosen(self, index: int) -> None:
        if self.editor.itemData(index, Qt.ItemDataRole.UserRole) == "unknown":
            return  # the file's own odd value, shown: nothing to write
        text = self.editor.itemText(index)
        if text == NO_PRESET:  # the preset list's "none": the setting goes
            self.edited.emit(self.name, None)
            return
        self.edited.emit(self.name, _quoted(text))

    def _typed(self) -> None:
        raw = self.editor.text().strip()
        now = "" if self._value is None else _shown(self._value)
        if raw == now:
            return
        if not raw:
            self.edited.emit(self.name, None)
        elif self.kind in ("text", "path"):
            if len(raw) > 1 and raw[0] == raw[-1] == '"':  # typed as the File tab shows it
                raw = raw[1:-1]
            self.edited.emit(self.name, _quoted(raw))  # text, even when it looks like a number
        else:
            self.edited.emit(self.name, raw)

    def _browse(self, folder: bool) -> None:
        start = str(self.project_dir or "")
        if folder:
            chosen = QFileDialog.getExistingDirectory(self, self.name, start)
        else:
            chosen, _ = QFileDialog.getOpenFileName(self, self.name, start)
        if chosen:
            self.edited.emit(self.name, _quoted(relative(Path(chosen), self.project_dir)))


# list settings whose order matters, edited as a list with up and down
ORDERED = ("analysis.samples",)
# settings naming one sample: a list of the samples beside the box (the window's samples)
NAMED = ("analysis.reference",)
# settings that are a value or a table of their own (one FASTA for every sample, or one per
# sample: owner, 2026-11-05): the value's row stays on its table's page, the table has a page,
# and writing one form takes the other out of the file (TOML holds one)
BOTH_FORMS = {"analysis.fasta": "one file per sample",
              "input.pooled_classes": "each class's records named"}
# a value or a table, as TOML holds one: [run] controls ("auto", false) or [run.controls]
VALUE_OR_TABLE = (*BOTH_FORMS, "run.controls")
# tables whose values are files: shown and typed without quotes, with Browse
PATH_TABLES = ("analysis.fasta",)
PATH_KEYS = ("path", "file", "fasta")  # columns of a list of tables that hold a file (Browse)
# the scan formats' tables, switched off when a folder format is chosen
SCAN_TABLES = ("input.target", "input.scans", "input.runs", "input.fragments")
# tables whose values are lists of names: shown and typed as names separated by commas
NAME_LIST_TABLES = ("input.pooled_classes",)


class OrderedList(QWidget):
    """A list whose order matters (``[analysis] samples``: the order of every figure): its
    items, ↑ and ↓ to move the selected one, Remove, and a box to add one, offering the names
    ``names()`` gives (the window's samples, :meth:`MainWindow.sample_names`) that the list does
    not hold yet.
    Emits :attr:`changed` with the items after every change."""

    changed = Signal(list)

    def __init__(self, names=None):
        super().__init__()
        self.names = names
        self.list = QListWidget()
        self.list.setMaximumHeight(110)
        self.up = QPushButton("↑")
        self.down = QPushButton("↓")
        self.remove = QPushButton("Remove")
        for button, words in ((self.up, "move the selected one up"),
                            (self.down, "move the selected one down"),
                            (self.remove, "remove the selected one")):
            button.setToolTip(tip(words))
        self.up.clicked.connect(lambda: self._move(-1))
        self.down.clicked.connect(lambda: self._move(1))
        self.remove.clicked.connect(self._remove)
        self.add_box = NoWheelComboBox()
        self.add_box.setEditable(True)
        self.add_box.setToolTip(tip("a sample to add: chosen (the results' samples, else "
                                    "[input] samples, else those the data hold), or typed"))
        self.add_button = QPushButton("Add")
        self.add_button.clicked.connect(self._add)
        side = QVBoxLayout()
        for button in (self.up, self.down, self.remove):
            side.addWidget(button)
        side.addStretch()
        top = QHBoxLayout()
        top.addWidget(self.list, 1)
        top.addLayout(side)
        add = QHBoxLayout()
        add.addWidget(self.add_box, 1)
        add.addWidget(self.add_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(top)
        layout.addLayout(add)

    def items(self) -> list[str]:
        return [self.list.item(i).text() for i in range(self.list.count())]

    def set_items(self, items: list[str]) -> None:
        row = self.list.currentRow()
        self.list.clear()
        self.list.addItems(items)
        if 0 <= row < len(items):
            self.list.setCurrentRow(row)
        self._offer()

    def _offer(self) -> None:
        """The names the add box offers: the samples ``names()`` gives (the results', else
        ``[input] samples``, else those the data hold) not in the list."""
        held = set(self.items())
        names = [n for n in (self.names() if self.names else []) if n not in held]
        self.add_box.blockSignals(True)
        self.add_box.clear()
        self.add_box.addItems(names)
        self.add_box.setCurrentText("")
        self.add_box.blockSignals(False)

    def showEvent(self, event):  # noqa: N802 - Qt's name
        super().showEvent(event)
        self._offer()  # the results open may have changed

    def _move(self, step: int) -> None:
        row = self.list.currentRow()
        items = self.items()
        to = row + step
        if row < 0 or not 0 <= to < len(items):
            return
        items[row], items[to] = items[to], items[row]
        self.set_items(items)
        self.list.setCurrentRow(to)
        self.changed.emit(items)

    def _remove(self) -> None:
        row = self.list.currentRow()
        if row >= 0:
            items = self.items()
            del items[row]
            self.set_items(items)
            self.changed.emit(items)

    def _add(self) -> None:
        name = self.add_box.currentText().strip()
        items = self.items()
        if name and name not in items:
            items.append(name)
            self.set_items(items)
            self.changed.emit(items)


def _quoted(text: str) -> str:
    from ..config import toml_value

    return toml_value(text)


def full_location(text: str, folder: Path | None) -> Path | None:
    """Where a path setting's ``text`` points: as written when it is a full location, else
    counted from ``folder`` (the project file's), as hxex reads it (``~`` the home folder).
    None for no path: empty, unset (``(unset)``), a preset's value, or true/false."""
    text = text.strip().strip('"').strip("'")
    if not text or text.startswith("(") or text.lower() in ("true", "false") or " (preset" in text:
        return None
    path = Path(text).expanduser()
    if not path.is_absolute():
        if folder is None:
            return None
        path = folder / path
    return Path(os.path.normpath(path))


def relative(path: Path, folder: Path | None) -> str:
    """``path`` as a project file writes it: relative to the project's folder when inside it
    (forward slashes, so the file works on every system), else as it is."""
    if folder is not None:
        try:
            return path.resolve().relative_to(folder.resolve()).as_posix() or "."
        except ValueError:
            pass
    return str(path)


class ProjectEditor(QWidget):
    """The project file as a form. :meth:`open` shows a file; every change is written at once."""

    changed = Signal()  # the file changed (from the form or outside)

    def __init__(self, parent=None):
        super().__init__(parent)
        from .._reference import tables

        # [analysis.groups]: a page listing the groups, then a page per group (named by the
        # group; PLAN Next steps 38, step 4), built from the reference's NAME tables
        every = tables()
        self.group_tables = {t.name: t for t in every
                             if t.name.startswith("analysis.groups.NAME")}
        self.tables = [t for t in every if t.name not in self.group_tables]
        self.groups: list[str] = []  # the groups the list of tables shows
        # the samples of the results open, offered where a setting lists samples (the window
        # sets it; none: typed)
        self.sample_names = None
        self.path: Path | None = None
        self.values: dict[str, object] = {}
        self.on: set[str] = set()
        self.rows: dict[str, SettingRow] = {}
        self.switch: QCheckBox | None = None  # the shown table's on/off switch
        # [run.controls]'s page: "[run] controls = false" and the state in words
        self.controls_off: QCheckBox | None = None
        self.controls_state: QLabel | None = None
        self.list_editor: ListEditor | NamesEditor | ColoursEditor | None = None
        self._shown_format: str | None = None
        self.watched = WatchedFile(self, self._file_changed)
        # every change the window makes, to undo and redo (owner: settings are easily changed
        # by accident, especially when starting out); for this file, this session
        self.undo_steps: list[Step] = []
        self.redo_steps: list[Step] = []
        self.last_change = QLabel()
        self.last_change.setWordWrap(True)
        self.last_change.setStyleSheet("color: palette(placeholder-text);")
        self.undo_button = QPushButton("Undo")
        self.undo_button.clicked.connect(self.undo)
        self.redo_button = QPushButton("Redo")
        self.redo_button.clicked.connect(self.redo)
        for keys, slot in ((QKeySequence.StandardKey.Undo, self.undo),
                           (QKeySequence.StandardKey.Redo, self.redo)):
            shortcut = QShortcut(keys, self)
            shortcut.setContext(Qt.ShortcutContext.WidgetWithChildrenShortcut)
            shortcut.activated.connect(slot)

        self.problem = QLabel()
        self.problem.setWordWrap(True)
        self.problem.setStyleSheet(f"color: {ERROR_COLOUR};")
        self.problem.hide()
        self.search = QLineEdit()
        self.search.setPlaceholderText("Find a setting (name or description)")
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(self._show_page)
        self.every_format = QCheckBox("Show the input settings of every format")
        self.every_format.toggled.connect(self._show_page)

        self.list = QListWidget()
        self._fill_list()
        self.list.currentRowChanged.connect(self._show_page)
        self.page = QWidget()
        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setWidget(self.page)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.list)
        split.addWidget(self.scroll)
        split.setStretchFactor(1, 1)
        split.setChildrenCollapsible(False)  # a panel dragged to nothing left no trace
        split.setSizes([240, 900])
        top = QHBoxLayout()
        top.addWidget(self.search, 1)
        top.addWidget(self.every_format)
        changes = QHBoxLayout()
        changes.addWidget(self.last_change, 1)
        changes.addWidget(self.undo_button)
        changes.addWidget(self.redo_button)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.problem)
        layout.addLayout(top)
        layout.addLayout(changes)
        layout.addWidget(split, 1)
        self._show_steps()
        self.setEnabled(False)

    def _fill_list(self) -> None:
        """The list of tables, with a page for each group of ``self.groups`` after
        ``[analysis.groups]``."""
        self.list.clear()
        for table in self.tables:
            top = "." not in table.name  # [input], [run], [analysis], ...: bold, a gap above
            if top and self.list.count():
                gap = QListWidgetItem()
                gap.setFlags(Qt.ItemFlag.NoItemFlags)  # not selectable: the arrow keys skip it
                gap.setSizeHint(QSize(0, GROUP_GAP))
                self.list.addItem(gap)
            item = QListWidgetItem(table.heading)
            item.setData(Qt.ItemDataRole.UserRole, table.name)
            if top:
                font = item.font()
                font.setBold(True)
                item.setFont(font)
            self.list.addItem(item)
            if table.name == "analysis.groups":
                for group in self.groups:
                    item = QListWidgetItem(f"    [analysis.groups.{group}]")
                    item.setData(Qt.ItemDataRole.UserRole, f"analysis.groups.{group}")
                    item.setToolTip(tip(f"group {group}: its reference, samples, regions, and "
                                        "sites"))
                    self.list.addItem(item)

    def _groups_changed(self) -> bool:
        """Show the file's groups in the list of tables (True when they changed: the page
        shown is then made again, the same table's where it is still there, else the groups'
        page)."""
        from .group_editor import file_groups

        groups = list(file_groups(self))
        if groups == self.groups:
            return False
        item = self.list.currentItem()
        shown = item.data(Qt.ItemDataRole.UserRole) if item is not None else None
        self.groups = groups
        self.list.blockSignals(True)
        self._fill_list()
        names = [self.list.item(i).data(Qt.ItemDataRole.UserRole)
                 for i in range(self.list.count())]
        if shown is not None:
            if shown not in names and str(shown).startswith("analysis.groups."):
                shown = "analysis.groups"
            if shown in names:
                self.list.setCurrentRow(names.index(shown))
        self.list.blockSignals(False)
        return True

    # --- the file ----------------------------------------------------------------------------

    def open(self, path: Path | None) -> None:
        if path != self.path:  # another file: its own changes only
            self.undo_steps, self.redo_steps = [], []
        self.path = path
        self._show_steps()
        self.setEnabled(path is not None)
        self.watched.watch(path)
        self.reload()
        if self.list.currentRow() < 0:
            self.show_table("input")

    def show_table(self, name: str) -> None:
        """Show the page of the table ``name`` (``"run.controls"``)."""
        for i in range(self.list.count()):
            if self.list.item(i).data(Qt.ItemDataRole.UserRole) == name:
                self.list.setCurrentRow(i)
                return
        raise KeyError(name)

    def reload(self) -> None:
        """Read the file again and show its values and its problem, if any."""
        import tomllib

        from ..project_edit import file_problem, live_settings

        self.values, self.on = {}, set()
        problem = None
        if self.path is not None:
            try:
                self.values, self.on = live_settings(self.path.read_text(encoding="utf-8-sig"))
            except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError):
                pass
            problem = file_problem(self.path)
        self.problem.setText(f"The project file has a problem: {problem}" if problem else "")
        self.problem.setVisible(bool(problem))
        if self._groups_changed():
            self._show_page()
            return
        if self.list_editor is not None:
            self.list_editor.fill()
        elif not self.rows or self.format != self._shown_format:
            self._show_page()  # the format decides which input settings are shown
            return
        for name, row in self.rows.items():  # in place: the scroll position and focus stay
            row.show_value(self.values.get(name), self.values.get("preset"))
        if self.switch is not None:
            self.switch.blockSignals(True)
            self.switch.setChecked(self.switch.property("table") in self.on)
            self.switch.blockSignals(False)
        self._show_controls_state()

    @contextlib.contextmanager
    def own_write(self, record: bool = True):
        """The window writing the project file itself: not watched meanwhile (on Windows a
        watched file could not be replaced), watched again after. With ``record``, a change is
        kept for Undo (the file's bytes before and after); the block may name it, setting
        ``.what`` of the step it is given."""
        step = Step("a change to the project file", self._bytes(), b"")
        with self.watched.paused():
            yield step
        step.after = self._bytes()
        if record and step.after != step.before:
            self.undo_steps.append(step)
            self.redo_steps.clear()
            self._show_steps()

    def _bytes(self) -> bytes:
        try:
            return self.path.read_bytes() if self.path is not None else b""
        except OSError:
            return b""

    def undo(self) -> bool:
        """Put the project file back as it was before the last change the window made (False,
        said, when there is none, or the file changed elsewhere since)."""
        return self._step_back(self.undo_steps, self.redo_steps, "undone")

    def redo(self) -> bool:
        """Make again the change last undone."""
        return self._step_back(self.redo_steps, self.undo_steps, "redone")

    def _step_back(self, take: list, give: list, word: str) -> bool:
        if not take or self.path is None:
            return False
        step = take[-1]
        now, want = (step.after, step.before) if word == "undone" else (step.before, step.after)
        if self._bytes() != now:
            self.problem.setText(
                "The project file was changed since then by something other than this editor (a "
                "text editor, hxex set, or the review panel naming your review table): not "
                f"{word}, so that change is kept. Undo works again for changes made from now "
                "on.")
            self.problem.show()
            self.undo_steps, self.redo_steps = [], []
            self._show_steps()
            return False
        with self.own_write(record=False):
            self.path.write_bytes(want)
        take.pop()
        give.append(step)
        log.info("project file: %s: %s", word, step.what)
        self._show_steps()
        self._after_change()
        return True

    def _show_steps(self) -> None:
        last = self.undo_steps[-1].what if self.undo_steps else ""
        self.last_change.setText(f"Last change: {last}" if last else
                                 "No change made in this window yet.")
        self.undo_button.setEnabled(bool(self.undo_steps))
        self.undo_button.setToolTip(tip(f"Undo: {last} (Ctrl+Z)" if last else "nothing to undo"))
        nxt = self.redo_steps[-1].what if self.redo_steps else ""
        self.redo_button.setEnabled(bool(self.redo_steps))
        self.redo_button.setToolTip(
            tip(f"Redo: {nxt} (Ctrl+Shift+Z)" if nxt else "nothing to redo"))

    def _file_changed(self, path: str) -> None:
        # changed by another program (the watcher watches a replaced file again itself)
        self.reload()
        self.changed.emit()

    @property
    def format(self) -> str:
        return str(self.values.get("input.format", "specexport"))

    # --- the page ----------------------------------------------------------------------------

    def _show_page(self, *_) -> None:
        old = self.scroll.takeWidget()
        if old is not None:
            old.deleteLater()
        self.rows, self.switch, self.list_editor = {}, None, None
        self.controls_off = self.controls_state = None
        self._shown_format = self.format
        self.page = QWidget()
        form = QVBoxLayout(self.page)
        query = self.search.text().strip().lower()
        if query:
            shown = [(t, s) for t in self.tables if not t.array for s in t.settings
                     if query in f"{t.name}.{s.key}".lower() or query in (s.text or "").lower()]
            form.addWidget(_heading(f"{len(shown)} setting(s) found"))
            box = _form()
            for table, setting in shown:
                self._add_row(box, table, setting, prefix=True)
            form.addLayout(box)
        else:
            item = self.list.currentItem()
            if item is not None:
                self._table_page(form, item.data(Qt.ItemDataRole.UserRole))
        form.addStretch()
        self.scroll.setWidget(self.page)

    def _table_page(self, form: QVBoxLayout, name: str) -> None:
        from ..project_edit import SWITCHABLE

        if name.startswith("analysis.groups."):  # a group's page: named by the group
            self._group_page(form, name)
            return
        table = next(t for t in self.tables if t.name == name)
        form.addWidget(_heading(table.heading))
        if table.intro:
            form.addWidget(_note(plain(table.intro)))
        if name == "run.controls":  # on by itself when the data hold the controls
            self.controls_state = _note("")
            form.addWidget(self.controls_state)
        if name == "analysis.groups":
            self._group_page(form, name)
            return
        if name in SWITCHABLE:
            words = (f"Use {table.heading} (setting any of its settings switches it on)"
                     if name != "run.controls" else
                     "Always on, with these settings (setting any of them switches this on)")
            switch = QCheckBox(words)
            switch.setChecked(name in self.on)
            switch.setProperty("table", name)
            switch.toggled.connect(lambda on, n=name: self._switch(n, on))
            form.addWidget(switch)
            self.switch = switch
        if name == "run.controls":
            off = QCheckBox("Off, whatever the data hold ([run] controls = false)")
            off.toggled.connect(lambda on: self._edit("run.controls", "false" if on else None))
            form.addWidget(off)
            self.controls_off = off
            self._show_controls_state()
        if table.array:
            self.list_editor = ListEditor(self, table)
            form.addWidget(self.list_editor)
            return
        nested = self._nested_note(name)
        if not table.settings:
            self.list_editor = (ColoursEditor if name == "analysis.colours" else
                                NamesEditor)(self, table)
            form.addWidget(self.list_editor)
            if nested is not None:
                form.addWidget(nested)
            return
        if nested is not None:
            form.addWidget(nested)
        names = {t.name for t in self.tables}  # a key that is a table has a page of its own
        settings = [s for s in table.settings
                    if f"{name}.{s.key}" not in names or f"{name}.{s.key}" in BOTH_FORMS]
        if name == "analysis" and self.groups:
            form.addWidget(_note(
                f"Groups of samples ({', '.join(self.groups)}): each group names its own "
                "reference and samples on its page under [analysis.groups], so reference and "
                "samples here are not used (and refused while they are set)."))
        if name == "input" and not self.every_format.isChecked():
            hidden = [s for s in settings if not applies(s, self.format)]
            settings = [s for s in settings if applies(s, self.format)]
            if hidden:
                form.addWidget(_note(f"{len(hidden)} setting(s) of other formats hidden."))
        box = _form()
        for setting in settings:
            self._add_row(box, table, setting)
        form.addLayout(box)

    def _nested_note(self, name: str) -> QLabel | None:
        """The tables the file nests under ``name`` that are not pages of their own (a sample's
        or run's own settings: ``[analysis.labelling.D109H]``), listed so that they are not
        invisible from the form (audit of 2026-11-15, B-10); None without any."""
        from ..config import toml_value

        known = {t.name for t in self.tables}
        prefix = name + "."
        found: dict[str, list[str]] = {}
        for key, value in self.values.items():
            if not key.startswith(prefix) or "." not in key[len(prefix):]:
                continue
            first = key[len(prefix):].split(".", 1)[0]
            if f"{name}.{first}" in known:
                continue
            try:
                shown = toml_value(value)
            except TypeError:
                shown = str(value)
            found.setdefault(first, []).append(f"{key[len(prefix) + len(first) + 1:]} = {shown}")
        notes = []
        if found:
            lines = [f"[{name}.{sub}] " + ", ".join(items)
                     for sub, items in sorted(found.items())]
            notes.append("Also in the file, for one sample or run each (this page does not "
                         "edit them; a text editor does; they override the settings above for "
                         "it): " + "; ".join(lines))
        return _note(" ".join(notes)) if notes else None

    def _group_page(self, form: QVBoxLayout, name: str) -> None:
        """The ``[analysis.groups]`` page (the groups, to add, rename, and remove) or one
        group's page (:mod:`hxex.gui.group_editor`)."""
        from .group_editor import GroupPage, GroupsEditor

        if name == "analysis.groups":
            self.list_editor = GroupsEditor(self)
        else:
            group = name.split(".", 2)[2]
            form.addWidget(_heading(f"[analysis.groups.{group}]"))
            self.list_editor = GroupPage(self, group, self.group_tables)
        form.addWidget(self.list_editor)

    def _add_row(self, layout: QFormLayout, table, setting, prefix: bool = False) -> None:
        row = SettingRow(table.name, setting, self.path.parent if self.path else None,
                         names=self.sample_names)
        row.show_value(self.values.get(row.name), self.values.get("preset"))
        if row.name in BOTH_FORMS and isinstance(row.editor, QLineEdit):
            entries = [k for k in self.values if k.startswith(row.name + ".")]
            row.editor.setPlaceholderText(
                f"{BOTH_FORMS[row.name]} ({len(entries)} set): the [{row.name}] page; a value "
                "typed here replaces them" if entries else row.default)
        row.edited.connect(self._edit)
        self.rows[row.name] = row
        if prefix:
            row.label.setText(row.name)
        layout.addRow(row.label, row)

    # --- changes -----------------------------------------------------------------------------

    def other_format_settings(self, fmt: str) -> list[str]:
        """The input settings the file sets that the format ``fmt`` does not use."""
        table = next(t for t in self.tables if t.name == "input")
        return [f"input.{s.key}" for s in table.settings
                if f"input.{s.key}" in self.values and not applies(s, fmt)]

    def other_format_tables(self, fmt: str) -> list[str]:
        """The input tables the file has (switched on) that the format ``fmt`` does not use:
        the scan formats' ``[input.target]``, ``[input.scans]``, ``[[input.runs]]`` and
        ``[[input.fragments]]`` when a folder format is chosen (audit of 2026-11-15, B-9: they
        were left on, and the file then refused to load)."""
        scan = fmt in _FORMAT_GROUPS["scan"]
        return [] if scan else [t for t in SCAN_TABLES if t in self.on]

    def confirm_switch_off(self, fmt: str, names: list[str]) -> bool:
        """Ask before the settings and tables ``names`` of the old format are switched off."""
        from PySide6.QtWidgets import QMessageBox

        answer = QMessageBox.question(
            self, "Change the input format?",
            f"{', '.join(names)} {'is' if len(names) == 1 else 'are'} not used by {fmt}. "
            "Switch them off (#~ in front of their lines, so they can be switched on again) "
            f"and change the format to {fmt}?")
        return answer == QMessageBox.StandardButton.Yes

    def _edit(self, setting: str, value) -> None:
        from ..config import ProjectError
        from ..project_edit import set_settings

        if self.path is None:
            return
        changes = [(setting, value)]
        table_off = None  # a table form switched off before the value is written
        for both in VALUE_OR_TABLE:  # one form replaces the other (said in the log)
            entries = [k for k in self.values if k.startswith(both + ".")]
            if setting == both and value is not None and (entries or both in self.on):
                table_off = both
            elif (setting.startswith(both + ".") and value is not None
                  and self.values.get(both) is not None):
                changes = [(both, None)] + changes
        tables_off: list[str] = []  # the old format's tables, switched off with its settings
        if setting == "input.format" and value is not None:
            fmt = value.strip('"')
            others = self.other_format_settings(fmt)
            tables_off = self.other_format_tables(fmt)
            if others or tables_off:
                shown = others + [f"[{t}]" for t in tables_off]
                if not self.confirm_switch_off(fmt, shown):
                    self.rows[setting].show_value(self.values.get(setting),
                                                  self.values.get("preset"))
                    return
                changes = [(name, None) for name in others] + changes
        try:
            with self.own_write() as step:
                said = ""
                if table_off is not None:
                    from ..project_edit import switch_table

                    said = switch_table(self.path, table_off, False, unfinished=True)
                    log.info("%s (%s replaces it)", said, setting)
                done = set_settings(self.path, changes, unfinished=True)
                for name in tables_off:  # after the format: the file is checked for it
                    from ..project_edit import switch_table

                    said = "; ".join(filter(None, [
                        said, switch_table(self.path, name, False, any_table=True,
                                           unfinished=True)]))
                step.what = "; ".join([said] * bool(said) + [
                    _change_words(c) for c in done if not c.unchanged])
        except ProjectError as exc:
            log.warning("%s", exc)
            self.problem.setText(str(exc))
            self.problem.show()
            row = self.rows.get(setting)
            if row is not None:
                # as the file still has it
                row.show_value(self.values.get(setting), self.values.get("preset"))
            self._show_controls_state()
            return
        for change in done:
            log.info("%s", change.describe())
        self._after_change()

    def write(self, setting: str, value) -> None:
        """Set one setting (None: back to its default), as a row of the form does."""
        self._edit(setting, value)

    def run(self, change, *args) -> bool:
        """Make a change to a list of tables (:mod:`hxex.project_edit`'s ``set_entry``,
        ``add_entry``, ``remove_entry`` or ``move_entry``) or to the groups (``add_group``,
        ``rename_group``, ``remove_group``) and show the result; False when it was refused
        (said above the form)."""
        from ..config import ProjectError

        if self.path is None:
            return False
        try:
            with self.own_write() as step:
                said = change(self.path, *args, unfinished=True)
                step.what = str(said)
            log.info("%s", said)
        except ProjectError as exc:
            log.warning("%s", exc)
            self.problem.setText(str(exc))
            self.problem.show()
            if self.list_editor is not None:
                self.list_editor.fill()  # as the file still has it
            return False
        self._after_change()
        return True

    def _switch(self, table: str, on: bool) -> None:
        from ..config import ProjectError
        from ..project_edit import set_settings, switch_table

        try:
            with self.own_write() as step:
                if on and table in VALUE_OR_TABLE and self.values.get(table) is not None:
                    set_settings(self.path, [(table, None)], unfinished=True)  # one form
                said = switch_table(self.path, table, on, unfinished=True)
                step.what = str(said)
            log.info("%s", said)
        except ProjectError as exc:
            log.warning("%s", exc)
            self.problem.setText(str(exc))  # as the other refusals (audit, B-16)
            self.problem.show()
            if self.switch is not None:  # the box as the file still has it
                self.switch.blockSignals(True)
                self.switch.setChecked(table in self.on)
                self.switch.blockSignals(False)
            return
        self._after_change()

    def _show_controls_state(self) -> None:
        """On [run.controls]'s page: whether the correction is automatic, always on or off, from
        the file, and the "off" box to match."""
        if self.controls_state is None:
            return
        value = self.values.get("run.controls")
        if value is False:
            text = "Now: off ([run] controls = false): the values stay in measured deuterons."
        elif "run.controls" in self.on or value is True:
            text = "Now: always on, with the settings below."
        else:
            text = ("Now: automatic. With this table off, the back-exchange correction is on, "
                    "with the settings below at their defaults, when the data hold "
                    "undeuterated and fully deuterated controls of the peptides, and off "
                    "otherwise; hxex check and the run's log say which. Check d2o_fraction: "
                    "the default is 0.9.")
        self.controls_state.setText(text)
        if self.controls_off is not None:
            self.controls_off.blockSignals(True)
            self.controls_off.setChecked(value is False)
            self.controls_off.blockSignals(False)

    def _after_change(self) -> None:
        # the watcher reports the change too, but not at once: show it now
        self.reload()
        self.changed.emit()


def _change_words(change) -> str:
    """A setting's change in a few words: ``[analysis] reference: "WT" -> "D109H"``."""
    table, _, key = change.setting.rpartition(".")
    name = f"[{table}] {key}" if table else key
    before = change.before if change.before is not None else "default"
    after = change.after if change.after is not None else "default"
    return f"{name}: {before} → {after}"


def _written(kind: str, raw: str) -> str:
    """What the user typed, as the TOML text to write: text kinds always as text."""
    return _quoted(raw) if kind in ("text", "path") else raw


class ListEditor(QWidget):
    """A list of tables (``[[input.runs]]``, ...): one row per entry, one column per setting.
    A changed cell is written at once to that entry's lines; an emptied cell switches the
    setting off."""

    def __init__(self, owner: ProjectEditor, table):
        super().__init__()
        self.owner, self.table = owner, table
        self.keys = [s.key for s in table.settings]
        self.kinds = {s.key: s.kind for s in table.settings}
        self.grid = QTableWidget(0, len(self.keys))
        # Ctrl+C copies every selected cell (Qt's own copied only the current one; owner,
        # 2026-11-09), as the Tables view's does
        install_copy(self.grid, self.copy_selection)
        self.grid.setHorizontalHeaderLabels(self.keys)
        for c, s in enumerate(table.settings):
            self.grid.horizontalHeaderItem(c).setToolTip(tip(plain(s.text or "")))
        self.grid.verticalHeader().setVisible(True)
        self.grid.cellChanged.connect(self._changed)
        self.grid.setMinimumHeight(220)
        self.grid.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.grid.customContextMenuRequested.connect(self._menu)
        add = QPushButton("Add an entry")
        add.clicked.connect(self.add)
        self.remove = QPushButton("Remove the selected entry")
        self.remove.clicked.connect(self.remove_selected)
        # the order is the outputs' (the regions' bars and table, say; owner, 2026-11-13)
        self.up = QPushButton("↑")
        self.up.setToolTip(tip("move the selected entry up: the outputs follow this order"))
        self.up.clicked.connect(lambda: self.move(-1))
        self.down = QPushButton("↓")
        self.down.setToolTip(tip("move the selected entry down: the outputs follow this order"))
        self.down.clicked.connect(lambda: self.move(1))
        self.browse = QPushButton("Browse for the selected cell…")
        self.browse.setToolTip(tip("a file or folder for a cell of a path column"))
        self.browse.clicked.connect(self._browse)
        # a run is a file, or a Waters .raw folder that hxex converts with msConvert
        self.browse_folder = None
        if table.name == "input.runs":
            self.browse_folder = QPushButton("Choose a Waters .raw folder…")
            self.browse_folder.setToolTip(tip("a Waters .raw folder for the selected run's path "
                                              "(converted with msConvert: [input] msconvert)"))
            self.browse_folder.clicked.connect(lambda: self._browse(folder=True))
        buttons = QHBoxLayout()
        copy = QPushButton("Copy the table")
        copy.setToolTip(tip("every entry, with the column names, as a spreadsheet pastes it"))
        copy.clicked.connect(self.copy_table)
        for b in (add, self.remove, self.up, self.down, self.browse, self.browse_folder, copy):
            if b is not None:
                buttons.addWidget(b)
        buttons.addStretch()
        about = QFormLayout()
        for s in table.settings:
            text = QLabel(plain(s.text or ""))
            text.setWordWrap(True)
            name = QLabel(s.key)
            name.setFont(fixed_font())
            about.addRow(name, text)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(buttons)
        layout.addWidget(self.grid)
        layout.addWidget(_note("One row per entry; type in a cell and press Enter to write it, "
                               "empty a cell to switch that setting off. The columns:"))
        layout.addLayout(about)
        self.fill()

    def entries(self) -> list[dict]:
        from ..project_edit import list_entries

        if self.owner.path is None:
            return []
        try:
            return list_entries(self.owner.path.read_text(encoding="utf-8-sig"), self.table.name)
        except Exception:  # noqa: BLE001 - a file that does not read shows no entries
            return []

    def fill(self) -> None:
        entries = self.entries()
        self.grid.blockSignals(True)
        self.grid.setRowCount(len(entries))
        for r, entry in enumerate(entries):
            for c, key in enumerate(self.keys):
                value = entry.get(key)
                self.grid.setItem(r, c, QTableWidgetItem("" if value is None else _shown(value)))
        self.grid.blockSignals(False)
        self.grid.resizeColumnsToContents()
        self.remove.setEnabled(bool(entries))
        for b in (self.up, self.down):
            b.setEnabled(len(entries) > 1)

    # --- copying ---------------------------------------------------------------------------

    def _cell(self, row: int, column: int) -> str:
        item = self.grid.item(row, column)
        return "" if item is None else item.text()

    def copied_text(self) -> str:
        """The selected cells as a spreadsheet takes them (the block from the first selected
        row and column to the last; every cell selected: the column names first; nothing
        selected: the current row with the names), by :func:`hxex.gui.table_copy.selection_text`."""
        return selection_text(self.grid, self._cell, self.keys)

    def table_text(self) -> str:
        """Every entry with the column names, tab-separated."""
        return block_text([self.keys] + [[self._cell(r, c) for c in range(len(self.keys))]
                                         for r in range(self.grid.rowCount())])

    def copy_selection(self) -> None:
        set_clipboard(self.copied_text())

    def copy_table(self) -> None:
        set_clipboard(self.table_text())

    def _menu(self, pos) -> None:
        menu = QMenu(self)
        copy = menu.addAction("Copy")
        copy.setShortcut(QKeySequence(QKeySequence.StandardKey.Copy))
        copy.setEnabled(bool(self.copied_text()))
        copy.triggered.connect(self.copy_selection)
        menu.addAction("Copy the table (with the column names)").triggered.connect(
            self.copy_table)
        menu.exec(self.grid.viewport().mapToGlobal(pos))
        menu.deleteLater()

    def _changed(self, row: int, column: int) -> None:
        from ..project_edit import set_entry

        key = self.keys[column]
        raw = self.grid.item(row, column).text().strip()
        self.owner.run(set_entry, self.table.name, row, key,
                       _written(self.kinds[key], raw) if raw else None)

    def add(self) -> None:
        from ..project_edit import add_entry

        self.owner.run(add_entry, self.table.name, {})

    def remove_selected(self) -> None:
        from ..project_edit import remove_entry

        row = self.grid.currentRow()
        if row >= 0:
            self.owner.run(remove_entry, self.table.name, row)

    def move(self, step: int) -> None:
        """The selected entry one place up (``step`` -1) or down (1), in the project file; it
        stays selected."""
        from ..project_edit import move_entry

        row, column = self.grid.currentRow(), max(self.grid.currentColumn(), 0)
        if row < 0 or not 0 <= row + step < self.grid.rowCount():
            return
        self.owner.run(move_entry, self.table.name, row, step)
        if self.grid.rowCount() > row + step:
            self.grid.setCurrentCell(row + step, column)

    def _browse(self, folder: bool = False) -> None:
        row, column = self.grid.currentRow(), self.grid.currentColumn()
        as_folder = folder
        if as_folder:  # a Waters .raw folder: always the run's path
            column = self.keys.index("path") if "path" in self.keys else -1
        if row < 0 or column < 0 or self.keys[column] not in PATH_KEYS:
            return  # only a column that holds a file (audit of 2026-11-15, B-28)
        start = self.owner.path.parent if self.owner.path else None
        if as_folder:
            chosen = QFileDialog.getExistingDirectory(self, "Waters .raw folder", str(start or ""))
        else:
            chosen, _ = QFileDialog.getOpenFileName(self, self.keys[column], str(start or ""))
        if chosen:
            self.grid.item(row, column).setText(relative(Path(chosen), start))


class NamesEditor(QWidget):
    """A table of names chosen by the user (sample or run names, ...): a row per name, with
    its value as TOML text (``"WT"``, ``0.85``, ``{ d2o_fraction = 0.85 }``)."""

    def __init__(self, owner: ProjectEditor, table):
        super().__init__()
        self.owner, self.table = owner, table
        self.grid = QTableWidget(0, 2)
        self.grid.setHorizontalHeaderLabels(["name", "value"])
        self.grid.horizontalHeader().setStretchLastSection(True)
        self.grid.cellChanged.connect(self._changed)
        self.grid.setMinimumHeight(160)
        self.paths = table.name in PATH_TABLES  # values are files: no quotes to type, Browse
        self.lists = table.name in NAME_LIST_TABLES  # values are names, typed with commas
        self.name = QLineEdit()
        self.name.setPlaceholderText("a sample" if self.paths else
                                     "a class" if self.lists else "a new name")
        self.value = QLineEdit()
        self.value.setPlaceholderText("its FASTA file" if self.paths else
                                      "its records, separated by commas" if self.lists
                                      else "its value")
        add = QPushButton("Add")
        add.clicked.connect(self.add)
        self.remove = QPushButton("Remove the selected name")
        self.remove.clicked.connect(self.remove_selected)
        line = QHBoxLayout()
        line.addWidget(self.name)
        line.addWidget(self.value, 1)
        if self.paths:
            browse = QPushButton("Browse…")
            browse.setToolTip(tip("choose the file"))
            browse.clicked.connect(self._browse)
            line.addWidget(browse)
        line.addWidget(add)
        line.addWidget(self.remove)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addLayout(line)
        layout.addWidget(self.grid)
        self.fill()

    def items(self) -> list[tuple[str, object]]:
        prefix = self.table.name + "."
        return [(k[len(prefix):], v) for k, v in self.owner.values.items()
                if k.startswith(prefix) and "." not in k[len(prefix):]]

    def fill(self) -> None:
        items = self.items()
        self.grid.blockSignals(True)
        self.grid.setRowCount(len(items))
        for r, (name, value) in enumerate(items):
            key = QTableWidgetItem(name)
            key.setFlags(key.flags() & ~Qt.ItemFlag.ItemIsEditable)
            self.grid.setItem(r, 0, key)
            cell = QTableWidgetItem(str(value) if self.paths else
                                    ", ".join(map(str, value)) if self.lists
                                    and isinstance(value, list) else _shown(value))
            swatch = _swatch(value) if self.table.name == "analysis.colours" else None
            if swatch is not None:  # a colour shown as itself beside its name
                cell.setData(Qt.ItemDataRole.DecorationRole, swatch)
            self.grid.setItem(r, 1, cell)
        self.grid.blockSignals(False)
        self.remove.setEnabled(bool(items))

    def _toml(self, raw: str) -> str:
        """A value as written: a file in quotes (typed without them), names separated by
        commas as a list of text (typed without quotes or brackets), else as typed."""
        if self.lists:
            names = [n.strip().strip('"') for n in raw.strip("[]").split(",")]
            return "[" + ", ".join(_quoted(n) for n in names if n) + "]"
        return _quoted(raw.strip('"')) if self.paths else raw

    def _changed(self, row: int, column: int) -> None:
        from ..project_edit import key_text

        name = self.grid.item(row, 0).text()
        raw = self.grid.item(row, 1).text().strip()
        self.owner.write(f"{self.table.name}.{key_text(name)}", self._toml(raw) if raw else None)

    def add(self) -> None:
        from ..project_edit import key_text

        name, raw = self.name.text().strip(), self.value.text().strip()
        if name and raw:  # a name needing quotes ("A:WT", a space) gets them (audit, B-5)
            self.owner.write(f"{self.table.name}.{key_text(name)}", self._toml(raw))
            self.name.clear()
            self.value.clear()

    def _browse(self) -> None:
        folder = self.owner.path.parent if self.owner.path else None
        chosen, _ = QFileDialog.getOpenFileName(self, "FASTA file", str(folder or ""),
                                                "FASTA (*.fasta *.fa *.faa *.txt);;All files (*)")
        if chosen:
            self.value.setText(relative(Path(chosen), folder))

    def remove_selected(self) -> None:
        from ..project_edit import key_text

        row = self.grid.currentRow()
        if row >= 0:
            self.owner.write(f"{self.table.name}.{key_text(self.grid.item(row, 0).text())}",
                             None)


def _swatch(value):
    """A colour (``[analysis.colours]``) as Qt draws it; None for text that is no colour."""
    from matplotlib.colors import is_color_like, to_hex

    if not isinstance(value, str) or not is_color_like(value):
        return None
    return QColor(to_hex(value))


def _form() -> QFormLayout:
    box = QFormLayout()
    box.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
    return box


_LINK = re.compile(r"\[([^\]]+)\]\([^)]+\)")
_ITALIC = re.compile(r"(?<![\w*])\*(\w[^*\n]*?)\*(?![\w*])")  # *hxex*, not 2 * 3


def plain(text: str) -> str:
    """The reference's text without its Markdown: ``[Input formats](inputs.md)`` becomes
    ``Input formats``, and backticks and the italics' asterisks (``*hxex*``) go."""
    return _ITALIC.sub(r"\1", _LINK.sub(r"\1", text).replace("`", ""))


def _heading(text: str) -> QLabel:
    label = QLabel(text)
    font = label.font()
    font.setBold(True)
    font.setPointSizeF(font.pointSizeF() * 1.15)
    label.setFont(font)
    return label


def _note(text: str) -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    return label
