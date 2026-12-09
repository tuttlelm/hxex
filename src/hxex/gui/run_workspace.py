# SPDX-License-Identifier: GPL-3.0-or-later
"""The Run workspace: hxex's commands run from the window (docs/PLAN.md, "GUI", "Running
stages"). Each button runs one command on the project file as a child process
(:class:`hxex.gui.runner.CommandRun`), shows the command as it would be typed in a terminal,
its output in a console, and a progress bar; Stop stops it after the current step, and a second
press aborts. One command runs at a time. Above them, the stage row (:mod:`hxex.gui.stage_row`)
shows where the results stand, stage by stage, and what ``hxex run`` would do, with the run
buttons: Run (or Run (update) when the results are out of date; nothing asked first) and Start
again… (``--fresh``, after a question; docs/PLAN.md Next steps 40, step 4). A run, report or
analyse refusing to write over files of an output folder edited by hand offers to keep the
folder as ``NAME.N`` (``--keep-previous``) and run the command again;
when a run or report has finished, the window shows the new results.

Every command's whole output also goes to a log file beside the project file
(``hxex_logs/PROJECT_COMMAND_DATE_TIME.log``; owner: the console keeps only its last lines, and a
record outlasts the window), with the command, the folder, the hxex version, and how it ended.
Opening a project shows its last command's log in the console, and **Earlier commands** lists
the others (:mod:`hxex.gui.logs`; owner, 2026-11-08).
"""

from __future__ import annotations

import contextlib
import html
import logging
import time
from datetime import datetime
from pathlib import Path

from PySide6.QtCore import QCoreApplication, QEventLoop, QTimer, Signal
from PySide6.QtGui import QTextCursor
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from ..hooks import format_duration, format_percent
from .fonts import fixed_font
from .logs import LOG_FOLDER, CommandLog, log_name, log_text, project_logs
from .runner import CommandRun, shown_command
from .stage_row import StageRow
from .tips import tip

log = logging.getLogger(__name__)

# (button, command, what it does): the commands a project runs, in the order of a project's life
# (Run and Start again are on the stage row, :mod:`hxex.gui.stage_row`)
# Info first: what the results hold is the first thing to read on opening a project with
# results (owner, 2026-11-22)
COMMANDS = (("Info", "info", "what the results hold"),
            ("Check", "check", "check the project file and show what would be read"),
            ("Report", "report", "write the tables again (with the review applied)"),
            ("Analyse", "analyse", "compare the samples: the analysis tables and figures"))
CHANGES_RESULTS = ("run", "report")  # the window shows the results again after these
DEVICE_SETTING = "[run.fit.backend] device"  # the project file's device setting, by its name
# the commands that take --keep-previous, and the words their refusal to write over output
# edited by hand has (hxex.io.outputs.edited_refusal); any other line naming the option is not
# that refusal (audit of 2026-11-15, A-4)
REPLACEABLE = ("run", "report", "analyse")
REFUSED = "--keep-previous moves"
EDITED = "changed after hxex wrote"  # the refusal's first line, naming the files
# before the window closes (or shows another project) with a command running: stopped after
# its step, aborted when the step has not ended after STOP_WAIT_MS, killed ABORT_WAIT_MS
# after that; the window's events are handled meanwhile (audit of 2026-11-15, A-5)
STOP_WAIT_MS = 30000
ABORT_WAIT_MS = 10000
KILL_WAIT_MS = 5000


class RunWorkspace(QWidget):
    """The commands of the project shown, one at a time."""

    results_changed = Signal()  # a run or report finished: the results are new
    # a run wrote its fits (with the controls and the flags) before its population test or its
    # bootstrap: the window can show them while it goes on (owner, 2026-12-08); "test" or
    # "bootstrap", the stage still to come
    fits_written = Signal(str)
    show_setting = Signal(str)  # the user asked to change a setting (its table's name)
    # what the command is doing, in a few words, for the rest of the window (the Run tab's
    # title and the status bar: owner, 2026-11-09); "" when nothing runs
    activity = Signal(str)
    ended = Signal(str)  # a command ended: how, in words (hxex.gui.runner.outcome)

    def __init__(self, parent=None, program: list[str] | None = None):
        super().__init__(parent)
        self.project: Path | None = None
        # the window's parsed project settings (key -> value as written; Q-2); None: read
        # the file here (the workspace on its own)
        self.project_values = None
        self.args: list[str] = []
        self._extra: tuple[str, ...] = ()  # the last command's options (asked again with them)
        self.runner = CommandRun(self, program)
        self.log_file = None  # the open log of the command running
        self.log_path: Path | None = None
        self._began = 0.0
        self._ran_on: Path | None = None  # the project the command running was started for
        self._fits_stage = ""  # a run's fits written before its bootstrap (fits_written)
        self._closing = False  # waiting for the command to end before the window goes on
        self.runner.line.connect(self._line)
        self.runner.progress.connect(self._progress)
        self.runner.finished.connect(self._finished)

        self.where = QLabel("No project file open.")
        self.where.setWordWrap(True)
        self.buttons: dict[str, QPushButton] = {}
        row = QHBoxLayout()
        for text, command, words in COMMANDS:
            button = QPushButton(text)
            button.setToolTip(tip(f"hxex {command}: {words}"))
            button.clicked.connect(lambda checked=False, c=command: self.run_command(c))
            row.addWidget(button)
            self.buttons[command] = button
        row.addStretch()
        # Start again: rarely wanted, so apart at the right end, behind a warning (owner,
        # 2026-11-21)
        self.fresh_button = QPushButton("Start again…")
        self.fresh_button.setToolTip(tip(
            "hxex run --fresh: read, pick, and fit everything anew, as long as the first run, "
            "replacing the results (asks first); Run (update) is what you want after a change"))
        self.fresh_button.clicked.connect(lambda checked=False: self.start_again())
        row.addWidget(self.fresh_button)
        # where the results stand, with Run (owner, 2026-11-21)
        self.stage_row = StageRow(self)
        self.buttons["run"] = self.stage_row.run_button
        self.stage_row.run_button.clicked.connect(lambda checked=False: self.run_command("run"))
        self.stage_row.changed.connect(self._enable)
        self.device = QComboBox()
        self.device.addItems([DEVICE_SETTING, "cpu", "cuda"])
        self.device.setToolTip(tip("where the fits run (Run): the project file's "
                                   "setting first; cpu or cuda for this command only (--device)"))
        change = QPushButton("Change…")
        change.setToolTip(tip("the project file's device setting, in the Project workspace"))
        change.clicked.connect(lambda checked=False: self.show_setting.emit("run.fit.backend"))
        self.figures = QCheckBox("Report draws the figures too")
        self.figures.setToolTip(tip("hxex report hxex.toml --figures: with the [figures] settings"))
        options = QHBoxLayout()
        options.addWidget(self.device)
        options.addWidget(change)
        options.addSpacing(16)
        options.addWidget(self.figures)
        options.addStretch()

        self.command = QLineEdit()
        self.command.setReadOnly(True)
        self.command.setPlaceholderText("the command, as you would type it in a terminal")
        self.command.setFont(fixed_font())
        self.stop_button = QPushButton("Stop")
        self.stop_button.setToolTip(tip("stop after the current step (press again to abort now)"))
        self.stop_button.clicked.connect(self.stop)
        self.stop_button.setEnabled(False)
        line = QHBoxLayout()
        line.addWidget(self.command, 1)
        line.addWidget(self.stop_button)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setTextVisible(False)
        self.state = QLabel("")
        # the command's total run time, counted while it runs and kept when it ends (owner,
        # 2026-11-05)
        self.elapsed = QLabel("")
        self.elapsed.setToolTip(tip("the total run time of the command"))
        self._started_at: float | None = None
        self._clock = QTimer(self)
        self._clock.setInterval(1000)
        self._clock.timeout.connect(self._tick)
        self.console = QPlainTextEdit()
        self.console.setReadOnly(True)
        self.console.setFont(fixed_font())
        self.console.setMaximumBlockCount(20000)
        self.wrap = QCheckBox("Wrap lines")
        self.wrap.setToolTip(tip("long lines broken to the width of the console (off: one line "
                                 "each, scrolled sideways)"))
        self.wrap.toggled.connect(self._wrap)
        self.wrap.setChecked(True)
        # the project's earlier commands, from their logs (owner, 2026-11-08: reopening a project
        # showed nothing of how its last command went)
        self.history = QComboBox()
        self.history.setToolTip(tip("this project's earlier commands, newest first: choose one to "
                                    "show its output (from its log in hxex_logs, beside the "
                                    "project file)"))
        self.history.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        self.history.activated.connect(self._history_chosen)
        self._logs: list[CommandLog] = []
        self._showing_log = False  # the console shows an earlier command's log
        clear = QPushButton("Clear")
        clear.setToolTip(tip("empty the console"))
        clear.clicked.connect(self.console.clear)
        progress = QHBoxLayout()  # the bar and its words together (owner)
        progress.addWidget(self.bar, 3)
        progress.addWidget(self.elapsed)
        progress.addWidget(self.state, 2)
        bottom = QHBoxLayout()
        bottom.addWidget(QLabel("Earlier commands:"))
        bottom.addWidget(self.history)
        bottom.addStretch()
        bottom.addWidget(self.wrap)
        bottom.addWidget(clear)

        layout = QVBoxLayout(self)
        layout.addWidget(self.where)
        layout.addLayout(row)
        layout.addWidget(self.stage_row)
        layout.addLayout(options)
        layout.addLayout(line)
        layout.addLayout(progress)
        layout.addWidget(self.console, 1)
        layout.addLayout(bottom)
        self.show_project(None)

    # --- the questions (replaced in tests) -------------------------------------------------

    def ask_output_exists(self, command: str = "report", detail: str = "") -> str | None:
        """'keep-previous', or None (cancel): ``command`` refused to write over output that
        was edited by hand (``detail``: its message, naming the files)."""
        box = QMessageBox(self)
        box.setWindowTitle("Edited output")
        again = ("Keep the results and their folders under the next free name (NAME.N) and run "
                 "again? The run keeps the fits that are still up to date." if command == "run"
                 else "Keep the folder under the next free name (NAME.N) and write it again?")
        box.setText("Files hxex wrote before were changed since (opened and saved in a "
                    "spreadsheet, say), so the command stopped without touching them. " + again)
        if detail:
            box.setInformativeText(detail)
        keep = box.addButton("Keep it as NAME.N", QMessageBox.ButtonRole.AcceptRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        return "keep-previous" if box.clickedButton() is keep else None

    def ask_fresh(self) -> bool:
        """Whether to start again, after a warning of what it costs: ``hxex run --fresh`` reads,
        picks, and fits everything anew and replaces the results (``[output] keep_previous``
        keeps them as ``NAME.N`` first); what Run (update) would do instead is said beside it."""
        keep = bool(self.project_values is not None
                    and self.project_values().get("output.keep_previous") is True)
        state = self.stage_row.state
        instead = ("The results are up to date: nothing needs doing." if state is not None
                   and state.up_to_date else
                   f"Run (update) would do only what your changes touch: {state.run}."
                   if state is not None and state.run else
                   "Run (update) does only what your changes touch.")
        box = QMessageBox(self)
        box.setIcon(QMessageBox.Icon.Warning)
        box.setWindowTitle("Start again")
        box.setText("Start again from nothing? Every spectrum is read, picked, and fitted anew, "
                    "and the bootstrap is made again: this takes as long as the first run "
                    "(hours on a large project), and the fits that are still up to date are "
                    "not kept.")
        box.setInformativeText(
            ("The results are kept beside the new ones as NAME.N first ([output] "
             "keep_previous)." if keep else "The results are replaced (your review table and "
             "the files you added are kept); the tables and analysis folders are then out of "
             "date until written again.") + "\n\n" + instead)
        again = box.addButton("Start again", QMessageBox.ButtonRole.DestructiveRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        return box.clickedButton() is again

    def ask_stop_to_close(self) -> bool:
        return QMessageBox.question(
            self, "A command is running",
            f"{shown_command(self.args)} is still running. Stop it and close? (It is stopped "
            "after its current step, as Stop does, and the window waits for it; a step not "
            f"over after {STOP_WAIT_MS // 1000} s is aborted, and killed {ABORT_WAIT_MS // 1000} "
            "s later. A bootstrap stopped part way is finished by the next Run.)",
            QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.Cancel
        ) == QMessageBox.StandardButton.Yes

    # --- the project -----------------------------------------------------------------------

    def show_project(self, path: Path | None) -> None:
        changed = path != self.project
        self.project = path
        if changed and not self.runner.running:
            self.console.clear()
            self._fill_history()
            if self._logs:
                self.show_log(self._logs[0])
        self.where.setText(f"Commands run on {path.name}, in {path.parent}" if path is not None
                           else "No project file open: open or make one in the Project "
                                "workspace.")
        self.show_device()
        if changed or self.stage_row.project != path:
            self.stage_row.show_project(path)
        self._enable()

    def show_device(self) -> None:
        """The first entry of the device list: the project file's setting, by name and value
        (its default, auto, when the file does not set it)."""
        value = "auto"
        if self.project is not None:
            if self.project_values is not None:  # the window's one parsed state (Q-2)
                value = str(self.project_values().get("run.fit.backend.device", "auto"))
            else:
                try:
                    from ..project_edit import live_settings

                    text = self.project.read_text(encoding="utf-8-sig")
                    value = str(live_settings(text)[0].get("run.fit.backend.device", "auto"))
                except Exception:  # noqa: BLE001 - a file that does not read: its default
                    pass
        self.device.setItemText(0, f"{DEVICE_SETTING}: {value}")

    # --- earlier commands --------------------------------------------------------------------

    def _fill_history(self) -> None:
        """The list of the project's earlier commands (none: the list says so)."""
        self._logs = project_logs(self.project) if self.project is not None else []
        self.history.clear()
        for log_ in self._logs:
            self.history.addItem(log_.describe())
        if not self._logs:
            self.history.addItem("none yet")
        self.history.setEnabled(bool(self._logs) and not self.runner.running)

    def show_log(self, log_: CommandLog) -> None:
        """An earlier command's log in the console (its last lines, when it is long), under a
        line saying which command it was and how it ended."""
        self.console.clear()
        self.console.appendHtml(
            f'<span style="color: gray;">{html.escape(_heading(log_))}</span>')
        self.console.appendPlainText(log_text(log_))
        self.console.moveCursor(QTextCursor.MoveOperation.End)
        self._showing_log = True
        if log_ in self._logs:
            self.history.setCurrentIndex(self._logs.index(log_))

    def _history_chosen(self, index: int) -> None:
        if not self.runner.running and 0 <= index < len(self._logs):
            self.show_log(self._logs[index])

    def _enable(self) -> None:
        idle = not self.runner.running
        for button in self.buttons.values():
            button.setEnabled(idle and self.project is not None)
        self.buttons["run"].setEnabled(idle and self.stage_row.run_enabled())
        self.fresh_button.setEnabled(idle and self.stage_row.fresh_enabled())
        self.history.setEnabled(idle and bool(self._logs))
        self.stop_button.setEnabled(not idle)

    # --- running ---------------------------------------------------------------------------

    def arguments(self, command: str, extra: tuple[str, ...] = ()) -> list[str]:
        """The command's arguments for the project shown, with the options chosen."""
        args = [command, self.project.name]
        if command == "run" and self.device.currentIndex() > 0:
            args += ["--device", self.device.currentText()]
        if command == "report" and self.figures.isChecked():
            args.append("--figures")
        return args + list(extra)

    def run_command(self, command: str, extra: tuple[str, ...] = ()) -> None:
        if self.project is None or self.runner.running:
            return
        self._extra = tuple(extra)  # asked again (Keep it as NAME.N) with these options
        self.args = self.arguments(command, extra)
        typed = shown_command(self.args)
        self.command.setText(typed)
        if self._showing_log:  # an earlier command's log: the new command's output alone
            self.console.clear()
            self._showing_log = False
        self.console.appendPlainText(f"\n$ {typed}    (in {self.project.parent})")
        self.bar.setValue(0)
        self.bar.setRange(0, 0)  # busy until the first progress record
        self.state.setText("running…")
        self._started_at = time.monotonic()
        self._tick()
        self._clock.start()
        self._tail: list[str] = []
        self._ran_on = self.project
        self._fits_stage = ""  # a "write fits" stage seen, until the stage after it starts
        self._open_log(typed)
        self.stage_row.pause(True)  # the results may be replaced: no check until it ends
        self.runner.start(self.args, self.project.parent)
        self._enable()
        self.stop_button.setText("Stop")
        self._tell()

    def start_again(self) -> None:
        """Start again (``hxex run --fresh``), after asking."""
        if self.project is None or self.runner.running or not self.ask_fresh():
            return
        self.run_command("run", ("--fresh",))

    def stop(self) -> None:
        sent = self.runner.stop()
        if sent == 1:
            self.state.setText("stopping after the current step… (Abort now: at once)")
            self.stop_button.setText("Abort now")
        elif sent >= 2:
            self.state.setText("aborting…")
            self.stop_button.setEnabled(False)
        self._tell()

    def _wrap(self, on: bool) -> None:
        self.console.setLineWrapMode(QPlainTextEdit.LineWrapMode.WidgetWidth if on
                                     else QPlainTextEdit.LineWrapMode.NoWrap)

    def _open_log(self, typed: str) -> None:
        """A new log for the command (a folder that cannot be written: said once, no log)."""
        from .. import version_text

        self._began = time.monotonic()
        now = datetime.now()
        folder = self.project.parent / LOG_FOLDER
        n = 1
        path = folder / log_name(self.project, self.args[0], now)
        while path.exists():  # two commands in one second
            n += 1
            path = folder / log_name(self.project, self.args[0], now, n)
        try:
            folder.mkdir(exist_ok=True)
            self.log_file = path.open("w", encoding="utf-8")
        except OSError as exc:
            self.log_file, self.log_path = None, None
            self.console.appendPlainText(f"(no log file: {exc})")
            return
        self.log_path = path
        self.log_file.write(f"$ {typed}\nin {self.project.parent}\nstarted "
                            f"{now:%Y-%m-%d %H:%M:%S}, {version_text()}\n\n")
        self.log_file.flush()
        self.console.appendPlainText(f"(the whole output also goes to {path})")

    def _close_log(self, how: str) -> None:
        if self.log_file is None:
            return
        took = time.monotonic() - self._began
        try:
            self.log_file.write(f"\n[{shown_command(self.args)}: {how}, after "
                                f"{format_duration(took)}, {datetime.now():%Y-%m-%d %H:%M:%S}]\n")
            self.log_file.close()
        except OSError as exc:
            self._log_lost(exc)
        self.log_file = None
        if self.log_path is not None and not self.log_path.exists():
            # the log folder was removed during the command: the lines went to the unlinked
            # file, silently (audit of 2026-11-15, A-9)
            self.console.appendPlainText(f"(the log {self.log_path} is gone: its folder was "
                                         "removed while the command ran, so this command's "
                                         "output is kept nowhere but here)")
            self.log_path = None
        self._fill_history()  # the command just ended first

    def _log_lost(self, exc: OSError) -> None:
        """A log write failed (a disk full, say): said once in the console, the log closed, the
        console going on without it (audit of 2026-11-15, A-17)."""
        self.console.appendPlainText(f"(the log {self.log_path} cannot be written any more: "
                                     f"{exc}; the output goes on here only)")
        log.warning("the log %s cannot be written any more: %s", self.log_path, exc)
        with contextlib.suppress(OSError):
            self.log_file.close()
        self.log_file, self.log_path = None, None

    def _line(self, text: str, which: str) -> None:
        self.console.appendPlainText(text)
        self._tail = (self._tail + [text])[-20:]
        if self.log_file is not None:
            try:
                self.log_file.write(text + "\n")
                self.log_file.flush()  # a record even if the window ends during the command
            except OSError as exc:
                self._log_lost(exc)

    def _progress(self, record: dict) -> None:
        if self.args and self.args[0] == "run":
            self.stage_row.follow(record)
            stage = str(record.get("stage") or "")
            if stage.startswith("write fits"):
                self._fits_stage = stage
            elif self._fits_stage:
                # the stage after it starts once the fits are written
                before = "test" if self._fits_stage.endswith("the test") else "bootstrap"
                self._fits_stage = ""
                self.fits_written.emit(before)
        overall = record.get("overall")
        if overall is not None:
            self.bar.setRange(0, 1000)
            self.bar.setValue(round(1000 * min(max(overall, 0.0), 1.0)))
        stage = record.get("stage") or ""
        text = f"{stage}: {format_percent(record.get('fraction') or 0)}"
        if record.get("left") is not None:
            text += f", about {format_duration(record['left'])} left"
        if record.get("event") == "done":
            text = f"{stage}: done"
        self.state.setText(text)
        self._tell()

    def _tick(self) -> None:
        if self._started_at is not None:
            self.elapsed.setText(f"total {format_duration(time.monotonic() - self._started_at)}")
        self._tell()

    @property
    def running_command(self) -> str:
        """The command running (``run``, ``report``, ...; '' when none)."""
        return self.args[0] if self.runner.running and self.args else ""

    @property
    def ran_on(self) -> Path | None:
        """The project file the command running was started for (None when none)."""
        return self._ran_on if self.runner.running else None

    def activity_text(self) -> str:
        """``hxex run hxex.toml: fit: 50%, about 3s left (total 1m 2s)`` while a command runs;
        "" otherwise."""
        if not self.runner.running:
            return ""
        state = self.state.text()
        total = self.elapsed.text().removeprefix("total ")
        return (shown_command(self.args) + (f": {state}" if state else "")
                + (f" ({total})" if total else ""))

    def _tell(self) -> None:
        self.activity.emit(self.activity_text())

    def _finished(self, code: int, how: str) -> None:
        self._tick()  # the final total stays shown
        self._clock.stop()
        command = self.args[0] if self.args else ""
        self._close_log(how)
        self.bar.setRange(0, 1000)
        self.bar.setValue(1000 if code == 0 else self.bar.value())
        self.console.appendPlainText(f"[{shown_command(self.args)}: {how}]")
        self.state.setText(f"{command}: {how}")
        self.stop_button.setText("Stop")
        self.stage_row.pause(False)  # worked out again: the command may have changed them
        self._enable()
        self.activity.emit("")
        self.ended.emit(how)
        if self._closing:  # the window is on its way out, or to another project
            return
        if self.project != self._ran_on:
            # the project changed under the command (New session, New project file...):
            # its output is not this project's, so no question and no new results here
            # (audit of 2026-11-15, A-3)
            log.info("%s ended for another project (%s): nothing to show here",
                     shown_command(self.args), self._ran_on)
            return
        if code != 0 and command in REPLACEABLE and any(REFUSED in line for line in self._tail):
            # asked once this slot has returned (it may run inside a close's wait: a question
            # there could start a command the close then abandons; audit of 2026-11-15, A-16)
            QTimer.singleShot(0, lambda: self._ask_replace(command))
            return
        if code == 0 and command in CHANGES_RESULTS:
            self.results_changed.emit()

    def _ask_replace(self, command: str) -> None:
        """The Replace question for a command that refused to write over its output, unless
        the window is closing, another command has started, or the project changed."""
        if self._closing or self.runner.running or self.project != self._ran_on:
            return
        detail = "\n".join(line for line in self._tail
                            if EDITED in line or line.lstrip().startswith(("copy ", "or ")))
        choice = self.ask_output_exists(command, detail)
        if choice is not None:
            extra = tuple(a for a in self._extra if a != f"--{choice}")
            self.run_command(command, (*extra, f"--{choice}"))

    def may_close(self) -> bool:
        """Before the window closes or shows another project: a running command is stopped
        (after asking), and the window waits for it to end, handling its events meanwhile
        (the status line says what is happening; before, the window froze for up to 45 s
        with nothing painted: audit of 2026-11-15, A-5), aborting it after
        :data:`STOP_WAIT_MS` and killing it :data:`ABORT_WAIT_MS` later."""
        if not self.runner.running:
            return True
        if not self.ask_stop_to_close():
            return False
        self._closing = True
        try:
            self.runner.stop()
            self.state.setText("stopping after the current step… (the window waits for it; "
                               f"aborted after {STOP_WAIT_MS // 1000} s)")
            self._tell()
            if not self._wait_for_end(STOP_WAIT_MS):
                self.runner.stop()
                self.state.setText("aborting…")
                self._tell()
                if not self._wait_for_end(ABORT_WAIT_MS):
                    self.runner.kill()
                    self._wait_for_end(KILL_WAIT_MS)
        finally:
            self._closing = False
        return True

    def _wait_for_end(self, ms: int) -> bool:
        """Wait up to ``ms`` for the command to end, the window's events handled meanwhile
        (so it paints, and the command's output and end are seen); True when it ended."""
        deadline = time.monotonic() + ms / 1000.0
        while self.runner.running and time.monotonic() < deadline:
            QCoreApplication.processEvents(QEventLoop.ProcessEventsFlag.AllEvents, 50)
            if self.runner.running:
                self.runner.process.waitForFinished(50)
        return not self.runner.running



def _heading(log_: CommandLog) -> str:
    """``— hxex run hxex.toml, started 8 Nov 2026 13:21: stopped after 31m 17s —``."""
    command = f"hxex {log_.command}"
    try:
        with log_.path.open(encoding="utf-8", errors="replace") as fh:
            first = fh.readline().strip()
        if first.startswith("$ "):
            command = first[2:]  # as typed
    except OSError:
        pass
    when = f"{log_.started.day} {log_.started:%b %Y %H:%M}"
    end = (f"{log_.ended} after {log_.took}" if log_.ended is not None
           else "no end recorded (the window was closed during it?)")
    return f"— an earlier command: {command}, started {when}: {end} —"
