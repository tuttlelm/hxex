# SPDX-License-Identifier: GPL-3.0-or-later
"""The dependability record of a run's noise and shape misfit (docs/HISTORY.md item 461):
one :class:`Check` per thing the noise stage measured or had to stand in for, with a sentence
for people where something stood in or looks off, shown by ``hxex info``, the run log, the
window's Run tab and ``hxex analyse``.

The record is words about what :mod:`hxex.noise` and :mod:`hxex.misfit` measured; it is kept
apart from them so that changing its wording does not change the engine's fingerprint
(:mod:`hxex._engine`) and so does not make every bundle fit again.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .misfit import (
    EMPTY,
    MEASURED,
    MIN_BAND,
    MIN_REPLICATED,
    MIN_TABLE,
    NONE,
    THIN,
    ShapeBand,
    ShapeLibrary,
    _num,
)

# the share of control sets reading two populations above which the measured misfit may hold
# real populations or another species (the study: 1-2 % on clean datasets, 5.7 % where the
# fully deuterated controls were ion-specifically wide)
TWO_RAISED = 0.05

# the dependability states the flags dictionary explains (hxex.flags, family "population")
FLAG_STATES = ("proportional_noise_fallback", "controls_two_raised")

# the shape misfit is measured only for the population test's simulated null, its one use
# (HISTORY 472): the reason it was not, by the run's population test
OFF = "off"
NOT_NEEDED = {None: "population test is off",
              "chi_square": "population test is using the chi-square reference"}


def not_needed(null: str | None) -> str:
    """Why the shape misfit was not measured, for the run log, ``hxex info`` and the window:
    ``null`` None for a run without the population test, ``"chi_square"`` for its chi-square
    reference."""
    return f"not measured: not needed ({NOT_NEEDED[null]})"


@dataclass(frozen=True)
class Check:
    """One check of the per-run dependability record: ``name``, its ``state``, a sentence for
    people (``text``; empty in the plain state, where nothing stood in) and the ``numbers``
    behind it."""

    name: str
    state: str
    text: str = ""
    numbers: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {"name": self.name, "state": self.state, "text": self.text,
                "numbers": dict(self.numbers)}

    @classmethod
    def from_dict(cls, d: Mapping[str, Any]) -> Check:
        return cls(str(d["name"]), str(d["state"]), str(d.get("text", "")),
                   dict(d.get("numbers") or {}))


def _pct(x: float) -> str:
    return f"{100 * x:.1f} %"


def _whole_run(b: ShapeBand) -> bool:
    return b.low <= 0 and np.isinf(b.high)


def _band_text(b: ShapeBand) -> str:
    """The controls of a band in words: every control of the run for a band without limits,
    else those whose tallest bin (in the run's intensity units) is within its edges."""
    if _whole_run(b):
        return "all of the run's controls"
    if np.isinf(b.high):
        return f"controls with a tallest bin of {b.low:,.0f} or more"
    if b.low <= 0:
        return f"controls with a tallest bin below {b.high:,.0f}"
    return f"controls with a tallest bin of {b.low:,.0f} or more and below {b.high:,.0f}"


def band_edges(b: ShapeBand) -> str:
    """A band's edges in short form (``hxex info``): a band holds the controls whose tallest
    bin is at least its lower edge and below its upper one."""
    if _whole_run(b):
        return "all controls"
    if np.isinf(b.high):
        return f">= {b.low:,.0f}"
    if b.low <= 0:
        return f"< {b.high:,.0f}"
    return f"{b.low:,.0f} to < {b.high:,.0f}"


def library_off(null: str | None) -> list[Check]:
    """The library's three checks in the :data:`OFF` state: the run's population test does
    not simulate its null (``null`` None: no test; ``"chi_square"``), so no shape misfit was
    measured. The text names the reason; ``hxex info`` shows it in its ``shape misfit`` row,
    the window with the noise stage, never among what stood in."""
    return [Check("shape_bands", OFF, "shape misfit " + not_needed(null), {"null": null}),
            Check("shared_share", OFF, "", {}), Check("misfit_kind", OFF, "", {})]


def off_check(checks: Sequence[Check]) -> Check | None:
    """The record's ``shape_bands`` check when the shape misfit was not measured because the
    run did not need it (:data:`OFF`), else None (measured, or a record made before)."""
    for c in checks:
        if c.name == "shape_bands" and c.state == OFF:
            return c
    return None


def library_checks(library: ShapeLibrary | None, *, n_bright: int | None = None
                   ) -> list[Check]:
    """The checks of the shape library (the dependability record's first, second and fifth
    entries): the bands behind the null (measured / thin / none / empty), the shared share
    (measured / assumed) and whether the controls' misfit is a shape or bin-to-bin."""
    if library is None or not library.bands or library.n_controls == 0:
        return [Check("shape_bands", EMPTY,
                      "no shape misfit measured (no usable undeuterated or fully deuterated "
                      "control with a K = 1 fit): the population test's null carries the "
                      "counting noise alone, so a spectrum's departure from one population is "
                      "judged against noise only",
                      {"n_controls": 0 if library is None else library.n_controls}),
                Check("shared_share", EMPTY, "", {}), Check("misfit_kind", EMPTY, "", {})]
    bands = library.bands
    measured = [b for b in bands if b.state == MEASURED]
    thin = [b for b in bands if b.state == THIN]
    none = [b for b in bands if b.state == NONE]
    sizes = [np.sqrt(sum(b.variances)) for b in measured]
    main = ""
    if measured:
        parts = []
        for b in measured:
            k = int(np.argmax(b.variances)) if any(v > 0 for v in b.variances) else -1
            parts.append(("tilt", "flattened top", "skew", "shoulders")[k] if k >= 0 else "")
        kinds = {p for p in parts if p}
        main = (f", mostly a {sorted(kinds)[0]}" if len(kinds) == 1
                else f", mostly {' and '.join(sorted(kinds))}" if kinds else "")
    text = (f"shape misfit measured from {library.n_controls} controls in {len(bands)} "
            f"brightness band{'s' if len(bands) > 1 else ''}"
            + (f" (misfit {_pct(min(sizes))} to {_pct(max(sizes))} of the envelope{main})"
               if sizes else ""))
    state = MEASURED
    if thin or none:
        state = THIN if thin else NONE  # thin: some band draws the independent per-bin misfit
        if len(bands) == 1 and thin:  # every control of the run in one band, short of MIN_BAND
            text = (f"shape misfit: {bands[0].n} controls found, {MIN_BAND} needed to measure "
                    "its shape; the population test's simulated spectra carry an independent "
                    "bin-by-bin misfit of the measured size instead")
        else:
            for b in thin:
                text += (f"; {_band_text(b)}: {b.n} found, {MIN_BAND} needed to measure the "
                         "shape; the simulated spectra carry an independent bin-by-bin misfit "
                         "of the measured size instead")
        for b in none:
            text += (f"; {_band_text(b)}: {b.n} found, {MIN_TABLE} needed to measure any "
                     "misfit; spectra take the misfit of the nearest band that has one")
    checks = [Check("shape_bands", state, text if state != MEASURED else "",
                    {"bands": [{"low": b.low, "high": None if np.isinf(b.high) else b.high,
                                "n": b.n, "state": b.state,
                                "misfit_sd": float(np.sqrt(sum(b.variances)))} for b in bands],
                     "n_controls": library.n_controls})]
    with_share = [b for b in measured if np.isfinite(b.shared)]
    if not measured:
        checks.append(Check("shared_share", EMPTY, "", {}))
    elif with_share:
        lo, hi = min(b.shared for b in with_share), max(b.shared for b in with_share)
        assumed = [b for b in measured if not np.isfinite(b.shared)]
        text = (f"replicates share {lo:.2f}" + (f" to {hi:.2f}" if hi > lo + 0.005 else "")
                + f" of the misfit (from {min(b.n_replicated for b in with_share)} to "
                f"{max(b.n_replicated for b in with_share)} control ions with replicates per "
                "band)")
        for b in assumed:
            text += (f"; {_band_text(b)}: {b.n_replicated} ions with replicates found, "
                     f"{MIN_REPLICATED} needed to measure how much of the misfit replicates "
                     "share; every draw is taken as shared (the cautious side for sets)")
        checks.append(Check("shared_share", MEASURED if not assumed else THIN,
                            text if assumed else "",
                            {"shared": [_num(b.shared) for b in measured],
                             "n_replicated": [b.n_replicated for b in measured]}))
    else:
        checks.append(Check("shared_share", NONE,
                            f"the share of the misfit replicates have in common is not measured "
                            f"(fewer than {MIN_REPLICATED} control ions with replicates in any "
                            "band): the population test (set) draws every spectrum's misfit "
                            "shared, the cautious side",
                            {"n_replicated": [b.n_replicated for b in measured]}))
    per_bin = [b for b in measured if b.per_bin]
    if not measured:
        checks.append(Check("misfit_kind", EMPTY, "", {}))
    elif per_bin:
        lag = float(np.nanmedian([b.lag1_real for b in per_bin]))
        checks.append(Check("misfit_kind", "per_bin",
                            f"the controls' misfit is bin-to-bin, not a shape (lag-1 "
                            f"correlation {lag:+.2f} in "
                            + (f"{len(per_bin)} of {len(measured)} bands"
                               if len(per_bin) < len(measured) else "every band")
                            + "): the null's per-bin term carries it",
                            {"lag1_real": [_num(b.lag1_real) for b in measured],
                             "lag1_draw": [_num(b.lag1_draw) for b in measured]}))
    else:
        checks.append(Check("misfit_kind", "smooth", "",
                            {"lag1_real": [_num(b.lag1_real) for b in measured],
                             "lag1_draw": [_num(b.lag1_draw) for b in measured]}))
    return checks


def noise_checks(curve) -> list[Check]:
    """The checks of the noise curve itself (:class:`hxex.noise.ControlsNoise`): the
    proportional term (measured per file from the scan halves / from the controls' leftover /
    the ``c = 0`` fallback) and the files without a curve of their own."""
    checks = []
    files, unmeasured = curve.by_file, curve.unmeasured
    presummed = bool(curve.n_controls) or not files
    if files and not presummed:
        checks.append(Check("proportional_noise", "files", "",
                            {"c_median": float(np.median([np.sqrt(max(f.c2, 0.0))
                                                          for f in files]))}))
    elif np.isfinite(curve.c2):
        checks.append(Check("proportional_noise", "controls",
                            f"proportional noise {_pct(np.sqrt(curve.c2))} from "
                            f"{curve.c2_groups} group{'s' if curve.c2_groups != 1 else ''} of "
                            "bright control bins (this format has no scans to measure it "
                            "from)" + (" for the spectra not from a scan file" if files else ""),
                            {"c": float(np.sqrt(curve.c2)),
                             "c_se": _num(curve.c2_se / (2.0 * np.sqrt(curve.c2))
                                          if np.isfinite(curve.c2_se) and curve.c2 > 0
                                          else float("nan")),
                             "n_groups": curve.c2_groups}))
    else:
        checks.append(Check("proportional_noise", "fallback",
                            "proportional noise not measurable in this run (no scans, and no "
                            "group of control bins bright enough): the fit's errors carry the "
                            "floor and counting terms only (c = 0)"
                            + (" for the spectra not from a scan file" if files else ""),
                            {"c": 0.0, "n_groups": 0}))
    if unmeasured:
        checks.append(Check("file_curves", THIN,
                            f"{len(unmeasured)} scan file{'s' if len(unmeasured) > 1 else ''} "
                            "without a curve of their own (too few spectra or bins): their "
                            "spectra take the run's median curve",
                            {"unmeasured": [name for name, _ in unmeasured]}))
    else:
        checks.append(Check("file_curves", MEASURED, "", {"n_files": len(files)}))
    return checks


def controls_two_check(two: Mapping[str, int], total: Mapping[str, int],
                       null: str = "simulated") -> Check:
    """The sixth check: the share of control sets (by role) the population test (set) reads at
    two populations or more after the 0.5 D rule; ``raised`` above :data:`TWO_RAISED` in
    either role (with the simulated ``null``, the measured misfit may then carry real
    populations or another species; with the chi-square reference, which allows for no shape
    misfit, the departures are judged against noise alone); ``not_assessed`` when no control
    set was tested."""
    words = {"undeut": "undeuterated", "fulldeut": "fully deuterated"}
    rates = {r: two.get(r, 0) / total[r] for r in total if total.get(r)}
    if not rates:
        return Check("control_sets", "not_assessed", "",
                     {"two": dict(two), "total": dict(total)})
    raised = {r: v for r, v in rates.items() if v > TWO_RAISED}
    numbers = {"two": dict(two), "total": dict(total),
               "rate": {r: float(v) for r, v in rates.items()}}
    if not raised:
        return Check("control_sets", "ok", "", numbers)
    text = "; ".join(f"{_pct(v)} of {words.get(r, r)} control sets read two populations "
                     f"({two[r]} of {total[r]})" for r, v in raised.items())
    if null == "chi_square":
        text += (" (expected 1 to 2 % with the simulated null): the chi-square reference "
                 "allows for no shape misfit, so departures from one population are judged "
                 "against noise alone")
    else:
        text += (" (expected 1 to 2 %): the measured misfit may include real populations or "
                 "another species, so the population test is less strict than it should be")
    return Check("control_sets", "raised", text, numbers)


def dependability(curve, library: ShapeLibrary | None, *, off: bool = False,
                  null: str | None = None) -> tuple[Check, ...]:
    """The dependability record of a run's noise and misfit from the measurements alone (the
    sixth check, the control sets, is added once the population test exists:
    :func:`controls_two_check`); with ``off``, the library was not measured because the run's
    population test (``null``: None, no test; ``"chi_square"``) does not need it
    (:func:`library_off`)."""
    checks = library_off(null) if off else library_checks(library)
    checks[1:1] = noise_checks(curve)
    return tuple(checks)


def dependability_lines(checks: Sequence[Check]) -> list[str]:
    """The sentences of a record that name something that stood in or looks off (the plain
    states say nothing), for ``hxex info``'s ``noise checks``: not the shape misfit's
    :data:`OFF` state, which nothing stood in for."""
    return [c.text for c in checks if c.text and c.state != OFF]


def flagged_states(checks: Sequence[Check]) -> list[str]:
    """The states of ``checks`` the flags dictionary explains (:data:`FLAG_STATES`)."""
    out = []
    for c in checks:
        if c.name == "proportional_noise" and c.state == "fallback":
            out.append("proportional_noise_fallback")
        if c.name == "control_sets" and c.state == "raised":
            out.append("controls_two_raised")
    return out
