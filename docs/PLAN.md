# Project plan: a successor to pyHXExpress with a batched binomial-mixture engine

Status: Phases 0 to 3 are done and Phase 4 is done except the sequence-coverage uptake map (see
"Status"). The dated findings and measurements are in `docs/HISTORY.md`: the "... status"
sections and the numbered items (item 27 and so on) cited in this plan are there.

## Goal and scope

A standalone, pip-installable package that goes from spectra (raw or exported) to binned
sticks to binomial-mixture fits with uncertainties and reports. Its fitting engine is the
one built and tested in this repository (`fit_multimodal_binomial.py`). It is meant to
replace pyHXExpress for new users while staying comparable with it.

## Decisions so far

- **Name, repository and hosting:** the package is called **`hxex`** (`pip install hxex`,
  `import hxex`), in a new repository hosted at github.com/tuttlelm/hxex. Existing pyHXExpress
  notebooks use `import hxex_updating as hxex`; code that mixes the two should rename that alias
  to avoid confusion with the new package. The prototype (the single-file fitting script
  `fit_multimodal_binomial.py` and its test notebook, in a separate working folder with its own
  Python 3.10 environment) stays untouched as the reference and regression source of the engine.
  The PyPI name is not reserved yet (see "Status").
- **Standalone.** The package does not depend on pyHXExpress. Functions are rebuilt case by
  case, with the existing code as specification and test oracle.
- **CPU is a first-class target.** The GPU is an optional speedup.
- **First readers:** HDExaminer SpecExport and HX-Express formats, as implemented in
  pyHXExpress. Possible later readers: mzML and Thermo raw.
- **Adoption goals:** a good install story, documentation, tests and stable outputs.
- **pyHXExpress is mainly the author's tool,** so compatibility is wanted for comparison
  and migration, not to protect an installed user base.
- **Saved results:** a self-contained results bundle, readable only for bundles written by the
  new package at first (a legacy pyHXExpress loader is a later goal).
- **Raw spectrum storage:** Parquet (zstd), one row per spectrum with list columns, with flat
  NumPy arrays plus a typed index in memory and no pandas DataFrames in the core. `pyarrow`
  is the dependency for the bundle (see "Raw spectrum storage").
- **License: GNU GPL v3 or later (`GPL-3.0-or-later`).** The `LICENSE` file is the standard
  GPL v3 text of 29 June 2007, copied from pyHXExpress's `LICENSE.txt`. pyHXExpress itself
  declares plain GPL-3.0 (its README makes no statement and it has no per-file headers), so
  hxex differs from it by the author's choice: the "or later" option is added in
  `pyproject.toml`, the README and an SPDX header in every source file. Every runtime
  dependency was checked and is compatible with GPL v3 (see "Phase 0 status"). Thermo's
  RawFileReader is under Thermo's own license: hxex reads `.raw` files with it only through an
  optional extra (pythonnet) and assemblies the user supplies; it is never bundled, downloaded
  or required. A GPL section 7 permission (`LICENSE-EXCEPTION`, owner's decision of 2026-10-12)
  allows linking or combining hxex with it; Thermo's own terms are still open (item 43).
- **Minimum Python version: 3.11** (`requires-python = ">=3.11"`), with CI on 3.11 to 3.14
  (and 3.15 once it is final). Python 3.10 reaches end of life in October 2026, and PyTorch
  2.15 requires 3.11 or newer.
  Keeping 3.11 (owner, 2026-11-14) costs neither speed nor what hxex can compute: the heavy
  work runs in torch, NumPy, SciPy and pyarrow, which run alike under every Python version.
  Only the per-spectrum loops in Python itself (the profile fit's offset search, file reading,
  tables and figures) would gain from a newer interpreter, an estimated 5 % or less (not
  measured). Python 3.14's free-threaded build could let the profile fit's pool use threads
  instead of processes, but the standard build would still need the processes, and nothing
  needs threads. What 3.11 costs is language conveniences (the 3.12 type-alias syntax,
  `itertools.batched`) and its end of life: security support ends in October 2027, and the
  scientific libraries may stop releasing for it before then, after which users on 3.11 stay
  on older versions. Drop 3.11 when NumPy, SciPy or PyTorch stop supporting it, or by mid-2027
  at the latest: `requires-python`, the classifiers, the CI matrix, the README and the guide's
  install page, and the lower bounds the minimum-versions job tests.
  What limits the code is those lower bounds, not the Python version: `np.trapezoid` (NumPy
  2.0) failed the minimum-versions job under `numpy>=1.26` (fixed in 8aa52df with SciPy's
  `trapezoid`). Raising NumPy's bound to 2.0 would be a separate dependency decision; NumPy 2
  runs on 3.11.
- **Saving all fits:** every K = 1 .. K_max fit is saved by default; individual bootstrap
  fits are an option and are kept for the **selected K only** (see "Saving all fits").

## Reference implementation

`hxex_updating.py` is the reference for the behaviour of existing functions (readers, peak
picker, chemistry, metadata handling). The other copies in the pyHXExpress folder
(`pyhxexpress.py`, dated backups, `hxex_updating_26mar2025.py`, ...) are not references.
`hxex_fragments.py` is the reference for fragment-table generation.

The evidence behind the "new package, port selectively" choice (how `hxex_updating.py` is built,
and what its readers and picker do) is in `docs/HISTORY.md`.

## Requirements

### Functional

- **Readers** return spectra (m/z, intensity, plus sample, peptide, charge, time, replicate,
  file). Time labels and file-name conventions are parsed in one isolated, tested place.
- **Peak picking** converts a spectrum into binned deuterium sticks at predicted positions
  (ExMS spacing, ppm window, shoulder rejection, zero-filling).
- **Chemistry:** m/z, elemental composition, exchangeable amide count and natural-abundance
  shape from sequence (including PTMs such as `acK`, `pS`, `pT`, `pY`; see "Sequence syntax
  and PTMs"), charge, modifications **and ion type**. The default ion type is the
  intact peptide (`M`); other types (a, b, c, x, y, z and the variants pyteomics defines,
  such as `c-dot`, `z+1` and neutral losses) are selectable. pyteomics is the reference for
  compositions and masses (see "Ion types" below).
- **Fitting:** K = 1 to 3 populations with BIC selection, user-set sigma (absolute or as a
  percentage of a reference peak), a cap on exchanging amides, robust handling of
  non-finite fits.
- **Controls:** user-set undeuterated and fully deuterated times, replicate averaging, and
  flagged fallbacks when a control is missing or bad.
- **Uncertainty:** bootstrap CIs on means and population fractions.
- **Outputs:** tidy result tables with quality flags, and per-sample plots with error bars.
- **Saved results and replotting:** a run saves a self-contained results bundle. Previous
  results can be read back to generate plots of the raw data and the fits (and the results
  tables) without refitting; see "Results bundle and replotting".

### Non-functional

- Runs unmodified on CPU or GPU.
- Reproducible: every run records its configuration and package versions.
- Pure functions with explicit config objects, no global state.
- Documented and tested, with example data.
- **GUI-ready from the start** (the GUI itself comes later; see "GUI"): serialisable
  configuration, progress and cancellation hooks on long operations, `logging` and structured
  exceptions instead of `print`, plot functions that return figures, and lazy loading of
  results.

## Architecture

### Data contracts (the stable interfaces between stages)

- `Spectrum`: arrays plus metadata.
- `BinnedSpectrum` / the binned table: one row per bin, using the same columns as
  pyHXExpress's `alldeutdata`, so results remain comparable.
- Results tables: components, per-measurement quality flags and CIs.

### Modules

- `chem`: amide counting and isotope shapes.
- `io`: the readers behind a small plug-in interface (path and metadata in, spectra out),
  so new formats are additions; plus the results-bundle writer and loader.
- `picking`.
- `model`: the mixture, loss and shapes.
- `fit`: initialization, optimizer, nested K start, NaN protection.
- `noise` and `controls`: sigma reference selection and the back-exchange correction.
- `kint`: intrinsic amide exchange rates in H2O/D2O mixtures (forward and back), for
  theoretical references and protection factors (HISTORY item 70).
- `bootstrap`.
- `run`: chunking by device and orchestration.
- `report`: tables and plots.
- `cli`, plus a TOML or YAML configuration file. Decided: TOML only (`hxex.config`, read with
  the standard library's `tomllib`; item 45).

The binned table is the interchange point. Each stage can run independently, so users can
start from their own sticks.

## Results bundle and replotting

Requirement (added after review): it must be possible to read in previous results and
generate plots of the raw data and the fits, without refitting. The bundle as built (schema
version 1) is specified for readers in other languages in `docs/BUNDLE.md`. The original design
text, pyHXExpress's output files and the storage measurements are in `docs/HISTORY.md` under
this heading.

Design decisions:

- A **results bundle** (a directory or zip of open-format files plus a JSON manifest with a
  schema version) holds everything needed to replot: the binned data and, optionally, the raw
  spectra; peptide metadata (sequence with PTMs, charge, ion type, modifications, replicate,
  time); the fitted components per measurement and per K, the selected K and the BIC/AIC of each
  K; the noise setting, the control identification, the back-exchange values and the fallback
  flags; bootstrap summaries and the per-bin CI band of the total fit; the natural-abundance
  shape used for each measurement, so replotting does not depend on the chemistry code version;
  the configuration and package versions; and a **review layer** (per-spectrum accept or
  reject, comments, manual overrides such as a chosen K) that needs no refitting (see "GUI").
  pyHXExpress does not store the fitted curves (it recomputes them from the parameters and a
  shape rebuilt from the sequence).
- A **loader** returns the same in-memory objects the fit produces, and the **`report` module
  plots from those objects only**, so a fresh fit and a loaded bundle give identical plots.
  Round-trip tests: fit, save, load and plot must reproduce the direct plot's data exactly.
- Only bundles written by the new package need to be readable at first.
- **Figures are drawn from the bundle only (owner, 2026-10-20):** `hxex run` writes the bundle
  and tables and draws no figures; `hxex report` draws them, with the project file's
  `[figures]` table (`PlotConfig`, top level, not part of the run settings), so changing a
  figure setting never needs a new run. `[figures] k` (or `--k`) draws every series at one
  number of populations; it changes no table or decision (HISTORY item 123).
- **Raw spectrum storage (confirmed):** in memory, a lightweight spectrum set of flat NumPy
  arrays (m/z, intensity) with an offsets array and a small typed index, and no pandas
  DataFrames in the core. On disk, Parquet (zstd) with **one row per spectrum and list
  columns**; the same format is used for the binned table and the results tables, so a single
  dependency (pyarrow) covers the bundle. Considered and not chosen: ragged `.npy` arrays plus a
  JSON index (8 times larger, not language-neutral or typed). The bundle stores extracted
  spectra windows, not whole LC-MS runs.
- **Saving all fits:** the parameters of every fitted model K = 1 .. K_max per measurement, with
  NLL, BIC and AIC, the selected-K flag and the minimum-population rule, are saved by default.
  The individual bootstrap fits are an option, kept for the **selected K only** (the bootstrap
  refits each measurement at its selected K).

Later goals:

- A loader for pyHXExpress's own outputs (`alldeutdata`, `allrawdata`, `data_fits`,
  `fitparamsAll`, `metadf`), so older results can be plotted with the new plotting.
- **HX-Express output** (`hxex.io`): a writer for the HX-Express format, as in pyHXExpress's
  `export_to_hxexpress`, under the file name that `read_hxexpress_file` and `scan_hxexpress`
  read (pyHXExpress writes a name its own reader does not expect), so a round trip works and is
  tested. The first specification is in `docs/HISTORY.md` under this heading; it is superseded
  by Next steps 32 (owner, 2026-11-12: **raw** spectra by default, picked sticks as an option). Writing the fitted results in pyHXExpress's CSV layouts (`data_fits`,
  `fitparamsAll`) is a separate item that goes with the loader above.

## Excluding spectra

Requirement (owner, 2026-10-19): a user can leave out spectra they know or suspect to be bad,
without deleting anything and without Python, both before fitting and after it. Design
(owner's choices, 2026-10-19; HISTORY item 116):

- **One rule format** for both levels: repeatable tables of the project file, `[[input.exclude]]`
  and `[[review.exclude]]` (named `[[analysis.exclude]]` until 2026-10-20; still accepted). A rule names any of `sample`, `peptide_range` (by residues, as the
  `peptide_ranges` selection), `charge`, `time` (a time point; with a unit), `role` (`undeut`,
  `fulldeut`), `rep`, `file` (the data file: a run's mzML or raw file, an HX-Express
  spreadsheet, a SpecExport spectrum file; by name) and `spectrum_id`, and a `note`. A spectrum
  is excluded when it matches every key of one rule; a rule must name at least one key; a rule
  that matches nothing is a warning (a typo excludes nothing silently otherwise).
- **Run level** (`[[input.exclude]]`): the matched spectra are read and stored with the other
  raw spectra, but not picked or fitted, and count for nothing (controls, noise references,
  envelopes). The bundle's manifest records the rules, the count per rule and the excluded ids
  (`excluded`); `hxex info` shows them. Removing a rule and rerunning (`--spectra`) fits them.
  Every format; it applies to stored spectra too.
- **After fitting** (`[[review.exclude]]`): the fits stay in the bundle; `hxex analyse`, and
  `hxex run` (its tables) and `hxex report` (tables and figures), treat the matched spectra as
  rejected. They are applied in memory as rejections added to the review layer (note
  "excluded by [[review.exclude]]: ..."), never written into the bundle, so every consumer of
  the review honours them and changing the rules needs only a rerun of the command.
  `hxex report` reads the project file for them (`hxex report hxex.toml`, the bundle from
  `[output] bundle`).
- **The user review table** (owner, 2026-10-20; HISTORY item 124): per-spectrum decisions made
  in a spreadsheet, a copy of `spectra.csv` named in `[review] table` (any name and
  folder; the guide suggests `user_review_table.csv` beside the project file). Only `spectrum_id`, `review_status`,
  `review_K` and `note` are read; applied in memory before the rules, like them. A chosen K
  needs a bootstrap at that K when the run has one (comparable errors): `hxex report` refuses
  until `hxex resume hxex.toml` bootstraps exactly those spectra (a partial fixed-K bootstrap);
  `hxex run` does it itself. Per spectrum only (owner). The table and the after-fitting rules
  are the top-level `[review]` table (owner: transparent, since run, report, and analyse all
  apply it).
- **The review layer stays**: per-spectrum decisions stored in the bundle (Python today). Both
  apply; a spectrum the review accepts but a rule excludes is excluded.
- `hxex check` lists the rules and counts what each matches among the spectra the read would
  make, without reading them (file names, HX-Express header rows, scan tables); a rule that
  matches nothing fails the check (owner, 2026-10-21, HISTORY 133). The run logs the counts
  again.

## Sequence syntax and PTMs

Sequences may contain modified residues written in pyteomics modX style (lowercase prefix
plus residue letter). `hxex_updating.py` supports:

- `acK`: acetylated lysine (K + C2H2O)
- `pS`, `pT`, `pY`: phosphorylated serine, threonine, tyrosine (base residue + HPO3)

How pyHXExpress does it: at import it edits pyteomics' **global** residue table
(`mass.std_aa_comp['acK'] = ...`). Without that edit pyteomics rejects such sequences
(verified).

How the new package should do it (verified to work with pyteomics):

- A **private, extensible modification registry** (label -> composition change), with
  `acK`, `pS`, `pT`, `pY` built in and a way for users to add their own. It is passed to
  pyteomics through its `aa_comp` argument (composition, mass and m/z all work), so the
  package never edits pyteomics' global state.
- **Residues are tokenised, not counted as characters,** everywhere: amide counting,
  fragment slicing, N-terminal exclusion. (`pyteomics.parser.parse` already tokenises
  `acK`, `pS` as single residues.)
- The metadata `modification` column of pyHXExpress (composition changes such as `H:1`, a
  `Hex` count, `ion_type:c`, an explicit `undeut_mz`) is a second, separate mechanism. It is
  kept with the same syntax at first for compatibility.

Where a residue-based result differs from pyHXExpress (the amide count with a modified residue
among the first residues, fragment slicing), the difference is deliberate; see "Deliberate
differences from pyHXExpress". The original findings are in `docs/HISTORY.md` under this heading.

Open questions:

1. Which PTMs and terminal modifications are needed in the first release beyond `acK`,
   `pS`, `pT`, `pY` (for example N-terminal acetylation)?
2. Should modified residues change the exchangeable amide count? pyHXExpress currently does
   not (the side-chain term is off by default).

Status: question 1 is partly answered, since terminal groups (`H-`, `Ac-`, `-OH`, `-NH2`) are
supported (item 36); question 2 is still open ("Phase 1 status: `hxex.chem`").

## Ion types (fragment ions)

Added after review: the chemistry must depend on the fragment ion type, not only the peptide
sequence.

What pyHXExpress does with ion types (carried in the modification string; a fragment generator;
a shape and an amide count that ignore the ion type) and the measured effect of the ion-type
composition on the shape are in `docs/HISTORY.md` under this heading.

Plan:

- All of `chem` takes an ion specification (sequence, charge, ion type, modifications), so the
  mass, composition, amide count and shape are consistent with each other.
- pyteomics is the reference: tests compare composition and m/z for every supported ion type
  against pyteomics, and shapes against an independent calculation.
- Fragment-table generation (the `hxex_fragments.py` behaviour) is a separate module that
  produces metadata rows; it can follow the core chemistry.
- Binned-table metadata carries `ion_type`, the parent peptide and the fragment index, as
  pyHXExpress's `parent` and `frags` columns do.

Open chemistry questions for the domain owner:

1. How the exchangeable amide count depends on ion type. **Unverified; see "Risks and open
   decisions".** c and z ions, for example, differ from b and y in which backbone amide
   hydrogens are present, and the N-terminal subtraction rule (`Nterm_subtract`) may apply
   differently to N- and C-terminal fragments. pyHXExpress currently does not distinguish them.
2. Which ion types are needed for the first release.
3. Whether the shape should follow the ion-type composition (as planned), or stay compatible
   with pyHXExpress's current behaviour by default.

Status: the plan above is implemented (`chem` takes the ion type; fragment entries name their
parent and fragment, items 36 and 42). Question 3 is settled: the shape follows the ion-type
composition ("Phase 1 status: `hxex.chem`"). Fragment spectra are fitted with ion-type mixtures
(item 35). Questions 1 and 2 are open; question 1 is the first entry of "Risks and open
decisions".

## Testing and validation

1. **Golden tests:** compare the new readers, picker and shapes with `hxex_updating.py`
   outputs on the Bimodal_HDX_Data test sets, plus sequences with PTMs (`acK`, `pS`, `pT`,
   `pY`) where the two agree. For ion types, compare compositions and m/z with
   pyteomics for every supported type; where pyHXExpress ignores the ion type (shape, amide
   count), the new behaviour is checked against the chemistry, not against pyHXExpress.
2. **Regression tests:** freeze the current 542-measurement results as a regression suite
   for the engine, within tolerance.
3. **Simulation tests:** known mixtures, NaN injection, CPU/GPU parity.
4. **Real-data validation:** replicates and charge-state pairs give a direct check on
   interval calibration. If the CIs are right, replicate means should agree within them
   about 95% of the time.

## GUI

The library and the command-line tool came first, as decided at the start; the GUI is now
designed (owner, 2026-11-03; the technology choice, the review of another project's approach
and the rendering check are in `docs/HISTORY.md`, item 231). It is a standalone desktop
application in its own window, for users who are not computer savvy, that sets up the project
file, runs every stage, and shows selected results and analyses. It is **an addition**: the
command line and the Python interface stay as they are, and nothing is possible only in the GUI.

### Rules

1. **Another client of the library.** No fitting, analysis, or decision logic in the GUI: it
   calls the public functions, so the GUI, the command line, and Python always give the same
   answer. A behaviour the GUI needs and the library lacks goes into the library first, with
   its test.
2. **Files are the shared state.** Settings live in the project file and review decisions in
   the user's tables, written so that `hxex` commands read them exactly as if the user had
   edited them by hand. A project started in the GUI can be finished in a terminal and the
   other way round. The GUI session file (below) holds only the view.
3. **Every action names its command.** Each run shows the `hxex ...` command it starts (copyable),
   and each saved change names the file and setting it wrote.
4. **Long work never in the window's thread.** Stages run as command-line child processes;
   figures are drawn in worker threads (the report functions use `Figure()`, never pyplot).
5. **Figures start as the command line draws them, and the user may change them** (owner,
   2026-11-03: the default output is a starting point, not a constraint). The GUI opens each
   figure as `hxex report` or `hxex analyse` would draw it and lets the user change what is
   shown and how (see "Changing a figure"); a changed figure need not match the default
   output. A new plot type designed for the GUI still starts from the owner's reference figure,
   as every new plot does.
6. Long operations keep their progress and cancellation hooks; logging only; plot functions
   return figures; results load lazily (the rules adopted at the start still hold).

### Technology

- **Qt for Python, `PySide6-Essentials`** (LGPL-3.0, compatible with GPL v3), as the optional
  extra `hxex[gui]`; the core install does not change. Started by `hxex gui [PROJECT]` and by a
  `gui-scripts` entry point `hxex-gui` (no console window on Windows). Lower bound measured in
  G0 (Python 3.11 to 3.14 on the three systems); 6.12.0 excluded (it aborts on Python 3.11,
  HISTORY 249).
- **Figures are drawn by matplotlib at the view's pixel size** (the default since HISTORY
  238: sharper on screen) **or shown as SVG** (View menu): each figure saved to SVG in memory
  and drawn by Qt's SVG renderer (`QtSvg`), sharp at any size. Measured on a tutorial series
  page (HISTORY 231): every element renders as in matplotlib, hatching included, in about
  0.05 s (saving the SVG takes 0.1-0.8 s). Zooming magnifies the picture; changing an axis
  range is a change to the figure, which is redrawn. Click-through uses the artists' `gid`s,
  which appear as element ids in the SVG (`QSvgRenderer.boundsOnElement`) and are mapped on
  the matplotlib picture.
- **Every figure can be saved** as SVG, PDF, or PNG from the same `Figure`, one at a time
  (the figure shown; saving all figures shown at once is not built).
- **Tests**: `pytest-qt` (MIT) in the `dev` extra; the GUI tests skip without PySide6 and run
  offscreen (`QT_QPA_PLATFORM=offscreen`) in CI on all three systems; the minimum-versions job
  covers the extra's lower bound. A test renders every figure kind through `QtSvg` and fails on
  an unsupported element, so a later figure change cannot break the GUI silently.

### Running stages

The window drives the command-line commands (`check`, `run`, `resume`, `report`, `analyse`,
`info`) as child processes and shows their output in a read-only console pane with a progress
bar; short read-only work (loading a project or results, drawing a figure, checking a setting)
calls the library in the GUI's own process. Details:

- one job per project at a time; the output is kept when the pane is closed and reopened;
- unbuffered output (`PYTHONUNBUFFERED`), so lines arrive as they are written;
- Stop as Ctrl-C in a terminal: the first press stops after the current step, a second
  aborts, and after a grace period the command is killed; sent as a line on the command's
  input (`--stop-from-input`), which works the same on the three systems (owner, HISTORY 236);
- machine-readable progress for the bar: `--progress-format json` beside the progress
  lines (built, HISTORY 236);
- where the results stand, stage by stage, is a row above the console, with Run (Run
  (update) when out of date) and Start again… beside it (Next steps 40, step 4); an output
  folder holding files hxex wrote that were edited since is a question (keep it as `NAME.N`,
  `--keep-previous`, or cancel).

### Editing what users edit

- **The project file.** A form built from the settings reference (`hxex._reference.tables()`:
  type, default, and the description shown in `settings.md`), grouped by table, with each
  setting's description beside it and settings that differ from the default marked. Changes
  are written through `hxex.project_edit`, which keeps the user's comments and layout and
  switches tables on as `hxex set` does; it is extended to the lists of tables
  (`[[input.runs]]`, `[[input.exclude]]`, `[[review.exclude]]`, fragments) and to the per-run
  nested tables. Problems show as the project is edited, in the words `hxex check` uses. A new
  project starts from `hxex init` with the format and a name (the input paths are then set in
  the form; a fuller input step was planned and not built). The file is watched: a change made
  in a text editor is shown at once (the form reloads; Undo covers the window's own changes).
  The TOML is shown read-only on the File tab beside the Settings form.
- **The tables users write or edit** (owner: every table a user is expected to interact with):
  the peptide table of the scan formats, the file table of the folder formats, the
  retention-time table, and the user review table. They are edited as tables: columns the user
  added and the column order are kept, writes are atomic, and the readers' checks run before a
  save. Tables *hxex* writes (`spectra.csv`, `series.csv`, the analysis tables) are shown
  read-only and sortable; the user review table is made from `spectra.csv` on the first review
  edit and named in `[review] table`.

### Results and analysis

- **Results and review.** A tree (owner, 2026-11-03): peptide, then its charges (the series),
  then the time points (UN first, FD last, labels as the figures write them), then the
  replicates, which are the spectra; each level with its counts (K, flags, review status),
  children filled when opened, and filters (flagged, K above one, rejected, ...). Selected,
  a series shows its pages (spectra, uptake, populations); a time point its replicates side by
  side (the series spectra page cut to that time; owner: no reference needed); a spectrum
  itself (`plot_spectrum`) and its fits at each K (`plot_k_comparison`). A review panel on the
  selected spectrum (accepted or rejected, `review_K`, note) writes the user review table
  (made from `spectra.csv` on the first decision and named in `[review] table`) and updates
  the view at once (`Results.with_review`); a decision on a time point or series is written
  for each of its spectra; the arrow keys step through the spectra; exclusion rules
  (`[[review.exclude]]`); a chosen K without a bootstrap at it offers `hxex resume`. The
  series spectra page gets a `gid` per panel, so a click on a panel selects that spectrum.
  Beside the tree (owner, 2026-11-03): a flat list of every spectrum (the columns of
  `spectra.csv`), sorted by any column and filtered (flagged, a K, a sample, not yet
  reviewed, a screen score above a value, ...), with the same spectrum view and review panel,
  for working through a dataset's problems one spectrum after another. Series review
  (NOT BUILT; owner, 2026-11-04: "the current mechanism is okay for now": a decision or note
  made on a series or time point in the review panel is written for each of its spectra, which
  did not exist when this was designed; kept here in case it is wanted later): a second user
  table, a copy of `series.csv` named in `[review]
  series_table` (suggested `user_series_review.csv`), read by the series' identity (sample,
  peptide_range, peptide, charge; `data_id` can change on a rerun), its `note`, and its
  `review_status` (`rejected`: every spectrum of the series is treated as rejected, as an
  exclusion rule naming the series would; the fits are kept); `hxex report` carries both into
  `series.csv` (`series_note`, `series_review_status`), and the window shows them in the tree
  and above the series' figures. A user table held open
  by a spreadsheet (Excel locks it on Windows; owner: warn): the window says so and keeps
  the decision until the file can be written, never losing it.
- **Tables in Results and in Analysis** (owner, 2026-11-03): the two workspaces split as the
  outputs do. Results shows what `hxex run` and `hxex report` write for one run, beside what is
  selected: the series rows carry the main `series.csv` columns; a selected series shows its
  `uptake.csv` rows (each time, per K and population, the centroid row, the errors, fD) next
  to its figures; a selected spectrum its `spectra.csv` row (K and the evidence for it,
  centroid, populations with errors, flags, screen scores, review status) beside the review
  panel; the flat list is `spectra.csv`; and a Tables view lists `spectra.csv`, `series.csv`,
  `components.csv`, and `uptake.csv` read-only, sortable, filtered to the selection on request,
  a row opening its spectrum or series, the shown rows saveable as CSV. All from the same table
  functions as `hxex report`, with the review applied. Analysis shows `hxex analyse`'s tables
  beside its figures in the same way.
- **The figure catalogue** (owner, 2026-11-03: which settings give which figures was not
  clear, above all in the analysis; HISTORY 243). `hxex.report.catalogue` lists every kind of
  figure: the command that draws it, its file names, what it shows, the settings it needs and
  those that change it, and its guide page; `plan` says, for a project's settings and, when
  given, its results, which kinds are drawn, which the results decide, and which a setting
  rules out (naming it). From it come the guide's generated `figures.md`, `hxex figures
  hxex.toml` (draws nothing), and the window's Analysis list. A test ties every file `hxex
  report --figures` and `hxex analyse` write to its entry.
- **Analysis** (owner, 2026-11-03). Two workspaces. *Analysis* shows exactly what `hxex
  analyse` writes with the project's settings: the catalogue's list (each kind drawn, left to
  the data, or off with the reason and Change… to the setting), the figures drawn from
  `analyse`'s own list of figures (so the window and the files cannot differ), its tables, and
  saving any figure; clicking a peptide opens its series in the results view (built for the
  coverage and Woods figures, HISTORY 252), and a data tab beside the figure lists what it
  draws (rows the plot functions attach to their bars; sort, copy, save as CSV). The analysis is
  computed when asked (a Compute button beside the reference list; owner, 2026-11-04: not on
  opening the tab), once per window, in the background (measured: 5.5 s on the tutorial, 28 s on the
  intact-peptide benchmark; a figure then draws in under a second) and kept in memory; a
  change of the results, of `[analysis]`, or of the review (decisions, or the review table
  edited elsewhere: Recompute then reads the results again first) marks it out of date (the figures
  stay, with the reason and a Recompute button) rather than recomputing at once. Reopening
  the window computes again; storing the computed analysis on disk waits until the wait is a
  nuisance (the analysis tables are written for people, not read back, and some figures use
  values no table holds). *Custom figures* (later, owner's idea): up to four panels, each a
  kind of figure with the samples and time chosen for it. It needs the analysis split into
  computing and drawing (each kind saying what it takes: one sample against the reference, a
  reference and any samples, one time or several); each sample's colour is already fixed across
  the whole analysis (`[analysis.colours]`, HISTORY 245). Open until then:
  the layout (1, 2, or 4 panels), one time for all panels or each its own, a reference per
  panel, and saving the panels as one page.

### Changing a figure

A figure in the GUI is the report function's figure plus the user's changes, kept as a list and
applied again whenever the figure is redrawn (new data selected, review changed, session
reopened), so a change is not lost the way a change made with a plotting toolbar is. Three
kinds, in order of how far they reach:

1. **What is drawn**: the selection (samples, peptides, charges, times, replicates, K) and the
   display settings the figures already have (`[figures]`: kinds, scale, k, ...), passed to the
   report functions. Where a change has a setting, the GUI can write it to the project's
   `[figures]` table, so `hxex report` then draws the same.
2. **How it looks**: axis ranges and scales, titles and labels, font sizes, figure size,
   legend position or none, and the colour, width, or visibility of a drawn layer (found by
   its `gid`), applied to the returned `Figure` before it is shown or saved.
3. **New views** the owner asks for later (combinations, overlays, linked views), each a new
   plot type that starts from the owner's reference and goes into the library like any other
   figure.

The change list of kind 2 is applied by a library function (planned
`hxex.report.apply_changes(figure, changes)`), so a figure changed in the GUI can be
reproduced from Python, and it is stored with the figure in the GUI session file. NOT BUILT
(status, 2026-11-15): kind 1 exists only as the settings the window already offers (the time
axis, the pages' size, `[figures]` written to the project file); kinds 2 and 3 are not
started, and the session file's `figures` field is reserved for them (HISTORY 393).

### The GUI session file

The owner asked for a saved GUI project that reopens a previous session. A small TOML file
chosen by the user (suggested `NAME.hxexgui` beside the project file) holds only the view: the
project file (relative path), the results folder open, the selections (sample, peptide,
charge, reference, times, K), and the window layout, with a version number; the analysis
folder and the figures open with their changes ("Changing a figure") are reserved fields,
read and written but not filled until that is built (HISTORY 393). It never holds settings or review decisions, which stay in
the project file and the user's tables. On reopening, an item that no longer exists (a bundle
replaced, a peptide gone) is dropped with a note. Recently opened sessions are remembered per
user by Qt (`QSettings`).

### Phases of the GUI (owner: project editor first)

| Phase | Deliverable | Done when |
|---|---|---|
| G0 | `[gui]` extra, `hxex gui`/`hxex-gui`, a window with the four workspaces (project, run, results, analysis), the session file, the SVG figure view with saving, pytest-qt in CI | Opens and closes on the three systems in CI; every figure kind renders through QtSvg |
| G1 | Project editor and the user tables | The tutorial's project file built from scratch in the GUI passes `hxex check` like the hand-written one; table edits keep the user's columns |
| G2 | Running stages (child processes, console, progress, Stop) and the command-line additions | The tutorial run, stopped, and resumed from the GUI on the three systems |
| G3 | Results and review; changing a figure (what is drawn, how it looks: NOT BUILT, see "Changing a figure") | Review edits made in the GUI give the same `hxex report` tables as the same edits made in a spreadsheet (passed, HISTORY 285) |
| G4 | Analysis views and click-through | Every figure of the tutorial's analysis folder reachable from the GUI; saved without changes, identical to `hxex analyse`'s |
| Later | Installers (torch makes them large), remote use | — |

### Risks

- **Remote GPU machines.** A Qt window over `ssh -X` is slow; the advice is to run on the GPU
  machine from the command line and open the results locally. A browser front end would be a
  separate decision.
- **Size and system libraries.** The PySide6 wheels are up to about 116 MB; on Linux Qt needs
  system libraries (EGL, xkbcommon) that the install page must name.
- **Redrawing cost.** Changing an axis range redraws the figure (0.1-0.8 s for a series page
  to SVG); if that is too slow for dragging, an interactive matplotlib canvas for the figure
  being changed can sit beside the SVG view.
- **Two editors of one file.** A project file or table open in a text editor or spreadsheet
  while the GUI writes it: the GUI watches its files and refuses to overwrite a newer one.

## Phases

| Phase | Deliverable | Exit criterion |
|---|---|---|
| 0. Setup | New repository under version control, packaging, CI, license and naming, compatibility contract for pyHXExpress files | Installs and tests run on CPU |
| 1. Input | `chem` (with ion type, default `M`), picker and the two readers (SpecExport and HX-Express) | Binned tables match pyHXExpress on the test sets; ion-type chemistry matches pyteomics |
| 2. Engine | The current script split into modules with explicit config objects; the results-bundle schema | Reproduces the frozen results; passes CPU/GPU parity; save/load round trip is exact |
| 3. Controls and results | Controls, noise reference, the back-exchange method, quality flags | Method decided on real data; flags documented |
| 4. Scale and reporting | Chunking by device, bootstrap, plots from saved results, tables | A 10,000-fit run within a measured time on stated hardware; replots from a saved bundle match direct plots |
| 5. Validation and release | Real-data replicate check, docs, examples | Release 0.1 |
| 6. Extra input | Fragment-table generation, Thermo raw (mzML and Thermo raw are done, items 33 and 43); better peak picking | Each has golden tests |
| 7. GUI (after Phase 4) | Project editor, running stages, results and review, analysis views ("GUI", phases G0-G4) | The tutorial done end to end from the GUI on the three systems, with the same outputs as from the command line |

## Status

A summary of the "... status" sections and items in `docs/HISTORY.md`, which hold the details.

- **Phase 0 (setup): done.** Repository, packaging (hatchling, `GPL-3.0-or-later`, SPDX
  headers), CI on 11 jobs (Linux, Windows and macOS, and a minimum-versions job at the
  dependency lower bounds), a CPU-only `.venv` and a separate GPU `.venv-gpu`. Not done: the
  PyPI name is not reserved, and the publish workflow (`docs/RELEASING.md`) has never run.
- **Phase 1 (input): done.** `hxex.chem` (modification registry, ion types, amide rules empty by
  default), the readers (HX-Express, SpecExport, pooled folders; spectrum ids; progress and
  cancellation hooks) and the picker (`hxex.picking`), checked against pyHXExpress output. The
  shoulder rule and the 10-point rule are unvalidated (synthetic tests only).
- **Phase 2 (engine): done; the exit criteria are met.** `model` (exact gamma-function
  continuation of the binomial), `noise` (Gaussian, Poisson, an optional estimate from
  replicates with an outlier safeguard), `fit` (Levenberg-Marquardt polish, measurements
  independent of each other), `bootstrap`, the results bundle, raw spectra saved without a fit,
  and CPU/GPU parity.
- **Phase 3 (controls and results): done** (items 27 to 29): controls and the back-exchange
  correction, quality flags, and the run stage with chunks of whole series.
- **Phase 4 (scale and reporting): done except the sequence-coverage uptake map** (item 31),
  which moves to the post-fitting analysis (see "Next steps"). Bootstrap at fixed K (item 30);
  the large-dataset benchmark met the 10,000-fit target (item 32). HX-Express-style output of a
  run is open.
- **Command line: done** (item 45): `hxex init`, `check`, `run`, `resume`, `report` and `info`,
  driven by a TOML project file (`hxex.config`); `hxex set` changes one setting of it in place
  (item 230).
- **Phase 5 (validation and release):** no work recorded yet. The noise model is decided ahead
  of it: the Gaussian loss (owner, 2026-10-13; HISTORY items 55 and 56), reopened for its level
  (2026-10-24): per-bin noise from the controls, the default since 2026-10-31 (Next steps 13).
- **Phase 6 (extra input): partly done, ahead of order.** The mzML reader with scan summing
  (item 33), the composition ladder in the picker (item 34), ion-type mixtures for fragments
  (item 35), fragment targets and terminal groups (item 36), the m/z screen (item 37), precursor
  isolation windows (item 38), fragment comparisons with pyHXExpress and the closure test (items
  39 to 41), read records for every format (item 42) and Thermo `.raw` files read directly
  (item 43). Open: fragment-ion amide counts, the z-fragment offset, the shoulder rule.
- **Phase 7 (GUI): G0 built** (owner, 2026-11-03; "GUI", HISTORY 231-232): `hxex.gui`, the
  `gui` extra, `hxex gui` and `hxex-gui`, the window with its four workspaces, the session
  file, the SVG figure view with saving and click-through, and a first results view (series
  and their figures). The review layer, the `*_data` functions, the artists' `gid`s and
  `Results.with_review` are in place for the later phases (item 31). G1 built (HISTORY
  233-235: the settings form, lists of tables, tables of names, the tables users write);
  G2 built (HISTORY 236: the commands run from the window, Stop through the input); G3 and
  G4 built (HISTORY 237-285 and Next steps 18). Audited 2026-11-15
  (docs/AUDIT_GUI_2026-11-15.md, HISTORY 387) and fixed in six sessions (HISTORY 388-393);
  the new-user evaluation of the window comes next. Changing a figure (G3's second half) is
  not built.

## Deliberate differences from pyHXExpress

hxex matches `hxex_updating.py` (and `hxex_fragments.py` for fragments) except where listed here.
Each entry points to the evidence: a section of this plan, or a section or item of
`docs/HISTORY.md` ("HISTORY" below). Add every new difference here.

Project and design:

- License `GPL-3.0-or-later`; pyHXExpress declares plain GPL-3.0 (author's choice; "Decisions
  so far", HISTORY "Phase 0 status").
- No global `config` module: explicit, serialisable config objects; `Nterm_subtract` is an
  explicit argument (`nterm_subtract`, default 1) (HISTORY "Evidence behind the ..." and "Phase 1
  status: `hxex.chem`").
- No pandas in the core; raw spectra are stored as Parquet with one row per spectrum, not as a
  zipped CSV with one row per m/z point ("Results bundle and replotting"; HISTORY "Raw spectrum
  storage").
- Results are saved as a results bundle (every K, the shapes used, bootstrap summaries, a review
  layer) instead of `data_fits`, `fitparamsAll` and the other files ("Results bundle and
  replotting").
- Modifications live in a private registry passed to pyteomics through `aa_comp`; pyHXExpress
  edits pyteomics' global residue table ("Sequence syntax and PTMs").
- Controls are identified by a **role** (`undeut`, `fulldeut`) that the readers set from the
  formats' control labels (`Non`/`Full`, `undeut`/`TD`) or that `role` in `[[input.runs]]`
  gives a control file; their time is blank. pyHXExpress stamps them with the times 0 and
  `FullDeut_Time` (1e6) and finds them by those numbers, which collides with a real 0 s point
  in a back-exchange run. `undeut_at` and `fulldeut_at` in `[run.controls]` (and
  `[analysis.controls]`) make the spectra at a time serve as a control as well. Every time in
  a project file may be written with a unit (`"5 min"`, `"20 h"`); stored values stay in
  seconds (`docs/AUDIT_2026-10-17.md` design item 1; HISTORY 101).

Peak picking (`docs/PEAK_PICKING.md` "The intensity of a bin"):

- Each bin takes the tallest peak (a local maximum of the raw spectrum, its apex inside the
  window) instead of the tallest point in the window, so a neighbour's flank is never picked;
  pyHXExpress's pick (`"window_max"`, shoulder rule included; HISTORY 172) is not a project
  setting any more: taking peaks was as good or better on every dataset measured. It stays in
  `PickerConfig` for the comparison with pyHXExpress's picks and for results picked with it
  (2026-11-13).
- A bin takes the peak's area instead of its height when the run's undeuterated controls show
  weak peaks wider than tall ones (`[run.picker] measure = "auto"`, the default; Q-TOF exports
  do, an Orbitrap does not); `measure = "height"` picks as pyHXExpress (HISTORY 181, 185).

Chemistry (HISTORY "Phase 1 status: `hxex.chem`"):

- Residues are tokenised, never sliced as characters: with `Nterm_subtract = 2` and a modified
  residue among the first residues the amide count differs (`acKPEPTIDE` 5 against 4; HISTORY
  "Sequence syntax and PTMs", item 1).
- m/z with a composition modification (`H:1`, ...) adds the composition once; the reference adds
  `z` protons a second time and is one proton mass too high.
- The shape with a composition modification adds it to the counts; the reference overwrites them
  (`H:1` sets H to 1, `Hex:1` replaces the amide count instead of adding to it).
- The natural-abundance shape follows the ion-type composition; the reference uses the
  default-termini composition (identical for `M` and `y`; "Ion types", HISTORY "Ion types").
- Fragment amides are counted by position in the parent (HISTORY item 65): c, x and y ions hold
  one amide more than the reference's peptide rule (the cleavage-site N-H), and
  `nterm_subtract` applies to the parent's first residues, not to a C-terminal fragment's (the
  reference subtracts a z ion's first residue by its rule, which is right for z by
  coincidence, and wrong for y and x, and for z with `Nterm_subtract` other than 1).
- `nterm_subtract` applies to a free N-terminal amine only: after an acetylated N-terminus
  (`Ac-`) residue 1 keeps its amide and none is subtracted, so the amide count agrees with
  `hxex.kint`, which rates that amide (the reference subtracts `Nterm_subtract` residues
  whatever the terminus; `docs/AUDIT_2026-10-28.md` Low, owner 2026-10-29; HISTORY 195).
- Fragment lists stop at `n - 1` residues (a full-length c or z ion is not a fragment) and leave
  out c ions before a proline and z ions starting with one (not made by electron-based
  dissociation).

Readers (HISTORY "Phase 1 status: readers"):

- Readers do not pick peaks and have no `Test_Data` branch (reading the solutions file).
- An unknown or missing time unit raises `ReadError` (the reference silently scales such a label
  to 1/60 of its value); units and the `undeut`/`TD` prefixes are case-insensitive.
- SpecExport charges of 10 or more are read (the reference reads one digit); spectra are ordered
  by time, replicate and file name (the reference uses `os.listdir` order).
- Sample and peptide-range filters are exact matches (the reference's HX-Express peptide filter
  is a substring match); files and directories whose names do not parse are skipped with a
  message instead of stopping the scan; `.xls` is not read.
- A label's spectrum is read from the label's own column and the next, not from column `2 * i`
  (the same for the normal layout; a sheet with spacer columns is read by its labels, kept so
  by the owner, `docs/AUDIT_2026-10-28.md` question 27); with several FASTA records the last is
  used, as in the reference, but with a warning.
- Pooled matching: a class must appear in a single matching record id (the reference searched
  the `;`-joined string); `class_suffix` is not ported (tuples, not joined strings); sequences
  in pooled directory names that do not parse are skipped with a warning.
- Times are computed as decimals and rounded once (`4.1m` is exactly 246 s and equals `246s`).
- Kept on purpose: digits after the decimal point of an HX-Express time of 1 or more are
  replicate markers (`1.2 min` is 60 s, second replicate).

Peak picker (HISTORY "Phase 1 status: picker" and item 34; `docs/PEAK_PICKING.md`):

- Bins sit at the composition ladder (natural isotope clusters convolved with a binomial
  deuterium distribution), not the ExMS ladder; `PickerConfig.ladder='exms'` keeps the old
  ladder, and the pyHXExpress oracle tests use it (item 34).
- Picking ends `zero_filling` bins after the last bin that reaches the threshold, instead of
  after a cumulative count of below-threshold bins right of the mean m/z, so a valley inside a
  multimodal envelope never ends picking early.
- The bin limit is the physical range, `amides + Hex + (natural-abundance peaks - 1) +
  zero_filling`, not `max(amides, min_pts) + peaks // 2 + zero_filling`; `capped` flags spectra
  that reach it.
- No `min_pts`, so the picked data no longer depend on `Max_Pops`, a fitting setting.
- Nothing is dropped by the picker: all-zero spectra are flagged `empty` and `no_signal`
  (pyHXExpress dropped them in the SpecExport reader only); the run stage drops flagged spectra.
- `time_idx` is not stored (in pyHXExpress a dropped time point could make `run_hdx_fits` select
  the wrong raw spectra); spectra are referred to by `spectrum_id`.
- A tie for the window maximum goes to the first point in m/z order (pyHXExpress used an
  unstable sort); envelope errors are not swallowed (NaN `env_width` and `env_symm`).
- A trailing zero fill of exactly `zero_filling` bins replaces pyHXExpress's variable tail.
- Kept on purpose: the inclusive +/- ppm window, the 10-point rule and shoulder rejection,
  sub-threshold intensities kept as they are, predicted (not observed) m/z in the table, the
  envelope formulas, `max_namides` without `Hex`.
- Fragment ion-type mixtures: hxex fits the weights of the given ion types to the series'
  undeuterated references, with marked fallbacks; pyHXExpress used `NA_envelope` `mixedN` (and
  `infer`) (item 35). Opt-in `share`: the conditions of one ion (scan filters, list label)
  share its envelope, checked pairwise; an envelope not measured well is flagged
  `poor_envelope` (item 87).
- The picking window is capped at half the isotope spacing, `1.00235 / (2 z)`: pyHXExpress's
  constant ppm window spans a whole spacing at high charge, and its shoulder rule then zeroes
  the envelope's flanks (a third of the bins and a 9-bin centre shift on a top-down example at
  charge 20; no peptide dataset reaches the cap) (items 99 and 100).
- The picking window from the instrument's resolving power (items 98 and 198) went with
  `pick = "window_max"`: no longer a project setting (kept in `PickerConfig` for results
  picked with it). The window is the constant ppm window, as in pyHXExpress, capped as above.
- A peptide-ion series whose undeuterated controls put its envelope off the run's calibration
  (a Theil-Sen line in m/z per undeuterated injection; beyond `off_mz_sd` = 6 times the
  injection's robust scatter, at least 3 ppm) is flagged `off_mz` and left out of the analysis,
  controls included (`[analysis.filters] off_mz`); pyHXExpress does not check. On an Orbitrap
  digest most such series were another peptide at a wrong retention time, the peptide itself
  eluting elsewhere at its exact m/z (items 166, 200; moving the windows onto the envelope
  found, `recentre`, was removed for that reason).

Fitting (HISTORY "Evidence behind the ...", "Phase 2 plan" and "Phase 2 status"):

- A batched binomial-mixture engine fits a user-set range of K with BIC selection, instead of
  `run_hdx_fits` fitting one spectrum at a time with `curve_fit` or `differential_evolution`.
  Fixed-K bootstraps (`BootstrapConfig.ks`) cover pyHXExpress's separate fixed 1- and
  2-population runs (item 30).
- The real-valued binomial is masked at `b < n + 1` (exact gamma-function continuation), not
  `b <= n` as in pyHXExpress's `nCk_real` and the prototype: the pmf is continuous in `n`, and
  means at high `p` can move (Bimodal: median 0.005 D, 90th percentile 0.18 D). Every component
  is normalised to sum to 1 over its bins (HISTORY 78): the amplitudes are areas and the
  populations are shares of the molecules at any `n` and `p`.
- A population's position `n p` is capped at the spectrum's highest bin (`p = sigmoid(logit_p)
  min(1, top / n)`), in every fit, polish, bootstrap resample, and population-test simulation;
  pyHXExpress bounds `p` to `[0, 1]` and `n` only. A population beyond the bins predicts no
  intensity, so its share was free: such resamples inflated the bootstrap's average error
  (HISTORY 335). No cap from the fully deuterated level or the D2O fraction
  (measured and rejected there).
- The percent noise sd of a series is a percentage of its undeuterated control's tallest peak
  (or the spectrum's own when there is none; kinetics runs: HISTORY 77), not of the average of
  the undeuterated and fully deuterated controls' maxima as in `run_hdx_fits` (`Y_ERR`).
  Confirmed by the owner (HISTORY 78).
- By default every bin has its own noise variance, `z b1 I + (m I)^2`, with the counting scale
  `b1` measured from the run's undeuterated controls and a fixed model error `m` (9 %)
  (`[run.fit.noise] estimate = "controls"`; HISTORY 191 and 213); pyHXExpress gives every bin
  of a spectrum the same sd. `estimate = false` restores one sd per spectrum, which is also
  what a run with too few controls falls back to.
- Bootstrap resamples add unit Gaussian noise (in noise-scaled units) to every bin, including
  bins that are zero; pyHXExpress's `fit_bootstrap` leaves zero bins unchanged and clips the
  resample to `[0, 2y]`. Confirmed by the owner (HISTORY 78).
- Back-exchange correction from the controls (control means from K = 1 fits, per-control
  fallbacks with flags); `hxex_updating.py` has no back-exchange correction (item 27). Uptake
  plots are corrected by default (item 31). Each charge state of a peptide keeps its own
  fully deuterated control; one without takes its other charge states' (`fd_other_charge`,
  item 129; combining them for every charge state, `combine_charges`, was the default from
  item 140 until HISTORY 480). Without `[run] controls` the data
  decide whether the correction runs (on when the spectra hold undeuterated and fully
  deuterated controls; `controls = false` turns it off; HISTORY 343).
- The post-fitting analysis (`hxex_utils.py` and the owner's notebooks): the hybrid rule's
  `delta_crit` uses a robust typical replicate standard deviation (the median of the
  chi-square-scaled variances), not the plain pool of Hageman and Weis, which a few broken
  replicates dominate; spectra are left out by their disagreement with their own replicates
  and by an impossible K=1 mean, not by a fixed fD range (the owner's earlier practice,
  fD < 0.1 or > 1.1, removed mostly consistent low uptake and stand-in-control overshoots);
  series with a stand-in fully deuterated control are left out of the analysis by default
  (item 140).

Fitting, differences from the prototype (the engine's regression source; HISTORY "Phase 2 plan"
and "Phase 2 status"):

- Device and dtype are explicit engine settings, not module globals; the single-measurement code
  path and `mean_bounds` are dropped.
- float32 by default on the CPU as well as the GPU (the prototype used float64 on the CPU):
  1.5 times faster, and the selected K agrees with the GPU run for 99.75 % of the intact-peptide
  benchmark; `dtype = "float64"` remains an option (item 46).
- `n_max` is `n_max_factor` times the exchangeable sites (default 1.2).
- Gradient clipping per measurement, no L-BFGS (`lbfgs_steps=0`; a per-measurement
  Levenberg-Marquardt polish instead), so a spectrum's fit does not depend on the rest of the
  batch.
- Every random number of a measurement comes from a generator seeded by `seed` and what the
  measurement is (`Measurements.random_id`: sample, peptide, modification, range, charge,
  replicate, time, role, label; not the spectrum id, which carries the project's name), so runs
  are reproducible and independent of batch position and size, the project's name, and the file
  layout (item 182).
- A K with a nested start is also fitted from the k-means start (`FitConfig.kmeans_after_warm`),
  so a K in a run of several is not worse than the same K fitted alone (item 30).
- The k-means start clusters the bins weighted by their rounded intensities (the same clusters as
  the prototype's k-means on that many copies of each bin), batched over the measurements, with
  centroids starting at the weighted quantiles instead of random points (item 85).
- An optional exact screen (`FitConfig.screen`, off by default) skips the K that cannot be
  selected, from a lower bound on the loss of any mixture; the prototype fits every K (item 85).
- Bootstrap: a failed resample is dropped for that measurement only (the prototype discarded the
  iteration for all), a measurement whose own fit failed is not resampled, and resamples are
  seeded per iteration and measurement identity.
- An optional population test (`[run.population_test]`, off by default) decides each
  spectrum's number of populations by a simulated null instead of BIC or AIC, with a width
  check against populations narrower than deuterium allows, and the analysis decides each
  peptide set's and residue's from the same test (HISTORY 174; `docs/ANALYSIS.md` "The
  population test"); pyHXExpress chooses K per spectrum by its criterion or bootstrap
  p-values.

Fragments (`hxex_fragments.py`; HISTORY item 36):

- Fragments are sliced by residue (it slices characters, so `PEPacKTIDE` b4 gave `PEPa`; HISTORY
  "Sequence syntax and PTMs", item 2).
- `ALL` and open ranges mean lengths 1 to the number of residues (it used `start_seq` to
  `end_seq`, the same only when the parent starts at 1).
- A parent `modification` other than `ion_type:M` is refused rather than copied to every
  fragment.
- Kept: the default charge limit is the parent's charge minus one.

Known differences in results (findings, not rules):

- z fragments: hxex's deuteration is up to 0.25 D above pyHXExpress's on several peptides; a
  closure test (c plus the complementary z against the precursor) favours hxex, so the offset is
  most likely pyHXExpress's (items 35, 39 to 41).
- 1+ c fragments from a 4+ precursor: pyHXExpress's values are 0.3 to 0.6 D above its own values
  from the 3+ precursor while hxex agrees with itself; the difference is pyHXExpress's (item 39).

Planned, not built:

- The HX-Express writer will write the peak-picked spectra under the file name the reader
  expects (pyHXExpress writes the raw spectra under a name its own reader does not read; "Results
  bundle and replotting", HISTORY "Later goals").

## Next steps

1. **Phase 3 (controls and results): done** (items 27 to 29: controls and the back-exchange
   correction, quality flags, their bundle tables and the run stage). On the Bimodal
   unfolding-like spectra the correction raised "both populations recovered" from 22 % to 71 %, so
   it matters for the reported means.
2. **Phase 4 (reports and plots): done except the sequence-coverage map**, which moves to the
   post-fitting analysis below (item 31; the large-dataset benchmark, item 32, met the Phase 4
   target). **Run stage** (`hxex.pipeline`): done (item 29). HX-Express-style output of the run is
   still open.
3. **Post-fitting analysis (designed 2026-10-13; phases 1 to 5 of its peptide branch built,
   including comparisons between runs): see `docs/ANALYSIS.md`.**
   Analyses that work on the protein rather than on one spectrum: coverage map, residue-level
   uptake per population, the one-or-two-population choice, comparisons between samples and
   between runs, region summaries, kinetics and export. A peptide (MS1) branch comes first and a
   fragment (MS2, MS3) branch after it; pyHXExpress's `hxex_utils.py` is the reference for the
   peptide analyses, rewritten for hxex without pyHDX or proplot. Phases, decisions and open
   questions are in `docs/ANALYSIS.md`.
4. Open design items: how K is capped by the number of bins; whether to add bounds on the means
   (per component, with decisions on K above the number of bounds) or a fixed-population
   (fractions only) mode for unfolding studies; fragment-ion amide counts (see "Risks and open decisions").
5. **Speed up reading scan files** (owner, 2026-10-16). DONE for the measured case (HISTORY
   94): 17 Thermo files of a targeted LC-MS dataset, about 23 min before, now 2.3 min. The time
   was not in pythonnet but in two Python loops over the scans, once per target. What is left
   (about 8 s per file: summing profile scans, the scan table through pythonnet) is spread
   out; reading files in parallel processes is the next step if it is needed.
6. **Audit of 2026-10-17: fixes, the overwrite contract, the readability pass and five design
   items** (control identity by label; the run as a variable in the analysis; the two-direction
   protection model; a picking window from the resolving power; a user guide). Findings,
   decisions and execution order are in `docs/AUDIT_2026-10-17.md`.
7. **User guide and tutorials** (owner, 2026-10-17). The documents in `docs/` are written for
   the developer; a complete pass to create user-friendly documentation and tutorials (inputs,
   a worked project from `hxex init` to `hxex analyse`, what every table and figure holds) is
   an open TODO. Begun 2026-10-19 (HISTORY item 107): `docs/guide/` with the inputs, the
   experiment types, the outputs and a generated settings reference. The worked tutorial on
   the published B5 data, with a notebook and a download, was added 2026-10-20 (HISTORY 127).
8. **Does retention depend on the charge state?** (owner, 2026-10-20; a future TODO, not part
   of the tutorial.) The fully deuterated retention is a property of the peptide (sequence,
   time on the column: HISTORY 126); check whether the charge states of one peptide also agree,
   which would let `fd_disagrees` compare across charges and the kint model treat them as one.
   First step built (HISTORY 129): a missing or rejected fully deuterated control takes the
   same peptide's other charge states in the same sample (`fd_other_charge`); in the tutorial
   data the measured charge states agree to within 0.006. In infusion kinetics, where all
   charge states are in the same scans, they agree within about 1.5 % of the deuterium
   present (HISTORY 130), so `fd_other_charge` now counts as a measured control for the
   back-exchange start of the protection fit. From HISTORY 140 the retention was combined over
   charge states by default (`combine_charges`); since HISTORY 480 it is not: a higher
   charge reads less deuterium, which each charge state's own control cancels. Still open: the kint model treating charge states as one.
9. **Spectrum quality screens** (owner, 2026-10-23; HISTORY 149, 151, 152). Built: five
   fit-free scores for another species in the raw spectrum (`screen_*`, computed at picking,
   in the bundle and `spectra.csv`), and `[analysis.filters] spectrum_quality_filtering`
   (none / loose / strict, default loose) that removes (controls leave the correction too),
   keeps at K = 1 only, or warns; `accepted` in the review keeps a spectrum; fragments are not
   screened. Since HISTORY 199 a high `screen_beyond_reach` also removes (loose 0.5, strict
   0.3). Later the same setting holds the weak-spectrum rule (after the noise model), and
   fragment levels if fragment data are ever scored.
10. **Retention windows from the data** (owner, 2026-10-24; built 2026-10-24, HISTORY 165:
   `[input.scans] find_peak`, the peptide table's `run` column, `rt_start`/`rt_end` per spectrum;
   still open: the ambiguity flag, fragments). For LC-MS scan files,
   find each peptide's elution in the runs themselves, as well as using any range a peptide
   table or metadf-style file gives (`rt_start`, `rt_end`, kept as they are). Prompted by a
   public Orbitrap whole-cell digest whose tables give only one retention time per peptide:
   a fixed window guessed from the gradient took in co-eluting peptides (HISTORY 162). The
   reference practice (owner, 2026-10-24): HDExaminer starts from each peptide's retention time,
   usually from an MS/MS identification run, adjusts the LC peak it uses automatically for
   each spectrum (so it can move somewhat from the undeuterated control's), and lets the user
   move the peak's boundaries by hand. So the likely shape: a given time as the start, a
   per-spectrum (run and peptide) peak found near it, and a user override of the boundaries.
   Proposed home (2026-10-24): the peptide table, not the review table (windows act when the
   scans are summed, before spectra.csv exists): given `rt_start`/`rt_end` used as they are; the
   found windows written as a copy of the peptide table with a `run` column (one row per
   peptide and run, shared by its charge states: retention belongs to the peptide); the user
   edits that copy and points `[input] peptides` at it, its windows winning over finding (the
   pattern of the user review table). Needs a `run` column and charge-free rows for the
   retention columns in the peptide table. To design: the chromatogram from which isotope positions
   (a labelled envelope moves); how wide around the apex (a multiple of the peak's width); the
   search range around the given time; what to do when two species elute within it; where
   the found boundaries are recorded and shown; and what `hxex check` reports. Prototype
   (HISTORY 164): chromatogram summed over the predicted bins (+-10 ppm), smoothed over about
   2.5 s, nearest local maximum to the given time within +-0.5 min, window apex +- half the
   half-maximum width: a third fewer artefactual populations, uptake unchanged; the ambiguity
   rule needs rethinking (it flagged half the spectra of a crowded digest).
11. **The remaining interference: near-isobaric species** (owner, 2026-10-25; HISTORY 166).
   Built: the picker's m/z check (`[run.picker] off_mz_sd`; quality flag `off_mz`;
   `spectra.csv` `envelope_offset_ppm`, `envelope_offset_limit_ppm`). Tried and not adopted: a
   per-bin apex rule (a bin whose window holds only a flank set to 0 or left out of the fit:
   uptake worse either way), a fixed ppm limit (removed 30 % of the known-answer series),
   recentring every series (nothing gained). Recentring the flagged series (`recentre`, on by
   default from item 166) was REMOVED in item 200: the DDA identification runs showed it read
   another peptide in most series; the flagged series are now left out of the analysis by
   default (`[analysis.filters] off_mz`; item 166's "costs good values" counted values of other
   species as good). Open: the series whose
   undeuterated envelopes are inconsistent (M, M+1, M+2 tops disagree: 32 % of their time
   points off on the Orbitrap digest, no worse than the rest on a Q-TOF); then the set test
   (HISTORY 162). The gap to HDExaminer (item 167): mostly series whose undeuterated control is
   another species; `stand_in_controls = "exclude"` now also leaves out `m0_high` series, and
   the programs then differ at 0.6 % of the kept peptide-times.
12. **The population test** (owner, 2026-10-25; design in `docs/ANALYSIS.md` "The population
   test"; evaluations HISTORY 169-173; built HISTORY 174). One calibrated test of the number
   of populations for each spectrum, each peptide set and each residue: opt-in
   `[run.population_test]` (simulated null per spectrum), the width check, the peptide-wide
   undeuterated cap, `[analysis] populations = "population_test"`, residue tiers up to three and their
   figure; `hxex resume` adds the test to an existing bundle (HISTORY 214). Open: fragment
   series.
13. **Per-bin noise from the controls** (owner, 2026-10-28; HISTORY 187-191; the default since
   2026-10-31, HISTORY 213; `estimate = false` for one sd per spectrum).
   `[run.fit.noise] estimate = "controls"`: each bin's variance `z b1 I + (m I)^2`, the counting
   scale `b1` measured once per bundle from the undeuterated controls that pass the loose
   screens and sit below the run's distortion onset (per-sample values reported, a warning when
   a sample differs), `model_error` m = 9 % fixed (calibrated on three Q-TOF datasets). The
   fit, the screen's loss floor, the bootstrap and the population test's null all use it.
   Agreed path: opt-in first, then the default once the checks pass, the Orbitrap excepted until
   its own look (owner: start from the instrument information in the .raw files). Checks
   (HISTORY 191): screen, regression and GPU parity pass; with the population test it lowers
   false splits of the controls and raises correct K on the known-answer set; with the criterion
   alone it is mixed. Owner (2026-10-28): not the default until it is more reliable; owner
   (2026-10-31), after the per-bin refits of the tutorial data and the benchmark and a split-half
   null check (HISTORY 213): the default for every run. Not yet done: the
   lost-signal zone (bins below 1-2 % of the tallest peak) and outliers in one replicate
   (steps 2-3 of the noise plan). The counting scale from a run's own scans, one curve per
   scan file, which the Orbitrap needs (its residual-route b1 is 15 times too large): item 43.
   **The model-error term retired** (2026-12-07, HISTORY 460 and 461; the noise study of
   2026-12-01 to 2026-12-07, owner's decisions in the private plan `arm3s.md`): the weights
   hold the scan-to-scan noise alone (`a2 + (z b1 + c2 I) F` at the fit's own prediction,
   held fixed per step: the counting-only quasi-likelihood), no log-variance term in the
   loss; a pre-summed run reads its proportional term `c` from the controls' residual beyond
   counting, or runs with `c = 0` named as a fallback; the reproducible shape misfit of real
   envelopes is measured per run from its controls by brightness band (`hxex.misfit`) and
   carried by the population test's null (smooth, correlated across bins, shared by an ion's
   replicates in the set test, plus the per-bin leftover), not by the weights; a per-run
   dependability record says what was measured and what stood in. The 9 % allowance had made
   the error bars 2-5 times too large against the scan halves and let a K = 1 fit inflate on
   a bimodal spectrum (HISTORY 291); `[run.fit.noise] model_error` is read with a warning and
   ignored.
14. **Audit of 2026-10-28** (seven reviewers; no Critical finding, nine High, 21 Medium, about
   40 Low, 27 questions). Findings, the owner's decisions of 2026-10-29 and the agreed order
   (Sessions A to D) are in `docs/AUDIT_2026-10-28.md`. Done: Session A (HISTORY 192), B
   (193), C (194) and D (195); the two deliberate differences decided there (the acetylated
   N-terminus keeps its residue-1 amide; HX-Express spectra read from the labelled column and
   the one to its right) are in "Deliberate differences from pyHXExpress" above. The BIC's
   sample size keeps every picked bin (tried without the end zero bins and reverted: they have
   meaning; HISTORY 195). Open: whether to recommend `measure = "height"` for unresolved
   envelopes (untested: the top-down example is resolved).
15. **Measure how much wider than a binomial real envelopes are** (owner, 2026-10-30; TODO,
   scratch first). A scratch simulation (stick level, Q-TOF parameters) found that envelopes
   wider than a binomial are read as two populations: with an intra-class correlation of 0.03
   (deuterium sd 6-25 % wider for 5-20 amides), 58-74 % of single-population peptides with 16
   or more amides were split, and the population test kept most of the splits (its null draws
   binomial envelopes). At 0.01 almost nothing changed. Whether real data sit near either value
   is unknown. The clean approach: fix n from the sequence (the exchangeable amides, without
   prolines and the N-terminal residue, as `chem.exchangeable_sites` with `nterm_subtract`
   gives) and fit p and rho of a beta-binomial (mean n p, variance n p (1 - p) (1 + (n - 1)
   rho); `scipy.stats.betabinom`, no new dependency), convolved with the natural envelope like
   the binomial. With n free, n and rho trade off (both widen the envelope), so fixing n is what
   makes rho measurable. Fit it to the fully deuterated controls (one population, amides nearly
   equal): uneven back-exchange between amides can only narrow an envelope, so a fitted rho > 0
   there is a lower bound on the spread between molecules that does not depend on the
   conformation (back-exchange spread across the elution peak, uneven labelling of the control).
   Spread from conformations (cooperative opening, a continuum of conformers) cannot show in a
   fully deuterated control, where every amide has exchanged; it exists only in labelled
   spectra, where it is confounded with populations. Report rho against length and charge on a
   Q-TOF and an Orbitrap dataset, beside a binomial with the same fixed n. Only then decide
   whether the model or the population test's null needs a width term.
   Measured 2026-10-30 (scratch): the method recovers rho 0, 0.01 and 0.03 on simulated
   controls. On four Q-TOF datasets the typical fully deuterated envelope is as wide as the
   binomial (median rho 0; upper quartile about 0.01), 5-27 % of controls (by dataset) are more
   than 10 % wider, and the width belongs to the peptide (it repeats across replicates and
   across charge states, and grows with charge). On an Orbitrap dataset the envelopes are
   narrower than the binomial (median 0.85 of its sd). Peptides with wider controls read as two
   populations more often in their labelled spectra. Open (owner): a flag, or carrying each
   series' measured width into its fits and the population test's null, or nothing. The
   wide controls of one protein turned out to be deamidation during the heated FD preparation
   (HISTORY 196; an opt-in correction from the peaks' m/z is built, HISTORY 197), and the FD
   stand-ins were improved
   (the same peptide in other samples, a retention map; built, HISTORY 196).

16. **Finding a series' retention time from its exact m/z** (owner, 2026-10-31; HISTORY 200,
   201). Built: `[input.scans] find_retention_time = "off" | "suggest" (default) |
   "automatic"`, `rt_search_ppm`, `rt_search_tolerance` (both measured by default), module
   `hxex.io.retention_search`, `retention_suggestions.csv`, flag `rt_found`. Scan formats with
   find_peak only. Q-TOF LC-MS runs as mzML are now read (two Waters projects, ion mobility;
   HISTORY 306, 355), but only "suggest" has run on them. Open: an evaluation of `automatic`
   on them before it could become the default; it waits for the profile fit of item 31
   (owner, 2026-11-12).

17. **A detection limit for a second population** (owner, 2026-10-31: "something to consider in
   the future if needed"; HISTORY 212). Per set, the smallest share (at a stated separation) or
   the smallest separation (at a stated share) the population test could detect, by a power
   calculation: simulate each spectrum with an added minor population, refit, and combine the
   set's statistics as the test does. It would say what a "one population" result could have
   missed, and could serve as an adaptive floor in place of the fixed `min_population`
   (adaptive floors from the share's own error were tried and lose too many real populations,
   HISTORY 212). Not started; evaluate against the noise simulation's known populations first.
   Partly done (owner, 2026-12-09; HISTORY 469): a fixed limit on
   the added population's own peak over the noise beside the 0.10 share (`[run.population_test]
   min_peak_sd`), chosen against fixed share limits and pure peak or signal limits on a
   known-answer simulation and five real datasets; the per-set power calculation itself is not
   built.
18. **The GUI** (owner, 2026-11-03; HISTORY 231). A standalone Qt window, in addition to the
   command line and Python: the project editor and the user tables first, then running stages,
   results and review, and analysis views (section "GUI", phases G0-G4). G0 to G2 built
   (HISTORY 232-236); G3 parts 1 and 2 (the tree, the review panel; HISTORY 237-242); the
   figure catalogue with `figures.md` and `hxex figures` (HISTORY 243); G4 part 1, the
   Analysis workspace (HISTORY 244); sample colours (245); several references (246); samples in
   order (247); tooltips on the figures' peptides and bars (248); then (HISTORY 249-264) PySide6
   6.12.0 excluded, the left-out column, Compute on request, the data tab with right-click to
   spectra, the Analysis list in two sections, the overview tab, Undo in the project editor, the
   sortable Tables grid, the flat list of spectra, and a series' spectra on pages. Next: column
   filters in the list; the details beside the figures (a spectrum's `spectra.csv` row, a
   series' `uptake.csv` rows) and a read-only Tables view in Results; (the series review table:
   not for now, owner 2026-11-04);
   the analysis tables (all built: HISTORY 261-280). Panel limits for the other figures (owner, 2026-11-04): done for the
   analysis figures by `[analysis] page_size` (HISTORY 276) and the Results populations
   page (on the spectra's pages, HISTORY 277) and the fragment ladder (HISTORY 278); the
   closure figure grows only with the conditions (two or three) and stays one page. Also to
   do: a data tab for every figure (HISTORY 252): done for the residue figures and region
   bars (HISTORY 273), the K=2 counts, butterfly, and protection figures, and in Results the
   uptake and populations pages through the table tab (HISTORY 274). Every analysis figure now
   lists its rows. G3's exit check passes (HISTORY 285): review edits made in the window give
   the same `hxex report` tables as the same edits made in a spreadsheet.
   Retention and drift windows are edited in the review (item 26, built: the elution tab).
   The window was audited on 2026-11-15 (docs/AUDIT_GUI_2026-11-15.md: 13 High, 47 Medium,
   72 Low; quality and speed in its Part 2); its six fix sessions are done (HISTORY 388-393);
   next, the new-user evaluation of the window. Not built: changing a figure (section
   "Changing a figure"), the series review table (owner: not for now), custom figures.
19. **Outputs borrowed from HDXBoxeR** (owner, 2026-11-04; for the future, not scheduled;
   item (1), the summary table, BUILT 2026-11-13, HISTORY 377: `summary.csv`/`summary.md` of
   every analysis and the window's HDX Summary Table tab, with `[analysis.summary]`).
   HDXBoxeR (Janowska et al. 2024, Bioinformatics, doi:10.1093/bioinformatics/btae479; R,
   GPL >= 2) applies the same Welch plus critical-interval test to HDExaminer uptake tables.
   Four of its outputs are worth adding, drawn from tables *hxex* already writes, with its
   plots as general templates and *hxex*'s figure style: (1) a dataset summary table per
   sample as Masson et al. 2019 ask for it (time points, replicates, peptides, coverage,
   mean peptide length, redundancy, mean replicate sd, `delta_crit`, back-exchange mean and
   range); (2) a volcano plot per time and sample from `compare_peptides.csv`; (3) structure
   colouring scripts (PyMOL, and a ChimeraX attribute file) from `compare_residues.csv` with
   the significance maps' colours, significant residues only; (4) a per-peptide uptake
   overlay of every sample with error bars from `species_uptake.csv`. Not copied: the
   maximum-of-significant-peptides residue reduction, equal-replicate trimming, the critical
   interval multiplier, percentage heat maps, boxplots, HX-Express input files. Its plain
   pooled critical interval at alpha 0.01 differs from *hxex*'s robust `delta_crit`
   (HISTORY 140) and stays different.
20. **Population positions capped** (owner, 2026-11-05; evaluated and BUILT 2026-11-09,
   HISTORY 335). `n_max` (1.2 x the amides) bounds a population's sites `n`, not its
   position `n p`. Built: the cap at each spectrum's highest bin (always on; needs no controls
   or D2O fraction), which ends the escaped resamples of the bootstrap. Measured and NOT built:
   a cap at the fully deuterated level (`m0 + 1.1 (mFD - m0)`, measured or stand-in) cut into
   the data where that level is low (331 K = 1 means of the intact-peptide benchmark moved, up
   to 18 D), and a cap at the exchangeable sites made true-two known-answer spectra read three
   more often; populations above full deuteration stay with the `max_fD` hold-out (HISTORY
   178-179). The 68-75 observation of HISTORY 290 (two states at fixed positions under an FD
   cap) is not pursued by this.
21. **Bug: the last spectrum of an indexed mzML marked the index stale** (found 2026-11-05 on
   msconvert output; FIXED the same day, HISTORY 295). `MzmlFile._indexed_scan` read zero bytes
   for the last spectrum (no next offset), called the index stale and read the file through from
   then on; it now reads on to `</spectrum>`.
22. **Drift-time gating for ion mobility data** (owner, 2026-11-05: evaluate first). Scans
   written with their drift bins together (msConvert's `--combineIonMobilitySpectra`, Waters
   HDMS) are now read summed over drift time (HISTORY 295). Other programs keep only each
   peptide's own drift range, which removes co-eluting species at a nearby m/z that drift at
   another time. Measure first, on the intact-peptide benchmark's Waters files: bundles from
   drift-summed spectra against bundles from spectra gated as HDExaminer gated them (its
   results table gives each file's retention and drift range per peptide), comparing the K
   chosen, the values, and the replicate agreement. If gating matters, the design would follow
   `find_peak`: each peptide's drift range found from its undeuterated control and applied in
   every file, only for files that carry drift times and without instrument settings.
   MEASURED 2026-11-06 (HISTORY 303): gating matters (summed over every drift bin, K differs
   from the gated spectra's in a fifth of the spectra and the replicate sd's q90 doubles), so
   the design is next (owner, 2026-11-06: go). HDExaminer's gates on the benchmark (18,898
   file-peptide-charge rows): 5 bins wide (q95 10 of 200), the same peptide and charge within
   1 bin across files and samples (median; q90 2), and no shift with deuteration (fully
   deuterated against undeuterated: median 0 bins). So one range per peptide and charge,
   measured once, serves every file. Design confirmed (owner, 2026-11-06) and BUILT (HISTORY
   304; `hxex.io.drift_gate`):
   - *Reading.* A file whose scans carry an ion mobility array keeps each point's drift time
     (`Scan.binned`) while a target's scans are cut; the spectrum is summed over the target's
     range only, then picked as before. Files without drift times read as before (the reader
     looks at each file's first spectrum, so other data pay nothing).
   - *Finding the range.* Before anything else is read, the undeuterated controls' scans of
     each MS1 peptide (as its spectra take them, `find_peak` included): the intensity within the
     picker's window of the undeuterated isotope peaks (clusters >= 5 % of the tallest) per drift
     time, summed over scans and every sample's controls; the range is the apex and the drift
     times either side down to 20 % of it (`SHARE`; 10 % before the corrected profiles, HISTORY
     376), one range per peptide ion for every file.
     The undeuterated files are read twice (once for the profiles).
   - *Unclear ranges.* A peptide ion without an undeuterated control with signal keeps every
     drift time; so does a fragment. Flag `drift_unclear` (series): no range, or a second peak
     >= 50 % of the apex outside the range that the ion's isotope spacing does not tell apart.
     BUILT (owner, 2026-11-06; HISTORY 306): with such a second peak, the intensity on the ion's
     isotope peaks against that at the midpoints between them decides (another charge state at
     the same m/z drifts elsewhere and puts peaks between the ion's); the peak whose on-peak
     share is higher by 0.2 or more is taken, whichever is taller, and is not flagged. The
     drift-m/z trend of the charge was not needed.
     BUILT (owner, 2026-11-12; HISTORY 376): the
     profiles are measured on m/z corrected by each undeuterated file's own offset (measured on
     its targets summed over every drift time), and each drift peak >= 10 % of the apex gets
     its m/z position; a chosen range off the ion's m/z (> 4 robust sd of the run's single-peak
     ions) with another drift peak on it (< 2.5 sd, closer by > 3 sd) is flagged
     `drift_unclear` and that peak's range named in the log and the record (`better`).
     BUILT (owner, 2026-11-13; HISTORY 378): that
     range is used, the tallest peak's kept in the record (`tallest`), the flag kept; all 5
     ions named on the two datasets came out better.
     With them the share went from 0.1 to 0.2 (edge bins just above 0.1 widened ranges and
     added other ions' intensity to labelled spectra; 0.2 better on both datasets).
   - *Settings and outputs.* `[input.scans] drift_gate` ("auto", the default; false: every drift
     time; a record written before it reads as false); peptide-table `drift_start`, `drift_end`
     (ms, both or neither) take the place of the range found; spectra and spectra.csv columns
     `drift_start`, `drift_end` (written only when a range was used); the read record's
     `drift_gate` entry lists every range (apex, second peak, files, m/z position, drift peaks,
     better range and the tallest one it replaced), the run's position scatter, the files' profile offsets and the unclear
     series.
   - *Not done.* `find_peak`'s chromatogram is still summed over every drift time. Gating it
     was measured (HISTORY 311) and not needed: on the benchmark the found peaks scatter more
     than a fixed window around one time per sample and time point, gated or not.
   - *m/z calibration of such files* (owner, 2026-11-06): it must not need HDExaminer's files
     (with them, SpecExport would serve). The benchmark's uncorrected files sit about +23 ppm
     from theory (+41 over one stretch of acquisitions), beyond the picking window; HDExaminer
     shifted each file by a constant, msConvert's lockmass correction scatters -11 to +7.5 ppm.
     BUILT (owner, 2026-11-06; HISTORY 306): `[input.scans] mz_calibration = "auto"` (default;
     mzML and Thermo files, any instrument): each file's offset is the median of the picker's
     offset over its MS1 peptide spectra with signal (labelled and controls alike; at least 10),
     divided out of those spectra before picking; fragments keep their m/z. Recorded per run in
     the read record and per spectrum (`mz_calibration_ppm`, spectra.csv), shown by `hxex info`;
     a record written before it reads as false. Not done: a slope in m/z within a file (none
     needed on the benchmark); fragment ions (an ion-type mixture moves their peaks).
23. **The fragment ions' isotope envelope may be wrong** (owner, 2026-11-05: check carefully,
   on the private targeted Orbitrap dataset). The envelope that places and shapes a fragment's
   bins (`[run.envelope]`: the ion type's composition, or a mixture of ion types a hydrogen
   apart) looks as if it does not match the fragments' undeuterated spectra. To check before
   any fix: the undeuterated fragment spectra against their envelope, peak by peak, per ion
   type, charge, and MS level (MS2, and MS3 with its HCD pre-activation), as was done for the
   peptides' (HISTORY 186); the ion-type mixture weights (`mode = "mixed"`) and the hydrogen
   transfers (c-1, c+1, z+1); the charge a scan records (that dataset's MS3 trailer charge is
   wrong for some precursors). Keep apart what the instrument removes: that dataset's Orbitrap
   scans are reduced profile (HISTORY 299-300), so a fragment's weak isotope peaks are deleted
   scan by scan and its summed envelope reads narrower than its composition even when the
   composition is right. CHECKED 2026-11-05 (HISTORY 302): the envelope is right (single
   scans: peaks above 10 x the recorded noise read 0.96-0.98 of it for M, c-1 and z-dot, MS2
   and MS3); the misfit is the cut, which deletes most fragment isotope peaks because they sit
   near the noise in every scan. Next: item 24.
24. **Fitting through the instrument's per-scan cut: fragments at K = 1 first** (owner,
   2026-11-05: needed to fit weak cut data reliably; design to be evaluated before building).
   FIRST SCOPE BUILT 2026-11-06 (HISTORY 308: `[input.scans] scan_cut`, fragments at K = 1,
   Thermo raw files and mzML converted with `-N`; the response curve measured, not the Gaussian
   hard cut below; variance unchanged). DEFAULT 2026-11-07 (owner; HISTORY 314): `"auto"`
   for the reduced files that record their noise; flag `below_noise` (< 4 x noise). The mixture
   weights below were settled 2026-11-07 with nothing to build (HISTORY 316, 318). Next: MS1
   peptides (measured 2026-11-24 on the Orbitrap digest, item 43: the cut-aware reading at
   K = 1 is the best arm on every K-independent yardstick; through the cut at every K it is
   worse, so K > 1 waits for a population-test null drawn through the cut). DESIGN DRAFT for
   that step below (*MS1 peptides*, 2026-11-25; owner to read before anything is built).
   - *The data.* Reduced profile scans (HISTORY 299-300): in each scan a peak whose top is
     below about 2-3 x the recorded noise is deleted (softened by the noise: deleted in 50 % of
     scans at 2-3 x, 21 % at 3-5 x, 1-2 % above 10 x), the survivors near the cut read high
     (1.2-1.6 x), peaks above it keep their height. A fragment spectrum sums the scans of its
     condition (~90 on the targeted dataset), each near the noise; undeuterated fragment
     centroids read 0.5-2.8 D high in the dimmest third, a few hundredths low in the brightest.
   - *The model.* Compare like with like: pass the prediction through the same cut. A summed
     bin's expected value is the sum over its scans s of E[T(F w_s + e_s)], where F is the
     fit's prediction for the bin, w_s the scan's share of the series' signal (its elution
     profile), e_s the noise (sd sigma_s, recorded at the bin's m/z), and T keeps a value above
     the cut kappa sigma_s and gives 0 below; with Gaussian noise and a hard cut, E[T(mu + e)] =
     mu Phi((mu - kappa sigma)/sigma) + sigma phi((mu - kappa sigma)/sigma), and its variance has
     a closed form too, which joins the per-bin variance. kappa per instrument or run, fitted to
     the deletion curve the data show (as measured on two instruments); w_s from the per-scan
     intensity of the channel's whole fragment ladder (M and every fragment row summed; the M
     alone followed another species for one of 18 precursors, item 25), shared by all fragments
     of that precursor and condition.
   - *Mixture weights* (`[run.envelope] mode = "mixed"`: c-1 with c, z-dot with z+1). Measured
     on the targeted dataset (2026-11-06): the weights belong to the fragment (most fragments
     one ion type, a minority real mixtures, not predicted by length or charge, different
     between precursors) and agree between its MS2 and MS3 (difference 0.00); in dim series they
     drift to the heavier component. The proposal then was to share each fragment's weights
     across its conditions, fitted from its brightest references, and to give a fragment dim
     everywhere the typical weights (pure c for the c-1 label, pure z-dot) with the cut-aware
     fit. SETTLED 2026-11-07, nothing to build:
     - The cut's drift is real only below 4 x the noise, where spectra are already flagged
       `below_noise` (HISTORY 316: on bright scrambling standards MS2 and MS3 weights agree,
       median difference 0.000; summed tails read heavy by +0.41 H below 1 x, +0.12 at 1-4 x,
       0.00 from 4 x). Pooling MS2 with MS3 by brightness would remove it, and typical weights
       are 0.3-0.7 H wrong for real mixtures. Not built (owner): no fallbacks for data below
       the noise.
     - The heavier weights at middle brightness (5-10 x) are chemistry, not the cut (HISTORY
       318): hydrogen-transfer ion types (z-dot -> z+1, c -> c+1) of particular fragments,
       which within a parent tend to be the dimmer ones. The extra peaks sit at +H, not +D, and
       co-elute; one fragment read bright in one channel and dim in the other has the same
       weights. So the weights stay fitted per series as today.
   - *Usable brightness* (simulation, one z-dot envelope of 8 sites over 90 scans; brightness =
     the apex scan's tallest expected peak / recorded noise): below ~4 x neither fit recovers the
     deuteration; at 4-8 x only the cut-aware fit (<= 0.13 D off); today's fit needs ~30 x for
     ~0.1 D. On the targeted dataset 22 % of fragment spectra have nothing read, 31 % are below
     4 x, 10 % 4-8 x, 20 % 8-30 x, 16 % above 30 x; within a series the dimmest time point is
     below 4 x in 71-93 %, so a floor acts per spectrum, not per series. The scan count matters
     little: in reduced profile the window's empty scans add zeros, and summing only the
     elution's core leaves today's misfit unchanged.
   - *First scope.* Fragment series, K = 1 only, opt-in: in this mode fragments are fitted at
     K = 1 (no K choice: a cut-aware K = 1 cannot be compared with a K = 2 fit that ignores the
     cut; the fragment analysis uses only K = 1); the K = 1 bootstrap draws and refits with the
     same model. Mixture fits, the population test and the screens unchanged.
   - *Inputs.* Each scan's noise at each bin: Thermo raw files (centroid stream); mzML converted
     with ThermoRawFileParser `-N` (sampled noise arrays, identical to the raw file's noise,
     HISTORY 302); other mzML: the mode refuses, naming the conversion option. Waters data do not
     need it (ADC thresholds act on single ions; the benchmark shows no weak-peak loss). Stored
     per spectrum at read time: its scans' noise at the bins and their elution weights
     (fragments: ~90 scans x ~15 bins; a quantile summary of w_s / sigma_s per bin if the bundle
     grows too large).
   - *Evaluate first.* The noise simulation (phase 2's planned baseline-zeroing switch becomes
     this per-scan cut): today's fit against the cut-aware one on dim fragment-like envelopes,
     known positions; on the targeted dataset: undeuterated fragment centroids back on their
     envelope, the summed bins' zero shares predicted, then the ladder rates against the
     HDX-NMR again. Later: MS1 peptides at K = 1, then K >= 2 and the population test's null.
   - *Merged peaks* (a weak peak merged with a species within a peak width: `pick = "peak"`
     reads 0 although the window holds signal; a cut-aware model would take such a zero for a
     deletion). Measured 2026-11-05 on the targeted dataset's undeuterated fragments: 0-1 % of
     their zero bins (envelope share >= 2 %; c-1 and z-dot, MS2 and MS3), 73-89 % hold nothing
     near, the rest another species' apex >= 10 ppm away with an empty window. So fragments
     need no picker change first; on the Orbitrap digest's MS1 about half the zeroed heavy peaks
     were merged (HISTORY 299), and the plan was to mark such bins unknown before peptides.
     Superseded 2026-11-25: the cut model takes a zero for a deletion only where it predicts a
     dim peak in every scan (near the noise); a merged bin that the model expects bright costs
     the fit as a zero does today, so the merge misleads only where the cut already explains
     the zero; and the MS1 prototype of item 449 fitted through the cut with the zeros as they
     are and gave the best yardsticks (the bins the pick leaves empty were looked at again
     2026-11-23 with no change warranted). The build check below watches the brightest
     controls, where nothing is cut, for any movement.
   - *MS1 peptides: design draft (2026-11-25; from the measurements of HISTORY 449 and the
     prototype patch of the private scan-split study).* Two steps, the second only after the
     first's check is read.
     - **Step 1, the K = 1 reading through the cut.** On a reduced-profile scan file that
       records its scans' noise (`[input.scans] scan_cut = "auto"`, today's rule), every
       target read from it gets the scans' record, MS1 peptides included: the file's `scan_cut`
       entry then covers all its spectra, not its fragments alone. `records_noise` looks at
       scans of any MS level (the prototype's first snag: an MS1-only file read as "no noise").
       The record of an MS1 target is its own channel: the weights w_s from the trace of its own
       predicted bins over its planned scans (the one-member case of the ladder trace; each
       charge state its own target and trace, since their windows may differ), scans without
       signal left out as today; the noise at five m/z across its window as today. Cost on the
       Orbitrap digest (25,335 spectra of 14-33 scans): `spectra.parquet` +34 MB, the read a
       few seconds, the fit at K = 1 to 3 2m 51s on the GPU in the prototype. The K = 1 fit,
       its polish, its bootstrap (resamples around the cut reading) and the drawn curves go
       through the cut as the fragments' do (`cut_reading`, HISTORY 308; nothing new in the
       engine); the controls, the back-exchange correction and every K = 1 value follow. The
       K = 1 only rule of HISTORY 308 stays for every spectrum with a record: no K > 1 fit,
       so no criterion and no population test (self) for them; the set test holds them out
       ("the run's population test did not test"), a set of them alone reads `set_test_K` 0
       (not tested) and the residue tiers say untested; spectra of the same project read from
       files without the cut (not reduced, or no recorded noise) keep their K choice. On the
       digest this is the measured arm: labelled replicate sd median / q90 0.116 / 0.636 ->
       0.096 / 0.376 D, undeuterated centroid q90 1.42 -> 0.29, K = 1 fits missing the tallest
       reachable peak 1,485 -> 1,082, replicate calibration 1.19 (the errors about 16 % small:
       the `model_error` question follows this item, not precedes it). A review K above 1 on
       such a spectrum cannot be fitted: the review table read warns and ignores it (naming the
       cut), and the window's review panel offers K = 1 alone there, saying why (else the
       unfitted-review-K refusal of HISTORY 328 would point at `hxex run` for ever). The
       elution editor's preview follows the reader's rule (it makes the record where the
       reader would). Texts: the reduced-profile warning's "peptide (MS1) spectra are fitted
       without allowing for it" becomes "hxex fits the spectra of N of the M reduced files
       through this cut" (fragments no longer named apart); the `[input.scans] scan_cut`
       comment, the "acts on fragment ions only" warning (dropped), `hxex check`'s cut lines
       (the `fragments and` condition), the guide's "Fitting fragment ions through the cut"
       (renamed, peptides added), BUNDLE.md, `flags.md`. Reuse: the records are part of what a
       kept fit must share, so every MS1 spectrum of a reduced file is fitted again once.
       BUILT 2026-11-25 (HISTORY 462): as designed; the fit result marks the rows fitted through the
       cut (`FitResult.cut`), which the review rule, the stage check and the window read. Check
       (that HISTORY item): the Orbitrap digest reproduces the measured arm, files without a
       cut are bit-identical, and the private targeted dataset's MS1 parents at K = 2 before
       (the vials with an unprotected population) are K = 1 only now, held out of the set
       test: the cost step 2 removes.
     - **Step 1, the brightness flag.** `below_noise` fires on any spectrum with a record
       (697 of the digest's MS1 spectra at the fragments' 4 x). For peptides its level is not
       measured: in the build check, the K = 1 replicate deviation and the undeuterated
       centroid of the digest's MS1 spectra by `signal_to_noise` band (as HISTORY 314 did the
       fragments' closure by brightness) say where the cut-aware reading stops recovering the
       value. One setting `[run.quality] min_signal_to_noise` if the bands put peptides at the
       fragments' 4 x, else a second key for peptides; either way the flag's action differs by
       kind: fragments are left out of the fragment analysis (today's default list), peptides
       are flagged only (the per-spectrum filters of `[analysis.filters]` stay as they are;
       whether a `below_noise` peptide spectrum should be left out by default is a question for
       the numbers).
     - **Step 1, the check** (a scratch copy of the code, never the worktree): the digest
       reproduces the arm above within run-to-run variation; the brightest undeuterated
       controls (tops above 1e7, nothing cut there) keep their centroids to the hundredth; the
       intact-peptide benchmark's mzML (not reduced), the tutorial data and the pooled raw
       project are bit-identical; the private targeted dataset's MS1 parents, read through the
       cut now, move the closure against its parents (HISTORY 307's reference) and the
       `precursor_off` flags: dim parents expected to rise toward their fragments, bright ones
       unchanged; the known-answer set is untouched (workbooks). Then the HDX-NMR comparison of
       the targeted dataset once more, if the owner wants it (the parents enter the ladder
       differences).
     - **Step 2, K > 1 through the cut, with the null through the cut.** Measured 2026-11-24
       with the criterion alone (no population test in that project): every K through the cut
       was worse than K = 1 alone (labelled q90 0.742, undeuterated K > 1 34 %), because a free
       heavy side under the cut makes a second component cheap, and the undeuterated controls'
       minor components sit 7-8 D above the major one in 85-95 % (another species on the grid,
       item 34's business, which no fit model removes). The null of the population test (self)
       today draws from the K-population fit's plain prediction and refits the draws without a
       record: with the cut, the draw must pass the predicted curve through the spectrum's
       own cut (`cut_reading` on the prediction, the per-bin noise at the cut reading as the
       fit uses it) and the refit must carry the record (`Measurements.scan_cut` on the null
       measurements), so that the statistic is distributed as the real fits' is. With that
       null, the K = 1 only rule is lifted for spectra with a record only where the test is on
       with simulated nulls (the criterion alone cannot be trusted here: measured); the
       `decide_up_to` and chi-square paths keep K = 1 for them (a chi-square null does not know
       the cut). Yardsticks before it is kept: the fully deuterated controls' K > 1 against the
       K = 1-only arm and against the Q-TOF datasets' 4-9 % (the undeuterated rate is identity,
       not this), the labelled replicate sd q90 against 0.376 D, the width and `undeuterated_two`
       flags, and the known-answer set unchanged (no cut there). If the fully deuterated rate
       does not come down, K > 1 through the cut stays off and item 34's identity work is the
       next lever. A session each; step 2 after the owner has read step 1's check.
       EVALUATED 2026-11-25 (HISTORY pending item "K > 1 through the per-scan cut ...:
       evaluated on real data, then on simulated spectra of known K"): the lift built as
       designed, in scratch. On the digest the fully deuterated rate does not come down (20 %
       through the cut, 22 % without it, the same test; 35-38 % below p = 0.01 on the controls
       either way) and the extra readings are strays 3.6-7.3 D from the envelope; those
       yardsticks cannot tell a real second population from a contaminant (owner). On
       simulated spectra of known K (the measured single-scan readings, the halves and the
       noise curve as a run makes them): no false two in any arm, the second population found
       through the cut where the plain fit misses it (dim and minor pairs; positions within
       0.2 D against 0.6-2.5 D low), the no-cut ceiling reached from 12 x the noise and 4 D
       apart; with a co-eluting stray every fit that can resolve it reads it as a population
       (through the cut 42 %, without 35 %, the ceiling 80 %). The cut model is right; the
       digest's rate is identity (item 34). KEPT (owner, 2026-11-25): K up to the test's
       decided step through the cut, fragments included (HISTORY 463);
       whether the branch merges is the owner's decision.
       INSTRUMENT-AGNOSTIC (owner, 2026-11-25; built 2026-11-26, HISTORY 464): the
       response's two constants were one Orbitrap's; a read now measures each scan type's
       response from the dataset's undeuterated spectra (`hxex.io.cut_response`) and reads
       every spectrum through its scan type's, the built-in one standing in with a warning
       where it cannot be measured. Open: the response of a second instrument (none read yet);
       whether the plateau below 1 on some instruments should enter the amplitude's scale.
25. **Fragment windows per run, and a flag for an elution cut by the acquisition** (owner,
   2026-11-06: both agreed; build after the drift-gate work in `io/mzml.py` is merged). Today
   one peptide table drives every file: fragments always sum their parent's `rt_start`/`rt_end`
   (`find_peak` covers MS1 peptides given only an `rt`), so a run whose retention moved loses
   part of the elution or takes in another species.
   - *Measured* (targeted Orbitrap dataset, 18 precursors x 17 files, MS2 channels): retention
     moves up to ~0.6 min between runs. One precursor's elution sat partly before its table
     window in four runs (17-58 % of the signal outside), though the instrument had recorded it;
     another's early signal at its m/z was another species (its MS1 and fragments elute at the
     table time in every run).
   - *Design.* Each fragment channel (precursor, condition, MS level) finds its elution peak in
     every run with `find_peak`'s rule (smoothed trace, the local maximum nearest the table's
     `rt`, not the tallest), on a trace from its own scans: the whole ladder's positions summed
     (M and every fragment row). Measured: apex within 0.6 s (median) and 1.0 s (90th
     percentile) of the MS1 parent's peak found the same way, none beyond 15 s; the M alone
     followed another species 0.6-0.8 min away for one precursor in all 17 files. The channel's
     fragments then sum that span. To choose when built: the span (half height keeps ~0.8 of
     the signal; in reduced profile a wider one adds no noise, item 24); MS3 channels (their own
     ladder, or their MS2 sibling's span); fragments with `rt_start`/`rt_end` of their own and
     per-run rows keep them, as for `find_peak`.
   - *Edge flag.* A spectrum whose found span reaches the first or last scan the instrument
     recorded for that channel: the elution was cut by the scheduled acquisition and hxex cannot
     recover it. Measured: 5 of 306 channels, exactly the two early-eluting precursors in the
     two runs that eluted ~0.3-0.4 min early. A flag (unproven rules ship as flags); brightness
     then decides what the fit can use (item 24).
   - BUILT (2026-11-06, HISTORY 305): `[input.scans] find_fragment_peak` (opt-in) and
     `fragment_peak_width` (1.0: whole widths at half maximum; half widths kept a median 77 %
     of the signal, whole ones 97 %), the search over the parent's window and `peak_search`
     either side of its `rt`, MS3 channels from their own ladder, flag `elution_cut` (per
     spectrum). On the targeted dataset (K = 1, against the table's windows): the windows 88 ->
     23 s (median), the spectra no longer read are noise (nothing read or below 4 x the noise),
     the uptake's distance from a rising curve 0.205 -> 0.189 D (median), 8 of 612 channels
     flagged (the four of one early-eluting peptide in the two earliest runs).
26. **Retention and drift windows edited in the review** (owner, 2026-11-06: for the future
   GUI; HDExaminer lets a user move each spectrum's retention start and end, and that is one of
   its strengths). Already there: a peptide table row with a `run` column gives that run its own
   `rt_start`, `rt_end` (one spectrum per peptide ion in a fixed-time run, so per spectrum), and
   such rows stay one series (HISTORY 297, 301); `find_peak` builds a peptide's retention trace
   from one file in about a second. To build, in order:
   - *A trace panel in the review* (read-only first): the selected spectrum's retention trace in
     its run (its isotope peaks, its drift range for ion-mobility files) with the scans summed
     shaded, the same peptide's other runs faint behind it (retention moves between files: 7-20
     s on the Q-TOF benchmark, HISTORY 304), and for ion-mobility files its drift profile with
     the range. Useful alone: a window on a neighbour's peak shows at once.
     BUILT (HISTORY 312): the Results' **elution** tab (`hxex.io.retention_trace`,
     `hxex.report.retention`), read when in view; other runs = the same sample's runs of the
     series (owner); the trace at the ion's predicted bins as `find_peak` measures it.
   - *Editing*: drag the edges or type the times; written as that run's row in the peptide table
     (an input, where it acts; the edited rows listed in the Tables view; Undo as in the project
     editor). Drift ranges the same way, once `drift_start`, `drift_end` join the row fields that
     keep a peptide's runs one series (`RUN_ROW_FIELDS`; today a per-run drift row would start a
     series of its own).
     BUILT (HISTORY 317): **Edit window** in the elution tab (owner: a switch, boxes, and a
     drag across the trace or the drift profile, not grabbing the edges); a preview of the
     spectrum summed over the new window beside the one the results hold (owner: side by side,
     with a "fits at each K" switch), picked at once and fitted on the CPU after, each K started
     from the run's fit of the spectrum (0.6 s against 9 s; the run's settings and noise curve;
     no bootstrap, population test or controls); Save writes the
     run's own row (`hxex.gui.window_edit.save_window`, checked as the project reads it),
     Undo writes the table back. Drift columns joined `RUN_ROW_FIELDS`.
     CHANGED (HISTORY 321, owner: the peptide table is the file-agnostic starting point, and
     fragments have no row in it): Save writes `[input] rt_elution_windows`
     (`rt_elution_windows.csv`, `hxex.io.elution_windows`), one row per sample, file and ion (as
     the spectrum ids name it), for peptides, fragments and M ions alike; the reader applies a
     row to that file only (no peak search; the spectrum stays in its series); `hxex check`
     names rows the project does not read; the Tables view edits it. The peptide table is never
     changed by the window.
     CHANGED (HISTORY 323, owner, 2026-11-08): a row names a **peptide** (every ion of it in
     that file: charge states, the parent and all its fragment channels and ions) or one
     **ion** (an exception, for interference at its m/z; it wins over its peptide's row; drift
     ranges on ion rows only). Measured first (private elution-groups study): charge states
     within 0.36 s of each other (Q-TOF; q99 4.8 s), fragment channels within 0.42 s of their
     MS1 parent, ions with signal within 0.3-0.4 s of their channel; the owner's 21 edits all
     narrowed around that shared peak. Save defaults to the whole peptide. Not built (to
     consider): a suggestion to move a file's neighbouring peptides with an edit (their drift
     is shared: +-1 min neighbours predict an offset to ~1 s); a warning for a window that cuts
     the peak (the front of a deuterated peak reads 0.1-0.2 D heavier than its tail).
   - *Applying*: first by a full `hxex run --overwrite` (about 11 minutes on the benchmark);
     later, if that gets in the way, a partial rerun: read again only the changed spectra (with
     each file's stored m/z offset and drift ranges, not measured again), pick and fit their
     series, redo their controls, bootstrap, and population test where they change, and update
     the bundle in place with a provenance note (as `hxex resume` does).
     BUILT differently (HISTORY 326; owner chose it, 2026-11-07): `hxex run --overwrite`
     reads and picks everything, then keeps the replaced bundle's fit, population test and
     bootstrap of every series whose input is unchanged (`hxex.reuse`), fitting the rest; every
     whole-run step (peak measure, envelopes, noise curve, m/z check, controls, flags) is redone,
     so the result is a full run's up to batch rounding. `--refit` fits everything. A partial
     read stays possible later if the read time gets in the way. Since 2026-11-16 (owner) the
     read itself is skipped when nothing that decides it changed: the run takes the replaced
     bundle's stored spectra (`hxex.stored_read`: the read plan recorded with them and the
     data files' identities); `--reread` reads.
     Since 2026-11-18 (HISTORY 425) the window shows which
     spectra the table now reads differently from the run (red rows in the Results tree and
     List, a count under the tree) and puts one back to the run's window
     (`hxex.io.elution_windows.pending_windows`, `restore_run_windows`).
   - *To settle*: a spectrum's id names the scans it summed (`.../scans247-257`), so a new window
     gives a new id and its review entries would go stale; they should follow the spectrum by
     file and peptide ion. SETTLED by item 27 (built).
27. **Review decisions carried over when a rerun changes the spectrum ids** (owner, 2026-11-06:
   to consider for users). A spectrum id names the scans summed (`.../scans1322-1623`), so a
   rerun that sums other scans (`find_fragment_peak`, `find_peak`, a moved `rt_start`, item 26)
   gives new ids, and the review table's entries no longer match (HISTORY 96 keeps them as stale;
   `hxex run` warns that it skips them). On the private targeted dataset's rerun with
   `find_fragment_peak`, 15 of 18 entries lost their spectrum; matched by hand on the id without
   its scan range (file, sample, peptide or fragment ion, charge, condition), 16 of 18 went to
   one spectrum, one to two, and one to none (that channel had no peak in that run). Proposed:
   an entry that matches no id is matched on that stem; exactly one spectrum takes the decision
   (logged), several take it and are listed to be checked, none leaves it stale and named;
   `hxex check` says which entries would move. A chosen K moved this way needs its bootstrap
   (`hxex resume`, as today). To decide: whether moving is automatic or a `hxex` command that
   rewrites the review table (keeping a copy), and the same for the GUI's review.
   BUILT (HISTORY 322): automatic, in memory, the file left as it is (owner); kinetics runs
   never move (owner: their scans name the time point); several matches stay unused and named;
   the bundle's own layer is stored under the new id at the rerun; the window's writer rewrites
   the old row's id when a moved spectrum's decision changes. The table's chosen K follows
   into the run, so no `hxex resume` is needed for it.
28. **Presets: how much work a run and analysis do** (owner, 2026-11-08: to consider; names
   provisional, "all may change still"). One top-level key sets every effort setting of
   `hxex run` and `hxex analyse` at once, formalising the steps the guide's statistics.md
   ("A typical project") describes by hand. Levels (owner, 2026-11-08):
   - *quick fits*: K = 1 and 2, the population test with `null = "chi_square"`, no
     bootstrap; controls corrected; nothing drawn ahead (the window draws on demand); the full
     analysis, marked provisional. For the spectra review, retention windows, the controls,
     missing peptides, which peptides hold two populations, and where the samples differ,
     before a complete run.
   - *complete*, in two versions (owner, 2026-11-08); both draw every analysis figure, with
     `fit_rates = true` when the run has fragments:
     - *complete bimodal* (`preset = "bimodal"`): K = 1 to 3 fitted, bootstrap `ks = [2]`
       (owner, 2026-11-10: with `set_k` covering every set's K, K = 1 for every spectrum adds
       nothing; the K = 2 comparisons between samples need K = 2 for every spectrum); the
       simulated population test for one against two only (`decide_up_to = 2`, HISTORY 346).
       The 2-against-3 step with the chi-square reference (no simulations) as a flag only,
       `more_populations_possible`. Measured on the complete bundles: with the default
       analysis filters it puts at three 4 of the 4 (tutorial) and 14 of the 16 (benchmark)
       sets the simulated step does, plus 0 and 5 others; spectra 144 of 171 plus 7. Good
       enough for a flag.
     - *complete multimodal* (`preset = "multimodal"`): K = 1 to a `k_max` the user sets
       (default 3), the simulated test
       at every step. What it offers above K = 2 (owner, 2026-11-09): each spectrum's fit at
       its selected K (positions and shares) with errors; each set's average (fDavg) at the
       set's K with its error (HISTORY 344); the population tiers, up to "three or more" (no
       "four" unless data need it); between samples, the K = 1 comparison per residue, the
       peptide comparison of the set averages, and "K differs"
       (`compare_population_counts`). No residue values or residue comparisons above K = 2:
       the lever rule (one K = 1 mean between K - 1 shares) and the matching of ranks across
       peptides do not extend, and no general method is known. Rank-by-rank tests of
       positions at three were measured and rejected (no power on the benchmark's pairs, rank
       3 position errors 2.4-3.6 times too small). A test of whether two samples' K >= 3
       descriptions differ is on hold; the leading candidate (owner's idea) is a distance
       between the samples' deuteration-population points (earth mover's distance, null by
       permuting whole replicates), to evaluate on a three-population noise simulation.
       K belongs to the set wherever spectra are combined (owner): results from K < 3 never
       decide anything at K >= 3.
       Bootstrap (owner, 2026-11-10): each spectrum at its selected K (every run) and
       `[run.bootstrap] set_k` (on by default in every run, HISTORY 344, made general by HISTORY 350): every
       spectrum at the K its set's values come from, the set's number and K = 1 for sets at
       one or two. No `ks`: the bimodal analysis (K = 2 comparisons between samples) is not
       part of this level (owner: "no need to have the bimodal analysis in this mode");
       adding `ks = [2]` later and `hxex resume` adds it without making the rest again.
       Checked at K = 4 on simulated four-population sets (k_max 4): the test put them at four
       and their averages matched the truth within 0.001. `ks = "all"` rejected (owner: K = 3
       for 26,189 spectra to serve about a hundred). Bootstrap errors never choose K.

     Measured (timing study, lack_of_fit): the 2-against-3 step is 37-44 % of a complete run
     and put 4 (tutorial) and 16 (benchmark) sets at three, with no residue in a "three" tier.
     A large residual at K <= 2 does not point to a third population (the per-bin reduced
     chi-square has heavy tails: q99 15-54; a cut at the clean undeuterated controls' q99 holds
     3 of the 171 spectra the test put at three), so the flag needs the 2-against-3
     comparison itself.
   - *maximum quality* (`preset = "maximum"`): complete multimodal at the user's `k_max`
     with `n_boot = 100` (the 95 % intervals) at each spectrum's K and its set's (owner,
     2026-11-10), figures for every series. Recommended on a GPU only.

   A K = 1-only *first look* was proposed and dropped (owner, 2026-11-08: "first look risks
   being misleading on data quality"): with K = 1 only, `poor_fit` flags 3-4 times as many
   spectra, mostly ones with two populations, the multimodal-control notes are missing, and it
   saves seconds only (below). `screen = true` was dropped from quick fits: under the default
   per-bin noise it fits every K anyway.

   Proposed rules:
   - `preset = "..."` at the top level; a key written in the file wins over the preset;
     `hxex check` and the project editor show which values come from the preset and which the
     file overrides. No preset: today's defaults, unchanged.
   - Each level holds the one below, so moving up is `hxex set preset ...` plus a resume, not
     a new run. `hxex resume` already adds the bootstrap and the population test; replacing the
     chi-square test by the simulated one and adding K = 3 fits to a K = 1-2 bundle is new work
     (or `hxex run --overwrite` keeping the fits through `hxex.reuse`, item 26: to settle).
   - Presets change effort, never judgement: `alpha`, `[analysis.filters]`,
     `[analysis.choice]`, and the control thresholds are the same at every level, so quick
     fits and a complete run differ only by the evidence added (the chi-square null against
     the simulated one, the bootstrap's errors).
   - What a preset expanded to is recorded (`run_settings_used.toml`, its name in the
     manifest), because its definition may change between versions; `hxex info` and the
     figures mark quick-fits outputs as provisional.

   Never in a preset: what describes the experiment (`d2o_fraction`, control times and roles,
   `quench`, `[analysis.labelling]`, `[analysis.fragments.exchange]`, samples, reference,
   FASTA, regions, `nterm_subtract`, `time_scale`), the review, the statistical policy above,
   or the instrument settings (`resolution_ppm`, `pick`, `area_fwhm`, `scan_cut`, `find_peak`,
   `[run.envelope]`; most adapt to the data already: `measure = "auto"`, `scan_cut = "auto"`,
   and `model_error` was calibrated on five datasets, HISTORY 293). Rules that need enough data
   switch themselves off on small datasets (`outlier_sd` ten controls, `off_mz` five
   undeuterated controls, `replicate_outlier` five replicated groups), so presets need no size
   dimension. A lab-wide file of policy and instrument settings (`base = "lab.toml"`) is a
   separate idea, for later: a second hidden layer.

   Timed 2026-11-08 (private analysis_examples/presets, README; tutorial 3,874 spectra on a
   shared CPU, benchmark 26,189 on a GPU; `hxex run`): K = 1 only 32 s / 2.0 min, quick fits
   74 s / 2.4 min (as timed, with `screen`), complete 55 min / 55 min, maximum quality not run
   on the CPU (estimated 1.5-2 h) / 1 h 34 min; `hxex analyse` 13-70 s at every level. Reading
   and picking dominate quick fits. The population test is 60-75 % of a complete run (its
   2-against-3 step alone 37-44 %); 100 bootstrap resamples take 3x the time of 20 on the GPU.
   A benchmark-sized dataset on a CPU: roughly 6 h complete, 8-10 h maximum quality.

   No new `ks` form is needed: every run bootstraps each spectrum at its selected K, and
   `set_k` each set's spectra at the set's K. Names (owner, 2026-11-10): `preset = "quick"`,
   `"bimodal"`, `"multimodal"`, `"maximum"`. Build order: the population test's last
   simulated step with the chi-square 2-against-3 flag (built 2026-11-10, HISTORY 346:
   `[run.population_test] decide_up_to`, flag `more_populations_possible`); `set_k` made
   general, the K = 2 comparisons gated on a bootstrap of every spectrum at K = 2, and
   `hxex resume` adding a K newly listed in `ks` without making the rest again (built
   2026-11-10, HISTORY 350); the preset key, its expansion, `hxex check`, and the project
   editor (built 2026-11-10, HISTORY 353: `hxex.presets`; the template writes the settings
   a preset sets commented out, so that its lines do not beat the preset); moving up (and
   across: multimodal to bimodal, owner's example of a trimer whose data suit the bimodal
   analysis better) through `hxex resume` (built 2026-11-10, HISTORY 354: it fits only the
   K it lacks and simulates only the new steps, equal to a new run; multimodal to bimodal
   simulates nothing, its 2-against-3 step a chi-square flag as in a new run; down to
   `quick` refused).

29. **Residue-level outputs only for samples that are one protein** (owner, 2026-11-08: coverage,
   redundancy and resolution, and most of `hxex analyse` say nothing for pooled unrelated
   peptides, such as the known-answer test set). BUILT (HISTORY 331; owner: "try automatic as
   a default option"): `[analysis] residue_level = "auto"` makes them for a sample two of whose
   peptides overlap and whose peptides agree on the residue at every number they share; `true`
   every sample, `false` none. Not built: telling apart several proteins drawn together on one
   residue axis (samples that are different proteins); no dataset at hand needs it yet.
30. **Pooled samples: possible identities** (owner, 2026-11-09: prioritised). A pooled FASTA
   lists what may be in the sample; each peptide gets the identities its sequence allows
   (isoform, class, or ambiguous), checked against its residue numbers; comparisons by
   sequence; residue figures per form of the pool and head-to-head figures by peptide; both data shapes (pooled folders and HDExaminer state exports). Design in
   `docs/ANALYSIS.md` "Pooled samples: possible identities". Built: step 1 (state folders),
   step 2 (identities in the tables and `hxex check`), step 3 (`peptide_match = "auto"`: by
   sequence for pooled data; identities in the analysis tables), step 4 (the forms of the pool:
   a residue map per form of the minimum set of candidates, own residues marked, each form
   compared with the reference's same form; replaces the class trend figures), step 5 (head to
   head: sequences of one class at one range side by side, `compare_sequences.csv`), step 6
   (the window: an identity column in the Results tree, lists for the identity level and the
   class, identities found by **Find** in the tree and the list); a provisional
   two-population analysis per form (choice, tiers, K = 2 comparisons and maps, 2026-11-10).
31. **The picking window sized from the data, or stray peaks flagged** (owner, 2026-11-11: a
   candidate to evaluate; a position-based mask, option (c) below, chosen the same day.
   Evaluated 2026-11-12 (HISTORY 368): the mask is dropped; the direction is now a **profile
   fit**, see *Evaluation* at the end of this item).
   - *Today.*
     - The window is the constant `[run.picker] resolution_ppm`: ± 50 ppm by default,
       pyHXExpress's value, capped at half the isotope spacing (HISTORY 99-100).
     - With `pick = "peak"` it only accepts or rejects an apex, so it is a mass tolerance and
       not a peak width (HISTORY 198).
     - Files are centred by `[input.scans] mz_calibration` (HISTORY 306). Series whose
       undeuterated envelope is off the run's calibration are flagged `off_mz` and left out
       (HISTORY 166, 200).
   - *What was measured.*
     - **Apex scatter** about each series' offset (HISTORY 198): robust sd for bright peaks
       Orbitrap 2.3-2.8 ppm, Q-TOF 6-7 ppm (1.5-3 ppm within one envelope), flat in m/z; weak
       peaks 8-20 ppm.
     - **A tighter tolerance was tried and rejected (HISTORY 172).** Centred per series and
       sized from undeuterated peaks (± 16 ppm on the Q-TOF), it cut real deuterated peaks.
       On the Q-TOF those scatter ± 20-40 ppm about their predicted positions: deuterium and
       13C isotopologues blend, and the data are sampled every ~23 ppm. Fully deuterated sets
       reading two rose to 22 % and replicate outliers doubled.
     - **Scratch check, 2026-11-11** (five peptides each; the m/z offset per file taken out):
       - **Orbitrap, MSV000094510.** At ± 50 ppm, GVVPLAGTNGETTTQGLDGLSER z2 took in another
         species' peaks 44-50 ppm below the grid in its upper bins: about 11 % of the
         undeuterated envelope over bins 16-19, and 5 % of the 1200 s envelope over bins
         23-29. No screen marked them: `screen_off_position` looks at the five lowest bins
         only, and the other scores stayed below their thresholds.
       - **Q-TOF, the intact-peptide benchmark.** At ± 10 ppm, hxex zeroed real bins, one
         holding 18 % of a 20 h envelope. Bright bins' summed apexes sat +2 to +9 ppm from
         prediction (each series' own offset) after the file calibration.
       - **Scatter of the summed apexes** about each spectrum's own offset: robust sd 0.5 ppm
         (Orbitrap) and 2.3 ppm (Q-TOF).
     - So a fixed ± 10 is too tight for the Q-TOF, and ± 50 admits other species on both
       instruments.
   - *Options to evaluate.*
     - (a) **A window sized from the run:** a multiple of the scatter of its bright
       undeuterated apexes after `mz_calibration`. It would be wider for deuterated bins,
       where the blend of isotopologues widens the apex position (the reason item 172
       failed), and wider for weak peaks. Instrument-agnostic, from the data alone.
     - (b) **Keep the window and flag the strays:** an off-position check over every bin. A
       consistent offset across several bins, away from the series' own, means another
       species. A flag first; leaving such bins or spectra out only after the evidence.
     - (c) **Positions the envelope supports** (added 2026-11-11). Every envelope of the
       peptide is a non-negative sum of the natural-abundance shape shifted along the
       deuterium grid. That holds for every deuterium distribution and every number of
       populations, so solving that sum on a spectrum shows which isotopologue positions
       carry intensity. A second pick then accepts an apex only within a tolerance of those
       positions. The tolerance would follow the positions' intensity-weighted spread within
       each bin, so a bin where D and 13C isotopologues blend stays wide (the cause of item
       172's failure). The public msengine preprint narrows its m/z bins this way
       ("Dynamic ppm Recalibration", eq. 9-12: Patapoff, Patapoff and Walters, bioRxiv 2026,
       doi:10.64898/2026.09.30.755802). It works per scan on Orbitrap data, so for hxex it
       is an idea to test, not a method to copy.
     - (d) **Combinations** of (a) to (c).
   - *Why position and not intensity.* HISTORY 156 used the same shifted basis on the
     binned sticks (one intensity per nominal isotope) to find intensity no envelope can
     produce, and found that removing it barely changed the fits. That test cannot see a peak
     at the wrong m/z inside a bin the envelope legitimately covers, which is where the
     Orbitrap strays above sit (another species 44-50 ppm off in the upper bins of the
     labelled envelope). (b) and (c) test position, so they complement item 156.
   - *Direction first chosen (owner, 2026-11-11; superseded 2026-11-12, see Evaluation): mask
     by position, option (c).* A flag ((b)) alone is not
     enough even where the fitted means do not move, because the noise model is pivotal: the
     per-bin noise curve (HISTORY 191, 213, 287) and the K a spectrum takes are judged in the
     weak bins, which is where strays sit and where a ± 50 ppm window reads Orbitrap bins high
     (noise maxima plus strays). A mask that takes only supported positions should give the
     noise curve and the population test cleaner weak bins.
   - *First measurement.* Prototype (c) in scratch and compare it with today's window on the
     yardsticks below, on the Orbitrap and the Q-TOF: the noise curve's terms (counting and
     floor), K on undeuterated and fully deuterated controls, replicate calibration, the
     weak-bin reading against the natural-abundance envelope, and whether the fits move
     (item 156 measured that on the Q-TOF benchmark only). On the Q-TOF the mask must not
     zero real deuterated bins (item 172).
   - *Yardsticks.* Undeuterated and fully deuterated sets reading two, replicate agreement,
     known-answer K, the share of stray intensity taken in. Spectra with and without each
     change shown side by side before any proposal.
   - *Related:* the owner's open items (an off-position flag; contaminant flags), item 24
     (merged peaks read as 0), HISTORY 156 (strays did not move the fits there).
   - *Evaluation (2026-11-12, HISTORY 368).*
     - **The mask, measured.** On full runs it halved the undeuterated controls reading two on
       every dataset. But yardsticks that do not go through K showed that it deleted the
       peptide's own weak peaks: up to 39 % of the weakest expected bins of the undeuterated
       controls on the intact-peptide benchmark, and up to 91 % on the Orbitrap. Charge states
       agreed no better. Its gains in K were partly fewer weak bins, not truer values.
     - **Why K is a weak yardstick here (owner).** K depends on a noise model calibrated on
       today's picks. Controls are not certainly one population. Agreement with the old picker
       rewards its errors.
     - **The yardsticks used instead**, independent of K:
       - Undeuterated controls against natural abundance: their correct bin values are known.
       - Charge states of one injection: each bin's squared difference over the summed
         variances of one fixed noise curve, with its charge-dependent counting term.
     - **Still to run:** odd vs even scans of one elution (precision), and simulated profiles
       with known answers (real peak shapes, the measured noise curve, strays drawn from the
       measured off-position peaks). K and calibration are reported last, as consequences.
     - **The direction now: fit the profile, do not pick from it.** Assumptions the window
       rule failed on: one apex per bin, the apex is the peptide's, and its height or area is
       the bin's value. The profile fit (scratch):
       - one peak per bin at the position the envelope supports, with deuterium and 13C
         isotopologues weighted by the deuterium distribution;
       - each run's peak shape, measured from its undeuterated controls (on the Q-TOF, weak
         peaks are wider and heavier-tailed; on the Orbitrap the shape is Gaussian at every
         height);
       - non-negative least squares on the profile, with each bin's value the area of its
         peak;
       - free stray peaks at the profile's local maxima at least one peak width from every bin
         position, so a neighbouring species is not absorbed into a bin.
     - **The profile fit, measured** (benchmark, spectra the analysis keeps):
       - intensity beyond the envelope's reach 1.45 → 0.90 % (mask 0.70 %);
       - the weakest expected bins read 1.71 → 1.31 times their expected height (the window
         maximum's upward bias);
       - no more expected bins left empty than today;
       - charge-state disagreement 3.60 → 2.77.
       
       On the Orbitrap, the bins it leaves empty match the positions where the profile itself
       holds nothing (the reduced-profile cut). Every picker either loses peaks the profile
       has or fills bins it lacks. Closer strays took the Orbitrap's weak peaks. The pickers'
       choice between heights and areas (HISTORY 185) disappears.
     - **Identity is a separate question, upstream.** Spectra whose envelope sits off position
       as a whole are mostly another species at the chosen retention time (HISTORY 200). On the
       benchmark, a spectrum at least 6 robust sd from its injection's median offset (the
       `off_mz` scale) sits more than 1 D from its replicates in 43 of the 64 cases with
       replicates to compare. The cure belongs in the retention window. A spectrum-level flag
       for such spectra is proposed, not built.
     - **Next:** the two remaining yardsticks; then full runs with the profile-fit values (K,
       calibration, known answer); then a design note. Formats that arrive already picked keep
       today's route.
   - *The rest of the evaluation (2026-11-12/13, HISTORY 383).* Scratch record:
     hxex_private/analysis_examples/envelope_positions (README steps 7a-7k).
     - **Precision** (odd vs even scans of one elution): the centroid is more precise with the
       profile fit on the Q-TOF (median difference 0.087 → 0.070 D). Single weak bins scatter a
       little more, the price of the stray peaks.
     - **Simulated profiles with known answers** (the run's peak shapes, point noise measured
       from odd vs even scans, strays and chemical background): on the Q-TOF the error against
       the truth falls 0.033 → 0.023 and the centroid error q90 0.70 → 0.42 D. With an isobaric
       neighbour the error halves. With nothing else in the spectrum the two methods tie.
     - **Full runs on the profile-fit values** (benchmark, tutorial, noisy set):
       - undeuterated controls read two: 7.0 → 3.4 %, 3.9 → 2.3 %, 11.2 → 5.5 %;
       - the benchmark's K = 1 misses: 98 → 55;
       - replicate and charge calibration as good or better;
       - the known-answer set: K correct 83.2 → 84.2 %.
     - **Window dependence:** the profile fit hardly depends on the window. Spectra whose
       centroid moves > 0.5 D between ± 10 and ± 50 ppm: 2.3 % against 30 % for the pick.
     - **Drift gating** (raw Q-TOF with ion mobility) halves the charge-state disagreement on its
       own, and the profile fit's gain adds to it.
     - **Orbitrap: mixed.** The fit is better than ± 50 ppm everywhere. Against the hand-set
       ± 10 ppm it misses fewer K = 1 fits (1,684 → 1,281) but more controls read two
       (21 → 30 %), and dim spectra's centroids are worse: other species sit 10-50 ppm away,
       inside one peak width, where a narrow window rejects them better.
     - **A position tolerance inside the fit was dropped** (7g, 7k: multipliers 3 and 5 of the
       run's apex scatter, and a floor + counting form). On the Q-TOF it gains nothing at 5 and
       costs reproducibility at 3 (noise curve b1 × 1.5-2.3). Any tolerance empties a bright
       bin wherever the spectrum's offset is wrong (2-34 % of spectra by dataset; the
       known-answer set's K correct 84 → 51 %). The same tolerance guarded at the pick (series
       offset, a between-injection q99 by intensity, today's tallest apex kept) was dropped
       too (HISTORY 479): nothing moves on the Orbitrap, and on the Q-TOF it empties bright own
       bins mid-envelope.
   - *Design (draft, 2026-11-13, for the owner to review; nothing built).*
     - **Scope of the first build.**
       - Peptide ions (MS1, ion type M) from profile data: SpecExport, pooled, mzML, Thermo.
       - Fragment ions keep the pick. Their ion-type mixtures and the per-scan cut
         (`scan_cut`) are separate problems, untested with the fit.
       - Centroided data and formats that arrive picked keep the pick.
     - **A choice of `pick`, opt-in** (owner, 2026-11-13: one setting for how the bins are
       read, and pyHXExpress's `"window_max"` removed from the project file first).
       - `[run.picker] pick = "peak"` (today, the default) or `"profile_fit"`. With
         `"profile_fit"`, `measure` and `area_fwhm` do not apply (the values are areas).
       - The guide recommends `profile_fit` for Q-TOF data (resolving power ~20,000-25,000,
         flat in m/z), where it was measured to help.
       - On an Orbitrap the hand-set window (`resolution_ppm`) stays the advice.
       - An `"auto"` choice by instrument is not proposed. The measured difference is not one
         quantity that hxex can read from a run: on the Orbitrap it is other species resolved
         inside one peak width. Revisit after users' Q-TOF results.
     - **What the fit does, per spectrum** (as the scratch prototype, profile_core.py):
       1. Today's pick runs first. Its bin values give a deuterium distribution: a
          non-negative fit of the natural-abundance shape shifted along the deuterium grid,
          any shape and any number of populations.
       2. Each bin's position is the abundance-weighted mass of its isotopologues (deuterium
          and the fine structure of 13C, 15N, 18O, 34S by nominal shell). The peak is widened
          by those isotopologues' mass spread.
       3. The spectrum's m/z offset is scanned about its injection's median offset (± 3 robust
          sd, at least ± 3 ppm). The injection is defined as in the m/z check.
       4. Non-negative least squares on the profile points within 1.5 widths of the bins: one
          peak per bin, with the run's measured shape. Free stray peaks sit at the profile's
          local maxima (above 0.2 % of the tallest) more than one peak width from every bin
          position.
       5. Two passes: the second takes its positions from the first pass's values.
       6. A bin's value is its peak's area, in units of the height of a peak of the run's
          width. A bin with no profile point within ~0.6 widths of its position reads 0
          (sparse profiles leave zero points out).
     - **The run's peak shape.**
       - Measured from the undeuterated controls' picked peaks in three height classes
         (≥ 60 %, 20-60 %, 5-20 % of the tallest), as a median profile in units of the run's
         peak width.
       - Stored in the manifest beside `peak_measure` and shown by `hxex info`.
       - A Gaussian of the run's width when there are too few controls; the threshold is to
         be set as `measure = "auto"`'s 20 controls was.
     - **New outputs, per spectrum** (binned.parquet and spectra.csv):
       - `fit_offset_ppm`;
       - `unexplained`: the share of the fitted region's intensity that neither the bins nor
         the strays account for. A candidate interference measure; reported, not used.
         Replaced in the build by `purity` and `stray_share` (item 33 step 1, HISTORY 384).
     - **What changes downstream.**
       - `measure` (heights or areas, HISTORY 185) does not apply to fitted values; `hxex
         check` and `hxex info` say so.
       - The noise curve, fits, population test, and bootstrap read the values as today. b1 rose
         10-17 % in the scratch runs: the curve measures the fitted values' own scatter.
       - Screens, `off_mz`, and drift gating are computed from the profile as today.
       - Stored picking is reused only with the same `pick` (as today: any picker setting).
     - **Figures: the owner's call.** Today's spectrum panels draw each bin's window and
       picked apex; with fitted values a window means nothing. Proposed: draw the fitted peaks
       and the strays over the profile, as the scratch pages did (envelope_positions
       compare_pages_*.pdf). Shown side by side before anything is settled.
     - **Speed (measured 2026-11-13, one core, 300-400 spectra per dataset).** Today's pick
       takes 1.1-1.3 ms per spectrum and runs in one process (the benchmark's 26,000 spectra in
       38 s). The prototype took 98-149 ms per spectrum (25 offsets × two passes, each an NNLS).
       Two changes, same model:
       - NNLS on the Gram matrix (a Cholesky factor of the few columns' cross products) instead
         of the ~1,000-point profile matrix: identical values (differences ~1e-11), 41-58 ms;
       - offset search coarse then fine (every third offset, then the step around the best;
         pass two only the best ± one step): 14-19 ms on the three Q-TOF datasets, where 0-1 in
         300-400 spectra lands on another offset. On the Orbitrap 8 % do (its residual has
         narrow minima): there the full grid stays (about 30 ms, estimated, not measured).

       The benchmark then takes ~7 CPU-min to pick instead of 38 s: under a minute when split
       across 8 processes, as the fits are. Small against a CPU run's fits (~10 min) and
       bootstrap (hours); the largest stage of a GPU quick run unless split. A stored picking
       is reused on reruns with unchanged picker settings, so the cost is paid once. Not tried:
       a warm-started active set from the neighbouring offset (the remaining time is mostly the
       small NNLS calls).
     - **Built check:** reproduce the scratch results within run-to-run variation:
       - the K-independent tests (step5_tests.py) on the benchmark, tutorial, and noisy set;
       - 7c's full-run table;
       - the known-answer score;
       - the pick's results unchanged with `pick = "peak"`;
       - the heavy-side weak-bin shift of the window pick (window_edge README) checked on the
         fitted positions.
     - **Not in the first build:** a position tolerance (dropped); fragments; the Orbitrap
       question; the spectrum-level identity flag (separate, upstream).
   - *Built (2026-11-13, HISTORY 385): as designed.*
     `hxex.picking.profile`; `pick = "profile_fit"` in `PICKS`/`PROJECT_PICKS`; the run's
     `PeakMeasure` is `measure = "profile_fit"` with the peak `shape` (manifest `peak_measure`);
     `fit_offset_ppm`, `purity`, and `stray_share` per spectrum (binned.parquet, spectra.csv when fitted; `unexplained` replaced, item 33 step 1);
     the fit runs in up to 8 spawned processes with one linear-algebra thread each (forked
     workers each took every core). The coarse search follows the measured width law
     (`|fwhm_exponent| < 0.25`), and both passes search coarse then fine: the design's second
     pass (the best offset ± one step) missed the full grid's offset in 1.2 % of benchmark
     spectra, both passes coarse in 0.2 % (the sample of 300-400 had underestimated it). Without undeuterated controls in profile mode the run is
     refused. Figures: fitted values are triangles, labelled as such; drawing the fitted peaks
     and strays waits for the owner (drafts side by side in the private record).

32. **Exporting a series: HX-Express spreadsheets and the data behind the figures** (owner,
   2026-11-12; BUILT the same day, HISTORY 373: `hxex.report.export`,
   `hxex.io.hxexpress` writers, the window's **Export data** button (first a right-click in the
   Results tree, replaced the same day: owner, "easy to miss"); a user prefix and suffix for
   the names, and nothing replaced without asking, owner). The largest unit is one series (a peptide or ion at one
   charge in one sample, as in the Results tree: its time points, replicates, and controls).
   Two exports:
   - *HX-Express spreadsheet* (`.xlsx`). Many users come from HX-Express (an Excel macro
     that reads one sheet per peptide and charge holding every time point and replicate) and
     today assemble those sheets by hand from SpecExport files. One file per series, the
     layout `hxex.io.hxexpress` reads: row 1 one label per spectrum over an (m/z, intensity)
     column pair, columns ordered undeuterated, times ascending, fully deuterated.
     - **Spectra:** the **raw** spectra by default (what users expect; HX-Express does its own
       picking within the user's m/z limits); the picked sticks (predicted m/z, bin value) as
       an option. A bundle without its raw spectra is refused for the raw export, naming the
       series and offering the sticks.
     - **Labels:** `undeut`, `TD` (one per replicate, all replicates written; an option keeps
       only the first of each control, pyHXExpress's `removeUNTDreps`). Times as HX-Express
       writes them, replicates marked by the digits after the point: the first replicate plain
       (`30 sec`), the next `30.01 sec`, `30.02 sec` (pyHXExpress writes `30.00 sec` for the
       first, which our reader reports as a replicate marker without its plain time). A time
       that is not a whole number of seconds is written in `ms` (HX-Express reads `ms`,
       owner); a time not whole in `ms` either is refused. With `time_scale = "order"` (no
       real times) each point gets a dummy time, its rank in seconds (`1 sec`, `2 sec`, ...,
       owner), and the log lists which point became which time.
     - **Spectra left out:** those a review rejected and those an exclusion rule names
       (`[[input.exclude]]`, `[[review.exclude]]`); a user who wants one back changes its
       review status. Everything else is written, flagged or not.
     - **File name:** `SAMPLE_START-END-SEQUENCE-zCHARGE-TEXT.xlsx`, the sequence in plain
       one-letter (FASTA) form: modifications and terminal groups are not written (HX-Express
       takes them by manual table entry; users on this route know what the peptide carries).
       `-` in the sample name is written `_`, with a warning naming both. `TEXT` is `hxex`, or
       the ion type for a fragment ion series.
     - Reading the file back with `read_hxexpress_file` gives the same spectra and labels
       (the round-trip test).
   - *Plot data* (CSV only, owner). Everything needed to redraw the series' figures in one's
     own style, as files named after the series in the folder chosen
     (`STEM_bins.csv`, `STEM_raw.csv`, ...; first a folder of their own, changed the same day,
     owner):
     - `bins.csv`: one row per spectrum and deuterium bin: identity (sample, range, charge,
       time, rep, role, spectrum id), `k`, bin, m/z, picked value, fit total, each population's
       curve (`population_1` ... up to the largest K written; blank where a spectrum has fewer),
       bootstrap band low and high (blank without a bootstrap at that K), residual. Unscaled
       (normalising is a drawing option). The **selected K** by default; an option writes
       every fitted K (rows per K, as the window's "fits at each K" view).
     - `raw.csv`: spectrum id, m/z, intensity (raw points do not sit on the bins).
     - The series' rows of `spectra.csv`, `components.csv`, and `uptake.csv`, the same columns
       as the run's tables (D values corrected and uncorrected, populations, errors, flags):
       what the uptake and populations pages draw.
     - `about.csv`: hxex version and commit, the bundle, the peak measure (heights or areas),
       whether the values are back-exchange corrected, which K was written.
     A time point or a single spectrum is the same export with fewer rows.
   - *Where:* Python functions first (`hxex.report.export_hxexpress` on
     `hxex.io.write_hxexpress_file`; `hxex.report.write_plot_data`), then the window: **Export data** beside **Save figure** for the tree's selection, "Export for
     HX-Express…" on a series, "Export plot data…" on a series, a time point, or a spectrum.
     No command-line form for now (the series is the unit); a bundle-wide HX-Express export
     can follow if users ask.

33. **Windows that follow each file, and peaks chosen by identity** (owner, 2026-11-14; HISTORY
   384). Prompted by a page of the profile-fit drafts (item 31):
   an exported spectrum of the intact-peptide benchmark was another, brighter ion eluting just
   before the peptide. The windows used for that dataset's series without HDExaminer windows (one
   time per sample and labelling time, +-0.15 min, given to every replicate file) missed in files
   whose elution ran differently, because the injections alternate between two reverse-phase
   columns. Steps, in this order (6 and 7 independent of the rest), each measured before it is built:
   1. **Finish the profile fit (item 31's branch), with a quality measure per spectrum.** Replace
      `unexplained` with `purity`: within each bin's footprint (+-1 peak width around its fitted
      position), the share of the profile the bins' model accounts for (the smaller of model and
      profile, summed), averaged over the bins weighted by their model; high is good. Only what
      touches the peptide's peaks counts, so species resolved between them (common on
      high-resolution data) cost nothing (owner). `unexplained` counted strays as explained and
      ignored overshoot (one spectrum read 0.71 or 0.23 depending on what the strays absorbed);
      a whole-region share (`explained`) penalised crowded but clean spectra (median 0.60 on a
      crowded Orbitrap digest against 0.87-0.88 on Q-TOF data). Measured (scratch, worst 2 % of
      spectra by each measure, share more than 0.5 D from their replicates): purity 52 % on the
      benchmark (38 % of all such spectra caught), 56 % Orbitrap; whole-region share 46 / 55 %; the
      tallest stray against the tallest bin 43 / 47 %; signal-to-noise 24 / 27 %; brightness 15 /
      33 % (overall 2.7 / 9.8 %). Purity's median is 0.94-0.97 on all three datasets, so one
      threshold may serve every instrument (candidate 0.8: 2.4 % of Q-TOF spectra, 11 % of the
      Orbitrap set's; pages around it for the owner). Known blind spot: when the peptide's real
      envelope is missed and the bins sit on small leftovers, purity can stay high (seen on the
      Orbitrap pages): the m/z flag of step 2 covers part of it. `stray_share` (or the tallest
      stray) kept as context. Also measured: the flank pattern (a bin's fitted peak on the side
      of a taller observed peak, which cannot be a stray within one peak width) in 0.9 % of
      benchmark spectra, 60 % of them off their replicates; the 37 of them the default analysis
      kept without a flag were all in the dimmest fifth, where the screens' peak floor (5 times
      the baseline) does not see interference. Fit figures stay as they are; the profile fit
      gets its own picking-check figure (raw profile, the bins' fitted peaks in a dark neutral,
      the strays in orange, values as triangles, purity and stray share in the title): a tab on
      the spectrum in the window, a figure on request in the files, never drawn over population
      curves (owner: too busy on a fit plot). A flag points to it below the purity threshold
      (a flag first, owner's rule for unproven rules); weighting replicates by purity when they
      are combined (HISTORY 154's direction) to evaluate after. Purity for today's pick (a
      stand-in from the picking windows) to test, since the profile fit is opt-in. Redraw the
      drafts with the current branch before the figure is settled.
   2. **A spectrum off its file's m/z.** The m/z check judges a series through its controls, so
      single labelled spectra sitting 13-39 ppm from their file's median offset (files scatter
      by a few ppm) were not flagged. Proposed: a per-spectrum flag (the injection's robust scatter,
      a multiple of it), whatever the cause (window, species, column). Measure first on the
      benchmark's raw-file runs, the pooled raw project, and the tutorial: how many it flags and
      whether they are real problems. Beside it, **one verdict per peptide across samples**: the
      series check judges each sample against its own limit (`off_mz_sd` times that sample's
      undeuterated injections' scatter), so one species can pass in one sample and be flagged in
      the others. In the tutorial a 2+ ion sat at -19.4, -20.4, and -21.2 ppm in its three
      samples, against limits of 18.8, 17.9, and 22.6: flagged `off_mz` in two, passed in the
      third. Proposed: when most samples put a peptide's ion at the same offset beyond their
      limits, flag it in every sample (or judge the pooled offset against the pooled scatter).
      Measure how many series change on the three datasets first.
      *Measured and built (2026-11-14, HISTORY 386):* the per-spectrum flag
      `spectrum_off_mz` (against the injection's median, with the run's scatter for spectra of
      the same brightness, 6 x; flag only). The cross-sample verdict was dropped: pooling clears
      a sample truly off, and an adding-only rule changed 0-2 series, already flagged per
      spectrum.
   3. **The charges of a peptide share their window.** Charges co-elute; borrowing another
      charge's per-file window was the one rule that helped (below). Check whether `find_peak`
      finds a peak per ion or per peptide; then measure a peak found on the summed trace of every
      charge, and a per-file window given for one charge carried to the others in that file
      (`rt_elution_windows` peptide rows already do this when written by hand).
   4. **A peak chosen by identity, not height.** The tallest peak of a trace is often another
      species. Any automatic choice (`find_peak`, `find_retention_time = "automatic"`, the
      elution editor's spreading to other files) should score candidates on the m/z position of
      their envelope, the drift time, and agreement between charges (the m/z check, the drift
      peak choice of HISTORY 378, and the profile fit's offset hold the pieces). Builds on 2-3.
      *A case to understand (owner, 2026-11-18):* on the pooled raw project with `find_peak`
      for the controls, one undeuterated replicate's window went to a small later peak while
      every other file of the sample sat on its own elution peak. That file eluted about 15 s
      earlier than its replicates (the trace match puts them 6-21 s after it), so its true apex
      was 16 s before the peptide table's time and the small peak 15 s after it: `find_peak`'s
      nearest-local-maximum rule took the small one. Not yet confirmed by tracing `find_peak`
      itself (the drift gate or the m/z check could have removed the true peak's scans). A
      match against the replicates' traces, as the elution editor's spreading uses, would
      have placed it.
      Counted over every ion: it happens mostly in that one replicate (its `find_peak` apex
      outside HDExaminer's window for 44 % of its ions, against 16-22 % in the other
      controls), and in a second undeuterated replicate (33 %); both elute 5-6 s early by
      median, and where `find_peak` went elsewhere in them it went about 16 s late, to a later
      local maximum. To check: whether the two ran on one LC column (alternating columns were
      seen on the benchmark).
      *Where to search, measured (scratch, 2026-11-19, HISTORY 427, "Searching each
      file's elution peak at its own offset"):* centring `find_peak`'s search on the table time
      plus the file's own offset (a smooth per-file curve from its clear peaks) beats today's
      search on the benchmark on every measure and gives many more spectra that pass hxex's
      checks on both datasets; a guard keeps today's window when the aligned one sums to less
      than half of it. Proposed design for this step: that offset, with the guard, as the prior
      on where the peptide elutes; the choice among the candidates in reach still needs the
      identity scores above, because the nearest-maximum rule cannot tell the peptide from a
      taller neighbour (the +-30 s search moves with the offset, takes in a tall neighbour, and
      its height pushes the true peak below the 10 % threshold), and pooled data have many
      neighbours. Not measured: per-column offsets on the benchmark (step 5).
      *Choosing among the candidates, measured (scratch, 2026-11-20, HISTORY 429):* on both ion-mobility
      datasets the simplest change won: `find_peak`'s trace taken only within the ion's drift
      range. Most wrong choices were other species at another drift time, which the gated trace
      no longer contains. Scoring each candidate on identity (drift share, isotope spacing, m/z
      position) added nothing on top of the gate, and on the Orbitrap digest (no ion mobility)
      it lost the peptide in 2,237 series x files against 210 gained, against the DDA
      identifications of HISTORY 200: its position limit, set on clean undeuterated peaks,
      rejects the peptide's own deuterated envelopes. Identity scoring is dropped. The drift
      range can be measured without a chosen window: each ion's profile over every undeuterated
      control's scans at the table time +-15 s agrees with HDExaminer's ranges (apex within 2
      drift bins for 97.8 % of the benchmark's ions and 98.1 % of the pooled project's), better
      than the ranges measured today in `find_peak`'s own windows. Full runs (today -> design):
      labelled replicate sd q90 0.534 -> 0.174 D (benchmark) and 1.41 -> 0.81 D (pooled),
      charge-state spread q90 0.588 -> 0.333 and 7.64 -> 6.96 D, `undeut_high` 124 -> 37 and
      1,022 -> 614, no rise in K > 1 of labelled spectra. On the Orbitrap digest the offset and
      guard change nothing measurable (94.7 % of the reachable identified series x files on the
      identified peak either way; 17 gained, 6 lost).

      *Design (2026-11-20; settings and result changes agreed by the owner; built the same
      day, see "Built" below).* For `find_peak` targets
      (MS1 peptides of fixed-time runs without their own window); fragments
      (`find_fragment_peak`), rows with `rt_start`/`rt_end`, and ions with a row in the
      `rt_elution_windows` table keep today's behaviour.
      - **(a) Drift ranges first (files with ion mobility, `drift_gate = "auto"`).** Today
        `_drift_profiles` measures each ion's profile in the window `find_peak` chooses in each
        undeuterated control (`_drift_found` runs `_run_scans`, which runs `find_peaks` on the
        trace over every drift time). Instead, for a `find_peak` target the profile sums the
        control's scans at `rt` +- half of `peak_search` (15 s at the default) with no peak
        found first (`_search_target` with that half-width, `find` off). The range choice is
        `DriftProfiles.ranges` unchanged (tallest drift peak, the isotope-spacing choice, the
        m/z-position choice of HISTORY 378), so `drift_unclear` is flagged as today. Measured:
        +-15 and +-30 s alike on the benchmark, +-15 s a little better on the pooled project
        (labelled replicate sd q90 1.18 against 1.33 D in the trace-level comparison). Tying it
        to `peak_search` adds no setting.
      - **(b) The gated trace.** `find_peaks` builds each peptide's chromatogram (the sum of its
        charge states, as today) from the points inside each ion's drift range only: per scan,
        per predicted bin, the tallest point within the half-width among the drift bins in range
        (`Scan.binned`; the scans are already read with their drift times when gates exist).
        Ions without a range (no undeuterated control with signal) use every drift time, as
        their spectra do.
      - **(c) The file's own offset.** Per run, in `find_peaks`: a first pass finds each
        peptide's peak at `rt` as today and keeps the clear ones (one local maximum >= 10 % of
        the tallest in the search, its half-maximum span inside it, away from its edges);
        each clear peak gives an anchor (table time, apex minus table time); the offset at a
        time is the median of the anchors within +-90 s of it, or of the nearest 10 when fewer
        lie there. A run with fewer than 10 anchors in all keeps offset 0 (today's search),
        logged. A second pass searches `rt` + offset +- `peak_search`; the scans are planned
        over `rt` +- 2 x `peak_search` so the moved search stays inside them (offsets beyond
        `peak_search` are clipped to it). On ion-mobility files both passes use the gated
        trace.
      - **(d) The guard.** The second pass's window replaces the first's only when the trace
        summed over it is at least half the first window's sum (measured: 0.5 kept most of the
        gain and removed about half the losses; HISTORY 427).
      - **(e) The file's m/z offset in the trace** (added in the built check). With
        `mz_calibration = "auto"` the trace follows the predicted m/z moved by the file's own
        offset, measured first as for the drift profiles (the median picker offset of the
        targets' scans at `rt` +- half of `peak_search`). The pooled files sit 20-30 ppm off;
        without it the trace read their peaks off centre (pooled labelled replicate sd q90
        1.08 against 1.28 D on the extracted traces).
      - **Record and display.** The read record's `find_peak` entry keeps per run the clear
        peaks, the offset at the quartiles of the table times, the windows moved, kept by the
        guard and clipped, and the m/z offset; the run log names them per file and warns about
        runs with too few clear peaks; `hxex info` sums them up ("elution peaks"). `hxex check`
        reads no spectra, so it cannot show them.
      - **Settings.** None new (owner agreed, 2026-11-20): the offset and guard on for every
        `find_peak` project (harmless on the Orbitrap digest), the drift-first measurement on
        whenever `drift_gate = "auto"` meets ion-mobility files.
      - **Results change** for every existing `find_peak` bundle when rerun (windows, drift
        ranges, then fits), so the reader fingerprint changes (stored spectra are not taken,
        HISTORY 397).
      - **Tests** (synthetic mzML with drift bins): two co-eluting species at one m/z, the
        taller at another drift time -> the gated trace finds the peptide; a file eluting 12 s
        early with a taller neighbour 15 s after the true peak -> the offset finds the true one;
        the guard keeps today's window when the moved one is weak; fewer than 10 clear peaks ->
        offset 0 and a log line; the drift range over the search range equals the one measured
        in the true window on clean data; a fragment, a window-table row, and a run without
        ion mobility keep today's windows (except the offset).
      - **Not in scope:** the elution editor's spreading to other files (it matches traces),
        `find_retention_time` (its found times are the `rt` this design searches around), per
        column offsets (step 5), data without ion mobility beyond the offset.
      - *Built (2026-11-20, HISTORY 429):* `hxex.io.mzml` `find_peaks` (first pass, anchors,
        `file_offset`, second pass, guard, gated `_chromatogram`, the m/z offset),
        `_run_scans(drift_search=True)` for `_drift_found`, `_scans_offset` shared with it, the
        read record's `find_peak`, `hxex info` "elution peaks"; tests in `tests/test_mzml.py`.
   5. **Elution groups as a diagnostic.** Injections that alternate between two columns show up
      in the relative elution order of the peptides: `hxex check` / `hxex info` could report the
      groups, and windows would be carried only within a group. First look for the pattern in a
      second dataset (the pooled raw project, also a Synapt). The raw files name a dual-column
      inlet method but record no column per injection.
      *Measured, not built (2026-11-20, HISTORY 431; "Elution groups: one dataset of
      two"; owner: record and move on):* from the retention times of the built `find_peak`
      runs (HISTORY 429), the benchmark's alternation comes back exactly (every second
      injection; ions > 0.1 min apart 0.7 % within groups, 7.1 % between), but the pooled raw
      project shows no groups, in its own ions and in those of the benchmark's protein (its
      wild-type sequence, read from the project's own runs of that protein, alone and mixed): the shift of the His-rich
      peptides, the benchmark's column signature (+5 to +17 s in every second injection), stays
      within +-4.4 s in every pooled file. One pooled injection elutes apart from its
      replicates (6-16 s early mid-gradient, much ion-to-ion scatter), which the per-file
      offset covers in part. On the benchmark the column effect still costs after HISTORY 429:
      replicates of the His-rich peptides that span both columns scatter far more than those on
      one (centroid sd q90 5.9 against 0.2 D). Nothing is built: groups are seen on one dataset
      of two. Possible later, if a second dataset with alternating columns appears: a diagnostic
      in `hxex info` naming the two groups of files, then a search that carries an ion's own
      shift only within its group.
   6. **Re-evaluate or remove `bright`** (owner, 2026-11-14). The flag marks a labelled spectrum
      at least as bright as a control of its series flagged `saturated` or `tails_low`. Measured
      (scratch): bright spectra are no further from their replicates than others and as pure; in
      time points with both kinds, the bright replicates choose K > 1 about as often as their
      dimmer siblings (tutorial 62 vs 52 %, benchmark 12 vs 13 %, Orbitrap 31 vs 30 %), so the flag
      mostly marks peptides that are multimodal anyway. Saturation itself is real (HISTORY 220).
      Options: replace it with a sign measured on the spectrum itself (its tallest peak flattened
      against its neighbours, as `saturated` does for controls), or remove it (flags.md, outputs.md,
      the tutorial's step on bright spectra). Measure the replacement before deciding.
      *Measured; `bright` retired, nothing in its place (2026-11-20, HISTORY 432;
      "bright retired"; owner):* a sign read on each spectrum (its tallest stick against its
      K = 1 fit, over its neighbours) falls with saturation on the undeuterated controls, but on a
      labelled spectrum it cannot tell a flattened top from two real populations side by side
      (above the tutorial's onset it fell almost only on K = 2 fits), and it depends mildly on
      the envelope (short peptides read lower and noisier), so it was not built. `bright`
      separated nothing and is no longer set; the run's saturation onset (`hxex info`, the
      `noise` line) is what the guide and the tutorial now point to.
   7. **Can the peptide's envelope explain the picked values?** (owner, 2026-11-14: "maybe 1,
      not 2, maybe 3".) No one check answers it: `screen_beyond_reach`, `screen_below_mono`,
      `narrow_component`, `above_amides` and `poor_fit` each cover a part, and `poor_fit` judges a
      spectrum against its series' median misfit, so a series wrong throughout passes. With K
      free, a shape the peptide could not make is usually explained by one more population (an
      interferent on the isotope grid becomes population 2). Maybe: (a) an absolute lack-of-fit
      test at the chosen K against the per-bin noise model (now the default and roughly
      calibrated); tried once in the presets study, where the per-bin chi-square was heavy-tailed
      and the gate was left as it is; retry with today's noise model; (b) the existing pieces
      gathered into one per-spectrum verdict, so a user sees in one place that the shape is not
      the peptide's. Not pursued (owner): judging a second population by its behaviour along the
      time course. First: how many of item 33's bright spectra off their replicates and the
      silent dim ones fail (a), against how many good spectra.
      Candidate, measured (scratch, 2026-11-14): (a) where the answer is known, the undeuterated
      controls against the natural-abundance envelope. Bins at least 4 noise sd above it are put
      back to the prediction; the control's score is how far that moves its centroid, in D per
      exchangeable amide (a limit on the effect on the value, not on peak height). On the
      exported benchmark a series whose control moves by more than 0.01 (7 % of controls) is off
      its other charge in 37 % of its labelled spectra against 10.5 % for the rest; more than
      0.02 (4.6 %): 50 %; more than 0.05 (2.7 %): 63 %. An interferent sitting on a bin of a 2+
      ion in every sample was caught at 0.005 in 11 of 12 controls. Requiring the same bin in two
      samples adds little. Not yet a flag: half the controls hit are in the dimmest fifth; bright
      saturated controls move by more than 0.02 too (tutorial 9.7 %, mostly flagged already);
      read from the raw files the benchmark's controls are hit in 17-38 % with a weak signal
      (noise curve too narrow for them, or real departures: not separated). How detectable an
      interferent is depends on the peptide (to simulate: an interferent placed on each bin of a
      few real envelopes): bins where the natural envelope is tall allow a larger excess, an
      excess on M or M+1 is absorbed by the scale, long and sulphur-rich peptides are harder to
      check, and an excess near the centroid moves the value little though it can distort the
      shape.
      Candidate (owner, 2026-11-14), to measure: **a second isotope grid from the apexes.** In the
      2+ control of that peptide the peptide's own peaks sat within +-7 ppm of their positions
      while bins 4 to 8 all sat 30-40 ppm low: another ion's envelope on its own grid.
      `screen_off_position` saw only bin 4 (it reads the five lowest bins) and weighed it by its
      share of the picked intensity (0.065, removal at 0.20). The candidate: several bins whose
      apexes share an offset unlike the peptide's own, beyond the run's apex scatter for peaks of
      that height (measured on the undeuterated controls; Q-TOF deuterated peaks scatter 20-40
      ppm, so the tolerance must come from the data), scored by what those bins add to the value
      (as the centroid score above), not by their share of intensity. It needs no prediction of
      the envelope, so it applies to labelled spectra too.
      **Decided and built (2026-11-20, HISTORY 434): one flag, `low_purity`, from
      the profile fit's purity, default level 0.7 (`[run.quality] min_purity`); G and F not
      adopted.** Purity (P), the second grid (G) and an absolute lack of fit (F, at K = 1 and at
      the chosen K, against the per-bin noise) were measured on every spectrum of four datasets
      (two Synapt LC-MS projects, the tutorial data, the Orbitrap digest), each picked with `peak`
      and `profile_fit`, and judged on yardsticks that do not read their shape: undeuterated
      controls against natural abundance, charge states of one injection, replicates, and the
      Orbitrap's DDA-identified peak, split by K class and brightness. On clean undeuterated
      controls P's floor is 0.84-0.94 (2nd percentile) and envelope-flat; below 0.7, the spectra
      no existing check marks disagree with their replicates far more (benchmark median 0.15 vs
      0.004 D per amide), at K = 1 and K >= 2; the existing screens already catch 73-83 % of the
      lowest 2 %. G on labelled spectra separates nothing at K = 1; F's clean spread moves with
      charge and brightness and, ranked within its class, separates only its tails. P existed only
      with `pick = "profile_fit"` at first; since 2026-11-22 (HISTORY 436) the default `peak` pick gets it from one fit at each spectrum's own m/z offset, with
      no search (about 3-5 ms a spectrum; the bins stay the pick's), and the same flag. The
      Orbitrap controls' heavy shift came from other species picked in the far bins of the
      undeuterated reach, not from the reduced profile (which reads weak heavy peaks low).
   Evidence (scratch, benchmark): a column-aware table (HDExaminer's per-file windows for its
   series; another charge's per-file window for 169 of the 445 series it lacks; the rest the
   single time +-0.15 min) beat the single times everywhere: replicate sd q90 0.258 -> 0.221 D
   (HDExaminer's series), 0.328 -> 0.291 D (borrowed windows); charge pairs more than 1 D apart
   8.3 -> 7.7 %. Windows from each file's measured apex (checked against the files on the same
   column) were worse (sd q90 1.41 -> 1.99 D; spectra off their file's m/z 376 -> 778).
   Also open: whether that column-aware run replaces the single-time run as the benchmark's
   raw-file reference.

34. **An overlap map from the identified peptide set** (owner, 2026-11-14: a thought for a future
   test, not scheduled). Predict, for every ion, which other identified ions of the sample
   (every peptide and charge of the peptide table) would land on its bins if the LC separated
   nothing: the worst case. Then add what the run knows, and compare with the data:
   - *Worst case (m/z only):* each other ion's natural-abundance envelope (later also its reach up
     to full deuteration) against this ion's bins and picking windows (or one peak width for the
     profile fit), with the offset in ppm and the bins it touches. Two ions of the same charge
     share the isotope grid, so an ion whose mass is near an integer number of steps away sits
     exactly on the bins, where no shape check can see it (the bright spectra off their replicates
     of item 33 showed such envelopes).
   - *Expected case:* the same, kept only where the retention windows overlap (and, with ion
     mobility, the drift ranges): the ions that can actually co-elute. The ratio of the two says
     how much each series relies on the LC.
   - *Weights:* each other ion's own undeuterated intensity (its controls), so the map says how
     much of a bin it could take, not only that it could.
   - *Against the data (undeuterated controls):* peaks in the peptide's window that neither the
     peptide nor any predicted co-eluting ion explains: m/z, charge (from the spacing), retention,
     drift. A list of unidentified species, candidates to add to the peptide pool (to search in
     the identification runs, as the DDA check of HISTORY 200 did).
   Related, built: `overlapping_ion` (fragments read from the same scans, HISTORY 309, 333), the
   m/z check (item 11), `find_retention_time` suggestions (item 16). Possible outputs: a series
   column (worst-case and expected overlap share), a view in the window, the list of unexplained
   species. First test: does the expected-case overlap predict the spectra that sit off their
   replicates (item 33's lists) better than chance?
   - *Identity: are these the expected peptide's peaks?* (owner, 2026-11-22: "valuable to know if
     the peaks belong to the expected peptide, bonus points for suggesting other candidates if
     not".) The map above predicts which ions could sit on a series' bins; this asks, from the
     data, which ion the measured peaks are. The case behind it (HISTORY 436): in the tutorial
     data, peptide 13-24 at 2+ is another listed ion's spectrum in every sample, every role and
     time: peptide 55-67 at 2+ sits 20.6 ppm lower (0.015 m/z, unresolved on the Q-TOF), the 13-24
     peaks sit on 55-67's position (+0.2 ppm), and the two series' centroids agree within 0.06 D;
     in the benchmark's raw files the same 2+ ion sits at its own m/z. `off_mz` flags the series in
     two samples and misses the third by 1.4 ppm (-21.2 against a limit of 22.6), so it enters the
     analysis; the purity reads it as pure (one clean species, the wrong one), and
     `same_measurement_as` cannot see it (the picked bins differ). Not purity's question (other
     species beside the peptide's peaks), nor the m/z check's alone (how far off, not off onto
     what).
     Possible design (owner, 2026-11-22, from NMR peak lists: "is this peak claimed by another
     peptide?"), to measure first. The overlap map above is the prediction side; this is the data
     side, as assignment bookkeeping:
     - *A peak list per undeuterated injection:* the isotope clusters the run holds (one per
       species, not single peaks), each with its m/z, charge (from the spacing), retention apex
       and, with ion mobility, drift. From the raw files; with exported spectra (SpecExport) there
       is no run-wide list, only each ion's exported window, so there two ions claim the same
       signal when their windows overlap in m/z and retention and their exported profiles match
       (enough for the 13-24 case).
     - *Claims:* every ion of the peptide table claims the cluster its predicted envelope lands on
       within its retention window (and drift range), scored by position (ppm, after the run's
       m/z calibration, against the apexes' scatter for their height) and by shape (the cluster
       against the ion's natural pattern, which tells same-m/z ions of different composition
       apart where the positions cannot). The undeuterated controls carry the verdict (the
       composition fixes the envelope); labelled spectra share their series' verdict, since
       deuterated peaks move.
     - *What falls out:* (a) a cluster claimed by two ions: the weaker claim is flagged (a name to
       choose, such as `other_ion`) with the other ion and both offsets named (13-24 2+ at -20.6
       ppm against 55-67 2+ at +0.2 ppm for the cluster at m/z 739.867). Two claims are not always
       a mistake: two co-eluting species can share one unresolved cluster, and then both series
       hold both; whether the cluster's shape fits one composition or needs both tells "one species
       claimed twice" from "two species summed". (b) An ion that claims nothing near its m/z: not
       in the run at that time (a wrong window or a missing peptide). (c) Unclaimed clusters:
       species nobody assigned, matched against every peptide of the sample's sequence (any
       cleavage, charges 1-5, later common modifications) and listed as candidates for the peptide
       pool (the DDA check of HISTORY 200 found such species on the Orbitrap digest).
     Outputs: the flag with the candidates in spectra.csv / series.csv, `hxex explain` and the
     window; the peak list with its claims (a table per run). Whether a flagged series is also
     left out by default (as `off_mz` does) is for the measurement to decide. A labelled spectrum
     on another ion's grid alone stays `spectrum_off_mz`'s case.
     The list is MS1 first (full scans, peptide ions). Later steps: (i) MS2 as evidence for an
     MS1 claim, where scans whose isolation window covers the cluster exist (identification or
     targeted runs; the DDA check of HISTORY 200): fragments that match one claimant and not the
     other settle what m/z and shape cannot; (ii) a peak list of fragment clusters in MS2/MS3
     scans claimed by the fragment ions, extending `overlapping_ion` (which compares predicted
     envelopes only, HISTORY 309, 333) to the data as the MS1 list extends `off_mz`.
     First measurement: on the four datasets of item 33 step 7 (two Synapt projects, the
     tutorial, the Orbitrap digest with its DDA identifications as the yardstick), how many
     clusters two ions claim, how many series lose their claim to another ion, how many of those
     `off_mz` already flags, whether they sit off their replicates and other charge states (the
     yardsticks of item 33 step 7), and how many unclaimed clusters a sequence peptide explains.
     *Measured (2026-11-23, HISTORY 438):* a lost claim (the
     series' undeuterated cluster off its own grid and on another listed ion's) is found in the
     tutorial (13-24 2+, all three samples), the Orbitrap digest (13 series; the DDA identities
     confirm 9 of the 10 checkable pairs) and the private pooled dataset (5 ions in all 5
     samples), not in the benchmark; some are caught by no existing check. Isomers (same
     composition, overlapping windows) are 12-60 series a dataset. Unclaimed, empty and misshapen
     own clusters are mostly caught already. Sequence matching of unclaimed clusters beats its
     decoys only where candidates are sparse (benchmark 51 vs 17; pooled forms none). The
     natural-pattern leftover follows brightness and adds little. The m/z check's calibration
     misses a charge tilt (tutorial -5 to +7 ppm from 1+ to 5+). Owner's decisions: a lost series
     is left out of the analysis by default (as `off_mz`; review status accepted keeps it; the
     reason names the other ion and both offsets); isomers get a flag naming the other, no
     filter; exports (no retention windows) are judged on position alone, the reason saying so;
     MS2 evidence later.
     *Design (draft, for the owner):*
     1. *Where:* the run stage, beside the m/z check (`hxex.picking.mz_check`), on the
        undeuterated controls' stored or read profiles; every listed ion of the sample is a
        claimant (the peptide table's rows, also those with no spectrum in that injection).
     2. *The cluster:* the isotope series at the ion's charge from the tallest peak in its
        picking windows of its first natural bins (peaks >= 2 % of the profile's tallest, steps
        of the isotope spacing over the charge). Its offset to any ion's grid: the
        intensity-weighted median of its peaks (>= 20 % of its tallest) to that ion's nearest
        bin; a gross shape check (the ion's natural pattern placed at its bins leaves >= half
        the cluster unexplained: a wrong monoisotopic peak) rejects a claimant. Shape decides
        nothing between same-mass compositions (measured).
     3. *Calibration:* the m/z check's per-run line plus one term per charge for the dataset
        (refitted with the line). Changes `off_mz` on the tutorial only (one series flagged, the
        lost WT 13-24 2+; scatter 3.2 -> 2.4 ppm), none elsewhere, nothing unflagged. Decided
        (owner, 2026-11-23): built with the claims, one calibration shared by both.
     4. *Claim:* within the tolerance of the run's own-cluster offsets at the cluster's height,
        and the two ions' windows (and drift ranges) overlapping in that injection where both
        were read (exports: not known, position alone). Decided (owner, 2026-11-23): 4 x the
        robust sd of the run's own-cluster offsets at the cluster's height (finds the three
        Orbitrap series `off_mz` misses, 3-7 ppm off), not the m/z check's limit.
     5. *Verdicts:* per control own / isomer / shared / lost / unclaimed; the series takes its
        controls' most common (ties: the worse); labelled spectra share it. Decided (owner,
        2026-11-23): lost -> flag `other_ion` with the other ion and both offsets, and
        `[analysis.filters]` leaves it out by default with that reason (review status accepted
        keeps it); isomer -> flag `isomer_overlap` naming the other isomer, no filter; shared (two
        compositions, both on grid; 1 Orbitrap series, 20 pooled) -> a flag naming the other, no
        filter (name proposed: `shared_cluster`). Columns in spectra.csv / series.csv, entries in
        `hxex explain` / flags.md, tooltips in the window.
     6. *Not in the first build:* the unclaimed clusters' sequence candidates (a list needs its
        decoy rate beside it, and the pooled forms make it meaningless), the leftover, MS2.
     7. *Cost:* the claims took seconds per dataset in scratch (the pooled dataset's 6,360
        controls in about a minute, most of it the sequence search that is not built).
     8. *Tests:* synthetic two ions of one charge 20 ppm apart (lost), the same composition
        (isomer), windows apart (no claim), an export (position alone, reason says so); build
        check against the scratch verdicts and the Orbitrap DDA pairs.
     *Built (2026-11-23, HISTORY 440):* as drafted, in `hxex.picking.claims`
     (run from `pick_spectra` after the m/z check, with its calibration; `[run.picker]
     off_mz_sd = false` turns both off), the charge term in `hxex.picking.mz_check`
     (`SeriesOffsets.charge_terms`, `calibration_ppm`), the flag `shared_cluster` (owner
     confirmed the name), `[analysis.filters] other_ion` (default true; reason `on another
     ion's peaks (...)`), and the `claim*` columns. Two choices beside the draft: the claimants
     are the ions read in the sample (a peptide-table row read nowhere in it claims nothing),
     and exported spectra drop the scratch's profile-similarity stand-in for retention
     (position alone, as decided). Build check against the scratch: every lost series the same
     (tutorial 3, benchmark 0, Orbitrap 13, pooled 23, each with the same other ion), isomer
     and shared counts within 2, `off_mz` with the charge term equal on every series of the
     four datasets; the remaining differences sit at the 4 sd edge.
35. **A checkpoint of the fit stage** (owner, 2026-11-15, from the GUI audit's open question A 3:
   a run stopped during its fit stage leaves nothing on disk, although the stage is long now).
   The fits run in chunks of whole series with the plan recorded in the bundle (`chunk_plan`),
   `hxex resume` already extends the fits chunk by chunk (a higher `k_max`), and the bootstrap
   has a checkpoint (the fits are written before it starts, so a stopped bootstrap resumes):
   the fit stage needs the same, the fits so far written after each chunk (a scratch file in
   the output folder, or the bundle with the fit marked pending) and `resume` continuing from
   the chunks not done. About a session; after the GUI fix sessions.
36. **The fragment ladder fits' cost** (the GUI audit's measurement M-4): a Compute with
   `fit_rates` on spends a minute in `fragments.fit_decay`'s 3,766 `scipy.optimize.curve_fit`
   calls, almost all in finite-difference Jacobians. An analytic Jacobian of the decay model, or
   a vectorised start, would cut most of it. Engine work, a later item.
37. **Peptide comparisons on the best correction both sides share** (owner, 2026-11-17). A
   comparison of two samples' peptides leaves out a series whose fully deuterated control is a
   stand-in (`[analysis.filters] stand_in_controls`), so a peptide can drop out of the
   comparison entirely: in the benchmark's per-bin run, every 30 min replicate of 94-113 z3 in
   one sample was left out that way. Instead, the comparison could fall back to the best
   correction level both sides share (own control on both, then the same stand-in on both,
   down to uncorrected deuterium, which is always shared), as the pooled head to head does from
   2026-11-17 (both sides on one shared retention; each sample's own values unchanged
   elsewhere). Open: mixed levels in one table and figure (a `correction` column, marked
   points), whether residue-level comparisons take the same rule, and whether it replaces
   `stand_in_controls` for comparisons. The rows it concerns: a comparison whose sides are
   corrected differently (one its own control, the other a stand-in), 6 of 814 tested K = 1
   rows in the private pooled SpecExport run, 73 of 860 in its raw-file run; the rest share a
   correction already (the states read the same control files). Needs first a test like the
   head-to-head one of HISTORY 413 (hide one side's control, score each correction against
   the verdict with both own controls); between different sequences that test ruled a shared
   correction out (a quarter of verdicts changed whatever stood in), and the same peptide may
   fare better since one sample's control is a real measurement of the same molecule.
38. **Groups of samples: one analysis per protein, compared across** (owner, 2026-11-18). A
   project of several proteins (heterooligomers, each protein exported per vial) analysed
   together: `[analysis.groups]`, each with its reference, its samples (labelled by vial, so a
   vial seen from two proteins lines up), and its own regions and sites; one analysis folder
   per group; peptides whose sequence another protein in the same vial shares marked
   (`shared_sequences`, default keep); a cross-group table and Regions-style figure matching
   regions by name over each protein's own residues. Also covers the gap item 29 left (several
   proteins on one residue axis). Design in `docs/ANALYSIS.md` "Groups of samples". Step 1
   built (HISTORY 414: the settings, one analysis per group, own regions and sites, `hxex
   check`, `--group`, the guide's "Regions and sites"); step 2 built (HISTORY 416: the
   `shared_with` column, `shared_sequences`, and a grey strip on the Woods and butterfly
   plots); step 3 built (HISTORY 417: `cross_group_regions.csv` and the figure); step 4
   built (HISTORY 420: the project editor's groups pages, the Sequence view by group,
   and the regions across the groups on the Analysis page).
39. **A rerun after one elution-window edit** (owner, 2026-11-18: for the future; the
   current behaviour makes sense for now). Today an edited window costs about as much as a
   fresh run on the private pooled raw project (17,104 spectra: about 22 min on the GPU), for
   two reasons. (a) The per-bin noise rule of the fit reuse (HISTORY 326, `reuse.kept_curve`):
   the earlier curve is kept only when b1 moved by less than 1 % of its standard error *and*
   the same undeuterated controls entered it (`n_controls`, `n_series`); one window edit
   changed the count by one control (4,321 to 4,320, 1,461 series, b1 12.6 both times), so
   no fit, population test (10.5 min), or bootstrap (5 min) was kept. Option: drop the
   counts from the rule and keep the b1 test (measure first how far b1 moves for such
   edits); unchanged series then keep fits made with a very slightly different curve, as
   they already do when only b1 moves. (b) The read: the read plan (HISTORY 397,
   `stored_read`) holds the whole elution-window table, so one changed row reads every file
   again (about 5.5 min there). Option: read again only the files whose rows changed and
   take the others' spectra from the bundle (needs the plan per file). (a) is small; (b) is
   about a session. (a) DONE by HISTORY 433 (2026-11-20): the earlier curve, and the fits,
   are kept when b1 moved by less than 1 % (`reuse.CURVE_SHARE`), whatever controls made it;
   the counts are no longer compared (the example above, b1 12.6 both times, keeps its fits). (b) rules AGREED (owner, 2026-11-23): only elution-window rows or data
   files changed -> read those files again and take the others' spectra from the bundle; the
   series numbered again over every run as a full read numbers them (results identical to a
   full read); a changed undeuterated control with ion-mobility bins -> the drift ranges again,
   and the ions whose range moved read again in every file; the retention search on, or any
   other change -> a full read. The read itself is faster since HISTORY 444 (files in parallel).
   (b) BUILT 2026-11-23 (HISTORY 445): the
   ions whose drift range moved are read again by reading every file (an ion is in every file,
   so this is nearly the same work, and simpler).
40. **Where a project stands, and one command that brings it up to date** (owner, 2026-11-20:
   be intentional about run versus resume; design agreed in outline, nothing built).
   - *Why.* `hxex resume` was built to add the bootstrap after the fits; each addition since
     (population test, a higher `k_max`, a new K in `ks`, presets, controls recomputed when
     `[run.controls]` changed, quality reassessed) made it a second, partial way of updating a
     bundle, while `hxex run --overwrite` became nearly incremental itself (stored spectra,
     HISTORY 397; fits, test, and bootstrap kept per unchanged series, HISTORY 326). `run`
     applies every setting; `resume` applies only the changes it was taught and records the
     rest without applying them. Case (the private targeted Orbitrap dataset, 2026-11-18): a
     project changed `fulldeut_at` and commented out the fully deuterated run, then resumed;
     resume refitted the controls with the stored roles (`pipeline.py`, the `new_controls`
     branch calls `fit_controls` without `apply_control_roles`) and kept the removed run's
     spectra (resume never reads), so one peptide stayed on a stand-in correction (retention
     0.48 vs about 0.66 of its own), its high population read above `max_fD`, and the
     population test (set) reported one population for sets it had not tested. The tooltip
     said controls changes need only `resume`.
   - *The stages.* read, pick (with the envelopes), noise (the per-bin curve from the
     undeuterated controls' picked spectra), fit, population test (run chunk by chunk with
     the fits), correction (the back-exchange controls and the quality flags, from the K = 1
     fits), bootstrap; then analyse (with `report`'s tables and figures). A chain, but a
     change redoes only the stages that depend on it: `fulldeut_at` redoes correction and
     flags, not fits or bootstrap (the correction is applied when tables are written); the
     noise model redoes fits and everything after; a new K in `ks` is a bootstrap of that K.
     Each stage records its inputs in the bundle (settings, data identities, the stage's
     code fingerprint); most of this exists already, spread over `hxex.reuse`,
     `hxex.stored_read`, and resume's comparisons (`cli._controls_to_resume`,
     `_k_max_to_resume`, `_test_to_resume`, `bootstrap.added_settings`): gather it into one
     record and one comparison used by every command.
   - *Status.* Each stage is done, out of date (naming the cause: "fulldeut_at changed: 27 h,
     was FD"), not done (never run, or stopped partway: item 35), or off (not asked for: no
     population test, `n_boot = 0`). `hxex check` and `hxex info` print the chain and what
     `hxex run` would redo; the analyse row reuses the analysis folders' `made_from`
     (HISTORY 122). The window's Run tab shows the chain as a row of stages, the reason as
     each mark's tooltip.
   - *Two modes.* `--overwrite` today names two intents. Update (keep using): `hxex run` on a
     project whose bundle exists prints the plan and redoes only the out-of-date stages, with
     no flag (it replaces only results whose inputs changed, which are stale already; user
     files and the review table kept as now). Start again: `hxex run --fresh` redoes every
     stage, replacing `--refit` and `--reread` (later, if needed, `--redo STAGE`).
     `--overwrite` is retired, accepted for a while with a note that it now means update. In
     the window: "Run (update)" and "Start again…" (owner, 2026-11-21).
   - *Earlier versions.* An update never copies the bundle (a session of small edits would
     fill a disk with near-identical copies, each remade from its recorded settings and the
     stored spectra); the manifest's provenance gains one entry per update (date, stages
     redone, settings changed from what to what), listed by `hxex info`. `[output]
     keep_previous` applies to "Start again" only; `--keep-previous` on the command line stays
     as a one-off before an update, for comparing. Analysis, table, and figure folders follow
     the same rule (HISTORY 134).
   - *`resume`.* Keeps one meaning: continue a stopped stage (the fit-stage checkpoint of item
     35, the bootstrap's existing one). To decide: keep the name for that or retire it.
   - *Order.* First, alone and small: `resume` refuses any project change outside the list it
     applies, naming `hxex run` (closes the case above), and a set whose spectra were all held
     out reads "not tested", not one population (built 2026-11-20, HISTORY 428). Then the
     per-stage record and the status in `hxex check`/`info` (built 2026-11-20, HISTORY 430: `hxex.stages`, the manifest's `stages` block, and a closing `hxex run` line saying what `run --overwrite` does now); then `run` as update (resume's incremental paths moved into it) and
     `--fresh` (built 2026-11-20, HISTORY 433: resume retired, `[output] overwrite` refused,
     report and analyse write their folders again); then the window's stage row (built
     2026-11-21, HISTORY 435: one mark per stage and per output, ✓ done, ! out of date,
     ○ not done, – off, the causes and what Run does in each tooltip; Run, Run (update), and
     Start again… apart at the right of the commands, behind a warning; no question before an
     update; a status-bar line from every tab;
     worked out off the window's thread in two passes, the quick one without the set-K check).
     Tests: each incremental path against a fresh run,
     as the preset tests do (HISTORY 354).
41. **Fragment-ion coverage: which fragments have data to fit** (owner, 2026-11-23: designed
   from drafts, built the same day, HISTORY 441; drafts
   and script in the private record
   `hxex_private/analysis_examples/fragment_coverage`). An overall quality assessment, per
   parent at one precursor charge: which fragment ions kept enough spectra after the fragment
   flag filter (HISTORY 410) to fit ladder rates, and which were never read.
   - *Layout (owner chose it over a row per ion, a row per cut with charges as sub-rows, and a
     grid of cuts).* A panel per condition (the fragment list's label or the scan conditions:
     activation, pre-activation), side by side, sharing the rows. The x axis is the parent's
     residues: the one-letter sequence below, the protein numbers above, every residue
     numbered and centred over its letter, short outward marks at the residue boundaries (top
     and bottom) so each residue reads as a segment; numbers turned upright up to 16 residues,
     on their side above. First rows: the precursor ion M at each charge, a full-width bar,
     labelled `M 2+` on the left. Then a block per fragment charge (1+, 2+, ...), each block
     a row per cut k = 1 .. n-1: the N-terminal ion of length k (`c-1:k`) as a bar left of
     the cut and its complement, the C-terminal ion of length n-k (`z-dot:n-k`), right of it,
     with a small gap at the cut so two empty bars still show where it is. Left axis names
     the N-terminal ion, right axis the C-terminal one. The c and z of a row have the same
     fragment charge (not charges adding to the precursor's less one: in ETD of a 2+ precursor
     one partner is always neutral). A cut before a proline is never targeted: its row keeps
     its place with a red P on the proline. Blocks are kept whole, also when every ion of a
     charge is left out: missing ions are part of the assessment (owner). Title:
     `SEQUENCE (start-end), precursor 3+`, nothing after it.
   - *What a bar shows.* Each fragment series (condition, ion type, length, fragment charge)
     counts its time points (the undeuterated control as time 0) with at least one spectrum
     the fragment analysis keeps (not rejected, not excluded, no flag of `leave_out_flags`;
     the precursor ion never filtered, as in the analysis). Five states, one colour ramp: every
     point kept; some left out, ≥ 4 kept; 1-3 points kept (too few to fit rates); read, every
     point left out (white, outlined); targeted, never read (hatched grey: a target in the read
     record with no spectrum). 4 is `fit_decay`'s fewest points. The number in each bar, at
     the cut end (at the right end for M), is the count of time points kept; in a kinetics
     run (every scan its own time, `io.mzml.kinetics_spectra`) it is the share kept, as a
     percentage, with the same 4-point rule. Each panel's title gives its number of time
     points. Hover and the data tab: the series, points kept and total, spectra left out per
     reason.
   - *Where.* A new figure kind `fragment_coverage` (`fragment_coverage_{parent}_z{charge}`,
     one per parent and precursor charge, a merged sample's runs side by side like the other
     fragment figures), in the fragment part of the Analysis tree and the catalogue
     (generated `figures.md`); a table `fragment_coverage.csv` in the analysis folder, one row
     per fragment series (sample, run, parent, precursor charge, condition, ion, length,
     charge, points kept, points, state, then a count per reason). Analysis only, not a
     Results tab: Results has no coverage figures (owner). The report redesign's `[report]`
     list takes it like any other kind.
   - *Not in it.* Which residues a ladder resolves (two neighbouring fragments both fittable):
     the ladder figure's business. The MS1 parent: the closure figure's reference, a peptide
     series in Results.

42. **Comparing different sequences on a numbering the user sets** (owner, 2026-11-23: a plan
   item, nothing designed). Today peptides of two samples are paired by their ranges in each
   sample's own numbering (`[analysis] peptide_match = "range"`) or by identical sequence
   (`"sequence"`); residue comparisons and overlays put residue *n* of one sample beside
   residue *n* of the other. That is right for mutants, which share the numbering, and wrong
   for different proteins: on the private three-protein heterooligomer dataset the
   all-against-all analysis paired residues 1-12 of two different proteins (MDIAIHHPWIRR
   against MEIPVPVQPSWL). Measured on the tutorial and that dataset: mutant pairs differ at
   0.02-0.14 of positions, different proteins at 0.50-1.00, so `"auto"` now pairs by range
   only where peptides differ at a third of positions or fewer, with a warning naming what it
   left unpaired; `"range"` set by hand still pairs whatever the sequences, with a warning
   (built 2026-11-23, HISTORY 442). What this item adds is the case where comparing different sequences is
   meant:
   - *Homologous domains.* The heterooligomer's proteins share an alpha-crystallin domain of
     different sequence, sometimes of the same length but at different positions in each
     protein; overlaying their uptake over that domain is a natural figure.
   - *Chimeras.* A protein whose N- and C-terminal parts differ but whose core is another's,
     numbered differently.
   The idea: the user gives each sample's numbering on a common scale, and every comparison
   by position (peptide pairing by range, residue comparisons, overlays, regions and sites)
   uses the common numbering, keeping each sample's own numbers in the tables beside it.
   Forms to choose between (none decided):
   - *Offsets by segment*, written in the project file: for a sample, residues 1-80 are
     common 11-90, residues 81-160 common 101-180 (a table per sample, or per pair of
     samples). Enough for chimeras and for domains of equal length; gaps are left
     unnumbered.
   - *An alignment file* (FASTA alignment or Clustal, made by the user's own tool), each
     record a sample's sequence with gaps; the common numbering is the alignment's columns.
     Handles insertions and deletions inside a domain; *hxex* only reads it.
   - *An alignment made by hxex* (pairwise, global or local) and shows for the user to
     confirm or edit, written as either form above. Convenient, but an automatic alignment
     is a judgement the user must check, so never used unconfirmed.
   Open: whether a peptide pairs only where both ends map into the same common range (no
   gap inside), or residue by residue; how figures show that the compared residues differ
   (each sample's own residue letter and number in the tooltips and data tabs, a mark where
   the residues differ); whether the common numbering belongs to `[analysis.groups]` (a
   group of samples of different proteins compared over a shared domain) or stands on its
   own; regions and sites given in the common numbering. Related: item 38 (groups), and
   `peptide_match` above.

43. **The noise of a run from its own scans: one curve per scan file** (owner, 2026-11-24:
   the Orbitrap's noise must come from one run, not from replicate undeuterated injections,
   which are expensive and often absent; scans within a run may serve, replicate pairs at most
   a check. Measured 2026-11-24, HISTORY 449; design draft below for the owner to review;
   built 2026-11-24, HISTORY 451. Since 2026-12-07 the noise stage also measures, from one
   K = 1 fit of the run's usable controls, the pre-summed route's proportional term and the
   shape misfit the population test's null draws, with a per-run dependability record:
   HISTORY 461 and item 13).
   - *What was measured* (the private record: `analysis_examples/noise_model/scan_split`).
     Every spectrum of three bundles was summed again from its scan file in two interleaved
     halves (the odd and the even scans of its retention window, with the run's own summing,
     m/z calibration, windows, and picker: the full re-sum reproduces the bundle's sticks bin
     for bin). The two halves see the same peptide, the same co-eluting species, and the same
     elution to first order; only the noise differs. Their difference gives each scan file its
     own curve `a2 + z b1 I + c2 I^2` (variance of a bin of intensity I in a spectrum of charge
     z, full-sum scale; robust variance per intensity group, non-negative least squares in
     relative terms).
     - On the two Q-TOF datasets the split gives the counting scale the controls' residuals
       give today (the intact-peptide benchmark from its ion-mobility mzML: 7.5 per file
       against 6.67; the private pooled dataset's raw: 9.0 against 10.4) and the replicate
       pairs gave (HISTORY 187), and the same proportional term as the pairs (benchmark 2-2.5 %
       against 1.9 %): that term is scan-to-scan noise, not a reproducible misfit. On the
       Orbitrap digest the residual route is 15 times too large (12,862 against 783 per unit
       charge; the pairs of HISTORY 294 gave about 950 at 2+), and the split's floor (about
       2.9e4) is the instrument's recorded noise summed over the scans in quadrature (2.4-4.5e4
       per file): the same number from an independent source. Labelled, undeuterated, and fully
       deuterated files of one dataset agree within the spread between files.
     - Kinetics runs (one scan per spectrum, `[input.scans] group = "each"`): the second
       difference of neighbouring scans of one target (the scan minus the mean of its two
       neighbours scaled to its sum, which removes the exchange between scans) gives the same
       curve as a first difference within about 10 % from `usable_from` on, stable by time
       band, on four infusion projects of the private fragment dataset, and agrees with the
       odd/even halves of their control files where those are determined. The curve must be per
       file: the control files sit on another intensity scale (tops up to 100 times dimmer),
       and the bundles' residual-route values are wrong by 0.5 to 250 times and barely
       determined (b1 105 ± 190, 428 ± 1,739, 7,715 ± 4,056, 344 ± 37 against 195, 23, 31, 11
       from the scans). No proportional term on MS2 scans. The reduced profile's per-scan cut
       deletes the bins where the floor would show, so for cut files the floor comes from the
       recorded scan noise.
     - The Orbitrap digest refitted with per-file split curves (prototype patch; the private
       record's "Refit 1"): the error bars become right (replicate calibration 0.68 -> 1.14;
       HISTORY 294's 1.5x gone), the values barely move (labelled replicate sd q90 0.636 ->
       0.607 D, K = 1 fits missing the tallest reachable peak 1,485 -> 1,088), but with the
       noise no longer inflated the fit reads the controls' misfit as populations (fully
       deuterated K > 1 18.7 -> 34.6 %). That misfit is the per-scan cut (the heavy-side bins
       read low by the bin's own intensity whatever the top, HISTORY 294's deficit; beyond the
       cut the reproducible residual is about 1 %): with the cut-aware reading of item 24 on
       MS1 peptides at K = 1 ("Refit 2") the digest is best on every K-independent yardstick
       (replicate sd q90 0.376 D, undeuterated centroid q90 1.42 -> 0.29). Through the cut at
       every K it is worse (q90 0.742; undeuterated K > 1 34 %): the minor components of
       undeuterated controls sit 7-8 D above the major one in 85-95 % of them, a second species
       on the grid that the inflated noise had covered, and a free heavy side under the cut
       makes a second component cheap. So the cut belongs in the K = 1 reading of MS1 peptides,
       and the K question on this data is one of identity (item 34) and of a population-test
       null drawn through the same cut and noise: a separate item, not this one.
   - *Design (draft, 2026-11-24, for the owner to review; nothing built).*
     - **Scope.** Formats whose spectra *hxex* sums from scans (mzML, Thermo raw; every MS
       level). Pre-summed formats (SpecExport, HX-Express, pooled folders) keep the controls
       route of item 13. One bundle may hold both: each file takes the route its format
       allows.
     - **Read stage: the halves kept with the spectrum.** Where `_run_spectra` sums a group
       of scans, it also sums the group's odd and even scans (two more sums of the vectorised
       kind of HISTORY 444) and reads their bin values at the positions the full spectrum's
       pick found (the same apexes or, with `pick = "profile_fit"`, one fit at the full
       spectrum's offset: no search). Two nullable columns per bin in the stored spectra
       (`intensity_odd`, `intensity_even`) and the scan count; a rerun from stored spectra
       needs no scan file. The scratch picked each half on its own; the built check compares
       both. A spectrum of one scan has no halves (null). Cost: a few milliseconds per spectrum
       and two floats per bin.
     - **Noise stage: a curve per scan file.** `hxex.noise.file_noise` fits `a2 + z b1 I +
       c2 I^2` per file from the halves of every spectrum of the file (not only the controls:
       labelled files agree, and a labelled file has no controls of its own), bins at 5 % of
       the spectrum's top or more and above zero in both halves, robust variance per
       log-intensity group, NNLS in relative terms, standard errors from resampling the file's
       spectra. Kinetics runs: the second differences of each target's consecutive scans from
       `usable_from` on, with the design the scratch used. Floor: the fitted `a2` for files
       without a cut (about 0 on the Q-TOF data); for reduced-profile files the recorded scan
       noise summed in quadrature over the spectrum's scans (per spectrum where the scan record
       of item 24 exists, else the file's median), which the cut-aware reading needs recorded
       for every target of such a file anyway (item 24, MS1). The relative floor of 0.5 % of
       the top stays beside it (HISTORY 448: the noisy set's tail). `model_error` (9 % of the
       prediction) stays as it is; whether to recalibrate it once the Orbitrap's counting term
       is right is a later question (the Orbitrap refit's calibration 1.14 is slightly on the
       small side).
     - **The record.** `ControlsNoise` becomes the bundle's noise record with a table of file
       curves (`by_file`: file, route `split` / `scans` / `controls`, a2, b1, c2, their standard
       errors, the number of spectra and bins); `b1` stays as the median over the files, so
       old readers and the kept-curve rule of HISTORY 433 (b1 moved by less than 1 % of its
       se, now per file) keep working; `variance(intensity, charge, file)`. The manifest's
       `noise_curve` gains `files`; bundles without it read as today. The by-sample table and
       its warning become per file: a file whose b1 differs from the bundle's median by more
       than 3 combined standard errors is named (a mixed bundle, or a file worth a look).
     - **Fallbacks, in order.** A file with too few bins for a fit (fewer than three intensity
       groups of 20 bins, or no counting term found) takes the bundle's median curve and is
       listed; a pre-summed file takes the controls route's b1 (item 13) with the bundle's
       floor and no proportional term; a bundle with no file fitted either way falls back to
       one sd per spectrum, as today. `noise.kinetics_references` (one scale per series from
       its median-brightness scan) stays only for `estimate = false`.
     - **Downstream.** `bin_noise` gives each measurement its file's curve in place of
       `z b1 I`: the fit, the polish, the screen's loss floor, the bootstrap, and the
       population test's null all go through `BinNoise` as today, so none of them changes.
       `hxex info`'s noise line shows the route and the files' spread (b1 median and range, a,
       c; the files named only when few, else counted); `hxex check` says which route each file
       will take. The guide's noise-model page gains the per-file route and loses the Orbitrap
       warning. The reader fingerprint changes (new stored columns), so every bundle reads its
       files once more; a bundle made before takes the controls route until it is read again.
     - **Built check** (the scratch results within run-to-run variation): the per-file curves
       of the three bundles (`out/curves_*.json`); the four kinetics projects' b1 by the second
       difference; Refit 1's table on the Orbitrap digest; the two Q-TOF datasets and the
       tutorial data unchanged on the K-independent yardsticks and on the replicate calibration
       of HISTORY 293 (1.0 ± 0.1); the controls route untouched on SpecExport; the known-answer
       set (pre-summed) unchanged.
     - **Not in this build:** the per-scan cut on MS1 peptides at K = 1 (item 24's next step,
       now measured as above; a null through the cut before any K > 1); a per-charge term in
       the picking calibration (the digest's 4+ ions over-corrected by about 1.1 ppm, the side
       check of HISTORY 448's open item); the noisy set's tail (HISTORY 448: an absolute part
       the split now measures as `a2` where the format allows, which the noisy set's SpecExport
       does not).
     - **Decided (owner, 2026-11-24), as recommended:** every spectrum of a file makes its
       curve (labelled, undeuterated, and fully deuterated alike); `c2` kept as measured (the
       benchmark's 2-2.5 % is scan-to-scan noise; files that measure 0 lose nothing); the
       per-file table replaces the per-sample one (its warning becomes per file); the halves'
       values are read at the full spectrum's positions (the built check compares with the
       scratch's own-pick curves). Also decided (owner, 2026-11-24): the file curve ignores
       roles and review status (a rejected or excluded spectrum's halves still differ by its
       noise alone, and the robust fit absorbs the odd ones; the distortion onset is no longer
       needed for the curve), and the kept-curve rule of HISTORY 433 is per file. So a review
       decision or an exclusion never recomputes the noise and never refits beyond the spectra
       it names, and an elution-window edit touches one file's curve, by one spectrum among its
       hundreds; what still follows a changed undeuterated control is the correction stage, the
       m/z check's calibration, the peak claims, and that spectrum's own fit (PLAN 39 (a),
       settled for scan formats; pre-summed formats keep the controls route and its dependence
       on the controls). Next: the build, in its own worktree.
     - **Built** (2026-11-24, branch `scan-split-build`; HISTORY 451). As designed, with
       these choices made in the build: the halves are kept per profile point of the stored
       spectrum (`spectra.parquet` `intensity_odd`, `intensity_even`, float32 on the full sum's
       m/z grid), not per bin, because the bin values depend on the run's peak measure
       (heights or areas, decided from every file's undeuterated controls after the files are
       read) and the picking stage must be able to pick stored spectra again; the picking
       stage reads the halves at the pick's positions (the apex's point, the area about it,
       or one profile fit with the spectrum's own design) into `binned.parquet`. Each spectrum
       also records its scan count and, in a reduced-profile file, the noise its scans
       recorded at its window in quadrature (`recorded_noise`): the file's floor is the larger of
       the fitted one and that. The fit standardises the groups and refits (as the controls'
       residual fit does) and inflates each bin's difference by `1 / sqrt(1 - w)` for the
       fitted scaling (`w` the bin's share of the sum; the scratch's `n / (n - 1)` read `b1`
       about 8 % low on narrow envelopes, within the errors on wide ones). A spectrum's
       measurement carries its scan file (`Measurements.file`), the kept-curve rule and the
       fit reuse are per file, and `hxex check` names each file's route. Built check: see
       HISTORY.

44. **Fragment ions with two populations: the precursor's shares and the separation ladder**
    (owner, 2026-11-25: "worth pursuing"; design note, nothing built). The field has not
    settled how a bimodal fragment enters residue-level uptake, so fragments were held at
    K = 1 (HISTORY 308) and the ladder analysis takes every fragment's K = 1 mean whatever its
    K (`analysis/fragments.py`, `fit.fits[1].means`). With K > 1 through the cut kept (item
    24 step 2, HISTORY 463) fragments read their populations, and the private targeted
    dataset's 4 s and 11 s vials are bimodal (owner).
    - **The physics.** Every fragment of a precursor comes from the same isolated molecules,
      so the populations enter every fragment with the precursor's shares; a fragment reads
      them apart only where the states differ within its residues (a short fragment at K = 1
      beside a long one at K = 2 is expected). The K = 1 mean of a mixture is the
      share-weighted mean (the lever rule), so today's mean ladder is the population average
      of the residue uptake: correct as an average, blind to the states. The shares could
      depart from the precursor's through the isolation window clipping a population (not
      with a window over the whole deuterium range), state-dependent fragmentation (top-down,
      not digested peptides), or the hydrogen-transfer ion types (HISTORY 316, 318: a yield
      that depends on whether the moved hydrogen is D would drift the share with length, in
      opposite directions in the c-1 and z-dot series).
    - **Measured** (2026-11-25, scratch; hxex_private/analysis_examples/ms1_cut, README
      "Fragments at two populations", `shares/`): on the targeted dataset with the lift, 54
      precursor-vials whose MS1 parent reads two, 161 fragment readings at two. Where the
      parent's share is well determined and the vial early, the fragments' shares differ from
      the parent's by a median 0.5 combined bootstrap se (16 % beyond 2 se; c-1 11 %, z-dot
      23 %, the z-dot readings a little above the parent's on average); the clearest
      precursors (134-144 3+ and 137-144 2+ at 11 s) within one se at every length 3-10 in
      both ion series, slopes with length indistinguishable from zero; no opposite c-1 /
      z-dot drift. The separation of the two positions against fragment length rises from
      1.1 D at c3 to the parent's 6.4 D at c10 in near-even steps (134-144: the states differ
      at nearly every residue), and from 2.2 D at length 3-4 to the parent's 4.0 D at length 7
      (137-144: residues 5-7).
    - **Stage A (to build; the analysis stage, `[analysis.fragments]`, no new setting).** For
      every precursor (parent, precursor charge, run, sample) and time point whose MS1 parent
      (or, without an MS1 row, its M ion) reads two populations by its set decision
      (`set_test_K` 2; the spectrum's K where no set), a table `fragment_populations.csv`:
      one row per fragment spectrum of that precursor and time point, with the parent's share
      of the high population and its two positions (bootstrap errors), the fragment's K, its
      share and positions with errors where K = 2, the share's difference from the parent's in
      combined se, and the separation of its positions; MS2 and MS3 channels as separate series
      (they are not replicates, HISTORY 316). A figure `fragment_populations_{parent}_z{charge}`
      (catalogue kind `fragment_populations`, group fragments, needs `[analysis.fragments]` and
      results fitted at K > 1 through the cut), one page per precursor and time point, two
      panels: the fragments' share of the high population against fragment length, one series
      per ion type, condition and fragment charge (a mark for fragments read as one), the
      parent's share as a line with its error band; and the separation against length with the
      parent's separation as a line (±1 se from the bootstrap of both positions). Residue
      numbers on the length axis as the ladder figures put them (numbers over letters, item
      41's style). The mean ladder, the rates, the closure and the coverage figure are
      unchanged; the window's fragments tab unchanged. A fragment whose share differs from the
      parent's by more than 3 combined se gets a note in the table (`share_off`), no flag and
      no filter: the readings are the precursor's populations or they are a stray, and
      item 34's claims decide the latter.
    - **Stage B (scratch first).** A joint model per precursor and time point: one share, two
      position ladders monotone non-decreasing in length (each residue's uptake at or above
      0 in each state), closure per state against the parent (c and z of one cut sum to the
      parent in each state), fitted to every fragment spectrum of the precursor at once with
      the per-bin noise and the cut; the K = 1 mean ladder recovered as the share-weighted
      sum. The identity of "the low component" across lengths is fixed by the share where the
      shares differ (the component with the minor share is the same state in every fragment)
      and by position where they do not, with the monotone ladders as the constraint. Tested
      on the 11 s precursors against stage A's per-fragment readings and on simulated
      bimodal ladders (two states differing over a known stretch; the item 24 step 2
      simulator's scans). It decides whether per-state residue uptake is identifiable, which
      is the field's open question.
    - **Stage C.** Per-state ladders and residue differences between the states in hxex only
      if stage B holds; not designed.
    - **Decided** (owner, 2026-11-26: the recommendations): the parent's set decision
      selects the time points; fragments at two under a parent at one are counted and
      named, not drawn; the scratch `shares.pdf` is the reference for stage A's page; the
      z-dot readings' small excess over the parent's share (mean +1.7 se in early vials) is
      measured on a second dataset before stage B leans on equal shares (stage A does not).

45. **Re-evaluate "Save session as" in the window** (owner, 2026-12-08: to reconsider; nothing
    decided or built). The name is misleading: it reads like a save-as for the whole project, so
    it feels as if it should carry the project file along. A session (`.hxexgui`) is only view
    state plus pointers to the project file, results, and tables, which do not move, so saving
    under a new name copies none of them, and the pointers still reach the originals. An
    accidental overwrite of the shared files is then easy. To settle: the command's name and
    wording (what the dialog says it saves and what it does not), whether a copy of the project
    should be offered (compare **Save project file as template**, HISTORY 418 to 419), and a
    warning when the session points at files outside its own folder. Guide: `gui.md`, "Sessions".
    Consider with it (owner, 2026-12-08): **"Save as…" for the tables the window edits** (Tables
    view: peptide table, review table, elution windows, and the other user tables). It would
    write the shown table, unsaved edits included, to a new file and ask whether the project
    should use it (one setting changed, with Undo); the original is never touched. Case: trying
    `find_peak` on a project whose peptide table has `rt_start`/`rt_end` (rows with their own
    window are never searched) needs a copy of the table without those columns, and the window
    cannot make one today (the owner copied it by hand). Not chosen for now: a read setting that
    lets `find_peak` search rows with their own window.

46. **A list of other species to check for overlap** (owner, 2026-12-08: for the future; the
    name is still to be chosen, not "decoy", which in proteomics means a false-identification
    control; nothing designed or built). Today nothing in *hxex* looks for a foreign ion on a
    fragment's grid: `overlapping_ion` compares a fragment only with the other ions read for
    the same parent row in the same scans (HISTORY 309, 333, 407), so ions of other rows that
    share the scans, ions not read (a, b, y, other charges), and fragments of species
    co-isolated in the isolation window go unseen. `mz_shift`, `poor_envelope`, and
    `below_noise` catch some of them only indirectly; a foreign ion on the grid with a plausible
    shape passes all three. The MS1 checks (the peak claims of item 34, the spectrum screens)
    do not reach fragment scans (fragments are not screened, HISTORY 151 to 152).
    - *The list:* peptides or ions that may be in the sample but are not read: the protein's
      own peptides not in the peptide table, known contaminants (protease autolysis peptides,
      keratins), co-digested proteins, a pool's other isoforms, added standards (bradykinin in
      the benchmark runs). Each with a sequence (or m/z) and charge, optionally a retention
      window.
    - *What it would check:* in MS1, the listed species join the peak claims as claimants
      (item 34's "sequence candidates", left out of its first build); in MS2/MS3, every listed
      species inside a row's isolation window near its retention time has its fragments
      predicted and checked against the row's fragment bins (`overlapping_ion` extended to
      other species). A flag naming the species and its share, not a filter, until data justify
      more.
    - *To settle first:* how specific the list must be: a whole FASTA digested in silico flags
      nearly everything (every 2+ sub-peptide of the private targeted dataset's protein
      overlaps some target's 10 m/z isolation window by m/z alone), so a species may need a
      charge and a retention window, or count only where its own MS1 envelope is seen at that
      time ("could overlap" against "is there"); the wording; where the list lives (a CSV beside
      the peptide table, a FASTA, or both).
    - Separate from the per-row precursor m/z of targeted runs (which scans a row takes); this
      judges what else is in those scans.

47. **Waters `.raw` folders converted by *hxex* with msConvert** (owner, 2026-12-09: decided,
    being built). Waters `.raw` input was tabled (HISTORY 76); msConvert's mzML with the drift
    bins is the route that works (HISTORY 295 and after). ProteoWizard's Linux .NET build reads
    Waters files natively (checked 2026-12-09). Rather than a Waters reader of its own (which
    would need each user's Waters SDK and licence key, as Thermo's does), *hxex* runs the user's
    msConvert. Decisions:
    1. `[[input.runs]]` with `format = "mzml"` may list Waters `.raw` folders; *hxex* converts
       each once and reads the mzML. The record, ids, the peptide table's `run` column and the
       elution-window table keep naming the `.raw` folder; the record also names the mzML and
       the msConvert release.
    2. `[input] msconvert`: the program (unset: `msconvert` on the program path), or `"docker"`
       for ProteoWizard's Docker image (Windows msConvert under Wine; the macOS route, tested on
       Linux only). No msConvert found while a `.raw` folder is listed: `hxex check` and
       `hxex run` refuse, naming the setting.
    3. `[input] converted` (default `converted_mzml` beside the project file): where the mzML
       files go, kept between runs. A file is converted again when its `.raw` folder changed
       (the names, sizes, and times of its files), or the msConvert release or options did. Not
       in the bundle (runs replace it), not beside the `.raw` folders (may be read-only).
    4. Options set by *hxex*: `--mzML --64 --zlib --ignoreCalibrationScans
       --combineIonMobilitySpectra`, plus `--filter "msLevel 1"` when the project has no
       `[[input.fragments]]`. No lock-mass filter (*hxex* measures each file's m/z offset), no
       setting for other options in this version.
    5. Waters folders only: a Thermo `.raw` file under `format = "mzml"` is refused, naming
       `format = "thermo"` and ThermoRawFileParser `-p -N` (msConvert writes no per-scan noise,
       which the per-scan cut fit and the per-file noise floor need).
    6. Conversions run in parallel (as many as the read uses), with progress and Stop;
       `hxex check` says how many folders still need converting, without converting them.

48. **Picked bins above the series' full deuteration: drawn apart, counted, perhaps left out of
    the fit** (owner, 2026-12-14: "let's try it out"; design note, nothing built; the evidence
    is in HISTORY 482). A population of the peptide
    cannot hold more deuterium than the series' fully deuterated control. A peak heavier than
    that is another species, whatever its size. Today *hxex* uses that limit in two places
    only: `screen_beyond_reach` (intensity beyond the amide count, HISTORY 151, 199) and the
    set test's hold-out of a spectrum whose K + 1 fit has a population above
    `[analysis.filters] max_fD` (HISTORY 179). Neither names the bins, so a user looking at a
    spectrum sees a tall peak that no fit takes and no reason for it (owner: "it is surprising
    that a larger peak didn't get fit"). The size rule hides such a peak while it is small
    (below 10 %); from 10 % it would count as a population.
    - **The limit, per series.** `D_limit = m0 + max_fD × (mFD − m0)`: the deuterons at which
      the corrected fD reaches `max_fD` (1.1), from the controls the tables use (own or stand-in,
      `hxex.controls.correct_means`). A series without controls has `m0 = 0`, `mFD = n_amides`,
      so its limit is the amide count times `max_fD`, close to the reach `screen_beyond_reach`
      uses. Fragment ions (not corrected, HISTORY 131): see "Decided" below.
    - **The bins.** A picked bin is *above full deuteration* when it is heavier than the tallest
      bin of the limiting envelope (a single population at `D_limit`, the natural pattern
      convolved with its deuterium distribution) and that envelope predicts less than 1 % of its
      tallest bin there (`hxex.picking.screen.SHAPE_SHARE`). No fit of the spectrum itself
      enters, so the bins do not depend on K. A real population at or below the limit puts at
      most about 1 % of its height into them. Two widths for the limiting envelope, to be chosen
      by measurement: a binomial over the amides at `D_limit`, or the series' own fully
      deuterated control's K = 1 envelope moved up to `D_limit` (wider, as real fully deuterated
      envelopes are, HISTORY 196; needs the series' own control).
    - **Step 0, measurement: done (2026-12-15, scratch, HISTORY 483).** The own-envelope
      spill past the 1 % edge (width A) holds 5 % or more of the picked intensity in at most
      0.7 % of clean Q-TOF spectra (about 3 % on the Orbitrap); widths A and B mark nearly
      the same bins at 1 %. The study's far components land in marked bins in 8 of 18
      (benchmark) and 22 of 39 (noisy set) cases at 1 %, 11 and 26 at 5 %; the rest sit above
      the limit but inside the edge (about three binomial widths plus the natural tail above
      it). Fragment limits from the parent's retention mark nothing the fragment's own would
      not. Run-median stand-in limits put the series' own K = 1 mean above the limit in 47-66 %
      of those series' labelled spectra on the benchmark (16-20 % on the Orbitrap); the other
      stand-ins in 0-3 %.
    - **Step 1, drawn: built (2026-12-15, HISTORY 483).** Owner: the marked bins help when
      looking at a spectrum, without acting as a flag or a filter. `hxex.report.above_fd`
      (limit per series, width A, 1 % edge) and every spectrum figure (`plot_spectrum`: its own
      figure, the spectra pages, fits at each K, the window's views) draw the marked bins again
      over their own window or stick: marker `#7f0010` in the run's own shape (circle for
      heights, triangle for areas), legend "above full deuteration" right after the picked
      values, window shading a pale tint with no legend entry. `spectrum_data` returns the
      marks and the limit. Values, K, the tables and the flags do not change. No hover text
      naming the limit (owner, 2026-12-15: not needed). Not built: the fits-at-each-K note on
      a population above `max_fD`.
    - **Step 2, flags and filtering: evaluated before anything is decided (changes default
      results; held until the checks pass).** Everything that acts on the marked bins is here.
      - **The width and the edge**, for whatever acts on them (the drawing uses A at 1 %):
        A, a binomial over the amides at the limit (every series); B, the series' own fully
        deuterated control's envelope moved to the limit (own controls only; often wider);
        C, the fit's own logic: the fit can place a population at any position up to its bound
        with no width at all (all molecules at one count, `n` up to `n_max` = `n_max_factor`
        × amides, `p` up to 1, `hxex.model.mixture.capped_p`), so C is a single count at the
        limit plus the natural tail. C's edge is the nearest, so it marks the most, but it
        marks the heavy side of long peptides' own envelopes (20 amides at 0.8 retention:
        limit 17.6 D, envelope sd 1.8 D around 16 D). C is not measured yet.
      - **A flag** (`spectra.csv` `above_fd_share`, `series.csv` `fd_limit`, flag `above_fd`,
        names decided): on the share within the fit's reach (marked bins a population can
        reach: up to `n_max` plus the natural tail; every study case the 1 % edge caught has
        2 % or more there; 5 % flags 1.6-8.3 % of labelled spectra, 2 % flags 6-19 % and
        counts noise carpets) or on all marked bins (`screen_beyond_reach` already counts those
        beyond the reach). Level to choose.
      - **Run-median stand-ins**: their limit often sits under the series' own envelope
        (above). Options: no marks from that stand-in, marks with a note, or as is.
      - **Two ways to keep a species above the limit out of the fit**, compared on the same
        cases:
        - (a) Leave the marked bins out of the fit, the bootstrap, and the population test's
          null (the owner's filtering direction: a peak that cannot be the peptide is not
          fitted). Removes the species only above the edge: its light side stays in the bins
          the peptide's populations use.
        - (b) A bounded extra component above the limit (owner, 2026-12-15: "allowed to fit
          its full envelope to remove it more correctly"), fitted over its whole envelope and
          discarded after the fit. Takes the species' intensity out of every bin, the
          overlapping ones too, so it should win where the envelopes overlap. Guards: its
          position bounded to the limit or above, so it can never take a real population;
          it counts in neither K, the shares, nor the population test's steps, and the
          test's null includes it; the picked range must hold its whole envelope (picking
          stops a little beyond the reach today); its shape (the peptide's natural pattern
          and a binomial width) only approximates another species, which matters where it
          overlaps; added only when the marked share within the fit's reach reaches a level,
          so that not every spectrum gains a free component.
        - Removing a component after the fit, without refitting, is not enough: the K, the
          shares, and the set test were decided with it, and where it overlaps it has
          pulled the peptide's populations.
      - **A case for both** (study page 9, benchmark, 5-15 3+ at 20 h, 8 amides): its second
        population sits at 9.60 D, exactly the fit's bound (`n_max` 9.6), pulled toward tall
        far peaks it cannot reach, predicting intensity where there is none (13.7 D corrected
        against a limit of 6.2 D). No check names it today: `screen_beyond_reach` 0.34 warns
        but keeps it (loose removes from 0.5), `poor_fit` is set by chance, its set is not
        tested. Neither a population pinned at the fit's bound nor one above the amide count
        has a flag of its own (`above_amides` tests the K = 1 mean). Both ways should give
        K = 1 on its main population; cases with overlap tell them apart.
      - **The stage order**: the limit needs the fully deuterated controls fitted first.
        Either the controls are fitted and corrected before the labelled spectra (two
        passes), or after the correction stage only the spectra with marked bins are refitted,
        with fit reuse keeping the rest.
      - **What to measure**, K-independent first: replicate scatter and charge-state agreement
        of the affected series' K = 1 values (the study: unbiased on average today, |q90|
        0.5-1.1 D from the unfitted peak); fully deuterated control sets at two. Then K:
        spectra and sets where a species of 10 % or more counts as a population today;
        HISTORY 179 hold-outs that would rejoin the test; known-answer K.
      - HISTORY 179's hold-out stays (a K + 1 population above `max_fD` that is not in marked
        bins). `screen_beyond_reach` and its removal at 0.5 stay; with controls its bins are a
        subset of the marked ones.
    - **Not in it.** Another species below the limit: the size rule and the peak claims (item
      34) remain the only guards there. A direct three-against-one step of the population test
      was evaluated and is not proposed (HISTORY 482).
    - **Decided (owner, 2026-12-14).**
      - Names and colour as recommended: `spectra.csv` `above_fd_share` (share of the picked
        intensity in marked bins), `series.csv` `fd_limit` (the limit in deuterons), flag
        `above_fd`; legend "above full deuteration". Marked sticks and markers in the
        significance maps' dark red `#7f0010` (clear of the fit's vermillion), window shading a
        pale tint of it. Drafts side by side before it is settled.
      - Stand-in levels mark bins too.
      - Fragment ions carry over: the limit is `max_fD` × the retention (`(mFD - m0) /
        n_amides`) × the fragment's exchangeable amides (HISTORY 65-66), with the fragment's own
        fully deuterated spectrum where one was read, else the parent's retention. Step 0 checks
        on the targeted dataset that the parent's retention does not mark real fragment peaks
        (back-exchange differs along the sequence: N-terminal residues lose more, so fragments
        from the C-terminal end can retain more than the parent's average).

## Risks and open decisions

- **Back-exchange correction of fragment ions.** Fragment series are not corrected for now
  (owner, 2026-10-21, HISTORY 131): values in deuterons, as measured. The correction may
  belong at the parent level, applied to the fragments in a way still to be decided (owner,
  2026-10-15); one candidate is measuring each fragment against the parent's deuterium in
  the same scans (owner, 2026-10-21, HISTORY 130).
- **Modifications in sequence files.** FASTA cannot carry the modX labels; modifications come
  from the peptide list. A sequence format with modifications is a future consideration
  (owner, 2026-10-15; HISTORY 79).

- **Exchangeable amide count for fragment ions: by structure, awaiting the owner's
  confirmation (HISTORY item 65).** A fragment holds the backbone N-H of its residues, placed in
  the parent, plus at the cleavage site the next residue's for c ions and its own first
  residue's for x and y ions (not for a, b, z); these are the backbone nitrogens of each ion
  type's composition, checked for every ion type and length in `tests/test_fragments.py`.
  Prolines and the parent's first `nterm_subtract` residues do not count. Decided by the owner
  (HISTORY item 66): neutral-loss variants follow their base ion (a lost NH3 is mostly a side
  chain's or the N-terminal amine's), except `c-NH3`, counted as a b ion; in `c-1` the hydrogen
  given to the z partner is not an amide's (measured); b ions hold L - 1 (linear; an oxazolone
  would hold L - 2, `AmideRules({"b": False})`). Still UNVERIFIED: the neutral-loss rule itself
  (use those ions in residue differences only after checking) and the hydrogen received by
  `z+1` (no data). Collisional (CID, HCD) b and y ions are scrambled and are not for residue
  values. `AmideRules` sets the cleavage-site amide of any ion type.
- **Back-exchange correction is unresolved.** On the simulated test data the intermediate
  points looked less back-exchanged than the fully deuterated control. It needs real data
  before it becomes a default.
  Update: the method is decided and implemented (item 27, the owner's decisions of 2026-10-11)
  and the uptake plots are corrected by default (item 31); whether to derive the retention limits
  per dataset is open (item 32).
- **Sigma guidance.** Sigma is user-supplied, but users will need a recommended way to
  estimate it, probably from baseline bins. The peak picker's noise threshold should
  connect to it.
  Update: the noise can be estimated per series from replicates
  (`NoiseConfig(estimate='replicates')`, HISTORY "Phase 2 status"). Decided (owner, 2026-10-13):
  the Gaussian loss, the default; the replicate estimate fits with the Poisson loss, which
  splits K=2 badly on real data (HISTORY items 49 and 55).
- **Dependency footprint.** PyTorch is large. CPU-only wheels help, but an install story for
  Windows and Mac users needs testing.
  Update: CI installs and tests the CPU wheels on Windows and macOS (HISTORY "Phase 0 status").
- **Thermo raw** needs a vendor library or a third-party reader, with licensing to check.
  Update: `.raw` files are converted outside hxex (ThermoRawFileParser) and read as mzML; reading
  `.raw` directly stays a Phase 6 item (item 33).
  Update: `read_thermo` reads `.raw` files directly with Thermo's RawFileReader through
  pythonnet (optional extra `hxex[thermo]`; the assemblies are the user's), item 43. A GPL
  section 7 permission for linking with the RawFileReader is in `LICENSE-EXCEPTION`. Open:
  Thermo's clause 2.1 (no "reflection"; pythonnet calls .NET through reflection, as other
  open-source readers that use these assemblies do).
- **CPU time for large bootstrap runs** may need user guidance (smaller N, fewer restarts).
  Update: confirmed by the benchmark (item 32): the CPU is fine for fits but not for full
  bootstraps at that size; float32 and less single-threaded Python are possible speed-ups, not
  done.
  Update: the CPU fit of that benchmark went from 77.4 to 17.1 min (item 46: the integer
  convolution, float32, measured chunk memory). The command line takes a thread count (12 beat
  the default 24 by 7 to 15 % on a 24-core CPU). Not done: the k-means starts (single-threaded
  Python, about 10 % of a fit).
  Update: the model step is about twice as fast (one evaluation of the pmf, one convolution of
  the mixture), the k-means starts are batched, and the optional screen skips the K that
  cannot be selected (item 85).
- **Memory and plots at 10,000+ fits:** figures must be selective by default.
  Resolved: `PlotConfig` draws the `flagged` series by default and `write_figures` makes and
  releases one series at a time (item 31).

## Decisions needed

1. The remaining Phase 0 items above (initial commit, creating the GitHub repository, reserving
   the PyPI name, confirming the SPDX identifier), and what to start in Phase 1. (Name,
   repository, hosting, license and minimum Python version are decided.)
   Resolved except reserving the PyPI name: the repository exists and is public, the SPDX
   identifier is `GPL-3.0-or-later`, and Phase 1 is done (see "Status").
