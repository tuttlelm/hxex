# Outputs: tables and figures

`hxex run` writes a results **bundle** (`[output] bundle`, such as `results`: a folder, or a `.zip`,
of Parquet tables with a `manifest.json`) and CSV tables beside it (`results_tables`).
`hxex report` writes the tables again from the bundle (with your review applied), and with
`--figures` also draws the figures (`results_figures`); `hxex analyse` writes the post-fitting analysis to a folder named after the bundle and the
reference: `results_analysis_WT` for comparisons with WT (`results_analysis` without a
reference), so analyses with different references never replace each other.

With the bundle at its usual name, `results`, and analyses with WT and Mut as the reference, a
project folder looks like this:

```text
my_protein/
├── hxex.toml                    your project file (never written by hxex)
├── user_review_table.csv        your review decisions, if you make some (see Reviewing results)
├── results/                     the bundle (hxex run)
│   ├── manifest.json            what the bundle holds, and the settings of the run
│   ├── run_settings_used.toml   every setting of the run, written out (see below)
│   ├── spectra.parquet          the raw spectra
│   ├── binned.parquet           the picked deuterium sticks
│   ├── fit.parquet, ...         the fits, controls, quality flags, bootstrap
│   └── review.parquet           the review decisions (once there are any)
├── results_tables/              the tables (hxex run, hxex report)
│   ├── series.csv
│   ├── spectra.csv
│   ├── components.csv
│   ├── uptake.csv
│   ├── review.csv               (once there are review decisions)
│   └── hxex_listing.json        the files hxex wrote here
├── results_figures/             the figures (hxex report --figures)
│   ├── overview.pdf
│   ├── WT_0012_0025_LVPRGS_z2.pdf    one file per series, named by its label
│   ├── ...
│   └── hxex_listing.json
├── results_analysis_WT/         the analysis with WT as the reference (hxex analyse)
│   ├── left_out_summary.csv           what was left out, step by step: read it first
│   ├── summary.csv, summary.md        the HDX data summary for a paper (Masson et al. 2019)
│   ├── species_uptake.csv, compare_peptides.csv, ...
│   ├── woods_Mut_1min.pdf, ...
│   ├── analysis_settings_used.toml    every setting of the analysis, written out
│   ├── run_settings_used.toml         the run settings of the results it read
│   └── hxex_listing.json
├── results_analysis_Mut/        the analysis with Mut as the reference
├── results.1/                   an earlier generation (hxex run --keep-previous),
├── results.1_tables/            with its tables, figures, and analyses
├── results.1_figures/
├── results.1_analysis_WT/
└── results_figures.1/           earlier figures (hxex report --figures --keep-previous)
```

Which tables and figures appear depends on the settings and the data; they are listed below.
`hxex_listing.json` is how *hxex* knows which files in a folder it wrote, so it can replace
them later and leave the rest alone. The bundle's tables are described in
[BUNDLE.md](../BUNDLE.md); the CSV tables hold the same results for spreadsheets.

These folders, and their earlier generations (`results.1`, `results.1_tables`,
`results_figures.1`, ...), belong to *hxex*: the commands write them again whenever they are
run (see [Running again](#running-again) below). In all of them, *hxex* removes only the files
it wrote itself. Keep your own files elsewhere. The bundle's own format is described in
[BUNDLE.md](../BUNDLE.md).

## Running again

Each command writes its own folders again whenever you run it; you need not say so.

- `hxex run` on a project whose results exist brings them up to date: it first lists where
  the results stand, stage by stage (see "Where the results stand" below), then does again
  only what is out of date, and keeps the rest (your review decisions included). When nothing
  is out of date it says `the results are up to date, nothing to do` and changes nothing (it
  only writes the tables if they are missing or belong to other results).
- `hxex run --fresh` starts again: it reads your files, picks, and fits everything anew,
  whatever the earlier results hold.
- `hxex report` writes its tables (and, with `--figures`, its figures) again, and `hxex
  analyse` its analysis folders.

A file *hxex* wrote that you then changed (a table opened and saved in a spreadsheet program,
say) is yours from then on. Every command that would write its folder again (`hxex run`, `hxex
report`, `hxex analyse`) stops before doing any work and names the file. Copy what you changed
out of the folder, or delete the file, and run the command again; or add `--keep-previous`,
which keeps the folder, your file included, under the next free name. `hxex check` names such
files beforehand, in its `outputs` lines, and so does the window when you press **Run**.

To keep the earlier results as they are, for comparing:

- `--keep-previous` first moves the folder to the next free name (`results_figures.1`,
  `results_analysis_WT.1`, ...). With `hxex run`, the bundle moves to `results.1` together
  with its tables, figures, and analyses, and the run then brings a copy up to date in
  `results`, so you have both.
- `keep_previous = true` in the `[output]` part of the project file does this every time you
  start again with `hxex run --fresh`. It does not apply to an ordinary `hxex run`, which
  keeps no copies (a session of small changes would otherwise fill a disk with near-identical
  results).
- Or write somewhere else: `[output] bundle` (or `--bundle`) for `hxex run`, `--tables DIR` or
  `--figures DIR` for `hxex report`, `--out DIR` for `hxex analyse`.

With `--keep-previous`, `hxex run` moves the earlier results before it reads anything, so you
know at once whether it can: on Windows a folder cannot be moved while one of its files is open
(a table open in a spreadsheet program, for example), and *hxex* then stops with every folder
where it was and tells you to close the file. If the run fails later, the earlier results are
whole at `results.1`. Names of the form `results.N` beside the bundle are kept for these
generations: do not give another bundle such a name, since *hxex* would list it as one.

| Command | Writes | Afterwards out of date |
|---|---|---|
| `hxex run` | `results` (made, or brought up to date), `results_tables` | `results_figures`, `results_analysis_...` |
| `hxex report` | `results_tables` | |
| `hxex report --figures` | `results_tables`, `results_figures` | |
| `hxex analyse` | `results_analysis_...` | |

One exception keeps your work safe: if you changed one of the tables after *hxex* wrote it
(opened `spectra.csv` and saved it, say), `hxex report` stops and names the file. Copy what
you changed out of the folder first (a review table belongs next to `hxex.toml`) or delete the
file, then report again; or give `--keep-previous` to keep the folder as `results_tables.N`.
Its last line names both folders, for example `5 table(s) in results_tables (review: 1
rejected); 12 figure file(s) in results_figures`. After `hxex run`, *hxex* warns about every
figures and analysis folder made from other results, and `hxex info results` lists each folder
as `up to date` or `made from earlier results`. To bring them up to date:

```bash
hxex report hxex.toml --figures
hxex analyse hxex.toml
```

`hxex report` and `hxex analyse` use the results as they are. When the project file has
changed since the results were made, they warn that the results are not up to date and name
what is out of date; `hxex run hxex.toml` brings them up to date first.

`hxex check hxex.toml` lists these folders under `outputs`: which exist, whether each was made
from the results in the bundle now, and which command writes each. They are information, not
problems: the check still ends with `ok`.

**Where the results stand.** `hxex check hxex.toml` ends with one line per stage of the run,
from the reading of your files to the bootstrap, saying how the results in the bundle compare
with the project as it is now, and one line saying what `hxex run` would do now:

```
stages         read: done
               pick: done
               noise: done
               fit: out of date ([run.fit] k_max: 3, was 2)
               population test: out of date (after the fit)
               correction and flags: out of date ([run.controls] fulldeut_at: 20 h, was unset (which spectra are controls))
               bootstrap: not done (stopped partway: hxex run continues it)
hxex run       reads spectra stored in results, keeps peak picking, estimates noise, keeps fits, fits missing K (k_max 3), runs population test, finishes bootstrap (it stopped partway), applies back-exchange correction and updates quality flags
```

Each stage is `done`, `out of date` (with what changed: a setting with its value now and
before, a data file whose contents changed, or another version of *hxex*'s code for that
stage; "after the fit" means a stage before it is out of date), `not done` (no results yet,
or stopped partway), or `off` (not asked for, such as the population test without a
`[run.population_test]` table). The stages are the read of your files, the pick (the peaks
of each spectrum), the noise (measured from each scan file's own scans, or from the
undeuterated controls for pre-summed formats), the fit, the
population test, the correction and flags (the back-exchange correction and the quality
flags), and the bootstrap. When every stage is `done` or `off`, the last line says `nothing
to do: the results are up to date`. `hxex run` prints the same lines at its start, before it
does anything. `hxex info hxex.toml` prints them too; `hxex info results`, given the bundle
alone, says only what the bundle knows of itself (a stage stopped partway, or made by another
version of *hxex*). The analysis folders are listed under `outputs`, as before. Results made
before 20 November 2026 do not record the code of their picking and correction: those two
stages read out of date (`made before hxex recorded its picking code`), and the next `hxex
run` does them once more. None of this is a problem for the check: it still ends with `ok`.

What `hxex run` keeps and what it does again, stage by stage:

**Spectra kept from the earlier results.** When nothing that decides the read has changed,
`hxex run` takes the raw spectra stored in the bundle instead of reading your data files
again. Nothing has changed when the `[input]` settings, the peptide table, the elution-window
table, the FASTA files, and, for mzML and Thermo files, the `[run.picker]` settings are the
same, and every data file still has the size and checksum it had when it was read. A change of
preset or of the fitting settings is not such a change, so the run goes straight to fitting.
Nor is a change of `[run.picker] measure`, `area_fwhm`, or `pick`: the read does not use them,
so the stored spectra are picked again without reading the files.

When only some rows of the elution-window table changed, or only some data files, `hxex run`
reads just those files again and takes the other files' spectra from the bundle; the spectra
are the same as those of a full read. `hxex check` says so (`hxex run  reads 1 data file again
(run1.mzML), ...`). Every file is read instead when the file read again is an undeuterated
control whose drift ranges (ion-mobility data) come out differently, since those ranges apply
to every file, or one that `find_retention_time` searches; the log says why.
The log says either `taking the raw spectra stored in results` or why the input is read
(`reading the input: [input] scans changed ...`), and `hxex info results` says `read  not
repeated` when the read was skipped. A newer *hxex* whose readers changed reads again by
itself, and so do results made before 16 November 2026, which do not record what their read
depended on; results written with `keep_spectra = false` have no spectra to take.

**Fits kept from the earlier results.** `hxex run` takes the picking stored in the bundle when
the spectra, the picking settings, and *hxex*'s picking code are the same, and picks again
otherwise. It does not fit again the peptides and fragments whose spectra are all exactly as
before: each keeps its fits from the earlier results. Only what changed is fitted, so a run
after a small change (a retention window edited in the window, one spectrum left out, a
peptide added) takes minutes rather than the full time. Everything that uses all the spectra
at once (the controls, the noise curves, the quality flags)
is worked out again every time, so the results are those a full run would give. The run's log
says how many spectra kept their fits, and `hxex info results` repeats it (`fits reused`).
Every spectrum is fitted again when a `[run.fit]` setting other than `k_max` changed, or when
*hxex*'s fitting code differs from the one that made the earlier fits; the spectra of a scan
file are fitted again when the file's noise curve moved by more than 1 % (an edited window
moves it a little; below 1 % the earlier curve is kept, so that the fits can be), and every
spectrum of a pre-summed format when the counting scale measured from the undeuterated
controls moved by more than 1 % ([The noise model](noise-model.md)); the
log says which, and names the versions that differ. A newer *hxex* whose changes lie elsewhere
(the window, the figures, the documentation) keeps them. So does another computer: fits made
on a graphics card are kept when you run the project again on a laptop without one, and the
other way round, as long as the device is the only difference (`[run.fit.backend] device` does
not count as a changed setting). Their values then agree with a fresh fit to the last digits
of the arithmetic, and `hxex info results` names the software they were made with. Results
made before 11 November 2026 do not record their fitting code, so they are kept only by the
very same software.

**What else is done again.** When only `k_max` changed (moving to another
[preset](presets.md), for example), the fits are kept and only the K missing are fitted (or
those above the new `k_max` dropped). The [population test](population-test.md) is made again
when its settings, the D2O fraction, or the K fitted changed, added when you add a
`[run.population_test]` table, and removed when you take it away; otherwise each series keeps
its test. The bootstrap is made again when its settings changed (`n_boot`, for example) or when it
stopped partway; a fixed K newly listed in `ks` is added alone, and so is a
bootstrap at a K your review table chose for a spectrum. `hxex info results` lists each update
of the bundle with what it did again (see [BUNDLE.md](../BUNDLE.md)).

`hxex run --fresh` keeps nothing: it reads, picks, and fits everything again.

Rerunning with more or fewer spectra can change results even for spectra you did not touch: a
few values (stand-in controls, outlier limits, the comparisons' critical difference) come from
the whole project. [Analysing part of a dataset](part-of-a-dataset.md) lists them.

Deleting only the `results` folder makes the next `hxex run` start from the beginning, as
`--fresh` does; it writes the tables folder again, and the figures and analysis folders left
beside it are listed as made from earlier results until you write them again.

## Words used in the tables

- **series**: one peptide (or fragment) at one charge in one sample, followed over time.
  `data_id` numbers it.
- **K**: the number of populations fitted to a spectrum; **rank** 1 is the least deuterated.
- **mean**: deuterons of a population (or of the spectrum at K=1); **fD**: mean over the
  exchangeable amides, 0 to 1. `_corrected` values are back-exchange corrected from the
  controls. **population**: a component's share of the spectrum.
- **role**: `undeut` or `fulldeut` for a control, empty for a time point. **time**: seconds; empty
  for a control.
- **_se**: a standard error (from the bootstrap when there is one).

## Tables from `hxex run` and `hxex report`

Numbers are written with six significant digits (and at least four decimals from 1 up, so an
m/z keeps its 0.0001), whole numbers without `.0` (a 30 min time is `1800`), and an empty cell
where there is no value. The bundle keeps every digit.

| File | One row per | Holds |
|---|---|---|
| `series.csv` | series | sample, peptide, range, charge (pooled data with `pooled_fasta`: then `identity`, `identity_level`, `candidates`, `classes`, and `position_offset`, as in [What each peptide may be](inputs.md#what-each-peptide-may-be); also in `spectra.csv`, `components.csv`, and `uptake.csv`); spectra counted (`n_flagged` with a quality flag, `n_rejected` rejected or excluded, `n_multi` with more than one population, rejected spectra not counted, as in the analysis); `controls` (measured; `uncorrected` for a series the controls leave as measured, such as a fragment ion; or, for a series with a stand-in, its control flags, which say why; the flags of every series, those of measured ones too such as `fd_unreplicated`, are in the bundle's controls table, `controls.parquet`, read with `Results.controls.flags` in [Python](python.md)), `control_notes` (control warnings that leave it in use, such as `fd_disagrees` or `fd_multimodal (retention agrees)`; each control flag is explained in [Flags and reasons](flags.md#control-flags)), `retention` (deuterium kept), `deamidated_share` (with `deamidation = true`, for a peptide holding an Asn-Gly site: its sample's deamidated share; empty otherwise), `control_fallback`, `noise_reference` (where the series' noise level came from: `per bin` with per-bin noise, the default, see [The noise model](noise-model.md); with one noise level per spectrum, `undeuterated control`, `own spectrum` when no undeuterated control of the series was fitted, so each spectrum set its own and may show too many populations, see [Analysing part of a dataset](part-of-a-dataset.md), or `run's scans` for kinetics), `rt`, and the claims of its undeuterated peaks: `claim` (`own`, `lost`, `isomer`, `shared`, `unclaimed`, `wrong_shape`, `no_cluster`), `claim_other` (the other ion that claims them), `claim_offset_ppm` and `claim_other_offset_ppm` (how far the peaks sit from each ion's positions), and `claim_by_position` (no retention windows compared: exported spectra); [details](picking-window.md#a-series-on-another-ions-peaks) |
| `spectra.csv` | spectrum | the spectrum's identity (time, role, replicate, scan target for scan formats: for a fragment, `fragment` (`c-1:4`), `ion_type` (`c-1`; `M` for the precursor), `condition` (the fragment list's label), `parent_range` (the parent peptide's residues: one fragment can come from two parents), and `ms_level`), its retention time `rt` and, for LC-MS scan files, `rt_start` and `rt_end` (the times of the first and last scan it summed, minutes) and, for files with ion mobility, `drift_start` and `drift_end` (the drift times it summed, milliseconds), for calibrated scan files `mz_calibration_ppm` (its file's m/z offset taken out, [details](inputs.md#each-files-mz-offset)), `review_status`, `review_K` (a number of populations chosen in the review), `note` (the review's note), quality `flags` (and, when a spectrum is flagged `overlapping_ion`, `overlapping_ion_with`: the other ion and its share, such as `c-1 13-29 1+ (0.41)`; for fragment spectra fitted through the per-scan cut, `signal_to_noise`: the tallest peak in its largest scan over that scan's noise); selected K, `centroid` (and corrected), each rank's mean and population, the [spectrum quality screens](#spectrum-quality-screens) (`screen_*`), and the series' m/z check: `envelope_offset_ppm` (how far its undeuterated peaks sit from the run's calibration), `envelope_offset_limit_ppm` (the limit for `off_mz`; both empty where not checked) and `window_shift_ppm` (0, except in results made with the former `recentre`; [details](picking-window.md#a-series-whose-peaks-sit-off-its-mz)), and the spectrum's own m/z check: `spectrum_offset_ppm` (how far its peaks sit from its injection's median) and `spectrum_offset_limit_ppm` (the limit for `spectrum_off_mz` at its brightness; both empty where not checked; [details](picking-window.md#one-spectrum-off-its-injections-mz)), and the series' claims (`claim`, `claim_other`, `claim_offset_ppm`, `claim_other_offset_ppm`, `claim_by_position`, as in `series.csv`; [details](picking-window.md#a-series-on-another-ions-peaks)). `same_measurement_as` names the other spectra that are the same measurement as this one (the same file read for another sample or condition; empty for most; [details](back-exchange-correction.md#how-hxex-judges-the-controls)). `purity` (how much of the profile close to the peptide's peaks the peptide accounts for, 0 to 1) and `stray_share` (how much of the profile around the envelope other species' peaks account for), with either pick, and with `pick = "profile_fit"` `fit_offset_ppm` (the shift in m/z the profile fit took; empty with the usual pick); all three empty for a spectrum that has no purity ([details](picking-window.md#purity-with-the-usual-pick)). With the [population test](population-test.md), from the population test (self), of each spectrum alone: `criterion_K` (the number the fit's score chose; K is then the test's), `test_p_1` and `test_p_2`, how each step's null was made (`test_null_1`, `test_null_2`: `simulated`, `chi_square`, `screened`, `flat` when every simulation gave the same value so no chance can be worked out, or empty when the step was not tested), how far each step's added population stands out of the noise (`test_peak_1`, `test_peak_2`: the tallest bin of its own envelope in noise standard deviations, which lets a population smaller than `min_population` count; [details](population-test.md#small-populations)), the flag `narrow_component` (the fit at the spectrum's K has a population narrower than deuterium allows), and, with `decide_up_to`, the flag `more_populations_possible` (the steps above it would add a population; [details](population-test.md#turning-it-on)); `set_K`, beside `K`, is the number of populations the population test (set) gives the spectrum's set, its peptide's every replicate and charge state at that time, as `hxex analyse` decides it (information only: `K` stays the spectrum's own; empty without the test or for a spectrum in no set; 0 where the test held out every spectrum of the set: [not tested](population-test.md#peptides-and-times-not-tested); [details](population-test.md#when-a-spectrum-and-its-peptide-disagree)). A copy of it is the starting point of the [user review table](project-file.md#the-user-review-table) |
| `components.csv` | spectrum and population | K, rank, mean, mean_se, corrected mean, population and their errors (the same values as the `mean_<rank>`, `mean_se_<rank>`, `mean_corrected_<rank>`, `mean_corrected_se_<rank>`, `population_<rank>` and `population_se_<rank>` columns of `spectra.csv`, one row per population instead of one column set per rank) |
| `uptake.csv` | series and time (or control), then K and rank | the replicates averaged, rejected spectra left out. Each time starts with a `centroid` row (in the `description` column): the average of every replicate's centroid (`centroid_corrected` of `spectra.csv`, or `centroid` for a series the controls leave uncorrected) whatever number of populations each replicate chose, with `n_K1`, `n_K2`, and `n_K3` counting the replicates at each K, and `K`, `rank`, and `population` empty. The rows after it average only spectra at the same K, one row per population, described as `K=1`, `K=2 low-D`, `K=2 high-D` (and `K=3 low-D`, `K=3 mid-D`, `K=3 high-D`; beyond three by rank, `K=4 rank 1` and so on); their `n_K` columns are empty. Every row has the series' `start`, `end`, and `charge` (for scan files then its scan target, as in `spectra.csv`: `fragment`, `ion_type`, `condition`, `parent_range`, `ms_level`, `preactivation`, `activation`, `precursor_mz`, and `precursor_charge`), the time in seconds (`time`) and as a label (`time_label`: `30 min`, or `UN` and `FD` for the controls), `role`, `n_amides` (the peptide's exchangeable amides), `n_replicates`, `mean` (in deuterons, back-exchange corrected for a series the controls correct; as measured for one they leave uncorrected, such as a fragment ion), `mean_se` (the error of that average, `replicate_sd` divided by the square root of `n_replicates`; empty with one replicate, as is `replicate_sd`: it holds no fit error), `replicate_sd`, `fD` (`mean / n_amides`, the fraction deuterated; empty for an uncorrected series), and `population` |
| `review.csv` | reviewed spectrum (only when there are any) | status, the number of populations chosen (`review_K`), note, date, stale, and source: the `review table` (`user_review_table.csv`), an `exclusion rule` of the project file, or a `review` decision stored in the bundle |
| `retention_suggestions.csv` | series searched (only for scan files read with `find_peak`) | where the peptide's exact m/z elutes in the undeuterated controls, for each series that sits off its m/z or has no undeuterated envelope: `searched_because`, the peptide table's `table_rt`, the time it was read at (`read_rt`), the `verdict` (`here`, `elsewhere`, `uncertain`, `ambiguous`, or `not found`), the `proposed_rt` (minutes), whether it was `applied`, and every candidate time with its height ([details](inputs.md#when-the-peptide-tables-time-is-wrong)) |
| `flags.csv` | flag found (only when something is flagged) | each quality flag, control flag, population-test flag, and spectrum quality screen that occurs in these results: `name`, `family`, `count` and its `unit` (spectra; series for the control flags; for a screen, the spectra the default `loose` level acts on), `where` it is written, its `meaning`, what *hxex* does about it (`action`, with the thresholds of the run that made the results), what to look at (`check`), the `settings` it names, and the `guide` page; the same text as [Flags and reasons](flags.md) |

## Figures from `hxex report --figures`

`hxex run` draws no figures. `hxex report hxex.toml --figures` draws them from the results
(and writes the tables again, as `hxex report` always does), with the settings of the
`[figures]` part of the project file; changing those settings needs
no new run, only `hxex report` again. (Given the bundle instead, `hxex report results
--figures` uses the usual settings and its own options.)
[Figures](figures.md) lists them with the settings that choose and change each.

- `overview.pdf`: which K was selected and how often (per time, before and after review); the
  controls (retention against its limits, measured against fallback); the quality flags. Each
  dashed limit line is named beside it (for example `outlier limit 0.23` or `max 0.85 (d2o_fraction)`), and
  the bars say in a few words what they count, close to the flag names of `series.csv` and
  `spectra.csv` (`UN two populations` is `m0_multimodal`, `low intensity` is
  `low_intensity`). On the controls page, bars marked `(note)` (light grey) count controls
  that are used but carry a note, some of them good news (`agrees with other samples`); the
  orange bars say why a control was missing or not used. The quality page's middle panel
  plots each spectrum's misfit (relative to the typical one of its series) against its
  intensity (relative to its replicates): the poor fits worth a look are those above the
  dashed line but right of the vertical one, poor fits that are not merely weak spectra.
- One file per series, named by its label (sample, range, peptide or fragment, charge,
  condition), with a page per kind. Each page has one legend, at the top or on the right, that
  names every symbol on it.
  - **spectra**: raw data, picked values and the fit, the picking window shaded. Each panel's
    title gives the time, the replicate, the number of populations drawn, each population's
    deuterium (D, not corrected for back-exchange, lowest first), the review status when there
    is one, and the quality flags, for example `30 min, rep 2 (K=1, D 4.06, rejected;
    low_intensity)` or `4 s, rep 1 (K=2, D 1.85 / 6.40; poor_fit)`. The marker on top of each picked value says
    what the bins hold: a circle for peak heights, an up-pointing triangle for peak areas. An
    area is turned into a height-equivalent number (see [A peak's height or its
    area](picking-window.md#a-peaks-height-or-its-area)), so a triangle can sit below the top
    of a narrow, bright peak or above a wide, weak one: that is by design, not a mispick. The
    legend says which: "picked values: areas (height-equivalent)" or "picked values: heights".
    Picked values heavier than the series could hold are drawn in dark red, with their
    picking window pale red ("above full deuteration" in the legend): beyond 1.1 times the
    series' fully deuterated value (from its own control or the stand-in the tables use; a
    fragment ion takes its own fully deuterated spectrum's value, else its parent's retention
    times its amides), where a single population at that level would put less than 1 % of its
    tallest peak. Such a peak is another species, whatever its size. They are only drawn:
    nothing is left out for them, and neither the values nor the number of populations
    change. The panels are laid out a time point per row, its replicates side by side (a single
    replicate's time course fills rows instead), at most `[figures] page_rows` rows (8) of
    `page_columns` (6) a page: more replicates of a time point go on over the next row, and a
    series with more go on over further pages (more pages in the PDF; numbered files,
    `<series>_spectra_1.png`, `_spectra_2.png`, ..., for PNG and SVG). A long time course
    (a kinetics run's hundreds of scans) is drawn at no more than `[figures] max_points` time
    points (48), spread over log time with the first and last kept (fewer when early scans lie
    closer together than the spacing: each is drawn once); the page header says how many of
    how many are shown. Every spectrum is still fitted and in every table; `max_points = false`
    draws them all, over as many pages as they take;
  - **populations**: each population's mean and share, one panel per spectrum (titled as on the
    spectra page), with a last column that overlays the replicates (one marker shape per
    replicate); the star is the population-weighted mean of the spectrum, and the pale points
    behind each population are the bootstrap's resamples, each refitted (results made before
    2026-11-13 keep none unless `[run.bootstrap] keep_draws = true` was set). The axis reaches the
    largest population drawn, so a population above the amide count is shown, not cut off.
    The page is left out when every spectrum has K=1. It goes on over the same pages as the
    spectra (`<series>_populations_1.png`, `_populations_2.png`, ...), with the same time
    points;
  - **uptake**: deuteration against time (or index with `time_scale = "order"`), corrected by
    default when there are controls. The marker's area grows with the population; each
    replicate has its own colour (and, beyond six replicates, its own marker as well). A
    rejected or excluded spectrum is drawn hollow and grey. On a time axis the series' control
    spectra are drawn at the ends of the axis, the undeuterated ones before the first time and
    the fully deuterated ones after the last, labelled `UN` and `FD` on the axis itself (no
    time is marked beyond the last time point, so they are not read as times), hollow and grey
    when rejected or left out by the quality screens. A time point that serves as a control
    (`[run.controls] undeut_at` or `fulldeut_at`) stays at its time, labelled with its time over
    its role (`27 h` over `FD`; `FD (27 h)` on the index axis). A marked control file that
    `undeut_marked` or `fulldeut_marked = false` sets aside is drawn as a hollow grey square at
    the end, labelled `UN file` or `FD file`, and named in the legend: it is fitted, not used.
    The dotted lines mark the levels the correction uses (0
    and the amide count when corrected; else the undeuterated and fully deuterated means); when
    a level came from a stand-in rather than the series' own control, the legend names it, for
    example "FD level (amide count): median stand-in". With `x = "index"` the controls are
    drawn as the first and last points. On a logarithmic time axis (`scale = "log"`) a time
    point labelled at 0 s cannot be drawn.

A series' file name keeps the letters of any alphabet in its label (as the analysis folder's
names do) and replaces everything else with `_`, with the charge written `z2`; a sample name
longer than 30 characters is shortened, never the range, peptide, and charge that follow it. When two series would get the
same name, `_id` and the series' `data_id` are added (`WT_0001_0010_PEPTIDE_z2_id7`).

By default only the flagged series get figures (a quality flag, a rejection or a control
fallback); `series = "all"` in `[figures]`, or `hxex report hxex.toml --figures --series all`,
draws them all. `format` is `pdf` (pages in one file), `png` or `svg` (one file per page).

Each spectrum is drawn with its own number of populations: the one the fit chose, or the one
chosen in the review. To see every series at one number of populations instead, for example to
compare one and two populations side by side, set `k` in `[figures]` (or give `--k`):

```bash
hxex report hxex.toml --figures --k 1              # every series at one population
hxex report hxex.toml --figures results_k2 --k 2   # at two, into a folder of its own
```

`k` must be one of the numbers the run fitted (`k_min` to `k_max`). It changes only the
figures: the tables and the analysis keep each spectrum's own choice. A spectrum for which that
number was not fitted (the fit's screen skipped it) is left out of the populations and uptake
pages, and its panel on the spectra page says so.

## Quality flags

Flags mark spectra for review; nothing is dropped. They appear in the `flags` column of
`spectra.csv` and in the overview.

New flags are added to *hxex* from time to time. Results made before a flag existed do not
have it: the run that made them could not set it. When you open such results, *hxex* says that
an earlier version assessed their flags (`hxex info` says so too), and `hxex run hxex.toml`
assesses every flag again with the current version, keeping the fits.

Every flag is listed with what it means, what *hxex* does about it, and what to look at in
[Flags and reasons](flags.md#quality-flags), which also explains the control flags of
`series.csv`, the population test's flags, the spectrum quality screens, and the reasons a
spectrum is left out of the analysis. On the command line, `hxex explain off_mz` explains one
(with `--project hxex.toml`, at your settings' thresholds), and `hxex explain` lists them all.
In the window, hovering over a flag shows its meaning. Each tables folder also holds a
`flags.csv` listing the flags found in those results (see below).

### Very bright spectra: `saturated` and `tails_low`

An undeuterated control has a known shape: the natural isotope pattern of the peptide. *hxex*
compares each undeuterated control with that pattern, with the height set by its tallest peak.

- **`saturated`**: the peaks beside the tallest one read more than 1.15 times what the pattern
  predicts (the setting `saturated_ratio`). The tallest peak is then too low, which is how a
  detector behaves when it saturates.
- **`tails_low`**: the small isotope peaks, those the pattern puts at 1 to 10 % of the tallest,
  read less than 0.7 times their prediction (the setting `tails_low_ratio`). This is seen in the
  brightest spectra of several datasets and instruments. Its cause is not known, so the flag
  names what is seen, not a mechanism.

A control is flagged only when most of its series' undeuterated replicates show the sign, and
only the brighter half of a run's undeuterated controls is judged: the peak ratios of a weak
spectrum are mostly noise. Set either setting to `false` in `[run.quality]` to switch its flag
off.

**What they mean for the results.** Measured on four datasets, with about 400 to
3,000 undeuterated controls each:

- A `saturated` undeuterated control reads 0.07 to 0.17 deuterons too high (about 1 to 2 % of
  the peptide's amides). Its value is subtracted from every time point of the series, so the
  corrected deuterium uptake of that series reads low by about as much, unless its labelled
  spectra are saturated in the same way. On the dataset with the most saturated controls they
  were also fitted with more than one population more often (22 % against 14 % of unflagged
  controls of similar brightness).
- A `tails_low` spectrum is narrower than the pattern predicts. It does not make extra
  populations more likely: flagged controls chose more than one population less often than
  unflagged ones (2 % against 5 %). The mean of a labelled spectrum is expected to read slightly
  low, by an amount the controls cannot show, because a control's value cannot fall below zero.

A labelled spectrum carries no such flag: its shape depends on how much deuterium it took up and
in how many populations, so there is nothing to compare it with. What *hxex* can tell you is how
bright is too bright for the run: `hxex info hxex.toml` ends its `noise` line with the tallest
peak above which the run's undeuterated controls stop matching their pattern (`controls with tops
of ... or more left out`). A labelled spectrum well above that is likely to be flattened the
same way, and a flattened envelope is what two populations side by side look like.

Results made before 20 November 2026 may carry the flag `bright`: it marked every labelled
spectrum at least as bright as a flagged control of its series. Those spectra were no further from
their replicates and chose two populations as often as their dimmer siblings, so it was retired;
`hxex run hxex.toml` assesses the flags again without it.

What to do: none of these flags removes or changes anything. When a result rests on a
`saturated` series, check its corrected uptake against the peptide's other charge states. When
two populations are found only in the brightest replicate of a time point, flagged or not, look
at the dimmer replicates before trusting the second population.

### Other species on the peptide's peaks: `low_purity`

Each peptide spectrum in profile mode has a `purity`: how much of the profile close to the
peptide's peaks the peptide's own fitted peaks account for ([with the usual
pick](picking-window.md#purity-with-the-usual-pick), [with the profile
fit](picking-window.md#fitting-the-profile-instead-opt-in)). Below 0.7 (the setting `min_purity` in `[run.quality]`;
`false` switches the flag off), the spectrum is flagged `low_purity`: other species' peaks sit on
or beside the peptide's, so its values may not be this peptide's alone.

On four datasets, undeuterated controls that match their isotope pattern read 0.85 or more, and
the flagged spectra that no other check marks disagreed with their replicates and other charge
states far more than the rest. The flag removes nothing. Compare the spectrum's value with its
replicates and other charge states; with `pick = "profile_fit"`, its picking check tab in the
window shows the other species' peaks (orange, dashed). Spectra without a purity (fragments,
centroided spectra, or a run without undeuterated controls in profile mode) are never flagged.

## Spectrum quality screens

When *hxex* picks a spectrum, it also looks at the raw spectrum around the peptide for signs of
another species: a second peptide, or a contaminant, whose peaks overlap the peptide's. Such a
spectrum can shift the measured deuteration or show a second population that is not there.
Five scores, each a share of the intensity from 0 (nothing seen) to 1, are in the last
columns of `spectra.csv`.

**`screen_below_mono`: another species starting below the peptide.** *hxex* looks one and two
isotope steps below the peptide's lightest (monoisotopic) peak. Peaks there belong to something
else, and that species' own isotope peaks carry on into the peptide's lowest peaks. The score
is the share of the peptide's peaks that this carry-on explains. It moves the measured
deuteration (on a large test dataset, by one to three times the replicate scatter), so
`hxex analyse` leaves the spectrum out. The score is empty when the spectrum does not reach far
enough below the peptide to look.

**`screen_off_position`: low peaks in the wrong place.** The five lowest peaks should sit where
the peptide's composition puts them. The score is the share of the intensity in those peaks
found more than half the picking window away, after allowing for the series' own offset (the
calibration, measured on its undeuterated control). An overlapping species of slightly
different mass does this. Such spectra disagree with their replicates, so `hxex analyse` leaves
the spectrum out.

**`screen_between`: peaks between the isotope positions, in the envelope.** A peptide's peaks
come one isotope step apart; peaks well between those positions (outside the picking window,
at least a quarter step from any position) belong to another species, often of another charge.
The score is their share of all the peaks, counted where they lie inside or touching the
peptide's envelope. These spectra also disagree with their replicates, so `hxex analyse` leaves
the spectrum out.

**`screen_between_separate`: a separate cluster above the envelope.** The same kind of peaks,
but in a cluster of their own above the peptide's envelope, still in the range the peptide's
deuterium could reach. It does not move the one-population result, but the fit can take the
cluster for a second, more deuterated population. `hxex analyse` keeps the spectrum with one
population only.

**`screen_beyond_reach`: intensity past the peptide's reach.** The share of the picked intensity
beyond the heaviest the peptide can be (every amide deuterated, plus its natural isotope
envelope). Those peaks belong to something else. A little of it made no measurable difference
to the fits, so `hxex analyse` keeps such a spectrum and only warns, with a count. When most of
the picked intensity lies there, the spectrum is mostly another species: on a Q-TOF dataset
more than half of those spectra sat over a deuteron away from their replicates, and on a
crowded Orbitrap digest, where the other species comes back in every replicate, many sat far
from the expected uptake. `hxex analyse` leaves those out.

What `hxex analyse` does is set by `spectrum_quality_filtering` in `[analysis.filters]`:
`"loose"` (the default), `"strict"`, or `"none"` (the scores are still in `spectra.csv`, but
nothing is done with them). The levels were set from fits on a large dataset: with and without
the interference taken out, and how well replicates agree.

| Score | `loose` | `strict` | What happens |
|---|---|---|---|
| `screen_below_mono` | 0.10 | 0.05 | left out |
| `screen_off_position` | 0.20 | 0.10 | left out |
| `screen_between` | 0.40 | 0.20 | left out |
| `screen_between_separate` | 0.20 | 0.10 | one population only |
| `screen_beyond_reach` | 0.10 | 0.10 | warning |
| `screen_beyond_reach` | 0.50 | 0.30 | left out |

A spectrum left out is listed in `left_out_spectra.csv` with the score that caught it (for
example `spectrum quality (screen_below_mono)`). On a large intact-peptide dataset `loose` left out
about 2 % of the spectra and `strict` about 4 %.

- **Controls.** A control the screens leave out is also left out of the back-exchange
  correction. `hxex run` already leaves out the controls the `loose` level removes, so
  `series.csv` shows the controls the default analysis uses; with `strict` or `none` the
  analysis works the correction out again for its own level. When that removes every measured fully
  deuterated control of a series, the series has only a stand-in left and is left out too
  (`stand-in control (screened)` in `left_out_spectra.csv`; see
  [Back-exchange correction](back-exchange-correction.md)).
- **Your review wins.** A spectrum marked `accepted` in the
  [user review table](project-file.md#the-user-review-table) is never screened out.
- **Fragments are not screened.** The levels were set on intact peptides, and the scores do
  not read fragment spectra well: the ion one hydrogen lighter that comes with many fragments
  (c-1 beside c, for example) looks like another species below the envelope. Fragment ions,
  including the precursor read in the fragment scans, have no scores; the
  [fragment quality flags](experiments.md#fragments) judge them instead.
- **Not assessed.** An empty score means *hxex* did not look: the spectrum is a fragment ion,
  had no picked intensity, the data were picked outside *hxex* (a table of picked peaks, not
  spectra), or the results were made by an earlier version of *hxex* (run again to get them).

The tolerances follow the picking window (`[run.picker]`), so the scores mean the same on
instruments of different resolving power. The run itself does nothing with the scores: its
tables and figures show every spectrum.

## Tables from `hxex analyse`

Every analysis table starts with `run` and `sample` (the run is blank for a single bundle).
For pooled data with `pooled_fasta`, the tables that name peptides also have `identity`,
`identity_level`, `candidates`, `classes`, and `position_offset` after `end` ([What each peptide
may be](inputs.md#what-each-peptide-may-be)).

**Peptides and residues**

| File | Holds |
|---|---|
| `species_uptake.csv` | per species (peptide or fragment, charges and replicates combined), time, K and rank: mean, fD and their errors, population, amides, `charge_trend`, `control_fallback` (corrected with a stand-in control: such series are left out unless `stand_in_controls = "include"` or the sample has no measured control), `fd_other_charge` (true where the only stand-in was a fully deuterated control from the peptide's other charge states: such a series is kept by the filter and treated as measured by the protection-factor fit; false with `combine_charges = true`, where such a series is not a stand-in); and the number of populations chosen for the species at that time from all its spectra together: `best_set_K`, `best_set` (true on the rows of that description: filter on it for one description per peptide and time), `best_set_reason`, and `set_delta_criterion` (the evidence: negative favours two populations); with the [population test](population-test.md), `best_set_K` comes from the population test (set), of every replicate and charge state of the peptide at that time together, with its p-values `set_p_1` (one against two) and `set_p_2` (two against three), and `set_test_K`, the number it gave (`best_set_K` follows it only up to the largest K analysed, `[analysis] ks`; 0 for a set the test never saw, every spectrum of it left out by the filters, and for a set it did not test, every spectrum of it held out of the test: [details](population-test.md#peptides-and-times-not-tested)), the flag `undeuterated_two` (the peptide's undeuterated set reads two populations in some sample: another species), and the flag `more_populations_possible` (with `decide_up_to`: the steps above it would add a population to the set; `set_p_2` is then empty); `average_K` (on every row of a species and time: the number of populations its K=1 values, its average, come from: 1 for the one-population fit; 2 where its set has two populations at least 2 deuterons apart, the two populations' share-weighted average, the one-population fit there settling on one of them; 3 or more where the population test (set) finds that many, the share-weighted average at that number; see [Two populations far apart](statistics.md#two-populations-far-apart)); with [groups of samples](experiments.md#groups-of-samples), `shared_with` (after `end`): the other groups whose protein in the same vial also has the peptide's sequence, empty for none |
| `left_out_spectra.csv` | the spectra the analysis left out whole (`[analysis.filters]`), with `reason`: `off its m/z` (its series is flagged `off_mz`, controls included; [details](picking-window.md#a-series-whose-peaks-sit-off-its-mz)), `on another ion's peaks` (its series is flagged `other_ion`, controls included; the other ion and both offsets in brackets; [details](picking-window.md#a-series-on-another-ions-peaks)), `replicate outlier` (far from its other replicates), `above the amide count` (more deuterium than the peptide can hold, before the back-exchange correction), `stand-in control` (its series has no measured fully deuterated control), `stand-in control (screened)` (it had one, but the [spectrum quality screens](#spectrum-quality-screens) left it out), `stand-in control (undeuterated)` (its undeuterated control was too heavy to be the peptide alone, `m0_high`; [details](back-exchange-correction.md#how-hxex-judges-the-controls)), `undeuterated control above m0_max` (an undeuterated spectrum flagged `undeut_high` that the controls left out of their mean, beside a good one), `undeuterated replicate the controls left out` (an undeuterated replicate left out of its control's mean, far from its other replicates), or `spectrum quality (<score>)` (another species in the spectrum: the score that caught it), or `sequence shared within the vial` (with groups of samples and `shared_sequences = "leave_out"`: another protein in the same vial has the peptide's sequence). To keep one, mark it `accepted` in the [user review table](project-file.md#the-user-review-table) |
| `left_out_summary.csv` | what was left out on the way from the spectra read to the analysis, one row per step, with a count of 0 where nothing was: before fitting (the `[[input.exclude]]` rules, spectra without peaks), the review (rejected, a chosen number of populations), the controls (control spectra screened out, missing or rejected controls, stand-ins), and the analysis (the whole spectra of `left_out_spectra.csv` by reason, and the two-population descriptions set aside by each filter, the spectrum kept at one population). Columns: `stage`, `what`, `count`, `unit` (spectra, series, or peptides and times), and `setting` (where it is set). Read it first: it shows where a dataset loses its spectra |
| `flags.csv` | each left-out reason of `left_out_spectra.csv` and each population-test flag of `species_uptake.csv` that occurs (`undeuterated_two` counted in peptides, `more_populations_possible` in peptides and times), with its meaning, what *hxex* does, and this analysis's thresholds, as the run's `flags.csv` ([Flags and reasons](flags.md)) |
| `residues.csv` | per residue, time, K and rank: fD from the overlapping peptides, redundancy, resolution and the block the residue lies in (`block_start`, `block_end`: the stretch the peptides cannot divide, whose length is the resolution), coverage; with the [population test](population-test.md), on the K=1 rows: `population_tier`, `test_strength_2`, `test_agreement_2` (and `_3`), from the population test (set) of the covering peptides |
| `coverage.csv` | per residue: redundancy, resolution, proline, covered |
| `pooled_forms.csv` | pooled data with `pooled_fasta`: the forms of the pool's minimum set, one row each: `form`, `members` (the candidates it may be), `candidates` (all those its peptides fit), `base` and `sites` (a modified form), `n_peptides`, `n_own`, `own_peptides`, `shared_peptides`, `minimum_set_unique`; each form's residue values are in `residues.csv`, its sample named `SAMPLE FORM` ([The forms in a pool](inputs.md#the-forms-in-a-pool)) |
| `compare_sequences.csv` | pooled data with `pooled_fasta`: the sequences of each head-to-head panel against its first, per sample and time: `start`, `end`, `group` (their class), `peptide_reference` and `peptide`, their identities, `difference` (how the sequence differs, `N50T`, `acK40`), values and errors, `delta`, `delta_se`, `t`, `p`, replicate counts, `significant` (as in `compare_peptides.csv`), whether either side used a stand-in control, and `reason`, why a row is not tested (empty when it is) ([Sequences head to head](inputs.md#sequences-head-to-head)) |
| `populations.csv` | per residue and labelling time (the controls take no part): the K=1 and the two K=2 values, whether two populations are kept and, if not, why |
| `regions.csv` | per region and labelling time (the controls take no part): fD over the region's residues |
| `compare_regions.csv` | with regions and a reference: per region and time, whether each sample differs from the reference there: `delta` (the mean of its residues' own differences), `delta_shared` and `delta_shared_se` (the difference and error the test used), `z`, `significant`, `peptide_support`, `region_test_only`, `n_residues` and `coverage` (the region's residues compared), and `delta_crit` (see *Reading the region significance map* below) |
| `cross_group_regions.csv` | in `results_analysis_groups`, with [groups of samples](experiments.md#groups-of-samples) two or more of which have a region of one name: per vial label, group, region and time, the group's sample and reference, the region's residues in that group, its fD and error, and the group's own test against its reference (`delta`, `delta_se`, `significant`) |
| `region_composition.csv` | with regions and a reference: per region, time and `quantity` (`fD`; at K = 2 `populations`, and with a bootstrap at K = 2 `low-D position` and `high-D position`), the region's residues with an amide (`residues`) and how many fall in each class of the residue significance maps (`more_D_over_4x` ... `less_D_over_4x`, `not_tested`, `not_two_in_both`, `not_compared`; for `populations` also `two_in_sample_only`, `two_in_reference_only`, `one_in_both`, and where both keep two the share's classes, or `two_in_both` without a bootstrap at K = 2), and `blocks_significant` (the residue blocks the significant ones lie in; see *Reading the region composition maps* below) |

**Comparisons** (with a `reference`)

| File | Holds |
|---|---|
| `compare_peptides.csv` | per peptide and time: the difference from the reference, its error, t, p, the critical difference (`delta_crit`) and `significant`; `n_reference` and `n`, the replicates on each side (a replicate's charge states count once); `sd_reference` and `sd`, the standard deviation of each side's replicates, and `fit_se_reference` and `fit_se`, each side's error of one replicate from its fits: each side's error is the larger of the two divided by the square root of the replicates ([making your own plots](#making-a-volcano-or-fissure-plot-yourself)); for the population, the `separation` of its two populations, and `reason` says why a peptide was not compared (for example `not separated (reference)`: its two populations are too close to tell apart; `one population (sample)`: that side's set is best described by one population; `no K=2 (sample)`: that side has no two-population description left, for example reviewed to one population), or, for a peptide compared at K = 2 although a side has three populations, says so (`three populations (sample): K = 2 compared`); for the population, `positions` says whether the change was measured on population positions shared by both samples (`shared`) or on each sample's own (`own`; [the statistics page](statistics.md#same-states-different-shares)). A sample with no labelled time point (controls only) is left out of the analysis, with a warning; with groups of samples, `shared_with` as in `species_uptake.csv` (for either side) |
| `compare_residues.csv` | per residue and time: difference, error, z, `significant` (at K=2, only where both samples keep two populations), and whether each side keeps two (`two_reference`, `two`); the values and `delta` are each sample's own, while `z` and `significant` come from the peptides measured in both samples at that time, whose difference and error are `delta_shared` and `delta_shared_se` (see *Reading the residue overlay* below) |
| `compare_population_counts.csv` | per peptide and time: whether each side is best described by one or two populations (`K_reference`, `K`), the evidence (`delta_criterion`: negative favours two), `differs`, and `borderline` (a difference with weak evidence); with the [population test](population-test.md), `p` and `p_reference` (each side's p-value of the population test (set) where they differ), which then decide `borderline` |
| `compare_populations.csv` | per residue and time: the low-D population against the reference's, with the critical difference (`delta_crit`) and `significant` (judged from the peptides measured in both samples, `delta_shared`; empty without a bootstrap at K = 2, see [the statistics page](statistics.md#what-the-bootstrap-adds)). The table keeps the low-D share, as `compare_peptides.csv` does; the figures draw the high-D share (one minus it, so `delta` has the opposite sign there), so that higher is more deuterium. `positions`: `shared` where the difference was judged on population positions shared by both samples (neither position differs there), `own` where each sample kept its own ([the statistics page](statistics.md#same-states-different-shares)) |
| `compare_residues_K2.csv` | with a bootstrap at K = 2 only: per residue, time, and `rank` (1 the low-D population's position, 2 the high-D one), the difference from the reference where both keep two populations, laid out as `compare_residues.csv` |
| `compare_choices.csv` | per residue: whether each side keeps two populations, and whether they agree |

**Runs** (several bundles): `run_settings.csv` (settings that differ between the runs, and
whether they matter) and `run_identity.csv` (species whose position or amide count differs).

**Protection factors** (`protection = true`): `protection.csv` (per peptide, K and rank:
`log10_protection` with its error, bounds, misfit, the direction), `protection_by_time.csv` (the
apparent factor at each time) and, with a reference, `compare_protection.csv`.

**Fragments**

| File | Holds |
|---|---|
| `fragment_uptake.csv` | per fragment spectrum: the mean (K=1, or the K=2 weighted mean where the parent has two populations far apart: `average_K`), its error, amides, condition, parent |
| `fragment_coverage.csv` | per fragment ion (condition, fragment, charge): the time points it could have (`points`) and those with a spectrum kept (`kept`), its `state` (`all`, `enough`: at least 4 kept, `too_few`, `none`, `not_read`), and `left_out_<reason>`: its spectra each reason left out ([fragment coverage](fragment-residues.md)) |
| `fragment_left_out.csv` | the fragment spectra left out of the fragment outputs (not those the review rejected), with the columns of `fragment_uptake.csv` and `reason`: the quality flags of `[analysis.fragments] leave_out_flags` the spectrum carries, or `excluded` |
| `ladder_rates.csv` | (with `[analysis.fragments] fit_rates = true`) per one-residue ladder step: rate and amplitude with errors, `resolved`, `precise`; with `kint`, intrinsic rate and protection |
| `ladder_residues.csv` | (with `[analysis.fragments] fit_rates = true`) per residue and N-/C-terminal ion pair: the combined rate, misfit, `agreement` |
| `closure.csv` | per complementary pair and split: the miss c + z minus the precursor, flagged beyond the tolerance; `reference` says what the precursor was: `MS1` (the parent's MS1 spectrum in the same run) or `M` (its ion in the fragment scans, when the parents were not read) |

### Making a volcano or fissure plot yourself

`compare_peptides.csv` holds every number of each comparison, so you can draw other plots of it
in a spreadsheet or another program. Take the rows whose `comparison` is `K=1 fD`.

- **Volcano plot**: `delta` across, and the p-value `p` up (usually as minus its logarithm).
  The lines are at plus and minus `delta_crit` and at the p-value level `alpha` (0.05 unless
  `[analysis] alpha` says otherwise; `analysis_settings_used.toml` has it). `significant` says
  which peptides pass both.
- **Fissure vent plot** (HDXBoxeR, Janowska et al.): `value_reference` across and `value` up,
  with the line where they are equal and lines `delta_crit` above and below it. To draw each
  peptide as an ellipse that clears the middle line exactly when its p-value is below `alpha`,
  give it the half-widths t × `sd_reference` / √`n_reference` across and t × `sd` / √`n` up,
  where t is Student's t at 1 − `alpha`/2 with Welch's degrees of freedom (in a spreadsheet,
  `T.INV(1 - alpha/2, df)`): with a = `sd_reference`² / `n_reference` and b = `sd`² / `n`, the
  degrees of freedom are df = (a + b)² / (a² / (`n_reference` − 1) + b² / (`n` − 1)).

The errors in the table (`value_reference_se`, `value_se`) are not the replicate spread: each
is the larger of the replicates' spread (`sd`) and the fits' own error (`fit_se`), divided by
the square root of the replicates, so a peptide whose fits are less certain than its replicates
agree carries the larger error. Welch's test uses the replicate spread alone. With one replicate
on a side, `sd` is empty and the error is `fit_se`.

### The HDX data summary for a paper

Masson et al. ([Nat. Methods 16, 595, 2019](https://doi.org/10.1038/s41592-019-0459-y),
Table 1) ask every HDX-MS study to report a short summary of its data. Every analysis writes it
as `summary.csv` (for a spreadsheet) and `summary.md` (a Markdown table to paste into a
manuscript or its supplement): one row per item and one column per sample, the reference first.

Masson's rows come first, in the paper's order. Each cell holds a short value; the item's
name gives its units and a note number, and the notes below the table say once how the values
were made (in `summary.csv` they follow a blank row, `Note 1`, `Note 2`, and so on). *hxex*
fills in what it knows from the analysis:

| Row | What *hxex* writes |
|---|---|
| HDX reaction details | the labelling conditions of `[analysis.labelling]` when you set them; otherwise your text, or "not given" |
| HDX time course | the labelling times kept (the controls are not time points) |
| HDX controls | how many peptides have an undeuterated and a fully deuterated control, and how many were corrected with a stand-in |
| Back-exchange | the mean and interquartile range over the peptide charge states with their own fully deuterated control (stand-ins left out), with the D2O fraction used (`[run.controls] d2o_fraction`) |
| Number of peptides | the peptides with labelled data after the filters, and their charge states |
| Sequence coverage | the share of the protein's amides (no proline, not the protein's first residue) that the peptides cover, with the residue range; without a protein sequence (`[analysis] fasta`) *hxex* takes the protein to end at the last covered residue and counts the residues no peptide covers as amides, and the row says so |
| Average peptide length / redundancy | in residues, and the mean number of peptides covering each covered amide |
| Replicates (biological or technical) | how many replicates each peptide has at each time (charge states of one replicate count once) |
| Repeatability | the median replicate standard deviation, in fD and in deuterons: the same scatter the significance threshold below is made from |
| Significant differences in HDX | the threshold of the comparison with the reference: `delta_crit` in fD, in deuterons over the peptides' amide counts, and the Welch's t-test level `alpha` |

Then *hxex*'s own rows: how the number of populations was chosen, how many peptide sets have
two or more populations, how many spectra the analysis filters left out, how many peptide time
points differ from the reference, and the *hxex* version.

What only you know (the buffer, pH and temperature, the quench, the protease, the LC and the
mass spectrometer, whether replicates are biological or technical) goes in `[analysis.summary]`:

```toml
[analysis.summary]
"HDX reaction details" = "20 mM HEPES, 150 mM NaCl, pD 7.4, 85 % D2O, 20 °C"
Replicates = "technical: separate labelling reactions from one protein preparation"
Protease = "immobilised pepsin, 0 °C"
"LC/MS" = "Waters Synapt G2-Si, 7 min gradient"

[analysis.summary.Quench]             # one text per sample
WT = "4 M urea, 0.5 M TCEP, pH 2.5"
Mut = "4 M urea, 0.5 M TCEP, pH 2.5, 1 min longer"
```

An item named like one of Masson's rows (in any capitals) is added to that row, after what
*hxex* wrote there. Any other item, such as `Protease` above, is listed first. Text with
spaces or a slash in its name needs quotes.

## Figures from `hxex analyse`

[Figures](figures.md) lists every figure `hxex analyse` draws, with its file names, what it
shows, the settings it needs, and the settings that change it.

`[analysis] format` sets the file type (`pdf`, `png`, `svg`).

### Residue-level outputs need one protein

Most of the analysis places a sample's peptides on its protein's residue numbers: redundancy
and resolution, the residue values and their comparisons, the Woods plots, and the
significance maps. That only means something when the sample's peptides come from one protein
and overlap. A set of unrelated peptides measured together (for example a test set of single
peptides, or a digest of many proteins numbered end to end) has no residues to resolve: each
residue would only repeat its one peptide's value.

So by default (`[analysis] residue_level = "auto"`) *hxex* makes these outputs only for a
sample where two of its peptides overlap and its peptides agree on the residue at every number
they share. For any other sample the log says why it has none, and the peptide-level tables
(`species_uptake.csv`, the peptide comparisons, the butterfly plot) are made as usual.
`residue_level = true` makes the residue-level outputs for every sample, and `false` for none.

The coverage maps are drawn for every sample whatever `residue_level` says: they only show
each peptide at its residue numbers and average nothing. A pooled sample has one coverage map
per form instead ([The forms in a pool](inputs.md#the-forms-in-a-pool)).

`[analysis] page_size` sets the largest page, width and height in inches (`[16, 12]`). A figure
that grows with the data goes on over further pages rather than growing past it: a coverage
map's time points wrap into rows and then onto `coverage_WT_2`, `coverage_WT_3`; the
significance and tier maps keep every sample on each page and give each page as many time
points as fit (`residue_significance`, `residue_significance_2`); an overlay with many samples
goes on to `overlay_residues_1min_2`. Each kind fills a page with as many of its own panels as
fit, since they differ in shape. A short time course fits on one page, named as before.

A sample keeps its colour in every figure that colours samples (the residue overlays, the
every-sample residue figure, the region bars, and redundancy and resolution), whichever samples
a figure shows and whichever
sample is the reference: the first sample black, the others in their order (that of
`[analysis] samples`, which also sets the order of every figure's rows and panels; else
alphabetical). `[analysis.colours]` chooses them yourself, one line per
sample (`D109H = "orange"`, or a hex code such as `"#1f77b4"`); a sample you do not name keeps
a default colour that none of yours uses.

**Every sample at once.** `residues_all_<time>` draws every sample's fDavg residue by residue
on one axis, with none of them a reference: each sample in its colour and marker, a line broken
where no peptide measures two residues together, and a light band of ±½ δcrit, half the
smallest difference the peptide comparisons call significant (one value for every pair of
samples, named above the plot): where two samples' bands are apart, they differ by more than
that; where they overlap, by less (without a reference sample there is no δcrit, and the bands
are ±1 standard error). Every time's figure has the same y axis, so they compare at a glance
(a value with an error of 0.25 or more keeps its point on the plot, but its error bar may run
off the top).
fDavg is
the analysis's average deuteration, as on the overlays: the K=1 fit's, or, where a peptide's
spectra have two populations at least 2 D apart, the K=2 population-weighted mean, which the
one-population fit misses, and where they have three or more, the population-weighted mean at
that number (`average_K` in `species_uptake.csv`). It is the figure to
look at first for a run with several samples; the Woods and overlay figures then say which
differences are significant.

**Each form of a pool.** For pooled samples with `pooled_fasta`, `pooled_forms_<class>_<time>`
draws the same thing for each form of the pool: one panel per form, one page per class. A grey
strip along the bottom of a panel, outlined in black, marks the residues the form's own
peptides measure; elsewhere the value is the mixture of the forms that share the peptides. See
[The forms in a pool](inputs.md#the-forms-in-a-pool). With K = 2, each form also has its
population choice, tiers, overlay, and K = 2 map, marked provisional on every page, and
with a reference its Woods plots, butterfly plot, and residue significance map against
the reference's same form.
`head_to_head_<time>` puts the pooled
sequences measured over one range side by side, every sample along the x axis, on the same y
axis ([Sequences head to head](inputs.md#sequences-head-to-head)).

**Reading the Woods plot.** Each panel shows, for every peptide, a bar over the residues it
covers at its difference from the reference (sample minus reference), with its standard error as
a vertical line. A bar is coloured where the difference is significant (red: the sample is
higher; blue: lower): Welch's t-test on the replicate spectra gives p below `alpha`, and the
difference is larger than the critical difference, drawn as the dashed lines. The legend above
the panel names the colours and the dashed lines. On every panel red means more deuterium in
the sample and blue less, which is why the population panel shows the share of the high-D
population: a larger high-D share is more deuterium.

The plot comes in two figures. The first, `woods_<sample>_<time>`, has the average deuteration
(K=1 fD, one population) and, below it, **Two Populations Selected**: a grey bar over each
peptide whose spectra are best described by two populations in one sample but not the other
(`<sample> only` above the line, `<reference> only` below), and the peptides where both have
two (`both`). A bar is outlined, not filled, where the evidence for the difference is weak
(borderline). A change in the number of populations is a finding in itself: one sample has
two states where the other has one.

The second figure, `woods_K2_<sample>_<time>`, compares the two populations: their
populations, then the fD of the low-D population and of the high-D one (the order of the
sections of `residue_significance_K2_<sample>`). It compares only peptides that
have two populations in both samples: elsewhere one sample's second "population" is a small
tail of a single one, and comparing it with the other's second state would compare different
things.

The population panel shows the change in the share of the high-D population (the low-D
share's change with its sign turned round, since the two shares add up to one), and not
directly but multiplied by the peptide's separation: the difference in fD between its two
populations (the mean of the two samples'). The product is the deuterium, as a fraction of the
amides, that moved from one state to the other, so the panel is in the same units as the fD
panels and has one critical difference, the K=1 one. This is the same test as comparing the
change in share with the critical difference divided by the separation: a small change of share
matters in a peptide whose two states are far apart, and little where they are close.
`compare_peptides.csv` keeps the change in the low-D share itself (`delta`, the comparison
`K=2 rank 1 (low D) population`: the opposite sign of the panel's), with the `separation` and
the threshold it was judged by (`delta_crit`, the K=1 critical difference divided by the
separation). Where neither population position differs between the two samples (`positions`
is `shared`), the change is measured on positions shared by both samples, so it is the K = 1
difference divided by the separation, and the panel then shows the K = 1 difference itself,
with the K = 1 verdict (see [the statistics page](statistics.md#same-states-different-shares)).

**Reading the residue overlay.** `overlay_residues_<time>` draws each sample against the
reference residue by residue, each in its colour. The average
deuteration (K=1, fDavg) is small circles on a line with a shaded ±1 standard-error band; the
line joins two residues only where one peptide measures both, so a gap means the peptides do not
connect them. Where a sample has two populations, fDlow is an up triangle and fDhigh a down
triangle, with their error bars; the axis is fD, and the legend names the shapes (fDavg,
fDlow, fDhigh) in grey beside the samples' colours. A residue has two populations for a sample when the peptides
whose spectra are best described by two populations carry at least half of its weight (and the
two values are separated, precise, and on either side of the average). Its fDlow and fDhigh, like
its average, come from every peptide covering it, so the three always describe the same
peptides. Residue values change only where a peptide starts or ends, so the
average runs in steps: the width of a step is the resolution the peptides allow.
`overlay_populations_<time>` is drawn the same way, with the share of the high-D population
(`pop_high`) as down triangles, the legend showing each sample's triangle in its colour (the
high-D share, as on the Woods plot: higher is more deuterium): each sample where it has two populations, whether or not the other
sample has. The by-residue figure can show any of these values (`overlay` in `[analysis]`:
`low`, `high`, `avg`, `pop_low`, `pop_high`).

The values in these figures are each sample's own. Whether a residue's difference is
significant (`significant` in `compare_residues.csv` and `compare_populations.csv`) is judged
differently: from both samples' values rebuilt from only the peptides measured in both samples
at that time. A peptide that only one sample has, because a filter left it out of the other or
because the other never measured it, changes that sample's values alone, so the difference
would partly show which peptides were averaged rather than a change in exchange. The
difference the test used is in `delta_shared` (with `delta_shared_se`); where it is much
smaller than `delta`, the samples' peptides differ there. A residue that only such peptides
cover is not tested (`delta_shared` empty); `hxex analyse` says how many.

A residue's difference also counts as significant only where at least one peptide covering it
shows the difference itself: that peptide is significant in `compare_peptides.csv`, at the same
time, in the same direction (`peptide_support` true). This is a safeguard. The residue test
divides each difference by its error, and if those errors are too small (for example when the
noise model does not suit the data) it calls differences that are not there; the peptide test
uses the replicates instead. The residue test can also add up several overlapping peptides that
each fall just short, so a residue it calls without any single peptide carrying the difference is
kept visible rather than dropped: `residue_test_only` is true, `significant` is false, and the
significance maps draw it grey with dots in the colour of its direction (red for more deuterium
than the reference, blue for less), labelled "significance not confirmed at peptide level". Look at those residues with that in mind: with suitable
error bars some are real small differences that only the combination finds; with error bars that
are too small most are not. In the K = 2 tables the same rule uses the K = 2 peptide comparisons.

**Reading the residue significance map.** `residue_significance` shows, for every sample and
time, which residues differ significantly from the reference, laid out like `population_tiers`:
one row per sample and time, one cell per residue. A significant residue is red where the sample
holds more deuterium than the reference and blue where it holds less, in three shades by the
size of the difference: 1 to 2, 2 to 4, or more than 4 times the threshold (`delta_crit`). The
size is the difference the test judged (`delta_shared`), so the colour and the decision come from
the same comparison. Grey cells were compared and are not significant; grey cells with red or
blue dots passed the residue test, but no significant peptide confirms the difference
(`residue_test_only`, see above: "significance not confirmed at peptide level"), so they are not
counted as significant, and the dots' colour gives the direction; cross-hatched cells could not be tested, because no peptide measured in both samples covers them; white cells were not
compared (a residue not covered in one of the samples, a proline, or the first residue of the
protein). The shades show size, not how sure the test is: the residue errors come from the fits,
and grading by them would give the deepest colours where the errors are most understated.

Thin dark outlines mark the residue blocks: stretches between the ends of the peptides both
samples measured at that time, which the peptides cannot divide (`block_start` and `block_end`
in `compare_residues.csv`; their length is the resolution). Every residue in a block has the
same value, so a block coloured as one tells you only that the difference lies somewhere in it.
A long block means a call that cannot be placed more finely; narrow blocks place it nearly to the
residue. The blocks come from the pair of samples in that row, so they can differ between rows.

A small resistor symbol on a white box marks each border of no information: a place no peptide
carries information across, because no peptide measured in both samples spans the junction
between two residues, or none covers a stretch of residues (the symbol then sits on the first and
last residue of that stretch, or on the one residue). What happens on one side of it says
nothing about the other. A white proline has no symbol when a peptide spans it: the residues on
either side are still measured together. The ends of the protein are not marked. The borders
come from the same peptides as the outlines, so they can differ between rows too.

`residue_significance_K2_<sample>` does the same at K = 2 for one sample against the
reference (a figure per sample: all of them on one page are too much to read), in up to three
sections. The first,
*populations*, shows where only the sample keeps two populations (hatched one way) or only the
reference does (hatched the other way); white means one population in both. Where both keep two,
the cell is grey, or, with a bootstrap at K = 2, coloured when the share of the low-D population
differs significantly: blue where the sample holds more of the low-D population (so less
deuterium overall), red where it holds less. The other two sections, drawn only with a bootstrap
at K = 2, show whether the low-D and the high-D population each sit at a different deuterium
level from the reference's, coloured as above.

**Which peptides decide one or two populations on this map.** Each sample's own results
(`compare_choices.csv`, the `choice_` figures, and `population_tiers`) decide one or two
populations from all of that sample's peptides. This map decides it again for each pair of
samples, from only the peptides both samples measured at that time, the same peptides its test
and its outlines use. The two can disagree when one sample has a peptide the other lacks (one
left out by a filter, or not measured): that extra peptide counts in the sample's own decision
but not on the map.

A yellow triangle in a block's corner marks a block where they disagree. The block's colour or
texture is always the map's decision, from the shared peptides; the triangle says that at
least one sample's own peptides decide differently there. For example:

- **Grey with a triangle:** on the shared peptides both samples have two populations, and their
  shares do not differ significantly. But one sample has an extra peptide there that reads one
  population, so its own result (its `choice_` figure) shows one population, and
  `compare_choices.csv` lists two populations in the other sample only.
- **Hatched with a triangle:** on the shared peptides only one sample has two populations, but
  the own peptides decide otherwise: both, or neither, or the other sample.
- **White with a triangle:** on the shared peptides neither sample has two populations, but an
  extra peptide gives one of them two in its own result.

To see what the own peptides decided at a triangle, look up that residue and time in
`compare_choices.csv` (`two_reference` and `two`) or in each sample's `choice_` figure. A block
with a triangle is one where the answer depends on which peptides you count: treat the
difference in the number of populations there as uncertain.

**Reading the region significance map.** With regions defined (`[[analysis.regions]]`),
`region_significance` shows whether each sample differs from the reference over each region:
one row per sample and time, one column per region, in order of where the regions start. A
region's difference is the mean of its residues' differences on the peptides both samples
measured, and its error the mean of their errors (the residues share peptides, so averaging them
does not make the region more precise than its residues). It is significant when the difference
is large compared with that error and larger than the threshold (`delta_crit`), and when a
significant peptide in the same direction lies at least half inside the region. The colours are
those of the residue map: red for more deuterium than the reference, blue for less, in three
shades by size; grey not significant; grey with red or blue dots where the region test passed
but no significant peptide lying mostly inside the region confirms it (`region_test_only`:
"significance not confirmed at peptide level", the dots' colour giving the direction); cross-hatched where none of the region's residues could be
compared. A region is not called different just because one residue in it is: tried on simulated
data, that rule called about a third of the regions next to a real change different.

An average can hide what happens inside a region: a few strongly different residues in a long
region, or residues that moved in opposite directions. A yellow triangle in a cell's corner marks
a region whose average is not significant although some of its residues are. The region is
still not called different; the triangle tells you to look at what it contains.

**Reading the region composition maps.** `region_composition` shows what each region contains:
one row per sample and time, one column per region, each cell a bar split into the region's
residues by their colour on the residue significance map, in proportion. Red (more deuterium
than the reference, darkest first) is on the left, then red dots (more deuterium, not confirmed
at peptide level), grey (not significant), blue dots, blue (less deuterium, darkest last),
cross-hatching (not tested), and white (not comparable: a residue not covered in one of the
samples). Nothing new is tested: each residue keeps the decision its map shows. A long
region with a thin red slice has a few significantly different residues inside an unchanged
whole. Remember that neighbouring residues often share all their peptides, so they are not
independent: `blocks_significant` in `region_composition.csv` counts the residue blocks the
significant residues lie in. `region_composition_K2_<sample>` does the same at K = 2, in the
sections of `residue_significance_K2`. In *populations*, the textures mark the residues where
only the sample or only the reference keeps two populations, white where both keep one; where
both keep two, the colours of the difference in the low-D population's share (with a bootstrap
at K = 2; without one, grey). The two position sections follow, with a bootstrap at K = 2;
white there means not comparable (not two populations in both).

## The settings used

Two files record every setting that was used, including the ones you left at their usual
values, so you can see later exactly how a result was made (for the methods section of a
paper, say) without keeping the project file in step:

- `run_settings_used.toml`, in the bundle: the settings of `hxex run` (what was read, the
  fit, the bootstrap, the controls, ...). A setting you did not write in `hxex.toml` shows its
  usual value; a step that was switched off shows as, for example, `bootstrap = false`.
- `analysis_settings_used.toml`, in each analysis folder: the settings of `hxex analyse`.
  Beside it is a copy of the run's `run_settings_used.toml` (with an analysis of several runs,
  one per run: `run_settings_used_A.toml`, ...). The analysis folder therefore still says how
  its results were made after `hxex run` has updated or replaced the bundle.

`hxex run` leaves the analysis folders as they were, so for a while they describe the earlier
results. `hxex info results` lists each analysis folder as `up to date` or `made from earlier
results`, and `hxex analyse` warns about the other analysis folders of the same results that
are out of date. Run `hxex analyse` again (with that folder's `--reference`) to bring one up
to date.

Both are ordinary project files: open them in a text editor to read them, or copy one out of
its folder and use it as a project file to repeat the run. *hxex* writes them with the
results and replaces them with the results, and never reads them back; editing them changes
nothing. File paths are written as `record_paths` in `[input]` says: with `record_paths =
"name"`, only file names appear, which is useful when you send results to someone.

## Exporting one series

The window can write one series (a peptide at one charge in one sample, with its time points,
replicates, and controls) in two other forms. Select the series in the **Results** tree and
click **Export data** above its figures (see [The *hxex* window](gui.md#exporting-a-series)):

- **Export for HX-Express** writes the spreadsheet HX-Express reads: one sheet with every time
  point and replicate of the peptide at that charge, an m/z column and an intensity column per
  spectrum, under a label in the first row. It replaces putting that sheet together by hand
  from SpecExport files. The spectra are the raw spectra as read (HX-Express picks its own
  peaks), or, if you choose, the picked sticks *hxex* fitted (each deuterium bin's m/z and
  value). The labels are `undeut` and `TD` for the controls (`undeut2`, `TD2`, and so on for
  their replicates; you can keep only the first of each), and each time in the largest unit
  that keeps it a whole number (`20 h`, `30 min`, `90 sec`, `500 ms`), with the second and
  later replicates of a time marked as HX-Express marks them: `30 min`, `30.01 min`,
  `30.02 min`. Results whose points have no real times (`[input] time_scale =
  "order"`) get each point's own value from your files as that many seconds (a point you
  numbered 2 is written `2 sec`), so every series of the results labels a point the same way;
  the messages list which point became which time. Rejected spectra are left out
  (accept one again to include it). The file is named as *hxex* reads HX-Express files,
  `SAMPLE_START-END-SEQUENCE-zCHARGE-hxex.xlsx`, with the sequence in one-letter form:
  modifications and terminal groups are not in the name, so enter them in HX-Express. The
  last part of the name (after the charge) is free text that HX-Express does not read. *hxex*
  writes `hxex` there for a peptide, and for a fragment ion its ion type and the scans it was
  read in (`c_1_MS2`, `c_1_MS3`, `M_MS2` for the precursor read with the fragments). No two
  series of the results get the same name: where two would, the free text also says what
  tells them apart, the modified form the one-letter sequence leaves out (`hxex_PEPacKTIDE`),
  the fragment list's label or scan conditions (`c_MS2_ETD`), or the parent's residues when one
  fragment ion comes from two parents (`c_1_MS2_parent_12_20`), and the series' number
  (`hxex_id12`) only when nothing else does. A peptide numbered below residue 0 (a sequence
  numbered from a tag) is written all the same (`WT_-3-10-...`; HX-Express does not mind), but
  the window and the messages warn that *hxex* cannot read the peptide back from that name
  by itself, because `-` separates the name's parts: to read such a file into *hxex* again, list
  it with its peptide in [a peptide table](inputs.md#listing-the-files-in-a-table). On a
  peptide's row, the same writes one file for each of its charges.
- **Export plot data** writes CSV files with what the series' figures draw, so you can draw
  them in your own style. Select a time point or a replicate to export only that part.
  The files go into the folder you choose, each named after the series and ending in
  what it holds, for example `WT_0087_0096_EELKVKVLGD_z2_bins.csv` (a time point adds its
  time, `..._z2_30min_bins.csv`, and a replicate its number, `..._30min_rep2_bins.csv`; a
  time such as 1.5 min is written `1p5min`):

  | File ends in | What it holds |
  |---|---|
  | `_bins.csv` | one row per spectrum and deuterium bin: the spectrum (sample, peptide, charge, time, replicate, review status), the number of populations of the fit (`k`; `K` is the one in effect, and `selected` says whether they agree), the bin, its m/z (`mz`, the window's centre) and the edges of its picking window (`mz_low`, `mz_high`: the points of `_raw.csv` between them, same `spectrum_id`, are the ones in the bin's window), the picked value (`picked`), the whole fit (`fit`) with its error band (`fit_band_low`, `fit_band_high`; empty without a bootstrap), the residual (picked minus fit), and each population's curve (`population_1`, `population_2`, ...) with its band |
  | `_raw.csv` | every point of each raw spectrum (left out when the results do not hold the raw spectra) |
  | `_spectra.csv` | these spectra's rows of `spectra.csv`, one row per spectrum: the points of each replicate on the uptake page, and the star (the population-weighted mean) on the populations page |
  | `_components.csv` | these spectra's rows of `components.csv`, one row per spectrum and population: the points of the populations page, the deuterium level across (`mean_corrected`, or `mean` for a series without controls) and the share up (`population`), with their error bars (`mean_corrected_se` or `mean_se`, `population_se`); `rank` numbers the populations from the lowest deuterium level, as `population_1`, `population_2`, ... do in `_bins.csv` |
  | `_components_bootstrap.csv` | one row per spectrum, population, and bootstrap resample: the cloud of pale points the populations page draws behind each population (`mean`, `mean_corrected`, `population`, with `rank` as in `_components.csv` and the resample's number in `resample`). Written when the results kept the resamples: they do by default since 2026-11-13 (`[run.bootstrap] keep_draws`); earlier results have none |
  | `_uptake.csv` | these spectra's rows of `uptake.csv`: the uptake page's values for each time point, the replicates combined |
  | `_about.csv` | the *hxex* version, the run, whether the bins hold peak heights or areas, whether the values are corrected for back-exchange, which fits were written, whether the raw spectra and the bootstrap resamples are included, and the files that belong to this export (`files`) |

  The values are as measured (not scaled to the tallest peak). By default the bins file holds
  each spectrum's fit at the number of populations in effect; choose **every fitted K** to
  have them all.

Both ask for a folder (by default `hxex_exports` beside the results; a folder you type
without its full location, such as `exports`, is counted from the results' folder too, and
the window shows its full location under it) and take an optional
prefix and suffix for the names. For HX-Express the suffix goes at the end of the name
(`...-hxex_SUFFIX.xlsx`) and the prefix before the sample, so *hxex* reads it as part of the
sample's name if the file is read back; neither may hold `-`, which separates the fields of an
HX-Express file name (use `_`). The plot-data files take the prefix at the start of their names
and the suffix after the series' name (`..._z2_SUFFIX_bins.csv`), and any characters a file
name can hold. Where two series of the results have the same label (sample, residues, peptide,
and charge), the plot-data names end in the series' number (`_id12`) to keep them apart.
A name too long for your computer's file system is refused with the reason (shorten the
prefix or suffix). The window shows the names, and how many files it writes, before writing;
it refuses to export when two of the things selected would get the same name. It asks before
replacing files that are already there, naming the files this export writes. A file of an
earlier export with the same name that this export does not write (for example an earlier
`_components_bootstrap.csv`, after the review changed a spectrum's number of populations) is
named in the question as left from the earlier export: *hxex* never deletes it, so check
`_about.csv`'s `files` for which files belong together.

## Sharing results

To send your results to someone, zip the results folder (`results`) in the usual way: on
Windows, right-click it and choose **Send to > Compressed (zipped) folder**; on macOS,
right-click it and choose **Compress**. The person receiving it does not need to unpack it:
every *hxex* command reads the zip as it is, for example `hxex report results.zip --figures`.
Include `results_tables`, `results_figures`, and the analysis folders (`results_analysis_WT`)
as well if they should see
those without running *hxex*.

*hxex* can also write the results as a zip from the start: give the bundle a name ending in
`.zip` (`bundle = "results.zip"` in `[output]`, or `hxex run hxex.toml --bundle results.zip`).
The tables and figures are still written as ordinary folders beside it, named after the whole
file name: `results.zip_tables` and `results.zip_figures` (and `results.1.zip_tables` for an
earlier generation).

A zip cannot be changed in place, so review decisions cannot be saved into one; unpack it
first if you need to.
