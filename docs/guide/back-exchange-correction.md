# Back-exchange correction

Some of the deuterium a protein takes up is lost again before it is measured: during the
quench, the digestion, and the LC. *hxex* corrects for this loss with each series' two
controls. A value at the level of the undeuterated control becomes 0, a value at the level of
the fully deuterated control becomes the number of exchangeable amides, and everything in
between is scaled in proportion.

**When the correction runs.** Without a `[run.controls]` table, the data decide: the correction
runs, with the default settings, when the spectra read hold undeuterated and fully deuterated
controls (the `Non-D` and `Full-D` files of a SpecExport or pooled folder, the control labels of
HX-Express sheets, or `role` in `[[input.runs]]`), and it does not when they do not; the values
then stay in deuterons, as measured. `hxex check` and the log of `hxex run` say which applies
and why, for example:

```text
back-exchange correction: on, automatically: fully deuterated controls found for 52 of 60
peptides (counted per sample); the others take stand-ins. d2o_fraction is the default 0.9: set
[run.controls] d2o_fraction if the labelling buffer's D fraction differs; [run] controls = false
turns the correction off
```

When the correction switched on by itself, check the D₂O fraction of your labelling buffer: the
default is 0.9, and series without a good fully deuterated control of their own use it. To set
it, or any other control setting, switch on the `[run.controls]` table: the correction then
always runs. To turn the correction off whatever the data hold, write `controls = false` under
`[run]`:

```toml
[run]
controls = false
```

Fragment ions are never corrected, whatever the setting (see [Experiment types](experiments.md)).
Where the controls come from, and how to use a time point as one, is in
[Controls and times](controls.md). A results bundle records whether its correction was chosen
automatically: `hxex info` shows it, and so does the bundle's `run_settings_used.toml`.

## How *hxex* judges the controls

The back-exchange correction scales each series between its two controls, so a bad control
distorts every value of its series. *hxex* checks every control before using it. A control
that fails is not used: the series takes a stand-in value instead (see
[The order of the values](#the-order-of-the-values) below) and is marked in the tables
(`control_fallback`, with the reason in the `controls` column of `series.csv`).

**The undeuterated control** is rejected when its mean is above 0.5 deuterons beyond natural
abundance (`m0_max`; flagged `m0_high`). An undeuterated sample holds no deuterium, so a mean
that high means the peaks *hxex* picked are not the peptide's alone: most often another species
of almost the same m/z, a few mass units heavier or at another charge, sits in the picking
windows, and it is usually in the labelled spectra too.

Each undeuterated spectrum is also judged on its own, so a series with a single undeuterated
spectrum is judged too. A spectrum above `m0_max` is flagged `undeut_high`. When the series has
another undeuterated spectrum below `m0_max`, the bad one is left out of the control's mean
before the replicates are compared, so that two bad replicates cannot outvote a good one (the
series is flagged `m0_replicate_left_out`). When every undeuterated spectrum of the series is
above `m0_max`, the control is rejected as described above. The analysis leaves the
undeuterated spectra the controls left out of their mean out of its undeuterated values too
(they are listed in `left_out_spectra.csv`; a spectrum you mark `accepted` stays in). A series
whose undeuterated spectra are all above `m0_max` is handled by `[analysis.filters]
stand_in_controls`, as for any series flagged `m0_high`.

**The fully deuterated control** is judged by its *retention*: the fraction of the label it
still holds when it is measured, (mFD − m0) / number of amides. Retention is always below the
D₂O fraction of the labelling buffer, because some deuterium exchanges back during the quench,
digestion, and LC. How much depends on the workflow, and on the peptide (its sequence and how
long it stays on the column), so there is no single right value: in the B5 tutorial data it runs
from 0.34 to 0.64 with an 85 % D₂O buffer. A fully deuterated control is rejected when:

- its retention is 0 or less, or above the D₂O fraction of the labelling buffer
  (`d2o_fraction`): it cannot be right, since a control cannot hold more deuterium than its
  buffer gave it. If you made your fully deuterated samples at a higher D₂O fraction than the
  labelling, set `retention_max` (under `[run.controls]`) to that fraction; *hxex* warns when
  this check rejects controls;
- it is below the highest time point of its own series (`fd_below_data`): the sample did not
  fully deuterate. A little below is allowed (`time_course_tolerance`, 0.1 D per amide), and
  each time point counts by the median of its replicates, so one bad replicate does not
  decide;
- its retention is far below the run's other controls (`retention_outlier`): more than four
  robust standard deviations below their median (`outlier_sd`). This adapts to your workflow:
  a run with much back-exchange has a low median, and its controls are judged against that.
  The check needs at least ten controls that passed the checks above, since the spread of
  fewer is too rough to judge by (with five, a good control was rejected in about one run in
  eleven); with fewer it is not made, and `hxex run` says so.
- with the quench conditions given (`quench` in `[run.controls]`), its retention misses the
  retention predicted from the peptide's sequence by more than 0.15 per amide
  (`fd_off_model`, `kint_tolerance`). This check replaces the previous one for every peptide
  the prediction covers.

Two more checks only warn, and the control is still used. They are listed in the
`control_notes` column of `series.csv`:

- `fd_disagrees`: the same peptide's fully deuterated controls in the other samples have a
  clearly different retention (by more than 0.1, `sample_tolerance`). In one run they should
  agree closely, since the peptide and the workflow are the same. A control is compared only
  with the accepted controls of the other samples: a rejected one is not in use, so it is
  neither compared nor noted.
- `fd_multimodal` or `m0_multimodal`: most of a control's replicate spectra were fitted best
  with more than one population: the envelope is wider than one population fits, for example
  because the molecules kept different amounts of deuterium. The correction uses the
  control's average, its retention, which can still be right. For a fully deuterated control,
  `series.csv` says whether that retention was checked against the same peptide's controls in
  the other samples: `fd_multimodal (retention agrees)` means it matches theirs and the
  correction is sound; `fd_multimodal (retention differs)` (with `fd_disagrees`) means it does not,
  which can mean an incompletely deuterated sample. With no other sample to compare (a run with
  one sample, say), it is compared with the same peptide's controls at its other charge states:
  `fd_multimodal (retention agrees with its other charge states)`. `fd_multimodal (retention
  unchecked)` means there was nothing to compare it with, or its other charge states disagree,
  so look at its spectra.
- `fd_same_measurement`: the fully deuterated control's spectra are the same measurement as
  another sample's or condition's, because both read the same file (a copy, a link, or one
  scan file listed for both; a pooled project often reads its controls for every state).
  *hxex* recognises this by the spectra themselves, whatever the files are called, and
  `same_measurement_as` in `spectra.csv` names the other spectra. A control is never compared
  with its own copy, so another sample cannot confirm it unless that sample measured its own,
  and wherever the run's controls are pooled (the run's median and outlier limit, the
  theoretical back-exchange fit, another sample's stand-in, the retention map), each
  measurement counts once.
- `data_below_m0`: a time point of the series reads below its undeuterated control. The
  fastest time points are the hardest to measure, so it is the time point that is suspect,
  not the control: look at that time point's spectra. Noted only when the undeuterated control
  is accepted (one rejected as `m0_high` is replaced by 0 D).

The overview figure (`hxex report hxex.toml --figures`, file `overview`) shows the retention of
every measured control with the limits used, and counts the reasons. If you prefer a fixed
lower limit, set it: `retention_min = 0.3` in `[run.controls]` replaces the comparison with the
run.

## The order of the values

The correction needs two values for every series (one peptide at one charge in one sample):
its undeuterated value and its fully deuterated value. For each, *hxex* takes the first of
these that it has. Fragment ions are left out: they are not corrected, and their controls
take no part in the run's median or prediction.

Before a control's replicates are averaged, a replicate is left out when its deuterium is
above the peptide's amide count, or when it lies far from the series' other replicates of
that control (`replicate_outlier`, 6 typical replicate standard deviations, with three or more
replicates). The typical standard deviation comes from the run's replicated time points and
needs at least five of them (a peptide at one time, replicated, counts once); with fewer, only
the amide-count rule applies, and the log says so. `control_notes` then says
`m0_replicate_left_out` or `fd_replicate_left_out`.

**The undeuterated value**

1. The series' own undeuterated control (its replicates averaged), if it is accepted.
2. Otherwise 0, natural abundance (flagged `m0_missing` or `m0_high`). When no series of the
   run has an undeuterated control, the run says so once: `mean_corrected` then assumes no
   undeuterated background.

**The fully deuterated value**

1. The series' own fully deuterated control (its replicates averaged), if it is accepted.
   Each charge state of a peptide keeps its own: the charge states of one peptide do not read
   quite the same deuterium. A higher charge state reads a little less, more so the more
   deuterium the peptide holds and the longer it is (in three datasets, by 0.02, 0.11, and
   0.27 deuterons on average between a peptide's charge states at the same time point, up
   to half a deuteron for long, highly deuterated peptides). The fully deuterated control
   of each charge state reads the same difference, so correcting each charge state with its
   own control cancels most of it (to 0.01 to 0.04 deuterons on average), and the spread of
   the charge states' corrected values is three to eighteen times smaller (in variance) than
   with one value for the whole peptide.
2. The same peptide's accepted fully deuterated controls at its other charge states, in the
   same sample: their mean retention (`fd_other_charge`). It is the closest stand-in, so
   `hxex analyse` keeps such a series whatever `stand_in_controls` says, but it carries the
   small difference between charge states described above. It is checked against the
   series' own time course, as a measured control is: if it would put a time point below
   the control, the series is flagged `fd_below_data` and takes the next value below
   instead. Set `fd_other_charge = false` in `[run.controls]` to skip this step.

   `combine_charges = true` in `[run.controls]` instead gives every charge state of a
   peptide the mean retention of its charge states' accepted controls, its own good one
   too (`fd_charges_combined`; charge states whose retentions differ by more than
   `sample_tolerance` are still combined, with the warning `fd_charges_disagree`). It keeps
   the difference between charge states and, through the correction, scales it up, so it
   is off by default (it was the default before December 2026).
3. The same peptide in the run's other samples (`fd_other_sample`): the mean retention of its
   accepted fully deuterated controls there, each measurement once (samples that read the
   same control file count as one, `fd_same_measurement`). The samples of one run share the peptide and the
   LC, so this is close: in three datasets it predicted a peptide's measured retention to
   within 0.006 to 0.012 (median), against 0.040 to 0.054 for the run's median. It needs the
   same sequence and modification, so a peptide that carries a sample's mutation has no match.
   Set `fd_other_sample = false` in `[run.controls]` to skip this step.
4. A retention map of the overlapping peptides (`fd_map`). *hxex* takes the peptides that
   overlap this one, have an accepted control, and agree with its sequence where they overlap,
   fits a retention to each residue so that every one of those peptides' retention is the mean
   over its amides, and averages the residues of this peptide. It needs the peptides'
   positions in the protein, and at least half of the peptide's amides covered by such
   peptides; otherwise the next step applies. In the same three datasets it predicted a
   peptide that had no control in any sample to within 0.022 to 0.032 (median). Set
   `fd_retention_map = false` to skip it.
5. A value for the whole run, chosen by `fd_fallback`:
   - Without quench conditions (the default, `"median"`): the median retention of the run's
     accepted controls (`fd_median`). When no control is accepted: the D₂O fraction of the
     labelling buffer (`d2o_fraction`), which means no back-exchange correction.
   - With quench conditions (`quench` in `[run.controls]`; the default then is `"kint"`): the
     retention predicted from the peptide's sequence, fitted to the run's accepted controls
     (`fd_kint`). The prediction needs the intrinsic exchange rate of every amide, so a
     peptide with extra exchangeable sites (`Hex` in its modification) takes the median
     retention instead (`fd_median`). So does every series when fewer than 10 controls are
     accepted (`kint_min_series`): with fewer, one bad control can mislead the prediction.
     On the B5 data, from 10 controls on, the prediction beat the median in more than nine
     cases out of ten, even with one bad control among them.
   - `fd_fallback = "d2o"`: the D₂O fraction.

Steps 2 to 5 are stand-ins, so the series is marked `control_fallback`. A value from another
charge state of the same peptide (step 2) is still the peptide's own measurement, so
`hxex analyse` keeps the series (below) and the protection-factor fit treats it as measured
(see [Protection factors](protection-factors.md)).

`hxex analyse` leaves the series with a stand-in out of its tables, figures, and comparisons
(`stand_in_controls = "exclude"` in `[analysis.filters]`, the default), except those that
took the peptide's other charge states (step 2): on a large dataset
they were the series whose corrected values most often went above full deuteration. A sample
with no measured fully deuterated control at all keeps them, since every one of its series
uses one. Set `stand_in_controls = "include"` to keep them everywhere, or
`stand_in_controls = "other_sample"` to keep only those that took the same peptide's control in
another sample of the run (step 3): that stand-in is about as close as the peptide's own charge
states, while the map and the run-wide value are not. The run's own tables
and uptake plots always show every series.

The same setting leaves out a series whose undeuterated control was rejected as too heavy
(`m0_high`), with the reason `stand-in control (undeuterated)` in `left_out_spectra.csv`:
replacing its m0 by 0 fixes the starting point, but the other species is still in its labelled
spectra. On a public Orbitrap digest, these were most of the peptides whose uptake differed from
another program's by several deuterons. Here there is no exception for a sample: if half of a
sample's series or more are left out this way, `hxex analyse` warns, since that usually means a
labelled file was marked as undeuterated. A missing undeuterated control (`m0_missing`) is not
a reason: 0 is then a fair stand-in. A series just over the limit can be a good one (a long
peptide at 0.6 deuterons, say): look at its undeuterated spectra, and to keep it, mark its
spectra `accepted` in the [user review table](project-file.md#the-user-review-table).

A control that shows another species in its spectrum is left out of the correction in
`hxex analyse` (`spectrum_quality_filtering`; see
[Spectrum quality screens](outputs.md#spectrum-quality-screens)). If that leaves a series
without a measured fully deuterated control, it takes a stand-in as above, and is then left
out with the reason `stand-in control (screened)`.

The same control settings in `[analysis.controls]` recompute the values for an analysis of an
existing bundle.

**Changing a control setting after the run.** If you correct a `[run.controls]` setting after
`hxex run`, for example the D₂O fraction, the results keep the controls they were made with
until you run again. `hxex report` says so, and `hxex check` lists the stage `correction and
flags` as out of date, naming the setting. Then run

```bash
hxex run hxex.toml
```

This brings the results up to date: it works the controls out again from the fits already
made, with the new settings, and writes the tables again; no spectrum is fitted again, so it
takes far less than the time of the first run. The D₂O fraction changes the corrected values
only of peptides without a measured fully deuterated control (and the `narrow_component` flag
of the [population test (self)](population-test.md), the test of each spectrum alone: with the
test switched on, `hxex run` makes it again too).

Results made without a correction take one the same way: `hxex run hxex.toml` works the
controls out when the project now asks for them, either with a `[run.controls]` table or, without
one, because the results' spectra hold both kinds of control. This is how results made before
*hxex* chose the correction by itself get it.

Which spectra are controls is decided by `undeut_at`, `fulldeut_at`, `undeut_marked`, and
`fulldeut_marked` (a control is fitted at one population, and the population test groups the
spectra by it). `hxex run` applies a change of these too, and so does `[run] controls = false`;
its first lines (and `hxex check`) say which stages it does again.

## Deamidated fully deuterated controls

Many protocols make the fully deuterated control by heating the protein with a denaturant
(urea or guanidine) near neutral pH. Heat at that pH also *deamidates* asparagine (Asn, N):
the Asn turns into aspartate (Asp, D), and the peptide becomes 0.984 Da heavier. That is almost
exactly one deuteron (1.006 Da), so the deamidated molecules land one bin up in the envelope,
and the control reads as if it held more deuterium than it does. Its retention is then too
high, and every corrected value of that peptide too low. The undeuterated control and the
labelled samples are not heated, so they are not affected.

The fastest site by far is an Asn followed by glycine (Asn-Gly, NG): unfolded, it deamidates
about ten times faster than an Asn followed by serine or histidine, and faster still than the
other pairs. Heating that turns half of an Asn-Gly site would change Asn-Ser or Asn-His by
around a tenth and the others by a few percent, so *hxex* looks at Asn-Gly only. Heat and pH
matter far more than the denaturant: the reaction is slowest around pH 3 to 5, and phosphate
buffer speeds it up. Heating at low pH, or for a shorter time, avoids most of it.

*hxex* can measure it from the mass. Turn it on in the project file:

```toml
[run.controls]
deamidation = true
```

The deamidated molecule is 0.022 Da lighter than a deuterated one, so the peaks of a deamidated
control sit a few ppm lower in m/z than the undeuterated control's. For each sample, *hxex*
compares that difference in the peptides holding an Asn-Gly site with the same difference in
the sample's other peptides, and turns it into the deamidated share: the fraction of the
molecules that were deamidated. When the share is at least 0.25 (`deamidation_min_share`),
every fully deuterated control of the sample's Asn-Gly peptides is lowered by that share before
it is checked and used. The control is still the series' own measurement, so the series is not
marked as a stand-in; `control_notes` in `series.csv` says `fd_deamidated`, and the
`deamidated_share` column gives the sample's share. The log names the share of every sample it
assessed.

On two datasets of one protein whose fully deuterated controls were heated at 90 °C in a pH 7.5
phosphate buffer, the share was 0.33 to 0.57 per sample, the same in every peptide holding its
Asn-Gly site, and close to 0 in every other peptide. Datasets whose controls were made
otherwise read close to 0 throughout.

Limits:

- It needs the peaks' positions, so it works on spectra *hxex* picks itself. A table of peaks
  picked by another program has no positions to compare, and the samples are then not
  assessed.
- A sample needs at least two Asn-Gly series and two other series with both controls.
- A peptide that ends in an Asn counts when another peptide of the same sample shows that the
  next residue in the protein is a glycine.
- The setting is off by default. Turn it on when your fully deuterated controls were heated,
  and look at the shares in the log: a share near 0 means nothing was changed.
