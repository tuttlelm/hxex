# The noise model

Every fit needs to know how much of a spectrum is noise: a spectrum that departs from a
one-population envelope by more than its noise is fitted with two or three populations, and the
error bars of every value grow with the noise. This page describes the two noise models *hxex*
offers, where the default measures its noise, how the population test allows for the ways real
envelopes depart from the model, what the run could and could not measure, and how to switch
back to the older model.

## The two models

- **Noise per bin, measured from your data (the default).** Each bin gets its own noise: the
  **counting noise**, which grows with the bin's intensity and with the ion's charge, and a
  **proportional** part that grows with the intensity itself. For spectra *hxex* sums from
  scans (mzML and Thermo raw files) it measures the noise curve of every scan file from that
  file's own scans (see [Where the counting noise comes from](#where-the-counting-noise-comes-from));
  for pre-summed formats (SpecExport, HX-Express, pooled folders) it measures one counting
  scale for the whole run from the undeuterated controls (`b1`) and the proportional part from
  the same controls' residuals. Either way it needs no information about the instrument.
  Nothing else enters the fit's weights: what a real envelope does beyond its noise (a
  flattened top, a tilt, a skew, which repeat from one replicate to the next) is not noise,
  and *hxex* allows for it where it belongs, in the [population test's](population-test.md)
  judgement of how many populations a spectrum holds (see [The shape misfit](#the-shape-misfit-and-the-population-test)).
- **One noise level per spectrum (the older default).** Every bin of a spectrum gets the same
  noise, 3 % of the tallest peak of its series' undeuterated control (`[run.fit.noise]
  percent`). This is what *hxex* used until 31 October 2026, and what pyHXExpress uses. It is
  simple, but the level was never measured: it gives weak bins far more noise than they have,
  and bright bins of a strong spectrum less.

With the per-bin model the error bars say what the noise says. Checked against the two halves
of each spectrum's scans, which share everything but the noise, the error bars of the fitted
deuterium levels are right (0.8 to 1.3 times the halves' scatter) from a tallest peak of about
40,000 up on two Q-TOF datasets and an Orbitrap dataset, and so are the error bars of the
positions and shares of two populations. (Until 7 December 2026 the weights also held an
allowance for model error, 9 % of the fitted intensity; it made the error bars two to five times
too large by the halves, and let a fit of one population grow past the spectrum when the spectrum
held two. Results made before are fitted again by the next `hxex run`, since other fitting code
made them.) Between separately prepared replicates the deuterium levels still scatter more than
the error bars say, because the replicates differ in their labelling time as well: that scatter
belongs to the replicate comparisons ([Statistics](statistics.md)), not to the error bars.

**Comparing samples.** Because the per-bin model fits the replicates of a sample more
consistently, the scatter between replicates is smaller, and so is the smallest difference that
counts (`delta_crit`, [Statistics](statistics.md)). More differences between samples are then
found: on the tutorial data and on a larger Q-TOF dataset, about 20 % and 70 % more residues
differed from the reference. A check that compares two replicates of a sample with its other two,
where every difference found is false, found false differences in about 1 % of peptides and
residues with either model, so the extra differences are real gains in sensitivity, not noise.

## Where the counting noise comes from

**Scan files (mzML, Thermo raw).** When *hxex* sums a spectrum from several scans it also sums
the odd scans and the even scans separately. The two halves see the same peptide, the same
co-eluting species, and the same elution; only their noise differs. From the halves of every
spectrum of a scan file, labelled, undeuterated, and fully deuterated alike, *hxex* fits that
file's own noise curve: a floor, a counting term that grows with the intensity and the charge,
and a proportional term (`a2 + z b1 I + c2 I^2`). Every spectrum of the file is then fitted with
its file's curve. The curve needs no replicate injection and no control: a labelled file that has
no control of its own still gets its own curve, and a file that was recorded with other settings
shows it. On two Q-TOF datasets the halves give the same counting scale as the undeuterated
controls' residuals and as replicate injections; on an Orbitrap dataset the controls' residuals
had read the counting scale fifteen times too large (the instrument's per-scan cut was read as
noise), and the halves give the scale the replicate injections give, with error bars that match
the scatter between replicates.

- **Kinetics runs** (`[input.scans] group = "each"`, every scan its own spectrum) have nothing
  to halve: their curve comes from each scan against its two neighbours (the second difference
  of consecutive scans of one target, which removes the exchange between them), from
  `usable_from` on.
- **Reduced profile files** (Orbitrap scans stored with their weakest peaks deleted,
  [Inputs](inputs.md)) hide the floor of the curve, so their floor is the noise the instrument
  recorded for the scans, summed over the spectrum's scans, where that is larger than the
  fitted one.
- **A file with too few spectra** for a curve (fewer than about sixty bins with signal in both
  halves, or no counting term found) is named in the log and in `hxex info`, and its spectra
  take the run's median curve.
- The review does not change these curves: a rejected spectrum's halves still differ by its
  noise alone, and the robust fit absorbs the odd spectrum. So rejecting a spectrum, or editing
  one elution window, changes one file's curve by at most one spectrum among its hundreds, and
  the fits of the other spectra are kept ([Running again](outputs.md#running-again)).

**Pre-summed formats.** SpecExport, HX-Express, and pooled folders hold spectra already summed,
so the halves are not available. There *hxex* measures one counting scale for the run (`b1`)
from the undeuterated controls' residuals, as described under [What `hxex info`
shows](#what-hxex-info-shows), and the proportional term `c` from the same controls' residual
beyond counting in their bright bins (the groups of bins whose fit is 40,000 or more, where the
fit on noise no longer adds to the residual). On a dataset recorded in both formats the
controls gave 3.2 % where the scan halves of the same injections gave 3.6 %; on a dataset at
the counting level they gave 0. A run whose controls have no group of bins that bright cannot
measure the term and runs with `c = 0`, which `hxex info` names (see [What the run could and
could not measure](#what-the-run-could-and-could-not-measure)). A project that mixes both kinds
of input gets a curve per scan file and the controls' scale for the rest.

**How the fit uses the curve.** The fit weighs every bin by the curve at the fit's own
prediction (a bin the fit misses then costs what the bin holds, not what the fit would like to
put there), held fixed while each step of the fit is made and renewed from the new prediction
at the next: the usual iteratively reweighted fit for noise that grows with the signal. The
proportional term is anchored at the measured intensity, so that a prediction cannot buy itself
more noise. The loss is the weighted sum of squares, so fits of one, two, and three populations
compare on the same footing.

`hxex check` says which route each project will take, and `hxex info` shows the curves:

```text
noise     per bin, a2 + z x b1 x I + c2 x I^2 at the fit, one curve per scan file (45 files: 45
          from the odd and even halves of each spectrum's scans); b1 median 783 +- 21 (447 to
          1.1e+03), a median 2.9e+04 (...; 45 from the recorded scan noise), c median 0.2 %
          (0 to 0.4 %)
```

The files of one run differ by 10 to 20 % in their counting scale. A file whose own differs
from the run's median by more than three standard errors and by more than 10 % is named with a
warning (`differs`): it may come from another instrument or setting, or be worth a look.

## The shape misfit and the population test

A real envelope of one population is not quite a binomial: above a certain brightness the
detector flattens its top, and a tilt or a skew appears that repeats from one replicate to the
next. With the noise measured as above, such a departure would read as a second population if
nothing allowed for it. *hxex* measures it from the run's own controls and gives it to the
[population test](population-test.md), which judges a spectrum's departure from one population
against spectra made from its one-population fit with the noise *and* that misfit:

- Every usable undeuterated and fully deuterated control (the ones every spectrum quality
  screen passes, that the review does not reject, that sit on their own m/z and their own
  peaks) is fitted once with one population. What its spectrum does beyond that fit is written
  as three smooth shapes along the envelope (a tilt, a flattened top or width, and a skew),
  each with its size, plus whatever is left bin by bin.
- The controls are pooled by **brightness** (their tallest bin, in bands a factor of three
  wide from the dimmest control up, widened where needed so that each holds at least twenty
  controls): per band *hxex* records the typical shape, how much it varies from spectrum
  to spectrum beyond the noise, how much of that variation an ion's replicates have in
  common (the **shared share**), and the size of the bin-by-bin leftover. A control's
  one-population fit, and the smooth shapes drawn through what it leaves, each take up part of
  a bin-by-bin leftover, so the leftover is sized as it was before those fits took their part
  (its size read from what remains would come out about half too small, or as nothing).
- The test then draws each spectrum's twenty one-population copies with the misfit of its
  band, so that a flattened top of the size the run's controls show is not taken for a second
  population, while a departure larger than that still is. The replicates of one ion draw
  the misfit together by the shared share, so that the test of a whole peptide and time (the
  population test (set)) does not count the same departure four times over.

On two Q-TOF datasets the controls' misfit grows from nothing in dim spectra to about 6 % of
the envelope in the brightest, mostly a flattened top, and an ion's replicates share nearly all
of it; on data whose saturation was corrected it stays at 0 to 1.4 %; on an Orbitrap dataset it
is bin-to-bin rather than a shape, which the leftover part carries. With it, control sets read
two populations as rarely as before (about 1 % after the 0.5 D rule), and single fully
deuterated spectra 1.5 to 2 times more often on the Q-TOF datasets than under the old
allowance, at the gain of error bars that are right. In simulation the test loses no power
against a smooth misfit, and some against a bin-by-bin misfit shared by replicates (a real
second population 2 D away is found in about half of such sets instead of three fifths): that
is the price of not pretending such a misfit is noise.

`hxex info` shows the misfit by band (`shape misfit`): each band's brightness range, number
of controls, the size of each component, the bin-by-bin leftover, and the shared share.

The shape misfit is measured only when the population test simulates its spectra (`null =
"simulated"`, the default), since that is its only use. Without the population test, or with
its chi-square reference (`null = "chi_square"`, as in the `quick` preset), `hxex run` skips
it and `hxex info` says `shape misfit  not measured: not needed (population test is off)` or
`(population test is using the chi-square reference)`; the fits are the same either way.
Turning the simulated test on later measures it on the next `hxex run`, which keeps the fits.
So does a new version of *hxex* that changes only how the misfit is measured: the next
`hxex run` measures it again, keeps the fits, and makes the population test again if the
misfit moved.

## What `hxex info` shows

For pre-summed formats `hxex info` shows what was measured from the controls, for example:

```text
noise     per bin, z x b1 x I + (3.2 % of I)^2 at the fit, with b1 = 8.16 +- 0.49 (from 2683
          undeuterated controls of 1172 series, controls with tops of 400,000 or more left
          out) and c = 3.2 % +- 0.3 from 7 groups of bright control bins; b1 by sample: A 9.32
          +- 1.7, B 8.93 +- 3.3, C 7.75 +- 1.1, D 8.02 +- 5.8, E 7.92 +- 2.4
shape misfit  from 1912 controls, the null's misfit by the tallest bin (sd of each component):
          0-4,100: 319 controls, tilt 0.0 %, top 3.9 %, skew 2.9 %, shared 1.00; ...;
          150,000-up: 318 controls, tilt 1.2 %, top 4.3 %, skew 2.7 %, per bin 5.2 %, shared 0.89
```

Which controls are used: the undeuterated controls that every spectrum quality screen passes
(at the `loose` level, [Outputs](outputs.md)), and only those below the brightness where the
run's controls stop matching their natural isotope envelope (detector compression or a similar
distortion; *hxex* finds this brightness from the controls themselves and reports it). At least
five series need such controls; with fewer, *hxex* says so and uses one noise level per spectrum
instead.

An undeuterated control you reject in the review (`review_status = rejected` in your review
table, or a `[[review.exclude]]` rule) is left out of the noise too, and of that brightness:
a rejected control is often another species, whose misfit would read as noise. `hxex info`
counts the controls left out this way. Rejecting a control after the run makes the noise out of
date (`hxex check` says so), and the next `hxex run` measures it again. One control changes
`b1` very little, so the fits are usually kept (see [Running again](outputs.md#running-again)).

**Controls shared by samples.** When several samples read the same undeuterated control file (a
pooled project often does, and so may a copy or a link), *hxex* recognises the copies by their
content and counts each measurement once: in `b1` and its error, in the brightness where the
controls stop matching their natural isotope envelope, and in the counts `hxex info` shows. Each
sample's own `b1` still uses every control read for that sample. Counted five times over, one
file made the error of `b1` look about half its real size, and a handful of bright controls
could set that brightness on their own.

**Samples measured differently.** *hxex* also measures `b1` from each sample's controls alone.
When a sample's own value differs from the run's by more than three standard errors, `hxex run`
warns: its spectra may come from another instrument or another setting, and a run that mixes
them gets one counting scale that suits neither. On the datasets tried so far every sample
agreed with its run. A sample whose own controls are too few to measure it (fewer than five
series), or whose controls show no counting noise of their own, is listed as `not measured`;
its spectra are fitted with the run's value like every other sample's.

## What the run could and could not measure

Everything above is measured from the run's own data, so each part can be missing, thin, or
contradicted by the run. `hxex info` shows one line, `noise checks`, with a sentence for each
part that stood in or looks off (nothing is changed by it; it says how to read the results),
and the Run tab of the window shows the same sentences on the noise mark. The six checks:

- **The brightness bands of the shape misfit.** A band with fewer than twenty controls cannot
  tell the smooth shapes from the noise: the test's copies there carry an independent bin-by-bin
  misfit of the measured size instead. A band with fewer than five takes the nearest measured
  band's. A run with no usable control measures no misfit at all, and the test's copies carry
  the noise alone: a departure from one population is then judged against noise only, which
  is stricter than the data may warrant.
- **The shared share.** It needs five control ions with replicates in a band; with fewer,
  every copy of a set's spectra draws the misfit shared, the cautious side.
- **The proportional noise term.** Measured per scan file from the halves, or from the
  controls' leftover for a pre-summed format; `proportional noise not measurable` means the
  run has neither, and runs with the floor and counting terms alone (the error bars of its
  bright spectra may then be too small).
- **Scan files without a curve of their own**, which take the run's median.
- **A shape or bin-by-bin.** When the controls' residuals alternate from bin to bin more than
  the smooth shapes would (as on an Orbitrap dataset), the line says the leftover part of the
  copies carries the misfit.
- **The control sets.** After the population test (set) has judged every peptide and time, the
  share of undeuterated and fully deuterated control sets reading two populations is counted
  (1 to 2 % expected). Above 5 % the misfit the test allows for was measured from controls
  that may carry another species or a real second form, so the test may be less strict than it
  should be: look at those control sets (`species_uptake.csv`, the `undeut` and `fulldeut` rows
  with `set_test_K` 2) and reject the ones on another species. With the chi-square reference
  there is no measured misfit: the line then says that departures from one population are
  judged against noise alone, which reads more control sets at two.

The two states that read like warnings, `proportional_noise_fallback` and
`controls_two_raised`, are listed in [the flags dictionary](flags.md) and repeated by
`hxex analyse` and the window's Analysis page, since they change how the comparisons'
p-values and errors should be read.

## What the model does not cover yet

The noise model is judged by checks that do not depend on how many populations a fit chose:
whether the error bars match the difference between a spectrum's two halves of scans, how
often control sets read two populations, and whether a misfit planted in simulated controls is
measured back at its true size. It passes them on the datasets tried so far. Three things it
does not cover, and how to read results where they matter:

- **A tilt or a widening of the whole envelope.** A one-population fit takes up nearly all
  of a tilt or a change in width, so the run cannot tell how large they were before the fit,
  and the test's copies end up with almost none of them. A peptide whose controls are tilted
  or widened more than usual can therefore read two populations where it has one. When the
  same peptide's undeuterated or fully deuterated controls also read two, suspect this first. Drawing
  that width in the test's copies was tried: it removed some false second populations but hid
  more real ones, so it is not done.
- **Waters runs read partly attenuated.** On some Waters instruments the brightest peaks are
  read through an attenuated channel and the rest are not. A spectrum whose tallest peaks were
  attenuated and whose other peaks were not reads two populations more often than one read
  entirely one way or the other; whether those second populations are real is not known yet.
  Give a second population found only in the brightest replicates of such a run less weight
  than one found in every replicate.
- **Peaks of another ion.** Controls that sit on another ion's peaks raise the share of
  control sets at two (the `controls_two_raised` check above). That is not noise: the
  identity checks (`other_ion`, `off_mz`) are the place to look.

## Switching back to one level per spectrum

In the project file:

```toml
[run.fit.noise]
estimate = false
```

This is also needed with `model = "poisson"`, which has no per-bin form. Results made before 31
October 2026 were fitted with one level per spectrum, results from scan files made before 24
November 2026 with the controls' counting scale, and results made before 7 December 2026 with
the model-error allowance in the weights; `hxex info` says which noise a run used. Run them
again (`hxex run`, which fits every spectrum again here, since other fitting code made them; add
`--keep-previous` to keep the earlier results beside them) to use the current model, and
compare only runs made with the same noise model. A project file that still sets
`[run.fit.noise] model_error` is read with a warning and without it; delete the line.
