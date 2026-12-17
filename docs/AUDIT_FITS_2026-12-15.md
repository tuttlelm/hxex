# Audit of 2026-12-15: the fitting and the statistics, for publication

A read-only audit of what hxex computes on the MS1 peptide route, as of commit 8fc9f67, asked
with a methods paper in mind. For every reported number (a spectrum's number of populations and
their positions and shares, peptide uptake and fD, comparisons between samples, residue-level
values, tiers and significance) the audit asks: what model and estimator produce it, as the code
does it; what it assumes; what evidence shows it behaves as claimed, and whether that evidence
could be cited (published data, or a simulation on the built code) or is private or from
prototype code; where the code differs from the stated method or the method is wrong; and which
limitations a paper must state. Fragment ladders and rates, the window, the file readers and
speed are out of scope. Nothing in `src/`, `tests/` or the guide was changed.

Six reviewers worked independently on a pinned export of the commit: S1 the model and its
estimation, S2 the choice of the number of populations, S3 the error bars, S4 the comparisons and
the residue level, S5 the evidence behind every statistical claim of the guide and the
reproducibility of results, and S6 a referee who read only `docs/guide/statistics.md`,
`noise-model.md`, `population-test.md`, `docs/ANALYSIS.md` and the accepted written justification
of the noise model, and no code. Every finding marked CONFIRMED has a script that shows it on
this commit or a derivation given in full; PLAUSIBLE items say what would confirm them. Every
High item and every confirmed ERROR was then given, as a claim with its location and nothing
else, to one of three fresh reviewers to reproduce or refute; their verdicts stand under the
findings. The reviewers' scripts, logs and the shared results are kept privately (notes at the
end of this section).

**What the real-data numbers were measured on.** Unless a finding says otherwise, "the tutorial
data" below means the published tutorial dataset as its users get it: the pre-summed export,
fitted once with the pinned code for this audit (three populations at most, the simulated
population test with 20 simulations at every step, a bootstrap of 20 at one and two populations,
3,874 spectra, 3,148 / 707 / 19 selected at one / two / three). Those spectra carry the detector
compression of their acquisition at bright tops (HISTORY 459, 460); none of the audit's runs
used the saturation-corrected scan files. Findings about the code and the mathematics do not
depend on this. Rates measured on the tutorial's real spectra do, the bright ones most: the step
of the shape library near a tallest bin of 729,000 (S2-2), the control spectra below p 0.01
(S2-1, S5-1), the proportional noise term and the distortion onset, and the size of the misfit
above the step (S3-4, S5-9). They are to be read as "on the uncorrected export" until repeated
on corrected data. The raw scan files of the tutorial's runs count as published with the
dataset's paper (owner, 2026-12-15: data behind a publication are available on request), so
results on them, corrected or not, can be cited like the export's; the evidence reviewer's
statements that they are not available (S5-5, and the end of its validation design) are
superseded by this. Rates quoted from the private datasets are guidance only and are marked so.

**Settled choices.** The counting-only quasi-likelihood weights, the shape misfit in the
population test's null and its sharing within an ion, calibration never on labelled tube
replicates, the minimum population and peak size, the 0.5 D rule of the set test, charge states
kept apart for the correction, the two-population average for far-apart populations and the
shared positions were taken as decided (HISTORY 210-211, 281, 457, 460-461, 469, 475, 480).
Reviewers were asked not to re-argue them, to report where the code does not do what the
accepted text says, and to say where a settled choice needs a stated limitation or a citable
validation. Findings that touch a settled choice do so on one of the agreed grounds: a check that
does not depend on the number of populations chosen (controls, simulation with known truth), or
a difference between the code and the accepted text.

Severity: High = a reported number, error bar or test is wrong or cannot be defended as stated;
Medium = it holds only under an untested but testable assumption, or its evidence is private or
from prototype code; Low = wording and documentation. Categories: ERROR (the code differs from
the stated method, or the method is wrong), UNSUPPORTED (a claim or assumption without adequate
evidence), LIMITATION (defensible, but a paper must state it), GAP (validation needed for
publication), CHECKED-CORRECT.

## Counts

| Scope | High | Medium | Low | Checked correct |
|---|---|---|---|---|
| Model and estimation (S1) | 1 | 10 | 2 | 12 |
| Choosing the number of populations (S2) | 3 | 8 | 5 | 12 |
| Uncertainty (error bars) (S3) | 1 | 10 | 3 | 13 |
| Comparisons and residue-level inference (S4) | 2 | 10 | 1 | 14 |
| Evidence and reproducibility (S5) | 3 | 8 | 5 | 14 |
| Total | 10 | 46 | 16 | |

The referee (S6) wrote 44 questions: 8 fatal if unanswered, 24 major, 12 minor (Part 2).
Second checks: 17 claims covering the 10 High items and the confirmed errors; 13 reproduced,
4 reproduced in part with corrections (S4-1, S5-3, S2-4, and one sub-claim of S1-1), none
refuted outright.

## The High items at a glance

1. **S1-1. The fit is not the iteratively reweighted solution the accepted text describes.**
   Steps of the polish and the best of the restarts are accepted on the weighted sum of squares
   with the variances renewed at the candidate, so a stored fit is a point where that rule
   stalls: neither a root of the quasi-likelihood equations nor a minimum of that sum. Where the
   model fits, the two agree; where it does not, they part: continuing with weights held moves
   132 of 3,874 tutorial one-population means by more than 0.05 D (18 of them fully deuterated
   controls). Reproduced (the 132 exactly); the second check adds that on model-consistent
   simulated data about 2.5 % still differ by more than 0.01 D, and that the largest moves are
   probably jumps to another root.
2. **S3-1. The controls' uncertainty is averaged away in `fD_se`.** The undeuterated and fully
   deuterated levels are one pair of values per series; their error is put into each spectrum's
   error and then divided by the square root of the number of replicates, dropped where the
   replicate scatter is the larger term, and lost without a bootstrap. On the tutorial data the
   reported error of a corrected peptide value is too small by a median factor of 1.29 (90th
   percentile 1.8), and the comparisons between samples hold no control uncertainty at all.
   Reproduced. With it, S3-2 and S3-3: the controls' own errors rest on one to three values and
   never use the bootstrap, and a single replicate or a run-level stand-in counts as exact.
3. **S2-1 and S5-1 (found independently). The population test's p-value is not calibrated on
   real one-population spectra.** On the tutorial controls 21 % (undeuterated) and 30 % (fully
   deuterated) of spectra, and 24 % and 31 % of tested control sets, have p below 0.01. The
   decided rate is about 1 % because the minimum size, the 0.5 D rule and the hold-out above
   full deuteration carry it; those thresholds were chosen on the control sets of the same
   datasets. A cause measured without reference to any fit of two: in bins the peptide does not
   reach, control spectra hold signal beyond 3 noise sd in 10 to 20 % of bins (expected 0.3 %).
   Reproduced. The guide's "once in a hundred" describes the composite decision on these
   controls, not the p-value, and not a dataset outside those used to set the rules.
4. **S2-3 and S5-2. Twenty simulations and a fitted gamma tail.** With moments from many draws
   the gamma form is adequate near 0.01. With 20, the test rejects 2.2 to 2.7 % of spectra and
   about 3 % of sets drawn from its own null at a nominal 1 %; a second seed on identical fits
   moves p across 0.01 for about 5 % of spectra and 4 % of sets and changes the decided number
   for 2.5 to 2.9 % of spectra and 1.3 to 1.9 % of sets; p-values below 1e-6 move by a median of
   eight decades, so printed values such as 1e-21 are not resolved. The accepted text cites the
   size property of the rank-based bootstrap test, which a moment-matched tail does not have.
   Reproduced.
5. **S2-2. The shape misfit is a step function of brightness.** On the (uncorrected) tutorial
   data the five bands below a tallest bin of 729,000 have no random misfit and the two above
   have 5 to 11 % per bin; across that edge control spectra decided at two go from 23 % to 0 %
   and labelled spectra from 45 % to 8 %, and the rate among controls climbs inside the band
   below the edge (1, 2, 8, 23 %). Reproduced. See the note above on what was measured.
6. **S5-3. The number of populations depends on what else is in the project.** The same 637
   tutorial spectra fitted inside a 29-series project change their own decision in 16 % of cases
   and their set's in 14 to 18 %, because the peak width used for areas, the proportional noise
   term, the distortion onset and the shape bands are measured from the run's controls (the
   tutorial's counting scale itself is 30.8 +- 18.3). Reproduced in size; the second check found
   the picked values differ too (not only the noise terms), that the guide page discloses part
   of this and contradicts itself, and that the fallback to one noise level is logged as a
   warning, not silently.
7. **S4-1. Residue and region errors assume independent peptides.** Replicates share tube
   effects (correlation of replicate deviations between peptides +0.3 to +0.4 within a sample
   and time on the tutorial data, depending on the estimator), so in a comparison where nothing
   differs the residue z alone exceeds 1.96 for 16 % of residue-times. The final `significant`
   column stays near 1 % because the size threshold and the peptide gate carry it, and its false
   entries come in clusters. Reproduced (split-half numbers exactly).
8. **S4-2. The tiers' "strength" is not a calibrated probability.** It is below 0.01 for a
   third of undeuterated and half of fully deuterated control residues of the tutorial, which
   therefore read "undecided"; the tier "two" holds on controls (0 of 925 rows) through the
   agreement criterion alone. Reproduced. It follows from item 3.

Not counted High by its reviewer but of the same weight for anything reported about two
populations: **S1-2** (a population's reported position `n p` is not the centre of the fitted
component when `p` is high and `n` not an integer: about 6 % of the high populations of tutorial
spectra at two are off by more than 0.05 D, up to 0.95 D; reproduced), **S1-5 and S3-7** (below
about 3 to 4 D apart the positions and shares of two populations are weakly determined and
biased, while their average is not), and **S1-4** (another optimiser seed moves a position by
more than 0.05 D in 6 to 8 % of spectra at two, at equal loss).

Found after the reviews, when the Orbitrap digest was run on the pinned code (the addendum below;
not in the counts above): **O-1. A second run of reduced profile data fits without the per-scan
cut.** A run that takes the stored picking loses each spectrum's per-scan record, so every
spectrum is fitted again without the cut while the stage lines say the fits are kept.

## Cross-cutting themes (the audit's reading)

**1. What the decision "two populations" rests on.** As built, it is a composite: a p-value
against simulated one-population spectra, then a minimum size and separation of the added
population. The p-value alone rejects a fifth to a third of real controls (item 3), is known only
to a factor of about five near 0.01 from 20 draws (item 4), and depends on a misfit allowance
that changes in steps (item 5) and on run-level terms with wide errors (item 6). The size rules
then bring control sets to about 1 %, on the datasets they were tuned on; on the one dataset not
used for tuning (the Orbitrap digest, MSV000094510) control sets read two in roughly 9 to 13 %
(HISTORY 463, 478; attributed there to other species). The set test adds replicates and charge
states as independent beyond the shared misfit, while what makes a real control significant is
reproducible across both (S2-5). None of this says the decisions are wrong; it says that the
error rate a paper may state is "control sets at two, per run, with denominators" (S5-10: 28 %
of the tutorial's fully deuterated control sets are not tested), not "p < 0.01", and that it
needs one validation on data that set no threshold (S2-6). The referee's first four questions
are these.

**2. The estimator as stated and as built.** Three places where the code and the accepted text
part: the acceptance rule (S1-1); the variance floor of 0.5 % of the tallest bin and the
three-bin smoothing, which are in the guide but not in the accepted justification, while the
floor sets the variance of half of each spectrum's bins and carries most of the loss of dim
spectra (S1-3); and the tail of the test (S2-3). In the other direction the audit confirms what
the text claims: no bias of position or amplitude from the anchored proportional term (S1-12),
no inflation of one-population fits of bimodal spectra (S1-7), the natural-abundance shapes and
amide counts, the normalised binomial.

**3. What the error bars are.** A bootstrap error is the repeatability of the fitted model:
conditional on the number of populations, on the binomial shape and on the run's noise curve
(S3-4, S3-6). On model-consistent simulated data it is calibrated for one population and for
two far apart, and the two-population average's own resample error is calibrated (S3 checked
2 to 4). It does not contain the reproducible misfit the same run measures, the uncertainty of
the noise curve, the controls' uncertainty as it should (item 2), or the choice of the number
of populations. For pre-summed data no calibration on the built code exists that could be cited
(S3-9); the scan-half checks cover scan files, on private data and partly prototype code (S5-5).

**4. The residue level.** Residue values are coverage-weighted averages of peptide values; their
errors and z statistics are not calibrated (items 7, 8; S4-9, S4-12). What protects the final
columns is the peptide test: a residue, a region or a population difference is called only where
a covering peptide passes. The measured null rates of every final `significant` column on the
tutorial are at or below 2 % (S4 checked 11), but nothing is corrected for multiplicity
(S4-4, S2-8), false entries arrive together because replicates share tube and batch effects
(S4-5), and the size threshold is a robust variant of the published one whose null rate is about
twice the published form's (S4-3).

**5. The evidence.** Of 57 quantitative claims in the guide pages and the design note, the
evidence reviewer found three that could be cited as written and none backed by a simulation
that lives with the code; about sixteen quote numbers measured before the present noise model
(S5-4), including the tutorial counts of `statistics.md`. The checks that would make the claims
citable are small: Part 3 lists them with pass criteria written before the runs, a few hours of
computing in total.

**6. What holds.** Sixty-five items were checked and found correct (the lists per scope). Those
a paper can lean on: the forward model, envelopes and amide counts; unbiased one-population
means and calibrated bootstrap errors when the model holds; the null refitted by the same
routine as the data; the stepwise logic of the test; every test column of the comparison tables
recomputed from the stated formulas with no mismatch; bit-identical results for the same
project on the same machine, whatever the thread count.

**Where reviewers disagree or were corrected.** The between-peptide correlation is +0.42 (S4) or
about +0.3 (second check), +0.13 pooled over times: the estimator matters and four replicates
make it imprecise. Seed flips of the test are 2.8 to 3.4 % (S2, S5, on subsets) or about 5 % for
p crossing 0.01 on all spectra (second check). The two-against-three step's 6 % (S2-4) holds for
generators with a faint far second component and is about 3 % for spectra the test itself reads
at two (second check); the stated cause (misfit drawn along the mixture) was not supported.
"Silently" in S5-3 is refuted. The evidence reviewer classed the tutorial's raw scan files as
unpublished; they are citable (see above), which makes the tutorial a public Q-TOF dataset in
both forms (scan files and export). The audit's brief named a fixed correlation of 0.2 in the residue
errors; there is none in the code (HISTORY 205 measured it and did not adopt it).

## Addendum (2026-12-15, evening): the Orbitrap digest on the pinned code

The reviewers quoted the Orbitrap digest (MassIVE MSV000094510, published) from a bundle made
with earlier code. After the reviews the same project was run from its raw files with the pinned
code (45 runs of one sample: 2 undeuterated and 4 fully deuterated injections, 39 labelled; 563
series, 24,803 spectra; every file holds reduced profile scans, so every spectrum is fitted
through the per-scan cut; K 1 to 2, simulated test with 20 simulations, bootstrap 20). The
numbers below are citable: public data, the code of this audit. They are not a reviewer's
finding and had no second check. Scripts and outputs are in the evidence folder (`orbitrap`).

**Control sets at two, and each rule removed in turn** (sets decided two or more / sets tested;
bears on S2-6, S5-1, the referee's questions 2, 15, and 32):

| | Undeuterated | Fully deuterated | Labelled |
|---|---|---|---|
| As built | 36 / 323 (11.1 %) | 51 / 390 (13.1 %) | 496 / 4,896 (10.1 %) |
| Share >= 0.10 alone (no minimum peak size) | 28 / 323 (8.7 %) | 44 / 390 (11.3 %) | 416 / 4,896 (8.5 %) |
| No size rule | 74 / 323 (22.9 %) | 57 / 390 (14.6 %) | 570 / 4,896 (11.6 %) |
| No 0.5 D rule | 38 / 323 (11.8 %) | 52 / 390 (13.3 %) | 500 / 4,896 (10.2 %) |
| No hold-out above full deuteration | 83 / 413 (20.1 %) | 73 / 450 (16.2 %) | 866 / 5,533 (15.7 %) |
| None of the three | 158 / 413 (38.3 %) | 81 / 450 (18.0 %) | 1,007 / 5,533 (18.2 %) |

The earlier bundle read 8.7 % and 12.3 %; the rise to 11.1 % and 13.1 % is the minimum peak size
rule (HISTORY 469), which admits minor populations between 5 and 10 %: with the share limit alone
the rates are the earlier ones. Single spectra: p < 0.01 in 38.3 % of undeuterated, 18.6 % of
fully deuterated, and 19.2 % of labelled spectra. The dataset played no part in choosing the
rules, and it fails the plain criterion of 1 to 2 %, as Part 3 expected. The evidence that the
excess is other species beside the envelope (HISTORY 478) holds on this bundle: in the bins the
one-population fit leaves empty, the summed squared standardised residual per spectrum has a
median of 0.8 (undeuterated) and 3.5 (fully deuterated) where p >= 0.01, against 316 and 417
where p < 0.01, over a median of 11 to 12 such bins.

**Replicates are dependent, as on the tutorial data** (S2-5): for control replicates of one ion
with a tallest bin of 729,000 or more, the p-values' rank correlation is 0.76 and both are below
0.01 in 14.6 % of pairs (3.8 % if they were independent); the stored null draws of such pairs
correlate 0.59, so the null carries much of that dependence there. Below 729,000 the real
p-values correlate 0.52 and the null draws not at all (-0.02): the library holds no shared part
in those bands.

**Does the sum over replicates make false control sets?** (the referee's question 4). Sets with
at least two tested spectra, by how many of their spectra were decided two on their own:

| | Sets | Decided two | None of its spectra alone | Some | All | Decided one with a spectrum at two alone |
|---|---|---|---|---|---|---|
| Orbitrap digest, undeuterated | 301 | 33 | 0 | 8 | 25 | 24 |
| Orbitrap digest, fully deuterated | 381 | 50 | 0 | 24 | 26 | 20 |
| Orbitrap digest, labelled | 4,758 | 466 | 7 | 197 | 262 | 323 |
| Tutorial data, undeuterated | 180 | 2 | 0 | 1 | 1 | 2 |
| Tutorial data, fully deuterated | 116 | 0 | 0 | 0 | 0 | 1 |
| Tutorial data, labelled | 628 | 177 | 7 | 52 | 118 | 40 |

No control set on either dataset was decided two without at least one of its spectra decided
two alone, so the case the sum was designed for (each replicate short of the limit, the set past
it) contributes no false control set here; among labelled sets it occurs 7 times on each
dataset. The set test more often holds a set at one although a spectrum reads two alone. What
this count cannot show is whether a set in the "some" column would have been decided two
without the sum; the simulation of Part 3 (false two against set size under a misfit the
library lacks) remains the answer to the general question.

**Scan halves** (S5-5; the referee's questions 14 and 28). Each spectrum's odd and even scans
fitted apart, the difference of the two one-population means over its expected error (robust
standard deviation of that ratio; 1 means errors of the right size, below 1 errors too large),
on up to 1,500 spectra per role:

| | All | Dimmest sixth | Brightest sixth |
|---|---|---|---|
| Undeuterated (those off 0 D) | 0.60 | 0.24 | 0.50 |
| Fully deuterated | 0.71 | 0.55 | 0.91 |
| Labelled | 0.81 | 0.61 | 1.02 |

For spectra selected at two populations: positions 0.44 (errors about twice too large; labelled
alone 0.48 to 0.60), the high-D share 0.76. These agree with what the earlier records predicted
(0.6 to 0.8; positions about twice too large): through the per-scan cut the errors are
conservative, most so for dim spectra, and close to right for the brightest. It is repeatability
under fixed picking and elution, not total error.

**Found on the way: an update loses the per-scan cut (O-1).** category ERROR, severity High.
The second run of a project (`hxex run` bringing a bundle up to date) takes the stored picking
when nothing about it changed. The stored picked spectra do not carry each spectrum's per-scan
record (`BinnedSet.scan_cut`, attached at picking from the raw spectra's records and stored only
with the fits), so the measurements built from them have none, and every spectrum is fitted
again WITHOUT the cut: the stage lines say "keeps fits", the log then says "fitting every
spectrum: none has the same input", the controls' misfit is measured again from fits without
the cut (here a per-bin term of 22.9 % in place of 8.0 % in one band), and the population test
runs on those. Seen when the test's seed alone was changed on a copy of the bundle: all 24,803
stored measurements lost their cut, the median one-population mean moved from 3.286 to 3.263 D,
spectra with p < 0.01 fell from 20.0 % to 14.0 %, and 7.0 % of spectrum decisions changed. Any
project of reduced profile scan files (Orbitrap) is affected on its second run; pre-summed data
and scan files without a cut are not, so the tutorial reruns behind S2-3 and S5-2 stand. Not
checked: the window's preview, and whether results made this way exist among the earlier
private records. A fix restores the records when stored picking is taken (or stores them with
the picking) and needs a test that an unchanged project's second run keeps every fit.

Decision: fix now (owner, 2026-12-15). Fixed (HISTORY 485): a run that takes the stored picking
attaches each spectrum's record again from the stored raw spectra, as picking does; on the
Orbitrap digest's bundle the restored records equal the first run's for all 24,803
measurements, and a test runs a project twice through the cut and requires every fit kept.

**Seed and number of simulations on this dataset** (S2-3, S5-2): the first reruns were updates
of a copy and are void for that question (O-1). Both were run again from the raw files, through
the cut, and compared with the main run (seed 0, 20 simulations) over all 24,803 spectra.

| Compared with the main run | p crosses 0.01 | Spectrum's decision differs | p < 0.01 (main / rerun) |
|---|---|---|---|
| Seed 1, 20 simulations: all | 3.7 % | 2.5 % | 20.0 % / 20.0 % |
| undeuterated (1,103) | 5.2 % | 0.6 % | 38.3 % / 37.7 % |
| fully deuterated (2,212) | 3.6 % | 2.4 % | 18.6 % / 18.9 % |
| labelled (21,488) | 3.7 % | 2.6 % | 19.2 % / 19.2 % |
| Seed 0, 100 simulations: all | 2.3 % | 1.5 % | 20.0 % / 19.0 % |
| undeuterated | 3.5 % | 0.5 % | 38.3 % / 37.0 % |
| fully deuterated | 2.8 % | 1.9 % | 18.6 % / 17.5 % |
| labelled | 2.2 % | 1.5 % | 19.2 % / 18.2 % |

With 20 simulations, 2.5 % of the spectra's decisions on this dataset depend on the seed, about
half the share measured on the tutorial data (S5-2); the size rules absorb most crossings among
the undeuterated controls (5.2 % cross, 0.6 % change). One hundred simulations lower the rate of
p < 0.01 by one point in every role, the direction S2-3 predicts for a gamma tail fitted to 20
draws. Small p-values are not resolved by either: where one of two runs reads p below 1e-6, the
two differ by a median of 5.9 orders of magnitude between seeds and 4.1 between 20 and 100
simulations, so such values should be reported as below a limit, not as numbers. The sets'
decisions were not compared between these runs.

## Status

The owner stepped through every finding on 2026-12-15 and 2026-12-16. Each decision is on the
`Decision:` line under its finding and gathered in "Decisions (owner)" below. One item is fixed
(O-1, HISTORY 485). Nothing else is built yet: the decisions name what is stated, what is
evaluated first, and what is fixed.

## Proposed order (for the owner to amend)

1. **Decisions** on the items of this document, the High items and theme 1 first.
2. **Wording and records that change no result**: the stale numbers of the guide (S5-4, S4-13,
   S2-7, S2-16), p-values printed no smaller than the simulations resolve (S2-3, S2-14), the
   guide's statements on the test's rate (S2-1), on what depends on the rest of the project
   (S5-3) and on the errors (S3-14), docstrings (S1-13), the bootstrap test that does not assert
   its name (S5-14), device and platform in the manifest (S5-8), the warnings of the shape
   library (S5-16).
3. **Errors whose fix changes results**, each with its own evaluation on the checks that do not
   depend on the number of populations, one at a time: the per-scan cut kept when a run takes
   the stored picking (O-1 of the addendum; first, since it silently changes every fit of
   reduced profile data on a second run); the controls' error in `fD_se` and the
   controls' own errors (S3-1 to S3-3); the centre of a component (S1-2); the acceptance rule
   (S1-1: it moves about 4 % of fully deuterated control means); the covariance term where the
   draws are independent (S2-9); a misfit allowance continuous in brightness (S2-2); more
   simulations where p is near the limit (S2-3); the residue error or the wording of its z
   (S4-1).
4. **The validation suite** of Part 3 on the code as it then stands, including the tutorial's
   real-data rates repeated on saturation-corrected data and a control-set rate on data that set
   no threshold.
5. **The methods text**: a private draft (the model in prose, the table of assumptions with
   their evidence, the limitations to state, and the claims the evidence does not yet support)
   was written with this audit.

## Decisions (owner)

Recorded 2026-12-15 and 2026-12-16. The line under each finding has the full text; this is the
work that follows from them, in groups.

**Fixed.** O-1 (HISTORY 485).

**Fixes that change no fitted value.**
- The centre and width of each component reported from the fitted shape (S1-2).
- p-values printed no smaller than the simulations resolve (S2-3, S2-14).
- The covariance term of the set test only where a shared part was measured (S2-9; analysis only).
- `hxex info`: the expected number of false two-population sets (S2-8), the counting term's
  relative error (S3-4), "not tested" beside "at two" with denominators (S5-10), and what fitted
  the bundle (S5-8).
- The summary: the number of tests and the expected false entries (S4-4); a fixed choice for
  what the replicates are, with a warning when it is not given (S4-11).
- Bands labelled by what they cover (S3-11); the bootstrap test (S5-14); the shape library's
  warnings (S5-16); docstrings (S1-13).

**Fixes with their own evaluation first.**
- The controls' error in the corrected values and in the comparisons (S3-1 to S3-3).
- The acceptance rule of the fit, with double precision for the two final losses (S1-1, S5-12).
- The size threshold with each row's own replicate numbers (S4-3).
- The blended floor/ceiling binomial, scratch only (S1-2).

**Evaluations before any wording or design.**
- What can be resolved: true error against bootstrap error, and bias, by peptide length,
  deuteration level, separation, share, and number of components (S1-5, S3-5, S3-7, S2-4).
- A test for "the number of populations differs between the samples" (S4-6).
- Sets with known truth, then the thin-band draw shared per ion as an option (S2-10).
- What more simulations cost and gain (S2-3).

**Waiting for the tutorial rerun on saturation-corrected data** (needs the owner's go): the
step of the misfit allowance at band edges (S2-2), the test's power in the brightest bands
(S5-9), and the tier score (S4-2, also after S2-1).

**Statements (guide and methods text).**
- The population test: the p-value is evidence against one clean envelope, the size rules
  decide, and the rate is given as control sets decided two per run (S2-1, S5-1). The
  components stand for states that cannot be resolved further; no claim about separate states
  against a continuum (S2-4).
- What analysing the whole dataset brings against spectra taken alone (S5-3).
- What the errors are conditional on, and a table of each kind of shape error, its
  consequences, and how it is recognised (S3-4, S3-6, S3-10, S3-12, S3-14).
- The comparisons: the differences from Hageman and Weis (S4-3, S5-13), the residue test as a
  screen with the gate deciding and false positives in clusters (S4-1, S4-12), shared positions
  as an attribution (S4-7), outliers removed before the test (S4-8), residue values as local
  averages counted in blocks (S4-9).
- The remaining "state" items: S1-6, S1-7, S1-8, S1-10, S2-5, S2-11, S2-13, S2-15, S3-8, S5-15.
- Stale numbers regenerated with the release code or deleted (S2-7, S2-16, S3-13, S4-13, S5-4).

**Validation (Part 3).** The simulations as a scripted suite in the repository (S5-6), holding
the measurements of S1-3, S1-4, S1-9, S1-11, S1-12, the coverage simulation (S3-9), and the
comparison simulation with a shared replicate effect and several seeds (S4-10, S5-7). On real
data: the Orbitrap digest as the dataset that set no threshold, a split by peptide on the
tutorial, and resampled controls (S2-6, S2-12); the tutorial's raw runs for scan halves, the
pre-summed errors, and the charge-pair check with the sign of the mean difference (S3-9, S5-5);
the outlier limit and the robust variance on data not used to choose them (S4-3, S4-8); a
device parity test on the default path (S5-11).

**No action.** S4-5: not justified as a separate item. No multiplicity correction anywhere
(S2-8, S4-4): the expected false entries are printed instead. The share from the lever rule and
the shared positions stay as they are (S3-8). The 2 D rule for the average stays (S3-5). No
misfit is drawn in the bootstrap (S3-4). A 64-bit key for the random numbers only with the next
change that makes every bundle refit (S5-15).

## Notes

The pinned export, the six reviewers' reports, scripts and logs, the three second-check reports
and the shared tutorial results are kept privately in an evidence folder with one subfolder per
reviewer; this document is built from the saved reports by a script there (local paths replaced
by "(evidence folder)" and "(private)"). Names of private study folders appear where a reviewer
cites a record; no private dataset, protein, sample or file is named.

# Part 1: findings by scope and severity

Each finding is the reviewer's text. `Second check` under a finding is the independent reproduction (a fresh reviewer given the claim and its location only).

## Model and estimation (S1)

### Reviewer's summary and notes

SUMMARY
- 13 findings: ERROR 2 (1 High, 1 Medium), UNSUPPORTED 3 (Medium), LIMITATION 5 (4 Medium, 1 Low), GAP 2 (Medium), plus 1 Low documentation ERROR; 12 CHECKED-CORRECT items.
- Most important 1 (S1-1): the fit is not the iteratively reweighted (quasi-likelihood) solution the accepted addendum describes. Steps and restarts are accepted on the Pearson loss with renewed variances, so stored fits satisfy neither the quasi-score equations nor the Pearson minimum; 3.4 % of tutorial K = 1 means move by more than 0.05 D under a pure IRLS continuation.
- Most important 2 (S1-2): the reported position n·p is not the centroid of the fitted component at non-integer n and high p; 6.2 % of the high populations of tutorial spectra decided at two are off by more than 0.05 D (max 0.95 D).
- Most important 3 (S1-4, S1-5): K ≥ 2 fits have local optima and weak identifiability. Other seeds move a K = 2 position by more than 0.05 D in 6 to 8 % of tutorial spectra decided at two, and on simulated truth shares are off by more than 0.1 in 72 to 78 % of spectra at 2 D separation.
- All evidence is in (evidence folder)/S1/ (repro_NN.py with logs; 2.7 MB). Every run used the pinned code; simulations use hxex's own forward model and fit_models (built code, CPU float64). Tutorial data are published; the known-answer set is used only as a second dataset.

THE MODEL AND LOSS AS IMPLEMENTED (question 1)
- Mean per bin b: µ_b = Σ_k A_k Σ_j D[j]·B(b−j; n_k, p_k). D is the normalised natural-abundance envelope with the exchangeable amide hydrogens removed. B is the real-n binomial C(n,u) p^u (1−p)^(n−u) on u = 0..ceil(n), divided by its own sum.
- Parameters: A_k = exp(log_A); n_k = n_max·sigmoid(n_raw) with n_max = 1.2 × exchangeable sites; p_k = sigmoid(logit_p)·min(1, d_cap/n_k) with d_cap the spectrum's highest bin.
- With a per-scan cut the mean is Σ_s µ w_s / (1 + (half·σ_s/(µ w_s))^steepness).
- Variance per bin: v_b = max(a² + (z·b1 + c²·Ĩ_b)·max(µ_b, 0), (0.005·I_max)²). Ĩ is the observed intensity clipped at 0 and averaged over three bins; a² is 0 for pre-summed formats; v is detached from the gradient.
- Loss: ½ Σ_b (µ_b − y_b)²/v_b. There is no log-variance term and no dispersion.
- BIC = 3K·ln(number of bins) + 2·loss. Statistic T = 2(loss_K − loss_K+1).
- Optimiser: 6 starts per K (the K−1 fit split, k-means, 4 random); 400 Adam steps with a cosine learning rate and per-measurement gradient clipping; the best start by the loss; then 40 Levenberg-Marquardt steps.

### High

#### S1-1

- **category:** ERROR (the code differs from the stated method)
- **severity:** High
- **status:** CONFIRMED
- **where:** src/hxex/fit/polish.py:43-48 and 166-168 (step accepted on `cand_loss < loss`, variance renewed at the candidate); src/hxex/fit/optimise.py:331-338 (best restart by that loss); src/hxex/model/mixture.py:604-617
- **evidence:** 
- The addendum (part A; noise_literature.md lines 26-30, 45-49) and guide/noise-model.md "How the fit uses the curve" say the weights are held fixed within each step and the fit is repeated until the estimates stop changing, so the solution satisfies the quasi-likelihood equations JᵀW(y−µ) = 0. The addendum itself (lines 137-141, 830-832) says the Pearson form minimised as a loss is the one to avoid.
- In the code only the gradient direction is the quasi-score. The polish's acceptance and the choice among restarts both use the Pearson χ² with variances at the candidate prediction. A step toward the quasi-likelihood root is rejected whenever it raises that loss.
- repro_10, 3,874 stored tutorial K = 1 fits, re-evaluated in float64:
  - the Gauss-Newton decrement ½gᵀH⁻¹g of the quasi-score exceeds 0.5 loss units in 22.6 % (q90 6.3, q99 277);
  - the decrement of the full Pearson gradient exceeds 0.5 in 27.9 %; L-BFGS on the Pearson loss lowers it further (q01 −34, min −401) and moves 3.6 % of means by more than 0.05 D.
- repro_02 and repro_05, pure IRLS from the stored fit (150 damped steps accepted on the fixed-weight objective):
  - K = 1 mean moves by more than 0.01 D in 9.5 % and more than 0.05 D in 3.4 % (132 spectra: 111 labelled, 18 fully deuterated controls, 3 undeuterated controls; max 4.2 D);
  - these are the badly fitting spectra (median loss per bin 7.8 against 0.74);
  - in 96 % of the 132 the IRLS root lies closer to the model-free centroid; its Pearson loss is higher (median +3.3, q99 +621);
  - K = 2: weighted mean moves by more than 0.05 D in 0.5 %; a position by q99 0.14 D among spectra with BIC-selected K = 2.
- Continuing hxex's own rule for 150 steps moves almost nothing (0.1 % above 0.05 D), so the stored fits are stall points of that rule, not unconverged.
- On correctly specified simulated data the two agree (repro_06: |difference| q90 ≤ 0.0002 D). The difference appears only under misfit; there it reaches q90 0.2 to 1.4 D for K = 1 fits of two-population spectra.
- **action:** fix, or state.
- Fix: accept polish steps on the objective with the weights held (true IRLS), and choose among restarts and form T with the quasi-deviance, Q = Σ∫_y^µ (y−t)/v(t) dt. That is closed-form for v = a + b·t with the floor, and its gradient is the quasi-score.
- State (if kept): "the estimate is the point where IRLS steps stop lowering the Pearson statistic; it is neither the quasi-likelihood root nor the Pearson minimum, and equals both when the model fits."
- A fix changes K = 1 means of misfit spectra, including about 4 % of fully deuterated controls, so it needs the K-independent yardsticks rerun.

**Second check (independent, claim A-1):**

**A-1. VERDICT: REPRODUCED, with one sub-claim only PARTLY (the simulated-data agreement).**
- Code reading: `polish.py` `_loss` computes `0.5*(pred-obs)^2/var` with `var = weight.variance(pred)` at the candidate prediction, and a step is kept on `cand_loss < loss`. `optimise.py` picks the best restart on `model.nll`, the same renewed-variance loss. The step direction itself is the quasi-score step (J'WJ, J'Wr), and Adam's gradient is also the quasi-score because the variance is detached; only acceptance and restart choice use the renewed loss.
- The documents do say fixed point: addendum part A ("repeated to convergence; the solution satisfies the quasi-likelihood estimating equations") and `noise-model.md` lines 95-97 ("held fixed while each step of the fit is made and renewed ... at the next").
- `a1.py`, 3,874 stored K = 1 fits (stored loss and mean recomputed to 9e-6 relative and 3e-6 D):

| Continuation from the stored fit | Mean moves > 0.01 D | Mean moves > 0.05 D | Max move |
|---|---|---|---|
| hxex's own rule, 300 more polish steps | 0.52 % | 0.10 % (4) | 0.99 D |
| Pure IRLS (step and acceptance on weights fixed at the current iterate, 400 iterations) | 9.5 % | 3.41 % (132) | 4.2 D |
| L-BFGS minimiser of the renewed loss (variance differentiated through) | 12.3 % | 3.69 % (143) | 2.8 D |

- Stored fits are not quasi-score roots: largest quasi-score component per spectrum has median 0.05 and q90 29; after pure IRLS it is median 2e-9 and q90 5e-7. Pure IRLS raises the renewed loss in 78.5 % of spectra.
- Stored fits are not minima of the renewed loss either: its gradient has median 4.5 and q90 99, and the L-BFGS minimiser lowers it in 99.8 % of spectra.
- The 132 spectra moved by IRLS are 111 labelled, 18 fully deuterated controls (of 424), and 3 undeuterated (of 517). They are the badly fitting ones: median reduced chi-square 17.3 against 1.83 for the rest; 15.7 % of the top chi-square decile moved against 0.1 % of the bottom half. Median signed shift is +0.08 D.
- Correction to the simulated-data sub-claim (`a1_sim.py`): spectra drawn from the stored K = 1 fits with the model's own variance, both rules started at the truth. |hxex rule − IRLS| has median 1e-6 D and q90 0.0008 D, but 9.1 % differ by > 0.001 D, 2.5 % by > 0.01 D, and 0.36 % by > 0.05 D (max 0.57), against a sampling sd of 0.042 D. So "< 0.001 D" holds for about 90 % of spectra, not all. One draw and my own design, not a full refit with restarts.
- Wording caveat: pure IRLS from the stored fit is one continuation; the few multi-D moves are probably jumps to another root, so "3 %" measures distance from a fixed point, not error against truth.

Decision: evaluate first. A scratch evaluation of accepting the fit at the weighted least-squares root (weights renewed to convergence), judged on the checks that do not depend on the number of populations, before anything changes.

### Medium

#### S1-2

- **category:** ERROR (a reported number is not what it is called)
- **severity:** Medium (High for the K ≥ 2 positions concerned)
- **status:** CONFIRMED
- **where:** src/hxex/fit/result.py:44-47 (`means = n * p`), result.py:230-231 (`mean`, `variance = n p (1−p)`), src/hxex/model/mixture.py:36-55, 438-450 (the cap bounds n·p, not the centroid); docs/HISTORY.md item 78
- **evidence:** 
- repro_03: the centroid of the normalised real-n binomial exceeds n·p at non-integer n: +0.07 D (n = 4.5, p = 0.8), +0.18 (n = 1.5, p = 0.8), +0.30 (n = 4.5, p = 0.95), +0.45 (n = 4.5, p = 0.99); up to +0.81 on the grid n ≤ 30, p ≤ 0.99. The variance differs from n·p·(1−p) by up to 0.25.
- HISTORY 78's statement "within 0.05 D at p ≤ 0.9" is wrong (0.13 to 0.31 D at p = 0.8 for n ≤ 2.5).
- repro_03b, tutorial bundle:
  - K = 1 fits are barely affected: max 0.045 D; 3.3 % of undeuterated controls above 0.02 D; fully deuterated controls max 0.014 D.
  - Of the 707 spectra the test put at two, 6.2 % of high populations are off by more than 0.05 D and 4.2 % by more than 0.25 D (max 0.95 D); 5.0 % of low populations by more than 0.05 D (max 0.46).
  - The share-weighted mean (what `average_K` 2 uses) is off by more than 0.05 D in 3.7 % (max 0.31 D).
  - The affected high populations have median p 0.997 with n at n_max, i.e. reported at 1.2 × the amide count with the true centroid higher still.
- **action:** fix. Report the centroid and variance of the normalised pmf (one sum, already computed in `_integer_log_pmf`), and cap that; or adopt the floor/ceil mixture HISTORY 78 lists as open. Until then state: "positions are n·p; for components with p above about 0.8 the fitted envelope's centre is higher by up to 0.5 D."

**Second check (independent, claim A-2):**

**A-2. VERDICT: REPRODUCED.**
- `a2.py`, own gammaln derivation, checked equal to hxex's `_integer_log_pmf` to 4 decimals:

| n, p | n·p | Centroid | Difference | Variance vs n·p·(1−p) |
|---|---|---|---|---|
| 4.5, 0.8 | 3.600 | 3.670 | +0.070 | 0.827 vs 0.720 |
| 4.5, 0.95 | 4.275 | 4.571 | +0.296 | 0.356 vs 0.214 |
| 13.5, 0.9 | 12.150 | 12.198 | +0.048 | 1.306 vs 1.215 |
| integer n, or p = 0.5 | — | — | 0 | equal |

- Grid over n ≤ 30 in steps of 0.05: maximum +0.81 D at p ≤ 0.99 (n = 0.1), +0.47 D at p ≤ 0.9 (n = 0.25), +0.31 D at p ≤ 0.8, +0.09 D at p ≤ 0.5. HISTORY 78's "within 0.05 D at p <= 0.9" is false in general; it holds only for larger n (n = 13.5 gives 0.048).
- Tutorial bundle, K = 1: max 0.045 D, none above 0.05 (17 above 0.02).
- Tutorial bundle, 707 spectra with selected K = 2: the high population is off by > 0.05 D in 41 (5.8 %), by > 0.1 D in 34, max 0.95 D (R120G 117-123 2+, 1 min rep 3: n 7.05, p 0.99999, so the centroid goes to 8). By role: 37 labelled, 3 fully deuterated, 1 undeuterated.
- Additions to the claim: the low population is also off by > 0.05 D in 35 of the 707 (5.0 %, max 0.46). Among the 19 spectra selected at three, 11 high populations are off by > 0.05 D (max 0.60).
- Cap: `capped_p` bounds n·p, not the centroid. Example: n 4.5, cap 4 gives n·p = 4.000 and centroid 4.163. In the bundle, max(n·p − cap) is ≤ 7e-7; 1 K = 2 and 6 K = 3 components sit at the cap.

Decision: fix the reporting; the fits stay. Each component's centre and width are reported from the fitted shape itself, and positions above the cap are counted. Separately, the blended floor/ceiling binomial is evaluated in scratch; nothing adopted until its numbers are in.

#### S1-3

- **category:** UNSUPPORTED (a term of the weights outside the accepted justification)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/noise.py:474 (`_FLOOR_SHARE = 0.005`), 1252-1320 (`BinNoise`, `bin_noise`), 1322-1328 (`_smoothed`); guide/population-test.md:295-301
- **evidence:** 
- The floor (0.5 % of the spectrum's tallest bin)² and the three-bin smoothing of the anchor are in the code and in guide/population-test.md, but not in addendum part A or plans/arm3s.md (grep for "0.5 %" and "_FLOOR" finds nothing). Guide/noise-model.md says "nothing else enters the fit's weights".
- repro_01, tutorial (b1 30.8, c 3.36 %): the floor sets the variance of a median 50 % of each spectrum's bins (q10 39 %, q90 62 %). Those bins hold 2 to 3 % of the signal.
- They carry most of the K = 1 loss in dim spectra: 78 % (top below 3e4), 72 % (3e4 to 1e5), 52 % (1e5 to 3e5), 30 % (3e5 to 1e6), 20 % (above 1e6). Where the floor binds it is a median 6.8 times the curve's variance.
- repro_02(a), undeuterated controls at their K = 1 fit, r²/v in floor-bound bins: median 0.17 to 0.62 (a χ²₁ median is 0.45), but mean 12.9, 4.9, 5.3, 1.9 by brightness band. For labelled spectra the mean is 125 and 42 in the two dim bands.
- So the floor is about right for a typical empty bin, but the loss, BIC and T of dim spectra are driven by a few stray bins judged against an unmeasured constant.
- **action:** state in the methods, with the share of bins and of loss it governs, and validate: the null's noise in floor-bound bins against the controls' empty bins (heavy tails), and sensitivity of the controls' false-two rate to the floor value (0.25 %, 0.5 %, 1 %).

Decision: measure in the validation suite.

#### S1-4

- **category:** LIMITATION (local optima; seed dependence of reported K ≥ 2 values)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/fit/optimise.py:203-355; src/hxex/fit/config.py:65-77 (n_restarts 6, adam_steps 400, polish_steps 40, no convergence criterion on the estimates)
evidence (repro_04, 04b, 04c; 793 tutorial spectra of 40 random series; stored fit against refits with seeds 0, 1, 2 and with 20 restarts, CPU float64):
- K = 1 is safe: no refit beats the stored loss by more than 0.3; positions differ by q99 0.006 D, max 0.04 D.
- K = 2 loss: the stored loss is above the best of six runs by more than 0.5 in 7.1 %, more than 2 in 2.6 %, more than 10 in 1.6 %. With 20 restarts 1.6 % remain above 0.5. K = 3: 8.4 % above 0.5.
- T = 2(loss₁ − loss₂) changes by more than 1 between seeds in 7.6 to 8.1 %, and by more than 10 % in 13 %.
- Decisions: against the stored null moments, p₁ < 0.01 flips for 11 to 18 of 793 between seeds; with the 0.10 share rule 0 to 2 of 793 flip. The BIC-selected K flips for 2 to 4 of 793.
- Description of the 127 spectra the stored test put at two: another seed moves a position by more than 0.05 D in 6.3 to 7.9 % and more than 0.25 D in 3.1 to 3.9 %; a share by more than 0.02 in 5.5 to 7.1 % (max 0.30). The loss differs by less than 0.5 in every such case, so these are flat directions, not worse optima.
- Known-answer set (repro_09, 09b; 414 spectra, c = 0 fallback), seeds 0, 1, 2:
  - BIC K differs among the three seeds for 8.7 %; |ΔT| > 1 in 10 to 12 %.
  - K = 1 mean differs by more than 0.25 D for 0.5 % and more than 1 D for 0.2 % (max 8 D: a K = 1 fit of a strongly bimodal spectrum has more than one optimum).
  - Among clearly two-population spectra (T > 30, minor ≥ 0.1; n 303) a position moves by more than 0.25 D in 3.0 to 3.3 %.
- **action:** state: "K ≥ 2 positions and shares are reproducible to 0.05 D and 0.02 in about 93 % of spectra; the rest move by up to about 0.7 D and 0.3 between optimiser seeds at equal loss." Validate that the bootstrap errors of those spectra cover the seed spread. Consider more restarts for K ≥ 2 (20 restarts cut the share of stored-worse-than-best from 7 % to 1.6 %).

Decision: measure in the validation suite.

#### S1-5

- **category:** UNSUPPORTED (guide claim) and LIMITATION (identifiability of overlapping populations)
- **severity:** Medium
- **status:** CONFIRMED (simulation with known truth on the built code)
- **where:** docs/guide/statistics.md:102-103 ("The populations' shares are reliable in exactly these cases, because the two are far enough apart to be fitted well", for sets at least 2 D apart); src/hxex/model/mixture.py (free n and p per component)
evidence (repro_07, 07b; 40 tutorial peptides with 12 to 24 amides × 4 noise draws, true n = amides, tallest bin 1e5, noise z·30.8·µ + (3.36 %·µ)², K = 2 fitted by fit_models):
- The share-weighted mean is unbiased at every separation (−0.004 ± 0.04 D).
- Error of the high population's share above 0.1:

  | separation | 50:50 | 80:20 |
  |---|---|---|
  | 2 D | 78 % | 72 % |
  | 3 D | 43 % | 43 % |
  | 4 D | 10 % | 13 % |
  | 5 D | 1 % | 1 % |

- Separation error at 2 D: median +0.40 to +0.47 D, IQR about −0.1 to +1.0.
- A position off by more than 0.25 D: 72 to 89 % at 2 D, 49 to 83 % at 3 D, 28 to 71 % at 4 D, 12 to 46 % at 5 D.
- A component's n sits at its cap (1.2 × amides) in 45 to 63 % of the K = 2 fits although the true n is the amide count: n and p trade against the share.
- T is large throughout (median 15 to 43 at 2 D, 109 to 273 at 3 D), so detection is not the issue; the description is.
- **action:** state: "the average of a two-population spectrum is well determined; the positions and shares separately are not below about 4 D separation (at 3 % proportional noise, 12 to 24 amides)." Correct the guide sentence. Validate whether the K = 2 bootstrap errors reach these sizes at 2 to 4 D.

Decision: no wording change before an evaluation: the true error against the bootstrap error for populations 2 to 4 D apart, single spectra and sets, extended to a table of what can be resolved by peptide length, deuteration level, separation, share, and number of components (two and three). S3-5, S3-7, and the owner's question under S2-4 join it.

#### S1-6

- **category:** LIMITATION (meaning of n; the one-population width)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/model/mixture.py:8-12; src/hxex/fit/measurements.py:201-203, 237 (`n_max = 1.2 × sites`); result.py table columns `n`, `p`, `variance`
evidence (repro_11b, tutorial K = 1 fits):
- n is at its cap (above 0.98 n_max) in 44 % of labelled spectra (31 % of those the test keeps at one), 21.5 % of fully deuterated controls and 39 % of undeuterated controls.
- Undeuterated controls have p < 0.02 in 59 % and n < 1 in 46 %: n is arbitrary when p → 0.
- At a fixed mean the binomial's variance grows with n, so n at the cap means the spectrum is wider than the widest one-population envelope the model allows. Unequal exchange rates among sites would give a narrower envelope than the binomial, so the excess width is not site heterogeneity.
- In the simulation a K = 1 fit of two populations 2 D or more apart has n at the cap in 100 % of cases.
- **action:** state: "n is a width parameter bounded at 1.2 × the amide count, not a count of exchanging sites; it reaches its bound in about a third of one-population labelled spectra, whose envelopes are wider than a binomial." Do not report n as a site count. Consider n-at-cap as a model-independent width-misfit indicator.

Decision: state, as recommended.

#### S1-7

- **category:** LIMITATION (what a K = 1 fit of a two-population spectrum estimates)
- **severity:** Medium
- **status:** CONFIRMED; the guide's statement (statistics.md:90-95) is checked and holds
- **where:** src/hxex/fit/result.py:44-47; docs/guide/statistics.md "Two populations far apart"
- **evidence:** 
- Inflation (HISTORY 291) is gone. Tutorial (repro_05): K = 1 amplitude over summed intensity has median 1.04 and max 1.14 for 309 strongly bimodal spectra (decided two, 2 D or more apart, minor ≥ 0.2); 1.11 median for the 23 at 4 D or more with minor ≥ 0.3; all spectra q01 to q99 0.88 to 1.09. Simulation: 1.00 to 1.05.
- The K = 1 mean is not the weighted mean once the populations separate (repro_07, K = 1 mean minus truth, mean ± sd):

  | separation | bias (20/50/80 % high share) | sd |
  |---|---|---|
  | 1 D | 0.000 to −0.002 | 0.04 |
  | 2 D | −0.005 to −0.015 | 0.04 |
  | 3 D | −0.014 to −0.050 | 0.04 |
  | 4 D | −0.033 to −0.091 (20 and 50 % only) | 0.04 |
  | 6 D | −0.17 to −0.18 (20 and 50 % only; min −0.48) | 0.07 |

- With populations 0.45·n apart (repro_06) the bias is −0.1 to −0.65 D with sd 0.4 to 1.1 D.
- Tutorial, strongly bimodal spectra: K = 1 n·p minus the K = 2 weighted mean has median −0.042 D, q10 −0.11 D; 15.5 % beyond 0.1 D.
- The bias is always toward low deuterium.
- **action:** state the table above (simulation on the built code, citable). The 2 D switch to the K = 2 average (HISTORY 210) removes the bias where it applies. Where a set is not decided two (or the K = 2 description is filtered out) a K = 1 value of a 3 to 4 D mixture carries −0.03 to −0.09 D.

Decision: state, as recommended.

#### S1-8

- **category:** LIMITATION (K by BIC with this loss, the route when the population test is off)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/model/mixture.py:634-636 (`bic`), src/hxex/noise.py:278-294 (N = number of bins), src/hxex/fit/models.py:225-250
- **evidence:** 
- The BIC adds 3K·ln(bins) to twice a Pearson statistic with dispersion fixed at 1. N counts the zero-filled bins (the picker keeps 4 bins after the last one above its threshold, picking/pick.py:487-493).
- repro_11a, tutorial `criterion_K` (K-independent check on controls):
  - undeuterated controls at K > 1: 10.6 % (31 % below a top of 3e4, 13 % above 4e5) against 1.0 % by the population test;
  - fully deuterated controls: 16.3 % (52 % above 4e5) against 4.7 %;
  - labelled: 45.6 % against 23.9 %.
- The mean r²/v of the controls is far above 1 in the stray and bright bins (S1-3; curve-bound bins above 4e5: 4.6).
- **action:** state: "without the population test, K by BIC reads two populations in about 11 % of undeuterated and 16 % of fully deuterated controls of the tutorial data; use the test for any claim about K."

Decision: state, as recommended.

#### S1-9

- **category:** GAP (precision and batch dependence; the population test itself was not rerun)
- **severity:** Medium
- **status:** CONFIRMED for the fits; PLAUSIBLE for test decisions (confirm by rerunning the population test on the same bundle in two chunk plans and on CPU against GPU)
- **where:** src/hxex/model/backend.py (float32 default); src/hxex/fit/config.py:47-51; src/hxex/population_test.py:85-91 (tolerance of T)
evidence (repro_04b, 04c, 04d, 09):
- Same seed, same batch, CPU float32 run twice: bitwise identical.
- Stored GPU float32 (one chunk of 3,874) against CPU float32 (batch of 793) and CPU float64, same seed:
  - K = 1: loss differs by q99 0.02 to 0.04; position q99 0.003 to 0.008 D.
  - K = 2: position above 0.05 D in 5.2 to 6.7 % of all spectra (3.1 to 3.9 % of the 127 decided two, max 0.57 to 0.78 D); |ΔT| > 1 in 0.4 to 1.0 %.
  - p₁ < 0.01 flips for 0 (float32) and 2 (float64) of 793; decisions with the share rule 0.
- Batch of 400 against 793, CPU float32: K = 1 position max 0.06 D; K = 2 above 0.01 D in 8.5 % (max 1.5 D); BIC K flips 0 of 400.
- Known-answer set, stored GPU float32 against CPU float64, same seed: |ΔT| > 1 in 11.6 %; K = 1 mean differs by up to 0.68 D (losses there are in the hundreds to thousands).
- **action:** validate and state: "decisions were reproduced on CPU float64 for x of N spectra". Rerun the tutorial's population test in float64 and report the flips.

Decision: measure in the validation suite.

#### S1-11

- **category:** UNSUPPORTED (the cut model's noise; not verified here)
- **severity:** Medium
- **status:** PLAUSIBLE
- **where:** src/hxex/model/mixture.py:281-296, 561-569, 588-594 (the variance is the file curve at the cut reading)
- **evidence:** 
- `cut_reading` computes Σ_s µ w_s·sigmoid(steepness·(log(µ w_s/σ_s) − log half)), as documented (CHECKED). The polish keeps each measurement's response (polish.py:185-189, CHECKED by reading).
- The variance is the smooth curve at the expected cut reading. A peak present in some scans and deleted in others adds on/off variance near µ w_s/σ_s ≈ half that the curve at the mean does not hold, unless the scan-half curve absorbed it.
- Not run: the tutorial has no cut and the Orbitrap bundles were out of time.
- **action:** validate: scan-half calibration of K = 1 errors restricted to bins with expected kept share 0.2 to 0.8, on the published Orbitrap digest.

Decision: measure in the validation suite.

#### S1-12

- **category:** GAP (citable validation of the weights' bias under the anchored proportional term)
- **severity:** Medium (the result itself is good; it was "untested" in the literature file, line 829)
- **status:** CONFIRMED (now tested)
- **where:** src/hxex/noise.py:1295-1320
evidence (repro_06, one population, 60 peptides × 4 draws, true noise z·b1·µ + c²µ²; the fit's anchor is the observed, smoothed intensity):
- K = 1 mean bias: +0.002 ± 0.005 D (top 1e4), −0.002 ± 0.002 (1e5), +0.0001 ± 0.001 (1e6).
- Amplitude over truth: 0.9967 ± 0.003, 0.9990 ± 0.001, 0.9993 ± 0.001.
- Spectrum-to-spectrum sd of the mean: 0.080, 0.032, 0.018 D. Fitted n over true n: median 0.99 to 1.00.
- **action:** validate further (c = 0 and c = 6 %, dimmer spectra) and cite as the simulation behind "the anchored term does not bias amplitude or position".

Decision: measure in the validation suite.

### Low

#### S1-10

- **category:** LIMITATION (the number of bins and the position cap depend on the data)
- **severity:** Low
- **status:** CONFIRMED (code reading; repro_06's first version tripped on it)
- **where:** src/hxex/picking/pick.py:487-493; src/hxex/model/mixture.py:429-430 (`d_cap` = highest bin)
- **evidence:** the bins end 4 after the last bin above the picker's threshold. An undeuterated control of a 15-amide peptide has 12 bins and its 20 h spectrum 32. So the BIC's N, the position cap and the range a second population may occupy differ between spectra of one series. Intensity beyond the last bin is not fitted. The cap bounds n·p, not the centroid (S1-2).
- **action:** state.

Decision: state, as recommended.

#### S1-13

- **category:** ERROR (documentation in the code)
- **severity:** Low
- **status:** CONFIRMED
- **where:** src/hxex/fit/polish.py:10-13; src/hxex/fit/optimise.py:104-106; docs/HISTORY.md item 78
- **evidence:** 
- The polish docstring says a step is taken only if it lowers "0.5 sum (r^2 / v + log v)"; `_loss` has no log term.
- `prepare()` cites HISTORY 291 for the per-bin noise (retired by 461).
- HISTORY 78's bound on the centre is wrong (S1-2).
- The addendum's one-paragraph summary gives var = a² + z·b1·µ + c²µ²; the code's form is the anchored one with the floor (S1-3).
- **action:** fix the wording.

**Second check (independent, claim A-3):**

**A-3. VERDICT: REPRODUCED (by reading).**
- `polish.py` module docstring, lines 12-13: "a step is taken only if it lowers the Gaussian negative log-likelihood `0.5 sum (r^2 / v + log v)`".
- `_loss` (lines 47-49) computes `0.5 * (pred - obs)**2 / var` only; its own docstring and `MixtureBatch.nll` both say "no log-variance term". The module docstring is stale.

Decision: fix the docstrings, as recommended.

### Checked and found correct; not checked

CHECKED-CORRECT
1. Stored losses reproduce: every stored tutorial fit re-evaluated in CPU float64 gives the stored loss within 0.003 (K = 1), 0.005 (K = 2), 0.006 (K = 3); relative 1e-5 (repro_01). `statistic_1` equals 2(loss₁ − loss₂) of the stored fits exactly (repro_04c).
2. Natural-abundance envelope: for all 76 tutorial peptides hxex's shape equals an independent polynomial convolution with pyteomics' NIST abundances to 1.7e-16. Mass truncated beyond the last peak is at most 4.6e-8 (centroid shift at most 4e-7 Da). Removing the exchangeable hydrogens lowers the centre by n × 0.000115 Da (repro_08).
3. Amide count: residues after the first that are not proline, for all 76 tutorial peptides (nterm_subtract 1; repro_08). Ac- and modification rules were read, not exercised (no modified peptides in the tutorial).
4. Binomial normalisation (HISTORY 78): every component sums to 1 within 1e-15 for n in (0.05, 30], p in [0.01, 0.99]; integer n reproduces scipy's binomial to 2e-16 with no mass above n (repro_03).
5. Recurrence pmf (HISTORY 85): equals the lgamma form to 6e-15 in float64; float32 against float64 max pmf difference 1.1e-5, centroid 1.4e-5 D for n ≤ 60, p in (0.001, 0.999) (repro_03).
6. Position cap (HISTORY 335): n·p ≤ d_cap for 5,000 random (n, logit, cap); the returned logit matches p to 1e-16 (repro_03). It caps n·p, not the centroid (S1-2).
7. Unbiasedness on correctly specified data: S1-12.
8. No K = 1 inflation (HISTORY 291): S1-7.
9. Guide statement that the K = 1 value fails for populations far apart and holds for close ones: reproduced on the built code (S1-7).
10. Undeuterated controls' Pearson dispersion in curve-bound bins below the onset (K-independent): mean r²/v 1.31, 1.43, 0.88 for tops below 3e4, 3e4 to 1e5, 1e5 to 4e5; 4.6 above 4e5, the known distortion region (repro_02a). The counting plus proportional curve is the right size there.
11. k-means start keeps the mean (HISTORY 176): the K = 1 start's n·p is within q01 −0.03, q99 +0.09 D of the centroid; beyond 1 D in 0.05 % (repro_11c).
12. Determinism and min_population: a run repeated with the same seed, device and batch is bitwise identical (repro_04d); seeds are keyed per measurement by identity (measurements.py:258-281). A K with any share below 0.05 is rejected for the criterion only (models.py:227, 244-250); shares are A_k/ΣA of normalised components.

NOT CHECKED, AND WHY
- The per-scan cut on real data (HISTORY 452-454, 462-464) and its measured response: no cut in the tutorial; the Orbitrap bundles were not loaded for lack of time (S1-11 is from reading only).
- The "2 of 4,177 spectra change K across batch compositions" claim: needs the population test's null rerun (GPU, about 30 min per run). Only the observed statistic's dependence was measured, against the stored null.
- Whether bootstrap errors cover the seed spread (S1-4) and the identifiability spread (S1-5): the bootstrap is outside S1.
- GPU reruns: none; the GPU against CPU comparison uses the stored GPU fits.
- Truth scoring of the known-answer set (compare_solution.py): not run; the set was used for seed stability only. Its bundle (arm3m_real/known_answer/results_built) loads with the pinned code.
- Ac- N-termini, modified residues, Hex sites and fragment amide rules: read, not exercised.
- Literature: no new claims; references to the addendum are to its text as written, not re-verified against the PDFs.

## Choosing the number of populations (S2)

### Reviewer's summary and notes

SUMMARY
- 16 findings. ERROR 5 (High 2, Medium 2, Low 1); UNSUPPORTED 4 (High 1, Medium 3); GAP 1 (Medium); LIMITATION 6 (Medium 3, Low 3). 14 CONFIRMED, 2 PLAUSIBLE. Plus 12 CHECKED-CORRECT items.
- Most important 1 (S2-1): the test's p-value is not calibrated on real one-population spectra. On the tutorial data, 21 % of undeuterated and 30 % of fully deuterated control spectra, and 24 % / 31 % of control sets, have p < 0.01 (down to 1e-104). The ~1 % control rate comes entirely from the post-hoc rules.
- Most important 2 (S2-2): the shape library is a step function of brightness. Across its 729,000 edge on the tutorial, control spectra at K >= 2 (self) go from 23 % to 0 %, and labelled sets at two from 45 % to 12 %.
- Most important 3 (S2-3): the gamma tail from 20 draws has an actual size of 2.2-2.7 % at nominal 1 % (sets 3.3 %), 5.8 % at the two-against-three step, and its far-tail p-values are not probabilities (a truly one-population simulated spectrum got p = 6e-60).
- All experiments ran on the built pinned code, CPU float32, on the tutorial bundle. Evidence folder: `(evidence folder)/S2/` (index in `README_S2.txt`).

Paths below are relative to the pinned source tree. "Tutorial" means the published tutorial data, bundle `shared/tutorial_8fc9f67`.

### High

#### S2-1

- **category:** UNSUPPORTED
- **severity:** High
- **status:** CONFIRMED
- **where:** `docs/guide/population-test.md:17-19` ("set so that a single population is called two about once in a hundred times") and `:35`; `docs/ANALYSIS.md:584` ("Calibration on simulated single populations: about 1 % called two (HISTORY 139)"); `src/hxex/population_test.py:592-685` (what the null draws); `src/hxex/analysis/set_test.py:438-439` (p printed to 1e-300)
- **evidence:** 
- Controls hold one population by construction. Tutorial, step 1 (`repro_03_controlsets.py`, `repro_13_rules.py`):

| | n | p < 0.01 | p < 1e-10 | decided K >= 2 |
|---|---|---|---|---|
| Undeuterated spectra | 517 | 21.1 % | 10.4 % | 1.0 % |
| Fully deuterated spectra | 424 | 29.7 % | 16.7 % | 4.7 % |
| Undeuterated sets (tested) | 180 | 24.4 % | n/a | 1.1 % |
| Fully deuterated sets (tested) | 134 | 31.3 % | n/a | 0 % |

- Set p-values in controls: median of the lowest decile 5e-21 (undeuterated), minimum 2e-104 / 1e-175.
- K-independent cause 1 (`repro_05_tailbins.py`): in bins where the K = 1 fit predicts < 0.5 % of the top, the null draws z ~ N(0,1). Real undeuterated controls there have |z| > 3 in 10.3 % of bins (expected 0.27 %), z > 5 in 4.3 %, only 17 % negative, mean z² 5.1. Fully deuterated: 20.5 %, 8.9 %, mean z² 26. The sum of z² in those bins is 0.6 (median) for controls with p >= 0.01 against 38 for those with p < 0.01.
- K-independent cause 2 (`repro_09_independence.py`): the real statistics of one control ion's replicates are strongly dependent (see S2-5), which the null does not have.
- The "about 1 %" in ANALYSIS.md cites HISTORY 139: a prototype with another noise model, before the build.
- On data drawn exactly as the null draws them, the built test does not hold 1 % either (S2-3).
- **action:** state. Do not describe the test as having a 1 % false-positive rate, and do not quote p-values as probabilities that a peptide has one population. Suggested wording: "The p-value is computed against simulated one-population spectra with the run's measured noise and shape misfit; real control spectra exceed it at p < 0.01 in 21-31 % of cases (tutorial data), mostly through signal in bins the peptide does not reach, so the decision also requires a minimum size and separation of the added population; the resulting rate on control sets is reported per run." Correct `population-test.md:17-19` and `ANALYSIS.md:584`.

**Second check (independent, claim B-1):**

**B-1. VERDICT: REPRODUCED** (b1.py, b1.log)
- Control spectra with step-one p < 0.01: undeuterated 109/517 = 21.1 %, fully deuterated 126/424 = 29.7 %.
- Decided K >= 2 (self): 5/517 = 1.0 % and 20/424 = 4.7 %. Every other significant spectrum (104 and 106) fails `large_enough` (min_population / min_peak_sd).
- Control sets (default `[analysis.filters]`, 185 + 185 sets): p < 0.01 in 43 undeuterated and 42 fully deuterated sets, which is 23.2 % / 22.7 % of all sets and 24.0 % / 31.3 % of the tested ones. Smallest set p: 1.0e-141 and 1.2e-175.
- Decided K >= 2 sets: 1/185 = 0.5 % undeuterated, 0/185 fully deuterated. The 42 + 42 significant sets left at one: 35 + 40 by size, 7 + 2 with the 0.5 D close-split note.
- Not tested: 51/185 = 27.6 % of fully deuterated sets (6/185 undeuterated). 164 of 416 used fully deuterated spectra are held out above max_fD at step one.
- Tail bins (K = 1 prediction < 0.5 % of its tallest bin; z with the null's own sd at the prediction): |z| > 3 in 10.1 % of 2,763 undeuterated bins and 20.7 % of 3,602 fully deuterated bins, all positive. Unflagged spectra give the same (9.9 % / 21.4 %). 22 % / 30 % of control spectra have at least one such bin.
- Corrections:
  - The claim's 24 % / 31 % is of tested sets; of all control sets it is 23 % / 23 %.
  - "Nearly all positive" is by construction: observed >= 0, prediction about 0, and the sd is floored at 0.5 % of the top, so z cannot go below about -1. The excess is still real against the Gaussian's one-sided 0.13 %.
  - The bins at >= 5 % of the top are also over-dispersed (|z| > 3 in 6.5 % undeuterated, 2.9 % fully deuterated), so the tails are not the only source.

Decision: reword, no change of method. The p-value is evidence against one clean envelope; the size rules make the decision; the rate is stated as control sets decided two, per run. The controls' small p-values are largely other signal in the spectrum, not the fit.

#### S2-2

- **category:** ERROR (method)
- **severity:** High
- **status:** CONFIRMED
- **where:** `src/hxex/misfit.py:202-228` (`band_of` / `draw_band`: one band per spectrum by its tallest bin, no interpolation); `src/hxex/shape_library.py:117-148` (factor-of-three bands) and `:283-285` (median / MAD variance "beyond counting", clipped at 0); `src/hxex/population_test.py:643-655`
- **evidence:** 
- Tutorial library (`hxex info`, 528 controls): the five bands below 729,000 have smooth variances (0, 0, 0) and per-bin sd 0. Band 729,000-2,187,000 (58 controls) has top sd 8.0 %, skew 3.0 %, per-bin 5.1 %. Band above 2,187,000 (27 controls) has 8.0 %, 2.6 %, 10.9 %.
- Across the 729,000 edge on the tutorial (`repro_07_bandedge.py`):

| | 560,000-729,000 | 729,000-950,000 |
|---|---|---|
| Null mean (labelled spectra, median) | 2.8 | 45 |
| Control spectra, p < 0.01 | 31 % (n = 61) | 1.8 % (n = 55) |
| Control spectra, K >= 2 (self) | 23.0 % (14/61) | 0 % (0/55) |
| Labelled spectra, K >= 2 (self) | 44.8 % (n = 192) | 7.9 % (n = 177) |

- Labelled sets by median top: 44.6 % at two for 420,000-729,000 (n = 83 tested) against 11.9 % for 729,000-1,260,000 (n = 59).
- Control spectra at K >= 2 (self) rise inside the band below the edge: 0.7 % (243,000-420,000), 6.8 % (420,000-560,000), 23 % (560,000-729,000). The misfit grows with brightness within the band, but the band's median-based variance is 0 because most of its 112 controls are dimmer.
- Without the library (`repro_06_retest.py 0 0 bright 500`, same fits): for tops >= 729,000, labelled spectra at K >= 2 (self) go from 9.0 % to 69.8 % (n = 212), and controls from 0 % to 16.7 % (n = 60). Below the edge nothing changes (41.3 % to 42.5 %). Every decision above the edge therefore rests on a library from 58 + 27 controls.
- Simulation with truth one population (`repro_12_misc.py`): spectra whose parent top is 600,000-900,000 give p < 0.01 in 8.6 % (28/324) and p < 1e-6 in 5.2 %, against 1.9 % and 0 at tops below 600,000. Caveat: my generator takes the misfit from the parent's band and the test takes the band of the redrawn top, so part of this is the generator; it shows what the step implies for an envelope carrying the upper band's misfit just under the edge.
- **action:** fix and validate. Make the library a continuous function of brightness (interpolate band values in log brightness between band centres, or a running window of the nearest N controls). Size the variance so that a band whose brighter half deviates does not read 0. Then repeat `repro_07` (controls at K >= 2 by fine brightness bins must show no step) and the control-set check. Until then state: "the misfit allowance changes in steps of a factor of three in brightness; decisions for spectra near a step are not comparable across it".

**Second check (independent, claim B-2):**

**B-2. VERDICT: REPRODUCED** (b2.py, b2.log; library read from manifest.json)
- Stored library: the five bands below 729,000 all have smooth variances (0, 0, 0) and perbin_sd 0. Band 729,000 to 2,187,000: perbin_sd 5.1 %, smooth sd sqrt(0.0064) = 8.0 % and 3.0 %. Band above: perbin_sd 10.9 %, smooth 8.0 % and 2.6 %.
- Code: `band_of` is a step lookup by tallest observed bin with no interpolation; variances are `clip(MAD² - median counting, 0)` (shape_library.py 284-285).
- Either side of the edge (560,000 to 729,000 against 729,000 to 950,000):

| | below | above |
|---|---|---|
| null mean of T, controls (median) | 1.2 | 7.9 |
| null mean of T, fully deuterated | 3.0 | 33.5 |
| null mean of T, labelled | 2.8 | 45.2 |
| control spectra at K >= 2 (self) | 14/61 = 23 % | 0/55 = 0 % |
| fully deuterated alone | 48 % | 0 % |
| labelled at K >= 2 | 45 % (n 192) | 8 % (n 177) |
| labelled with p < 0.01 | 54 % | 8 % |

- Rise inside the band below the edge, controls at K >= 2: 1 % (243,000 to 350,000), 2 %, 8 %, 23 % (560,000 to 729,000). Fully deuterated: 3, 6, 16, 48 %.
- No correction to size. Aside: a library I recomputed from all stored control fits (a slightly different control selection, 540 against 528) gave band-6 smooth variance 0.0028 against the stored 0.0064, so the median/MAD sizes are sensitive to which controls enter.

Decision: wait for the tutorial rerun on saturation-corrected data (needs the owner's go); if the step at a band edge remains there, make the allowance continuous in brightness.

#### S2-3

- **category:** ERROR (code differs from the cited method; reported p-values wrong)
- **severity:** High for reported p-values, Medium for the size
- **status:** CONFIRMED
- **where:** `src/hxex/population_test.py:256-270` (`gamma_tail`), `:119` (simulations = 20), `:442-457`; `src/hxex/analysis/set_test.py:527-529`; accepted addendum parts C and H (cite McLachlan's rank-based size "α = 1 − j/(K + 1)", "size holds at small K"; they never mention the gamma tail; quotes as given in the addendum, not re-read by me)
- **evidence:** 
- hxex does not rank T among its B simulations (which at B = 20 cannot resolve below 1/21 = 0.048). It moment-matches a gamma to 20 draws and extrapolates to 0.01 and far beyond, so McLachlan's size property does not apply.
- Gamma form alone (`repro_01_longnull.py`, `repro_01b`; 48 tutorial spectra across all 7 bands, 1,536 draws each, no failed refit): with moments from all draws the actual size at nominal 0.01 is 0.96 % (range 0.59-1.56 %), also for nulls with 45-64 % zeros. The form is adequate near 0.01.
- With moments from 20 draws, as built: mean actual size 2.2 % (per-spectrum means 1.8-3.4 %). A single 20-draw null has actual size from 0.07 % (5th percentile) to 7.4 % (95th); 24.5 % of nulls exceed 3 %, 11.6 % exceed 5 %, and 16 % are below 0.3 %.
- End to end with known truth (`repro_02_truthnull.py`, seeds 1-4; K = 1 fits of whole tutorial peptides redrawn exactly as `simulate_null` draws them, then fitted and tested):

| | n | p < 0.01 | p < 1e-3 | K >= 2 with size rules |
|---|---|---|---|---|
| All spectra | 3,248 | 2.68 % (95 % CI 2.15-3.29) | 1.17 % | 1.88 % |
| Parent top < 600,000 | 2,214 | 1.94 % (1.41-2.61) | 0.45 % | 0.90 % |
| Parent top >= 900,000 | 710 | 2.25 % (1.29-3.63) | 0.70 % | 2.25 % |
| Sets | 912 | 3.29 % (2.23-4.66) | 1.10 % | 2.19 % (1.34-3.37) |

- Away from the band edge, p < 1e-3 occurs 4.5 to 7 times too often. The smallest p for a truly one-population spectrum was 6e-60.
- Reported p at a fixed statistic, over redraws of the 20: where the true p is 0.01, the 90 % band is 10^-3.6 to 10^-1.4; at true 0.001, 10^-5.3 to 10^-1.9; at T = 3 x the 99th percentile, 10^-13 to 10^-4 (widest spectrum: 17 decades).
- Redraw on real data (`repro_06_retest.py 1 1 pep 900`, seed 1 against stored seed 0, same fits): p < 0.01 differs for 30/914 spectra (3.3 %), which is 9.4 % of the spectra significant under either seed. K (self) differs for 2.1 %. Sets: p < 0.01 differs for 9/276 (3.3 %), K for 5/276 (1.8 %). Stored p in 1e-10..1e-4 moves by -7.4 to +4.3 decades (90 % band); below 1e-10 by ±50 decades.
- "At 20 the sets' verdicts agree with 100 simulations on 97-99 %" (`population_test.py:104-105`, HISTORY 161-162) was measured on a prototype with an earlier noise model, on private data and the Orbitrap digest.
- **action:** 
- Fix reporting: print no p below about 1e-3. Suggested wording: "p < 0.001 (gamma tail fitted to 20 simulations; smaller values are not resolved)". Drop exponents such as 1e-85 from `set_words`, reason texts, tables and the guide's worked examples.
- State the measured size: "at nominal 0.01 the simulated-null test rejects 2-3 % of spectra and about 3 % of sets drawn from its own null (20 simulations)".
- Validate or fix the size: more simulations where the 20-draw p falls in about 0.0005-0.05 (a sequential top-up to 100-200 draws would cut both size error and flips), or a critical value that allows for moment uncertainty. Amend the addendum: the test is a moment-matched gamma approximation to McLachlan's bootstrap LRT, with these measured properties.

**Second check (independent, claim B-3):**

**B-3. VERDICT: REPRODUCED, with (iii) somewhat larger than claimed** (nullsim.py, b3a.py, b3c.py, b3d.py and logs)
- Premise confirmed: `gamma_tail` on the mean and ddof-1 variance of the 20 draws is the only p-value route (population_test.py 256-270, 442-463); no rank is used.
- Method: 120 tutorial spectra (60 below and 60 above 729,000), 1,000 null draws each, made exactly as `simulate_null` makes them (same seeds; my batched version matches the stored draws).
- (i) Moments from 500 draws, size measured on the other 500: 1.11 % (se 0.05) at nominal 1 %; 1.03 % below the edge, 1.19 % above. Nominal 5 % gives 5.0 %, nominal 0.1 % gives 0.10 %.
- (ii) Moments from 20 draws (3,000 random subsets per spectrum): mean actual size 2.39 % (2.08 % below, 2.71 % above); median 1.5 %. Single 20-draw nulls: 1st to 99th percentile 0.0 to 12.8 %; 5 % of them have size < 0.1 %, 6.5 % have size > 7 %, 28 % have size > 3 %. Nominal 0.1 % gives 0.69 % actual; nominal 5 % gives 7.1 %.
- (iii) All 3,874 step-one nulls redrawn with seeds 1 and 2 on the same fits, step two as stored:

| comparison | spectra p < 0.01 flips | self K changed | sets p < 0.01 flips | set K changed |
|---|---|---|---|---|
| stored vs seed 1 | 4.8 % | 2.6 % | 4.7 % | 1.9 % |
| stored vs seed 2 | 4.7 % | 2.5 % | 4.2 % | 1.9 % |
| seed 1 vs seed 2 | 5.2 % | 2.9 % | 3.6 % | 1.3 % |

  For p < 1e-6 (968 spectra): median move 7.7 decades, 75 % move more than 3 decades, 43 % more than 10. Stored p between 1e-30 and 1e-15 becomes 1e-53 to 1e-8 (5th to 95th percentile). Sets with p < 1e-6: median 8 decades.
- (iv) presets.py: `maximum` is `_COMPLETE_RUN` with only `bootstrap.n_boot` = 100; `population_test` stays `{null: simulated, decide_up_to: False}`, so simulations stay 20.
- Correction: "about 3 %" fits the share of decided K that changes (2.5 to 2.9 % of spectra, 1.3 to 1.9 % of sets). The share whose p crosses 0.01 is about 5 % of spectra and about 4 % of sets.

Decision: print p no smaller than the simulations resolve; measure what more simulations cost in run time and what they gain. Expected outcome: 20 stays, with its limits stated clearly.

### Medium

#### S2-4

- **category:** ERROR (size of the step) / LIMITATION (meaning of K = 3)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** `src/hxex/population_test.py:305-323` (`steps_K`), `:648-655` (misfit applied to the K-fit mixture as a whole via `envelope_positions(curve)`, `src/hxex/misfit.py:295`); `docs/guide/population-test.md:50`
- **evidence:** 
- Truth at most two populations (`repro_02_truthnull.py 11 330 2 3`, `repro_02c`; K = 2 fits of 331 tutorial spectra redrawn as the null draws them, fitted K 1-3, both steps tested):

| | step-2 p < 0.01 | K = 3 selected |
|---|---|---|
| All spectra (n = 327) | 5.8 % (95 % CI 3.5-8.9); p < 1e-3 in 3.7 % | 1.2 % (4/331) |
| Truth two well apart (>= 2 D, minor >= 0.15; n = 71) | 7.0 % | 5.6 % |
| Sets (n = 90) | 5.6 % | 1/90 |

- This is the direction and size of McLachlan and Peel's measured plug-in bias for g0 = 2 (as quoted in the accepted addendum, §6.7.1: Type I 4 % at nominal 1 %), plus the 20-draw effect of S2-3.
- Misfit placement (same spectra and seed, each population carrying the controls' single-envelope misfit on its own envelope positions; `... 2 3 percomp`): step-2 p < 0.01 rises to 8.9 % overall and to 23.3 % (17/73) against 8.2 % (6/73) for tops >= 900,000; K = 3 rises to 12.3 % against 5.5 % there; sets at three 3/90 against 1/90. The library is measured on single envelopes but drawn along the whole mixture at K >= 2, which is not what was measured.
- The stepwise sequence itself is sound (see CHECKED-CORRECT 4); the problem is the level of step 2.
- What K = 3 means: private simulation on built code cab949e (`analysis_examples/k3_step`, 2,280 sets per variant): a continuous spread of deuteration (beta-binomial, 1.6-2 x binomial width) reads three in 74-100 % of sets; true three-population sets are found 46-54 %. One-population sets read two in 0.7 % (clean) and 5.9 % + 0.6 % at three (with the benchmark-type misfit).
- **action:** state. Suggested wording: "K = 3 means that two binomial populations plus the run's measured misfit do not describe the envelope; a broad continuous distribution of deuteration reads the same way. The two-against-three step rejects about 6 % of two-population spectra at nominal 1 % in simulation." Validate with more seeds and more draws at step 2, and draw the misfit per population for K >= 2 nulls or justify the mixture-wide form.

**Second check (independent, claim B-4):**

**B-4. VERDICT: PARTLY** (b4.py, b4_any.py, b4a.py, b4b_a.py, b4c.py and logs)
- Method: one child per parent, drawn from the parent's stored K = 2 fit exactly as `simulate_null` draws; each child fitted as a run fits (`fit_models` with the run's noise curve, K 1 to 3) and tested by `population_test` with the run's settings.
- Parents the test itself reads at two (labelled, selected K = 2): step-two p < 0.01 in 13/448 = 2.9 % (exact 95 % interval 1.6 to 4.9 %). The child's T is above all 20 of its own draws in 5.6 % (4.8 % expected). This matches the 20-draw gamma inflation of B-3 (about 2.4 %) and shows no extra mis-calibration; 6 % is outside the interval.
- Parents read at one (selected K = 1, any role): 29/447 = 6.5 % (4.4 to 9.2 %), T above all 20 draws in 8.7 %. This reproduces the claimed 6 % and is a real null mismatch.
- Where that excess comes from: parent K = 2 fits whose minor share is below 5 % give 21/190 = 11 %; share >= 5 % gives 8/257 = 3.1 %. Separation above 2 D gives 9.7 % against 2 to 4 % closer in.
- Control check: children of K = 1 fits give step-one p < 0.01 in 3/300 = 1.0 %.
- What the sample resolves: about 450 per group separates 3 % from 6.5 %, and both from 1 % only marginally for the first group (lower bound 1.6 %).
- Corrections:
  - The 6 % holds for generators with a faint (< 5 %), far minor component, the typical K = 2 fit of a one-population spectrum. For K = 2 fits of spectra decided at two, where step two actually decides, it is about 3 %.
  - The stated cause is not supported here: 24 of the 29 rejections are children below 729,000, where no random misfit is drawn (only the fixed mean shape). Above the edge it was 5/98 and 0/84. I did not isolate the mechanism further.

Decision: no change of method. The fitted components stand for underlying states that cannot be resolved further, at every number of populations; no claim is made about separate states against a continuum. Whether the sensitivity at three comes from three components sharing one deuterium range is not measured: it joins the evaluation of S1-5.

#### S2-5

- **category:** UNSUPPORTED (independence in the set test)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** `src/hxex/analysis/set_test.py:481-529` (sums of T, mean, variance, plus covariance of stored draws only); `docs/guide/population-test.md:341-350`
- **evidence:** 
- `repro_09_independence.py`, tutorial control sets, tops below 729,000 where the stored null draws of replicates are independent (mean correlation −0.02): the real p-values of replicates of one control ion have Spearman 0.66 (545 pairs). Both replicates have p < 0.01 in 22.2 % of pairs against 9.7 % if independent.
- At tops >= 729,000: real 0.82 against null 0.84 (the shared draw covers it there). Charge states of one peptide (different ions, treated as independent): real 0.39 against null −0.01 (80 pairs).
- Whatever makes a real control significant is reproducible across replicates and charges, so the summed statistic grows linearly while the null variance grows as for independent draws. This is why control sets reach p = 1e-104.
- On data that follow the null model, the set test behaves as the spectra do (3.3 % at nominal 1 %, S2-3).
- **action:** state. `set_test_K` claims: "the summed evidence of the set's spectra exceeds what independent one-population spectra with the run's noise and shared misfit would give, and the added population is large and separate enough". The set p-value is not a combined probability on real data, because reproducible signal (another species, strays, misfit the library does not hold) adds up across replicates and charge states. Also say that charge states are treated as independent.

Decision: state, as recommended.

#### S2-6

- **category:** GAP
- **severity:** Medium
- **status:** CONFIRMED
- **where:** `src/hxex/population_test.py:292-302` (`large_enough`); `src/hxex/analysis/set_test.py:73` (`MIN_SEPARATION`), `:202-227` (`above_max_fd`); HISTORY 212, 457, 469, 178-179; `src/hxex/dependability.py:36` and `:262-289`
- **evidence:** 
- The rules are part of the decision (`steps_K`: reject only if p < α and large enough), so they can only remove rejections. Because p is not calibrated (S2-1), they are the operative error control.
- Tutorial sets, one rule removed at a time (`repro_13_rules.py`; sets at two or more / sets tested):

| | Undeuterated | Fully deuterated | Labelled |
|---|---|---|---|
| As built | 2/180 (1.1 %) | 0/134 (0 %) | 177/629 (28.1 %) |
| No size rule | 44/180 (24.4 %) | 42/134 (31.3 %) | 320/629 (50.9 %) |
| Share >= 0.10 alone | 1/180 | 0/134 | 176/629 |
| No 0.5 D rule | 8/180 (4.4 %) | 1/134 | 199/629 (31.6 %) |
| No max_fD hold-out | 1/186 | 13/186 (7.0 %) | 214/743 (28.8 %) |
| None of the three | 57/186 (30.6 %) | 69/186 (37.1 %) | 418/743 (56.3 %) |

- The 0 % of fully deuterated control sets comes from the max_fD hold-out: 52 of 186 such sets (28 %) are not tested at all, and without it 7.0 % read two. That guard acts only near full deuteration, so the fully deuterated rate is not the rate that applies to mid-range labelled sets. 114 of 743 labelled sets (15 %) are also "not tested" and take K = 1 values.
- Provenance of the thresholds: 0.10 was the owner's choice, later "justified" on a noise simulation (HISTORY 212, one seed, older noise model). The 0.5 D rule was chosen as "the knee" on the control sets of the intact-peptide benchmark and the tutorial (HISTORY 457). `min_peak_sd` 10 and floor 0.05 were "matched to the 0.10 limit's rate on the real Q-TOF control sets" of benchmark, tutorial and the noisy set (HISTORY 469, one seed). max_fD 1.1 is a percentile of fully deuterated controls of two datasets.
- The control-set rates quoted in the guide, the dependability record ("expected 1 to 2 %", raised above 5 %) and the addendum are the same datasets' control sets, so they are in-sample.
- The only dataset not used for tuning the rule forms, the Orbitrap digest (MSV000094510), reads 11.1-13.5 % (HISTORY 469; attributed to other species).
- The dependability check is also circular in a second way: the null's misfit is measured from the same controls whose sets it then judges.
- **action:** validate. (1) Report the control-set rate on at least one dataset that played no part in choosing 0.10 / 0.5 D / 10 sd / 1.1, or cross-validate by peptide (thresholds from half the peptides' controls, rate on the other half). (2) In a paper call the rules empirical filters chosen on control sets and give the table above. (3) Report undeuterated and fully deuterated rates separately, with the share of sets not tested, and say the fully deuterated rate is protected by the max_fD hold-out.

Decision: validate: the Orbitrap digest as the dataset that set no threshold, a split by peptide on the tutorial, and the undeuterated and fully deuterated rates given separately with the share not tested.

#### S2-7

- **category:** UNSUPPORTED (quick look and criterion-alone route)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** `docs/guide/population-test.md:264-269` ("agrees with the full test for about 96 %", screen "about a third of the spectra") and `:278-280`; `src/hxex/population_test.py:46-47`, `:110-111`; `docs/guide/presets.md` (quick: "see which peptides have two populations"); `src/hxex/fit/models.py:139-142`; `src/hxex/model/mixture.py:634-641`
- **evidence:** 
- Tutorial, stored fits tested with `null = "chi_square"` (`repro_11_quicklook.py`):

| K >= 2 | Simulated test | Chi-square reference | BIC alone |
|---|---|---|---|
| Undeuterated control spectra | 1.0 % | 4.6 % | 10.6 % |
| Fully deuterated control spectra | 4.7 % | 11.3 % | 16.3 % |
| Labelled spectra | 23.9 % | 37.9 % | 45.6 % |
| Undeuterated control sets | 1.1 % | 5.0 % (9/180) | n/a |
| Labelled sets | 28.1 % | 41.2 % | n/a |

- Chi-square agrees with the simulated set K for 84.7 % of labelled sets (88.9 % of all sets), not 96 %. Chi-square puts 9 sets at three against 1.
- By brightness (`repro_07`): BIC reads control spectra at K >= 2 in 14.5 % / 18.9 % / 36.8 % / 32 % / 73 % of the five bins from 729,000 upwards, against 0 % for the simulated test.
- Under hxex's own null model (truth-known runs, `repro_02b`, `repro_12`): where the library has no random part (tops < 600,000) the chi-square(3) reference has actual size 0.8-1.3 % (null T mean 2.6-2.8, variance 6.7, close to 3 and 6) and BIC a false K = 2 rate of 2.5-2.7 %. Where it has one (>= 900,000), chi-square rejects 75.6 % and BIC 77.3 % of one-population spectra.
- The "96 %" and the `decide_up_to` agreement counts were measured before the current noise model (HISTORY 162, 169) and partly on private data.
- With the default per-bin noise the screen fits every K (`models.py:139-142`: no floor when `prep.noise` is set), so the guide's "skips about a third" and the "31 % saved, 99.1 % unchanged" figures do not describe a default run.
- The criterion is 3K ln(N bins) + 2 x weighted SSE/2, with prediction-dependent variances and no log-variance term: a penalised quasi-deviance, not a likelihood BIC.
- **action:** state and fix the docs. Chi-square reference and BIC: "no stated false-positive rate; on the tutorial controls 5 % of undeuterated control sets (chi-square) and 11-16 % of control spectra (BIC) read two, far more for bright spectra, because neither allows for the shape misfit". Replace "about 96 %" with the measured 85-89 % or re-measure. Say the screen has no effect with per-bin noise. In `presets.md`, tell users that `quick` over-reads two populations in bright spectra. The presets' test settings themselves are described correctly (CHECKED-CORRECT 9).

Decision: measure again on the built code and correct the guide.

#### S2-8

- **category:** LIMITATION (multiplicity)
- **severity:** Medium
- **status:** CONFIRMED (not stated anywhere: grep of `docs/guide/*.md`, `ANALYSIS.md`, `PLAN.md` for multiplicity / false discovery finds nothing)
- **where:** `docs/guide/population-test.md` (whole page); `docs/guide/statistics.md`
- **evidence:** 
- Every spectrum and set is tested at 0.01 with no multiplicity control.
- Tutorial, using its own control rates: sets at 1.1 % / 0 % (pooled 2/314 = 0.6 %) applied to 629 tested labelled sets gives about 4-7 false among 177 at two (2-4 %).
- With the 2.2 % measured on truth-known sets (S2-3), about 14 false (8 %).
- With the 2-3 % control rates of the other Q-TOF datasets (private; benchmark 0.6-3.1 %, noisy set 1.5 / 3.8 %, code at HISTORY 461), 13-19 false (7-11 %).
- With the Orbitrap digest's 11-13.5 %, most of the two-population sets of a run with a similar underlying rate could be false.
- Spectrum level (self): control rates 1.0 % / 4.7 % applied to 2,933 labelled spectra give about 30-140 false among 701 (4-20 %).
- These control rates are in-sample (S2-6) and brightness-dependent (S2-2).
- **action:** state. Suggested wording: "Decisions are made per spectrum and per set at a fixed level without multiplicity adjustment; with the control-set rate r of a run, about r x (number of sets) of the two-population sets are expected to be false (tutorial: about 4-14 of 177)." Have `hxex info` or `analyse` print that expected count beside the control-set rate.

Decision: no correction. `hxex info` prints the expected number of false two-population sets beside the control-set rate.

#### S2-9

- **category:** ERROR (code differs from the guide)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** `src/hxex/analysis/set_test.py:462-478` and `:512-527`; `docs/guide/population-test.md:349-350` ("Without a measured misfit the covariances are 0 and the spectra count as independent")
- **evidence:** 
- The covariance of the 20 stored draws is added for every replicate pair, whether or not their draws share anything. Where the library has no random part (all tutorial bands below 729,000) the draws are independent by construction and the term is pure estimation noise.
- `repro_10_covnoise.py`, 711 tutorial sets wholly below 729,000: variance with the term over the independent sum has median 1.00, 5th-95th percentile 0.62-1.40, range 0.32-1.92. The set's log10 p moves by −1.1 to +0.6 (90 % band, sets with p in 1e-6..0.1). p < 0.01 changes in 12 sets and K in 1.
- If the summed covariance were negative enough, `max(v + 2cov, 0)` gives 0 and `gamma_tail`'s flat branch returns p = 0 or 1; not observed (minimum ratio 0.32).
- **action:** fix. Add the term only for pairs whose band has a random shared part (`variances` or `perbin_sd` > 0 with shared share > 0), or shrink it; else make the guide say what the code does.

**Second check (independent, claim B-5):**

**B-5. VERDICT: REPRODUCED** (b5.py, b5.log)
- Code: `_one_set` adds `2 * _ion_covariance(draws)` for every step and set whenever stored draws exist, with no condition on the band (set_test.py 512-527).
- In the bands below 729,000 the variances and perbin_sd are 0, so `misfit_draw` gives the same fixed mean shape whatever the ion generator: the replicates' draws are independent by construction. Measured: 2,304 replicate pairs, mean correlation -0.003 (se 0.005).
- 739 of 943 tested sets are wholly below 729,000; 617 of them have at least one replicate pair. Their null variance with the term over the independent sum: 5th / 25th / 50th / 75th / 95th percentile 0.61 / 0.82 / 0.97 / 1.16 / 1.41 (range 0.32 to 1.92).
- With the term set to 0: step-one p < 0.01 flips in 12 of the 739 below-edge sets; decided K changes in 1 of them (WT 79-89 at 30 min, one becomes two, p 0.017 against 0.0071).
- Over all sets 15 decisions change, but 14 of those have a spectrum at or above 729,000, where the term is intended (ratio there: median 2.6, 5th to 95th percentile 0.96 to 3.84).
- The guide sentence (population-test.md 349-350) is false for any simulated null: the sample covariance of 20 draws is always added.
- Correction: "a few set decisions change" should read "1 decided K and 12 p < 0.01 crossings among 739 sets" for sets wholly below the edge.

Decision: fix (analysis only): the covariance term only for pairs whose brightness band has a measured shared part.

#### S2-10

- **category:** LIMITATION (thin-band fallback and the set test)
- **severity:** Medium
- **status:** PLAUSIBLE. To confirm: a truth-known set simulation on the built code with a library of 5-19 controls per band and a shared misfit in the truth.
- **where:** `src/hxex/misfit.py:282-285` (a THIN band draws an independent per-bin misfit from the spectrum's generator only); `docs/guide/noise-model.md` "The brightness bands of the shape misfit"
- **evidence:** 
- By the code, replicates in a band with 5-19 controls get uncorrelated misfit draws, so the set null has no covariance. The measured shared share elsewhere is 0.87-1.0 (tutorial: 1.0 in every band).
- The accepted addendum, part D, reports for independent misfit draws: "the set test read 11-22 % of one-population sets as two in simulation (fitting study C1)". That was prototype code and private.
- The guide calls the missing shared share "the cautious side" (every draw shared), but for a thin band the draw is the opposite.
- **action:** state ("in a brightness band with fewer than 20 controls the set test treats replicates' misfit as independent, which can read one-population sets as two") and validate on the built code. Consider sharing the thin band's per-bin draw per ion.

Decision: a simulation of sets with known truth first; then, as an option, the thin-band draw shared per ion.

#### S2-11

- **category:** LIMITATION (spectrum-level K)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** `src/hxex/population_test.py:462-470` (`selected_K`: no separation rule, no max_fD hold-out); `spectra.csv` column `K`
- **evidence:** 
- Tutorial control spectra at K >= 2 (self): 1.0 % undeuterated, 4.7 % fully deuterated, and 23 % for tops 560,000-729,000 (S2-2).
- The decision flips with the seed for 2.1 % of spectra (S2-3).
- Private built-check records (code at HISTORY 461): control spectra at K > 1 3-9 %, and replicates of one ion agree on K in only 70-73 %.
- The 0.5 D close-split rule and the hold-out apply to sets only.
- **action:** state: "the per-spectrum K is a description of that spectrum's fit, not an inference; the set's K is the reported decision". Report the control-spectrum rates.

Decision: state, as recommended.

### Low

#### S2-12

- **category:** LIMITATION (library precision and transfer)
- **severity:** Low
- **status:** PLAUSIBLE. To confirm: bootstrap the controls of each band, rebuild the library, and re-decide the test; I measured only library on / off.
- **where:** `src/hxex/shape_library.py:283-340`; `src/hxex/misfit.py:68-70` (MIN_BAND 20, MIN_TABLE 5, MIN_REPLICATED 5)
- **evidence:** 
- Per band the library holds 3 median coefficients, 3 MAD-based variances, a per-bin sd, an excess, and up to two shared shares, from as few as 20 controls (tutorial bright bands: 58 and 27 controls, 21 and 9 replicated ions).
- By derivation, a MAD-based variance from n = 27 has a relative sd of about 2 x 1.17 / sqrt(2n) ≈ 32 %, and the null mean of T scales with it (null mean 2.8 against 45-300 with and without the random part).
- The misfit is assumed transferable from controls to labelled spectra of the same brightness (addendum part H, assumption 1).
- The known limits in the guide (tilt and width absorbed by the K = 1 fit, HISTORY 476; partly attenuated Waters spectra; other ions) are stated correctly as limits.
- **action:** state the number of controls per band and that the allowance for bright spectra carries roughly ±30 % uncertainty; validate by the bootstrap above.

Decision: validate: resample the controls and count the decisions that change.

#### S2-13

- **category:** LIMITATION (negative null draws)
- **severity:** Low
- **status:** CONFIRMED
- **where:** `src/hxex/population_test.py:648-655`
- **evidence:** the null draws symmetric Gaussian values, including negatives, in the 37 % of bins where the fit predicts < 0.5 % of the top. Real picked data are never negative (minimum 0 over 3,874 spectra) and only 10 % of such bins are exactly 0 (`repro_04_bins.py`). This is one side of S2-1's mismatch.
- **action:** state with S2-1.

Decision: state, as recommended.

#### S2-14

- **category:** ERROR (docs)
- **severity:** Low
- **status:** CONFIRMED
- **where:** `docs/guide/population-test.md:367-370` (worked examples "set p ≈ 7 × 10⁻⁶", "2 × 10⁻⁵"), `:102-103` ("p-value 6.9e-04"); `src/hxex/analysis/set_test.py:427-445`
- **evidence:** by S2-3 such values are not resolved by 20 draws; by S2-5 they are not probabilities for real sets.
- **action:** fix the wording with S2-3.

**Second check (independent, claim B-3):**

**B-3. VERDICT: REPRODUCED, with (iii) somewhat larger than claimed** (nullsim.py, b3a.py, b3c.py, b3d.py and logs)
- Premise confirmed: `gamma_tail` on the mean and ddof-1 variance of the 20 draws is the only p-value route (population_test.py 256-270, 442-463); no rank is used.
- Method: 120 tutorial spectra (60 below and 60 above 729,000), 1,000 null draws each, made exactly as `simulate_null` makes them (same seeds; my batched version matches the stored draws).
- (i) Moments from 500 draws, size measured on the other 500: 1.11 % (se 0.05) at nominal 1 %; 1.03 % below the edge, 1.19 % above. Nominal 5 % gives 5.0 %, nominal 0.1 % gives 0.10 %.
- (ii) Moments from 20 draws (3,000 random subsets per spectrum): mean actual size 2.39 % (2.08 % below, 2.71 % above); median 1.5 %. Single 20-draw nulls: 1st to 99th percentile 0.0 to 12.8 %; 5 % of them have size < 0.1 %, 6.5 % have size > 7 %, 28 % have size > 3 %. Nominal 0.1 % gives 0.69 % actual; nominal 5 % gives 7.1 %.
- (iii) All 3,874 step-one nulls redrawn with seeds 1 and 2 on the same fits, step two as stored:

| comparison | spectra p < 0.01 flips | self K changed | sets p < 0.01 flips | set K changed |
|---|---|---|---|---|
| stored vs seed 1 | 4.8 % | 2.6 % | 4.7 % | 1.9 % |
| stored vs seed 2 | 4.7 % | 2.5 % | 4.2 % | 1.9 % |
| seed 1 vs seed 2 | 5.2 % | 2.9 % | 3.6 % | 1.3 % |

  For p < 1e-6 (968 spectra): median move 7.7 decades, 75 % move more than 3 decades, 43 % more than 10. Stored p between 1e-30 and 1e-15 becomes 1e-53 to 1e-8 (5th to 95th percentile). Sets with p < 1e-6: median 8 decades.
- (iv) presets.py: `maximum` is `_COMPLETE_RUN` with only `bootstrap.n_boot` = 100; `population_test` stays `{null: simulated, decide_up_to: False}`, so simulations stay 20.
- Correction: "about 3 %" fits the share of decided K that changes (2.5 to 2.9 % of spectra, 1.3 to 1.9 % of sets). The share whose p crosses 0.01 is about 5 % of spectra and about 4 % of sets.

Decision: state, with S2-3.

#### S2-15

- **category:** LIMITATION (weights of the null refits)
- **severity:** Low
- **status:** CONFIRMED (and measured negligible)
- **where:** `src/hxex/population_test.py:638-641` and `:672-674`
- **evidence:** the null refits keep the real spectrum's `BinNoise` (the c² anchor at the real observed intensities, the floor from the real top) instead of rebuilding it from each simulated spectrum as the fitting routine would. Paired comparison, same draws and starts (`repro_08_weights.py`, 300 spectra x 8 draws, c = 3.4 %): mean T ratio 0.976-0.993, 99th percentiles within 2 %, share above 11.34 equal (14.5 % against 14.3 %).
- **action:** state in one clause; no fix needed at c of a few per cent.

Decision: state, as recommended.

#### S2-16

- **category:** LIMITATION (evidence base)
- **severity:** Low
- **status:** CONFIRMED
- **where:** `src/hxex/population_test.py:23-27`, `:46-47`, `:104-105`; `docs/guide/population-test.md:78-84`, `:356-357`; `docs/guide/noise-model.md:147`
- **evidence:** the numbers in these texts (power lost by the share limit, "2 to 4 points more", "5-7 % to about 1 %", "97-99 %", "4 of 4 and 14 of 16") come from private datasets, single-seed simulations and partly prototype or earlier-noise-model code (HISTORY 161-162, 169, 212, 457, 469). The tutorial numbers I reproduce on the built code: control sets 1.1 % / 0 %, and 4.4 % to 1.1 % for the 0.5 D rule on undeuterated sets.
- **action:** validate. For a paper, redo the cited rates with the released code on the tutorial data (the `repro_*` scripts give most of them) and on one public simulation, with seeds.

Decision: measure again on the built code and correct the guide.

### Checked and found correct; not checked

CHECKED-CORRECT
1. Null refits use the data's fitting routine (Q1). `simulate_null` copies the run's `FitConfig` (restarts, Adam steps, polish, nested starts, k-means after warm), refits K = 1..K+1, uses the same numeric units as the real fit, and gives every draw its own start seeds. The stored GPU draws are reproduced on CPU by the pinned code: 40 spectra x 4 draws, typical difference <= 0.01 in T, maximum 1.03 (`repro_00_timing.py`). No shortcut in steps, starts or K range. Differences found: S2-15 (negligible), the plug-in parameters (inherent), and one batch instead of the run's chunks (rounding).
2. Gamma form near 0.01 with good moments: actual size 0.96 % (0.59-1.56 %) over 48 spectra, including zero-inflated nulls (`repro_01b`).
3. Failed refits and MIN_DRAWS: 0 NaN draws in 73,728 (long nulls) and about 65,000 (truth runs). Tutorial bundle: 0 flat or failed at step 1, 12 flat at step 2 of 7,748 spectrum-steps.
4. Stepwise logic (`steps_K`, `decided_and_flag`): a fixed-sequence procedure that stops at the first non-rejection. P(K̂ > K_true) <= the level of the single step at K_true, so no within-spectrum multiplicity correction is needed (derivation: over-estimating K requires rejecting the true null at step K_true). The level of that step is what fails (S2-3, S2-4). Steps above `decide_up_to` only flag.
5. `statistic_of` (0 below the loss tolerance), `chi_square_moments` (3, 6), `large_enough`, and the set's mean share / median peak with close splits counted as 0 match the guide's formulas.
6. Variance + 2 x pairwise covariance within an ion equals the variance of draw-by-draw sums (algebra), so the build matches the addendum's part D for same-ion spectra. Different ions are independent by construction (separate seeds).
7. The shared per-bin leftover is aligned between replicates: every spectrum's bins start at 0 (3,874/3,874), though 528 of 1,141 replicated ions differ in bin count.
8. On data that follow its own model and away from band edges, the test with size rules reads two in 0.90 % of spectra (tops < 600,000) and 2.2 % (>= 900,000); sets 2.2 %.
9. `presets.py` against `presets.md`: quick = K 1-2 with the chi-square null and no bootstrap; bimodal = K 1-3, simulated, `decide_up_to = 2`; multimodal / maximum = every step simulated. The test settings match the guide table. (The bootstrap columns were not audited.)
10. In brightness bands without a measured random misfit, the null of T has mean 2.6-2.8 and variance 6.7, so the chi-square(3) stand-in for screened spectra (T = 0, mean 3, variance 6) is reasonable there and conservative.
11. The shape library switches bright decisions as designed: without it, bright controls read two in 16.7 % (self) against 0 % with it.
12. Tutorial control-set rates as built, 1.1 % (undeuterated) and 0 % (fully deuterated), reproduce on the pinned code, as does the guide's 0.5 D effect on the tutorial's undeuterated sets (4.4 % to 1.1 %).

NOT CHECKED, AND WHY
- Other datasets on the pinned code: the benchmark, the noisy set, the Orbitrap digest and the known-answer set were not rerun (their bundles come from older code; time). Their rates above are quoted from HISTORY and private READMEs with the code version noted (HISTORY 461 or cab949e), never as sole evidence.
- Power: not measured here. The only power numbers are private simulations (`k3_step`, `min_population`), one seed each.
- Per-scan-cut route: the null drawn and refitted through the cut was not exercised (the tutorial is a pre-summed format).
- Library precision (S2-12) and thin bands (S2-10): no library bootstrap and no thin-band set simulation; both left as PLAUSIBLE with the confirming experiment named.
- Primary literature: I did not re-read the PDFs. McLachlan 1987 and McLachlan & Peel 2000 are cited only as quoted in the accepted addendum, and I checked the code against those quotes.
- Residue tiers (Stouffer combination of set p-values clipped at ±3.09): outside my file list. They inherit S2-3 and S2-5, since set p-values are their input.
- Truth-known runs use the test's own generative model, with the run's noise curve and library taken as known (not re-measured from the redrawn controls). They measure the plug-in, 20-draw and gamma effects, not robustness to model error; S2-1 and S2-5 cover that on real controls.
- Sample sizes: the 5.8 % at step 2 rests on one seed (n = 327), and the per-population misfit comparison on 73 bright spectra.

## Uncertainty (error bars) (S3)

### Reviewer's summary and notes

SUMMARY
- 14 findings: ERROR 2 (1 High, 1 Medium); LIMITATION 9 (7 Medium, 2 Low); UNSUPPORTED 1 (Medium); GAP 1 (Medium); Low documentation 1. Plus 13 CHECKED-CORRECT items.
- Most important (1): the controls' error is added to each spectrum and then averaged over replicates as if independent, so species_uptake.csv fD_se understates the back-exchange-corrected error (tutorial data: median 1.29x, q90 1.81x too small); without a bootstrap the control error vanishes entirely.
- Most important (2): the controls' own errors are replicate scatter of 1-3 values only (smaller than the bootstrap says in 59 % / 33 % of UN / FD series), zero for a single replicate (28 of 195 tutorial series) and zero for run-level stand-ins.
- Most important (3): the bootstrap error is a repeatability error conditional on the fitted K, the model and the noise curve. It is calibrated when the model holds (se/sd 0.94-1.18), but too small by 1.1-3x under the misfit the bundle's own shape library reports, for K = 1 fits of two-population envelopes, and for close K = 2 populations; and the tutorial's counting scale b1 is known only to +-59 %.
- No citable, built-code calibration of the errors exists for pre-summed (SpecExport) data; the small-sample check I could make on the published tutorial data gives 1.1-2.0x.

Simulation used throughout ("the S3 simulation", repro_01): binomial mixture x the natural shape of a 10-amide 2+ tutorial peptide, 19 bins, noise var = (z b1 + c2 I) I with the tutorial bundle's b1 = 30.8, c2 = 0.00113, tallest bin 2e4 / 2e5 / 1e6 (tutorial tops: q5 9.8e3, median 2.2e5, q95 2.1e6); default FitConfig with the bundle's noise curve; bootstrap_by_k at K = 1 and 2, defaults (n_boot 20); 300 realisations per cell (150 at n_boot 100). "se/sd" = mean bootstrap se / sd of the estimate over realisations. Nominal coverage with 19 df: 0.670 (1 se), 0.935 (1.96 se).

### High

#### S3-1

- **category:** ERROR (the method is wrong; the code does what docs/ANALYSIS.md and the module docstrings state)
- **severity:** High
- **status:** CONFIRMED
- **where:** src/hxex/analysis/species.py:1071-1078 (correct_means(..., se=mean_se) per spectrum, control error inside each spectrum's se), :365-398 (_by_replicate, _combine: sqrt(sum se_i^2)/c, sqrt(max(mean(se_i^2), s^2)/n)); src/hxex/controls.py:1678-1693 (control_se, np.hypot with a NaN se); report/tables.py:327-334 (the per-spectrum mean_corrected_se, which is right for one spectrum).
- **evidence:** m0 and mFD are one pair of numbers per series, so their error is common to every replicate and time point of that series. The code puts it into each spectrum's se and then (a) divides it by sqrt(n_replicates) as if independent, (b) drops it whenever the replicate scatter s^2 exceeds mean(se_i^2) (the scatter cannot see a common-mode error), and (c) drops it without a bootstrap, because np.hypot(n/span * NaN, control_se) is NaN and _combine then uses the scatter alone (repro_02 part C: se -> nan while control_se alone = 0.0986).
 - repro_02 part A, Monte Carlo of the built correct_means + _combine with known truth (spectrum sd 0.03 D, bootstrap se taken as exactly right, 20,000 experiments): sd(fD)/mean fD_se = 1.08 (3 replicates, 3 control replicates, x at 0.86 of mFD), 1.16 (3, 2), 1.31 (4, 2), 1.58 (3, 1 control replicate); coverage of fD +- 1.96 fD_se 0.917, 0.894, 0.849, 0.767.
 - repro_02 part B, tutorial bundle (764 series x labelled times with measured controls): median fD_se as built 0.0050; with the control part common to the replicates 0.0070; ratio median 1.29, q75 1.59, q90 1.81; >1.25 in 53.5 %, >1.5 in 31.4 %; grows with time (4 s 1.11, 1 min 1.33, 30 min 1.38, 20 h 1.43); the scatter decides, so the control term is not in fD_se at all, in 53.8 %.
 - repro_02b: species_uptake.csv fD_se (written by the pinned hxex analyse) equals the formula above for 545 single-charge K = 1 rows (largest relative difference 5e-6).
 Consequences beyond the column: max_fD_se, charge_trend, the residue errors built from fD_se, and compare_peptides (Welch on replicate values plus delta_crit from replicate scatter) contain no control uncertainty, although each sample has its own controls (for S4/S5).
- **action:** fix. Carry the control part separately: combine the spectra's own (bootstrap) errors and the scatter as now, then add in quadrature the control error at the combined value, once per series (charge states have their own controls: sqrt(sum_z control_se_z^2)/c), and keep it when the bootstrap error is unknown. Until then state: "fD_se holds the controls' uncertainty only in part (divided by the square root of the number of replicates, and not at all where the replicate scatter is the larger term or no bootstrap was run); the control uncertainty is common to all time points of a series."

**Second check (independent, claim A-4):**

**A-4. VERDICT: REPRODUCED.**
- Code reading: `correct_means` returns `hypot(n/span*se, control_se)` per spectrum (line 1693). `_by_replicate` then gives `sqrt(sum se^2)/c`, and `_combine` gives `sqrt(max(mean(se^2), scatter)/n)`.
  - (a) the control part is divided by sqrt(n);
  - (b) it vanishes whenever scatter exceeds mean(se²);
  - (c) with se NaN the hypot is NaN, `_by_replicate` drops it, and scatter alone is used. Shown directly: se in = NaN gives se out = NaN while control_se is 0.0026.
- `a45.py`: records taken from `species._records` with default filters (the analysis's), with a spy on `correct_means` for each spectrum's control part. My recomputed reported fD_se equals `species_uptake.csv` in 934 of 1,109 K = 1 rows; the other 175 I take to be the rows whose average comes from the K = 2 description (not confirmed: the average_K breakdown in the script came out empty).
- Alternative: fit part combined as the code does, plus the control part carried as common to the replicates of a series (independent between charge-state series), added in full.
- Labelled time points (739 species × times): alternative / reported fD_se has median 1.29, mean 1.35, q90 1.80, max 2.13; never below 1. Restricted to the 564 rows equal to the CSV: median 1.32, q90 1.82.
- Control term absent (scatter rule used): 52.6 % of labelled species × times; 43.5 % with the control rows included.
- Wording corrections: the unit is species × time (charge states pooled), not series × time. Consequence (c) cannot be measured here because the bundle has a K = 1 bootstrap; it is shown by code and the direct call only. The ratio rests on the control se as stored, which A-5 says is itself often low.

Decision: fix, with its own evaluation first: one control term per series, added after the replicates are averaged, and included in comparisons between samples.

### Medium

#### S3-2

- **category:** ERROR (inconsistent with the stated rule "the larger of the bootstrap error and the replicate scatter")
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/controls.py:491-496 (_mean_se: values.std(ddof=1)/sqrt(n), no bootstrap), :758-759
- **evidence:** m0_se and mfd_se are the scatter of 2-3 K = 1 means (1-2 degrees of freedom) and never look at the bootstrap. repro_07, tutorial bundle: control se / bootstrap-implied se (sqrt(mean(se_i^2)/n) of the same control spectra): undeuterated q10 0.15, q25 0.44, median 0.85 (below 1 in 59 %, below 0.5 in 30 % of 190 series); fully deuterated q10 0.34, median 1.46 (below 1 in 33 %, below 0.5 in 15 % of 164). m0_se q10 is 0.001 D where the single-spectrum bootstrap se is 0.013-0.020 D (31 % of undeuterated K = 1 means sit at the 0 D bound, where replicates agree exactly). With 2 replicates a scatter-based se is below half the true value 38 % of the time, with 3 replicates 22 % (chi-square with 1 and 2 df).
- **action:** fix: controls' se = sqrt(max(mean(se_i^2), s^2)/n) as for time points (the bootstrap of the control spectra exists whenever [run.bootstrap] is on; controls are K = 1). State meanwhile that the correction's error rests on 1-2 degrees of freedom.

**Second check (independent, claim A-5):**

**A-5. VERDICT: REPRODUCED, with slightly different percentages for the fully deuterated controls.**
- `_mean_se` (controls.py 491-496) is sd(ddof = 1)/sqrt(n) of the K = 1 means, NaN at n = 1. The stored se equals my recomputation in 191 of 191 undeuterated and 164 of 164 fully deuterated series with n ≥ 2. `correct_means` applies `nan_to_num` to both (lines 1678-1679), so NaN counts as 0.
- Stand-ins by reading: se is 0.0 for d2o_fraction (lines 800-802, 1006), the median (1329), and the map (`se = 0.0` is kept for `fd_map`). Other-charge and other-sample stand-ins carry a propagated se, and the kint stand-in carries the model's scatter; the claim's list of three is right.
- Undeuterated: stored se is below the bootstrap-implied sqrt(mean(se_i²)/n) of the same control spectra in 113 of 192 series (58.9 %); median ratio 0.86, q10 0.16.
- Fully deuterated: 54 of 164 series with n ≥ 2 (32.9 %); 81 of 191 (42.4 %) when the single-replicate ones (se NaN, used as 0) are counted. Median ratio 1.46, so for most fully deuterated series the scatter exceeds the bootstrap.
- Single-replicate fully deuterated controls: 27 of 195 series (flag `fd_unreplicated`, n_fd = 1). 28 have mfd_se NaN; the extra one is an `fd_other_charge` stand-in from a single-replicate donor. Three series have mfd_se = 0 (`fd_map`). One undeuterated control is single-replicate.
- Correction: "about 28" is 27 (28 with NaN se); "30 %" is 33 % among replicated, or 42 % of all. The table used is the bundle's run-level control table, not the analysis's screened one.

Decision: fix with S3-1: a single control replicate takes its bootstrap error.

#### S3-3

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (code reading; counts from the tutorial bundle)
- **where:** src/hxex/controls.py:1678-1679 (np.nan_to_num of m0_se / mfd_se), :803, :1006, :1329 (stand-ins with mfd_se = 0.0), :1482-1500 (fd_map: se 0; fd_other_sample: donors' se only), :1435-1439 (fd_other_charge: donors' se only), :779 (m0 fallback 0 +- 0)
- **evidence:** (a) a control with one replicate has se NaN, taken as 0 in correct_means: 28 of 195 tutorial series for mFD (flag fd_unreplicated), 1 for m0; (b) stand-ins fd_median, d2o_fraction and fd_map carry se 0, although the docstrings give their measured retention errors (ControlConfig: run median 0.040-0.054, map 0.022-0.032, other sample 0.006-0.012, in retention units): at retention 0.7 a 0.045 retention error is 6 % of fD, about 0.04 at fD 0.7, eight times the median fD_se of 0.005; (c) fd_other_charge and fd_other_sample propagate the donors' replicate error but not the charge-to-charge or sample-to-sample difference (HISTORY 480 reports fully deuterated charge-pair offsets). By default such series leave the comparisons (stand_in_controls = "exclude"), but not: fd_other_charge series, any series under "include"/"other_sample", every series of a sample with no measured FD control (species.py:925-932), and the run's own tables (spectra.csv mean_corrected_se, components.csv). Opt-in corrections also add no error: the deamidation shift (controls.py:691-700), and d2o_fraction itself.
- **action:** fix or state. Fix: give each stand-in the error the docs already quote (per-run: the robust sd of accepted retentions for fd_median; the hold-out error for map / other sample), and give an unreplicated control the bootstrap se of its one spectrum. State: "an error of 0 for a control means not estimated, not exact".

**Second check (independent, claim A-5):**

**A-5. VERDICT: REPRODUCED, with slightly different percentages for the fully deuterated controls.**
- `_mean_se` (controls.py 491-496) is sd(ddof = 1)/sqrt(n) of the K = 1 means, NaN at n = 1. The stored se equals my recomputation in 191 of 191 undeuterated and 164 of 164 fully deuterated series with n ≥ 2. `correct_means` applies `nan_to_num` to both (lines 1678-1679), so NaN counts as 0.
- Stand-ins by reading: se is 0.0 for d2o_fraction (lines 800-802, 1006), the median (1329), and the map (`se = 0.0` is kept for `fd_map`). Other-charge and other-sample stand-ins carry a propagated se, and the kint stand-in carries the model's scatter; the claim's list of three is right.
- Undeuterated: stored se is below the bootstrap-implied sqrt(mean(se_i²)/n) of the same control spectra in 113 of 192 series (58.9 %); median ratio 0.86, q10 0.16.
- Fully deuterated: 54 of 164 series with n ≥ 2 (32.9 %); 81 of 191 (42.4 %) when the single-replicate ones (se NaN, used as 0) are counted. Median ratio 1.46, so for most fully deuterated series the scatter exceeds the bootstrap.
- Single-replicate fully deuterated controls: 27 of 195 series (flag `fd_unreplicated`, n_fd = 1). 28 have mfd_se NaN; the extra one is an `fd_other_charge` stand-in from a single-replicate donor. Three series have mfd_se = 0 (`fd_map`). One undeuterated control is single-replicate.
- Correction: "about 28" is 27 (28 with NaN se); "30 %" is 33 % among replicated, or 42 % of all. The table used is the bundle's run-level control table, not the analysis's screened one.

Decision: fix with S3-1: a stand-in takes the spread of the values it was made from.

#### S3-4

- **category:** LIMITATION (with an UNSUPPORTED part: the errors' scale on pre-summed data rests on b1)
- **severity:** Medium
- **status:** CONFIRMED (simulation and the bundle's record)
- **where:** src/hxex/bootstrap.py:463-478 (resample = fitted curve + sd at the fitted curve; no misfit term, unlike population_test.simulate_null), :424-427 (noise curve taken as known)
- **evidence:** the bootstrap error is the standard error of the parameter under repetition of the same spectrum with the fitted K-population curve as truth and the noise curve as known: a repeatability error (the accepted addendum's part G says so; the code agrees). Three things it leaves out:
 1. The reproducible shape misfit that the same bundle's shape library measures and the population test's null draws. repro_06 (one population, built code, n_boot 20, 300 realisations, a per-bin multiplicative misfit drawn once per spectrum at the size the tutorial library reports: perbin_sd 0.051 in the 0.73-2.2e6 band, 0.109 above): se/sd 0.65 and coverage(1.96 se) 0.79 at top 1e6; se/sd 0.34 and coverage 0.54 at top 3e6; 0.89 / 0.90 with 3 % at 2e5. 23.0 % of the tutorial's labelled spectra have a top >= 7.3e5 and 4.2 % >= 2.2e6. In absolute terms the extra error is 0.02-0.05 D; the library says it is shared by replicates (shared = 1.0), so it is a per-ion bias that replicates do not average away.
 2. The noise curve's own uncertainty. The tutorial bundle records b1 = 30.8 +- 18.3 (se/b1 0.59; per sample 32.7 +- 39.8, 11.0 +- 20.4, not measured for WT) and c2 = 0.00113 +- 0.00039 (repro_07). Bootstrap errors scale as sqrt(variance): where counting dominates (the counting share of the variance at the tallest bin is above one half for 28 % of spectra, median 0.24, and larger in the wings) the errors' scale is uncertain by up to about 30 %.
 3. Tube-to-tube variation (stated in the guide; handled by the max rule, S3-10).
- **action:** state: "bootstrap errors are repeatability errors of the fitted model: conditional on the number of populations, on the binomial-mixture shape, and on the run's noise curve; they do not contain reproducible shape misfit or the uncertainty of the noise curve". validate: report b1_se/b1 in hxex info and the paper for every pre-summed run; consider drawing the library's misfit in the bootstrap resamples as the null does (an option to evaluate, not a settled-choice change).

Decision: state what the errors are conditional on, and print the counting term's relative error in `hxex info`. No misfit drawn in the bootstrap: the noise model does not cover model error on purpose. A table for the guide and the methods: each kind of shape error (saturation, attenuated readings, the per-scan cut, another species, wide fully deuterated controls, tilt and width), what it does to the number of populations, positions, average, and errors, and how hxex shows it; cells not measured are marked so.

#### S3-5

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (simulation)
- **where:** src/hxex/analysis/species.py:1380-1415 (K = 1 value kept as the average unless the set is at two and >= 2 D apart), src/hxex/controls.py:677 (controls are always fit.fits[1] means), guide/statistics.md "Two populations far apart"
- **evidence:** S3 simulation, K = 1 fit of a two-population envelope (repro_01_report.log, "K1 mean" rows): value minus true average -0.26 / -0.16 / -0.15 D (2 and 7 D, 50:50, tops 2e4 / 2e5 / 1e6), -0.07 / -0.06 / -0.05 D (3 and 7.5 D, 85:15), -0.04 / -0.02 / -0.02 D (3 and 5.5 D, 60:40); its bootstrap se is also too small for its own scatter (se/sd 0.77-1.07, 0.75 / 0.71 / 0.57, 0.89-1.07), because the resamples come from the wrong one-population curve; coverage of the true average by +-1.96 se: 0 %, 62 / 30 / 35 %, 79 / 83 / 83 %. The 2 D rule removes the first case when the set is decided two. It does not cover (a) sets at two closer than 2 D (the 60:40 case: bias about 1 se), (b) envelopes with a second population the decision does not accept (below min_population or the 0.5 D rule), (c) the controls: a fully deuterated control flagged fd_multimodal keeps its K = 1 mean (8 tutorial series carry fd_multimodal). At this commit no control is read from a K > 1 component (no such code; the K = 1 fit is the only route).
- **action:** state: "the K = 1 value is the envelope's average only for one population or two close ones; for a 15 % second population 4.5 D away it reads 0.05-0.07 D low and its error bar covers the average in 30-60 % of cases". validate: on the built code, the bias of the K = 1 mean against separation and share (a table for the paper); consider the K = 2 average for every set decided two (its error is calibrated, see CHECKED 4).

Decision: one sentence: for sets decided two but closer than 2 D the one-population value reads 0.02 to 0.04 D low. The far-apart rule already covers the reviewer's 4.5 D example and does not change. A second population too small to be accepted, and controls flagged as multimodal, go into the evaluation of S1-5.

#### S3-6

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (simulation)
- **where:** src/hxex/bootstrap.py:434-438 (groups by selected K; refit at that K only), bootstrap_by_k :649-656
- **evidence:** repro_05 (truth 3.5 D 88 % + 6.5 D 12 %, dim spectra, K chosen by the fit's own BIC, 400 realisations each; K = 2 selected in 40 / 50 / 63 % at tops 1.5e3 / 3e3 / 6e3). The centroid (K = 1 mean or K = 2 weighted mean, with its own error) is robust to the choice: se/rmse 1.02 / 0.95 / 0.98, coverage(1.96 se) 0.943 / 0.915 / 0.930. The position of the main population is not: the reported value jumps between 3.84 (K = 1 rows) and 3.44-3.60 (K = 2 rows), sd over realisations 0.46-0.47 D against a mean reported se of 0.30-0.31 (se/rmse 0.59-0.65), coverage 0.60 / 0.55 / 0.58 overall and 0.43 / 0.23 / 0.02 in the rows where K = 1 was chosen. This used BIC selection; with the population test the mixing proportion differs but the conditioning is the same.
- **action:** state: "all errors are conditional on the number of populations chosen; where the choice is borderline, a population's position and share are uncertain by more than their error bars (in simulation 1.6x), while the average is not affected". validate (optional): report for each set the share of bootstrap resamples whose K + 1 refit would pass the decision.

Decision: one sentence in the guide: a population's position and share assume the number of populations is right; the average does not.

#### S3-7

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (simulation)
- **where:** src/hxex/bootstrap.py:360-383 (match_components by nearest mean), :386-397
- **evidence:** S3 simulation, populations 2.5 D apart (3.0 and 5.5 D, 60:40): positions biased -0.22 / -0.18 / -0.15 D (low) and -0.12 / -0.12 / -0.09 D (high), share of the low population biased -0.07 / -0.06 / -0.05; se/sd 0.85-0.92 (positions) and 0.84-0.87 (share); coverage(1.96 se) 0.81-0.88 against 0.935 nominal. Far-apart populations are fine (CHECKED 3). In the tutorial bundle 71 % of the labelled spectra selected at K = 2 have their two positions less than 3 D apart (median 2.35 D), with median bootstrap position errors 0.31 / 0.21 D and share error 0.10: the regime of this finding. Mechanism (not separated here): finite-sample bias of the mixture fit at low separation, plus matching each resample to the original by nearest mean, which removes part of the spread when components cross.
- **action:** state: "for two populations closer than about 3 D the positions and shares are biased by up to 0.2 D and 0.07, and their error bars are about 10-15 % too small". validate: the same table on the built code over separation x share x brightness.

Decision: part of the evaluation of S1-5 (the bias comes from fitting two overlapping envelopes, not from shape error; it will depend on peptide length, deuteration level, and mass).

#### S3-8

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (simulation; derivation of the formula in CHECKED 7)
- **where:** src/hxex/analysis/populations.py:157-168 (lever_population), src/hxex/analysis/compare.py:611-626 (shared_lever), :629-687
- **evidence:** the formulas are correct first-order propagation for independent inputs (repro_08: 0.01970 against Monte Carlo 0.01975; shared_lever 0.01916 against 0.01916). The inputs are not independent: they are the K = 1 and K = 2 fits of the same spectra (S3 simulation: corr(low, high) 0.69-0.94, corr(K = 1 mean, positions) 0.05-0.5). Per spectrum, formula se / true sd of the lever share: 0.72 / 0.67 / 0.64 (2.5 D apart), 0.78 / 0.84 / 0.83 (85:15), 0.88 / 1.00 / 0.99 (5 D apart, 50:50); coverage(1.96 se) 0.73-0.77, 0.71-0.81. Where the K = 1 fit is biased (far-apart, K = 1 value not replaced) the lever share is biased +0.03 to +0.05 with coverage 9-18 %. Where the average is the K = 2 weighted mean (average_K 2), the lever share equals the fit's share identically and the formula's three terms are then not independent at all (it comes out 0.75-0.93 of the share's true sd for my cases).
- **action:** state the independence assumption and its size; fix candidate: take the lever share's error from the bootstrap draws (the share per resample is stored; for average_K 2 sets use population_se directly). The species-level use (replicates' scatter, shared positions) belongs to the comparisons' reviewer.

Decision: state the assumption; no code change. The share, the shared positions, and the comparisons stay as they are (HISTORY 128, 281). If the error is revisited it must pass the checks that decided the shared positions.

#### S3-9

- **category:** GAP
- **severity:** Medium
- **status:** CONFIRMED (that the evidence is missing); the numbers below are a first measurement
- **where:** guide/noise-model.md:30-36 (the calibration claim), tests/test_bootstrap.py:261-281 (the only calibration test: fixed-sd Gaussian noise, K = 2, runs only with HXEX_FULL_REGRESSION=1)
- **evidence:** the claim "error bars 0.8-1.3 times the halves' scatter" rests on scan halves, which exist only for scan-file data; the study records are private and I could not establish on which code (prototype or built) each number was made within this job. For pre-summed data there is no built-code, citable check. What I could measure on the published tutorial data (repro_04, built-code bundle, K = 1 fits and bootstrap): the difference between two charge states of one injection (same tube, so exposure time cancels), scattered over replicates, against sqrt(se_a^2 + se_b^2): labelled spectra selected at K = 1: sd ratio 1.85, robust sd of z 1.07 (11 groups, 44 pairs); all labelled: 2.01 / 1.61 (36 groups, 135 pairs); fully deuterated: 1.36 / 1.45 (6 groups, 15 pairs); undeuterated 0.38 (all at the 0 D bound, not informative). Same-charge replicate scatter over bootstrap se: undeuterated 1.54, fully deuterated 4.12, labelled 2.64 (these include tube differences, so they are not a calibration). The tutorial has only 9 peptides with two charge states, so this is weak; it does not support "calibrated" for SpecExport and suggests 1.1-2x too small. Per column:
 - spectra.csv / components.csv mean_se, population_se, *_ci (bootstrap): model-consistent simulation on built code (this audit, citable once written up): K = 1 0.96-1.18, K = 2 far 0.94-1.08, K = 2 close 0.85-0.92; real data: scan halves (private records; the Orbitrap digest is public), none for pre-summed data.
 - mean_corrected_se: the above plus control error by the delta method (correct per spectrum; control se per S3-2/3).
 - uptake.csv mean_se, replicate_sd: replicate scatter only, by construction; no fit or control error (documented).
 - species_uptake.csv fD_se / mean_se / population_se: max rule; not calibrated against truth anywhere I found on built code; S3-1 and S3-10 apply.
 - average_se (K = 2 average): simulation on built code 0.90-1.08 (this audit); HISTORY 211's numbers are a private prototype-era noise simulation.
 - controls m0_se, mfd_se: none (S3-2).
- **action:** validate: (1) put the known-truth coverage simulation in the test suite with the per-bin noise route (repro_01 is a template); (2) for the paper, a charge-pair-within-injection calibration on a published pre-summed dataset with more multi-charge peptides, and the scan-half calibration rerun on the Orbitrap digest (MSV000094510) with the release code.

Decision: validate on the tutorial's raw runs (scan halves and the pre-summed errors on one public dataset) and add the known-truth coverage simulation to the suite. The charge-pair check reports the mean difference between the higher and the lower charge, with its sign, beside the scatter. Wording corrected: about right for one-population spectra (robust ratio 1.07), not established otherwise; 9 peptides.

#### S3-10

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (Monte Carlo of the built _combine)
- **where:** src/hxex/analysis/species.py:388-398; used as a normal standard error downstream
- **evidence:** repro_03 (bootstrap se exactly right, tube sd tau added, 40,000 runs): se/sd and coverage of +-1.96 se: n = 3: tau = 0: 1.13, 0.962 (conservative: E[max(sigma^2, s^2)] > sigma^2); tau = sigma: 0.99, 0.906; tau = 2 sigma: 0.92, 0.847; tau = 4 sigma: 0.90, 0.821. n = 2: 0.963, 0.894, 0.803, 0.734. n = 4: 0.961, 0.911, 0.869, 0.856. On the tutorial the median replicate sd is 1.5x the single-spectrum bootstrap se and the scatter decides in 54 % of series x times, i.e. the regime where a +-1.96 se interval covers 80-90 %, not 95 % (the se then has n - 1 = 1-3 degrees of freedom; t(0.975, 2) = 4.30). With one replicate (12 of 739 labelled K = 1 rows in the tutorial) the error is the bootstrap's alone and contains no tube variation.
- **action:** state: "fD_se is a standard error with between 1 and 3 degrees of freedom where the replicate scatter dominates; +-2 se is then an 80-90 % interval"; any z-test on it should use the stated reference (for the comparisons' reviewer).

Decision: state, as recommended.

#### S3-13

- **category:** UNSUPPORTED
- **severity:** Medium
- **status:** PLAUSIBLE (to confirm: rerun the cited comparisons on the pinned code and data named in a public record)
- **where:** guide/statistics.md:44-58, :64-67, :104-106, :126-128, :169-173 (numbers such as "0.4 to 0.8 times the full errors", "five times closer to the truth", "0.28 deuterons against 2.8", "59 to 69 %", "2 to 3 %")
- **evidence:** these quantitative claims about errors and averages cite private simulations and datasets made with earlier code (HISTORY 210-211, 281, 344: noise model and weights have changed since, HISTORY 461, 475). The directions agree with my built-code simulation (K = 2 average error calibrated; independent formula 1.06-10.9x too large), but the specific numbers are not reproducible from the repository or from published data.
- **action:** validate: regenerate each number with the release code on the tutorial data or a scripted simulation shipped with the paper; otherwise state them as indicative.

Decision: regenerate each number with the release code in a scripted simulation, then correct the page.

### Low

#### S3-11

- **category:** LIMITATION
- **severity:** Low
- **status:** CONFIRMED (derivation and simulation)
- **where:** src/hxex/bootstrap.py:80 (n_boot 20), :386-397, :545-564, _curve_band :567-627; guide/statistics.md:186-187
- **evidence:** with B = 20 normal draws sd(se)/se = 1/sqrt(38) = 16 % and se/true lies in [0.68, 1.31] (95 %); measured cv(se) 0.16-0.17 at B = 20 and 0.07-0.08 at B = 100 (repro_01). est +- 1.96 se covers 93.5 % at best. The "95 %" percentile interval interpolates between the two lowest and two highest of 20 draws: expected coverage 1 - 2(1.475/21) = 86.0 %; measured 0.87-0.92 (one population), 0.85-0.93 (K = 2 positions and shares); at B = 100 expected 93.1 %, measured 0.947. The same holds for the per-bin curve bands. The guide says the intervals are "rough" at 20 but the columns and bands are labelled 95 %.
- **action:** state the numbers ("at n_boot = 20 a standard error is known to about +-16 %, and the 95 % percentile intervals and bands cover about 86 %"); consider labelling the bands by the draws used, or reporting +-1.96 se x t-factor instead of percentiles below B = 100.

Decision: state, and label the bands by what they cover; the default of 20 resamples stays.

#### S3-12

- **category:** LIMITATION
- **severity:** Low
- **status:** CONFIRMED (code reading)
- **where:** src/hxex/analysis/species.py:365-380 (plain means over charge states and replicates), src/hxex/controls.py:1683 (clipped at 0), :1688-1689
- **evidence:** (a) weak and bright spectra and charge states get equal weight: unbiased, not efficient (two charge states with se 0.02 and 0.08 give 0.041 by the plain mean against 0.019 by inverse-variance weights); a replicate missing one charge state shifts by that charge's offset, which enters the scatter. (b) a charge-state mean takes the error of the charge states that have one, over their count (documented in statistics.md). (c) the control error is fully correlated across the time points of a series and uncorrelated between series: error bars along an uptake curve move together, which no table records. (d) corrected values are clipped at 0 and the control part of their error is set to 0 there: early time points near 0 are biased up with an error that is the spectrum's alone.
- **action:** state (a)-(d) in the methods; (a) could be revisited with weights once the errors are calibrated.

Decision: state, as recommended.

#### S3-14

- **category:** Low (documentation)
- **severity:** Low
- **status:** CONFIRMED
- **where:** docs/guide/outputs.md:242 ("_se: a standard error (from the bootstrap when there is one)"), docs/guide/back-exchange-correction.md (no statement on errors at all), src/hxex/controls.py:75-76 ("a theoretical value is exact")
- **evidence:** the same suffix means four different things: bootstrap repeatability error (spectra.csv), that plus control error (mean_corrected_se), replicate scatter only (uptake.csv mean_se), and the max rule (species_uptake.csv). The back-exchange page never says what error the correction adds or that stand-ins add none.
- **action:** state, per table, what each *_se is the standard error of and conditional on what (the per-column list in S3-9 can serve), and add an "Errors of the corrected values" paragraph to back-exchange-correction.md.

Decision: a paragraph per table saying what each error is, and an 'Errors of the corrected values' paragraph on the back-exchange page.

### Checked and found correct; not checked

CHECKED-CORRECT (a paper can cite these)
1. The bootstrap is as described (bootstrap.py:400-542): parametric; each resample = fitted curve at the bootstrap's K + Gaussian noise with the per-bin sd of the fit's own noise model at the fitted curve (BinNoise.variances; through the per-scan cut where there is one); refit at fixed K with 3 starts, the first the original fit with 10 % jitter; failed resamples dropped per measurement (n_success; 20 of 20 for all 3,874 tutorial spectra at K = 1 and 2); components matched to the original by mean; se = sd (ddof 1) over resamples; percentile intervals by nan_percentiles, which equals numpy's linear method exactly (repro_08: max difference 0.0). Seeds depend on the measurement's identity only.
2. One population, model-consistent data: K = 1 mean unbiased (|bias| <= 0.002 D); se/sd 0.96 (top 2e4), 1.07 (2e5), 1.18 (1e6); coverage(1.96 se) 0.910 / 0.970 / 0.970. The 7-18 % excess at bright tops is in the conservative direction (probably the c2 anchor at the 3-bin smoothed observed intensity; not isolated).
3. Two populations 5 D apart (50:50): positions se/sd 0.94-1.05, share 0.99-1.08, biases <= 0.02 D and 0.004; coverage(1.96 se) 0.92-0.95. An 85:15 pair 4.5 D apart: 0.88-1.04 positions, 0.95-1.08 share.
4. The K = 2 average's own resample error (average_se, HISTORY 211): se/sd 0.96-1.08 in all nine two-population cells but one (0.90), unbiased (|bias| <= 0.01 D), coverage(1.96 se) 0.89-0.96; the older independent formula sqrt(p1^2 s1^2 + p2^2 s2^2) is 1.06-1.3x (far), 1.9-2.7x (85:15), 5.7-10.9x (2.5 D apart) too large, as the guide says. corr(K = 1 mean, K = 2 average) 0.57-0.97.
5. correct_means' delta method (controls.py:1686-1689): derivatives n(x - mFD)/span^2 and -n(x - m0)/span^2 are right; finite differences give 0.09863257 against 0.09863257. For one spectrum, mean_corrected_se is the right first-order error given m0_se and mfd_se.
6. species_uptake.csv fD_se is exactly sqrt(max(mean(se_i^2), s^2)/n) after sqrt(sum se^2)/c over charge states (545 rows, 5e-6): the code does what ANALYSIS.md states (the statement itself is S3-1).
7. lever_population and shared_lever are correct first-order formulas for independent inputs (repro_08, Monte Carlo agreement to 0.3 %); sign conventions agree with their docstrings.
8. There are no curvature (Hessian) errors anywhere on the MS1 route: without a bootstrap the only errors are replicate scatter (species), and uptake.csv mean_se is replicate_sd/sqrt(n) by design; compare_peptides' fit_se is the bootstrap error of one replicate.
9. At this commit the controls are always the K = 1 means of the control spectra (controls.py:677); nothing reads a control from a K > 1 component.
10. Set-K bootstrap (pipeline.py:1118-1250, set_test.py:230-273): every spectrum of a set is bootstrapped at the K its values come from (and K = 1 for sets at one or two), so average_K rows have a bootstrap error per spectrum; the analysis warns where one is missing (species.py:1335-1347).
11. The centroid (K = 1 mean or K = 2 weighted mean, each with its own bootstrap error) is robust to a borderline choice of K: coverage 0.92-0.94, se/rmse 0.95-1.02 (repro_05).
12. The retention cap, charge-state stand-in order and "own control kept" logic read as documented (controls.py:786-796, 884-889); no error-bar consequence beyond S3-3.
13. n_boot = 100 behaves as expected: cv(se) 0.07-0.11, percentile-interval coverage 0.89-0.96.

NOT CHECKED, and why
- Scan-half calibration on the built code (mzML bundles of the benchmark and the Orbitrap digest): needs refits of both halves of thousands of spectra (GPU, well beyond the 20-minute limit); the private records were not re-derived, so I cannot say which code each quoted ratio used.
- Errors of the K >= 3 set average (HISTORY 344), the kint stand-in's error (sd_per_amide x n), the deamidation shift, fits through the per-scan cut, and the Poisson model: code read only, no simulation.
- Residue-level errors, comparison tests and delta_crit (other reviewers' scope); I only note that they inherit S3-1, S3-2 and S3-10.
- The tutorial charge-pair calibration (S3-9) rests on 9 peptides; no other published pre-summed dataset was at hand.
- The simulation uses one peptide shape (10 amides, 2+, 19 bins) and Gaussian noise without the picker's zero floor; longer peptides and real picked spectra (zeros, strays) were not simulated.
- GPU against CPU bootstrap values were not compared.

## Comparisons and residue-level inference (S4)

### Reviewer's summary and notes

SUMMARY
- Counts: ERROR 1 (High), UNSUPPORTED 2 (1 High, 1 Medium), LIMITATION 7 (6 Medium, 1 Low), GAP 2 (Medium), Low documentation 1; CHECKED-CORRECT 14.
- Most important 1: the residue (and region) z test's error assumes independent peptides, but on the tutorial data replicate deviations of different peptides correlate +0.42 under the pinned code (HISTORY 205 recorded +0.15 to +0.20). In a no-difference split of the tutorial, |z| > 1.96 occurs for 16.2 % of residues (nominal 5 %). Only `delta_crit` plus the peptide gate bring the final `significant` to 1.2 %, and those calls arrive in clusters.
- Most important 2: the residue tiers' `test_strength_2` (documented as a combined p-value) is below 0.01 for 33 % of undeuterated and 52 % of fully deuterated control residues, so 33-52 % of control residues read "undecided". The tier "two" holds on controls (0 of 925) only through the agreement criterion.
- Most important 3: `delta_crit` is not the Hageman and Weis threshold as published (robust median, one typical n, fD units, all samples pooled). On the tutorial's own replicate values the rule's exact permutation null rate is 1.8 % against 0.9 % for the published form, and the robust form was chosen on the private benchmark where it took calls from 185 to 795.
- Nothing is corrected for multiplicity anywhere (confirmed). All measured null rates of the final `significant` columns are at or below 2 %, but false calls are not independent, because replicates carry tube and batch effects shared across peptides and time points.

Code used for every result below: the pinned code (PYTHONPATH = src_8fc9f67/src) on the tutorial bundle shared/tutorial_8fc9f67 (copied to S4/tut), except table-only scripts run with /usr/bin/python3 + pandas (no hxex import): repro_01, 06, 08, 09, 11.

WHAT "significant" MEANS IN compare_peptides.csv (as the code does it)
- K=1 fD rows: both sides have at least 2 replicate values (each replicate's charge states averaged; set-average substitution of HISTORY 210 applied), not both with zero variance; Welch two-sided p < alpha (0.05) on those values; AND |difference of means| > `delta_crit`.
- `delta_crit` = t(0.975, 2ñ-2) · s̃ · sqrt(2/ñ), one number for the run. s̃² is the median over every replicated peptide-time group of every sample in the results (not only those compared) of var · df / chi2.median(df); ñ is the median group size.
- K=2 rank rows: the same rule on the K=2 positions, `delta_crit` from the two-population sets only, compared only where both sets have two or more populations.
- Population rows, `positions = shared`: a copy of the K=1 row's t (sign adjusted), p and `significant`.
- Population rows, `positions = own`: two-sided normal p of delta/delta_se < 0.05 AND |delta| > K=1 `delta_crit` / separation.
- No correction for the number of tests. n = 1 on a side: not tested, never significant.

### High

#### S4-1

- **category:** ERROR (the method's stated assumption is false on the data)
- **severity:** High
- **status:** CONFIRMED
- **where:** src/hxex/analysis/residues.py:10 and 682-695 (`_weighted`: `sqrt(sum(w^2 se^2))`, "independent peptides"); src/hxex/analysis/compare.py:969-985 (`_residue_rows`: normal quantile on delta/se); compare.py:1636-1643 (region z); columns `fD_se` (residues.csv), `delta_se`, `delta_shared_se`, `z`, `residue_test_only`, and `z` of compare_regions.csv.
- **evidence:** 
- (a) repro_04.py: for each sample and time of the tutorial, the mean pairwise correlation between peptides of their replicate deviations is +0.21 to +0.61 across the 12 sample-times; mean +0.42 (overlapping peptides +0.52, non-overlapping +0.40). Independent peptides give 0.002 ± 0.023. HISTORY 205 recorded +0.20 / +0.15 for the same data and judged the correction "too small to justify"; that measurement is not reproduced by the pinned code.
- (b) repro_12.py: with the tutorial's peptide map (redundancy 4.9, m_eff median 3.8), rho = 0.42 understates the residue error by a factor of 1.48 (median) and 1.80 (90th percentile), predicting P(|z| > 1.96) = 18.5 % for a null residue.
- (c) repro_03.py: split-sample null through `analysis_outputs` (each sample's labelled replicates split 2 v 2, three splits × three samples, controls shared, nothing differs). Of 5,580 residue-times, |z| > 1.96 for 904 (16.2 %; nominal 5 %); rms of z per split 0.89 to 2.70. z and `delta_crit`: 203 (3.6 %). After the peptide gate (`significant`): 65 (1.16 %), with 64 of the 65 in 2 of the 9 splits (42 and 22 in one split each); `residue_test_only` 138.
- (d) repro_07.py: regions (17 ten-residue windows): |z| > 1.96 for 71 of 612 (11.6 %), `significant` 3 (0.5 %), `region_test_only` 18.
- (e) A second cause, by derivation: the se comes from 2-4 replicates, so delta/se is t-like, not normal: P(|t_df| > 1.96) = 14.5 % at df 3, 9.8 % at df 6 (repro_10.py).
- (f) The split is 2 v 2; a residue-level null at the real 3-4 replicates cannot be measured on this dataset.
- **action:** fix or state.
- Fix: either put the measured between-peptide correlation into the residue and region error (`var = (1 - rho) sum w^2 se^2 + rho (sum w se)^2`, rho measured per run as repro_04 does), or stop presenting `z` as a normal statistic.
- State (paper): "Residue and region standard errors assume independent peptide errors; replicates share labelling-tube effects (between-peptide correlation of replicate deviations about 0.4 on the tutorial data), so these errors are understated about 1.5-fold and the z test alone has a 16 % null rate. A residue or region is therefore called different only when |difference| exceeds `delta_crit` and a covering peptide passes the replicate test; with that gate the measured null rate is about 1 %, in clusters."

**Second check (independent, claim C-1):**

C-1. VERDICT: PARTLY (the split-half numbers reproduce exactly; the correlation is about +0.3 by my estimate, not +0.4)
- Code: `residues._weighted` is `sqrt(sum w^2 se^2)`; `_residue_rows` uses a normal quantile on delta/hypot(se). Both confirmed by reading.
- Split-half null (c1_split.py, c1_split2.py): labelled replicates of one sample relabelled in memory as two samples ({1,2}, {1,3}, {1,4} against the rest), controls shared, run through `report.analysis.analysis_outputs` with the tutorial's analysis settings. Three samples by three splits give 5,580 residue-times.
- |z| > 1.96 in 16.2 % (904 of 5,580); final `significant` in 1.16 % (65 of 5,580).
- The 65 false calls sit in 3 of the 9 splits: WT {1,4} at 4 s has 42, D109H {1,2} at 1 min has 22, R120G {1,3} has 1.
- Peptide level in the same splits: |delta/delta_se| > 1.96 in 7.5 % (165 of 2,211), and 16 of 1,615 tested rows significant (1.0 %). So the step from 7.5 % to 16 % does arise where peptides are combined as independent.
- The shifts are shared across a whole sample and time: the mean residue z of a cell reaches -3.5 (WT {1,4}, 4 s; 105 of 155 residues beyond 1.96) and +2.1 (R120G {1,2}, 20 h).
- Correlation of replicate deviations between different peptides (c1_corr.py, c1_corr2.py; K = 1 corrected means, charges averaged within a replicate, left-out and rejected spectra excluded): mean pairwise Pearson per sample and time is +0.27 (peptides with 3 or more replicates) to +0.31 (4 replicates only), ranging 0.00 to 0.59 over the 12 cells, with 4 cells at 0.43 or above.
- Other definitions give less: Pearson pooled over the four times is +0.13 (+0.18 overlapping, +0.12 apart), close to HISTORY 205's figures; a variance-weighted ratio gives only 0.03 to 0.08.
- Corrections to the wording:
  - "About +0.4" should read about +0.3, and it depends on the definition; 4 replicates per cell make it imprecise.
  - The region test does not shrink further: its error is the mean of the residue errors, so it only inherits the residue-level assumption. Region z without threshold or gate, on 25-residue windows in the same splits, exceeds 1.96 in 9.5 % (24 of 252; c1_regions.py).
  - The splits have 2 replicates a side (1 where a replicate is missing), fewer than the real comparison's 3 to 4.

Decision: state; the size threshold and the peptide gate carry the rate. False positives arriving in clusters is said here (see S4-5).

#### S4-2

- **category:** UNSUPPORTED
- **severity:** High
- **status:** CONFIRMED
- **where:** src/hxex/analysis/residues.py:333-388 (`TIER_STRENGTH` 0.01, `_test_levels`: Stouffer of set p-values, `Z_CLIP` 3.09), 342-364 (tiers); docs/guide/population-test.md:175 ("undeuterated rows should show no tier above no sign"); residues.csv `test_strength_2`, `population_tier`.
- **evidence:** 
- repro_06.py / repro_09.py, tutorial tables, control rows (truly one population): `test_strength_2` < 0.01 for 32.5 % of 464 undeuterated and 52.1 % of 461 fully deuterated residue rows. Tier "undecided": 35 %, 29 %, 45 % of undeuterated rows (D109H, R120G, WT) and 49 %, 56 %, 50 % of fully deuterated rows.
- The cause is the set p-values the Stouffer combination takes as uniform: undeuterated control sets have p = 1 exactly in 28.5 % (which enter at z = -3.09) and p ≤ 0.001 in 16.8 %; fully deuterated sets have p ≤ 0.001 in 27.6 % (p < 0.01 in 31 %).
- The tier "two" does hold on controls: 0 of 925 rows at "two" or above. That is entirely the agreement criterion (`set_test_K` ≥ 2, which carries min_population, min_peak_sd and the 0.5 D rule): agreement ≥ 1/3 in 0 % of control rows.
- Recomputing strength and agreement from species_uptake.csv reproduces all 925 control rows (0 mismatches), so the code does what it says; the statistic is not a p-value.
- Thresholds 1/3 and 0.5: HISTORY 148 chose them on a scratch simulation with prototype code and on the private intact-peptide benchmark (a known interface "marked at 1/3 in every sample"). No published-data or built-code validation exists.
- **action:** state and validate.
- State: "strength is an index of departure from a single binomial envelope, not a calibrated p-value; on controls it is below 0.01 for a third to half of residues. The tier 'two' rests on the share of covering sets the set test decides as two; 'undecided' carries no evidential weight."
- Correct population-test.md:175.
- Validate the 1/3 and 0.5 limits on a built-code simulation with known two-state regions (false "two" per residue outside the region, sensitivity inside), and report the control rows of a published dataset (tutorial: 0 of 925).

**Second check (independent, claim C-2):**

C-2. VERDICT: REPRODUCED
- c2_c4.py on residues.csv (K = 1 rows with a strength value): undeuterated 151 of 464 (32.5 %) have `test_strength_2` < 0.01 and read "undecided"; fully deuterated 240 of 461 (52.1 %).
- 0 of 925 control rows read "two" or above; `test_agreement_2` is 0.0 on every strong row.
- By sample, undeuterated: WT 71 of 155, R120G 45 of 154, D109H 35 of 155. These are 37 of 170 undeuterated residue blocks and 63 of 167 fully deuterated ones.
- Source (c4b.py, species_uptake.csv): the control sets' step-one p-values are far from uniform. `set_p_1` < 0.01 for 43 of 179 undeuterated sets (24 %) and 42 of 134 fully deuterated sets (31 %), while only 1 control set is decided as two.
- Code constants confirmed: TIER_STRENGTH 0.01, TIER_AGREEMENT 1/3, Z_CLIP 3.09. "undecided" ranks above "no sign" in TIERS.
- population-test.md lines 175-176 say "The undeuterated rows should show no tier above *no sign*: where they do, look at those peptides", so the guide's expectation fails for a third of undeuterated rows on the tutorial data.

Decision: describe the strength as a score, not a p-value, and correct the guide; revisit after S2-1 and S2-2.

### Medium

#### S4-3

- **category:** LIMITATION (deliberate difference; evidence for it private)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/compare.py:367-386 (`_delta_crit`), 526-527 and 550-551; docs/guide/statistics.md:207-213; docs/PLAN.md:780-782.
- **evidence:** 
- Read in the primary text (hageman_weis_2019.txt lines 559-590, Table 1, 900-912): pooled SD of all groups, SEM = sqrt(s_p²/n_a + s_p²/n_b), k = t with n_a + n_b - 2 = 4 df (2.7764), in Da, with "the number of technical replicates is equal for all sample means" named as a key component; hybrid type I rate 18/2300 = 0.8 % at alpha 0.05.
- hxex differs in four ways: (1) median of chi-square-scaled variances instead of the pool; (2) one typical n (median group size) for every row; (3) fD, not Da; (4) every sample in the results pooled, also those not compared.
- Tutorial (repro_01/02): robust s 0.00903 against pooled 0.01149 fD, so `delta_crit` is 0.0156 against 0.0199 (21 % lower). Rows with 4 v 3 replicates (150 of 476) use 1.73 s where the published form with their own n gives 1.96 s; 3 v 3 rows use 1.73 s against 2.27 s.
- Exact label-permutation null on each compared pair's own centred replicate values (repro_02.py, 476 pairs): Welch alone 4.0 %, |delta| > crit alone 9.2 %, hybrid as built 1.79 %, hybrid with plain pool and row n 0.91 %. By n: 4 v 4 1.15 %, 4 v 3 2.7 %.
- Value-level simulation (repro_05.py, repro_05b.py; hxex `_delta_crit`): Gaussian equal variances, as built equals plain pool (0.4 % at n = 3, 0.9 % at n = 4). With the tutorial's spread of peptide variances (log-sd 0.46 after removing sampling spread), as built 0.93 % / 1.38 % against plain pool 0.50 % / 0.78 %.
- Real calls on the tutorial: 372 as built; 360 with the plain pool; 358 with plain pool and row n.
- The robust form was adopted on the private benchmark (HISTORY 140: `delta_crit` 0.136 to 0.027, significant peptide rows 185 to 795). On the tutorial the pool was not dominated by outliers.
- Point (3) is supported on the tutorial: replicate sd in fD does not depend on amide count (Spearman -0.13; in D +0.56; repro_04.py part 3).
- **action:** state: "threshold after Hageman and Weis (2019) with a robust (median) replicate variance, the run's typical replicate number, in fractional deuteration; its null rate on the tutorial replicates is 1.8 % (permutation) against 0.9 % for the published form." Consider computing the threshold with each row's own n_a, n_b (one line in compare.py; changes 1 call on the tutorial with robust s). Validate the robust choice on a public dataset.

Decision: state the differences from Hageman and Weis and the measured rate; evaluate the threshold with each row's own replicate numbers before adopting it; validate the robust variance on a public dataset.

#### S4-4

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/compare.py:545-551, 814, 985, 1310, 1643 (every `significant`); no correction anywhere in src/hxex or the docs (grep for bonferroni, fdr, holm, benjamini, familywise, "false discovery": none).
- **evidence:** 
- Tutorial analysis (WT reference): 476 K=1 peptide tests (372 significant), 2 × 83 K=2 position tests (27, 33), 88 population comparisons (60), 1,240 residue rows (975), 2,246 K=2 residue rows (28 + 97), 927 residue population rows (194).
- Measured null rates of the final columns:

| Entry | Null rate | Source |
|---|---|---|
| peptide K=1 | 1.8 % | permutation at the real n (repro_02) |
| peptide K=1 | 1.0 % (16 of 1,615) | 2 v 2 split (repro_03) |
| peptide K=2 positions | 0 of 818 | repro_03 |
| peptide population | 2 of 408 (0.5 %) | repro_03 |
| residue K=1 | 1.16 % | repro_03 |
| residue K=2 positions | 0 of 2,270 | repro_03 |
| residue population | 1 of 1,132 | repro_03 |
| region | 0.5 % | repro_07 |

- Expected false entries if nothing differed: about 8.5 peptide rows (4.7 by the split rate) and about 14 residue rows (in 0 to 2 clusters).
- With the share of true nulls estimated from the p-values (Storey pi0 0.11-0.15; repro_11): about 1 peptide row and about 2 residue rows of the tutorial's calls.
- Benjamini-Hochberg at 5 % on the Welch p-values keeps 366 of the 372 calls; Bonferroni leaves 171 (repro_08.py). The tutorial's differences are large: 255 of 372 exceed 4 × `delta_crit`.
- False calls are not independent: see S4-5.
- **action:** state the number of tests, that no correction is applied, and the measured per-test null rate with the expected number of false entries. A defensible optional correction is BH on the Welch p-values kept together with `delta_crit` (the hybrid rule is Hageman and Weis's own answer to multiplicity, whose point is the size threshold; they report 0.8 % per test, not family-wise control).

Decision: no correction. The summary prints the number of tests and the expected false entries.

#### S4-5

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/compare.py:542-551 (each peptide-time tested alone); docs/guide/statistics.md:202-226.
- **evidence:** 
- repro_07.py: in the no-difference splits the peptide differences share a sign across the whole protein and often across all four time points. D109H reps 1,2 v 3,4: 79-92 % of peptides negative at every time, mean -0.007 to -0.010 fD. R120G 1,2 v 3,4: 79-88 % positive, +0.008 to +0.010. WT 1,4 v 2,3 at 4 s: 89 % negative, mean -0.020 fD.
- These offsets are 0.5 to 1.3 times the run's `delta_crit` (0.0156 fD). They are replicate-level (tube, and apparently batch across time points) effects.
- Consequences: false calls come together (repro_05 "hetero+tube": same mean rate, sd of false calls per 250 peptides 5.2 against 2.0, maximum 23). A between-sample offset of this size from preparation or back-exchange, not structure, cannot be told from many small real differences.
- In the real comparison 75-98 % of peptides are positive at every sample-time, with medians +0.03 to +0.09 fD (far above the null offsets); 41 of the 372 calls lie within 1-2 × `delta_crit`, the band a batch offset can reach (repro_08.py).
- **action:** state: "the test treats peptides and time points as separate tests, while replicates share tube and batch effects (global offsets up to about 0.02 fD between halves of one sample); calls within about 2 × `delta_crit` that have one sign over the whole protein should not be read as localised differences." Validate with a null experiment of 6 or more tubes of one state through the built code (as Hageman and Weis did).

Decision: no action: not justified as a separate item. The offset seen in two-against-two splits is the tube-to-tube variation the replicate test already measures, and the proposed reading rule was an opinion. Only the clustering of false positives is kept, under S4-1.

#### S4-6

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/compare.py:1391-1456 (`compare_population_counts`), `compare_choices`; src/hxex/analysis/populations.py:226-241.
- **evidence:** 
- "The number of populations differs between the samples" has no test. In the 2 v 2 split null (repro_03): `differs` in 155 of 2,211 peptide-times (7.0 %), not `borderline` in 19 (0.9 %); residue choices disagree in 278 of 5,580 (5.0 %).
- Real tutorial analysis (repro_11): `differs` 77 of 491 (15.7 %), clear 21 (4.3 %); residue choices disagree 108 of 1,240 (8.7 %).
- So roughly half of the plain "differs" rows and of the residue "two in one sample only" marks are at the null level; the `borderline` filter is what separates them (null 0.9 %).
- Caveat: the null sets hold 2 replicates, the real ones 3-4.
- **action:** state that only non-borderline rows are findings and give the null rate; draw or report the borderline ones as such at the residue level too (compare_choices has no borderline notion).

Decision: needs a test: a design note and a scratch evaluation first. Candidates: relabelling the replicates between the two samples and deciding each relabelled set again (no refit needed), and the present borderline rule with its rate measured at the real replicate numbers; judged on the tutorial's no-difference splits and a simulation with known truth, for peptides and residues.

#### S4-7

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (derivation and table)
- **where:** src/hxex/analysis/compare.py:793-802 and 1297-1310 (`shared` positions); docs/guide/statistics.md:152-173.
- **evidence:** 
- "Same states" is decided by a position difference being not significant. The K=2 position thresholds are 0.078 (low) and 0.065 fD (high), 4 to 5 times the K=1 threshold, and the position tests called 0 of 818 in the null. A real position shift of up to about 0.07 fD is therefore read as "shared".
- The share difference is then defined as -(K=1 difference)/separation and copies the K=1 verdict: 43 of 88 peptide rows and 819 of 927 residue rows are `shared`; all 43 peptide rows carry the K=1 p and `significant` exactly (repro_01).
- The 194 significant residue population rows are therefore largely restatements of K=1 calls under an assumption of equal states, not independent evidence. The guide says the two "do not confirm each other" but not that equal positions are assumed rather than shown.
- **action:** state: "where no position difference is detected (detection limit about 0.07 fD), the states are assumed equal and the K=1 difference is expressed as a share difference; this is an attribution, not a separate test." Report shared and own rows separately.

Decision: state as an attribution and report shared and own rows separately; no change of method.

#### S4-8

- **category:** LIMITATION (selection before the test)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/species.py:951-971 (`replicate_outlier`), 873; docs/HISTORY.md item 140.
- **evidence:** 
- Tutorial (repro_04.py part 1): the filter removes 16 spectra. Plain pooled s goes from 0.0146 to 0.0114; robust s from 0.0091 to 0.0090. `delta_crit` 0.01587 to 0.01563; significant peptide rows 368 to 372. The 4 added rows are peptides where a replicate was removed.
- Value-level null simulation with the filter's rule copied (repro_05b, log-sd of peptide variances 0.46): hybrid null rate 0.93 to 1.14 % (n = 3) and 1.38 to 1.53 % (n = 4), with 0.2 % of values removed. With stronger variance spread (repro_05, log-sd 0.67): 1.0 to 1.6 % and 1.65 to 2.3 %, with 0.9 % removed. The tutorial removes 0.5 %.
- At 3 sd instead of 6 the rate rises to 2.9-4.8 %. Gaussian equal variances: no effect at 6.
- Mechanism: the limit is 6 typical sd, which is only about 2 own sd for the noisiest peptides.
- The value 6, like the robust `delta_crit`, was chosen on the private benchmark (HISTORY 140: 148 outliers there).
- Other thresholds tuned on datasets whose results are then shown: screen levels (owner's scoring of benchmark pages), `max_fD` 1.1 (FD quantiles of the benchmark and tutorial), min_population (simulation, benchmark and tutorial controls), tier limits (S4-2).
- **action:** state that replicate outliers (0.5 % of tutorial spectra) are removed before the test and that this raises the null rate by 10-60 % relative; always report `left_out_summary.csv`. Validate the filters on a dataset not used to choose them.

Decision: state; validate the limit on a dataset not used to choose it.

#### S4-9

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED (derivation with the pinned functions)
- **where:** src/hxex/analysis/residues.py:5-16, 642-695; src/hxex/analysis/compare.py:1159-1211 (gate: any covering peptide).
- **evidence:** 
- repro_10.py with `_coverage` and `_weighted`: three overlapping peptides, a true 0.5 fD difference at residues 3-6 only. Every residue of the first peptide reads +0.18 and the overlap reads +0.10; 11 of 26 residues pass z and `delta_crit` (true: 4), and the gate passes them all since the covering peptide is significant.
- The residue value is a coverage-weighted local average of peptide averages (pyHDX weighting), not a residue-resolved estimate.
- The private noise simulation (older code, HISTORY 209-210) found 14-15 % of truly unchanged residues called in samples with real changes, and 25-38 % of unchanged windows by the "any residue" rule.
- On the tutorial the 975 significant residue-times lie in 387 blocks.
- **action:** state: "residue values are weighted averages of the covering peptides; a significant residue means that the local average differs and a covering peptide differs, at the resolution of the peptide overlaps; residue counts are not counts of independent findings." Report blocks, not residues.

Decision: state; count blocks, not residues, in text.

#### S4-10

- **category:** GAP
- **severity:** Medium
- **status:** CONFIRMED (what exists) / PLAUSIBLE (what a rerun would show)
- **where:** docs/guide/statistics.md:44-48, 64-67, 104-117, 169-173; docs/HISTORY.md items 202, 206, 209-211, 281; compare.py:1601 ("Evaluated on the noise simulation's truth ... private").
- **evidence:** 
- Every false-positive and power figure quoted for the residue test, the gate, the region test, the K = 2 average and the shared positions comes from the private noise simulation (analysis_examples/noise_sim, residue_gate; one seed; run 2026-10-29 to 2026-11-04 with the code of those dates, before the noise models of HISTORY 291, 461 and 475), or from the private benchmark.
- That simulation draws independent noise per spectrum (replicate factor on brightness only): it has no tube effect, the property that dominates the real null (S4-1, S4-5).
- The only pinned-code, published-data null is this audit's 2 v 2 split (repro_03, repro_07), which reproduces the private split-half record (peptides 0.8-1.2 %, residues 0.2-1.1 % with older code; now 1.0 % and 1.2 %).
- **action:** validate: rerun the simulation on the built code with a shared per-replicate effect (rho about 0.4, offsets about 0.01 fD) and several seeds; report false positives at peptide, residue and region level and power for small and large differences. Cite the tutorial split null in the paper. What would confirm: those runs.

Decision: rerun the simulation on the built code with a shared replicate effect and several seeds; cite the tutorial split.

#### S4-11

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/species.py:365-381 (`_by_replicate`: a replicate is `(run, rep)` as the reader numbered it); docs/guide/statistics.md:17-19; docs/guide/outputs.md:627-641.
- **evidence:** 
- The analysis does not know what a replicate is: tubes labelled separately and repeated injections of one tube enter the same Welch test and the same `delta_crit`.
- With tubes (the tutorial), the scatter contains labelling and timing variation and the test asks whether the samples differ beyond tube-to-tube variation of one preparation.
- With injections of one tube, s and the replicate variance contain only LC-MS repeatability, so `delta_crit` and p are too small for any claim beyond "these two tubes differ".
- The only place the kind is recorded is free text in `[analysis.summary]`.
- For SpecExport `rep` comes from the file name, so it is the same tube across peptides and charge states (src/hxex/io/specexport.py:46); HISTORY 205 notes other readers may not guarantee that.
- **action:** state in the methods what the replicates are and that the test's claim follows from it; consider a warning when the summary's replicate kind is not given.

Decision: the summary table's replicate row gets a fixed choice (separately labelled samples, or repeat injections of one sample). `hxex analyse` warns when it is not given: 'The project does not say what the replicates are. If they are repeat injections of one labelled sample, the replicate scatter leaves out the variation between labellings, and a significant difference may come from the labelling and not from the samples.' With injections the sentence goes under the comparison tables.

#### S4-12

- **category:** UNSUPPORTED
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/compare.py:804-815 (peptide population, own positions: normal z on `lever_population` errors); src/hxex/analysis/populations.py:157-168; compare.py:985 with 1285.
- **evidence:** 
- The share's error combines the K=1 error and the two position errors as independent first-order terms, although all three come from the same spectra, and compares with a normal quantile.
- Null (repro_03): at the residue level the population z and threshold test alone calls 85 of 1,132 both-two rows (7.5 %; 84 are `residue_test_only`, 1 significant after the gate). At the peptide level 2 of 408.
- So the population z statistic is not calibrated; the gate carries the result.
- **action:** state as for S4-1 (the z test is a screen; the peptide gate decides); validate on the built-code simulation.

Decision: state, as S4-1.

### Low

#### S4-13

- **category:** LIMITATION
- **severity:** Low
- **status:** CONFIRMED
- **where:** docs/guide/statistics.md:44-48, 64-67, 79-80; module docstring compare.py:18-23.
- **evidence:** 
- The guide's tutorial numbers are from older code: "the same peptide differences, all 326 of them" (now 372 significant of 476 tested); "97.5 % of the tutorial's residue calls agreed"; the percentages of lines 79-80.
- statistics.md:207 calls the rule "the hybrid rule of Hageman and Weis" without the differences of S4-3 (the summary table's notes 8-9 do say "robust").
- The audit prompt's "fixed rho 0.2" is not in the code: HISTORY 205 says "measured, not adopted", and residues.py has no rho.
- **action:** fix the wording: refresh the numbers from a pinned run; add "with a robust typical replicate scatter and the run's typical replicate number" at statistics.md:207.

**Second check (independent, claim C-4):**

C-4. VERDICT: REPRODUCED (one nuance)
- statistics.md lines 46-48, 53-57, and 64-65 carry "747 of 756 (98.8 %)", "all 326", "99.5 %", "0.4 to 0.8", "9 of 756", "97.5 %", and "89 %".
- HISTORY 159 (dated 2026-10-24, code 1874fb0) holds 98.8 / 99.5 %, "the other 9 and 15", 0.4-0.8, and 97.5 / 88.8 %, and says the guide page was started then with the tutorial's numbers. That predates per-bin noise as the default (213), the population test in the analysis, and 461. "326" is not in HISTORY itself, only implied.
- Current tutorial tables (c2_c4.py, c4b.py): compare_peptides.csv has 491 K = 1 rows, 476 with a Welch p (15 have one replicate on a side), and 372 significant. There are 739 species and labelled times, not 756.
- noise-model.md lines 42-48: "about 20 % and 70 %" is HISTORY 213's 724 to 864 (+19 %) and 589 to 984 (+67 %), and "about 1 % ... with either model" is its split-half figure. That per-bin model was HISTORY 191's with `model_error` 9 %, which HISTORY 461 removed.
- Nuance: the "about 1 %" false rate still holds numerically under the pinned code (my C-1 split-half: peptides 1.0 %, residue-times 1.2 %). The 20 % / 70 % gains are not re-measured for the pinned model.

Decision: refresh the numbers from a pinned run and add the 'robust' wording.

### Checked and found correct; not checked

CHECKED-CORRECT
1. All test columns of the tutorial tables follow from the stated formulas (repro_01.py): compare_peptides K=1 (491 rows: delta, both se, delta_se to 1e-5; Welch t and p to rounding of the sd columns; `significant` 0 mismatches), K=2 ranks (0 mismatches), population rows (own: z, p, threshold = crit/separation, 0 mismatches; shared: p and `significant` identical to K=1, delta = -ΔK1/separation), compare_residues (1,240 rows, z = delta_shared/delta_shared_se, 0 mismatches), compare_residues_K2 (2,246), compare_populations (927).
2. `delta_crit` recomputed from the table's sd and n columns gives 0.015631, the value written; the pinned API reproduces 372 calls and 0.0156310 (repro_02).
3. The threshold's form t(1-α/2, n_a+n_b-2) · s · sqrt(2/n) with 2.7764 at n = 3 is the published equation (primary text read).
4. The chi-square-median scaling makes the median of scaled variances consistent for σ² under equal normal variances (derivation: var·df/σ² ~ χ²_df); simulation: as built equals plain pool (repro_05, gauss).
5. Welch's test is scipy `ttest_ind(equal_var=False)` on per-replicate values, with Welch-Satterthwaite df (1.04 to 6.0 on the tutorial); n < 2 on a side or zero variance on both gives NaN and not significant (15 rows).
6. Charge states are averaged within a replicate before any test or pooled scatter (species.py:365-381), so they are not counted as replicates.
7. The peptide gate recomputed from compare_peptides (exchanging residues after 1 N-terminal residue, prolines out, same sign, same sample and time): 0 mismatches with `peptide_support` over 1,240 rows.
8. `lever_population` derivatives and `shared_lever` error propagation are correct (derivation; rows reproduce).
9. K=2 residue differences and the residue population test are made only with a bootstrap of every spectrum at K = 2 (report/analysis.py:688-705), as the guide says.
10. Tier strength and agreement recomputed from species_uptake.csv for all 925 control residue rows: 0 mismatches; tier "two" or above on controls: 0 of 925.
11. Measured null rates of the final `significant` columns are all at or below 2 % and below the nominal 5 %: peptide 1.0 % (split) / 1.8 % (permutation), residue 1.2 %, region 0.5 %, K=2 positions 0 of 818 (peptide) and 0 of 2,270 (residue), population 0.5 % (peptide) and 0.1 % (residue).
12. Replicate scatter in fD does not depend on peptide length on the tutorial, so one fD threshold for all peptides is appropriate there.
13. The region rule in the code (mean of shared residue differences, mean of their errors, residue threshold, half-inside peptide support) matches ANALYSIS.md and HISTORY 209.
14. Multiplicity: confirmed that nothing is corrected, at any level.

NOT CHECKED, AND WHY
- A residue- or region-level null at the real 3-4 replicates: the tutorial has at most 4 replicates per sample, so only 2 v 2 splits exist; the permutation null covers peptides only.
- The private noise simulation (noise_sim, residue_gate) was not rerun on the pinned code: its bundles are from October code and a rerun with bootstraps exceeds the time limit; its figures are quoted from HISTORY and marked older code.
- The intact-peptide benchmark and the private noisy unimodal dataset were not run (private; guidance only). The Orbitrap digest has no sample-against-sample comparison of this kind.
- The region test on real, user-defined regions (the tutorial project defines none; made-up windows used), pooled forms, groups, merged RunSets and `compare_sequences`: code read only.
- Why HISTORY 205's between-peptide correlation (+0.15 to +0.20) differs from +0.42 under the pinned code: not resolved (different code and noise model then, possibly a different estimator).
- Hageman and Weis's Supporting Information (their pooled-variance details) is not in the pdfs folder: only the main text was read.
- Power of any comparison: not measured here.

Evidence folder contents: repro_01 to repro_12 (.py and .log; 05b is the calibrated variant of 05), repro_03_*.json, repro_07_*.json, repro_03_totals.log, tut/ (a 77 MB copy of the tutorial bundle and project file, needed to rerun), tut_k1_replicates.pkl.

## Evidence and reproducibility (S5)

### Reviewer's summary and notes

**Summary**
- Findings: 16 — High 3, Medium 9, Low 4. By category: UNSUPPORTED 3, ERROR (documentation against code state or evidence) 3, LIMITATION 3, GAP 6, ERROR/Low wording 1. CHECKED-CORRECT: 14 items.
- Most important 1: on the published tutorial data with the pinned code, the population test's p-value rejects one population at 0.01 in 21 % of undeuterated and 30 % of fully deuterated control spectra (24 % and 31 % of control sets). The "about once in a hundred" rate is reached only through the size rules, which were tuned on the same kind of controls.
- Most important 2: at 20 simulations the test is not reproducible across its own seed. With identical fits, 2.8 % of spectra and 3.4 % of sets (8 % of sets at two) change decision, and p-values below 1e-6 move by a median of 9 decades.
- Most important 3: K depends on run-level noise terms that are poorly determined (tutorial `b1` = 30.8 ± 18.3). The same 637 spectra fitted inside a 29-series project instead of the full dataset change K in 16.5 % of spectra and 18 % of sets.
- Evidence classes: of 52 mapped claims, 3 are CITABLE-DATA as written, 0 are CITABLE-SIM, 1 is LITERATURE verified; the rest are PRIVATE and/or measured on earlier code states. 16 carry numbers that no longer describe the current code.

Everything I ran is in `(evidence folder)/S5/` (README.md there lists scripts and runs). All runs used `src_8fc9f67`; CPU float32 single thread unless said.

### High

#### S5-1

- **category:** UNSUPPORTED
- **severity:** High
- **status:** CONFIRMED
- **where:** docs/guide/population-test.md:15-19 ("it is set so that a single population is called two about once in a hundred times"), :33-35; docs/guide/statistics.md:32-33 ("a calibrated test"); docs/ANALYSIS.md:584
- **evidence:** `repro_06_controls_p.py` on the audit's tutorial bundle (published data, built code, simulated null, 20 simulations), output `controls_p_tutorial.txt`:

  | | n | p < 0.01 | decided K ≥ 2 |
  |---|---|---|---|
  | undeuterated spectra (self) | 515 | 107 (20.8 %) | 3 (0.6 %) |
  | fully deuterated spectra (self) | 423 | 125 (29.6 %) | 20 (4.7 %) |
  | undeuterated sets | 179 tested | 43 (24.0 %) | 1 (0.6 %) |
  | fully deuterated sets | 134 tested | 42 (31.3 %) | 0 |
  | labelled sets | 630 tested | 320 (50.8 %) | 177 (28.1 %) |

  - The p-value is anti-conservative by a factor of 20 to 30 on real one-population spectra. HISTORY 469 says the same for five datasets ("control sets read two 20-24 % without a limit").
  - The ~1 % decision rate comes from `min_population` 0.10, `min_peak_sd` 10 and the 0.5 D rule. Each was chosen on control sets of the benchmark and tutorial (HISTORY 212, 457, 469), so the reported control rates are in-sample.
  - The one out-of-sample dataset, the Orbitrap digest (MSV000094510), reads 8.7 / 12.3 % (HISTORY 463, 478).
  - Simulation on built code under the stated noise model shows the opposite bias: 1 of 900 one-population sets at p < 0.01 (HISTORY 469, code b5e6430).
  - HISTORY 139's "about 1 %", which ANALYSIS.md:584 cites, was a prototype likelihood-ratio test on constant noise, not `hxex.population_test`.
- **action:** state. Suggested wording: "The decision combines a simulated-null p-value with a minimum-size rule. Under the fitted noise model the p-value is conservative; on real one-population controls it rejects at 0.01 in 20-30 % (stray signal and envelope misfit the null does not draw), and the size rule brings control sets at two to about 1 % on Q-TOF data." Then validate the size rule on data not used to set it (V2 and V6 below). Drop "calibrated" for the real-data rate.

**Second check (independent, claim B-1):**

**B-1. VERDICT: REPRODUCED** (b1.py, b1.log)
- Control spectra with step-one p < 0.01: undeuterated 109/517 = 21.1 %, fully deuterated 126/424 = 29.7 %.
- Decided K >= 2 (self): 5/517 = 1.0 % and 20/424 = 4.7 %. Every other significant spectrum (104 and 106) fails `large_enough` (min_population / min_peak_sd).
- Control sets (default `[analysis.filters]`, 185 + 185 sets): p < 0.01 in 43 undeuterated and 42 fully deuterated sets, which is 23.2 % / 22.7 % of all sets and 24.0 % / 31.3 % of the tested ones. Smallest set p: 1.0e-141 and 1.2e-175.
- Decided K >= 2 sets: 1/185 = 0.5 % undeuterated, 0/185 fully deuterated. The 42 + 42 significant sets left at one: 35 + 40 by size, 7 + 2 with the 0.5 D close-split note.
- Not tested: 51/185 = 27.6 % of fully deuterated sets (6/185 undeuterated). 164 of 416 used fully deuterated spectra are held out above max_fD at step one.
- Tail bins (K = 1 prediction < 0.5 % of its tallest bin; z with the null's own sd at the prediction): |z| > 3 in 10.1 % of 2,763 undeuterated bins and 20.7 % of 3,602 fully deuterated bins, all positive. Unflagged spectra give the same (9.9 % / 21.4 %). 22 % / 30 % of control spectra have at least one such bin.
- Corrections:
  - The claim's 24 % / 31 % is of tested sets; of all control sets it is 23 % / 23 %.
  - "Nearly all positive" is by construction: observed >= 0, prediction about 0, and the sd is floored at 0.5 % of the top, so z cannot go below about -1. The excess is still real against the Gaussian's one-sided 0.13 %.
  - The bins at >= 5 % of the top are also over-dispersed (|z| > 3 in 6.5 % undeuterated, 2.9 % fully deuterated), so the tails are not the only source.

Decision: as S2-1.

#### S5-2

- **category:** LIMITATION (Monte Carlo error not stated); GAP
- **severity:** High for the p-values as reported numbers; Medium for decisions
- **status:** CONFIRMED
- **where:** src/hxex/population_test.py:444-463 (moments of 20 draws, gamma tail); src/hxex/analysis/set_test.py:462-475, :527 (pair covariance from the same 20 draws); docs/guide/population-test.md:102, :222-224 (p shown to three digits; 0.001 / 0.1 "clear" limits); docs/guide/settings.md:326, :331
- **evidence:** runs A1 and A7seed differ only in `[run.population_test] seed` (0 against 1); `fit_k.parquet` is sha256-identical. `repro_03_seed_sets.py` output `seedsets_A1_A7seed.txt`, `cmp_A1_A7seed.txt`:
  - Self decision: 18 of 637 spectra change (2.8 %; 6.4 % of those at two in either). Examples: p 0.081 → 0.00067; 0.013 → 8.3e-7; 0.00088 → 0.055.
  - Set decision (recomputed as the guide's formulas, no analysis filter): 6 of 174 change (3.4 %; 8.0 % of sets at two), including an undeuterated control set (p 0.0004 → 0.014).
  - p stability between seeds, |log10 ratio| median / q90: 0.29 / 0.69 for p in [0.01, 0.1); 0.76 / 2.2 for [0.001, 0.01); 9.0 / 59 below 1e-6.
  - Null moments between seeds, q05-q95 of the ratio: mean 0.55-1.76, variance 0.22-3.84.
  - The replicate-covariance term is a median 58 % of the set's null variance and negative in 15 of 174 sets.
  - The run's own check moved with the seed: undeuterated control sets at two 14.3 % → 10.7 %.
  - HISTORY 161-162 ("agrees with 100 on 97-99 % of sets") is consistent with this, but was measured on prototype scripts at commit 1874fb0, sets only. The `maximum` preset raises `n_boot` to 100 but not `simulations` (src/hxex/presets.py:56).
- **action:** state and fix.
  - State: "With 20 simulations a p-value near 0.01 is known to within a factor of about 5; about 3 % of sets change with the seed. P-values below 1e-3 are extrapolations of a gamma fitted to 20 draws and are not probabilities."
  - Fix candidates: recommend `simulations` ≥ 100 for publication, as for `n_boot`; print p as "< 0.001" below that; flag sets whose decision changes when the null moments are perturbed by their sampling error.
  - Validate with V2c below.

**Second check (independent, claim B-3):**

**B-3. VERDICT: REPRODUCED, with (iii) somewhat larger than claimed** (nullsim.py, b3a.py, b3c.py, b3d.py and logs)
- Premise confirmed: `gamma_tail` on the mean and ddof-1 variance of the 20 draws is the only p-value route (population_test.py 256-270, 442-463); no rank is used.
- Method: 120 tutorial spectra (60 below and 60 above 729,000), 1,000 null draws each, made exactly as `simulate_null` makes them (same seeds; my batched version matches the stored draws).
- (i) Moments from 500 draws, size measured on the other 500: 1.11 % (se 0.05) at nominal 1 %; 1.03 % below the edge, 1.19 % above. Nominal 5 % gives 5.0 %, nominal 0.1 % gives 0.10 %.
- (ii) Moments from 20 draws (3,000 random subsets per spectrum): mean actual size 2.39 % (2.08 % below, 2.71 % above); median 1.5 %. Single 20-draw nulls: 1st to 99th percentile 0.0 to 12.8 %; 5 % of them have size < 0.1 %, 6.5 % have size > 7 %, 28 % have size > 3 %. Nominal 0.1 % gives 0.69 % actual; nominal 5 % gives 7.1 %.
- (iii) All 3,874 step-one nulls redrawn with seeds 1 and 2 on the same fits, step two as stored:

| comparison | spectra p < 0.01 flips | self K changed | sets p < 0.01 flips | set K changed |
|---|---|---|---|---|
| stored vs seed 1 | 4.8 % | 2.6 % | 4.7 % | 1.9 % |
| stored vs seed 2 | 4.7 % | 2.5 % | 4.2 % | 1.9 % |
| seed 1 vs seed 2 | 5.2 % | 2.9 % | 3.6 % | 1.3 % |

  For p < 1e-6 (968 spectra): median move 7.7 decades, 75 % move more than 3 decades, 43 % more than 10. Stored p between 1e-30 and 1e-15 becomes 1e-53 to 1e-8 (5th to 95th percentile). Sets with p < 1e-6: median 8 decades.
- (iv) presets.py: `maximum` is `_COMPLETE_RUN` with only `bootstrap.n_boot` = 100; `population_test` stays `{null: simulated, decide_up_to: False}`, so simulations stay 20.
- Correction: "about 3 %" fits the share of decided K that changes (2.5 to 2.9 % of spectra, 1.3 to 1.9 % of sets). The share whose p crosses 0.01 is about 5 % of spectra and about 4 % of sets.

Decision: as S2-3.

#### S5-3

- **category:** LIMITATION, with ERROR in documentation
- **severity:** High
- **status:** CONFIRMED
- **where:** docs/guide/part-of-a-dataset.md:13-16 ("The same spectrum … gives the same fit, the same number of populations, and the same bootstrap whatever else is in the project") against :100-107 of the same page; src/hxex/pipeline.py `_shape_part` (~:726); src/hxex/misfit.py `presummed_c`; docs/guide/noise-model.md:181-186
- **evidence:**
  - Tutorial manifest: `b1` 30.8 ± 18.3 (se 59 % of b1; per sample 32.7 ± 39.8 and 11.0 ± 20.4), from 268 of 517 controls; c = 3.36 ± 0.59 %.
  - Subset A (sample WT, peptides within residues 38-89, 29 series, 637 spectra): `b1` 30.1 ± 10.3 from only 19 of 86 undeuterated controls (8 series); onset 200,000 instead of 400,000; c = 1.19 ± 1.37 %; 2 shape bands instead of 7.
  - Same spectra, same seeds, both on the GPU, subset against full run (`cmp_A6gpu_full.txt`, `seedsets_A6gpu_full.txt`):
    - Step-1 K differs in 105 of 637 spectra (16.5 %; 36 % of those at two).
    - Set decision differs in 32 of 174 (18.4 %; 39 % of sets at two).
    - K = 1 mean differs by 0.0097 D median, 0.10 D at q99.
    - K = 1 bootstrap se ratio full/subset: median 1.58.
    - Example: WT 38-54 at 30 min, four replicates with a 40-48 % second population: set p 1.4e-17 in the subset, 0.46 in the full run.
  - Undeuterated control sets at two: 14.3 % in the subset (4 of 28, flagged `controls_two_raised`) against 1.1 % in the full run. The flag's sentence blames "another species"; here the cause is c.
  - Subset B (21 series, peptides within 55-89) silently changes noise model: "fewer than 5 series of usable undeuterated controls … one sd per spectrum", an INFO line. 66 of 462 common spectra (14 %) change K against subset A (`cmp_A1_B.txt`).
  - part-of-a-dataset.md lists `b1` but not c, the onset, the shape library or the band rules.
- **action:**
  - Fix part-of-a-dataset.md:13-16; add c, the onset and the shape library to the list.
  - State in the paper that K depends on run-level noise terms measured from the run's controls, with their standard errors.
  - Validate with V2d below.
  - Make the fallback to one sd per spectrum a WARNING.

**Second check (independent, claim C-3):**

C-3. VERDICT: PARTLY (the size reproduces; the cause list is incomplete, the guide page does disclose part of it, and the fallback is not silent)
- Run c3_WT: a copy of the project with `samples = ["WT"]`, `peptide_region = [38, 89]`, n_boot 2, CPU; 29 series, 637 spectra, same seeds. Compared with the full bundle by spectrum id (c3_compare.py).
- K (self) differs for 101 of 637 (15.9 %): 84 go from 1 to 2 and 17 from 2 to 1. `set_K` differs for 91 (14.3 %); `criterion_K` for 83 (13.0 %).
- Controls change too: undeuterated spectra at K > 1 go from 0 to 11 of 86.
- These are not near-ties from batch rounding: among the K changes the median |log10 p| difference of step one is 6.9, and only 3 % have the two p-values within a factor of 3. The K = 1 mean differs by a median 0.011 D (95th percentile 1.0 D).
- Noise terms, full against subset:

  | Term | Full | Subset |
  |---|---|---|
  | b1 | 30.8 ± 18.3 | 30.1 ± 10.3 |
  | c | 3.36 % | 1.19 % (± 1.37 in the log) |
  | onset | 400,000 | 200,000 |
  | shape bands | 7 | 2 |
  | undeuterated controls | 268 of 114 series | 19 of 8 series |

- Missing from the claim's causes: the picked bins differ in all 637 spectra (median largest relative difference 5 %, 24 spectra with another bin count). The area picking's peak width is measured from the run's controls (29.9 against 34.9 ppm), and the m/z charge terms differ. I did not separate picking from the noise terms; "because of the noise terms" is unproven as the sole cause, and b1 itself hardly moved.
- Guide: lines 13-16 do say what the claim quotes. The same page's later section "What depends on the rest of the project" lists heights or areas and the peak width, and the per-bin noise (b1 from all controls, the five-series fallback, "every fit changes a little"). So the page contradicts itself and understates, rather than denying outright. It does not mention c, the onset, or the shape library.
- Fallback (run c3_small, WT 50-89, 21 series, 462 spectra): reproduced. The manifest's `noise_curve` is null, and K (self) differs for 105 of 462 (22.7 %), `set_K` for 117 (25.3 %).
- "Silently, only an INFO line" is refuted: besides the INFO at pipeline.py:550, `fit_models` logs a WARNING (fit/models.py:297, "too few undeuterated controls ... one sd per spectrum is used instead"), which is in my run.log. `hxex info` states it (cli.py:1999) and the guide page documents it.

Decision: state plainly, in the noise model's discussion, what analysing the whole dataset brings against spectra taken alone; correct the guide page that contradicts itself.

### Medium

#### S5-4

- **category:** ERROR (documentation against current code state)
- **severity:** Medium
- **status:** CONFIRMED (each HISTORY item read; the code state is the item's)
- **where and evidence:**
  - statistics.md:45-48, :52-54, :56-58, :66-67: "747 of 756 (98.8 %)", "all 326", "99.5 %", "0.4 to 0.8 times", "9 of 756", "97.5 % … 89 %" are HISTORY 159, commit 1874fb0 (24 Oct). That predates everything since: one sd per spectrum, `best_set_K` by summed BIC, no population test, window-max picking, combined charges. The current tutorial analysis has 739 labelled sets, not 756.
  - noise-model.md:42-48: "about 20 % and 70 % more residues" and "about 1 % … with either model" are HISTORY 213. They compare one sd per spectrum with the per-bin model that carried the 9 % model-error term removed by HISTORY 461. "Either model" is therefore neither of the two models the page now describes.
  - noise-model.md:143-152:
    - "about 6 % … replicates share nearly all of it" predates HISTORY 475 (brightest band 6.3 → 11.0 %, shared share 0.5-0.9). The tutorial reads top 8 % sd about a 4-11 % mean, per-bin 5-11 %.
    - "a real second population 2 D away is found in about half of such sets instead of three fifths" is prototype arm 3w (47.5 %) against arm 1 (57.5 %). HISTORY 475 on the built estimator gives 28.3 → 22.1 %.
  - population-test.md:277-279 and ANALYSIS.md:738-740 ("4 of the 4, 14 of the 16") predate 461.
  - statistics.md:169-173 (HISTORY 281) is quoted as "the default noise model": that was 291's.
  - ANALYSIS.md:197-199 (`delta_crit` 0.136 against 0.027) is constant-noise; 213 gives 0.015-0.017.
- **action:** fix. Recompute each number on the audit's tutorial bundle, or delete it and point to the validation table. `repro_02_split_half.py` already gives the current-code replacement for the "about 1 %" (S5-7).

**Second check (independent, claim C-4):**

C-4. VERDICT: REPRODUCED (one nuance)
- statistics.md lines 46-48, 53-57, and 64-65 carry "747 of 756 (98.8 %)", "all 326", "99.5 %", "0.4 to 0.8", "9 of 756", "97.5 %", and "89 %".
- HISTORY 159 (dated 2026-10-24, code 1874fb0) holds 98.8 / 99.5 %, "the other 9 and 15", 0.4-0.8, and 97.5 / 88.8 %, and says the guide page was started then with the tutorial's numbers. That predates per-bin noise as the default (213), the population test in the analysis, and 461. "326" is not in HISTORY itself, only implied.
- Current tutorial tables (c2_c4.py, c4b.py): compare_peptides.csv has 491 K = 1 rows, 476 with a Welch p (15 have one replicate on a side), and 372 significant. There are 739 species and labelled times, not 756.
- noise-model.md lines 42-48: "about 20 % and 70 %" is HISTORY 213's 724 to 864 (+19 %) and 589 to 984 (+67 %), and "about 1 % ... with either model" is its split-half figure. That per-bin model was HISTORY 191's with `model_error` 9 %, which HISTORY 461 removed.
- Nuance: the "about 1 %" false rate still holds numerically under the pinned code (my C-1 split-half: peptides 1.0 %, residue-times 1.2 %). The 20 % / 70 % gains are not re-measured for the pinned model.

Decision: regenerate with the release code or delete, as S3-13 and S4-13.

#### S5-5

- **category:** UNSUPPORTED (claim wider than its records)
- **severity:** Medium
- **status:** CONFIRMED from the records; PLAUSIBLE for the built code on one metric. Running `arm3s/scripts/half_calibration.py fit` + `report` on an 8fc9f67 bundle of a published scan-file dataset, reporting d / (2 se_full) by role and band, would settle it.
- **where:** docs/guide/noise-model.md:30-33 ("error bars … right (0.8 to 1.3 times the halves' scatter) from … about 40,000 up on two Q-TOF datasets and an Orbitrap dataset, and so are the error bars of the positions and shares of two populations")
- **evidence:**
  - The 0.8-1.3 is the prototype arm 3s with the file's c2 (arm3s README table at ~:128-136, whole-spectrum metric 0.76-1.30; undeuterated 0.71-0.93).
  - Built-code records (README "Built check"):
    - Tool-corrected tutorial: undeuterated 0.6-0.75, fully deuterated 0.9-1.15, labelled 1.2-1.3; K = 2 0.96 / 1.05 / 0.88.
    - Benchmark mzML: 0.95-1.4 at 4e4-3e5 and 1.4-2.0 above 3e5 (errors too small); K = 2 1.04 / 0.84 / 1.57.
    - Orbitrap through the cut (HISTORY 478): K = 1 0.6-0.8; K = 2 position errors "about twice too large".
  - The halves' own z and d / (2 se_full) differ where c2·I² dominates, and the README says only the second is to be read. So the halves cannot check the proportional term's share of a whole-spectrum error without an assumption.
  - The two Q-TOF datasets are private: the benchmark, and the tutorial's raw files, which are not in the published SpecExport download.
- **action:**
  - State the measured ranges per dataset and metric.
  - Rerun the half calibration on the built code for the Orbitrap digest (published) as the citable check.
  - State: "the scan halves check the counting and floor terms; the proportional term's contribution rests on its measured size."

Decision: state the measured ranges per dataset; the tutorial's raw runs give the citable Q-TOF check.

#### S5-6

- **category:** GAP
- **severity:** Medium
- **status:** CONFIRMED
- **where:** tests/test_population_test.py, tests/test_bootstrap.py:261-281, tests/test_misfit.py, tests/test_analysis.py
- **evidence:**
  - No test measures a false-positive rate, a coverage or a power. `grep "def test_"` lists only recover / agree / structure tests.
  - The one error-calibration test (test_bootstrap.py:261) uses one sd per spectrum with the true sd given, K fixed at 2, 40 realisations, tolerance ±0.3 on the ratio. It does not use the default per-bin weights.
  - test_population_test.py:92 only tells a clear one from a clear two.
  - The comparisons have no null test at all.
- **action:** validate. Add the V1-V3 simulations as a slow, scripted suite beside the tests (not in CI), with seeds and outputs committed. This is what makes a claim CITABLE-SIM.

Decision: the validation simulations go into the repository as a slow scripted suite outside CI, with seeds and outputs committed.

#### S5-7

- **category:** GAP (evidence on earlier code, one seed)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** claims at statistics.md:94-117, :169-173, :207-217; outputs.md:794-803, :884-885; ANALYSIS.md:584-590
- **evidence:**
  - Every simulation number behind the peptide / residue / region comparisons, the K = 2 average, the shared positions and the 0.10 knee comes from `noise_sim` (HISTORY 205-212, 281): code of 29 Oct to 4 Nov, one seed ("one seed" is stated in 212, 281 and 469), data-noise arms "constant" and "V4 with (m I)²". Neither arm is the current model.
  - The recorded false rates are not small:
    - Residues, nothing differing: 0.6 / 3.5 / 4.8 % (HISTORY 211); 6.9 % with the gate on the mismatched arm (206).
    - Regions: 0.0 / 3.7 / 7.4 %, and 3 of 42 in the built check (209).
    - Peptides: 2-6 % (281).
  - The guide states none of these; outputs.md gives only the rejected rule's "about a third".
  - Current-code evidence I added (`repro_02_split_half.py` on the tutorial bundle, `split_half_tutorial.log`; nine pairings of two replicates against the other two):
    - Peptides falsely significant: 19 of 2,230 (0.85 %).
    - Residue-times: 66 of 5,580 (1.18 %), all in 3 of 9 pairings (32, 7, 27).
    - Welch p < 0.05 alone: 48 of 2,230 (2.15 %). At two against two the t-test is far below its nominal 5 %, so this null says little about the three-or-four-replicate comparisons users run.
- **action:** validate with V3 (≥ 20 seeds, current noise, three and four replicates); state the residue and region false rates with intervals.

Decision: as S4-10.

#### S5-8

- **category:** GAP (reproducibility record)
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/io/bundle.py:530-548 (`_versions`); manifest `configs.fit.backend`; `hxex info` output
- **evidence:**
  - The audit tutorial manifest holds `"backend": {"device": "auto", "dtype": "auto"}`. The device that fitted (cuda:0, RTX A4500) is only in run.log:31; `hxex info` has no such line.
  - Not recorded: resolved device, GPU model, resolved dtype, thread count, OS/platform, BLAS, and brainpy's version (it computes every natural isotope shape, src/hxex/chem/composition.py:15).
  - `chunk_plan.budget_bytes` (10,577,707,008 = half of 19.7 GiB) is the only trace of the GPU. The budget itself depends on the card's memory (src/hxex/pipeline.py:343-361), so two GPUs plan different chunks.
  - Recorded and sufficient: commit, engine and stage fingerprints, package versions, all settings with seeds, sha256 of every bundle file, input checksums, chunk plan, peak measure with shape, noise curve with shape library and dependability record.
- **action:** fix. Record resolved device and dtype, GPU name, torch thread count, platform and brainpy version in `versions` / `fitted_with`, and show them in `hxex info`. State in the paper which device and dtype made the results.

Decision: fix: record the device used, the GPU model, the number precision, the thread count, the operating system, and the isotope-pattern library's version; show them in `hxex info`.

#### S5-9

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/misfit.py (`misfit_draw`); src/hxex/population_test.py:646-655; tutorial manifest `noise_curve.shape.bands`
- **evidence:**
  - Full tutorial run, bands with tallest bin ≥ 729,000 (85 controls): flattened-top mean 4.4 % and 11.2 %, sd 8 %, per-bin leftover 5.0 % and 10.9 %, shared share 1.0.
  - For WT 38-54 at 30 min (K = 1 loss 110-142, K = 2 loss 6-9, second population 39-48 %, T = 204-265) the stored null has mean about 300 and variance about 1.1e5, with draws from 5 to 1,580; p = 0.42-0.48.
  - So in the brightest bands of this dataset the test cannot find a 40 % second population. That may be right for a saturating detector, but it is a property a paper must state.
  - The five bands below 729,000 have all variances 0 and per-bin 0, so the null there is counting noise plus a fixed mean shape.
- **action:** state: "Where the run's controls show a large reproducible misfit, the test has little or no power; report the power by brightness band." Validate with V2b.

Decision: waits for the saturation-corrected rerun, as S2-2; becomes a row of the shape-error table of S3-4.

#### S5-10

- **category:** LIMITATION
- **severity:** Medium
- **status:** CONFIRMED
- **where:** src/hxex/analysis/set_test.py (hold-out above `max_fD`); docs/guide/population-test.md:142-156; docs/guide/noise-model.md:234-241
- **evidence:** on the tutorial (`controls_p_tutorial.txt`), 51 of 185 fully deuterated control sets (28 %) and 109 of 739 labelled sets (15 %) are "not tested" (`set_test_K` 0). The fully deuterated control rate "0 %" is 0 of 134. The held-out sets are those whose K = 2 fit puts a population above fD 1.1, the ones most likely to read two. In subset A, 11 of 29 fully deuterated sets are held out.
- **action:** state the denominators wherever a control rate is given; report "not tested" beside "at two" in the dependability line and in the paper's table.

Decision: fix: 'not tested' printed beside 'at two' in the noise checks line; denominators wherever a control rate is given.

#### S5-11

- **category:** GAP
- **severity:** Medium
- **status:** CONFIRMED
- **where:** tests/test_gpu_parity.py:54-63, :111-124, :127-136, :160-177
- **evidence:**
  - Every parity test uses one sd per spectrum (`NoiseConfig sd=45`), or `estimate="replicates"`. None uses the default per-bin weights, the shape library, the null or the set test.
  - Tolerances: means 0.05 D and shares 0.02 on six clear synthetic spectra; bootstrap se median ratio 0.7-1.4; full set "same K ≥ 99 %".
  - What I measured with the default model, CPU float32 against GPU float32 (`cmp_A1_A6gpu.txt`, 637 spectra):
    - Self K differs in 3 spectra (0.5 %), all with p within 0.0093-0.0114; 0 of 174 sets.
    - K = 1 mean |d|: median 2.4e-5 D, q99 0.015 D, max 0.035 D.
    - K = 2 positions: median 1e-4 D, q99 0.4 D, max 3.6 D (another optimum in about 1 %).
    - Bootstrap se ratio q05-q95: K = 1 0.994-1.017; K = 2 0.85-1.08.
    - Null mean ratio q05-q95: 0.978-1.021.
    - c differs in the 4th digit; the shape library is not identical.
- **action:** validate. Add a parity test on the default path with stated bounds, for example K = 1 mean within 0.05 D for ≥ 99 % and decisions equal for ≥ 99 %. State in the paper that decisions with p within about 10 % of 0.01 can differ between devices.

Decision: add a parity test on the default path; state that decisions at the edge of 0.01 can differ between devices.

### Low

#### S5-12

- **category:** LIMITATION, with wording error
- **severity:** Low
- **status:** CONFIRMED
- **where:** docs/guide/part-of-a-dataset.md:27-31 ("about 0.03 in its loss"); src/hxex/fit/config.py:49-50; src/hxex/population_test.py:85-91 (tolerance 2(1e-3 + 1e-4·|nll|))
- **evidence:**
  - Same data in 5 chunks instead of 1 (`cmp_A1_A3chunk.txt`): loss differs up to 0.12 at K = 1; K = 1 mean up to 8e-4 D; K = 2 position up to 0.05 D; null mean up to 2.6 (15 % relative); 1 of 637 spectra flips (p 0.0106 → 0.0097), 0 sets.
  - float32 against float64 (`float32_vs_64.txt`): |d nll1| median 0.009, q99 3.5, max 5.1 (relative up to 0.0025). |dT| q99 7.0, max 10.2, against a tolerance of at most 0.86. For spectra with T < 30: median 0.0017, max 4.9. No decision flipped in this subset.
- **action:** state the measured sizes; consider a tolerance of about 2.5e-3 relative in `statistic_of`, or evaluating the two final losses in float64.

Decision: state the sizes now; evaluate double precision for the two final losses in scratch with the evaluation of S1-1.

#### S5-13

- **category:** LIMITATION (attribution)
- **severity:** Low
- **status:** CONFIRMED (primary text read: `hageman_weis_2019.txt`)
- **where:** docs/guide/statistics.md:207-217; src/hxex/analysis/compare.py:19-22, :367-385; src/hxex/analysis/settings.py:315
- **evidence:**
  - Hageman and Weis pool all standard deviations for the global limit and show the hybrid test on null experiments: 18 of 2,300 (0.8 %) at α = 0.05 and 0 at α = 0.01 (their Table 1).
  - hxex uses the median of chi-square-scaled replicate variances, which gave a limit five times smaller on the benchmark (0.027 against 0.136 fD, ANALYSIS.md:197), α = 0.05, charge states averaged within replicates, and no multiplicity correction. The paper's error rates do not transfer.
- **action:** state as "the hybrid criterion of Hageman and Weis with a robust (median) estimate of the pooled replicate variance"; give hxex's own null rate (S5-7 and V3).

Decision: as S4-3.

#### S5-14

- **category:** ERROR (test does not test what it names)
- **severity:** Low
- **status:** CONFIRMED
- **where:** tests/test_bootstrap.py:205-220
- **evidence:** `test_same_seed_same_result_and_a_measurement_does_not_depend_on_the_others` builds a subset, but asserts only `both == again`: the subset twice. The full run `a` is never compared with the subset. The matching population-test check (tests/test_population_test.py:179-183) does compare, at rtol/atol 1e-4.
- **action:** fix: compare `both.mean_se` with `a.mean_se[pick]`, with a tolerance since batches round differently.

**Second check (independent, claim C-5):**

C-5. VERDICT: REPRODUCED
- tests/test_bootstrap.py lines 205-220 by reading: `both` and `again` are both bootstraps of `sub`; nothing compares them with `a[pick]`.
- The subset is also fitted with a different FitConfig (default k_max, where the full fit used k_max = 2).
- c5_c6.py runs the missing comparison in the test's own setup: the subset's `mean_se` equals the full run's rows exactly (largest difference 0.0), with either k_max. The property holds there; the test just does not assert it.
- That setup has one sd per spectrum and synthetic ids, so it says nothing about a real run's run-level noise (C-3).

Decision: fix the test.

#### S5-15

- **category:** ERROR (wording)
- **severity:** Low
- **status:** CONFIRMED
- **where:** src/hxex/fit/measurements.py:259-281; docs/guide/part-of-a-dataset.md:18-25; src/hxex/fit/optimise.py:78-80, :269-271
- **evidence:** `repro_04_keys.py`.
  - The identity ends with the label, which for SpecExport is the file name (example: `…undeut␟Non-D-1-z2.csv`). A renamed file gets other random numbers, contrary to "do not depend … on how the files are laid out".
  - Keys are CRC-32. All 3,874 tutorial keys and 1,169 ion keys are distinct. The chance of at least one collision is 0.2 % at 3,874 spectra, 7.6 % at 26,000 and 69 % at 100,000. Two colliding spectra share every draw.
  - The k-means seed is `(seed + key) % 2**31`, so seed and key are not independent streams there.
- **action:** state "the file's name is part of it"; use a 64-bit hash and `default_rng([seed, …, key])` throughout.

**Second check (independent, claim C-6):**

C-6. VERDICT: REPRODUCED
- `measurement_identity` (measurements.py 259-281) joins sample, peptide, modification, start, end, charge, replicate, time, role, and `binned.label`. io/specexport.py:444 sets `label=path.name`.
- c5_c6.py: two file names for an otherwise identical spectrum give keys 949896015 and 3782480256, so a renamed file gets other random numbers. This contradicts part-of-a-dataset.md lines 18-25 and the function's own docstring.
- `stable_keys` is CRC-32 (optimise.py:80). The chance of at least one collision is 0.17 % at 3,874 spectra, 7.6 % at 26,000, and 69 % at 100,000.
- Addition: the k-means start's seed is `(seed + key) % 2**31` (optimise.py:275), so for that stream the chance doubles (14.6 % at 26,000).
- Consequence, by reading: two colliding spectra share start jitter, bootstrap, and null streams (bootstrap.py:474, population_test.py:649). That makes two spectra's random draws identical; it is a correlation, not a wrong fit.

Decision: correct the guide's sentence now (the file's name is part of a spectrum's identity). A 64-bit key only together with the next change that makes every bundle refit.

#### S5-16

- **category:** GAP (known-limit evidence)
- **severity:** Low
- **status:** PLAUSIBLE; confirm by printing `p` at shape_library.py:222 for the tutorial controls and checking that `use` excludes every zero.
- **where:** src/hxex/shape_library.py:222-223
- **evidence:** every run, including the audit tutorial run, prints `RuntimeWarning: invalid value encountered in divide` and `divide by zero` at `r = ((o - p) / p)[use]`. The division is made before the mask. Results look finite (library written), so the mask probably removes them.
- **action:** fix: mask first. Warnings in the noise stage of the reference run should not reach a methods supplement unexplained.

**Second check (independent, claim B-6):**

**B-6. VERDICT: REPRODUCED (the stored library is unaffected)** (b6.py, b6.log)
- By derivation: lines 222-223 compute `((o - p) / p)[use]` and `(v / p ** 2)[use]`, with `use = p >= 0.05 * p.max()` and `p.max() > 0` checked first. Every bin with p = 0 is outside `use`; nothing else in `_control` divides by unmasked p (T uses `p[ui]`; Ha uses `max(v, 1e-300)`).
- Numerically, on all 941 tutorial controls with their stored K = 1 fits: 51 have a predicted bin exactly 0, and the function raises exactly the two warnings ("divide by zero", "invalid value"). r and cv are bit-identical to mask-first versions for every control; every stored quantity (r, cv, res, coef, d, m) is finite; the library built both ways is equal (`==` and `to_dict()`).
- run.log shows the same two warnings at shape_library.py 222 and 223.
- No correction. An `np.errstate` or mask-first indexing would only silence the warnings.

Decision: fix: mask before dividing.

### Checked and found correct; not checked

---

#### 1. Evidence map

Classes: **CD** citable data (tutorial, Orbitrap digest), **CS** citable simulation on built code, **PRIV** private data only, **PROTO(x)** measured on prototype or earlier code state x, **LIT-v / LIT-u** literature verified / unverified, **NONE**. "Current?" says whether the number still describes 8fc9f67.

| # | Claim (file:line) | Evidence found | Class | Current? |
|---|---|---|---|---|
| 1 | statistics.md:45-47: fits alone give the same number of populations for 747 of 756 (98.8 %), same 326 peptide differences | HISTORY 159 ✓ | PROTO(1874fb0), tutorial | No (S5-4) |
| 2 | statistics.md:48: 99.5 % on a larger dataset | HISTORY 159 ✓ | PROTO(1874fb0) + PRIV | No |
| 3 | statistics.md:52-54: replicate scatter 0.4-0.8 of the full errors | HISTORY 159 ✓ | PROTO(1874fb0) | No (bootstrap errors fell 2-5× at 461) |
| 4 | statistics.md:56-58: `max_fD_se` 0.25; 9 of 756 move | HISTORY 159; 0.25 is pyHXExpress practice (ANALYSIS.md:137) | PROTO; threshold NONE | No |
| 5 | statistics.md:66-67: residue calls agree 97.5 % / 89 % | HISTORY 159 (97.5 / 88.8) ✓ | PROTO(1874fb0) | No |
| 6 | statistics.md:79-80: K = 2 without bootstrap agree 0-63 % against 59-96 % | not found in HISTORY by search (item 204 names the rule, not these numbers) | unverified | ? |
| 7 | statistics.md:94-95: far-apart K = 1 misses by a third to two thirds of a deuteron | HISTORY 210 (0.29 D, 0.67 D) ✓ | PROTO(31 Oct), one seed | Unknown |
| 8 | statistics.md:104-106: five times closer; a fifth to a quarter switched; 0.02 fD | HISTORY 210 (0.066 → 0.013; 594/3,139, 199/756) ✓ | PROTO + PRIV + tutorial | No (set decisions changed) |
| 9 | statistics.md:113-117: independent-error formula loses 7-16 points; right error loses none | HISTORY 210-211 ✓ — but "none" holds only for the matching-noise arm (86.8 → 86.2); the mismatched arm keeps half the loss (86.8 → 79.6) | PROTO, one seed | Overstated |
| 10 | statistics.md:126-129: K = 3 average 0.28 D against 2.8 D; 15 and 3 sets | HISTORY 344 (0.28 / 2.77) ✓; "15 and 3" not located | PROTO(Nov) | ? |
| 11 | statistics.md:169-173: shared positions: no false residue, 59-69 % from 56 %, 2-3 % peptides | HISTORY 281 ✓ (peptide null 2-6 % over arms) | PROTO(d1c8a93), one seed | No |
| 12 | statistics.md:186-187: 20 resamples usable; 100 for intervals | none; derivation: relative sd of an se from 20 draws = 1/√38 = 16 % | NONE (derivable) | Yes |
| 13 | statistics.md:207-217: hybrid rule, Welch p < 0.05 and `delta_crit` | Hageman & Weis read ✓; hxex differs (S5-13) | LIT-v, modified | Yes |
| 14 | statistics.md:214-217: Masson et al. three replicates | PDF not in the folder | LIT-u | n/a |
| 15 | statistics.md:220-223: error = larger of bootstrap and replicate scatter | ANALYSIS.md:165-171; no calibration evidence | NONE | Yes |
| 16 | statistics.md:244-246, outputs.md:400-408: saturated control 0.07-0.17 D high; 22 % against 14 %; 2 % against 5 % | HISTORY 155-157 | PROTO(Oct, constant noise) + PRIV | K rates no |
| 17 | noise-model.md:30-33: halves 0.8-1.3 from 40,000 up; K = 2 too | arm3s README; HISTORY 461, 478 | PROTO(arm3s) + PRIV; built partly | Overstated (S5-5) |
| 18 | noise-model.md:34-36: old allowance 2-5× too large; K = 1 grew past the spectrum | HISTORY 460 ✓ | PROTO arms + PRIV | Yes (historical) |
| 19 | noise-model.md:42-46: 20 % and 70 % more residues | HISTORY 213 (724 → 864, 589 → 984) ✓ | PROTO(213 model) | No (S5-4) |
| 20 | noise-model.md:46-48: split-half null about 1 % | HISTORY 213 ✓; now `repro_02`: 0.85 % / 1.18 % on 8fc9f67 | CD (tutorial) with my script | Yes, with the two-against-two caveat |
| 21 | noise-model.md:60-64: halves = controls' residuals = replicate injections on two Q-TOF; Orbitrap residual `b1` 15× too large | HISTORY 449, 451 | PRIV + CD (Orbitrap), built at 451 | Yes |
| 22 | noise-model.md:74-76: about sixty bins for a file curve | HISTORY 451 (design) | NONE | Yes |
| 23 | noise-model.md:86-89: pre-summed c 3.2 % against 3.6 %; 0 on a counting-level dataset | HISTORY 460-461 ✓ | PRIV (two-format dataset) | Yes; tutorial c 3.36 ± 0.59 full, 1.19 ± 1.37 subset |
| 24 | noise-model.md:111-113: files differ 10-20 %; warn at 3 se and 10 % | HISTORY 451 | PRIV; threshold NONE | Yes |
| 25 | noise-model.md:129-131, :218-225: 20 controls per band, 5 ions for the shared share | plans/dependability_report.md | NONE (design) | Yes |
| 26 | noise-model.md:134-136: leftover "about half too small, or as nothing" | HISTORY 475 (keeps 0.47-0.68; 4 % read as 0-2.6 %) ✓ | CS-like (built at 475, private controls redrawn) + PRIV | Yes |
| 27 | noise-model.md:143-146: misfit to about 6 %, replicates share nearly all; 0-1.4 % corrected; Orbitrap bin-to-bin | HISTORY 461 | PRIV, pre-475 | No (S5-4) |
| 28 | noise-model.md:146-149: control sets about 1 %; single FD spectra 1.5-2× more often | HISTORY 461 built check; tutorial bundle 1.1 % / 0 % | PRIV + CD (tutorial, mine) | Sets yes; "1.5-2×" pre-475 |
| 29 | noise-model.md:149-152: no power lost to smooth misfit; half instead of three fifths | arm3s README (47.5 against 57.5 %); HISTORY 475: 28.3 → 22.1 % | PROTO(arm3w) | No (S5-4) |
| 30 | noise-model.md:204-207: every sample agreed with its run | HISTORY 191 | PRIV | Tutorial: per-sample `b1` 11-33, se 20-40: no power to disagree |
| 31 | noise-model.md:236-238: 1-2 % expected, raised above 5 % | dependability plan | NONE for 5 % | Yes |
| 32 | noise-model.md:250-254: passes the K-independent checks "on the datasets tried so far" | HISTORY 475, 478 | PRIV + CD (Orbitrap) | Orbitrap control sets 8.7 / 12.3 % do not pass |
| 33 | noise-model.md:260-262: width draw removed false twos but hid more real ones | HISTORY 476 | PROTO(0e465f8 + switch) + PRIV | Yes |
| 34 | population-test.md:17-19: one population called two about once in a hundred | HISTORY 139, 212, 469 | PROTO / PRIV | Not as stated (S5-1) |
| 35 | population-test.md:78-84: share limit removes no false two; 10 % holds a quarter; two-way rule +2-4 points | HISTORY 469 ✓ (79.4 → 62.2 %; +2-4) | CS-like (built b5e6430), one seed + PRIV | Close; rerun on 8fc9f67 |
| 36 | population-test.md:81-82: controls' extras mostly < 5 %, peaks 3-5 sd | HISTORY 469 ✓ | PRIV | Yes |
| 37 | population-test.md:147: genuine FD above 1.1 once in 100-200 | HISTORY 178 ✓ (q99 1.03-1.07, q99.5 1.04-1.10) | PRIV + tutorial, PROTO(Oct) | Unknown under current correction |
| 38 | population-test.md:258-262: test 10-20× the fits; times | HISTORY 168-169, 174 | measured | Audit run: both steps 20.5 min GPU |
| 39 | population-test.md:265-269: chi-square agrees about 96 %; screen skips about a third | HISTORY 169 (95.6 %; 31 %; 99.1 %) ✓ | PROTO(Oct) + PRIV | No |
| 40 | population-test.md:272-279: step to three about 40 % of a run; 4 of 4, 14 of 16, 5 others | ANALYSIS.md:738-740 | PROTO(Nov) + PRIV + tutorial | No |
| 41 | population-test.md:356-357: 0.5 D rule 5-7 % → about 1 %; nothing lost | HISTORY 457 ✓ | PRIV + tutorial, code bab094a | Tutorial now 0.6 % / 0 % |
| 42 | population-test.md:367-370: worked set p-values (7e-6, 2e-5) | arithmetic of gamma(μ = 3n, σ² = 6n) | derivable | Yes; not recomputed by me |
| 43 | ANALYSIS.md:575-577: 20 simulations agree with 100 on 97-99 % of sets | HISTORY 161-162 ✓ | PROTO(scripts, 1874fb0) + PRIV + Orbitrap | Consistent with S5-2 (96.6 % between two seeds) |
| 44 | ANALYSIS.md:584: about 1 % on simulated single populations | HISTORY 139: prototype LRT | PROTO | S5-1 |
| 45 | ANALYSIS.md:603-606: width check 7.0 → 2.8 %, 15.8 → 3.2 % | HISTORY 170-173 | PROTO(Oct) + PRIV + Orbitrap | No (flag only) |
| 46 | ANALYSIS.md:646-650: tiers: Stouffer z clipped ±3.09, agreement 0.5 / 0.33 | HISTORY 148: owner's tiers; dilution argument for 1/3 | PROTO + PRIV; thresholds NONE | Inherits S5-2's p noise |
| 47 | back-exchange.md:68-69: retention 0.34-0.64 on the B5 tutorial | tutorial controls table | CD | Not rechecked |
| 48 | back-exchange.md:83-85: with five controls a good one rejected about one run in eleven | HISTORY 219 (9.3 % at five, 4.7 % at ten: "audit simulation") ✓ | PROTO(sim, script not in repo) | The 4.7 % at ten is not stated |
| 49 | back-exchange.md:157-163: charge-state gap 0.02 / 0.11 / 0.27 D; own control cancels to 0.01-0.04; variance 3-18× | HISTORY 480 ✓ | PRIV + tutorial; built check on branch | Yes |
| 50 | back-exchange.md:181-182, :190-191: other-sample stand-in 0.006-0.012; map 0.022-0.032; median 0.040-0.054 | HISTORY 196; ANALYSIS.md:820-824 ✓ | PRIV + tutorial, PROTO(Oct, combined charges) | Rerun |
| 51 | back-exchange.md:203-204: kint beats the median in > 9 of 10 from 10 controls | HISTORY 131 ✓ | CD (published B5 data), PROTO(Oct) | Rerun |
| 52 | back-exchange.md:304-307; ANALYSIS.md:799-810: deamidated share 0.33-0.57; 0.25 separates; null q99 0.02-0.23 | HISTORY 196-197 | PRIV + tutorial (0.37-0.57) + Orbitrap (0.00) | Tutorial part citable after a rerun |
| 53 | outputs.md:437-440: purity ≥ 0.85 in matching controls; threshold 0.7 | HISTORY 434 | PRIV + tutorial + Orbitrap | Yes |
| 54 | outputs.md:455-456, :484-487, :491-505: screens; loose removes 2 %, strict 4 % | HISTORY 149-152, 199 | PRIV; Orbitrap for 199 | Thresholds set from one private dataset and the owner's scoring |
| 55 | outputs.md:884-885: "some residue" rule called about a third of neighbouring regions | HISTORY 209 (25-38 %) ✓ | PROTO, one seed | The adopted rule's own 3.7-7.4 % is not stated (S5-7) |
| 56 | ANALYSIS.md:117-122: residue values equal pyHDX 0.4.3 to machine precision | HISTORY 48; test oracle outside the repo | PRIV oracle | Not rechecked |
| 57 | ANALYSIS.md:484-488: protection errors match scatter (200 repeats) | HISTORY 104 | PROTO sim (out of scope) | n/a |

Three claims are citable as written today (20, 47, 51 after a rerun); nothing is CS in the strict sense, because no simulation script lives with the code.

---

#### 2. Reproducibility

**Demonstration** (tutorial sample WT, peptides wholly within residues 38-89; 29 series, 637 spectra; K 1-2, simulated test, bootstrap 10 at K = 1 and 2):

| Comparison | Bit-identical? | Size of the difference | Decisions |
|---|---|---|---|
| Same project twice (A1, A2) | Yes: every parquet sha256-identical, null draws included | 0 | 0 |
| 1 thread against 4 (A4thr) | Yes | 0 | 0 |
| 1 chunk against 5 (A3chunk) | No | K = 1 mean ≤ 8e-4 D; K = 2 position ≤ 0.05 D; loss ≤ 0.12; null mean ≤ 15 % | 1 spectrum (0.2 %), 0 sets |
| float32 against float64 (A5f64) | No | K = 1 mean median 4e-5, q99 0.009 D; loss up to 5.1; T up to 10 | 0 here |
| CPU against GPU, float32 (A6gpu) | No | K = 1 mean q99 0.015 D; K = 2 position max 3.6 D; se ratio 0.99-1.02 | 3 spectra (0.5 %), 0 sets |
| Test seed 0 against 1 (A7seed) | Fits yes, test no | p within a factor of about 5 near 0.01 | 18 spectra (2.8 %), 6 sets (3.4 %) |
| Subset against full dataset, GPU | No | K = 1 mean median 0.01 D; se ×1.58 | 105 spectra (16.5 %), 32 sets (18 %) |
| 21-series subset (B) against A | No (other noise model) | — | 66 of 462 spectra (14 %) |

**Ranking of what moves a decision:** dataset composition ≫ the test's seed ≫ device ≈ dtype ≈ chunking > threads (none).

**Seeds and keys.**
- Fit starts (`[seed, 1, key]` warm jitter, `[seed, 2 + restart, key]` restarts, k-means `(seed + key) % 2**31`), bootstrap draws (`[seed, 3, it, key]`), null draws (`[seed, 11, k, s, key]`) and the shared misfit (`[seed, 12, k, s, ion]`) are all keyed by the measurement's identity.
- Null refits are keyed by `null{k}.{s}:identity`.
- Seeds 0 / 42 / 0 are in the manifest.
- Run-level estimates use fixed-seed generators (noise.py:932, :1184; misfit.py:362; shape_library.py:272; deamidation.py:199), so they are deterministic given the control set.
- Caveats are in S5-15.

**Platform.** HISTORY 330 and 332: macOS differed from Linux and Windows by 4e-6 to 1.4e-4 relative in a null statistic when a series was fitted in another batch; the test tolerance is now 1e-3 absolute. That is the same order as my chunk result (null mean up to 15 % for a few spectra whose null refit lands in another optimum, median 2e-6). I could not run macOS.

**From the manifest alone?** No: see S5-8. Also, a fresh run on a machine with other GPU memory plans other chunks; the recorded plan is reused only when a run updates that bundle (src/hxex/pipeline.py:836-847).

---

#### CHECKED-CORRECT

1. Same seed, same machine: bit-identical bundles, including bootstrap and null draws (A1 = A2, sha256).
2. Thread count does not change any result (1 against 4, sha256-identical).
3. Seeds for fit, bootstrap and test are recorded in the manifest and `run_settings_used.toml`. All three stages, the null refits and the shared misfit draw are keyed by measurement or ion identity, not by position in the batch (code read; chunk run agrees to rounding).
4. The 3,874 tutorial keys and 1,169 ion keys are collision-free.
5. The replicates of one ion receive the same shared misfit stream (population_test.py:652-655).
6. Chunking changes results only at rounding level: 1 of 637 self decisions, 0 of 174 sets; the plan is recorded in `chunk_plan`.
7. CPU against GPU and float32 against float64 leave K = 1 means within 0.035 D at worst and set decisions unchanged on the demonstration.
8. Guide formulas match the code:
   - Weights with floor (0.005 × top)² and 3-bin smoothing (noise.py:474, :1230-1247).
   - T with tolerance 2(1e-3 + 1e-4·|nll|) (population_test.py:85-91).
   - Null moments with ddof = 1 on draws clipped at 0 (:444-446).
   - Gamma tail by moments (:256-269).
   - Set sums plus twice the pair covariance (set_test.py:462-475, :527).
   - `MIN_SEPARATION` 0.5 (:73, :520).
9. `delta_crit` is as documented: median of df-scaled replicate variances, t quantile at 2n − 2 (compare.py:367-385).
10. HISTORY says what the guide cites for items 131, 159, 178, 209 (25-38 %), 210, 211, 212, 213, 219 (9.3 % at five), 281, 344 (0.28 / 2.77), 457, 469, 475 and 480, apart from the staleness in S5-4.
11. Hageman & Weis 2019, primary text: Welch plus a global limit from a pooled sd; hybrid type I 0.8 % at α = 0.05 on null data.
12. Tutorial, built code: control sets at two 2 of 180 undeuterated and 0 of 134 fully deuterated (manifest `dependability.control_sets`); 1 of 179 and 0 of 134 after the default analysis filters.
13. Split-half null of the comparisons on the tutorial, built code: peptides 0.85 %, residue-times 1.18 %.
14. The manifest records sha256 of every table, input checksums, all settings, commit and five stage fingerprints, peak measure with line shape, noise curve with shape library and dependability record.

#### Not checked, and why

- Scan-half calibration on the built code: the tutorial is SpecExport (no halves); the Orbitrap rerun through the cut is over an hour of GPU. I rely on the records (S5-5).
- Whether the Orbitrap, known-answer and private bundles load under 8fc9f67: not tried; only the audit's tutorial bundle was read.
- macOS and Windows behaviour: only HISTORY 330-332.
- Step two (two against three) reproducibility: the demonstration used `k_max = 2`.
- Monte Carlo error of the residue tiers: the set-level flips of S5-2 feed them; I did not run `hxex analyse` on the seed pair. My set recomputation ignores analysis filters and the `max_fD` hold-out, so its counts are relative between the two bundles, not `hxex analyse`'s.
- The sources of "0 to 63 %" (statistics.md:79) and "15 and 3" (statistics.md:128): not found by search in HISTORY.
- Masson et al. 2019 and any literature beyond Hageman & Weis: no primary text read by me; the accepted Addendum was not re-argued.
- Other reviewers' processes were running; none of mine remain. Evidence folder is 67 MB.

# Part 2: the referee's questions

The sixth reviewer read only the three guide pages, the design note and the accepted
justification, and wrote the questions a statistics referee would put to a methods paper. The
table answers each with the findings of Part 1 or marks it open; "open" means the audit has no
measurement that answers it, and the element of Part 3 that would is named where there is one.
The referee's full text follows the table.

| Q | Class | The question in short | Answered by | What is still open |
|---|---|---|---|---|
| 1 | Fatal | Controls do not stand for labelled one-conformation envelopes (unequal exchange rates) | Partly: S1-6 (independent sites with unequal rates give a narrower envelope than a binomial, so they are not the cause of excess width), S2-4 (a continuous spread of deuteration reads as three) | A simulation of one conformation with realistic rate spreads through the whole run (V2b); or the statement that "two populations" means "not one binomial" |
| 2 | Fatal | Library, thresholds and the quoted rate come from the same controls | S2-6, S5-1 (confirmed) | A control-set rate on data that set no threshold, or leave-peptide-out (V2, V6) |
| 3 | Fatal | Twenty simulations and a gamma tail | S2-3, S5-2 (measured: size 2.2-2.7 %, seed flips, far tail not resolved) | The number of simulations for publication (V2c) |
| 4 | Fatal | The set test accumulates shared model error | S2-5 (replicates' and charge states' real p-values are dependent), S2-9; the addendum's count (on two public datasets no control set was decided two without one of its spectra decided two alone) | False-two rate against set size under a misfit the library lacks (V2b) |
| 5 | Fatal | Which numbers come from the method as described, on public data | S5 evidence map, S5-4, S5-5, S5-7 | The reruns of Part 3 |
| 6 | Fatal | Errors conditional on the number of populations and on the model | S3-4, S3-6, S3-5 | Unconditional coverage with misfit present (V1 arm b) |
| 7 | Fatal | Error and bias of the back-exchange correction | S3-1, S3-2, S3-3 (the control error is under-counted, and absent from the comparisons) | False-difference rate of two identical samples with independent controls (V3 with controls simulated) |
| 8 | Fatal | No multiplicity control | S4-4, S2-8 (confirmed; expected false entries estimated) | The owner's choice: state, or add an optional correction |
| 9 | Major | The weights contain the observed intensity | S1-3 (floor and smoothing outside the accepted text), S1-12 (no bias found at c = 3.4 %) | The bias at other c and dimmer spectra |
| 10 | Major | The statistic is not a likelihood ratio | S1-1 (what is minimised), S5-12 (tolerance), S2 checked 5 | Frequency of negative raw statistics; power against a quasi-deviance difference |
| 11 | Major | Noise parameters estimated from the fitted spectra, taken as known | S3-4 (b1 = 30.8 +- 18.3), S5-3 | Sensitivity of decisions to the curve's errors (V2d) |
| 12 | Major | The proportional term may be common-mode | Not addressed (S5-5 notes the halves cannot check that term's share) | Between-bin correlation of half differences; c after normalising each half |
| 13 | Major | Gaussian null, robust estimators, heavy tails | S2-1 and its second check (tail bins and bright bins over-dispersed), S1-3, S2-13 | A null drawn from empirical standardised residuals |
| 14 | Major | Calibration only "from about 40,000 up", in instrument units | S5-5, S3-9 | Calibration by brightness decile on public data (the tutorial's raw runs and V6b) |
| 15 | Major | Composite decision rules have unknown size and power | S2-6 (each rule removed in turn), S2 checked 8 | Size and power surfaces of the whole rule (V2a, V2b) |
| 16 | Major | Sequential steps and the chi-square stand-in | S2-4 and its second check, S2-7, S2 checked 4 and 10 | More seeds for the two-against-three step |
| 17 | Major | Tiers: Stouffer assumes independence and one hypothesis | S4-2 (confirmed on controls) | Validation of the 1/3 and 1/2 limits on simulated two-state regions |
| 18 | Major | Residue values are a weighted smoothing | S4-9 | Bias and coverage at block level on simulated truth (V3) |
| 19 | Major | Welch and the size threshold with two to four replicates | S4-3, S4-11, S3-10 | Null rate and power at 2, 3, 4 replicates with timing scatter (V3) |
| 20 | Major | The two-against-two null check does not test the method as used | S4-10, S5-7 (both state the caveat) | A null at the real design (V3) |
| 21 | Major | Residue test: normal quantile on few-replicate errors | S4-1, S4-12 | As 18 |
| 22 | Major | Data-dependent exclusions before testing | S4-8 (replicate outliers raise the null rate by 10 to 60 % relative) | Filters validated on data not used to choose them |
| 23 | Major | The average switches estimator on a pre-test | S1-7, S3-5 (the K = 1 bias by separation and share) | Comparisons with sets near the switching boundary |
| 24 | Major | Lever-rule shares and shared positions | S4-7, S3-8 | False share differences when positions differ below the detection limit |
| 25 | Major | Brightness is the only matching variable of the misfit | S2-2, S2-12 | Misfit by role, charge and length at fixed brightness |
| 26 | Major | Smooth misfit absorbed by the one-population fit | Known limit, stated in the guide (HISTORY 475, 476; evidence map rows 26, 33) | A citable planted-misfit table from the built code |
| 27 | Major | Pre-summed route: noise and misfit not separable; c = 0 fallback | S3-9, S5-5 | The tutorial data in both forms (its raw runs are citable): scan halves and the pre-summed term on one public dataset (Part 3) |
| 28 | Major | The scan halves share picking and elution | S5-5 | Wording: repeatability under fixed picking |
| 29 | Major | The route without the test | S1-8, S2-7 (measured on tutorial controls) | None: state it |
| 30 | Major | Controls forced to one population | S3-5 (confirmed that every control is its one-population mean), S3 checked 9 | Effect on fD of a flagged control read from its main component |
| 31 | Major | Reproducibility of decisions | S5 reproducibility table, S5-2, S5-8, S5-11, S1-9; O-1 of the addendum (a second run of reduced profile data fits without the per-scan cut) | A parity test on the default path; a test that an unchanged project's second run keeps every fit |
| 32 | Major | The Orbitrap dataset contradicts the headline rate | S5-1, S2-6, and the addendum (11.1 and 13.1 % of control sets on the pinned code, each rule removed in turn, the empty-bin evidence of other species) | The identity evidence per set (off-grid scores, the DDA check) on the built code (V6b) |
| 33 | Minor | The forward model is never written down | S1 "The model and loss as implemented" | The methods text |
| 34 | Minor | Variance proportional to charge | Not addressed here (HISTORY 190, private) | b1 per charge on public data |
| 35 | Minor | The floor of 0.5 % | S1-3 | Sensitivity of control rates to the floor |
| 36 | Minor | The precision threshold of the statistic | S5-12, S2 checked 5 | None |
| 37 | Minor | Failed and flat null draws | S2 checked 3 (none failed in about 139,000 draws; 12 flat at step two) | None |
| 38 | Minor | Twenty bootstrap resamples | S3-11 (se known to 16 %; "95 %" bands cover about 86 %) | None: state it or relabel |
| 39 | Minor | Charge states combined by a plain mean | S3-12 | None: state it |
| 40 | Minor | "Borderline" treats p > 0.1 as evidence of one | S4-6 | Wording |
| 41 | Minor | Deamidation correction's error | S3-3 (adds none) | Propagation of the share's error |
| 42 | Minor | Protection factors | Out of scope | |
| 43 | Minor | The quick look ships as a preset | S2-7 (agreement 85 to 89 %, not 96 %) | Mark its tables provisional |
| 44 | Minor | Simulation claims without sizes | S5-7, S3-13, S2-16 | Part 3 |

Of the eight questions the referee would hold a paper for, none is closed by existing citable
evidence: six are answered by a finding that confirms the objection (2, 3, 5, 6, 7, 8), two in
part (1, 4; for 4 the count on real control sets finds no false set from the sum). Each has a named validation in Part 3 or needs a statement in the methods.

The referee also listed 14 claims that would be accepted as they stand and 22 terms that are
undefined or used inconsistently (the variance written three ways, six K-like quantities,
"replicates", "calibrated", `min_population` with three meanings); both lists are in the full
text below and are a checklist for the methods text and the guide.

## The referee's report in full

S6 (sceptical referee): ranked questions on the five texts

SUMMARY
- 44 questions: 8 FATAL IF UNANSWERED, 24 MAJOR, 12 MINOR. Then 14 claims I would accept as they stand, 22 undefined or inconsistent terms, and what I could not check.
- Most serious (Q1): the false-positive rate of the population test is shown only on controls, which are the spectra least likely to show the within-peptide rate heterogeneity that makes labelled one-conformation envelopes non-binomial.
- Second (Q2): the misfit library, the decision thresholds, and the "about 1 % of control sets read two" validation all come from the same controls of the same datasets; nothing is held out.
- Third (Q3, Q4): 20 simulations with a moment-matched gamma tail are used for α = 0.01 and for quoted p-values down to 1e-21, and the set test sums statistics whose shared model error grows linearly with the number of spectra.
- I read only the five texts, no code and no study folders. Every "the text says" is from those texts; nothing here is confirmed against the implementation.

Abbreviations: STAT = docs/guide/statistics.md; NOISE = docs/guide/noise-model.md; POP = docs/guide/population-test.md; ANA = docs/ANALYSIS.md; ADD = noise_literature.md "Addendum 2026-12-06" (parts A-H).

---

FATAL IF UNANSWERED

Q1. Is a labelled one-conformation envelope a binomial, and do the controls stand for it?
- Passage: NOISE "The shape misfit and the population test"; ADD B item (4) and H assumption (1); ANA "The width check".
- Objection: Under EX2 with amides of different rates, the deuterium count of one conformation is a sum of unequal Bernoulli variables (Poisson-binomial), with width and skew that differ from a binomial of the same mean, most at intermediate labelling times. The null's misfit is sized only from undeuterated controls (no deuterium distribution) and fully deuterated controls (near-uniform occupancy), the two cases where this physics is absent. ADD H itself concedes that deuterated envelopes "carry 2-3 % in dim spectra the undeuterated lack" and that the misfit "is not transferable ion by ion". The claim "a single population is called two about once in a hundred times" (POP intro) is therefore not shown for the labelled spectra the test is used on. The alternative explanation of any labelled K = 2, rate heterogeneity in one conformation, is not excluded.
- Would satisfy: a simulation on the built code of single-conformation peptides with realistic intrinsic-rate spreads and protection-factor distributions (plus back-exchange with heterogeneous rates), run through the full pipeline with controls simulated as UN and FD. Report false-two rate per spectrum and per set by length, time point, and brightness. Either that, or an explicit statement that "two populations" means "not one binomial" and not "two conformations".
- Class: FATAL IF UNANSWERED

Q2. Thresholds, library, and validation all come from the same controls.
- Passage: NOISE (library from every usable control; "control sets read two ... about 1 % after the 0.5 D rule"; the `controls_two_raised` check); POP "Small populations" and "The numbers behind it"; ANA "The population test"; ADD C evidence paragraph.
- Objection: The same control spectra (a) size the null's misfit per band, (b) were used to choose `min_population` 0.10, `min_peak_sd` 10, the 0.5 D rule, `max_fD` 1.1, the 20-control band minimum, and the 40,000 limit, and (c) provide the headline false-positive rate. That rate is in-sample three times over. The 0.5 D rule is justified by taking control sets from 5-7 % to about 1 %, which is the same figure then quoted as validation. The advice to reject control sets reading two when the rate exceeds 5 % adds a further tuning loop.
- Would satisfy: out-of-sample control false-two rates, in two forms. First, leave-ion-out: the library is built without the peptide whose controls are tested. Second, on a dataset not used to choose any threshold, with all settings frozen beforehand. Report both the test alone (p < 0.01) and the composite rule.
- Class: FATAL IF UNANSWERED

Q3. Twenty simulations and a fitted gamma tail at α = 0.01 and far below.
- Passage: POP "How it decides" and "The chance: the p-value"; ANA "The test"; ADD C (McLachlan 1987 quotations) and H.
- Objection: The text's own source says a size-α bootstrap test needs at least 1/α − 1 replications (19 for 0.05, hence 99 for 0.01) and "say 350" for a useful p-value. hxex uses 20 and extrapolates with a gamma matched to the mean and variance of 20 draws. No evidence is given that the null of T is gamma in the tail. T is truncated at 0 and at a precision threshold, so the null is a point mass plus a continuous part. The variance from 20 draws has a relative error of roughly 30-40 %, which is not propagated. Decisions use p < 0.01, p < 0.001 (the borderline rule) and z clipped at 3.09; texts quote p = 6.9e-4, 7e-6, and 1e-8. "Agrees with 100 simulations on 97-99 % of sets" measures agreement of decisions, not size.
- Would satisfy: for simulated one-population data on the built code, the realised rejection rate at nominal 0.05, 0.01, and 0.001 with B = 20 + gamma against B = 1,000 empirical, per spectrum and per set; QQ plots of null T against the fitted gamma; the share of null draws with T = 0; and a statement that p-values below about 1/B are extrapolations, with the smallest p hxex will print.
- Class: FATAL IF UNANSWERED

Q4. The set test accumulates shared model error.
- Passage: POP "The population test (set)" ("spectra of different ions are independent and add nothing"); STAT "Replicates" ("more replicates make the decision firmer"); ADD D.
- Objection: T_set sums over replicates and charge states. Any deviation from the one-binomial model that is common to them contributes to T linearly in the number of spectra, while the null's standard deviation grows as its square root unless the covariance is modelled. Such deviations include the peptide's own rate heterogeneity (Q1), a co-eluting species, and ion-specific shape. Only the controls' smooth misfit is shared in the null, and only between replicates of one charge state. Charge states of one injection share the molecule population, the elution window, and co-eluters, yet are treated as independent. Adding replicates or charge states therefore drives a one-population peptide with a fixed small misfit towards "two". The covariance is estimated from 20 stored draws per pair, with the estimator's behaviour unstated (can σ²_set be reduced or go non-positive?).
- Would satisfy: the false-two rate of the set test as a function of set size (1 to 12 spectra) under a fixed ion-specific misfit the library does not contain, including a Poisson-binomial truth; the empirical correlation of T between charge states of one injection on real controls; and the rule applied when the estimated σ²_set is small or negative.
- Class: FATAL IF UNANSWERED

Q5. Which reported numbers were produced by the method as now described, and which on public data?
- Passage: STAT (98.8 %, "all 326", 97.5 %, 89 %, "five times closer", "0.4 to 0.8 times the full errors"); NOISE (three dated model changes: 31 Oct, 24 Nov, 7 Dec 2026; "20 % and 70 % more residues"; "about 1 %" in the 2-vs-2 check); ANA ("Calibration on simulated single populations: about 1 % called two (HISTORY 139)"); ADD throughout ("arm 1", "arm 3s", "hybrid" = prototype arms).
- Objection: The noise model changed three times in six weeks, and the population test's null changed with the last one. Most evidence quoted predates that or was produced by prototype "arms", not the released code. The 1 % calibration cited in ANA predates the picker change, the per-bin noise, and the misfit null. Most quantitative support is from "two Q-TOF datasets", one of which is described as private. A reader cannot tell which claims hold for the released method on data they can obtain.
- Would satisfy: a table of every quantitative claim with the code version that produced it, the dataset and its accession, and a script. Every claim retained in the paper should be regenerated with the released version on the public tutorial data, the public Orbitrap digest, or deposited simulations. Private-data numbers should be marked supporting only.
- Class: FATAL IF UNANSWERED

Q6. Error bars are conditional on K and on the model being right.
- Passage: STAT "What each source is" (bootstrap: "new random noise of the size the fit found") and "Two populations far apart"; NOISE ("allows for it where it belongs, in the population test"); ANA "The bootstrap gives errors only".
- Objection: The bootstrap is parametric with counting noise only. The reproducible shape misfit, which NOISE says reaches about 6 % of the envelope, is put in the test's null but not in the bootstrap. Fitted positions and shares can therefore be biased by a misfit the error bars exclude. K is chosen from the same spectrum and then treated as known; a spectrum near the decision boundary has a bimodal sampling distribution over K that no reported error reflects. The split-half check validates precision, not accuracy, as ADD G itself says.
- Would satisfy: coverage of the reported intervals for the mean, positions, and shares in simulations with the measured misfit present and K selected by the pipeline (unconditional coverage), separately near and far from the decision boundary. Or a statement that errors are "repeatability given K and the binomial model", with a measured bound on the bias from the misfit.
- Class: FATAL IF UNANSWERED

Q7. Uncertainty and bias of the back-exchange correction in fD and in comparisons.
- Passage: STAT "Controls"; ANA "Shared foundation" (fD = mean / n_amides, "back-exchange corrected when there are controls"), "Fully deuterated stand-ins", "Deamidated fully deuterated controls". The back-exchange guide page was outside my reading list.
- Objection: Nowhere in the five texts is it stated whether the control levels' errors enter the standard error of fD. STAT says an unreplicated control "gives the correction no error of its own", which implies replicated ones do, but no formula is given. The control error is common to every time point and every replicate of a series, so it does not appear in replicate scatter and is invisible to Welch's test. Two samples each normalised by its own FD control differ by a common scale error that the peptide comparison reads as a real difference at every time. The texts quantify such errors (stand-ins 0.006 to 0.054 in retention; deamidation 0.01-0.03; a saturated UN 0.07-0.17 D) at sizes comparable to `delta_crit` (0.027 fD is quoted). Controls are also accepted or rejected by comparison with the time points they normalise.
- Would satisfy: the error-propagation formula for fD, including the covariance of the ratio; a simulation of two identical samples with independent FD controls of realistic error, giving the false-difference rate of the Woods and residue tests; and a statement whether comparisons are made on corrected or uncorrected values, and why.
- Class: FATAL IF UNANSWERED

Q8. No control of multiplicity anywhere.
- Passage: STAT "Replicates"; ANA "Comparisons within a run"; POP "The residue tiers".
- Objection: Peptide tests (p < 0.05 and `delta_crit`), residue tests, region tests, K = 2 rank and share tests, set tests (0.01), and residue tiers (0.01) are run for hundreds of peptides, times, samples, and residues with no family-wise or false-discovery statement. The only empirical rate (about 1 % in the 2-vs-2 check) comes from a design with almost no power (Q10). Residues are not independent tests: one peptide decides many residues.
- Would satisfy: the expected number of false calls per analysis (peptides × times × samples) under a complete null on public data or simulation, or FDR-adjusted output. For residue-level maps, the unit of inference should be stated (the block between peptide ends, not the residue) with the effective number of tests.
- Class: FATAL IF UNANSWERED

---

MAJOR

Q9. The weights are not a variance function of the mean.
- Passage: POP "The numbers behind it" (v_b = max(a² + (z·b1 + c²·I_b)·predicted, (0.005·I_max)²), I_b smoothed over three bins); ADD A ("Why the variance is never taken at the OBSERVED value"; the [beyond] anchoring paragraph).
- Objection: Quasi-likelihood requires V(µ). Here V contains the observed intensity (smoothed) and a data-dependent floor, which is the construction ADD A argues against, citing Neyman's χ² bias. With y in the weight, E[(y − µ)/V(y, µ)] ≠ 0, so the estimating equation is biased by an amount no text derives. The three-bin smoothing correlates each bin's weight with its neighbours' data. The asymptotic results quoted from Wedderburn and McCullagh do not cover this estimator.
- Would satisfy: the first-order bias of amplitude, mean, and share under this V as a function of c and counts; a simulation at c = 0, 3.6 %, 6 %; and plain wording that this is a modified IRLS for which the cited theory is a motivation, not a proof.
- Class: MAJOR

Q10. The statistic is not a likelihood ratio or a deviance difference.
- Passage: POP "the statistic" (T = 2 × (loss_K − loss_K+1), "0 when the difference is negative"); NOISE ("fits of one, two, and three populations compare on the same footing"); ADD A (McCullagh and Nelder p. 349 quotation).
- Objection: Each loss is a Pearson-type sum with weights at that model's own converged prediction. The K and K + 1 losses therefore use different weights, their difference is not a quasi-deviance difference, and it can be negative for nested models, as the truncation rule admits. A model can lower its loss by predicting higher intensity in bins it misses. The "same footing" claim is not demonstrated. The simulated null repairs the size only if the simulation reproduces this behaviour exactly.
- Would satisfy: a definition of T as what it is (a difference of reweighted Pearson statistics); the frequency of negative raw T on real and simulated data; and a comparison of power against the quasi-deviance difference or against common weights taken from the K-population fit.
- Class: MAJOR

Q11. The noise parameters are estimated from the spectra being fitted and then treated as known.
- Passage: NOISE "Where the counting noise comes from" (the curve is fitted from the halves of every spectrum of the file, labelled included); `hxex info` example ("b1 median 783 +- 21 (447 to 1.1e+03)"); ADD G caveat (Grigorieff).
- Objection: a, b1, and c carry sampling error (files with about sixty bins qualify) and between-file spread of 10-20 %. None of this enters the weights, the bootstrap, or the null. The half-calibration check is not independent of a curve fitted to the same halves, as ADD concedes. The independent checks offered (charge states, control sets) are not presented quantitatively in the guide.
- Would satisfy: the sensitivity of K decisions and standard errors to ±1 se and ±20 % changes in b1 and c; half-calibration with the curve fitted on a disjoint subset of spectra (or a different file); and the charge-state calibration numbers on public data.
- Class: MAJOR

Q12. The proportional term may be common-mode, not per-bin noise.
- Passage: NOISE (odd and even halves "see ... the same elution; only their noise differs"; proportional term c² I²); ADD F.
- Objection: Odd and even scans across an LC peak differ by a common multiplicative factor (elution asymmetry, spray fluctuation). In half differences this appears as variance proportional to I² that is perfectly correlated across the bins of a spectrum. A free amplitude absorbs such a term, so it carries no shape information. Entering it as independent per-bin variance down-weights bright bins and inflates shape errors, which the split-half check cannot detect if it shares the artefact. On the benchmark c is said to be decisive for bright spectra, and there this matters most.
- Would satisfy: the between-bin correlation matrix of standardised half differences; c estimated after normalising each half to its total; and K = 1 error calibration with c from the normalised estimate.
- Class: MAJOR

Q13. Gaussian null draws and robust estimators hide the tails.
- Passage: ANA ("the null draws the Gaussian noise of the fit"); NOISE ("the robust fit absorbs the odd spectrum"); ADD B ("robust: MAD² minus the median counting variance, clipped at 0"), G ("robust sd of z").
- Objection: Every size and every check uses robust scale estimates (MAD, medians, robust sd). The simulated null is Gaussian with those variances. A likelihood-ratio statistic is driven by exactly the outlying bins that robust estimators ignore: spikes, co-eluting peaks, non-Gaussian detector noise. If standardised half differences are heavy-tailed, the null's T is too small and the test is anti-conservative, while every reported calibration still reads "about 1".
- Would satisfy: the distribution of standardised half differences (kurtosis, the share beyond 3 and 5 sd) per instrument; the null redrawn by resampling those empirical standardised residuals; and non-robust versions of the calibration ratios beside the robust ones.
- Class: MAJOR

Q14. Error calibration is claimed only "from a tallest peak of about 40,000 up".
- Passage: NOISE "The two models" (0.8 to 1.3 times the halves' scatter from about 40,000 up); c for pre-summed runs from bins "40,000 or more".
- Objection: Nothing is said about spectra below that brightness: neither the direction and size of the miscalibration nor the share of spectra affected. The number is in arbitrary intensity units that differ between a Q-TOF ADC and an Orbitrap, which contradicts "needs no information about the instrument". A band of 0.8-1.3 in sd is 0.64-1.7 in variance, and 95 % interval coverage is not reported.
- Would satisfy: the calibration ratio and interval coverage by brightness decile, including below 40,000, with the share of spectra in each decile on the public datasets; and the threshold re-expressed in a unit that transfers (counts estimated via b1, or signal-to-noise).
- Class: MAJOR

Q15. Composite decision rules have unknown size and power.
- Passage: POP "How it decides" step 2, "Small populations", "Two flags", "Peptides and times not tested"; ANA "Which spectra enter a set".
- Objection: A set is "two" only if p < 0.01, and (mean share ≥ 10 %, or ≥ 5 % with median peak ≥ 10 sd), with shares zeroed under 0.5 D, after removing spectra whose K + 1 fit exceeds fD 1.1, spectra the screens hold at one, and spectra the review holds at one. Each condition depends on the K + 1 fit of the data being tested. The nominal 0.01 is at best an upper bound under an ideal null, and the operating characteristic of the whole rule is never given. The 0.5 D rule is an absolute distance that ignores peptide length, charge, and envelope width. The max_fD hold-out depends on the back-exchange scale (Q7).
- Would satisfy: size and power surfaces of the complete rule (share × separation × brightness × set size) from deposited simulations on the built code, with the contribution of each condition; and a justification of 0.5 D relative to the envelope width.
- Class: MAJOR

Q16. Sequential steps and the chi-square(3) stand-in.
- Passage: POP ("With `k_max = 3` the same steps are taken once more"; "a spectrum the screen skipped ... takes µ = 3 and σ² = 6"); ANA "The screen with the test", "Steps that only flag"; ADD C (plug-in bias, "not done in hxex").
- Objection: The 2-vs-3 null is drawn from a fitted two-population model. The text's own source measures this to be anti-conservative, and that test is conditional on having rejected at step one. The chi-square with 3 degrees of freedom is used for screened spectra and for flag-only steps, although the same texts state that the chi-square reference is invalid for mixture LRTs and that hxex's statistic is not a likelihood ratio. A set can mix simulated and chi-square nulls.
- Would satisfy: the realised size of the 2-vs-3 step on simulated two-population data over separations and shares; the empirical null mean and variance of T for screened-type spectra against (3, 6); and the share of sets with mixed nulls.
- Class: MAJOR

Q17. Residue tiers: the combination assumes independence and a common hypothesis.
- Passage: POP "The residue tiers"; ANA "Each level from the same numbers" (weighted Stouffer of z = Φ⁻¹(1 − p) clipped at ±3.09; agreement thresholds 0.5 and 0.33; a set without a step-two test enters with z = 0).
- Objection: Stouffer's method combines independent tests of one hypothesis. Overlapping peptides test different hypotheses (a peptide is bimodal because of any of its residues) and share the sample and the injections. The clip at 3.09 and z = 0 for untested sets are ad hoc. The tier cut-offs (one third, one half) are described as the owner's. No error rate is attached to any tier, yet "strong" is defined as "a chance below 1 in 100".
- Would satisfy: simulation of a protein with a known bimodal segment and realistic peptide maps, giving per tier the rate at which truly unimodal residues are labelled "two" or "two, localised" and the localisation error in residues. Or remove the probabilistic wording and call the tiers descriptive.
- Class: MAJOR

Q18. Residue-level values are a weighted smoothing, not an estimator.
- Passage: ANA "Residue level" (weights 1/exchanging residues; "standard deviations add in quadrature with the same weights"); "A region's value is the mean of its residues and its error the mean of their errors".
- Objection: Averaging peptide fD over the residues a peptide covers assumes uniform deuteration within each peptide. No model shows that the result estimates a residue's deuteration, and its "standard error" is the error of a weighted mean of peptide values, not of a residue quantity. For K = 2, averaging rank-1 values over peptides assumes that the lower population of every covering peptide is the same molecular state. Errors treat peptides as independent although they share controls (Q7), tubes, and timing.
- Would satisfy: simulation with known per-residue deuteration showing bias and coverage of the residue values and their errors at the block level; and a statement in the paper that residue values are block-resolution weighted averages whose errors are not confidence intervals for residue deuteration.
- Class: MAJOR

Q19. The Welch and delta_crit rule with two to four tube replicates.
- Passage: STAT "Replicates"; ANA "Comparisons within a run" (delta_crit = t(1 − α/2, 2n − 2) · s · sqrt(2/n), s the median of chi-square-scaled replicate variances over every peptide, time, and sample; "n the typical replicate count").
- Objection: With n = 2 per sample, Welch's df is near 1 and p < 0.05 needs |t| of about 12.7, so the test is nearly powerless. A global s assumes homoscedasticity across peptides, times, and samples, yet scatter is said to vary with brightness and labelling time, and replicate scatter is dominated by exposure-time differences that are largest at short times. Using a "typical" n when counts differ, and a pooled s estimated in part from the samples under comparison, is not the published rule. The replicates are tubes from one stock (technical replicates), so significance does not generalise beyond that preparation.
- Would satisfy: the realised false-positive rate and power for n = 2, 3, and 4 by time point on simulated data with timing jitter; replicate sd against time and brightness on public data; and wording that inference is over technical replicates.
- Class: MAJOR

Q20. The 2-versus-2 null check does not test the method as used.
- Passage: NOISE "Comparing samples" ("compares two replicates of a sample with its other two ... about 1 % ... so the extra differences are real gains in sensitivity").
- Objection: Splitting four replicates 2 vs 2 gives a Welch test with about one degree of freedom, which rejects almost nothing. A false rate of about 1 % under that design says little about the 3- or 4-replicate comparisons users run. The inference that 20-70 % more significant residues are "real gains" does not follow. A smaller `delta_crit` from tighter replicate agreement increases both true and false calls, and the residue test uses a z statistic (Q21), not Welch.
- Would satisfy: a null comparison at the real design (two sets of 3-4 replicates of one sample from independent labelling experiments, or simulation with matched scatter) for both noise models, at peptide and residue level, with counts.
- Class: MAJOR

Q21. The residue test uses a normal quantile on errors estimated from few replicates.
- Passage: ANA ("per residue, |delta| / se above the normal quantile and |delta| above the peptides' delta_crit"; the gate "a safeguard against residue errors that are too small"; error rule sqrt(max(mean(se_i²), s²)/n)).
- Objection: The se is the maximum of a bootstrap variance and a 2-4 replicate variance, and is then referred to a normal distribution. The significance level is not stated anywhere in the five texts. The need for a peptide gate is an admission that the z test alone is anti-conservative. Where the gate passes, the residue call is a restatement of the peptide call, as STAT says for the share comparison.
- Would satisfy: the α of the residue test; its null rejection rate without the gate; and a statement that residue significance is the peptide's significance mapped to its exchanging residues, not an independent test.
- Class: MAJOR

Q22. Data-dependent exclusions before testing.
- Passage: STAT "Odd replicates", "Seeing what was left out"; ANA "Filters of K >= 2 descriptions" (replicate outlier at 6 robust sd, `above_amides`, `max_fD_se`, screens, `off_mz`, stand-in exclusion; "a spectrum accepted in the review kept").
- Objection: Removing the replicate farthest from the others and then testing the remainder with Welch's test understates variance. Filtering on a bootstrap error (`max_fD_se`) or on the K + 1 fit selects on the outcome. The review layer lets the analyst reject or accept spectra and override K after seeing the results, and accepted spectra bypass every filter. None of this selection enters any p-value.
- Would satisfy: the null false-positive rate with and without the outlier rule at n = 3 and 4; a reporting requirement (counts of reviewed, rejected, and overridden spectra per comparison), to be shown for the paper's own examples; and results with the review layer disabled.
- Class: MAJOR

Q23. The average switches estimator on a pre-test.
- Passage: STAT "Two populations far apart"; ANA (HISTORY 210 passage, `average_K`).
- Objection: The peptide average is the K = 1 mean unless the set test reads two and the populations are at least 2 D apart, in which case it is the share-weighted K = 2 mean (or K = 3). The two estimators have different biases, and the K = 1 one is admitted to miss "by a third to two thirds of a deuteron". When the two samples of a comparison fall on different sides of the switch, or replicate sets fluctuate across it, the difference contains an estimator artefact. The claimed bias reduction comes from the authors' own simulation of the favourable case.
- Would satisfy: simulation of comparisons in which a true two-state peptide has shares or separations near the switching boundary (1.5-2.5 D, p near 0.01) in one or both samples, giving bias and false-difference rate; and the distribution of the K = 1 mean minus the K = 2 weighted mean on public data for sets just below the threshold.
- Class: MAJOR

Q24. Lever-rule shares and the "shared positions" pre-test.
- Passage: STAT "Same states, different shares"; ANA (lever rule; "Where neither K=2 position comparison is significant ... judged on positions shared by both samples").
- Objection: Positions are pooled when no position difference is "found". That accepts a null on tests the text says have errors about four times larger than the K = 1 term, so pooling happens nearly always and the positions' uncertainty is then dropped. The lever rule uses the K = 1 mean as the average, the quantity the previous section says is biased for well-separated populations. The simulated support ("no residue was wrongly called different (none)") has no stated sample size.
- Would satisfy: the false-share-difference rate when positions truly differ by less than the position test can detect; the number of null cases behind "none", with the implied upper confidence bound; and confirmation of which average enters the lever rule when `average_K` = 2.
- Class: MAJOR

Q25. The brightness band is the only matching variable for the misfit.
- Passage: NOISE (bands "a factor of three wide", at least 20 controls; fewer than five takes the nearest band's); ADD B item (3), H assumption (1).
- Objection: The misfit is pooled by tallest bin only. The texts themselves say it depends on acquisition, on charge, on whether peaks were read through an attenuated channel, and on deuteration. Fully deuterated and undeuterated controls are pooled although they differ in width and position. A labelled spectrum's null therefore takes a misfit averaged over unlike spectra. The band rule (factor of three, 20 controls, 5 for the shared share) is unexplained, and the thin-band fall-back changes the null's form to independent per-bin within one run.
- Would satisfy: the misfit components by role (UN vs FD), charge, and length at fixed brightness on public data; the sensitivity of set decisions to band width and to UN-only or FD-only libraries; and the share of spectra tested under each null form per dataset.
- Class: MAJOR

Q26. The smooth misfit that a K = 1 fit absorbs.
- Passage: NOISE "What the model does not cover yet" (tilt or widening: "the run cannot tell how large they were before the fit"); the leverage sentence ("about half too small, or as nothing"); the `hxex info` example ("tilt 0.0 %, top 3.9 % ... shared 1.00" in the dimmest band).
- Objection: The library is measured from residuals after a K = 1 fit that removes most of the tilt and width, so the null under-represents exactly the directions in which a second close population acts. The text admits this and offers only a heuristic. The bin-by-bin leftover is "sized as it was before those fits took their part", but no derivation of that correction is given. The example shows a 3.9 % "top" component with shared share 1.00 in a band where the page says the misfit "grows from nothing in dim spectra".
- Would satisfy: the derivation of the leverage correction with a planted-misfit recovery table from the built code; the measured false-two rate against planted width excess; and an explanation of the dim-band example.
- Class: MAJOR

Q27. The pre-summed route cannot separate noise from misfit and falls back to c = 0.
- Passage: NOISE "Pre-summed formats"; ADD F ("the estimator cannot tell scan-to-scan noise from a reproducible per-bin misfit. Where that is wrong the weights widen and the errors read too large, never a false two").
- Objection: The only public Q-TOF dataset named (the tutorial) is pre-summed, so its errors cannot be checked by scan halves. "Never a false two" is asserted, not shown: the library is rebuilt "beyond" the estimated c, so an overestimated c shrinks the null's allowance too. With c = 0 ("fallback") the text concedes that bright spectra's errors may be too small. Agreement of 3.2 % with 3.6 % on one dataset and 0 with 0.34 % on another is two data points.
- Would satisfy: a public dataset in both formats (or the public tutorial raw files, if they exist) with half-calibration; the effect of c = 0 against the true c on K and errors; and a simulation behind the "never a false two" statement.
- Class: MAJOR

Q28. Independence of the two scan halves and of the picked bins.
- Passage: NOISE (halves "see the same peptide, the same co-eluting species, and the same elution; only their noise differs"); ADD G (Spearman p. 280 caveat).
- Objection: The halves are read "at the same positions". The picking, the window, the m/z calibration, and any smoothing or centroiding are common to both. Detector effects that depend on signal history are common to adjacent scans. The check therefore bounds only scan-to-scan white noise. The texts say so in ADD, but NOISE says "the error bars ... are right".
- Would satisfy: wording in the guide and the paper that error bars are repeatability under fixed picking; and an independent check on public data, such as charge states of one injection or replicate injections of one vial, with ratios.
- Class: MAJOR

Q29. The route without the test is admitted to be uncalibrated.
- Passage: POP intro ("nothing says how often it calls two populations where there is one"); STAT "What the fits alone tell you"; ANA `best_set_K` (summed BIC or AIC); ANA "One or two populations" (`ChoiceConfig` confidence 0.5).
- Objection: The default without `[run.population_test]` chooses K by BIC on a weighted least-squares loss with no log-variance term, with the sample size taken as an unspecified count of bins, summed over spectra. The texts say this has no known error rate. A separation "confidence 0.5" corresponds to z = 0 for a one-sided normal quantile, so the separation test would be vacuous. Yet the quick-look outputs include Woods colours and population counts.
- Would satisfy: either drop inferential language for the BIC route or give its false-two rate on the same simulations; define the BIC used (the n, the parameter count per component, the scaling of the loss); and state what z "confidence 0.5" maps to.
- Class: MAJOR

Q30. Controls are forced to one population.
- Passage: STAT "Controls" ("fitted with one population, always"; `m0_multimodal` is a note); POP "Two flags" (`undeuterated_two` is a flag only).
- Objection: A control with a co-eluting species or a broadened FD envelope is still summarised by a K = 1 mean. The same section says a far-apart K = 1 fit "settles on one of them". The zero and the scale of a series can therefore be set by a mis-fitted control with only a note. The rejection limit of 0.5 D on the undeuterated control is large relative to the differences tested.
- Would satisfy: the distribution of UN control means relative to natural abundance and of FD retention by flag status on public data; and the effect on fD of using the dominant component instead of the K = 1 mean for flagged controls.
- Class: MAJOR

Q31. Reproducibility of decisions.
- Passage: POP (20 random copies per spectrum); ANA ("at 20 simulations it agrees with 100 on 97-99 % of sets"); NOISE ("compare only runs made with the same noise model"); POP "Adding the test to finished results" ("The results are then the same as those of a new run").
- Objection: By the authors' own figure, 1-3 % of set decisions depend on the Monte Carlo draw. Nothing states whether seeds are fixed and recorded, or whether CPU and GPU runs, different batchings, or an incremental run give identical K. Kept simulations and kept fits across updates make results depend on run history unless bitwise equality is guaranteed.
- Would satisfy: K and p agreement across repeated runs with different seeds, CPU against GPU, and fresh against incremental runs, on the public tutorial data; plus the recorded items needed to reproduce a run (seed, version, settings).
- Class: MAJOR

Q32. The Orbitrap contradicts the headline rate.
- Passage: NOISE ("control sets read two populations as rarely as before (about 1 % ...)"; "1 to 2 % expected"); ADD C (Orbitrap hybrid 6.1 / 10.2 % against 7.1 / 16.9 %; tutorial 2 / 2 of about 120 against 0 / 0).
- Objection: The guide's general statement of about 1 % is contradicted by the accepted justification's own table: 6-10 % of control sets on the Orbitrap dataset, and a rise from 0 to about 1.7 % on the tutorial relative to the previous model. The guide's explanation (another ion; look at the identity checks) is offered without evidence in these texts that the excess is identity and not model failure on reduced-profile data.
- Would satisfy: the control-set rate per public dataset in the paper, with a K-independent demonstration (m/z offsets of the offending bins, DDA identity) that the Orbitrap excess is other species; and the claim restricted to the instruments where it holds.
- Class: MAJOR

---

MINOR

Q33. The forward model is never written down.
- Passage: ANA "Nomenclature" (n, p; mean = n·p; "the fit's own bound on n stays ... n_max_factor"); POP (loss only).
- Objection: None of the five texts states the predicted intensity. Is n free and continuous? How is a binomial with non-integer n defined? How is it convolved with the natural-abundance pattern? What are the per-component parameters, the constraints (shares, `min_population` in the fit, position cap), and the optimiser?
- Would satisfy: the model equation, parameter count per K, constraints, and optimiser in the methods.
- Class: MINOR

Q34. Variance proportional to charge.
- Passage: NOISE (counting noise "grows with ... the ion's charge"; z·b1·I).
- Objection: The z factor is asserted for all instruments. It is plausible for image-current detection and less obvious for MCP/ADC time-of-flight.
- Would satisfy: b1 fitted per charge on each public dataset, showing proportionality within error.
- Class: MINOR

Q35. The floor of 0.5 % of the tallest bin, and a² = 0 for pre-summed data.
- Passage: POP "The numbers behind it".
- Objection: Both are arbitrary. Empty or near-empty bins dominate the count in wide windows, and their weight sets how much a far, faint second component costs.
- Would satisfy: the sensitivity of T and K to the floor (0.1-2 %) on public data.
- Class: MINOR

Q36. The precision threshold on T.
- Passage: ANA ("values below the precision of the losses, 2 (1e-3 + 1e-4 |nll_K|) ... with one sd per spectrum ... it can reach 1 to 2").
- Objection: A truncation that reaches 1-2 is comparable to the null mean (about 3) and changes the null's shape.
- Would satisfy: confirmation that the same truncation is applied to the null draws, and its frequency.
- Class: MINOR

Q37. Failed and "flat" null draws.
- Passage: ANA ("a draw whose refits all fail is left out, logged"; `test_null_K = "flat"`).
- Objection: Dropping failed draws conditions the null on convergence. The frequency and its dependence on K are not reported.
- Would satisfy: the rate of dropped draws and flat nulls per dataset.
- Class: MINOR

Q38. Bootstrap size for standard errors.
- Passage: STAT ("Twenty resamples give usable standard errors").
- Objection: An sd from 20 draws has about 16 % relative error, and the max rule then compares it with a 2-4 replicate variance. "Usable" is not quantified.
- Would satisfy: the change in significant calls between n_boot 20 and 200.
- Class: MINOR

Q39. Charge states are combined by an unweighted mean with error sqrt(Σse²)/c.
- Passage: ANA "Combining".
- Objection: This assumes independent errors and equal precision. The texts say charge states can differ systematically (the charge-trend flag), in which case the mean is not an estimate of one quantity and the error formula understates.
- Would satisfy: a comparison with an inverse-variance mean plus a between-charge variance term; and the frequency of the charge-trend flag.
- Class: MINOR

Q40. The "borderline" rule treats p > 0.1 as evidence for one population.
- Passage: POP `compare_population_counts.csv`; ANA "Peptide".
- Objection: This is absence of evidence. It also uses p < 0.001 from 20 draws (Q3).
- Would satisfy: reword it as descriptive, or give the power at which p > 0.1 excludes a population of stated size.
- Class: MINOR

Q41. The deamidation correction.
- Passage: ANA "Deamidated fully deuterated controls".
- Objection: The share is estimated from a 3 ppm relative m/z shift with se 0.06-0.13 and applied above a 0.25 threshold chosen from the same four datasets. A share just under the threshold is left uncorrected (a discontinuity). The share's error is not said to propagate into fD.
- Would satisfy: propagation of the share's se; the behaviour around the threshold.
- Class: MINOR

Q42. Peptide-level protection factors.
- Passage: ANA "MS1 protection factors" ("Errors: from the Jacobian"; the fD0 error "understates the scatter (0.09 against 0.15)").
- Objection: One factor per peptide under EX2 with known intrinsic rates is fitted to a quantity whose scale error (Q7) is common to all time points. Jacobian errors are admitted to be too small in one regime.
- Would satisfy: a statement of the limitation, or a profile-likelihood interval.
- Class: MINOR

Q43. The chi-square quick look and presets.
- Passage: POP "A quicker look" (agrees for about 96 %; "use it to look, not for results"); NOISE (the `quick` preset).
- Objection: A shipped preset produces decisions the authors say are not for results. Users will publish them.
- Would satisfy: outputs from that route marked provisional in the tables themselves.
- Class: MINOR

Q44. Simulation claims are reported without sizes.
- Passage: STAT ("five times closer"; "7 to 16 percentage points fewer"; "59 to 69 %, from 56 %"; "2 to 3 %"); NOISE ("about half of such sets instead of three fifths"); POP ("2 to 4 percentage points more").
- Objection: No number of simulated sets, no generating parameters, no intervals. Several differences quoted are within plausible Monte Carlo error.
- Would satisfy: a deposited simulator, n per cell, and binomial intervals.
- Class: MINOR

---

CLAIMS A REFEREE WOULD ACCEPT AS THEY STAND

1. The chi-square reference is invalid for mixture likelihood-ratio statistics, and a parametric bootstrap is the standard remedy (ADD C; quotations consistent with McLachlan 1987 and McLachlan and Peel as cited).
2. The null fits must use the same routine and starts as the data fits (ADD C; ANA "refitted ... as the run fits").
3. Charge states of one injection are not replicates and are combined within a replicate before replicates are combined (STAT, ANA).
4. Separately labelled tubes are not a repeatability condition; their scatter contains exposure-time variation and should not calibrate per-spectrum errors (ADD G, NOISE).
5. Evaluating the counting variance at the fitted mean, not the observed value, with IRLS (ADD A), for the counting term. The c term is Q9.
6. A lack-of-fit allowance in the weights inflates errors and is not what the quasi-likelihood literature does (ADD A). That it "let a fit of one population grow past the spectrum" is credible as described.
7. The lower bound on a deuterated population's variance, µ(1 − r) for per-site occupancy at most r (ANA "The width check"). The derivation is correct for independent sites, and it is appropriately only a flag.
8. The deamidation identifiability argument: a binomial(n, p) mixed with share p of itself shifted one bin is a binomial(n + 1, p), so an envelope cannot measure the share (ANA). Correct.
9. With shared positions, the K = 1 difference and the share difference are one measurement and "do not confirm each other" (STAT). Correctly stated.
10. An undeuterated set cannot hold two deuterium populations, so K = 2 there indicates another species; it is kept as a flag because transfer to labelled spectra is unknown (POP, ANA).
11. K is decided per time point, never once for the whole time course (ANA).
12. Refusing K = 2 between-sample tests without a K = 2 bootstrap, and leaving `significant` empty instead of guessing (STAT).
13. The region error is not reduced with region length because residues share peptides (ANA). The direction is right, though the formula is ad hoc.
14. The explicit list of known costs and of the write-up's own inferences marked [beyond] (ADD H and the "Still unverified" section), including the note on the misprint in McLachlan and Peel p. 200. This is the standard the rest of the documentation should meet.

---

TERMS UNDEFINED OR USED INCONSISTENTLY

1. "population": a mixture component, its share, and (implicitly) a conformational state. ANA acknowledges the first two. The third is the scientific claim, and it is never separated from "component".
2. "bootstrap": (a) the parametric error bootstrap, (b) the test's simulated null, which ADD calls a bootstrap LRT and the guide calls "copies" or "simulations", (c) `populations = "bootstrap"`, a decision rule, (d) the bootstrap se of the deamidation share.
3. "hybrid": the Hageman-Weis hybrid significance rule (STAT) and the "hybrid null" (ADD).
4. "controls": UN/FD samples. They are also used as the statistical null sample without saying so.
5. "replicates": labelled tubes, control replicates, replicate injections (NOISE), and "replicate spectra" (ANA) are used interchangeably.
6. "set", "self", `K`, `set_K`, `best_set_K`, `set_test_K`, `criterion_K`, `average_K`: six K-like quantities. `best_set_K` means a BIC sum in STAT and ANA and the test's result in POP.
7. `min_population`: 0.05 in `[run.fit]`, 0.10 in `[run.population_test]`, 5-95 % or 10-90 % in `[analysis.choice]` and `SpeciesFilters`. ANA defines the tested share as "the smallest share of the K + 1 fits", POP as "the population it adds".
8. "significance" and α: 0.01 (population test), 0.05 (Welch), unspecified ("the normal quantile", "`alpha`") for residue, region, and protection tests; "confidence 0.5 / 0.95" for separation.
9. "noise sd", "its noise", "the size the fit found", "counting noise": it is not always clear whether the variance is at the prediction or at the observed intensity. NOISE's sentence "weighs every bin by the curve at the fit's own prediction (a bin the fit misses then costs what the bin holds, not what the fit would like to put there)" says both in one sentence.
10. The variance formula: ADD writes a² + z·b1·µ + c²·µ² "at the fitted mean"; POP writes (z·b1 + c²·I_obs)·predicted with a floor and smoothing; the NOISE display line writes `a2 + z x b1 x I + c2 x I^2 at the fit`. Three forms.
11. "brightness", "tallest bin", "top", "tallest peak", "40,000": no unit, and no statement whether a height or an area is meant.
12. "error", "standard error", "error bar", "full errors", "scatter": STAT says replicate-scatter errors are "0.4 to 0.8 times the full errors: too small"; NOISE says replicates "scatter more than the error bars say". These contradict each other unless they refer to different noise models, in which case STAT is stale.
13. "calibrated", "right", "about 1": used for a ratio of robust sds between 0.8 and 1.3.
14. "strong", "agreement", "weight", "localised", "undecided": tier vocabulary with a probabilistic gloss but no error rate.
15. "smooth", "shape", "tilt", "top", "skew", "leftover", "per bin", "bin-by-bin", "shared share": defined only informally. The Legendre basis in envelope-quantile position appears only in ADD.
16. "typical" (typical scatter, typical replicate count, typical shape): median, mean, or mode is not stated except once.
17. "fD", "fDavg", "K = 1 value", "average": after `average_K` was introduced, the "K = 1 value" may be a K = 2 or K = 3 weighted mean.
18. "retention": the FD label retained, and the LC retention time (ANA uses both).
19. "the loss", "nll", "criterion", "score": POP defines a weighted sum of squares; ANA writes `nll` and "Gaussian loss ... decided"; BIC is "a score".
20. "arm 1", "arm 3", "arm 3m", "arm 3s", "arm 3w", "d0-d3", "step 0 check", "HISTORY nnn": internal labels in the accepted justification that a reader cannot resolve.
21. Stale command names: ANA "Workflow" refers to `hxex resume` and to "Later: `hxex resume` adding the test", while the guides say `hxex run`.
22. "about once in a hundred": said of single spectra (POP intro), of sets (step 2), of "1 to 2 % expected" for control sets (NOISE), and of the tier's "strong".

---

WHAT I COULD NOT CHECK

- Whether the code does what these texts say. No code was read, by instruction.
- The back-exchange correction's formula and error propagation. The guide page `back-exchange-correction.md` was not among my five texts. Q7 rests on what STAT and ANA say and omit.
- Any number quoted from HISTORY items, private study READMEs, or "arm" tables. I treat them as claims.
- The literature quotations in ADD. I took them as quoted and did not open the PDFs. Where I say "consistent with", I mean with the quotations as given.
- Fragment, GUI, pooled-forms, and groups material in ANA was read but is out of scope apart from Q42.
- I wrote nothing to the evidence folder.

# Part 3: the validation suite a methods paper needs

The evidence reviewer's design follows as written: six elements (V1 to V6), each with what can be
reused, what must be rebuilt because it ran on prototype or earlier code, the table or figure it
gives a paper, and a pass criterion fixed before the run. The reviewer's evidence map (every
quantitative claim of the guide with its source and class) and the reproducibility table are in
Part 1 under scope S5.

Additions from the synthesis of the other reviewers' findings:

- **Order.** The suite is run on the code as it stands after the owner's decisions on Part 1; a
  result-changing fix (the acceptance rule, the component's centre, the controls' error, the
  misfit allowance, the number of simulations) makes earlier validation numbers stale again.
- **V1 (coverage)** should include what S3 and S1 measured in small: the one-population value of
  a two-population envelope (S1-7, S3-5), close populations (S1-5, S3-7), optimiser seeds as a
  source of spread (S1-4), and corrected values with the controls' error carried as common to a
  series (S3-1).
- **V2 (the population test)** should report the p-value and the composite decision separately
  (S2-1), by fine brightness bins across the library's band edges (S2-2), against the number of
  simulations (S2-3), and against set size under a misfit the library does not hold (S2-5, the
  referee's question 4). A simulation of one conformation with unequal exchange rates answers
  the referee's question 1.
- **V3 (comparisons)** needs a per-replicate effect shared by the peptides of a tube
  (correlation about 0.3 to 0.4, offsets about 0.01 fD; S4-1, S4-5, S4-10): the earlier private
  simulation drew independent noise per spectrum and so lacked the property that dominates the
  real null. Controls should be simulated per sample so that the correction's error enters
  (the referee's question 7).
- **V6a (the tutorial data)** as measured in this audit is the published pre-summed export,
  which carries detector compression at bright tops. The real-data rates of the population test
  there (S2-1, S2-2, S5-9) should be repeated on saturation-corrected scan files of the same
  runs before they are read as properties of the method. Those raw runs count as published with
  the dataset's paper (available on request; owner, 2026-12-15), so the repeat is citable, and
  the correction tool is in the repository (`tools/saturation_correction`).
- **A threshold-free dataset.** The minimum population, the minimum peak size, the 0.5 D rule
  and the limit above full deuteration were chosen on the control sets of the datasets whose
  rates are quoted (S2-6). One dataset that played no part, with settings frozen beforehand, or
  a leave-peptide-out split, is the only answer to the referee's question 2; the Orbitrap digest
  is the candidate and is expected to fail the plain criterion (control sets 9 to 13 %), in
  which case the paper states the rate together with the identity evidence.
- **Scan halves on public data.** Two citable scan-file datasets exist: the Orbitrap digest
  through the per-scan cut, where the records predict error ratios of 0.6 to 0.8 (errors too
  large) and positions' errors about twice too large (S5-5), and the tutorial's own raw runs
  (Q-TOF with ion mobility), which the evidence reviewer took to be unavailable. The tutorial
  therefore gives, on one public dataset: the scan-half calibration of the errors on a Q-TOF;
  the pre-summed proportional term against the scan files' own (the referee's question 27);
  the per-file noise curves in place of a counting scale known to +-59 % (S3-4); and every
  real-data rate of this audit with and without the saturation correction. This replaces the
  private benchmark as the evidence for those points. A simulation that sums scans with a
  known per-scan noise curve remains useful as the known-truth check of the pre-summed route.

## The minimal validation suite (reviewer S5's design)

Measured costs on this machine, default settings:
- CPU, one thread: fits K 1-2 22 ms per spectrum; test step one at 20 simulations 0.49 s per spectrum; bootstrap 6.3 ms per spectrum, resample and K.
- GPU: full tutorial pipeline (K 1-3, both steps, bootstrap 20 at K 1-2, set-K) 30.6 min for 3,874 spectra.
- For simulations, 40 single-thread CPU processes (about 3,600 spectra per minute for fit + test + bootstrap 10) beat the one GPU (130-250 per minute).

Every element runs the built code (pinned commit, `threads = 1`, seeds listed) from scripts committed with the paper.

| Element | Reuse | Rebuild | Output | Pass criterion, fixed before the run | Time |
|---|---|---|---|---|---|
| **V1 coverage of error bars** (K = 1 mean; K = 2 positions, shares, average; fD after correction with simulated controls). Grid: 5 brightness levels (3e3 to 1e6), 3 lengths, separation 1-8 D, share 0.1-0.5; 200 spectra per cell, about 12,000; `n_boot` 100. Arm a: stated noise a² + (z·b1 + c²·I)·µ. Arm b: plus smooth shared misfit. | Generator of `min_population/scripts/simulate_minpop.py` (ran on built b5e6430); scoring of `noise_sim/scripts/species_error.py` | Rerun on the paper's commit; add the fD arm (series with three undeuterated and three fully deuterated controls) | Table: coverage of the 95 % interval and robust sd of (estimate − truth)/se by cell; figure against brightness | Arm a: K = 1 coverage 92-97 % and robust sd of z 0.9-1.1 for tops ≥ 4e4; K = 2 with separation ≥ 2 D and share ≥ 0.2 coverage ≥ 90 %, z sd 0.8-1.25; fD coverage ≥ 90 %. Arm b reported as limits | about 4 core-h; 10 min on 40 cores |
| **V2a false-positive rate of the test under the stated model**, spectrum and set (four replicates) | `simulate_minpop.py` (900 one-population and 2,280 two-population sets) | Rerun on the commit; 5 seeds | p-value histogram; share of p < 0.01 and < 0.05; sets at two | Spectra: p < 0.01 in 0.3-2 %, p < 0.05 in 3-7 %; one-population sets at two ≤ 1 %, upper 95 % bound ≤ 2 % (4,500 sets) | 3 min per seed on 40 cores; 15 min |
| **V2b false-positive rate and power under realistic misfit.** Arms: smooth shared (tilt, top, skew at the tutorial library's sizes); ion-specific per-bin 5-7 % shared; width (the known gap of HISTORY 476); stray far component 3-5 sd at 2-5 %; saturation-type compression | `perbin_bias/scripts/impact_main.py`, `sim_controls.py` (library measured by hxex from simulated controls); `fitting_study/scripts/simulate_impact.py` d0-d4; `smooth_draw` width cells | Rebuild: all ran on a8d39ad / 0e465f8 / prototype arms; controls must be simulated inside each run | Table: false sets and power at 1 / 2 / 4 / 6 D by arm and brightness; figure of power curves | One-population sets at two ≤ 5 % in every arm the guide says is covered; width and stray arms reported as limits. Power stated, not passed. Check against HISTORY 475's 22 % at 2 D | 5 arms × 5 seeds × 3 min ≈ 75 min |
| **V2c Monte Carlo error.** `simulations` 20 / 50 / 100 / 200 × 5 seeds on the tutorial and V2a | `repro_03_seed_sets.py` | new | Agreement of set decisions between seeds against `simulations` | The setting recommended for publication gives ≥ 99 % set agreement between seeds | Tutorial at 100: about 40 min GPU a seed, or 2.6 h on 40 cores for all |
| **V2d sensitivity to the noise curve.** Redo the test with `b1`, c, the onset and the shape library perturbed by their recorded standard errors; subsampled control sets | `repro_01_compare.py`; `hxex.reuse` keeps fits when only the library moves | New hook to inject a curve | Share of sets whose decision is stable | ≥ 95 % of sets at two stable under ±1 se; report the rest as "noise-curve dependent" | 1-2 h GPU |
| **V3 comparisons** (peptide hybrid test, residue z with gate, region test, K = 2 share and position). NULL / SMALL / OBVIOUS mutants; 2, 3 and 4 replicates; ≥ 20 seeds | `noise_sim/scripts/simulate.py`, `run_arm.py`, `score_analysis.py`, `residue_fp.py`; `residue_gate/scripts/region_eval.py` | Rebuild the data-noise arms (current counting + c² model; smooth shared misfit); all earlier results are one seed on code of 29 Oct to 4 Nov | Table: false rate with 95 % interval at peptide, residue, region and K = 2 level; power for SMALL and OBVIOUS | NULL: peptides ≤ 2 %; residue-times ≤ 5 % (upper bound ≤ 7 %); regions ≤ 5 %; K = 2 tests ≤ 5 % | about 14,400 spectra a seed, 3 core-h; 20 seeds ≈ 3 h wall |
| **V4 bias of positions and shares** | V1 / V2 outputs; `noise_sim/scripts/score_spectra.py`; `residue_gate/scripts/average_estimates.py` | scoring only | Figure: bias of K = 1 mean, K = 2 positions and shares, K = 2 average against separation, share, brightness | K = 1, one population, top ≥ 1e4: \|bias\| ≤ 0.05 D. K = 2, separation ≥ 2 D, share ≥ 0.2: position ≤ 0.1 D, share ≤ 0.02. Set average within 0.1 D where the far-apart rule applies | none extra |
| **V5 known-answer set** | `reference_runs/efda847/known_answer/compare_solution.py` | Rerun on the commit (last scored at 461 / 475: 81-82 % correct) | Confusion table of true against decided K; median mean error | True ones read above one ≤ 5 % (2 of 90 at 461); true twos ≥ 3 D apart found ≥ 85 %; state the thin-band fallback it triggers | about 20 min GPU |
| **V6a tutorial data (published)** | Audit bundle; `repro_06_controls_p.py`; `repro_02_split_half.py`; `fitting_study/scripts/charge_pairs.py`, `un_vs_natural.py` | Rerun the scripts on the commit | Table: control spectra and sets with p < 0.01, at two, and not tested; undeuterated centroid against natural abundance; charge-state gap after correction; split-half null | Control sets at two ≤ 2 % with denominators; undeuterated K = 1 mean median within ±0.05 D; charge gap after own-control correction ≤ 0.1 D (HISTORY 480: −0.09 D); split-half peptides ≤ 2 %, residue-times ≤ 5 % | 31 min GPU + 2 min |
| **V6b Orbitrap digest (published)**, through the cut | `arm3s/runs/orbitrap` project; `arm3s/scripts/half_calibration.py`; `arm3m_real/scripts/control_sets.py`; `reference_runs/48abc2c/dda_check` | Rerun on the commit | Table: scan-half ratio by role and band, K = 1 and K = 2; control sets at two, with and without off-grid sets; uptake against the paper's values | Halves: K = 1 within 0.8-1.25 from 4e4. Control sets ≤ 5 % or the excess attributed with the DDA evidence. Record says it will fail both as stated (0.6-0.8; 8.7 / 12.3 %): the paper must then state the limits | about 1.5 h GPU + 1 h halves |

**Private results that a published dataset or simulation can replace:**
- Scan-half calibration on the benchmark → V6b plus a simulation of summed scans with a known per-scan curve.
- Pre-summed c against halves (3.2 against 3.6 %) → the same simulation, summing scans and running `presummed_c`.
- Shape-misfit sizes → the tutorial library (in its manifest).
- 0.5 D rule and `min_peak_sd` → tutorial controls plus V2.
- Charge-state gap → tutorial (−0.30 → −0.09 D).
- Deamidation → tutorial (0.37-0.57) and Orbitrap (0.00).
- Stand-in accuracy → tutorial leave-one-out.
- The noisy unimodal set → V2b.

**Not replaceable without publishing data:** scan halves on a Q-TOF. The tutorial's raw files are not in the published download, so publishing them (or their mzML) would close this.

---

