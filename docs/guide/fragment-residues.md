# Residue-level rates and protection factors from fragment ladders

With fragment ions (ETD, ECD, and other low-scrambling activations), consecutive fragments of
a ladder differ by one residue, so the difference of their deuterium follows that residue
alone. With `[analysis.fragments] fit_rates = true`, `hxex analyse` fits an exponential decay
(or rise) to every such single-residue step and writes the rate to `ladder_rates.csv`. With
`kint = true` as well and the kinetics' solvent in `[analysis.fragments.exchange]`, each step
also gets the residue's intrinsic rate and its protection factor with a standard error
(`log10_protection`, `log10_protection_se`).

**The rate fits are opt-in.** Fitting every step takes time: several minutes on a large run.
Without `fit_rates = true`, `hxex analyse` still writes `fragment_uptake.csv`,
`fragment_coverage.csv`, `closure.csv`, the fragment coverage, the ladder figures, the fragment
traces, and the closure figures, but the ladder figures show the measured points
and differences without fitted curves, and there is no `ladder_rates.csv`,
`ladder_residues.csv`, or residue-rates figure. Turn the fits on when you want the rates:

```toml
[analysis.fragments]
fit_rates = true
```

Everything below about rates, precise steps, and fitted curves applies only with
`fit_rates = true`.

**Which spectra enter.** Fragment spectra flagged `below_noise`, `poor_envelope`, `mz_shift`, or
`overlapping_ion` are left out of the ladders, the closures, and the rates by default, and
listed in `fragment_left_out.csv` (see [Experiments: fragments](experiments.md#fragments)).
In the window, the Results tree's "left out" column names them as `fragment quality flag`,
with the flags in brackets, and its "left out" filter finds them.

**When the parent has two populations far apart.** At some time points a sample holds two
populations whose deuterium differs a lot, for example a few percent of unfolded molecules
beside the folded protein. One population cannot describe such an envelope: its one-population
(K = 1) mean sits on the larger population, not on the average of the two. For peptides,
*hxex* then takes each spectrum's own two-population (K = 2) mean, weighted by the two
populations' shares, wherever the peptide's set has two populations at least 2 D apart (see
[Statistics: two populations far apart](statistics.md#two-populations-far-apart)). The fragments follow their parent: at
such a time point every fragment and precursor ion of that parent takes its own K = 2 weighted
mean too, and so does the parent's MS1 spectrum in the closure. The column `average_K` of
`fragment_uptake.csv` says which mean each row is (1 or 2). Its error comes from the bootstrap
at K = 2, which `[run.bootstrap] set_k` makes for those spectra; these errors are larger than
the K = 1 ones (about 1.7 times on the targeted dataset), because they measure the value used.
A fragment without a K = 2 fit keeps its K = 1 mean, and so does every fragment of a parent
whose set has three populations or more. The window's fragments tab follows the same rule, with
the project's `[analysis]` settings.

**Which fragment charges.** Every fragment charge the run read is analysed, each charge on
its own: its own traces, ladder, and rates (a 1+ and a 2+ ladder of one ion series are never
combined). To analyse only some charges, list them:

```toml
[analysis.fragments]
charges = [1, 2]
```

**Which fragments have data to fit.** `fragment_coverage_<parent>` is an overall quality
assessment of one parent at one precursor charge: for every fragment ion, how many time points
still have a spectrum after the spectra above are left out (and those you rejected or
excluded). There is a panel per condition. The residues of the parent run along the bottom,
with their numbers on the protein along the top. The first rows are the precursor ion (M) at
each charge. Below them is a block for each fragment charge, with a row for every cut of the
parent: the N-terminal fragment of that length (c-1, say) is the bar left of the cut, and the
C-terminal fragment that makes up the rest of the parent (z-dot) is the bar right of it, at
the same fragment charge. The left side names the N-terminal fragments, the right side the
C-terminal ones. Each bar says how many time points it kept (the undeuterated control counts
as one) and is coloured by what that allows:

- every point kept (dark);
- some left out, at least 4 kept (mid): enough to fit a rate;
- 1 to 3 points kept (pale): too few to fit rates;
- read, every point left out (white);
- targeted, never read (hatched grey): no spectrum of it was read at all.

Every cut has its row, also when nothing of it is usable, so what is missing shows. A cut
before a proline is never made, so its row is empty but for a red P on the proline. In a
kinetics run, where every scan has its own time, a bar gives the share of its scans kept
instead of a count. `fragment_coverage.csv` holds the same for every fragment ion: the time
points it could have (`points`) and kept (`kept`), its `state` (`all`, `enough`, `too_few`,
`none`, or `not_read`), and how many of its spectra each reason left out (`left_out_rejected`,
`left_out_below_noise`, and so on). It needs no rate fits.

**The ladder figure.** `ladder_<parent>_<ion>_z<charge>` shows the precursor in its top
row, then a row for each step of the ladder, read top to bottom. In each step's row, the
left panel shows the two fragments and, marked Δ in the legend, their difference: the larger
fragment's deuterium minus the smaller one's, which is the deuterium of the residue (or
residues) between them. The right panel shows that difference again, with its fitted curve
when `fit_rates = true`. In the precursor row, the right panel shows the precursor (M) itself.
A ladder too long for
`[analysis] page_size` (16 by 12 inches: the precursor and three steps) goes on over further
pages, `..._z1_2`, `..._z1_3`, each with the precursor row again at its top and its page
number in that row's title. A taller page (`page_size = [16, 30]`) holds more steps a page.

**Every fragment on one panel.** `fragments_<parent>_<condition>_<ion>_z<charge>` draws
all the fragments of one ion series (c-1 at charge 1, say) in one condition (gentle or harsh,
say) of one parent and precursor charge: their deuterium against time, one line per fragment,
from light (the shortest) to dark (the longest), each with a pale band of plus and minus one
standard error when its points have one. It shows at a glance how the ladder's fragments
compare, which the ladder figure spreads over its rows. Time is on a linear axis for a
kinetics run (every scan its own time) and on a log axis otherwise; the undeuterated control
is not drawn. Each condition has a figure of its own; it needs no rate fits. The window's
**Results** tab shows the same panels for the parent of whatever you select, with the spectra
you rejected as faded dashed lines ([the window](gui.md)): look there first to decide which
fragments the ladder should use.

**How a step is fitted.** Each point of a step counts by how well it is measured: a point
from a dim spectrum, with a large error, moves the curve less than one from a bright spectrum.
Every point's error has 0.05 D added to it, so that one very bright point cannot decide the
curve alone. A point without an error (when the bootstrap does not cover its spectrum) counts
as much as a typical point of the same step. The rate's error comes from how far the points
scatter about the fitted curve.

**Which steps count.** A step is `precise` when its decay is visible in the time range and
its rate's relative error is at most `max_rate_error` (0.5 by default):

```toml
[analysis.fragments]
fit_rates = true
max_rate_error = 0.3      # stricter: rate_se / rate at most 30 %
```

**One value per residue.** `ladder_residues.csv` combines a residue's precise estimates from
the N-terminal ladder (c ions, say) and the C-terminal ladder (z ions), weighted by their
errors. It never combines different activation conditions (gentle and harsh), precursor
charges, fragment charges or runs, and never two ion types of the same ladder (c and c-1
come from the same peaks, so they are not independent): with both c and c-1 you get one row
for c with z and one for c-1 with z. `agreement` says whether the two ladders agree
(`agree`), disagree beyond their errors (`disagree`: look at both before using the mean), or
whether only one ladder measures the residue (`single`).

**Error ranges in the figures.** Every point of the ladder and closure figures carries a
light bar of plus and minus one standard error, when the points have one (they need a
bootstrap or replicates; a kinetics run fitted without a bootstrap has none). Every fitted
curve of the ladder figure has a shaded band of plus and minus one standard error of the
fit, whatever the points carry; with many points the band is narrow. In the residue-rates
figure, the rate, the amplitude and the protection factor of each step have error bars.
