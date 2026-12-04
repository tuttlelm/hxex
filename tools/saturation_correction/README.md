# Detector saturation in Waters ion-mobility HDX data

`saturation_correction.py` checks whether the detector of a Waters ion-mobility run (SYNAPT HDMS)
read its bright signal wrong, and undoes it where that can be done. It is a standalone tool beside
*hxex*, not part of the installed package. It uses *hxex* (its isotope envelopes and its reading of
a project's files), so run it with the Python that has *hxex* installed:

```bash
python tools/saturation_correction/saturation_correction.py check hxex.toml
python tools/saturation_correction/saturation_correction.py correct hxex.toml \
    --response response.json --out corrected
```

## Why

On some acquisitions, a drift-bin point that is bright reads lower than it should, more so the
brighter it is (detector saturation). The tallest peaks of a bright envelope are then flattened.
*hxex* reads such a flattened envelope as wider than one population, and fits a second population
that is not there: on the data this tool was built on, labelled spectra were fitted with more than
one population in 18 % of the dim ones and in 97 % of the brightest.

Uptake values are not affected when every charge state has its own undeuterated and fully
deuterated control, because the distortion acts on a spectrum and on its controls alike. The
distortion matters for the shape of the envelope: the number of populations, their shares, and
their positions.

Two kinds were measured on SYNAPT data:

- **Compression (saturation)**: a SYNAPT G2-Si with MassLynx 4.1 (2020). Bright points read low
  (0.54 of the truth at 30,000 per drift bin, 0.30 at 85,000). This can be undone from the raw
  data, because it depends on each point's own height within its drift bin.
- **Gain**: a SYNAPT G2-S with MassLynx 4.2 (2023). Bright points read high, not as a function of
  their own height alone. This cannot be undone; the tool says so and does not correct it.

Which acquisition setting gives which kind is not known. Exported spectra (summed over drift time)
cannot be corrected: the drift dimension is gone.

## Before you start

- **mzML files with their drift bins.** Convert the `.raw` files with msconvert and the option
  `--combineIonMobilitySpectra`. It writes each scan as one spectrum holding every drift bin's
  points, with a "raw ion mobility array" giving each point's drift time; nothing is summed.
- **An *hxex* project file that reads them** (`[input] format = "mzml"`): the peptide table,
  `rt_elution_windows.csv` if you have one, and `[[input.runs]]` with the undeuterated and fully
  deuterated controls marked by `role`. The tool reads the files the way *hxex* does, so each ion's
  retention window and drift range are the ones *hxex* will read, also when *hxex* finds them
  itself. Projects with fragment ions are not handled (peptides at MS1 only).
- Undeuterated controls: the response is measured on them.

An HDExaminer "All Results" table also works in place of the project file:
`--table ALLRESULTS.csv --mzml FOLDER` (columns Experiment, Sequence, Charge, Deut Time, Actual RT,
IMS Range; optional m/z Shift, Max Inty; a file is `FOLDER/<Experiment>.mzML` unless `--files`
maps experiments to file names).

## check

```bash
python saturation_correction.py check hxex.toml [--all] [--out response.json] [-j 4]
```

It measures two things and prints a verdict:

1. **The response**, from the undeuterated controls: for each isotope peak in each scan and drift
   bin, what was read over what natural abundance predicts, by the predicted height. It is measured
   on all the ions and on each half of them; the halves should agree. Below 0.85 between 10,000
   and 100,000 per drift bin means compression; above 1.15, gain.
2. **The scan-to-scan variation** of each drift-bin point, per file: how much a point changes from
   one scan to the next against its level. Counting predicts how much; between 5,000 and 30,000 per
   point, less than predicted means compression (the detector squashes the fluctuations), more
   means gain. This needs no reference envelope, so it works on labelled runs too (`--all` checks
   every file, not only the controls).

The verdict is **compression**, **gain**, **no clear distortion**, **too dim to tell**, or
**unclear** (the two measures disagree). It also says how many measurements reach 10,000 and
20,000 per drift bin. It writes `response.json` (read by `correct`) and `response.png` (the
response with its two halves, and the variation per file).

Units: the area of an isotope peak in one scan and one drift bin, divided by 1.0645 times its
width (45 ppm), which makes it about the peak's height. One ion adds 14 to 20 of these units on
the runs measured; the tool prints the value for yours ("one ion").

## correct

```bash
python saturation_correction.py correct hxex.toml --response response.json --out corrected \
    [--only FILE ...] [--onset 20000] [-j 4]
```

Only after `check` found compression; it refuses otherwise. For every peptide ion in every file:

- In the ion's retention window and drift range, every point below 20,000 per drift bin (the
  onset) is divided back through the measured response. The cells (one scan, one drift bin) are
  then fitted as brightness times one envelope, and the points at or above the onset take the
  fitted value.
- Just outside the window (half the window's width before and after it, three drift bins either
  side), points below the onset are divided back through the response; brighter ones are left.
- Every raw point under a corrected isotope peak is multiplied by that peak's correction. Where
  two ions claim the same points, the brighter claim wins.

The output is a copy of each mzML with the same name, in which only those intensities changed.
Point the project's `[input] data_root` at the output folder (or copy the project file and change
it) and run *hxex* as usual. `corrections.csv` lists every ion: its brightest drift-bin point, the
share of its signal taken from the fit, and its envelope before and after. A file corrected once is
refused if given again.

Each file takes about a minute and 1 to 2 GB of memory; `-j` sets how many run at once. The
corrected copies are as large as the originals.

## What it was checked against

On a 2020 dataset of 84 runs (three variants of one protein, SYNAPT G2-Si) and a 2023 dataset (SYNAPT G2-S):

- The 2020 runs read as compression in every control file, the 2023 runs as gain (not corrected).
- Undeuterated envelopes against natural abundance, by the ion's brightest scan point, before and
  after: centroid off by +0.113 and +0.005 D at 50,000 to 100,000, +0.216 and +0.005 D at 100,000
  to 300,000. Undeuterated runs of another sample on the same 2020 instrument, corrected with
  the curve from the first dataset, gave the same (+0.123 and -0.009 D).
- *hxex* on the plain and the corrected files of all 84 runs, with the same project otherwise:

  | spectra with more than one population | below 10,000 | 10,000-30,000 | 30,000-100,000 |
  |---|---|---|---|
  | labelled, plain / corrected | 18.1 / 18.0 % | 34.6 / 12.9 % | 97.3 / 13.5 % |
  | fully deuterated, plain / corrected | 0.5 / 0.5 % | 9.5 / 0 % | 4 of 4 / 0 of 4 |

  (by the measurement's brightest drift-bin point). Replicates of one time point agreeing on the
  number of populations: 82 % plain, 86 % corrected. Dim spectra are unchanged.

## Limits

- Compression only, and only from mzML files with their drift bins.
- Peptide ions in the project's peptide table only; other signal is left as it is.
- Points above the measured response are never divided back: the onset must lie inside it
  (checked).
- Measured on one compressing acquisition so far.
