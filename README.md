# Exocomet Search

An open-source Python detector for short dips in NASA TESS light curves, with a separate analysis of changing absorption in ESO HARPS spectra of **β Pictoris**. The repository includes measurements, control experiments, and enough data to repeat the main analysis offline.

**Research status · exploratory.** We found a change in the calcium absorption profile worth following up. The observations leave several explanations open. No new exocomet is confirmed.

[Run the analysis](#run-the-analysis) · [Methods and limitations](docs/methods.md) · [Data and credits](data/README.md) · [Contribute](CONTRIBUTING.md)

## A three-hour change in β Pictoris

On 3 September 2025, HARPS recorded 34 exposures of β Pictoris between 07:07 and 10:10 UTC. A redshifted feature moved in both calcium lines. Comparing the first and last five exposures, the fitted center shifted **+2.49 km/s in Ca II K** and **+2.65 km/s in Ca II H**. The two sodium lines shifted by less than 0.05 km/s in magnitude.

![The fitted centers of both calcium lines increase together over three hours. Two sodium controls remain close to their starting values.](figures/calcium.svg)

The direction of the calcium shift persisted under [36 analysis choices per line](results/stability.csv). A moving absorption component and a changing mixture of stationary components can both produce this pattern. We selected this night after inspecting the spectra, and our TESS data do not cover it. [Earlier work by Kennedy](https://doi.org/10.1093/mnras/sty1477) discusses comparable shifts in this system. We make no claim of priority.

Explore the [34 measurements](results/track.csv), [control lines](results/centers.csv), [competing models](results/comparison.csv) and [293 source observations](data/observations.csv).

## What the transit search found

| Search | Result | What it means |
| --- | --- | --- |
| β Pictoris benchmark | [10 of 30 published events](results/recovery.csv) recovered within three hours, including 5 of 13 in the test sectors | The detector still misses most published events. |
| β Pictoris over time | [11 dips in 160.27 days, then zero in 82.17 days](results/epochs.csv) | An independent box search also found fewer late dips. Sensitivity is low and the samples are small. A decline in comet activity remains uncertain. |
| 70 additional stars | [192 light curves](data/astars_coverage.csv) spanning 4,188.9 usable star-days yielded 95 dips and 47 rises | Of 48 dips flagged for review, 35 came from HD 80081, which has [regularly recurring minima](results/eclipse_times.csv) about 1.002 days apart. |
| HD 188228 and HD 90132 | A faint dip in HD 188228 persisted across four apertures. The HD 90132 dip weakened sharply in larger apertures. | [Ten follow-up light curves](results/extended_events.csv) yielded no further high-priority dip. Neither star has a secure interpretation. |

A trigger is a request for closer inspection. The detector also reports upward fluctuations and time-reversed profiles to expose false positives. A high score alone cannot establish a transit.

## Run the analysis

Use Python 3.11 or newer and a fresh virtual environment. From a checkout of this repository, install the package and run the short offline replay.

```bash
git clone https://github.com/ambientchiefbridge-cmd/exocomet-search.git
cd exocomet-search
python -m pip install .
python -m unittest discover -s tests -v
python -m analysis.reproduce
```

For the full replay, add the wider stellar searches, alternative calcium fits, competing line models, 1,200 box-search injection trials and 72 aperture checks. Redraw the plot with the second command.

```bash
python -m analysis.reproduce --full
python -m analysis.figure
```

The replay reads the bundled arrays, checks [SHA-256 digests](SHA256SUMS) and compares the recalculated values with the saved measurements. It exits with an error on a mismatch. [The methods](docs/methods.md) explain which historical results are supplied for context only.

### Search your own observation

Download an uncompressed, two-minute SPOC light curve ending in `_lc.fits` from [MAST](https://mast.stsci.edu/) or [the TESS manifest](data/tess.csv). Run one sector at a time and use a new output filename.

```bash
python -m exocomet_search observation_lc.fits --out candidates.csv
```

Times are BTJD (BJD in TDB minus 2,457,000). Depths are in parts per million. Positive depth denotes a dip. The reported time is the template anchor and can differ from the light minimum. `priority` means the trigger passed basic checks for gaps, pointing and background.

## Earlier searches

Download the repository and open these standalone reports in a browser. They document earlier stages of the project and use different samples and selection rules.

- [HD 100546, first search](docs/Exocomet-search.html) and [follow-up](docs/Second-look.html)
- [42 debris-disk stars](docs/Debris-disks.html)
- [Detector development and a companion-star check around HD 172555](docs/Exocomet-detector.html)

## Reuse

The [MIT license](LICENSE) covers the software. Please retain the [observatory credits, data terms and literature references](data/README.md) when reusing the science products. Cite the repository URL and the commit you used so others can repeat your analysis.
