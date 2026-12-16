# Methods and limitations

## How we measured the shift in β Pictoris

The archive sample spans 33 observing nights. We took the first, middle and last available HARPS spectra per night, keeping unique exposures (89 total), then added 204 more from 2024 and 2025 in the archive query. Nights change at noon UTC. The sequence dated **3 September 2025 UTC** has the observing-night key `2025-09-02` and programme 115.282N.002. The 34 start times span 3.044 hours. The last measured TESS point of sector 95 was about 15 days earlier.

1. Read the reduced barycentric spectra. Use air wavelengths 3933.6614, 3968.4673, 5889.950 and 5895.924 Å. Interpolate each line on a 1 km/s grid from −300 to +300 km/s using `v = c (λ / λ₀ − 1) − 20 km/s`. Normalize by the median at |v| above 225 km/s. The nominal velocity offset affects absolute centers.
2. Retain spectra with header signal-to-noise ratio at least 50 (291 of 293). Take the median within each of the other 32 nights, then their median. This gives each reference night equal weight and excludes the entire selected night.
3. Smooth profile and reference separately with a Gaussian of σ = 1.6 km/s. Fit a positive Gaussian plus a local linear background to one minus their ratio over +20 to +46 km/s. Fit K and H independently for each exposure. Center bounds are +22 to +40 km/s. Sodium controls use direct absorption fits over −5 to +5 km/s.
4. Compare the first and last five medians. Independently fit a linear slope using all start times. The results are [tabulated here](../results/centers.csv). The endpoint medians and the slope summarize different parts of the sequence.

| Line | First five, km/s | Last five, km/s | Shift, km/s | Linear slope, km/s per hour |
| --- | ---: | ---: | ---: | ---: |
| Ca II K | 30.460 | 32.954 | +2.494 | +1.052 |
| Ca II H | 29.562 | 32.214 | +2.652 | +1.046 |
| Na D2 | −0.494 | −0.538 | −0.043 | −0.040 |
| Na D1 | −0.863 | −0.897 | −0.033 | −0.018 |

The similar calcium shifts and smaller sodium shifts weigh against a uniform wavelength offset. Sodium samples different wavelengths and line profiles. Instrumental, stellar and line-blending effects remain possible. K and H share the same exposures and physical environment.

### Is a moving component required?

All [36 variations per calcium line](../results/stability.csv) give positive shifts. We varied the reference (median, 90th percentile, pre-2021 median or 2024 onward median), smoothing (1, 1.6 or 2.25 km/s) and fit interval (18–48, 20–46 or 22–44 km/s). The resulting K shifts span 1.86–2.72 km/s and H shifts span 2.60–3.11 km/s. These are correlated sensitivity checks.

We also compared three descriptions of the unsmoothed excess absorption at 18–47 km/s. Each exposure has its own continuum, slope and nonnegative component amplitudes. Each model shares widths across exposures. The blend has two fixed centers. The drifting model has a single center that changes linearly. Holdouts remove each of six adjacent 5 km/s bands from every exposure in turn.

| Model | K fit RMS | K held-out RMS | H fit RMS | H held-out RMS |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 3.40% | 10.23% | 2.29% | 4.41% |
| Drifting | 3.00% | 9.77% | 2.00% | 3.99% |
| Two fixed components | 2.88% | 12.59% | 1.96% | 4.27% |

The blend fits the measured bins best. The drifting model predicts the omitted bins best. Neighboring bins are correlated, and every exposure contributes to training. Neither test establishes a unique physical origin. The date and feature were selected during exploration. No survey-wide false-alarm probability, orbit or mass is inferred. For context see [Kiefer et al. 2014](https://www.nature.com/articles/nature13849) and [Kennedy 2018](https://doi.org/10.1093/mnras/sty1477).

## Photometric screening

The main search keeps zero-quality-flag two-minute SPOC cadences with finite time and flux. It fits up to 32 high-frequency tones between 15 and 100 cycles per day to suppress pulsations. The two flux streams share frequencies and have separate fitted coefficients. A half-hour bin needs at least eight valid cadences.

[The detector](../exocomet_search/detector.py) smooths the binned flux, removes local quadratic trends in each window and fits round, asymmetric and reversed profiles at six widths from 2.5 to 18 hours. It requires agreement between corrected PDCSAP and original SAP aperture photometry. These streams share the same photons. The score measures fitted amplitude relative to the median and scaled median absolute deviation for that profile. Many templates and timestamps are searched, so scores have no direct false-alarm interpretation. A symmetric dip can even select an asymmetric template and an off-center time.

The default cut is a score of 3.3, fitted amplitude of at least 110 ppm and fit fraction of 0.60, followed by local depth and flank checks. The [CLI](../exocomet_search/cli.py) flags scores below 4.5, times within 12 hours of a data edge, large pointing or background excursions and missing diagnostics. Rises use the same screen. The older `strong` field only applies the score threshold.

### β Pictoris

We matched dips to the [published timing benchmark](../data/truth.csv) within three hours. Sectors 4–7 were used for development and 32–34 for testing. The recovery counts were 5/17 and 5/13. The later sectors were 87, 95 and 98. Summed good-bin time is an exposure proxy. A count of zero places a weak constraint on rare events.

The [three-box check](../exocomet_search/boxes.py) separately smooths the two-minute measurements with a 24-minute Gaussian, samples every ten minutes, and compares a central box against adjacent boxes at widths of 2–18 hours. At score 4.5 it gives five early dips, all catalog matches, and three rises. Later it gives zero of either sign. At 3.5, the later data contain two dips and two rises. See [all thresholds](../results/box_counts.csv).

Adding 30 published profile shapes at four times per sector to the **processed** series yields 167/840 early recoveries and 75/360 later recoveries for the box search. These trials miss losses earlier in the processing pipeline. They can also coincide with pre-existing triggers. They cannot calibrate an absolute occurrence rate.

### Additional stars

The replay covers a 19-star sample (66 light curves), the separate 70-star sample (192 curves), and ten further curves of two stars from the latter sample. We matched Hipparcos positions propagated to several epochs to TESS target lists through sector 109, screened on magnitude and separation, and required a unique TIC match. For the 70-star sample we chose up to five sectors per target spread over the available list. Five of 197 requested products were unavailable. The samples are selected and incomplete.

The [neighbor checks](../results/nearby.csv) compare local dips in other stars on the same camera and CCD. Several apparent events occurred at similar times in different stars. Others recurred at regular intervals. Neither a quiet field nor a high template score pins down the source.

| Event | Standard aperture | Expanded once | Expanded twice | All valid pixels |
| --- | ---: | ---: | ---: | ---: |
| HD 90132, sector 9, BTJD 1549.374723 | 772 ppm | 264 ppm | 105 ppm | 131 ppm |
| HD 188228, sector 66, BTJD 3118.395777 | 94 ppm | 96 ppm | 98 ppm | 99 ppm |

These are median **local depths** from summed target pixels. We tried three half-hour bin phases and three limits on pulsation removal per aperture. The limits selected identical tone counts in each case (five for HD 90132 and zero for HD 188228), so the nine settings include repeats. Each aperture test supplies the same re-extracted flux to both detector inputs. The [72 rows](../results/extended_apertures.csv) measure robustness to data reduction choices. The larger apertures include extra stars and background. HD 188228 has a reversed profile and one of eight comparison stars crossed the local two-unit threshold. Another dip in sector 67 coincided with pointing excursions. A change in measured light has several possible causes.

## Reproduction boundary

`python -m analysis.reproduce` verifies the bundled data and results, recalculates line centers, the main β Pictoris search and the threshold counts for the box control. `--full` also checks the sensitivity grid, model residuals, box injections, the other stellar samples and aperture tests. `analysis.verify_fits` spot-checks raw products supplied by the reader. The recorded run used Python 3.14.3, NumPy 2.5.2 and SciPy 1.18.1. Small numerical differences are possible across platforms.

The offline replay starts with derived arrays. It does not rerun archive selection, regenerate the historical HTML reports, repeat previous detector versions or recalculate every auxiliary CSV. Additional tables include direct line fits, conditional residual-block resampling, earlier injection and scramble experiments, neighbor diagnostics and companion corrections. Their uncertainties omit target selection and model choice. Treat these tables as supporting records.
