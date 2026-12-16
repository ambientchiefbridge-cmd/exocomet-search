# Data, provenance and reuse

## Finding the originals

- [TESS product manifest](tess.csv) lists 515 uses of 512 distinct public products by sample, TIC identifier, sector, archive URL and SHA-256. A few comparison stars serve more than one role. `sample` is the target HD number where applicable. The science light curves come from the NASA TESS Science Processing Operations Center (SPOC). [MAST](https://archive.stsci.edu/missions-and-data/tess) hosts the originals.
- [HARPS observation manifest](observations.csv) lists 293 reduced 1-D spectra with data product IDs, UTC starts, programme IDs, archive links and SHA-256. `file` is a suggested portable filename. FITS files are fetched separately. [harps_headers.zip](harps_headers.zip) preserves both original FITS header blocks including padding for each spectrum. Match files by replacing colons in the product ID with underscores.
- `python -m analysis.verify_fits path/to/file.fits` compares a downloaded file against the manifest digest and its extracted array. This check supports all included HARPS spectra and the TESS science light curves in groups `beta`, `other`, `astars` and `extended`. Comparison-star and target-pixel files have digests in the manifest but use different extraction routines. Archives may reprocess products.
- [SHA256SUMS](../SHA256SUMS) covers the bundled data and result tables. All NPZ files contain numeric arrays readable with `numpy.load` and pickling disabled. No downloads are required after installing the dependencies.

## Array guide

| File | Layout |
| --- | --- |
| `spectra.npz` | `profiles` follows the observation manifest. Dimensions are exposure × line × velocity. Line order is Ca II K, Ca II H, Na D2, Na D1. `v` gives km/s relative to a nominal +20 km/s barycentric velocity. |
| `beta.npz` | One array per `s{sector}`. Row order appears below. |
| `other.npz`, `astars.npz`, `extended.npz` | One array per `s{sector}_{tic}` with the same ten rows. Use the matching coverage CSV for target, detector and cadence information. |
| `box.npz` | Separate ten-minute series per β Pictoris sector, with BTJD and smoothed PDCSAP and SAP in ppm. |
| `aperture_sums.npz` | Per HD number, `t` gives BTJD, `idx` gives relative two-minute cadence number, `flux` gives the four aperture sums and `masks` identifies their pixels. |
| `refstars.npz` | Nearby comparison stars. BTJD and median-normalized PDCSAP in ppm, linked by `refstars.csv`. |
| `companion.npz` and `offtarget.npz` | Supporting arrays for the historical HD 172555 companion-star analysis. See the [fourth report](../docs/Exocomet-detector.html). |

The ten rows in each main TESS array are BTJD, cleaned PDCSAP, cleaned SAP, input PDCSAP, input SAP, SAP background, two moment centroids and two pointing corrections. Flux rows use ppm relative to the sector median. Units for the last five rows follow SPOC. Each column represents a retained half-hour bin.

## Source credits

**ESO.** Based on data obtained from the ESO Science Archive Facility with DOI [10.18727/archive/33](https://doi.org/10.18727/archive/33). Based on observations collected at the European Southern Observatory under ESO programmes 0102.C-0584(A), 0103.C-0206(A), 0104.C-0418(A), 0104.C-0418(C), 098.C-0739(A), 112.25P3.001, 112.26ZF.001, 115.282N.002, 115.282N.003 and 115.282N.004.

ESO retains copyright in its archive data, released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The profiles in this repository are derived from ESO spectra by selecting four line regions, resampling them in velocity and normalizing their wings. Our comparisons, fits and plot are further transformations. See [ESO data access and acknowledgement policy](https://archive.eso.org/cms/eso-data-access-policy.html).

**NASA, TESS and MAST.** This work uses observations collected by the TESS mission, funded by the NASA Science Mission Directorate. The Mikulski Archive for Space Telescopes at the Space Telescope Science Institute supplied the data. STScI is operated by the Association of Universities for Research in Astronomy, Inc., under NASA contract NAS 5-26555. We filtered, detrended, binned and measured these products. See [MAST attribution guidance](https://archive.stsci.edu/publishing/data-attributions).

**Catalogs and literature.** The event parameters in [truth.csv](truth.csv) are numerical benchmarks derived from Extended Data Table 2 of [Lecavelier des Etangs et al. 2022](https://arxiv.org/abs/2204.13618). We calculated peak times as start plus duration and converted depths to ppm. The additional A-star sample draws on [Thureau et al. 2014](https://doi.org/10.1093/mnras/stu1864), the [ESA Hipparcos catalog](https://www.cosmos.esa.int/web/hipparcos) and [TESS target lists](https://heasarc.gsfc.nasa.gov/docs/tess/target-lists.html). Earlier reports include their own references.

## License scope

The [MIT license](../LICENSE) covers the software. Original project writing, plots and newly derived measurements are offered under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) with credit to Exocomet Search contributors. Original observatory data, catalog facts and third-party works retain their source terms. Preserve the relevant acknowledgements and cite the underlying studies.
