# Repository Guardrails (`exocomet-search`)

## Exploration Policy

Compute and attention are cheap. Deep rabbit holes, exhaustive sweeps, subtle dips, and faint spectral shifts are welcome; do not drop a lead solely because the effect size is small or narrow.

## Real-Gain Rules (Anti-Sycophancy)

The failure mode to avoid is performative progress: polishing code, thresholds, or prose to make results look stronger than the evidence supports. A crisp negative result or `"inconclusive / exhausted on current data"` is always preferred over a contrived gain.

- **Separate exploration from validation.** Never optimize thresholds, templates, target lists, or observing nights on already-inspected data and report the result as a validated gain. Label exploratory findings `status: unvalidated-hypothesis` and keep them out of the `README.md` headline and release titles until verified on untouched data (e.g., new TESS sectors, new stars, or an independent spectrograph/reduction).
- **Do not hide behind disclaimers.** Writing "exploratory" or "we make no claim" does not authorize promoting a post-hoc result into a headline or bumping a minor version.
- **Report the full denominator and null controls.** Whenever sweeping over N templates, stars, sectors, or analysis choices, state N alongside the hit count and a matched null/control rate (upward fluctuations, time-reversed templates, or scrambled baselines).
- **Keep model comparisons identifiable.** Do not cite a holdout scheme that makes a competing model unidentifiable (e.g., omitting an entire velocity band across all exposures when testing a fixed-center blend). Pair any band holdout with exposure-blocked/time-blocked holdouts or information criteria (AIC/BIC).
- **Do not confuse determinism with truth.** `SHA256SUMS` and `python -m analysis.reproduce` prove deterministic replay of bundled `.npz` arrays, not physical or statistical truth.
- **Test edge cases and use standard libraries.** Add synthetic unit tests (gaps, NaNs, boundary rounding, constant flux, polarity symmetry) whenever editing preprocessing, parsing, or detection code. Use `astropy.io.fits` rather than extending hand-rolled FITS parsers.
- **Do not commit large binaries.** Never track new files over 5 MB directly in Git; use Git LFS, Release assets, or external archive manifests.

## Known Open Defects

Check these before trusting new gains; do not mask them or work around them silently:

1. `exocomet_search/detector.py:screen` applies `gaussian_filter1d` to ungridded arrays before `search()` grids them, smoothing across missing cadences and TESS downlink gaps.
2. `exocomet_search/detector.py:screen` can raise `ValueError("Use ascending half-hour bins")` when adjacent `idx // 15` mean bin times fall under 0.5 half-hour steps apart.
3. `exocomet_search/detector.py:screen` suppresses opposite-polarity hits within `max(0.32, max(w, o["w"]) / 24)` days, unlike `search()`.
4. `exocomet_search/cli.py:diagnostics` ignores `MOM_CENTR1`/`MOM_CENTR2` (`a[6], a[7]`) and checks only `POS_CORR1`/`POS_CORR2` (`a[8], a[9]`), missing photocenter shifts from background eclipsing binaries.
5. Both FITS parsers (`exocomet_search/photometry.py:table` and `analysis/harps.py:parse`) split header cards on `/`, truncating quoted strings containing slashes.
6. `results/centers.csv` shows a persistent 0.74–0.90 km/s offset between Ca II K and H centers while Na D agrees within 0.05 km/s; investigate line blending or optical-depth asymmetry before claiming single-component acceleration.
7. Minor cleanup: `exocomet_search/cli.py` docstring says `"Run a fourth-pass search..."`; `exocomet_search/photometry.py:pre` has an unused `a = flux[:, 0]`; `analysis/harps.py:parse` computes a `TOPOCENT` correction that `extract()` rejects.

## Verification

Before pushing, run from the repository root:

```bash
python .github/scripts/check_guardrails.py
python -m unittest discover -s tests -v
python -m analysis.reproduce
```
