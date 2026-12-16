# Contributing

Independent checks of the measurements and plausible alternative explanations are welcome.

1. Fork the project and work on a branch. Use a Python 3.11+ virtual environment and run `python -m pip install -e .`.
2. Run `python -m unittest discover -s tests` and `python -m analysis.reproduce --full`. For a change to the detector, show how both dip recovery and upward fluctuations change on the same observations.
3. In a pull request, describe the hypothesis, the input archive IDs, the selection criteria and a command that reproduces the comparison. Keep the published benchmark intact and put experimental outputs in separate files.

For a candidate event, include the TIC or HD number, sector or programme, BTJD or UTC convention, aperture, local background and any data-quality flags. Include the disconfirming evidence you found. Avoid uploading raw FITS files, proprietary observations, credentials or personal information.

Useful next experiments include checking independent reductions of the September sequence, testing line blends with physically linked H and K amplitudes and injecting dips into two-minute flux before detrending. State which data were used for tuning and keep an independent evaluation sample.
