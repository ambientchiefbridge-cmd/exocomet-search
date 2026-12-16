"""Verify one original science FITS file by digest and compare its extracted data."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

from analysis.harps import extract
from analysis.reproduce import DATA, rows
from exocomet_search.boxes import lowpass
from exocomet_search.photometry import process


def verify(path):
    with path.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    for j, r in enumerate(rows("data/observations.csv")):
        if sha == r["sha256"]:
            with np.load(DATA / "spectra.npz") as db:
                np.testing.assert_allclose(extract(path), db["profiles"][j], rtol=1e-8)
            return r["id"]
    for r in rows("data/tess.csv"):
        group = r["group"]
        if r["sha256"] != sha or group not in ["beta", "astars", "other", "extended"]:
            continue
        r["file"] = str(path)
        key = "s" + r["sector"]
        if group == "beta":
            with np.load(DATA / "box.npz") as db:
                np.testing.assert_allclose(lowpass(r), db[key], atol=1e-4)
        else:
            key += "_" + r["tic"]
        with np.load(DATA / (group + ".npz")) as db:
            a, _, _ = process(r)
            np.testing.assert_allclose(a, db[key], rtol=1e-5, atol=1e-3)
        return group + " " + key
    raise ValueError(
        "No identical FITS file among the study's HARPS spectra and science light curves. Check the archive version or product type."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", type=Path, nargs="+")
    for p in parser.parse_args().files:
        print("Matched digest and extracted arrays for", verify(p))
