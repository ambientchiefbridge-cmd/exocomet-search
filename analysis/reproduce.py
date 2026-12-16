"""Offline replay of the principal measurements. Run from the project root."""

import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from analysis.apertures import validate
from exocomet_search import calcium as ca
from exocomet_search.boxes import scan
from exocomet_search.cli import diagnostics
from exocomet_search.detector import screen

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
NIGHT = "2025-09-02"  # observing night starting at noon UTC


def rows(path):
    with (ROOT / path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def verify_files():
    manifest = ROOT / "SHA256SUMS"
    for line in manifest.read_text().splitlines():
        expected, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Checksum mismatch for {name}")
    print("Verified all archived data and result checksums.")


def profiles():
    """Return target exposures and one reference per other usable observing night."""
    meta = rows("data/observations.csv")
    with np.load(DATA / "spectra.npz") as db:
        data = db["profiles"]
        np.testing.assert_array_equal(db["v"], ca.v)
    days = np.array([r["night"] for r in meta])
    quality = np.array([float(r["snr"]) >= 50 for r in meta])
    target = (days == NIGHT) & quality
    mjd = np.array([float(r["mjd"]) for r in meta])[target]
    keys = np.unique(days[quality & ~target])
    reference = np.stack(
        [np.nanmedian(data[(days == day) & quality], axis=0) for day in keys]
    )
    return data[target], 24 * (mjd - mjd[0]), reference, keys


def excess(target, refs, sigma=1.6, upper=False):
    ref = np.percentile(refs[:, :2], 90 if upper else 50, axis=0)
    return 1 - gaussian_filter1d(target[:, :2], sigma) / gaussian_filter1d(ref, sigma)


def spectroscopy(full):
    target, h, refs, keys = profiles()
    y = excess(target, refs)
    fits = np.array([[ca.fit(z) for z in a] for a in y])
    values = np.column_stack((fits[:, :, 1], ca.sodium(target)))
    track = rows("results/track.csv")
    for k, col in enumerate(("K_center", "H_center", "Na2", "Na1")):
        np.testing.assert_allclose(
            values[:, k], [float(r[col]) for r in track], atol=0.0001
        )
    for series, row in zip(values.T, rows("results/centers.csv"), strict=True):
        measured = ca.summ(series, h)
        np.testing.assert_allclose(
            measured, list(map(float, list(row.values())[1:])), atol=0.0002
        )
        print(
            f"{row['line']:5s}  shift {measured[2]:+.4f} km/s   slope {measured[3]:+.4f} km/s/h"
        )
    if not full:
        return
    options = {
        "median": refs,
        "upper": refs,
        "pre2021": refs[keys < "2021"],
        "recent": refs[keys > "2023"],
    }
    for r in rows("results/stability.csv"):
        name = r["reference"]
        d = excess(target, options[name], float(r["smoothed_kms"]), name == "upper")
        lim = int(r["lower"]), int(r["upper"])
        z = np.array([ca.fit(a, lim)[1] for a in d[:, int(r["line"] == "H")]])
        np.testing.assert_allclose(
            ca.summ(z, h)[2:4],
            [float(r["shift"]), float(r["linear_kms_per_hr"])],
            atol=0.0003,
        )
    print("Reproduced 36 sensitivity checks per calcium line.")
    # Hold out six entire velocity bands, each 5 km/s wide.
    raw = 1 - target[:, :2] / np.median(refs[:, :2], axis=0)
    area = (ca.v >= 18) & (ca.v <= 47)
    x = ca.v[area]
    for row in rows("results/comparison.csv"):
        signal = raw[:, int(row["line"] == "H"), area]
        model = row["model"]
        resid, _ = ca.predict(x, signal, h, x > 0, model)
        predicted = np.zeros_like(resid)
        for start in range(18, 48, 5):
            hold = (x >= start) & (x < start + 5)
            errs, _ = ca.predict(x, signal, h, ~hold, model)
            predicted[:, hold] = errs[:, hold]
        rms = [100 * np.sqrt(np.mean(z**2)) for z in [resid, predicted]]
        np.testing.assert_allclose(
            rms, [float(row[k]) for k in ("fit_rms_pct", "held_rms_pct")], atol=0.02
        )
    print("Verified fixed, drifting and blended line models.")


def photometry(name):
    records = rows(
        "results/" + ("events" if name == "beta" else name + "_events") + ".csv"
    )
    expected = {
        (r.get("key", "s" + r["sector"]), r["btjd"], r["kind"]): r for r in records
    }
    catalog = rows("data/truth.csv")
    recovered = set()
    count = 0
    with np.load(DATA / (name + ".npz")) as curves:
        for key in curves:
            a = curves[key]
            for e in screen(*a[:3]):
                r = expected.pop((key, str(e["btjd"]), e["kind"]))
                np.testing.assert_allclose(
                    [e["score"], e["ppm"]],
                    [float(r["score"]), float(r["ppm"])],
                    atol=0.001,
                )
                if "review" in r and diagnostics(a, e)["review"] != r["review"]:
                    raise ValueError(f"Different review flag for {key}")
                if name == "beta" and e["kind"] == "dip":
                    dt, idx = min(
                        (abs(float(p["peak"]) - e["btjd"]), p["id"]) for p in catalog
                    )
                    if dt <= 0.125:
                        recovered.add(idx)
                    if (idx if dt <= 0.125 else "") != r["catalog"]:
                        raise ValueError("Catalog mismatch")
                count += 1
        print(f"{name}  {len(curves)} curves, {count} triggers including rises")
    if expected:
        raise ValueError(f"Missing triggers {list(expected)}")
    if name == "beta":
        print(
            f"Recovered {len(recovered)}/{len(catalog)} catalog events within 3 hours."
        )


def box_control(full):
    catalog = rows("data/truth.csv")
    with np.load(DATA / "box.npz") as db:
        curves = {s: db[s] for s in db}
    hits = [(int(s[1:]), e) for s, a in curves.items() for e in scan(*a, 3.5)]
    for row in rows("results/box_counts.csv"):
        subset = [
            e
            for s, e in hits
            if (s < 40) == (row["epoch"] == "early")
            and e["score"] >= float(row["threshold"])
        ]
        dips = [e for e in subset if e["kind"] == "dip"]
        matched = {
            p["id"]
            for e in dips
            for p in catalog
            if abs(e["btjd"] - float(p["peak"])) < 0.125
        }
        np.testing.assert_equal(
            [len(dips), len(subset) - len(dips), len(matched)],
            [int(row[k]) for k in ("dips", "rises", "matched")],
        )
    print("Independent box search agrees at all five thresholds.")
    if not full:
        return
    u = np.arange(-4 * 720, 8 * 720 + 1) / 720
    shapes = {}
    for p in catalog:
        b = float(p["beta"])
        w = float(p["duration_days"])
        y = (
            float(p["ppm"])
            * (np.exp(-b * np.maximum(0, u)) - np.exp(-b * np.maximum(0, u + w)))
            / (1 - np.exp(-b * w))
        )
        shapes[p["id"]] = gaussian_filter1d(y, 12)
    trials = rows("results/box_trials.csv")
    for r in trials:
        t, f, g = curves["s" + r["sector"]]
        center = float(r["center"])
        dip = np.interp(t - center, u, shapes[r["source"]], left=0, right=0)
        found = any(
            e["kind"] == "dip" and abs(e["btjd"] - center) < 0.125
            for e in scan(t, f - dip, g - dip)
        )
        if int(found) != int(r["box"]):
            raise ValueError(f"Injection mismatch at {center}")
    print(f"Verified {len(trials)} processed-series injections.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="Also replay sensitivity checks, model comparison, injections and wider searches",
    )
    args = parser.parse_args()
    verify_files()
    spectroscopy(args.full)
    photometry("beta")
    box_control(args.full)
    if args.full:
        for name in ("other", "astars", "extended"):
            photometry(name)
        validate(
            DATA,
            rows("results/astars_events.csv"),
            rows("results/extended_apertures.csv"),
        )


if __name__ == "__main__":
    main()
