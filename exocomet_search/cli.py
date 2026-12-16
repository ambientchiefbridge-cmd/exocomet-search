"""Run a fourth-pass search on an individual TESS SPOC 120s light curve."""

import argparse
import csv
from pathlib import Path

import numpy as np

from .detector import inspect, screen
from .photometry import mad, process, table


def diagnostics(a, e):
    t = a[0]
    c = float(e["btjd"])
    w = float(e["w"])
    edges = np.r_[True, np.diff(t) > 0.04] | np.r_[np.diff(t) > 0.04, True]
    gap = 24 * min(abs(t[edges] - c))

    def stat(y):
        if np.isfinite(y).sum() < 20:
            return np.nan
        d = inspect(t, y, c, w, 1)[0]
        return round(
            float(
                d
                / max(1e-10, mad(np.array([inspect(t, y, v, w, 1)[0] for v in t[::8]])))
            ),
            2,
        )

    px, py, b = map(stat, [a[8], a[9], a[5]])
    issues = []
    if float(e["score"]) < 4.5:
        issues.append("score")
    if gap < 12:
        issues.append("gap")
    if max(abs(px), abs(py)) > 5:
        issues.append("pointing")
    if abs(b) > 10:
        issues.append("background")
    if not np.all(np.isfinite([px, py, b])):
        issues.append("missing diagnostics")
    return dict(
        hours_to_edge=round(gap, 2),
        pos_x=px,
        pos_y=py,
        bkg=b,
        review=" ".join(issues) or "priority",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.out and args.out.exists():
        p.error("Choose a new filename for --out.")
    h, d = table(args.file)
    if "PDCSAP_FLUX" not in d.dtype.names or abs(float(h["TIMEDEL"]) * 720 - 1) > 0.001:
        p.error("Requires a 2-minute SPOC light curve")
    r = dict(tic=int(h["TICID"]), sector=int(h["SECTOR"]), file=str(args.file))
    a, m, freq = process(r)
    print(
        "TIC",
        r["tic"],
        "sector",
        r["sector"],
        "usable bins",
        m["bins"],
        "fitted tones",
        len(freq),
    )
    ev = [
        dict(tic=r["tic"], sector=r["sector"], **e, **diagnostics(a, e))
        for e in screen(*a[:3])
    ]
    for e in ev:
        print(e["kind"], e["btjd"], e["ppm"], "ppm", "score", e["score"], e["review"])
    if not ev:
        print("No triggers passed the profile screen.")
    if args.out:
        with args.out.open("x", newline="", encoding="utf8") as f:
            w = csv.DictWriter(
                f,
                fieldnames="tic sector btjd kind shape w ppm sap score fit local rawlocal hours_to_edge pos_x pos_y bkg review".split(),
            )
            w.writeheader()
            w.writerows(ev)


if __name__ == "__main__":
    main()
