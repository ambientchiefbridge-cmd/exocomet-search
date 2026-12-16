"""Independent three-box control at ten-minute cadence, without a pulse model."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

from .photometry import maskdata


def lowpass(r):
    h, d = maskdata(r)
    idx = d["CADENCENO"].astype(int)
    idx -= idx[0]
    m = idx[-1] + 1
    p = np.zeros(m)
    p[idx] = 1
    filt = lambda y: gaussian_filter1d(y, 12, mode="constant")
    den = filt(p)
    take = np.arange(0, m, 5)
    keep = (den[take] > 0.86) & (p[take] > 0)
    a = take[keep]
    t = np.interp(a, idx, d["TIME"])

    def clean(k):
        y = p.copy()
        y[idx] = 1e6 * (d[k].astype(float) / np.median(d[k]) - 1)
        return filt(y)[a] / den[a]

    return np.stack([t, clean("PDCSAP_FLUX"), clean("SAP_FLUX")])


def scan(t, y, b, threshold=4.5):
    # Central box minus two adjacent boxes with equal duration. No comet profiles or Fourier fit.
    hits = []
    for w in [2, 4, 6, 9, 12, 18]:
        L = w * 6
        off = np.arange(0, len(t) - 3 * L + 1)

        def score(y):
            p = np.r_[0, np.cumsum(y)]
            a, g, j, k = [p[off + i * L] for i in range(4)]
            left = (2 * g - a - j) / L
            right = (k - 2 * j + g) / L
            return (left + right) / 2, left, right

        depth, l, r = score(y)
        sap, _, _ = score(b)
        time = (t[off + L] + t[off + 2 * L - 1]) / 2
        ok = t[off + 3 * L - 1] - t[off] < (3 * L - 0.45) / 144
        if ok.sum() < 50:
            continue
        med = np.median(depth[ok])
        sig = 1.4826 * np.median(abs(depth[ok] - med))
        if sig <= 0:
            continue
        z = (depth - med) / sig
        ok &= (
            (abs(depth) >= 100)
            & (abs(z) >= threshold)
            & (l * depth > 0.25 * depth**2)
            & (r * depth > 0.25 * depth**2)
            & (sap * depth > 0.5 * depth**2)
            & (sap * depth < 1.5 * depth**2)
        )
        for i in np.where(ok)[0]:
            hits.append(
                dict(
                    btjd=round(float(time[i]), 6),
                    kind="dip" if depth[i] > 0 else "rise",
                    width=w,
                    score=round(float(abs(z[i])), 3),
                    depth=round(float(depth[i]), 2),
                    sap=round(float(sap[i]), 2),
                )
            )
    out = []
    for e in sorted(hits, key=lambda q: -q["score"]):
        if all(
            abs(e["btjd"] - r["btjd"])
            > max(0.28, 1.15 * max(e["width"], r["width"]) / 24)
            for r in out
        ):
            out.append(e)
    return out
