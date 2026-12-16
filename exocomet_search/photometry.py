"""Minimal FITS support for two-minute TESS SPOC light curves only."""

from pathlib import Path

import numpy as np
from scipy.fft import next_fast_len, rfft
from scipy.ndimage import gaussian_filter1d


def table(fname):
    """Read two standard header blocks and a scalar-column binary table."""
    b = Path(fname).read_bytes()

    def header(start):
        hdr = {}
        for pos in range(start, len(b), 80):
            line = b[pos : pos + 80].decode("ascii")
            if line[:8].strip() == "END":
                return hdr, ((pos + 80 + 2879) // 2880) * 2880
            if line[8:10] == "= ":
                hdr[line[:8].strip()] = (
                    line[10:].split("/")[0].strip().strip("'").strip()
                )
        raise ValueError(fname)

    h, off = header(0)
    ext, off = header(off)
    h.update(ext)
    kinds = {"D": ">f8", "E": ">f4", "I": ">i2", "J": ">i4", "K": ">i8"}
    fmt = np.dtype(
        [
            (h[f"TTYPE{k}"], kinds[h[f"TFORM{k}"].lstrip("1")])
            for k in range(1, int(h["TFIELDS"]) + 1)
        ]
    )
    assert (
        h["XTENSION"] == "BINTABLE"
        and fmt.itemsize == int(h["NAXIS1"])
        and not any(k.startswith(("TZERO", "TSCAL")) for k in h)
    )
    return h, np.frombuffer(b, fmt, int(h["NAXIS2"]), off)


def mad(x):
    return np.nanmedian(abs(x - np.nanmedian(x))) * 1.4826


def maskdata(r):
    h, d = table(Path(r["file"].replace("\\", "/")))
    assert int(h["TICID"]) == int(r["tic"]) and int(h["SECTOR"]) == int(r["sector"])
    ok = (
        (d["QUALITY"] == 0)
        & np.isfinite(d["PDCSAP_FLUX"])
        & np.isfinite(d["SAP_FLUX"])
        & np.isfinite(d["TIME"])
    )
    return h, d[ok]


def pre(t, flux, idx, limit=32):
    # Fourier pursuit using oversampled spectra of high-pass residuals. One set of tones for both series.
    x = t - t[0]
    N = next_fast_len(int(10 * (idx[-1] + 1)))
    sel = slice(int(N * 15 / 720), int(N * 100 / 720) + 1)
    a = flux[:, 0]
    base = np.zeros(idx[-1] + 1)
    base[idx] = 1
    lp = gaussian_filter1d(base, 24)

    def hp(y):
        z = base.copy()
        z[idx] = y
        return y - (gaussian_filter1d(z, 24)[idx] / lp[idx])

    high = np.column_stack([hp(y) for y in flux.T])
    z = high[:, 0]
    freqs = []
    for j in range(limit):
        y = base.copy()
        y[idx] = z
        ft = abs(rfft(y, N)[sel])
        imax = np.argmax(ft)
        if ft[imax] < 5 * np.median(ft):
            break
        a, b, c = ft[imax - 1 : imax + 2] if 0 < imax < len(ft) - 1 else [0, 1, 0]
        peak = (imax + sel.start + 0.5 * (a - c) / (a + c - 2 * b)) * 720 / N
        freqs.append(float(peak))
        u = 2 * np.pi * peak * x
        now = np.column_stack((np.sin(u), np.cos(u)))
        if j == 0:
            H = now
        else:
            H = np.column_stack((H, now))
        if j % 6 == 5 or j == limit - 1:
            z = high[:, 0] - H @ np.linalg.solve(
                H.T @ H + np.eye(H.shape[1]) * 0.001, H.T @ high[:, 0]
            )
        else:
            z = z - now @ (now.T @ z) * (2 / len(z))
    if not freqs:
        return flux, []
    weights = np.linalg.solve(H.T @ H + np.eye(H.shape[1]) * 0.001, H.T @ high)
    return flux - H @ weights, freqs


def process(r):
    """Read a row with file, tic and sector. Return binned arrays, metadata and pulsation frequencies."""
    h, d = maskdata(r)
    t = d["TIME"].astype(float)
    if t.size < 100:
        raise ValueError("Insufficient good cadences")
    idx = d["CADENCENO"].astype(int)
    idx -= idx[0]
    assert np.all(np.diff(idx) > 0)
    flux = np.column_stack([d[k].astype(float) for k in ["PDCSAP_FLUX", "SAP_FLUX"]])
    flux = 1e6 * (flux / np.median(flux, axis=0) - 1)
    cleaned, freqs = pre(t, flux, idx)
    bins = idx // 15
    counts = np.bincount(bins)
    good = counts >= 8

    def mean(a):
        return np.bincount(bins, a)[good] / counts[good]

    a = np.array(
        [
            mean(v)
            for v in (
                t,
                *cleaned.T,
                *flux.T,
                d["SAP_BKG"],
                d["MOM_CENTR1"],
                d["MOM_CENTR2"],
                d["POS_CORR1"],
                d["POS_CORR2"],
            )
        ]
    )
    m = dict(
        sector=r["sector"],
        camera=h["CAMERA"],
        ccd=h["CCD"],
        start=round(t[0], 5),
        end=round(t[-1], 5),
        bins=a.shape[1],
        tones=len(freqs),
        dominant=round(freqs[0], 5) if freqs else "",
        raw_mad=round(mad(flux[:, 0]), 2),
        clean_mad=round(mad(cleaned[:, 0]), 2),
        old_scatter=round(mad(np.diff(a[3])) / np.sqrt(2), 2),
        scatter=round(mad(np.diff(a[1])) / np.sqrt(2), 2),
    )
    return a, m, freqs
