"""Re-extract a HARPS profile from one original archive FITS file."""

import re

import numpy as np

from exocomet_search.calcium import v

C = 299792.458


def parse(p):
    b = p.read_bytes()

    def header(start):
        h = {}
        for off in range(start, len(b), 80):
            card = b[off : off + 80].decode()
            if card[:8].strip() == "END":
                return h, 2880 * ((off + 80 + 2879) // 2880)
            if "=" in card:
                key, v = card.split("=", 1)
                h[key.strip()] = v.split("/")[0].strip().strip("'").strip()
        raise ValueError("FITS")

    h, i = header(0)
    e, i = header(i)
    h.update(e)
    assert int(e["NAXIS2"]) == 1 and e["TUCD1"] == "em.wl;obs.atmos"
    data = {}
    start = i
    for j in range(1, int(e["TFIELDS"]) + 1):
        n, fmt = re.fullmatch(r"(\d+)(E|D)", e["TFORM" + str(j)]).groups()
        vec = np.frombuffer(b, {"E": ">f4", "D": ">f8"}[fmt], int(n), i)
        data[e["TTYPE" + str(j)]] = vec.astype(float)
        i += vec.nbytes
    assert i - start == int(e["NAXIS1"])
    dv = 0
    if h["SPECSYS"] == "TOPOCENT":
        dv = float(h["HIERARCH ESO QC VRAD BARYCOR"])
    else:
        assert h["SPECSYS"] == "BARYCENT"
    return (
        h,
        data["WAVE"] * (1 + dv / C),
        data["FLUX_REDUCED"] if "FLUX_REDUCED" in data else data["FLUX"],
        dv,
    )


lines = {"K": 3933.6614, "H": 3968.4673, "NaD2": 5889.950, "NaD1": 5895.924}


def extract(path):
    h, w, f, _ = parse(path)
    if h["SPECSYS"] != "BARYCENT" or not 3780 < w[0] < 3800:
        raise ValueError(
            "Expected a barycentric HARPS spectrum in air wavelengths, angstroms"
        )
    profiles = []
    for lam in lines.values():
        region = slice(*np.searchsorted(w, [lam - 8, lam + 8]))
        y = np.interp(v, (w[region] / lam - 1) * C - 20, f[region])
        y /= np.nanmedian(y[abs(v) > 225])
        profiles.append(y)
    return np.stack(profiles)
