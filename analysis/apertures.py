"""Extract four aperture sums and check triggered dips under changes to the bin phase."""

import re

import numpy as np
from scipy.ndimage import binary_dilation

from exocomet_search.detector import inspect, screen
from exocomet_search.photometry import maskdata, pre


def hdus(p):
    def header(b):
        e = b.index(b"END     ")
        h = {
            b[i : i + 8].decode().strip(): b[i + 10 : i + 80]
            .decode()
            .split("/")[0]
            .strip()
            .strip("'")
            .strip()
            for i in range(0, e, 80)
        }
        return h, ((e + 80 + 2879) // 2880) * 2880

    with p.open("rb") as f:
        b = f.read(40000)
        offset = b.index(b"XTENSION")
        h, size = header(b[offset:])
        st = offset + size
        assert h["TTYPE5"] == "FLUX" and h["TTYPE9"] == "QUALITY"
        length = int(h["NAXIS2"])
        stride = int(h["NAXIS1"])
        end = st + (length * stride + 2879) // 2880 * 2880
        f.seek(end)
        bb = f.read(40000)
        hh, ss = header(bb)
        assert hh["XTENSION"] == "IMAGE" and int(hh["BITPIX"]) == 32
        shape = tuple(reversed([int(x) for x in re.findall(r"\d+", h["TDIM5"])]))
        K = np.prod(shape)
        mask = np.frombuffer(bb, dtype=">i4", count=K, offset=ss).reshape(shape)
        assert stride == 20 * K + 28
        fmt = np.dtype(
            dict(
                names=["t", "cad", "flux", "q"],
                formats=[">f8", ">i4", (">f4", shape), ">i4"],
                offsets=[0, 12, 16 + K * 4, 16 + K * 20],
                itemsize=stride,
            )
        )
        dat = np.memmap(p, dtype=fmt, mode="r", offset=st, shape=length)
        ok = (dat["q"] == 0) & np.isfinite(dat["t"])
        return (
            dat["t"][ok].astype(float),
            dat["cad"][ok].astype(int),
            dat["flux"][ok].astype(float),
            mask,
        )


def extract(pixel_file, light_curve_record):
    """Use the intersection of valid TPF and SPOC cadences for the two follow-up stars."""
    t, idx, im, mask = hdus(pixel_file)
    h, d = maskdata(light_curve_record)
    both, i, j = np.intersect1d(idx, d["CADENCENO"], return_indices=True)
    idx = idx[i]
    idx -= idx[0]
    im = im[i]
    t = t[i]
    opt = (mask & 2) != 0
    valid = (mask & 1) != 0
    assert np.all(np.isfinite(im[:, opt]))
    aps = [
        opt,
        binary_dilation(opt) & valid,
        binary_dilation(opt, iterations=2) & valid,
        valid,
    ]
    flux = np.stack([np.nansum(im[:, ap], axis=1) for ap in aps], axis=1)

    np.testing.assert_allclose(flux[:, 0], d["SAP_FLUX"][j], rtol=1e-5)
    return dict(t=t, idx=idx, flux=flux, masks=np.stack(aps))


def measure(hd, t, idx, flux, masks, events):
    aps = masks
    ev = [
        q
        for q in events
        if q["hd"] == hd and q["kind"] == "dip" and q["review"] == "priority"
    ]
    y = (flux / np.median(flux, axis=0) - 1) * 1e6
    results = []
    for n in [12, 32, 56]:
        v, fr = pre(t, y, idx, limit=n)
        for shift in [0, 5, 10]:
            lab = (idx + shift) // 15
            count = np.bincount(lab)
            ok = count >= 8

            def avg(z):
                return np.bincount(lab, z)[ok] / count[ok]

            tt = avg(t)
            for a, ap in enumerate(aps):
                yy = avg(v[:, a])
                hits = screen(tt, yy, yy)
                for e in ev:
                    c = float(e["btjd"])
                    w = float(e["w"])
                    hit = next(
                        (
                            o
                            for o in hits
                            if o["kind"] == "dip" and abs(o["btjd"] - c) < 0.125
                        ),
                        {},
                    )
                    results.append(
                        dict(
                            hd=hd,
                            sector=e["sector"],
                            btjd=c,
                            aperture=a,
                            pixels=int(ap.sum()),
                            max_tones=n,
                            actual=len(fr),
                            shift_minutes=shift * 2,
                            local=round(inspect(tt, yy, c, w, 1)[0], 2),
                            redetected=int(bool(hit)),
                            fit_depth=hit.get("ppm", ""),
                        )
                    )

    return results


def validate(data, events, expected):
    actual = []
    with np.load(data / "aperture_sums.npz") as db:
        for hd in ("90132", "188228"):
            actual.extend(
                measure(
                    hd,
                    *(db[hd + "_" + key] for key in ("t", "idx", "flux", "masks")),
                    events,
                )
            )
    for r, e in zip(actual, expected, strict=True):
        for field in (
            "hd",
            "aperture",
            "shift_minutes",
            "actual",
            "max_tones",
            "pixels",
            "redetected",
        ):
            if str(r[field]) != e[field]:
                raise ValueError(f"Aperture test mismatch {field}")
        np.testing.assert_allclose(r["local"], float(e["local"]), atol=0.015)
    print(
        f"Verified {len(actual)} aperture, frequency-limit and bin-phase combinations."
    )
