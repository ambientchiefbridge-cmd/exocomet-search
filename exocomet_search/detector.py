"""Polynomial background projection and a bank of asymmetric and round dip shapes."""

from functools import lru_cache

import numpy as np
from scipy.ndimage import gaussian_filter1d


@lru_cache(None)
def basis(w):
    k = int(max(26, 4 * w))
    x = np.arange(-k, k + 1) / 2
    q = np.linalg.qr(np.array([np.ones(len(x)), x, x**2]).T)[0]
    models = []
    labels = []
    for fraction in [0.22, 0.75, 1.55]:
        tau = w * fraction
        d = w * min(0.96, 1 / (0.85 + 0.55 * fraction))
        u = x + d
        m = np.exp(-np.maximum(u - d, 0) / tau) - np.exp(-np.maximum(u, 0) / tau)
        m = gaussian_filter1d(m, max(0.8, w * 0.105))
        m = m / m.max()
        models.extend([m, m[::-1]])
        labels.extend([f"tail{fraction}", f"reverse{fraction}"])
    models.append(np.exp(-4 * np.log(2) * (x / w) ** 2))
    labels.append("round")
    M = np.stack(models)
    M -= M @ q @ q.T
    return k, np.ascontiguousarray(M), np.sum(M * M, axis=1), labels, q


def grid(t, f, g):
    ids = np.rint((t - t[0]) * 48).astype(int)
    assert np.all(np.diff(ids) > 0)
    u = np.arange(ids[-1] + 1)
    return tuple(np.interp(u, ids, v) for v in (t, f, g)) + (np.isin(u, ids),)


def search(
    t,
    f,
    g,
    zmin=3.5,
    ampmin=90,
    fitmin=0.4,
    ratio=(0.35, 1.65),
    widths=(2.5, 4, 6, 9, 13, 18),
):
    from numpy.lib.stride_tricks import sliding_window_view as view

    time, y, b, present = grid(t, f, g)
    hits = []
    for w in widths:
        k, M, norm, labels, q = basis(w)
        L = 2 * k + 1
        if len(time) <= L:
            continue
        miss = view(~present, L)
        good = (
            (miss.sum(axis=1) <= L * 0.19)
            & (miss[:, k - 4 : k + 5].sum(axis=1) <= 1)
            & present[k:-k]
        )
        if good.sum() < 80:
            continue
        v = view(y, L).copy()
        sap = view(b, L).copy()
        power = np.maximum(1, np.sum(v * v, axis=1) - np.sum((v @ q) ** 2, axis=1))
        A = -(v @ M.T) / norm
        B = -(sap @ M.T) / norm
        r2 = A * A * norm / power[:, None]
        incomplete = good & miss.any(axis=1)
        # For partial windows project the local polynomial out of the observed rows only.
        if incomplete.any():
            valid = (~miss[incomplete]).astype(float)
            G = q.T @ (valid[:, :, None] * q)
            res = (valid[:, :, None] * M.T) - (valid[:, :, None] * q) @ np.linalg.solve(
                G, q.T @ (valid[:, :, None] * M.T)
            )
            nrm = np.maximum(1e-6, np.sum(res**2, axis=1))
            for series, dep in [(v, A), (sap, B)]:
                obs = series[incomplete]
                dep[incomplete] = -(obs[:, None, :] @ res)[:, 0, :] / nrm
            y0 = valid * v[incomplete]
            u = y0 - (q @ np.linalg.solve(G, (y0 @ q)[:, :, None]))[:, :, 0] * valid
            r2[incomplete] = (
                A[incomplete] ** 2 * nrm / np.maximum(1, np.sum(u * u, axis=1)[:, None])
            )
        center = np.median(A[good], axis=0)
        noise = np.maximum(1, 1.4826 * np.median(np.abs(A[good] - center), axis=0))
        score = (A - center) / noise
        agree = (B * A >= ratio[0] * A * A) & (B * A <= ratio[1] * A * A)
        passed = (
            good[:, None]
            & (abs(A) >= ampmin)
            & (abs(score) >= zmin)
            & (r2 >= fitmin)
            & agree
        )
        for i, j in zip(*np.where(passed)):
            hits.append(
                dict(
                    btjd=round(float(time[k + i]), 6),
                    kind="dip" if A[i, j] > 0 else "rise",
                    shape=labels[j],
                    w=w,
                    ppm=round(float(A[i, j]), 2),
                    sap=round(float(B[i, j]), 2),
                    score=round(abs(float(score[i, j])), 3),
                    fit=round(float(r2[i, j]), 4),
                )
            )
    out = []
    for e in sorted(hits, key=lambda h: -h["score"] * np.sqrt(h["fit"])):
        if all(
            a["kind"] != e["kind"]
            or abs(a["btjd"] - e["btjd"]) > max(0.22, 0.67 * max(e["w"], a["w"]) / 24)
            for a in out
        ):
            out.append(e)
    return out


def inspect(t, y, c, w, sign):
    x = (t - c) * 24
    u = max(5.0, w * 1.0)
    m = max(1.0, w * 0.16)
    vals = []
    for a, b in [(-u * 1.6, -0.73 * u), (-m, m), (0.73 * u, 1.6 * u)]:
        win = (x >= a) & (x <= b)
        if np.sum(win) < 0.9 * (b - a):
            return (np.nan,) * 3
        vals.append(np.median(y[win]))
    a, b, d = vals
    return (sign * (0.5 * (a + d) - b), sign * (a - b), sign * (d - b))


def screen(t, f, g, z=3.3, fit=0.60, amp=110):
    """Find dip and rise candidates. Times are BTJD, fluxes are median-subtracted ppm at half-hour cadence."""
    t, f, g = (np.asarray(series, dtype=float) for series in (t, f, g))
    if any(s.ndim != 1 for s in (t, f, g)) or t.shape != f.shape or f.shape != g.shape:
        raise ValueError("Expected three equally long 1-D arrays")
    if not all(np.isfinite(s).all() for s in (t, f, g)):
        raise ValueError("Omit invalid cadences from all three arrays")
    if len(t) < 80:
        return []
    if np.any(np.diff(t) <= 0) or np.any(np.diff(np.rint((t - t[0]) * 48)) <= 0):
        raise ValueError("Use ascending half-hour bins")
    if t[-1] - t[0] > 120:
        raise ValueError("Process one sector at a time")
    # Query the broad bank. Smooth to reduce residual high frequencies.
    v = np.array([gaussian_filter1d(y, 1.1) for y in [f, g]])
    L = search(t, *v, z, amp, fit)
    out = []
    for e in L:
        c, w = e["btjd"], e["w"]
        sgn = np.sign(e["ppm"])
        dep, left, right = inspect(t, f, c, w, sgn)
        sap = inspect(t, g, c, w, sgn)[0]
        if not (
            dep >= max(0.43 * abs(e["ppm"]), 85)
            and min(left, right) > 0.03 * dep
            and 0.4 * dep < sap < 1.6 * dep
        ):
            continue
        if any(abs(c - o["btjd"]) < max(0.32, max(w, o["w"]) / 24) for o in out):
            continue
        out.append(dict(**e, local=round(dep, 2), rawlocal=round(sap, 2)))
    return out
