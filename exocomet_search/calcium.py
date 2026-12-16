"""Measure a moving Ca II feature near +31 km/s on a -300 to +300 km/s grid."""

import numpy as np
from scipy.optimize import curve_fit, least_squares
from scipy.stats import theilslopes

v = np.arange(-300.0, 301.0)


def gauss(u, a, c, s, p, q):
    return p + q * (u - 31) / 10 + a * np.exp(-0.5 * ((u - c) / s) ** 2)


def fit(y, limits=(20, 46), amp=0.16, x0=31):
    idx = (v >= limits[0]) & (v <= limits[1])
    return curve_fit(
        gauss,
        v[idx],
        y[idx],
        p0=[amp, x0, 5, 0, 0],
        bounds=([0, x0 - 9, 1, -0.6, -1], [1, x0 + 9, 14, 0.6, 1]),
        maxfev=3000,
    )[0]


# Competing phenomenological models. Per-exposure linear baselines and amplitudes.
def predict(X, Y, h, train, kind):
    # shape exposure,velocity,component
    def basis(p):
        u = X[None, :]

        def bump(mu, sig):
            return np.exp(-0.5 * ((u - mu) / sig) ** 2) + np.zeros_like(Y)

        if kind == "fixed":
            return bump(*p)[:, :, None]
        if kind == "drift":
            return bump(p[0] + h[:, None] * p[1], p[2])[:, :, None]
        return np.stack([bump(*p[:2]), bump(*p[2:])], axis=-1)

    B = np.column_stack([np.ones(len(X)), (X - 32) / 10])
    R = B @ np.linalg.pinv(B[train])
    z = Y - Y[:, train] @ R.T

    def estimate(p):
        A = basis(p)
        A -= R @ A[:, train]
        b = A[:, train]
        zt = z[:, train]
        vc = np.einsum("nik,ni->nk", b, zt)
        m = b.transpose(0, 2, 1) @ b
        co = np.linalg.solve(m + np.eye(m.shape[-1]) * 1e-10, vc[:, :, None])[:, :, 0]
        if co.shape[1] == 2:
            bad = np.where(np.any(co < 0, axis=1))[0]
            w = np.diagonal(m, axis1=1, axis2=2)
            cand = np.maximum(0, vc) / w
            best = np.argmax(cand * vc, axis=1)
            co[bad] = 0
            co[bad, best[bad]] = cand[bad, best[bad]]
        else:
            co = np.maximum(co, 0)
        return z - np.einsum("nik,nk->ni", A, co)

    guess, lo, hi = {
        "fixed": ([31, 4], [24, 2], [38, 10]),
        "drift": ([30, 1, 4], [24, -3, 2], [38, 3, 10]),
        "blend": ([29, 4, 34, 4], [24, 2, 31.5, 2], [31.4, 10, 39, 10]),
    }[kind]
    fit = least_squares(lambda p: estimate(p)[:, train].ravel(), guess, bounds=(lo, hi))
    return estimate(fit.x), fit.x


def sodium(profiles):
    # Narrow Na D components as an internal wavelength sanity check.
    def model(x, a, cen, width, b, m):
        return b + m * x - a * np.exp(-0.5 * ((x - cen) / width) ** 2)

    keep = abs(v) <= 5
    out = []
    for i, y in enumerate(profiles):
        out.append(
            [
                curve_fit(
                    model,
                    v[keep],
                    y[k, keep],
                    p0=[0.04, -1, 1.5, 0.98, 0],
                    bounds=([0.005, -3, 0.55, 0.6, -0.05], [0.3, 2, 3, 1.35, 0.05]),
                )[0][1]
                for k in [2, 3]
            ]
        )
    return np.array(out)


def summ(z, hours):
    shift = np.median(z[-5:]) - np.median(z[:5])
    return [
        round(float(k), 4)
        for k in [
            np.median(z[:5]),
            np.median(z[-5:]),
            shift,
            np.polyfit(hours, z, 1)[0],
            theilslopes(z, hours)[0],
        ]
    ]
