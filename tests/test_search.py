"""Synthetic signals and checks using a small subset of the public data."""

import unittest

import numpy as np

from analysis.reproduce import DATA, excess, profiles
from exocomet_search import calcium
from exocomet_search.boxes import scan
from exocomet_search.detector import screen


class ScreenTests(unittest.TestCase):
    def setUp(self):
        self.t = np.arange(900) / 48
        self.dip = -450 * np.exp(-4 * np.log(2) * ((self.t - 10) * 24 / 6) ** 2)
        self.f = np.random.default_rng(44).normal(0, 20, len(self.t)) + self.dip

    def test_both_polarities(self):
        centers = []
        for sign, expected in ((1, "dip"), (-1, "rise")):
            hits = screen(self.t, sign * self.f, sign * self.f)
            self.assertEqual(len(hits), 1)
            self.assertEqual(hits[0]["kind"], expected)
            # This is the template anchor. Use the catalog's three-hour window.
            self.assertLess(abs(hits[0]["btjd"] - 10), 0.125)
            centers.append(hits[0]["btjd"])
        self.assertEqual(centers[0], centers[1])

    def test_requires_aperture_agreement(self):
        self.assertFalse(screen(self.t, self.f, -self.f))

    def test_missing_center(self):
        keep = abs(self.t - 10) > 0.24
        self.assertFalse(screen(self.t[keep], self.f[keep], self.f[keep]))

    def test_invalid_samples(self):
        with self.assertRaises(ValueError):
            screen(self.t[::-1], self.f, self.f)
        with self.assertRaises(ValueError):
            screen(self.t, self.f, self.f[:100])
        self.f[1] = np.nan
        with self.assertRaises(ValueError):
            screen(self.t, self.f, self.f)

    def test_constant_flux(self):
        z = np.zeros_like(self.f)
        self.assertEqual(screen(self.t, z, z), [])
        self.assertEqual(scan(self.t / 3, z, z), [])

    def test_known_event(self):
        with np.load(DATA / "beta.npz") as f:
            found = screen(*f["s5"][:3])
        self.assertTrue(
            any(q["kind"] == "dip" and abs(q["btjd"] - 1459.061) < 0.01 for q in found)
        )


class SpectroscopyTests(unittest.TestCase):
    def test_known_centers(self):
        for center in [29, 31, 33]:
            y = calcium.gauss(calcium.v, 0.2, center, 4, 0.03, 0.01)
            self.assertAlmostEqual(calcium.fit(y)[1], center, places=5)

    def test_independent_reference(self):
        target, h, reference, nights = profiles()
        self.assertEqual(target.shape, (34, 4, 601))
        self.assertEqual(len(nights), 32)
        self.assertNotIn("2025-09-02", nights)
        self.assertTrue(np.all(np.diff(h) > 0))
        self.assertTrue(np.isfinite(excess(target, reference)).all())


if __name__ == "__main__":
    unittest.main()
