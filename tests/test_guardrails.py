"""Guardrail and edge-case tests for exocomet-search."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from exocomet_search import calcium
from exocomet_search.detector import screen
from exocomet_search.photometry import table

ROOT = Path(__file__).resolve().parents[1]


def _make_minimal_fits(path: Path, object_value: str) -> None:
    def pad_block(cards):
        raw = "".join(f"{c:<80}"[:80] for c in cards).encode("ascii")
        rem = len(raw) % 2880
        if rem:
            raw += b" " * (2880 - rem)
        return raw

    primary = [
        "SIMPLE  =                    T / standard FITS",
        "BITPIX  =                    8 / byte data",
        "NAXIS   =                    0 / no primary image",
        f"OBJECT  = '{object_value}' / target name",
        "END",
    ]
    ext = [
        "XTENSION= 'BINTABLE'           / binary table",
        "BITPIX  =                    8 / byte data",
        "NAXIS   =                    2 / 2D table",
        "NAXIS1  =                    8 / row bytes",
        "NAXIS2  =                    1 / row count",
        "PCOUNT  =                    0 / no heap",
        "GCOUNT  =                    1 / one group",
        "TFIELDS =                    1 / one column",
        "TTYPE1  = 'TIME    '           / timestamp",
        "TFORM1  = '1D      '           / float64",
        "END",
    ]
    row = np.array([(1450.0,)], dtype=[("TIME", ">f8")]).tobytes()
    data_rem = len(row) % 2880
    if data_rem:
        row += b"\x00" * (2880 - data_rem)
    path.write_bytes(pad_block(primary) + pad_block(ext) + row)


class GuardrailInvariantTests(unittest.TestCase):
    def test_short_series_returns_empty(self):
        t = np.arange(79) / 48
        z = np.zeros_like(t)
        self.assertEqual(screen(t, z, z), [])

    def test_pure_polynomial_trend_returns_empty(self):
        t = np.arange(400) / 48
        trend = 500.0 + 30.0 * (t - 4.0) - 8.0 * (t - 4.0) ** 2
        self.assertEqual(screen(t, trend, trend), [])

    def test_calcium_predict_all_models_finite(self):
        x = np.arange(18.0, 48.0)
        h = np.linspace(0.0, 3.0, 12)
        true_center = 30.0 + 0.8 * h[:, None]
        y = 0.2 * np.exp(-0.5 * ((x[None, :] - true_center) / 3.5) ** 2)
        for kind in ("fixed", "drift", "blend"):
            resid, params = calcium.predict(x, y, h, x > 0, kind)
            self.assertEqual(resid.shape, y.shape)
            self.assertTrue(np.isfinite(resid).all(), kind)
            self.assertTrue(np.isfinite(params).all(), kind)

    def test_sha256sums_entries_exist(self):
        manifest = ROOT / "SHA256SUMS"
        self.assertTrue(manifest.is_file())
        lines = [ln for ln in manifest.read_text(encoding="utf-8").splitlines() if ln.strip()]
        self.assertGreater(len(lines), 0)
        for line in lines:
            _, rel = line.split("  ", 1)
            self.assertTrue((ROOT / rel).is_file(), f"Missing SHA256SUMS target: {rel}")


class KnownDefectGuardrailTests(unittest.TestCase):
    @unittest.expectedFailure
    def test_gap_does_not_bleed_flux(self):
        t_pre = np.arange(160) / 48
        t_post = t_pre[-1] + 2.0 + np.arange(160) / 48
        t = np.concatenate([t_pre, t_post])
        rng = np.random.default_rng(7)
        base = rng.normal(0.0, 15.0, len(t))
        dip_center = t_pre[143]
        dip = -350.0 * np.exp(-4 * np.log(2) * ((t - dip_center) * 24 / 2.5) ** 2)
        f_clean = base + dip
        f_spike = f_clean.copy()
        f_spike[160:166] -= 50000.0

        hits_clean = [h for h in screen(t, f_clean, f_clean) if h["btjd"] < t_pre[-1]]
        hits_spike = [h for h in screen(t, f_spike, f_spike) if h["btjd"] < t_pre[-1]]
        self.assertEqual(len(hits_clean), 1)
        self.assertEqual(hits_clean, hits_spike)

    @unittest.expectedFailure
    def test_fits_header_slash_in_quoted_string(self):
        with tempfile.TemporaryDirectory() as tmp:
            fits_path = Path(tmp) / "slash_test.fits"
            _make_minimal_fits(fits_path, "BETA/PIC")
            hdr, _ = table(fits_path)
            self.assertEqual(hdr["OBJECT"], "BETA/PIC")

    @unittest.expectedFailure
    def test_adjacent_edge_clustered_bins_do_not_crash(self):
        t = np.arange(120, dtype=float) / 48
        t[60] = t[59] + 0.45 / 48
        f = np.zeros_like(t)
        self.assertEqual(screen(t, f, f), [])


if __name__ == "__main__":
    unittest.main()
