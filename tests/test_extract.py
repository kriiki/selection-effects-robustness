"""Tests the extraction logic on synthetic data shaped like the LVK file description (no h5py needed)."""
import importlib.util
import os
import unittest

import numpy as np

spec = importlib.util.spec_from_file_location(
    "extract", os.path.join(os.path.dirname(__file__), "..", "tools", "extract_gwtc4_injections.py"))
ex = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ex)


def fake_file(n=200_000, seed=0):
    rng = np.random.default_rng(seed)
    far_a = np.where(rng.random(n) < 0.3, 10 ** rng.uniform(-4, 2, n), np.inf)
    far_b = np.where(rng.random(n) < 0.3, 10 ** rng.uniform(-4, 2, n), np.inf)
    snr = np.where(rng.random(n) < 0.2, rng.uniform(4, 20, n), 0.0)
    f = {"mass1_source": rng.uniform(5, 80, n), "mass2_source": rng.uniform(5, 40, n),
         "redshift": rng.uniform(0, 1, n), "luminosity_distance": rng.uniform(10, 8000, n),
         "time_geocenter": rng.uniform(1.1e9, 1.4e9, n), "inclination": rng.uniform(0, 3.1, n),
         "weights": rng.uniform(0.5, 2.0, n), ex.SNR: snr, "o3_gstlal_far": far_a, "o4a_pycbc_far": far_b,
         ex.CART: rng.normal(-3, 0.3, n)}
    attrs = {"searches": [b"o3_gstlal", "o4a_pycbc"], "total_generated": 5e7, "total_analysis_time": 3e8}
    return f, attrs


def pdet(f, attrs, far_thr=1.0, snr_thr=10.0, weights=None, mask=None, lnp=None):
    far = np.min([f["o3_gstlal_far"], f["o4a_pycbc_far"]], axis=0)
    sel = (f[ex.SNR] > snr_thr) | (far < far_thr)
    w = f["weights"] if weights is None else weights
    lnp = f[ex.CART] if lnp is None else lnp  # population == draw distribution -> ratio of 1
    return np.sum(w[sel] * np.exp(lnp[sel] - f[ex.CART][sel])) / attrs["total_generated"]


class TestExtract(unittest.TestCase):
    def test_prefilter_keeps_everything_a_tighter_threshold_needs(self):
        f, attrs = fake_file()
        cols, info = ex.build_table(f, attrs, far_max=10.0, snr_min=8.0)
        g = {"o3_gstlal_far": cols["far_min"], "o4a_pycbc_far": np.full(len(cols["far_min"]), np.inf),
             ex.SNR: cols["snr_semianalytic"], "weights": cols["weights"], ex.CART: cols["lnpdraw"]}
        for far_thr, snr_thr in ((1.0, 10.0), (0.1, 12.0), (5.0, 9.0)):
            self.assertAlmostEqual(pdet(f, attrs, far_thr, snr_thr), pdet(g, attrs, far_thr, snr_thr), places=12)
        self.assertEqual(info["total_generated"], 5e7)      # denominator is taken from attrs, not row count
        self.assertEqual(info["subsample_fraction"], 1.0)

    def test_subsampling_is_unbiased_and_reports_fraction(self):
        f, attrs = fake_file()
        full = pdet(f, attrs)
        vals = []
        for seed in range(25):
            cols, info = ex.build_table(f, attrs, max_rows=20_000, seed=seed)
            g = {"o3_gstlal_far": cols["far_min"], "o4a_pycbc_far": np.full(len(cols["far_min"]), np.inf),
                 ex.SNR: cols["snr_semianalytic"], "weights": cols["weights"], ex.CART: cols["lnpdraw"]}
            vals.append(pdet(g, attrs))
        self.assertLess(info["subsample_fraction"], 1.0)
        self.assertLess(abs(np.mean(vals) - full) / full, 0.01)   # unbiased to <1% over 25 draws

    def test_missing_snr_or_far_columns_do_not_crash(self):
        f, attrs = fake_file(2000)
        del f[ex.SNR]
        cols, _ = ex.build_table(f, attrs)
        self.assertTrue(np.all(cols["snr_semianalytic"] == 0))


if __name__ == "__main__":
    unittest.main()
