import unittest
from importlib.util import find_spec

from drt import drt
from lin_kk import lin_kk


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "optional numerical packages")
class Spectra(unittest.TestCase):
    def setUp(self):
        import numpy as np

        f = np.geomspace(.1, 1e4, 61)
        jw = 2j*np.pi*f
        tau = np.geomspace(1/abs(jw[-1]), 1/abs(jw[0]), 6)
        z = 3 + jw*2e-5 + sum(r/(1+jw*t) for r, t in zip(range(1, 7), tau))
        self.rows = np.column_stack((f, z.real, z.imag))

    def test_known_basis_and_spike(self):
        self.assertLess(lin_kk(self.rows, 6)["rms_pct"], 1e-9)
        self.rows[31, 1] += 3
        fit = lin_kk(self.rows, 6)
        self.assertEqual(fit["worst_Hz"], self.rows[31, 0])
        self.assertGreater(fit["max_pct"], 5)

    def test_capacitor(self):
        self.rows[:, 2] -= 5/self.rows[:, 0]
        self.assertLess(lin_kk(self.rows, 6, True)["rms_pct"], 1e-9)

    def test_bad_inputs(self):
        with self.assertRaises(ValueError):
            lin_kk(self.rows, 0)
        self.rows[0, 1:] = 0
        with self.assertRaises(ValueError):
            lin_kk(self.rows)

    def test_order_and_cv(self):
        fit = drt(self.rows, "auto", True)
        self.assertEqual(len(fit["cv_scores"]), 9)
        best = min(fit["cv_scores"], key=lambda x: x["rmse_ohm"])
        self.assertEqual(best["lam"], fit["lambda_value"])
        self.assertEqual(fit["lambda_value"], drt(self.rows[::-1], "auto", True)["lambda_value"])
        self.assertGreater(fit["L_H"], 0)
        self.assertLess(fit["complex_rmse_ohm"], drt(self.rows)["complex_rmse_ohm"])

    def test_auto_kk(self):
        fit = lin_kk(self.rows)
        self.assertLessEqual(fit["mu"], .85)
        self.assertTrue(all(r["mu"] > .85 for r in fit["sweep"][:-1]))
