# SPDX-License-Identifier: MIT
import math
from pathlib import Path
import tempfile
import unittest
from electrochem import read_csv, tafel, eis
from synthetic import generate


class TestMethods(unittest.TestCase):
    def test_synthetic(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            generate(d)
            t = tafel(read_csv(d/"tafel.csv", "tafel"), 1e-5, 1e-2)
            self.assertEqual(t["n"], 31)
            self.assertAlmostEqual(t["slope_mV_dec"], 60)
            self.assertAlmostEqual(t["r_squared"], 1)
            e = eis(read_csv(d/"eis.csv", "eis"))
            self.assertAlmostEqual(e["Rs_ohm"], 3)
            self.assertAlmostEqual(e["Rct_ohm"], 40)
            self.assertAlmostEqual(e["C_F"], .0001, places=10)
            self.assertLess(e["complex_rmse_ohm"], 1e-9)
            with self.assertRaises(FileExistsError):
                generate(d)

    def test_cathodic_and_window(self):
        result = tafel([(-.001, -.1), (-.01, -.2), (-.1, -.3), (-1, -3)], .001, .1)
        self.assertAlmostEqual(result["slope_mV_dec"], -100)
        self.assertEqual(result["n"], 3)

    def test_mixed_branch(self):
        with self.assertRaises(ValueError):
            tafel([(1, 1), (-2, 2), (3, 3)], 1, 3)

    def test_sign_and_band(self):
        with self.assertRaises(ValueError):
            eis([(k, 1, k) for k in range(1, 10)])
        with self.assertRaises(ValueError):
            eis([(k, 1, -1) for k in range(4)])

    def test_perturbed_spectrum(self):
        points = []
        for k in range(50):
            f = 10**(k/10)
            z = 2+12/(1+2j*math.pi*f*.003) + .01*math.sin(k)
            points.append((f, z.real, z.imag))
        result = eis(points[::-1])
        self.assertAlmostEqual(result["Rct_ohm"], 12, delta=.02)
        self.assertLess(result["complex_rmse_ohm"], .01)

    def test_csv_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp)/"input.csv"
            for txt in ("a,b\n1,2", "j_A_cm2,eta_V\n1,NaN", "j_A_cm2,eta_V\n1"):
                f.write_text(txt, encoding="utf-8")
                with self.assertRaises(ValueError):
                    read_csv(f, "tafel")
