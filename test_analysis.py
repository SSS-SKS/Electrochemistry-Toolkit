# SPDX-License-Identifier: MIT
import csv
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from benchmark import polarization, spectrum, validate
from drt import drt
from electrochem import tafel
from screening import screen
from synthetic import generate

CLI = Path(__file__).with_name("electrochem.py")
HAS_DRT = all(importlib.util.find_spec(pkg) for pkg in ("numpy", "scipy"))


class Windows(unittest.TestCase):
    def test_curved_ends(self):
        for seed in range(5):
            rows = polarization(seed)
            info = screen(rows)
            lo, hi = info["window_A_cm2"]
            self.assertGreater(lo, 1e-6)
            self.assertLess(hi, 1e-2)
            self.assertAlmostEqual(tafel(rows, lo, hi)["slope_mV_dec"], 60, delta=1)
            self.assertEqual(info, screen(rows[::-1]))

    def test_cathodic(self):
        rows = [(-j, -v) for j,v in polarization(2)]
        self.assertAlmostEqual(tafel(rows, *screen(rows)["window_A_cm2"])["slope_mV_dec"],
                               -60, delta=1)

    def test_no_fit(self):
        rows = polarization(2)
        for example in (rows[:5], rows[:5]+rows[-5:], rows+rows, [(0,0)]+rows,
                        [(-1,1)]+rows, [(j,.5) for j,v in rows]):
            with self.assertRaises(ValueError):
                screen(example)

    def test_thresholds(self):
        for settings in [dict(min_points=3), dict(min_decades=0), dict(max_drift=-1),
                         dict(min_r2=1.1), dict(max_rmse_mv=0)]:
            with self.assertRaises(ValueError):
                screen(polarization(0), **settings)

    def test_auto_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            generate(Path(tmp))
            args = [sys.executable, str(CLI), "tafel", str(Path(tmp)/"tafel.csv"), "--auto"]
            result = json.loads(subprocess.check_output(args))
            self.assertAlmostEqual(result["slope_mV_dec"], 60)
            invalid = subprocess.run(args+["--window","1e-5","1e-2"], capture_output=True)
            self.assertNotEqual(invalid.returncode, 0)


@unittest.skipUnless(HAS_DRT, "install requirements-drt.txt")
class Distribution(unittest.TestCase):
    def test_two_arcs(self):
        result = validate(repeats=4, start=500)
        self.assertEqual(result["two_peaks"], 4)
        self.assertLess(result["worst_peak_error_dec"], .06)
        self.assertLess(result["max_R_error_fraction"], .01)
        self.assertLess(result["mean_complex_rmse_ohm"], .12)

    def test_close_arcs_merge(self):
        self.assertEqual(len(drt(spectrum(1, (.010,.013)))["peak_tau_s"]), 1)

    def test_limits(self):
        rows = spectrum(0)
        for example in [rows[:8], rows[:12], rows+rows, [(0,1,-1)]+rows,
                        [(f,z,-i) for f,z,i in spectrum(0,noise=0)]]:
            with self.assertRaises(ValueError):
                drt(example)
        with self.assertRaises(ValueError):
            drt(rows, 0)
        rows[-1] = (rows[-1][0],4,.1)
        self.assertTrue(any("inductive" in w for w in drt(rows)["warnings"]))

    def test_one_arc_and_csv(self):
        with tempfile.TemporaryDirectory() as tmp:
            generate(Path(tmp))
            args = [sys.executable, str(CLI), "drt", str(Path(tmp)/"eis.csv")]
            result = json.loads(subprocess.check_output(args))
            self.assertAlmostEqual(result["Rs_ohm"], 3, delta=.1)
            self.assertAlmostEqual(result["peak_tau_s"][0], .004, delta=.0004)
            proc = subprocess.run(args+["--distribution-csv"], text=True,
                                  capture_output=True, check=True)
            curve = list(csv.DictReader(io.StringIO(proc.stdout)))
            self.assertEqual(len(curve), 120)
            self.assertTrue(all(float(r["gamma_ohm_per_ln_tau"]) >= 0 for r in curve))
            self.assertEqual(json.loads(proc.stderr)["peak_tau_s"], result["peak_tau_s"])
