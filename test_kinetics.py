import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "numerical packages")
class Kinetics(unittest.TestCase):
    def test_oxygen_surface(self):
        import numpy as np
        from kinetics import oxygen, KB
        rows = []
        for c in (500, 600, 700, 800):
            for f in (.01, .1, .21, 1.):
                x = 1000/(c+273.15)-1000/923.15
                u = np.log(f/.21)
                y = 7-.87/(KB*1000)*x+.42*u-.3*x*u
                rows.append((c, f, (c+273.15)/np.exp(y)))
        result = oxygen(rows)["models"]
        self.assertAlmostEqual(result["interaction"]["order"], .42)
        self.assertAlmostEqual(result["interaction"]["Ea_eV"], .87)
        self.assertAlmostEqual(result["interaction"]["coefficients"][3], -.3)
        self.assertLess(result["interaction"]["cv_log_rmse"], 1e-9)
        self.assertGreater(result["additive"]["cv_log_rmse"], .001)
        for bad in (rows+[rows[0]], rows+[(550, 21, 3)], rows+[(550, .5, 0)],
                    [(600, .1, 1), (700, .2, 2), (800, .3, 3)]):
            with self.assertRaises(ValueError):
                oxygen(bad)

    def test_criteria(self):
        from kinetics import criteria
        from math import log
        v = criteria(60, 30, 6)
        self.assertAlmostEqual(v["AICc"], 60*log(.5)+12+84/53)
        self.assertAlmostEqual(v["BIC"], 60*log(.5)+6*log(60))
        with self.assertRaises(ValueError):
            criteria(7, 1, 6)

    def test_peak_energies(self):
        import numpy as np
        from kinetics import peak_fits, KB
        data = dict(temps=[600, 650, 700, 750], area_cm2=.64, electrodes=2)
        groups = []
        for c in data["temps"]:
            t = c+273.15
            groups.append([dict(id=1, ambiguous=False, R_ohm=t*np.exp(.9/(KB*t)),
                                tau_s=1e-8*np.exp(.63/(KB*t)))])
        data["independent_tracks"] = groups
        r = peak_fits(data)[0]
        self.assertAlmostEqual(r["area"]["Ea_eV"], .9)
        self.assertAlmostEqual(r["time"]["Ea_eV"], .63)
        groups[1][0]["ambiguous"] = True
        self.assertIn("excluded", peak_fits(data)[0])
        groups[1:] = [[], [], []]
        self.assertIn("excluded", peak_fits(data)[0])

    def test_order(self):
        import numpy as np
        from kinetics import compare, circuit
        f = np.geomspace(.01, 1e5, 60)
        rng = np.random.default_rng(22)
        branches = [(2., .0001, .85), (10., .01, .88), (30., 1., .93)]
        for count in (1, 2, 3):
            z = circuit(f, 1., 2e-7, branches[:count])
            z *= 1+1e-4*(rng.normal(size=len(f))+1j*rng.normal(size=len(f)))
            result = compare(np.column_stack([f, z.real, z.imag]))
            self.assertEqual(result["best"]["BIC"], count)
            self.assertAlmostEqual(sum(r["weight_AICc"] for r in result["candidates"]), 1)
