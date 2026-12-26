import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "optional packages")
class PeakTests(unittest.TestCase):
    def test_recover_ohms(self):
        from benchmark import spectrum
        from drt import drt
        result = drt(spectrum(1, noise=0))
        peaks = result["areas"]["peaks"]
        self.assertEqual(len(peaks), 2)
        for p, target in zip(peaks, [12, 24]):
            self.assertAlmostEqual(p["R_ohm"], target, delta=.1)

    def test_overlap_and_edge(self):
        import math
        from peaks import integrate
        g = [200, 0, 0, 0, 0, 2, 4, 2, 3, 1, 0, 0, 0, 0, 50]
        a = integrate(dict(tau_s=[math.exp(i*.1) for i in range(len(g))],
                           gamma_ohm_per_ln_tau=g))
        left, right = a["peaks"]
        self.assertLessEqual(left["stop"], right["start"])
        self.assertAlmostEqual(a["edge_R_ohm"], 25)
        self.assertAlmostEqual(left["R_ohm"]+right["R_ohm"], 1.2)

    def test_flat(self):
        from peaks import windows
        self.assertEqual(windows([1]*30), [])

    def test_fixed_windows_and_closure(self):
        from benchmark import spectrum
        from diagnostics import report
        d = report(spectrum(12), lam=.0001)["drt"]
        areas = d["areas"]
        ref = [p["R_ohm"] for p in areas["peaks"]]
        self.assertAlmostEqual(sum(ref)+areas["edge_R_ohm"]+areas["unassigned_interior_R_ohm"],
                               d["integrated_R_ohm"])
        self.assertEqual(d["sensitivity"][2]["fixed_R_ohm"], ref)
        for s in d["sensitivity"]:
            self.assertEqual(len(s["fixed_R_ohm"]), len(ref))
            self.assertLessEqual(sum(s["fixed_R_ohm"]), s["integrated_R_ohm"]+1e-10)
