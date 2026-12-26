import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "optional numerical packages")
class TestSofc(unittest.TestCase):
    def test_energy_and_temperature(self):
        import numpy as np
        from sofc import arrhenius, KB
        temp = np.array([630., 660., 690., 720., 750.])
        kelvin = temp+273.15
        for power in (0, 1):
            r = kelvin**power*np.exp(.85/(KB*kelvin))*1e-6
            self.assertAlmostEqual(arrhenius(temp, r, power)["Ea_eV"], .85)
        for x, r in [([1, 2, 2], [1, 2, 3]), ([1, 2, 3], [1, 0, 1]),
                     ([-274, 1, 2], [1, 1, 1]), ([600, 700], [1, 2])]:
            with self.assertRaises(ValueError):
                arrhenius(x, r)

    @staticmethod
    def rows(scale=1):
        import numpy as np
        from sofc import circuit
        f = np.geomspace(.01, 1e5, 52)
        z = circuit(f, 2, 1e-6, [(3*scale, .0005, .88), (18*scale, .1, .91)])
        return np.column_stack((f, z.real, z.imag))

    def test_two_rq(self):
        from sofc import fit_ecm
        r = fit_ecm(self.rows())
        self.assertAlmostEqual(r["Rp"], 21, places=4)
        self.assertAlmostEqual(r["Rs"], 2, places=4)
        self.assertLess(r["rms_pct"], 1e-4)
        self.assertAlmostEqual(r["branches"][0]["tau_s"], .0005, places=7)

    def test_series(self):
        from sofc import analyze
        import json
        data = {750: self.rows(.5), 630: self.rows(2), 690: self.rows()}
        r = analyze(data, .64, 2, beta=0)
        json.dumps(r, allow_nan=False)
        self.assertEqual(r["temps"], [630, 690, 750])
        self.assertEqual(r["fits"]["joint"], r["fits"]["independent"])
        self.assertAlmostEqual(r["fits"]["ecm"]["ASR"][1], 6.72, places=4)

    def test_coupling(self):
        import numpy as np
        from sofc import joint
        a = self.rows()
        b = a.copy()
        b[:, 1] += np.sin(np.arange(len(a)))*.1
        def roughness(beta):
            fits = joint([630, 680, 750], [a, b, a], beta=beta)
            g = np.array([r["curve"]["gamma_ohm_per_ln_tau"] for r in fits])
            g /= np.array([np.ptp(x[:, 1]) for x in [a, b, a]])[:, None]
            return np.linalg.norm(np.diff(g, axis=0))
        self.assertLess(roughness(.1), roughness(0))
        with self.assertRaises(ValueError):
            joint([630, 680], [a, b], beta=-.1)
