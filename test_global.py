import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "numerical dependencies")
class GridTests(unittest.TestCase):
    @staticmethod
    def example():
        import numpy as np
        from sofc import KB, circuit
        f = np.geomspace(.02, 5e4, 34)
        grid = {}
        for temp in (400, 450, 500):
            x = (1/(temp+273.15)-1/723.15)/KB
            for p in (.01, .05, .2):
                u = p/.05
                z = circuit(f, 3., 1e-6, [
                    (1.2*np.exp(.7*x)*u**(-.15), .0005*np.exp(.8*x)*u**(-.2), .75),
                    (5*np.exp(1.2*x)*u**(-.5), .05*np.exp(1.3*x)*u**(-.6), .92)])
                grid[temp, p] = np.column_stack((f, z.real, z.imag))
        return grid

    def test_known_response_and_projection(self):
        import numpy as np
        from global_ecm import GlobalRQ
        m = GlobalRQ(self.example())
        fit = m.solve(m.z)
        np.testing.assert_allclose(fit[[1, 2, 8, 9]], [.7, .15, 1.2, .5], atol=1e-5)
        err, jac, _, r, l = m.evaluate(fit, m.z)
        np.testing.assert_allclose(r, 3., atol=1e-6)
        np.testing.assert_allclose(l, 1e-6, atol=1e-10)
        for j, h in enumerate(np.eye(len(fit))*1e-6):
            diff = (m.evaluate(fit+h, m.z)[0]-m.evaluate(fit-h, m.z)[0])/2e-6
            np.testing.assert_allclose(jac[:, j], diff, atol=1e-7)

    def test_bootstrap(self):
        import numpy as np
        from global_ecm import GlobalRQ
        grid = self.example()
        rng = np.random.default_rng(123)
        for a in grid.values():
            a[:, 1:] += rng.normal(0, .005, a[:, 1:].shape)
        report = GlobalRQ(grid).report(100)
        self.assertEqual(report["valid"], 100)
        self.assertEqual(report["rank"], 14)
        self.assertTrue(all(p["low"] <= p["high"] for p in report["params"]))
        self.assertAlmostEqual(report["params"][9]["estimate"], .5, delta=.02)

    def test_peak_area_order(self):
        import numpy as np
        from global_ecm import orders
        f = np.geomspace(.01, 1e5, 80)
        grid = {}
        for p in (.01, .03, .05, .10, .21):
            z = 2+3*p**(-.4)/(1+2j*np.pi*f*.01)
            grid[450, p] = np.column_stack([f, z.real, z.imag])
        group = orders(grid)[0]
        self.assertEqual(group["dominant"], 1)
        self.assertAlmostEqual(group["tracks"][0]["m"], .4, places=4)

    def test_reject_confounding(self):
        from global_ecm import GlobalRQ
        grid = self.example()
        with self.assertRaises(ValueError):
            GlobalRQ({k: grid[k] for k in list(grid)[:3]})
        with self.assertRaises(ValueError):
            GlobalRQ({**grid, (400, 20): grid[400, .2]})
