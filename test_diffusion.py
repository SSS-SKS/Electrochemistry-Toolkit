import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "optional numerical dependencies")
class DiffusionTests(unittest.TestCase):
    def test_elements_and_derivatives(self):
        import numpy as np
        from diffusion import element, MODELS
        s = 1j*np.geomspace(1e-6, 1e7, 40)
        for kind in MODELS:
            z, deriv = element(kind, s, .8)
            step = 1e-5
            delta = (element(kind, s*np.exp(step), .8)[0] -
                     element(kind, s*np.exp(-step), .8)[0])/(2*step)
            np.testing.assert_allclose(deriv, delta, rtol=1e-5, atol=1e-8)
            if kind in ("Ws", "G"):
                self.assertAlmostEqual(z[0].real, 1., places=8)
            if kind == "Wo":
                self.assertAlmostEqual(z[0].real, 1/3, places=6)
                self.assertAlmostEqual(-z[0].imag*1e-6, 1., places=6)
            if kind != "RQ":
                self.assertAlmostEqual(abs(z[-1]*np.sqrt(s[-1])), 1., places=6)

    def test_jacobians(self):
        import numpy as np
        from diffusion import Model, MODELS
        from test_global import GridTests
        for kind in MODELS:
            m = Model(GridTests.example(), kind)
            x = list(m.seeds())[1]
            J = m.evaluate(x)[1]
            for k, h in enumerate(np.eye(len(x))*1e-6):
                fd = (m.evaluate(x+h)[0]-m.evaluate(x-h)[0])/2e-6
                np.testing.assert_allclose(J[:, k], fd, rtol=2e-5, atol=2e-6)

    def test_support(self):
        from diffusion import support
        self.assertEqual(support([(0, 0), (1, 4), (2, 0), (3, 4)], 2),
                         [[None, .5], [1.5, 2.5]])
        self.assertEqual(support([(0, 5), (1, 1)], 3), [[.5, None]])

    def test_no_leakage(self):
        import numpy as np
        from diffusion import grouped
        from test_global import GridTests
        grid = GridTests.example()
        for axis in (0, 1):
            base = grouped(grid, "RQ", axis)[1]
            changed = {k: v.copy() for k, v in grid.items()}
            for k, v in changed.items():
                if k[axis] == base["level"]:
                    v[:, 1:] *= 2
            repeat = grouped(changed, "RQ", axis)[1]
            self.assertFalse(repeat["extrapolation"])
            self.assertGreater(repeat["relative_pct"], base["relative_pct"]+10)
            for a, b in zip(base["scores"], repeat["scores"]):
                for key in ("real", "imag"):
                    np.testing.assert_allclose(a[key], b[key], atol=1e-10)

    def test_recovery(self):
        import numpy as np
        from diffusion import Model, polarization
        from test_global import GridTests
        for kind in ("G", "Ws", "Wo"):
            grid = GridTests.example()
            m = Model(grid, kind)
            x = np.array([.6, .9, .2, -6., 1., .25, 1.5, 1.24, .5, .32, 1.3, .48, .91])
            y, _ = polarization(kind, m.physical(x), m.base.X, m.base.w)
            z = y+3+1j*m.base.w*1e-6
            for i, key in enumerate(m.base.keys):
                zz = z[m.base.idx == i]
                grid[key][:, 1:] = np.column_stack([zz.real, zz.imag])
            loss, fit = Model(grid, kind).solve()
            self.assertLess(loss, 1e-12)
            np.testing.assert_allclose(x, fit, atol=1e-5)

    def test_profile_reoptimizes_nuisance(self):
        import numpy as np
        from diffusion import profile
        from scipy.stats import chi2

        class Quadratic:
            names = ["m", "other"]
            lo = np.array([-2., -2.])
            hi = -lo
            gap = 1
            def __init__(self):
                from types import SimpleNamespace
                self.base = SimpleNamespace(z=np.ones(100))

            def evaluate(self, x):
                return None, np.array([[1., 0.], [1., 1.]])

            def seeds(self):
                yield np.zeros(2)

            def solve(self, starts, fixed):
                _, v = fixed
                return 1+v*v, np.array([v, -v])

        r = profile(Quadratic(), (1., np.zeros(2)), "m")
        exact = np.sqrt(np.expm1(chi2.ppf(.95, 1)/200))
        np.testing.assert_allclose(r["limits"], [-exact, exact], atol=.001)
