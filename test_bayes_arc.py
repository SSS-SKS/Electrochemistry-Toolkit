# SPDX-License-Identifier: MIT
import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "optional numerical packages")
class ArcTests(unittest.TestCase):
    def setUp(self):
        import numpy as np

        self.grid = {}
        for t in [400, 450, 500]:
            for p in [.05, .21]:
                f = np.geomspace(.1, 1e4, 22)
                x = (1/(t+273.15)-1/723.15)/8.617333262145e-5
                z = 8+np.exp(x)*p**(-.3)/(1+(2j*np.pi*f*.03*np.exp(x))**.9)
                self.grid[t, p] = np.column_stack([f, z.real, z.imag])

    def test_derivative(self):
        import numpy as np
        from bayes_arc import ArcModel

        m = ArcModel(self.grid)
        _, j = m.objective(m.mu)
        for i, h in enumerate(np.eye(len(m.mu))*1e-6):
            diff = m.objective(m.mu+h)[0]-m.objective(m.mu-h)[0]
            np.testing.assert_allclose(j[:, i], diff/2e-6, atol=2e-7)

    def test_shift_and_permutation(self):
        import numpy as np
        from bayes_arc import arc

        a = self.grid[400, .05]
        np.testing.assert_allclose(arc(a), arc((a+[0, 36, 0])[::-1])[::-1], atol=1e-12)

    def test_holdout(self):
        import numpy as np
        from bayes_arc import validate

        grid = {k: a for k, a in self.grid.items() if k[1] == .05}

        def check():
            out = validate(grid, "synthetic")
            return [[r[k] for k in ("fitRe", "fitNegIm", "halfRe", "halfIm")]
                    for r in out["points"] if r["temp"] == 450]

        a = check()
        grid[450, .05][:, 1:] *= 1.2
        np.testing.assert_allclose(a, check(), atol=1e-10)
        self.assertEqual(a[-1][2], 0)

    def test_covariance(self):
        import numpy as np
        from bayes_arc import ArcModel

        m = ArcModel(self.grid).fit()
        self.assertGreater(np.linalg.eigvalsh(m.cov).min(), 0)
        with self.assertRaises(ValueError):
            m.predict((450, .03), [1, 2])

    def test_reject_invalid(self):
        from bayes_arc import ArcModel, arc, validate

        with self.assertRaises(ValueError):
            ArcModel(self.grid, noise=0)
        with self.assertRaises(ValueError):
            validate({k: a for k, a in self.grid.items() if k[0] < 500}, "invalid")
        with self.assertRaises(ValueError):
            arc(self.grid[400, .05][:10])
