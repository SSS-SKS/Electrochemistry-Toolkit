# SPDX-License-Identifier: MIT
import unittest
from importlib.util import find_spec


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "optional numerical packages")
class TransferTests(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from transfer import Activated, anchors

        f = np.geomspace(1e4, .1, 24)
        self.grid = {}
        for t in [400, 500]:
            for p in [.01, .1]:
                z = 10+(1/p)**.25/(1+2j*np.pi*f*.01)+1/(1+2j*np.pi*f*.0001)
                self.grid[t, p] = np.column_stack([f, z.real, z.imag])
        self.targets = anchors(self.grid)
        self.model = Activated(self.grid, "G", self.targets)

    def test_derivative(self):
        import numpy as np
        from scipy.optimize._numdiff import approx_derivative

        m = self.model
        x = next(m.seeds())
        residual, jac = m.evaluate(x)[:2]
        self.assertEqual(len(residual), 2*(96+4))
        numerical = approx_derivative(lambda a: m.evaluate(a)[0], x, abs_step=1e-6)
        np.testing.assert_allclose(jac, numerical, atol=1e-6)

    def test_training_only(self):
        from transfer import Activated
        with self.assertRaises(ValueError):
            Activated(self.grid, "RQ", [dict(self.targets[0], temp=450)])
        with self.assertRaises(ValueError):
            self.model.transport(next(self.model.seeds()), 1.)
        with self.assertRaises(ValueError):
            Activated(self.grid, "Wo")

    def test_constant_shift(self):
        import numpy as np
        from transfer import metrics
        z = np.array([2-1j, 3-2j])
        score = metrics(z, z+1, [1, 2])
        self.assertGreater(score["relative"], 0)
        self.assertEqual(score["shape"], 0)

    def test_activated_recovery(self):
        import numpy as np
        from unittest.mock import patch
        m = self.model
        r = 1+m.tr*np.exp(2+.7*m.A[:, 1])
        with patch.object(m, "evaluate", return_value=(None, None, r, np.zeros(4), None)):
            params = m.transport(None, 1/m.scale)
            self.assertAlmostEqual(params["series_E_eV"], .7)
            self.assertAlmostEqual(params["log_activated_R"], 2)
