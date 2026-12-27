# SPDX-License-Identifier: MIT
import unittest
from importlib.util import find_spec
from pathlib import Path
import json


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "scientific optional dependencies")
class JointTests(unittest.TestCase):
    def setUp(self):
        self.rows = json.loads(Path(__file__).with_name("prox_demo.json").read_text())

    def test_density_matches_impedance(self):
        import numpy as np
        from joint_rq import response, density
        x = np.array([0., -18., .1, -4., 1., .5, -2., .4])
        times = np.exp(np.linspace(-55, 55, 20001))
        g = density(x, times)
        np.testing.assert_allclose(g.sum(axis=1)*.0055, np.exp(x[2::3]), rtol=1e-8)
        f = np.geomspace(.1, 1e4, 40)
        jw = 2j*np.pi*f
        z = 1+jw*np.exp(-18)+(1/(1+jw[:, None]*times))@g.sum(axis=0)*.0055
        np.testing.assert_allclose(z, response(x, f), atol=1e-9)

    def test_public(self):
        from joint_rq import infer
        d = infer(self.rows, draws=200)
        self.assertLess(d["rms_pct"], 1.)
        self.assertLess(d["processes"][0]["tau"][1], d["processes"][1]["tau"][1])
        self.assertEqual(d, infer(self.rows[::-1], draws=200))
        for b in [0, 4]:
            with self.assertRaises(ValueError):
                infer(self.rows, b)

    @unittest.skipUnless(find_spec("streamlit") and find_spec("plotly"), "optional UI")
    def test_app(self):
        from streamlit.testing.v1 import AppTest
        app = AppTest.from_file(str(Path(__file__).with_name("app.py")), default_timeout=30).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.metric[0].value, "42")
        app.segmented_control[0].set_value(3).run()
        self.assertTrue(app.warning)
        app.radio[0].set_value("本地单谱").run()
        self.assertFalse(app.metric)
        csv = "f_Hz,Zreal_ohm,Zimag_ohm\n"+"\n".join(",".join(map(str, row)) for row in self.rows)
        app.get("file_uploader")[0].upload("example.csv", csv.encode()).run()
        self.assertFalse(app.exception)
        self.assertEqual(app.metric[0].value, "42")
        app.get("file_uploader")[0].clear().upload("bad.csv", b"bad").run()
        self.assertTrue(app.error)
        self.assertFalse(app.metric)
