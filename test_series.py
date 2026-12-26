from importlib.util import find_spec
from pathlib import Path
import tempfile
import unittest

from instruments import parse


class ImportTests(unittest.TestCase):
    def read(self, text):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp)/"test"
            f.write_bytes(text.encode("latin1"))
            return parse(f)

    def test_gamry(self):
        s = "ZCURVE\tTABLE\n\tPt\tFreq\tZimag\tZreal\n\t#\tHz\tohm\tohm\n\t1\t10\t-1\t5"
        self.assertEqual(self.read(s), [(10, 5, -1)])
        with self.assertRaises(ValueError):
            self.read(s+"\nEXPERIMENTABORTED\tTOGGLE\tT")
        with self.assertRaises(ValueError):
            self.read(s.replace("Hz", "kHz"))

    def test_sign_and_decimal(self):
        s = "freq/Hz\tRe(Z)/Ohm\t-Im(Z)/Ohm\n10\t2,5\t0,1"
        self.assertEqual(self.read(s), [(10, 2.5, -.1)])
        self.assertEqual(self.read(s.replace("-Im", "Im")), [(10, 2.5, .1)])
        with self.assertRaises(ValueError):
            self.read(s+"\n10\t1\t2")
        with self.assertRaises(ValueError):
            self.read(s.replace("freq/Hz", "time/s"))


@unittest.skipUnless(find_spec("numpy") and find_spec("scipy"), "numerical dependencies")
class SeriesTests(unittest.TestCase):
    def test_assignment(self):
        from series import track
        def group(*times):
            return [dict(tau_s=t, R_ohm=1) for t in times]
        a, b, c, d = track([group(1, 1.5), group(1.4, 1.1), [], group(1)])
        self.assertEqual([p["id"] for p in b], [2, 1])
        self.assertTrue(b[0]["ambiguous"])
        self.assertEqual(d[0]["id"], 3)
        self.assertNotEqual(track([group(1), group(10)])[1][0]["id"], 1)

    def test_matrix_orientation(self):
        from origin_map import matrix
        import numpy as np
        data = dict(tau_s=np.geomspace(.01, 1, 12), conditions=[1, 2, 3],
                    gamma=np.arange(36).reshape(3, 12))
        x, y, z = matrix(data)
        self.assertEqual(z.shape, (3, 4))
        self.assertEqual(z[-1, 0], 28)
        data["conditions"] = [1, 2, 4]
        with self.assertRaises(ValueError):
            matrix(data)

    def test_seeded_bootstrap(self):
        from series import bootstrap
        from benchmark import spectrum
        rows = spectrum(14)[::2]
        first = bootstrap(rows, .0001, draws=100)
        self.assertEqual(first, bootstrap(rows[::-1], .0001, draws=100))
        for item in first["windows"]:
            self.assertTrue(0 <= item["low"] <= item["median"] <= item["high"])
