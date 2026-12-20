"""Numerical and failure controls on the published artificial examples only."""

import copy
import gzip
import json
import math
from pathlib import Path
import unittest
from unittest.mock import patch

from check_bounds import abs_integral, check_case, fraction, spectrum
from draw import rates
from replay import equality, verify_rows, verify_assets

ROOT = Path(__file__).resolve().parent


class ReaderTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.obj = json.loads((ROOT / "bounds.json").read_bytes())
        cls.table = cls.obj["rows"]
        cls.scale = cls.obj["scale"]
        cls.d = json.loads((ROOT / "design.json").read_bytes())
        cls.codes = json.loads(gzip.decompress((ROOT / "gains.json.gz").read_bytes()))

    def test_area_and_shared_loss(self):
        self.assertAlmostEqual(0.5 * (1 - math.exp(-3.21888)), 0.48, places=6)
        self.assertAlmostEqual(1 - math.exp(-1.60944), 0.8, places=6)

    def test_text_and_rounding(self):
        # Simulate universal newline handling on CRLF input without creating files.
        from io import TextIOWrapper, BytesIO

        markup = (ROOT.parent / "blend.html").read_text(encoding="utf-8")
        svg = (ROOT.parent / "power.svg").read_text(encoding="utf-8")
        cases = rates(self.table)

        def verify(doc):
            def native(path, encoding=None):
                self.assertEqual(encoding, "utf-8")
                text = doc if path.suffix == ".html" else svg
                with TextIOWrapper(
                    BytesIO(text.replace("\n", "\r\n").encode()), encoding=encoding
                ) as f:
                    return f.read()

            with patch.object(Path, "read_text", native):
                verify_assets(ROOT.parent, self.table)

        verify(markup)

        def blob(data):
            return (
                '<script id="prices" type="application/json">'
                + json.dumps(data)
                + "</script>"
            )

        values = cases["Y4-1"]
        values[2] = math.nextafter(values[2], 1)
        verify(blob(cases))
        with self.assertRaises(ValueError):
            verify(blob(dict(reversed(list(cases.items())))))
        values[2] += 0.001
        with self.assertRaises(ValueError):
            verify(blob(cases))

    def test_optics(self):
        equality()
        for x in (-2.1, 0.0, 0.5):
            self.assertAlmostEqual(
                sum(fraction(i, x, 0.7) for i in range(-10, 11)), 1.0
            )
        for key in "TY":
            self.assertEqual(spectrum(self.d, key, 4.1), 1.0)

    def test_crossing(self):
        self.assertAlmostEqual(abs_integral(-2, 1, 3), 2.5)
        self.assertAlmostEqual(abs_integral(-2, 0, 3), 3.0)
        self.assertAlmostEqual(abs_integral(0, 0, 3), 0.0)

    def test_envelopes(self):
        for name, j in (("Y1-1", 0), ("T1-2", 1), ("transfer-4", 2)):
            codes = copy.deepcopy(self.codes[name])
            codes[j][0] = self.scale
            with self.assertRaisesRegex(ValueError, "envelope"):
                check_case(self.d, self.table[name], self.scale, codes)

    def test_missing_channel(self):
        name = "Y1-1"
        codes = copy.deepcopy(self.codes[name])
        codes[1].pop()
        with self.assertRaisesRegex(ValueError, "envelope"):
            check_case(self.d, self.table[name], self.scale, codes)

    def test_duplicate_case(self):
        rows = dict(self.table)
        rows["Y4-1"] = rows["Y1-1"]
        with self.assertRaises(ValueError):
            verify_rows(rows)

    def test_opponent(self):
        case = dict(self.table["Y1-1"])
        case["upper"] += 0.001
        with self.assertRaises(ValueError):
            check_case(self.d, case, self.scale, self.codes["Y1-1"])

    def test_trial_price(self):
        table = verify_rows(self.table)
        self.assertEqual(len(table), 28)
        for lo, hi, p, q, r, s in table.values():
            self.assertTrue(0 < lo <= hi)
            self.assertTrue(0 <= r <= s <= q <= 1 and r <= p <= q)
            self.assertAlmostEqual(
                p, 0.5 * math.erfc((1.6448536269514722 - lo) / math.sqrt(2))
            )

    def test_control_transfer(self):
        a = rates(self.table)
        for i in (0, 1):
            self.assertLess(abs(a["transfer-50"][i] - a["Y4-1"][i]), 0.0001)
        self.assertGreater(a["reference-20"][4], 0.94)
        self.assertLess(a["transfer-10"][5], 0.35)
        self.assertLess(a["Y1-1"][3], a["Y4-1"][2])

    def test_shared_core_threshold(self):
        # Different p makes the required change in blur variance depend on wavelength.
        for p in (0.001, 0.01, 0.3):
            a = 1.6
            self.assertAlmostEqual(a * a - (1 - p) * a * a, p * a * a)
            for x in (0, 0.5, 1.0, 1.5, 2.0, 4.0):
                self.assertGreaterEqual(
                    math.cos(math.pi * x / 2) + 1e-15, math.pi * (1 - x * x) / 4
                )


if __name__ == "__main__":
    unittest.main()
