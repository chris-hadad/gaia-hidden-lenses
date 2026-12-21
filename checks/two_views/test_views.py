"""Run from this directory or by file name. Synthetic examples only."""

from copy import deepcopy
import math
from pathlib import Path
from unittest import TestCase, main
from unittest.mock import patch
from viewcheck import (
    check_sector,
    evidence,
    epochs,
    recompute,
    check_orbit,
    receiver,
    score,
    distance,
    source,
    image,
    curve,
    BOOK,
    RISK,
)
from draw import chart, model_data, compare


class Examples(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cases = evidence()["examples"]

    def test_fail_closed(self):
        with patch.object(Path, "read_bytes", return_value=BOOK.read_bytes()[:-2]):
            self.assertRaisesRegex(ValueError, "example file", evidence)
        with patch.object(Path, "read_bytes", side_effect=FileNotFoundError):
            self.assertRaises(FileNotFoundError, evidence)

    def test_gain(self):
        case = deepcopy(self.cases["only_k2"])
        case["offsets"][0] = 0.1
        self.assertRaisesRegex(ValueError, "offsets", curve, case, "k2")
        case = self.cases["only_spitzer"]
        d = recompute(case)["spitzer"]
        self.assertLess(0.90 * score(d + 0.01, RISK / 0.90), 0.125)

    def test_component(self):
        star = deepcopy(self.cases["velocity"]["stars"][0])
        check_orbit(star)
        star["orbit"]["first"][1] *= 1.01
        self.assertRaisesRegex(ValueError, "axes", check_orbit, star)

    def test_allowed_angles(self):
        for k in ("k2", "spitzer"):
            law = deepcopy(self.cases["only_" + k])
            check_sector(law, k)
            law["stars"][0]["affine"][0] += 0.002
            self.assertRaisesRegex(ValueError, "departure", check_sector, law, k)

    def test_clock(self):
        self.assertEqual(
            [len(epochs(k)) for k in ("earth", "scan", "k2", "spitzer")],
            [575, 58, 2938, 28],
        )
        for k in ("earth", "scan", "k2", "spitzer"):
            seq = epochs(k)
            self.assertTrue(all(a[1] < b[1] for a, b in zip(seq, seq[1:])))
        self.assertRaises(ValueError, distance, [0, 0], [1.0, 1.0], (0.1, 0.1, 2.0))
        self.assertGreater(abs(receiver(1.0, "earth") - receiver(1.0, "k2")), 0.7)

    def test_matching_doppler(self):
        a, b = self.cases["velocity"]["stars"]
        for t in range(-60, 33):
            self.assertAlmostEqual(
                source(t, a["orbit"])[1], source(t, b["orbit"])[1], places=9
            )
            y, z = (image(t, "earth", p) for p in (a, b))
            self.assertLess(abs(y[0] - z[0]) + abs(y[1] - z[1]), 2.0e-10)
        self.assertGreater(abs(image(-28, "k2", a)[1] - image(-28, "k2", b)[1]), 0.05)

    def test_noise(self):
        rho = math.exp(-1 / 3)
        self.assertAlmostEqual(
            distance([0.0, 1.0], [1.0, -1.0], (1.0, 2.0, 3.0)),
            math.sqrt(2 / (5 - 4 * rho)),
        )
        self.assertAlmostEqual(score(0.0), 0.01)
        self.assertLess(
            score(math.hypot(*recompute(self.cases["velocity"]).values())), 0.01122
        )

    def test_overlapping_windows(self):
        case = self.cases["overlap"]
        for k in ("k2", "spitzer"):
            t, readings = curve(case, k, calibrated=True)
            for i in (0, 1):
                value = [x[i][0] + 1 for x in readings]
                j = value.index(max(value))
                self.assertGreater(value[j], 5.0)
                self.assertTrue(0 < t[j] < 11)
                self.assertLess(min(value[:j]), 0.99 * value[j])
                self.assertLess(min(value[j + 1 :]), 0.99 * value[j])
        raw = math.hypot(*recompute(case).values())
        self.assertLess(score(raw + 0.00001), 0.256)

    def test_data(self):
        a = model_data()
        b = deepcopy(a)
        b["overlap"]["known"]["g"] += 0.01
        self.assertRaisesRegex(ValueError, "distances", compare, a, b)
        self.assertIn("A peak in both windows", chart())


if __name__ == "__main__":
    main()
