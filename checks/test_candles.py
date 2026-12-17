"""Synthetic-only checks for the reader. No release files, network or optional libraries."""

from decimal import Decimal as D
from pathlib import Path
import math
import struct
import tempfile
import unittest
from unittest.mock import patch

from candle_forecast import proposal, read
from candles import E, Law, precision, trend
from falling import read_weights, volume_payment
from joint_normal import rectangle, support
from mixture import cdf_at, dual
from release_knots import COLUMNS, TYPES, parse_table, fits
from response import interpolate, smooth_controls
from subsets import simple, threshold


def data():
    tab = proposal("rounded")
    z = list(map(D, tab["knots"]))
    C = [[D(".0004") + int(i == j) * D(".0009") for j in range(22)] for i in range(22)]
    return z, C


def noisy(case, **extra):
    return Law(*data(), case | {"metric": "paper"} | extra)


class Reader(unittest.TestCase):
    def test_signed_volume(self):
        row = proposal("alternate-laws")["scores"]["matter-rho--0.8"]["plan"]["down"]
        w = list(map(D, row["wB"]))
        volume_payment(w)
        with self.assertRaises(ValueError):
            volume_payment([w[0] * 2, *w[1:]])
        with self.assertRaises(ValueError):
            volume_payment(list(map(D, [3, -2.01, 0, 0, 0, 0])))

    def test_coupling(self):
        from candles import cross

        case = proposal("alternate-laws")["scores"]["shared-rho-0.2"]["case"]
        law = noisy(case)
        a = [1] + [0] * 12
        v = [D(0)] * 22
        v[0], v[9] = D(1), D(-1)
        gain = cross(law, a, v)
        expected = D(".2") * D(".075") * D(".0018").sqrt()
        self.assertTrue(gain.lo <= expected <= gain.hi)
        law.rho = -law.rho
        self.assertEqual(-cross(law, a, v), gain)

    def test_small_signs(self):
        z, _ = data()
        two = simple(z)
        for row in two:
            self.assertLess(D(row["first"][1]), 0)
            self.assertGreater(D(row["second"][0]), 0)
        value = proposal("rounded")["roots"][0][2]
        self.assertGreater(threshold(1 + z[0], 1 + z[1], False, value).lo, D("1.229"))
        with self.assertRaises(ValueError):
            threshold(1 + z[0], 1 + z[1], False, ".01")

    def test_actual_size_bound(self):
        # At correlation zero the rectangle probability factors exactly.
        x, y = D(".4"), D("1.2")
        rect = rectangle(E(x), E(y), E(0))
        self.assertLess(rect.lo, (cdf_at(x) * cdf_at(y)).hi)
        for a in (D(".1"), D(".35")):
            g = support(E(a), E(0))
            for j in range(-16, 81):
                t = D(j) / 10
                self.assertLess((cdf_at(-g - a * t) * cdf_at(t)).hi, D(".05000001"))
        with self.assertRaises(ValueError):
            support(E("-.1"), E(0))

    def test_unknown_offset(self):
        item = proposal("rivals")["matter"]
        law = noisy(item["case"])
        v = law.residual(item["rows"][0])
        answer = law.projected(v)[0]
        other = law.projected([x + 60 * u for x, u in zip(v, law.u)])[0]
        self.assertLess(abs(other.hi - answer.hi), D("1e-12"))
        self.assertGreater(
            noisy(item["case"], offset=False).projected(v)[0].lo, answer.hi
        )
        with self.assertRaises(ValueError):
            read_weights(["-.1", ".10000001"], 2)

    def test_trend(self):
        item = proposal("rivals")["matter"]
        law = noisy(item["case"], bias="free")
        v = law.residual(item["rows"][1])
        a = law.projected(v)[0]
        bend = [E(0)] * 13 + trend(law.z) + [E(0)]
        y = [t - 21 * s + 75 * r for t, s, r in zip(v, bend, law.u, strict=True)]
        b = law.projected(y)[0]
        self.assertLess(abs(a.lo - b.lo), D("1e-10"))

    def test_calibration_and_direction(self):
        entry = proposal("pairs")["matter"]
        law = noisy(entry["case"])
        first, last = entry["rows"]
        self.assertEqual(len(law.residual(last)), 36)
        with self.assertRaises(ValueError):
            law.residual(first | {"m": "0.25"})
        with self.assertRaises(ValueError):
            law.residual(last | {"q": last["q"][::-1]})
        with self.assertRaises(ValueError):
            dual(law, [first, last], ["1", "-1"])
        with self.assertRaises(ValueError):
            dual(
                noisy(entry["case"], bias="step", eps=".004"),
                [first, last],
                entry["ls"],
            )

    def test_synthetic_matrix(self):
        inv = precision(((2, 1), (1, 3)))
        self.assertTrue(inv[0][0][1].lo <= D(".6") <= inv[0][0][1].hi)
        half = precision(((2,),))[0][0][1]
        self.assertTrue(half.lo <= D(".5") <= half.hi < D(".51"))
        for C in (((1, 2), (2, 1)), ((1, 0), (1, 1)), ((1, 1), (1, 1))):
            with self.assertRaises(ValueError):
                precision(C)

    def test_masks(self):
        headers = [b"# %ECSV 1.0", b"# ---", b"# datatype:", *TYPES, COLUMNS]
        line = b"0.5 MASKED 1 [" + b",".join([b"1"] * 22) + b"]"
        body = b"\n".join(headers + 22 * [line])
        self.assertEqual(len(parse_table(body)[2]), 22)
        with patch(
            "release_knots.number", side_effect=AssertionError("early conversion")
        ):
            for bad in (
                body[:-10],
                body.replace(line, line[4:].replace(b",", b", "), 1),
                body.replace(b"mu_residual", b"unknown"),
            ):
                with self.assertRaises(ValueError):
                    parse_table(bad)
        info = [
            (b"SIMPLE", b"T"),
            (b"BITPIX", b"-64"),
            (b"NAXIS", b"2"),
            (b"NAXIS1", b"23"),
            (b"NAXIS2", b"23"),
        ]
        header = (
            b"".join((k.ljust(8) + b"= " + v).ljust(80) for k, v in info) + b"END"
        ).ljust(2880)
        raw = (
            header
            + struct.pack(">23d", 0, *range(1, 23))
            + 22 * struct.pack(">23d", math.nan, *range(1, 23))
        ).ljust(8640, b"\0")
        self.assertEqual(fits(raw)[0], list(range(1, 23)))
        self.assertEqual(fits(raw), fits(raw[:3064] + b"omitted!" + raw[3072:]))
        with self.assertRaises(ValueError):
            fits(raw[:-1])

    def test_input_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "changed"
            p.write_bytes(b"changed")
            with self.assertRaises(ValueError):
                read(p, "0" * 64, 10)
            with self.assertRaises(ValueError):
                read(p, "0" * 64, 2)

    def test_response(self):
        basis = interpolate(data()[0])
        self.assertLess(abs(D(basis[".01"]) + D("15.24431")), D(".0001"))
        self.assertEqual(D(basis["0"]), -22)
        trials = smooth_controls()
        self.assertEqual(len(trials), 6)
        self.assertGreater(D(trials[2]["mag"][0]), D(".01313"))
        self.assertGreater(D(trials[-1]["mag"][0]), D(".00395"))


if __name__ == "__main__":
    unittest.main()
