"""The issuer's fixed-width layout. Fixtures contain only invented fields."""

import unittest
from unittest.mock import patch
import fixed

HEAD = b"# opaque example\n" * 10 + fixed.HEADER + b"\n"


def row(key=b"A", **replacements):
    values = [
        b"SN:",
        key,
        b"12",
        b"0.12345",
        b"0.54321",
        b"0.12344",
        b"34.44444",
        b"8.56789",
        b"0.33333",
        b"0.99999",
    ]
    for pos, value in replacements.items():
        values[int(pos)] = value
    return (
        b"".join(
            t.rjust(k)
            for t, k in zip(values, (3, 16, 9, 8, 8, 8, 9, 9, 8, 11), strict=True)
        )
        + b"\n"
    )


class Fixed(unittest.TestCase):
    def test_exact(self):
        b = HEAD + row() + row(b"B") + row(**{"7": b"12.99999"})
        for f in (fixed.by_span, fixed.by_tokens):
            with patch.object(fixed, "Decimal", wraps=fixed.Decimal) as convert:
                got = f(b, 3)
                self.assertEqual([k for k, _, _ in got], [0, 1, 0])
                self.assertEqual(
                    [x.args[0] for x in convert.call_args_list],
                    ["0.12345", "0.12344"] * 3,
                )

    def test_missing(self):
        with patch.object(fixed, "Decimal", side_effect=AssertionError) as trip:
            for f in (fixed.by_span, fixed.by_tokens):
                for bad in [
                    row().replace(b"0.12344 ", b" ") + b" secret",
                    row(**{"5": b"0.56789", "6": b"8.56789", "7": b"0.33333"}),
                    row().replace(b"0.12345 ", b" 0.12345"),
                    row().replace(b"0.12344", b"       "),
                    row().replace(b"0.12344", b"0.1 344"),
                    row().replace(b"SN:", b"#xx"),
                    row() + b"#\n",
                    row()[:-1],
                    row(**{"6": b"0.00001"}),
                    row(b"INC ID"),
                ]:
                    self.assertRaises(ValueError, f, HEAD + row() + bad, 2)
                for badhead in [
                    HEAD.replace(b"zHD", b"zHEL"),
                    HEAD.replace(b"zCMB", b"MU"),
                    HEAD + b"#\n",
                ]:
                    self.assertRaises(ValueError, f, badhead + row(), 1)
            trip.assert_not_called()
