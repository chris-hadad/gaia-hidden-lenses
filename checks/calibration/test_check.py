"""Synthetic contacts and failures. Never use a stellar observation."""

from fractions import Fraction as Q
import unittest
import check as c


class Interval(unittest.TestCase):
    def test_contact(self):
        self.assertFalse(c.positive([1, -2, 1]))  # endpoint
        self.assertFalse(c.positive([1, 6, 9]))  # interior double root
        self.assertFalse(c.positive([1, -4, 6, -4, 1]))  # endpoint fourth order
        self.assertFalse(c.positive([1, 0, -4, 0, 4]))  # irrational tangencies
        self.assertTrue(c.positive([1 + Q(1, 10**18), 0, -4, 0, 4]))
        self.assertFalse(c.positive([1 - Q(1, 10**18), 0, -4, 0, 4]))

    def test_degree_drop(self):
        for p, yes in [
            ([1, 0, 0], True),
            ([0], False),
            ([-1], False),
            ([1, 2], False),
            ([3, 2], True),
            ([1, 0, 1], True),
        ]:
            self.assertEqual(c.positive(p), yes)

    def test_interior_only(self):
        scale = c.NORMAL * Q("1.10")
        r = Q("4.675")
        for x in (-1, 0, 1, Q(4, 5)):
            t = 1 + x * x
            z2 = (r * t - 4 * x) ** 2 / (t * (t + 1))
            self.assertEqual(z2 <= scale**2, x == Q(4, 5))
        self.assertFalse(c.misses(c.example(r), scale))
        self.assertTrue(c.misses(c.example("4.7"), scale))

    def test_sign_and_normalization(self):
        for p in ("4.675", "4.7"):
            r = c.example(p)
            # Changing the sign or units of the template cannot affect the fit.
            for a in (-2, 3, Q(1, 7)):
                same = [p, 1, a * a, 0, a * a, a, 0, 0, 4 * a]
                self.assertEqual(
                    c.misses(same, c.NORMAL * Q("1.1")),
                    c.misses(r, c.NORMAL * Q("1.1")),
                )

    def test_unsupported(self):
        with self.assertRaises(ValueError):
            c.misses([3, 1, 1, -2, 1, 1, 0, 1, 1], 2)
        with self.assertRaises(ValueError):
            c.misses(c.example(1), 0)
        self.assertFalse(c.misses(c.example(2), 2))

    def test_summary(self):
        book = c.read()
        self.assertEqual(book["groups"]["all"]["best"][2], 563)
        self.assertEqual(book["groups"]["outside"]["visits"], 5484)
        self.assertEqual(book["groups"]["quiet"]["tail"][2], 38)


if __name__ == "__main__":
    unittest.main()
