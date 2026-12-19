"""Reject inward endpoints, missing geometry and unsupported promotion of a comparison."""

import unittest

import shared  # noqa: F401
from verdict import envelope, whole, smooth_endpoints, NAMES


class Claims(unittest.TestCase):
    def test_smooth_before_augmenting(self):
        # For an exact monitor Z=Y-mu, Y-Z detects every nonzero shift
        # in mean. Continuity of the old data does not help in this law.
        from fractions import Fraction

        delta = Fraction(1, 10**18)
        for observation in (Fraction(-1), Fraction(0), Fraction(8, 3)):
            self.assertEqual(observation - (observation - delta), delta)
            self.assertNotEqual(observation - (observation - delta), 0)
        pair = dict(ceiling=dict(dual=0.7951159, weights=[0.6, 2.3]))
        proof = {name: pair for name in NAMES}
        proof["certified_rank_floor"] = 13
        smooth_endpoints(proof)
        self.assertRaises(
            ValueError, smooth_endpoints, dict(proof, certified_rank_floor=12)
        )
        for change in (dict(dual=0.7951161), dict(weights=[1.0, 2.1])):
            bad = proof | {NAMES[0]: dict(ceiling=pair["ceiling"] | change)}
            self.assertRaises(ValueError, smooth_endpoints, bad)

    def test_precision(self):
        a = dict(
            certificate=dict(lower=0.126085, upper=0.126117, objective=0.87),
            independent=dict(
                lower=0.126085, upper=0.126117, cost=0.87, checked_blocks=2742
            ),
        )
        envelope(a)
        for bad in (
            dict(lower=0.12607999),
            dict(upper=0.126121),
            dict(checked_blocks=2741),
            dict(cost=0.89),
            dict(upper=0.126081),
        ):
            self.assertRaises(
                ValueError, envelope, dict(a, independent=a["independent"] | bad)
            )

    def test_simultaneous(self):
        good = dict(lower=0.800042, checks=[dict(active=518), dict(active=446)])
        original = dict(
            guaranteed=0.800042,
            vertices=[good] * 4,
            upper=dict(dual=0.799885),
            contacts=[dict(contacts=600), dict(contacts=780)] * 4,
            interpolation=dict(allowance=9.3e-8),
        )
        whole(original)
        for bad in (
            dict(guaranteed=0.800035),
            dict(upper=dict(dual=0.799892)),
            dict(vertices=[good] * 3),
            dict(contacts=original["contacts"][:-1]),
            dict(interpolation=dict(allowance=0.0001)),
            dict(vertices=[good] * 3 + [good | dict(lower=0.799991)]),
        ):
            self.assertRaises(ValueError, whole, original | bad)


if __name__ == "__main__":
    unittest.main()
