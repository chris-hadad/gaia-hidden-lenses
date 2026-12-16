"""Independent examples for the annual source-orbit calculation."""

import math
import random
import unittest

from annual import E, K, L, LIGHT, M, S, TAU, Y, Z, anomaly, differences, images, observe, orbit, velocity
from annual import bound


class Annual(unittest.TestCase):
    def test_physical_orbit(self):
        for mass in range(40, 121):
            for side in (-1, 1):
                o = orbit(mass / 10, side)
                self.assertAlmostEqual(o.mass * (L - o.source), M * (L - S))
                self.assertAlmostEqual(abs(o.axis), o.companion / (1 + o.companion) ** (2 / 3))
                self.assertAlmostEqual(o.depth**2 + (o.axis * Y) ** 2, o.axis**2 * (1 - o.e**2))
                self.assertAlmostEqual(o.e - TAU * LIGHT * o.depth, E - TAU * LIGHT * Z)
        self.assertAlmostEqual(orbit().companion, 0.71691850847)
        self.assertAlmostEqual(orbit().speed, 12.8991848902)

    def test_continuous_identity(self):
        rng = random.Random(58613)
        for _ in range(700):
            o = orbit(rng.uniform(4, 12), rng.choice((-1, 1)))
            a, b = observe(rng.uniform(-5, 5), o)
            for x, y in zip(a, b):
                self.assertAlmostEqual(x, y, places=11)

    def test_unresolved(self):
        for t in (0.03, 0.2, 0.9, 1.5, 2.4, -1.3):
            angle = anomaly(TAU * t, E)
            tb = t + Z * LIGHT * math.sin(angle)
            par = E - math.cos(angle), -Y * math.sin(angle)
            sep = ((S - L) * par[0] - 14 * tb + 0.7, (S - L) * par[1] + 2.4)
            z = sum(v * v for v in sep) / (K * M * (L - S))
            a, b = observe(t, orbit())
            for signal in (a, b):
                self.assertAlmostEqual(signal[0], (z + 2) / math.sqrt(z * (z + 4)))
                for j, v in enumerate(sep):
                    self.assertAlmostEqual(signal[j + 1], S * par[j] + v / (z + 2))

    def test_displaced(self):
        for baseline, ppm, uas in ((0.01, 392.0327, 3.5814), (1, 38861.1161, 357.7335)):
            q = list(differences(orbit(), baseline))
            self.assertAlmostEqual(max(abs(f) for t, f, x, y in q), ppm, places=4)
            self.assertAlmostEqual(max(math.hypot(x, y) for t, f, x, y in q), uas, places=4)
        self.assertGreater(max(abs(f) for t, f, x, y in differences(orbit(), moving=False)), 30000)
        a, b = observe(0.2, orbit(5), 1)
        self.assertEqual(a, b)

    def test_invalid(self):
        for mass in (0, 3, 13, math.inf):
            self.assertRaises(ValueError, orbit, mass)
        self.assertRaises(ValueError, orbit, 6, 0)
        self.assertRaises(ValueError, images, (0, 0), (0, 0), 1)

    def test_information(self):
        self.assertRaises(ValueError, bound, 0.5, 0.5, 4.0, 6.0)
        self.assertRaises(ValueError, bound, -0.5, 0.5, 4.0, 8.0)
        d, p, accuracy, extra = bound(0.0, 0.0, 4.0, 8.0)
        self.assertAlmostEqual(accuracy, 0.5)
        self.assertAlmostEqual(p, 0.05)
        self.assertAlmostEqual(bound(extra**2, 0.0, 4.0, 8.0)[1], 0.8)
        self.assertAlmostEqual(bound(1.0, 3.0, 4.0, 8.0)[2], (1 + math.erf(1 / math.sqrt(2))) / 2)

    def test_matching_velocities(self):
        for side in (-1, 1):
            for mass in (4, 5, 6, 10, 12):
                o = orbit(mass, side, True)
                self.assertAlmostEqual((o.source + S) * o.axis, o.source - S)
                self.assertAlmostEqual(abs(o.axis), o.companion / (1 + o.companion) ** (2 / 3))
                for t in (-0.4, 0.0, 0.23, 0.6, 1.2, 2.36):
                    a, b = observe(t, o)
                    for x, y in zip(a, b):
                        self.assertAlmostEqual(x, y, places=11)
                    u, v = velocity(t, o)
                    self.assertEqual(u, v)
                    self.assertAlmostEqual(
                        v,
                        TAU
                        * 4.74047
                        * o.depth
                        * math.cos(anomaly(TAU * t, E))
                        / (1 - o.e * math.cos(anomaly(TAU * t, E))),
                        places=10,
                    )
                    if mass != 5:
                        self.assertNotEqual(observe(t, o, 0.1)[0], observe(t, o, 0.1)[1])


if __name__ == "__main__":
    unittest.main()
