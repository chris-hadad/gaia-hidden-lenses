"""Small independent checks of the analytic examples and refusal cases."""

import math
from pathlib import Path
import tempfile
import unittest

import profiles
from replay import read_table
import window_alias
import windows


class Examples(unittest.TestCase):
    def test_two_sources(self):
        for t in (-10.0, -2.0, -0.75, 0.0, 0.6, 2.0, 10.0):
            for b in (-1.0, -0.5, 0.1, 0.5, 1.0):
                s = t * t + b * b
                u = math.sqrt(s)
                a = (s + 2) / math.sqrt(s * (s + 4))
                r = 4.0
                lens = [
                    ((a + e) / 2, r * (e * math.sqrt(s + 4) - u) / 2) for e in (-1, 1)
                ]
                for k in (0.5, 1.0):
                    other = a / (k * (s + 2))
                    stars = [(a - other, 0.0), (other, k * r * u)]
                    for scene in (lens, stars):
                        self.assertTrue(all(f > 0 for f, x in scene))
                        self.assertAlmostEqual(sum(f for f, x in scene), a, places=12)
                        self.assertAlmostEqual(
                            sum(x * f for f, x in scene) / a, r * u / (s + 2), places=12
                        )
                    m = sum(x * x * f for f, x in lens) / a
                    self.assertAlmostEqual(m, 2 * r * r / (s + 2), places=10)
                    self.assertAlmostEqual(
                        sum(x * x * f for f, x in stars) / a,
                        k * s * r * r / (s + 2),
                        places=10,
                    )

    def test_visibility(self):
        for sign in (1, -1):
            f, g, law, values = window_alias.witness(sign)
            self.assertLess(values["absolute_tail_change_bound"], 0.000397)
            self.assertGreater(abs(f(50.0) - g(50.0)), 1.0e-5)
            for x in (-520.0, -250.0, 0.0, 20.0, 520.0):
                self.assertAlmostEqual(
                    sum(p * f(x - u) for p, u in law), g(x), places=15
                )
            mismatch = sum(p * f(1000.0 - u) for p, u in law) - g(1000.0)
            self.assertGreater(abs(mismatch), 1e-7)

    def test_first_strip(self):
        r = windows.read_windows(read_table())[0]
        self.assertAlmostEqual(
            r["af2"],
            (-15.04090584679205 + 1226.163818359375) / 58.9251594543457,
            places=8,
        )
        self.assertGreater(r["af2"] - r["af9"], 28.0)

    def test_bad_tables(self):
        records = read_table()
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "changed.csv"
            for mod, reader in (
                (windows, windows.read_windows),
                (profiles, profiles.read_component),
            ):
                path.write_bytes(mod.TABLE.read_bytes()[:-1])
                with self.assertRaises(ValueError):
                    reader(records, path)
            with self.assertRaises(ValueError):
                windows.read_windows(records[::-1])
            with self.assertRaises(ValueError):
                profiles.read_component(records[::-1])

    def test_detector_mask(self):
        def v(x):
            return [x] * 10

        a = dict(
            centroid_pos_al=v(0.0),
            centroid_pos_error_al=v(1.0),
            ccd_proc_flags=v(0),
            obs_time_tcb=v(5),
        )
        im = dict(
            n_samp_al=v(12),
            gates=v(0),
            aocs_update=v(0),
            ccd_acq_flags=v(64),
            shape_af=[11] * 12,
            af19_samples=list(range(102)),
            sample_size_al=v(58.93),
            sample_pos_al=v(-300.0),
            al_win_coord=v(5),
        )
        self.assertAlmostEqual(windows.points(a, im, 2)[0], 300.0 / 58.93)
        for name, bad in (
            ("n_samp_al", 0),
            ("ccd_acq_flags", 192),
            ("gates", 1),
            ("sample_size_al", 59.5),
        ):
            self.assertIsNone(windows.points(a, im | {name: v(bad)}, 2))
        self.assertIsNone(windows.points(a | dict(centroid_pos_error_al=v(0.0)), im, 2))
        # A charge-injection warning passes the ordinary comparison.
        # It must fail the tighter image mask.
        warned = im | {"ccd_acq_flags": v(65)}
        self.assertIsNotNone(windows.points(a, warned, 2))
        self.assertIsNone(profiles.profile_input(warned, a, 2))


if __name__ == "__main__":
    unittest.main()
