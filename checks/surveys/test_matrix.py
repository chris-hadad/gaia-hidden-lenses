"""Synthetic only. Late malformations, co-packaged traps and axis checks."""

import io
import unittest

import numpy as np
import readers as r


def archive(*arrays, compressed=False):
    file = io.BytesIO()
    (np.savez_compressed if compressed else np.savez)(file, *arrays)
    return file.getvalue()


class Guards(unittest.TestCase):
    def test_rounding_and_groups(self):
        z = list(
            map(
                r.Decimal,
                [".0000", ".0233", ".0234", ".1000", ".1001", ".8500", "2.4000"],
            )
        )
        g = [1, 1, 1, 2, 2, 3, 3]
        for k, expected in zip(
            r.masks(z).values(), [[1, 3, 5], [2, 3, 5], [4, 5], [1, 3]], strict=True
        ):
            self.assertEqual(np.flatnonzero(r.first_eligible(g, k)).tolist(), expected)
        lower, upper = r.rounded_masks(z).values()
        self.assertEqual(
            [np.flatnonzero(x).tolist() for x in lower.values()],
            [[1, 2, 3, 4, 5, 6], [2, 3, 4, 5, 6], [4, 5, 6], [1, 2, 3, 4, 5]],
        )
        self.assertEqual(
            [np.flatnonzero(x).tolist() for x in upper.values()],
            [[1, 2, 3, 4, 5], [1, 2, 3, 4, 5], [3, 4, 5], [1, 2, 3, 4]],
        )

    def test_matrix(self):
        flat = np.array([7.0, -2.0, 1.0, 5.0, 1.0, 4.0])
        b = archive(3, flat)
        p = np.array([[7.0, -2.0, 1.0], [-2.0, 5.0, 1.0], [1.0, 1.0, 4.0]])
        for read in (r.first_matrix, r.second_matrix):
            np.testing.assert_array_equal(read(b, 3), p)
            for bad in [
                b[:-1],
                archive(3, flat[:-1]),
                archive(3, flat, flat),
                archive(3, flat.astype("f")),
                archive(4, flat),
                archive(3, flat, compressed=True),
                archive(3, np.full(6, np.nan)),
                archive(3, np.array(["secret"], object)),
                b[:135] + bytes([b[135] ^ 16]) + b[136:],
            ]:
                self.assertRaises(ValueError, read, bad, 3)
        self.assertTrue(np.linalg.eigvalsh(p)[0] > 0)
        c = np.linalg.inv(p)
        self.assertGreater(abs(c[0, 0] - np.linalg.inv(p[:2, :2])[0, 0]), 0.001)

    def test_masks(self):
        m = r.masks(
            [
                r.Decimal(x)
                for x in ["0", ".0233", ".02331", ".1", ".101", ".85", "2.4", "2.401"]
            ]
        )
        self.assertEqual(
            [np.flatnonzero(v).tolist() for v in m.values()],
            [[1, 2, 3, 4, 5, 6], [2, 3, 4, 5, 6], [4, 5, 6], [1, 2, 3, 4]],
        )


if __name__ == "__main__":
    unittest.main()
