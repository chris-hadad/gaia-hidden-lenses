"""Exact model controls, before search. Only aggregate comparisons."""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from experiment3 import compressed, profile
from profiles import turn, BAO, MAG, K, Curve
from audit3 import load_data
from reference import bao
from common import require


def early():
    # Limit of a smooth join from the first edition. Piecewise continuation, matching every early height.
    result = []
    for m in (0.28, 0.288):

        def v(x):
            return turn(x) + (0.30 - m) * x**3

        def h(z):
            x = 1 + z
            return (0.30 * x**3 + 0.00009 * x**4 + turn(x)) ** (-0.5)

        def F(z):
            return quad(h, 0, z, epsabs=1e-13)[0]

        def H(z, q):
            return (
                h(z)
                if z <= 0.28
                else ((1 + z) ** 3 * (m + 0.00009 * (1 + z)) + q) ** (-0.5)
            )

        def G(z, q):
            return F(min(0.28, z)) + (quad(H, 0.28, z, args=(q,))[0] if z > 0.28 else 0)

        q = brentq(lambda u: G(0.510, u) - F(0.510), v(1.28), 0.86, xtol=1e-14)
        require(q > v(1.28) and abs(G(0.510, q) - F(0.510)) < 1e-13, "early match")
        row = []
        for z in BAO:
            if z == 0.295:
                row.append(
                    K
                    * (
                        np.cbrt(z * G(z, q) ** 2 * H(z, q))
                        - np.cbrt(z * F(z) ** 2 * h(z))
                    )
                )
            else:
                row.extend([K * (G(z, q) - F(z)), K * (H(z, q) - h(z))])
        result.append(
            dict(
                m=m,
                level=q,
                distance=np.sqrt(
                    row
                    @ np.linalg.solve(
                        np.array(bao.covariance("release", True), float), row
                    )
                ),
            )
        )
    return result


def pulses(z, z0, z1, width, rate=3):
    a = 0.0002
    end = np.log((1 + z1) / (1 + z0))

    def increment(t, starts):
        total = 0.0
        for left, right in zip([0, *starts], [*starts, t]):
            if left >= t:
                break

            def local(u):
                x = (1 + z0) * np.exp(u)
                shift = sum(
                    np.clip(u - begin, 0, r - begin)
                    for begin, r in zip(starts[::2], starts[1::2])
                )
                return x / np.sqrt(
                    0.30 * x**3 + 0.00009 * x**4 + 0.69991 * np.exp(rate * shift)
                )

            total += quad(local, left, min(right, t), epsabs=1e-13)[0]
        return total

    s = (a, a + width, a + 3 * width, a + 4 * width)
    v = increment(end, s)
    p = brentq(
        lambda t: increment(end, (t, t + 2 * width)) - v,
        0.0001,
        end - 2 * width,
        xtol=1e-14,
    )
    left = quad(
        lambda x: (0.30 * x**3 + 0.00009 * x**4 + 0.69991) ** (-0.5), 1, 1 + z0
    )[0]

    def shift(y):
        u = np.log((1 + y) / (1 + z0))
        return MAG * np.log(
            (left + increment(u, (p, p + 2 * width))) / (left + increment(u, s))
        )

    require(abs(shift(z1)) < 1e-12, "matching endpoints")
    return (
        p,
        shift((z0 + z1) / 2),
        np.array([shift(y) if z0 < y < z1 else 0 for y in z]),
    )


def run():
    result = dict(early=early())
    _, z, _, p = load_data()
    t = Curve(z)
    x = np.linspace(1, 3.4, 2001)
    q = 1.12 * turn(x) + 0.12 * (0.30 * x**3 + 0.00009 * x**4)
    require(np.diff(q).min() > 0, "scale order")
    s = compressed(p, z)
    rescale = np.full(len(z), -2.5 * np.log10(1.12))
    wrong = np.sqrt(rescale @ p @ rescale)
    require(wrong > 1 and np.linalg.norm(profile(s, rescale)[0]) < 1e-9, "scale")
    result.update(wrong_fixed=wrong, pulses=[])
    require(np.max(abs(t.T - np.array(bao.target(True), float))) < 1e-10, "acoustics")
    for args in [(0.0, 0.05, 0.012), (0.05, 0.10, 0.0115)]:
        pos, gap, d = pulses(t.z, *args)
        u = p.sum(axis=0)
        v = d - (u @ d) / u.sum()
        full = np.sqrt(v @ p @ v)
        comp = np.linalg.norm(profile(s, d)[0])
        require(comp <= full + 1e-10, "contraction")
        result["pulses"].append(
            dict(
                start=pos, gap=gap, full=full, compressed=comp, loss2=full**2 - comp**2
            )
        )
    return result
