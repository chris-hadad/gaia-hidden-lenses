"""Independent checks for the variance scale and printed power decisions."""

import math
from decimal import Decimal as D, localcontext
from common import require
import tails


def gamma(n):
    """Gamma(n/2) at positive integer n, in the caller's decimal context."""
    if n % 2:
        k = n // 2
        return tails.PI.sqrt() * math.factorial(2 * k) / (4**k * math.factorial(k))
    return D(math.factorial(n // 2 - 1))


def beta(a2, b2, x):
    """Positive incomplete-beta expansion. Inputs give twice the usual shapes."""
    require(a2 > 0 and b2 > 0 and 0 < x < 1, "beta domain")
    a, b = D(a2) / 2, D(b2) / 2
    be = gamma(a2) * gamma(b2) / gamma(a2 + b2)
    term = x**a * (1 - x) ** b / (a * be)
    s = term
    for j in range(20000):
        h = x * (a + b + j) / (1 + a + j)
        term *= h
        s += term
        if h < D(".999") and term < D("1e-42"):
            break
    else:
        raise ValueError("beta tail")
    return s


def independent_scale(n, stress):
    with localcontext() as ctx:
        ctx.prec = 60
        refs = []
        for j, t in enumerate(stress["calibration"]):
            sd = D(".93") if not j else D(100) / 107

            def area(w):
                y = D(n) * w
                return beta(n, m, y / (y + m))

            local = []
            for v in t["reference"]:
                m = v["count"]
                z = D(str(v["critical"]))
                require(
                    area(z - D("1e-9")) < D(".05") < area(z + D("1e-9")), "F critical"
                )
                pow = float(area(z / (sd * sd)))
                require(abs(pow - v["power"]) < 1e-9, "F power")
                local.append(dict(count=m, power=pow))
            require(
                local[0]["count"] + 1 == local[1]["count"]
                and local[0]["power"] < 0.799999 < 0.800001 < local[1]["power"],
                "optimal scale",
            )
            refs.append(local)
        return refs


def lower_tail(n, curve, stress, reach):
    """Check the next-integer converse under a decimal outward displacement."""
    with localcontext() as ctx:
        ctx.prec = 60
        for row in curve["need"]:
            r = row["rank"]
            s = row["sd"]
            for k, side in ((r - 1, -1), (r, 1)):
                c = tails.cutoff(k)
                y = (c - side * 1e-7) / (s * s)
                require(side * (tails.probability(k, y) - 0.8) > 1e-6, "count")
        tests = 0
        for i, variants in enumerate(stress["ceiling"]):
            sd = D(".93") if i == 0 else D(100) / 107
            for v in variants:
                e = D(str(v["energy"]))
                pos = D(str(v["cutoff"]))
                outer = D(str(v["outer"]))
                inner = D(str(v["inner"]))
                k = v["fail_k"]
                require(
                    v["pass_k"] == k - 1
                    and tails.probability(n - k + 1, pos - D("1e-7")) < 0.05
                    and tails.probability(n, (pos - D("1e-7")) / sd**2, e / sd**2)
                    > 0.800001,
                    "admission at integer",
                )
                mass = tails.probability(n - k, outer) - tails.probability(n - k, inner)
                gap = D(k) / 2 * (inner / outer).ln() + (
                    (sd**-2 - 1) / 2 - e / (2 * n * sd**4)
                ) * (outer - inner)
                require(
                    mass > 0.05000005
                    and gap > 1
                    and tails.probability(n, outer / sd**2, e / sd**2) < 0.799999,
                    "mixture obstruction",
                )
                tests += 1
        m = reach["rows"]
        ratio = beta(n, m - n, D(str(reach["critical"])) / m)
        require(
            abs(float(ratio) - reach["normalized_by_full_norm"]) < 1e-18,
            "estimated scale",
        )
        return dict(
            sphere_checks=tests,
            independent_scale=independent_scale(n, stress),
            same_draw=float(ratio),
        )


def recheck(results):
    p = results["curve"]
    return lower_tail(p["design"]["rank"], p, results["stress"], results["reach"])
