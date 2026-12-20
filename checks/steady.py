"""Whole-state comparison for a steady population with an inner pericenter cut."""

from fractions import Fraction as Q
from math import isqrt

from bounds import require


def obstruction():
    # On the scaled unit ball the velocity density is proportional to 1-speed^2.
    d = Q(23, 20)
    t = (1 - d**-3) / (1 - d**-5)
    # The cumulative difference at sqrt(t) is sqrt(t) times t*(1-d^-3).
    k = isqrt((t.numerator * 10**36) // t.denominator)
    require(Q(k, 10**18) ** 2 <= t <= Q(k + 1, 10**18) ** 2, "crossing")
    tvlo = Q(k, 10**18) * t * (1 - d**-3)
    tvhi = Q(k + 1, 10**18) * t * (1 - d**-3)
    require(Q(".19252") < tvlo < tvhi < Q(".19253"), "uncut TV")
    # Pericenter censoring: Beta(1/2,7/2) tilt gives negative first moment of 1-u.
    a = Q(1, 2)
    b = Q(7, 2)
    expectation = (a + b - 1) / (b - 1)
    rm = 64000
    radius_min = min(r * (1 - Q(r, rm)) for r in (4000, 32000))
    lost = Q(5, 2) * 20 * expectation / radius_min
    upper = tvhi + 2 * lost
    fraction = upper / (1 + upper)
    require(lost == Q(".016") and upper < Q(".225") and fraction < Q(".184"), "cut TV")
    nested = []
    for radius, frac in [(20, ".164"), (100, ".174"), (250, ".195")]:
        rejected = lost * radius / 20
        # At fixed physical position and velocity a pass under the boosted law
        # implies a pass under the Newtonian law. Only one rejected set is charged.
        bound = tvhi / (1 - rejected)
        guard = Q(frac)
        require(bound < guard / (1 - guard), "replacement fraction")
        nested.append(
            dict(
                radius=radius,
                loss_at_most=float(rejected),
                tv_bound=float(bound),
                sufficient=float(guard),
            )
        )
    return dict(
        nested=nested,
        x2=str(t),
        uncut_tv=float(tvhi),
        critical_fraction_uncut=float(tvlo / (1 + tvlo)),
        pericenter_exclusion_bound=float(lost),
        with_exclusion_below=0.225,
        sufficient_fraction=0.184,
        unrounded=float(fraction),
    )
