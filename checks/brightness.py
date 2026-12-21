"""Certificate for independent variations in the brightness of the three bodies."""

from math import fsum
from statistics import NormalDist

from calendar_bound import A, B, PILOT, chooser, fixed, upper
from three_orbits import STATES, DAYS, Orbit, check, measurements, photo, photon_count


def products(day, bodies):
    images = [photo(body, day) for body in bodies]
    keys = sorted(set().union(*images))
    # Each entry is a signed projection of a unit-brightness image on a contrast.
    return [
        [
            photon_count() ** 2
            * fsum(
                current.get(k, 0.0) * (target.get(k, 0.0) - images[0].get(k, 0.0))
                for k in keys
            )
            for target in images[1:]
        ]
        for current in images
    ]


def verify():
    bodies = [Orbit(z) for z in STATES]
    rows = measurements()
    pilot = chooser(rows)
    fixed_dates = fixed(rows)["dates"]
    signs = []
    response = {}
    for day in DAYS:
        if day not in set(PILOT + A + B) | set(fixed_dates):
            continue
        mat = products(day, bodies)
        response[str(day)] = mat
        for i, branch in enumerate((A, B)):
            if day in PILOT + branch or day in fixed_dates:
                signs += [-mat[0][i], mat[i + 1][i]]
        if day in PILOT:
            signs += [mat[1][0] - mat[1][1], mat[2][1] - mat[2][0]]
    check(min(signs) > 0.0001, "brightness direction")
    # A slightly tighter cut leaves room for a small additive mean error as well.
    phi = NormalDist().cdf
    z = NormalDist().inv_cdf
    delta = 0.005
    six = min(
        phi(a - 2e-5 - d) * phi(b - 2e-5 - 2.582)
        for a, b, d in zip(pilot["pilot"], pilot["means"], (0.68, -0.68))
    )
    s6 = phi(z(2 * phi(-2.582)) + delta)
    p6 = phi(z(six) - delta)
    seven = phi(z(upper(rows)["maximum"] + 10 * (phi(z(0.01) + delta) - 0.01)) + delta)
    p8 = min(
        phi(d + z(level) - delta) for d, level in [(3.4565, 0.00582), (3.626, 0.00388)]
    )
    s8 = phi(z(0.0097) + delta)
    from calendar_bound import totals

    d1, d2, _ = totals(rows, fixed_dates)
    check(d1 > 3.4565**2 and d2 > 3.626**2, "eight-night norms")
    check(max(s6, s8) < 0.01 and min(p6, p8) > 0.80 > seven, "perturbation bounds")
    return dict(
        margin=min(signs),
        directions=response,
        mean_allowance=delta,
        six_size=s6,
        six_power=p6,
        seven_ceiling=seven,
        eight_size=s8,
        eight_power=p8,
    )


if __name__ == "__main__":
    import json

    print(json.dumps(verify(), indent=2, sort_keys=True, allow_nan=False))
