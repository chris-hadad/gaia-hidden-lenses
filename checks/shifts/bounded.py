"""An obstruction with independent two-point offsets of magnitude below 15 m/s."""

from math import sqrt, exp, expm1, erfc, pi, comb, log
from .limits import power
from .common import require

U = 4.74047


def bound():
    # Specialize the same turning-point construction. All systems ordinary.
    R = 8000.2
    z = 0.10
    w = 0.045
    c = 0.40
    nu = z * w / (1 + z * z)
    V = 2 * pi * U / (sqrt(R) * (1 + z * z) ** 0.75)
    elements = []
    for d in (1.0, 1.15):
        L = sqrt(1 + z * z) * d ** (2 / 3)
        Z = sqrt(L * L - 1)
        v = nu * L * L / Z
        b = 2 - (c * c + v * v) / L**2
        e = sqrt(1 - b * (2 - b - nu * nu))
        require(
            1.72 < b < 1.87 and e < 0.9 and R * L / b > 3800 and v * V < 0.015,
            "bounded positions",
        )
        elements.append(dict(d=d, z=Z, w=v, beta=b, a=R * L / b, e=e, speed=V * v))
    require(
        nu < 0.035
        and V < 0.332
        and 4 * pi * pi / R**2 * (0.989**-3 - 1.005**-3) + 2 * 15 * 2.0e-6 * 0.12 / 7990
        < 3.4e-8,
        "scale",
    )
    u = sqrt(1 - (7999.98 / R) ** 2)
    below = sqrt(1 - (8000.02 / R) ** 2)
    require(0 < below < u < 0.008, "admission")
    ratio = u / below * 1.14 / 1.06
    q = 1.7**1.5 / pi
    mass = [q * 1.06 * below, q * 1.14 * u]
    s = u / sqrt(0.82)
    g = s + 0.035 * s * s / 2
    shift = []
    absolute = []
    errors = []
    # At phase s, |elapsed time| in T units <= 1.005 |s|/.9965.
    # Along the intervening trajectory, |z''| <= (Z+w*g)/.989^3.
    for row in elements:
        coefficient = (
            V * (row["z"] + row["w"] * g) / 0.989**3 * 1.005 / 0.9965 / sqrt(0.82)
        )
        shift.append(coefficient)
        delta = coefficient * u + 15.0e-6 * U
        absolute.append([row["speed"] - delta, row["speed"] + delta])
        errors.append(
            [coefficient * u * sqrt(ratio / 3) + t * U * 1.0e-6 for t in (3, 15)]
        )
    # Couple two independent signs. At either epoch the cross term has zero mean.
    spec = 0.8 * sum(x * x for row in errors for x in row) / (0.030**2 * 8)
    latent = 0.5 * expm1(0.094 * u * u) ** 2
    cam = 0.030 * u**3
    early = ((cam + 2.75 * U * 3.4e-8 / 2) / 0.045) ** 2 / 8
    pos = 0.8 * sum(
        ((t * cam / U + t * t * 3.4e-8 / 2) / 0.0075) ** 2 / 8 for t in [3, 9, 15]
    )
    H = spec + latent + early + pos + 1.0e-10
    require(absolute[0][0] > absolute[1][1] > 0, "calibrated gap")
    # Known zero. Count small means, inclusive n=800. Direct finite binomial tails.
    limit = 0.022

    def small(v):
        return 0.4 * (erfc((v - limit) / 0.030) - erfc((v + limit) / 0.030))

    p = small(absolute[0][0]) + 1.0e-7
    q1 = small(absolute[1][1]) - 1.0e-7

    def sf(a, k):
        return sum(comb(800, i) * a**i * (1 - a) ** (800 - i) for i in range(k, 801))

    k = next(k for k in range(340, 801) if sf(p, k) < 0.00999)
    return dict(
        arms=elements,
        max_u=u,
        eligible=mass,
        max_s=s,
        slopes=shift,
        absolute=absolute,
        errors=errors,
        latent=latent,
        early=early,
        sky=pos,
        radial=spec,
        H=H,
        power_cap=power(H, 800) + 1.0e-7,
        known=dict(
            cut=limit,
            p=p,
            q=q1,
            hits=k,
            size=sf(p, k) + 1.0e-7,
            power=sf(q1, k) - 1.0e-7,
        ),
        first_proposals=[800 / mass[1], 800 / mass[0]],
        max_log_ratio=0.094 * u * u,
        H_800_upper=1 - exp(800 * log(1 - H)),
    )
