"""Power limits for the two stationary orbit populations."""

import math
from math import expm1, pi, sqrt
from .depth_guard import guard, geometry
from .limits import cap, power, reflected
from .common import require

U = 4.74047
DRIFT = 0.000018
PAD = 2.0e-8


def prices():
    p = geometry()
    # J-weighted integral at the admitted phases, not full-period phase averaging.
    factor = sqrt((1.14 / 1.06) * 1.34 / 7)
    u = 0.102
    b = 0.094 * u * u
    require(sqrt((8005**2 - 7998.62**2) / (8005**2 - 8001.38**2)) < 1.34, "annulus")
    radial = 0.030 * factor * u**3
    diff = 3.4e-8
    early = (radial + 2.75 * U * diff / 2) / 0.045
    positions = [(t * radial / U + 0.5 * t * t * diff) / 0.0075 for t in [3, 9, 15]]
    latent = 0.5 * expm1(b) ** 2
    # Price the outside atom and the selected submeasure separately.
    outside = (p["maximum"] * expm1(b)) ** 2 / (8 * (1 - p["maximum"]))
    require(
        12 * U * 4 * pi * pi * 1.15**2 / 7990**2 * (2 / 3**1.5) < DRIFT,
        "wide acceleration",
    )
    k = DRIFT / (0.030 * sqrt(2))
    direct_tv = 0.5 * sqrt(expm1(800 * k**4 / 2))
    gs = early**2 / 8
    vs = sum(d * d for d in positions) / 8

    def calculate(sd):
        small = 0.257 / sd if sd else 0.0
        large = 0.835 / sd if sd else 0.0
        added = reflected(math.hypot(small, k), math.hypot(large, k))
        # Even where the moment bound is uninformative the missing channel remains.
        new = cap(vs + added)
        residual = gs + 0.8 * new
        B = cap(latent + residual + 1.0e-11)
        proposal = cap(
            outside + p["maximum"] * (0.5 * expm1(b / 2) ** 2 + residual) + 1.0e-11
        )
        return dict(
            sigma=sd,
            symmetric_bound=added,
            B=B,
            proposal=proposal,
            ceiling={
                str(n): min(1.0, power(B, n) + PAD)
                for n in [800, 1200, 1600, 2400, 3200, 8000]
            },
            parents={
                str(n): min(1.0, power(proposal, n) + PAD)
                for n in [16000, 32768, 131072]
            },
        )

    return dict(
        guard=guard(),
        geometry=p,
        max_log_ratio=b,
        phase_factor=factor,
        radial_rms_kms=radial,
        standardized=[early] + positions,
        latent=latent,
        first=gs,
        fresh_positions=vs,
        drift_mps=1000 * DRIFT,
        drift_ratio=k,
        tv_800=direct_tv,
        records=[
            calculate(sd)
            for sd in [None] + [0.25, 0.5, 0.75, 1, 1.25, 1.5, 2, 3, 5, 10, 20]
        ],
    )
