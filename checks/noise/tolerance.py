"""After the prediction. Protection against unknown cross covariance and monitor bias."""

import numpy as np
from scipy.special import ndtr, ndtri
from common import require
from model import sym
from comparison import SCOPES

# t, permitted additive bias in monitor SD, cross-covariance radius in original whitened coordinates.
BANDS = ((0.4, 0.004, 0.0015), (0.6, 0.01, 0.005), (1.0, 0.015, 0.01))


def linear_shift(rows, h):
    a = rows[:, [0, 4]]
    require(abs(np.linalg.det(a)) > 0.02, "two moving faces")
    delta = np.zeros_like(h)
    delta[[0, 4]] = np.linalg.solve(a, np.abs(rows @ h))
    return delta


def size_bound(old, new, h, w):
    # Check these bounds using two orders and on all three defining faces.
    def norm(a, x):
        k = np.linalg.cholesky(sym(a))
        white = np.linalg.solve(k, x)
        u = np.linalg.norm(white)
        r = np.sqrt(x @ np.linalg.solve(a, x))
        require(abs(u - r) < 1e-9, "whitening")
        return float(u)

    return norm(old, h), norm(new, w)


def price(p, rho, shift, bias, radius):
    # Outward constants for two standard normal tails at 4.5, and the
    # probability shift bound on [0.8,1). No independence used for the tails.
    require(
        rho + radius < 1 and p >= 0.8 and min(rho, shift, bias, radius) >= 0, "domain"
    )
    tail = 0.00000680
    require(2 * ndtr(-4.5) < tail, "tail")
    m = bias + 4.5 * radius / np.sqrt(1 - (rho + radius) ** 2)
    cost = 2 * m * shift
    require(
        cost < 0.06
        and np.exp(-0.5 * (ndtri(0.8) - 0.06) ** 2) / np.sqrt(2 * np.pi) < 0.3,
        "density",
    )
    keep = 0.05 / (0.05 + tail)
    simple = keep * (p - 0.30 * cost - tail)
    check = keep * (ndtr(ndtri(p) - cost) - tail)
    require(simple <= check + 1e-12, "shift bound")
    return dict(
        width=float(m),
        charge=float(cost),
        retention=keep,
        lower=float(simple - 0.00001),
        normal_check=float(check),
    )


def region(mod, args, tilt, cross, t):
    h = np.zeros(5)
    h[[0, 4]] = np.sqrt(t) * cross
    c = args[0] - np.outer(h, h)
    changed = (c, *args[1:])
    base, facets = mod["corner"].cuts(changed, tilt, True)
    rows = np.stack(base[:2])
    move = linear_shift(rows, h)
    worst = 0.0
    for side, part in enumerate(facets):
        a, _, q, _, _, _, T, _ = part
        for f in (a, q[None, :], a + T * q):
            worst = max(worst, float(np.max(abs(f @ h) - f @ move)))
    require(
        worst < 1e-10 and np.max(abs(rows @ move - abs(rows @ h))) < 1e-10, "face bound"
    )
    rho, d = size_bound(args[0], c, h, move)
    # P and Q are normalized on one fixed reference from each list. Exactly
    # the same two coefficients multiply the moving coordinates throughout.
    return dict(
        rho=rho,
        norm=d,
        count=sum(len(t[0]) for t in facets),
        worst=worst,
        upper_rho=float(np.ceil(1000 * (rho + 0.0001)) / 1000),
        upper_shift=float(np.ceil(1000 * (d + 0.0001)) / 1000),
    )


def run(mod, setups, power):
    out = {}
    for j, (name, (args, tilt, _)) in enumerate(zip(SCOPES, setups, strict=True)):
        v = power[name]
        cross = np.array(power["response"][:2])
        cross[0] += j * power["response"][2]
        cases = {}
        for t, b, r in BANDS:
            rec = region(mod, args, tilt, cross, t)
            p = v["calibrated"][str(t)]["lower"]
            answer = price(p, rec["upper_rho"], rec["upper_shift"], b, r)
            cases[str(t)] = dict(bias=b, radius=r, **rec, **answer)
        # A global ruler for a candle-only measurement: weak overlap with any
        # whitened candle combination cannot break the two-rival ceiling.
        limit = (0.25, 0.15)[j]
        radius = (0.096, 0.058)[j]
        eigen = float(max(np.linalg.eigvalsh(sym(np.array(v["brightness"])))))
        require(
            eigen + 0.0001 < 6.5 and 6.5 * radius**2 / (1 - radius**2) < limit**2,
            "weak response",
        )
        out[name] = dict(
            uncertain=cases,
            weak=dict(
                radius=radius,
                maximum=eigen,
                conditional=limit,
                ceiling=v["weak_overlap"][str(limit)],
            ),
        )
    return out
