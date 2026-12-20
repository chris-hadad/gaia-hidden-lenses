"""Finite-sample calculation for a disjoint reference and a decision sample."""

import math

NOISE2 = 0.030**2 / 2
DX = 0.0025


def tail(n, k, p):
    """Direct positive binomial sum, stabilized at the mode."""
    if k <= 0:
        return 1.0
    if k > n:
        return 0.0
    if p == 0.0 or p == 1.0:
        return float(p)
    mode = int((n + 1) * p)
    rates = [0.0] * (n + 1)
    rates[mode] = 1.0
    odds = p / (1 - p)
    for i in range(mode, 0, -1):
        rates[i - 1] = rates[i] * i / ((n - i + 1) * odds)
    for i in range(mode, n):
        rates[i + 1] = rates[i] * (n - i) * odds / (i + 1)
    return math.fsum(rates[k:]) / math.fsum(rates)


def moment_upper(d):
    outer = (2 * math.pi * 4.74047 * d) ** 2 * math.pi * (3 - 0.81) / 32
    beta = math.log(1.5)
    r0, r1 = 7998.62, 12001.38
    drift = 0.000072 * math.sqrt(1.002)
    outer = math.sqrt(outer * (r1 - r0) / (r0 * r1 * beta)) + drift
    return (outer**2 + (0.2 * 1.001 + 0.001419) / 12) / 0.9947


def pilot_limit(m, x, d):
    # Choose any valid positive tilt by solving a stationarity condition.
    v = moment_upper(d)
    bound = 1.04
    prob = v / bound**2
    left, right = 0.0, 5.0
    for _ in range(55):
        s = (left + right) / 2
        u = bound * s
        m0 = 1 - prob + prob * math.cosh(u)
        slope = (prob * bound * math.sinh(u)) / m0 + s * NOISE2
        if slope < x:
            left = s
        else:
            right = s
    # Restrict to the same finite family of tilts used by the forecast.
    rates = []
    for h in (int(left * 1000), int(left * 1000) + 1):
        t = min(3000, max(1, h)) * 0.001
        rates.append(
            t * x
            - math.log1p(2 * prob * math.sinh(0.5 * t * bound) ** 2)
            - 0.5 * t * t * NOISE2
        )
    return min(1.0, 2 * math.exp(-m * max(rates)))


def reference_error(m, n, k, nodes, index):
    """Charge every residual-offset interval and the entire remaining tail."""
    if len(nodes) != 33:
        raise ValueError("expected 33 offsets")
    pad = DX * DX / (16 * NOISE2)
    probs = [pad + max(a, b) for a, b in zip(nodes, nodes[1:])]
    bound = [tail(n, k, p) if index == 0 else tail(n, n - k + 1, p) for p in probs]
    # Put as much probability as possible on the worst allowed intervals.
    tails = [pilot_limit(m, j * DX, (1.0, 1.15)[index]) for j in range(1, 33)]
    return (
        math.fsum(
            (a - b) * max(bound[: i + 1])
            for i, (a, b) in enumerate(zip([1.0] + tails, tails))
        )
        + tails[-1]
    )


def price(m, n, k, nodes, members=800, completion=0.8):
    null = reference_error(m, n, k, nodes[0], 0)
    power = 1 - reference_error(m, n, k, nodes[1], 1)
    enough = tail(members, m + n, completion)
    return dict(
        m=m,
        n=n,
        k=k,
        availability=enough,
        false_alarm=null,
        conditional=power,
        including_loss=power * enough,
    )


def ceiling(h2, n, level=0.01):
    rho = (1 - h2) ** n
    if rho * rho <= level:
        return 1.0
    return (math.sqrt(level) * rho + math.sqrt((1 - level) * (1 - rho * rho))) ** 2
