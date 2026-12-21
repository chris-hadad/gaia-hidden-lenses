"""Construct and independently check all 43,200 continuous angular comparisons."""

from dataclasses import dataclass
import hashlib
import json
import math
from statistics import NormalDist

import numpy as np
from camera import Stream
from sky import BASE, C, W, YEAR, TAU, family, observer, SIGNS
from alternative import Independent, projected as apparent
from viewcheck import evidence

PROTECT = dict(minutes=2.0, motion=0.0005, amplitude=0.0005, offset=0.002)
GUARD = 1.0e-5
Z = NormalDist().inv_cdf(1 - 0.01 / (3000 * 30)) + 1.0e-7


def require(condition, message):
    if not condition:
        raise ValueError(message)


def pack(data):
    return json.dumps(data, sort_keys=True, allow_nan=False).encode()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def endpoints(x, y, low=0.5, high=1.5):
    """Return a pair of coefficients and the whitened difference."""
    require(
        0.0 <= low <= high and x.shape == y.shape and np.all(np.isfinite(x + y)),
        "templates",
    )
    xx, xy, yy = x @ x, x @ y, y @ y

    def clamp(a, b):
        return float(np.clip(a / b, low, high)) if b > 1e-26 else low

    choices = []
    for f in (low, high):
        choices.extend([(f, clamp(f * xy, yy)), (clamp(f * xy, xx), f)])
    a, b = min(choices, key=lambda z: np.linalg.norm(z[1] * y - z[0] * x))
    return np.array([a, b]), b * y - a * x


@dataclass
class Tube:
    h: np.ndarray
    a: np.ndarray
    lo: np.ndarray
    hi: np.ndarray


class Sector:
    def __init__(self, s, paths):
        self.s = s
        self.xy = {i: p.earth(s.times) for i, p in paths.items()}
        self.D = observer(s.times, s.name) - observer(s.times, "earth")
        self.size = np.linalg.norm(self.D, axis=-1)
        self.earth = {i: np.linalg.norm(u, axis=-1) for i, u in self.xy.items()}
        speed = TAU / BASE[s.name][0] * (BASE[s.name][0] / YEAR) ** (2 / 3)
        self.v = speed / (1 - speed / C) + W / (1 - W / C)
        self.u = 1 / paths[1].scale + 0.1 * W / (1 - W / C)

    def separation(self, null, target, offset, return_filter=False):
        if null is None or target is None:
            return (0.0, None) if return_filter else 0.0
        _, dv = endpoints(null.a, target.a)
        dv -= self.s.Q @ (self.s.Q.T @ dv)
        norm = np.linalg.norm(dv)
        if norm < 1.0e-8:
            return (0.0, None) if return_filter else 0.0
        weight = self.s.C.adjoint(dv / norm)
        require(np.linalg.norm(self.s.X.T @ weight) < 1.0e-8, "calibration")
        cost = offset * np.sum(abs(weight))
        hi = weight @ np.where(weight >= 0, null.hi, null.lo)
        lo = weight @ np.where(weight >= 0, target.lo, target.hi)
        bound = max(0.5 * hi, 1.5 * hi) + cost
        lowest = min(0.5 * lo, 1.5 * lo) - cost
        gap = max(0.0, float(lowest - bound - 2 * GUARD))
        if return_filter:
            return gap, (weight, bound + GUARD, lowest - GUARD)
        return gap


def dual(s, x, y, offset, raw):
    norm = np.linalg.norm(raw)
    if norm < 1e-10:
        return 0.0, 0.0, 0.0, None
    w = s.C.adjoint(raw / norm)
    require(np.linalg.norm(s.X.T @ w) < 1.0e-8, "drift")
    hi = w @ np.where(w >= 0, x.hi, x.lo)
    lo = w @ np.where(w >= 0, y.lo, y.hi)
    cost = offset * np.sum(abs(w)) + GUARD
    null = max(0.5 * hi, 1.5 * hi) + cost
    target = min(0.5 * lo, 1.5 * lo) - cost
    return max(0.0, target - null), hi, lo, (w, null, target)


def improve(s, x, y, offset, tries, steps):
    # The primal points only suggest filters. No reliance on optimality of the iterations.
    if x is None or y is None:
        return 0.0, None
    lo, hi = 1 / 3, 3.0
    rate = s.C.noise[0] ** 2
    r = 1.0
    best = (0.0, None)
    previous = None
    for it in range(tries):
        a, b = 0.5 * max(1.0, 1 / r), 0.5 * max(1.0, r)
        low = b * y.lo - a * x.hi - 2 * offset
        high = b * y.hi - a * x.lo + 2 * offset
        v = b * y.h - a * x.h if previous is None else np.clip(previous, low, high)
        z = v.copy()
        for j in range(steps):
            g = s.C.adjoint(s.residual(z))
            new = np.clip(z - rate * g, low, high)
            z = new + (new - v) * (j / (j + 3))
            v = new
        previous = v
        dist, upper, lower, certificate = dual(s, x, y, offset, s.residual(v))
        if dist > best[0]:
            best = dist, certificate
        if r == 1.0 and upper <= 0.0 <= lower:
            break
        if (r <= 1.0 and upper > 0.0) or (r > 1.0 and lower >= 0.0):
            hi = r
        else:
            lo = r
        r = (hi + lo) / 2
    return best


class Arc(Sector):
    def __init__(self, s, paths):
        super().__init__(s, paths)
        self.U = {}
        for i in SIGNS:
            x, y = self.xy[i][..., 0], self.xy[i][..., 1]
            a, b = self.D[..., 0], self.D[..., 1]
            self.U[i] = x * a + y * b, x * b - y * a, x * x + y * y, self.size**2
        require(np.min(self.size) > 0.01, "baseline length")

    def tube(self, sign, q, angle, half, options=PROTECT):
        require(
            0 <= half <= 45 and 0 <= options["amplitude"] < q,
            "angle or amplitude bound",
        )
        u, v, square, b2 = self.U[sign]
        c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
        dot = c * u + s * v
        slope = c * v - s * u
        x, y = np.cos(np.radians(half)), np.sin(np.radians(half))
        a = abs(slope)
        # Endpoints and the one possible stationary value in [-half,half].
        crit = a * x <= abs(dot) * y
        length = self.earth[sign] * self.size
        low = np.where(crit & (dot <= 0), -length, x * dot - y * a)
        high = np.where(crit & (dot >= 0), length, x * dot + y * a)
        p, r = q - options["amplitude"], q + options["amplitude"]
        ml = np.clip(-low / b2, p, r)
        small = square + ml * (ml * b2 + 2 * low)
        large = square + np.maximum(p * (p * b2 + 2 * high), r * (r * b2 + 2 * high))
        err = (
            options["motion"]
            + (self.u + r * self.v) * options["minutes"] / 1440.0
            + 2e-11
        )
        if np.any(small <= err**2):
            return None

        def magnification(z):
            return ((z + 2) / np.sqrt(z * (z + 4)) - 1) @ self.s.weights

        h = magnification(square + q * (q * b2 + 2 * dot))
        lo = magnification((np.sqrt(large) + err) ** 2)
        hi = magnification((np.sqrt(small) - err) ** 2)
        return Tube(h, self.s.residual(h), lo, hi)


def sector_pair():
    fam = family(-10.0, 0.075, 180.0, 0.0)
    return [Arc(Stream(k), fam) for k in ("k2", "spitzer")]


def opponent(instruments, nul, targ, options, trigger=10.0, tries=12, steps=12):
    held = []
    for s, x, y in zip(instruments, nul, targ, strict=True):
        gap, c = s.separation(x, y, options["offset"], True)
        held.append((gap, c))
    first = np.hypot(held[0][0], held[1][0])
    if first < trigger:
        for k, (s, x, y) in enumerate(zip(instruments, nul, targ, strict=True)):
            g, c = improve(s.s, x, y, options["offset"], tries, steps)
            if g > held[k][0]:
                held[k] = g, c
    return np.hypot(held[0][0], held[1][0]), held, first


class Checker:
    def __init__(self, k):
        alt = Independent(k, order=3)
        self.X = alt.x
        self.exp = np.exp((alt.times - alt.times[0]) / 2.0)
        self.white = 0.2 if k == "k2" else 0.05
        self.period = 372.5 if k == "k2" else 373.0
        self.satellite = alt.position
        r = apparent("earth", alt.t)
        self.D = abs(self.satellite - r)
        self.A = {}
        for sign in (-1, 1):
            u = (
                (alt.t + 10.0) / 180.0
                + sign * 0.075j
                + 0.1 * (r - apparent("earth", np.array([-10.0]))[0])
            )
            self.A[sign] = (abs(u), np.angle(u / (self.satellite - r)))
        self.w = alt.w

    def support(self, sign, centre, delta, q, *, larger=False):
        # Divide by the baseline direction, then optimize a one-dimensional interval.
        d = self.D
        a, phi = self.A[sign]
        angle = np.arccos(np.clip(np.cos(phi + np.radians(centre)), -1.0, 1.0))
        b = np.cos(np.maximum(0.0, angle - np.radians(delta)))
        c = np.cos(np.minimum(np.pi, angle + np.radians(delta)))
        left = (q - 0.0005) * d
        right = (q + 0.0005) * d
        far = np.sqrt(
            a * a + np.maximum(left * (left + 2 * a * b), right * (right + 2 * a * b))
        )
        x = np.clip(-a * c, left, right)
        near = np.hypot(a * np.sqrt(np.maximum(1 - c * c, 0.0)), a * c + x)
        # Compare the specified orbital speeds and an intentionally faster envelope.
        vw = 2 * np.pi / 365.25
        vb = vw / (1 - vw * 499.004784 / 86400.0)
        vs = vw * (365.25 / self.period) ** (1 / 3)
        sat = vb if larger else vs / (1 - vs * 499.004784 / 86400.0)
        guard = (
            0.0005
            + (1.0 / 180.0 + 0.1 * vb + (q + 0.0005) * (vb + sat)) / 720.0
            + 4.0e-11
        )
        if np.min(near) <= guard:
            return None

        def light(z):
            # Use magnitudes of the two roots of the lens equation.
            p = z / 2.0 + np.hypot(1.0, z / 2.0)
            return (
                1 / (-np.expm1(-4 * np.log(p))) + 1 / np.expm1(4 * np.log(p)) - 1
            ) @ self.w

        return light(far + guard), light(near - guard)

    def price(self, w, a, b):
        require(a is not None and b is not None, "unexpected singular use")
        # Weight of earlier visits on each current one in the exponential covariance.
        y = w * self.exp
        previous = np.r_[0.0, np.cumsum(y[:-1])] / self.exp
        var = self.white**2 * (w @ w) + 0.02**2 * (w @ (w + 2 * previous))
        # Check the actual peak permitted drift on both sides.
        leak = float(np.linalg.norm(self.X.T @ w))
        cost = 100.0 * leak + 0.002 * np.linalg.norm(w, ord=1)
        pos = np.maximum(w, 0.0)
        neg = w - pos
        high = pos @ a[1] + neg @ a[0]
        low = pos @ b[0] + neg @ b[1]
        return (
            var,
            leak,
            max(0.5 * high, 1.5 * high) + cost,
            min(0.5 * low, 1.5 * low) - cost,
        )


def verify(sign):
    inst = sector_pair()
    ref = [Checker(k) for k in ("k2", "spitzer")]
    targets = {}
    for j in range(-7, 8):
        targets[j] = (
            [m.tube(sign, 0.05, j / 2, 0.25) for m in inst],
            [m.support(sign, j / 2, 0.25, 0.05) for m in ref],
            [m.support(sign, j / 2, 0.25, 0.05, larger=True) for m in ref],
        )
    result = {j: [] for j in targets}
    hist = {j: [] for j in targets}
    varmax = leakmax = 0.0
    guardmin = 1.0e10
    speedmin = 1.0e10
    unused = 0
    for i in (-1, 1):
        for k in range(720):
            angle = -179.75 + 0.5 * k
            x = [m.tube(i, 0.10, angle, 0.25) for m in inst]
            a = [m.support(i, angle, 0.25, 0.10) for m in ref]
            a_fast = [m.support(i, angle, 0.25, 0.10, larger=True) for m in ref]
            for j, (y, b, b_fast) in targets.items():
                d, parts, first = opponent(inst, x, y, PROTECT)
                hist[j].append([i, angle, first, parts[0][0], parts[1][0], d])
                weights = [dd / d if d else 0.0 for dd, meta in parts]
                upper = lower = var = 0.0
                high_fast = low_fast = 0.0
                for n, wt in enumerate(weights):
                    if wt == 0.0:
                        unused += 1
                        continue
                    filt, _, _ = parts[n][1]
                    variance, leak, hi, lo = ref[n].price(filt, a[n], b[n])
                    _, _, hi_fast, lo_fast = ref[n].price(filt, a_fast[n], b_fast[n])
                    high_fast += wt * hi_fast
                    low_fast += wt * lo_fast
                    leakmax = max(leakmax, leak)
                    varmax = max(varmax, abs(variance - 1))
                    upper += wt * hi
                    lower += wt * lo
                    var += wt**2 * variance
                if d:
                    require(abs(var - 1) < 1.0e-8, "variance")
                    gap = (lower - upper) / math.sqrt(var)
                    guardmin = min(guardmin, gap - d)
                    fast_gap = (low_fast - high_fast) / math.sqrt(var)
                    speedmin = min(speedmin, fast_gap - d)
                    require(fast_gap <= gap + 1e-7, "speed monotonicity")
                    gap = min(gap, fast_gap)
                else:
                    gap = 0.0
                # Retain the worse speed and reprice at the larger upper endpoint.
                result[j].append([i, angle, d, max(0.0, min(d, gap) - 0.001)])
            if k % 180 == 179:
                print("Verified angular sector", i, k, flush=True)
    print("Residual checks", varmax, leakmax, guardmin, speedmin, flush=True)
    require(varmax < 1.0e-8 and leakmax < 1.0e-8 and guardmin > -0.001, "sensitivity")
    rows = []
    for j, data in result.items():

        def bound(penalty):
            err = math.fsum(
                0.5 * math.erfc((v[-1] - Z - penalty) / math.sqrt(2.0)) for v in data
            )
            return dict(missed=err, power=0.90 * max(0.0, 1.0 - err))

        rows.append(
            dict(
                target=j / 2.0,
                sign=sign,
                lowest=min(data, key=lambda v: v[-1]),
                ordinary=bound(0.0),
                wider=bound(0.05),
                opponents=len(data),
                first=sha(pack(hist[j])),
                check=sha(pack(data)),
            )
        )
    return dict(
        sign=sign,
        threshold=Z,
        rows=rows,
        unused=unused,
        min_guard=guardmin,
        faster_speed=speedmin,
        var_error=varmax,
        leak=leakmax,
    )


def main():
    cases = evidence()
    for sign in (-1, 1):
        results = verify(sign)
        expected = cases["angular"][str(sign)]
        require(len(results["rows"]) == 15, "rotations")
        for r, p in zip(results["rows"], expected, strict=True):
            require(r["target"] == p[0] and r["opponents"] == 1440, "cell")
            for actual, reported in (
                (r["ordinary"]["power"], p[1]),
                (r["wider"]["power"], p[2]),
            ):
                require(abs(actual - reported) < 2.0e-5, "power")
        print(
            "Impact sign",
            sign,
            "minimum power",
            min(row["ordinary"]["power"] for row in results["rows"]),
        )
        print("Further margin", min(row["wider"]["power"] for row in results["rows"]))
    print("Checked 43,200 angular comparisons")


if __name__ == "__main__":
    main()
