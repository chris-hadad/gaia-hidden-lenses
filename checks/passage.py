"""An optimal three-point design and indistinguishable light mixtures on a straight track.

No archive files, fitted stars, third-party modules or network calls.
"""

from dataclasses import dataclass
from math import ceil, hypot, isclose, sqrt
from statistics import NormalDist

MILLION = 1_000_000
A = 8.144 * 0.5 * 100
LEFT, RIGHT = 500.0, 1500.0


def image(x, a=A):
    """Brighter-image distance from the foreground, in mas."""
    return (x + hypot(x, 2 * sqrt(a))) / 2


@dataclass(frozen=True)
class Design:
    left: float
    right: float
    a: float
    ordered: bool
    threshold: float
    u: float
    middle: float
    delta: float
    weights: tuple

    def curves(self, x):
        """Return the two true separations and their respective retention factors."""
        if not self.left <= x <= self.right:
            raise ValueError("Outside the design interval")
        s = image(x, self.a)
        w = (x - self.left) / (self.right - self.left)
        chord = (1 - w) * image(self.left, self.a) + w * image(self.right, self.a)
        u, d = self.u, self.delta
        if self.ordered:
            t = chord - d * ((1 - w) / u + w)
            g = min(1.0, (u * t + d) / s) if x <= self.middle else 1.0
            v = u if x <= self.middle else max(u, (s - d) / t)
        else:
            t = u * chord - d
            g, v = max(u, min(1.0, t / s)), max(u, min(1.0, s / t))
        return s, t, g, v


def best(p, ordered=True, left=LEFT, right=RIGHT, a=A):
    """p is a fraction of measured light. The weights are fractions of precision."""
    if not (0 < left < right and 0 < a < left * left / 10 and 0 <= p < 1):
        raise ValueError("Expected positive increasing distances, weak deflection and a valid cap")
    first, last = image(left, a), image(right, a)
    width = right - left
    slope = 1 / (1 + a / (first * last))
    ratio = 1 + a * slope * (1 / first - 1 / last) ** 2 / 4
    threshold = 1 - (1 / ratio if ordered else 1 / sqrt(ratio))
    u = 1 - min(p, threshold)
    k = u if ordered else u * u

    def gap(w):
        x = left + width * w
        s = image(x, a)
        numerator = k * ((1 - w) * first + w * last) - s
        denom = (2 - (1 - u) * w) if ordered else 1 + u
        change = width * (k * slope - s**2 / (s**2 + a))
        slope_sign = change * denom + ((1 - u) * numerator if ordered else 0)
        return numerator / denom, slope_sign

    # The derivative numerator strictly decreases. At equality the harmonic
    # mean in image coordinates gives the decisive position directly.
    if p >= threshold:
        y = 2 / (1 / first + 1 / last)
        x = y - a / y
        w = (x - left) / width
        delta = 0.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(64):
            w = (lo + hi) / 2
            if gap(w)[1] > 0:
                lo = w
            else:
                hi = w
        x = left + w * width
        delta = max(0.0, gap(w)[0])
    raw = (1 - w, 1.0, w * u) if ordered else (1 - w, 1 / u, w)
    weights = tuple(v / sum(raw) for v in raw)
    model = Design(left, right, a, ordered, threshold, u, x, delta, weights)
    for j in (left, right):
        if model.curves(j)[1] <= 0:
            raise ValueError("The matching line must remain positive")
    return model


def test_price(d, sigma, size=0.04 / 4842, power=0.80):
    """Smallest whole total sufficient precision at the continuous design optimum."""
    if not (sigma > 0 and 0 < size < power < 1):
        raise ValueError("Invalid comparison")
    required = NormalDist().inv_cdf(1 - size) + NormalDist().inv_cdf(power)
    return ceil((required * sigma / d) ** 2) if d > 0 else None


def verify(model, n=400):
    """Test the constructive upper price, the opposing contrast and the weights."""
    t0 = model.curves(model.left)[1]
    t1 = model.curves(model.right)[1]
    if not 0 < t0 < t1:
        raise ValueError("The rival path is not increasing")
    g0 = v0 = model.u
    for j in range(n + 1):
        w = j / n
        x = model.left + (model.right - model.left) * w
        s, t, g, v = model.curves(x)
        if not (min(g, v) >= model.u - 2e-13 and max(g, v) <= 1 + 2e-13):
            raise ValueError("Outside the light allowance")
        if model.ordered and (g + 2e-13 < g0 or v + 2e-13 < v0):
            raise ValueError("Retention decreased")
        if abs(g * s - v * t) > model.delta + 2e-10:
            raise ValueError("Uniform gap exceeded")
        if abs(t - ((1 - w) * t0 + w * t1)) > 2e-10:
            raise ValueError("The rival left its line")
        g0, v0 = g, v
    signal = null = 0.0
    for j, x in enumerate([model.left, model.middle, model.right]):
        s, t, g, v = model.curves(x)
        weight = model.weights[j] * (-1 if j == 1 else 1)
        signal += weight * g * s
        null += weight * v * t
        if abs(g * s - v * t - (model.delta if j != 1 else -model.delta)) > 2e-10:
            raise ValueError("Missing contact")
    if abs(signal - model.delta) > 2e-10 or abs(null) > 2e-10:
        raise ValueError("Contrast and closest paths disagree")


def audit():
    y0, y1 = image(LEFT), image(RIGHT)
    for ordered, target in [(False, 90.0040894), (True, 180.0000781)]:
        label = "Ordered" if ordered else "Free"
        model = best(0.001, ordered)
        if not isclose(model.threshold * MILLION, target, abs_tol=1e-6):
            raise ValueError("Full-interval threshold")
        verify(model)
        mid = (y0 + y1) / (2 * image((LEFT + RIGHT) / 2))
        midpoint = 1 - (1 / mid if ordered else 1 / sqrt(mid))
        print(
            f"{label} contamination, fixed middle {midpoint * MILLION:.4f} ppm, "
            f"entire interval {model.threshold * MILLION:.4f} ppm"
        )
        for cap in [0, 50, 100, 150, 200]:
            trial = best(cap / MILLION, ordered)
            verify(trial)
            print(
                f"  {cap:3d} ppm   middle {trial.middle:8.3f} mas   "
                f"gap {trial.delta:.6f} mas   "
                f"precision units at 0.08 mas  {test_price(trial.delta, 0.08) or 'no separation'}"
            )
    print("Verified three-point contrasts and full-interval copies.")


if __name__ == "__main__":
    audit()
