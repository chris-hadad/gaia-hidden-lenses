"""One decision per experiment. No observation-file interface."""

import math
from decimal import Decimal as D, localcontext
from functools import lru_cache

from scipy.stats import chi2, ncx2, f
from scipy.optimize import brentq

from common import require

SD = (0.93, 1 / 1.07)
PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164")


@lru_cache(maxsize=128)
def cutoff(r, alpha=0.05):
    require(type(r) is int and r > 0 and 0 < alpha < 1, "cutoff")
    return float(chi2.ppf(alpha, r))


def power(r, sd, energy=0.0, alpha=0.05):
    """energy is squared displacement in *reference*, not alternative, units."""
    require(sd > 0 and energy >= 0 and math.isfinite(sd + energy), "scale or miss")
    c = cutoff(r, alpha) / sd**2
    return float(ncx2.cdf(c, r, energy / sd**2) if energy else chi2.cdf(c, r))


def probability(r, x, noncentrality=0.0):
    """Independent noncentral lower tail via a decimal gamma and Poisson expansion."""
    require(
        type(r) is int
        and 0 < r <= 5000
        and 0 < x < 10000
        and 0 <= noncentrality <= 2000,
        "decimal range",
    )
    with localcontext() as ctx:
        ctx.prec = 68
        t = D(str(x)) / 2
        a = D(r) / 2
        # Gamma(a+1) for integer or half-integer a.
        m = (r + 1) // 2
        gamma = (
            D(math.factorial(r // 2))
            if r % 2 == 0
            else PI.sqrt() * math.factorial(2 * m) / (4**m * math.factorial(m))
        )
        step = (-t).exp() * t ** (r // 2) / gamma
        if r % 2:
            step *= t.sqrt()
        cdf = term = step
        for j in range(1, 20001):
            ratio = t / (a + j)
            term *= ratio
            cdf += term
            if ratio < D(".99") and term < D("1e-48"):
                break
        else:
            raise ValueError("gamma tail")
        mu = D(str(noncentrality)) / 2
        w = (-mu).exp()
        out = w * cdf
        for k in range(1, 10000):
            cdf -= step
            step *= t / (a + k)
            w *= mu / k
            out += w * cdf
            if mu < D(".98") * k and w < D("1e-48"):
                break
        else:
            raise ValueError("Poisson tail")
        require(D("-1e-39") <= out <= 1 + D("1e-39"), "gamma probability")
        return float(max(0, min(1, out)))


def check(r, sd, energy=0.0, alpha=0.05):
    q = cutoff(r, alpha)
    lo, hi = (probability(r, q + sgn * 1e-7) for sgn in (-1, 1))
    require(lo + 1e-12 < alpha < hi - 1e-12, "central quantile")
    v = power(r, sd, energy, alpha)
    independent = probability(r, q / sd**2, energy / sd**2)
    require(abs(independent - v) < 2e-10, "noncentral probability")
    return v


def boundary(r, sd):
    """Largest squared mean miss for 80% power, if it exists."""
    if power(r, sd) < 0.80:
        return None
    return float(brentq(lambda b: power(r, sd, b) - 0.80, 0.0, float(r)))


def critical_sd(r):
    sd = math.sqrt(cutoff(r) / cutoff(r, 0.8))
    require(abs(power(r, sd) - 0.8) < 1e-11, "critical scale")
    return sd


def needed(sd):
    require(0 < sd < 1, "decrease")
    lo, hi = 0, 1
    while power(hi, sd) < 0.8:
        lo, hi = hi, hi * 2
        require(hi <= 10000000, "upper count")
    while hi - lo > 1:
        k = (lo + hi) // 2
        if power(k, sd) < 0.8:
            lo = k
        else:
            hi = k
    return hi


def summary(r):
    out = dict(rank=r, cutoff=cutoff(r), critical_sd=critical_sd(r))
    for key, s in zip(("seven", "reciprocal"), SD, strict=True):
        bound = boundary(r, s)
        entry = dict(
            power=check(r, s),
            energy80=bound,
            monotone_lr_energy=r * s * s * (1 - s * s),
        )
        if bound is not None:
            require(
                bound < entry["monotone_lr_energy"]
                and abs(check(r, s, bound) - 0.8) < 2e-10,
                "least favorable sphere",
            )
        out[key] = entry
    return out


def price(s):
    d = needed(s)
    a, b = check(d - 1, s), check(d, s)
    require(a < 0.8 < b, "integer bracket")
    return dict(sd=s, rank=d, before=a, at=b)


def external(r, m, s):
    """Power and naive size for a scalar scale estimated on independent contrasts."""
    critical = f.ppf(0.05, r, m)
    return dict(
        count=m,
        critical=float(critical),
        size_with_known_scale_cut=float(f.cdf(cutoff(r) / r, r, m)),
        power=float(f.cdf(critical / s**2, r, m)),
    )


def required_reference(r, s):
    require(power(r, s) > 0.8, "inadequate even with known scale")
    low, high = 0, 1
    while external(r, high, s)["power"] < 0.8:
        low, high = high, high * 2
        require(high < 10_000_000, "scale study")
    while high - low > 1:
        q = (low + high) // 2
        if external(r, q, s)["power"] < 0.8:
            low = q
        else:
            high = q
    return [external(r, m, s) for m in (low, high)]


def reserve(r, s, untouched, variance=1.0, energy=0.0):
    """Independent unscaled coordinates with common variance possibly above one.

    The remaining r-k have scale s. The noncentrality is in the latter block only.
    """
    from scipy.integrate import quad

    require(0 < untouched < r and variance > 0 and s > 0 and energy >= 0, "reserve")
    c = cutoff(r)
    a = untouched

    def integrand(y):
        arg = (c - variance * y * y) / s**2
        val = ncx2.cdf(arg, r - a, energy / s**2) if energy else chi2.cdf(arg, r - a)
        return 2 * y * chi2.pdf(y * y, a) * val

    result, err = quad(
        integrand,
        0.0,
        math.sqrt(c / variance),
        points=[math.sqrt(a)] if a < c / variance else None,
        epsabs=1e-11,
        epsrel=1e-10,
        limit=250,
    )
    require(err < 5e-9, "two scales")
    return float(result)
