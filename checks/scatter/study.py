"""Artificial draws and sensitivity calculations on the documented rank."""

import math

import numpy as np
from scipy.stats import ncx2, beta
from scipy.special import ndtri

from common import require
import loss
import tails
import selection
import independent


def synthetic_trials(n, draws=32768):
    """Paired artificial normals and truncated normals, generated in 64-row batches."""
    rng = np.random.Generator(np.random.PCG64(7977315))
    threshold = tails.cutoff(n)
    count = np.zeros(4, dtype=np.int64)
    s = 0.93
    b = tails.boundary(n, s)
    require(b is not None and draws % 64 == 0, "simulation design")
    for _ in range(draws // 64):
        z = rng.uniform(size=(64, n))
        base = ndtri(z)
        norm = np.einsum("ij,ij->i", base, base)
        cost = norm * s * s + 2 * s * math.sqrt(b) * base[:, 0] + b
        cut = ndtri(0.005 + 0.99 * z)
        shrunk = np.einsum("ij,ij->i", cut, cut)
        count += np.array(
            [np.sum(x <= threshold) for x in (norm, s * s * norm, cost, shrunk)]
        )
    reference = np.array(
        [0.05, tails.power(n, s), 0.80, selection.naive(n, threshold, 0.99)["size"]]
    )
    require(np.max(abs(count / draws - reference)) < 0.015, "synthetic comparison")
    return dict(
        draws=draws, seed=7977315, success=count.tolist(), theory=reference.tolist()
    )


def robustness(n, energy):
    aa = 0.93
    large = math.sqrt((1 - 0.9 * aa**2) / 0.1)
    out = dict(
        same_covariance_mixture=0.9 * tails.power(n, aa) + 0.1 * tails.power(n, large),
        occasional_sd=large,
        upper_shift=float(ncx2.sf(tails.cutoff(n, 0.95), n, 500.0)),
        selected=[],
        power_crossing=[],
        calibration=[],
        fixed=[],
        ceiling=[],
    )
    for s in tails.SD:
        for monotone in (False, True):
            _, aff = selection.affinity(s)
            cases = dict(
                sd=s,
                monotone=monotone,
                overlap=s if monotone else aff,
                cutpoints=[],
                resolution=[],
            )
            for keep in (0.98, 0.99, 1 - 22 / 2996, 1 - 112 / 2996, 0.999):
                row = selection.best(n, s, keep, monotone=monotone)
                if not row["overlap"]:
                    row["check"] = independent.interval(n, s, row)
                    row["shift"] = selection.shifted(n, s, row, energy)
                cases["cutpoints"].append(row)
            endpoints = selection.crossover(n, s, monotone)
            # Bracket the transition a second way, rounding out in units of .0001.
            low = math.floor(endpoints[0]["retention"] * 10000 - 1) / 10000
            high = math.ceil(endpoints[1]["retention"] * 10000 + 1) / 10000
            for p in (low, high):
                record = selection.best(n, s, p, 64, monotone)
                record["second"] = independent.interval(n, s, record, 64)
                require(
                    record["second"][1] < 0.8
                    if p == low
                    else record["second"][0] > 0.8,
                    "independent crossover",
                )
                cases["resolution"].append(record)
            out["selected"].append(cases)
            out["power_crossing"].append(endpoints)
        out["calibration"].append(
            dict(
                sd=s,
                reference=tails.required_reference(n, s),
                fitted=[
                    tails.external(n, m, s) for m in (25, 100, 500, 1000, 2500, 10000)
                ],
            )
        )
        out["fixed"].append(loss.scan(n, s, energy))
        out["ceiling"].append([loss.capacity(n, s, t) for t in (0.0, energy)])
    out["hard_trim"] = []
    for p in (0.98, 0.99, 1 - 22 / 2996, 1 - 112 / 2996, selection.central(4), 0.999):
        val = selection.naive(n, tails.cutoff(n), p)
        require(
            abs(val["size"] - selection.naive(n, tails.cutoff(n), p, 4)["size"]) < 1e-8,
            "trimmed calculation",
        )
        out["hard_trim"].append(dict(keep=float(p), **val))
    return out


def baseline(m, n, energy):
    c = tails.cutoff(n)
    radius = math.sqrt(m * 1136) * 0.000005
    sizes = []
    for s in tails.SD:
        risk = loss.probability_at(n, s, energy, (math.sqrt(c) - 2 * radius) ** 2)
        require(
            abs(
                risk
                - tails.probability(
                    n, (math.sqrt(c) - 2 * radius) ** 2 / s**2, energy / s**2
                )
            )
            < 2e-9,
            "quantized power",
        )
        sizes.append(
            dict(
                sd=s,
                exact=tails.check(n, s, energy),
                rounded=risk,
                bonferroni=[tails.power(n, s, energy, 0.05 / j) for j in (2, 3, 10)],
            )
        )
    return dict(
        rows=m,
        rank=n,
        energy=energy,
        critical=c,
        rounding=radius,
        rounded_critical=(math.sqrt(c) - radius) ** 2,
        normalized_by_full_norm=float(beta.cdf(c / m, n / 2, (m - n) / 2)),
        fitted_same_space=0.0,
        powers=sizes,
    )
