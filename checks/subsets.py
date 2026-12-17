"""Certify all nonempty subsets of 22 ideal candle knots by their outer indices."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import comb

from analytic import ONE, ZERO, D, X, F, integrate, target_integral, M0, require, qt
from bounds import Box

E = Box.exact


@lru_cache(maxsize=2400)
def level(x, y, u, pure):
    if pure:
        if not u:
            return 2 * (1 / E(x).sqrt() - 1 / E(y).sqrt()) / E(M0).sqrt()
        return Box.around(integrate(lambda t: 1 / (M0 * t**3 + u).sqrt(), x, y))
    return Box.around(F(x, y, M0, u))


def target(x, y):
    return Box.around(target_integral(x, y))


def threshold(x, y, pure, value):
    # Solve F(y,u)/T(y) = F(x,u)/T(x). A strict sign change brackets the unique root.
    a, b = target(ONE, x), target(ONE, y)
    lo, hi = D(value) - D("1e-9"), D(value) + D("1e-9")
    require(0 < lo < hi < 4, "bracket")
    L, R = level(ONE, x, lo, pure) / a, level(ONE, x, hi, pure) / a
    require(
        (level(ONE, y, lo, pure) / b - L).hi < 0
        and (level(ONE, y, hi, pure) / b - R).lo > 0,
        "threshold signs",
    )
    return Box(R.lo, L.hi)


def verify(z, roots, excluded=None):
    require(
        len(z) == 22
        and z[0] == D(".05")
        and z[1] == D(".1")
        and all(p < q for p, q in zip(z, z[1:]))
        and z[-1] < D("2.33"),
        "positions",
    )
    x = [ONE] + [ONE + t for t in z]
    pairs = list(combinations(range(1, len(x)), 2))
    require(len(roots) == len(pairs) == 231, "pair roster")
    limits = {}
    need = {}
    for (i, j), row in zip(pairs, roots, strict=True):
        require(row[:2] == [i, j] and len(row) == 4, "threshold identity")
        need[i, j] = tuple(
            threshold(x[i], x[j], mode, r) for mode, r in zip([False, True], row[2:])
        )
        T = target(x[i], x[j])
        limits[i, j] = (
            level(x[i], x[j], ZERO, False) / T,
            level(x[i], x[j], ZERO, True) / T,
            (1 / E(x[i]) - 1 / E(x[j])) / (E(M0).sqrt() * T),
        )
        require(limits[i, j][0].lo > 1, "room for falling profile")
    yes = Counter({1: len(z), 2: len(pairs)})
    no = Counter()
    trip = []
    bad = set()
    cases = 0
    good_gap, bad_gap = ONE, ONE
    best = []
    examples = []
    pure_scale = {j: (E(4) * x[j] / 3).sqrt() for j in range(1, len(x))}
    for i, j in pairs:
        event, zero = need[i, j]
        for b, c in pairs:
            if b < j:
                continue
            cases += 1
            real, pm, pr = limits[b, c]
            # For exclusion allow arbitrary nonnegative cubic and quartic coefficients.
            cap = max(pm.hi, (pure_scale[j] * pr).hi)
            gap = (real - event).lo
            miss = (zero - E(cap)).lo
            require((gap > 0) != (miss > 0), "ambiguous outer pattern")
            if gap > 0:
                good_gap = min(good_gap, gap)
            else:
                bad_gap = min(bad_gap, miss)
            record = yes if gap > 0 else no
            if j == b:
                record[3] += 1
                if gap <= 0:
                    bad.add((i, j, c))
                    trip.append([i, j, c])
                    examples.append(
                        dict(
                            indices=[i, j, c],
                            minimum_at_m30=event.show(10),
                            max_at_m30=real.show(10),
                            pure_threshold=zero.show(10),
                            relaxed_cap=E(cap).show(10)[1],
                        )
                    )
            else:
                if gap <= 0:
                    bad.add((i, j, b, c))
                for n in range(b - j):
                    record[4 + n] += comb(b - j - 1, n)
                if gap > 0:
                    indices = [i, *range(j, b + 1), c]
                    if not best or len(indices) > len(best[0]):
                        best = [indices]
                    elif len(indices) == len(best[0]):
                        best.append(indices)
    require(
        cases == 8855 and all(yes[n] + no[n] == comb(22, n) for n in range(1, 23)),
        "census",
    )
    minimal = [
        seq
        for seq in bad
        if len(seq) == 4 and not any(t in bad for t in combinations(seq, 3))
    ]
    # All subsets have the s = 1.12 increasing copy. Two radial measurements exclude that sign.
    u, v = X[1:3]
    fall = Box.around(qt(u)) - Box.around(qt(v)) - D(".02") * (v**3 - u**3)
    require(fall.lo > 0, "rising exclusion")
    if excluded is not None:
        excluded.update(bad)
    return dict(
        matched=sum(yes.values()),
        excluded=sum(no.values()),
        cases=cases,
        census=[[n, yes[n], no[n]] for n in range(1, 23)],
        triples=trip,
        minimal_fours=len(minimal),
        example_four=list(min(minimal)),
        largest_matches=best,
        minimum_pass_slack=E(good_gap).show(10)[0],
        minimum_refusal_slack=E(bad_gap).show(10)[0],
        signs=examples,
        radial_drop=fall.show(12),
    )


def simple(z):
    """A short proof for the two mismatching triples without any numerical root solving."""
    A = ONE + z[0]
    C = ONE + z[-1]
    out = []
    for j, w, c in [(1, ".4506", ".5526"), (2, ".43764", ".56638")]:
        B = ONE + z[j]
        T = target(B, C)
        d = E(4) * B / 3
        cap = (2 * (1 / E(B).sqrt() - 1 / E(C).sqrt()) / T).square()
        gamma = (d.sqrt() * (1 / E(B) - 1 / E(C)) / T).square()
        require(gamma.hi < cap.lo and cap.hi < D(w), "last interval")

        def slack(a, b):
            return Box.around(
                integrate(lambda t: 1 / (D(w) * t**3 + D(c)).sqrt(), a, b)
            ) - target(a, b)

        first, second = slack(ONE, A), slack(A, B)
        require(first.hi < 0 < second.lo, "necessary increase")
        out.append(
            dict(
                B=str(B),
                matter_cap=cap.show(12),
                radiation_cap=gamma.show(12),
                w=w,
                c=c,
                first=first.show(12),
                second=second.show(12),
            )
        )
    return out
