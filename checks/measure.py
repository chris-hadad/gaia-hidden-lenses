"""Reduce public Gaia DR4 files to the table used in the note. Requires NumPy."""

import math
from pathlib import Path
from statistics import median

import numpy as np

from gaia import PAIRS, companion, epochs, require

# Published Level 2 time and duration in days, rounded. These define periods
# only. The epoch is BJD(TCB) minus 2455197.5. No lens solution enters the fit.
CLOCKS = {"0834": (1700.40519, 23.47656), "0996": (1704.83824, 28.45944)}
DAY = 86_400_000_000_000
COLUMNS = (
    "event day group phase separation prediction residual g_ratio af_ratio sm_ratio "
    "alarm blended agis_count"
).split()


def day(t, correction):
    d, ns = divmod(t, DAY)
    return d + (ns + correction) / DAY


def finite(*args):
    return all(x is not None and math.isfinite(x) for x in args)


def valid(row):
    a, p = row["transit_acq_flags"], row["transit_proc_flags"]
    return (
        a is not None
        and p is not None
        and 0 <= a < 16384
        and a & 8192
        and (a & 96) in (32, 64)
        and not p & 0x8000
        and 0 < (p & 112) <= 48
        and (p & 15) <= 5
    )


def axis(t, s, c, par):
    dt = (t - 2739.375) / 365.25
    return np.array([s, c, par, s * dt, c * dt])


def geometry(row, displacement):
    bc, p, q = (row[k] for k in ("obs_time_bary_corr", "parallax_factor_al", "parallax_factor_ac"))
    if not finite(bc, p, q):
        return None
    for j in sorted(range(1, 10), key=lambda j: (abs(j - 4), j)):
        ns, angle = row["obs_time_tcb"][j], row["scan_pos_angle"][j]
        if ns > 0 and finite(angle):
            t = day(ns, bc)
            psi = math.radians(angle)
            x = axis(t, math.sin(psi), math.cos(psi), p)
            return t, x @ displacement
    return None


def reduce_af(row):
    if not valid(row):
        return None
    data = []
    for j in range(1, 10):
        t, psi, y, e, f = (
            row[k][j]
            for k in (
                "obs_time_tcb",
                "scan_pos_angle",
                "centroid_pos_al",
                "centroid_pos_error_al",
                "ccd_proc_flags",
            )
        )
        if t <= 0 or not finite(psi, y, e) or e <= 0 or f & 0x42F:
            continue
        a = math.radians(psi)
        data.append([day(t, row["obs_time_bary_corr"]), math.sin(a), math.cos(a), y, e])
    if len(data) < 5:
        return None
    a = np.array(data)
    w = 1 / a[:, 4] ** 2
    t, s, c, y = np.average(a[:, :4], axis=0, weights=w)
    alarm = np.sum(w * (a[:, 3] - y) ** 2) > 5 * (len(data) - 1)
    return axis(t, s, c, row["parallax_factor_al"]), y, 1 / w.sum(), t, int(alarm)


def light(row):
    if not row or not valid(row) or not row["g_n_obs"] or not 0 < row["g_n_obs"] <= 9:
        return None
    t, f, e, mag = (row[k] for k in ("g_obs_time", "g_flux", "g_flux_error", "g_mag"))
    return f if finite(t, f, e, mag) and f > 0 and e > 0 else None


def charge(row):
    require(row["g_class"] == 3 and len(row["shape_af"]) == 12, "Expected class 3 images")
    sm = np.array(row["sm_samples"]).reshape(20, 3)
    sky = np.median(sm[np.r_[0:4, 16:20]], axis=0)
    wide = np.sum(sm[6:14] - sky)
    values = {}
    af = np.array(row["af19_samples"][6:]).reshape(8, 12)
    for k, strip in enumerate(af, 2):
        if (
            row["n_samp_al"][k]
            and not (row["gates"][k] & 15)
            and np.isfinite(strip).all()
            and 58 < row["sample_size_al"][k] < 60
            and -1 not in row["shape_af"][3:9]
        ):
            values[k] = np.sum(strip[3:9] - np.median(strip[[0, 1, -2, -1]]))
    return values, wide if np.isfinite(wide) else None


def group(times, gap):
    return np.cumsum(np.r_[0, np.diff(times) > gap])


def baseline(observations, far, *, parameters=False):
    good = [i for i, v in observations.items() if v is not None]
    x, y, v, t, _ = zip(*(observations[i] for i in good))
    t, x, y = np.array(t), np.array(x), np.array(y)
    use = np.array([i in far for i in good])
    require(use.sum() >= 10 and np.linalg.cond(x[use]) < 1e6, "Separated reference lost")
    cov = np.diag(np.asarray(v) + 0.04**2)
    for gap, sigma in ((0.35, 0.03), (60.0, 0.02)):
        g = group(t, gap)
        cov += sigma**2 * (g[:, None] == g)
    # Solve the five normal equations directly, independently of the
    # original analysis, which used a whitened singular-value fit.
    inv_x = np.linalg.solve(cov[np.ix_(use, use)], x[use])
    b = np.linalg.solve(inv_x.T @ x[use], inv_x.T @ y[use])
    if parameters:
        return b
    return dict(zip(good, y - x @ b))


def calendar(folder, key):
    shift, ratio = companion(folder, key)
    al = epochs(folder / f"{key}-al.xml", key, "al")
    g = epochs(folder / f"{key}-g.xml", key, "g")
    img = epochs(folder / f"image-{key}.xml", key, "image")
    stamps = sorted(set(al) | set(g))
    repeated = {
        tid
        for a, b in zip(stamps, stamps[1:])
        if ((b >> 17) - (a >> 17)) * 204800 <= 60 * 10**9
        for tid in (a, b)
    }
    times = {i: value for i, r in al.items() if (value := geometry(r, shift)) is not None}
    ordered = sorted(times, key=lambda i: (times[i][0], i))
    numbers = dict(zip(ordered, group([times[i][0] for i in ordered], 0.35)))
    use = [i for i in ordered if i not in repeated]
    t0, te = CLOCKS[key]
    phase = {}
    for i in use:
        z = abs((times[i][0] - t0) / te)
        phase[i] = "early" if z <= 2 else "late" if z > 3 else "between"
    far = {i for i in use if phase[i] == "late" and abs(times[i][1]) >= 300}
    normal = {i: reduce_af(al[i]) for i in use}
    return shift, ratio, al, g, img, times, repeated, numbers, use, phase, far, normal


def measure(folder, key, linked=None):
    _, ratio, al, g, img, times, repeated, numbers, use, phase, far, normal = calendar(folder, key)
    residual = baseline(normal, far)
    near = [i for i in use if phase[i] == "late" and abs(times[i][1]) <= 95]
    errors = []
    for number in sorted({numbers[i] for i in far if normal[i]}):
        trial = baseline(normal, {i for i in far if numbers[i] != number})
        require(all(times[i][1] * trial[i] > 0 for i in near), "Unstable signs in reference check")
        errors.append(median(abs(trial[i] - times[i][1] * ratio / (1 + ratio)) for i in near))
    print(
        f"#{key} omitting one of {len(errors)} separated groups: median error "
        f"{min(errors):.3f} to {max(errors):.3f} mas"
    )
    flux = {i: light(g.get(i)) for i in use}
    for i in use:
        if normal[i] and flux[i]:
            require(abs(g[i]["g_obs_time"] - normal[i][3]) * 86400 < 55.0, "Clock mismatch")
    f0 = median([flux[i] for i in far if flux[i]])
    if key == "0834":
        worst = max(
            (i for i in residual if phase[i] == "late" and 95 < abs(times[i][1]) < 300),
            key=lambda i: abs(residual[i]),
        )
        print(
            f"#{key} largest intermediate excursion, AF1–9 in mas:",
            [round(v, 2) if finite(v) else None for v in al[worst]["centroid_pos_al"][1:]],
        )
    images = {i: charge(img[i]) for i in use}
    sky = median([images[i][1] for i in far if images[i][1] is not None])
    ref = {j: median([images[i][0][j] for i in far if j in images[i][0]]) for j in range(2, 10)}
    require(len(far) >= 10 and min(*ref.values(), f0, sky) > 0, "No reference")
    print(
        f"#{key}: {len(al)} AL, {len(g)} G, {len(img)} images, {len(repeated)} duplicate keys, "
        f"{len(use)} geometry rows, {len(residual)} AL means"
    )
    for i in use:
        t, d = times[i]
        if linked is not None and abs(d) <= 95:
            require(
                (key, i) in linked and abs(linked[key, i] - t) < 2e-8,
                "Incorrect visit for the onboard comparison",
            )
        af, sm = images[i]
        vals = [x / ref[j] for j, x in af.items()]
        yield [
            key,
            t,
            numbers[i],
            phase[i],
            d,
            d * ratio / (1 + ratio),
            residual.get(i),
            flux[i] / f0 if flux[i] else None,
            median(vals) if len(vals) >= 4 else None,
            sm / sky if sm is not None else None,
            normal[i][4] if normal[i] else None,
            int(al[i]["blended"]),
            sum(v is True for v in al[i]["used_by_agis_al"][1:]),
        ]


def table(folder, linked=None):
    return [
        dict(zip(COLUMNS, row, strict=True)) for k in PAIRS for row in measure(Path(folder), k, linked)
    ]
