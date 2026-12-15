"""An exposed-data stress test for a shift of one star, conditional on delivery."""

import csv
import hashlib
import math
from pathlib import Path
from statistics import median

from gaia import PAIRS, require

TABLE = Path(__file__).resolve().parents[1] / "data/component.csv"
DIGEST = "d495a20f7c08eeb2d61b1382b92ceb6286bdba8e166897052cc892bdc100cbc5"
FIELDS = (
    "event",
    "day",
    "detectors",
    "original_mas",
    "bright_only_mas",
    "minus_mas",
    "plus_mas",
    "transmission",
    "other_bright_only_mas",
    "other_minus_mas",
    "other_plus_mas",
    "other_transmission",
)
MAG = 3 / math.sqrt(5)
SHIFT = 4 / 3


def read_component(visits, path=TABLE):
    require(
        hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST,
        "Changed component test",
    )
    with path.open(encoding="ascii", newline="") as f:
        table = csv.DictReader(f)
        require(tuple(table.fieldnames) == FIELDS, "Component columns")
        rows = list(table)
    planned = [v for v in visits if v["phase"] == "late" and abs(v["separation"]) <= 95]
    for row, ref in zip(rows, planned, strict=True):
        for k in FIELDS[1:]:
            row[k] = float(row[k])
        require(
            row["event"] == ref["event"]
            and abs(row["day"] - ref["day"]) < 2.0e-8
            and 4 <= row["detectors"] <= 8
            and all(math.isfinite(x) for x in list(row.values())[1:]),
            "Wrong visit",
        )
        for prefix in ("", "other_"):
            response = (row[prefix + "plus_mas"] - row[prefix + "minus_mas"]) / (
                2 * SHIFT
            )
            require(
                abs(response - row[prefix + "transmission"]) < 2e-7, "Response mismatch"
            )
    for key in PAIRS:
        selected = [r for r in rows if r["event"] == key]
        for label, prefix in (("same", ""), ("other", "other_")):
            trial = [r[prefix + "transmission"] for r in selected]
            null = [abs(r[prefix + "bright_only_mas"]) for r in selected]
            print(
                f"#{key}, {label} profile, n={len(null)}, median transmission {median(trial):.3f}, "
                f"median absolute brightening-only estimate {median(null):.3f} mas"
            )
    return rows


def profile_input(r, a, j):
    """Stricter strip mask. The coordinate audit uses it for a sensitivity check."""
    if (
        r["n_samp_al"][j] != 12
        or r["gates"][j]
        or r["aocs_update"][j]
        or r["ccd_acq_flags"][j] & 255 != 64
        or r["ccd_proc_flags"][j] & 0x5C0
        or set(r["shape_af"]) != {11}
        or r["sample_size_ac"][j]
        or r["shear_term_al"][j]
    ):
        return None
    pitch, rate, vz = r["sample_size_al"][j], a["ac_rate"], r["shear_term_ac"][j]
    w0, z0 = r["sample_pos_al"][j], r["sample_pos_ac"][j]
    angle = r["scan_pos_angle"][j]
    data = r["af19_samples"][6 + 12 * (j - 2) : 6 + 12 * (j - 1)]
    if not (
        abs(pitch - 58.9) < 0.1
        and abs(w0) < 2000
        and abs(z0) < 2500
        and abs(vz) < 1
        and math.isfinite(angle)
        and abs(rate) < 2
        and len(data) == 12
        and all(math.isfinite(x) for x in data)
    ):
        return None
    return pitch, rate, vz, w0, z0, angle, data


def sample_grid(r, a, j, t, beta, delta):
    import numpy as np
    from scipy.special import ndtr

    raw = profile_input(r, a, j)
    if raw is None:
        return None
    pitch, rate, vz, w0, z0, angle, values = raw
    data = np.asarray(values)
    s, c = math.sin(math.radians(angle)), math.cos(math.radians(angle))
    dt = (t - 2739.375) / 365.25

    def pos(v):
        e, n, p, ve, vn = v
        return (
            (e + ve * dt) * s + (n + vn * dt) * c + p * r["parallax_factor_al"],
            (n + vn * dt) * s - (e + ve * dt) * c + p * r["parallax_factor_ac"],
        )

    x, z = pos(beta)
    d, h = pos(delta)
    u, weight = np.polynomial.legendre.leggauss(8)
    i = np.arange(12)[:, None] + u / 2
    w = w0 + pitch * i - x
    transverse = z0 + vz * i - z
    half = abs(rate) * 4.4226 * 176.8 / (2 * 120)

    def cdf(y):
        def primitive(v):
            return v * ndtr(v) + np.exp(-v * v / 2) / math.sqrt(2 * math.pi)

        return (
            ndtr(y)
            if half < 1.0e-5
            else (primitive(y + half) - primitive(y - half)) / (2 * half)
        )

    def exposure(offset):
        v = transverse - offset
        p = 1.0 - cdf((-6 * 176.8 - v) / 120.0) - cdf((-6 * 176.8 + v) / 120.0)
        return np.clip(p, 0, 1) * weight * pitch / 2

    return dict(
        j=j,
        w=w,
        d=d,
        a=exposure(0.0),
        b=exposure(h),
        charge=data,
        reference=a["centroid_pos_al"][j] - x,
    )


def grid_data(directory, key):
    from measure import calendar, baseline

    delta, q, al, _, img, times, _, group, use, phase, far, normal = calendar(
        directory, key
    )
    beta = baseline(normal, far, parameters=True)
    near = [t for t in use if phase[t] == "late" and abs(times[t][1]) <= 95]
    require(
        not {group[t] for t in far}.intersection(group[t] for t in near),
        "Shared reference group",
    )

    def strips(t):
        return [
            v
            for j in range(2, 10)
            if (v := sample_grid(img[t], al[t], j, times[t][0], beta, delta))
            is not None
        ]

    training = []
    for t in use:
        if t in far:
            v = strips(t)
            if len(v) >= 4:
                training.extend(v)
    return q, training, [(times[t][0], strips(t)) for t in near]


def basis(w, exposure, centres):
    import numpy as np

    return (
        np.exp(-0.5 * ((w[..., None] - centres) / 25) ** 2) * exposure[..., None]
    ).sum(axis=-2) / (25 * math.sqrt(2 * math.pi))


def learn(rows, ratio, centres):
    import numpy as np
    from scipy.optimize import nnls

    profiles = {}
    for j in range(2, 10):
        strips = [r for r in rows if r["j"] == j]
        require(len(strips) >= 8, "Too few reference strips")
        y = np.array([s["charge"] for s in strips])
        p = np.array(
            [
                basis(s["w"] - s["reference"], s["a"], centres)
                + ratio * basis(s["w"] - s["d"] - s["reference"], s["b"], centres)
                for s in strips
            ]
        )
        noise = np.sqrt(np.maximum(y, 0.0) + 25.0)
        wt = 1.0 / noise**2
        flux = np.ones(len(y))
        for _ in range(6):
            v = wt / wt.sum(axis=1, keepdims=True)
            target = y - (v * y).sum(axis=1, keepdims=True)
            image = p - (v[..., None] * p).sum(axis=1, keepdims=True)
            design = image * (np.sqrt(wt) * flux[:, None])[..., None]
            coef, _ = nnls(
                design.reshape(-1, len(centres)), (np.sqrt(wt) * target).ravel()
            )
            shape = image @ coef
            flux = np.clip(
                (wt * target * shape).sum(axis=1) / (wt * shape**2).sum(axis=1),
                0.4,
                1.8,
            )
            z = (target - flux[:, None] * shape) / noise
            wt = np.minimum(1.0, 2.5 / np.maximum(0.01, abs(z))) / noise**2
        require(np.all(np.isfinite(coef)) and coef.sum() > 0, "Reference profile")
        profiles[j] = (coef / coef.sum(), coef.sum() * np.median(flux))
    return profiles


def visit(samples, ratio, trained, other, centres):
    import numpy as np
    from scipy.optimize import least_squares

    require(len(samples) >= 4, "Missing close visit")
    w = np.array([t["w"] for t in samples])
    delta = np.array([t["d"] for t in samples])[:, None, None]
    y = np.array([t["charge"] for t in samples])
    light = np.array([trained[t["j"]][1] for t in samples])[:, None]

    def star(x, width=1.0, companion=False, profile=None):
        coeff = np.array([(profile or trained)[t["j"]][0] for t in samples])
        mu = (coeff @ centres)[:, None, None]
        v = w - delta if companion else w - x
        u = (v - mu) / width + mu
        exposure = np.array([t["b" if companion else "a"] for t in samples])
        return np.sum(basis(u, exposure, centres) * coeff[:, None, :], axis=2) / width

    def estimate(data, q):
        sd = np.sqrt(np.maximum(data, 0.0) + 25.0)
        wt = 1.0 / sd**2
        wt /= wt.sum(axis=1, keepdims=True)

        def centre(v):
            return (v - (wt * v).sum(axis=1, keepdims=True)) / sd

        target = centre(data)

        def residual(params):
            loc, logscale = params
            width = np.exp(logscale)
            model = centre(star(loc, width) + q * star(0.0, width, True))
            amplitude = np.maximum(
                0.0, (model * target).sum(axis=1) / (model * model).sum(axis=1)
            )
            return (target - amplitude[:, None] * model).ravel()

        guess = np.median(w.mean(axis=2)[np.arange(len(data)), data.argmax(axis=1)])
        opts = [
            least_squares(
                residual,
                [start, 0.0],
                jac="3-point",
                bounds=([-165.0, -0.85], [165.0, 0.85]),
                max_nfev=80,
                x_scale="jac",
            )
            for start in (0.0, np.clip(guess, -150.0, 150.0))
        ]
        sol = min(opts, key=lambda v: v.cost)
        require(
            sol.success and not sol.active_mask.any() and np.linalg.cond(sol.jac) < 1e8,
            "Unstable strip fit",
        )
        return sol.x[0]

    def inject(profile):
        base = y - light * star(0.0, profile=profile)

        def fit(sense):
            # Separate gravitational images before integration.
            def image(sign):
                at = 2 * sense * (sign * math.sqrt(5) - 1)
                return 0.5 * (MAG + sign) * star(at, profile=profile)

            return estimate(base + light * (image(1) + image(-1)), ratio / MAG)

        null, neg, pos = map(fit, (0, -1, 1))
        return null, neg, pos, (pos - neg) / (2 * SHIFT)

    return len(samples), estimate(y, ratio), *inject(trained), *inject(other)


def reconstruct(directory):
    import numpy as np

    centres = np.arange(-240.0, 241.0, 30.0)
    series = {key: grid_data(directory, key) for key in PAIRS}
    templates = {key: learn(rows, q, centres) for key, (q, rows, _) in series.items()}
    for key, (q, rows, near) in series.items():
        (other,) = set(PAIRS) - {key}
        for t, ccds in near:
            yield (key, t, *visit(ccds, q, templates[key], templates[other], centres))


def check_raw(directory, rows):
    for i, (actual, expected) in enumerate(
        zip(reconstruct(directory), rows, strict=True), 1
    ):
        for k, x in zip(FIELDS, actual, strict=True):
            y = expected[k]
            tol = 2.0e-8 if k == "day" else 0.0 if k == "detectors" else 0.0002
            require(
                x == y if k == "event" else abs(x - y) <= tol,
                f"Profile mismatch at {i}, {k}",
            )
    print("All eleven measured-window component tests reproduced.")
