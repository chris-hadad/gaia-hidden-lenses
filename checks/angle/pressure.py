"""Direct tests of reference units, marginal and conditional noise and prediction stability."""

import numpy as np
from scipy.optimize import brentq

from common import require
from early import L, BEND, STAR, DRAG, UNIT, TARGET_B
from horizons import piece, sound, rulers
from profiles import DENSITY
from likelihood import certified, objective, GRAM_PAD, PROB_PAD
from prediction import previous


def coordinate_check(sky):
    C = sky.full
    V = sky.V
    a = sky.a
    d = sky.variance
    G = np.linalg.inv(C)
    marginal = np.linalg.inv(V)
    require(
        np.max(abs(a - C[2, :2] @ marginal)) < 1e-12 and abs(d * G[2, 2] - 1) < 1e-12,
        "regression",
    )
    # Schur removal in precision is a marginal. The plain submatrix conditions.
    alt = G[:2, :2] - np.outer(G[:2, 2], G[2, :2]) / G[2, 2]
    require(np.max(abs(alt - marginal)) < 1e-6, "marginal check")
    u = np.diag([1 / 0.49, 1.0, 0.01])
    transformed = u @ C @ u
    require(np.max(abs(transformed[:2, :2] - DENSITY)) < 1e-19, "old density law")
    z = np.sqrt(C.diagonal())
    corr = C / np.outer(z, z)
    r = previous()["shared-release"]["pair"]["up"]
    x = np.array([0.49 * (r["m"] - 0.30), r["b"] - TARGET_B])
    f = np.r_[x, a @ x]
    raw = f @ G @ f
    new = u @ f
    same = new @ np.linalg.solve(transformed, new)
    true = x @ marginal @ x
    independent = true + (a @ x) ** 2 / C[2, 2]
    conditional = x @ G[:2, :2] @ x
    wrong = new @ G @ new
    require(
        np.max(abs(np.array([raw, same]) - true)) < 1e-12
        and min(abs(np.array([independent, conditional, wrong]) - true)) > 0.02,
        "wrong law",
    )
    # Check the signs of the correlations independently of a successful factorization.
    require(corr[0, 1] < 0 and corr[0, 2] < 0 and corr[1, 2] > 0, "correlation signs")
    fault = C.copy()
    fault[0, 2] *= -1
    fault[2, 0] *= -1
    sign = f @ np.linalg.solve(fault, f)
    require(
        np.min(np.linalg.eigvalsh(fault)) > 0 and abs(sign - true) > 0.02, "wrong sign"
    )
    return dict(
        order=["bc", "b", "100theta"],
        sd=z.tolist(),
        correlation=corr.tolist(),
        covariance=C.tolist(),
        matter_sd=np.sqrt(DENSITY[0, 0]),
        eigenvalues=np.linalg.eigvalsh(C).tolist(),
        condition=np.linalg.cond(C),
        standardized_condition=np.linalg.cond(corr),
        regression=a.tolist(),
        conditional_sd=sky.sigma,
        explained_variance=1 - d / C[2, 2],
        marginal=V.tolist(),
        old_control=DENSITY.tolist(),
        example=dict(
            marginal=true,
            full=raw,
            rescaled=same,
            wrong_conditional=conditional,
            wrong_independent=independent,
            wrong_units=wrong,
            wrong_sign=sign,
        ),
    )


def horizon_check(sky):
    out = {}
    for law in ("scaled", "integrated"):
        t = sky.target(law)
        z = t.report()
        rd, rs, g, h = rulers(law, 0.30, TARGET_B, None)
        s = sky.sigma
        z.update(
            ratio=rd / rs,
            log_slopes_drag=(g[:2] * [0.30, TARGET_B] / rd).tolist(),
            log_slopes_photon=(h[:2] * [0.30, TARGET_B] / rs).tolist(),
            wrong_horizon_SD=t.t * (rd / rs - 1) / s,
            wrong_angle_units_SD=(0.01 - 1) * t.t / s,
            wrong_physical_distance_factor=STAR,
            half_unit_fraction=s / (2 * t.t),
        )
        out[law] = z
    out["truncation"] = []
    # Neither dropping the last part of D_M nor truncating either sound integral is innocuous.
    t = sky.target("integrated")
    for cut in (11.0, 31.0, 101.0, 501.0, 1061.0):
        v = piece(L, cut, 0.30, None)
        wrong = 100 * t.rs / UNIT / (v + t.prefix)
        out["truncation"].append(
            dict(
                x=cut,
                missing_Mpc=UNIT * (t.tail - v),
                angular_sd=(wrong - t.t) / sky.sigma,
            )
        )
    out["horizon_tail"] = []
    for stop in (1.0e4, 1.0e5, 1.0e6, 1.0e7):
        drag, photon = (
            sound(0.3, TARGET_B, None, epoch, stop)[0] for epoch in (DRAG, STAR)
        )
        out["horizon_tail"].append(
            dict(
                x=stop,
                drag_short_Mpc=t.rd - drag,
                photon_short_Mpc=t.rs - photon,
                angular_sd=t.t * (photon / t.rs - 1) / sky.sigma,
            )
        )
    out["epoch"] = []
    for change in (-1.0, 1.0):
        rs = sound(0.3, TARGET_B, None, STAR + change)[0]
        b = sky.prefix + piece(L, STAR + change, 0.3, None)
        out["epoch"].append(
            dict(
                delta_x=change,
                angular_sd=(100 * rs / UNIT / b - t.t) / sky.sigma,
                drag_change_Mpc=sound(0.3, TARGET_B, None, DRAG + change)[0] - t.rd,
            )
        )
    return out


def matching_old(sky, row, law):
    # The outer-interval extrema for fixed densities at the unmodified late curves.
    result = {}
    center = sky.target(law)
    for sign in ("up", "down"):
        r = row["pair"][sign]
        m, b, p = r["m"], r["b"], r["levels"][-1]
        st = sky.forward(dict(r, v=p, e=p), law)[0]
        aim = center.t + st.new
        # Bounds for all profiles, including in the integrated law.
        # r_* and the distance may be dependent. The extremal endpoint combinations
        # below only claim one-sided bounds when they need not be attained together.
        low = rulers(law, m, b, 2.0)[1]
        high = rulers(law, m, b, 0.0)[1]
        maxD = st.prefix + piece(L, STAR, m, 0.0)
        minD = st.prefix + piece(BEND, STAR, m, 2.0)
        local = [100 * low / UNIT / maxD, 100 * high / UNIT / minD]
        lo, hi = (p, 2.0) if sign == "up" else (0.0, p)
        global_limits = [
            100 * low / UNIT / (st.prefix + piece(L, STAR, m, lo)),
            100 * high / UNIT / (st.prefix + piece(L, STAR, m, hi)),
        ]

        def price(y):
            return ((np.array(y) - aim) / sky.sigma).tolist()

        result[sign] = dict(
            **st.report(),
            level=p,
            m=m,
            b=b,
            required=aim,
            flat=(st.t - aim) / sky.sigma,
            local=price(local),
            global_outer=price(global_limits),
            missing_at_min_Mpc=100 * low / aim - UNIT * maxD,
        )
        if sign == "down":
            # Explicit continuation, constant after the join, including both ruler responses.
            def value(v):
                return sky.forward(dict(r, v=v, e=v), law)[0].t

            v = brentq(lambda q: value(q) - aim, 0.0, p, xtol=1.0e-14)
            require(abs(value(v) - aim) < 1e-12, "decreasing match")
            result[sign]["match"] = v
        else:
            require(price(local)[0] > 5 and price(global_limits)[0] > 20, "old loss")
    return result


def cross(sky, rec):
    # Correlate only with a standardized function of the acoustic noise.
    G, blocks, st, ct, z, a, y, d = sky.assemble(
        rec["pair"], rec["law"], rec["metric"], "local"
    )
    B = np.linalg.inv(sky.prec[rec["metric"]])
    y0 = np.linalg.solve(np.linalg.cholesky(B), y)
    # A transverse coordinate and an off-axis mixture of a volume and a radial.
    A = np.eye(13)
    directions = {
        "last": A[-2],
        "off": A[0] / np.sqrt(B[0, 0]) - A[-1] / np.sqrt(B[-1, -1]),
    }
    out = []
    for name, v in directions.items():
        v = v / np.sqrt(v @ B @ v)
        for r in (-0.8, -0.2, 0.2, 0.8):
            h = (z - r * v @ y) / np.sqrt(1 - r * r)
            extra = G - blocks[-1] + np.outer(h, h)
            R = np.linalg.cholesky(B).T @ v
            M = np.eye(14)
            M[:-1, -1] = M[-1, :-1] = r * R
            together = np.vstack((y0, z))
            diff = (
                together.T @ np.linalg.solve(M, together) - blocks[0] - np.outer(h, h)
            )
            require(np.max(abs(diff)) < 1e-10, "cross covariance")
            out.append(
                dict(
                    direction=name,
                    r=r,
                    residual=h.tolist(),
                    gram_error=float(abs(diff).max()),
                    wrong_no_mean=(z / np.sqrt(1 - r * r)).tolist(),
                    upper=certified(extra, rec["joint"]["weights"]),
                )
            )
    return out


def price(sky, rec, G, upper):
    """Sufficient tolerance, not a measurement or a new lower bound."""
    require(upper["dual"] < 0.8, "price needs an obstruction")
    lam = upper["weights"]
    spare = 0.8 - upper["dual"]
    tv = 0.99 * spare / (0.4 * sum(lam))
    E = sky.full
    coeff = np.sqrt(np.diag(np.linalg.inv(E if rec["scope"] != "none" else E[:2, :2])))
    raw, parts, st, ct, z, a, y, d = sky.assemble(
        rec["pair"], rec["law"], rec["metric"], rec["scope"]
    )
    # Relative error in 1/r_d for each of target and rival. Coherent perturbation
    # to every BAO ratio of that history. Use the triangle inequality on original means.
    target = 147 / ct.rd * sky.curve.T

    def norm(a):
        return np.sqrt(a @ sky.prec[rec["metric"]] @ a)

    drag = max(norm(q + target) for q in y.T) + norm(target)
    multiplier = (max(t.t for t in st) + ct.t) / sky.sigma
    strengths = [drag, *coeff[:2]]
    if rec["scope"] != "none":
        strengths.append(multiplier)
    # Leave room for outward rounding of each reported response coefficient.
    joint = 0.95 * tv / (len(strengths) * np.array(strengths))
    individual = 0.95 * tv / np.array(strengths)
    out = dict(
        margin=spare,
        per_rival_norm=tv,
        per_law_TV=0.99 * spare / (1 + sum(lam)),
        simultaneous=joint.tolist(),
        one_change=individual.tolist(),
        factors=strengths,
        ordering=[
            "fractional_inverse_drag_per_history",
            "delta_bc_difference",
            "delta_b_difference",
            "fractional_photon_over_distance_per_history",
        ][: len(strengths)],
    )
    if rec["scope"] != "none":
        # Retain a ball of conditional discrepancies with arbitrary direction.
        base = G - np.outer(z, z)

        def f(radius):
            return (
                objective(base + np.eye(2) * (GRAM_PAD + radius**2), lam)
                + PROB_PAD
                - 0.80
            )

        require(f(0) < 0 < f(0.8), "angular bracket")
        t = brentq(f, 0, 0.8)
        keep = np.floor((t - 0.001) * 1000) / 1000
        lose = np.ceil((t + 0.001) * 1000) / 1000
        good = certified(base + np.eye(2) * keep**2, lam)
        bad = certified(base + np.eye(2) * lose**2, lam)
        require(
            good["dual"] < 0.80 < bad["dual"] and keep > np.linalg.norm(z),
            "angular price",
        )
        out["conditional"] = dict(
            total=keep,
            change=keep - np.linalg.norm(z),
            limit=good["dual"],
            larger=lose,
            inconclusive=bad["dual"],
            max_angle_change=(keep - np.linalg.norm(z)) * sky.sigma,
            current_norm=np.linalg.norm(z),
        )
    return out
