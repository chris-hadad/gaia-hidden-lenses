"""Conservative checks on the whole depth family. Render the margins with Decimal."""

from decimal import Decimal as D, localcontext
import math
from .common import require


def guard():
    with localcontext() as ctx:
        ctx.prec = 45
        return calculate()


def calculate():
    one = D(1)
    u = D(".102")
    c = D(".42") ** 2
    s = D(".12")
    v = D(".035")
    b = D("1.87")
    h = D(".9965")
    # Bounds on the orbital elements over the whole parameter box.
    r = D("1.15")
    require(D("1.20484") ** 3 < r**4 < D("1.20485") ** 3, "clock cube")
    e0 = one + D(".09") ** 2
    e1 = one + D(".11") ** 2
    L0 = e0 * D("1.20484")
    L1 = e1 * D("1.20485")
    require(one + D(".463") ** 2 < L0 < L1 < one + D(".469") ** 2, "larger depth")
    require(
        D(".11") * D(".31") / e0 < D(".034") and D(".034") * L1 / D(".463") < D(".090"),
        "line velocities",
    )
    require(
        2 - (c + D(".31") ** 2) / e0 > D("1.72") and 2 - D(".16") / L1 < b, "energy"
    )
    require(1 - b * (2 - b - v * v) < D(".9") ** 2, "eccentricity")
    require(8005 / b > 3800 and 8040 * L1.sqrt() / D("1.72") < 125000, "axis")
    for pi, R, length2, w in [(D("3.14159"), 8040, e1, 0), (D("3.14160"), 8005, e0, 1)]:
        speed = 2 * pi * D("4.74047") / (D(R).sqrt() * length2.sqrt().sqrt() ** 3)
        require(speed > D(".328") if w == 0 else speed < D(".332"), "velocity unit")
    # The observed annulus can reach no other phase.
    require(1 - (D("7998.62") / 8040) ** 2 < u * u, "upper u")
    K = (1 + D(".16") * (v * v - D("1.72"))) / 4
    require(K < D(".182") and 1 - c * b > 0, "curvature coefficient")
    require(D("1.72") * D("1.53") ** 2 > 4, "global s")

    def lower(x):
        return 1 - c - c * v * x - K * x * x

    for x, y in [("1.53", ".17"), (".17", ".12")]:
        require(lower(D(x)) * D(y) ** 2 > u * u, "phase")
    require(1 - b * s * s / 4 > h * h, "h")
    low_N = 1 - (b - 1) * s * s / 2 - v * s
    hi_N = 1 + v * s
    require(low_N > D(".989") and hi_N < D("1.005"), "radius")
    # Positive absolute derivative bounds except for the explicitly signed terms.
    hs = b * s / (4 * h)
    hss = b / (4 * h) + b * s * hs / (4 * h * h)
    ds = c * v * (1 + s * hs) + 2 * K * s
    ns = (b - 1) * s + v * (1 + s * hs)
    fs = c * v * (D("1.5") + D("2.5") * s * hs + s * s * hss / 2) + 4 * K * s
    ld = lower(s)
    hd = D(".84") + c * v * s
    lf = 1 - c - c * v * (D("1.5") * s + s * s * hs / 2) - 2 * K * s * s
    hf = D(".84") + c * v * (D("1.5") * s + s * s * hs / 2)
    require(
        ld > D(".82") and hd < D(".841") and lf > D(".816") and hf < D(".842"),
        "D and F",
    )
    j1 = low_N * ld.sqrt() / hf
    j2 = hi_N * hd.sqrt() / (h * lf)
    require(j1 > D("1.06") and j2 < D("1.14"), "Jacobian")
    ds_log = ns / low_N + hs / h + ds / (2 * ld) + fs / lf
    # beta partials below are divided by s^2. hsb bounds |h_s,beta|/|s|.
    hb = 1 / (8 * h)
    hsb = 1 / (4 * h) + b * s * s * hb / (4 * h * h)
    db = c * (D(".25") + v * s * hb)
    fb = c * (D(".5") + v * s * (D("1.5") * hb + hsb / 2))
    # d_beta log J = N'/N - h'/h + D'/(2D) - F'/F.
    # Bound the two opposite terms algebraically, including their signs.
    lower_db = D(".16") * (D(".25") - v * s * hb)
    negative = (
        (D(".5") + v * s * hb) / low_N - D(".125") - lower_db / (2 * hd) + fb / lf
    )
    positive = -(D(".5") - v * s * hb) / hi_N + hb / h + db / (2 * ld) + fb / lf
    bound = max(negative, positive) + s * db * ds_log / (2 * lf)
    # Implicit coordinate contributes d_s log J times -s D_beta/(2 F).
    require(bound < D(".51") and bound * D(".15") / ld < D(".094"), "log derivative")
    logcoef = D(".094")
    speedcoef = D(".332") * logcoef * (logcoef * u * u).exp() / (D("1.06") * D(".994"))
    require(
        speedcoef < D(".030") and 1 - u * u > D(".994") ** 2, "sky radial difference"
    )
    U = D("4.74047")
    mu = 4 * D("3.14160") ** 2 * r * r
    acc = mu / 7990**2
    vmax = (2 * mu / 7990).sqrt()
    require(
        acc < D("1e-6") and vmax < D(".12") and D("7998.62") - 21 * vmax > 7990,
        "time span",
    )
    acc_diff = 4 * D("3.14160") ** 2 / 8005**2 * (low_N**-3 - hi_N**-3) + 2 * 15 * (
        2 * acc * vmax / 7990
    )
    require(acc_diff < D("3.4e-8"), "differential acceleration")
    # The signed LOS coordinate at +9 can move at most 9*vmax since the first geometry.
    gmax = s + v * s * s / 2
    conv = 10**6 / (D("206264.806247") * 150**2)
    z_small = (8040 * (D(".11") + D(".31") * gmax) + 9 * vmax) * conv
    z_big_min = (
        8005 * (D(".463") * (1 - s * s / 2) - D(".090") * gmax) - 9 * vmax
    ) * conv
    z_big_max = (8040 * (D(".469") + D(".090") * gmax) + 9 * vmax) * conv
    require(
        z_small < D(".257") and z_big_min > D(".770") and z_big_max < D(".835"), "depth"
    )
    gp_min = h - s * hs - v * s
    gp_max = 1 + v * s
    w_small = D(".328") * (D(".29") * gp_min - s * D(".11")) * h / hi_N - 15 * U * acc
    w_large = D(".332") * (D(".090") * gp_max + s * D(".469")) / low_N + 15 * U * acc
    require(w_small > D(".087") and w_large < D(".052"), "reference")
    return {
        key: float(val)
        for key, val in dict(
            K=K,
            D_low=ld,
            D_high=hd,
            F_low=lf,
            F_high=hf,
            N_low=low_N,
            N_high=hi_N,
            J_low=j1,
            J_high=j2,
            ds_log=ds_log,
            beta_log_s2=bound,
            beta_log_u2=bound * D(".15") / ld,
            speed_per_u3=speedcoef,
            max_auyr=vmax,
            acceleration=acc,
            accel_difference=acc_diff,
            ordinary_min_abs_rv=w_small,
            fast_max_abs_rv=w_large,
            ordinary_max_uas=z_small,
            fast_min_uas=z_big_min,
            fast_max_uas=z_big_max,
        ).items()
    }


def geometry():
    def avg(a):
        def primitive(r):
            return math.sqrt(r * r - a * a) - a * math.acos(a / r)

        return (primitive(8040) - primitive(8005)) / 35

    normal = 1.7**1.5 / math.pi
    lower = normal * 1.06 * avg(8001.38) - 1.0e-8
    upper = normal * 1.14 * avg(7998.62) + 1.0e-8
    require(
        lower > 0.04
        and upper < 0.065
        and 0.1 * upper / (0.1 * upper + 0.9 * lower) < 0.20,
        "geometric incidence",
    )
    return dict(
        minimum=lower,
        maximum=upper,
        hidden_cap=0.1 * upper / (0.1 * upper + 0.9 * lower),
    )
