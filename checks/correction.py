"""A masked two-span correction. Exact rational checks of worst-case inequalities."""

from fractions import Fraction as Q
from bounds import log_bound, pi_bounds, SCALE
from bounds import require


def verify():
    """All speeds km/s, all lengths AU. Instrument errors refer to relative velocities."""
    pi_low, pi_high = Q("3.14159265"), Q("3.14159266")
    pin = pi_bounds()
    require(pi_low * SCALE < pin.a < pin.b < pi_high * SCALE, "pi")
    conv = Q("4.74047")
    low, high = (2 * pi_low * conv) ** 2, (2 * pi_high * conv) ** 2
    v0, v1 = Q(".3331"), Q(".383")
    b0, b1 = Q(".3329"), Q(".3829")
    require((pi_high * 11 * Q("1.15")) ** 2 * 10**8 < 8000**3, "arc")
    require(8001 * (1 - Q(1, 10**7)) > 8000, "radius")
    for d, lbound, ubound in [(1, b0, v0), (Q("1.15"), b1, v1)]:
        require(
            lbound**2 * 8001 < d * d * low * (1 - Q(1, 6 * 10**8)) ** 2
            and ubound**2 * 8000 > d * d * high,
            "speed bracket",
        )

    # L^2 = 6.25 GM / R is the initial reporting cap squared.
    ll, lh = Q(".69"), Q("1.39")
    require(
        ll > Q(".83") ** 2
        and lh < Q("1.18") ** 2
        and Q("6.25") * low / Q("8000.1") > ll
        and Q("6.25") * high / Q("3999.9") < lh,
        "L",
    )
    tau = Q(".43")
    sigma = Q(".04")
    cap = Q(".84")
    require(v1 + sigma < tau and tau < Q(".83"), "clean cutoff")
    h = Q(".083")
    require(
        pi_high / 38 < h
        and Q(".96") ** 3 < Q(".95") ** 2
        and Q("1.034") ** 3 > Q("1.05") ** 2,
        "period bounds",
    )
    require(
        Q("1.9") * Q(".96") * (1 - h * h / 2) > Q("1.81")
        and Q("1.9") * Q("1.034") < Q("1.97")
        and Q("1.18") + v1 + sigma < Q("1.81"),
        "disk overlap",
    )
    # Maximum relative photocenter displacement times |h| bounds the midpoint drift.
    q = Q(".45")
    beta = q / (1 + q) - q**4 / (1 + q**4)
    require(
        1 / (1 + q) ** 2 > 4 * q**3
        and Q("4.31") ** 3 > Q(".6") * Q("11.55") ** 2
        and Q("4.31") * beta * h < Q(".1"),
        "midpoint",
    )
    require(
        Q("4.17") ** 3 < Q(".6") * 121
        and 2 * Q("4.17") * beta * conv / Q("5.5") > Q("1.9"),
        "mass-ratio support",
    )
    # First-catalogue gate. Bound the probability of a changed decision before conditioning.
    parent = Q("6.25") * low * pi_low / (3 * 8000 * Q("1.97") ** 2)
    require(Q(".866") ** 2 < 1 - (Q("4000.1") / 8000) ** 2, "projection")
    geometry = Q(".2") * Q("4000.1") / (8000**2 * Q(".866"))
    speed = Q("6.25") * high * Q(".2") / (Q("3999.9") ** 2 * Q("1.81") ** 2)
    tv = (geometry + speed) / Q(".18")
    require(tv < Q(".00021") and parent - geometry - speed > Q(".18"), "retention")
    # The mask turns off the cross term for every true single.
    infl = Q("1.08")
    x = tau**4 / ll**2
    require(
        1 / (1 - x) < infl and (1 + x) / (1 - x) ** 2 < Q("1.25"),
        "coefficient derivative",
    )
    k = 2 * v0 * v0
    cross = infl * k * cap / Q(".83")
    lower = -(sigma**2) - v0 * v0 / 2 - cross
    upper = cap**2 - sigma**2 - b0 * b0 / 2 + cross
    require(lower > Q("-.31") and upper < Q(".895"), "score bounds")
    # The derivative of R/(1-d R^2) is at most 1.25 in the enlarged window.
    move = (cap**2 + Q("1.25") * k * cap / Q(".83")) * Q(".1") / Q("3999.9")
    require(move < Q(".000026"), "common outcomes")
    signal = v1 + h * (Q("1.18") + v1 + sigma)
    require(
        signal < Q(".517")
        and signal**2 + cross / cap * signal + sigma**2 + v0 * v0 / 2 < 1
        and 2 * signal + cross / cap < 2,
        "residual",
    )
    a = Q(".323") ** 2 / (2 * sigma**2)
    tail = Q(1, 10**9)
    require(
        8 * (1 + 4 * sigma**4 * (a * a + 2 * a + 2)) < tail * log_bound(a, 42),
        "Gaussian tail",
    )
    dm = Q("1.21") * tv + move + tail
    ds = Q(".895") ** 2 * tv + 2 * Q(".895") * move + tail
    null = h * h * (v0 * v0 / 2 + lh / 4 + sigma * sigma / 4)
    min_alt = (b1 * b1 - v0 * v0) / 2 - h * (v1 * v1 - b0 * b0)
    max_alt = (
        (v1 * v1 - b0 * b0) / 2
        + h * (v1 * v1 - b0 * b0)
        + h * h * (v1 * v1 / 2 + lh / 4 + sigma * sigma / 4)
    )
    require(
        null + dm < Q(".0031")
        and min_alt - dm > Q(".0145")
        and max_alt + dm < Q(".025"),
        "means",
    )
    require(upper + dm < Q(".90") and -lower + Q(".025") < Q(".34"), "centered ranges")
    var_bounds = []
    for v, total, span in [(v0, Q(".008"), null), (v1, Q(".011"), max_alt - min_alt)]:
        b = infl * k
        a = v * (1 + h)
        s = sigma**2 * (1 + h * h / 4)
        var1 = a**4 / 8 + 2 * a * a * s + 2 * s * s
        t = a * a / 2 + s
        r = Q(".75") * a * a / 2 + s
        linear = max(2 * h * d + b / d for d in (Q(".83"), Q("1.18")))
        var2 = (linear**2 * t + b * b * r / ll) / 4
        var3 = (lh * h**2 + b * h) ** 2 / 4
        var = var1 + var2 + var3 + span**2 / 4 + ds + Q(".05") * dm
        require(var < total, "variance")
        var_bounds.append(float(var))
    exponents = []
    # The stronger powers below leave room to charge random sample availability.
    for gap, var, limit, inv in [
        (Q(".0069"), Q(".008"), Q(".90"), 100),
        (Q(".0045"), Q(".011"), Q(".34"), 6),
    ]:
        e = 2048 * gap**2 / (2 * (var + limit * gap / 3))
        require(log_bound(e, 32) > inv, "Bernstein")
        exponents.append(float(e))
    require(
        log_bound(2 * (Q(".18") * 13000 - 2048) ** 2 / 13000, 35) > 10000, "parents"
    )
    return dict(
        retained_above=float(parent - geometry - speed),
        tv_below=float(tv),
        change_below=float(dm),
        null_below=float(null + dm),
        boost_above=float(min_alt - dm),
        variances_below=var_bounds,
        exponents_above_or_equal=exponents,
    )


def single_failure():
    """The previous unmasked correction on a pure Newtonian single-star population."""
    v, b = Q(".334"), Q(".3329")
    # E[sqrt(1-z^2)(1+z^2)] = 5 pi/(12 sqrt(3)) + 9/32.
    # The last term is checked below by a conservative lower inequality.
    ang = 5 * Q("3.14159") / (12 * Q("1.733")) + Q(9, 32)
    require(ang > 1, "inclinations")
    # L^2 at the largest separation is <.694.
    require(
        Q("6.25") * (2 * Q("3.141593") * Q("4.74047")) ** 2 / 8000 < Q(".694"), "radius"
    )
    m = b**4 / Q(".694") * ang - Q(1, 10**9)
    require(m > Q(".018"), "positive on singles")
    s = Q(".04")
    vt = v**4 / 8 + 2 * v * v * s * s + 2 * s**4
    vc = (2 * v * v / Q(".69")) ** 2 * (v + s) ** 2 * (v * v + 2 * s * s)
    require(
        vt < Q(".044") ** 2
        and vc < Q(".041") ** 2
        and Q(".085") ** 2 + Q(1, 10**8) < Q(".0073"),
        "single variance",
    )
    power = 1 - Q(".0073") / (Q(".0073") + 2048 * Q(".008") ** 2)
    return dict(mean_above=0.018, variance_below=0.0073, rejection_above=float(power))
