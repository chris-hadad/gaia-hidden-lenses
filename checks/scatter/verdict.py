"""Test the claims, rather than a search status or equality of a few rounded numbers."""

from common import require
import math


def contains(x, lo, hi):
    require(math.isfinite(x) and lo < x < hi, "outside reported interval")


def decision(report):
    r = report["stress"]
    selected = r["selected"]
    require(
        len(selected) == len(r["power_crossing"]) == 4
        and len(report["dial"]["grid"]) == 41
        and report["dial"]["rank"] == 2815,
        "comparison roster",
    )
    spans = [(0.984, 0.9843), (0.9772, 0.9775), (0.9862, 0.9865), (0.9807, 0.981)]
    ranges = [
        [(60.31, 60.33), (95.90, 95.92), (98.57, 98.58), None, (99.97, 99.98)],
        [
            (85.88, 85.92),
            (98.30, 98.33),
            (99.31, 99.33),
            (40.39, 40.42),
            (99.98, 99.99),
        ],
        [(47.85, 47.86), (91.85, 91.87), (96.68, 96.70), None, (99.91, 99.92)],
        [
            (77.86, 77.90),
            (96.25, 96.28),
            (98.27, 98.29),
            (31.12, 31.15),
            (99.92, 99.93),
        ],
    ]
    for i, case in enumerate(selected):
        mono = bool(i % 2)
        require(
            case["monotone"] == mono
            and abs(case["sd"] - (0.93 if i < 2 else 1 / 1.07)) < 1e-14,
            "game",
        )
        if not mono:
            contains(
                case["overlap"],
                *((0.96489543, 0.96489545) if i == 0 else (0.96726965, 0.96726967)),
            )
        for j, (v, p, limits) in enumerate(
            zip(
                case["cutpoints"],
                [0.98, 0.99, 1 - 22 / 2996, 1 - 112 / 2996, 0.999],
                ranges[i],
                strict=True,
            )
        ):
            require(abs(v["retention"] - p) < 1e-14, "retention")
            if limits is None:
                require(v["overlap"] and v["lower"] == v["upper"] == 0.05, "identity")
                continue
            a, b = v["check"]
            require(
                not v["overlap"]
                and v["lower"] <= b
                and v["upper"] >= a
                and v["lower"] <= v["upper"]
                and a <= b,
                "overlap check",
            )
            for x in (a, b, v["lower"], v["upper"]):
                contains(100 * x, *limits)
            if j in (0, 1, 4):
                lo, hi = report["dial"]["grid"][(20, 10, 0, 0, 1)[j]]["cases"][i]
                require(lo <= v["upper"] and hi >= v["lower"], "screen display")
        near, far = case["resolution"]
        a, b = r["power_crossing"][i]
        require(
            (near["retention"], far["retention"]) == spans[i]
            and near["retention"] <= a["retention"] < b["retention"] <= far["retention"]
            and max(a["upper"], near["second"][1])
            < 0.8
            < min(b["lower"], far["second"][0]),
            "crossing",
        )
    contains(r["hard_trim"][1]["size"], 0.92075, 0.92077)
    contains(r["hard_trim"][4]["size"], 0.05363, 0.05364)
    contains(r["same_covariance_mixture"], 0.8999, 0.9000)
    require(r["upper_shift"] > 0.99999, "shift sensitivity")
    limits = [0.7956, 0.8091, 0.8156, 0.9152, 0.9222, 0.9254]
    for i, (v, lower) in enumerate(zip(report["rounded"], limits, strict=True)):
        require(
            v["monotone"] == (i < 3)
            and v["retained"] == (0.98 if i < 3 else 0.99)
            and v["grid"] == (128, 256, 512)[i % 3]
            and v["size"] <= 0.05
            and lower <= v["lower"] < lower + 0.0001,
            "joint protection",
        )
    for rows, k in zip(r["ceiling"], (208, 183), strict=True):
        for row, j in zip(rows, (k, k - 3), strict=True):
            require(
                row["pass_k"] == j
                and row["fail_k"] == j + 1
                and row["attained"] > 0.8 > row["ceiling"]
                and row["log_margin"] > 1,
                "threshold reversal",
            )
    for x, m in zip(report["numeric"]["independent_scale"], (734, 881), strict=True):
        require(
            x[0]["count"] + 1 == x[1]["count"] == m
            and x[0]["power"] < 0.8 < x[1]["power"],
            "reference",
        )
    require(report["numeric"]["sphere_checks"] == 4, "integer converse")


def check(report):
    require(
        set(report)
        == set(
            "geometry keys ties curve sensitivity reach stress simulations trace splits oracle numeric rounded dial".split()
        ),
        "groups",
    )
    for name, counts, v in (
        ("keys", (2742, 9, 142, 11, 131, 253), 0.2999058),
        ("ties", (2647, 4, 237, 16, 221, 414), 0.4345907),
    ):
        q = report[name]
        d = q["design"]
        require(
            tuple(
                d[k]
                for k in (
                    "values",
                    "components",
                    "differences",
                    "links",
                    "rank",
                    "nonzero_rows",
                )
            )
            == counts
            and d["whitening"] < 1e-8
            and d["comparison"] < 1e-8
            and q["centering"]["rows"] == counts[-1],
            "cycle calculation",
        )
        contains(q["scale"]["seven"]["power"], v - 1e-6, v + 1e-6)
        require(
            q["bounded_frame_error"]["energy"] > q["exact_frames"]["energy"] == 0.0
            and q["bounded_frame_error"]["powers"][0]["rounded"] < v,
            "cycle rounding",
        )
    require(
        abs(report["keys"]["centering"]["omitted_prefactor_energy"]) < 1e-7,
        "same frames",
    )
    a = report["curve"]
    require(
        a["design"]["nuisance"] == 69
        and a["design"]["rank"] == 2815
        and a["design"]["charge"] < 0.000000361
        and [k["rank"] for k in a["need"]] == [597, 686],
        "ranks",
    )
    require(
        report["reach"]["energy"] == 2.4872
        and report["reach"]["powers"][0]["rounded"] > 0.99992
        and report["reach"]["powers"][1]["rounded"] > 0.99967,
        "smooth sensitivity",
    )
    contains(report["sensitivity"]["examples"]["undulation"]["power"][0], 0.270, 0.271)
    v = report["trace"]
    require(
        v["blocks"] == 2742
        and v["coordinates"] == 3059
        and 157.7644 < v["lower"] <= v["upper"] < 157.8012,
        "trace witnesses",
    )
    h = report["splits"]
    s = h["attained"]
    contains(s["shared"]["mass"], v["lower"], v["upper"])
    contains(s["shared"]["cases"][0]["probability"], 0.08639, 0.08640)
    contains(s["local"]["cases"][0]["probability"], 0.99977, 0.99979)
    contains(s["fixed_at_zero"], 0.6930, 0.6932)
    require(
        h["limits"][0]["shared_uniform_floor"] > 0.0863
        and h["limits"][0]["adverse_norm_ceiling"] < 0.0866
        and h["limits"][0]["double_one"] > 0.9999,
        "worst split",
    )
    c = report["oracle"]
    require(
        c["copy"]["remaining"] == 2658
        and c["copy"]["at_zero"] > 0.6855
        and c["copy"]["after_rounding"] > 0.6764,
        "fixed effect",
    )
    for pair, (lwb, upb) in zip(
        c["copy"]["match"], [(516.75, 516.80), (494.06, 494.11)], strict=True
    ):
        require(lwb <= pair[0] <= pair[1] <= upb, "exact collapse")
    for j, cap in enumerate((0.2361, 0.2211)):
        require(c["full"]["oracle"][j]["chance"] < c["full"]["caps"][j] < cap, "oracle")
    contains(c["full"]["oracle"][0]["chance"], 0.18045, 0.18055)
    contains(c["full"]["oracle"][1]["chance"], 0.16795, 0.16805)
    require(report["simulations"]["draws"] == 32768, "synthetic budget")
    decision(report)
    return dict(
        repeats=131,
        ties=221,
        smooth=2815,
        minimum_shared_units=[157.76, 157.81],
        screening_two_percent=[[0.6031, 0.6033], [0.8588, 0.8592]],
        oracle_limit=0.2361,
    )
