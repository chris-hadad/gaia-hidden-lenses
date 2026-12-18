"""Round outward and enforce every reported 80 percent decision."""

from common import require

# In percentage points. Columns: angle deleted, fixed turn versus local,
# fixed turn versus global, unknown falling extension versus global.
BRACKETS = {
    "scaled-release": [(79.22, 79.52), (79.55, 79.84), (81.49, 81.75), (81.28, 81.53)],
    "scaled-paper": [(79.62, 79.90), (80.007, 80.13), (81.56, 81.82), (81.38, 81.62)],
    "integrated-release": [
        (79.71, 79.96),
        (80.13, 80.38),
        (81.77, 82.04),
        (81.64, 81.88),
    ],
    "integrated-paper": [
        (80.06, 80.31),
        (80.38, 80.62),
        (81.82, 82.10),
        (81.71, 81.95),
    ],
}
CLOSE = "scaled-paper-local"
COLUMNS = ("none", "local", "global", "global-last")


def bounds(lower, upper, pair):
    x, y = pair
    require(
        0 < x <= 100 * lower <= 100 * upper <= y < 100 and (x > 80 or y < 80),
        "published decision",
    )


def certify(result):
    lower, upper, extra = result["lower"], result["upper"], result["sharper"]
    cases = upper["refits"]["refined"]
    require(
        lower.keys()
        == cases.keys()
        == {k + "-" + j for k in BRACKETS for j in COLUMNS},
        "cases",
    )
    summary = {}
    for row, table in BRACKETS.items():
        summary[row] = {}
        for col, pair in zip(COLUMNS, table, strict=True):
            name = row + "-" + col
            lo = lower[name]["rule"]["lower"]
            hi = cases[name]["upper"]["dual"]
            if col == "none":
                hi = max(hi, upper["continued"][name]["upper"]["dual"])
                # Keep a visible rounding reserve for the analytic tail rather than
                # add a 3e-57 upper bound at a precision where it disappears.
                require(100 * hi + 1.0e-10 < pair[1], "no rounding room for tail")
            if name == CLOSE:
                require(
                    lo < 0.80 < hi
                    and extra["rule"]["lower"] > 0.80007
                    and extra["direct"]["checks"][1]["tested"] == 850,
                    "close comparison",
                )
                lo = extra["rule"]["lower"]
            bounds(lo, hi, pair)
            summary[row][col] = {"guarantee": lo, "ceiling_before_negligible_tail": hi}
    require(
        result["simulation"]["tail"]
        and result["simulation"]["noise"]
        and all(
            min(result["simulation"][k][j] for j in ("short_slack", "long_slack")) > 0.5
            for k in ("scaled", "integrated")
        ),
        "angle simulation",
    )
    for key, val in upper["slope"].items():
        t = val["bounded"]
        require(t["radius"] > 0.03 and val["wider"]["radius"] > 1, "slope price")
        if key != "integrated-paper":
            require(
                t["certified"]["dual"]
                <= dict(zip(BRACKETS, [0.7967, 0.7998, 0.7997, 0.804], strict=True))[
                    key
                ],
                "bounded price",
            )
    require(
        upper["prices"]["scaled-release-local"]["conditional"]["limit"] < 0.79999,
        "angle perturbation",
    )
    return summary
