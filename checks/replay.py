"""The short check uses only Python. Add --full with NumPy for the four and five night bounds."""

import sys
from math import isfinite
from brightness import verify
from calendar_bound import reproduce
from draw import ROOT, records, svg, verify_page
from three_orbits import check


def read(name):
    path = ROOT / name
    check(
        path.is_file() and not path.is_symlink() and path.stat().st_size <= 500000,
        "missing or invalid " + name,
    )
    return path.read_text(encoding="utf-8")


def short():
    result = reproduce()
    v = verify()
    rows = records()
    check(
        len(rows) == 43 and all(isfinite(t) for row in rows for t in row),
        "nightly values",
    )
    display = verify_page(read("nights.html"), rows)
    check(read("nights.svg") == svg(display), "figure drift")
    print("Reconstructed 43 nights. Figure and calendar data match.")
    print("Fixed seven, upper %.6f" % result["seven"]["maximum"])
    print("Fixed eight, lower %.6f" % min(result["eight"]["lower"]))
    print("Adaptive six, lower %.6f" % min(result["six"]["lower"]))
    print("Brightness sign margin %.8f" % v["margin"])
    return result


def extended():
    from orbit_enclosure import run as enclose
    from adaptive_bound import run
    from mismatch import run as dim
    from timing_loss import run as timing

    box = enclose()
    check(box["maximum_bound"] < 4e-10 and box["dates"] == 43, "input check")
    print("Orbit and pixel enclosures passed.", flush=True)
    answer = run()
    power = answer["five"]
    check(
        power[0][1] < 0.009824 and min(low for low, _ in power[1:]) > 0.80169,
        "five-night limits",
    )
    print("Adaptive four, upper %.6f" % answer["four"][-1]["ceiling"], flush=True)
    for key, pair in zip(("0", "A", "B"), power):
        print("Five nights under %s, %.8f to %.8f" % (key, *pair))
    other = dim()
    print(
        "For 0.01 mag less light, false alarm at least %.8f, powers at most %.8f and %.8f"
        % (other[0][0], other[1][1], other[2][1])
    )
    for name, case in timing().items():
        print(
            "%s control, false alarm at least %.8f, power under A at most %.8f"
            % (name, case[0][0], case[1][1])
        )


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--full"]):
        raise SystemExit("Usage: python3 -B checks/replay.py [--full]")
    short()
    if sys.argv[1:]:
        extended()
