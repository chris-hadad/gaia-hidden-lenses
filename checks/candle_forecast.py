"""Reproduce the exact subset census, or the full forecast with four reader-supplied files."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

from analytic import D, moments, normal_check, require
from additional import additional
from candles import precision
from measure import load
from release_knots import project, PRODUCT
from replay_bins import replay
from response import smooth_controls
from subsets import verify, simple

ROOT = Path(__file__).resolve().parents[1]
SOURCE = {
    "mu_binned.ecsv": "170b6cb9614dfdd0edd44665ce7e72c19c87269263669e46eb796cf43a102b00",
    "mu_mat.fits": "40932c1734b78d09ec0fd057fd19f1e3e78f53ceeed33e10258e16753a36982f",
}
PROPOSALS = {
    "alternate-laws": "b0df9b71cb3ca53b48a23230fa92b49931e720bbefd58a1f50cc5e4c1cb6bcae",
    "channel-cases": "c9cd9be493dbfa079680a56e235c3b58a54efe79d22a9653f4f33563e441cafb",
    "pairs": "3f699370cbc408f2f6c38be06599299280fbc2eb6aea3e4f7d803ffd2dec4f53",
    "rivals": "2819fcf4b53d76484d84d3aeb1f5d922d99174975e3b84c84e0fc33e36c24f82",
    "roots": "46b0bcb067d651c6106fed67c12d08b72d6e038ea9d93676065cd673a9bbd710",
    "rounded": "3fd683990c8abebb859124075d87476085534ec3d45a95e06140546d93bfcd68",
    "scores": "8a4a8b4722e23fdf22b45278643a5945dd8f5e2a12fa03cc7276788a93ccb5fe",
}


def read(path, pin, limit):
    require(
        path.is_file() and not path.is_symlink() and path.stat().st_size <= limit,
        "expected small file " + path.name,
    )
    b = path.read_bytes()
    require(
        len(b) <= limit and hashlib.sha256(b).hexdigest() == pin,
        "incorrect version " + path.name,
    )
    return b


def proposal(key):
    return json.loads(
        read(ROOT / "proposals" / "candles" / (key + ".json"), PROPOSALS[key], 1 << 20)
    )


def digest(bad):
    s = "\n".join(",".join(map(str, row)) for row in sorted(bad)) + "\n"
    return hashlib.sha256(s.encode("ascii")).hexdigest()


def rounded():
    moments()
    normal_check()
    tab = proposal("rounded")
    z = list(map(D, tab["knots"]))
    masks = set()
    out = verify(z, tab["roots"], masks)
    require(digest(masks) == tab["excluded_hash"], "unexpected selection")
    out["short"] = simple(z)
    return dict(subsets=out, controls=smooth_controls(), patterns=digest(masks))


def released(directory, verbose):
    b, f = [read(directory / k, SOURCE[k], PRODUCT[k][0]) for k in PRODUCT]
    z, _, C, P, keep, _ = project(b, f)
    require(keep == list(range(22)), "expected all knots")
    p = [[D.from_float(v) for v in r] for r in P]
    for left, right in ((p, C), (C, p)):
        for i, row in enumerate(left):
            err = sum(
                abs(sum(a * b for a, b in zip(row, col)) - int(i == j))
                for j, col in enumerate(zip(*right))
            )
            require(err < D("1e-11"), "covariance and precision disagree")
    precision(
        tuple(
            tuple(x - int(i == j) * D(".00012") for j, x in enumerate(row))
            for i, row in enumerate(C)
        )
    )
    load(directory)
    data = {k: proposal(k) for k in PROPOSALS if k != "rounded"}
    masks = set()
    result = replay(z, C, data, verbose, masks)
    result["alternates"] = additional(z, C, data["alternate-laws"], verbose)
    tab = proposal("rounded")
    require(
        digest(masks) == tab["excluded_hash"]
        and [v.quantize(D(".00001")) for v in z] == list(map(D, tab["knots"])),
        "rounded grid classifications",
    )
    nums = json.loads((ROOT / "proposals" / "candles" / "figure.json").read_bytes())
    require(
        set(nums) == {"wide", "narrow", "matter", "coupled", "two_fixed", "known"},
        "figure models",
    )
    for k, pair in nums.items():
        require(
            pair
            == [result["guarantees"][k]["lower"], result["ceilings"][k]["dual"][1]],
            "power figure",
        )
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--inputs",
        type=Path,
        help="Directory containing the two DESI and two Union3.1 files",
    )
    p.add_argument(
        "--json", action="store_true", help="Write all the verified bounds as JSON"
    )
    options = p.parse_args()
    result = released(options.inputs, not options.json) if options.inputs else rounded()
    if options.json:
        print(json.dumps(result, sort_keys=True, indent=2, allow_nan=False))
        return
    if not options.inputs:
        print(
            "Rounded redshift grid, no downloaded data. Check the full noise model with --inputs."
        )
    s = result["subsets"]
    print("Nonempty subsets:", s["matched"] + s["excluded"])
    print("Smooth nonincreasing match:", s["matched"])
    print("Excluded even in closure:", s["excluded"])
    print("Excluded triples (one-based):", s["triples"])
    print("Minimal four-knot exclusions:", s["minimal_fours"])
    print("Largest matches:", s["largest_matches"])
    print("All selected checks passed. The forecast uses no measured distance values.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as e:
        sys.exit("Verification failed: " + str(e))
