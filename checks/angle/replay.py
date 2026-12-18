"""Check the missing-distance proof, or also evaluate the full forecast from four original files."""

import argparse
import json
import os
from pathlib import Path
import sys

from common import CHECKS, require
from simulation import verify


def full(folder):
    for key in (
        "OMP_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
    ):
        os.environ[key] = "1"
    import loading
    import rebuild

    # Share the input readers and numerical definitions from the previous studies.
    for suffix, modules in (
        (
            "surveys",
            (
                "profiles",
                "readers",
                "equality",
                "loading",
                "trial",
                "algebra",
                "reference",
            ),
        ),
        ("", ("analytic", "measure")),
        (
            "angle",
            (
                "common",
                "upper",
                "lower",
                "decision",
                "independent",
                "accuracy",
                "corner",
                "layers",
                "joint",
                "rebuild",
            ),
        ),
    ):
        for key in modules:
            require(
                Path(sys.modules[key].__file__).resolve()
                == CHECKS / suffix / (key + ".py"),
                "ambiguous reader " + key,
            )
    loading.prepare(folder)
    return rebuild.full()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--inputs", type=Path, help="folder with original unanchored and acoustic files"
    )
    p.add_argument("--json", action="store_true", help="show complete diagnostics")
    opt = p.parse_args()
    if opt.inputs:
        summary, report = full(opt.inputs)
        result = report if opt.json else summary
    else:
        result = verify()
        if not opt.json:
            print(
                "Angle simulation only. Uses the printed errors. Supply --inputs to check both acoustic matrices and all power bounds."
            )
    print(json.dumps(result, sort_keys=True, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
