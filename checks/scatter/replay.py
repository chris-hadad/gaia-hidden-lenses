"""Compare screened normal laws or verify all dispersion results on a supplied design."""

import argparse
import json
import math
import os
import sys
from pathlib import Path


def overlap(sd):
    rad = math.sqrt(-2 * math.log(sd) / (sd**-2 - 1))
    z = math.sqrt(2.0)
    loss = math.erf(rad / (z * sd)) - math.erf(rad / z)
    if (
        not 0 < loss < 1 - sd
        or abs(math.exp(-(rad**2) / 2) - math.exp(-(rad**2) / (2 * sd * sd)) / sd)
        > 1e-12
    ):
        raise ValueError("density crossing")
    return dict(
        sd=sd,
        crossing=rad,
        minimum_loss_for_identical_laws=loss,
        minimum_loss_outliers_first=1 - sd,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    arg = p.add_mutually_exclusive_group()
    arg.add_argument(
        "--inputs", type=Path, help="four original input files in one directory"
    )
    arg.add_argument(
        "--screening",
        action="store_true",
        help="rebuild the display on the stated rank",
    )
    p.add_argument(
        "--json",
        action="store_true",
        help="give every aggregate from the full verification",
    )
    opts = p.parse_args()
    if not (opts.inputs or opts.screening):
        print("Two ideal parent distributions. No survey inputs.", file=sys.stderr)
        data = [overlap(s) for s in (0.93, 1 / 1.07)]
    else:
        for name in (
            "VECLIB_MAXIMUM_THREADS",
            "MKL_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "OMP_NUM_THREADS",
        ):
            os.environ[name] = "1"
        import shared

        if opts.screening:
            import dial

            data = dial.grid(2815)
        else:
            import reproduce

            shared.loader.prepare(opts.inputs)
            design = shared.loader.load()

            def report(key, result):
                print("Checked", key, file=sys.stderr, flush=True)

            summary, records = reproduce.complete(design, report)
            data = records if opts.json else summary
    print(json.dumps(data, sort_keys=True, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
