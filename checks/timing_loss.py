"""Two additional checks of the published five-night decision at the same error targets."""

from math import fsum

from adaptive_bound import ARM, probabilities
from three_orbits import Orbit, STATES, check, measurements, photo, photon_count


def run():
    rows = measurements()
    bodies = [Orbit(p) for p in STATES]
    shift = {}
    for day in ARM[0] + ARM[1]:
        ref = [photo(b, day) for b in bodies]
        offset = [photo(b, day - 15 / 86400) for b in bodies]
        keys = set().union(*ref)
        shift[day] = [
            [
                photon_count() ** 2
                * fsum(
                    (alt.get(k, 0) - truth.get(k, 0))
                    * (candidate.get(k, 0) - ref[0].get(k, 0))
                    for k in keys
                )
                for candidate in ref[1:]
            ]
            for truth, alt in zip(ref, offset, strict=True)
        ]
    earlier = probabilities(rows, shift)
    skipped = probabilities(rows, choices=(ARM[0][1:] + (-44,), ARM[1]))
    check(
        earlier[0][0] > 0.01
        and earlier[1][1] < 0.80
        and skipped[0][0] > 0.01
        and skipped[1][1] < 0.80,
        "sensitivity",
    )
    return dict(earlier=earlier, without_first=skipped)


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
