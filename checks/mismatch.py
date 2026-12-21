"""Keep the test fixed, deliver a hundredth of a magnitude less light."""

from adaptive_bound import ARM, probabilities
from brightness import products
from three_orbits import Orbit, STATES, check, measurements


def run():
    bodies = [Orbit(p) for p in STATES]
    delta = 10 ** (-0.4 * 0.01) - 1
    shift = {
        d: [[delta * v for v in row] for row in products(d, bodies)]
        for chain in ARM
        for d in chain
    }
    result = probabilities(measurements(), shift)
    check(
        result[0][0] > 0.01 and max(v[1] for v in result[1:]) < 0.8,
        "brightness control",
    )
    return result


if __name__ == "__main__":
    import json

    print(json.dumps(run(), indent=2, sort_keys=True, allow_nan=False))
