# Reproduce the calendar comparison

[Study guide](../README.md) · [Experiment](../EXPERIMENT.md) · [Numerical checks](../ERRORS.md)

Start in the top-level folder of this branch. These commands
need no observations, network access, credentials or other
branches. They write results to the terminal. Use Python 3.11
or newer. The checked environment was Python 3.14.8 on an
Apple Silicon Mac.

## Short check

```sh
python3 -BS -W error checks/replay.py
python3 -BS -W error checks/test_replay.py
```

The standard library suffices. Expect nine tests and four
optional skips. The script constructs the orbits, makes the
expected images on all 43 dates and checks the static figure
and the numbers used in the calendar. It should give these
probability bounds, to the displayed precision.

| Calculation | Value |
|---|---:|
| Upper bound for any fixed seven | .790263 |
| Guaranteed power with the fixed eight | .827518 |
| Guaranteed power with the adaptive six | .803465 |

Run `python3 -BS checks/draw.py` to print the figure as SVG.
The HTML page uses a rounded display approximation for the
normal CDF. Use the scripts for numerical conclusions.
The stored calendar has its own digest. Dates must agree exactly.
The three image products per night are stored to nine decimal
places. Allow an absolute difference of 1.5e−9 from a new calculation
for the final rounding (at most 0.5e−9) and two independently
checked reconstructions (each below 0.4e−9). Regenerate the
figure from the verified display values. The probability bounds
use the unrounded reconstruction.

## Full check

Use an environment with NumPy available. We used NumPy 2.4.3.
The longer calculation takes roughly two minutes here. Allow
several minutes and at least 1 GiB of available memory.

```sh
python3 -B -W error checks/test_replay.py --full
python3 -B -W error checks/replay.py --full
```

Expect thirteen tests and the short results, followed by the
orbit enclosures, adaptive four-night upper bound below .78,
the [five-night intervals](../ADAPTIVE.md#the-cost-of-following-the-scores)
and the [brightness, clock and missing-night controls](../BRIGHTNESS.md).
A failed check raises an error. The last few floating-point
digits can vary across environments. Do not report a result
after an input or tolerance failure.

| File | Role |
|---|---|
| [three_orbits.py](three_orbits.py) | Initial states, days, Kepler solver, finite exposure and pixel responses |
| [calendar_bound.py](calendar_bound.py) | Fixed-calendar upper bound, eight-night witness and simple adaptive rule |
| [brightness.py](brightness.py) | Signed brightness response and bounded perturbations |
| [orbit_enclosure.py](orbit_enclosure.py) | Independent trajectory and pixel integral bounds with integer endpoints |
| [finite_scores.py](finite_scores.py) | Gaussian cell integrals and exact sums of rounded probabilities |
| [adaptive_bound.py](adaptive_bound.py) | Five-night rule and lower bound on the cost of any four-night policy |
| [mismatch.py](mismatch.py) | Failure after a 0.01 magnitude change |
| [timing_loss.py](timing_loss.py) | Shift the shutter or remove the first observation |
| [draw.py](draw.py) | Figure and interactive page values |
| [replay.py](replay.py) · [test_replay.py](test_replay.py) | Combined checks and failure tests |

This reproduces the specific constructed example. Choosing
the original trial family from a sky survey or calibrating
an instrument would require different inputs and checks.
