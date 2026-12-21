# Reproduce the two-mission experiment

[Overview](../../README.md) · [Observation law](../../WINDOWS.md) · [Fits and bounds](../../FITTING.md) · [Contributions](../../SOURCES.md)

All programs here run locally on artificial systems. There are no observing records or network requirements. From the root of the downloaded wide-pair study, run these commands with Python 3.10 or later and the standard library.

```sh
python3 -BS -W error checks/replay.py
python3 -BS -W error -m unittest discover -s checks
python3 -BS -W error -m checks.baseline.figure --svg
python3 -BS -W error -m checks.baseline.figure --table
```

The first command also checks the previous three studies. The last two write the [overview figure](../../baseline.svg) or the controls for [the calculator](../../baseline.html) to standard output. The calculator works directly in a browser without running Python.

## What is checked quickly

* [Input checks](common.py) verify [instrument and population settings](settings.json), [fixed scores and opposing distributions](rules.json), [moment summaries](prices.json) and [numerical evidence](evidence.json). These summaries are deliberate inputs to the short path.
* [Standard-library arithmetic](summary.py) repeats the two error directions at 126 thresholds, including the reported sufficient counts. For each sign, M is an upper exponential moment, v a lower bound on tilted variance, and absolute_mean bounds the magnitude of the tilted mean. A positive method index selects one of the three auxiliary moment bounds in joint. Zero uses the uncoupled bound. The program evaluates the finite integral sums at the stated tilts.
* The same check recovers the [unrounded projection ceiling](../../ONE-COMPONENT.md) from the two sets of counts per window, Gaussian smoothing and confidence charges. It checks the [ideal overlap](../../MISSING.md), finite-size and position costs, [one-star failure](../../ONE-STAR.md), the locked prediction, and the figure and calculator numbers. The fast path cannot verify the underlying sampling laws.

## Regenerate the numerical evidence

The independent simulation replay uses NumPy and SciPy. We tested Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1. Use an existing environment with these packages. Allow 2 GiB of available memory and tens of minutes for the longer check. The command limits the numerical libraries to one thread.

```sh
python3 -B -W error -m checks.baseline.verify --spot
python3 -B -W error -m checks.baseline.verify --full
```

The [driver](verify.py) compares all counts, decisions and stored control signatures exactly. Floating comparisons allow absolute error 5 × 10⁻⁹ or relative error 10⁻⁸. Changes in pseudorandom streams, solvers or values close to a bin boundary can lead to a mismatch on other systems. Investigate any discrepancy before relying on the result.

Both modes regenerate the time response, common-state calculation, old-only price and single held prediction. The short mode also exercises a small part of each large population calculation. It **does not certify the population bounds**. The full mode replays all 25 rules, both projection comparisons and 24 controls on each clock. Rerunning the same draws does not increase the number of independent systems.

| Question | Files and settings |
|---|---|
| What did the instrument return? | [Scans](response.py), [weighted fits in mas](fit_check.py) and [response checks](windows.py). Verify the time origin, correlated measurements, two sets of weights at the same normal matrix and an actual circular orbit |
| How were the populations refitted? | [Physical generator](sky.py), [cell assignments](cells.py), [signed discrepancy fit](profiles.py), [tabulation](refine.py) and [selection](summed.py). Seed 810917369, 160 blocks of 32,768 independently sampled marks per window. The same marks support all the comparisons. Use the fixed score arrays and fit against every allowed mixture |
| How is an error probability controlled? | [First bounds](risk.py), [variance charge](extra_charge.py), [coupling](tails.py), [calibration](calibration.py) and [alternative inverse](validate_tail.py). Substitute the inequalities and integrate a second way |
| Could another use of a single component succeed? | [Projection comparison](projection_loss.py), [affinity](distance.py) and [older motion](early_motion.py). Projection seeds 9212601 and 9212602, 9212611 and 9212612. For each, 256 blocks of 32,768 new proposals. Shrink hidden probabilities in the supplied opponents by .965 |
| What if only A has an old position? | [Measurement and role mixture](anchor.py), fresh seed 19188549, 160 blocks, same four-component score, all five mixture limits and two mistaken-host controls |
| Did the fixed prediction work? | [Physical reconstruction](original.py) and [second calculation](readback.py) on [one held population](forecast.py). Seed 145728317. The threshold was locked first. No reroll |
| What fails to transfer? | [Full-parent check](transfers.py), seed 9805141, 4,194,304 original proposals in the longer instrument per setting. Includes false alarms and power losses. The 24 cases share marks. They are not 24 new independent surveys of the sky |
| What can missing data hide? | [Three-dimensional overlap](full_state.py), two separate ways of computing the disk probability, the cost of the real window in this model and the residual information in the fitted position. [Enrollment and delivery](supply.py) reprice shortages and selective loss |

## Failure controls

Use the longer-window joint threshold unchanged. Each column below counts reports of faster motion in independent groups of 800 inside that setting. The original hidden distributions here are the training opponents for the joint fit with hidden weights multiplied by .965. The two initial hidden fractions after geometry are about 19.28% and 19.09%. Changing a population or selection can change those fractions as well as the measurement.

| Change | Ordinary clock | Faster clock |
|---|---:|---:|
| Reference case | 3 / 605 | 580 / 605 |
| Prefer fast motion for return | 275 / 605 | 605 / 605 |
| Prefer slow motion | 0 / 605 | 101 / 605 |
| 3% mass error toward the other law | 25 / 605 | 507 / 605 |
| 6% mass error toward the other law | 87 / 605 | 357 / 605 |
| Double raw scan noise | 104 / 605 | 602 / 605 |
| Common 50 m/s differential trend | 147 / 605 | 604 / 605 |
| All hidden orbits at 80 years, e = .10, J = .30, independent .18 incidence | 0 / 605 | 605 / 605 |
| Larger inner speed, J = 1.10 km/s, 60 years, circular, independent .18 incidence | 587 / 605 | 605 / 605 |

The preferential rule returns fast systems with probability one and the rest with probability .6. Its reverse exchanges these. Fast means a recent fitted speed above .65 times the apparent circular scale. The rule acts before suppressing a high velocity. The exact adverse binomial bounds for the two failures give false alarms above 36.23% with preferential fast delivery, and power below 24.53% with preferential slow delivery. An absence of false alarms in one column proves no general safety. The full records, including changes of viewing law, weights, eccentricity, size and angular resolution, are in [evidence.json](evidence.json).

One-sided failure checks use .000002 per rule, clock and setting. The separate enrollment bounds use .00005 per endpoint. See the [complete confidence accounting](../../FITTING.md#numerical-confidence). This is a numerical experiment about information in a measurement. Real data selection, velocities, stellar masses and orbital populations have not been calibrated here.
