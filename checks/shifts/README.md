# Reproduce the velocity-reference study

[Study guide](../../README.md) · [Velocity model](../../VELOCITY.md) · [Probability calculation](../../CERTIFICATE.md) · [Sources](../../SOURCES.md)

These programs use artificial systems only. From the root of the downloaded wide-pair study, the short route needs Python 3.10 or later and the standard library. It checks the mathematics and translates fixed numerical summaries into error probabilities. It includes the two earlier studies.

```sh
python3 -BS -W error checks/replay.py
python3 -BS -W error -m unittest discover -s checks
```

To reproduce the illustration or the timing inputs of the [offline calculator](../../lines.html), use

```sh
python3 -BS -W error -m checks.shifts.figure --svg
python3 -BS -W error -m checks.shifts.figure --table
```

## What the short calculation does

* [Two populations](depth_guard.py) checks the support, phase, density derivative and physical displacements. [Observation cost](depth.py) and [limits](limits.py) compute the ceiling on all tests including missed visits. [Small shifts](bounded.py) couples two independent signs at the velocity reference and checks what a known reference would restore.
* [Two chords](arc_price.py) integrates the angular moments and recovers the 40 timing and precision comparisons. [Wide eccentricities](angular_weight.py) and [inner eccentricities](ellipse.py) price two different changes in support. The latter bounds all periods within each interval using inequalities on the harmonics. It also contains separate mass, velocity bias and noise stresses.
* [The scalar calculation](certificate.py) checks the 800-system and sufficient-count thresholds against the [stored summaries](forecasts.json) and [scores](scores.json). For each direction the five entries are the functions in the order of the [statistical note](../../CERTIFICATE.md). The rows give the centering constants, chosen nonnegative multipliers, adjusted sums over the worst type at each node before the statistical charge, and minimum and maximum eligible masses. The calculator uses all five to bound the exponential moment and tilted variance. The short check does not regenerate the marks.
* [The illustration](figure.py) solves both light-ratio branches and evaluates the template overlap on the two dates. The timing panel uses analytical bounds and the exact independent binomial supply probability.

## Regenerate the numerical inputs

For the longer checks use an environment with NumPy already available. We tested Python 3.14.8 and NumPy 2.4.3. The programs use one numerical thread, read only local files and do not make network requests. The full run can take tens of minutes. Allow about 2 GiB of available memory.

```sh
python3 -B -W error -m checks.shifts.simulate --spot
python3 -B -W error -m checks.shifts.simulate --full
```

The small run reproduces the depth example, exercises the transfer generator and checks cell dimensions on shorter banks. It cannot certify the published costs. The full run also checks **all nine** reported rules at both prices and **seven** transfer settings. Pseudorandom streams, last-place arithmetic and decisions at bin boundaries can vary between library versions. A discrepancy needs investigation. Treat a rerun with the same assignments as a reproduction only.

| Rule | New readings used on complete members |
|---|---|
| `solo` | One relative sky position, year 15 |
| `sky` | Three relative positions, years 3, 9 and 15 |
| `late` | Four relative positions including year 21 |
| `drift` | Three relative positions and change in the velocity of the center of light |
| `primary` | Three positions and change in the brighter component's velocity |
| `blend` | Three positions and change in the fitted peak |
| `mixed` | One rule across all three preceding responses, including both mass branches |
| `known` | Three positions and the absolute readings of the center of light |
| `knownblend` | Three positions and the absolute fitted peaks |

Each rule has 46 initial cells for an incomplete package, including a separate velocity-loss cell. The full cells follow in [the score table](scores.json). Use [the original survey](../../SURVEY.md), [new settings](settings.json), [orbits](orbits.py), [line responses](profiles.py), [combined summaries](summaries.py) and [single added position](single.py). The fixed score vectors are deliberate inputs. There is no need to repeat the training search that found them.

[Simulation](simulate.py) uses seed 11778311 on 512 blocks of 32,768. The [tables](tables.py) include selection at the measured center, every permitted node and all relevant types. [Moments](moments.py) recomputes the two adverse costs on each released tilt. The velocity differences use identical underlying stars on both dates. Trials on different rules are not extra independent systems.

[Independent Cartesian controls](physical.py) and a [second implementation of the score inputs](readout.py) use 4,194,304 original proposals on seed 9628621, the ordinary-gravity side of the [earlier population choices](../companions/choices.json) and [seven control settings](failures.json). The default blend has a fair choice of mass branch. Compare the centroid, the faint branch alone, 100 m/s Gaussian offsets fixed by pair with centroid readings, 80-year periods alone, inner eccentricity 0.45, and preferential completion. [Failures and interpretation](../../POPULATIONS.md).

[The depth realization](draw.py) uses its [own fixed prediction](draw.json), seed 71238743 and at most 131,072 proposals. Identify the eligible members in proposal order. Use the first 800, keep missing records and report the number exceeding the absolute parallax threshold. The same noise is also projected using the formula for alternating parallax factors.

The numerical allowances are 0.0028 for the simultaneous set of score validations, up to 0.001 for transfer endpoints and 0.001 for incidence and selection. The public rules and failed controls are a subset of that accounting. The [endpoint cap check](../../CHORDS.md) additionally uses the previous study’s two 0.00025 occupancy allowances and [counts](../companions/results.json). They are charged once if the studies are combined. The population limits and the four-position analytical guarantees use different arguments. The programs check arithmetic and stated inequalities. They are not formal verification, empirical tests or evidence that these instruments exist.
