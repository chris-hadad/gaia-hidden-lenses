# Reproduce the satellite tests

[Study](../../TWO-VIEWS.md) · [Power calculation](../../JOINT-LIGHT.md) · [Paired systems](../../RIVALS.md) · [Gaia guide](../../README.md)

Run these commands from the top of the Gaia branch. They read only local synthetic inputs. No downloads, catalogue, actual survey measurements or network connection are needed. Leave the directory structure intact. Each script is intended to run by file name.

## The eleven examples

Python 3.10 or newer, standard library only.

```sh
python3 -BS checks/two_views/viewcheck.py
python3 -BS checks/two_views/test_views.py
python3 -BS checks/two_views/draw.py
```

[The calculation](viewcheck.py) checks the [example file](examples.json) against its expected SHA-256, solves for the physical emission phase, computes both gravitational images and adds their absolute magnifications and weighted positions. It constructs the exposures, applies the two responses and evaluates the record distances using the conditional innovations of a correlated Gaussian process. It checks the tabulated distances, the stated orbital velocities and membership of both individual satellite opponents in the allowed family. [Nine tests](test_views.py) cover the clocks, directions, missing and altered inputs, noise, phase and image calculations. [The figure check](draw.py) regenerates the printed plot and checks the four embedded models and their fixed and fitted noise distances.

To inspect the SVG or the calculator inputs, redirect one of these commands to a **new** file.

```sh
python3 -BS checks/two_views/draw.py --svg
python3 -BS checks/two_views/draw.py --data
```

The [offline calculator](../../two-views.html) recomputes the displayed brightnesses from the two physical models. It uses stored distances and a normal distribution approximation for the power display. The command-line percentages are rounded. An output of 100.00000% does not mean certainty. Power for two fully specified predictions is different from the bound for a whole family of rival directions.

## Which systems are in the file?

| Key | Question | Expected distance, roughly |
|---|---|---:|
| crossing | Can the two fixed models predict different peak times? | 72.9434 |
| late | What if both schedules see only a slowly changing wing? | .24383 |
| velocity | Can both sources have identical orbital radial velocities? | .04340 |
| overlap | Can the two satellite windows cover both peaks and still leave an ambiguity? | 1.67052 |
| known | The same overlap example with equal known source levels | 3.79751 |
| single | A single star against a star with a .515 solar companion | .06288 |
| brighter | A strong peak with unit source light and identical instrument response | 1.69699 |
| half_year | A broader refit of the crossing with an unknown light mixture | 5.28123 |
| short_period | The refit with a shorter source orbit allowed | 3.75102 |
| only_k2 | Opponent for K2 alone under the angular test | 5.66445 |
| only_spitzer | Opponent for Spitzer alone under the angular test | 3.38285 |

Each pair supplies two physical descriptions, coefficient differences for the detectors and expected channel norms. For the last two examples it also gives the trajectory angles and the signed additional detector offsets. Those examples use **one** satellite channel. The other nine use all the reports. These checks reproduce the exhibited records and their implications. They do not repeat a search for the closest physical stars or establish that any pair is likely.

### Units and conventions

* Time is barycentric in days from JD 2457560.5. The observer’s projected position is in au. The line-of-sight coordinate is positive toward the star. At a reception time plus the projected light time we have the barycentric arrival time.
* In each star description, `affine` gives the constant part of the unlensed separation in Einstein units before the orbital and observer terms. `velocity` is per day. The lens is at the negative of this line times `theta`, minus its parallax `lens` times the observer position. Angles and parallaxes are in milliarcseconds. `q` is the ratio of relative parallax to `theta`. The source parallax is `lens - theta*q`.
* In `orbit`, the three coordinates of `first` and `second` are the physical cosine and sine coefficients in au. The constant eccentricity offset is absorbed in the origin. `a` is the primary semimajor axis, `comp` the companion mass in solar units for unit primary mass, `period` is in days and `phase` and `delta` are in radians. Solve the [emission clock](../../RIVALS.md#the-source-clock). A zero semimajor axis means no reflex displacement.
* `blend` gives two positions, two proper motions per year, parallax and relative flux of another star in the scan aperture. The same mixture sets the centroid and its associated light. `g_scale`, when present, is the primary flux in that aperture under each hypothesis.
* `left` and `right` are source scales multiplying the magnification **excess** in each photometric channel, with unit scale for positions. Apply half the coefficient vector `difference` on the left and its negative half on the right. When present, `offsets` are additional flux corrections subtracted on the left and added on the right. A common baseline cancels. The chart adds six units before the fitted differences. The individual opponents can use a level of twelve.

## The instruments

All times and coefficients here describe an artificial experiment. The [survey papers](../../REFERENCES.md#two-view-photometry) motivate the scales.

For Earth, K2 and Spitzer use circular periods of 365.25, 372.5 and 373 days. The radius in au is the period in years to the power 2/3. At day 93.6 the angles are 90°, 37.3° and −4.4° in this convention. Project at ecliptic latitude −5°. For the synthetic sky scanner use Earth’s angular rate at 1.01 times the radius. Include reception delay. Integrate the modeled light and scan coordinate with a three-point Gauss rule.

| Channel | Retained visits | Duration per report | White noise SD | Correlated noise SD | Correlation days |
|---|---:|---:|---:|---:|---:|
| Ground | 575 | 110 s | .018 | .004 | 3 |
| Scan | 58 | 44 s | .32 mas | .12 mas | 10 |
| G-like light | 58 | 44 s | .04 | 0 | — |
| K2 | 2,938 | 29 min | .20 | .02 | 2 |
| Spitzer | 28 | 180 s | .05 | .02 | 2 |

Each light band has its own reference source unit. Conditional on delivery, errors are jointly Gaussian and independent across channels. Within a channel the covariance at two times is the correlated variance times the exponential of minus their absolute time difference divided by the correlation time. Add the white variance on the diagonal. The two-minute clock allowance in the angular experiment shifts the predicted sky signal only. The recorded pointing and background columns, drift design, masks and covariance stay fixed.

* Ground visits are on days −110 through 110 in four seasons starting one year before the central season. The scan gives eight pairs each year. K2 has 1,290 and 2,022 equally spaced centres on days −59.40 to −33.06 and −29.18 to 11.94. Spitzer has days −1 to 29. [The clock generator](viewcheck.py) specifies every mask and angle.
* Apply independent levels and linear trends per ground season, in the Spitzer window and in each of three K2 segments. Split at the downlink interruption and day zero. Within each segment time is centred at its mean and divided by the span. Add three pairs of sine and cosine columns at multiples of the roll phase and one background column. The roll period is approximately 6.5 hours. [The design matrix](camera.py) gives the exact functions.
* Systematic errors depending on unobserved light, a luminous companion, different pointing or an uncalibrated velocity reference can change the result. The model does not certify any detector or observing opportunity.

## Check the whole angular family

For the [joint bound](../../JOINT-LIGHT.md), use NumPy and SciPy in addition to Python. Tested with Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1. Allow several minutes on a laptop. In a POSIX shell, for one numerical thread,

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python3 -B -W error checks/two_views/certify.py
```

[The verifier](certify.py) constructs the filters from [the sky geometry](sky.py) and [the correlated fit](camera.py). It uses a [second implementation](alternative.py) of the clocks, noise and design. At each angle interval it computes extreme light predictions, verifies the size and power margins and recomputes the worst error probability over both signs. Expect **43,200 comparisons**, minimum power about **.84430**, and about **.83512** after a further reduction of .05 in every margin. Floating-point differences are possible. If a check fails, inspect the geometry, data integrity, software versions and error assumptions before relying on a value.

[Source credits](../../REFERENCES.md#two-view-photometry) · [Contributions](../../AI-ASSISTANCE.md) · [History](../../PROVENANCE.md)
