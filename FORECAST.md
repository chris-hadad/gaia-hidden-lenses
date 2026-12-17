# What an uncalibrated distance curve adds

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**Relative distances remove the exact ambiguity. They
fall short of 80% power with the assumed noisy
density calibrations.** The ideal combined experiment
could reach the goal with sufficiently precise, independent
low-redshift information. The case is sensitive to
millimagnitude errors. This forecast does not fit any sky measurements.

[Target and measurement design](CANDLES.md) · [Public inputs](REFERENCES.md#relative-supernova-distances)
· [Exact subsets](SUBSETS.md) · [Physical bounds](SHAPE-TESTS.md)
· [Joint test and limits](JOINT-TEST.md) · [Adverse biases](SYSTEMATICS.md).

![Forecast power. The first two cases stay below 33%. The three calibration designs with noisy density measurements lie just below 80%. Exact matter information just clears the goal. All six intervals are tabulated below.](power.png)

## A forecast at 22 knots

Use **one** common-covariance Gaussian observation of the
[13 acoustic ratios](REFERENCES.md#which-coordinates) and the relative
parts of 22 distance moduli. The unknown absolute magnitude
removes one direction. No central distance from the
release enters the calculations. Use a flat background,
the fixed turning target, nonnegative matter and
radiation and a separately conserved positive residual.
Require false alarms at most 5% for **every** smooth
nondecreasing or nonincreasing residual, including
constants and unrestricted rates of change. The parameter
$`m`$ measures physical matter in reference units. The
present expansion rate floats. Use the point operator,
v2.6 acoustic errors and the released candle covariance
as a planning law. The two surveys' errors are assumed
independent unless varied explicitly.

**Optimal power is bracketed by an actual test and a
limit on any test.** Every row is a separate experiment.
Bounds on percentages round outwards. The gap between
the two columns is not a statistical uncertainty.

| Matter information and drag ruler | Achievable at least | No higher than |
|---|---:|---:|
| $`m`$ in [.28,.31], fixed ruler | 11.11% | 11.36% |
| $`m`$ in [.288,.31], fixed ruler | 32.05% | 32.50% |
| Independent $`m`$ measurement, SD .00225, fixed ruler | 77.88% | 78.31% |
| Two correlated density readings, fixed ruler | 77.87% | 78.29% |
| Same two readings, ruler changes with both densities | 79.38% | 79.74% |
| Exact $`m=.30`$, fixed ruler | 80.34% | 80.54% |

The last four rows work for **both** matter bands.
The guarantees cover the wider interval. The two upper
witnesses also lie in the narrower one. The coupled ruler
uses $`147/r_d=(m/.30)^{.23}(b/.02244)^{.13}`$ and the
[recentered covariance](CANDLES.md#physics-and-models-of-the-error)
of two physical densities. These are illustrative laws.
No CMB angle, empirical prior validation or measurement
of a crossing in the Universe.

**Why two rivals?** In the coupled experiment the
individually fitted examples give distances 3.22734
and 2.59450 in noise units. The simple tests against
each would both exceed 80%. A weighted likelihood
comparison against **other**, slightly farther examples
at $`m=.29816231`$ and .30042246 bounds the power of
one rule against both by .797335. These rival shifts
have a negative cosine, about −.084. A test must limit
false rejections in quite different directions. Simply
taking the lesser of two individual ceilings misses this.

## What breaks the ambiguity?

The [earlier acoustic copy](MATCH.md) prevents
any gain over the 5% level in the uncalibrated acoustic
experiment. Candles alone can be reproduced even with
exact matter by multiplying the target squared expansion
rate by 1.12 and compensating in the residual. The
inverse rate and all luminosity distances acquire one
common factor, hidden by the intercept.

But [two particular triples](SUBSETS.md) of relative
distances exclude every decreasing history. Two of the
radial ratios exclude every increasing one. All 35
predictions cannot be copied together. Which observations
matter at finite precision is a different question.

* With the .00225 measurement, dropping just .05 and
  .10 lets a decreasing rival cap power at **51.81%**.
  Keeping only the first five knots instead caps it at
  **60.22%**. Thus neither end should be treated as an
  independent solution. With only the early curve and
  one exact .510 contrast, the [earlier obstruction](ONE-MORE.md#two-stronger-negative-controls)
  also applies in the absence of matter information.
* With no matter calibration, even **perfect acoustic
  ratios** plus the original candles leave a ceiling
  of **75.81%**. The .309 construction preserves exact
  equality of the acoustic coordinates during smoothing,
  converging in the positive-noise candle coordinates.
  Fixing an arbitrary magnitude zero would instead
  suggest 92.69% against that single rival.
* Holding the acoustic errors fixed and shrinking only
  candle SDs to 2.5% of their present values still gives
  an upper bound of 79.82% in the broad band. In the
  narrower band 11.6% retained SD still gives at most
  79.61%. These are necessary prices, not sufficient ones.

## Precision prices

Divide **both** distance blocks' SDs by the common factor
$`f`$, retaining correlations. The first column of numbers
is a factor still insufficient. The second is sufficient.
Monotonicity follows by adding independent Gaussian noise
to recover any less precise experiment. Improving
everything together and leaving an external calibration
unchanged are different designs.

| Calibration | Factor still insufficient | Sufficient factor |
|---|---:|---:|
| No reading, .28 floor | 5.4076 | 5.414 |
| No reading, .288 floor | 1.911 | 1.917 |
| .00225 matter SD also divided by $`f`$ | 1.020 | 1.026 |
| .00225 matter SD unchanged | 1.021 | 1.028 |
| Coupled ruler, density SDs also divided by $`f`$ | 1.003 | 1.008 |
| Coupled ruler, density SDs unchanged | 1.003 | 1.008 |

The [.28 endpoint](proposals/candles/rivals.json) uses a single feasible
rising rival. All other exclusions use the [two-rival
bound](proposals/candles/pairs.json). All sufficient factors use
[verified tests against the entire union](checks/replay_bins.py).
The refinement points were chosen on synthetic predictions.
No observational selection.

### If only one thing can improve

With the independent .00225 reading, cutting **only candle**
SDs by 4% suffices. A 2.9% cut fails. In the same comparison
a **7.5% acoustic** reduction still fails and 12% suffices.
For the coupled ruler, 1.2% and 5% respectively suffice,
while .4% and 1% respectively fail. The assumed density
precision stays fixed. See [the single-block tests](proposals/candles/channel-cases.json).
The scientific value is conditional on preserving biases
and the relative noise geometry. A percentage is not an
observing cost.

Keeping both distance blocks unchanged, an independent
$`m`$ SD of **.00082** suffices, while **.00115** is still
too large. This is a fixed ruler. It would be misleading
to put a more precise density prior into an arbitrary
early universe or to equate it to a late-time determination
of $`\Omega_m`$.

## What a low-redshift anchor must do

Add an **independent** absolute measurement of the
transverse distance at .05, divided by the target value.
Keep the .00225 matter measurement, fixed ruler and
all original random errors. Allow an unknown additive
magnitude step through .10. The step may have either
sign and differ under each hypothesis. The anchor must
have no part of this error and no shared calibration
noise. With the stated Gaussian law these are outward
bounds on the needed precision. For each error allowance
we maximize the **worst-case power** over permitted
target biases, subject to at most 5% false alarms for
every null history and every allowed null bias.
An upper bound on this guarantee can use a single
adverse target shift. Other shifts can be easier.

| Maximum absolute step | Sufficient anchor SD | Worst-case power at least | SD too large for the guarantee | Worst-case power at most |
|---|---:|---:|---:|---:|
| Zero | 2.70% | 80.02% | 3.50% | 79.95% |
| .004 mag | 1.25% | 80.37% | 1.90% | 79.65% |
| .010 mag | .94% | 80.22% | 1.20% | 79.48% |

These are not precise cutoff estimates. In the last two
rows one adverse shifted pair suffices for the exclusion.
The guarantee uses the full signed uncertainty. A
recalibrated copy of the same supernova data would not
supply this independent channel.

## What could overturn the decision?

* **Bias.** All ceilings in this paragraph refer to
  the best worst-case power over the indicated class.
  With no absolute anchor and a step of up to .004 mag,
  that guarantee is at most 71.43% for the .00225 matter design,
  71.65% for the coupled ruler and 71.78% even for
  exact matter. A 5% reduction of candle noise still
  leaves a ceiling of 75.14% in the first design.
  The smooth drift and independent-per-knot stresses
  are different. In the first design the ceilings
  for .004 and .010 mag are 79.81% and 75.16% for
  drift, 48.61% and 13.08% for the box. Removing
  that trend entirely as a nuisance caps power at
  46.87%. The [sharp .01184 mag obstruction](SYSTEMATICS.md)
  concerns the separate no-matter-reading design.
* **Noise.** Under the alternative DESI paper errors,
  power lies between 78.37% and 78.79% with the
  independent matter reading. In the coupled case
  the interval **79.80–80.15%** straddles the goal.
  We cannot resolve its side from these bounds. The
  published variance discrepancy exceeds rounding.
  Do not average the versions. Changing the assumed
  correlation between the chosen candle contrast and
  volume to +.8 or −.8 moves the .00225 decreasing
  example's refitted distance from 2.588 to 3.141 or
  2.822. [Separate tests with these known correlations](CORRELATION.md)
  attain over 80% in both cases. With the varying
  ruler even +.20 suffices, while −.20 still fails.
  These are assumed couplings. A larger ceiling by
  itself cannot establish a guarantee.
* **Response.** Under the stated positive midpoint
  average and the same covariance, the coupled pair
  still bounds power by 79.92%. This tests one
  alternative to evaluating the curve at the nodes.
  The [two smooth examples](SYSTEMATICS.md#what-could-change-inside-a-bin)
  and [normalization behavior](CANDLES.md) show why
  a general result needs the actual response. The
  [first edition's acoustic windows](WINDOWS.md)
  can change exact feasibility too.

The published comparison includes 94 single-rival comparisons
with both signs, 16 two-rival ceilings, 18 whole-family
tests, 11 further comparisons changing a single distance
block and the full subset census. The [additional
analysis](CORRELATION.md) checks 13 more tests and six paired
ceilings for calibration steps and known correlations.
The trials reuse the
same design. They are neither independent datasets
nor p-values. [Numerical verification](checks/README.md#the-candle-forecast)
· [Research history](PROVENANCE.md).
