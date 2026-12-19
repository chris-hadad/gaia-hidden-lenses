# Power, coverage and limits of one small-ball test

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Rule and proof](SCATTER-TEST.md) · [Source conventions](SCATTER-SOURCES.md)
· [Component changes](SHARED-TEST.md) · [Competing
selection rules](SCREENING-RESULTS.md).

## Three projections, one potential decision

All 2,884 rows remain. The [two independent readings of the design](checks/angle/survey.py)
agree on the original order, the redshift coordinates, 20 survey
groups and both definitions of equality. The corrected and
heliocentric frames differ on 2,879 rows. The precision stores
4,160,170 entries. Inversion and the independent Schur calculation
agree, while simply slicing precision above .10 misses by over
247 in maximum absolute row sum. The same-key correlation exceeds
.20 for 124 pairs, or only 26 after cyclically shifting both noise
axes. This checks order without independently identifying every
axis. Preserve the source's intermediate count discrepancy of 100.

| Cancellation basis | Distinct values | First-member differences | Survey directions removed from differences | Components | Rank | Participating rows |
|---|---:|---:|---:|---:|---:|---:|
| [Candidate keys](checks/scatter/contrast.py) | 2,742 | 142 | 11 | 9 | 131 | 253 |
| [Corrected redshift](checks/scatter/contrast.py) | 2,647 | 237 | 16 | 4 | 221 | 414 |

There are 2,631 single, 82 double, 27 triple and two quadruple
keys. All 175 same-key pairs agree in both frames. Their 142
linearly independent differences include 11 directions that
can respond to survey levels. The largest absolute correlation
of two distinct fundamental cycles was about .997 **before**
whitening. Simply counting cycles as independent errors is
unsafe. A false match can defeat exact mean cancellation.
With a common arbitrary offset per candidate, a redshift
effect agreeing on both frames within each key disappears
identically. It cannot be calibrated by this statistic.

At fixed printed positions, equal corrected redshifts allow
more comparisons if the only difference in the radial
prediction comes from the known heliocentric prefactor.
Ignoring that factor adds about .00608 in squared whitened
miss on those cycles. The effect vanishes on candidate-key
cycles. Neither mathematical equality nor a small rounding
effect establishes a physical identity.

For the [smooth comparison](checks/scatter/contrast.py) use 97 knot columns
and 20 indicators. Empty intervals, sparsity and common
levels can reduce rank. Exact integer Gram elimination
finds **69** independent columns. The dimension left is
**2,815**. A separate normalized SVD has its last supported
singular value above .098. Forming full contrast covariance
and whitening it or computing the profiled precision gave
a relative Frobenius difference below $`10^{-13}`$. It was
also below $`10^{-13}`$ on both graphs. All three whitening
residuals were below $`10^{-11}`$. These checks retain
the full covariance including repeat correlations.

The issuer's [one-level likelihood](SCATTER-SOURCES.md#data-and-likelihood)
would leave 2,883 coordinates for a fixed shape on these rows,
with an additive term about 9.60248 in the reported
chi-square before the separate determinant contribution.
An artificial same-vector comparison reduced the quadratic
from 10.32428 to 10.15363 by removing the extra span.
Changing the SD by .93 scales the profiled term by
$`1/.93^2`$ and adds about .14514 to the integration term.
The actual producer fit diagnostics cannot be substituted
for either calculation.

## How much of a change?

One lower-tail opportunity, size .05. Both standard deviation (SD) conventions
are alternative calculations for the same cutoff. Tests on
the first two spaces would **replace** the smooth test.
The complete 2,884-coordinate oracle additionally knows
the mean. No empirical multiple testing took place.

| Projection | Squared threshold | Largest centered SD ratio at 80% power | Power at .93 | Power at 1/1.07 |
|---|---:|---:|---:|---:|
| Repeated keys | 105.56024 | .85502 | 29.99% | 27.35% |
| Printed ties | 187.59271 | .88693 | 43.46% | 39.47% |
| Smooth | 2692.72861 | .96729 | 99.994% | 99.974% |
| All with specified mean | 2760.22505 | .96767 | 99.996% | 99.980% |

For .93, ideal power goes from 79.9466% at rank 596
to 80.0069% at 597. For the reciprocal it goes from
79.9542% at 685 to 80.0066% at 686. A new coordinate
can always be ignored. Thus these are the minimum ranks
in the centered scale problem. At fixed $`r`$, the critical
SD ratio is $`\sqrt{c_r/F_r^{-1}(.8)}`$, with $`F_r`$ the
central CDF. The two ideal thresholds for squared miss
in the smooth design are 199.30 and 175.23 respectively.
Both lie in [the optimality range](SCATTER-TEST.md#power-and-optimality)
for an unrestricted direction of mean miss.

The printed cutoffs are descriptive. The mathematical test
uses the actual quantile. In the bounded rounded-outcome
version the smooth cutoff is just above 2691.7894 in squared
units. With the derivative, rounding and .001 mag bounds,
the squared miss costs at most **2.4872**, including correlated
signs. Both protections give power above **99.99%** for
.93 and **99.96%** for the reciprocal. On the two graphs
with bounded coordinate and outcome rounding and no extra
error, .93 gives at least 29.00% and 42.35% respectively.
The ideal centered ceilings still apply before rounding.

[Profile examples](checks/scatter/profiles.py). No fit to reported
magnitudes. In the continuous law, at .93, the .08 mag
step below .10 costs 1.494 units of squared miss. Coasting
and the matter-only model each cost below .0001. An arbitrary
.01 mag error added to the smooth and redshift bounds costs
at most 62.1864 units, still giving over 99.80% power.
But a .08 mag sine wave of period .04 in redshift costs
302.76 and reduces power to 27.05%. This is a stress on
an intentionally wrong mean, without a claim of a plausible
oscillatory cosmology. Among other checks are the wrong
prefactor, a quadratic mean and an artificial oscillation
in file order. These examples cannot certify the residual
mean or noise for real observations.

One proposed rule uses the smooth projection. With ten looks
on overlapping data and .005 per look, the marginal lower-tail
power on this projection for the same continuous example would
still exceed 99.77% at .93. Bonferroni does not require independent
looks. This does not repair unspecified earlier fitting,
selection between experiments, optional continuation or
a miscalibrated noise law.

## If the variance changes meaning

[Checks](checks/scatter/study.py) · [Decimal comparisons](checks/scatter/precision_check.py).

* **Only the total covariance is right.** Choose the lower
  SD .93 with probability .9 for the whole sample, otherwise
  choose the larger SD that gives exactly unit marginal
  variance. Conditional Gaussian draws now give about
  **89.99%** rejection at a centered mean, with the same
  full unconditional covariance. The fourth moments and
  dependence changed. A covariance matrix alone cannot
  control this probability.
* **Scale learned separately.** For the simple independent
  normal estimate we need 734 or 881 reference degrees
  of freedom to reach 80%. At 733 the .93 power is
  79.9676%, at 734 it is 80.0044%. The reciprocal gives
  79.9884% and 80.0178% at 880 and 881. At 25, power
  for .93 is only 14.15%. Ignoring this estimation and
  using the original quantile would give 40.12% false
  positives. A table of 25 complete simulated surveys
  would be a different experiment again.
* **Scale learned on this sample.** Normalizing the same
  residual to unit mean square removes every scale signal.
  Normalizing with the full centered vector in an isotropic
  model gives probability about $`5\,10^{-14}`$ of falling
  below the unadjusted cutoff at any common scale. These
  examples do not establish that the published estimator
  uses either formula.
* **Unknown variance deficit on the null.** Protect up
  to an integer number of lost units in whitened space.
  For .93 the last budget still allowing 80% power is
  **208** at zero miss and **205** for squared miss
  through 2.4872 in arbitrary directions. At 205 the
  continuous rule guarantees 80.26%. At 206 even the
  upper bound is 79.86%. For the reciprocal the last
  budgets are 183 and 180. The [annulus proof](COMPONENTS.md#a-converse-for-every-decision-rule)
  requires arbitrary loss directions **and** every target
  miss direction on the bounding sphere. The smooth class
  inherits the sufficient rule. It need not include the
  adverse sphere, so the converse cannot be transferred
  to that class. The release alone
  does not establish a suitable maximum deficit.
* **Fixed shared errors.** The nominal test can warn most
  of the time with no change at all in the local noise.
  See [the uniform failure and exact matching
  threshold](SHARED-TEST.md#what-if-the-shared-effects-stay-fixed).
* **Simulation check.** Out of 32,768 paired artificial
  draws, [the four alert counts](checks/scatter/study.py) were
  1,581 for the reference, 32,768 at .93 with zero miss,
  26,332 on the .80 boundary and 30,179 under central
  .99 retention on the null. The simulation occasionally
  exceeds a power guarantee or misses a rare failure.
  The calculation for the second case still allows misses.
  The analytic laws and independent numerical checks carry
  the probability claims.
