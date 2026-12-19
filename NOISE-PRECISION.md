# Numerical and physical limits of the calibration tests

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

The bounds use mathematical inequalities with numerical checks.
They assume ordinary stable floating-point evaluation as in
[the earlier comparison](ANGLE-PRECISION.md). The model uses
printed decimal coordinates and binary64 input precision.
Dot products through 2,884 terms are charged $`10^{-12}`$ times
the absolute product sum, doubled for residuals. Elementary and
normal functions are assumed accurate to ten units in the last
place here. No formal verification of those libraries. See also
[rank resolution](MATRIX.md#sensitivity-and-arithmetic) and
[the scalar variance check](MINIMUM.md#checking-the-units-and-numerical-margin).

## Joint variance bound

In [the simultaneous inequality](ROTATION.md#a-joint-variance-certificate)
take the final finite witness rows and divide each by its exact
length in the mathematics. This gives an exact positive
semidefinite correlation matrix regardless of projection error
during the search. The row norms are within $`10^{-9}`$ of one.
Normalize once more numerically. Dot-product error, square root,
division and the product of the two normalized rows together cost
less than $`10^{-11}`$ per Gram entry since the absolute dot sum
between unit rows is at most one. We do not assume the rounded
matrix with ones put on its diagonal is positive semidefinite.

Each normalized contrast has sum of squared coefficients below
1,137. The maximum absolute covariance row sum is below 8.17.
A kernel entry error of $`10^{-11}`$ thus costs less than
$`10^{-11}(1137)(8.17)`$ on each contrast product. Allow another
$`4\times10^{-12}(1137)(8.17)`$ each for evaluation of both
projected matrices, including the exact integer-to-decimal
weights. The relative inverse allowance below $`2\times10^{-8}`$
passes to both matrices because Schur multiplication by the
exact correlation is a positive linear map. The normalized
diagonals are below four. Cauchy–Schwarz on the two-sided
matrix inequality controls every off-diagonal as well.

The final decimal SD normalizations differ from the internal
ones by at most $`6\times10^{-12}`$ absolutely, with the
smallest above .01. Converting the two score columns before
subtracting them for the third column costs at most
$`10^{-14}`$ times the sum of their absolute values per entry.
The two original column norms are below 100 and the third SD
exceeds .01. Thus after normalization the additional Euclidean
error is below $`2\times10^{-10}`$, costing below
$`1.2\times10^{-7}`$ per quadratic entry using the same row
bound. Round each bound entry to seven places, costing at
most $`.000000051`$. The total is below .000001 per entry.
An extra diagonal subtraction .00001 covers the spectral
cost in three dimensions. The independent check sums the
energies of the contrasts multiplied by each witness column,
using precision solves. It agrees to within $`3\times10^{-15}`$
on the reference run. The decimal matrix minus the proposed
response outer product has a smallest eigenvalue about .000161
and passes exact rational positivity.

## Calibration in the original experiment

Rebuild the [ordered mean bounds](SIGN-TESTS.md) using
the original fixed proposals. Integer group sums vanish
before merging equal redshifts. Recheck the radial and
nonradial terms separately. The two integrations of the
original rivals use redshift and scale factor. Keep the
earlier $`10^{-10}`$ allowances per late magnitude and
acoustic ratio and the angular, density, curvature and
Gaussian integration allowances. The comparison uses
the *scaled* rulers. No numerical remedy for an incorrect
physical law is implied.

Let $`V`$ be the covariance of the five original test coordinates
and $`M`$ the reduced one after a calibration correction. Bound
entry errors in units of the **two original SDs** by $`10^{-7}`$.
The brightness term uses less than $`2\times10^{-8}`$ relative
inverse error and $`2\times10^{-12}(1137)(8.17)`$ on the
quadratic evaluations. The 13 by 13 acoustic block has minimum
eigenvalue above .001 and maximum absolute row sum below one.
The early covariance, in units of $`10^{-9}`$, has minimum
eigenvalue above one and row sum less than 1,400. In the small
blocks the dot, inverse and scale operations fit inside
$`10^{-8}`$ per normalized entry. The original coefficients
are the chosen finite test directions, with support proved
on those choices. Use decimal overlap targets in the
[rotation](ROTATION.md). The tiny subtraction on the
redshift comparisons is discussed below.

Require the remaining variances positive. Put
$`r_i=V_{ii}/M_{ii}`$. In the remaining SD units an entry
costs at most $`10^{-7}\sqrt{r_i r_j}`$. Its operator error
is at most $`10^{-7}\sum r_i`$. Divide by the smallest
eigenvalue of the rescaled $`M`$ less .000001 and multiply
by 1.0001 for an upper bound $`e`$ on relative covariance
error. This protects against cancellation that a
standardized eigenvalue alone would miss. For five
dimensions Gaussian divergence and Pinsker give a total
variation bound $`\sqrt{5/8}\,e/\sqrt{1-e}`$ from
$`x-\log(1+x)\le x^2/(2(1-e))`$ for $`|x|\le e<1`$.
The [twenty-four calculations](checks/noise/comparison.py) include
33,120 direct boundary checks. The variation costs are
below .000001 in these cases. Each admissible calculation
must fit inside .000004, also after any mixture allowance.
An independent .9999 retention after rejection absorbs
that size error at .05. The .00030 deduction includes
thinning, numerical probability error and rounding.
Keep the outer guard margins of .0001 SD and their
separate miss probabilities.

For the [uncertain reading](ROTATION.md#if-we-know-the-overlaps-only-approximately)
we recheck all the face increments and compute both norms
by triangular whitening and quadratic solves. Pad each
norm by .0001 and round upward to a multiple of .001.
The same relative perturbation bounds on $`V,M`$ and a
direct two-dimensional solve with absolute determinant
above .02 suffice here. Use the exact common coefficients
on the two moving coordinates, shared within each list.
The additional .00001 deduction includes the elementary
tail and norm arithmetic at this step.

## Redshift response

For the [four hypothetical vectors](REDSHIFT.md) integrate
the target to each endpoint separately on 100 uniform
panels with 16 Gauss nodes, widths below .025. Independently
sum across all positions in scale factor with 18 nodes.
Use the same disk and moment bounds as in the earlier
distance calculation. For fixed $`z`$ all increments are
positive. The first integral has relative error at most
$`10^{-11}`$ on 100 panels, including the endpoint and function
arithmetic. Since $`z>.0005`$, the ratio of the .0001 step
to $`z`$ is below .20. The logarithm in the finite differences
uses ratios near one. Allow $`10^{-10}`$ absolute per reported
shift component. The two routes agree within $`2\times10^{-15}`$.

The brightness absolute weight sums stay below 300 and
1,000. Each cross entry changes by at most $`10^{-7}`$ in
the unscaled units. The only nonzero overlaps have absolute
value below .5 and both affected original variances exceed
six. In the known-response comparison this adds under
$`1.7\times10^{-8}`$ per standardized entry. For the single
correction used across the family, the error of the chosen
correction is under our control. Its two coefficients are
the finite calculated ones. Only the two actual covariance
cross terms vary with evaluation error, at the same price.
The overall $`10^{-7}`$ initial budget covers these terms.
The new calibration does not change any mean support.

For a ceiling, profile offsets on the corrected law.
Recompute the effective precision by rank-one addition
and verify the two independent forward calculations
against direct whitening. The form with refitting uses
$`u^t R u`$, with $`R`$ the profiled operator. Test against
the explicit completed offsets using $`u^t P u`$.
The two full Gram calculations have a .00030 outward
diagonal allowance, **three times** the original charge.
In particular, for a normalized shift error $`e_u`$ we have
$`\|P^{1/2}e_u\|\le\sqrt{2884(1136)}\,10^{-10}`$.
This gives less than .0000003 on $`u^tPu`$ for
$`u^tPu<.35`$, apart from dot error. Each original full
bilinear product of entries below .20 costs less than
$`2\times10^{-12}(2884)(1136)(.20)^2<.00000027`$.
For an explicitly completed rival brightness vector of
norm below three after whitening, its overlap error is
less than .000002 including the prediction allowance.
The denominator in the additional Gram term exceeds .64
and its two numerator coordinates before division are
below .40. The total perturbation of that two-column
correction stays below .00002 in operator norm. The
original angle, acoustic and brightness allowances still
apply. The likelihood integral adds .00001 in probability.

For the mixture ceiling use the **profiled** formula
throughout, with the same pair. The offsets minimizing
the original two brightness columns and four proposed
response vectors are linear projections in the original
whitened metric. Use their normal-equation residuals
as in [the earlier offset analysis](SURVEY-PRECISION.md#relative-measurement-checks).
For a residual less than $`10^{-7}`$ before dot inflation,
both dot products cost at most
$`2\times10^{-12}(2884)(1136)(.20)`$ in each of 20
coordinates. The correction in whitened norm is bounded
by the Euclidean cost divided by $`\sqrt{.1225}`$, hence
below .00002. The resulting quadratic error in an
orthogonal projection is second order when both columns
are completed. When one column is unadjusted, allow
the full linear cost. Include .0002 in addition to
the original .0001 on every vertex before taking the
common matrix upper bound. The small computed **difference**
among vertex matrices alone does not establish an ordering
of the true matrices.

The [range check](checks/noise/scope_checks.py) re-evaluates the 16
completed brightness and response columns. The largest
absolute normal-equation residual is below $`3\times10^{-12}`$
before padding. All whitened brightness norms are under
three. It also checks the original score norms and small
covariance blocks used in these allowances.

## A uniform probability across responses

For [the combined test](checks/noise/hull.py), at the four vertices
check 5,520 nominal boundary contacts as in the
[original probability proof](ANGLE-RULE.md).
All contact maxima from the separate conditional
calculation are below .0499994. Minimum slope exceeds
.044. Absolute corner correlation below .731. At a
credited contact the moving-face SD exceeds .97, its
absolute correlation with the other face is below .08,
and the probability exceeds .04999. Thus the log
tangent coefficient divided by twice the SD is below
five, using $`.399/\sqrt{1-.08^2}`$ on the partial
derivative. Keep the .00001 outward threshold allowance,
the residual checks and the normalized Hermite tail
bounds of the original calculation.

Take a .99999 multiplier on each conditional SD, ignore
slope differences below .000001 and deduct .00000001
from each lower half-normal penalty. The formula uses
positive differences in both slope denominators. Cap
the penalty at .02, ignore the tail past four SDs and
take left sums of width .025. Recheck at .0125. Also
calculate widths directly and integrate a lower survival
sum with step .00002. The 518 and 446 credited rows
pass with more than .000001 reserve at each vertex in
both checks. The smallest initial savings exceed .001139
and .000605 respectively.

The [interpolation argument](REDSHIFT.md#between-the-four-cases)
applies to the computed matrices first. Each is positive
definite. The measured diameter in the whitened metric
is below .000429. Add .000001 to that computed diameter
for numerical evaluation of these small matrix operations.
Apply the entry error comparison to the interpolated law
separately. The maximum vertex ratio bounds each marginal
ratio for any mixture. A common lower bound on standardized
eigenvalues also passes to the mixture by adding the
inequalities against the respective diagonals. The diameter
and entry errors together fit under the .000004 limit.
The independent integration checks the full main event
at Hermite orders 15, 31 and 61 with direct integration
of the two remaining directions. The last two differ by
less than .00000016 in all five checks. The guarantees
use the analytic strip bounds.

Even the rounded joint guarantee .80004 would survive
only a very small *additional* general perturbation by
the earlier sufficient total-variation argument. If every
law changes by at most $`\delta`$, independent retention
$`.05/(.05+\delta)`$ gives power at least
$`(.80004-\delta).05/(.05+\delta)`$.
A value below $`.00004/17`$ suffices to preserve .80.
We have no observational evidence for this accuracy. No
conclusion about the actual sign of dark energy evolution.
