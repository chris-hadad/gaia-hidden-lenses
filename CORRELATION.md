# When shared noise changes the decision

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Forecast](FORECAST.md) · [Joint decision](JOINT-TEST.md)
· [Additional tests](checks/additional.py) · [Proposals](proposals/candles/alternate-laws.json)

**Known correlations can change what is measurable.**
Couple the noise of the .295 acoustic volume measurement
to that of the .05 **minus** .50 magnitude contrast.
Change no marginal variance. These are hypothetical
covariance laws. We did not estimate any of the
correlations from data. The direction and ±.80 stress
were specified before access. The ±.20 comparison
was prompted by the closeness of the coupled-ruler
result to the planning threshold.

| Matter measurement | Known correlation | Guaranteed power | Ceiling on power |
|---|---:|---:|---:|
| .00225 SD, fixed ruler | −.80 | 81.64% | 83.38% |
| .00225 SD, fixed ruler | 0 | 77.88% | 78.31% |
| .00225 SD, fixed ruler | +.80 | 83.64% | 87.67% |
| Two densities, varying ruler | −.80 | 83.39% | 85.10% |
| Two densities, varying ruler | −.20 | — | 79.65% |
| Two densities, varying ruler | 0 | 79.38% | 79.74% |
| Two densities, varying ruler | +.20 | 80.21% | 80.54% |
| Two densities, varying ruler | +.80 | 85.27% | 89.33% |

A dash means the upper bound alone settles the question.
The score choices may differ between rows. In particular,
a test intended for **known** +.20 cannot be used just
because this value would help. The unmeasured cross block
remains a limitation of the baseline forecast. A symmetric
decrease in conditional noise need not give a symmetric
answer because the correction to the conditional
**mean** changes sign with the coupling, and the full
rival is refitted.

For comparison, keep the block-independent noise and
allow a step of either sign through .10 under **both**
the turn and its rivals, with no added absolute distance.
These brackets use [the same step convention](SHAPE-TESTS.md#independent-absolute-distance-and-step-stress).
These are bounds on **optimal worst-case power**.
Each test must keep false alarms at or below 5% for
every permitted null shift. Its power guarantee is the
minimum over target shifts. The lower bound protects
the full interval. Each upper bound uses one feasible
adverse pair.

| Maximum step per side | Fixed ruler, .00225 matter SD | Varying ruler, two densities | Fixed ruler, exact matter |
|---|---:|---:|---:|
| .004 mag | 67.88–71.43% | 69.14–71.65% | 69.95–71.78% |
| .010 mag | 54.71–57.04% | 55.65–57.25% | 56.28–57.37% |

At a particular target bias, power can exceed the
upper end of a worst-case interval. For example, in
the first .004 mag case, the same test achieves at
least **77.00%** at the positive target endpoint.
Subtract its three charged losses from the second
endpoint probability in [the full output](checks/README.md#the-candle-forecast)
under `matter-step-0.004`. At another allowed target
shift even the best rule is limited to 71.43%.

## Covariance in the full rule

With selectors $`a`$ for volume and $`v`$ for the contrast,
let $`B,C`$ be the acoustic and candle covariances.
Add cross block

```math
 \rho\, (Ba)(Cv)^t / \sqrt{(a^tBa)(v^tCv)} .
```

The joint covariance is positive definite for
$`|\rho|<1`$ because only the selected unit directions are
correlated after whitening. Use that law on both axes
of the [joint test](checks/wedge.py), including every rotated
threshold, guard variance and conditional error bound.
The varying rising cuts differ only on a candle score
and the matter reading, still mutually independent.
The varying falling cuts differ only on one auxiliary
direction. Recompute the conditional variance of the
base score in each case. The [upper calculation](checks/candles.py)
uses the same rank-one correction to the full precision.
The offset is always arbitrary.

## Why a positive volume coefficient can be safe

There is an exception to the nonpositive acoustic weights
in the [decreasing reduction](SHAPE-TESTS.md#decreasing-density).
The negative-correlation cases use a **positive** volume
coefficient. The following check is required in each.
Write $`t=1.295`$, $`z=t-1`$, and use the transformed
$`m=.28`$ coordinates with the same pivot level $`u`$.
Compare to its constant profile. At $`t`$ the excesses
$`D`$ in transverse ratio and $`E`$ in radial ratio are
both nonnegative. By concavity of $`V=(zM^2H)^{1/3}`$
the excess in volume is at most

```math
 \tfrac23 D + \tfrac{1.35z}{3} E.
```

Indeed $`M\ge zH`$ on the reference curve, while
$`(M/(zH))^{2/3}\le [(A(t)+u)/(A(1)+u)]^{1/3}<1.35`$
for $`u\ge-.00002`$. The gradient components give the
stated coefficients.

For a later node $`x\le1.934`$ the radial excess is at
least $`R_x E`$ with $`R_x=.99(t/x)^{9/2}`$. To see it,
lower the level from $`u`$ to the actual transformed
density at $`t`$ and compare derivatives at $`x`$ and $`t`$.
The ratio is $`[(A(t)+v)/(A(x)+v)]^{3/2}`$ along this
segment. This is at least $`R_x`$ since $`v\ge-.0001`$
and $`A(s)=.28s^3+.00009s^4`$. The ratio increases with
$`v`$. At the common lower comparison $`v=-.0001`$ the
coefficient after extracting $`s^3`$ is between .2799
and .2802. Later density is no larger, so the
actual height excess can only increase. Integration gives
a later transverse excess of at least

```math
 D+J_x E,\qquad J_x=.99\,t\,[1-(t/x)^{7/2}]/3.5 .
```

The same comparison also holds when one lowers one
constant level to another over the whole curve.

The [checker](checks/falling.py) requires
$`-\sum w_{M,x}>2w_V/3`$ and
$`-\sum(w_{M,x}J_x+w_{H,x}R_x)>1.35z w_V/3`$.
All other acoustic coefficients are nonpositive.
Thus even the full signed acoustic score is at most
its constant-profile value. The auxiliary lower bound
remains monotone. For the between-node curvature check
use **all** negative-weight contributions in the magnitude
bound before the volume subtraction. The volume itself is
convex as a function of constant level. Its factors are
log convex by integration and Hölder, and the geometric
mean preserves log convexity. The subtracted volume
therefore adds no positive second derivative. These
inequalities are homogeneous under the common ruler scaling.
