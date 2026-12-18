# Numerical limits of the angle comparison

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Design](RULERS.md) · [Angle simulation](HIDDEN-DISTANCE.md) ·
[Ceilings](RIVALS.md) · [Whole-family tests](SIGN-TESTS.md) ·
[Sharpening](SHARPENING.md)

The small upper bound on the value of the free angle uses its
own [rational inequalities](checks/angle/simulation.py). The **power brackets**
are analytic inequalities with numerical evaluation. They use the
printed decimal problem, binary64 entries of the supplied precision,
round to nearest, stable dot products and standard elementary and
normal functions accurate to ten units in the last place on the
ranges used. No formally verified floating-point library or
observational coverage is claimed.

## Integrals

* [Earlier argument](PRECISION.md). We split the late
  interval at every position, jump and point height. Through
  $`x=3.4`$ on cells of width at most .025 use radius .08 around
  the midpoint. The ratio is at most .15625. The inverse square
  root has modulus below 4 in the ranges of the finite proposals.
  On the longer first cell of width .10 the level is constant
  and at least .41. Radius .25 works and the ratio is at most
  .20. Use 12 or 16 positive Gauss nodes. Independent scale-factor
  integration uses 18 on redshift widths through .02. Keep the
  redshift difference before adding one, and in scale factor
  divide it by the endpoint product. The [moment checks](checks/angle/accuracy.py)
  use exact fractions. The worst moment residuals through degree
  $`2n-1`$ are below $`1.6\times10^{-15}`$.
* For the distant distance integral use 16 nodes on panels
  whose width is below .04 times their left endpoint. On the
  disk of radius .12 times the midpoint, positive monomials
  through degree four change by less than .574 of their central
  value. The analytic turn's log changes by less than
  $`(2.7+3.6/3.33)(.12/.88)<.516`$. The rising distance bound
  has one extra constant term of size at most .0013 in
  absolute value if the quartic is expanded, with the cubic
  already above 10. The inverse square root and its cube thus
  have convergent Taylor expansions at a ratio below 1/6.
  Control the derivative integrals in the same way after
  multiplying by a polynomial of degree at most four. The
  absolute quadrature error in a panel **average** with
  Taylor envelope $`M\rho^j`$ is at most
  $`M(10^{-14}+3\rho^{32})/(1-\rho)`$ by positivity and
  the checked moments. Equivalently take $`M`$ as a fixed
  multiple of the center height for the distance terms.
  The 16-node measured moment bound is below $`2\times10^{-16}`$.
* [Both horizons](checks/angle/horizons.py) integrate in $`a=1/x`$ from zero.
  Use 32 panels and 16 nodes. For constant $`e`$ the factors
  under the square root are $`.00009+ma+ea^4`$ and
  $`3(1+3ba/(4\omega_\gamma))`$. On a circle of radius .0001
  their real parts stay positive. The Taylor ratio is below
  .15. The analytic target's noninteger power at the origin
  need not be continued across zero. Its contribution relative
  to the background is below $`10^{-15}`$ on this interval,
  using $`q_T\le.69991\exp(3.6)/1061^{2.7}`$ and $`A\ge.28x^3`$.
  At $`q=0`$ the [closed antiderivative](checks/angle/accuracy.py) checks
  all 150,851 nodes of the density grid. The [other calculation](checks/angle/independent.py)
  integrates the sound distance in $`x`$ in successive factors
  of four, includes the remaining reciprocal tail, and integrates
  between the two epochs separately.
* For the slope examples split the log-coordinate interval at
  every envelope switch and into widths through .02. Each piece
  is constant or a power of $`x`$ of exponent between −6 and 6.
  On a complex disk of radius .08 in log coordinate, relative
  changes in each exponential term are at most
  $`\exp(.48)-1<.62`$. Ratio at most .125 with 16 nodes.
  An adaptive integral in scale factor checks each result.
  Shrink both ends by .00001 conditional angle units before
  computing a dependence radius.

Allow $`10^{-10}`$ per late magnitude difference or acoustic
ratio, $`10^{-10}`$ on dimensionless distances and $`10^{-8}`$
Mpc per radius. The latter two allowances include panel sums,
inputs to the elementary functions and the tiny correction at
the origin. For the late cumulative sums there are fewer than
3,000 additions of positive increments. Use the same
$`10^{-10}`$ relative envelope on finite reference heights,
integrals and their cubed-height contributions. These charges
are intentionally much larger than the differences under
independent integration. They concern the evaluation of
specified finite curves, never the error of a physical fit.

## Upper bounds

Use the actual freely chosen rival offsets and exact full
precision for the completed differences. The [second route](checks/angle/independent.py)
whitens the recovered covariance and fits the indicator design
by least squares. It reads the release covariance in its
native order. The primary calculation transforms both axes
to canonical order. One path conditions on the two densities,
the other whitens the original three-dimensional block.

The [precision check](checks/angle/survey.py) bounds the largest eigenvalue
of the supplied precision by 1,136, its smallest from below by
.1225 and the relative inverse error by $`1.86\times10^{-8}`$.
Use $`10^{-12}`$ times the absolute dot sum for a dot through
2,884 terms and twice that for matrix residuals. Completed
brightness entries have magnitudes under .20. The joint
brightness error after whitening is at most
$`\sqrt{2(2884)(1200)}10^{-10}`$ in Frobenius norm.
Full quadratic products incur at most
$`2\times10^{-12}(2884)(1200)(.2)^2`$ per entry. On the
finite joint comparisons the angular difference error is
below .000002 standardized units per rival. For example
each total distance exceeds 13,000 Mpc so the two radius
errors give less than $`2\times10^{-6}`$ after scaling by
$`100/\sigma`$. In the actual [dependence stress](checks/angle/pressure.py)
the division by $`\sqrt{1-\rho^2}`$ costs at most 5/3 and
only acoustic directions are coupled. The conditional
mismatches in these Gram calculations are small. Charge
.00010 on each Gram diagonal for accumulated effects.
For a whitened two-column perturbation of norm $`e`$ and
signal norm below 6 the Gram change costs at most
$`e(12+e)`$. A positive semidefinite upper Gram gives a
more informative experiment by the [contraction argument](CALIBRATION-PRICE.md#excluding-every-weighted-comparison).

Use [the rotated positive-part integral](JOINT-TEST.md#integration-for-either-sign-of-the-correlation)
with 4,096 Simpson intervals on [−7,7]. Check both
horizontal lengths below four, sum below six and perpendicular
height above .3. The fourth derivative bound 20,000 costs
less than $`2.2\times10^{-7}`$, with tails below
$`2.7\times10^{-12}`$. Charge an additional .00001 to the
evaluated probability including these errors. Both other
conditionings must agree. Report the upper endpoint only
as a ceiling. The [two changes of target distance](checks/angle/distance_price.py)
have at least .001 Mpc slack at the stated band edges.

## Continuum of the two densities

Two baryon guards and the prescribed matter range leave
$`[.28,.31]\times[.021815,.023065]`$. Define $`f`$ and $`\eta`$
as in [the support proof](SIGN-TESTS.md#both-densities-at-once).
The integrated scales used in the upper support use $`q=0`$
at drag and earlier. For any admissible early history each
inverse radius changes by a factor at most
$`\sqrt{1+2/(.28\cdot1061^3)}<1+4\times10^{-9}`$.
So do the scale and horizon ratio in either direction
as appropriate. In the rising bound, the largest absolute
secant slope is below 1,250, $`f<1.06`$, $`k<1400`$, $`H<17`$,
$`\eta<100`$ and $`|D(m)|<.06`$. The total correction costs
less than .00003. With decreasing acoustic weights the
zero-residual approximation is already conservative.
All range bounds include the reference band endpoints.
Monotonicity of $`f`$ follows from the scaled powers or
the integral of $`(a+(R+ea^4)/m)^{-1/2}`$ times the loading
factor. The largest and smallest scales are protected
by using the appropriate ends of the rectangle.

The density grid has spacings .00005 and .000005 respectively.
For either variable $`v`$ and either radius, the absolute
first and second derivatives divided by the radius are
bounded by $`.5/v`$ and $`.75/v^2`$, by integrating the positive
weights. Thus $`|f'|\le f/v`$, $`|f''|\le2.5f/v^2`$ and
$`|(\sqrt{\eta})''|\le1.25\sqrt{\eta}/v^2`$. For the maximum
of the linear secants in $`f`$ and either linear piece of the
tail correction, bound each smooth branch separately.
The suprema of absolute pure second derivatives are below
$`7500/v^2`$. For the tail part use $`|D'|<2`$ and $`D''=0`$
on each branch. There is no need to interpolate across an
unbounded second derivative at a change of active branch.
Every smooth branch is bounded by the endpoint maximum
plus its own remainder. Apply in each direction. The total
upper interpolation cost is at most

```math
\frac{7500}8
 \left[(.00005/.28)^2+(.000005/.021815)^2\right]
 <.000081 .
```

The falling minimum at fixed $`u`$ needs only matter interpolation.
Here $`L<200`$ and the rescaled $`f`$ is below 1.06. The linear
density terms contribute no curvature. The error is at most
$`2.5(1.06)(200)(.00005/.28)^2/8<.000003`$, inside the
existing .00002 charge. The .001 spacing of the pivot
integral level has its own chord correction. Extra allowances
on the resulting falling mean are .00003 in the basic rule,
.00004 in the sharper one.

## Ordered support arithmetic

For the rising list the [two ledger constructions](checks/angle/rising.py)
use suffix minima and a separate explicit last-in-first-out
allocation. Check their weighted difference below $`10^{-8}`$
before any layer maximization. Across the verified references,
the sum of absolute prefix rates is below 80, the log costs
sum to less than 250, absolute linear sum times low-level
increments below 1,800 and derivative envelope below 460.
The incremental distance sum below the last height is
less than 50 and the seven **separate** radial heights sum
to less than 151. Radial values receive no cumulative balance.
The new high-redshift integral is separately bounded by 60
and likewise has no cumulative balance.

Reference levels through .88 and ratios of low to high
atoms below three control the signed sums. A $`10^{-8}`$
allowance on a running prefix balance covers relative
atom errors of $`10^{-10}`$ times total rates plus summation.
It multiplies only interval increments. In a derivative,
allow also the ratio of three and log derivative at most
$`1/(2(.28+.41))`$. Taking $`10^{-5}`$ error per derivative
maximum over width 4.59, with removal multiplier below
three for nonempty removals, costs below .000138.
Reference brightness weight sums are below 300 in absolute
value on the rising score and 1,000 on the falling ones.
The .001 upward padding includes these effects, scale
interpolation and ruler errors. The descending early and
late signs use [exact integer sums](checks/angle/projection.py) or
[directed rounding](checks/angle/ramps.py). Cancellations are enforced
as mathematical equalities, not floating tolerances on an
unbounded nuisance.

## Gaussian decision and the small margin

[Hermite expansion and log tangent](JOINT-TEST.md#certifying-each-support-constant).
Use the normalized recurrence through 360 terms or 50 for
absolute correlations below .20. The remainder is at most
$`|\rho|^{n+1}/4`$. All regular and tightened corner correlations
are below .82 in absolute value. Check contact value and
slope residuals below $`10^{-9}`$ and the first partial above
.02. For a possible violation, $`x,y>-1.645`$ and
$`y<(1.645+.002)/\alpha`$ with $`\alpha>.019`$. The tangent
displacement needed is below .00001, charged outward.
[Direct conditioning](checks/angle/boundary.py) reverses the integration
and checks all 22,080 ordinary boundaries. [The second check](checks/angle/confirm.py)
examines another 4,500 nominal contacts before neighbor credit.
Their unadjusted maxima are below .0499991.

For the [sharper test](SHARPENING.md), the first-coordinate SDs
exceed .97 and the contact value exceeds .04999.
Conditioning on the partner gives the safe bound
$`.399/\sqrt{1-\rho^2}`$ with $`|\rho|<.04`$. Hence
$`\lambda/(2s)<5`$. Use the exact slope direction within each
block. Compute the conditional SD with a .99999 multiplier,
ignore any slope difference below $`10^{-6}`$, subtract
$`10^{-8}`$ from each lower penalty and require a further
$`10^{-6}`$ moment reserve. For the line coefficients use
products divided by a sum of **positive** differences.
The cancellation in the weighted threshold differences is
absolute. On these active rows the endpoint SDs and threshold
differences are bounded, and arithmetic errors on the computed
slopes and thresholds are below $`10^{-10}`$. The separate
width and survival calculation checks the actual reserve.
No borrowing across baryon blocks.

The one-coordinate strip integrals use width .02 through
eight normal SDs. The two-coordinate version rotates
independent standard normals and uses upper chords of width
.10 and .04, including all affine competitors. The maximum
including zero and its square are convex. For the latter
grid the absolute intercepts are below 2 and both absolute
loadings below 1. Use $`10^{-9}`$ tail allowance per moment
by integrating $`2+|Z_1|+|Z_2|`$ and its square. The check
halves both spacings as well as the half-normal step for
the neighbor proof. Individual strip expressions carry
$`10^{-7}`$ padding and the conditional density factor carries
$`10^{-6}`$. The [additional quadrature](checks/angle/integrate_rule.py)
evaluates the entire main event before guard costs. It is
a diagnostic only.

The actual two-score probability uses linear forms in five
Gaussian coordinates with standardized covariance eigenvalues
above .31. The dot allowance and inverse bound give relative
error below $`10^{-6}`$ on this reduced covariance. In detail,
for brightness weights $`w`$ normalized to unit total SD we
have $`\|w\|_2^2\le1136`$, and the absolute covariance has
row-sum norm below 8.17. A bilinear entry error is bounded
by $`2\times10^{-12}(1136)(8.17)`$ plus the relative inverse
error and small acoustic operations. Five times the resulting
entry bound divided by .31 is below $`10^{-6}`$. Recheck with
separate precision solves. Gaussian divergence and Pinsker's
inequality give probability error below $`10^{-6}`$ for these
five coordinates at **any** mean. For each outer guard
use .0001 of its SD outward with critical value 1.644854.
The test is defined by the displayed algebraic combinations
of the same base scores before rounding, in particular
$`P_i+aQ=kU_i`$. Do not round these combinations independently
against unbounded nuisance means.

For the basic rule thin the final decision by an independent
factor .9999 and deduct .00030 from its calculated power.
That deduction includes thinning, probability arithmetic and
the small target ruler effect for varying extensions. The
latter has whitened difference below .00004 by the same
early-radius bound, with at most .00002 probability change.
For the sharper calculation, which uses **scaled** rulers,
use .99997 thinning. It absorbs size error up to .0000015.
The .00010 deduction includes .00003 thinning, the $`10^{-6}`$
reduced-law probability error, numerical costs of the strip and
tail evaluations and outward reporting. The finer result is a
check, never the reason for reducing a margin. A separate
.00003 charge is also made for the varying integrated distance
band in [the price comparison](checks/angle/distance_price.py).

No numerical allowance here covers unknown measurement
response, inferred selection, new error structure, the
early thermal history or the use of a posterior as a
sampling law.
