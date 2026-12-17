# Checking both signs at once

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Design and units](MATCH.md) · [Core proof](GEOMETRY.md) ·
[Power results](CALIBRATION.md) · [Single measurements](proposals/single.json)
· [Joint decisions](proposals/paired.json).

All formulas describe simple Gaussian design experiments.
Every rejection rule and certificate below can be fixed
without an observed vector. The score against one family
can ignore coordinates used by the other. Retain their
joint noise when calculating the power of the intersection.

## Including the volume distance

The [increasing-density proof](GEOMETRY.md#the-entire-family-at-finite-resolution)
controls the support of every linear score. The image after
adding $`V`$ need not be convex. The two cases handled by
[the code](checks/calibrate.py) use different inequalities.

* A **positive** coefficient on $`V=(zL^2H_t)^{1/3}`$ permits
  its upper tangent at any proposed positive $`L,H_t`$.
  Their units here include $`K`$. The tangent coefficients
  are $`2V/(3L)`$ and $`V/(3H_t)`$, by concavity of the
  geometric mean. Push both into the ordered chain.
* For a **negative** coefficient, require the coefficient
  on the first interval $`L`$ from the other rows also
  to be nonpositive. There must be no earlier subnode
  constraint in this reduction. At fixed $`H_t`$ the maximum
  uses the smallest possible $`L`$, which for increasing
  density comes from the constant $`q(t)`$ throughout this
  interval. Write $`y=H_t/K`$. Then $`L=Ky I(y)`$ with
  $`I(y)=\int_1^t(1-[A(t)-A(x)]y^2)^{-1/2}dx`$.
  Each integrand is positive, nondecreasing and log-convex
  on the allowed interval. Hölder gives log-convexity of
  the integral. $`I`$ and $`I^{2/3}`$ are therefore increasing
  convex. Their products with $`y\ge0`$ are convex too.
  Both $`L`$ and $`V=Kz^{1/3}y I^{2/3}`$ are convex functions
  of $`H_t`$ on this boundary, including the zero limit.
  Use an **upper** tangent to their negatively weighted
  sum. Now start the chain at $`H_t`$. This bound applies
  only after checking both signs and the first cell.

The score weights come from feasible witnesses. No
normal-cone or global optimality claim relies on how the
witness was found. The inequalities supply a separate
check of the gap. For fixed-ruler extra-channel prices
which only need an upper distance, [the reader](checks/variants.py)
retains the volume explicitly in the witness instead.

## Varying matter

Here is a way to include a Gaussian matter reading and
a shared ruler in a uniform test without claiming joint
convexity. Take $`\bar m=.31`$. For increasing histories
the transformation

```math
\bar q(x)=\frac{\bar m}{m}q(x)+
 r\left(\frac{\bar m}{m}-1\right)x^4
```

is positive nondecreasing and gives $`\bar h=\sqrt{m/\bar m}h`$.
All 13 BAO coordinates, **including volume**, are homogeneous
of degree one in the expansion heights. Thus if the BAO
score has upper support $`s>0`$ at $`\bar m`$, the original
support is bounded by $`s\sqrt{\bar m/m}\,a(m,b)`$.
Use $`a=1`$ at fixed ruler and $`a=(m/.30)^{.23}(b/.02244)^{.13}`$
in the shared case. The absolute expansion measurement is
ignored for this side of the test.

For a fixed coefficient on the baryon reading, the bound
plus its signed contribution is concave in $`b`$ and convex
in $`m`$ (the net powers of $`m`$ are −.5 or −.27). On each
of 15 intervals of length .002 check both matter endpoints.
Upper-bound the baryon maximum by a tangent in its full
allowed range. Choose the coefficient on $`m`$ to balance
the two resulting endpoint bounds and recompute the final
support. This handles **all** intermediate $`m,b`$. The
rising decision requires rejection by every interval's
one-sided score using its upper support plus $`z_{.95}`$
times its SD. The true parameters belong to one interval.
This suffices for size without multiplying the level.

**Cost of the additional inequalities.** The intervals
share every weight except $`\lambda_i`$ on measured matter
$`M_{\rm obs}`$. Store the score for the interval containing
the feasible rival as a reference. Its standardized target
margin is the one listed alongside the cover. Let $`b_i`$
be the support plus the Gaussian threshold for piece $`i`$.
At a realized $`M_{\rm obs}`$ the increase in the required
common score over the reference is at most

```math
g(M_{\rm obs})=\max_i\{0,b_i-b_*-(\lambda_i-\lambda_*)M_{\rm obs}\}.
```

Conditional on $`M_{\rm obs}`$ the independent BAO noise alone
has SD $`v>0`$ in that score. Even with a correlated baryon
reading the conditional density is at most $`.399/v`$.
The probability lost is at most $`.399\,E[g]/v`$.
Bound it on intervals of .1 target standard deviation
covering $`[-8,8]`$ by the two endpoint maxima (convexity).
Outside use the tail probability directly. Under the
principal fixed calibration this costs at most .001445
power. In the shared case the cost is below .000462.
See [the cover calculation](checks/calibrate.py).
No determination of which interval generated the data
is necessary.

## The decreasing side

Let $`p=h(1)`$ or $`p=T_s=\int_1^{1+s}h/s`$ for $`0<s<.295`$.
At fixed $`p,m`$, put $`u=p^{-2}-m-r`$ at zero, or solve
$`F_{1,1+s}(u)=s p`$ for the constant-density integral.
For decreasing $`q`$, all later densities are at most $`u`$.
Consequently all the subsequent height, integral and
volume measurements are bounded below by their values
under constant $`u`$. This uses the **actual** first
integral $`s p`$ in the second case. It avoids an assertion
about unmeasured early point values.

Write $`G_i(p,m,b)`$ for those lower ratios, including $`a`$
where appropriate. At fixed $`m,b`$ the functions are
concave in $`p`$, by the ratio-of-derivatives proof on the
first cell versus every later height and positive integral.
For $`p=h(1)`$ the elemental functions are
$`p/\sqrt{1+[A_m(x)-A_m(1)]p^2}`$. Addition of the linear
prefix and composition with the increasing concave
geometric mean preserve concavity. The ruler factor is
separately concave in $`b`$. For the uncoupled comparison
without matter information use the upper matter edge.
At fixed $`p`$ every later height is nonincreasing in
$`m`$, since the adjustment to $`u`$ compensates only at
a point in the first cell. This also follows from the
derivative below.

For a calibrated comparison restrict $`p`$ to the target
±5.4 error bars and, when present, $`b`$ to [.0219,.02298].
Use separate one-sided guards outside this rectangle
and require all to reject. In particular, a lower-side
guard for a true mean at most $`l`$ rejects above
$`l+z_{.95}\sigma`$ and an upper-side guard for a mean at
least $`u`$ rejects below $`u-z_{.95}\sigma`$. These are
tests against different portions of the null, not
preselection on noisy values.

At the corners in $`p,b`$, control the curvature between
matter knots. On the first cell with its integral fixed,

```math
 u'=-E(x^3),\qquad
 u''=\frac{3\int h^5(x)(x^3+u')^2dx}{2\int h^3(x)dx}\ge0 ,
```

where $`E`$ weights by $`h^3`$. At the origin take $`u'=-1`$,
$`u''=0`$. For a later height,
$`h'=-h^3(x)(x^3+u')/2\le0`$ and
$`h''\le3h^5(x)(x^3+u')^2/4\le(3/4)h(x)/.28^2`$.
Here the primes are derivatives in matter at fixed
early measurement. Constant levels are positive over
the box. For an integral anchor this follows by checking
the two extremes in $`p,m`$ as its inverse decreases
in both. The same relative upper bound on the second
derivative holds for every cumulative integral and
volume, the latter by homogeneity and its nonpositive
Hessian. Multiplication by a positive increasing concave
function of $`m`$ preserves this upper bound since the
unscaled derivatives are nonpositive. For $`z\le.934`$
the ratios are below $`2K\cdot1.03<61`$ (use $`K<29.14`$).
A common absolute upper bound of 650 on $`G_i''`$ is safe.
Subtract $`650(.001)^2/8`$ from both endpoint values on
each .001 matter cell. The chord is then a global lower
bound by the second-derivative inequality.

[The decreasing test](checks/joint.py) uses seven nonpositive
BAO weights, a weight on $`p`$, one on $`m`$ and, if present,
one on $`b`$. Evaluate the upper support of that score
at every knot and corner using the lower ratios after
the curvature subtraction. Linear interpolation first
in matter, then separate concavity in $`p`$ and $`b`$ prove
the bound. A small quadratic program supplied the weights.
The reader checks their signs, support, variance and
power, independently of the optimization. The [simpler one-anchor
score](checks/calibrate.py) uses just the chord in $`p`$ and the
same endpoint logic. An exactly known $`p=1`$ is held
fixed at every physical origin and has no guard noise.

## Intersection and error allowances

For the two reference scores calculate the correlation
from the **same** full noise covariance. With target
standardized margins $`d_1,d_2`$ their joint rejection
probability is $`\Phi_2(d_1-z_{.95},d_2-z_{.95};\rho)`$.
To enclose it, start with the product of the two CDFs
and integrate the bivariate normal density at those
thresholds over correlation from zero to $`\rho`$. This
identity follows by differentiating the density in
correlation, which equals its mixed coordinate derivative,
and integrating over the lower rectangle. The checker
uses 96 outward intervals and subtracts the matter
envelope loss and every guard miss probability. No
independence assumption between scores or guards.

For a per-ratio mean error cap $`\epsilon |y_{Tj}|`$,
increase each rejection threshold by
$`\epsilon\sum_j|w_j|\,|y_{Tj}|`$. Allow the same loss again
at the target. The resulting standardized margin falls
by twice this quantity divided by the score SD. This
is a statement uniform over histories for **that error
class**. For the matter or absolute mean errors use the
corresponding coefficient and also protect the guards.
For matter bias $`\delta`$, additionally allow the reference
envelope gap to increase by
$`2\delta\max_i|\lambda_i-\lambda_*|`$ before applying
the conditional density bound. One contribution accounts
for the threshold, the other for shifting the measured
coordinate. [The sensitivity calculations](checks/replay.py) vary one cap at a time.

## An upper bound using both signs

Take two feasible rival means, one on either side.
After whitening relative to the target their likelihood
ratios under the target have the form

```math
L_1=\exp(d_1 Z-d_1^2/2),\qquad
L_2=\exp(d_2(\rho Z+\sqrt{1-\rho^2}W)-d_2^2/2)
```

with independent standard normals $`Z,W`$ and the cosine
between the two mean shifts as $`\rho`$. For any test
$`0\le\psi\le1`$ of size at most $`\alpha`$ against each
rival and **any** nonnegative coefficients $`a,b`$,

```math
 E_T\psi\le\alpha(a+b)+E_T(1-aL_1-bL_2)_+.
```

Indeed, expand $`\psi`$ into its two weighted likelihood
terms and the remaining signed term. The first two
expectations are bounded by size and the last by the
positive part. This makes no assumption about the
optimality of the chosen histories, distribution of
a random mean, or convexity of their union.

[The dual checker](checks/duality.py) conditions on $`Z`$. For
$`r=1-aL_1>0`$, $`s=d_2\sqrt{1-\rho^2}`$,
$`v=(\log(r/b)+d_2^2/2-d_2\rho Z)/s`$, the conditional
expectation is
$`r\Phi(v)-b\exp(d_2\rho Z-(d_2\rho)^2/2)\Phi(v-s)`$.
For $`r\le0`$ use zero. Set $`x=\exp(4Z)`$. The powers
$`d_1/4,d_2\rho/4`$ lie in $`[0,1]`$, checked on every
application. For each fixed $`W`$ the positive part is
convex in $`x`$ as a maximum of convex functions. Its
conditional average inherits convexity. Interpolate
**above** by chords in $`x`$ on 160 cells in $`Z`$ from
−7 to 3. Integrate each line exactly up to the stated
[CDF and rounding bounds](ACCURACY.md) by using
$`\int e^{4z}\phi(z)dz=e^8\Phi(z-4)`$ at the endpoints.
Use the full left tail probability and check zero on
the right. Decimal exponentials and logs are rounded
outward. Report the resulting upper bound, including
the chord excess. No quadrature tolerance is counted
as a one-sided proof.

Read the two [pairs of rival histories for each noise law](proposals/paired.json) alongside the [support calculations](checks/calibrate.py). Both the lower and upper tests concern the same target and covariance. The gap is left open. No human or empirical validation is implied.
