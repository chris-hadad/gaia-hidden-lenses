# One decision for two families

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Whole-family inequalities](SHAPE-TESTS.md) · [Cut and probability checker](checks/wedge.py)
· [Gaussian geometry](checks/joint_normal.py) · [Reverse bound](checks/mixture.py)
· [Results](FORECAST.md)

A single measurement must pass one rule. Taking the smaller
of the two simple-rival ceilings can be too optimistic.
Requiring two individually powerful tests can also waste
power. We bound the best achievable power from both sides.
False-alarm probability is at most .05 under every
admissible non-crossing history, including its allowed
measurement biases.
The probabilities are conditional on the specified
measurement model.

## A constructive lower bound

The two lists from the [physical reduction](SHAPE-TESTS.md)
give linear scores with upper mean bounds. A null outside
any guard is covered by a separate one-sided Gaussian test.
Require rejection by **every** guard. For all other nulls
there is at least one inequality
$`E U_i\le u_i`$ or $`E W_j\le v_j`$. Use the same normalization
for every $`U_i`$, and another common normalization for
every $`W_j`$. For each list choose the weakest standardized
bound as reference. Call the corresponding unit-noise
scores $`U,W`$. Their means at the target are zero, apart
from the step sensitivity below. All covariances come from
the same joint noise. The [stored proposals](proposals/candles/scores.json)
fix every sign and coefficient. The optimization plays
no role in the size proof.

### Tilt the two boundaries

Choose positive numbers $`a,t`$ with $`k=1-at>0`$ and use

```math
 P=U-aW,\qquad Q=W-tU.
```

Start with the region $`P>c_P`$, $`Q>c_Q`$. The two sloping
lines form a wedge in the original scores. An extreme
value of one score can now count **against** the other.
This permits a larger useful rejection region near the
target. It matters when the two simple rivals are both
close. For every $`U_i`$ also require $`P_i=kU_i-aQ>c_i`$.
For every $`W_j`$ require $`Q_j=kW_j-tP>d_j`$.
The partner is always the fixed base line.

For a bivariate standard normal CDF $`F_r`$, find $`g`$
such that $`F_r(x,y)\le.05`$ whenever $`x+\alpha y\le-g`$.
Apply it to $`(P_i,Q)`$ with their actual correlation,
$`\alpha=a\sigma_Q/\sigma_{P_i}`$. It suffices to set

```math
 c_i\ \ge\ k u_i+\sigma_{P_i}g-a c_Q .
```

Indeed $`E P_i+a E Q=k E U_i`$. Substitute
$`x=(E P_i-c_i)/\sigma_{P_i}`$ and $`y=(E Q-c_Q)/\sigma_Q`$.
Symmetry of the joint Gaussian gives the required
one-sided intersection probability. The same construction
for $`(Q_j,P)`$ uses $`t`$ and the other upper bounds.
Any true null is covered by at least one such pair or
one guard, and the final event requires all of them.
There is no search for favorable cuts on observations.
Use the base pair's two approximate equalities to choose
$`c_P,c_Q`$, then check the additional inequalities including
the reference rows with outward thresholds. Any finite
base choices are safe with these checks.

### Certifying each support constant

The joint Gaussian density is log concave. The product
of that density with the indicator of a translated lower
rectangle is jointly log concave in observations and
translation. Hence the integrated CDF is log concave by
[Prékopa's theorem, Theorem 3.3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/).
An arbitrary numerical contact point $`(x_0,y_0)`$ suffices.
At that point let $`F=F_r(x_0,y_0)`$ with partial derivatives
$`F_x,F_y`$. The tangent to $`\log F_r`$ implies that at any
point with probability above .05,

```math
 x+\alpha y >
 x_0+\alpha y_0+
 \frac{F}{F_x}\log\frac{.05}{F}
 +\left(\alpha-\frac{F_y}{F_x}\right)(y-y_0).
```

We only seek $`g\ge0`$. If $`x+\alpha y\le0`$ and the
probability exceeds .05, each coordinate is larger
than −1.645 by the marginal bound, so $`y<1.645/\alpha`$.
Minimize the right side over that interval with outward
arithmetic, negate and take the positive part. This
covers the entire unknown second mean. An approximate
stationary point without this correction would be
insufficient.

For the CDF start from $`\Phi(x)\Phi(y)`$ and add

```math
 \phi(x)\phi(y)
 \sum_{j=1}^n
 \frac{r^j}{j!}\,\mathrm{He}_{j-1}(x)\mathrm{He}_{j-1}(y).
```

These are probabilists' Hermite polynomials with recurrence
$`\mathrm{He}_{j+1}=x\mathrm{He}_j-j\mathrm{He}_{j-1}`$.
To see the formula, expand the two centered threshold
indicators in the orthogonal Hermite basis. Integration
by parts gives the displayed coefficients. The joint
moment of two normalized basis functions vanishes for
unequal orders and is $`r^j`$ for equal orders, by expanding
the Gaussian exponential generating function. This is
also the [Mehler expansion](https://dlmf.nist.gov/18.18#E28)
after changing normalization. Completeness follows,
for example, by multiplying an orthogonal remainder by
the Gaussian density. Its bilateral Laplace transform
is entire by Cauchy–Schwarz with Gaussian tails and all
derivatives at zero vanish. Fourier uniqueness then
forces the remainder to vanish. The two indicator
variances are at most $`1/4`$, so Cauchy–Schwarz bounds
the omitted tail by $`|r|^{n+1}/4`$. For the gradient
use $`F_x=\phi(x)\Phi((y-rx)/\sqrt{1-r^2})`$ and exchange
coordinates for $`F_y`$.

### Certifying power

Compute the base target probability from the bivariate
CDF, using the actual correlation. Each extra $`P_i`$ cut
raises its base threshold by
$`c_i-c_P+(P-P_i)`$. The random differences depend only
on the rising candle score and the measured matter
coordinate. For the falling cuts there is only one
varying auxiliary score. For each list take the maximum
including zero. Conditional on those differing coordinates,
the base score has a Gaussian density bounded by
$`.399/\sigma_{\rm cond}`$. The conditional variance is
computed from the full covariance and checked positive.
This bounds the power lost by that density bound times
the expected maximum threshold increase. Subtract
both losses and all guard failures. No independence
assumption between rejection events.

For one standardized coordinate integrate above by
chords on [−8,8] in steps of .1. The maximum of affine
functions is convex. The mass and first moment on each
interval follow from $`\Phi`$ and $`\phi`$. For a maximum
over two variables, split each intercept in proportions
$`\lambda,1-\lambda`$ and give each coordinate its own
maximum, including zero. Their sum upper bounds the
original maximum. Try three prespecified splits and take
the smallest verified bound. On the complement of the
box use the **probability** of the tails directly, below
$`4\,10^{-15}`$ for two coordinates. Both varying variables
are target-centered. A survey step affects neither.
The common step shifts every normalized falling score by
the same amount and has no effect on the rising scores.
Thus the differences are unchanged. The base probability
is log concave along this target segment and is bounded
below by the smaller endpoint value.

## Upper bounds for any test

For an admissible rival at whitened distance $`d`$ from
the target, the Gaussian likelihood ratio gives power
at most $`\Phi(d-z_{.95})`$. Whiten after projecting out
the common candle offset, or equivalently choose that
rival's closest allowed offset relative to the one fixed
target. With a bounded bias class the objective is
the largest possible **minimum power** over the allowed
target shifts, among tests satisfying every null constraint.
Each adverse pair uses an allowed shift on each side.
The minimum over target shifts cannot exceed power
at the selected target shift. The same ceiling need
not hold at every shift.
For an unconstrained
trend profile both columns. Only the single-rival ceiling
is used for these sensitivities.

For the unbiased experiment use **two** feasible means
against the same target. Let $`L_1,L_2`$ be their likelihood
ratios under it. For every size-controlled test $`\psi`$
and any nonnegative numbers $`\lambda_1,\lambda_2`$,

```math
 E_T\psi\le .05(\lambda_1+\lambda_2)
     + E_T(1-\lambda_1 L_1-\lambda_2 L_2)_+ .
```

Expand $`\psi`$ into its two weighted likelihood terms
and the remainder and use $`0\le\psi\le1`$. The two
likelihoods are mixed in this inequality. No averaged
physical history is used. Jointly chosen rivals can
tighten the bound even when **each** is farther away
than the closest trial in its own family.

### Integration for either sign of the correlation

After whitening and centering on the target rotate the
rival shifts to $`(u,h)`$ and $`(-v,h)`$ with $`u,v,h>0`$.
The first axis is along their difference. For target
coordinates $`Z,W`$ independent standard normal put

```math
 g(z)=\lambda_1 e^{uz-u^2/2}+\lambda_2 e^{-vz-v^2/2},
 \qquad b=h/2-\log(g)/h .
```

Conditional on $`Z=z`$, the positive part has expectation
$`\Phi(b)-g\Phi(b-h)`$, by integrating the tilted
$`W`$ density up to $`b`$. This orientation handles the
**negative** correlation of the adverse pairs.

Integrate this expression times $`\phi(z)`$ on [−7,7]
by composite Simpson with explicit remainder and
allow $`2.7\,10^{-12}`$ for the two tails. Here are
details of the derivative check. Write $`y=\log g`$,
$`J(y)=\Phi(b)-e^y\Phi(b-h)`$ and $`D=e^y\Phi(b-h)\le1`$.
The first derivative is $`-D`$. For derivatives two,
three and four successively add $`\phi(b)/h`$,
$`b\phi(b)/h^2`$ and $`(b^2-1)\phi(b)/h^3`$ to the
preceding derivative. The first four derivatives of
$`y`$ are the cumulants of a two-point law on $`u,-v`$
with exponential weights. They are bounded in absolute
value by $`4,9,54,324`$ using $`u,v<4`$ and $`u+v<6`$.
For the fourth use $`p(1-p)|1-6p(1-p)|\le1/4`$.

The normal density and its first four derivatives have
absolute bounds $`.4,.25,.4,.65,1.2`$ by direct extrema
or Fourier integration. Thus for $`h>1`$ use bounds
$`1,1.4,1.65,2.05`$ on the four derivatives of $`J`$,
and for $`h>.3`$ use $`1,2.34,5.12,20`$. For example
the fourth derivative of $`J(y(z))`$ is bounded by

```math
4^4 J_4+6\cdot4^2\cdot9 J_3+(3\cdot9^2+4\cdot4\cdot54)J_2+324J_1
```

in this notation. The chain and product rules put the
fourth derivative of the full integrand below 5,000
or 20,000 respectively. With $`n`$ even intervals, charge
$`14(14/n)^4/180`$ times the applicable bound.
The resulting interval encloses the **dual expression**.
Only its upper endpoint bounds optimal power. Its lower
endpoint is not a power guarantee.

## Numerical checks

The [decimal integrals and interval operations](ACCURACY.md)
use 65 significant digits and $`10^{-23}`$ absolute padding
at each integration. For log and exp round both endpoint
values outwards. [Exact rational elimination](checks/candles.py)
checks positive pivots and returns an interval inverse
of each decimal covariance block. Profile by projecting
in this metric. For the prescribed cross-correlation
invert the two correlated standardized directions with
the exact two-by-two formula and leave the orthogonal
complement unchanged. Score directions, multipliers
and partitions are choices, not claims about the output
of a solver. The stored decimal choices are checked
against their actual memberships and restrictions.

For the extra CDF evaluations in the two bivariate
calculations use the positive recurrence for
$`(\Phi(x)-.5)/\phi(x)`$ at positive $`x`$, starting with
$`x`$ and multiplying successively by $`x^2/(2j+1)`$.
Use symmetry at negative arguments. Up through $`|x|=9`$
the ratio is below one half after step 81. At 180 terms
the relative truncation is below $`2^{-97}`$. Earlier
stopping requires a term below $`10^{-38}`$ with ratio
below one half. Rounding accumulates far less than
the $`10^{-26}`$ relative or absolute series allowance
for these fewer than 1,000 operations on same-sign
terms. Beyond 9 charge $`1.2\,10^{-19}`$ by the Gaussian
tail bound. The [independent numerical check](PROVENANCE.md#checks-of-the-second-edition)
integrates over correlation, reverses the likelihood
conditioning and simulates the joint rule. Only the
outward inequalities supply the claimed bounds.
