# Resolving the closest comparison

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

With the scaled rulers, the paper errors and the analytic
turn against locally monotone rivals, the [first rule](checks/angle/lower.py)
guaranteed 79.86%. A ceiling of 80.13% left the decision open.
The following changes bring the lower bound above **80.007%**.
The margin belongs to this numerical model.

[Base supports](SIGN-TESTS.md) · [Joint rule](ANGLE-RULE.md)
· [Refined test](checks/angle/sharpened.py) · [Numerical checks](ANGLE-PRECISION.md)

## Include a contrast at the near end

Keep the guard and the effective rising level $`u`$ through .10.
Use weights with zero sum over those early rows and nonpositive
prefixes after collecting ties, in addition to exact cancellation
of **all** label offsets for the complete score. The early
subset need not cancel the offsets on its own. For the shape
calculation only, the earlier effective levels are nondecreasing
and at most $`u`$. Lowering them from $`u`$ activates a prefix at
each intermediate level. The derivative magnitude $`B(x,v)`$
in [the earlier calculation](SIGN-TESTS.md#falling-histories)
decreases with position. Hence this movement cannot raise
the score. Its constant-level value is nondecreasing in $`u`$
by the same sign check. On each of the 20 intervals charge
the early score at the **upper** endpoint. Use the other
rows in the previous allocation. Check all cancellations
on the final rounded weights.

## A larger class of falling contrasts

Keep the two old outer guards. For $`.52\le u\le1.30`$ we can
improve on the previous sufficient condition for the late
weights. Work at transformed matter .28 and write $`z=x-1`$.
Let $`g=I_u`$, $`J=\bar I-g`$, $`r=J/g`$, $`H=g'`$ and
$`D=J'`$. On $`z\ge.20`$ we have $`J,D\ge0`$ and $`J(.20)=0`$.
Then

```math
F(z)=z\log(1+r)
```

is nondecreasing and **convex in $`y=-z^{-3}`$** through 2.33.
This change of variable matters. Ordinary convexity in redshift
can fail.

To see it, write $`\alpha=H/g\le1/z`$. Differentiate in $`z`$.

```math
F'=\frac{zD}{g+J}
 +\left(\log(1+r)-\frac{r}{1+r}\right)
 +(1-z\alpha)\frac{r}{1+r}.
```

All three terms are nonnegative. It suffices to show that
multiplication by $`z^4`$ makes each term nondecreasing.
For the middle term use $`r'\ge-\alpha r`$ and
$`\log(1+r)-r/(1+r)\ge r^2/(2(1+r)^2)`$ by differentiation.
Its derivative is at least $`-2\alpha`$ times that term.
For the last term $`1-z\alpha`$ increases. Indeed the negative
logarithmic slope of $`H`$ in $`z`$ increases because twice
that slope is the weighted mean of the degrees of the
positive monomials of $`A_{.28}(1+z)+u`$. Its derivative in
$`\log z`$ is the variance of the degrees. Thus
$`g/(zH)=\int_0^1 H(tz)/H(z)\,dt`$ increases. The remaining
factor $`r/(1+r)`$ has derivative at least $`-\alpha`$
times itself.

For the first term put $`A=A_{.28}(1+z)`$. We have

```math
D=\frac12\int_{\bar q}^{u}(A+v)^{-3/2}\,dv,\qquad
 D'\ge-\frac{3A'}{2(A-.0013)}D.
```

The lower endpoint is nonincreasing. Since $`g+J\ge g\ge zH`$,
the first term's derivative is bounded below by that term
times $`-4/z`$ provided

```math
\frac{3z A'}{2(A-.0013)}+\frac{D}{H}\le4.
```

The first summand is at most $`4.53 z/(1+z)`$ from the cubic
and quartic coefficients. The second is at most
$`\sqrt{(A+1.30)/(A-.0013)}-1`$. On $`[.20,1]`$ this is
below .93, and from 1 to 2.33 it is below .26.
These bounds suffice on the two intervals. This argument
uses a derivative inequality even where $`D=0`$. Finally
$`dF/dy=z^4F'/3`$, proving the assertion.

At the finite observed positions the resulting vector
of $`F`$ values is a positive sum of functions
$`(y-y_j)_+`$ including the starting knot at .20.
Use consecutive secant slopes and their nonnegative
increments. Thus the falling score is no larger than
its constant value if the early prefixes are nonnegative
and for each late knot and the pivot,

```math
\sum_{z_i>z_j}\frac{s_i}{z_i}
       (z_j^{-3}-z_i^{-3})\le0.
```

[Verify both rational sums](checks/angle/ramps.py) using integer
weights and downward-rounded lower bounds for their
combined negative. In [one fixture](checks/angle/test_protection.py),
at redshifts .04, .20, .35, .50, .80, 1.10 the
weights $`(6,-1,-2,-1,9,-11)`$ pass. The weighted suffix
from .80 fails the earlier rule.

Ordinary prefix sums now need not all be nonnegative.
They exceed −10 in the units of the score. Because
the log second derivative is nonnegative and decreases
with endpoint, summation by parts bounds $`S''(u)`$
below by $`-10(5/\log 10)(.75)/(.28+.52)^2`$.
The resulting chord correction on .001 cells is below
.000004, included in the extra .00004 allowance.

Split the admitted baryon range into five equal intervals.
Choose a separate coefficient on the baryon reading in
each, balancing the endpoint prices at $`u=.710`$.
Apply the same endpoint minimum to each interval as
in the [falling proof](SIGN-TESTS.md#falling-histories).
This gives $`5\times780=3900`$ necessary alternatives.
Inside any one baryon interval the varying linear forms
still differ only by multiples of one fixed direction.

## What neighboring requirements buy

A null satisfying one necessary inequality is already
tested by a region with three faces. It must actually
pass **all** the nearby requirements to cause a false
alarm. We can put a lower bound on the chance it
fails one of them. This lets us lower some thresholds.

Use the notation of [the joint decision](ANGLE-RULE.md).
For one list suppose $`P_j-P_i=(s_j-s_i)Z`$ within a block.
The slopes $`s_j`$ in this section are on a scalar Gaussian
$`Z`$. In the rising list it is the matter reading. In
a falling block it is the auxiliary corrected for that
block's baryon coefficient. All tests use the same
partner $`Q`$. Denote the old thresholds by $`c_i,d`$.

For a selected row $`i`$, give it a threshold reduction
of $`D_0`$ in addition to a common partner adjustment
specified below. Each other row gets at most this
reduction. At the realized $`P_i,Q`$ let $`w`$ be its
smaller excess above the adjusted first and diagonal
thresholds. If the whole rule passes, then for every
other row $`j`$ in the block

```math
w> (s_i-s_j)Z+c_j-c_i.
```

Indeed the common adjustment cancels and reducing
row $`j`$ less can only strengthen this requirement.
Choose rows $`j,k`$ on opposite sides in slope with
$`b=|s_i-s_j|`$, $`c=|s_i-s_k|`$. The possible values
of $`Z`$ lie in an interval of length at most

```math
\frac{w+c_i-c_j}{b}+\frac{w+c_i-c_k}{c}.
```

A negative length means the event is impossible.
Given $`P_i,Q`$, the variance of $`Z`$ is a fixed
$`\nu^2>0`$ whatever its mean. A normal distribution
of that variance puts the most probability on an
interval of given length when centered there.
Hence the conditional chance of acceptance is
bounded by the chance that $`w`$ exceeds

```math
\frac{2\nu bc}{b+c}|N|-
 \frac{c(c_i-c_j)+b(c_i-c_k)}{b+c}
```

for an independent standard normal $`N`$. Use the
**maximum** $`M`$ of zero and these lines over tested
pairs at the **same** $`|N|`$. The events are all
initial intervals of $`|N|`$, so taking the smallest
probability is exactly this maximum construction.
The partner must still pass.

For completeness, let the falling and rising
partner shifts be $`\delta_Q,\delta_P`$ respectively.
Lower the reference thresholds to $`c-\delta_P,d-\delta_Q`$.
For the rising list set

```math
c_i'=c_i+a\delta_Q-D_i,\qquad
 D_i\in\{0,D_P\},\qquad D_P=\delta_P+a\delta_Q .
```

Make the exchanged change with $`D_Q=\delta_Q+b_0\delta_P`$,
where $`a,b_0`$ are the original two tilts. Both reference
rows receive their full reductions. The [implementation](checks/angle/neighbors.py)
solves these simultaneous equations. Each adjusted pair
therefore satisfies the same standardized mean constraint
as before with the right side increased by $`D_i/s`$,
where $`s`$ is its first SD. An unchanged row in this sense
still has its .05 bound. At a reduced row the conditional
argument replaces its wedge probability by an upper
bound $`E F(x-M/s,y)`$.

Let $`\lambda=\partial_x\log F`$ at the original contact.
If acceptance exceeds .05 both adjusted marginal means
must exceed −1.645. The positive slope constraint and
$`D_i/s<.002`$ bound $`y`$ as in [the original tangent check](ANGLE-RULE.md).
With the same numerical margin, the tangent gives

```math
E F(x-M/s,y)
 \le .05\exp(\lambda D_i/s)\,E\exp(-\lambda M/s).
```

For any $`0\le W\le M`$, $`e^{-v}\le1-v+v^2/2`$ for $`v\ge0`$
and $`1-v\le e^{-v}`$. Since $`\lambda/(2s)<5`$,
a sufficient condition is

```math
D_i\le E[W-5W^2].
```

In these units the reductions are .00115 for rising
rows 130 through 500, and .00065 for falling rows 105
through 274 **within each** baryon interval, indexing
from zero. They are fixed by the design, not by any
observed outcome. The first check uses the left endpoints
of half-normal bins of width .025 through 4, caps
$`W`$ at .02 and sets it to zero in the tail. The
function $`v-5v^2`$ is increasing on this range.
The minimum verified savings before the final
$`10^{-6}`$ reserve exceed .001235 and .000690.
[An independent check](checks/angle/confirm.py) calculates interval
widths at fixed margins instead, using a Gram determinant
for $`\nu`$, and lower sums of the survival function against
$`d(v-5v^2)`$. All 371 and 850 reduced rows pass both checks.
The remaining rows need no such credit.

## Result

Use tilts .158 and .048, diagonal slope 1.076 and
height .46. The reference probability after the reductions
is .80060210. The [strip calculation](ANGLE-RULE.md#bounding-target-power)
uses the new thresholds and two-dimensional upper chords
for the falling loss. Combined losses are below .000411,
outer guards below .00000751. Deduct another .00010 for
[numerical effects](ANGLE-PRECISION.md) including randomized
thinning. The guarantee is .80008377 rounded down at
eight decimal places. Doubling both chord resolutions
and halving the half-normal step gives .80008383 rounded
down. These small differences measure a check inside
the assumed law. The data do not establish that law.
