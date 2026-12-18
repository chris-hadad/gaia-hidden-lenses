# A test that protects both directions

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**How to check a positive claim.** It is enough to give one rule
with at most 5% false alarms on **each** rival and a lower bound
on its power. Candidate histories help choose good directions.
A separate argument covers all the other histories. Here we build
the necessary inequalities. [One joint decision](ANGLE-RULE.md)
turns them into a test. [A sharper version](SHARPENING.md) handles
the closest comparison.

[Model](RULERS.md) · [Why the two directions matter](RIVALS.md)
· [Earlier ordered-level proof](SURVEY-TEST.md)
· [Numerical assumptions](ANGLE-PRECISION.md)

## What the rule sees

Use the 13 ratios, the two physical density readings and, where
specified, the angle. Only three brightness contrasts are needed
for the basic rule. They are an early check, a rising score
and a falling score. In the sharper rule the last one becomes
an outer check and a fourth contrast handles the central part.
The [construction](checks/angle/projection.py) rounds coefficients to integers
in units of $`10^{-9}`$ and enforces zero sums on every survey
label. The early check uses an additional common normalization.
These conditions are imposed before aggregating tied redshifts.
An arbitrary shift of any group cannot change the decision.

Let $`K=U/147`$ and $`x=1+z`$. Write $`Y`$ for the vector of acoustic
ratios and $`t`$ for the angular coordinate, using the same symbols
for population means in the inequalities below. A brightness score
acts on $`5\log_{10}(I/I_T)`$, with positions, definitions and
the two ruler laws as in [the comparison](RIVALS.md).
At reference matter $`m_c`$ write

```math
\bar q=(m_c/m)q+.00009(m_c/m-1)x^4 ,
 \qquad f=\sqrt{m_c/m}\,147/r_d .
```

The barred integrals and heights are the original ones times
$`\sqrt{m/m_c}`$. The centered brightness contrasts are invariant.
Form $`\bar Y`$ from barred distances and point heights using $`K`$.
Then $`Y=f\bar Y`$, including the volume coordinate.

Take $`m_c=.31`$ to preserve rising order, $`.28`$ to preserve falling
order. In the latter case $`\bar q`$ can be negative but exceeds
$`-.0013`$ on $`1\le x\le3.4`$. We never use that bound beyond
this interval. Between any two positions there is a unique
constant effective level that gives the same integral. It lies
between the endpoint levels. These levels and the actual point
levels inherit the order.

Two one-sided tests of the baryon reading guard the endpoints
of the band $`[.02244-.000625,.02244+.000625]`$. Each has
a standardized gap exceeding 6.28. Within the band we use all
the m values from .28 to .31. Each additional guard below is
tested separately at .05. Require **all** rejections, so one
applicable guard suffices for size. At the turn charge the sum
of their miss probabilities.

## Rising histories

### Two exclusions

Use the effective level through redshift .10. If at most .41,
each earlier effective level from the origin is also at most
.41. Split off the later, no lower part to see this. The early
barred integrals are at least the constant-.41 predictions.
For $`.44<z\le.58`$, the decreasing inverse expansion rate gives

```math
\frac{U}{r_d}I(1+z)\le M+(z-.51)H
```

at the measured transverse and radial pair $`M,H`$ at .51, on
either side of the tangent point. Use the upper tangent of
the natural log on the right at the target pair. Take early
minus middle averages within common labels as in
[the guard construction](checks/angle/rising.py). With $`n,l`$ observations
in the two bands of a given label take raw weights $`l/(n+l)`$
and $`-n/(n+l)`$ respectively, then center exactly and normalize
the positive sum to one. Add the linear acoustic part from the
middle tangent in centered coordinates. The expected contrast
is bounded **below** by its early constant calculation minus
the middle tangent intercept, including the factor
$`(5/\log 10)\log f_{\min}`$ from the common scale.
We use .99999 for the scaled and 1.020 for the integrated
law. Require a low guard value.

All candle positions precede $`X=3.33`$. If the last radial
level exceeds 5, its predicted ratio is at most
$`1.06K/\sqrt{A_{.31}(X)+5}`$. Require a high last radial
observation. In the remaining problem all measured levels
starting with the .10 interval lie in $`[.41,5]`$.

### The contribution beyond the last radial point

Set $`Z=K\bar I(1091)`$ with the scaling of the integral extended
algebraically. Let $`\eta=100r_*/r_d`$. The exact relation is
$`t=\eta/(fZ)`$. For $`k,H\ge0`$ the arithmetic–geometric mean
inequality gives

```math
-kt\le H f Z-2\sqrt{kH\eta}.
```

This converts an inverse distance to a positive linear
distance term. For a test omitting the angle take $`k=H=0`$.
The other tests pick the tangent using a synthetic rival.

Write $`p=\bar q(X)`$ and $`R=.00009`$. For $`x\ge X`$ as far
as the original $`q`$ is required to rise, its lower bound
$`q(X)`$ gives the following upper bound on the integrand
of $`Z`$.

```math
K\left(.31x^3+R X^4+p+
           \frac{.31}{m}R(x^4-X^4)\right)^{-1/2}.
```

Use this to 1091 for global order. With only local order
use it to $`L=3.4`$ and take the zero-residual upper bound
$`K(.31x^3+.31 R x^4/m)^{-1/2}`$ after that. No assumption
of a small radiation correction to a late matter rescaling
at last scattering is needed.

Call this entire contribution after $`X`$ $`J(m,p)`$. It
increases concavely with $`m`$, since so does
$`(a+b/m)^{-1/2}`$ for $`a>0,b\ge0`$. The derivative in
$`m`$ decreases with $`p`$. Choose a reference $`\mu`$.
The correction to $`J(\mu,p)`$ is at most

```math
D(m)=\max_{v\in\{0,5\}} (m-\mu)\,\partial_m J(\mu,v).
```

[The tail check](checks/angle/accuracy.py) recomputes those integrals
in scale factor and tests both endpoints of the derivative
bound. Use the part depending on $`p`$ as one more interval
after the last radial level. Its effective background at
fixed $`\mu`$ is increasing from $`A_{.31}(X)`$. The remaining
part for the local case is constant in $`p`$.

### Ordered levels and brightness

Let $`S`$ denote the rising brightness contrast, using rows
above .10 in the basic rule, and choose weights $`w`$ on $`Y`$
with negative volume coefficient. Fix $`f`$ for the moment.
Bound the uncentered score

```math
f\{w^t\bar Y+H[K\bar I(X)+J(\mu,p)]\}+S.
```

This requires only the ordered levels. [The implementation](checks/angle/rising.py)
has 2,250 entries including the seven radial points and the
new tail. The separate constant after $`L`$, if used, is
added once. The new tail may be treated as a final level
at least $`p`$ because the upper bound uses it at equality.

Here are details of the linear and logarithmic bound.
Assign to each interval or point its integral or height
$`g_i(u)`$ at level $`u`$, including $`K`$. Fix any ordered
reference, indicated by a star. Use $`V\ge V^*(1+\log(V/V^*))`$
for volume, which reverses under the negative weight.
The log separates into shares ⅔ on its cumulative distance
and ⅓ on its point height. Group all prefix logarithms,
including the magnitude coefficients. For prefixes $`M_i`$
of interval values, any $`i<j`$ and $`a>0`$, Jensen gives

```math
-a M_j^*\log(M_j/M_j^*)\le
 -a M_i^*\log(M_i/M_i^*)-
 a\sum_{i<l\le j}g_l^*\log(g_l/g_l^*).
```

Omit point heights from every prefix. Pay each negative
prefix coefficient with the latest earlier positive ones
in units of reference distance. Transport any excess from
the origin, omitting its log. Use upper tangents for the
remaining positive logs. The result bounds the change by

```math
\sum_i \left[A_i(g_i-g_i^*)-B_i\log(g_i/g_i^*)\right],
 \qquad B_i\ge0.
```

Independently check explicit matching against the amount
crossing each interval. If $`C_j`$ denotes the running sum of
the signed prefix coefficients divided by their respective
reference distances, that amount is
$`\max(0,C_{i-1}-\min_{j\ge i} C_j)`$. This follows by consuming
the credits in reverse order. The tail has a single positive
linear coefficient $`Hf`$ and no log term.

Write $`D_i=-g_i'>0`$. The derivative in an individual
level is $`D_i(B_i/g_i-A_i)`$. At any fixed layer height,
the entries above that height form a suffix. Relative to
the reference we can add a suffix of the low group or
remove a prefix of the high group. On a subinterval $`[l,r]`$
without a reference break, bound additions by the largest
nonnegative suffix sum of $`D_i(l)(B_i/g_i(r)-A_i)`$.
Bound removals by the largest nonnegative prefix sum of
$`D_i(r)(A_i-B_i/g_i(l))`$ times $`((.28+r)/(.28+l))^2`$.
This works for signed sums. The ratio $`D_i(u)/D_i(l)`$
increases along the ordered supports and is at most one.
It averages $`((A+l)/(A+u))^{3/2}`$ on each support.
The ratio to $`D_i(r)`$ decreases and is bounded by the
displayed multiplier. Apply summation by parts. The
argument includes the last interval because its background
starts at the preceding point value and increases thereafter.

Split the possible first level into 20 intervals.
No level is below that interval's lower endpoint. For
layers above its upper endpoint the added suffix cannot
include the first entry. [Subdivide](checks/angle/layers.py) at every
reference break and bound each remaining interval by
width times the larger derivative bound. Sum, then take
the **largest** of the 20 results.

### Both densities at once

For fixed ordered levels the score being bounded is
affine in $`f`$. Its supremum is convex. Use the above bounds
at 1 and 1.06, with one interior knot in the local and
angle-deleted cases. Interpolate by chords and take the
maximum of their affine extensions. Call this upper
bound $`B(f)`$. The guard band and [two scale calculations](checks/angle/scale.py)
keep $`f`$ in range.

For each matter interval use the centered score with
terms $`w^t Y+S-kt+\lambda_m(m-.30)+\lambda_b(b-.02244)`$,
where the last two use the observed readings in their own
units. Subtract $`w^tY_T-kt_T`$. The upper bound is

```math
B(f)+H fD(m)-2\sqrt{kH\eta}-w^tY_T+kt_T+
 \lambda_m(m-.30)+\lambda_b(b-.02244).
```

For the integrated rulers use zero residual at drag and
earlier with an explicit allowance. At each of 601 matter
nodes maximize over 251 baryon nodes with $`\lambda_b`$
already included. Choose a matter slope per interval
that balances the two endpoint bounds. These **600**
inequalities cover the continuum by [the curvature and
rounding allowance](ANGLE-PRECISION.md). Require rejection for
each. Only one needs to be true of an actual rising mean.

## Falling histories

At transformed matter .28 choose a constant $`u`$ giving
the same integral through redshift .20 as the rival.
Before that pivot, the effective prefix levels are
nonincreasing and at least $`u`$. For the signed weights
aggregated at equal redshifts require every early prefix
to be nonnegative. The negative log derivative with
respect to a constant level is

```math
B(x,v)=
 \frac{\int_1^x(A_{.28}+v)^{-3/2}}{2\int_1^x(A_{.28}+v)^{-1/2}} .
```

This weighted average decreases with $`x`$. Raising
the earlier levels from $`u`$ adds prefixes at each layer.
Summation by parts bounds the early score above by its
constant-level value.

After the pivot, $`\bar q\le u`$ and $`\bar I=I_u+J`$ with
$`J`$ nondecreasing from zero. Require each late suffix
sum of $`s_i/z_i`$ to be nonpositive. Indeed

```math
\log(\bar I/I_u)=\int_0^J\frac{da}{I_u+a}.
```

At each $`a`$ the contributing observations form a suffix
and $`z/(I_u+a)`$ increases because $`I_u/z`$ decreases.
Summation by parts gives the same upper bound on the
late score. Check all suffixes with directed rounding
on integer weights and the exact printed positions.

Write $`S(u)`$ for the entire falling brightness score
on a constant curve. All ordinary prefixes are nonnegative
by multiplying the late suffix weights by $`z`$ and using
total zero. Hence $`S`$ is decreasing and convex. For
convexity use the log second derivative
$`(3E[R^2]-E[R]^2)/4`$ with $`R=(A_{.28}+u)^{-1}`$ under
the prefix height weights. It decreases with the endpoint.
Adding a smaller value $`v`$ changes the numerator at a rate
proportional to $`3(v^2-E[R^2])-2E[R](v-E[R])\le0`$.

Use an auxiliary score with nonpositive acoustic weights $`w`$,
density weights $`w_m,w_b`$ and no angle. All acoustic positions
follow the pivot. Their barred predictions are at least the
constant-level ones $`G(u)`$. With $`L(u)=-w^tG(u)`$, the negative
centered auxiliary mean is at least

```math
P(u)=w^tY_T+\min_{m,b}
 \{ fL(u)-w_m(m-.30)-w_b(b-.02244)\}.
```

For integrated rulers the scale calculated at zero early
residual is a lower bound. At fixed matter both scale laws
are concave in $`b`$. For an inverse integral of positive
weights times $`(1+c b)^{-1/2}`$ the second derivative divided
by the function is $`\tfrac12 E[R]^2-\tfrac34 E[R^2]\le0`$
with $`R=c/(1+c b)`$. Use both endpoints of the guarded
baryon interval and the 601 matter knots with a curvature
allowance. Below .52 use the negative auxiliary alone as
a high-mean guard. Above 1.30 use the negative brightness
score alone. The monotonicity of $`P`$ follows from that of
the positive distance sum at every fixed density choice.

On each remaining .001 interval the chord upper-bounds
$`S`$. To lower-bound $`P`$ by a chord subtract
$`1.1(.75)L(l)10^{-6}/[8(.28+l)^2]`$ at left endpoint $`l`$.
Each distance has second derivative at most .75 times its
value divided by $`(.28+l)^2`$. Concavity and homogeneity
of the geometric mean give the same bound for volume.
The common correction passes through the minimum. Choose
a positive multiplier for the auxiliary to balance the
two endpoints and maximize the combined upper bound
there. These [780 inequalities](checks/angle/falling.py) and the
guards cover the entire falling class.

[Joining the two lists](ANGLE-RULE.md) · [Sharper test](SHARPENING.md)
