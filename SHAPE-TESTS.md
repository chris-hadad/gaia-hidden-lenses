# Controlling both monotone families

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

The coordinates are **model predictions in a hypothetical
Gaussian experiment**. The [measurement model](CANDLES.md) gives the
units, signs, bands and calibration laws. Here $`Y`$ means
observation minus the target prediction, with an arbitrary
common candle offset. Every candle score below sums to zero.
Target noise has mean zero except where a bounded step is
explicitly allowed. The objective is one test with false
alarm probability at most .05 under **every** monotone
history and power at the specified alternative. The
[second half of the argument](JOINT-TEST.md) converts the
inequalities here to that test. [Coefficients](proposals/candles/scores.json)
· [Numerical guarantees](checks/replay_bins.py)

## From a continuous history to a finite chain

Split at the union of all redshifts. Keep one atom for
each open interval and one for each measured height,
including the height inside $`V`$. Interleave them. Write
$`K=299792.458/(70\times147)`$ and $`A_m(x)=m x^3+.00009 x^4`$.
At a fixed matter coefficient define

```math
g_i(u)=K\int(A_m(x)+u)^{-1/2}\,d\mu_i(x).
```

The measure is length on an interval or a unit point
mass. By strict decrease in $`u`$, every cell integral has
a unique effective level between the two endpoint densities.
Hence the effective levels including the point values are
ordered in the same direction. Conversely ordered levels
are sufficient in closure. Take constant open cells and
the specified points. Clip extremes and smooth with
flat-ended steps of vanishing width to either side of
each point, retaining the point value. Integrals converge
by boundedness. Extend flat past the last measurement.
Use continuity of logs only at positive cumulative
integrals. The inequalities below account separately
for vanishing distances. A positive-noise ceiling holds
at a limiting mean by continuity in total variation.
An exact observation such as fixed matter must already
agree before passage to the limit.

## Increasing density

The difficulty is that many weights on the candle **logs**
are negative and the volume is nonlinear. A tangent in
raw distance would bound some terms in the wrong direction.
Instead turn the entire score into a sum of one-variable
functions plus a constant. Charge the most any ordered
history can gain over the reference by moving across
each possible density level. [Implementation](checks/layers.py).

### Scaling and a guard

Without a matter measurement and at fixed ruler, replace
$`m`$ by its band floor $`m_l`$ and add $`(m-m_l)x^3`$ to $`q`$.
This preserves all means and the increasing order. With
matter fixed use .30. Set $`c=c_*=1`$ in both cases.

For calibrated experiments transform to $`\bar m=.31`$ by

```math
\bar q=\frac{\bar m}{m}q+
 \left(\frac{\bar m}{m}-1\right)r x^4,\qquad r=.00009.
```

It stays positive nondecreasing. All acoustic means are
$`c`$ times the corresponding transformed means at ruler 147,
where $`c=\sqrt{\bar m/m}\,147/r_d`$. Candle contrasts do not
change. Define $`c_*`$ using the proposed densities $`m_1,b_1`$
and $`\theta=c/c_*`$. Use $`c_*`$ times the transformed
distances as the reference system for support. Thus
the actual acoustic means are $`\theta`$ times those
distances. This is only an enclosing family.

If any measured effective level in the transformed chain
exceeds 5, the final radial measurement has mean at most
$`c_{\max}g_{\rm last}(5)`$ because its point is last.
The last knot is earlier. Check the gap against the chosen
radius $`r_0=6.5`$ in that coordinate's actual SDs. Require
the observation to exceed the target minus
$`(r_0-z_{.95})`$ SDs. This rule alone handles that part
at level .05. Its target loss is at most
$`\Phi(z_{.95}-r_0)`$. The remaining levels are in $`[0,5]`$.
This is a statistical guard against a region of **means**,
chosen before seeing any observation.

### Separating the nonlinear terms

Write $`y_i=c_*g_i(u_i)`$, $`y_i^*`$ at an ordered reference,
and $`M_j`$ for the sum of interval values to a knot. The
support question is the raw (uncentered) acoustic score
plus the candle score relative to target. For a nonpositive
coefficient $`w_V`$, use

```math
 w_V V\le w_V V^*\left[1+\tfrac23\log(M_t/M_t^*)
                         +\tfrac13\log(H_t/H_t^*)\right].
```

Here $`t`$ is the volume redshift and $`H`$ the radial distance
ratio. This is the tangent of a negative exponential in
log coordinates. Combine prefix log terms with the candle
terms, using natural logs with multiplier $`5/\log 10`$.

Process the prefixes in increasing redshift. For a positive
log term of weight $`a_i`$ save $`a_i/M_i^*`$. A negative log
term with magnitude $`b_j`$ can use any available amount
$`h\le b_j/M_j^*`$ from an earlier prefix $`i`$. Convexity
of minus log gives

```math
-hM_j^*\log\frac{M_j}{M_j^*}
\le -hM_i^*\log\frac{M_i}{M_i^*}
-\sum_{i<k\le j}hy_k^*\log\frac{y_k}{y_k^*}.
```

Only interval atoms participate in this sum. Its weights
are the reference shares of the actual cumulative distance.
Cancel the first term against the positive term and reduce
both available amounts by $`h`$. Use later available prefixes
first. Any remainder can use the same inequality from
the origin with only intervals on the right. Use
$`\log r\le r-1`$ for unused positive terms. Keep the
height log as one atom. The allocations round down so
the cancellations do not exceed either balance.

At the reference the score is $`s_0`$. Its increase is
bounded by the sum of

```math
 f_i(u_i)=a_i c_* [g_i(u_i)-g_i(u_i^*)]
             -b_i\log(g_i(u_i)/g_i(u_i^*)),\qquad b_i\ge0.
```

Here $`a_i`$ includes all remaining linear terms. Neither
the log image nor a union of signs was assumed convex.

### A support bound with only one integration variable

Let $`D_i=-g_i'>0`$ and $`B_i=b_i/g_i-a_i c_*`$. Then
$`f_i'=D_i B_i`$, with $`B_i`$ nondecreasing. For every level
$`u`$ the atoms whose proposed densities exceed $`u`$ form a
suffix. So do those of **any other** increasing history.
Integrating the difference of the two suffix sums of $`f_i'`$
over $`0\le u\le5`$ gives the total difference of the separable
functions. At a particular $`u`$ one either adds a suffix of
the reference's low group or removes a prefix of its high
group. Taking a maximum independently at every $`u`$ only
enlarges the bound.

On an interval $`[l,r']`$ containing no interior reference
level, the reference groups are fixed. For additions take
the largest nonnegative suffix sum of $`D_i(l)B_i(r')`$
in the low group. For removals take the largest nonnegative
prefix sum of $`-D_i(r')B_i(l)`$ in the high group and
multiply by $`[(.28+r')/(.28+l)]^2`$. Take the larger answer
times interval width.

To see why, $`D_i`$ is proportional to the integral of
$`(A+u)^{-3/2}`$. Thus $`D_i(u)/D_i(l)`$ is nondecreasing in
$`i`$ and at most one. Indeed it is a weighted average
of $`[(A+l)/(A+u)]^{3/2}`$ over ordered supports. Multiplying
a list by such factors yields a sum bounded by its largest
nonnegative suffix sum, by summation by parts. For removal,
$`D_i(u)/D_i(r')`$ is nonincreasing with an upper bound
given by the displayed square, using $`A\ge.28`$ and
rounding the exponent upwards. This gives the prefix bound.
These comparisons remain valid for signed $`B_i`$.

Start with the reference levels, bisect the largest
remaining contribution and add **all** upper bounds.
Either a small total or the work limit stops refinement.
The remaining sum is included, even when nonzero. With
$`s=s_0+`$ that sum, every unguarded null satisfies

```math
 E[A+\theta S]\le\theta s-w_B^t Y_{B,T}.
```

Here $`A`$ is the centered acoustic score, $`S`$ the candle
score and $`Y_{B,T}`$ the vector of target acoustic means.

### The full calibration range

For no calibration or fixed matter this is already one
inequality. Otherwise write
$`\theta=(m/m_1)^{-p}(b/b_1)^q`$ with $`(p,q)=(.5,0)`$
or $`(.27,.13)`$. Cover the possible values of $`\theta`$
by intervals of length .001. In each choose a fixed
positive $`\lambda`$ on the matter reading and a fixed
$`\eta`$ on baryons, zero if $`q=0`$ and negative otherwise.
For the centered aggregate $`A+\theta S+\lambda Y_m+\eta Y_b`$
add the upper bound on

```math
 \lambda m_1\theta^{-1/p} u^{q/p}+\eta b_1 u
 -\lambda(.30)-\eta(.02244),\qquad u=b/b_1>0 .
```

For $`q=0`$ there is no $`u`$ dependence. Otherwise maximize
the concave power plus negative linear term by setting
the derivative to zero. Relaxing the physical baryon
interval is conservative. This supremum is convex in
$`\theta`$ since each expression is. Interpolation of
the two endpoint upper bounds dominates it. The left
side is affine in $`\theta`$, **so at least one of the
two endpoint inequalities must hold**. Repeat over
every interval. This is why a finite list of tests
covers the ungridded nuisance parameters.

## Decreasing density

[Implementation](checks/falling.py). Use a different reduction.
Transform to $`\bar m=.28`$ by the same formula. The new
$`\bar q`$ remains nonincreasing but may become slightly
negative. Only the **total** must be positive in this
relaxation. The effective level $`u`$ reproducing the
transformed integral at redshift .20 exceeds −.00002
since the radiation subtraction there is smaller
than .00002. The constant comparison exists on the full
domain. Before .20, cumulative integrals are at most
their constant-$`u`$ values. After .20 they are at least
those values, as are all later point heights. This
follows from the order of the prefix effective levels
and from $`\bar q(1.20)\le u`$. The same inequality holds
for the later volume. This one reference controls
**all** measurements of either type used in this score.

Use candle weights nonnegative through .20, nonpositive
afterwards and summing to zero. Their score has upper
mean $`S(u)`$ evaluated on the constant curve. It decreases
and is convex in $`u`$. In fact, the first and second
log derivatives of an integral are

```math
  -E[R]/2,\qquad (3E[R^2]-E[R]^2)/4,\qquad R=1/(A+u),
```

using height weights over that prefix. The first
increases and the second decreases with the endpoint.
Adding a later point with $`R=v\le E[R]`$ changes the
second expression's numerator at a rate proportional to
$`3(v^2-E[R^2])-2E[R](v-E[R])\le0`$.
The coefficient signs and zero sum give the assertion.

For the first six acoustic coordinates use nonpositive
weights $`w`$. Put $`L(u)=-w^tG(u)`$ where $`G`$ uses the
constant transformed level with ruler 147. This is positive
and decreasing. With matter and baryon coefficients
$`w_m\le0,w_b`$, the negative centered auxiliary score $`P`$
has lower mean

```math
 P_0(u)=w^tY_{B,T}+
 \min_{m,b}\{\sqrt{.28/m}\,(147/r_d)L(u)
 -w_m(m-.30)-w_b(b-.02244)\}.
```

The objective is concave in $`b`$ so check endpoints.
For a shared ruler use [.02184,.02304] with two
separate Gaussian guards beyond those limits. The
fixed-ruler score omits $`b`$. For $`m`$ take the full
range [.28,.31], including when the actual band is
narrower, or exactly .30 in the fixed experiment.
The positive inverse power of $`m`$ is convex. Take
a lower tangent at the proposed minimizer and check
both endpoints. We use only the resulting lower bounds.

The auxiliary guard covers $`u\le.40`$ using $`P_0(.40)`$.
For $`u\ge1.40`$ the log score alone has upper bound
$`S(1.40)`$. On the remaining interval use cells of
width .01. The chord between upper $`S`$ values is an
upper bound by convexity. For $`P_0`$, take the lower
endpoint values and subtract from each

```math
  1.1\times .75\, L(l)\,(.01)^2/[8(.28+l)^2]
```

on a cell starting at $`l`$. For each fixed $`m,b`$, the
scale is below 1.1, and $`G_i''\le .75G_i/(.28+u)^2`$
by differentiation. The bound passes through volume
by homogeneity and concavity of the geometric mean.
Therefore this lowered chord bounds every member,
hence their minimum. For any chosen positive slope
$`\lambda`$, the upper bound on $`S-\lambda P`$ is at
one of the two adjusted endpoints. Use a near-equalizing
slope and retain the larger bound. This supplies
[the second list of tests](JOINT-TEST.md).

### Independent absolute distance and step stress

In the fixed-ruler calibration sensitivity, add an
independent observation of $`I(1.05)/I_T(1.05)`$ at the
stated **fractional** SD. The increasing score ignores
it. On the decreasing side the upper mean of this
reading is $`\sqrt{.28/m}\,T(u)`$, with $`T`$ the normalized
constant integral. Use a nonnegative coefficient $`\alpha`$.
Now vary only the acoustic coefficients across cells.
At a chosen multiplier $`\lambda>0`$ the lower minimization
uses $`\lambda L-\alpha T`$ instead of $`L`$, and the
centering constant is $`\lambda w^tY_{B,T}+\alpha`$.
A negative coefficient on the inverse power of $`m`$
gives a concave objective, minimized at an endpoint.
The curvature allowance needs only $`\lambda L`$ since
$`-T`$ is concave. Use the volume alone to guard below .40
and the added absolute reading alone to guard above 1.40.

Allow a step of either sign through .10, of absolute
amplitude at most $`e`$ independently under target and null.
The increasing weights have zero sum there. If the
decreasing weights sum to $`s_e`$ there, add $`e|s_e|`$
to the observed candle score and $`2e|s_e|`$ to its null
bound. The centered target shift can then be anywhere
in $`[0,2e|s_e|]`$. Every falling test contains this
same candle component. Account for **both endpoints**
in the joint probability. No assumption that the bias
has the same sign or size under the two models.
