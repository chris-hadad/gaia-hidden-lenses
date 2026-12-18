# Turning the angle into an information bound

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Forward model](RULERS.md) · [A result for any rule](HIDDEN-DISTANCE.md)
· [Protecting both signs](SIGN-TESTS.md) · [Arithmetic](ANGLE-PRECISION.md)

## One extra scalar

Put $`x=1+z`$, $`A_m=mx^3+.00009x^4`$, $`h=(A_m+q)^{-1/2}`$,
$`I(x)=\int_1^x h`$ and $`U=299792.458/70`$ Mpc. Keep the fixed
turn $`q_T=.69991 x^{-2.7}\exp(3.6(1-1/x))`$ at $`m=.30`$ and
$`b=.02244`$. Each rival has any positive smooth residual of
one sign of derivative through $`L=3.4`$. Retain $`m\in[.28,.31]`$
or $`[.288,.31]`$ and $`b\in[.020,.025]`$. The two signs share
one false-alarm budget in the sense that a single rule must
have size at most .05 against every rival. Its power is its
probability to report the turn if that specified target is
true, minimized over allowed target nuisances.

The original observation consists of all 2,884 brightnesses
with unknown standardized level per survey group, 13 acoustic
ratios and two correlated physical densities. For each
hypothesis set $`d=(.49m,b)`$ and $`t=100r_*/(U I(1091))`$.
The hypothetical observation errors in the new block have
covariance $`C`$ in $`(d,t)`$ order. Use the units in
[the measurement audit](RULERS.md#what-was-compressed). If $`V=C_{dd}`$,
$`c=C_{dt}`$, $`a=c^tV^{-1}`$ and $`\sigma^2=C_{tt}-ac`$,
the extra information against rival $`i`$ comes from

```math
u_i=\frac{t_i-t_T-a(d_i-d_T)}{\sigma}.
```

This follows by subtracting $`a`$ times the observed density
vector from the angular reading. The transformed error is
independent of both density errors and, initially, of the
late errors. It has standard deviation .00019742250 in the
units of $`100\theta_*`$. The regression coefficients on
$`\omega_{bc}`$ and $`b`$ are about −.0595774 and .1677044.
The angular coordinate by itself has SD .00021079374.
Both the variance and the mean change under conditioning.

The [coordinate check](checks/angle/pressure.py) uses the rising example
from the previous release-error comparison. Adjust its angle
to make $`u_i=0`$ for the check. Then both the density-only and
full squared costs are .74300. Taking a submatrix of
**precision** in place of the density marginal would give
.84701. Ignoring the correlations with the angle gives .83423.
Changing one correlation sign still leaves a positive definite
matrix, but gives 1.10023. Rescaling the signal to $`(m,b,\theta_*)`$
without changing both covariance axes gives 3.33302. The code
checks these against the original physical density units.

## What counts as a continuation?

The sign through redshift 2.4 is always required of a rival.
Beyond it we distinguish a free local question and a global
sign hypothesis. Require the same upper bound $`q\le2`$ from
$`x=B=11`$ onward for all histories. The target is either fixed
analytically or free after the join, with its last sign preserved
in the global version. The two definitions of $`r_d`$ and $`r_*`$
are given in [the model](RULERS.md#new-coordinates-and-two-rulers).
In the integrated version both horizons depend on the same
history, even if the angle is omitted.

Take a staircase rival smoothed to be constant near its last
endpoint, with level $`p`$ at $`L`$. The table also works for a
smooth prefix with all derivatives of positive order zero at $`L`$.
Fix $`e>0`$ with $`e\le2`$ and use $`q=e`$ from $`B`$ onward.
With $`F(v)=\int_L^B(A_m+v)^{-1/2}`$ the attainable interval of
the missing integral in closure is as follows.

| Assumption between the endpoints | Ordering | Lower | Upper |
|---|---|---:|---:|
| Local only | Free | 0 | $`F(0)`$ |
| Globally rising | $`p\le e`$ | $`F(e)`$ | $`F(p)`$ |
| Globally falling | $`p\ge e`$ | $`F(p)`$ | $`F(e)`$ |

An incompatible ordering is empty. In either global case
$`p=e`$ forces a constant extension. A fixed prefix with a
nonzero derivative of any positive order at the join cannot
have such an extension, even in the closure taken at fixed
prefix and fixed $`e`$. The bounds are pointwise,
and a long constant plateau with increasingly short transitions
approaches either extreme. With no sign condition use positive
levels approaching zero or infinity. The angle is
$`100 r_* /[U(I(L)+J+C_e)]`$, with $`J`$ in this interval
and $`C_e=\int_B^{1091}(A_m+e)^{-1/2}`$. The endpoints of
the angular interval are reversed. The chosen tail $`e`$ must also
be used in the drag horizon. This table describes an exact
subclass sufficient for constructing rivals. The positive tests
below cover tails which vary arbitrarily under the specified
order and cap.

The original profile search uses 33 open intervals and separate
point levels at seven acoustic heights. These are complete
predictions, with no fitted point at an effective candle
redshift. Smooth each transition within a shrinking neighborhood.
At a measured point use two ordered transitions on either side
holding its prescribed value. Constant endpoint levels have
flat derivatives. Keep any change needed to meet the cap on
the correct side of its boundary. The analytic target is
different. To approach its limiting plateau, retain its germ
just beyond $`L`$ and taper its derivative smoothly to zero.
Each continuation then stays at a level $`e_n<p`$ with $`e_n`$
tending to $`p`$ from below as the transition shrinks. Recompute
both horizons with that tail. A decreasing extension that is
literally constant from $`L`$ would not have the prescribed
derivative. Likewise a zero density in the construction stands
for a positive limiting sequence. All integrands are bounded
on finite intervals and dominated by integrable functions in
the sound horizons. Positive finite prefix integrals preserve
the logarithms. The full mean vectors converge and so do the
positive-noise Gaussian measures in total variation. This is
why we may use a limiting rival or target for a power bound.

## Why refitting matters

Against the analytic turn with scaled rulers and the release
covariance, the old rising example needs **15.15 Mpc more**
than is available even with zero residual everywhere beyond
the last local point.
Its conditional angular mismatch is at least 5.96 SD. The
global sign makes that at least 21.14 SD. For the old falling
example a constant continuation near 0.178 matches the
conditional angle in closure. The calculated limits allow
for the joint ruler change in the integrated example. They do
not treat the angle as free when the distance interval is too
short.

The [two-sign search](proposals/angle/search.json) and
[constrained refinement](proposals/angle/refined.json) change the **whole late
history**, both densities, the continuation and the two
likelihood weights. In the scaled, release-error, local
experiment with analytic target, the revised conditional
mismatches are only about +.0603 and −.00269 SD. The price
is instead in the original acoustic and brightness channels
and the densities.

Let $`v_i`$ be the old whitened differences, with one target
offset vector fixed at zero. Each rival uses its own offset
minimizer, a genuine choice of nuisance. Solve for the full
indicator design, never by subtracting a measured survey
residual. With both columns present the Gram changes by

```math
G_{ij}=\langle v_i,v_j\rangle+u_i u_j .
```

For a test $`\psi`$ and rival likelihood ratios $`L_i`$ relative
to this common target, each weighted integral of $`\psi L_i`$
is at most .05 times the weight. Bound the remaining integral
by the positive part. Thus for $`\lambda_i\ge0`$

```math
E_T\psi \le .05\sum_i\lambda_i+
 E_T(1-\lambda_1L_1-\lambda_2L_2)_+ .
```

The expectation depends only on $`G`$. The [two integrations](checks/angle/likelihood.py)
and [independent calculation](checks/angle/independent.py) check the
[likelihood inequality](JOINT-TEST.md#integration-for-either-sign-of-the-correlation)
on the original law. An upper bound on the best worst-case
power does not apply to every individual nuisance value.
No convergence or optimality of the proposal search is
required.

## Keeping the change gradual

A second test limits $`q`$ to $`[.05,2]`$ on the unseen
interval and bounds $`|d\log q/d\log x|`$ there by $`k`$.
The target and both rivals must all end at $`e=.5`$ when
$`x=B`$ and stay there. No new bound on earlier slopes.
Put $`a=\log p`$, $`b_1=\log e`$, $`t_1=\log(x/L)`$ and
$`D=\log(B/L)`$. The smallest and largest log densities
are the following envelopes.

```math
y_-=\max\{\log .05,a-kt_1,b_1-k(D-t_1)\},
```
```math
y_+=\min\{\log 2,a+kt_1,b_1+k(D-t_1)\}.
```

Necessity follows from each endpoint and the slope cap.
The envelopes obey the cap and boundary values. In the
examples $`|a-b_1|<kD`$, the endpoint values are interior
and the incoming slopes are strictly inside the limit,
including the target's slope $`-2.7+3.6/L`$. Mix the
envelope slightly with the straight chord to obtain strict
slack. Smooth the derivative in log coordinate, taper from
the actual endpoint germs over short intervals, then
correct its tiny integral error by a smooth interior bump
within the slack. Use smaller neighborhoods after each
choice of slack. The resulting positive smooth profiles
approach the bounds. Interpolating the log profiles
recovers intermediate distances. The argument would
not justify a nonflat forced chord joining a flat tail
at a saturated slope.

Apply [both integrals](checks/angle/bounded.py) to these envelopes.
In standardized angle units subtract the density regression
of each hypothesis relative to the target. There is a
zero-cost additional coordinate precisely when all three
translated intervals have a common point. Two separate
intersections with different parts of a target interval
do not suffice. Earlier and later prefix examples are
interpolated **in density levels and parameters**, then
all distances and both rulers recomputed. The two permitted
slope limits in the examples are design choices informed
by the forecasts.

For the correlation stress of [the simulation argument](HIDDEN-DISTANCE.md)
subtract $`r^t v_{i,\rm late}`$ as well and divide the remaining
difference by $`\sqrt{1-\|r\|^2}`$. For fixed original offsets
and late shifts $`v_{0,\rm late}=0,v_{1,\rm late},v_{2,\rm late}`$,
let $`[l_i,h_i]`$ be the translated ranges before this
subtraction. Every $`\|r\|\le R<1`$ still allows a common point
if and only if

```math
h_j-l_i\ge R\|v_{j,\rm late}-v_{i,\rm late}\|
 \quad\text{for every ordered pair }i,j .
```

This follows by checking every lower endpoint against
every upper and maximizing the scalar product along the
difference. Include only the late Gram. Coincident shifts
cost nothing. A limiting $`R`$ at least one includes all
nonsingular orientations. This is for the specified
examples, not a necessary condition for any other pair.
