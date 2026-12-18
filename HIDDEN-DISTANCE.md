# How to simulate the missing angle

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**If the turn and its rivals are defined only through redshift 2.4,
the angle adds less than $`3\times10^{-57}`$ to the best guaranteed
power in either synthetic experiment.** This bound applies to any
test, including nonlinear tests of the full observations. It requires
considerable freedom in the unobserved interval. It would be a mistake
to transfer the bound to a turn with a specified continuation.

[Assumptions](RULERS.md) · [Rational check](checks/angle/simulation.py)
· [How to reproduce the enclosures](checks/README.md#checking-the-angle) · [Source limits](RULERS.md#what-was-compressed)

## The claim

Use the same two densities, same 13 acoustic ratios, same relative
brightness observations and same error law in the two arms. Only
delete or retain the angular reading. In **both** arms allow all the
same nuisance choices, including the physical extension that sets
each ruler. In the scaled law the two rulers are prescribed by the
densities. In the integrated law, even after deleting the angle, the
tail can still affect the drag ruler.

Let $`V_0,V_1`$ be the suprema of the worst power on the target over
randomized rules with size at most .05 at every rival, without and
with the angle. Power is minimized over **all** permitted continuations
of the target's fixed late history and all its offsets. The rival may
be rising or falling through $`z=2.4`$. On $`2.4<z<10`$ both sides allow
any positive smooth density. At $`z\ge10`$ both require $`q\le2`$.
There is no global sign, slope or amplitude limit on the open middle
interval. Then

```math
0\le V_1-V_0<3\times10^{-57}.
```

This holds for both matter bands, both acoustic covariances and either
ruler law. It even allows the angular innovation to have **any known
correlation vector of norm below one** with the whitened late errors.
It does not allow arbitrary correlations among all the other readings.

Ignoring the angle proves the first inequality. For the second,
convert any proposed angle-using test into one using the smaller
observation. The conversion will be exact on a wide set of rivals.
Two scalar checks deal with the rest.

## Put the noise in a usable form

Write $`D`$ for the observed pair of densities, with mean $`d=(.49m,b)`$
and target $`d_0`$. With the notation of the [covariance calculation](RULERS.md#new-coordinates-and-two-rulers),
write the angle reading as

```math
T=t+a(D-d)+\sigma\big(r^t Z+\sqrt{1-\|r\|^2}\,N\big).
```

Here $`t=100r_*/D_M(z_*)`$, $`a`$ is the regression row, $`Z`$ is
the whitened late noise and $`N`$ is an independent standard normal.
$`D,Z,N`$ are independent. Use a blockwise whitening of the acoustic
and brightness measurements. We have $`\sigma<.000198`$ and
$`|a(d-d_0)|<.00102`$.

Center the late vector on the turn with the analytic continuation
and zero offsets. Project the whitened vector off all survey-offset
columns, then refill **only that subspace** with fresh standard
Gaussian noise. Call the result $`Y`$. It has identity covariance.
Its mean $`v`$ equals the projected late mean difference. This is
a feasible observation at the original history with some choice of
the free offsets. In fact the removed component belongs to the
whitened offset span, and the same offset can be changed by any
amount within that span. This operation never touches the acoustic
ratios. It removes an otherwise unbounded contribution to $`r^t v`$.
The test will be fed the inverse-whitened and recentered $`Y`$.

Now manufacture the additional reading

```math
\widetilde T=t_c+a(D-d_0)+
 \sigma\big(r^tY+\sqrt{1-\|r\|^2}\,N\big),
```

using $`t_c=1.238`$ for the scaled law and $`1.219`$ for the integrated
law. These are convenient intercepts for this proof, unrelated to
an observed value. This reproduces the **joint distribution** if
there is an admissible extension with

```math
t=t_c+a(d-d_0)+\sigma r^t v .
```

The reason is that $`Y-v`$ supplies exactly the required late noise,
including the newly drawn offset directions. Only the means must
be matched.

## Why the missing interval is long enough

Put $`X=3.33`$, $`L=3.4`$, $`B=11`$, $`s=1091`$ in $`x=1+z`$. Let
$`M=D_M(2.33)/r_d`$, $`M_0`$ its value at the reference turn, and
$`\sigma_M`$ the standard deviation of this one transverse ratio.
First consider histories satisfying

```math
|M-M_0|\le18\sigma_M,\qquad |r^tv|\le18.
```

The second condition is automatic for $`r=0`$. Hold the entire
history through $`L`$ and from $`B`$ onward fixed. Both horizons,
both density predictions and **every** late prediction stay fixed.
Write $`K=U/r_d`$ where $`U=299792.458/70`$ Mpc, and $`\eta=100r_*/r_d`$.
The angular condition requests a total distance $`D_M(z_*)/r_d=\eta/t`$.
The adjustable part is exactly

```math
K\int_L^B\frac{dx}{\sqrt{mx^3+.00009x^4+q(x)}} .
```

It can approach zero or its zero-density maximum while keeping
both endpoints and their derivatives. Retain the old positive
curve on shrinking endpoint neighborhoods, blend smoothly to
a very high or very low positive constant inside and use dominated
convergence. Interpolate the two resulting curves by convex
combination. Continuity gives every **interior** integral exactly.
The construction needs no change to the measured low-redshift
history or to the photon or drag horizon.

For $`F_m(u,v)`$ the integral with $`q=0`$, substitution of $`1/x`$ gives

```math
F_m(u,v)=\frac2m
 \left(\sqrt{.00009+m/u}-\sqrt{.00009+m/v}\right).
```

The smallest achievable total in closure is no more than

```math
M_0+18(.532)+K_{\max}\big(F_{.28}(X,L)+F_{.28}(B,s)\big).
```

The supremum is at least

```math
M_0-18(.532)+K_{\min}\left(F_{.31}(L,B)+
 (1-1/(.31B^3))F_{.31}(B,s)\right).
```

The last term uses $`q\le2`$ there and the lower tangent to
$`(1+u)^{-1/2}`$. In bounding from below first increase the matter
coefficient to .31. The angle varies by at most .004567 from
its intercept. The following intervals, rounded against the claim,
put every request strictly inside the uniformly available range.

| Ruler model | Common available distance interval | All requested distances |
|---|---:|---:|
| Scaled | 78.36–79.99 | 78.90–79.49 |
| Integrated | 79.38–81.58 | 80.13–80.93 |

Distances are in each history's drag units. The narrowest remaining
margin exceeds half a drag length. This is an interval argument for
each history, with one common simulation algorithm. The extension
can depend on the history and the fixed correlation, never on a
realized error.

## Two checks for the remaining rivals

Require the observed transverse ratio to be within $`16\sigma_M`$
of $`M_0`$ and $`|r^tY|\le16`$ before accepting the augmented test's
decision to report a turn. Inside the mean ranges above, that test
already has size at most .05 at the constructed rival. Outside
them, a check must pass despite a discrepancy of more than two
standard deviations, since $`\|r\|<1`$. Its probability is less
than .05. No assumption of independence of the checks is needed.

At the target the brightness part of $`v`$ vanishes. Its acoustic
part is zero with the scaled rulers. For the integrated rulers,
changing $`q`$ anywhere at or before drag in cosmic time can change
the inverse ruler by a factor of at most
$`\sqrt{1+2/(.28\cdot1061^3)}`$. The fractional change is less
than $`4\times10^{-9}`$. Each reference ratio is below 55 and
both acoustic covariance eigenvalue floors exceed .001. Thus
$`\|v\|<.0001`$. This bounds both standardized mean drifts.
A union bound charges less than $`4\Phi(-15.9999)<3\times10^{-57}`$
of target power. The simulated test before these checks has at
least the original worst-case target power because it too is
evaluated at a permissible target. Taking suprema proves the claim.

This proof still works if the conditional angular noise scale
is decreased, with the regression held fixed. It also works with
an exact independent angle by putting $`a=0`$ and $`\sigma=0`$.
It uses exact **interior** matches, so it does not require a
continuity argument for a singular angular observation.

## What the small number measures

The very small number comes entirely from the Gaussian tail charge.
It is not a numerical estimate of either optimum, let alone a
tolerance for modeling real measurements. The argument could use
a very large temporary excursion in $`q`$. Restricting that excursion,
fixing a continuation or requiring the sign to persist removes a
premise. Extra observables in the distant interval could also
prevent the simulation.

[The standard-library check](checks/angle/simulation.py) uses rational
comparisons. It brackets the reference integral with two sets
of 2,048 rectangles split at the maximum of the turn. On each
one, bracket the polynomial and the residual separately. Bound
the exponential by its first 18 terms and twice the next term
for the tail. Verify roots with integer powers. In scale factor
the integrated horizon has decreasing bounding functions with
$`q=0,2`$. Use 4,096 rectangles to the photon epoch and 128 from
there to drag. Bound the ratio by separately bracketing the
short extra integral and the photon horizon. Exact two-by-two
minors check the paper errors. The full verification checks the
same eigenvalue and transverse bounds on the release matrix. The normal tail checks
use $`\phi(x)/x`$ with the exponential majorized by the reciprocal
of a positive partial sum for $`\exp(x^2/2)`$. No simulated tail
frequencies or subtraction of two nearly equal numerical optima.
