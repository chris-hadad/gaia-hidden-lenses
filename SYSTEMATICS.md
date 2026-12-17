# A bias threshold and an interpolation obstruction

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Conditions and noise](CANDLES.md) · [Numerical intervals](checks/response.py)
· [Exact bias calculation](checks/bias_limit.py) · [Between-knot calculation](checks/response.py)

## Exactly how much error could hide a turn?

For the 13 ideal acoustic ratios and 22 relative knots,
with fixed ruler, either matter band and **no external
calibration**, the sharp adverse error radius per knot
per side is between **.0118397796 and .0118397797 mag**.
The shift at each knot may vary independently in sign and
magnitude under each hypothesis. This defines a sensitivity
class, not a measured bias or a model of typical survey
errors. The acoustic means have no extra bias in this
calculation.

Above the critical radius, some smooth decreasing history
can reproduce the full joint mean after such shifts.
At the radius the means coincide in closure. For any
positive common Gaussian noise, however small, no
uniform level-.05 test can have worst target power above
.05 in either case. Below it, this exact obstruction
is absent. That alone gives no guarantee at finite noise.

**Why divide the span by four?** Let $`d_i`$ be a
rival’s predicted magnitude minus the target magnitude. The
best uniform shift leaves maximum absolute error
$`(\max d-\min d)/2`$. The two hypotheses can share the
remaining shift equally with opposite signs. This gives
one quarter of the range as the required radius. If only
the null could move, the price would double. A pure
common change is immaterial after the offset fit.

### Necessity

The [radial obstruction](SUBSETS.md#what-this-implies-for-the-combined-experiment)
eliminates increasing densities. In decreasing histories
the final radial ratio forces $`m\le m_*=.30+q_T(3.33)/3.33^3`$.
At $`m_*`$ allow the final density to vanish in the closure.
Write $`F(a,b;u)`$ for a constant-density integral at the
current $`m`$. Use $`a=1.05,t=1.295`$, $`b=1.7000000000000001`$
and $`c=1.706`$. Two different knots bound opposite ends.

* **At the first knot.** Let $`U(m)`$ be the constant
  level matching the volume at $`t`$. For the actual
  effective constant $`v`$ matching the integral to $`t`$,
  $`q(t)\le v`$ so the actual volume is at least the
  constant volume at $`v`$. Matching requires $`v\ge U`$.
  The earlier effective constant is at least $`v`$,
  hence $`I(a)\le F(1,a;U)`$. This upper bound increases
  with $`m`$. Differentiating the log volume at fixed
  value gives $`-U'`$ as the weighted average of $`t^3`$
  and the mean of $`x^3`$ under the $`h^3`$ weights on
  $`[1,t]`$, with respective positive weights $`h(t)^2`$
  and $`2\int_1^t h^3/\int_1^t h`$. This exceeds the
  $`h^3`$-weighted mean on $`[1,a]`$, giving a positive
  derivative of the upper bound. The positive root
  exists throughout the bands since the zero level
  gives larger volume there and volume tends to zero.
* **Near the second radial node.** The transverse
  integral to $`c`$ and the height there are fixed.
  For $`x<c`$, $`q(x)\ge v_c=q_T(c)+(.30-m)c^3`$.
  Thus $`I(b)\ge I_T(c)-F(b,c;v_c)`$. The subtracted
  term increases with $`m`$ since the dependence in
  the denominator is $`m(x^3-c^3)`$. The bound is
  smallest at the same $`m_*`$.

Consequently no rival can reduce the signed gap between
these two knots below the one at $`m_*`$. The inequalities
also hold in the limit of acoustic matches by continuity
of the strictly monotone inversions near the target.

### Attainability

Take $`m_*`$ in the [13-row construction](MATCH.md).
Keep the level $`U`$ through $`t`$ and use a second plateau
solving the integral to $`1.510`$. The two levels are about
.75080640 and .74482857. They decrease strictly down
to the first prescribed radial level.

In **each** subsequent acoustic interval $`[l,r]`$, use
the left level $`v_l`$ followed by the right level $`v_r`$.
Slide the step to match the required integral. The
target lies strictly between the two constant integrals.
This choice minimizes all intermediate cumulative
integrals simultaneously. Its value at $`x`$ is

```math
\max\{ I_T(l)+F(l,x;v_l),\ I_T(r)-F(x,r;v_r)\}.
```

Each term is a lower bound by monotonicity, and the
first applies before the switch and the second after it.
At $`b`$ the second applies strictly. The [checker](checks/bias_limit.py)
compared all 22 signed deviations. The minimum was
−.04736257136 to −.04736257135 mag at .05, and the
maximum −.00000345272 to −.00000345271 at the knot near
.70. This attains both bounds in one limiting history.

Take $`m`$ just below $`m_*`$. All the strict brackets
persist and all levels are now positive. Smooth each
jump after the volume point and before the first radial
point with separate flat-ended steps and tune the
middle plateau by continuity. In every later interval
smooth the downward step and retune its position.
Extend flat after the last node. These smooth densities
have **exact** acoustic means and converge in the candle
coordinates. The exact radius is an infimum because
strict positivity excludes $`m_*`$. At equality the
positive-noise argument uses continuity in total variation.
There is no assertion that a limiting match suffices
for a noiseless observation.

## What could change inside a bin?

We constructed two smooth nondecreasing histories with
the **same** present rate, $`m=.30`$, all 13 acoustic
ratios and all 22 candle values. At redshift .025 their
predictions differ by more than .01313 mag. Another
pair with changes confined to the interval between the
first two knots differs by more than .00395 mag at .075.
These are examples within the null, not the fixed turning
target. No deterministic interpolation of the shared
point values can approximate both midpoint magnitudes
with worst error less than half the discrepancy.

In $`y=\log(x/x_0)`$ start with $`q=.69991`$ and increase
$`\log q`$ with slope $`k`$ on the following intervals and
zero elsewhere. The first model has one pulse of width
$`2d`$ starting at $`p`$. The second has two pulses of width
$`d`$ beginning at $`.0002`$ and $`.0002+3d`$. Both are
constant outside the cell. The ending density is the
same. Convolve each slope with a nonnegative smooth
kernel of unit integral supported in $`[-10^{-12},10^{-12}]`$
in $`y`$. The two profiles still have the same start and
end, and $`-1\le w\le -1+k/3`$.

| Cell in $`z`$ | $`d`$ | Bracket on $`p`$ | Midpoint difference for $`k=.9`$ | For $`k=1.5`$ | For $`k=3`$ |
|---|---:|---|---:|---:|---:|
| 0 to .05 | .012 | [.012135,.012140] | .003925–.003927 | .006549–.006552 | .013134–.013141 |
| .05 to .10 | .0115 | [.01160,.01170] | .001184–.001196 | .001974–.001993 | .003953–.003990 |

For each bracket the unsmoothed difference of integrals
to the cell end changes sign with absolute margins above
$`7\times10^{-9}`$. Smoothing changes log density by at most
$`3\times10^{-12}`$ from the Lipschitz bound. Since
$`|dh/d\log q|\le h/2`$ and $`h\le1`$ here, $`10^{-12}`$
absolute integral padding suffices. The same signs hold.
Choose $`p`$ by continuity. The first model's integral to
the midpoint is increasing with $`p`$, hence bounded by
the two bracket values after padding. On each unsmoothed
piece the density is a constant times $`x^k`$, with
$`0\le k\le3`$. The [same disk bound](ACCURACY.md)
as for the positive cubic applies, using the analytic
power on each piece and splitting the integral exactly
at each transition up to decimal rounding.

The [second response](checks/candles.py) measures half the knot
magnitude plus a quarter at each adjacent midpoint,
using 0 and 2.4 as exterior endpoints. The one-quarter
effect for those examples is about .00328 at the first
knot, or .00099 at both of the first two in the second
cell. The operator preserves an arbitrary common magnitude.
It supplies an example of sensitivity, without modelling
survey selection or reproducing the actual posterior.
A rigorous response guarantee for the survey would need
a calibrated mapping on the allowed histories and
error bounds after standardization. The inverse-square
root is bounded above here, but no common positive
lower bound holds for arbitrarily large residuals.
Restricting slopes and scales, or using calibrated
finite response kernels with verified remainder and
cross-covariance, could support a different test.
