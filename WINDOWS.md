# Why the measurement operator changes the verdict

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**An exact degeneracy disappears and the experiment still
has almost no power.** In one overlapping example the
twelve averaged ratios can all agree. Adding the low
volume ratio now excludes every decreasing history at
exact equality. Nevertheless a feasible decreasing history
bounds size-.05 power under v2.6 below .05119. The measured
quantity here is a specified linear average. It is not
the fitted DESI dilation pipeline.

[Point experiment](MATCH.md)
· [Weighted certificates and histories](proposals/windows.json) ·
[Window proof code](checks/windows.py) · [Linear solutions](proposals/linear.json).

## What survives the change?

Average each of $`M`$ and $`H`$ over the same nodes. The first
pair has weights $`(49,104,55)/208`$ at .400, .510 and .608.
The second uses $`(1,2,1)/4`$ at .608, .706 and .804. Change
.400 to .390 in the stress version. Both versions keep the
other four pairs and the same covariance. This preserves
the first two central redshifts as weighted means only in
the unshifted case.

| Synthetic response | Old .308 copy, distance | Increasing, .28 floor | Increasing, .288 floor | Best decreasing, with BGS |
|---|---:|---:|---:|---:|
| Overlap | .0691084 | .358983 | 1.011393 | [.01136678, .01137538] |
| Shifted edge | .0746684 | .358055 | 1.011509 | [.01542057, .01543626] |

The first three columns after the name concern twelve ratios.
For the old copy, evaluate the kinked root itself within
its sign bracket. The first low node is now below the
join. The residual is real, but one bad fit cannot show
that the family has been resolved.

**A fresh exact copy for each twelve-row window.**
At .308 we supply 18 strictly ordered effective
densities for each response. Work in the individual cell
integrals and point values. The 12 columns for the central
nodes and their immediately preceding cells form a lower
triangular square matrix with positive diagonal when the
two types of measurement are interleaved. All entries above
that diagonal vanish by construction. Fix the other columns.
Solve by interval forward substitution for the corrections
to those twelve values which give the exact target vector.
The corrections are below $`1.1\cdot10^{-14}`$. For each
corrected value both ends of its proposed density interval
of radius $`10^{-6}`$ straddle the value with slack above
$`2.3\cdot10^{-7}`$ in the measured coordinates. The density
intervals are disjoint, strictly ordered and positive.
Invert each scalar function by continuity. Smooth steps
within the open cells and a retuned intermediate plateau
give exact equality with each prescribed integral and
endpoint, as in [the point construction](MATCH.md).
No grid optimality assumption. The two examples can use
different rivals.

## A sharp inequality for adding $`V`$

Use $`t=1.295`$, and let $`x_i`$ be the three first-window
nodes in $`1+z`$ units, $`x_0=t`$. Let $`w_i`$ be the normalized
weights and $`s_i=\sum_{j\ge i}w_j`$. Write $`M,H`$ for the
first averaged pair, $`Z`$ for the last radial distance
ratio. For any upper matter coefficient $`\mu\in[.307,.31]`$
at least as large as the true $`m`$, replace $`q`$ through
$`x_3`$ by $`q-(\mu-m)x^3`$. It stays nonincreasing. This
is a **relaxation** allowing negative levels in the
inequality proof. They exceed $`-.13`$ since
$`.03(1.608)^3<.13`$. The total remains positive even
at the smallest allowed constant used below.

Define $`u`$ from the actual volume as in the
[first-cell argument](MATCH.md#what-adding-the-low-redshift-row-actually-changes),
now at $`\mu`$. Define $`c`$ by
$`K\sum_i w_i h_\mu(x_i,c)=H`$. The inverses are interior
near the target, which suffices for the local test.
For **every** covered decreasing history,

```math
M\ \le\ U_\mu(V,H)=
 K L_\mu(u)+K\sum_i w_i\int_t^{x_i}h_\mu(x,c)\,dx .
```

The first term uses the earlier volume bound. To prove
the second, put $`c_i`$ equal to the transformed level at
$`x_i`$ and $`J_i(a)=\int_{x_{i-1}}^{x_i}h_\mu(x,a)\,dx`$.
The true remainder divided by $`K`$ is at most
$`\sum_i s_i J_i(c_i)`$. Compare to a constant $`c`$. The
ratio of the change in $`s_i J_i`$ to the change in
$`w_i h_\mu(x_i,\cdot)`$ lies between

```math
\ell_i=\frac{s_i}{w_i}(x_i-x_{i-1}),\qquad
\ell_i\left(\frac{A_\mu(x_i)-.13}{A_\mu(x_{i-1})-.13}\right)^{3/2}.
```

This follows by the mean value theorem using the cubes
of the heights in the derivatives. [The enclosure calculation](checks/windows.py)
uses .31 in the numerator and .307 in the denominator
for the last factor. The three intervals are strictly
ordered, largest first. For example in the main response
they are contained in [.4457,.6935], [.1681,.2539],
[.0979,.1370]. The weighted height changes sum to zero
and cross at most once, from negative to positive, since
$`c_i`$ decrease. Multiplying by these ordered ratios gives
a nonpositive sum. This proves the cap without assuming
convexity of the decreasing family.

Even using $`\mu=.31`$, the target exceeds that cap by
.00151392 for the main window and .00255439 for the
shifted one in transverse ratio units. The first pair
and $`V`$ alone preclude an exact decreasing copy. Use
$`Z`$ for a stronger bound by setting
$`\mu=((K/Z)^2-rB^4)/B^3`$ at $`B=3.330`$. Positivity
guarantees that $`m\le\mu`$. At the target the two gaps
increase to .00286869 and .00387281.

## From impossibility to attainable power

Use a box of true means $`V,H,Z`$ within .040 of a marginal
standard deviation of the target (.055 for the shifted
case). Within it, $`\mu(Z)`$ is in the proven range.
At fixed $`Z`$, $`U`$ is convex separately in $`V,H`$.

* The volume generated at fixed first integral by a
  constant density is concave as a function of that
  integral. The later height is concave by the
  [adjacent-cell proof](GEOMETRY.md). The geometric mean
  is increasing and concave. Hence the increasing inverse
  taking $`V`$ back to the integral is convex.
* The derivative of the remaining term in $`H`$ is the
  ratio of the integrated and point cubic heights with
  weights $`s_i,w_i`$. The logarithmic derivative in $`c`$
  of that ratio is $`-3/2`$ times the difference in the
  corresponding averages of $`h^2`$. The integrated law
  puts relatively more mass in earlier cells by the
  ordered derivative ratios proved above. Inside a cell
  $`h^2`$ is at least its right endpoint value. Thus the
  difference is nonnegative. The derivative ratio decreases
  with $`c`$, so it increases with $`H`$.

Consequently the maximum of $`U-aV-bH+dZ`$ at any fixed
$`Z`$ occurs at a $`V,H`$ corner. [The checker](checks/windows.py)
uses four corners and subdivides $`Z`$ into eight intervals.
In each, invert $`V,H`$ at both matter endpoints to enclose
the decreasing solutions $`u,c`$ as functions of $`\mu`$.
For $`g=\int_1^t h^3`$, $`j=\int_1^t x^3 h^3`$ and $`h_t=h(t,u)`$,
implicit differentiation at fixed $`V`$ gives

```math
\partial_\mu L=\frac{h_t^2(t^3g-j)}{2(2g/L+h_t^2)}.
```

At fixed $`H`$, $`\partial_\mu c`$ is minus the point
cubic-height-weighted average $`E`$ of $`x^3`$. The second
term in $`U/K`$ has derivative
$`\sum_i w_i\int_t^{x_i}(E-x^3)h^3/2`$. Bound the
integrals at parameter corners by monotonicity. The
[quadrature bound](ACCURACY.md) extends to $`x^3h^3`$ on
these compact ranges, with modulus below $`10^7`$ since
$`m>.30`$, $`u,c>.6`$ and $`|x|<3.5`$. Multiply by
$`\mu'(Z)=-2K^2/(B^3 Z^3)`$ and use the mean value
theorem to enclose each segment from its internal center.
Take one common support over the full box. The signed
score is $`M-aV-bH+dZ`$. The [score coefficients](checks/windows.py) used in the proof are fixed decimals.

Outside the box one of six one-sided coordinate tests
has size at most .05 against the true mean. Require
rejection by **all** six plus the box score and the
independent design's increasing score on the twelve
window ratios, each with its own size-.05 threshold.
Subsets can overlap. The tests need no stochastic
independence. For a common improvement $`f`$, the union
bound on target misses uses their respective standardized
margins multiplied by $`f`$. For the distance lower bound
take the smaller of box margin and side width. The
upper bound uses a complete feasible history, including
all remaining nodes and full covariance. The tiny last
residual is a limiting case, not a regularity assumption.

| Response with BGS | Current power ceiling | Necessary common precision factor | Verified sufficient factor | Guaranteed power there |
|---|---:|---:|---:|---:|
| Overlap | .051185 | 218.58396 | 218.8 | .80016 |
| Shifted edge | .051613 | 161.08019 | 161.3 | .80024 |

At the current errors a randomized .05 rule is a lower
bound. The intersection of outside tests need not have
positive power at these errors. No claim of a sharp
nominal-power test for this nonconvex family. The result
is a price of leverage under two synthetic response maps,
including a change in the outcome at infinite precision.
It would be misleading to assign either response or
any of these improvement factors to the actual survey.
