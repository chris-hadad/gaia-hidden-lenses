# Which distances can a monotone density produce?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Definitions](MATCH.md) · [Score calculations](checks/geometry.py) · [Numerical accuracy](ACCURACY.md)

The [exact copy](MATCH.md#an-explicit-13-row-match) settles the union for the point measurements alone. A separate computation is needed to answer what those distances say about the increasing family or what happens if a measurement changes.

## The entire family at finite resolution

List the measured nodes in increasing order including any
subnodes of a linear response. Use an ordered list of
observables consisting of the first open interval, first
node, next open interval, next node, and so on. A point at
the origin may precede them. An interval returns the integral
of $`Kh`$, a node the value of $`Kh`$. For unit point mass or
Lebesgue measure $`\mu_j`$ on that piece define

```math
g_j(u)=K\int(A_m(x)+u)^{-1/2}\,d\mu_j(x).
```

At fixed $`m`$ every such value has a unique effective constant
density $`u_j\in[0,\infty]`$, since $`g_j`$ decreases from its
finite maximum to zero. In any open cell the effective
constant is between the two endpoint densities. For the
first cell the unmeasured end is bounded only by zero in
the increasing case or infinity in the decreasing case.
Equivalently, each interval integral lies between the two
constant-density integrals evaluated using its endpoints.
Consequently the $`u_j`$ are ordered in the specified direction.
This is also sufficient in closure. Use each constant in its
open cell and each node value at the node. Clip at finite
positive limits. Use separate smooth steps on intervals of
length $`\epsilon`$ to the left and right of each node, keeping
the node value exactly. Extend the final level to 3.4.
Dominated convergence gives the observables. On our bands
$`h<2`$, so the change per cumulative distance is at most
$`4 K n\epsilon`$ for $`n`$ nodes (including an origin if used).
Clipping a zero to $`\eta`$ changes $`h`$ by at most
$`\eta/(2\cdot .28^{3/2})`$ on the bands. Limits with unbounded
density remain separate from physical histories. Compactify
each density by $`(1+u)^{-1/2}`$ to get a compact image, even
when $`m`$ varies. These constructions do not invoke a redshift
mesh with unbounded holes.

**Increasing.** Replace $`m`$ by the band floor and add
$`(m-m_{\rm floor})x^3`$ to $`q`$. Every prediction using $`h`$
is preserved and the density remains positive nondecreasing.
This argument stops at extra observations of $`m`$ or a
matter-dependent ruler. For fixed $`m`$ the exact chain in
observables is

```math
0\le y_1\le g_1(0), \qquad 0\le y_{j+1}\le
f_j(y_j),\qquad f_j=g_{j+1}\circ g_j^{-1}.
```

Each $`f_j`$ is increasing and concave. Its derivative at
$`g_j(u)`$ equals the ratio of the two integrals of $`h^3`$
at constant $`u`$, later divided by earlier. The logarithmic
derivative of each integral in $`u`$ is $`-3/2`$ times a
weighted average of $`1/(A_m+u)`$. Since the later support
is to the right, the ratio is nondecreasing in $`u`$ and
therefore nonincreasing in $`y_j`$. Continuity extends the
inequality to the endpoints. Convexity passes to **linear**
images, even a map that loses a coordinate.

A certificate in observed coordinates needs only tangents.
For any proposed observed score $`w`$ and linear observation
matrix $`B`$, start with $`B^Tw`$. Eliminate the last coefficient
$`b`$ using $`b\,y_{j+1}\le b_+(\alpha+\beta y_j)`$ where
$`\alpha+\beta y_j`$ is any upper tangent to $`f_j`$. Accumulate
the constant and add $`b_+\beta`$ to the preceding coefficient.
Repeat to the first and use $`b_+g_1(0)`$. This is an upper
bound on the support for **any** finite choice of tangency
densities. The witness is checked independently for ordering
and gives an upper bound on the minimum distance. The [checker](checks/geometry.py) only uses the resulting levels and weights. Tied-level least squares was used to suggest them.

**Decreasing.** Moving $`m`$ down can break the order.
Moving it up can make the tail negative. Include the matter
range explicitly. Even the one-node set can fail convexity.
At fixed final height $`h_X`$ its first integral is at most

```math
\int_1^X \frac{h_X\,dx}{\sqrt{1+(A_m(x)-A_m(X))h_X^2}}.
```

This is strictly convex in height and increases with $`m`$
on its domain. Take two different constant densities at
the top matter value. Their midpoint in observable space
exceeds that bound there, hence also at any lower $`m`$.
[The fixture](checks/test_reader.py) tests this failure numerically.
For exact matching use the target's last height to bound
$`m`$ above by positivity. At $`m\ge.3`$ the adjusted target
density is already decreasing from the first anisotropic
node onward. At fixed first height, the displayed upper
bound controls the whole initial interval. Equality is
attainable with a constant prefix in closure.

## Does putting the volume distance back help?

Write $`t=1.295`$, $`X=1.510`$. Temporarily omit $`K`$. Let
$`D=\int_1^X h`$, $`v=q(X)`$, $`u=q(t)`$, $`a=\int_1^t h`$.
Use $`L(u),R(u)`$ for constant-density integrals on $`[1,t]`$
and $`[t,X]`$, and $`H_t(u)`$ for the unscaled height. For a
decreasing history, necessity and sufficiency in closure are

```math
u\ge v,\qquad
\max(0,D-R(v))\le a\le\min(L(u),D-R(u)).
```

For an increasing history use $`0\le u\le v`$ and
$`\max(L(u),D-R(u))\le a\le\min(L(0),D-R(v))`$.
These follow immediately by inserting two cells. Apply the
full nonlinear map $`K[(t-1)H_t(u)a^2]^{1/3}`$. For example
the decreasing minimum occurs at $`a_0=\max(0,D-R(v))`$,
$`u=L^{-1}(a_0)`$ when the base pair is feasible. Every
feasible $`a`$ is larger or equal and $`u`$ smaller or equal.
If $`a_0>0`$, $`D-a_0=R(v)`$, which verifies attainability.
Otherwise take $`u=\infty`$ in closure. For the maximum or
any exact match use the feasible interval in $`a`$ directly.
Use strict inequality brackets for the full $`m`$ interval if
rejecting membership. A match at one $`m`$ suffices to show
failure to discriminate. Check equality limits separately.

For a useful lower bound on distance one may bound all
histories within a proposed distance $`d`$ by
$`|Y_j-Y_{Tj}|\le d\sqrt{\Sigma_{jj}}`$ and enclose the
displayed relations on that box. For a size-controlled test,
distinguish a local bound from a uniform statistic. One
option is to use an outer secant on a restricted height
interval and one-sided tests of the coordinates outside
that interval. Require every piece's test to reject.
With an independent present-height observation $`p=h(1)`$,
the decreasing family obeys the pointwise inequality
$`h(x)\ge[p^{-2}+A_{.31}(x)-A_{.31}(1)]^{-1/2}`$,
directly by order. This lower bound also propagates through
integrals and positive geometric means. As a function of
$`p`$ it is increasing concave. A chord is a valid lower
bound over its interval. Signed linear combinations must
respect the direction of each component bound.

## Power, failure modes and ceilings

Let $`Y\sim N(\mu,\Sigma)`$ with known common covariance
and fixed target $`y_T`$. If $`s\ge\sup_{\rm null}w^T\mu`$
and $`\sigma^2=w^T\Sigma w>0`$, reject when
$`w^TY>s+z_{.95}\sigma`$. Its size is at most .05 and
its target power is $`\Phi((w^Ty_T-s)/\sigma-z_{.95})`$.
Use an outward support threshold and include any rounding
in the implemented power floor. A single feasible mean at
whitened distance $`d`$ bounds every test by
$`\Phi(d-z_{.95})`$ by the simple Gaussian likelihood ratio.
For strictly positive definite noise the same holds for
limits by continuity in total variation. A noiseless
calibration is different. Its distributions are mutually
singular even for arbitrarily small mismatches. First
restrict each family to the **exact fiber** of the target
calibration. Only then take a closure in the other
coordinates and use the Gaussian bound there. For exact
$`m`$ keep that value throughout. For exact $`h(1)=1`$, keep
$`q(1)=1-m-r`$ fixed at the origin during smoothing. Start
the first transition to its right with every derivative
flat at 1. For a zero-noise transverse average at a
positive redshift one would need an exact integral after
smoothing, or a separate proof of an exact-fiber limit.
Equality of limiting integrals alone would be insufficient.
The finite-redshift calibration examples keep positive noise.

For a projection on a closed convex set, the variational
inequality along every feasible segment gives the matching
score $`w=\Sigma^{-1}(y_T-\mu_*)`$. Thus .80 requires
$`d\ge z_{.95}+z_{.80}\simeq2.48647486`$. When every standard
deviation is divided by $`f`$ the distance multiplies by $`f`$.

A union need not be convex. Requiring rejection of both
families controls the size over their union, since each
null is in at least one family. For any finite cover one
can subtract the sum of the target miss probabilities
from one without assuming independence. Report the
smaller of the feasible power ceilings. If the target
itself is in the union, a constant randomized level-.05
test attains that ceiling. Membership in its convex hull
alone would not suffice. A linear score valid on a hull
does control size over the original family.

For a specified score, whitened shifts bounded by $`\epsilon_N`$
on every null and $`\epsilon_T`$ at the target reduce the
certified margin by at most their sum by Cauchy–Schwarz.
For a feasible pair, adding their two bounds to its distance
still gives a ceiling. Neither result establishes a response
error budget for the actual instrument. The fitted dilation
pipeline need not be linear or positive.

## What could be resolved on the other side?

For increasing density the most favorable matter value
for copying is the lower edge. The support proof above
and [numerical evidence](proposals/linear.json) give these results
on the twelve ratios. Precision factors divide **every**
standard deviation with correlations held fixed. A factor
below one means there is already enough precision for
that single-family comparison.

| Metric | Matter condition | Whitened distance | Best power | Factor for .80 |
|---|---|---|---:|---:|
| v2.6 | .28 floor | [.3707107450, .3707107537] | .10131 | 6.70732 |
| v2.6 | .288 floor | [1.0211433595, 1.0211434063] | .26641 | 2.43499 |
| v2.6 | .30 fixed | [2.9903252059, 2.9903252063] | .91076 | .83151 |
| Paper | .28 floor | [.3819165385, .3819165386] | .10331 | 6.51052 |
| Paper | .288 floor | [1.0512554833, 1.0512554835] | .27639 | 2.36524 |
| Paper | .30 fixed | [3.0402456380, 3.0402457025] | .91855 | .81785 |

Power and factors here are rounded. The verified intervals and detailed output with the JSON option
include all thresholds, upper supports, weights, decimal
witnesses and outward endpoint rounding. For example, at
.28 the effective density in the first cell is .80657748.
From the first node through the fifth it is .82677115.
The final cell and node take .87008584 and 1.07611523.
Use separate flat transitions on either side of a node.
At width $`10^{-11}`$ the bound on the change in each
transverse ratio is below $`7.1\cdot10^{-9}`$, with radial
values unchanged. At .288 the near-optimal witness is
a physical constant .78704065. At fixed .30 it is .74433188.
A constant belongs to both directions. It is far from the
best decreasing solution.

Replacing transverse
distances by adjacent increments and keeping every radial
value gives .37067–.37072, .96262–.96263 and 2.52124–2.52125.
The first interval can be nearly irrelevant or worth
almost half a noise unit. A simultaneous shift of every
transverse measurement drops out of this control. [The linear map](checks/linear.py) transforms both covariance axes.

### How far could matter move before equality?

For a radial-only increasing copy, require all the
$`v_m(x_i)`$ to be nondecreasing. The upper edge is about
.27217797. With all twelve ratios evaluate **both**
integral slacks in every cell at the forced node values.
The upper edge in closure is [.27157493880, .27157493882].
All twelve inequalities hold at the lower end of that
bracket. At the upper end the maximum allowed integral
between .706 and .934 is too small. Nestedness certifies
the global threshold to this width. Downward shifts of
$`m`$ into the strict interior and cell smoothing give
smooth matches.

To copy $`h`$ everywhere one must take $`q=v_m`$.
The largest allowed $`m`$ is

```math
.3-\max_{x\ge4/3}
\frac{q_T(x)(2.7x-3.6)}{3x^4}\simeq .27093571.
```

The positive peak occurs at the larger root of
$`15.39x^2-33.84x+12.96=0`$, approximately 1.70489727.
Free lowering of the matter coefficient therefore defeats
even continuous expansion information for this example.
These are sensitivity prices in reference units.
They do not assign probabilities to the matter split.
