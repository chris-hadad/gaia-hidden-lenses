# When screening defeats any test

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**This section changes the question.** We ask about a parent
noise distribution *before* a possible screen. The
[ordinary conditional test](SCATTER-TEST.md) instead asks about
the distribution after all processing. The construction
below is a sensitivity calculation in specified independent
noise coordinates. It does not model the issuer's cuts.

## Two indistinguishable explanations

For a proposed innovation with density $`f`$, retaining with
probability $`w(x)\in[0,1]`$ and marginal probability at least
$`p`$ yields a density bounded by $`f/p`$. Conversely every density
$`q`$ under this cap is attainable by $`w=pq/f`$. Let $`f_0,f_1`$
be centered normal densities with standard deviations 1 and
$`s<1`$. The two families meet exactly when

```math
p\le p_*=\int\min(f_0,f_1)
  =\Pr(|G|\le d)+\Pr(|sG|>d),\qquad
 d^2=\frac{-2\log s}{s^{-2}-1},
```

where $`G`$ is standard normal. Integrate the common upper
envelope for a shared density, or normalize the smaller
density point by point to attain the bound. See
[the trimming literature](SCATTER-SOURCES.md#statistical-context-and-rights).
This is equality of complete laws, including the selection
indicators and sample size if we repeat independent attempts
at the same retention. Conditioning on a given count preserves
it. Recorded failures here have flags but no values. No test
on the retained values and flags, even at infinite sample size,
can beat .05 worst-case power at size .05. A rule can always
randomize at .05.

The selection functions under the two explanations need
not agree. This is appropriate for uniform validity over
unknown mechanisms. The narrower parent can lose central
values. If it is known to be unscreened, an exact match
by screening the broader parent alone requires $`p\le s`$,
from the peak density ratio. Acceptance proportional to
$`\exp[-(s^{-2}-1)x^2/2]`$ realizes that match.
Independent known cuts, an authenticated common algorithm,
or measurements on failures change the problem.

One can generate the full $`N`$-dimensional illustration by
accepting scalar innovations and multiplying the resulting
vector by a fixed square root of $`C`$. Before screening,
the parent laws have covariance $`C`$ and $`s^2 C`$. The
released laws agree exactly after screening. One can also
apply this to a square root of a local block covariance
and then add independent shared Gaussian noise with
identical loadings in both worlds. Per-row selection before
whitening need not resemble selection on these innovations.
The pairing is a counterexample to automatic inference from
a parent law with unspecified selection.

## The optimal comparison when more must survive

Specify $`r`$ ordered **retained** innovations. For each one,
repeat fresh attempts until accepted. Bound the probability of
rejecting each attempt before its value is seen. The number
of attempts is random. We do not start with a fixed number
and remove a set fraction. The comparison uses the accepted
values alone. Use the lower retention
limit $`p`$ on **both** sides and the same limit on every
coordinate. Assume independent draws, or allow any sequential
law where at each step conditional on the preceding retained
values the next density obeys its cap. Under the null allow
arbitrary shifts of the unit normal, even varying with the
past. Start with a centered $`s`$-normal on the target. These
are assumptions on scalar inputs in a specified basis.
Independence of a different set of errors does not imply
them. No claim of immunity to general dependence.

For $`p_*<p<1`$, write $`L=f_1/f_0`$, and choose $`a<d<b`$ so

```math
q_0=\min(f_0,f_1/L(b))/p,\qquad
 q_1=\min(f_1,L(a) f_0)/p
```

each integrates to one. The two integrals before division
move continuously and strictly from $`p_*`$ to 1 as $`b`$ goes
to infinity and $`a`$ decreases to zero. The ratio $`q_1/q_0`$
equals $`L`$ between the radii, with constant plateaus $`L(a)`$
inside and $`L(b)`$ outside. Hence one optimal test against this
simple pair sums

```math
T(x)=\min(b^2,\max(a^2,x^2))
```

and rejects for small values, randomizing at a boundary if
necessary. The pair belongs to the two classes and supplies
an upper bound on worst-case power. It also *attains* the
worst case for this rule.

For any $`a\le t<b`$ the null probability of $`|X|\le t`$ is
at most the centered unit normal probability divided by $`p`$,
by the cap and the centered interval inequality. This is
exactly the probability under $`q_0`$. The smallest target
probability is one minus the two-sided $`s`$-normal tail
divided by $`p`$, attained by $`q_1`$. Thus the one-coordinate
scores, including the two atoms, are stochastically ordered
against this pair. Apply conditional quantile coupling in
sequence with fresh independent uniforms. This proves both
extremes for any monotone lower rule, even with the indicated
sequential dependence. The attaining pair uses independent
coordinates. There is no need to estimate a screening curve
from observed outcomes.

### A nonzero target miss

Keep the decision fixed. Suppose the underlying target
coordinates have fixed shifts $`m_i`$, $`\sum m_i^2\le E`$.
For $`F(t)=\Pr(|sG|\le t)`$ the shifted probability is at least
$`\exp[-m_i^2/(2s^2)]F(t)`$ by averaging the density ratio
at opposite points. Over the interval above, the smallest
retained CDF is therefore at least the centered worst CDF
times

```math
\max(0,1-\gamma m_i^2),\qquad
 \gamma=\frac{F(a)}{2s^2(F(a)-1+p)}.
```

This follows by subtracting the possible lost fraction
$`1-p`$ before dividing by $`p`$. The worst shifted score is
dominated by the centered adverse score with an independent
chance $`\min(1,\gamma m_i^2)`$ of replacement by its maximum.
In the integer implementation charge an extra $`J`$ points
for each replacement. If $`S(k)`$ is the centered success
with $`kJ`$ extra points, success falls by at most

```math
\gamma E\max_{k\ge1}\frac{S(0)-S(k)}{k}.
```

The sequence can stop once success reaches zero. This is
a conservative lower bound. It assumes no outcome rounding
and a fixed error vector before screening. The independent
Gaussian reference experiment and this screen are separate
models. Do not combine their guarantees by multiplication.

## A restriction motivated by clipping

The matching construction when both parents can be screened
can require preferential loss of small deviations. Impose
instead that target acceptance is nonincreasing in absolute
innovation measured from the fixed reference. The null can
keep its original freedom or have the same monotonicity
constraint. This covers independent thinning, saturating
weights and symmetric rejection of outliers. It is not a
model of the survey pipeline.

The most difficult centered target is now unscreened. A
decreasing weight cannot reduce any centered interval
probability by conditioning. Use constant thinning to match
the number accepted. If $`p\le s`$, the null can still give
the same law. Otherwise keep $`q_0`$ as above with $`b`$ chosen
by its own normalization equation and set $`q_1=f_1`$. The
null acceptance giving $`q_0`$ is itself nonincreasing.
The endpoint $`b`$ can now fall below $`d`$. The likelihood
ratio becomes $`p L(x)`$ up to $`b`$ and $`p L(b)`$ thereafter.
There is no inner plateau. Use $`a=0`$ and the same
monotone comparison and endpoint refinement with the
new odds. For target shifts the unscreened Gaussian CDF
still supplies a lower bound for each folded coordinate,
so use $`\gamma=1/(2s^2)`$. This restriction is on
acceptance in the stated coordinates. The same unknown
choice is not assumed in the two least favorable worlds.

## Numerical brackets

[Grid and powers](checks/scatter/selection.py) · [Separate calculation](checks/scatter/independent.py)
· [Artificial checks](checks/scatter/test_selection.py).

* **Lower.** Round each $`T`$ to its nearest level on $`J`$
  equal intervals from $`a^2`$ through $`b^2`$, assigning integer
  scores 0 through $`J`$. Convolve the two discrete laws and
  spend .05 minus .000001 at the null, including a fractional
  tie. The target probability less .000001 is attainable
  under the arithmetic allowances. This is an explicit decision.
* **Upper.** Consider the independent pair only. Give an
  observer an extra random endpoint label. At a value whose
  odds $`l=q_1(x)/q_0(x)`$ lie between adjacent endpoint odds
  $`u>v`$, choose the high label with probability $`(l-v)/(u-v)`$
  under $`q_0`$.
  At the plateaus use the endpoint directly. Under $`q_1`$
  multiply the two label probabilities by $`u/l`$ and
  $`v/l`$ respectively in the interior. They sum to one.
  The joint likelihood ratio now depends only on the label.
  Its log is affine in the integer score. Integrate within
  each interval, keeping any atoms. The best label-sum
  test at .05 plus .000001, with .000001 added to its power,
  bounds even the best continuous test under the numerical
  assumptions. A monotone rule chosen for the lower calculation
  need not be optimal on its own rounded data.
* Use actual polynomial support through $`rJ`$, no cyclic
  aliasing. Guard normalization and negative roundoff at
  $`5\,10^{-9}`$. At the five preset retention points use
  $`J=256`$ where the laws can be separated. Bisect up to
  14 times using 128, bracket outwards at 512, and recheck
  a wider pair in .0001 units. Classes shrink with increasing
  $`p`$, so the optimum is monotone. The lower discretization
  need not be. The second calculation uses positive Gaussian
  integrals on each subinterval, direct convolution by
  repeated squaring and trims at most $`10^{-15}`$ probability
  per tail per multiplication. Check mass to $`3\,10^{-9}`$.
  Use 40 intervals at the preset points and 64 at the wider
  bracket, and margins of .000002 on size and probability.
  Report only digits supported by the independent checks.
* The numerical margins assume stable binary64 special
  functions, root finding, integration and convolution.
  These are verified computations on this installation,
  without formal interval validation. The exact analytic
  game and overlap do not depend on those discretizations.

## How a naive test can fail

Keep independently the central fraction $`p`$ of unit normal
draws, i.e. $`|X|\le z_p`$. Then each square has characteristic
function

```math
\psi(t)=\frac{\mathrm{erf}(z_p\sqrt{(1-2it)/2})}
               {p\sqrt{1-2it}}.
```

Invert $`\psi(t)^r`$ at $`c_r`$ with two quadrature grids.
For $`t\ge1`$, removing the omitted mass from the uncut integral
bounds the modulus by $`(5^{-1/4}+1-p)/p`$. For two factors
use instead $`2/\sqrt t`$ apiece. Indeed the uncut modulus
is at most $`1/\sqrt{2t}`$ and integration by parts on the two
Gaussian tails gives a combined contribution at most
$`2\phi(z_p)/(tz_p)`$ before division by $`p`$, with $`p\ge.92`$.
The integrated absolute remainder after division by $`t`$
is below eight times the first bound to power $`r-2`$.
Keep the four-sigma threshold distinct from a central
fraction chosen by a loss count. Neither reproduces actual
iterative selection, class mixing or fitted residuals.
