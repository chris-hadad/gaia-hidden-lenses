# Fixed errors, missing variance and calibration

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Conditional experiment](SCATTER-TEST.md) · [Loss test](checks/scatter/loss.py)
· [Trace problem](checks/scatter/trace_bound.py) · [Power](checks/scatter/partial.py).

## A sharp allowance without specifying the missing directions

Suppose in the $`r`$ whitened coordinates the actual conditional
law is Gaussian, still allowing arbitrary means, but with
covariance eigenvalues $`\lambda_i\ge0`$ satisfying

```math
\sum_i(1-\lambda_i)_+\le k
```

for a declared integer $`k`$. This is a budget on missing
variance measured in units of one standardized coordinate.
It is weaker than saying at most $`k`$ directions are affected.
It covers fixed shared effects at arbitrary values if removing
their covariance costs at most $`k`$ such units. The actual
budget must be known separately.

For $`c\le r-k-2`$ the small-ball probability is at most the
central chi-square CDF of rank $`r-k`$ at $`c`$. Equality is
possible. First condition one coordinate at a time to set
all means to zero, including deterministic coordinates. Clip
variances above one and, if necessary, decrease others to
make the sum exactly $`r-k`$. The CDF can only increase. Now
transfer weight from one fractional coordinate to another
at least as large until one reaches 0 or 1. Such transfers
increase the lower-tail probability in the stated range.
Iteration leaves $`r-k`$ unit weights and $`k`$ zeros.

Here is a proof of the transfer step, related to
[the gamma comparison literature](SCATTER-SOURCES.md#statistical-context-and-rights).
For positive weights $`u_i`$ on independent squared unit normals
let $`F`$ denote the CDF of their sum. Differentiating its
Laplace transform, $`\prod_l(1+2t u_l)^{-1/2}/t`$, gives

```math
(\partial_i-\partial_j)F(x)
   =2(u_i-u_j) f'(x),
```

where $`f`$ is the density of the same sum plus two independent
exponentials of means $`2u_i,2u_j`$. The augmented density
vanishes at zero. For positive weights the derivative under
the integral is justified by smooth gamma densities with
exponential tails and locally integrable powers at zero.
Pass to weight zero by continuity at a positive threshold.

For any sum of independent gammas of shapes $`\alpha_l`$ and
scales $`\beta_l`$ with total shape above one, let $`f_l`$ add
one exponential of scale $`\beta_l`$ to its density $`f`$.
Convolution or Laplace transforms give

```math
x f(x)=\sum_l\alpha_l\beta_l f_l(x),\qquad
 (xf(x))'=\sum_l\alpha_l(f(x)-f_l(x)).
```

The density starts increasing as a positive constant times
$`x^{\sum\alpha_l-1}`$, by scaling the convolution to the unit
simplex. At the first stationary point $`x`$, every $`f_l(x)`$
is no larger than $`f(x)`$ by averaging earlier values. Thus
$`(\mathbb E X-x)f(x)\le \max_l\beta_l\, f(x)`$.
In the augmented sum the mean is at least $`r-k`$ and the
largest scale at most two. This proves the needed sign,
without assuming an upper-tail order. It also proves that
at the same sum, in this range, **equalizing** all weights
minimizes the CDF. This follows by averaging pairs to the
equal vector or by finite transfers. The adverse concentrated
case extends to a fractional budget with one fractional weight.

### A converse for every decision rule

Use cutoff $`c_{r-k}`$. For a target with covariance $`s^2I`$
and squared miss at most $`E`$ the guaranteed power is
$`F_{r,E/s^2}(c_{r-k}/s^2)`$. To exclude the next integer,
randomize the zero-mean null over uniformly rotated projections
of rank $`r-k`$. Every component obeys the budget. Its mixture
has uniform direction and squared radius with $`r-k`$ chi-square
degrees. Randomize the target on its boundary sphere as in
[the unperturbed proof](SCATTER-TEST.md#power-and-optimality).
The likelihood ratio now has an extra factor $`x^{k/2}`$.
Its log is concave in squared radius $`x>0`$.

Take $`a,c`$ at probabilities $`10^{-8}`$ and $`.0500001`$ in
the mixed null. Check the mass of this annulus exceeds .05
and the following lower bound on the log ratio at $`a`$
minus that at $`c`$ is strictly positive.

```math
\frac{k}{2}\log(a/c)+
 \left(\frac{s^{-2}-1}{2}-\frac{E}{2rs^4}\right)(c-a).
```

Then every point in the annulus has odds at least as high
as every point beyond $`c`$. By exchanging rejection mass,
the target probability through $`c`$ bounds the power of any
size-.05 rule. In particular, a failure just beyond the
computed integer budget is an information limit for this
experiment. The converse covers randomized and nonradial
tests and does not assume that the centered ball remains
exactly optimal. On an original table the same obstruction
works for unrestricted nuisance means by mixing those means
to match the unused coordinates. Only this specified family
of Gaussian laws is at issue. There is no measured budget
on the actual experiment.

## How much shared variance is forced?

For a particular residual precision $`R`$ define

```math
\tau=\mathrm{tr}(R G)=r-\mathrm{tr}(R D),\quad
 C=D+G,\qquad D,G\succeq0,
```

where $`D`$ is block diagonal by candidate key. If $`G`$ disappears
from the repeated noise and the rest is unchanged, $`\tau`$ is
exactly the loss in the preceding definition because $`BGB^t`$
lies between zero and identity. An arbitrary common realization
moves the mean. We use no low-rank premise. In particular all
positive splits with this support are allowed. The **largest**
loss is $`r`$ at $`D=0`$. Convex combinations give intermediate
losses. The calculation here bounds the **smallest** one. The
same error matrix can therefore allow quite different behavior.

Maximize $`\mathrm{tr}(R D)`$. For any $`Y\succeq0`$ whose key
blocks dominate the corresponding blocks of $`R`$,

```math
\mathrm{tr}(R D)\le\mathrm{tr}(Y D)
                 \le\mathrm{tr}(Y C).
```

Take the exact same partition and total law for the two bounds.
**The initial search failed.** We tried adding log determinants of $`D`$ and $`C-D`$ to the linear
objective in correlation units, with positive coefficients
from .5 to .000008. The restricted curvature of the negative
barrier uses $`H\mapsto AHA+EHE`$ for inverses $`A=D^{-1}`$
and $`E=(C-D)^{-1}`$. We used a scaled Newton step and proposed the Gram factor
of the scaled second inverse as the dual. This adapts [the earlier scalar
method](MINIMUM.md) to the precision of an entire
contrast space. Those proposals stalled or failed our checks.

For the results use the [paired solver](checks/scatter/paired_solver.py)
and [its derivation](SHARED-TRACE.md#two-coupled-steps). It searches
for the two matrices together. We check both witnesses in the
original units without relying on optimization convergence or
duality equality.

### Arithmetic safeguards

Use stable binary64 arithmetic with [the earlier metric
limits](UNITE.md#numerical-safeguards), no
discarded mode. Recheck positive definiteness and both
products with $`\|P\|_\infty<1136`$, $`\lambda_{\min}(P)>.1225`$,
$`\|C\|_2<8.17`$. Computed symmetric inverse within $`2\,10^{-8}`$
relatively on every direction. Charge dot products through
2,884 terms at $`10^{-12}`$ times the sum of absolute products,
double for residuals. Norms and trace sums use pairwise or
nested reductions. There is no proof of the libraries.

1. **Residual operator.** Write $`X`$ for the full-rank integer
   nuisance basis. QR proposes a finite matrix $`T`$. Recompute
   $`U\approx XT`$, $`Z\approx PU`$. Bound their Frobenius
   residuals by $`e_U,e_Z`$ using doubled absolute products.
   Let $`W=P^{1/2} XT`$. Bound $`\|W^tW-I\|`$ by the computed
   $`\|U^t Z-I\|`$ with dot allowance, plus
   $`1136 e_U(2\|U\|+e_U)+\|U\|e_Z`$. Require less than .01,
   so $`W`$ spans the intended space. $`WW^t`$ differs from
   its exact range projector by at most the same error.
   Also $`\|C^{1/2}Z-W\|\le\sqrt{1136} e_U+\sqrt{8.17} e_Z`$.
   Expand both outer products and pay for forming $`P-ZZ^t`$.
   [The computed allowance](checks/scatter/contrast.py) gives
   $`-\eta P\preceq\widehat R-R\preceq\eta P`$ with $`\eta`$
   below .0001011. Charge $`N\eta`$ on each endpoint since
   $`\mathrm{tr}(PD)\le N`$.
2. **Primal.** Check that all off-block entries vanish and
   certify the small positive blocks by exact rational
   elimination on their floating entries. For a factor
   of the computed $`C-D`$, bound its Gram residual by $`e`$
   in maximum absolute row sum including dot error. Contract
   by at least $`1+2\,10^{-8}+1136e`$. Independently factor
   $`P\approx LL^t`$ and check $`1.000001 I-L^t D L`$ with
   the full product allowance, plus
   $`\|D\|_\infty\|P-LL^t\|_\infty`$. Require this second
   charge below .000008. The nonzero eigenvalues agree
   with those of $`D^{1/2}LL^t D^{1/2}`$. Hence $`D/1.00001`$
   works when both checks pass. Allow .00005 absolute
   on $`\mathrm{tr}(\widehat R D)`$ before contracting,
   using the two Frobenius caps $`10^5`$ and 100.
3. **Dual.** Take the returned finite factor $`Z_*`$ to define
   an exact Gram. On each key recompute that short Gram
   and subtract the block of $`\widehat R`$. Propose the
   smallest nonnegative scalar diagonal repair numerically.
   Require exact rational positivity after the proposed repair
   plus $`10^{-10}`$ times one plus both block Frobenius norms.
   Pay twice that guard plus the repair. It covers the
   dot, subtraction and diagonal errors on blocks of size
   at most four. Price diagonal additions with the inverse
   allowance. Check the Gram cost by nested sums of column
   energies. Trace of the Gram below two million gives
   $`4\,10^{-12}(8.17)(2\,10^6)<.0002`$ arithmetic charge.
   Protect against the relative inverse error as well.
   Re-evaluate via $`L^{-1}Z_*`$, solve residual below .00001,
   energy below 4,000. The factor singular floor exceeds .34,
   its Gram defect is below $`4\,10^{-8}`$ and the inverse
   perturbation below $`3.4\,10^{-7}`$ relatively. Together
   these cost less than .007. Take the more conservative
   of the two prices. The primal and dual need not meet
   exactly. Use outward rounding in any decision.

## Partial changes and invisible errors

Shrink one component's standard deviation by $`s`$ holding
the other fixed. At zero miss $`Q`$ is a weighted sum of
independent squared standard normals with weights
$`1-(1-s^2)\lambda_i`$, where $`\lambda_i`$ are the eigenvalues
of the whitened component. Check the spectrum with independent
first and second moments in precision coordinates. For a
centered sensitivity calculate the CDF by characteristic
inversion, using two quadrature grids. If $`j`$ weights are at
least $`v>0`$, the omitted absolute integral above $`T`$ after
division by frequency is at most $`2(2vT)^{-j/2}/j`$.
Choose the smallest cutoff giving $`10^{-12}`$ by this bound.
Verify the two-weight cases independently by integration
over the length of one chi-square block. Numerical examples
are separate from the analytical trace and size bounds.

For a minimum shared mass at least $`m`$, the centered norm
succeeds at least as often as a uniform shrink of variance
by $`(1-s^2)m/r`$ when $`c_r\le r-(1-s^2)m-2`$. Reduce attenuation
to that mass if necessary and equalize. Conversely, if the
minimum is at most integer $`k`$, there is a split with
attenuation mass at most $`k`$. Raise it to $`k`$ and concentrate
it in $`k`$ entries for a CDF upper bound in the same lower-tail
regime. That comparison puts each weight in $`[s^2,1]`$.
For **any** rule, projecting to rejection and acceptance
cannot increase relative entropy, by convexity on each event.
If $`p`$ is power above .05 and $`u`$ total affected mass, then

```math
p\log(p/.05)+(1-p)\log((1-p)/.95)
 \le u(s^2-1-2\log s)/2.
```

This follows from the common-mean Gaussian divergence and
convexity on $`0\le\lambda_i\le1`$. Use the residual mass only
for tests on the projection. The full comparison uses
$`N-\mathrm{tr}(PD)`$ for that feasible split. No restriction
to a low-rank reconstruction or to a re-estimated matrix.

**A matched failure.** In coordinates whitening the whole
experiment, a normalized consequential contrast is a unit
vector $`v`$. Consider $`s^2 I+(2-s^2)vv^t`$. Replace $`v`$ by
a unit vector perpendicular to it with the same projection
length on the observed subspace. This is possible by rotating
the two components separately when both spaces have dimension
at least two. The same statement holds for observing the full
space by rotating there. For centered residuals the two $`Q`$
laws are identical, with all but at most one variance $`s^2`$
and the other at most two. Yet variance on $`v`$ is two versus
$`s^2`$. The argument applies to **any** single prior contrast,
including [the falling-history comparison](MINIMUM.md),
without computing its weights. Similarly protect the span
of any twelve contrasts by leaving their joint law unchanged.
At most twelve projected eigenvalues differ from $`s^2`$,
all by increases to at most one. Alternatively if only one
known direction shrinks, even an oracle sees only a single
informative normal score. Neither a quiet nor an ordinary
norm validates the part of the noise needed for calibration.
