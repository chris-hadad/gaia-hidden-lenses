# What a small residual can rule out

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

This is a design argument. No observed difference is required.
[Definitions and decision](SCATTER.md) · [Departures from the
variance model](COMPONENTS.md) · [Screening](SCREENING.md).

## A test with no cosmology in its size guarantee

Fix the measurement design. Write $`C`$ for the stated positive
definite covariance and $`P=C^{-1}`$. Given the design, suppose
$`Y`$ is Gaussian with **any** mean $`\mu`$ and covariance at least
$`C`$ in the positive semidefinite order. The design must include
all information used to specify the test. This is a condition
on the *retained, standardized* experiment. Gaussian raw noise
before selection is insufficient.

Choose an independent set of $`r`$ rows of contrasts $`A`$ and
a fixed center $`b`$ in the original units. Put

```math
B=(ACA^t)^{-1/2}A,\qquad
 R=B^tB,\qquad Q=\|B(Y-b)\|^2 .
```

Any whitening works. The main diagnostic is one comparison
of $`Q`$ to the **lower** .05 quantile $`c_r`$ of a central
chi-square with $`r`$ degrees of freedom. If covariance is $`C`$,
$`Q`$ has a noncentral chi-square law of rank $`r`$ and
noncentrality $`e=\|B(\mu-b)\|^2`$. To see the direction of the
inequality, rotate a standard normal so the offset is in
the first coordinate. Conditional on the others, the ball
is an interval of fixed length. Its Gaussian mass decreases
when moved from zero. Thus rejection probability is at most
.05, attained at zero projected miss. Covariance enlargement
adds an independent Gaussian vector that we can condition on,
so this conclusion still holds. Independent additive disturbances
need not themselves be normal. Correlated cancellation of the
standard normal is different. Arbitrary mean miss can instead
make the **upper** tail probability approach one.

The contrasts need not correspond to independent survey rows.
If $`X`$ has full column rank and the contrast kernel is its span,

```math
R=P-PX(X^tPX)^{-1}X^tP .
```

Indeed after whitening by $`P^{1/2}`$, both sides use the
orthogonal projection away from $`P^{1/2}X`$. Equivalently $`Q`$
minimizes weighted squared distance over the nuisance coefficients.
We can represent the statistic entirely by fixed differences.
Any true mean error left after the projection is retained in
power calculations. If $`C`$ is itself a functional of $`Y`$,
the stipulated conditional law must be justified or replaced.

### Repeats and ties

One edge per measurement joins a candidate vertex and a
survey vertex. An arbitrary additive term at each endpoint
can be annihilated by a cycle with alternating signs. Negating
the survey columns turns the matrix into an oriented incidence
matrix. Its kernel consists of constants on each connected
component. With $`N`$ edges, $`k`$ values, $`l`$ survey vertices
and $`j`$ components, this gives $`r=N-k-l+j`$. The fundamental
cycles obtained by adding successive non-tree edges have an
identity on those edges. They give a basis even with parallel
edges. Equivalently subtract one occurrence per value and
remove the span of the remaining survey differences. Keep the
full covariance in either route.

If the two frames match within each key, this removes **any**
mean or random effect common within that key and every fixed
or random constant by survey. It would erase all four of
[the previous hypothetical redshift effects](REDSHIFT.md).
No ability to test them is gained from exact cancellation.
Unknown associations, cross-key aliases, offsets varying
within survey or different responses within a key can alter
that interpretation. The lower-tail bound for arbitrary means
is still conditional on the noise law, including those links.

A second graph uses corrected redshift as the value. Remove
$`5\log_{10}(1+h)`$ using the reported heliocentric redshift $`h`$.
The radial prediction is then a single function of corrected
redshift $`z`$. A tie is a model equality at the printed
positions. It need not be a physical coincidence, a repeat
or exact after de-rounding. The three spaces use the same
measurements. In fact the cycle spaces are nested within
the smooth residual space here, since both redshifts agree
within key and the spline columns are functions of $`z`$.
The tie space contains the key space. Different components
of a chosen basis need not be statistically independent
until whitening.

### A smooth family for power only

Take $`b=5\log_{10}[z(1+h)]`$ and use one indicator per survey
and the continuous linear interpolator on knots 0 to 2.4
at spacing .025. The constant is already included. Use
all columns necessary for this span. Never choose the
knots on observed values. For any positive radial distance
function $`J`$, the assumed signal has shape
$`f(z)=5\log_{10}(J(z)/z)`$ after subtracting $`b`$. Allow free
survey levels. Assume for a particular power promise

```math
|f'|\le 8,\quad |f''|\le 20,\quad
 |\text{additional error per measurement}|\le .001\ {\rm mag}.
```

Derivatives are in redshift units. For example, if
$`J(z)=\int_0^z g(v)\,dv`$, $`g>0`$, then $`J(z)/z`$ averages
$`g(tz)`$ over $`0\le t\le1`$. With weights proportional to $`g(tz)`$
the first derivative of its log is the mean of $`t(\log g)'(tz)`$.
The second is the mean of $`t^2(\log g)''(tz)`$ plus the variance
of the first integrand. Thus $`|(\log g)'|\le2`$ and
$`|(\log g)''|\le 4`$ suffice, even allowing the variance to
be four. These bounds include constant inverse expansion rate,
coasting and the matter-only power law $`(1+z)^{-3/2}`$.
They are example conditions. We have no measurement establishing
the derivative or millimagnitude error limits for a real sample.

At a point in $`[u,v]`$ the interpolation error is at most
$`10(z-u)(v-z)`$ by the two-point remainder. Allow each true
redshift also to differ from the printed one by $`d=.000005`$,
assuming the derivative bounds out to the true positions.
In addition to the stated extra error, charge

```math
d\left(8+\frac5{\log 10}
       \left[\frac1{z-d}+\frac1{1+h-d}\right]\right)
```

for the displacement of the shape and both baseline factors.
This allows arbitrary signs and dependence. It does not cover
unbounded velocity or source-association error. For the resulting
vector of upper limits $`v_*`$, the actual squared miss is bounded
by $`v_*^t |P| v_*`$ with absolute values entrywise. The chosen
interpolant is one feasible set of coefficients in the full
precision minimization. Also check against
$`1136\|v_*\|^2`$. No row error or prediction is saved.

If outcomes were also rounded within $`d`$ magnitudes of a
continuous Gaussian draw at the fixed design, the resulting
movement in radius is at most $`a=d\sqrt{1136N}`$ since
$`R\preceq P`$. In that variant require a reported radius at
most $`\sqrt{c_r}-a`$, and evaluate the target at
$`\sqrt{c_r}-2a`$. No rounding error distribution is needed.
These protections do not imply a Gaussian law on a discrete
grid. A future numerical implementation would also have to
allow for its own computational error and abstain on a tie
that could move the decision.

## Power and optimality

Under $`s^2 C`$, $`0<s<1`$, the success probability of the
unadjusted ball is

```math
F_{r,e/s^2}(c_r/s^2),
```

where the second index denotes noncentrality. At zero miss
the normal likelihood ratio against the centered null
decreases with $`Q`$. Neyman–Pearson makes this power optimal
even among randomized tests on the $`r`$ coordinates. The
analogous $`N`$-coordinate comparison with the true mean
known gives an upper bound for the entire experiment. For
arbitrary nuisance coefficients on **both** sides the
$`r`$-coordinate maximin ceiling also applies to tests on
the original table if the alternative includes every such
coefficient. In whitened nuisance coordinates mix the target
mean with an independent Gaussian of covariance $`(1-s^2)I`$
and center it at a fixed nuisance mean on the null. These
coordinates now have identical independent laws. The same
construction on *all* coordinates shows that arbitrary
alternative means cap the worst power at .05. Allowing
arbitrary means under the null alone is different.

Suppose target miss can be anywhere in a ball of squared
radius $`E`$. Mix on its boundary uniformly. Relative to the
centered null the likelihood ratio at $`Q=x`$ is proportional to

```math
\exp[-(s^{-2}-1)x/2]\, M_r(\sqrt{Ex}/s^2),\qquad
 M_r(t)=\mathbb E\exp(tU_1)
```

for a uniform unit vector $`U`$. In the series for $`M_r(\sqrt y)`$
the coefficient at $`y^j`$ is $`1/(4^j j!(r/2)_j)`$, from the
even moments of a spherical coordinate (also valid in dimension
one). Its logarithmic derivative in $`y`$ is the average of
$`1/[2(r+2j)]`$ weighted by those terms. Increasing $`y`$ shifts
weight to larger $`j`$, so this derivative decreases. In particular
$`E\le r s^2(1-s^2)`$ makes the likelihood ratio decreasing.
The ball gives its worst target probability on that sphere,
proving a maximin result on this whole class. More generally
the log ratio is concave in $`x`$, so it suffices that the
ratio at $`c_r`$ be no larger than at zero. A single shift in
a *known* direction is a different problem.

The last criterion is also necessary for optimality of this
ball in the stated spherical game. Otherwise transfer equal
centered-null mass, at small amplitude, from a neighborhood of
zero to a thin shell just beyond $`c_r`$. The target mixture
gains, hence every target on the sphere gains by rotation.
By continuity the gain persists for nearby radii, and
the remaining compact interior has power slack. The change
in null probability is bounded and vanishes to second order
in the mean at zero by symmetry. The original size deficit
there has a strictly positive quadratic term, by the first
two terms of the Poisson mixture. Farther out it has uniform
positive slack. A sufficiently small amplitude preserves
size. We use only the simpler sufficient range for the
numerical optimality statements. We do not extend this
optimality to the physical smooth class, to rounded data
or to uncalibrated selection.

## If the scale was estimated

For a centered reference with $`m`$ independent normal scale
coordinates and a common unknown SD, divide the residual
mean square by the reference mean square. Under the null
this is central $`F_{r,m}`$ in the least favorable case.
Under a centered target it is $`s^2 F_{r,m}`$. The lower rule
is optimal for this scale experiment. To see this for each
true target scale, take its square as the unit. Compare
to a centered null with common variance $`v`$ between $`s^2`$
and 1. If $`q,d`$ are the two sums of squares, the optimal
test thresholds $`q-hd`$, where

```math
h=\frac{1/v-1}{1/s^2-1/v}.
```

Choose $`v`$ to make $`h`$ the positive critical ratio for
$`q/d`$. Threshold zero then has size .05 at this null
and every centered common scale. The argument also gives
monotonicity of optimal power with the reference count
by ignoring extra observations. These are independent
degrees of freedom, not a count of published simulations.

If instead the same $`Q`$ sets the denominator $`Q/r`$, the
ratio is identically one at *every* scale. If the denominator
is the whole centered whitened sum of $`N`$ squares divided
by $`N`$, the apparent quadratic is $`N`$ times a beta with
parameters $`r/2,(N-r)/2`$ by independent orthogonal decomposition.
A fitted variance can conceal a true reduction. Selecting
a variance estimate because it makes the data look quiet
can create one. An example chooses the largest of independent
reference estimates. Even a single independent noisy scale
changes the cutoff. No claim that any of these is the issuer's
joint law.

[Independent numerical checks](checks/scatter/tails.py) sum the lower gamma
series in decimal arithmetic and mix over Poisson counts.
For the central part use $`t=x/2`$, $`a=r/2`$ and sum from
$`t^a e^{-t}/\Gamma(a+1)`$ with successive ratios $`t/(a+j)`$
starting at $`j=1`$. Advancing $`a`$ by one subtracts the first
term. At 68 digits, truncating each series below $`10^{-48}`$
with later ratios below .99 or .98 respectively gives
absolute tail below $`10^{-45}`$. Use the actual recurrence
precision and rounding checks, separate from binary library
evaluation. Critical values are bracketed to $`10^{-7}`$ in
quadratic units. Normal, beta and F calculations are numerical
under the stated error assumptions.
