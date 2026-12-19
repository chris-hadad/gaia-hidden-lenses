# Is the shared component itself testable?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**For one admissible split, even the optimal test on all
2,884 original measurements has about an 18% chance of
detecting a 7% reduction in the shared SD.** Here the tester
gets the exact mean and covariance components. A separate
inequality puts the chance below 24%. The test using the
squared residual alone manages about 8.64%.

[The two witnesses](SHARED-TRACE.md) · [The design](SCATTER-TEST.md)
· [Laws and projection](COMPONENTS.md) · [Code](checks/scatter/oracle.py)
· [Full comparison](checks/README.md#checking-scatter) · [Power by component](checks/scatter/partial.py).

## Why the same matrix gives very different answers

Let $`G`$ be the part of $`C=D+G`$ outside the local allocation
to the 2,742 candidate keys, with $`D,G`$ both positive
semidefinite. A covariance crossing a key boundary counts
against the local allocation, whatever its physical cause.
Use the feasible split that nearly minimizes the shared
variance on the 2,815 whitened residuals. Give both parts
independent Gaussian realizations. Change the standard
deviation of one or both by the factor $`s`$. At zero projected
mean the chance of falling below the nominal 5% cutoff is

| Change | $`s=.93`$ | $`s=1/1.07`$ |
|---|---:|---:|
| All errors | 99.994% | 99.974% |
| Local component alone | 99.978% | 99.921% |
| Shared component alone | 8.639% | 8.361% |

These are numerical sensitivities. The actual allocation is
unknown. At $`s=.93`$ the *minimum* centered power of this
norm over the possible splits for a change to the shared
component alone lies between **8.63% and 8.66%**. For the
lower bound use the [equalized comparison](COMPONENTS.md#partial-changes-and-invisible-errors)
and the minimum shared mass. For the upper bound the
constructed split suffices, or concentrate 158 units of
attenuation before multiplying by $`1-s^2`$. If all the
covariance belongs to $`G`$, shrinking it gives the first
row. If all the local variance is allowed to vanish,
a local-only reduction can have no effect.

### Could a better statistic do it?

Use **all** the original observations, center them perfectly
and whiten by $`C`$. Set $`H=C^{-1/2}G C^{-1/2}`$,
$`\delta=1-s^2`$. The two covariances are $`I`$ and
$`I-\delta H`$. The eigenvalues $`h_i`$ of $`H`$ lie in $`[0,1]`$.
For the near-minimizing split,

```math
\sum_i h_i \simeq171.202,\qquad
 \sum_i h_i^2 \simeq59.411 .
```

The full sum differs from the 157.80 after fitting. Given
the exact alternative and mean, the likelihood-ratio test
thresholds a weighted norm. Its distributions are sums of
independent squared standard normals with respective weights
$`h_i/(1-\delta h_i)`$ under the null and $`h_i`$ under the
alternative. This follows by diagonalizing the change of
precision, omitting a common positive multiplier. Numerical
inversion at .05 gives power **18.05%** and **16.80%** for
the respective conventions. The covariance and precision
calculations agreed on the spectrum to within $`10^{-13}`$
in the reference run. We use a more conservative bound
for the impossibility claim.

Write $`L`$ for the likelihood ratio. Integration of the
squared ratio against the null gives

```math
\log E_0 L^2
 =-\tfrac12\sum_i\log(1-\delta^2 h_i^2)
 \le -\tfrac12\log(1-\delta^2)\sum_i h_i^2.
```

The inequality follows by the upper chord of the convex
function on the unit interval. If $`0\le T\le1`$ has null
expectation at most .05, its variance is at most $`.05(.95)`$.
By Cauchy–Schwarz,

```math
E_1 T\le .05+\sqrt{.05(.95)(E_0 L^2-1)} .
```

For the squared mass use the original entries directly.
Compute $`N-2\,\mathrm{tr}(DP)+\mathrm{tr}((DP)^2)`$, which
avoids subtracting approximate eigenvalues from one. The
Frobenius norm of $`|D||P|`$ was below 60. Even allowing
the larger verified limit $`10^4`$, charging the product
at $`2\,10^{-12}`$ of the absolute products and charging
the two traces separately costs less than .01 overall.
In detail the product error in Frobenius norm is at most
$`2\,10^{-8}`$, so the linear trace costs below .000003
including the factor two. The quadratic change is below
.000401 and its nested summation costs below .0004.
These bounds cover the rounding of the contracted $`D`$.
The mathematical witness uses the exact contraction of
the positive binary blocks.

With the .01 addition, the inequalities give **at most
23.61% and 22.11%**, respectively. These upper bounds
already allow a tester to know a split that our data
do not identify. A guarantee over *every* compatible
split is impossible at 80%. This does not imply that
a specified external calibration with a measured response
is uninformative. It is a bound on detecting a variance
change from one original vector.

## What if the shared effects stay fixed?

The repeated distribution might treat the common disturbance
as a fixed unknown value. First suppose its contribution to
the mean is zero and the remaining mean lies in the removed
space. Then the noise in the residual is $`BDB^t`$ with
eigenvalues at most one. Its trace is at most
$`2815-157.7644<2658`$. In **every** permitted split the
nominal rule now gives a warning at least **68.55%** of the
time. The feasible example gives **69.31%**. There is no
unconditional contradiction. Averaging again over Gaussian
realizations of all the common effects restores the nominal
law. A particular nonzero mean can drive the chance down.

Here is the comparison for the lower bound. Increase weights
if necessary to sum to 2,658. This decreases the CDF.
For threshold $`c\ge2658+2`$, among such weights in $`[0,1]`$
the smallest CDF is achieved by 2,658 ones and the rest
zeros. We use [Stepaniants, Lemma 3](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/randomized-and-low-rank-approximation/RA-12/solution.md)
with the [transfer identity](COMPONENTS.md#a-sharp-allowance-without-specifying-the-missing-directions).
Choose the smaller of the two transferring weights $`b`$
to be the smallest positive weight throughout each transfer.
Use the [unimodality of sums of independent gammas, Appendix A,
Theorem 4](https://arxiv.org/pdf/1601.04731#page=11).
At the mode the same averaging proof bounds the mode above
by the augmented mean minus the *smallest* scale. This
is at most $`2658+2(a+b)-2b\le2660`$ for receiving weight
$`a\le1`$. Thus moving towards the extreme decreases the CDF
here. No claim about arbitrary transfers in the upper tail.
At $`c=2692.7286`$ the central comparison gives .68559.
Allowing the separate rounding protection twice in radius
still leaves more than **67.64%** at zero projected mean.
This is a counterexample to using a marginal cutoff as a
conditional size claim. It is not a prediction that the
real experiment holds exactly these components fixed.

## When even the full distributions coincide

Assume a size guarantee is required for **each fixed
realization** of a shared Gaussian disturbance, for any
compatible decomposition whose missing residual variance
$`\mathrm{tr}(RG)`$ is at most $`k`$. No restriction on
the realization within its support. Ask when a mixture
of these null laws can exactly reproduce the full target
$`N(\mu,s^2 C)`$. Denote the minimum shared mass by $`\tau_*`$.
The smallest such budget is exactly

```math
k_* = (1-s^2)r+s^2\tau_* .
```

**Construction.** Let $`D_*`$ maximize the local objective.
A maximum exists by compactness. Use $`D=s^2 D_*`$ and
declare $`G=C-D`$ fixed across hypothetical repetitions.
The matrix $`G`$ is positive definite, hence its realizations
have full support. Average the possible fixed shifts
with covariance $`s^2(C-D_*)`$ and mean zero. The original
local noise and the shift now sum to the target law. Each
component of this mixture has the allowed fixed-effect
distribution. It is a prior used to bound every decision
rule. It need not coincide with the original random-effect
distribution.

**Necessity for exact mixing.** Even allowing a different
split at every mixture component, almost every component
must have $`D\preceq s^2 C`$. Otherwise some single rational
direction has a positive-measure subset with variance
exceeding the target by a fixed positive amount and with
bounded projected means. The moment generating function
of that subset would eventually exceed the entire target
moment generating function. Then $`D/s^2`$ is admissible
in the original block problem and
$`\mathrm{tr}(R D)\le s^2(r-\tau_*)`$, proving the formula.

The threshold is **516.75–516.80** units for .93 and
**494.06–494.11** for the reciprocal. Thus allowing every
split and fixed effect caps guaranteed power at **5%**
even with the whole table. A known upper loss of 158 units
would instead allow about 93.87% and 87.92% power, respectively,
with the [adjusted lower-tail rule](COMPONENTS.md#a-converse-for-every-decision-rule)
and squared miss up to 2.4872 in the continuous experiment.
The release forces a **minimum** around 158 and supplies
no such upper limit. The exact-mixing threshold does not
claim to be the first loss of 80% power. The sharper
integer converse for arbitrary missing directions permits
null covariances beyond the candidate-block model.
