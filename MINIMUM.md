# How much noise cannot stay within one candidate?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

For a fixed brightness comparison with weights $`q`$, divide its
variance into a part local to each candidate key and the rest.
Minimize the second part over **every positive split** of the
reported covariance. No cap on rank. The minimum fraction for
the falling-history comparison is between **12.608% and 12.612%**.
The [40-column fit](MATRIX.md#two-reconstructions) would have
assigned about 8.09% of the original variance to its common part.
That is too small by at least **4.51 percentage points**.
Its apparent accuracy averaged over entries is misleading here.

The fraction is for the brightness score alone. The same
falling score occurs with and without the angular observation.
Its integer weights sum to zero separately on every survey
group. The weights follow the [original construction](SIGN-TESTS.md#falling-histories)
on the synthetic design. Keep the acoustic, density and angle
terms separate. The result is conditional on the exact error
matrix and partition. A nonlocal statistical effect counts in
the remainder too. Nothing here names it as a calibration.

## A bound and an example on the same matrix

Let $`C=P^{-1}`$ be the exact covariance defined by the supplied
precision entries. Consider

```math
C=D+G,\qquad D\succeq0,\quad G\succeq0,\quad
 D_{ij}=0 \ \text{between different keys}.
```

The fraction is $`q^tGq/(q^t Cq)`$. In the closure it can reach
one by taking $`D`$ to zero. Convex combinations fill the interval.
With a strictly positive local term the upper endpoint is a
supremum. A common factor supported on only one key cannot be
excluded. As usual, a factorization of the common matrix can be
rotated without changing this fraction.

For the lower endpoint maximize $`q^tDq`$. Let $`Y\succeq0`$
be any matrix whose principal block on each key $`i`$ satisfies
$`Y_{ii}\succeq q_iq_i^t`$. With the trace inner product,

```math
q^tDq\le\langle Y,D\rangle
 \le\langle Y,C\rangle .
```

The first step uses every local block, including all within-key
covariances. The second follows by taking the trace of
$`G^{1/2}YG^{1/2}`$. Thus **any** such $`Y`$ limits the maximum
local part. A feasible $`D`$ then shows how close we came.
Neither optimality nor convergence of a solver is needed.
Strict feasibility of $`D=\epsilon I`$ for small positive
$`\epsilon`$ also gives the usual semidefinite dual equality.

[Proposal and first check](checks/noise/minimum.py) · [Second check](checks/noise/independent_bound.py)
· [Numerical certificates](checks/README.md#checking-shared-errors). Work in correlation
units for the search. There are 2,884 diagonal variables and
175 symmetric repeat-pair variables. Minimize the negative
local variance with the following barrier added.

```math
-\mu\{\log|D|+\log|C-D|\}
```

Restrict derivatives to those 3,059 variables. The Hessian
applies $`H\mapsto \mu(AHA+BHB)`$ before restriction, with
$`A=(C-D)^{-1}`$ and $`B=D^{-1}`$. Use 22 positive barrier values
from .0002 through $`2.8\times10^{-9}`$, scaling and damping
Newton steps. Try $`Y=\mu A`$, suggested by the first-order
conditions. Convert **both** matrices back to magnitude units.
Return a factor $`Z`$ for the proposed $`Y`$ and a slightly
contracted local proposal. Certify their inequalities from
scratch. Every individual quantity stays in memory.

Taking large steps toward a singular face failed on this
experiment. One search lost positive definiteness in the
Hessian factorization. Diagonal equilibration still left a
candidate with a nonpositive remainder on rechecking. Keeping
the step farther inside gave a candidate outside the allowed
dual trace range. No endpoint is taken from those attempts.
Checking the curvature in the full variables and reducing
the barrier more gradually gave usable witnesses. This part
of the study followed the failed prediction.

## Checking the units and numerical margin

Use the [arithmetic assumptions](MATRIX.md#sensitivity-and-arithmetic)
and the [precision and inverse bounds](UNITE.md#numerical-safeguards).
Take $`v`$ to be the exact decimal weights divided by one common
positive number, the SD rounded to 2.53439688029. Verify that the floating
approximation has Euclidean norm below 34 and variance within
$`10^{-7}`$ of one. Allow $`[.999999,1.000001]`$ for $`v^t C v`$
in both final bounds. The integer weights are below $`2^{53}`$.
The conversion and scaling change each by less than $`10^{-14}`$
times its absolute value in the normalized units. The dot error
allowances and relative inverse error of $`2\times10^{-8}`$
fit inside that interval. For the local trial allow $`10^{-7}`$
absolute in the normalized quadratic form, using maximum
row sum below six and the same norm bound.

**Feasible local part.** Factor the computed covariance minus
the proposed $`D`$. Bound the maximum absolute row sum of
the factorization residual by $`a`$ including dot error.
Because $`I\preceq1136 C`$, division of $`D`$ by
$`1+2\times10^{-8}+1136a+10^{-9}`$ gives a feasible choice.
The first factor is below 1.000001. Separately, write the
computed Cholesky factor of $`P`$ as $`L`$. Test positivity of
$`1.000001 I-L^t D L`$. Transport its Gram residual, including
the multiplication allowance on $`|L|^t|D||L|`$, and add
$`\|D\|_\infty\|P-LL^t\|_\infty`$. Require the sum below
.00000299. This bounds the largest eigenvalue of
$`D^{1/2}PD^{1/2}`$ by 1.000004, using equality of the nonzero
spectra for the two orders of a Gram product. So $`D/1.000004`$
also works. Independently sort the equality classes. Check
every local block positive by exact rational Schur elimination
on its binary entries and verify zero outside them.

**Dual price.** Multiply the proposed $`ZZ^t`$ locally and
deduct $`v_i v_i^t`$ on every key. For each short symmetric
block, choose a nonnegative diagonal addition to cover any
apparent negative eigenvalue. With
$`s_i=\|Z_i\|_F^2+\|v_i\|^2+10^{-12}`$, check strict rational
positivity after that correction and $`5\times10^{-11}s_i I`$.
Pay $`10^{-10}s_i I`$ plus the correction. The difference
covers the multiplication, subtraction, symmetrization,
diagonal addition and conversion, each block having size
at most four. In particular the entrywise dot costs are at
most $`10^{-12}s_i`$ each. The covariance-space check charges
a still larger aggregate allowance based on the total trace,
the largest block size and the largest diagonal variance.
The proposed Gram trace must be below 1,150.

Compute the price as the sum of quadratic forms of the
columns of $`Z`$. Evaluate each product in the computed covariance
and sum by columns. The absolute arithmetic charge $`10^{-7}`$
covers $`4\times10^{-12}(8.17)(1150)`$ and rounding. Inflate
the price by the inverse-error factor. In the second check
compute $`\|L^{-1}Z\|_F^2`$ instead. The solve residual including
dot error is below $`2\times10^{-8}`$ in Frobenius norm. The
singular floor of $`L`$ exceeds .34 since the precision
factorization error is below $`4\times10^{-8}`$ and the precision
eigenvalue floor is .1225. With energy below 1.5 the solve
error therefore costs less than .00000015. The relative
matrix error from using $`LL^t`$ is below .00000033, using
the same floor and the inverse identity. The .0000015
price addition includes those effects and rounding of the
short-block additions. All displayed bounds round outward.

## How this changes the interpretation

The two witnesses need not resemble the physical noise model.
They show what the **total** error matrix forces, allowing any
local correlations and any number of additional directions.
The minimum does not exclude much larger fractions. For example,
$`D=.0004 I`$ is allowed since the smallest eigenvalue of $`C`$
is above $`1/1136`$. To remove the need for a shared contribution
of this size one must change a premise, such as permitting
statistical correlations across different keys in the part
called local, changing the grouping or changing the supplied
covariance. If the nonlocal statistical contribution is
itself positive and bounded by $`\rho C`$, subtract at most
$`\rho`$ from the lower fraction for the rest. With unrestricted
nonlocal statistical covariance the guaranteed **calibration**
share can be zero.

[A different certificate](ROTATION.md) controls several
contrasts jointly to test a single hypothetical measurement.
