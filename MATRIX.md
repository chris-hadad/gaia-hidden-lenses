# What the error matrix can predict

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**Forty common columns captured most of the pattern. They failed
the prescribed accuracy.** The failure persists if we allow an
oracle to see the missing entries. This is a finding about the
released error matrix. It does not identify the causes of the
errors, or show that any calculation by the authors was wrong.

[Source audit](REFERENCES.md#shared-errors) · [Locked test](#why-this-is-a-test)
· [Prediction calculation](checks/noise/blocks.py) ·
[Both reconstructions](checks/noise/model.py) · [Rank bounds](checks/noise/obstruction.py)

## What we held back

Use the unanchored Unite summary. The 2,884 rows are in file
order. Keep two opaque equality relations, 2,742 candidate keys
and 20 survey groups. All 175 pairs from 111 repeated keys agree
in both redshift frames. There are 142 independent differences,
in the linear algebra sense. The 2,647 distinct corrected
redshifts give a different partition. Do not merge candidates
on that basis. The two frames differ on 2,879 rows. The source
selection table still has an intermediate discrepancy of 100.
No confirmed physical identity or verified pipeline here.

The input is a packed upper triangle of **precision** in inverse
squared magnitudes, with 4,160,170 entries. Invert before taking
a covariance block. [The checks](checks/angle/survey.py) include two
orders of multiplication, the marginal and the incorrectly
conditioned law. Using a precision slice above redshift .10
changes the answer by over 247 in maximum absolute row sum.
Shifting both axes cyclically by one changes the number of
within-key correlations above .20 from 124 to 26. This is
evidence about the ordering, without an independent key on
each matrix axis.

Call the precision $`P`$ and the covariance $`C`$. Put the first
two folds of entire keys aside. Withhold the rectangle between
them, **292 by 285**, including 275 keys on each side.
After inversion the prediction routines see only copies of
the five allowed rectangles. We used the full precision and
its inverse in earlier studies, the opening checks and later
work. The withheld entries are neither fresh data nor independent
draws. Synthetic poisoning of both target sets, including
internal entries, leaves all predictions unchanged.

## Why this is a test

Suppose $`C=D+XX^t`$, with one positive semidefinite block of $`D`$
per key. Let $`A,B`$ be disjoint anchors outside both target sets
$`H,K`$. A cross rectangle of different keys comes entirely from
$`XX^t`$. If $`X`$ has $`r`$ columns and both anchors span them,
then $`C_{AB}=X_A X_B^t`$ has rank $`r`$. Its pseudoinverse is
$`(X_B^t)^+ X_A^+`$. This forces

```math
C_{HK}=C_{HB}(C_{AB})^+ C_{AK}.
```

We truncate the inverse to the chosen rank. Exchanging $`H,K`$
uses the other two cross rectangles. Setting $`K=H`$ instead
gives the **common** part on $`H`$, even inside a repeated key,
under the spanning assumption. It cannot detect an extra
column confined to one key. Transferring a rank-one term from
a local block to the common part can leave the total unchanged.
In a different failure example a column visible on both target
sets but absent from the anchors defeats prediction.

Among ranks 24 through 64 the largest consecutive ratio in
the main training block was only 2.3242 rounded up, after 35.
The rule required eight. We therefore used the specified default,
40. This is a test of a plausible order of magnitude suggested
by [the paper](https://arxiv.org/html/2609.05053v2#S6.T4).
It is not a verified count of physical systematics.

The RMS of the held entries is .0005300291 square magnitudes.
We required relative Frobenius error at most .01% and maximum
absolute error at most 1% of that RMS, about .0000053003.
The first two anchor pairs are disjoint. The pooled anchors
use all 2,307 training rows. Each comparison uses exactly the
same 83,220 withheld numbers. The relative error is the
square root of the sum of squared misses divided by the
square root of the sum of squared held entries.

| Anchors, in rows | Relative error | Exchanged targets | Largest absolute error, original order |
|---|---:|---:|---:|
| 571 and 580 | 0.27385% | 0.26662% | .00003208 |
| 578 and 578 | 0.23884% | 0.24080% | .00004121 |
| 1,149 and 1,158 | 0.23687% | 0.23264% | .00002734 |

In first-occurrence order, assign the keys by a NumPy PCG64
permutation with seed 612192026, modulo ten. Withhold the
rectangle between folds 0 and 1. The disjoint anchors use
folds 2 and 3 against 4 and 5, then 6 and 7 against 8 and
9. Pool corresponding sides. Select using only the pooled
anchor, flooring singular values at $`10^{-11}`$ times the
largest for the gap calculation. Never invert a direction at
or below that numerical floor. [The exact grid and two
orientations](checks/noise/blocks.py) were fixed before this comparison.

A second singular value decomposition on the transposed
anchor reproduces the original predictions to within
$`7\times10^{-15}`$ relatively. The two separate predictions
differ from the pooled one by .1343% and .1380% of its norm.
The preselected diagnostic grid included ranks 1, 10, 20, 30,
40, 64, 96 and 128. Their pooled errors were respectively
72.56%, 27.66%, 14.10%, 1.76%, .237%, .153%, .110% and
.0835% approximately. None of the supported grid choices
passed. We kept the original rank.

## Could a better fit have succeeded?

The next calculation uses the exposed rectangle. It is an
**impossibility check**, separate from prediction. For a fixed
matrix $`M`$, the smallest Frobenius error over every rank at
most $`r`$ approximation is the square root of the sum of squares
of the singular values after the first $`r`$. Indeed the column
space of any approximation captures at most the first $`r`$
squared singular values in total. Projecting onto their left
singular vectors attains equality. The next singular value
alone lower-bounds the error in operator norm.

[Two numerical routes](checks/noise/obstruction.py) give the following
outward lower bounds including the allowances below. Any
local block law by these keys has zero contribution on each
rectangle, irrespective of the local variances.

| Rectangle | Dimensions | Any rank at most 40 | Any rank at most 128 |
|---|---:|---:|---:|
| Held covariance | 292 by 285 | 0.1691% | Inconclusive |
| Main training covariance | 1,149 by 1,158 | 0.2249% | 0.0394% |
| Whole split covariance | 1,441 by 1,443 | 0.2407% | 0.0442% |
| Whole split precision | 1,441 by 1,443 | 5.2131% | 0.8073% |

The last two rows partition all ten folds into even and odd.
For a complete split, the cross block of $`P`$ is the cross
block of $`C`$ multiplied on both sides by invertible matrices,
with a minus sign. Use the inverse of one diagonal block and
of the other Schur complement. Thus the ranks agree. Any
smaller disjoint rectangle lies inside some such split.
Two exact modular checks on a 161 by 161 minor of the
original binary precision each give rank 161. The whole
split resolves **at least 256** singular directions on
each representation above the conservative arithmetic floor.
No inference about the exact number of nonzero directions
above that lower bound.

The discrepancy persists for singleton keys alone. The split
there has 1,318 by 1,313 entries with a .2191% lower bound
at rank 40. Above redshift .10 the lower bound is .0765%,
at or below it .1748%. We resolve at least 44 and 215
directions respectively. Across that redshift boundary,
the 687 by 2,197 rectangle needs at least 92 above the
calculation floor. These are descriptive submatrices of
different sizes. They do not constitute a localization of
a physical source. Having at most 40 dense response vectors
plus an arbitrary term confined to just the low-redshift
square would fail even on the cross rectangle.

## Two reconstructions

For positive $`D`$ the inverse identity is

```math
P=D^{-1}-D^{-1}X(I+X^tD^{-1}X)^{-1}X^tD^{-1}.
```

The correction is subtracted. Conversely, for $`P=B-VV^t`$
the covariance correction to $`B^{-1}`$ is positive with small
matrix $`I-V^tB^{-1}V`$. We performed the missing-block
operation on both $`C`$ and $`-P`$ separately. For each of five
pairs of folds take two splits of the other eight into anchors.
Symmetrize, keep the inferred within-key entries and average
the two estimates. Combine with the observed cross-key entries.
Take the leading 40 positive eigenvalues and their loadings,
then choose the local blocks by subtraction from the actual
input. Thus the proposed law retains the observed diagonal
blocks. This procedure is descriptive, using all entries.

| Check | Fit covariance first | Fit precision first |
|---|---:|---:|
| Relative disagreement of the two block completions | .0380% | .4437% |
| Smallest fitted local eigenvalue | .002975 | .44933 |
| Smallest eigenvalue of the small inverse matrix before inversion | 1.0174 | .02398 |
| Relative error across keys | .3750% | 8.0535% |
| Relative error of the full fit | .1296% | .6626% |
| Relative error on inversion against the other original matrix | .7143% | 1.5503% |
| Same comparison with the wrong sign | 16.90% | 70.30% |
| Same comparison after dropping the local repeat correlations | 16.80% | 25.46% |

Both products with **each fit’s own inverse** have maximum
absolute row-sum error below $`9\times10^{-13}`$. Products with
the **supplied** other matrix instead reach 1.94 and 5.52.
The two common covariance estimates disagree by 4.42%
relatively. Floating-point invertibility of the proposed laws
does not establish agreement with the experiment.

On the [fixed tests](checks/noise/comparison.py), replacing the true precision
by the inverse of the first fit changes an entry in a
four-rival brightness Gram matrix by .00464. Reconstructing
the covariance from the other fit changes a three-contrast
covariance entry by .000963. The rank-40 sum itself misses
an entry there by .00251. We use the supplied matrix for
**every** calibration decision.

## Sensitivity and arithmetic

Using pivoted inversion changes the pooled predictions by
less than $`3\times10^{-15}`$ relatively. Rounding the whole
precision or covariance to binary32 changes them by less
than $`7\times10^{-8}`$ relatively. One round-to-nearest
conversion of an exact rank-40 cross rectangle to binary32
could change its Frobenius norm by at most about six parts
in a hundred million relative to the original norm, plus
negligible absolute subnormal error. The split lower bounds
rule out that explanation on either representation separately.
A longer sequence of transformations is a different question.

In the pooled training rectangle the 40th and 41st singular
values are .00067037 and .00064258. Decreasing the former by
1% changes the predictions by about .000814% relatively.
A 50% decrease changes them by .1075%. The planned 99% shock
is capped at .0004, or about 59.67%. Both larger shocks replace
the same mode and agree to numerical precision. These
perturbations keep the held entries unchanged. The
[stability calculation](#a-bound-for-a-perturbed-anchor)
assumes a true low-rank model. Neither the small arithmetic
error nor stability under rounding can overcome the measured
rank discrepancy.

### A bound for a perturbed anchor

This explains why the singular gaps matter if a small common
part is actually present. Compress $`C_{AB}`$ to its retained
left and right singular subspaces, giving the invertible
diagonal $`\Sigma`$ with smallest entry $`s`$. Write
$`L=C_{HB}V\Sigma^{-1}`$ and $`R=\Sigma^{-1}U^t C_{AK}`$.
If the rectangle with row sets $`H,A`$ and column sets $`K,B`$
is within operator error $`\epsilon<s`$ of a rank-$`r`$ rectangle,
the absolute operator error in predicting its top-left corner
is bounded by

```math
\frac{\epsilon}{1-\epsilon/s}
 \sqrt{1+\|L\|^2}\sqrt{1+\|R\|^2}.
```

Eliminate the two measured sides using the row transformation
with first block row $`[I,-L]`$ and its column counterpart with
first block column $`[I,-R^t]^t`$. Each of the two transformed
side errors is bounded by $`\epsilon`$ times its single
multiplier. The transformed top-left error costs both
multipliers. The true compressed corner remains invertible
with inverse norm at most $`1/(s-\epsilon)`$. Its Schur
complement vanishes by rank. Adding the side-product cost
gives the display. For a missing diagonal block compare
against its unknown **common** part, with zero error on
that unused input corner. For our ten covariance anchor
checks on the five unions, the multipliers were below 1.79
and $`s`$ exceeded .000598. At operator error .00000017 the
display would give less than .00000055. The [rank
obstruction](#could-a-better-fit-have-succeeded) shows why
an arithmetic-scale model error is not credible here.

### Error allowances

We use [the earlier conventional arithmetic model](ANGLE-PRECISION.md).
The product residual bounds the inverse error by $`2\times10^{-8}`$
**relatively in every direction**. Write the computed covariance
as $`C+C^{1/2}EC^{1/2}`$ with $`\|E\|_2`$ bounded by that number.
In an eigenbasis of $`C`$, use $`2d_i d_j\le d_i^2+d_j^2`$ and
the squared row and column norm bounds on $`E`$. The Frobenius
error is at most $`\|E\|_2\|C\|_F`$. The computed norm 4.761
rounded up therefore leaves ample room inside .0000002 for
every submatrix. None of this error is required on the original
binary64 precision.

For each decomposition the observed reconstruction error
in Frobenius norm relative to the matrix and the maximum
absolute row sums of both Gram defects are below $`10^{-10}`$.
Allow $`10^{-12}`$ per dot times the absolute product sum. For
a dimension at most 2,884, the added Gram defect in maximum
row sum is bounded by $`2\times10^{-12}(2884)`$ using the
column norms. Thus the two singular bases together cost
less than $`10^{-8}`$ on a singular value lower bound.
The absolute products of the weighted left matrix and
the right matrix have Frobenius norm at most the product
of their Frobenius norms, below 55 times the singular
value norm. Charge another $`10^{-8}`$ of the input norm
to reconstruction and summation. Deduct both costs
and the inverse allowance from each reported lower bound
and enlarge the denominator. The two exact minor checks
use the binary fractions reduced modulo 2,147,483,647 and
1,000,000,007. Those lower bounds have no numerical
tolerance. None of the error allowances covers physical
measurement errors or a different release.
