# One reading can change the decision or leave it unchanged

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**What matters is which errors the new measurement sees.**
Two models agree on the distribution of every original measurement,
and give the added calibration reading the same precision. Under one
alignment the original 80% target is attainable. Under another,
even the best possible test falls short. The ambiguity survives
knowing the whole common covariance.

[Original tests](ANGLE.md) · [Matrix result](MATRIX.md)
· [Single-contrast minimum](MINIMUM.md) · [Numerical comparison](checks/noise/comparison.py)
· [A specific response](REDSHIFT.md)

## The unchanged experiment

Use [the two original scaled-ruler comparisons](RULERS.md#fixed-late-experiment)
with release ratio errors. Compare without an angle, and with
the angle assuming the entire turning target continues by its
formula. In both cases each positive smooth rival must rise or
fall monotonically only through redshift 2.4. Keep the same
early cap. Include all 13 acoustic ratios, both physical densities,
the full 2,884-row unanchored brightness design and unrestricted
levels for 20 groups. Cover matter intervals [.28,.31] and
[.288,.31], baryons [.020,.025] in the specified units. The
same test must have size at most .05 against each sign.

These are [assumed sampling laws](RULERS.md#what-was-compressed). We treat
the errors as Gaussian with common known covariance across
histories, initially independent between the late brightness,
acoustic and early blocks. Keep the [angle regression](RIVALS.md)
and a single target shared by the rivals. Reproduce both
[ordered supports](SIGN-TESTS.md), the six outer guards,
the [probability bounds](ANGLE-RULE.md) and two
opposite-sign likelihood adversaries on each design.
The upper bounds come from feasible histories or their smooth
limits, independently integrated and profiled on the full law.

| Measurement | Guaranteed by one test | Ceiling for any test |
|---|---:|---:|
| No angle | 79.22% | 79.52% |
| With angle | 79.55% | 79.84% |

The bounds concern the optimum worst-case power. The [free
continuation experiment](HIDDEN-DISTANCE.md) is a different
question. We make no transfer to an actual fit.

## A joint variance certificate

Write $`C=D+G`$ as in the [local variance problem](MINIMUM.md).
Let $`W`$ have three columns. Use the rising and falling
brightness contrasts without the angle, then the change of
rising contrast when we add it. The falling contrast is the
same in both experiments. The two designs remain separate.
Normalize each column by its own brightness SD, using the
decimal scales .91300612222, 2.53439688029 and .01432157736.

For **any** correlation matrix $`R`$ on candidate keys, set
$`S_{ij}=R_{g(i)g(j)}`$ where $`g`$ is key membership. Then

```math
W^tGW \succeq W^t(C-S\circ C)W
```

in the positive semidefinite order. Indeed $`S\circ D=D`$.
The entrywise product $`S\circ G`$ is positive semidefinite
by taking tensor products of the two sets of Gram vectors.
This bound requires no count of common columns. Any valid
$`R`$ works.

For a useful choice take the fitted rank-40 loadings as
a proposal $`X_0`$. On each key form the three weighted sums
of its loading rows, using the columns of $`W`$. Concatenate
to form a row of a matrix $`A`$. Starting from the identity,
alternate projecting columns off the numerical range of
$`A`$ and normalizing rows to unit length, for eight steps.
Take the row Gram as $`R`$. For $`G=X_0 X_0^t`$ the aim would
be to make $`W^t(S\circ G)W`$ small. Evaluate the bound on
**the original** $`C`$ whatever happens to that aim.

[The certificate](checks/noise/certificate.py) yields $`W^tGW\succeq B`$ with

```math
B=\begin{pmatrix}
 .0559973&.0354512&.0146372\\
 .0354512&.0809779&.0985129\\
 .0146372&.0985129&.1916432
 \end{pmatrix}.
```

This is weaker on the second coordinate than [optimizing that
one coordinate](MINIMUM.md). Its advantage is control of every
linear combination **simultaneously**. The last column of $`W`$
is a difference of scores, so its fraction does not apply to
the rising score with the angle on its own.

## A common signal seen two ways

Let $`G=XX^t`$, writing the brightness noise as $`Xf`$ plus an
independent local error of covariance $`D`$. Use standardized
independent Gaussian coordinates for $`f`$. Consider one
calibration measurement

```math
Z=\sqrt{t}\,a^tf+\sqrt{1-t}\,N,
 \qquad \|a\|=1,
```

where $`N`$ is independent standard Gaussian. Require zero
mean across hypotheses. Its reliability $`t`$ is the fraction
of the variance of the **new reading** due to the measured
unit disturbance. At $`t=.4`$ one could equivalently observe
that disturbance with an independent noise SD of
$`\sqrt{.6/.4}`$. This does not remove 40% of the supernova
noise. Original brightness covariance stays $`C`$.

**Alignment that helps.** Take $`v=(.1244552,.2842816,.3458401)^t`$.
Rational Schur pivots verify $`B-vv^t\succ0`$. For every
compatible factorization, $`W^tXa=v`$ has a solution of norm
strictly less than one. The squared minimum norm is
$`v^t(W^t G W)^{-1}v<1`$ by the Schur complement. Complete
to unit length orthogonally. This uses the [verified rank
lower bound](MATRIX.md#could-a-better-fit-have-succeeded).
The existence statement is **for each split there is a
direction**. Only three aggregate overlaps have been specified.
It is not a method of finding a physical calibration channel.

Undo the three normalizations. The corresponding covariances
with the unit disturbance are about .11362836, .72048240
and .00495298 in the unnormalized score units. Use the first
two without the angle. With the angle, add the third to the
first. In either case denote by $`h`$ the resulting five-vector
after multiplication by $`\sqrt{t}`$, with zeros on the other
three coordinates. In the [five-coordinate rule](ANGLE-RULE.md)
replace $`Y`$ by $`Y-hZ`$ and its covariance $`V`$ by $`V-hh^t`$.
No mean or support changes. Recalibrate the whole joint test.
Keep the six original guards on the original observations.
They need no independence from the corrected rule.

| Reliability | Guaranteed without angle | Guaranteed with angle |
|---:|---:|---:|
| .10 | 79.46% | 79.79% |
| .20 | 79.69% | 80.03% |
| .40 | 80.17% | 80.52% |
| .60 | 80.65% | 81.00% |
| 1 | 81.60% | 81.96% |

Bounds rounded down. The full grid has twelve settings per
experiment including zero. A weaker guarantee does not
establish impossibility. For a known direction a stronger
reading can simulate any weaker one by adding fresh noise.

**Alignment that cannot suffice.** Use the same $`D,G,X`$ and
the same reliability. First choose **admissible smooth rivals**
in addition to the two pairs of limiting histories. Before
adding the reading, use [smooth approximation of the complete
predictions](RIVALS.md#what-counts-as-a-continuation)
to come within .00001 in whitened norm for each of the four
mean vectors. Keep their chosen offsets and the same target.
Each original Gaussian law changes by at most .000004 in
total variation. The integral of the positive part is the
supremum over all tests with values in $`[0,1]`$ of target
power minus the two weighted rival probabilities. It increases
by at most .000004 times the sum of its two likelihood weights.
Both sums are below three. Even adding .000012 to .795116
and .798358 respectively still gives less than the displayed
.7952 and .7984.

Choose a unit direction $`b`$ orthogonal to the helpful $`a`$,
to the three score responses and to $`X^tP d_j`$ for **all eight**
brightness differences, four limiting and four smooth. These
are at most twelve constraints in at least 161 dimensions,
by the precision minor. Use $`b`$ in the new measurement.
Consider the full likelihood of the original observations
and the new reading. Its extra standardized coordinate is the
innovation of $`Z`$ after regressing on the original observations.
For a brightness displacement $`d`$ its mean shift up to sign is

```math
\frac{\sqrt{t}\, b^t X^tP d}
 {\sqrt{1-t\,b^tX^tP X b}}
```

whenever the denominator is positive. This vanishes on
all chosen rivals. If the denominator vanishes at $`t=1`$,
then on the target and the two **actual smooth rivals** in
each experiment the reading is the very same deterministic
linear function of the target-centered observations. This
follows from the zero numerator on those means. Its addition
cannot change the three-law comparison. We use continuity
only before adding the reading. With a noiseless relation,
distinct nearby means could otherwise have disjoint supports.
The same two displayed upper bounds therefore remain valid
even for a rule using **all** the observations.
The old test can always ignore this reading. This establishes
the unchanged verdict, without asserting unchanged optimal power
between the two bounds.

Both alignments can be implemented by orthogonal changes of
factor coordinates, leaving the marginal experiment untouched.
[An explicit full-matrix check](checks/noise/comparison.py) at .60 used
$`D=.0004 I`$. The simple slack needed for a direct certificate
on the 40-column fit exceeded its smallest local eigenvalue.
Factoring the augmented covariance in the two orders and
restoring the two full Gram matrices in the adverse case
gave errors below $`10^{-12}`$. This uses a common **mathematical**
completion. The published budget for a different fitted
deceleration statistic does not measure these overlaps. We
have not reproduced the authors' separate physical variations.

## What would be too weak?

Take a standardized scalar reading with zero mean and cross
covariance $`u`$ with brightness alone. Its largest absolute
correlation with any brightness combination is
$`\rho=\sqrt{u^t P u}`$. The operator norm of the extra
two-rival row is at most

```math
\rho\sqrt{\lambda_{\max}(d^tP d)/(1-\rho^2)},
```

where $`d`$ now contains both columns. Both eigenvalues of
each pair are below 6.5 including numerical allowance on
the largest. If the extra row has length at most $`k`$,
augment the original full two-rival Gram by $`k^2 I`$.
This dominates the extra outer product. Transform the
larger Gaussian shift experiment to the smaller by a
contraction on the signal span and independent noise.
The same [upper calculation](JOINT-TEST.md#upper-bounds-for-any-test)
then applies.

| Experiment | Sufficient upper bound on correlation | Sufficient conditional length | Resulting power ceiling |
|---|---:|---:|---:|
| No angle | .096 | .25 | 79.86% |
| With angle | .058 | .15 | 79.96% |

These are sufficient failure conditions. The conditional
length itself also works for a group of readings when
replaced by the operator norm of their whitened innovations.
Dependence with the other summaries then belongs in the
regression. Two copies of the same measurement have one
innovation, even if both are labeled independent.
An error common to each survey at a constant level has
zero overlap with the profiled rivals. A **measurement of
an unknown fixed offset** is different, as in the
[earlier comparison](SURVEYS.md).

### Turning the direction between the two examples

With the same $`a,b`$, measure $`a\cos\phi+b\sin\phi`$.
The two main brightness
comparisons in either experiment see the covariances of an
aligned reading with effective reliability $`t\cos^2\phi`$.
The guards still use their original law and the union bound.
We can dilute the reading to a **lower** tabulated reliability
by adding independent noise. Thus every position of the dial
gets a verified guarantee without interpolation.

For $`t<1`$ the added conditional shift on the original pair
of rivals has length at most
$`\sqrt{6.5t\cos^2\phi/(1-t)}`$. Indeed the numerator uses
only the $`a`$ part and $`XX^t\preceq C`$. The conditional
variance is at least $`1-t`$. Where this bound meets .25
or .15 respectively, the corresponding failure condition
applies. At exactly 90 degrees use the stronger original
ceilings, also at $`t=1`$. The angle of this rotation is
unrelated to the microwave background measurement.

### A small example

Use four independent local errors of variance one. Add
two independent unit disturbances with loadings
$`(1,1,-1,-1)/2`$ and $`(1,1,1,1)/2`$. Take $`q`$ equal to
half of the first loading. Its variance is one half,
with one quarter contributed by the common part. For
singleton keys put $`r=(1,-1,1,-1)`$ and $`S=rr^t`$.
Multiplying the weights by those signs annihilates
both loading vectors. The joint inequality gives
the exact minimum common share, one half, on this
example. A .40 reliable reading of the first
disturbance leaves variance two fifths. A reading
of the other leaves one half. This small exercise
illustrates the ambiguity without any survey files.

## If we know the overlaps only approximately

Use one fixed rule at nominal $`h`$ and keep $`V`$ fixed. Now
allow the actual cross covariance with all five coordinates
to differ by $`e`$ with $`\|V^{-1/2}e\|\le r`$, including new
dependence with other errors. Allow an additive mean bias
in the monitor at most $`b`$ in its own SDs, possibly different
on every hypothesis. Retain joint Gaussian noise and unit
variance for the monitor. No assumption that $`e`$ is known
when choosing the rule.

Couple the actual and nominal observations using the same
original noise and the same independent residual normal
in the conditional laws of the monitors. Write
$`\rho_0=\|V^{-1/2}h\|`$. The difference in their random
parts has SD at most
$`r/\sqrt{1-(\rho_0+r)^2}`$ by differentiating the map
$`u\mapsto (u,\sqrt{1-\|u\|^2})`$ along the segment.
Except on an event of probability at most .00000680 their
readings differ by at most

```math
m=b+4.5r/\sqrt{1-(\rho_0+r)^2}.
```

Only coordinates one and five of the correction change.
Choose $`w`$ supported on them with $`Pw=|Ph|`$, $`Qw=|Qh|`$,
where here $`P,Q`$ denote the two reference **test forms**.
They are independent on those two coordinates. On each list
all other forms differ from their reference on unmoved
coordinates alone. Every diagonal requirement is a positive
combination. Thus every main face $`l`$ has $`lw\ge|lh|`$.
Tighten each threshold by $`m\,lw`$.

Except on the small tail event, passing the tightened rule
implies passing the nominal main rule. At target, passing
the nominal rule after subtracting $`2mw`$ suffices for the
tightened rule. Bound this last probability loss by the
Gaussian shift inequality. Given probability $`p`$, the new
probability is at least $`\Phi(\Phi^{-1}(p)-s)`$ for
$`s=2m\|(V-hh^t)^{-1/2}w\|`$, by the normal likelihood ratio.
For $`p\ge.8`$ and $`s<.06`$ the loss is at most $`.30s`$.
Apply this to the main event before guard losses and thinning,
so the original deductions are still valid. Subtract the tail
and independently retain a success with additional probability
$`.05/(.05+.00000680)`$ to protect size. No guard was changed.

[Checked sufficient regions](checks/noise/tolerance.py) at the specified
reliabilities, with the same bias and covariance bounds on
both sides of the test, give the following results.

| Reliability | Bias $`b`$ | Radius $`r`$ | Without angle | With angle |
|---:|---:|---:|---:|---:|
| .40 | .004 | .0015 | 80.04% | 80.38% |
| .60 | .010 | .005 | 80.18% | 80.53% |
| 1 | .015 | .010 | 80.48% | 80.84% |

This is a price on knowledge of a response. Actual instruments
may have a different mean response, non-Gaussian tails, sample
changes or entirely different shared errors. The [precision
account](NOISE-PRECISION.md) concerns the proposed experiment only.
