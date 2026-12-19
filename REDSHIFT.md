# A calibration that needs the angle

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**In one synthetic experiment, neither new measurement is
enough alone. Together they suffice.** Use the two earlier
scaled-ruler comparisons with release errors. Add a reading of
an error that would result from shifting every redshift.
We specify its strength but allow uncertainty about its
exact response.

| Information in addition to the original ratios, densities and brightness design | Bound |
|---|---:|
| Neither reading | At most 79.52% |
| Microwave background angle only | At most 79.84% |
| Redshift calibration only | At most 79.989% |
| Both readings | At least 80.004% |

The two tightest bounds leave a difference of at least
.015 percentage points. This is an example of complementary
information in a Gaussian forecast. We did not test any
observed means for significance. The calibration
strength and family of responses were chosen during follow-up.
[Original experiment](ROTATION.md#the-unchanged-experiment)
· [Numerical checks](NOISE-PRECISION.md) · [Whole family](checks/noise/hull.py).

## Which error would this be?

[Unite Table 4](https://arxiv.org/html/2609.05053v2#S6.T4)
lists a common redshift perturbation of .0001, scaled in
variance by 1/6. We asked what this scale would mean in
an intentionally simple propagation. Use the [turning target](RULERS.md#fixed-late-experiment)
and keep the response **fixed at that target for every hypothesis**.
No reassessment of light curves, host properties, velocities,
selection, classification, bias correction or nuisance fits
in the production pipeline.

Let $`z`$ be the corrected redshift, $`z_h`$ the heliocentric
one, and set $`J(z)=I_T(1+z)`$ in the original distance units.
Write $`\Delta=.0001`$ and $`a=5/(\sqrt6\log 10)`$.
For $`j=0,1`$ consider the two finite responses

```math
u=a\left[\log\frac{J(z+\Delta)}{J(z)}
       +j\log\left(1+\frac{\Delta}{1+z_h}\right)\right]
```

and the two linear ones

```math
u=a\Delta\left[\frac{J'(z)}{J(z)}+\frac{j}{1+z_h}\right].
```

Each defines a hypothetical one-SD brightness error in magnitudes.
The choices move only the corrected position or also the observed
prefactor. Equal motion of both redshifts is an assumption
in two of the examples. Allow any convex
combination of the four **vectors**, common coefficients for
the entire sample. Only the four vertices were used to design
the joint test.

The same $`C`$ can have this component **already inside it**.
In [two independent calculations](checks/noise/specific.py) $`u^tPu`$
ranges from .32887 to .34709 approximately at the vertices.
Convexity bounds every mixture by .35, so
$`C-uu^t\succeq .65 C\succ .0004 I`$. Use the same local
part $`.0004 I`$ for all examples. The remainder after
removing $`uu^t`$ is positive. Conversely the total alone
does not require this component at all. A variant with a
different response or correlations with other errors
need not meet this description.

Suppose a standardized instrument measures the corresponding
unit disturbance with reliability $`t=.90`$. Its noise is
independent, with SD one third that of the disturbance
before standardizing the observation to unit variance.
Its cross covariance with brightness is $`\sqrt{t}u`$.
There is no overlap with the other errors and the reading
has known mean zero for every history. Regressing on the
reading changes the true brightness covariance to
$`C-tuu^t`$. **We never add a second copy** of this source.

## Why the calibration alone falls short

Even grant the tester the exact response.
Write $`X`$ for survey indicators and
$`R=P-PX(X^tPX)^{-1}X^tP`$ for the precision after
eliminating free offsets. For two unadjusted brightness
differences $`d`$ with one common target, adding the
reading increases their profiled Gram by

```math
A(u)=\frac{tbb^t}{1-t u^t R u},\qquad b=d^t R u.
```

Take independent contrasts spanning the complement of
the survey columns and apply the rank-one inverse
identity to their covariance. The same formula follows
from solving again for the offset on each rival. Preserve
the acoustic and density terms in the original Gram.
The scalar $`u^tRu`$ is only .13159–.13440 at the four
vertices. Reusing the old offsets instead loses a useful
part of the obstruction.

For any testing direction $`x`$, $`x^t A(u)x`$ is convex
in $`u`$. It is the supremum over real $`s`$ of
$`2s\sqrt{t}\,x^tb-s^2(1-tu^tRu)`$. So the largest
quadratic effect in any direction occurs at a vertex.
Choose the [same two synthetic rivals](proposals/noise/redshift.json)
from the linear, both-frame case, with the same target
and dual weights throughout. We use each response’s own
optimal rival offsets. At the four vertices the increase
is dominated by that of the linear both-frame case plus
.000002 times the identity, before numerical padding.
This matrix therefore works for every mixture by convexity.
The [two-rival likelihood bound](JOINT-TEST.md#upper-bounds-for-any-test)
on that more informative Gram gives .79988157 rounded up.
An [independent calculation](checks/noise/diagnostic.py) subtracts the
whitened level design by least squares in the enlarged
experiment. It checks 35 weighted combinations, including
each vertex. The proof for the continuum uses convexity.

## A single rule for all the responses

The rising and falling scores and the six guards are
unchanged from the [original lower bound](SIGN-TESTS.md).
Include the angle, continuing the target by its stated formula.
Let $`Y`$ denote the five main coordinates and $`V`$ their
covariance. For response $`u`$, let $`b(u)`$ denote the two
brightness overlaps in those coordinates, padded with
three zeros. Use just **one** correction, based on the
finite shift of the corrected redshift alone, with overlaps
$`h`$. Replace $`Y`$ by $`Y-\sqrt t hZ`$ for the additional
reading $`Z`$. Its covariance is now affine in the unknown
response.

```math
V(u)=V+t[hh^t-hb(u)^t-b(u)h^t].
```

No dependence on a measured brightness in this choice.
The means of the five forms and the original guards are
unchanged. Leave all guards on the original observations.

Start with the [three-face decision](ANGLE-RULE.md).
Normalize the two lists on the reference covariance with
$`b(u)=h`$. Fix the resulting reference directions $`P,Q`$
once. For each of the 600 rising and 780 falling inequalities,
compute the required support constant **for each covariance**
by the Gaussian tangent argument. In the notation of that
argument, take the largest of the four values of
$`ku_i+s_i g`$ before subtracting the partner threshold term.
At the references this gives two equalities in $`c,d`$,
with coefficients $`(1,.158)`$ and $`(.045,1)`$ and nonzero
determinant. Solve for the common thresholds and complete
all other cuts with those same partner choices. The diagonal
slope and height are 1.08 and .46.

The basic tests at .90 did not reach 80%, even when allowed
to use the correct response separately. We used the fact
that **all the other inequalities must pass too**. Apply
the [neighboring-threshold proof](SHARPENING.md#what-neighboring-requirements-buy)
to the original two lists. Within each, the only varying
coordinate is the matter reading or the falling auxiliary.
There is no subdivision by baryon interval in this version.

* For each row take opposite-side slopes at the prescribed
  spacings. Given that row and its partner, bound the
  permissible width of the remaining scalar. A Gaussian
  puts most mass on an interval of fixed length when
  centered there. This yields the lower penalty from a
  common half-normal draw. Use the greatest of the
  nonnegative penalties for all pairs at each draw.
* From the common thresholds, compute the available
  expected saving separately at each vertex. Retain a
  row only if **all four** pass with more than .000003
  reserve. Give uniform credits .0011 to 518 rising rows
  and .0006 to 446 falling rows. Both references participate.
  Uncredited rows get no discount. The reference shifts
  solve the same two-by-two system with the two credits as
  its right side. Apply the corresponding partner adjustments
  to every threshold.
* The original log-probability tangent bound still applies
  because each common threshold before the credits is
  at least the one required at that vertex. The width
  proof only needs other rows to receive *at most* the
  same discount as a credited row. Calculate power at
  each vertex using the full reference probability less
  both pairs of strip losses, the guard miss bounds and
  the .00030 numerical deduction. [Credit and integration](checks/noise/joint_gain.py).

The smallest of the four guarantees is .80004998 rounded
down. The threshold lists, correction, credit decisions
and final thinning are identical across the four cases.
[Direct integration](checks/noise/diagnostic.py) of all the main
faces before guards and thinning gives .800447–.800497
approximately at the four vertices. This checks the
calculation independently. The inequality above supplies
the guarantee.

## Between the four cases

It would be wrong simply to average powers. A normal
distribution at the average covariance is generally not
the mixture of the four normal distributions. Here we
can bound their difference for **every event** at any
fixed mean.

On a segment of positive covariances $`M`$ with constant
derivative $`\Delta M`$, put $`H=M^{-1/2}\Delta M\,M^{-1/2}`$.
For standard normal $`z`$ at the current parameter, the
log-density derivatives at a fixed observation are

```math
l'=(z^tHz-\mathrm{tr}\,H)/2,\qquad
 l''=\mathrm{tr}(H^2)/2-z^t H^2 z.
```

Thus $`E(l')^2=\|H\|_F^2/2`$ and
$`E|l''|\le3\|H\|_F^2/2`$. Differentiating the density
twice gives integrated absolute derivative at most
$`2\|H\|_F^2`$. Its integral is zero, so any event has
absolute second derivative at most $`\|H\|_F^2`$. The
positive uniform eigenvalue floor justifies differentiation
under the integral.

Whiten at the first vertex. The maximum pairwise
Frobenius distance, padded, is $`d<.000430`$. The same
distance bound holds between any convex combination and
any vertex. The minimum eigenvalue everywhere is at
least $`1-d`$. Taylor expand from the mixture covariance
toward each vertex and average with the same coefficients.
The linear terms cancel. The total price is at most
$`(d/(1-d))^2/2<.0000001`$. Include it in the
[numerical and size margins](NOISE-PRECISION.md). The resulting
80.004% guarantee covers every mixture, with one fixed
test. The baseline, angle-only and calibration-only
ceilings each apply even if the experiment is known.

## What would be needed to use this?

The signs and responses in this example are assumptions.
The [issued description](REFERENCES.md#shared-errors) does not establish any
of the four standardized response vectors. Re-analysis can
change a light-curve fit, a redshift correction, differences
in selection, simulated bias corrections, or several of these
together. Nor do we know of an independent calibration with
the assumed precision. The two closest margins in the table
are tiny even relative to changes among conventional noise
and ruler choices. This calculation shows why the missing
response matters. It does not identify a correct physical
choice or justify testing observed distances.
