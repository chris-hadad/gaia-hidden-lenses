# Why one more perfect distance is insufficient

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**For this target, no single extra radial, transverse or
volume distance at any one redshift from 0 through 2.33
can deliver .80 power at size .05 with the existing
13-row covariance.** This includes an exact measurement
of inverse present expansion. At zero redshift the
transverse and volume ratios themselves vanish. The limit
of transverse distance divided by redshift is also covered.
The extra channel is separately calibrated, with no shared
noise or information about the existing errors. The rulers,
matter bands and physical split are those of the
[point experiment](MATCH.md). The redshift is fixed before
observation. A different rival may be used at each choice.

| Matter band | Power ceiling below .510, v2.6 | Same using the paper covariance | At .510 or above |
|---|---:|---:|---:|
| [.28,.31] | .387560 | .401427 | .05 |
| [.288,.31] | .603592 | .647133 | .05 |

These are conservative uniform bounds. Individual locations
can do considerably worse. The upper bounds hold for the
twelve-row experiment as well by ignoring the independent
volume information when testing. [Whole-interval calculation](checks/one_more.py) · [High-redshift copy](MATCH.md#an-explicit-13-row-match).

## Proof

For $`z\ge.510`$ the smooth decreasing construction matches
the **entire** expansion curve and integral to the last
node. Any one of the added values agrees, as would any
number of such high-redshift distance measurements.

For the earlier interval, take $`m`$ at the lower band edge.
Let $`v(x)=q_T(x)+(.3-m)x^3`$. This would copy the target
exactly at every $`x`$ if both derivative signs were
permitted. It rises from 1 to one maximum and then falls
on the interval ending at 1.51. The monotonicity follows
from the [derivative analysis](GEOMETRY.md#how-far-could-matter-move-before-equality)
since the maximum of the subtracted slope term occurs
beyond 1.51. Here are outward-safe bounds and the upper
constants $`C`$ used in the proof.

| $`m`$ | $`v(1.28)`$ | $`v(1.29)`$ below | $`v(1.51)`$ above | maximum below | $`C`$ |
|---|---:|---:|---:|---:|---:|
| .28 | .83186136 | .833477 | .844856 | .845472 | .846 |
| .288 | .81508414 | .816304 | .817313 | .822153 | .823 |

The first density column gives rounded locations. The
[peak checks](checks/one_more.py) use strict signs for both
critical points. Construct **two** smooth nondecreasing
templates which agree with $`v`$ through $`x=1.28`$.

1. Taper $`v'`$ smoothly to zero between 1.28 and 1.29 by
   multiplying it by a smooth cutoff in $`[0,1]`$. Integrate
   from 1.28 and continue flat. This density is below
   or equal to $`v`$ through 1.51, even after the peak,
   because $`v(1.29)<v(1.51)`$.
2. On the same interval blend from $`v`$ to $`C`$ with a
   nondecreasing smooth step flat at the ends. Both the
   derivative of the function being left and the term
   from the blend are nonnegative. Stay flat at $`C`$ thereafter.
   This density lies above or on $`v`$ through 1.51.

Interpolate the **densities** by a single convex combination.
The result stays smooth, positive and nondecreasing. The
two extremes bracket $`h_T`$ pointwise through 1.51 with
the reverse ordering. Integration and a positive geometric
mean preserve the bracketing. The intermediate value
theorem supplies an exact match for any **one** specified
additional distance, including any single continuous
order-preserving functional of the early expansion
heights. There is no limiting mismatch in the noiseless
coordinate. This also settles some **signed** contrasts,
since both templates have exactly the same early prefix.

All intermediate histories have bounded error on the
thirteen original measurements. After 1.28 their density
always lies between $`v(1.28)`$ and $`C`$. Propagate those
two constants through each integral, adding back the
common exact prefix, and through the radial and volume
maps. Use the larger absolute error at each coordinate.
Every inverse covariance block has nonnegative entries
because its off-diagonal covariance is nonpositive. Hence
the quadratic norm of the coordinatewise absolute error
envelope bounds every history in this family. The two
v2.6 upper distances are 1.359170 and 1.907508 after
rounding up. Applying the simple-rival Gaussian bound
to the [unrounded quantities](checks/one_more.py) gives the table.

## Two stronger negative controls

Two consequences of the same construction give useful [negative controls](checks/test_reader.py).

**An entire early curve and one more value.** Every
interpolant agrees with both $`h_T`$ and its integral all
the way through $`z=.28`$. Choose the parameter to match
the transverse integral at .510. Now every distance-modulus
contrast between a redshift in $`(0,.28]`$ and .510 agrees,
including the proposed .05-to-.510 contrast. The same
.387560 and .603592 v2.6 power ceilings apply even to those
perfect contrasts added to the acoustic experiment, without
a separate matter constraint. Require the extra noise to
be independent of the original errors. The argument also
works with one arbitrary chosen endpoint up to .510.
It does not guarantee simultaneous matches at multiple
later redshifts.

**An uncalibrated candle curve on its own.** Even with
matter fixed exactly at .30, set $`s=1.12`$ and
$`q=s v_{.30/s}+(s-1)r x^4`$, where $`v_k=q_T+(.30-k)x^3`$.
Since $`.30/s<.27093571`$, the
[full-history slope bound](GEOMETRY.md#how-far-could-matter-move-before-equality)
makes this density positive and increasing. Its total
squared rate is $`s`$ times the target total, including
radiation. Every luminosity distance at positive redshift
therefore acquires the same factor $`1/\sqrt{s}`$. A free
magnitude exactly cancels the resulting $`-2.5\log_{10}s`$.
This is an exact copy in the ideal relative experiment
with no acoustic distance or present-rate anchor. It
does not copy the fixed-ruler acoustic ratios.

## Interpretation

The early and late obstructions come from **opposite**
families. A precise measurement can be valuable against
one of them while the other still prevents the crossing
claim. The same holds for an independent measurement of
matter with fixed ruler. A decreasing rival at the
target matter density survives even its exact measurement,
as quantified in [the calibration comparison](CALIBRATION.md).
Testing a second, complementary calibration is therefore
a better use of effort than simply improving one more row.

This is a result for the fixed target, finite original
precision, specified families and common noise model.
Coupled physical calibrations, nonlinear response to whole
survey bins, distance combinations whose noise gives
information about existing errors, and extra restrictions
on how fast the residual can change are separate experiments.
