# Can an angular measurement reveal a turn in dark energy?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**Yes, if we know enough about the unobserved part of the history.**
For a particular turn continued all the way to last scattering,
the angle improves the best possible test in all four model
comparisons below. If both the turn and its rivals can change
direction freely beyond redshift 2.4, its improvement in guaranteed
power is smaller than $`3\times10^{-57}`$.

That small number comes from a [Gaussian probability bound](HIDDEN-DISTANCE.md).
It says how well one hypothetical experiment can simulate
another. It is not a statement about the accuracy of real data.

[What the angle measures](RULERS.md#what-was-compressed) · [Competing histories](RIVALS.md)
· [Test](SIGN-TESTS.md) · [Probability](ANGLE-RULE.md)
· [Close case](SHARPENING.md) · [Numerical limits](ANGLE-PRECISION.md)

[Explore the intervals offline](angle.html) · [Calibration and sensitivity](TRANSFER.md) · [Check the results](checks/README.md#checking-the-angle)

## Why the missing distance matters

Imagine two identical rulers viewed from different distances.
The nearer one looks larger. In cosmology the ruler comes from
sound waves in the early Universe. The angle it subtends in the
microwave background tells us about the **total** distance from
us to last scattering. It does not tell us where along that
path an extra stretch of distance came from.

In the example the full comoving distance is about 13,619 Mpc.
Only 5,690 Mpc is accumulated through redshift 2.4. The
remaining 7,929 Mpc can conceal a change in the nearer part.
The galaxies use a slightly longer ruler than the microwave
background because the drag on baryons ended later. Both
rulers depend on the same physical densities.

We took an illustrative history whose dark energy density rises
and then falls with increasing redshift, with a peak at ⅓.
We asked how often we could recognize it while limiting false
alarms to 5% for **every** smooth positive density that only
rises or only falls. The goal is 80% power. Each experiment
uses 13 acoustic ratios and the design and correlated errors
of 2,884 unanchored supernova measurements. Allow any constant
brightness shift in each of 20 survey groups. We did not fit
any measured distance, brightness or acoustic angle.

## Three questions about what lies beyond redshift 2.4

1. **Local turn, free continuation.** We care only about the
   shape through 2.4. Both sides can change direction after
   that. Require the density to be small by redshift 10,
   with no limit on a temporary excursion in between.
   The test must detect the chosen near history regardless
   of its continuation.
2. **Specified turn.** The turn follows its stated formula
   to last scattering and beyond. Rivals still need to be
   monotone only through 2.4. This gives the test information
   about the particular alternative it is trying to detect.
3. **Global sign.** Each rival must keep its direction at
   all higher redshifts. For the target we can either keep
   the formula or require just that the decline persists.

All have the same early cap. Both sign restrictions are on
the residual density in a stated split of the total expansion
rate. They are not restrictions on every possible physical
explanation of the same expansion.

## Results

Each range gives a guaranteed power from one test and a ceiling
on the power **any** test can guarantee. The bounds cover both
matter intervals, with the wider one running from .28 to .31
in the stated units. The gaps describe uncertainty about the
optimum. They are not confidence intervals.

| Rulers and acoustic ratio errors | Angle omitted | Angle, specified turn and local rivals | Angle, specified turn and global rivals | Angle, continued decline and global rivals |
|---|---:|---:|---:|---:|
| Scaled, release | 79.22–79.52% | 79.55–79.84% | 81.49–81.75% | 81.28–81.53% |
| Scaled, paper | 79.62–79.90% | 80.007–80.13% | 81.56–81.82% | 81.38–81.62% |
| Integrated, release | 79.71–79.96% | 80.13–80.38% | 81.77–82.04% | 81.64–81.88% |
| Integrated, paper | 80.06–80.31% | 80.38–80.62% | 81.82–82.10% | 81.71–81.95% |

**The first column also bounds the local turn with a free
continuation even when we keep the angle.** The [simulation
proof](HIDDEN-DISTANCE.md) fits inside the rounding allowance.
Without an angle we also verified the upper bounds with
globally ordered rivals. The same tests can ignore the angle
for any of these cases.

* **An improvement can still miss the goal.** In the first row
  the new guarantee of 79.55% beats the old ceiling of 79.52%.
  Yet even the best new test falls short of 80%.
* **Two changes of verdict.** In the middle two rows the
  specified turn goes from below 80% to above it when the
  angle is supplied. The last row is already above 80%.
  In all four rows requiring the sign to persist, even with
  an unknown continued decline, adds at least 1.41 percentage
  points relative to the corresponding experiment without
  the angle, using the unrounded bounds.
* **A close decision.** For the paper errors
  and scaled rulers the basic test left the specified-turn
  decision unresolved. A [stronger condition on the change of
  distance and a joint false-alarm bound](SHARPENING.md) lift the
  lower bound above 80.007%. It takes very little modeling
  error to consume that margin.

The scaled model uses the earlier power law for the drag ruler
and a fixed ratio of 1.02 to the photon ruler. The integrated
model calculates both sound horizons using a simplified
massless-radiation background and fixed epochs. Its target
values are 144.70 and 142.06 Mpc, compared with 147 and
144.12 Mpc in the scaled model. The release covariance and
the one reconstructed from the DESI paper differ by more
than rounding. We have not determined which model best
represents a real angular measurement.

## Two ways the answer can fail

**The angle can be reproduced.** Subtract the part predicted
by the two density readings, with the same correlations on
all hypotheses. For histories with a plausible last acoustic
distance in the mathematical experiment, changing the
unseen interval can reproduce the remaining angular signal.
The proof constructs a replacement measurement using only
the other readings and random noise. It covers all tests
and even the specified class of shared errors. Its very
small loss bound uses the possibility of a large excursion
in the unobserved interval.

**Milder examples can still block 80%.** Limit the residual
to .05–2 in the reference units between redshifts 2.4
and 10 and make it settle to .5 thereafter for all three
histories. With the scaled rulers also require $`-2\le w\le0`$
in that interval. A pair of [explicit rivals](RIVALS.md#keeping-the-change-gradual)
gives ceilings of 79.67% and 79.98% for the release and
paper errors. With integrated rulers and release errors,
$`|1+w|\le4/3`$ suffices for a 79.97% ceiling. These examples
constrain the unseen portion. They do not impose a slope
limit on the measured portion, establish zero improvement
under the milder limits, or show that such a history occurs.

## How much would we need to know?

Keep the local rivals and allow the target's total distance
to vary about its analytically continued value. These are
bounds on target uncertainty, not forecasts of the cost
of a new observing program.

| Model where the angle changes the verdict | 80% still guaranteed within | 80% impossible if uncertainty includes the full band |
|---|---:|---:|
| Scaled rulers, paper errors | ±0.20 Mpc | ±5 Mpc |
| Integrated rulers, release errors | ±2 Mpc | ±13 Mpc |

The [two counterexamples](checks/angle/distance_price.py) shorten the
distance by 4.994 and 12.996 Mpc approximately. In the
scaled case even the new target can keep falling. At the
other end, the **same** positive rule works throughout
the indicated smaller band. We have not identified sharp
thresholds.

## What the calculation cannot tell us

The covariance comes from a [posterior intended as an
acoustic prior](https://arxiv.org/html/2611.33334v1#S4).
It is used here to set the scale of a new, hypothetical
Gaussian observation centered at each model. Neither
that interpretation nor the independence of the late
measurements has been established for the real surveys.
The early matter split, massive neutrinos, choice of photon
epoch, shape response of the acoustic measurements and
brightness calibration all matter. The simple integrated
model is not a calculation of recombination.

This study shows how a restriction on an unseen part of
a history can change the value of a measurement. It gives
no evidence that dark energy has turned in our Universe.
