# What a supernova error matrix can tell us about calibration

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**Some of the uncertainty has to be shared. The figures alone
cannot tell us which calibration would reduce it.** For one
weighted brightness comparison, even the most generous assignment
of noise to individual candidates leaves at least **12.608%**
of its variance outside those groups. In a forecast, two
equally precise readings of shared errors can land on opposite
sides of the 80% goal.

[Predicting missing entries](MATRIX.md) · [The minimum](MINIMUM.md)
· [One new reading](ROTATION.md) · [A redshift example](REDSHIFT.md)
· [Accuracy and limits](NOISE-PRECISION.md)

[Turn the calibration dial](noise.html) · [Reproduce the study](checks/README.md#checking-shared-errors) · [How it developed](PROVENANCE.md#sixth-cosmology-edition-19-december-2026)

## What was measured?

The [Unite release](https://github.com/RyanCamo/Unite) describes
distances inferred from Type Ia supernovae. It gives a matrix
of uncertainties for 2,884 standardized brightness measurements.
An entry can say how strongly the errors of two measurements
are expected to move together.

Some supernova candidates were observed several times. We found
2,742 distinct candidate keys, 111 of them repeated. We let
errors within any one key be correlated in **any way** consistent
with a positive covariance. This includes 175 pairs. We then
asked what had to be left over. Physical associations beyond
these keys, errors in other parts of the model and the selection
of observations remain open questions.

We studied the released matrix, two redshift coordinates and
anonymous equality groups. We did not fit any measured brightness
or distance. This is a result about an error model and what it
would allow us to learn.

## A good prediction that still fails

A natural guess is that a few dozen shared changes in the
analysis, together with noise inside each key, could describe
the whole matrix. We hid a rectangle of **83,220** entries
from the calculation and asked it to predict them using other
groups. A model with 40 shared components missed by **0.237%**
in relative error. This looks small, but the target was .01%.

Could better fitting fix it? Even seeing the missing entries
would leave at least .169% error for any such 40-component
model. After checking the predictions, we made a separate
40-component reconstruction using the **entire matrix**.
This full fit assigns just 8.09% of a particular brightness
comparison’s variance to shared errors.

[Two bounds](MINIMUM.md) put the **minimum possible** fraction
between 12.608% and 12.612%. One is a mathematical restriction
on every way of splitting the full matrix. The other comes
from constructing a split that nearly attains it. There is
no requirement of low rank in this calculation. The true
fraction in the model could be much higher, up to 100% in
the limit. Shared uncertainty can have a statistical cause.
It need not be an error in an instrument.

## Why the direction matters

Take a universe where the density of dark energy rises, peaks
at redshift ⅓ and then falls. We want an 80% chance of
recognizing this particular turn, with at most 5% false
alarms for **each** smooth positive density that only rises
or only falls through redshift 2.4. Allow a separate
unknown brightness level in each of 20 survey groups. The
comparison above helps rule out the falling histories.

In [the earlier forecast](ANGLE.md) with scaled
sound horizons and release errors for the 13 acoustic ratios,
even the best test could guarantee at most 79.52% without the
microwave background angle. It could guarantee at most 79.84%
with the angle and a specified continuation of the turning
history. Both designs include two hypothetical early density
readings.

Now measure one shared disturbance. Suppose that 40% of the
variance of the new reading comes from the disturbance and
60% from independent noise. That describes how well we measure
**one disturbance**. It says nothing by itself about the
fraction of supernova uncertainty removed.

| Which error the reading measures | Without the angle | With the angle |
|---|---:|---:|
| An error aligned with the test | At least 80.17% | At least 80.52% |
| An equally well measured error that misses both pairs of rivals | At most 79.52% | At most 79.84% |

The original measurements have **exactly the same distribution**
in both cases. The upper limits apply to every possible decision
rule. The lower guarantees each come from a single rule that
protects against both kinds of rival. The [construction](ROTATION.md)
works for every permitted split of the original matrix, allowing
the direction measured to depend on the split. We have no evidence
that a real calibration is aligned this way.

## An example where both measurements matter

The [authors’ uncertainty budget](https://arxiv.org/html/2609.05053v2)
includes shifting redshifts. We modeled four simple ways a shift
could change predicted brightness, without assuming the authors
used any of them. In this example the disturbance accounts
for 90% of the new reading’s variance. Allow any weighted
average of the four responses
with nonnegative weights summing to one.

The angle alone falls short. With the new reading alone,
even knowing the response, the ceiling is **79.989%**.
Together, **one rule** guarantees at least **80.004%** even
without knowing the weights. The [proof](REDSHIFT.md) uses
the fact that the same observation must pass many requirements
at once. We selected this example while exploring the forecast.
Its small margin depends on the assumptions and numerical checks.

## What we still need

An actual calibration needs a measured response after
standardization, training, selection and the other corrections.
A constant change within one survey cannot affect these
brightness contrasts. To assess a new reading we need its
overlap with the specific errors in the test and how much
independent information it brings. We also need to know its
bias, its dependence on the other summaries and how the
measurement behaves under competing histories.

The [early information](RULERS.md#what-was-compressed) is a posterior
used here to set the scale of hypothetical Gaussian errors.
No repeated-sampling coverage has been established for
the real surveys. These calculations do not show that
dark energy has turned in our Universe.
