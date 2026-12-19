# What would a quiet supernova sample tell us?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**We could detect a broad drop in scatter and still miss the
error that matters.** In a simple Gaussian experiment, a
single comparison has more than a 99.99% chance of spotting
a 7% reduction in all the standard deviations. In one
compatible model, reducing only the shared errors by the
same amount gives it just **8.64%**. Even the best possible
test with perfect knowledge of that model gets about **18%**.

These calculations use the redshifts, grouping and total
uncertainty matrix in the [Unite supernova release](SCATTER-SOURCES.md).
We have **not** tested any observed brightnesses or distances.
The percentages describe hypothetical repeated measurements.

[The test](SCATTER-TEST.md) · [Which errors are shared?](SHARED-TEST.md)
· [Screening results](SCREENING-RESULTS.md) · [Numerical
checks](SCATTER-POWER.md) · [Source limits](SCATTER-SOURCES.md)

[Try the interactive chart](scatter.html) · [Reproduce the results](checks/README.md#checking-scatter) · [Research history](PROVENANCE.md#seventh-cosmology-edition-19-december-2026)

## Why low scatter is different

Imagine that we predict a brightness curve badly. Even if
every measurement has exactly the advertised precision,
our predictions will usually look too far from the data.
But in the fixed Gaussian model, a bad prediction cannot
make it **more** likely that the errors are unusually small.
A test based on small residuals can therefore limit false
alarms without choosing a cosmology.

We form differences that remove unknown
brightness levels. Some differences share measurements
or calibration errors. Use the entire error matrix to
turn them into uncorrelated comparisons with variance one.
Call these standardized comparisons *contrasts*. Add their
squares. Give an alert only in the lowest 5% of the reference
distribution. The [proof](SCATTER-TEST.md) covers arbitrary
mean errors. It assumes the specified law for the noise
**after** the sample and error estimates have been determined.

## How many comparisons are available?

Take 2,884 measurements and allow each of 20 survey groups a
separate unknown brightness shift. Some candidates appear
more than once. Going around a loop of observations linking
candidates and surveys can cancel both the candidates'
brightnesses and the surveys' shifts.

| What we remove along with the survey levels | Contrasts left | Chance of detecting 7% less scatter |
|---|---:|---:|
| A separate value for each candidate key | 131 | 29.99% |
| A separate value at each distinct corrected redshift | 221 | 43.46% |
| A curve made of straight segments after removing the known distance factors | 2,815 | 99.994% |

The table assumes independent normal noise **after**
standardization and exact centering. Even a perfect
choice of test on the first 131 comparisons cannot get
us close to 80% for this change. We need at least **597**
such independent comparisons. The last design has room
for some prediction error. Its size guarantee survives
any mean, but its power does not. A sufficiently rapid
oscillation [takes power down to 27%](SCATTER-POWER.md).

## What if the sample has been screened?

![With 2,815 retained draws and at most 2% rejection probability on each attempt to sample a centered normal population with 7% less scatter, preferential removal of outliers permits 85.9% power. Arbitrary screening limits it to about 60.3%.](scatter.png)

Consider a different question. Could we detect a reduction
in the original scatter **before** some readings were lost?
Draw until **2,815 values have been retained**. Suppose
each new attempt has at most a 2% chance of being screened
out. The number attempted and the fraction actually lost
can vary. We want one test that works for
every permitted screen, including different screens under
the different explanations.

* If removal can depend on a draw in any way, the best
  guaranteed detection probability is about **60.3%**.
* If larger deviations are at least as likely to be removed
  as smaller ones, it is about **85.9%**. A more conservative
  version [still guarantees over 81.5%](SCREENING-RESULTS.md#a-single-test-allowing-both-a-wrong-mean-and-rounding)
  after allowing for specified curvature, prediction errors
  and rounding.
* At about **3.51%** potential loss, unrestricted screening
  can make the two entire distributions identical. No number
  of further readings through such unknown screens can
  guarantee that we tell the explanations apart.

The striking difference at 2% comes from what the second
screen rules out. Under unrestricted screening, the population
with **less** scatter can lose some of its most typical values.
That makes it look more like the population with greater
scatter. [The two constructions](SCREENING.md) quantify this
effect and give a test for each model.

The percentages here describe artificial noise coordinates.
A survey removes events and measurements for many reasons,
often before fitting and standardizing them. Its fraction
of rows removed cannot be used in this chart as a measured
screening probability. We have no calibrated distribution
of the proposed statistic for the actual pipeline.

## Why we would leave the measurements closed

A variance test has a second vulnerability. If a single
data set is used to estimate the scale of the noise, its
own scatter may have been standardized away. And if some
calibration errors stay fixed when an observation is
repeated, the advertised total uncertainty can be a poor
guide to repeat scatter.

The [smallest possible shared contribution](SHARED-TRACE.md)
to the sum of 2,815 standardized variances lies between
157.76 and 157.81, in units of one contrast's variance.
We allowed arbitrary correlations within a candidate key.
That number is a minimum. The matrix alone does not tell
us how much of the uncertainty would actually vary across
repetitions or what an instrument would measure.

Two hypothetical laws can give **identical distributions
for the sum of squares**, while the variance in a particular
brightness comparison is twice the assigned value in one
law and below it in the other. This applies even to the
[comparison that mattered in the last study](MINIMUM.md).
A low sum would be evidence against a specific sampling
law. It would not justify shrinking every uncertainty in
a forecast of dark energy.

Before using even a single aggregate from the observations,
we would want a reproducible demonstration of how selection,
fitting and error construction affect that aggregate, and
a reason to expect a consequential alternative to be visible
in it. An independent calibration with a measured response
in the relevant direction would address the original
question more directly.
