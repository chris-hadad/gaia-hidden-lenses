# Cosmic distances

**Branch `cosmology`** · **[Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)**

[Screening explorer](#what-if-the-sample-is-too-quiet) · [Calibration dial](#which-error-would-you-measure) · [Angle explorer](#does-the-angle-see-the-turn) · [Survey explorer](#what-can-one-survey-comparison-buy) · [Brightness calculator](#can-a-smooth-summary-hide-the-turn) · [Redshift explorer](#which-three-distances-matter) · [Power forecast](FORECAST.md) · [Acoustic calculator](#try-the-two-histories) · [Checks](checks/README.md)

**When can different explanations fit the same measurements?**

- **Cosmology forecast.** [Two histories of dark energy](MATCH.md) predict **exactly the same 13 acoustic distance ratios**. Adding relative supernova distances [breaks the exact match](SUBSETS.md). [What if the nearest supernovae have their own brightness adjustment?](UNBINNED.md)
- **Gaia observations.** [Two models of one event](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/SENSITIVITY.md) fit closely with lenses weighing **5.23 and 8.00 times the Sun’s mass**. Both assume an unseen companion to the background star. Neither confirms one.

On GitHub, open the branch menu above the [file list](https://github.com/chris-hadad/gaia-hidden-lenses/tree/cosmology). Choose `main` for Gaia or `cosmology` for distances.

## What if the sample is too quiet?

**Seventh edition · 19 December 2026**

Suppose a set of supernova measurements clusters unusually close to a smooth curve. Are the quoted errors too large? Did the analysis remove unusual measurements? And would reducing those errors help us recognize a turn in dark energy?

In a [Gaussian experiment](SCATTER.md) using the **uncertainty matrix** for 2,884 measurements, one test can detect a 7% drop in all the standard deviations more than 99.99% of the time. If only the errors shared across candidates shrink, the same test can have just **8.64%** power. In that example even the best test, given the exact error components and the true brightness curve, gets [about 18%](SHARED-TEST.md).

![Centered normal draws before screening. For 2,815 retained values, a 7% drop in standard deviation and a maximum 2% rejection probability per attempt, the best guaranteed power is about 85.9% when larger deviations are preferentially removed and 60.3% under arbitrary screening.](scatter.png)

**Try a different screen.** Save [the interactive chart](scatter.html) with **Download raw file**, or [download the branch ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip) and open `scatter.html`. The experiment starts with centered normal draws before screening and keeps going until 2,815 values have been retained. Start with a 2% limit on the probability of rejecting each draw. The two lines give the best guaranteed chance of detection under different restrictions on which draws can be rejected. Change what “7%” means. Even that small difference changes which cases reach 80%.

The chart is a hypothetical experiment. Screening a survey is more complicated than removing independent draws. We studied the measurement design and uncertainty matrix. **We did not test any observed brightnesses or fit any measured distance.** A low scatter result alone could not tell us which uncertainties to reduce in a cosmological forecast.

[Results](SCATTER.md) · [Why a wrong curve can be safe](SCATTER-TEST.md) · [Selection and rounding](SCREENING-RESULTS.md) · [Shared errors](SHARED-TEST.md) · [Sources](SCATTER-SOURCES.md) · [Reproduce the study](checks/README.md#checking-scatter)

## Which error would you measure?

**Sixth edition · 19 December 2026**

Suppose a calibration program could measure one source of uncertainty in supernova brightness. **Which one would help us recognize a turn in dark energy?**

We used 40 shared components to predict 83,220 withheld entries of the [Unite uncertainty matrix](MATRIX.md). The relative error was only 0.237%, though it missed our accuracy goal. After scoring the prediction, we fitted a separate 40-component model to the entire matrix. That full fit assigned 8.09% of one brightness comparison’s variance to shared errors. Without limiting the number of components, we can [put the minimum near 12.61%](MINIMUM.md). That allows any correlation between repeated measurements of the same candidate.

![For one brightness comparison the 40-component fit gives 8.09% shared variance, below the 12.61% minimum. At the same calibration reliability, one reading caps power below 80% and another raises the guarantee above 80%, with or without the microwave background angle.](noise.png)

**Try it.** Save [the calibration dial](noise.html) with **Download raw file**, or [download the branch ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip) and open `noise.html`. Keep the reliability at 40%. Switch between **Aligned** and **Other**. The supernova uncertainties are identical. The instrument is equally precise. Changing which error it measures changes whether the 80% goal is reachable.

Our goal is to recognize one turning history of dark energy at least 80% of the time, with at most 5% false alarms for every rival that only rises or only falls through redshift 2.4. We allow each survey its own brightness offset. In [a second example](REDSHIFT.md), measuring a particular kind of redshift error and adding the microwave background angle work together. Neither suffices alone. The margin is very small.

These are **conditional forecasts**. The error matrix alone cannot tell us which disturbance comes from an instrument, or whether a real calibration would have the required response. We did not fit measured distances.

[Results](NOISE.md) · [Matrix check](MATRIX.md) · [Variance proof](MINIMUM.md) · [Why direction matters](ROTATION.md) · [Numerical limits](NOISE-PRECISION.md) · [Reproduce the study](checks/README.md#checking-shared-errors)

## Does the angle see the turn?

**Fifth edition · 18 December 2026**

Sound waves in the early Universe left a pattern in the microwave background. Its apparent size tells us about the distance the light has traveled. In our example, **more than half that distance lies beyond the part of cosmic history we want to test**.

Imagine that dark energy density rises, peaks and then falls as we look further back. Could we recognize this turn by redshift 2.4? We want at least an 80% chance of success and at most 5% false alarms against every rival that only rises or only falls.

![In a hypothetical model with integrated sound horizons and released acoustic errors, the best guaranteed power is 79.71 to 79.96 percent with or without the angle when both sides can change direction beyond redshift 2.4. With the target specified it reaches 80.13 to 80.38 percent. With persistent signs it reaches 81.64 to 81.88 percent.](angle.png)

**Let both sides change direction beyond redshift 2.4.** The unseen stretch can compensate for differences nearby. We show [how to reproduce the angular reading](HIDDEN-DISTANCE.md) using the other measurements and random noise, with a negligible loss in guaranteed power. This result applies to any test in the specified experiment.

**Specify the entire turning history instead.** The angle now improves the test under all four sets of assumptions we tried. In the illustrated case it carries us across 80%. Even here, allowing the distance to last scattering to vary by just 13 Mpc out of about 13,619 Mpc can undo that result. If we require the rivals to keep their directions forever, the angle helps much more.

**Try it.** Save [the angle explorer](angle.html) with **Download raw file**, or [download the branch ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip) and open `angle.html`. Choose the ruler calculation and error table. In the second panel, move the slope control to see when three different histories can produce a common angular signal. Everything runs locally.

These are **forecasts**, using 13 acoustic ratios and the measurement design of 2,884 unanchored supernova observations with a free brightness shift in each of 20 survey groups. We use a [published posterior](RULERS.md#what-was-compressed) to set the scale of a hypothetical measurement. We have not established that error law for the sky or fitted any observed distances.

[All 16 results](ANGLE.md) · [What the rulers measure](RULERS.md) · [The close case](SHARPENING.md) · [Physical limits](TRANSFER.md) · [Reproduce the study](checks/README.md#checking-the-angle)

## What can one survey comparison buy?

**Fourth edition · 17 December 2026**

Imagine looking back in time at a universe where the density of dark energy first rises and then falls. Could we recognize that turn if each survey had an unknown shift in the brightness of its supernovae?

We tested this question using the redshifts and correlated uncertainties of **2,884 measurements in 20 survey groups**. Our goal was to recognize one particular turn 80% of the time while limiting false alarms to 5% for every density that only rises or only falls. With a free shift for each group, the best guaranteed chance of success lies between **77.81% and 78.07%**.

The same candidates sometimes appear in several surveys. The brightness differences between those observations tell us something about the relative scales. They link 12 groups. Even if we could learn **all** the relative shifts connected by these repeats perfectly, the best guarantee would still fall short.

![With free offsets in 20 groups, knowing every difference linked by repeats caps power at 78.92%. One comparison across disconnected groups can succeed. Two of 190 choices work at 0.072 magnitude uncertainty.](surveys.png)

**Try one more measurement.** Save the [survey explorer](surveys.html) with **Download raw file**, or [download this branch as a ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip) and open `surveys.html`. At 0.072 magnitude uncertainty, **two of the 190 possible pairs** can get us to the goal. At 0.080, none can. Try varying the false-alarm limit in the second example to see how two rivals can impose a stronger limit together than either does alone.

The margin at 0.072 is small. This is a forecast for **one independent measurement of a difference in standardized offsets**. We have no evidence here that a real calibration supplies it. The calculation assumes a fixed acoustic ruler, a precise independent matter reading and a particular error model. Dropping the correlations between supernovae would incorrectly suggest that no extra calibration is needed to reach 80%.

[Results and limits](SURVEYS.md) · [What repeats buy](REPEATS.md) · [Pricing a measurement](CALIBRATION-PRICE.md) · [The test](SURVEY-TEST.md) · [Numerical accuracy](SURVEY-PRECISION.md) · [Reproduce the comparison](checks/README.md#checking-the-survey-comparison)

## Can a smooth summary hide the turn?

**Third edition · 17 December 2026**

Suppose all the nearby supernovae were systematically brighter or dimmer by an unknown amount. Can we still recognize a turn in dark energy density? Compare two ways of recording **the same 2,884 rows** from the [Unite supernova design](UNITE.md). Keep their redshifts and their correlated uncertainties. Predict the distances for an illustrative history, without fitting any measured brightness.

Assume a separate, precise measurement of matter and a fixed acoustic ruler. Even with a completely unknown brightness jump through redshift 0.10, a test using the full measurements can succeed at least **81.1%** of the time. After we summarize those same rows with a smooth curve, even the best test can succeed at most **78.6%** of the time in the worst case. In each case the test has to limit false alarms to 5% for every rival whose density only rises or only falls, including constant density.

![Power bounds with one assumed matter calibration. With an arbitrary step the full design gives 81.1 to 82.5 percent and the spline at most 78.6 percent. With no step, keeping redshifts above 0.0233 gives 88.3 to 93.1 percent and keeping only those above 0.10 gives 68.4 to 77.7 percent.](compression.png)

The crucial choice is **which comparisons we save**. Even with an unknown jump, two nearby measurements can still be compared with each other. So can two more distant ones. We found [three weighted brightness comparisons](THREE.md) that together preserve enough information for this particular test. The smooth curve keeps 22 comparisons and can miss the goal.

**Try one pair.** Save [the brightness calculator](compression.html) with **Download raw file**, or [download this branch](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip) and open `compression.html`. Try the decreasing rival, first with no jump and then with a 0.025 magnitude allowance. See how much difference one extra comparison can recover. The [full power calculation](UNBINNED.md) has to cover every rival at once.

This is a **forecast**. It assumes a known location for the jump, the [Unite measurement design](UNITE.md), the original 13 acoustic ratios, a fixed ruler and an independent matter reading. Without that last measurement, even the full design with no extra jump is capped at 12.3% in the wider matter range. We do not know that the required calibration or noise law holds in nature.

[What a compression preserves](COMPRESSION.md) · [Limits on every test](LIMITS.md) · [Numerical checks](PRECISION.md) · [Reproduce the result](checks/README.md#checking-the-unbinned-forecast)

## Which three distances matter?

**Second edition · 17 December 2026**

Imagine that the density of dark energy rose and then fell as we looked further into the past. A supernova whose brightness has been standardized can tell us about the **shape** of the distance curve even when we don’t know its absolute brightness. Redshift tells us where on that curve to look.

Take 22 redshifts from the [Union3.1 supernova analysis](REFERENCES.md#relative-supernova-distances) and predict ideal distances for one history with a turn. Out of **1,540 ways to pick three**, only two rule out every history in which the density falls or stays flat. Both use the nearest and furthest points. The third is at redshift 0.10 or 0.15. Two particular choices of **sixteen** still allow a perfect match.

**Try it.** Save [the redshift explorer](candles.html) using **Download raw file** and open the saved file in a browser. Or [download this branch as a ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip) and open `candles.html`. It works offline.

1. Switch between **Three that rule it out** and **Three that fit**. Only the furthest point changes.
2. Select **Four together**. Remove any one and the others can be matched. A different brightness adjustment works each time.
3. Choose **Sixteen that fit**. Add any point. [Why the endpoints decide all 4,194,303 selections](SUBSETS.md).

Even all 22 distances can be copied by a history in which the density only **increases** with redshift. The acoustic measurements can exclude that direction. The two kinds of measurement complement each other.

## How much survives the noise?

We limited false alarms to 5% against **both** directions and asked for an 80% chance of recognizing the chosen turn. That probability is called power. When the matter coefficient is allowed to range from 0.280 to 0.310, the best possible power is only **11.11–11.36%**. Even a separate, precise measurement of matter in one fixed-ruler model gets us to **77.88–78.31%**. The last small gap matters because the same rule must work against every rival.

![Guaranteed and maximum power in six assumed experiments. Both uncalibrated designs are below 33 percent. The calibrated designs straddle the 80 percent goal, with only exact knowledge of the matter coefficient clearing it.](power.png)

In that fixed-ruler example a further independent absolute distance at redshift 0.05 with 2.7% uncertainty would suffice. Allow a calibration step of up to 0.004 magnitude between nearby and more distant supernovae, and the same measurement can no longer guarantee 80% power across the allowed biases. [What accuracy would be enough?](FORECAST.md#what-a-low-redshift-anchor-must-do)

These are synthetic predictions at published redshifts, with reported errors used as a hypothetical noise model. **We did not fit the measured distances.** This example cannot say whether dark energy has actually crossed the boundary.

[How the brightness offset works](CANDLES.md) · [What can hide between the measurements](SYSTEMATICS.md) · [When shared noise changes the answer](CORRELATION.md) · [Test against all histories](SHAPE-TESTS.md) · [Joint power proof](JOINT-TEST.md)

## Can thirteen distances hide a turn in dark energy?

**First edition · 17 December 2026**

[Check the proof](MATCH.md) · [Sources and credits](REFERENCES.md)

Imagine measuring cosmic distances at several points in the Universe’s history with perfect precision. Could you tell whether the density of dark energy rose and then fell as you looked further back in time? We use **redshift** to mark those points. Higher redshifts look further into the past.

**Here is an example where the answer is no.** One density turns around at redshift ⅓. The other only decreases or stays flat. Both predict exactly the same thirteen distance ratios in an idealized experiment using the redshift choices of the [DESI DR2 acoustic analysis](https://arxiv.org/html/2503.14738v3).

![The two dark-energy densities take different paths. At the lowest measurement, the radial distance is 0.708 percent higher for the decreasing rival, the transverse distance is 0.352 percent lower, and the combined volume distance is unchanged. Both types of distance agree at all six higher redshifts.](distances.png)

## Try the two histories

Open [the calculator file](distances.html), choose **Download raw file** on GitHub and open the saved page in a browser. Or [download the cosmology branch (ZIP)](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip), unzip it and open `distances.html`. The calculator runs offline.

1. Start at redshift **0.295**. The two columns disagree on both distances, yet the highlighted volume ratio agrees.
2. Select **0.510**, then the higher redshifts. Both distances agree even where the densities differ substantially.

## How the match works

Gravity responds to the total density. Put a little more into matter, take the compensating amount out of dark energy, and the expansion rate can stay exactly the same. That exchange works over the part of the history containing all six radial measurements.

There is a second requirement. The transverse distance adds up the inverse expansion rate along the whole path, including the recent period below the first radial measurement. The two histories must accumulate exactly the same distance by that first point.

The low-redshift measurement supplies another constraint. It combines one radial distance and two factors of transverse distance into a single number. Solving for the early density in two intervals lets us match both that combination and the accumulated distance. [The construction](MATCH.md) explains why the match survives smoothing every join.

## Does the example ask too much of dark energy?

There are two questions here. Can the distances match exactly? If they differ a little, how often could an experiment detect the turn? That second probability is called **power**.

For an **exact** copy, the equation of state of the decreasing rival must become extreme. Even the least extreme solution has to reach about $w=-7.29$. But a much gentler alternative with $-1.55<w\leq-1$ still comes so close that a test with a 5% false-alarm limit can have **at most 6.57% power** at the noise level of the released covariance. [How rapid a change is required?](SLOPE.md)

The real measurement also averages information over redshift. In one [overlapping-window experiment](WINDOWS.md) the exact match disappears when the low-redshift row is included. The two histories remain so close that achieving 80% power would require shrinking all the errors by a factor between 218.58 and 218.8. That number belongs to the specified hypothetical windows.

## What additional information could help?

We set a goal of an 80% chance of detecting the turn if the turning model is true, with at most a 5% chance of falsely reporting a turn for any of the alternatives.

[One more perfect distance](ONE-MORE.md) cannot deliver 80% power for this example at the existing errors, even if we choose where to put it anywhere from redshift 0 to 2.33. Knowing the matter density exactly also falls short with those 13 ratios alone. The [second edition](FORECAST.md) adds an entire relative distance curve.

Two independent kinds of calibration can complement each other. In the fixed-ruler forecast, a 0.5% measurement of inverse expansion today and a separate matter constraint put the best possible power between **87.48% and 88.19%**. A second forecast allows the ruler to vary with two correlated density estimates. [What those numbers require](CALIBRATION.md) · [How the power bounds work](POWER.md)

## What this tells us about the sky

This is a **forecast of what a specified experiment can distinguish**. The target is an illustrative history chosen in advance. We used published redshift coordinates and uncertainties. We did not fit any measured distance, decide whether dark energy crosses $w=-1$ in our Universe, or show that the proposed calibrations are available. We assume a flat background, standard gravity and separately conserved components. The exact proof treats the published coordinates as point measurements. It does not model every step that turns galaxy clustering into those distances.

## Reproduce the forecast

For the latest result see [checking scatter](checks/README.md#checking-scatter). The [third](checks/README.md#checking-the-unbinned-forecast), [fourth](checks/README.md#checking-the-survey-comparison), [fifth](checks/README.md#checking-the-angle), [sixth](checks/README.md#checking-shared-errors) and seventh editions use the same four input files for full verification. From the root of the `cosmology` branch, run the two earlier examples offline with Python 3.10 or later.

```sh
python3 -BS checks/replay.py
python3 -BS checks/candle_forecast.py
```

The first command uses rounded paper errors for the original acoustic comparison. The second verifies the entire subset census on the rounded redshift grid. The [acoustic release check](checks/README.md#replay-with-the-release-covariance) needs two original files. The [full candle forecast](checks/README.md#the-candle-forecast) needs two more. The differences between the two acoustic noise models matter. [Measurement conventions](REFERENCES.md) · [Numerical bounds](ACCURACY.md) · [Research history and AI contributions](PROVENANCE.md)

[Back to the cosmic distances overview](#cosmic-distances) · [Switch to Gaia microlensing (`main`)](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)
