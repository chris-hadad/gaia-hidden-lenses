# Can a second view tell two lens masses apart?

[Gaia guide](README.md) · [Try the calculator](two-views.html) · [Reproduce](checks/two_views/README.md) · [Sources](REFERENCES.md#two-view-photometry)

**A second light curve can change the answer. Even two satellites catching the peak can leave the mass ambiguous.** The useful question is what each telescope should see after allowing for its own background light, the star’s colour and the part of the event it missed.

This is a synthetic experiment motivated by the 2016 K2 and Spitzer campaigns. We used published descriptions of the instruments and survey designs. We did not fit a star, inspect any new sky measurements or revise a classification.

## The same event on Earth

A dark object crossing in front of a star bends its light. The star looks brighter. The centre of the two unresolved images moves. A star orbiting an unseen companion can move in just the right way to imitate some of the annual signal from the observer’s own orbit.

Take a lens of **1.965 solar masses** with a star behind it at 8 kiloparsecs. Move the star closer, to 4.878 kiloparsecs, change its orbit and double the lens mass to **3.929 solar masses**. Its angle from the lens, its brightness and the location of its image can agree throughout the event from Earth. The [earlier annual example](ANNUAL.md) explains how. The artificial lenses here have the same angular Einstein radius, 1.6 milliarcseconds. Their dimensionless parallaxes are 0.10 and 0.05.

A satellite elsewhere sees a different alignment. With the source and background light known, magnification tells it how far the star appears from the lens, in units of that radius. A single brightness does not tell it **which way**. Two positions on opposite sides can give the same brightness. When the baseline between the observers changes direction, the second light curve can reveal more.

## What happens when we see both peaks?

![Predicted magnifications separate at K2 and Spitzer in a synthetic 171-day event. Allowing different source brightness, background and drift brings the predictions almost together in both windows.](two-views.svg)

At both satellites the **source alone** brightens more than fivefold under either explanation. Retained visits catch over **99.96% of each peak source magnification**. Both instruments have measurements before and after maximum, yet on one side of a Spitzer-like peak the magnification changes by barely 1.1%. Another reading at maximum cannot by itself establish the missing baseline.

The bottom row shows **total flux** with a six-unit baseline before corrections. Allow each instrument its own source brightness and additive corrections and the predictions nearly coincide. Include the ground light, both satellite curves, the brightness at a near-Earth spacecraft and its one-dimensional positions. Even a test given the two exact explanations can choose the heavier lens with probability at most **25.6%** when it is true, if it may falsely choose it only 1% of the time under the lighter one. This ability to recognize the alternative is called *power*.

The two sources also have **identical orbital radial velocities**. One orbit is a rotation of the other about our line of sight. Doppler shifts alone cannot distinguish them. Independent colours, an angular measurement at the other site, or a direct source distance could change that conclusion.

**Try the experiment.** Download [the calculator](two-views.html) using GitHub’s **Download raw file** button and open it in a browser. Select **Both peaks** and change the light calibration from **Fit source and background** to **Fix both exactly**. Compare the lighter and heavier lens in each band. The lower plot magnifies the difference. The four-instrument power includes all the recorded measurements even when only one band is displayed.

## When two lines of sight help each other

A different experiment starts with a specified shape of the apparent trajectory on Earth. Here the two parallaxes can each vary by .0005 around their central values. The lighter-lens explanation can approach from any direction on the sky. We ask about the heavier lens near one particular direction, allowing a continuous range of 7.5 degrees and either side of the lens. Each telescope can refit its own light and drift. Either the whole requested packet arrives, with probability 90%, or we get a failure flag. For each possible decision allow 1% divided by 3,000 for a false claim.

| Additional measurement given the shape information | What the calculation establishes |
|---|---:|
| K2-like light alone | At most **79.4%** guaranteed power |
| Spitzer-like light alone | At most **12.3%** guaranteed power |
| Both light curves together | At least **84.4%** guaranteed power |

The two individual ceilings come from **different** rivals. A motion that fools one instrument need not fool the other. The lower bound uses a single rule that protects against *all* directions of the lighter lens. The [full comparison](JOINT-LIGHT.md) gives the error model, proof, extra numerical margin and the measured sensitivity to missing records.

The assumption about shape matters. Apart from the allowed rotations, the predicted path must be right to within 0.0005 Einstein radii throughout the observing windows. That is **0.8 microarcseconds** here. An ordinary ground light curve does not supply that guarantee. Giving a test the original measurements instead of this prior description is a different problem. [Refitting a broader orbit and blend](RIVALS.md#what-the-original-fit-would-have-to-exclude) produces a pair with power at most **22.6%** at the same search threshold, even with every scheduled return after the fixed masks.

## Why ideal observations can mislead

We can prove that exact, continuous light from two moving observers determines parallax in a point-lens model when their projected baseline spans the sky plane. No second image position is needed. The proof extracts information from arbitrarily faint parts of a mathematically continued curve. A finite observing campaign cannot do that. [The proof and a counterexample](TWO-CURVES.md) spell out the assumptions.

In a second example the source is magnified nearly eightyfold at K2. The total flux rises much less. The fitted pair gives only **1.122%** power at best at a 1% false alarm rate. K2 sees essentially the whole peak but Spitzer starts late. A genuinely registered second image would provide the direction that the light lacks. [The price of that measurement](RIVALS.md#what-would-separate-the-pair) depends sharply on whether the reference frame is already known.

## Can the historical campaigns settle this?

K2 took short, closely spaced exposures in a crowded optical field. Spitzer observed selected targets in the infrared, often for only a few weeks. Their 2016 campaigns overlapped for about two weeks. The [published three-observer study](https://arxiv.org/pdf/1709.09959#page=7) reports roughly 30 two-satellite events and an actual success resolving a parallax amplitude. The [Spitzer study of long events](https://arxiv.org/abs/2407.13740) selected nine promising cases using duration, estimated parallax and Gaia coverage. Neither number counts independent, previously unexamined long events that satisfy this experiment.

We do not know whether any such example is available with the required calibration and information about prior targeting. No astronomical frequency follows from an intentionally difficult binary or a favorable viewing direction. A second light curve can test a prediction about parallax. Independently confirming the **angular deflection** still calls for an angular measurement.

[Physical rivals](RIVALS.md) · [Reproduction guide](checks/two_views/README.md) · [History](PROVENANCE.md) · [AI contributions](AI-ASSISTANCE.md) · [Back to Gaia](README.md)
