# Can thirteen distances hide a turn in dark energy?

**Cosmology · First edition · 17 December 2026**

[Explore the two histories](distances.html) · [Check the proof](MATCH.md) · [Reproduce the numbers](checks/README.md) · [Sources and credits](REFERENCES.md)

Imagine measuring the expansion of the Universe at several points in its history with perfect precision. Could you tell whether the density of dark energy rose and then fell as you looked further back in time?

**Here is an example where the answer is no.** One density turns around at redshift ⅓. The other only decreases or stays flat. Both predict exactly the same thirteen distance ratios in an idealized experiment using the redshift choices of the [DESI DR2 acoustic analysis](https://arxiv.org/html/2503.14738v3).

![The two dark-energy densities take different paths. At the lowest measurement, the radial distance is 0.708 percent higher for the decreasing rival, the transverse distance is 0.352 percent lower, and the combined volume distance is unchanged. Both types of distance agree at all six higher redshifts.](distances.png)

**Try it.** Open [the calculator file](distances.html), choose **Download raw file** on GitHub and open the saved page locally. Start at redshift 0.295. The two columns disagree on both distances, yet the highlighted volume ratio agrees. Select 0.510, then the higher redshifts. The measured pairs agree even where the densities differ substantially.

## How the match works

Gravity responds to the total density. Put a little more into matter, take the compensating amount out of dark energy, and the expansion rate can stay exactly the same. That exchange works over the part of the history containing all six radial measurements.

There is a second requirement. The transverse distance adds up the inverse expansion rate along the whole path, including the recent period below the first radial measurement. The two histories must accumulate exactly the same distance by that first point.

The low-redshift measurement supplies another constraint. It combines one radial distance and two factors of transverse distance into a single number. Solving for the early density in two intervals lets us match both that combination and the accumulated distance. [The construction](MATCH.md) explains why the match survives smoothing every join.

## Does the example ask too much of dark energy?

For an **exact** copy, the equation of state of the decreasing rival must become extreme. Even the least extreme solution has to reach about $w=-7.29$. But a much gentler alternative with $-1.55<w\leq-1$ still comes so close that a test with a 5% false-alarm limit can have **at most 6.57% power** at the noise level of the released covariance. [How rapid a change is required?](SLOPE.md)

The real measurement also averages information over redshift. In one [overlapping-window experiment](WINDOWS.md) the exact match disappears when the low-redshift row is included. The two histories remain so close that achieving 80% power would require shrinking all the errors by a factor between 218.58 and 218.8. That number belongs to the specified hypothetical windows.

## What additional information could help?

[One more perfect distance](ONE-MORE.md) cannot deliver 80% power for this example at the existing errors, even if we choose where to put it anywhere from redshift 0 to 2.33. Knowing the matter density exactly also falls short on its own.

Two independent kinds of calibration can complement each other. In the fixed-ruler forecast, a 0.5% measurement of inverse expansion today and a separate matter constraint put the best possible power between **87.48% and 88.19%**. A second forecast allows the ruler to vary with two correlated density estimates. [What those numbers require](CALIBRATION.md) · [How the power bounds work](POWER.md)

## What this tells us about the sky

This is a **forecast of what a specified experiment can distinguish**. The target is an illustrative history chosen in advance. We used published redshift coordinates and uncertainties. We did not fit any measured distance, decide whether dark energy crosses $w=-1$ in our Universe, or show that the proposed calibrations are available. We assume a flat background, standard gravity and separately conserved components. The exact proof treats the published coordinates as point measurements. It does not model every step that turns galaxy clustering into those distances.

Run the main example offline with Python 3.10 or later.

```sh
python3 -BS checks/replay.py
```

The default run uses the paper's rounded errors for noisy comparisons. The [full check](checks/README.md#replay-with-the-release-covariance) uses two original files from the public likelihood release. The differences between the two versions matter. [Measurement conventions](REFERENCES.md) · [Numerical bounds](ACCURACY.md) · [Research history and AI contributions](PROVENANCE.md)

This branch contains the cosmology notes. The [Gaia microlensing studies](https://github.com/chris-hadad/gaia-hidden-lenses/tree/main) have a separate history.
