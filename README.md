# Cosmic distances

**Branch `cosmology`** · **[Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)**

[Calculator](#try-the-two-histories) · [What helps](#what-additional-information-could-help) · [Limits](#what-this-tells-us-about-the-sky) · [Checks](checks/README.md)

**When can different explanations fit the same measurements?**

- **Cosmology forecast.** [Two histories of dark energy](MATCH.md) predict **exactly the same 13 distance ratios**. Only one density rises and then falls. This idealized test uses synthetic distances at DESI redshifts.
- **Gaia observations.** [Two models of one event](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/SENSITIVITY.md) fit closely with lenses weighing **5.23 and 8.00 times the Sun’s mass**. Both assume an unseen companion to the background star. Neither confirms one.

On GitHub, open the branch menu above the [file list](https://github.com/chris-hadad/gaia-hidden-lenses/tree/cosmology). Choose `main` for Gaia or `cosmology` for distances.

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

[One more perfect distance](ONE-MORE.md) cannot deliver 80% power for this example at the existing errors, even if we choose where to put it anywhere from redshift 0 to 2.33. Knowing the matter density exactly also falls short on its own.

Two independent kinds of calibration can complement each other. In the fixed-ruler forecast, a 0.5% measurement of inverse expansion today and a separate matter constraint put the best possible power between **87.48% and 88.19%**. A second forecast allows the ruler to vary with two correlated density estimates. [What those numbers require](CALIBRATION.md) · [How the power bounds work](POWER.md)

## What this tells us about the sky

This is a **forecast of what a specified experiment can distinguish**. The target is an illustrative history chosen in advance. We used published redshift coordinates and uncertainties. We did not fit any measured distance, decide whether dark energy crosses $w=-1$ in our Universe, or show that the proposed calibrations are available. We assume a flat background, standard gravity and separately conserved components. The exact proof treats the published coordinates as point measurements. It does not model every step that turns galaxy clustering into those distances.

## Reproduce the forecast

From the root of the `cosmology` branch, run the example offline with Python 3.10 or later.

```sh
python3 -BS checks/replay.py
```

The default run uses the paper's rounded errors for noisy comparisons. The [full check](checks/README.md#replay-with-the-release-covariance) uses two original files from the public likelihood release. The differences between the two versions matter. [Measurement conventions](REFERENCES.md) · [Numerical bounds](ACCURACY.md) · [Research history and AI contributions](PROVENANCE.md)

[Back to the cosmic distances overview](#cosmic-distances) · [Switch to Gaia microlensing (`main`)](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)
