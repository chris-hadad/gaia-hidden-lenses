# Can two stars hide a third?

**Infrared · First edition · 20 December 2026**

[Return to the current infrared guide](README.md)

[Gaia observations](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md) · [Cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · [Offline calculator](blend.html) · [Reproduce the results](checks/README.md)

Imagine looking for a very cold brown dwarf in the crowded Milky Way. It moves so slowly that you can't pick it out by watching it cross the sky. Its spectrum looks distinctive. **Can you tell which star the light came from?**

Put a faint source halfway between two bright stars. Give the observer the exact positions, the neighbors' spectra, the background and the shape of a point of light in the camera. Leave one uncertainty. At each wavelength, the camera's sensitivity, or *gain*, may be off by as much as **0.5%**. The same error repeats on every pass.

In one synthetic example, each neighbor lies **one arcsecond** from the middle source and shines 50 times as brightly as its peak. Even with all four passes, the best test that keeps the false-alarm probability at or below 5% can guarantee only **about 56.6%** probability of detecting that source at a prespecified position. A single repeat gives **22.8%**. Move the neighbors out to two arcseconds and the repeat alone reaches **98.2%**.

![Best guaranteed detection probability for a synthetic Y-like source, at 5% false alarm for one location. At half an arcsecond on either side it is 7.6% for one repeat and 11.3% for all four passes. At one arcsecond it is 22.8% and 56.6%. At two arcseconds it is 98.2% and over 99.9%.](power.svg)

These are **limits of a specified measurement model**. The camera borrows its sampling scale and wavelength bands from SPHEREx. The stars, gain errors, noise and observing patterns are artificial. No sky images, catalogue entries or measured spectra were used. The calculation cannot estimate how often this configuration occurs, identify a brown dwarf or establish a limit on how many remain undiscovered.

## Try changing the evidence

On GitHub, open [the calculator](blend.html), choose **Download raw file** and open the saved file in a browser. Or [download the branch ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/infrared.zip) and open `blend.html`. Everything works offline.

* **Start with detection.** Try the T-like spectrum. Its stronger short-wave peaks help. Switch from one specified location to the wide search. The same 5% budget now covers many chances to be fooled.
* **Choose calibration mismatch and wide search.** A calibration star 20 times as bright as the middle peak can rescue this particular test. Allow its response to differ from the local one by 0.03% and power is about **83.8%**. At 0.04% it drops to **78.3%**. More light helps only if we know what that star can tell us about this patch.
* **Switch to light profiles.** This is a different experiment. Allow a little uncertainty in how the camera blurs a point. Under explicit conditions, the two skies can now give **exactly the same image**. The lower curve shows the difference. Turn the extra blur off to see what survives.

## What makes the limit credible?

A close imitation alone sets an upper bound. We also built a test that works against every gain function in the stated range. The two answers differ by less than **0.00036 noise units** in all 28 numerical comparisons. A separate program checks both sides directly from the pixel model. No optimizer or survey download is needed for that check.

1. [The experiment](EXPERIMENT.md) defines the spectra, camera, noise, repetitions, sky coverage and trial count.
2. [The calibration limit](CALIBRATION.md) explains how to test a whole family of gain curves and how much an independent reference could buy.
3. [The exact optical match](OPTICS.md) gives a construction and sharp conditions for continuous profiles. It also shows why reversing the detector can leave an ambiguity intact.
4. [Sources, limits and contributions](SOURCES.md) distinguish the astronomical motivation from the experiment. [Checks](checks/README.md) include the numerical witnesses, an independent Python calculation and the figure.

**What would change the decision?** A measured bound on how well a reference transfers to a crowded location, plus independent higher-resolution evidence over enough sky. The example puts a price on those measurements. It provides no assurance that a survey can meet it.

This branch is `infrared`. The [Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/tree/main) and [cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/tree/cosmology) branches study different ways that two explanations can agree with the available measurements.
