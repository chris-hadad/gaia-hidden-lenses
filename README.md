# Can rotation fake a flash?

[Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md) · [Cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · **Infrared** · [Wide pairs](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/README.md) · [Moving objects](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/README.md)

**Infrared · Second edition · 20 December 2026**

Both experiments use artificial light. Choose a question or [find the evidence and citation guide](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/RESEARCH.md).

* **Changing light.** [Can a rotating surface look like a flare?](FLASH.md) [Try the clock](#try-moving-the-clock) · [Pulse checks](checks/README.md#pulse-evidence)
* **Blended images.** [Can two stars hide a third?](BLEND.md) [Explore the image](#earlier-experiment) · [Image checks](checks/README.md#earlier-image-comparison)

## A flash in two colours

Imagine that a cold brown dwarf brightens by 4% for a few minutes. Did something release energy, did a bright region rotate into view, or did the camera change?

**The speed of the change can rule out some explanations. Two colors cannot settle the cause.** We built an artificial experiment that lets the surface have as many bright or dark regions as it likes. In one set of conditions the best test can guarantee about **92.44%** detection against rigid rotation. Allow modest changes in the weather and a small error in the detector response and that guarantee falls to **44.48–47.84%**.

Those numbers are for a particular pulse, timing, brightness range, noise model and false-alarm allowance. They are mathematically bounded probabilities in a model. We used no brown dwarf observations for this calculation. We have no measurement of the frequency of flares or of these competing effects.

## Try moving the clock

Here is a second problem. Both signals below have the same peak and the same total extra light. One rises and fades smoothly. The other could be a sudden change in camera response, followed by a return to normal.

![The smooth pulse and rectangular plateau are nearly indistinguishable when the central exposure contains the peak. The largest sampled gap rises from 0.143 to 0.687 percentage points after shifting the clock by 32 seconds.](pulse.svg)

[Download the infrared ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/infrared.zip), unzip it and open **[pulse.html](pulse.html)** in a browser. No service or installation is needed. Shorten the exposures without moving the clock. Then try a shift of half a step. The second panel lets you change the competing explanations and the number of opportunities for a false alarm.

**There is a catch.** The clock shift separates those two fixed curves. If the plateau can change its height and duration, a 3.313% plateau lasting about 160.4 seconds matches every shifted reading exactly at the unrounded settings. Choose **Match at +32 s** to see it. [Why this works](FLASH.md#two-ways-a-plateau-can-disappear).

## What holds up?

* **Brightness matters.** A bright patch grazing the visible edge of a tilted sphere can briefly appear and disappear. Assume isotropic emission, a known physical brightness floor and zero excess in both adjoining exposures. Halving the sampling interval at fixed duty cycle then reduces the largest possible rotational flash by a factor approaching **32** as the interval gets short. [How the geometry works](GRAZING.md).
* **The search matters.** With the pulse time and shape specified in advance, the model with weather and detector uncertainty still gives more than 99.99% detection at 5% false alarm. The much lower 44.48–47.84% range above uses one slot's share of that allowance across 3,225,600 opportunities. [What the two numbers mean](FLASH.md).
* **The alternative matters.** An evolving mixture of cooler and warmer regions can match the two entire light curves exactly if allowed to change fast enough. Even perfect measurements in the same two bands would then leave the ambiguity. A separate measurement would need a prediction that the competing mechanism cannot share.

[A proof for all viewing angles](LIMB.md) explains the lower bounds. Explicit pairs of physical model surfaces give the upper bounds. [A standalone checker](checks/README.md) verifies both without rerunning an optimizer. [Sources and contributions](SOURCES.md) give the observational motivation, credits and limits.

## Earlier experiment

[Can two stars hide a third?](BLEND.md) The first edition asked how a small calibration uncertainty can hide a cold source between two brighter neighbors. Open [blend.html](blend.html) from the same ZIP to change the scene. Read [the optical construction](OPTICS.md) and [calibration proof](CALIBRATION.md), or [check both studies](checks/README.md#run-both-studies).
