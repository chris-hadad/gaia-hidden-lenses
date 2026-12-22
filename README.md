# Gaia microlensing

**Branch `main`** · [Cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · [Infrared](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/README.md) · [Wide stellar pairs](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/README.md)

[All 10 editions](#gaia-study-guide) · [Offline models](#try-the-gaia-models) · [Checks](checks/README.md) · [Moving objects](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/README.md)

**When can different explanations fit the same measurements?**

- **Gaia observations.** [Two models of one event](SENSITIVITY.md) fit closely with lenses weighing **5.23 and 8.00 times the Sun’s mass**. Both assume an unseen companion to the background star. Neither confirms one.
- **Cosmology forecast.** [Two histories of dark energy](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/MATCH.md) predict **exactly the same 13 distance ratios**. Only one density rises and then falls. This idealized test uses synthetic distances at DESI redshifts.

Use the links above or the branch menu above the [file list](https://github.com/chris-hadad/gaia-hidden-lenses/tree/main). Each branch has its own study guide.

## How many missed positions can a telescope correction rescue?

**Tenth edition · 22 December 2026 · Comparison stars and artificial deflections**

[The measurements](CALIBRATION.md) · [A bound over every colour](COVERAGE.md) · [Reproduce the example](checks/calibration/README.md) · [Try the calculator](calibration.html)

Gaia measures a star’s position with two telescopes. A small offset between them can resemble motion. We hid groups of visits, predicted their positions and asked whether fitting an extra telescope term helped.

![At an error scale of 1.10, 645 positions miss without the correction, and at least 563 miss with hindsight. A 95% interval can miss at most 326.](calibration.svg)

Even after seeing the answer, choosing either fit and **any colour for each visit** could cover at most **91.38%** of 6,529 held positions with a 10% allowance on formal errors. The telescope term preserved most of a planted signal on these records. The ordinary motion fit could absorb much more.

The 72 comparison stars occupy six previously examined fields. Some may have real orbital motion. These tests establish a limitation of two prediction rules on this sample. No new lens or survey-wide error rate is inferred.

---

## Can a second view tell two lens masses apart?

**Ninth edition · 21 December 2026 · Artificial systems**

[The comparison](TWO-VIEWS.md) · [What perfect light identifies](TWO-CURVES.md) · [Physical rivals](RIVALS.md) · [Check the numbers](checks/two_views/README.md)

A star brightens as a dark object passes in front of it. From Earth, two explanations can give exactly the same light. In one, the lens weighs twice as much. Would a telescope elsewhere see the difference?

![In a 171-day artificial event, both satellite windows catch the brightening. Fitting the source and background leaves the predicted light curves almost indistinguishable.](two-views.svg)

In this example, both satellites catch over **99.96%** of each predicted peak source magnification. The star’s orbital radial velocity agrees under both explanations. Once the source’s brightness and the background can change between fits, the best possible chance of identifying the heavier lens is only **25.6%** at a 1% false alarm rate.

In [a different experiment](JOINT-LIGHT.md), the two light curves together guarantee **at least 84.4%** power where neither alone can guarantee 80%. That comparison pays for many possible claims and missing observations. It needs very precise information about the shape of the event from Earth. We do not know whether a real event supplies it.

**Try it.** Download [Two views of one brightening](two-views.html) using **Download raw file** on GitHub. Open the file locally. Change the telescope, fix the light calibration, and watch how the distinction changes. The [research history](PROVENANCE.md) separates the new model tests from the earlier observations.

---

## Can a hidden orbit change how much a lens weighs?

**Eighth edition · 16 December 2026**

[The evidence](WEIGHTS.md) · [Reproduce the curves](checks/README.md#how-much-does-an-orbit-change-the-estimate) · [Revision history](PROVENANCE.md)

A gravitational lens bends the light of a star behind it. The star appears brighter and its image shifts. The star’s own orbital motion can imitate part of the signal used to weigh the lens. **Do enough orbits fit well enough to matter?**

We returned to the published event GaiaDR4-ULENS-0826. Its reported lens mass is 5.44 times the mass of the Sun. We asked how likely the mass is to lie more than 20% away from that value, first with a single background star and then allowing it a white-dwarf companion.

With one model for stellar distances, motions and light, our single-source calculation puts **24.4%** of the probability outside that range. Starting with a **10%** chance of the specified companion raises it to **25.2%**. A five-percentage-point increase would require a starting chance of about **52%** (47–57% using our two main numerical methods). Put every binary near a one-year period and the requirement falls to about **18%**.

![Two models of stellar populations give different changes in the probability outside the mass interval. Restricting the orbits to nearly a year has a larger effect in both.](weights.png)

The bars use the two methods chosen for the comparison. An [extra numerical probe](WEIGHTS.md#what-counts-as-numerically-resolved) gives a much wider range and leaves the crossing uncertain. At a 10% starting chance, even that wider check stays below a 1.63-point increase for the full physical model.

**Try it.** Open the [lens mass calculator](weights.html), choose **Download raw file** on GitHub and open the saved file in a browser. Move the prior probability, switch to broader assumptions, or ask about a lens below three solar masses. The vertical scale changes with the question.

The result depends on the assumed population and measurement errors. We do not know the actual chance of a companion for this selected source. The [comparison and uncertainty checks](WEIGHTS.md) give no reason to claim a companion, a new lens or a change in the published classification.

---

## Gaia study guide

**10** · [Can a telescope correction rescue missed positions?](#how-many-missed-positions-can-a-telescope-correction-rescue)

**9** · [What can another observer add?](#can-a-second-view-tell-two-lens-masses-apart)

**8** · [How much can the odds change?](#can-a-hidden-orbit-change-how-much-a-lens-weighs)

**7** · [Can two masses fit one event?](#can-an-orbit-hide-the-mass-of-a-gravitational-lens)

**6** · [What can six perfect visits miss?](#two-lens-masses-six-identical-positions)

**5** · [What can distort a lens forecast?](#what-can-a-predicted-gravitational-lens-tell-us)

**4** · [Can two stars imitate a lens?](#how-little-light-can-imitate-a-gravitational-lens)

**3** · [Why check Gaia’s early images?](#when-a-gaia-position-falls-outside-its-image)

**2** · [Can we separate blended stars?](#what-happened-on-the-original-images)

**1** · [Why did the stars appear to shift?](#how-a-search-for-gravitational-lensing-led-here)

[Research history](PROVENANCE.md) · [Methods](METHODS.md) · [Sources and credits](REFERENCES.md) · [AI contributions](AI-ASSISTANCE.md) · [Switch to cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

## Try the Gaia models

[Download the Gaia branch (ZIP)](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/main.zip), unzip it and open any of the HTML files in a browser. For just one model, follow its file link on GitHub, choose **Download raw file** and open the saved file locally. No installation is needed.

- [Missed positions](calibration.html) · Change the error scale and try every colour in a worked example.
- [Two views](two-views.html) · Compare the light from three locations.
- [Lens mass calculator](weights.html) · Change the assumed chance of a companion.
- [Annual orbits](annual.html) · Move the observer and watch the two predictions separate.
- [Six visits](masses.html) · Change one observing date.
- [Foreground light](passage.html) · Match a lens curve with a straight path.
- [Two moving stars](exchange.html) · Change the separation allowed between them.
- [Detector timing](clock.html) · Try to align the strips with one clock.
- [Gaia visits](explore.html) · Inspect the measured shifts for the original pair of events.
- [Variable stars](twins.html) · Copy the brightness and motion of a lens.

[Back to the Gaia overview](#gaia-microlensing)

---

## Can an orbit hide the mass of a gravitational lens?

**Seventh edition · 16 December 2026**

[The calculation](ANNUAL.md) · [What perfect scans identify](CONTINUOUS.md) · [The Gaia comparison](SENSITIVITY.md) · [Reproduce](checks/README.md#check-the-annual-orbit-example) · [Revision history](PROVENANCE.md)

As a dark object passes in front of a star, gravity changes both the star’s brightness and where its image appears. The observer’s annual motion helps weigh the dark object. What if the star itself moves around an unseen companion once a year?

**A lens of five solar masses and one of ten can give exactly the same brightness and image position at every instant** in an ideal annual observing model. The source is at a different distance in the two explanations. Its orbit can cancel the change in apparent motion, even including the time it takes light to travel across the orbits.

![The brightness and position curves agree for two different lens masses. One proposed source has a changing radial velocity.](annual.png)

**Try it.** Download [the offline model](annual.html) and open it locally. Compare either sky coordinate. Choose “Two rotated orbits” to make the radial velocities agree as well. Then move the observer one astronomical unit east. [Why the match works](ANNUAL.md)

### Does this matter on real observations?

Gaia’s orbit is more complicated. We returned to 93 brightnesses and 89 scan positions of a published event, **GaiaDR4-ULENS-0826**. In a separate finite-data comparison, two models with lens masses of 5.23 and 8.00 solar masses fit closely even at the **same source distance**. Turning the source binary’s orbit on the sky changes the apparent track while preserving its radial velocity.

The [sensitivity study](SENSITIVITY.md) gives the assumptions, tests and limits. The models were chosen to challenge the measurement. That comparison alone did not assign odds. The [eighth edition](WEIGHTS.md) adds a model-dependent estimate of what those odds would need to be. A companion has not been detected.

[Back to the Gaia study guide](#gaia-study-guide)

---

## Two lens masses, six identical positions

**Sixth edition · 16 December 2026**

[How the orbits work](MASSES.md) · [Six visits](SEASONS.md) · [Forecast tables](DR2.md) · [Reproduce](checks/README.md#six-visits-and-two-possible-masses) · [Revision history](PROVENANCE.md)

When a star passes in front of a more distant star, its gravity shifts the image of the background star. The size of that shift can help weigh the foreground star. What happens if the background star is moving around an unseen companion?

**A lens of 0.80 solar masses and a lens of 0.40 solar masses can give exactly the same six relative positions**, even with known distances and perfect measurements. Each model gives the background star a different possible orbit. Both source orbits have apparent radii below 0.19 milliarcseconds.

![Two possible lens masses give the same east and north offsets at all six times. The trajectories differ between visits.](masses.png)

**Try it.** Download [the interactive model](masses.html) and open it locally. Select “One common path” to see the effect of the mass alone. Then allow different orbits again and move the third visit by 60 days. These two predicted positions now differ by 0.093 milliarcseconds.

The [construction and proof](MASSES.md) explain why the six matches are exact, how the ambiguity generalizes, and when the required orbit is too large. These are calculated examples. We report no new detection or mass measurement.

### What if the forecast moves to another season?

In two model encounters, a revision moves the predicted closest date by about ten months. In one, the original six visits retain almost exactly the same evidence. In the other, two visits become unusable because the stars are too close to separate.

We also compared schedules based on an earlier Gaia forecast with a later revision. On 998 selected pairs, protecting against motion errors gained less than one percentage point in mean model power. Protecting against the loss of the **most important visit** mattered much more in that particular test. [Methods, counterexamples and limits of reproduction](SEASONS.md)

The [earlier forecast table](DR2.md) gives another check anyone can repeat. One treatment of missing or negative parallax recovers all 3,914 tabulated Einstein radii. A different treatment better reproduces 1,726 of the 1,763 affected Earth separations.

[Back to the Gaia study guide](#gaia-study-guide)

---

## What can a predicted gravitational lens tell us?

**Fifth edition · 16 December 2026**

When a foreground star moves close to a more distant one on the sky, its gravity shifts the apparent position of the background star. If we can predict when the stars will pass, what could stop us from seeing the shift?

### The distance estimate matters twice

We checked **4,842 forecasts** in a [published catalogue](https://dc.g-vo.org/__system__/dc_tables/show/tableinfo/plc3.data) based on early Gaia measurements. Parallax, the apparent motion caused by our changing viewpoint, helps predict both how close the stars will appear and how strongly gravity will bend the light.

When the background parallax is negative or missing, two different rules for handling it reproduce different columns of the table. Applying the rule that better reproduces the encounter geometry to both calculations lowers the nominal shift by more than 10% in **263 forecasts**. For 128, this reduction holds at every common positive separation. [What changed and what the numbers mean](FORECASTS.md)

Only **75** of the forecasts place closest approach in Gaia DR4’s observing interval. Just two of those 75 show a reduction over 10%. The comparison cannot tell us which stars were measured successfully. We report no new lens detection.

### A little foreground light can erase the difference

Even if the encounter is predictable, light from the foreground star can draw the measured position inward. The straight path we would expect without lensing also has to be estimated.

In a [model example](PASSAGE.md), a foreground contribution of about **180 parts per million** to the measured background image can make a lens curve and another straight path produce identical measurements throughout a whole interval. This works even when the contamination can only stay constant or decrease as the stars move apart.

![The recorded position can be the same for a gravitationally deflected image and a different straight path. The best possible separation between the two explanations falls to zero as more foreground light is allowed.](passage.png)

**Try it.** Download [the interactive example](passage.html), open it locally and choose “Show an exact copy”. Watch the measured paths coincide while the two light contributions follow different curves. Then choose “No leakage” to see where to put a third observation. We prove why three times are enough for the best fixed schedule under the stated assumptions. The light fractions are mathematical limits. We have not measured them in Gaia.

[Read the proof](PASSAGE.md) · [Run the checks](checks/README.md#repeat-the-forecast-comparison) · [How the investigation developed](PROVENANCE.md)

[Back to the Gaia study guide](#gaia-study-guide)

---

## How little light can imitate a gravitational lens?

**Fourth edition · 15 December 2026**

[Track and proof](TRACK.md) · [Gaia colour test](COLOUR.md) · [Detector study](EARLY.md)

Imagine a star getting brighter while its position traces the curve predicted by gravitational lensing. Now replace it with two unresolved stars moving in straight lines. **If the stars change brightness together in just the right way, their total light and its centre can match the lens at every instant.**

We found the smallest change in their shares of the light that can do this. In the example below, one star supplies **41.1%** of the light before the peak, exactly half at the peak and **58.9%** at the corresponding time afterward. No pair with the same separation limit can copy this entire two-dimensional track with a smaller swing.

![Two stars move in straight lines while their centre of light traces the lens curve. The smaller of two required half-ranges is 8.89 percentage points.](exchange.png)

[Try both pairs](exchange.html) by downloading the file and opening it locally. Move time through the event or change the separation limit. The example assumes a point lens, a straight encounter and both sky coordinates. Gaia’s individual scans give only one coordinate. The copies still work when projected onto those scans, which may admit other explanations too. [Construction, proof and the effect of annual parallax](TRACK.md)

### Can colour break the tie?

If one star is bluer, the colour should change as it supplies more of the light. We derived [how much change is necessary](TRACK.md#how-colour-could-tell-the-difference) if two stars have fixed colours and the instruments collect similar mixtures. We also found a four-star example in which every star has a different colour and the total colour stays exactly constant.

**What happens on real observations?** We returned to GaiaDR4-ULENS-0834 and GaiaDR4-ULENS-0996, two published cases with known difficulties. For each star the assumption of two fixed spectra, observed simultaneously through a common aperture, fails a generous test on the complete visits.

In each case **one particular visit** was enough to change that answer. On #0834 the blue and red rates in that visit were each more than five times their medians. The broad-band rate was within 10% of its median. Gaia had flagged both colour measurements and sampled them later than the broad-band light. [See the test, losses and limits](COLOUR.md).

The mathematical example does not tell us how often two stars vary in this way. The observations leave the cause of the discrepancies open. We report no new lens detection.

[Back to the Gaia study guide](#gaia-study-guide)

---

## When a Gaia position falls outside its image

**Third edition · 15 December 2026**

**A detector test on 13 comparison stars, and the two published microlensing candidates that led to it**

Gaia DR4 reports the position of a star along the scan and the sky coordinates of the samples in its image. In the early observations we studied, putting those numbers together often placed the star beyond one end of a strip on detector AF2 and beyond the **opposite end** on AF8.

We first noticed this on two known difficult stars. We then predicted the detector order, direction and approximate size on other stars selected without inspecting their images, fitted positions or blending warnings.

**The prediction held in all six main fields.** In the position-based draw, all 146 usable visits in the original interval showed the large discrepancy. All 453 usable later visits were stable. A separate isolated-star comparison had enough observations in only three of the four fields required for the broader claim.

![All usable comparisons before decontamination show opposite-end discrepancies. The later measurements are stable. The bars show unavailable pairs as a separate share.](periods.png)

The chart includes every admitted comparison star across both parts of the study. **All 1,095 comparable early visits** showed the signed discrepancy, including 131 after the special pole scanning ended. All 1,123 comparable later visits met the stability rule. In another 198 visits we could not make the comparison. These are repeated measurements of 13 stars in eight patches. We do not know how widespread the effect is.

The disagreement is visible in the effective spacing of the detectors in the image data. It survives a test that allows the clock offset and rate to change on every visit. Gaia [already omitted this early period](https://arxiv.org/html/2612.03167v1#S2) from its main astrometric solution. We cannot identify the processing step responsible.

**For precision work**, check the nominal strip indices before combining the two early products. The [measurement guide](EARLY.md) gives an image-only warning test and explains why a successful prediction is still too imprecise for a correction.

[Try to align the strips with one clock](clock.html) · [Explore the original measurements](explore.html) · [Compare a lens with two variable stars](twins.html). Download any HTML file and open it locally. All three work offline.

[Back to the Gaia study guide](#gaia-study-guide)

---

## How a search for gravitational lensing led here

**First edition · 15 December 2026**

GaiaDR4-ULENS-0834 and GaiaDR4-ULENS-0996 both appeared to brighten early in the mission. The catalogue team already warned that the astrometry was unreliable and that light from Gaia’s other telescope could be involved. [Catalogue §4.5](https://arxiv.org/html/2612.04044v1#S4.SS5) · [ESA validation](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_ml/ssec_cu7var_ml_qa.html)

Each target also has a nearly equally bright neighbour in **the same patch of sky**. Gaia measures positions most accurately along its direction of scan. As that direction changes, two stars can be well apart in one measurement and almost superimposed in the next. If their light merges, the measured position should move toward the neighbour. The sign should reverse when the neighbour projects to the other side.

We used the catalogue positions, motions and brightnesses to predict that shift. We then looked long after the reported peaks, when the scan direction brought the two stars close together again.

### What repeated

**The predicted direction agreed in all 11 later close visits**, spanning nine scan groups. Offsets are measured along the scan in milliarcseconds (mas), relative to a stellar motion fit using well-separated visits. The simple prediction uses the flux-weighted position of the two stars, with no scale fitted to the close visits.

| Published event | Pair separation on the sky | Later close visits | Median absolute error of the pair prediction | Median error with zero shift |
|---|---:|---:|---:|---:|
| [#0834](data/visits.csv) | 612 mas | 5 in 4 groups | 0.83 mas | 28.94 mas |
| [#0996](data/visits.csv) | 397 mas | 6 in 5 groups | 0.55 mas | 27.47 mas |

![Eleven late scans. Predicted and measured positions agree in sign in each row. All 11 narrow-window charge ratios exceed 1.25. None of the wider Sky Mapper ratios does.](alignment.png)

The **image samples** help interpret the shifts. The central charge in the narrow astrometric windows rose by more than 25% in all 11 visits. None of the wider Sky Mapper sums rose that much, and two fell by more than 25%. The wider aperture can include both stars even when the narrow measurement separates them. The narrow sums and positions use overlapping detector samples. These ratios are uncalibrated, and profile shape alone does not distinguish a pair from a broader single image. [See every row](data/visits.csv).

**The original two-event light test failed.** The four available later close G-band measurements for #0834 all brightened, against zero of 67 separated visits. One other close visit for #0834 and all six for #0996 had no matching G measurement for the target. We recorded this failure, then checked the seven position predictions without requiring G. Images cannot fill in a missing calibrated light curve. [Order of the tests](PROVENANCE.md)

**The simple model overpredicts the light.** Full overlap predicts 1.832 times the separated brightness for #0834. All four measured ratios were lower, from 1.438 to 1.782 with a median of 1.657. The prediction of 1.895 for #0996 cannot be tested on the later close visits.

### What the check changes

The geometry explains the direction and approximate size of repeated shifts in these two examples. All 11 later close visits carry Gaia’s same-peak blend flag. None of their along-scan detector measurements was used in Gaia’s global astrometric solution. A check for disagreement between detectors missed all 11 because a whole visit can move coherently.

We also searched the [onboard detection records](data/near.csv) for nearby detections through the other telescope. One of 50 early close visits and none of the 11 later ones met our wider proximity rule. A missing detection cannot rule out stray light, a fainter source or an earlier loss. Both effects can coexist.

**The simple model has a limited range.** At intermediate separations some visits depart dramatically from a single-star trajectory, including one by 122 mas. The pair formula does not describe all of them. The two stars in a pair need not be gravitationally bound. This check cannot exclude an additional lensing event, establish a new lens, measure a lens mass or give a contamination rate for the catalogue.

[Next, inspect the original images](#what-happened-on-the-original-images) · [Back to the Gaia study guide](#gaia-study-guide)

---

## What happened on the original images?

**Second edition · 15 December 2026**

This follow-up returns to the [two stars in the first edition](#how-a-search-for-gravitational-lensing-led-here), GaiaDR4-ULENS-0834 and GaiaDR4-ULENS-0996.

Both pairs also appear in Gaia’s joint astrometric solutions. After the first analysis, we used the fixed pair vectors from that table, reversing the direction for #0996. All 11 signs still agree. Median errors fall to 0.535 and 0.464 mas. These solutions share mission observations. [Exact comparison](WINDOWS.md#the-later-visits-and-a-different-pair-solution)

**252 of 393 early detector comparisons fall outside the strip, versus zero of 1,123 later comparisons.** A detector here is one part of a visit. The 50 early visits belong to just two scan groups. The early dates fall in a period already excluded from Gaia’s main astrometric solution. We have not established a cause or a catalogue-wide rate.

![For both objects the inferred detector positions run from one side of the nominal window to the other at early times. Later measurements are near the middle.](windows.png)

The [coordinate check](WINDOWS.md) explains the three numbers needed to test a strip. An internal timing comparison shows the same change between periods. We left the early scans out of the next position experiment.

### Can we recover one star’s motion?

On the later close visits we replaced the estimated light of one star with two gravitationally deflected images. We also inserted the same brightening at the original position. **The fit responded to the change, yet a brightening alone left substantial apparent motion.** The median absolute estimates in that control were 1.230 and 0.253 mas. Only one of the eleven estimates was within 0.2 mas of zero. This experiment keeps the original noise and window selection. It cannot tell us the true motion in the recorded visits. [Method and all fits](COMPONENT.md)

There is another ambiguity even with perfectly measured total light. Two stars moving on straight lines can reproduce the complete brightness and centre-of-light track of a point lens if their brightnesses vary together in a specific way. [Try it](twins.html) or [inspect the construction and its limits](AMBIGUITY.md).

[Back to the Gaia study guide](#gaia-study-guide)

---

## Challenge the result

From the root of the Gaia branch (`main`), [check the new satellite examples](checks/two_views/README.md) with Python 3.10 or newer. For the earlier Gaia measurements and orbital estimates, the [original audit](checks/README.md) and [probability curves](checks/README.md#how-much-does-an-orbit-change-the-estimate) have separate commands.

```sh
python3 -BS checks/two_views/viewcheck.py
```

The [full reproduction](checks/README.md) starts with ESA’s public files and recomputes the measurements. A useful challenge would measure the two sources’ brightnesses separately at the times of the predicted exchange. For the detector study, test other window classes or an independent calibration of the image origins, with the same time periods and all incomplete visits reported. The [component test](COMPONENT.md) also needs an independently measured profile before a small displacement can be trusted.

Chris Hadad directed the project. OpenAI Codex developed the analysis, software and text and performed internal checks. No external review or priority claim. [AI assistance](AI-ASSISTANCE.md) · [Evidence and limitations](PROVENANCE.md) · [ESA/Gaia/DPAC credits](REFERENCES.md)

[Back to the Gaia overview](#gaia-microlensing) · [Browse all nine editions](#gaia-study-guide) · [Switch to cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)
