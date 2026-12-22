# How many missed positions can a telescope correction rescue?

[Gaia guide](README.md) · [Proof and assumptions](COVERAGE.md) · [Check the numbers](checks/calibration/README.md) · [Interactive example](calibration.html)

**Even with hindsight, 563 of 6,529 positions fall outside the prediction interval.** To cover 95% of these visits, we could miss at most 326. We let the analyst see the answer, choose whether to correct each visit and try every allowed colour of the star. We also allowed prediction errors up to 10% larger than the formal ones.

![No correction leaves 645 visits outside the interval. The best after-the-fact choice still leaves 563, or 237 beyond the limit.](calibration.svg)

This is about a particular set of stars and a particular pair of fits. Some stars may really be moving in ways the fits cannot predict. We found no basis for applying this correction as a general repair in a gravitational lens search.

## Why a missed position matters

A gravitational lens can move a star’s apparent position by less than a milliarcsecond (mas). Gaia measures one direction very precisely. During a single passage, several detectors measure almost the same displacement. A bad detector can stand out. An error common to them all may leave them in excellent agreement.

[El-Badry and colleagues](https://arxiv.org/abs/2612.30798) identified colour-dependent offsets between Gaia’s two telescopes. In their OpenOrbit study of binaries they use a time-varying pattern with a signed amplitude fitted separately for each star. They also adjust the quoted errors by a factor that depends on brightness and colour. An error multiplier alone can make misses rarer with no change in predicted position.

We asked what each step buys on previously examined comparison stars. We could use the published pattern. We did not have reliable catalogue colours for this calculation or a verified copy of the full error map. The multipliers here are scenarios. The [hindsight test](COVERAGE.md) works even without knowing the colours.

## A prediction the fit did not see

We began with 84 comparison stars, twelve near each of seven previously studied lines of sight. We chose them for brightness, separation and local crowding before inspecting the individual measurements. Real companions, moving light and measurement errors are all possible. These stars are a development sample.

We kept earlier overlap and timing exclusions. In one field the comparison stars alone could account for only 14 of 18 previously excluded visits. We left out the entire field. Removing 202 collisions or close times and 778 early records in the other six fields left 7,359 visits on 72 stars. The detector cuts rejected 830 more, including 773 without three measurements used by the mission’s main astrometric solution. [Details and timing of the decisions](PROVENANCE.md#tenth-edition-22-december-2026-utc)

For each star we hid a group of closely spaced visits and fit the rest. We predicted a position along the scan, allowing for a constant sky position, steady motion and annual parallax. The interval includes the uncertainty of this fitted motion. We repeated the procedure for every group, keeping linked visits together across both telescopes.

All four fits use the same 6,529 held visits. The middle column gives the mean absolute miss in microarcseconds (µas), thousandths of a milliarcsecond. The last counts visits inside the nominal 95% interval.

| Fit | Miss (µas) | Inside |
|---|---:|---:|
| Cuts alone | 452.808 | 5,706 |
| Errors × 1.05 | 452.808 | 5,796 |
| Add offset | 452.183 | 5,793 |
| Shuffle dates | 452.206 | 5,796 |

Widening the errors by 5% reduced the number of misses beyond five prediction errors from 142 to 130. Also selecting and fitting the telescope pattern left 127. Scrambling the dates of the pattern instead left 126. The last three fits use the same error multiplier.

The telescope term switched on for just **two stars in one field**, affecting 173 predictions. Removing that field erased the whole gain. Among 6,187 visits with no warning from the [original detector-scatter test](COVERAGE.md#from-detectors-to-a-hidden-position), large errors rose from 50 to 55 at fixed uncertainty, or 54 if we allowed the fit to change its uncertainty. Twelve visits had no valid warning classification. They are outside this comparison.

The timing check matters. In a follow-up, 42 of 256 further scrambles within telescopes equalled or beat the actual timing on mean absolute error. Those dates are correlated. The count is a comparison, not a probability of chance coincidence.

**Detector selection mattered more.** Compared with using all the visits accepted by the earlier plain average, switching to the cuts lost 90 visits and gained twelve. On the 6,517 in common, mean absolute error fell by 0.459 mas when we changed both training and the held measurement. The improvement was 0.227 mas when judging both predictions against the same old measurement.

An earlier predictor already avoided training on groups with detector alarms. Against that stronger alternative the final joint fit improved by only 0.0044 mas on the same old measurement. No visit dropped from a comparison counts as a success.

## Allow every colour, even after the answer

For each individual held position, try the five-parameter prediction and also a fresh fit of the full telescope term at every colour. The fit still cannot train on the hidden position. We remove the selection threshold and give the analyst the best possible choice after seeing the outcome. A real analysis must use one colour per star and make its choices earlier.

Compare the number of misses without the offset to the fewest possible with hindsight. The target is 326 or fewer.

| Scale | No offset | Best choice |
|---|---:|---:|
| 1.00 | 823 | 724 |
| 1.05 | 733 | 640 |
| 1.10 | 645 | **563** |
| 1.386 | 377 | **327** |
| 1.387 | 376 | **326** |
| 1.50 | 320 | 280 |

At 1.10, even the best choice covers at most **91.38%**. Leaving out the field where the term switched on still leaves 428 misses in 5,484 visits. The no-alarm comparison leaves 458 in 6,187. At least 101 of all 6,529 positions still miss by more than five prediction errors. The two subsets overlap.

The 1.386 to 1.387 crossing sets a price for this very generous rule. It does not recommend an error multiplier. In particular, **1.10 is not an upper bound on Gaia’s true errors**. Some stars have much larger published adjustments. Alternative noise laws, additional motion, other training rules and different samples lie outside this result. We did not replicate or test the quality of the published binary catalogue.

## Does a planted signal survive?

We added an artificial lens displacement before averaging detectors. We varied the direction, time of closest approach, duration, side of passage and angular Einstein radius. We repeated the cuts and telescope decision. The comparison asks how much of the signed signal that survives the five-parameter fit also survives the telescope correction.

* In 20,736 tests with the detector cuts, at the reference settings, **at least 98.18%** survived by this measure. We tested radii of 0.5, 4 and 8 mas. The correction usually stayed off. The [continuous calculation](COVERAGE.md#what-survives-the-fit) gives a conservative numerical lower estimate of 97.8% over all directions, all clipped colours and scales 1.00–1.10 for the same twelve timing and impact choices under the recorded observation pattern.
* Ordinary stellar motion alone can absorb much more. In the least favourable direction only about 24% of the original weighted displacement length remained. And 4,128 of the 20,736 trials had no retained visit within half a crossing time of the peak.
* In a separate test using the earlier plain reduction without error inflation, 319 of 20,736 injections changed at least one selection decision. Two fell below our 90% retention benchmark. Both had a radius of 0.5 mas and changed one decision each. They retained 80.4% and 87.5% of the signed response. Holding the original decision fixed restored about 100% in both. Testing only with selection frozen would miss that attenuation.

These trials reuse the same positions. They cannot recover observations rejected on board, change the original source assignments or determine how many apparent deflections are genuine. We have no new detection or population limit.

**Try it.** Download [the local calculator](calibration.html) with GitHub’s **Download raw file** button and open the saved file. Change the allowed error scale or leave out the active field. Then try to cover one artificial observation. A colour between the usual test points can succeed where all three fail.

[What the calculation proves](COVERAGE.md) · [Data and method credits](REFERENCES.md#held-position-forecasts) · [Research history](PROVENANCE.md) · [Contributions](AI-ASSISTANCE.md)
