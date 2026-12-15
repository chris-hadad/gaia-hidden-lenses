# How the result was obtained

[Research note](README.md) · [Methods](METHODS.md) · [Sources](REFERENCES.md)

## Second edition, 15 December 2026 UTC

The [first edition](https://github.com/chris-hadad/gaia-hidden-lenses/tree/62485a763d7ac3613e472e331ee5eb39fb25761e) is preserved. The two original tables, figure, explorer, predicted signs, failed light test and selected sources are unchanged. We added three follow-up checks after seeing those results.

1. We found the exact pairs in the joint resolved-pair table after fixing the first analysis. The [second set of projections](WINDOWS.md) uses its fixed relative vectors. This comparison depends on the same mission.
2. An attempt to fit both stars on the early strips failed across all 50 early visits. We inspected sample coordinates in individual records before counting detector positions outside the nominal strips. The coordinate and relative timing checks are exploratory. The initial charge ratios used sample indices and did not rely on assigning these absolute angular coordinates.
3. On the later visits we first tried a symmetric profile and found that the edges of some separated strips can include light from the neighbour. We then learned a profile from both stars together. An initial width adjustment dilated the profile about the nominal origin. Its fitted mean could be offset from that origin, so changing the width also moved the centre. The reported [component experiment](COMPONENT.md) preserves each fitted profile’s mean during dilation. The other star’s profile is an additional stress, with both targets already known. These changes were made before this edition.

Review of the local second edition identified four later visits with no usable detector pair. The coverage table now separates listed and measured visits. We expanded the figure’s lower limit to show both AF9 minima and added a replay of the stricter image screen. The original detector counts and all four derived tables are unchanged by these corrections.

The [two mathematical examples](AMBIGUITY.md) describe possible failures of identification. They are separate from the measured positions. No estimate of their prevalence and no new target search. The public scripts reproduce the four tables and the numerical example for a finite strip. The full instrument response, on-board selection, and an independent third field remain open.

## First edition, 15 December 2026 UTC

The original question was whether knowing the time of a microlensing event from ground observations could reveal a gravitational displacement in Gaia that a photometric search might miss. A real brightening can instead change the relative contribution of two stars. That can move the measured position even when there is no measurable gravitational shift.

The catalogue team had already identified the two cases studied here as unreliable. They were deliberately selected as difficult examples. This note reports a numerical test on those examples. It makes no claim of priority for the scan-angle mechanism, discovery of the stars or measurement of a population rate.

### What was known at each step

1. We knew the published light-curve concerns, the early sampling and the warning about Gaia’s second field of view. While inspecting catalogue links and early onboard detections, we found a nearly equally bright neighbour for each object. We knew the positions, scan directions, approximate onboard brightnesses and the existence of other bright visits in #0834.
2. Before inspecting the target G and along-scan values for this comparison, we specified the signed prediction, geometric thresholds, comparison periods, repeated-group requirement and treatment of duplicates. The exact geometry and forecasts were recorded locally. This was a chronological internal record, without independent preregistration. The catalogue parameters already depend on Gaia observations.
3. We first compared the later visits with usable G and positions. The original two-object light test failed because #0996 lacked usable G there. Even on #0834, the four paired shifts had only one negative sign. The median absolute prediction error on those four visits was 1.34 mas. A variant estimating the neighbour’s contribution from each measured flux had a larger error of 2.52 mas.
4. We recorded the additional prediction for each of the seven visits without usable G before inspecting those individual offsets. The first calculation had already reduced the position series and fit the baseline, and we knew that the observations existed. The follow-up used the same formula and frozen geometry. Its success cannot restore the failed light test.
5. We compared the detector charges, the same-peak flags and confirmed onboard detections. We also varied the reference fit and detector reduction. The results are conditional on Gaia’s observation and processing choices. The visit-level positions and light are not independent data from another instrument.

### Checks and remaining doubts

* Removing each reference group in turn preserved all 11 signs. Visit-level median absolute errors ranged from 0.62 to 0.92 mas for #0834 and from 0.49 to 1.28 mas for #0996.
* A robust within-visit reduction also preserved the signs. The catalogue’s shared-peak flag already identifies all 11 later close measurements. The numerical comparison tests the predicted shift beyond that warning.
* The position and narrow-window charge reductions use overlapping detector samples. On each of the eleven later close visits, a pair of fixed-width profiles fit better than a single fixed-width profile. A single profile with one extra adjustable width parameter beat the pair on **all eleven** by the median detector-level squared residual after normalizing each strip. No complexity penalty was applied. Shape alone cannot identify the extra light.
* All four later close G measurements for #0834 fell below the predicted full-overlap flux. That discrepancy remains even though all four measurements cleared the brightness threshold.
* The reported second-field concern is real. Our limited window search cannot exclude all parasitic light. The position and brightness of a nearby same-field source give a concrete additional account of the observations.
* The published code reconstructs the primary table, charge ratios, warning counts and direction test. Ancillary sensitivity checks above are separately labelled. A second reduction of the same mission data is an internal consistency test. There is no external validation, independently confirmed lens or new mass measurement.

This edition excludes other event lists, private working records and unpublished candidate measurements. Corrections and material revisions will be recorded here. [AI contributions](AI-ASSISTANCE.md)
