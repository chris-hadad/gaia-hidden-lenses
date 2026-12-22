# How the result was obtained

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Methods](METHODS.md) · [Sources](REFERENCES.md)

## Tenth edition, 22 December 2026 UTC

The [calibration comparison](CALIBRATION.md) uses previously examined Gaia DR4 comparison stars from seven lines of sight. The original selection used angular separation, brightness bins, local crowding, identity and sharing restrictions. It avoided known links and was never a random sample of the sky. Later work tightened the overlap and timing rules. An isolated historical check reproduced 8,537 original forecasts from 83 contributing stars and one short record. The check did not supply the new measurements. The new study required the tighter exclusions and omitted one whole field when it could not reproduce all its exclusions from the permitted subset.

Before opening the comparison we fixed the observational projection, grouping, transformations, holdouts, error-scale scenarios, injection grid and failure criteria. A separate review led to a smaller historical projection, protection against leaked timing in the shuffled control, a common measurement target for comparing fits, separate treatment of missing alarms and additional checks for altered membership and rank. We required the improvement to survive removal of any field and to involve at least three fields. It did neither.

We used the time-dependent OpenOrbit template and detector criteria. The standard scale table failed a conservative metadata check before we processed its cells. We stopped there. The check could also reject an innocuous comment. We did not use the fallback table, assume the release lacked colours or assign catalogue-calibrated uncertainties. Calibration overlap is unknown. The two fitting implementations checked the same released inputs and assumptions.

After the measured comparison, we added more scrambled calendars, extended the angular and colour checks, and derived the [hindsight ceiling](COVERAGE.md). In the unscaled plain reduction, two small injections retained less than our 90% benchmark. We repeated those cases with the original choice of model held fixed. We did not test for a detection.

We checked the polynomial decisions by two rational methods on floating-point projections. The [public checker](checks/calibration/README.md) exercises that method on artificial data and audits the published totals. It contains no star list, times of individual observations, positions, fitted residuals or catalogue table. The measurements cannot be reconstructed from the public counts.

## Ninth edition, 21 December 2026 UTC

[Two views](TWO-VIEWS.md) asks which mass alternatives a satellite light curve could exclude. All events, orbits, scans, recording losses, instrument responses and noise levels in this edition are synthetic. Only campaign descriptions, methods, rights statements and published aggregate conclusions inform the experiment. We did not match objects or load earlier measurements to calculate these results.

Before the main comparison we specified the two masses, observing windows, ground trigger, competing fits, impact signs, error allowances and one reserved artificial K2 curve. The planned comparison and the reserved curve passed for a particular shape near maximum. The curve supplied a check on a known simulation. It provides no additional evidence about real stars.

After that comparison we tested a wider range of directions, faster clock bounds, calibrated light, different source mixtures and shorter orbits. We looked for deliberately difficult cases, including equal orbital radial velocities and bright peaks in both windows. These searches gave the explicit examples. The [angular guarantee](JOINT-LIGHT.md) arose after we found that the near-Earth records alone might poorly constrain direction. We derived it from bounds on the model means and noise. We did not reuse the reserved curve to calibrate it.

The first independent angle check used a larger speed bound than the proposed calculation, which failed a numerical agreement check. Matching the two speed assumptions resolved the difference. We retained the larger allowance as well and checked every comparison. The [software](checks/two_views/README.md) computes the reported costs of the examples and repeats the angular verification. It does not estimate binary occurrence, perform a population analysis or certify a real instrument. Each earlier edition retains its original evidence and limitations.

Review of the public draft clarified which clock shifts are covered, the common recording decision, the parallax intervals for the single-satellite opponents and the distinction between source magnification and measured flux. We also removed a line joining the two K2 windows in the fixed-calibration display. None of the numerical inputs or power calculations changed.

## Eighth edition, 16 December 2026 UTC

The [previous example](SENSITIVITY.md) showed that two particular source binaries can fit the same measurements and imply different lens masses. We wanted to know how much of the distribution of possible binary systems contributes such support. These are calculations on one previously examined event. We have no new stellar observations or independent classification.

Before comparing the integrated weights, we fixed the two mass questions, the five-percentage-point decision scale, the assumed distributions, the two numerical procedures and the uncertainty checks. Simulations showed that a small particle calculation could lose a relevant solution. We changed its coordinates and added a separate estimate for the narrow period interval close to one year. Internal review identified the need to carry the uncertainty on that interval through to the final decision, and to distinguish a missing numerical answer from a physical exclusion.

During setup an import by short name selected an older simulation helper. It processed astrometry from another previously examined control and an earlier selection of the main event. A diagnostic import repeated the read before we identified the side effect. No measurement or output from that helper went into this comparison. Before computing any new evidence, we blocked the old imports, restricted the decoders to the approved filtered inputs, repeated the setup checks and ran the numerical comparisons in isolation with the other control and helper absent.

The two methods agreed on the scale of the change at small starting probabilities. The initial all-binary comparison was less precise than planned. We used the one allowed extension of each method and retained the initial calculations. The odds curves and tests of preferential selection were planned. After seeing the first results we also investigated removal of the annual window, a geometric bound on the cost of renormalizing a different population, and the effect of completely missing regions in both models.

The [published table](data/weights.csv) gives enough information to recompute the two main sets of curves, including the separate near-year test, and their numerical diagnostics. It omits the original measurements, visit and source identifiers, fitted parameter vectors, private overlap decisions and individual draws. The alternative detector reductions and companion classes are reported in aggregate in [the weight study](WEIGHTS.md). These conclusions are conditional on the models and data selection. There has been no external replication.

Internal review of the reader led us to show the effect of the extra, less precise calculation alongside the two main methods’ ranges. We also clarified the small-mass result. The central changes from both main methods are positive, and the combined numerical intervals include zero. The estimates did not change.

## Seventh edition, 16 December 2026 UTC

The [sixth edition](https://github.com/chris-hadad/gaia-hidden-lenses/tree/0a5f4942fd2fb488f3ca3891ec7263ba65234677) studied the brighter image relative to its lens on six hypothetical visits. Gaia generally measures one coordinate of the combined light from unresolved images. We asked whether both the brightening and the movement of that light could agree for different masses.

The [new example](ANNUAL.md) uses synthetic orbits throughout. The annual construction with orbital light time and the basic comparison rules preceded the new event fits. The equal-velocity extension and the [continuous-scan argument](CONTINUOUS.md) followed them. The example is independent of the observations.

The [measurement comparison](SENSITIVITY.md) reuses the Gaia DR4 light and positions of a published, previously examined case. Before fitting source orbits, we checked the original processing versions, excluded overlaps, timing and spacecraft reconstruction and subjected the comparison to an internal challenge. We specified a residual benchmark of one additional unit, an 80% discrimination benchmark at 5% size, cases 20% away in either direction and a separate check below three solar masses. The real and simulated comparisons are conditional on the recorded measurement opportunities. They have no untouched discovery sample.

We subsequently investigated promising incomplete fits, traded off fitting the data against resembling a particular prediction, tested explicit faint companions and constructed pairs sharing their source velocities. The examples selected from those investigations are exploratory. Some solutions sit at parameter limits. The examples and the hypothetical extra observations cannot supply population probabilities or independent confirmation.

We report aggregate costs and selected physical comparisons. To preserve earlier work on overlapping fields we omit individual measurements, dates, cross-matches, visit exclusions and complete fit vectors. The [public reader](checks/README.md) verifies the mathematical examples and the arithmetic from the reported distance components. It does not reproduce the selection or the new event fits. The previous releases and their reproduction paths remain available.

Internal review identified a small time-conversion error in the first static velocity plot. The plot now uses the same barycentric correction as the checked reader. The interactive example already included it. The observational calculations were separate.

## Sixth edition, 16 December 2026 UTC

The [fifth edition](https://github.com/chris-hadad/gaia-hidden-lenses/tree/4a1598603cb851b962a5282d2c65211876db7c77) studied forecast arithmetic and light entering an image. We next asked what changing a forecast does to an observing schedule. The two annual examples, four scheduling rules, main comparison, failure criteria and link checks preceded retrieval of the earlier catalogue. The example in which the motion hedge succeeds was chosen after varying the synthetic offsets. Neither example estimates a frequency.

We had already seen the later catalogue. The two tables use overlapping Gaia data. We retrieved a count and one complete projection of the earlier table, then screened both endpoints of every pair. A scheduling routine received only the earlier forecast and an exclusion decision. All its dates were fixed before the comparison with the revised forecasts. This is a retrospective test of modelled shifts. No new individual observations were obtained.

The [DR2 parallax conventions](DR2.md) were inferred from the table after inspecting discrepancies. The flexible-precision bounds, cancellation models beyond a single worst loss and [two-mass result](MASSES.md) are follow-up analyses. We first found a numerical agreement with two different possible source orbits. We then checked exact existence, widened the period search and tested the remaining cases against the continuous range. The six equally spaced visits in the diagram are an independent mathematical example, separate from the appointment grid in the forecast comparison.

The [public checks](checks/README.md) start at complete public inputs for the forecast arithmetic and explicit model inputs for the other examples. We report the restricted forecast comparison in aggregate. Individual alignments, appointments and exclusions from overlapping investigations are not included, so readers cannot independently reconstruct those subset counts from this repository. No new sky sample, calibration, lens discovery or observing proposal follows.

## Fifth edition, 16 December 2026 UTC

The [fourth edition](https://github.com/chris-hadad/gaia-hidden-lenses/tree/4be732540b1daf6b2350ca8096e64795fcaae404) studied unresolved stars. We next asked whether a **known foreground star** and a separate background image would solve the identification problem.

We developed the competing-path model and the fixed three-time example before retrieving the forecast table. We then extended the calculation to a continuous interval and optimized the allocation of observing time. The [proof and diagram](PASSAGE.md) concern a mathematical example with a fixed direction. No curve was fitted to a measured encounter.

For the [forecast comparison](FORECASTS.md), we chose the public table, planned the full count, time window and geometry check, and reviewed the design before requesting rows. Finding that every row without a source parallax had a populated motion led us to compare the two displacement columns and inspect the authors’ published software. We then compared alternative conventions across the whole table. The size thresholds and all-separations bound are **exploratory**. They should not be read as preselected tests of the catalogue’s accuracy.

The numerical result was checked with two implementations. One uses arrays and a vector ephemeris evaluation. The public reader uses decimal arithmetic for the angular scales and shifts, and a separate scalar recurrence for the ephemeris. Both depend on the same forecast inputs and planetary data. This edition reports the whole-table calculation and the synthetic result. The separate exploratory assessment of observing opportunities is outside this reproduction. No new stellar series or list of proposed targets is included.

## Fourth edition, 15 December 2026 UTC

The [third edition](https://github.com/chris-hadad/gaia-hidden-lenses/tree/e5e9d11230eb155d61da60f3e2547a35748adf38) left open whether colour could distinguish the [two-star construction](AMBIGUITY.md) from lensing. The new [classification](TRACK.md) and [interactive comparison](exchange.html) are synthetic. The bound was derived before the three-rate comparison. It assumes an entire two-coordinate trajectory. The coordinated brightnesses are mathematical alternatives with no measured frequency.

The question arose during wider development work. Large differences between colour measurements, and stronger apparent motion constraints at a shifted event time and on an unrelated star, led us to check whether **any** pair of fixed spectra could explain all three rates within their error margins.

The [published comparison](COLOUR.md) returns to the two original examples. Only their files and the calibration tables are needed to reproduce it. We fixed the complete, primary and strict selections before comparing colours. We devised the plane test, multiplier, single-visit deletions and the separate cut on the two colour channels’ source-mean flags afterward. Those checks are exploratory. Passing a subset cannot restore the original full-set fit.

The original calculation eliminated one coefficient of the plane. The [public program](checks/colours.py) independently intersects closed polygons, checks the threshold to 0.001 and tests every single deletion on failing sets. Each uses the same public calibration tables and observations. No private event times or fitted lens parameters enter this diagnostic. Keep all earlier results, tables and figures, including the failed light prediction. The 13 comparison stars in the detector study furnished no colour measurements for this edition.

## Third edition, 15 December 2026 UTC

The [second edition](https://github.com/chris-hadad/gaia-hidden-lenses/tree/1b9dca86382953f0ebb1895acacadc536b9422dc) proposed a comparison on other stars. We kept the earlier tables unchanged. The added [detector study](EARLY.md) is an internally recorded prediction followed by one comparison. It had no external preregistration or independent observations from a second instrument.

### Before looking at the comparison stars

We knew the large discrepancy and the clock pattern on the original examples. On those same two stars we found a nearly regular spacing in the early image coordinates and inferred the working number 4,940.30366. We used their **later** images for the telescope and row differences in the numerical forecast. Both clocks and images can contain information from the same detection. We never used a comparison star’s fitted times, charge peaks, phases, sample positions or detector residuals to set these predictions.

We chose six patches along the early scanning paths, three per hemisphere. The commanded pointings suggested few observations under ordinary scanning before decontamination. We therefore added four patches before selecting stars. Two aimed for prolonged coverage and two for larger motion across the detectors. The additional patches could not substitute for a missing main field.

We used 180-arcsecond catalogue cones and an inner 140-arcsecond radius, with checks against earlier fields, aliases and possible overlapping detections. The four views contained 3,356 underlying-source, 1,779 consolidated, 192 environment and zero crowded-field rows. They overlap. We required a unique identity, matching catalogue winners, no linked duplicate or shared-transit ID, a common reference epoch of 2017.5, a four-year motion and uncertainty allowance of at most two arcseconds, and a mean G bin from 17.5 inclusive to 19.5 exclusive. This is a conditioned instrument sample. Catalogue properties can themselves depend on the same observations.

There were 226 eligible positions. In each patch we took one by a fixed hash order, without requiring isolation. For a second star we required more than 45 arcseconds of separation from the first and no other catalogue position within five arcseconds after motion allowances. We preferred the same half-magnitude bin, then the nearest bin, then a second fixed hash order. Even an apparently isolated star can have unresolved companions.

### From 20 intended slots to 13 measured stars

Three patches lacked a separate qualifying isolated star. One of 17 draws was excluded by a joint-pair catalogue entry. We kept the remaining 16 identities fixed before requesting epoch data. We recorded the thresholds, losses and period definitions and reviewed the experiment internally. Transit IDs from all three products were checked for possible shared windows, including the other field of view. No collisions were found.

Two reader checks stopped acquisition. We resolved them before examining the measurements.

* Three image files declared a fixed array of 90 samples. That length can be appropriate in detector row 4, which lacks AF9. In the first stopped file, the nominal slot dimensions of some records required more. We could verify transit membership but could not establish the complete image layout. We excluded all three stars with that format, including both stars in one faster-scan patch. We did not impute the last detector or try a different download to rescue them.
* We had assumed the photometry processing version would match the two initial stars. The catalogue release and source matched, but the processing version differed. We checked the exact transit keys in four versions already encountered in earlier Gaia work. The version on the new files was among them. The reader now accepts those four versions **for photometry keys only**. The astrometric and image versions and all measurement rules stayed fixed.

We analyzed the remaining 13 stars together. The [source list](data/controls.csv) is the public reproduction boundary. It identifies released Gaia catalogue stars used only as instrument examples. The reader reproduces the measurement on that list, not every catalogue draw and private overlap check. There were no replacements. Both faster-placement fields were lost. The two-draw comparison also fell short of the four-field requirement.

### Checks and interpretation

Before obtaining the new epoch files, we specified how to handle unavailable comparisons, how to test whether all six adjacent steps agree on the **same** visit, and how to check the exposure gates in both products. The [clock and fixed-offset bounds](EARLY.md) on the original examples were explored separately, after the early pattern was known. They give an in-sample limit on fitting the measured coordinates. They did not select any comparison star or change any prediction. A repeat with another reader checked the frozen answers. No new measurement was used to tune a correction.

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
