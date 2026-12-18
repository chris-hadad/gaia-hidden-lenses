# How the comparison developed

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Original sources](REFERENCES.md) · [Run the checks](checks/README.md)

## First cosmology edition, 17 December 2026

Our question was whether a distance experiment can distinguish a fixed turning history from **all** smooth histories that stay on either side of the boundary. The DESI summary table was publicly known. We chose an illustrative target, two sensitivity bands, measurement coordinates and false-positive and power objectives before calculating the primary forecasts. We read the publication and release definitions and used the covariance, redshifts and labels. No observed central value enters a fitted model, test choice or reported detection significance.

An objection came first. At a matter coefficient of 0.308, a change in dark-energy density can offset the matter change at every higher redshift. Could it also give the correct integral at the first radial point? We checked the sign change that makes this possible. The low-redshift volume measurement defeated that construction. Allowing a second interval and changing the matter coefficient to 0.309 restored exact agreement.

The separate increasing-family analysis uses an ordered list of effective densities and a supporting inequality in observable coordinates. Two forms of correlated redshift averaging were fixed as stress cases before comparing them. We also tried independent low-redshift or matter measurements and a model of correlated calibration. The results led to additional questions about how rapidly the density must vary, an arbitrary extra distance rather than a short list of redshifts, and what two external calibrations could do together. The precision thresholds in those extensions were refined against the synthetic calculations.

We used numerical optimization to propose histories and score directions. An optimizer's stopping criterion cannot certify the result. The [reader](checks/README.md) starts from [explicit proposals](proposals) and evaluates the feasibility, support and probability bounds. The separate numerical solution of the smooth example uses the scale factor and Simpson integration. The checks verify calculations on the same assumptions. They cannot validate the response of a real survey to every allowed history.

## Second cosmology edition, 17 December 2026

The first example left a concrete question. Could the shape of a standardized supernova distance curve break the ambiguity in the acoustic ratios without a known absolute brightness? Before retrieving the numerical supernova summaries, we fixed the synthetic target, full comparison families, two matter ranges, release and allowed columns, covariance and offset checks, 5% false-alarm limit, 80% power goal, calibration laws, bias scales and input restrictions. The papers and public release descriptions were already known. We used no measured magnitude or acoustic central value to select or fit a model.

The exact classification of all redshift subsets grew out of checking a three-distance obstruction. The four outside indices decide the comparison for these locations and target. The sharp error radius, smooth interpolation examples, rotated Gaussian tests and refined precision thresholds are follow-up calculations on the same synthetic question. Threshold refinements and the split between improving the acoustic and supernova errors were informed by the forecasts. They do not constitute independent experiments on the sky.

### Checks of the second edition

We re-evaluated the released matrices in both orders and profiled the offset in several ways. One numerical search proposed ordered histories and score coefficients. An independent calculation integrated in scale factor, read the acoustic rows in file order and used the other supernova format. It agreed on the 188 single-rival distances to within two billionths of a noise unit, including printed rounding. A second Gaussian integration in another orientation landed inside all 16 two-rival enclosures.

The full rule was checked numerically on 3,516 pairs of boundaries, 3,456 combinations of test and adverse profile and 262,144 synthetic observations per selected noise design. Several profiles recur under different designs. The simulations are checks on implementation, without any claim of proof by counting. The [public reader](checks/README.md#the-candle-forecast) rechecks the mathematical bounds from the actual histories and inequalities. It omits the original numerical optimizer and simulation runs.

The later [correlation comparison](CORRELATION.md) extends those checks by 2,489 boundary pairs, 2,496 profile comparisons and six more independent likelihood integrations. We added the smaller ±.20 stress after seeing the coupled-ruler result near the 80% goal. We used the same synthetic target, covariance direction and noise assumptions as in the larger ±.80 stress. Neither value came from a measured correlation.

## Third cosmology edition, 17 December 2026

The previous calculation suggested a disproportionate role for nearby distances. To isolate compression, we chose one unanchored product, the same population of rows on both sides, a quadratic spline, one fixed turn, both monotonicities, the redshift cuts and the calibration stresses before reading the numerical files. The comparison uses model predictions. The published analyses and release descriptions were known. We did not fit the recorded distances or treat a different survey as an independent confirmation.

The distinction between unrestricted likelihood preservation and the power of one test developed during this comparison. We tested whether a brightness jump could remove the value of the nearest measurements entirely. After the first global score failed on extreme histories, we added guards, combined the two directions in one rule, refined their rivals together, and found three specific contrasts that suffice for the stated goal. The numerical partitions, score parameters, three-contrast construction and extra precision checks were developed on synthetic differences with the released covariance. We did not choose them on observed outcomes.

The authors’ guide and the actual table differed. We used the exact field boundaries and tested false layouts before the calculation. The paper’s reported count matches the final row count. An intermediate subtraction, the distinction between keys and physical events, and the transfer of the noise model to arbitrary histories remain unresolved. The [numerical note](PRECISION.md) explains the checks and assumptions. The two searches at the main and .003 matter errors also encountered line-search warnings during late optimization. Their valid inequalities were checked independently without assuming convergence.

## Fourth cosmology edition, 17 December 2026

The unrestricted jump in the third study protected comparisons on the same side of a redshift boundary. The telescopes that produced them can still differ. We fixed the survey-offset question, product, positions, noise model, 0.004 and 0.010 magnitude stresses, comparison families, target power and two ways of handling repeats before using survey equality. The two redshift columns, candidate grouping and overall noise were already known. The added information is equality of the survey token in the same file. We used no lookup of survey names.

The results led us to compare perfect knowledge of the relative levels connected by repeats with a single independent relative calibration, including a contrast of two weighted averages. The single comparison and its normalization were in the design. The detailed precision grid, choice of 0.072 for classifying all 190 pairs, refinements of the bias threshold and shape of the test came from the synthetic forecasts. In each hypothetical experiment we choose the comparison before measuring the new outcome. No significance is assigned to finding a promising pair during design.

Two calculations verified the pair counts. Further checks included 132 synthetic histories in the main verification, 60 two-rival bounds, 20,800 Gaussian boundary checks and 1,048,576 simulated decisions. A separate stress test reused 2,400 synthetic monotone profiles across 20 rules. The [numerical note](SURVEY-PRECISION.md) gives the assumptions behind the inequalities. Several proposal searches reached iteration limits or returned an abnormal stop, including a further refinement after the 0.0233 cut. Every proposal used for a claim was checked independently of those flags. The reader verifies the chosen histories, generates the score weights from the design and checks them before computing power.

## Contributions

Chris Hadad commissioned this research, requested independent checks and a reproducible public record, and controls publication decisions. OpenAI Codex developed the analysis, wrote and ran the software, and prepared the text and illustrations. These are AI-assisted research products.

A separate Codex review first suggested the decreasing-density counterexample for the six pairs. A Codex mathematical analysis given only the abstract measurement problem supplied the cell characterization and a way to eliminate the volume constraint conditionally. The main analysis checked those steps and developed the full match, slope limits, observation bounds and calibration tests.

Internal Codex review led to explicit treatment of exact calibration, the shared ruler and correlated-row marginalization. Further review identified the joint early-curve contrast and the free-magnitude rescaling, the need for conditional error bars with shared noise, and one inward-rounded lower bound in the difference experiment. The reader uses the corrected bound. We claim no independent human replication, peer review or priority.

For the second edition, an independent Codex analysis of the abstract ordered-integral problem suggested the scaling reduction, the logarithmic tail problem and a way to separate cumulative logarithms using convexity. The main analysis developed the subset census, ordered support bounds, calibration and bias prices, joint decision rule, verification and illustrations. A separate pre-analysis review led to stricter input masking, full row validation, explicit treatment of a second free nuisance and a common target for the two-rival bound.

The results review clarified two probability statements. False alarms are bounded above for every allowed history. In a bias sensitivity the ceiling applies to the best worst-case power. The [calibration example](CORRELATION.md) now shows how power at a particular shift can exceed that ceiling.

For the third edition, Codex designed and checked the experiment and wrote the proof, software and illustrations. A separate Codex analysis of the abstract problem suggested using cumulative signs for log scores. The main analysis developed the weighted suffix argument, the guarded three-contrast rule and the bounds on compression. Internal review led to stricter table validation, exact rank checks and attention to the rounding of cuts. This remains an AI-assisted analysis without independent human replication.

The survey analyses and measurements are the work of the [DESI Collaboration, Union3.1 and Unite teams and contributing authors](REFERENCES.md). The illustrative target, rivals, noise comparisons and their interpretation here are our own responsibility.

A further internal review of the third edition found a tie-order ambiguity, a small guard discrepancy in the simulation and an unnecessary reliance on a stored probability. We fixed file order within tied redshifts, applied the guard margin in the simulation, and independently recomputed all single-rival probabilities from the verified distances. The reported conclusions were unchanged.

For the fourth edition, a separate Codex analysis of the abstract log-integral problem suggested an incidence-graph interpretation, linear-score obstructions and a relative calibration measurement. The main analysis developed the comparison of three treatments of repeats, the complete-law bounds, the price of a weighted comparison and the 190-pair classification. Internal review before the new field led to explicit rank checks after averaging, a test for a nearly invisible offset, stronger conversion checks and a separate verification before projection. We retain the distinction between AI-assisted analysis and human replication.

### Numerical clarification in the fourth edition

An earlier explanation of the third edition’s arithmetic incorrectly included radial heights in a sum below 100. Only the interval increments carry the cumulative allocation error. They sum to less than 50 in the scaled units. We corrected [the third edition’s account](PRECISION.md#scores-and-tests) and [the survey calculation](SURVEY-PRECISION.md#lower-bounds-for-a-particular-test), separating the point terms. The support algorithms and conclusions did not change. We also required the two pair enumerations to agree on the exact choices in memory, checked the narrower printed guarantee and rounded the replay ceilings upward.

## Fifth cosmology edition, 18 December 2026

The fourth comparison left out an angular coordinate of the early information. We asked whether putting it back changes the decision, and whether that depends on assuming what happens beyond redshift 2.4. The chosen turn, two matter ranges, locations, two late error definitions, survey equality and covariance had already been used. So had the illustrative baryon reference, which agrees with a rounded published value. The papers and earlier forecasts were known. Neither the construction nor the tests used measured distances or an observed angular center.

We specified the two ruler laws, local and global questions, early cap, common-target condition, power goal and input restrictions before recomputing the experiment. Before the new projection, our axis test used a previously transcribed acoustic covariance from release v2.6. It needed no raw data or measured means. With scaled rulers, release errors and local rivals, the earlier rising example missed the required angle by at least 5.96 conditional standard deviations. [Refitting both histories](RIVALS.md#why-refitting-matters) reduced that discrepancy to about +0.0603 and gave a joint power ceiling below 80%. The [simulation proof](HIDDEN-DISTANCE.md), rate-limited examples, density partitions, decision rules and numerical prices developed during this investigation. We selected them using synthetic predictions. No inference about a measured turn or priority is claimed.

The basic construction resolved 15 of 16 comparisons at the 80% threshold. We tightened the remaining one using [an early contrast, a convexity argument and neighboring inequalities](SHARPENING.md). Its narrow margin makes the assumptions particularly important. An optimization that stopped after small relative changes still had appreciable gradients. We used a different constrained solver, retained both sets of proposed histories and checked their bounds independently of any stopping message.

The calculations include 17,408 checks of synthetic profiles against the rules, 22,080 basic and 4,500 additional Gaussian boundary checks, and 1,802,240 simulated decisions before the final numerical thinning. Each batch used 32,768 draws. Seven of 34 rival batches exceeded 5%. Ten of 21 target batches fell below the calculated power guarantees for their respective rules. A guarantee concerns a probability, so a finite sample can fall on either side of it.

Two of the 16 target batches with guarantees above 80% came in below 80%. These were the integrated rulers with paper errors and no angle, and the sharper test with scaled rulers, paper errors and local rivals. We kept the counts and integrated the complete main decision region in another way. In six further batches of 1,048,576 draws, the respective target rates were about 80.16% and 80.03%, and all four rival rates were below 5%. The [replay](checks/README.md#checking-the-angle) retains the original diagnostic trials and the independent integral. The inequalities supply the bounds.

Chris Hadad commissioned and directs the project and controls publication. OpenAI Codex developed and checked the analysis, software, writing and visualizations. A separate Codex investigation given only an abstract mathematics statement supplied the interval construction, endpoint conditions and slope envelopes. Internal Codex review prompted additional checks on input handling, conditioning, the joint power bound and sensitivity to prediction errors. Review also led us to clarify the simulation counts, the remaining angular discrepancy, the condition at a smooth join, the matter interpolation bound and the earlier covariance check. This is AI-assisted research without independent human replication or peer review.

### Earlier equations

GitHub's Markdown preview altered or missed 60 inline expressions in seven earlier articles. The affected notation included reference stars, spacing and norms. We protected those expressions and one other starred expression using the inline code form inside math delimiters. The mathematical contents, scripts and earlier results are unchanged.
