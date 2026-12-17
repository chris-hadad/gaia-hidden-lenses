# How the comparison developed

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Original sources](REFERENCES.md) · [Run the checks](checks/README.md)

## First cosmology edition, 17 December 2026

Our question was whether a distance experiment can distinguish a fixed turning history from **all** smooth histories that stay on either side of the boundary. The DESI summary table was publicly known. We chose an illustrative target, two sensitivity bands, measurement coordinates and false-positive and power objectives before calculating the primary forecasts. We read the publication and release definitions and used the covariance, redshifts and labels. No observed central value enters a fitted model, test choice or reported detection significance.

An objection came first. At a matter coefficient of 0.308, a change in dark-energy density can offset the matter change at every higher redshift. Could it also give the correct integral at the first radial point? We checked the sign change that makes this possible. The low-redshift volume measurement defeated that construction. Allowing a second interval and changing the matter coefficient to 0.309 restored exact agreement.

The separate increasing-family analysis uses an ordered list of effective densities and a supporting inequality in observable coordinates. Two forms of correlated redshift averaging were fixed as stress cases before comparing them. We also tried independent low-redshift or matter measurements and a model of correlated calibration. The results led to additional questions about how rapidly the density must vary, an arbitrary extra distance rather than a short list of redshifts, and what two external calibrations could do together. The precision thresholds in those extensions were refined against the synthetic calculations.

We used numerical optimization to propose histories and score directions. An optimizer's stopping criterion cannot certify the result. The [reader](checks/README.md) starts from [explicit proposals](proposals) and evaluates the feasibility, support and probability bounds. The separate numerical solution of the smooth example uses the scale factor and Simpson integration. The checks verify calculations on the same assumptions. They cannot validate the response of a real survey to every allowed history.

## Contributions

Chris Hadad commissioned this research, requested independent checks and a reproducible public record, and controls publication decisions. OpenAI Codex developed the analysis, wrote and ran the software, and prepared the text and illustrations. These are AI-assisted research products.

A separate Codex review first suggested the decreasing-density counterexample for the six pairs. A Codex mathematical analysis given only the abstract measurement problem supplied the cell characterization and a way to eliminate the volume constraint conditionally. The main analysis checked those steps and developed the full match, slope limits, observation bounds and calibration tests.

Internal Codex review led to explicit treatment of exact calibration, the shared ruler and correlated-row marginalization. Further review identified the joint early-curve contrast and the free-magnitude rescaling, the need for conditional error bars with shared noise, and one inward-rounded lower bound in the difference experiment. The reader uses the corrected bound. We claim no independent human replication, peer review or priority.

The survey analysis and measurements are the work of the [DESI Collaboration and contributing authors](REFERENCES.md). The illustrative target, rivals, noise comparisons and their interpretation here are our own responsibility.
