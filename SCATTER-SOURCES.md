# What the released error model describes

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

Rechecked 19 December 2026 UTC. **A conditional Gaussian law
for our calculation is a testable extra premise.** We found
no end-to-end distribution of this particular statistic under
the relevant alternatives in the materials we used.

## Data and likelihood

[Camilleri et al., v2](https://arxiv.org/abs/2609.05053)
and the authors' [release description](https://github.com/RyanCamo/Unite)
identify the combined analysis. We use [the exact distribution](UNITE.md)
at `432f1dfd0338c714440b4dd3ee2d799de1e35988`, the
[guide discrepancy and verified layout](UNITE.md),
[anonymous partitions](REFERENCES.md#survey-calibration-and-repeated-candidates) and the limits on
matching a particular production cut. The paper's availability
language and public repository do not establish journal status.
The calculation needs no survey names or crosswalk.

We read the [pinned likelihood as documentation](https://github.com/RyanCamo/Unite/blob/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/SN-Unite_likelihood.py)
(lines 48–59, 95–107, 122–135 and 136–209). In the
**unanchored** path the response variable would be the released
distance modulus, with a common additive level removed. The
anchored option uses a different field. Neither set of values enters this calculation. The predicted distance multiplies the angular
diameter distance at corrected redshift by one plus each of
the corrected and heliocentric redshifts. The packed upper
triangle is **precision**. Invert before any subset operation.
We use all rows. The companion uncertainty column supplies no
additional variance here.

For a hypothetical difference vector $`d`$, write $`P`$ for the
supplied inverse and $`a=1^t P1`$. The source's unanchored
quantity labelled chi-square is

```math
d^t P d - (1^t P d)^2/a + \log(a/(2\pi)).
```

The first two terms profile a common level. The last term
comes from integration over that level and moves with the
assumed scale. A determinant normalization is handled separately.
For a fixed true shape and the assigned Gaussian law, the
first two terms sum to a chi-square with one lost dimension.
A wrong shape gives a noncentral law. A fitted cosmology, fitted
scatter and our larger nuisance projection all need their own
accounting. Neither a value printed by this likelihood nor a
per-survey diagnostic can simply be compared with our cutoff.

## What went into the distribution?

* [Unite §§4–5 and Table 3](https://arxiv.org/html/2609.05053v2#S4)
  describe retraining, cross-calibration, quality, colour,
  stretch, host, redshift and classification cuts. We retain
  the intermediate discrepancy of 100 at 3,507 less 58 versus
  3,349. The table goes from 5,271 after early requirements to
  2,996 after classification, then drops 22 at the outlier
  stage, 30 for bias correction and 60 for common coverage,
  ending at 2,884. The prose describes iterative four-sigma
  residual rejection. These counts do not give the probability
  of retaining each standardized innovation. The two later
  losses need not be residual cuts at all.
* [Equations 6–8 and Table 5](https://arxiv.org/html/2609.05053v2#S5)
  include global stretch, colour and host coefficients,
  simulation-informed bias corrections, cell-dependent error
  terms and a fitted grey scatter. The de-lensing estimator
  has itself been calibrated on data. Redshift, peculiar velocity
  and residual lensing uncertainties enter the budget. Selection
  can change shape as well as location. In the preceding
  [DES method, §III.5](https://arxiv.org/html/2401.02945v2#S3.SS5)
  the grey term enforces unit reduced chi-square in the BBC fit.
  This motivates an adverse normalization example. It is no proof
  of an identical constraint on the final Unite total precision.
* [Unite §4.9 and §§5–6, Tables 4–6](https://arxiv.org/html/2609.05053v2#S6)
  include repeat covariance within the statistical term. Its
  separate sensitivity entry does not license adding it twice.
  The statistical and systematic pieces have already been
  combined. Analysis variants, including calibration and model,
  host masses, selection and velocity corrections, give neither
  an identified factor count nor a law for repeating every
  systematic. The unblinding checks included 25 simulated
  realizations at one input cosmology. The authors describe
  subsequent changes to repeat handling, efficiency, nearby
  selection and position-dependent transmission.
* [Scolnic et al., Pantheon+](https://doi.org/10.3847/1538-4357/ac8b7a)
  compared multiple surveys of the same event with random pairs
  and distinguished two events in a common host. They used
  positional and timing information beyond names to identify
  repeats. This motivates shared intrinsic scatter. No such
  identity reconstruction or confirmation here.

## Prior exposure and disagreement

The public summaries are known. Section 5.1 gives a reduced
chi-square in the discussion of survey means against a fitted
cosmology. We lack an authenticated mapping of its numerator,
normalization and denominator to our statistic. Table 5 includes
RMS and changes between fits. Neither fixes a norm after our
projection. Even an exact one-level quadratic for a specified
nested fit would give only an upper bound on the residual
after further projection, with the unreported difference
nonnegative. There is no conversion, inference or p-value here
from those published diagnostics. No claim to a historically
blind choice. No object lookup or association with outside observations.

[Keeley, Shafieloo and L'Huillier](https://arxiv.org/html/2212.07917v3)
compared refits on Gaussian mock Pantheon+ samples, described
small scatter and considered a diagonal subtraction. We use
7% as a sensitivity scale, not a measurement on Unite. A
diagonal subtraction is different from scaling all SDs.
[Kolonia et al.](https://arxiv.org/html/2611.13829v1)
find a mild preference in the other direction for Pantheon+
in a joint analysis. They projected to a common 22-bin basis
and modeled cross-compilation correlations. A projection can
discard a variance effect and retain a cosmological constraint.
These analyses do not measure a common parameter in independent
samples. No pooling or new observed calculation.

## Statistical context and rights

The overlap criterion is a special case of [Álvarez-Esteban
et al. on trimming](https://arxiv.org/abs/1205.1950).
[Fauss and Zoubir](https://arxiv.org/abs/1510.04524) and
[their review with Poor](https://arxiv.org/abs/2105.09836)
treat least favorable laws under density bounds. The gamma
comparison is related to [Roosta-Khorasani and Székely](https://arxiv.org/abs/1601.04731),
[Hallman, §4 and Appendix A](https://arxiv.org/abs/2411.15454)
and [Stepaniants, RA-12, Lemmas 2–3](https://github.com/ajt60gaibb/OpenProblemsInNLA/blob/main/randomized-and-low-rank-approximation/RA-12/solution.md).
We give the needed one-sided arguments in full. No priority,
peer review or independent empirical validation claimed.

We follow [GitHub §7](https://docs.github.com/en/site-policy/acceptable-use-policies/github-acceptable-use-policies#7-information-usage-restrictions).
This work is intended for open access. See [the Unite bibliography](https://github.com/RyanCamo/Unite/blob/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/unite.bibtex),
Camilleri et al., [DES 2024](https://arxiv.org/abs/2401.02929),
[Popovic et al.](https://doi.org/10.1093/mnras/stag632) and
[Brout et al.](https://arxiv.org/abs/2202.04077). See also
the [acoustic rights, transforms and credit](REFERENCES.md#terms-and-changes),
[DR2 II](https://arxiv.org/abs/2503.14738v3), [v2.6](https://github.com/CobayaSampler/bao_data/releases/tag/v2.6)
and [full acknowledgment](https://data.desi.lbl.gov/doc/acknowledgments/).
The [full DESI credit](ACKNOWLEDGMENTS.md) and [Unite source terms](REFERENCES.md#unite-and-the-unbinned-forecast)
apply. The original four numerical inputs stay with their
respective publishers. The acoustic pair checks order and
consistency with the earlier experiments and has no role in
the dispersion comparison. We distribute no observation
tables, group assignments, matrix, proprietary code or new
licence on any third-party material. No endorsement is implied.
