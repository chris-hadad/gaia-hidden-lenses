# Sources, coordinate order and credit

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Full DESI acknowledgments](ACKNOWLEDGMENTS.md) · [Reproduction instructions](checks/README.md)

## Which coordinates

We use the summary design in the DESI Collaboration's [DR2 results II, version 3, Table 4 and §X](https://arxiv.org/html/2503.14738v3) and [DR2 results I](https://arxiv.org/abs/2503.14739). DESI measures baryon acoustic oscillations (BAO), a preferred separation in the distribution of matter. Its length scale is related to the sound horizon at the drag epoch. The three dimensionless distance ratios used in this note are [defined here](MATCH.md#the-experiment).

| Tracer | Redshift | Coordinates in release order | SDs and correlation from the rounded table |
|---|---:|---|---|
| Bright galaxy sample | 0.295 | V | 0.075 |
| LRG1 | 0.510 | M, H | 0.167, 0.425, −0.459 |
| LRG2 | 0.706 | M, H | 0.177, 0.330, −0.404 |
| LRG3 + ELG1 | 0.934 | M, H | 0.152, 0.193, −0.416 |
| ELG2 | 1.321 | M, H | 0.318, 0.221, −0.434 |
| Quasars | 1.484 | M, H | 0.760, 0.516, −0.500 |
| Lyman-alpha forest | 2.330 | **H, M** | **0.101, 0.531**, −0.431 |

The last column is in the indicated coordinate order. These are errors, not measured means. The two individual tracer rows at 0.922 and 0.955 overlap the combined result at 0.934. We retain the combination exactly once. We do not add another systematic variance to either source.

**Two distinct noise models.** Our offline example builds independent covariance blocks from those rounded standard deviations and correlations. The primary noisy forecast uses the matrix in the public [CobayaSampler v2.6 BAO release](https://github.com/CobayaSampler/bao_data/releases/tag/v2.6), [commit b7b8a36](https://github.com/CobayaSampler/bao_data/commit/b7b8a36e9bccb063081f811f323cada21ab5fbdd), which credits desihub. For the combined point at 0.934 the released matrix gives standard deviations about 0.162 and 0.201 and correlation −0.347. That difference from the table is larger than a rounding change. We have no explanation for it. Reporting both versions avoids mixing the two.

The [Cobaya conventions](https://cobaya.readthedocs.io/en/latest/likelihood_bao.html) associate covariance axes with the rows of the measurement file. The reader checks both file hashes and transforms both axes to put M before H throughout. Dropping V takes the marginal covariance. The release has no cross-bin terms. The separate adjacent-difference experiment transforms both axes again and loses a common transverse-distance offset.

## What these summaries leave out

[Andrade et al.](https://arxiv.org/html/2503.14742v2) describe reconstruction, effective redshifts and validation. [Chen et al., Appendix A](https://arxiv.org/html/2402.14070v2) analyze the redshift dependence of clustering fits. The measured signal is a weighted clustering statistic. An arbitrarily rapidly changing background can challenge a description by distances evaluated at single redshifts. Our [alternative windows](WINDOWS.md) are synthetic checks, with the published noise held fixed. They do not specify the DESI estimator.

## Related work

- [Sen and Scherrer](https://arxiv.org/abs/astro-ph/0703416) give restrictions on expansion and distance under a weak energy condition for the dark component. [Lewis and Chamberlain](https://arxiv.org/html/2412.13894v3) derive acoustic inequalities incorporating the cosmic microwave background scale. We impose no distance to last scattering.
- [Kunz](https://arxiv.org/abs/astro-ph/0702615) explains the ambiguity in splitting the gravitational source into dark components. Bounds on [the total energy condition](https://arxiv.org/abs/2511.07526) concern a different question. [Interacting models](https://arxiv.org/abs/2608.05032) can change the interpretation of an effective crossing.
- [Liu and Zhao](https://arxiv.org/html/2604.06888v1) motivate the adjacent-increment comparison. [Guigues, Juditsky and Nemirovski](https://arxiv.org/abs/1705.07196) discuss testing via geometric separation. Our calculation needs explicit support bounds for the specified nonlinear measurements and both monotonicities.
- [Lodha et al., Eq. 19](https://arxiv.org/html/2611.33334v1) supply the covariance scale for the synthetic two-density experiment. We drop the angular coordinate, change units and center the law on the illustrative target. [DESI 2024 VI, Eq. 5](https://arxiv.org/html/2404.03002v3) supplies local exponents used to define a varying-ruler sensitivity. These choices do not amount to a cosmic microwave background fit.

## Terms and changes

The [DR2 paper](https://arxiv.org/html/2503.14738v3) is marked [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the redshifts and error summaries, changed the presentation order and calculated new covariance blocks and model comparisons. See the [DESI data policy](https://data.desi.lbl.gov/doc/acknowledgments/) and the [required acknowledgments](ACKNOWLEDGMENTS.md).

This note is intended for open access. The [GitHub research provision](https://docs.github.com/en/site-policy/acceptable-use-policies/github-acceptable-use-policies#7-information-usage-restrictions) applies to the use of public non-personal information. The v2.6 files and software of other projects are not redistributed here or assigned a new licence. Readers who want the release comparison can obtain the two files directly from the cited release. We make no claim of endorsement by DESI, Cobaya or the cited researchers.
