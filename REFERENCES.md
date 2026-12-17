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

## Relative supernova distances

The second edition uses [Rubin et al., *Banana Split*, v2, §§II and V.1](https://arxiv.org/html/2601.19854v2), [Hoyt et al., *Union3.1*, v2](https://arxiv.org/html/2601.19424v2) and the [public Union3.1 / UNITY 1.8 binned product](https://github.com/rubind/union3/tree/850dab25cead339ba6c5355abca96529697b59a2/data_release/union31_unity18_binned_mu). Credit for collecting and standardizing the supernova measurements belongs to the surveys and authors. The [release guide](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/data_release/union31_unity18_binned_mu/README.md) and [interpolation conventions](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/README.md#conventions) matter particularly for this forecast.

We checked the two files at distribution revision `850dab25cead339ba6c5355abca96529697b59a2`. Both identify the same sampling run, model and earlier producer revision `45227f563091366c38d382105aa062b1f786443f`. That earlier commit returned 404 at the public Git commit endpoint in our check on 17 December. The [writer](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/src/unity/mu_matrix.py) and [redshift basis](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/src/unity/data/loaders.py#L190) at distribution time support the documented conventions. We did not reconstruct the original production environment, sampling or object selection. We separately checked a quadratic interpolator against the local SciPy convention. See [measurement limits](CANDLES.md).

The [older Union3 / UNITY1.5 release](https://zenodo.org/records/14090777) used a different basis constraint. [Camilleri et al., *Supernovae Unite*](https://arxiv.org/html/2609.05053v2) discuss the distinction between binned displays and an unbinned likelihood. [Kolonia et al.](https://arxiv.org/abs/2611.13829) study correlations among overlapping compilations. [Wang and Lin](https://arxiv.org/abs/2506.04333) test uncalibrated standards and redshift-dependent shifts. [Recent modeling comparisons](https://arxiv.org/abs/2612.06929) illustrate the importance of projecting survey errors along the directions used in inference. Their numbers are not input errors for this release. Our step and drift sizes are sensitivity choices. We combine no supernova compilations.

[Distance consistency tests](https://arxiv.org/abs/2604.19393) and [density reconstructions](https://arxiv.org/abs/2511.13666) ask related questions. The test here fixes one target and compares both full signs of the residual derivative in a specified background. [Different dark matter dynamics](https://arxiv.org/abs/2608.04763) can change the interpretation. The joint Gaussian calculation uses [Prékopa’s theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/) and [the Mehler expansion](https://dlmf.nist.gov/18.18#E28). See the [derivation and error bounds](JOINT-TEST.md).

## Terms and changes

The supernova product is explicitly provided for external cosmology analyses. We use the redshift coordinates, error estimates and covariance, check their redundant representations, remove a common offset and form new synthetic calculations. The explorer uses a redshift grid rounded to five decimal places, with the same classifications as the original. The [MIT notice in the source repository](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/LICENSE) concerns its software and documentation. We do not assign the same licence to measurement files. No source package, measured distance table, chains or release matrix is redistributed here. Readers can [supply the original files](checks/README.md#the-candle-forecast) for verification. No endorsement by the release teams is implied.

The [DR2 paper](https://arxiv.org/html/2503.14738v3) is marked [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected the redshifts and error summaries, changed the presentation order and calculated new covariance blocks and model comparisons. See the [DESI data policy](https://data.desi.lbl.gov/doc/acknowledgments/) and the [required acknowledgments](ACKNOWLEDGMENTS.md).

This note is intended for open access. The [GitHub research provision](https://docs.github.com/en/site-policy/acceptable-use-policies/github-acceptable-use-policies#7-information-usage-restrictions) applies to the use of public non-personal information. The v2.6 files and software of other projects are not redistributed here or assigned a new licence. Readers who want the release comparison can obtain the two files directly from the cited release. We make no claim of endorsement by DESI, Cobaya or the cited researchers.

## Unite and the unbinned forecast

The third edition uses the unanchored public design in [Camilleri et al., *Supernovae Unite*, v2](https://arxiv.org/html/2609.05053v2). Please also cite the [DES Collaboration's five-year supernova study](https://arxiv.org/abs/2401.02929), [Popovic et al., DES-Dovekie](https://academic.oup.com/mnras/article/548/4/stag632/8653925), and [Brout et al., Pantheon+](https://arxiv.org/abs/2202.04077). See the [authors’ bibliography](https://github.com/RyanCamo/Unite/blob/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/unite.bibtex) for the underlying surveys and methods. The measurements, corrections and error estimates are theirs. The synthetic histories, projection, decision rule, checks and interpretation of this comparison are our responsibility.

We used the [public distribution of 14 December](https://github.com/RyanCamo/Unite/tree/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD), its [measurement conventions](https://github.com/RyanCamo/Unite/tree/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/unite_data) and its [likelihood definition](https://github.com/RyanCamo/Unite/blob/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/SN-Unite_likelihood.py). The preprint’s availability statement refers to future acceptance. We checked the actual files and do not assert a particular publication status or production-code version. See [what was checked](UNITE.md). The [reader](checks/README.md#checking-the-unbinned-forecast) requires copies from the original source. We distribute no release matrix, survey rows, source code from Unite or claim to license them. This is open-access research on public, non-personal information under the conditions above. The DESI acknowledgments and source distinctions continue to apply.

[Hu et al.](https://arxiv.org/abs/2612.12937) discuss the sensitivity of low-redshift transitions to velocity assumptions. [Holme and Appleby](https://arxiv.org/abs/2612.06929) show how differently a bias correction can project onto cosmological parameters. The signed steps here are examples, not measured offsets. [Recent spline compression work](https://arxiv.org/abs/2605.19188) reports close agreement for particular model fits. [Mitra, Mukherjee and Kessler](https://arxiv.org/abs/2611.29894) study exact covariance factorization. Our question concerns worst-case power against two entire monotone families. Our quadratic basis uses the locations of the 22 physical knots from the Union3.1 product described above, together with a virtual origin and free constant. Only those locations set the basis. We neither combine the two supernova surveys nor reproduce their estimation pipelines.
