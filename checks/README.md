# Reproduce the distance comparison

[Distance guide](../README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Mathematics](../MATCH.md) · [Credits](../REFERENCES.md) · [Numerical accuracy](../ACCURACY.md)

Use the **cosmology** branch. From a fresh checkout, run the commands below in the directory containing this branch's top-level README. The [third edition](#checking-the-unbinned-forecast) adds optional numerical dependencies. The first two editions’ calculations and tests use only the Python standard library, version 3.10 or newer. They make no network requests. The reference run used Python 3.14.8.

```sh
git clone --single-branch --branch cosmology --no-tags https://github.com/chris-hadad/gaia-hidden-lenses.git distance-example
cd distance-example
python3 -BS checks/replay.py
python3 -BS checks/test_reader.py
```

## Checking scatter

[Overview](../SCATTER.md) · [Power](../SCATTER-POWER.md) · [Selection](../SCREENING.md) · [Known and unknown components](../SHARED-TEST.md) · [Sources and credits](../SCATTER-SOURCES.md)

Start with **two ideal normal distributions**, without data files. From the root of the `cosmology` branch, run

```sh
python3 -BS checks/scatter/replay.py
```

This uses only the Python standard library. It checks the point where the two densities cross and computes how much screening can make them identical. For a true standard deviation 93% of the quoted one the loss is about .03510456 under arbitrary screening and .07 under the outlier restriction.

For **the screening chart alone**, use Python with NumPy and SciPy. The reference run used Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1 on Apple Silicon. No survey files needed. Use a fresh output path. Node and Matplotlib are optional for the last two commands.

```sh
python3 -B -W error -m unittest discover -s checks/scatter -p 'test_*.py'
python3 -B -W error checks/scatter/replay.py --screening > screening-grid.json
node checks/check_scatter.cjs screening-grid.json
python3 -B checks/scatter/figure.py reproduced-scatter.png
```

The [chart calculation](scatter/dial.py) assumes the reported rank of 2,815. It fixes 2,815 retained draws and evaluates 41 rejection probability limits per draw under both SD conventions, each with two screening assumptions. The [Node check](check_scatter.cjs) verifies the numerical bounds and displayed results. The [figure builder](scatter/figure.py) uses the embedded grid in [the offline chart](../scatter.html). Save the chart to disk to explore all the settings. Font and platform changes can affect the reproduced PNG.

For **full verification**, use the same four unmodified files and names as in [the unbinned instructions](#checking-the-unbinned-forecast). Follow [the source terms](../SCATTER-SOURCES.md#statistical-context-and-rights). Keep the input directory, called `raw` here, separate from the published files. No program downloads data. Use at least 4 GiB of available memory. Allow several minutes. Run each command in a fresh process.

```sh
python3 -B -W error checks/scatter/replay.py --inputs raw --json > scatter-results.json
node checks/check_scatter.cjs scatter-results.json
```

Omit `--json` and the redirection for the same numerical calculation with a short summary. The [verifier](scatter/reproduce.py) computes 14 groups using the earlier [authenticated readers](surveys/loading.py) and [geometry check](angle/survey.py). The acoustic pair checks consistency with the earlier study. Its error scale has no role in calculating dispersion. The supernova projection uses just two redshift coordinates, equality of two opaque fields in file order, and the supplied total precision. Neither an observed distance nor an individual measurement difference enters the calculations.

1. [Rank](scatter/contrast.py) and [sensitivity](scatter/profiles.py) should give 131, 221 and 2,815 dimensions after eliminating the stated unknowns. [Probabilities](scatter/tails.py) and [independent checks](scatter/precision_check.py) verify the critical counts. The 7% SD reduction needs at least 597 centered normal contrasts. With an unknown common scale in the specified reference experiment, the 2,815 contrasts need at least 734 independent reference coordinates.
2. [Two screening games](scatter/selection.py), [positive probability sums](scatter/independent.py) and [joint shift and rounding allowances](scatter/rounded.py) compare power at a fixed 5% false-alarm limit. Look for about 60.3% and 85.9% at 2% loss for the .93 ratio. The rounded, bounded-mean check gives a lower bound above 81.5% under the outlier restriction.
3. [The variance split](scatter/paired_solver.py) is regenerated in memory. [Both inequalities](scatter/trace_bound.py) must place the minimum shared contribution inside 157.76–157.81 standardized units. [Component checks](scatter/partial.py), [unknown variance losses](scatter/loss.py) and the [full-information comparison](scatter/oracle.py) test different questions. For the chosen split, the full-table ceiling from the independent inequality must be below 23.61% for a change restricted to the shared component.
4. [The result checks](scatter/verdict.py) concern calculations in the proposed experiments. The [history](../PROVENANCE.md#seventh-cosmology-edition-19-december-2026) describes failed and refined calculations. The path of the optimizer and the last digits can vary. Investigate any failure before relying on a reported bound. No passing computation validates a sampling model for the sky.

## Checking shared errors

[Overview](../NOISE.md) · [Held prediction](../MATRIX.md) · [Smallest shared fraction](../MINIMUM.md) · [Rotation](../ROTATION.md) · [Redshift response](../REDSHIFT.md) · [Numerical limits](../NOISE-PRECISION.md) · [Sources](../REFERENCES.md#shared-errors)

For a four-measurement example with **no survey input**, run this from the root of the `cosmology` checkout. It uses only the Python standard library.

```sh
python3 -BS checks/noise/replay.py
```

The comparison starts with variance 1/2. Its minimum shared fraction is 1/2. Two equally precise readings leave variance 2/5 and 1/2 respectively. [Why this works](../ROTATION.md#a-small-example). This example alone does not verify a number from the surveys.

For **the full calculation** put the four original files from [the unbinned instructions](#checking-the-unbinned-forecast) together in a separate directory, here called `raw`. Keep them out of version control. Check [the terms and credits](../REFERENCES.md#shared-errors) first. There are no automatic downloads. Run the commands in fresh processes with NumPy and SciPy. The reference environment was Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1 on Apple Silicon. Allow at least 4 GiB of free memory and several minutes, potentially much longer on other machines. The large optimization is single-threaded in the reference calculation.

```sh
python3 -B -W error -m unittest discover -s checks/noise -p 'test_*.py'
python3 -B -W error checks/noise/replay.py --inputs raw
python3 -B -W error checks/noise/replay.py --inputs raw --json > noise-results.json
```

The last two commands do the same computation. Run either. The final one saves detailed aggregate checks in a new file. The program authenticates the original survey summaries. It uses two redshift fields, equality of two opaque tokens, the error matrix and the acoustic design. No measured central value, individual contribution, group assignment, response row or fitted direction is reported.

1. [Prediction](noise/blocks.py) uses only the permitted cross rectangles in covariance space. Expect 83,220 tested entries, rank 40 and a failed .01% goal, with relative error near .002369 as a fraction. [Both inverse representations](noise/model.py) and [a lower bound on the best possible fit](noise/obstruction.py) are separate checks.
2. [The joint certificate](noise/certificate.py) works without a rank assumption on the shared covariance. [The optimized variance bound](noise/minimum.py) regenerates witnesses in memory. [A second check](noise/independent_bound.py) uses the supplied precision and exact small-block pivots. Both must place the minimum inside 12.608–12.612%. A search that stops at a different point must still pass both inequalities.
3. [Forecast](noise/comparison.py) reuses [the earlier numerical definitions](angle), [angle proposals](../proposals/angle) and [baseline checks](../proposals/noise/reference.json). It keeps both directions, the same turning target and the full nuisance space. At reliability .40 expect a lower bound above .8017 without the angle and .8052 with it. The adverse orientation keeps the original ceilings. [Response tolerance](noise/tolerance.py) checks bias and correlation errors.
4. [Four response models](noise/specific.py), [synthetic rivals](../proposals/noise/redshift.json) and [bounds after refitting](noise/price.py) check the extra redshift measurement. At reliability .90, [one test for the convex hull](noise/hull.py) must give a guarantee of at least .80004 with the angle, while the upper bound without it must be at most .79989. [Joint requirements](noise/joint_gain.py) and [direct integration](noise/diagnostic.py) check that narrow distinction.

[The verifier](noise/verdict.py) checks these directions of rounding. Last digits and the path of the optimization can vary across numerical libraries. Investigate a failed condition before using a result. No code here tests the physical calibration of an instrument.

Open [noise.html](../noise.html) offline. Optional checks use Node and Matplotlib. The first checks 1,092 combinations on the dial. The second also checks all the plotted guarantees against the full report. The last rebuilds the figure at a new path. Rendering may vary with fonts.

```sh
node checks/check_noise.cjs
node checks/check_noise.cjs noise-results.json
python3 -B checks/noise/figure.py reproduced-noise.png
```

## Checking the angle

[Results](../ANGLE.md) · [Model and source limits](../RULERS.md) · [Proof for free continuations](../HIDDEN-DISTANCE.md) · [Complete test](../SIGN-TESTS.md) · [Sharper test](../SHARPENING.md) · [Numerical limits](../ANGLE-PRECISION.md)

Start at the top of the `cosmology` checkout. **No survey files needed** for the first command. Use Python 3.10 or newer.

```sh
python3 -BS checks/angle/replay.py
```

This checks the rational distance enclosures and Gaussian tail inequalities behind the simulation result. It verifies the required covariance bounds with the paper uncertainties. Look for `tail` and `noise` both true. In both ruler calculations both margins should exceed 0.5 in drag units. The standard-library command alone does not check the released error matrix or establish a power bracket.

For **full verification** supply the same four original files as the [unbinned study](#checking-the-unbinned-forecast), with their original names, in a separate directory called `raw` here. Check [the source terms](../REFERENCES.md#the-microwave-background-angle) first. No program downloads them. Use Python with NumPy and SciPy. The reference run used Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1. Allow several minutes and at least 3 GiB free memory. Run in fresh processes as shown so the reader modules remain separate.

```sh
python3 -B -W error -m unittest discover -s checks/angle -p 'test_*.py'
python3 -B -W error checks/angle/replay.py --inputs raw
python3 -B -W error checks/angle/replay.py --inputs raw --json > angle-results.json
```

Use a new output name. The last two commands do the same calculation. The last gives the full aggregate output. The public verifier starts from [synthetic proposals](../proposals/angle) and the earlier [synthetic histories](../proposals/surveys/polished.json). It checks their implications, with no assumption that the original search converged. Numerical library differences can change the last digits. A failed bound, sign or rank check requires investigation.

* [Readers](surveys/loading.py) validate original inputs. [Survey geometry](angle/survey.py) checks axes, masks, groups and nuisance cancellation. [The model](angle/horizons.py) keeps both horizons. [Reintegration](angle/independent.py) uses a different integration variable, file order and whitening. [Upper bounds](angle/upper.py) include both searches and [bounded continuations](angle/bounded.py).
* [The first tests](angle/lower.py) and [the tighter comparison](angle/confirm.py) regenerate the contrasts from the design. Both have to cover every permitted rival. [Numerical checks](angle/accuracy.py), [stress cases](angle/stress.py) and [direct integration](angle/integrate_rule.py) test the implementation. Neither the sliders nor simulated frequencies certify the result.
* [Decision checks](angle/decision.py) enforce all 16 displayed ranges. Within each model, `none` omits the angle, `local` keeps the analytic target against local rivals, `global` keeps that target against global rivals, and `global-last` allows the target to keep falling in any way. The first comparison also bounds the free local case by the simulation argument, with an additional probability allowance below 3 times 10 to the minus 57. The printed rounding covers it. `sharper` replaces the first guarantee of 0.79863 in the `scaled-paper-local` case with a verified value above 0.80007. The ceiling is below 0.8013. For `integrated-release` the ceiling without the angle is below 0.7996 and the local guarantee with the specified target is above 0.8013.
* [Distance allowances](angle/distance_price.py) are about the target's permissible continuation. `bands` reports two positive bands and two adverse examples. The effects of scale, covariance and conditional angle errors appear under `upper`, including `prices` and `cross`.

Open [angle.html](../angle.html) offline. It displays the power ranges and integrates the permitted distances for the slope example. Node and Matplotlib are optional. The following checks use NumPy and SciPy for the independent interval calculation. The second Node command also compares to the full report. The figure command needs a fresh destination.

```sh
node checks/check_angle.cjs
node checks/check_angle.cjs angle-results.json
python3 -B checks/angle/figure.py reproduced-angle.png
```

The calculator checks cover 648 combinations of the two ruler laws, two uncertainty definitions, two choices of rivals and 81 slope settings. Each adjustment interpolates the two proposed nearer histories in density levels and parameters and recomputes their nearer contributions in [the example builder](angle/example.py). Those constants are embedded in the page. The browser integrates the unseen stretch at each selected slope.

When given the JSON report the Node check also recounts the [diagnostic batches](../PROVENANCE.md#fifth-cosmology-edition-18-december-2026). It treats each endpoint of a continued decline separately and compares each target frequency with the guarantee for the rule that generated it, including the first and tightened versions of the close case. The count checks reproduce the reference random streams. The power bounds do not depend on those frequencies.

## What runs without downloads

The independent solver should match all thirteen synthetic ratios to within 0.000000002. Inspect them side by side with `python3 -BS checks/independent.py`. In the first row only the volume combination is required to agree. In each of the next six rows both radial and transverse ratios must agree. The final collection in its JSON compares the gentler alternative.

The offline replay encloses the matter thresholds, the first and last interval obstruction, the logarithmic slopes required for exact agreement, and the one-extra-distance bound. It also checks separation in the rounded paper noise model and a gentler rival. Expect lower matter edges near 0.306335 and 0.308869 for twelve and thirteen ratios, and a thirteen-ratio slope requirement between 18.8810 and 18.8811. The paper calculation gives an upper power of about 6.59% for the gentler example. The primary release calculation gives a slightly different answer.

## Replay with the release covariance

The following links point to the original unmodified text files in [v2.6](https://github.com/CobayaSampler/bao_data/releases/tag/v2.6). After checking the [source conditions](../REFERENCES.md), save both with the indicated names in one directory, here called `raw`. Use the raw bytes rather than copying text from a rendered page.

| Original file | SHA-256 |
|---|---|
| [desi_gaussian_bao_ALL_GCcomb_mean.txt](https://raw.githubusercontent.com/CobayaSampler/bao_data/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt) | `9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585` |
| [desi_gaussian_bao_ALL_GCcomb_cov.txt](https://raw.githubusercontent.com/CobayaSampler/bao_data/b7b8a36e9bccb063081f811f323cada21ab5fbdd/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt) | `252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509` |

```sh
python3 -BS checks/replay.py --release raw
python3 -BS checks/replay.py --release raw --json
```

The second command prints the detailed bounds and decision weights. The reader rejects changed file bytes, unexpected labels, the wrong order or an incompatible covariance. In the file named `mean` only the redshift and measurement type are used. No central value is converted to a number. The primary result is a forecast against one synthetic target.

Check the following signals in the output.

- For six ideal pairs with the release metric, the best increasing-family distances lie near 0.370711 and 1.021143 at the two matter floors. An independent 0.30 fixed-coefficient diagnostic gives about 2.990325.
- With the first two redshift windows overlapping and the volume row included, the required precision factor is between 218.58 and 218.8 in the unshifted case.
- With 0.5% uncertainty in the inverse present rate and independent matter SD 0.00225, joint power is between 87.48% and 88.19%. For the synthetic coupled ruler it is between 90.15% and 90.81%. The proofs state exactly which covariance and noise assumptions are needed.
- A zero exit means the numerical checks passed. It cannot establish a bound on the actual survey's response to a rapidly changing expansion rate.

## What is supplied and what is recomputed

The JSON files in [proposals](../proposals) contain synthetic counterhistories, score choices and trial multipliers. These are inputs to a verifier. You do not need to repeat a nonlinear search. Rounded upper distances and power ceilings attached to a history are checked again against integrations and the actual quadratic form. A decimal in quotes specifies that decimal, avoiding binary conversion of a proposed coefficient.

- [linear.json](../proposals/linear.json) lists ordered density levels and observed score vectors. [geometry.py](geometry.py) encloses the score over the full increasing family. [linear.py](linear.py) also checks the common-offset removal and linear windows.
- [single.json](../proposals/single.json) contains 45 complete histories for the thirteen-coordinate noise model. Point and interval levels alternate, starting with the first interval unless a point at zero is explicitly measured. Insert BGS and any additional node in redshift order. [variants.py](variants.py) implements that ordering. P means an inverse present rate, R a radial height, T a transverse integral divided by redshift. The digits give hundredths in redshift. The exact-P comparison holds the present rate exactly. [early.json](../proposals/early.json) supplies four low-redshift score directions.
- [windows.json](../proposals/windows.json) gives the strictly ordered starting levels used for an exact repair and the separate volume-inclusive rivals. [windows.py](windows.py) verifies the lower bound using ordered derivative ratios, corner checks and interval bounds between knots.
- [paired.json](../proposals/paired.json) contains the decreasing-side score vectors and two-rival inputs. [calibrate.py](calibrate.py) and [joint.py](joint.py) check the entire nuisance domain with support inequalities. [duality.py](duality.py) verifies the reverse power bound by a likelihood inequality. In the paired scores the physical rate or average is in reference units. In the rival distance calculation it is scaled by the fixed conversion K on both signal and noise. The standardized result is unchanged.
- [analytic.py](analytic.py), [bounds.py](bounds.py), [edges.py](edges.py), [slope.py](slope.py) and [one_more.py](one_more.py) contain the integration, interval, endpoint and whole-redshift calculations. [test_reader.py](test_reader.py) includes sign, identity, limiting-curve and failure cases.

## Figures and optional checks

Download [distances.html](../distances.html) and open it in a browser. All calculations are local. The model definitions and two numerical plateaus are embedded. The independent calculation of the parameters does not need a browser.

```sh
node checks/check_reader.cjs
python3 -B checks/figure.py reproduced-distances.png
ruff check --no-cache checks
git diff --check
```

The first check uses Node's built-in modules and Python to compare the calculator with a separately integrated model. It tests controls and SVG coordinates, without simulating a complete browser layout. The plot command uses Matplotlib (reference version 3.10.8) and expects a new output filename. Font rendering and PNG bytes can differ across systems. Node, Matplotlib and Ruff are optional. The acoustic numerical replay uses none of them.

## The candle forecast

[Results](../FORECAST.md) · [How to interpret the measurements](../CANDLES.md) · [Proof for all subsets](../SUBSETS.md) · [Credits and limits](../REFERENCES.md#relative-supernova-distances)

Start with the offline computation. Python 3.10 or later and the files in this branch are enough. The numerical code makes no network requests. Run these commands from the root of the cosmology checkout.

```sh
python3 -BS checks/candle_forecast.py
python3 -BS checks/test_candles.py
```

The first command checks all 8,855 patterns of outer indices using [a grid rounded to five decimal places](../proposals/candles/rounded.json). The [verifier](subsets.py) uses interval arithmetic to check the root brackets and classify all 4,194,303 nonempty sets. Expect 327,695 exact matches, 3,866,608 exclusions, only two excluded triples and 860 minimal four-knot exclusions. The two longest matching sets have 16 points. The [between-knot checks](response.py) use model curves only. Add `--json` for the complete census, example inequalities and signed margins.

### Full calculation with the two releases

Use the two original DESI files from [the acoustic replay](#replay-with-the-release-covariance). Add the two unmodified [Union3.1 / UNITY 1.8 files](https://github.com/rubind/union3/tree/850dab25cead339ba6c5355abca96529697b59a2/data_release/union31_unity18_binned_mu) to the same directory. Check the [source conditions](../REFERENCES.md#terms-and-changes) first. Save the files using their original names. The script checks SHA-256 on the exact bytes, including line endings.

| Additional input | SHA-256 |
|---|---|
| [mu_binned.ecsv](https://raw.githubusercontent.com/rubind/union3/850dab25cead339ba6c5355abca96529697b59a2/data_release/union31_unity18_binned_mu/mu_binned.ecsv) | `170b6cb9614dfdd0edd44665ce7e72c19c87269263669e46eb796cf43a102b00` |
| [mu_mat.fits](https://raw.githubusercontent.com/rubind/union3/850dab25cead339ba6c5355abca96529697b59a2/data_release/union31_unity18_binned_mu/mu_mat.fits) | `40932c1734b78d09ec0fd057fd19f1e3e78f53ceeed33e10258e16753a36982f` |

```sh
python3 -BS checks/candle_forecast.py --inputs raw
python3 -BS checks/candle_forecast.py --inputs raw --json
```

Allow a few minutes. The [reader](release_knots.py) skips the measured magnitudes, checks the shared run and verifies that the covariance and precision describe the same design. It uses the actual redshift decimals for this run. It also verifies that the compressed list of excluded triples and quartets agrees exactly with the rounded grid. The full run prints the power brackets as probabilities. The .00225 matter reading and fixed ruler should give **0.778858713 to 0.783007992**. The varying ruler in the two-density experiment should give **0.793895746 to 0.797334527**. The default calculation alone does not verify the noisy results.

The [inputs to the verifier](../proposals/candles) are synthetic histories and chosen test directions. Choosing a suboptimal proposal could widen a bound. The verifier checks the original inequalities without assuming convergence of an optimizer.

* [Single rivals](candles.py) use effective levels for intervals and measured heights in redshift order, including the height inside the volume ratio. No separate height is inserted at a candle-only knot. The `average` sensitivity adds the internal midpoint positions to this order. The measurement threshold, offsets and normalization checks are described in [the measurement note](../CANDLES.md).
* [Two-rival ceilings](mixture.py) use a common target and any two admissible means. The upper endpoint of `dual` bounds power. Its lower endpoint is a bound on the numerical expression only.
* [Rising](layers.py) and [falling](falling.py) scores produce upper bounds over entire portions of the two nulls. [The joint check](wedge.py) certifies their application in a single rule, including tails, calibration and step changes. The reported `lower` value is the power guarantee. [Proof](../JOINT-TEST.md).
* [Changing one block](one_block.py) multiplies one set of standard deviations by the indicated retained fraction. In the main price calculations `f` instead divides the standard deviations. [The systematic limit](bias_limit.py) concerns errors that can change separately at every knot. It differs from a common offset, a free drift or a step.
* [Alternative error laws](additional.py) are checked separately. A name like `shared-rho--0.2` denotes a correlation of minus 0.2 in the coupled ruler model. Compare the [known correlations and unknown steps](../CORRELATION.md). Each test uses its own design assumptions.

### Explorer and power figure

Save [candles.html](../candles.html) and open the saved file locally. It uses the rounded grid and computes each selection with Simpson integration and bisection. It carries no survey distance values. For the optional checks run

```sh
node checks/check_candles.cjs
python3 -B checks/power_figure.py reproduced-power.png
```

The Node check compares every pattern with the digest of the decimal classification, verifies the displayed counts and exercises the controls. The Matplotlib script recreates [the chart](../power.png) from the [six forecast bounds](../proposals/candles/figure.json). The full numerical run checks all six chart rows. File bytes can vary with the plotting environment.

## Checking the unbinned forecast

[Comparison](../UNBINNED.md) · [Three contrasts](../THREE.md) · [Source conditions](../REFERENCES.md#unite-and-the-unbinned-forecast) · [Precision](../PRECISION.md)

**Without survey files** you can reproduce the single-pair calculator using the standard library with Python 3.10 or later. The default command evaluates a quadratic at four uncertainty levels. It does not check the full power bounds. The optional Node check covers 186 displayed values.

```sh
python3 -BS checks/unbinned/replay.py
node checks/check_compression.cjs
```

For the full calculation use a Python environment with NumPy and SciPy. The reference run used Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1. Keep local inputs separate from any published checkout. Use the two [v2.6 acoustic files](#replay-with-the-release-covariance) and the two additional files below, all together in the folder called `raw` here. The Union3.1 measurements are unnecessary for this calculation. Check source conditions before downloading. Save the original bytes with their original names. No program here fetches them.

| Unanchored input at the checked revision | SHA-256 |
|---|---|
| [Unite_COSMO_HD.txt](https://raw.githubusercontent.com/RyanCamo/Unite/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/unite_data/Unite_COSMO_HD.txt) | `97b0430cd37d5c417d33b40f02f4b5ef3d7f2ef926d500b2c373e527916962b8` |
| [Unite_COSMO_covtot_inv_000.npz](https://raw.githubusercontent.com/RyanCamo/Unite/432f1dfd0338c714440b4dd3ee2d799de1e35988/3_DATA_AND_LIKELIHOOD/unite_data/Unite_COSMO_covtot_inv_000.npz) | `26f60bf49e932f35ae3f2a5ff4ae81088b0d4bb1123178040eba2ea1f886c1c1` |

```sh
python3 -B -m unittest discover -s checks/unbinned -p 'test_*.py'
python3 -B checks/unbinned/replay.py --inputs raw
python3 -B checks/unbinned/replay.py --inputs raw --json
```

The first command runs synthetic tests. The latter two perform the same full check, printing either the headline numbers or the detailed output. Allow a few minutes and at least 2 GiB of available memory. The calculation uses dense double-precision arrays. Differences in numerical libraries can change last digits. Expect the three-contrast lower bound near 0.81127, the refined upper bound near 0.82492, the spline ceiling near 0.78557 and the ceiling above redshift .10 near 0.77644.

- [Input checks](unbinned/audit3.py) verify the file layout, equality groups, masks, both covariance axes and ranks. The [table readers](unbinned/fixed.py) skip the actual brightness measurements.
- [Synthetic proposals](../proposals/unbinned) specify histories and test choices. [Reintegration](unbinned/independent.py) checks 108 rivals, 276 fixed comparisons and 12 likelihood bounds. [Upper checks](unbinned/projections.py) use a third basis and additional numerical allowances. The `single_caps` field in `independent` uses the recalculated one-rival probabilities with rounding allowances. The JSON keys `upper`, `improved` and `recheck` distinguish the initial, joint and further rival choices.
- The [signed scores](unbinned/rule.py) and [acoustic bound](unbinned/rising.py) give the cut and bias results under `guarantees`. In those keys `near` retains redshifts above .0233, `middle` above .10, `low` below .85, `first` one row per key and `all` the full sample. The two numbers after the compression label are the allowed signed radius and the extra random SD, respectively. `plus` adds one step direction.
- [Three contrasts](unbinned/certified.py), [ordered levels](unbinned/layers3.py) and [joint thresholds](unbinned/joint3.py) supply the separate `step` result against an unrestricted jump. Check `boundaries` for the direct verification of 740 maximum probabilities and `budget` for conditioning and arithmetic diagnostics. The reader checks proposed inequalities. It does not repeat the search or the simulation.
- [Calculator constants](unbinned/calculator.py) are regenerated and compared with the supplied values. Open [compression.html](../compression.html) locally to change the step allowance. With Matplotlib installed, `python3 -B checks/unbinned/figure.py reproduced-compression.png` regenerates the printed bounds figure. Use a new output filename.

## Checking the survey comparison

[Results](../SURVEYS.md) · [Repeat geometry](../REPEATS.md) · [Calibration bounds](../CALIBRATION-PRICE.md) · [Decision rule](../SURVEY-TEST.md) · [Numerical limits](../SURVEY-PRECISION.md) · [Source terms](../REFERENCES.md#survey-calibration-and-repeated-candidates)

**Without survey files**, the standard-library example recomputes the two individual and joint power ceilings from the proposed geometry for nine designs. The first design gives about 93.41%, 82.31% and 78.07%. This checks the likelihood calculation only. It cannot establish that the two histories or the survey pairs have those properties.

```sh
python3 -BS checks/surveys/replay.py
```

Save [surveys.html](../surveys.html) and open it locally. The first panel shows seven precomputed counts. The second evaluates the single-rival and two-rival bounds as you move the false-alarm limit, using fixed comparison weights. It displays the smallest of the two single bounds and the joint bound for the third bar. A higher ceiling alone does not prove achievability.

**Full verification** needs the four original files in the [unbinned instructions](#checking-the-unbinned-forecast), in one folder called `raw` below. The reference environment was Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1. Use at least 3 GiB of available memory. Allow several minutes. No program downloads inputs or fits any recorded brightness.

```sh
python3 -B -W error -m unittest discover -s checks/surveys -p 'test_*.py'
python3 -B -W error checks/surveys/replay.py --inputs raw
python3 -B -W error checks/surveys/replay.py --inputs raw --json > survey-results.json
```

The first command runs 28 synthetic tests, including singular repeat differences, an offset that nearly disappears after averaging, shifted columns, omitted covariance axes and a false threshold. The next two perform the same full calculation. The final command gives detailed aggregate output. Use a new output name for any results you want to retain.

| Verified quantity | Expected value |
|---|---:|
| Power guarantee and ceiling with 20 free shifts | 0.778107 and 0.780689 |
| Ceiling given perfect repeat-linked offsets | 0.789112 |
| Number of successful pair choices at 0.072 mag | 2 of 190 |
| Smaller guarantee on those two | 0.800135 |
| Largest ceiling among the other choices | 0.799900 |
| Largest ceiling at 0.080 mag | 0.799850 |

The displayed bounds round outward. Small changes in final digits can depend on numerical libraries. Use the threshold checks in [verdict.py](surveys/verdict.py). The exact classification concerns the fixed, hypothetical error model. It should not be generalized to uncertain measurement responses.

1. [The readers](surveys/equality.py) authenticate the two unanchored products and use the redshifts and local equality of candidate and survey tokens. [Geometry](surveys/geometry.py) verifies offset rank and masks. [A separate decomposition](surveys/repeat_value.py) puts the same pair through all three ways of handling repeats.
2. [The rival check](surveys/independent.py) uses scale factor and covariance whitening. [The test construction](surveys/certificates.py) uses [synthetic choices](../proposals/surveys/choices.json), support over all ordered levels and a [three-face Gaussian test](surveys/corner.py). [Direct integration](surveys/boundary.py) checks the probability cuts. [Stress tests](surveys/stress.py) use synthetic histories and Gaussian draws.
3. [The pair census](surveys/census_links.py) covers all unordered pairs. [Independent verification](surveys/audit_prices.py) refits each at two precisions in the augmented measurement space. [Pricing](surveys/pricing.py) also covers one arbitrary normalized difference of weighted averages. The remaining proposal files specify feasible histories, forecast settings and reference calculations. No saved optimizer success flag is required as evidence.
4. The calculation checks a fixed set of proposed adversaries. It regenerates the test coefficients and some small nuisance fits. A failure of an optimization or a numerical condition must be investigated before using that result. The `stressed` group is diagnostic. The `lower` and `upper` groups carry the two directions of the principal power bounds. The `prices` and `links` groups address the extra measurement. The `geometry` and `repeats` groups concern the existing measurement.

Optional checks use Node and Matplotlib. The first verifies all 513 displayed values and the seven settings, the second also checks the counts against the full verification above. The figure script needs a new output filename.

```sh
node checks/check_surveys.cjs
node checks/check_surveys.cjs survey-results.json
python3 -B checks/surveys/figure.py reproduced-surveys.png
```
