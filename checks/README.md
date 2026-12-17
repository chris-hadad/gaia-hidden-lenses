# Reproduce the distance comparison

[Distance guide](../README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Mathematics](../MATCH.md) · [Credits](../REFERENCES.md) · [Numerical accuracy](../ACCURACY.md)

Use the **cosmology** branch. From a fresh checkout, run the commands below in the directory containing this branch's top-level README. The calculation and tests use only the Python standard library, version 3.10 or newer. They make no network requests. The reference run used Python 3.14.8.

```sh
git clone --single-branch --branch cosmology --no-tags https://github.com/chris-hadad/gaia-hidden-lenses.git distance-example
cd distance-example
python3 -BS checks/replay.py
python3 -BS checks/test_reader.py
```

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

The first check uses Node's built-in modules and Python to compare the calculator with a separately integrated model. It tests controls and SVG coordinates, without simulating a complete browser layout. The plot command uses Matplotlib (reference version 3.10.8) and expects a new output filename. Font rendering and PNG bytes can differ across systems. Node, Matplotlib and Ruff are optional. The numerical replay uses none of them.
