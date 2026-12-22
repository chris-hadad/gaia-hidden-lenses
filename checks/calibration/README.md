# Check the colour example and the published totals

[Study](../../CALIBRATION.md) · [Method](../../COVERAGE.md) · [Interactive example](../../calibration.html) · [Gaia guide](../../README.md)

Run from the top of the Gaia branch using Python 3.10 or newer. Only the standard library is needed. The files use UTF-8. No network or installation is required.

```sh
python3 -BS -W error checks/calibration/check.py
python3 -BS -W error checks/calibration/test_check.py
```

The first command checks an artificial pair of residuals and the [published counts](counts.json). It regenerates the [bar chart](../../calibration.svg) in memory and compares the embedded calculator data. Expect 563 misses with all 6,529 positions at a scale of 1.10, 428 without the active field and 458 without a detector alarm. These subsets overlap. The [six tests](test_check.py) include irrational points of contact, a failed fit, units, signs and an intermediate colour missed by three probes.

The [calculation](check.py) uses exact fractions. The function `misses` accepts the nine coefficients of one held comparison. They are the ordinary residual, its prediction error at scale one, three coefficients of the positive quadratic squared template norm, two of the held template loading and two of the training inner product. Use increasing powers of the colour coordinate. The second argument is the product of the scale and the interval cutoff. A return value of `True` means that both choices miss at every colour. Equality counts as covered.

In each group in `counts.json`, `plain` is the count outside the nominal 95% interval with **detector cuts and no telescope term**. The `best` row is the minimum possible with hindsight. The `tail` row is the corresponding minimum beyond five errors. Entries use the six supplied multipliers in order. `outside` excludes the only field where the ordinary telescope decision switched on in the main comparison. `quiet` requires a valid original detector comparison with no scatter warning.

For the [calculator](../../calibration.html), download the raw file and open it locally. Its first panel reads the aggregate table. The slider and curves use the artificial example. They illustrate the comparison and do not establish the bound between points.

**Reproduction limit.** The public files include no individual observations, star list, signed residual table, real sampling calendar or hidden data. The two artificial cases and the arithmetic on the supplied counts are reproducible here. The measured counts, full calibration and injection calculations cannot be independently recovered from the aggregates. See [how those results were checked](../../PROVENANCE.md#tenth-edition-22-december-2026-utc).
