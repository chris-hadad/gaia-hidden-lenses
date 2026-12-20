# Reproduce the companion comparison

[Study guide](../../README.md) · [Measurement model](../../SURVEY.md) · [First-edition checks](../README.md)

The comparison uses no stellar observations. Two tables specify the adverse pair, and a 99-entry table specifies how to score the new visits. The [choices](choices.json) are fixed inputs, including full probabilities and the multipliers for the population bounds. There is no need to repeat the search that found them. The [summaries](results.json) can be checked at two levels.

## Check the bounds

From the top of this study with Python 3.10 or later, run

```sh
python3 -BS -W error checks/replay.py
python3 -BS -W error -m unittest discover -s checks
```

This needs only the standard library. [Evidence](evidence.py) integrates the two original occurrence laws, checks both geometric caps, prices the continuous independent test, computes the confidence charges and first-survey ceiling, and verifies the failed and repaired calibration. [Reference arithmetic](anchor.py) sums binomial weights outward from the mode and bounds the reference error over the full continuum between tested offsets. These commands use the stored simulation summaries. They do not regenerate the orbit draws.

## Recreate the summaries from the choices

The interactive [companion calculator](../../companions.html) uses the same probabilities. From the study root, run `python3 -BS -m checks.companions.display --svg` to print the graphic or use `--table` for its inputs.

The longer calculation uses NumPy. It was tested with Python 3.14.8 and NumPy 2.4.3, one numerical thread. Use an environment with NumPy already available. These commands run locally and do not contact a network.

```sh
python3 -B -W error checks/companions/simulate.py --spot
python3 -B -W error checks/companions/simulate.py --full
```

The first checks small cases without certifying the reported prices. The second takes several minutes on the machine tested. It generates all six calculations in memory and compares them with the stored summaries. Use `--json` instead to print the five main calculations, and `python3 -B -W error checks/companions/robustness.py` to print the [additional control](offsets.json). Different NumPy versions or math libraries can change the pseudorandom stream, boundary decisions and final decimals. Keep a mismatch visible and investigate it. No seed search or automatic retries.

| Calculation | Size and seed | Checked quantity |
|---|---|---|
| [Geometric cap](parents.py) | 8,388,608 proposals, 41305004 | For each world, mean of admission times (hidden indicator − 0.20), integrating the type draw. Width one for Hoeffding. The enlarged proposal annulus also gives weighted totals for all systems and hidden systems that pass the speed cut. |
| [Independent hidden motion](parents.py) | 8,388,608 proposals, 7302457 | For each of 129 amplitudes, count full hits and rejections eligible for the 0.81 coin. [Continuous extension](../../INDEPENDENT.md). |
| [Coupled hidden motion](integral.py) | 5,120 large, 32,768 medium and 327,680 small batches, 41305001–41305003 | Three clipped loss terms including the two excesses. [Unbinned method](../../OVERLAP.md). |
| [Follow-up](visits.py) | 4,194,304 proposals, 5007601 | Sum the maximum adjusted cost at each orbital node at 33 offset values. [Projection and reference](../../FIVE-VISITS.md). |
| [Incorrect zero point](simulate.py) | 4,194,304 proposals, 8800183 | One all-ordinary control with the common shift of +100 m/s. Charge 0.001 for a one-sided lower bound on its hit probability. |
| [Pair-specific shifts](robustness.py) | 2,048 surveys of 800, 9542731 | Compare the same observations under no offset, one common shift and independent Gaussian shifts fixed within each pair. Charge 0.001 for the lower bound on false alarms under the last model. |

The [model](model.py) defines true and measured coordinates. The two signed velocity directions are integrated in the Gaussian calculation. The line projection uses explicit reflection so that a positive instrument offset cannot be confused with selecting a preferred sign of the depth.

## What is certified

The orbit clocks, probability arguments and measurement assumptions are given in the linked notes. For the headline comparison the numerical error allowances are 0.001 for the independent rule, 0.003 for the three loss terms, 0.0005 for the two population caps and 0.00132 for the reference grid. Including the two biased controls at 0.001 each gives **0.00782** in total. The bounds thus have simultaneous Monte Carlo confidence of at least **99.218%**, assuming independent pseudorandom trials as specified. Shared draws across alternatives do not increase the number of independent systems. These numerical allowances are separate from the 1% false-alarm probability for a proposed observational test. The designs are alternatives. Trying all of them on one real survey would require a new search-wide calibration.

The numerical tolerances are checked floating-point allowances, not a formal interval proof of the complete programs. Separate development checks used direct projected positions, both light components, different orbital solvers, explicit padded Gaussian sums and two binomial calculations. This reader provides the selected witnesses, their validation and the derivations. It does not rerun every training comparison. No verification here establishes a real sample, Gaia response, hidden-companion fraction or gravity law.
