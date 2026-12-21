# Reproduce the calculations

[Study guide](../README.md) · [Sources and contributions](../SOURCES.md)

The replay checks all four studies. For the fitted mission positions and motions, selection, and the optional numerical forecasts, see [the fourth study's guide](baseline/README.md). For the two velocity references, the measurements in depth, the four-position calculation and the optional numerical verification, see [the third study’s reproduction guide](shifts/README.md). For the physical minority comparison, the two constructed populations, the calibration failure and the optional full simulation, see [the second study's reproduction guide](companions/README.md). The instructions below retain the original directional experiments.

Unzip the [wide-pair study](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip). From the folder containing the main README, run the following commands with Python 3.10 or later. We tested Python 3.14.8. The checks need only the standard library, no server, installation, data files or network. The program prints its comparisons and raises an error if a required inequality fails.

```sh
python3 -BS -W error checks/replay.py
python3 -BS -W error -m unittest discover -s checks
```

The replay took about twelve seconds in one local test. Times vary. [The calculator](../motion.html) works separately in a browser. The links to other studies use the internet.

## What is checked

The [cosine demonstration](cosines.py) starts with a smaller standalone simulation of the same orbital mechanisms. Its four rows share random draws. It checks what happens when selection is applied to the sum of two velocities.

* [500 records](replacement.py) bounds two Gaussian integrals, the total variation distance of a more informative scalar experiment and the two binomial error probabilities. It checks both separation windows. [Derivation and error budget](../INTEGRALS.md).
* [Steady population](steady.py) checks the exact density crossing and the cost of excluding close passages. The closest-approach cut is imposed in **both** gravity models. [Derivation](../STEADY.md).
* [Integer intervals](bounds.py) enclose the equal-speed score moments. [Power](power.py) bounds the log moments, finite-sample approximation error and earlier sample sizes. In a block, the upper bound applies throughout the block. The lower value is for its right endpoint only. [Proof](../POWER.md).
* [Speed test](radial.py) bounds the Bessel factors, circle fractions and two concentration exponents. [Assumptions](../SPEED.md).
* [Clocks](clocks.py) computes the two outer speeds, inner support, reporting probability and first successful sample sizes. The angular probabilities use two numerical resolutions. The binomial check builds both distributions one trial at a time. [Two-epoch equality](../CLOCKS.md).
* [Correction](correction.py) checks the rational inequalities for period variation, clipping, displacement, conditional selection and variance. [Proof](../CORRECTION.md). For contrast, the clocks code simulates 120,000 eligible Newtonian pairs with a single fixed hidden mass ratio, 0.05. In that example the mean is about 0.0130 with Monte Carlo standard error about 0.00016, above the proposed 0.010 threshold. That is a numerical failure example outside the guarantee. Random draws and the last floating decimals can differ across Python versions.
* [Figure generator](figure.py) matches the static illustration and the 41 settings in the calculator, with five additional checks at higher resolution. The chart uses numerical probabilities. The [500-record bounds](../FIVE-HUNDRED.md) are deliberately conservative.

To print the SVG or the numerical array without changing any files, run

```sh
python3 -BS checks/figure.py --svg
python3 -BS checks/figure.py --table
```

The arithmetic checks assume the mathematical reductions in the linked notes. They cannot show that a telescope has these errors, that hidden companions have the stated distribution, or that an observational sample meets the restrictions. The uncertainty bounds in the 500-record example and the power calculation are separate from the resolution checks for the clock examples.
