# Reproduce the infrared calculation

[Guide](../README.md) · [Experiment](../EXPERIMENT.md) · [Proof of the bounds](../CALIBRATION.md)

Use Python 3.11 or later. From the root of the unzipped branch run

```sh
python3 -BS checks/replay.py
python3 -BS -m unittest discover -s checks -p 'test_reader.py'
```

The reader uses the standard library. It needs no service, account, package installation, survey files or network connection. The first command rebuilds the artificial pixel experiment and checks all 28 numerical bounds. The second exercises malformed inputs, equality, contrary cases and the displayed results. The asset check reads UTF-8 text with universal newlines. It tolerates floating-point differences of up to 1 part in 100 billion or 10 to the minus 22 in absolute units, while checking case order and every 80% decision. [The standalone calculator](../blend.html) has all its numerical data embedded.

## What is checked

* [design.json](design.json) defines the camera and the two spectra. Wavelengths are in microns. Each band gives lower and upper edge, resolving power, adopted optical width and pixel noise. [The experiment](../EXPERIMENT.md) specifies every sample.
* [bounds.json](bounds.json) gives each case and its two bounds in noise units. T and Y name the two synthetic shapes. 1 and 4 refer to one repeat and all four passes. The trailing number for those cases is the center-to-neighbor distance in arcseconds. The gain, reference, repeat and transfer cases change the nominated error limit or reference under the Y-like model. Use the numerical fields in each record for units and values. The reference brightness is relative to the central peak. Gain and mismatch are fractions of a unit response.
* [gains.json.gz](gains.json.gz) is a gzip-compressed JSON object containing the opposing responses. Its uncompressed SHA-256 is recorded in `bounds.json`. At each key, divide the integers by 100,000,000,000. The first row gives the triple's gain deviations and the second gives the pair's. When present, the third gives the difference in extra reference offsets. Half that difference on opposite sides is feasible. The interval boundaries are the increasing union of all row bandpass endpoints and all spectral knots. Zero-weight gaps are retained.
* [check_bounds.py](check_bounds.py) reconstructs square-pixel integrals from error functions, accumulates the mean images by definite integrals and evaluates the worst projection by a sweep of bandpass edges. It checks the feasible upper distance, the projected lower bound, a second row-wise lower bound and their reported maximum. It requires agreement within 0.0000005 noise units and checks both gain envelopes. No exchange of sky or calibration files.
* [replay.py](replay.py) checks case identities, opposite decisions across the quoted thresholds, the search allocation, the exact convolution identity on rational examples, all plotted values and the static figure. [draw.py](draw.py) prints the SVG to standard output. `python3 -BS checks/draw.py data` prints the data block for the standalone calculator.

## Why there is no optimizer dependency

The search for the witnesses used projected accelerated steps in the interval variables. Start the triple at the smallest gain and try to offset the extra light with the pair, clipping its gain to the allowed interval. Minimize half the squared distance between the image stacks. For a diagonal step bound use the row sums of absolute entries of the quadratic's Gram matrix. Take the reciprocal step in each nonzero coordinate and clip to the gain box. Check both bounds during iteration. Save a feasible point with a small gap and round its coordinates to the stated grid.

The **evidence** is the pair of predictions and their separation from a test valid over the whole class. Any other optimizer or hand construction giving the same inequalities would do. The checking program never assumes convergence or uses the iteration count to justify a bound. The reported intervals are numerical calculations with independent checks, without formal interval arithmetic. The replay verifies the supplied results. It does not estimate telescope performance.

To inspect one case, run `python3 -BS checks/check_bounds.py` and look for `Y4-1`. Its lower and upper distances should be about 1.81077 and 1.81109. [The normal probability calculation](../CALIBRATION.md#from-images-to-a-bound) turns them into the two power bounds.
