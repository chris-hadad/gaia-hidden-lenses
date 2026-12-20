# How accurate must the calibration be?

[Guide](README.md) · [Experiment](EXPERIMENT.md) · [Optical proof](OPTICS.md) · [Checks](checks/README.md)

The shape of each point image is known in this calculation. A single unknown gain curve multiplies all the incoming spectra at each wavelength. The curve must stay within a specified distance of 1. It can vary arbitrarily with wavelength but stays fixed across passes. **Can any test reliably distinguish a pair of stars from the same pair with a third source in the middle?**

A test has to work when the true gain is anywhere in the allowed range. To challenge it, we can compare a pair with one possible gain against a triple with another. Each explanation assigns one internally consistent response to the camera. We also construct a test that protects against the entire family of gains.

## The numerical result

Take the synthetic Y-like profile in the [experiment](EXPERIMENT.md). Each neighbor lies one arcsecond from the center. Unless otherwise indicated use four passes, a maximum gain error of ±0.5% and a 5% false-alarm limit for one known location.

| Available light or changed assumption | Best guaranteed detection probability |
|---|---:|
| One repeat alone | 22.8% |
| All four passes | 56.6% |
| Four passes, T-like instead | 76.7% |
| Four passes, gain error at most ±0.471% | 80.8% |
| Four passes, gain error at most ±0.472% | 79.7% |

At the smaller false-alarm allowance in the [wide search](EXPERIMENT.md#error-budget), the gain limit for 80% falls between **0.379% and 0.380%**. These are tolerances on the whole curve. An average calibration residual does not establish one.

**A reference in the same camera.** Keep the ±0.5% limit. With exact transfer, four passes need a flat reference between 3.7 and 3.8 times the middle peak to reach 80% at a single location. At the wide-search allowance the crossing lies between 18.1 and 18.2 times the peak. One repeat alone would need between 38 and 39 times the peak in the wide search. These prices assume the same pixel noise even for the brighter source. Physical photon statistics, saturation and the availability of a suitable reference all matter.

At 20 times the middle peak and the wide-search allowance, exact transfer gives about 94.8% power. An additional mismatch of ±0.03% in each possible response gives 83.8%. At ±0.04%, it gives 78.3%. These are **additive** errors on the unit gain scale. A reference that can differ by the full ±0.5% brings no guaranteed gain. Either local response can coexist with a perfectly nominal reference response.

## From images to a bound

Divide each pixel by its noise standard deviation. The noise then has identity covariance. Let D be the smallest distance between the two sets of possible mean images. At false-alarm limit α the best guaranteed power is

```math
 \Phi(D-z_{1-\alpha}),
 \qquad z_q=\Phi^{-1}(q).
```

Here Φ is the standard normal distribution function. For a fixed pair of means this is the optimal one-sided normal test along the line joining them. Any test covering the full null family has to work for that particular null too. Thus **any feasible opposing pair** of distance U gives an upper bound by replacing D with U.

For a lower bound, choose a unit vector t. Project the observed pixels onto t. Reject when the result exceeds the **largest** possible null projection plus the normal quantile. The smallest possible alternative projection minus the largest null projection is a guaranteed separation L. Replacing D with L gives achievable power.

The two mean sets are convex because gain enters linearly. Their closures are compact in the finite pixel space. At positive minimum distance, the unit vector joining closest points separates both sets by that distance. This follows by taking the derivative of squared distance when either endpoint moves toward any point of its own set. At zero distance no test can guarantee power above its size. A randomized test ignoring the data attains that size. We use explicit upper and lower calculations, so the optimizer need not find the exact closest points.

For 80% power the required distance is 2.4865 for one test, or 8.2366 under the example allocation. For the four-pass Y-like case the distance is about **1.8108 to 1.8111**, with numerical bounds in the [results file](checks/bounds.json). The corresponding power lies between 56.58% and 56.61%. These widths describe numerical uncertainty in this one model. They omit uncertainty about the sky or camera.

## Checking every wavelength

Within detector row i let u be the two bright neighbors' combined pixel vector and v the central profile at peak flux. Both are in noise units. Let f be the middle spectrum divided by its peak. Let w be the normalized rectangular bandpass for that row. Write x and y for the gain deviations in the triple and pair, respectively. Each is a function of wavelength bounded in magnitude by e. The mean difference on that row is

```math
 d_i = v_i\int w_i f + \int w_i\big[x(u_i+fv_i)-yu_i\big].
```

For a unit direction t on the whole image stack define

```math
 A=\sum_i w_i(t_i\cdot u_i),\qquad
 B=\sum_i w_i(t_i\cdot v_i).
```

With no reference, the smallest signed projection is

```math
 L(t)=\int fB-e\int\big(|A|+|A+fB|\big).
```

The absolute values come from taking the worst sign of each unknown function. The sum over observations **precedes** the absolute value. This is essential when several pixels or passes measure overlapping wavelength intervals with the same gain.

For a reference, append its pixel vector r to u and zeros to v. Its extra response difference can be any function in the interval from −2b to 2b when each model allows mismatch b. This adds the following penalty to subtract from L.

```math
 2b\int\left|\sum_i w_i(t_{i,\mathrm{ref}}\cdot r_i)\right|.
```

For the upper bound use constant deviations on each interval cut out by bandpass endpoints and template knots. Quantize them to multiples of ten to the minus eleven. These give valid opposing curves, even if a still closer pair exists. Use their normalized residual as t. The lower calculation covers *all* bounded measurable gains, including variation inside the intervals. The integrands there are affine up to absolute values. Split at each sign change. The interval restriction only applies to the constructed opponent.

## A second lower bound

Relax the common gain assumption by giving each row more freedom. Write s for the center vector v times the band-averaged f. Use u here for the neighbor pixels alone. A row of the target patch has difference

```math
 c s-\delta u,\qquad c\ge 1-e,\qquad |\delta|\le 2e.
```

The same row of the reference has least possible residual norm equal to the reference norm times the positive part of the absolute gain difference minus 2b. Since all the light profiles are nonnegative we can take δ nonnegative when minimizing. We can also set c to its smallest value. Scaling c and δ down together keeps δ feasible and only decreases the reference penalty. The minimum row cost is therefore

```math
 \min_{0\le\delta\le2e}
 \left\{\|(1-e)s-\delta u\|^2+
 \|r\|^2\max(0,\delta-2b)^2\right\}.
```

These choices can be realized row by row with constant gains. Check the two quadratic pieces, their endpoints and their stationary points. Sum the minima and take a square root. This gives a second lower bound because the allowed family was enlarged. The same convex separation argument applies in that larger experiment. Use the stronger lower bound.

## Reproducing the comparison

[The checker](checks/check_bounds.py) rebuilds the stamps and bandpasses, verifies the gain and transfer envelopes, integrates the opposing curves and computes both lower bounds. It uses the Python standard library. It checks an explicit solution without repeating the search that found it. [Instructions and file formats](checks/README.md) · [Interactive comparison](blend.html)

This numerical optimization was a follow-up to a simpler constructed rival that matched total light at each wavelength. The closer fit uses the full pixel information. Both calculations use synthetic expected images. There is no new statistical sample in the second calculation.
