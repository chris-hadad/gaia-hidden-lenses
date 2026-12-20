# What subtracting two velocities does

[Study guide](README.md) · [Try a spectrum](lines.html) · [A pair of difficult populations](DEPTH.md) · [Reproduce](checks/shifts/README.md)

Two stars several thousand astronomical units apart move very slowly around each other. A third star can orbit one member much faster. Its effect in a spectrum depends on which light the instrument uses.

We study a particular question. At a fixed mass, could we detect a 15% increase in wide orbital speeds? In all the experiments below the new gravity coefficient is 1.15 squared times the old one throughout the wide orbit. The extra close orbit remains Newtonian. We use artificial stars. This prescription is not a model of the entire Galactic field.

## What the observer receives

Keep the [first survey](SURVEY.md). At a fixed 150 parsecs and one solar mass, measure the relative position at zero and a relative sky velocity across years −2.75 and +2.75. Include the displacement of unresolved light. The position error is uniform in a disk of radius 0.02 AU. Select on its measured radius of 8,000–12,000 AU. Retain the two image and curvature flags and any velocity loss. No numerical value for a rejected velocity. The position remains available. The slope noise is 45 m/s per coordinate, realized by opposite endpoint errors.

On every eligible system, including those missing the first velocity, attempt three new relative sky positions at years 3, 9 and 15 and relative radial velocities at 3 and 15. A complete set has independent Gaussian errors of 50 microarcseconds per relative coordinate and 30 m/s per **relative** line reading. Each independent system has probability 0.8 of completion. Otherwise keep the original survey only and a loss flag. No new cut on the spectra or on speed. All measurements share the true trajectories. Assume exact distance, mass, perspective, parallax and frame corrections.

We give both line readings of a system the same unknown extra shift. Shifts can differ across systems. Only the reported velocities enter the principal comparison. Retaining a whole spectrum can expose other information, including whether the light comes from more than one star.

## Which velocity?

Let the inner mass ratio be q. Write v for the primary minus secondary velocity along the line of sight. All velocities here are in km/s. Relative to the inner center of mass the primary contributes mv and the secondary contributes (m − 1)v, with

```math
m=\frac{q}{1+q}.
```

With light ratio q to the fourth power the center of light moves at

```math
\left(m-\frac{q^4}{1+q^4}\right)v.
```

A spectral interval with lines from the primary alone could track mv. For a distinct third possibility take two absorption lines with Gaussian standard deviation 2.25 km/s after instrumental and stellar broadening. Use an area ratio equal to q cubed. Give the secondary a further fixed shift of 0.15 km/s. This **internal** shift changes the separation of the lines. It differs from a common translation of the whole spectrum.

Fit one Gaussian template of the same width with free amplitude. With infinite wavelength coverage and uniform weight, least squares maximizes the overlap. The fitted center is mv + wD, where D = 0.15 − v and

```math
K=\frac{D^2}{4\sigma^2},\qquad
w=\arg\max_x \left(e^{-Kx^2}+q^3 e^{-K(1-x)^2}\right).
```

Integrating the product of two Gaussians gives the factor 4 in the denominator. The maximum is between the centers. Reflection favors the half closest to the stronger component. On that half use the first solution of

```math
\log\frac{w}{1-w} - 3\log q - K(2w-1)=0 .
```

The left side is concave on (0, 1/2], approaches minus infinity at the left edge and is nonnegative at the right edge. At equal weights use the midpoint for K at most 2. For K above 2 it is a local minimum and two equal maxima remain. Choose the one nearer the primary to resolve the tie. Coincident centers simply give one line. The synthetic program adds Gaussian error to the answer. A noisy fit with an unknown number of peaks would need its own measurement model.

## One physical example

![Two template matches on a common velocity scale. Over twelve years the best fitted peak moves by 2,879 m/s while the center of light changes by 53 m/s.](lines.svg)

Split 0.6 solar masses into a circular pair with a 40-year period. Choose the luminous solution q ≈ 0.992536 that gives a 40 m/s chord speed of the center of light over 5.5 years before projection. Set the inclination sine to 0.98. In the first spectrum v is at its negative extreme. After twelve years, or 108 degrees, v has changed from about −7.199 to +2.225 km/s.

| What follows the motion | Change over twelve years |
|---|---:|
| Center of light | +52.9 m/s |
| Fitted spectral peak | +2,879.0 m/s |
| Primary alone | +4,694.0 m/s |

The two dates are on the same orbit, without noise or the wide motion. A separate constant added to both dates drops out of all three differences. **The differences still disagree.** The fitted peak can move much farther than the light centroid. For the faint alternative the center of light follows the primary much more closely.

At equal strengths the **template overlap** goes from one peak to two beyond a separation of √8 times the line width, or 6.36 km/s here. The **absorption profile itself** has two maxima beyond twice the width, 4.50 km/s. The overlap has an extra convolution with the template. Both transitions follow by checking the sign of the second derivative at the midpoint. Neither gives a detection threshold in noisy spectra. An unresolved image can still have a detectable companion in its spectrum. The variance of a blended line adds the term f(1 − f)D², with f the secondary fraction of the absorption area. That term changes by about −12.42 (km/s)² in the example. A width change can warn of contamination. It does not identify a translation applied to every wavelength. Instruments, stellar convection, rotation and which lines enter a fit all matter. See [sources](SOURCES.md).

## What is lost with a different constant for every pair?

For any finite number of systems, keep the full non-translating record and the **difference** of the two velocities on each complete system. This has the same best guaranteed power as keeping the two raw readings if both size and power must hold for **every vector of arbitrary real offsets**. This includes randomized tests and permits a different latent population under each gravity model.

Here is a direct argument. Write the mean without the shift as M. For any proposed full test, average its probabilities over independent offsets uniform on [−A, A]. A guarantee holding at every fixed offset also holds under this average. Now replace each shifted mean by a new independent uniform draw on the same interval. Given the unshifted record, the probability cost of that replacement, in total variation, is bounded by

```math
\sum_{i\ \mathrm{complete}}\min\left(1,\frac{|M_i|}{2A}\right).
```

This is the fraction of each interval not covered by its translate, added over coordinates. The expected cost tends uniformly to zero because the unshifted velocities have uniformly bounded first moments. Correlation between the mean, the difference and the sky record is allowed. The replacement test can operate with the reduced record alone. If its size is at most α + ε, multiply its rejection probability by α/(α + ε) for positive α. Let A grow. The opposite direction follows by ignoring the means.

The argument removes one origin per pair. With additional dates or line-shape measurements keep all the other invariant information. This proof does not apply unchanged to an absolute velocity cut, a known distribution of offsets, a finite allowed range or a single shift shared by all stars. A [different construction](SMALL-SHIFTS.md) treats **bounded** offsets.

## The direct wide-orbit signal left in a difference

A change in the wide radial velocity over twelve years is tiny. At projected radius t, the magnitude of the line-of-sight acceleration is at most

```math
\frac{2}{3\sqrt{3}}\frac{4\pi^2 d^2}{t^2}.
```

Maximize the component of inverse-square acceleration over depth. Throughout these readings the true wide projected radius stays above 7,990 AU. The upper speed factor d = 1.15 gives **less than 0.018 m/s** of drift. The noise of the difference is about **42.43 m/s**.

There is a stronger statement for the populations with independent reflection through the sky. Conditional on the remaining latent variables, keep the reflection hidden. It reverses this small drift but leaves the sky positions, selection and the independent inner contribution unchanged. Compare a drift of either sign and magnitude at most k in noise units to zero drift. The likelihood ratio of the symmetric normal mixture against a unit normal at x is exp(−k²/2) cosh(kx) at the endpoint. Its second moment is cosh(k²). Thus the probability change for **any** test on 800 independent reduced records is at most

```math
\frac12\sqrt{\exp(800 k^4/2)-1}<0.00000181,
\qquad k=\frac{0.018}{30\sqrt{2}} .
```

We used the product second moment, the Cauchy–Schwarz inequality and cosh(x) ≤ exp(x²/2). This comparison removes only the direct wide radial drift. The much larger change due to the inner motion can still help identify a biased sky velocity. [What works with refitted populations](POPULATIONS.md) · [When a different measurement is essential](DEPTH.md).
