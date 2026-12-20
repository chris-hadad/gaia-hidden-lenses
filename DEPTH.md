# When the best possible test loses the signal

[Study guide](README.md) · [What subtraction removes](VELOCITY.md) · [Proof of the orbit bounds](TURNING.md) · [Small offsets](SMALL-SHIFTS.md) · [Reproduce](checks/shifts/README.md)

Imagine looking at two orbits from the side. One pair has a greater separation along our line of sight. The stronger gravity in that model can compensate for its greater distance. The apparent paths can be close enough that **every** test fails a power target even after several independent new measurements.

At 800 independent eligible systems, the same one-solar-mass total, 15% faster wide orbits, 80% random completion and at most 1% false alarm, we obtain these limits.

| What the observer can use | Power in this construction |
|---|---:|
| Original survey, three new sky positions, two radial velocities with an arbitrary constant for each pair | **At most 4.03%** |
| Also an independent differential parallax with 5 microarcseconds of noise | At most 13.07% |
| Instead give the parallax measurement 3 microarcseconds of noise | At most 49.62% |
| Give it 1.25 microarcseconds of noise | **At least 96.93%** |

These are one-sided bounds. The last line uses one particular test. The table does not locate an exact minimum precision. The change of conclusion comes from measuring the missing depth. We do not know of a system sample with this coverage.

**Scope matters.** These are engineered, stationary populations. We choose the distribution of orbital orientations relative to our line of sight. The viewing directions are not isotropic. This is a limit on guarantees that allow those populations. It does not apply to the [specific isotropic model](POPULATIONS.md). No hidden companion is needed.

## Match a projected turning point

Use the same [record, errors and selection](VELOCITY.md) throughout. Draw R uniformly from 8,005 to 8,040 AU. In units R and T choose c uniformly from 0.40 to 0.42, initial depth z₀ from 0.09 to 0.11 and initial radial speed w₀ from 0.29 to 0.31, all independently. Define the length and time units using

```math
L_0=\sqrt{1+z_0^2},\qquad T=\frac{(R L_0)^{3/2}}{2\pi}\ \mathrm{yr}.
```

At speed factor d = 1 or 1.15, put

```math
L=L_0 d^{2/3},\quad z=\sqrt{L^2-1},\quad
\nu=\frac{z_0w_0}{L_0^2},\quad w=\frac{\nu L^2}{z}.
```

Start at (1, 0, z) with velocity (0, c, w). The dimensionless gravitational coefficient is L cubed. Thus the projected positions and velocities agree. So do the projected accelerations and their first derivatives, since the logarithmic rate of change of the true radius is ν in both laws. The actual depth and radial velocity are different. In physical units each system moves at the rate dictated by its own Kepler ellipse.

Randomly rotate in the sky. Randomly reflect the transverse and depth axes with independent fair signs. Draw **time** uniformly over the whole orbit. We never choose the phase in response to the measurement. To keep track of the full search cost, let the probability of generating this family in the parent be

```math
(1.70/\beta)^{3/2},\qquad
\beta=2-\frac{c^2+w^2}{L^2}.
```

Otherwise generate a 4,000 AU circular binary, which always misses the aperture. This is part of the artificial parent. The geometric probability is between 5.23% and 6.05%. Only an outside flag is available on failure. Its probability also counts in a comparison at fixed proposal count.

## From nearby paths to a limit on inference

The [change of phase and its checks](TURNING.md) show that both laws can be expressed at the same true projected position with almost the same density. We can use the same central position noise, cuts, orientations in the sky and completion flags. Keep all measured positions and reported velocities at their original precision. For each system the [translation argument](VELOCITY.md) allows us to remove the average of its two radial velocities. This step is justified by the requirement of protection against every vector of offsets.

Use squared Hellinger distance, one minus the integral of the square root of the two densities' product. Common latent variables can be revealed to bound the distance from above. Passing to what the survey actually records, including the speed cut, cannot increase it. For two Gaussian laws with identical covariance and a displacement of length a after dividing by the errors, the squared distance is at most a²/8.

The first velocity contributes less than 0.000000014 and the three new positions less than 0.00000749 on a complete record. The unobserved reflection reduces the contribution from the tiny radial drift further. With the phase cost and incomplete records included, a conservative single-system bound is **0.000006483**. From 16,000 independent original proposals, with only the outside flag on a miss, the corresponding power ceiling is 4.31%. The two denominators ask different questions.

For a single-record squared-distance bound B capped at one, the product affinity for n independent records is at least A = (1 − B) to the power n. Combining all observations into a single yes or no decision can only increase affinity. General randomized tests have the same property. At false-alarm limit α, the binary affinity gives a maximum power of one if A is at most √α. Otherwise it is bounded by

```math
\left(\sqrt{\alpha}\,A+\sqrt{1-\alpha}\sqrt{1-A^2}\right)^2 .
```

This bound concerns any use of the record, including the availability flags. It does not assume a particular estimator. Exact equality between the two populations is unnecessary.

## Put depth back

The differential parallax has **its own instrument and exposures**, independent of the preceding noise. In the tangent approximation a depth Z in AU produces this difference in microarcseconds at 150 parsecs.

```math
p(Z)=\frac{10^6 Z}{206264.806247\,(150)^2}.
```

At 4,000 AU the signal is 0.862 microarcseconds. Using the exact reciprocal distances symmetrically about 150 parsecs changes it by less than 0.000000004 microarcseconds. This small conversion effect says nothing about the error in a parallax fit.

Keep the random sign of depth hidden. Conditional on the other latent variables, drift and depth together have an equal mixture of two unit-covariance normal laws with opposite mean vectors after scaling by their errors. If the vector is a, the likelihood ratio against zero mean at x is

```math
R_a(x)=e^{-|a|^2/2}\cosh(a\cdot x).
```

The integral of the product of two ratios against the zero-mean law is cosh(a · b). Also each ratio is bounded below by its exponential prefactor. Divide the squared difference of the ratios by the squared sum of their square roots. Integrating and bounding cosh(a · b) below by one gives the squared distance bound

```math
\frac{\cosh(|a|^2)+\cosh(|b|^2)-2}
 {2\left(e^{-|a|^2/4}+e^{-|b|^2/4}\right)^2}.
```

Use the upper norm bounds from [the turn](TURNING.md), cap at one and include the probability of completing the readings. This gives the ceilings with parallax in the table. It would be wrong to reveal the sign as well in this calculation.

For the opposite direction, use the first 800 eligible members and count a hit when the package is complete **and** the absolute measured parallax difference exceeds 1.90 microarcseconds. Take the SD to be 1.25 microarcseconds. At year 9 the absolute true signal is at most 0.257 under ordinary gravity and at least 0.770 under the faster law. Gaussian tails give hit probabilities below 0.109253 and above 0.159469 respectively. **Require 109 hits.** Using the unrounded bounds, the binomial false-alarm probability is below 0.009939 and power exceeds 0.96930. A systematic error bounded by 0.1 microarcseconds on the same scale reduces the conservative power to about 58.5% after a change of threshold.

## The price of the prediction

Book all follow-up after the first survey ends at +2.75 years. Assume a distinct relative coordinate every half year from +7.25 to +10.75, alternating between opposite unit parallax factors. Each fit includes position, proper motion, quadratic drift and linear change in parallax. The squared length of the remaining parallax direction is 8 − 4/10.5. An ideal independent error of 3.45 microarcseconds per coordinate gives the required 1.25 on the fitted parameter. This is an error assumption on an ideal fit. No demonstrated instrument or true parallax factors are implied.

Attempt all **6,400** extra coordinates including later losses. The whole package returns with probability 0.8, independently per system. At the forecast stage we selected the largest qualifying error on an eleven-value menu. We then fixed the test and made one synthetic prediction. The draw included 7,364 geometric members out of at most 131,072 original proposals. The first 800 arrived at proposal 14,545. There were 635 complete sets and **124 hits**. No initial velocities were lost in these 800. The probability of a population shortage at that proposal cap is less than exp(−2,600) by the binomial lower-tail bound. The single draw illustrates the calculation. It does not estimate power.

[Why the estimates hold](TURNING.md) · [What if the offsets are small?](SMALL-SHIFTS.md) · [Different geometry and four sky positions](CHORDS.md)
