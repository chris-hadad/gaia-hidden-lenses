# A second measurement with an uncertain period

[Two positions](CLOCKS.md) · [Arithmetic](checks/correction.py) · [Overview](README.md)

The short and long chords see the **same** inner orbit. That dependence can hurt a screening test, but it also carries information. In a restricted extension of the [two-position experiment](CLOCKS.md), the product of the two measured velocities can correct much of the residual motion.

**Result.** Take any mixture of ordinary pairs with no hidden companion and pairs with the specified hidden motion. Allow any distribution of inner periods from 10.45 to 11.55 years, independent of the masses, phases and orientations within the hidden component. Keep its original mass-ratio law. There is a test at 2,048 independent first-pass successes with false alarm below 1% and power above 5/6. This is a sufficient count. The 55-pair calculation had exact period information. A more conservative guarantee does not tell us the minimum cost of period uncertainty.

## What to calculate

Use km/s throughout. Write Y and Z for the measured short and long velocities. Let L be the short speed limit at the measured midpoint, and use its direction as the R axis. Write s and l for the short and long **Newtonian** speeds before projection, both about 0.333. The measurement scale σ is 0.04, the first error disk radius and the second per-coordinate Gaussian standard deviation.

Set the whole score to zero if the length of Z exceeds 0.84. Otherwise use

```math
 U= Z_T^2-\sigma^2-\frac{l^2}{2}
  +\frac{2ls}{L^2}
    \frac{\mathbf1_{\{|Y|>0.43\}}}{1-(0.43/L)^4}\,Y\cdot Z .
```

Require the **mean** score to exceed 0.010 in squared km/s. Keep the zeros. No second screen changes the denominator.

The model gives L above 0.83 for every accepted pair. For an implementation that could receive other records, assign zero when L is at most 0.43, before forming any quotient, and clamp the final score to [−0.31, 0.895]. These safeguards leave the stated model unchanged. Without them the correction can grow arbitrarily large as L approaches 0.43 from above. They do not extend the 2,048-pair guarantee to arbitrary errors.

The indicator is important. No ordinary pair in this model can reach 0.43 even after the first error. Without the indicator and its normalization the correction would count part of ordinary orbital motion as a measurement of hidden motion. In fact the unmasked version would falsely reject ordinary Newtonian motion with probability above 94% for 2,048 such pairs. [Arithmetic](checks/correction.py). We found that failure while developing this extension.

To check that failure, put z equal to the absolute cosine of the viewing angle, uniform from zero to √3/2. Every ordinary pair in the window passes the speed cut. The unmasked dot-product term has mean (ls)² divided by the squared speed limit at 8,000 AU, times the mean of √(1−z²)(1+z²). The last mean is 5π/(12√3) + 9/32. The other terms cancel in expectation before clipping. The total mean after clipping exceeds 0.018. The standard deviation of the long square is at most 0.044. The dot-product term has standard deviation below 0.041 by bounding the first speed by 0.374 and the second raw squared speed in expectation by 0.334² + 2σ². Adding those deviations and allowing the negligible clipping error gives variance below 0.0073. The one-sided variance inequality puts rejection probability above 94%.

## Why it works

First calculate with the true outer midpoint and omit the 0.84 cap. For an inner period P put h = cos(πT/P) where T = 5.5 years. Then |h| < 0.083. The long hidden velocity is h times the short one by the double-angle formula. The short inner disk radius becomes

```math
 1.9 (P/11)^{2/3}\sin(\pi T/P).
```

It stays between 1.81 and 1.97. The entire first reporting disk remains inside the translated disk. Conditional on position, period and reporting, Y is uniform there, independent of the outer velocity and the first error.

Let a and b be the actual long and short outer speeds in the model being tested. With n the sky projection of their common unit direction and E and G the first and second errors,

```math
 Z=W+hY,\qquad W=(a-hb)n+G-hE .
```

The transverse component of n has second moment 1/2. On the disk, the mean of |Y|² above the mask threshold, with zero below it, is L² times the denominator of the correction divided by two. Thus the conditional mean of U is

```math
 \frac{a^2-l^2}{2}-h(ab-ls)
 +h^2\left(\frac{b^2}{2}+\frac{L^2+\sigma^2}{4}\right).
```

The term linear in h vanishes under the null. For ordinary pairs the correction is zero and the mean is just the first term. Conditional means can therefore be bounded uniformly before mixing.

## Checking the margins

The [rational checker](checks/correction.py) supplies the inequalities below. They include two deviations from the preceding ideal calculation.

1. **Actual midpoint.** The maximum photocenter offset times |h| is below 0.1 AU. An initial decision can change only in a 0.2 AU band around 4,000 AU or an annulus between the speed limits at R ± 0.1. The density of projected radius is R divided by 8000 √(8000²−R²). The conditional velocity density is at most 1 divided by π times 1.81² for hidden systems, with that product in the denominator. The annulus probability is therefore at most 6.25 (2π × 4.74047)² × 0.2 divided by 3999.9² × 1.81². Ordinary pairs have no midpoint drift. The first reporting probability is above 0.18. Dividing the sum of the two boundary probabilities by 0.18 bounds total variation between the two conditional laws by 0.00021. This follows by coupling on the intersection of the two acceptance events.
2. **Scores on the common part.** The sine of the direction error is at most 0.1/3999.9. This times |Z|² bounds the change in the squared transverse projection. The mask uses absolute speed, so it does not move. The coefficient multiplying the dot product varies like R/(1−dR²) with d fixed by the mask. Its derivative relative to the constant prefactor is at most 1.25. Together these cost less than 0.000026 per clipped score. Under either gate the non-Gaussian part of Z has length below 0.517. A cap violation requires Gaussian error length r above 0.323. Bound each lost raw moment through order two by the integral of 8(1+r⁴) over that tail. Since r² divided by 2σ² is exponential of mean one, the loss is below one billionth.

The clipped score lies in [−0.31, 0.895]. For the mean charge 1.205 or, conservatively, 1.21 times the total variation bound, plus the common-part and Gaussian errors. For the second moment use 0.895² times that bound plus twice 0.895 times the common-part error and the Gaussian tail.

### Variance calculation

At a fixed ideal position and period let A = a − hb, let v be the coordinate variance of G − hE and let k = 2ls. Expand U into the square of the transverse component of W, the terms linear in Y, the quadratic terms in Y and constants. The mask multiplier depends only on |Y|. Reflection and independence make the three variable groups uncorrelated.

* The variance of the first group is bounded by A⁴/8 + 2A²v + 2v² from the angular fourth moment and the error fourth moment, which is at most three times v².
* The mask normalization multiplier is below 1.08 when active. For j = 1.08k the linear group variance is bounded by

```math
 \frac{(2|h|L+j/L)^2(A^2/2+v)+(j/L)^2(0.75A^2/2+v)}{4}.
```

  This uses the two disk second moments L²/4 and the bound 0.75 on the squared line-of-sight cosine. Check the convex first coefficient at L = 0.83 and 1.18.
* The last group's range has width at most L²h² + j|h|. Add one fourth its square. Ordinary pairs require only the first group's bound with h = 0.

Add a quarter of the squared range of conditional means for arbitrary mixing. Charge the raw moment errors above, including at most 0.05 times the change in the mean for the change of its square.

| Law | Bound on mean | Upper variance | Upper centered deviation toward error |
|---|---:|---:|---:|
| Newtonian | below 0.0031 | 0.008 | 0.90 |
| Faster | above 0.0145 | 0.011 | 0.34 |

The means are also above −0.0003 and below 0.025. For a one-sided error use Bernstein's inequality with the corresponding mean gap g, variance bound v and centered bound B.

```math
 \Pr(\text{error})\le\exp\left(-\frac{2048g^2}{2(v+Bg/3)}\right).
```

The exponents in magnitude exceed 4.84 and 1.80. From 13,000 independent parents the probability of fewer than 2,048 successes is below 0.0001 by Hoeffding's inequality at retention 0.18.

## Where this still fails

Masking fixes ordinary pairs. **It does not fix an arbitrary hidden population.** The disk identity is essential. For example, a Newtonian population with a fixed inner mass ratio of 0.05 and period exactly 11 years has zero long inner velocity, but its short motion is no longer uniform in the recording disk. Now the dot product can give a spurious signal. A [direct calculation](checks/clocks.py) examines this failure. The correction is a demonstration of how much measurement assumptions matter. It is not a proposed test for Gaia data.
