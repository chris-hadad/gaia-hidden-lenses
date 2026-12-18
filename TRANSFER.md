# What physical accuracy could change the verdict?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Forecast](ANGLE.md) · [Input status](RULERS.md#what-was-compressed)
· [Conditioning and adverse means](RIVALS.md)

There is no verified repeated-sampling response for the three
early coordinates on these histories. We can still specify what
a calibration would have to control. The following are examples
of **sufficient** accuracy, not measurements of the errors or
necessary precision thresholds.

## Two different horizons

The target's comoving distance to the photon epoch in the
analytic example is 13,618.66 Mpc. The scaled ruler model
sets the logarithmic responses of both radii to changes in
matter and baryon density to −.23 and −.13. For the integrated
example at its target the values are −.24747 and −.09476
for drag, −.24504 and −.09304 for photons, approximately.
These changes in level and sensitivity affect the late ratio
block as well as the angular prediction.

[Controls](checks/angle/pressure.py). Using the drag radius in the angle
would move the target level by 107.2 conditional angle SDs
for the scaled law and 98.1 for the integrated law. Replacing
the comoving distance by the proper angular diameter distance
while retaining a comoving radius multiplies the angle by
1,091. These are level errors. They need not cause equally
large *differential* errors after re-centering. Changing the
fixed photon redshift by +1 in the integrated calculation
moves the angle by about −3.28 conditional SDs. Cutting off
the distance at the drag epoch omits 5.78 Mpc. Even stopping
the sound integral at $`1+z=10^7`$ omits about .0261 Mpc,
nearly one conditional angular SD in the resulting angle.
The full integral includes the tail. These are warnings
against using the formulas to infer significance on the sky.

## The price on a prediction error

Take the signed differences from one common target to the
two refitted rivals, including the chosen offsets. When
only the conditional angle residuals change, their contribution
to the Gram matrix is $`uu^t\preceq\|u\|^2 I`$. Replace it by
that isotropic upper bound, recomputing the joint ceiling
with the same two weights. For the scaled, release-error,
fixed-turn comparison with local rivals, the computed norm
is .060385 rounded up. At **every** residual pair of norm
at most .174, the power ceiling is still below 79.998%.
A change of norm .113 in conditional noise units, or
.0000223 in $`100\theta_*`$ units, therefore preserves the
failure when the other differences are unchanged. The
same isotropic bound at .177 is inconclusive. This is a
sufficient ball, not a claim about every direction outside it.

To allow simultaneous changes keep the covariance the same.
A common translation can return the target to the origin.
If the whitened differences move by lengths at most $`e_i`$,
each Gaussian law changes by total variation
$`2\Phi(e_i/2)-1\le.4e_i`$, by integration on either side of
the equal-density hyperplane. The positive-part functional
in the upper bound can increase by at most
$`\sum_i\lambda_i[2\Phi(e_i/2)-1]`$. Equivalently charge the
change in size at each rival. For the revised scaled
release-error pair, .0014 per rival still suffices.

For a fractional perturbation in the inverse drag radius
of each history use the sum of the norms of the target
and rival acoustic vectors as its multiplier. For an
absolute change to either component of the **difference**
in density use the square root of the appropriate inverse
covariance diagonal. For fractional changes in $`r_*/D_M`$
use the sum of the two angles divided by the conditional SD.
Combine by the triangle inequality. These are conservative
directions even when the physical effects are linked.

| Quantity changed in the scaled release-error example | Maximum simultaneous change sufficient to preserve the ceiling below .80 |
|---|---:|
| Inverse drag radius, fractional per history | $`4.7\times10^{-7}`$ |
| Difference in $`\omega_{bc}`$ | $`3.2\times10^{-7}`$ |
| Difference in $`\omega_b`$ | $`3.0\times10^{-8}`$ |
| Photon radius divided by total distance, fractional per history | $`3.1\times10^{-8}`$ |

The [calculation](checks/angle/pressure.py) also checks single-error
prices. The table presumes the late expansion and brightness
predictions otherwise unchanged. It cannot replace an early
transfer calculation, account for matter exchange, or justify
changing the physical split while keeping all its consequences
fixed.

## Dependence and sampling

In a separate stress, correlate the conditional angular noise
with the standardized last transverse ratio error or the
normalized difference of the standardized volume and final
radial errors. Test each at ±.20 and ±.80. Use the actual
conditional shift and variance. Verify the result against
a direct 14-dimensional covariance solve. The correlations
involve only acoustic noise, so profiling brightness offsets
is unchanged. At ±.20 the scaled release-error fixed-turn
examples still give ceilings below .80. At ±.80 their
ceilings no longer decide the question. A new test or pair
could do better. The [free-continuation theorem](HIDDEN-DISTANCE.md)
already covers those correlations.

If instead the whole law at every history is within total
variation $`\delta`$ of the nominal one, charge
$`(1+\lambda_1+\lambda_2)\delta`$ on a two-rival upper
bound. For the same scaled comparison $`\delta=.00041`$
is sufficient. For a positive rule with power guarantee
$`p`$ and size .05, independently retain a positive decision
with probability $`.05/(.05+\delta)`$. Its new guarantee
is at least $`(p-\delta).05/(.05+\delta)`$. In particular
an error below $`(p-.8)/17`$ suffices when $`p>.8`$.
At the rounded 80.007% guarantee this gives just
$`4.1\times10^{-6}`$ as a sufficient budget. We have
no evidence for a uniformly calibrated total variation
bound that small. Common survey offsets are already
profiled, and errors already included in the given
covariance must not be counted again.
