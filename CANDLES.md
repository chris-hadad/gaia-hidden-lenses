# What a supernova distance curve can tell us

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Forecast](FORECAST.md) · [Exact matches](SUBSETS.md) · [Calibration errors](SYSTEMATICS.md) · [Sources](REFERENCES.md#relative-supernova-distances)

A standard candle whose absolute brightness is unknown can still tell us how distances change with redshift. That is the information used here. If one history predicts distances 10% longer than another at **every** redshift, adjusting the assumed brightness makes their predicted magnitudes agree. If the ratio itself changes, one adjustment cannot remove the difference.

## Physics and models of the error

Use the [first edition’s expansion law](MATCH.md#the-experiment). Write $`x=1+z`$, $`I(x)=\int_1^x h(t)\,dt`$ and

```math
h(x)=\frac{1}{\sqrt{mx^3+0.00009x^4+q(x)}}.
```

The dimensional expansion rate is $`70/h`$ in km/s/Mpc. The target has $`m=.30`$ and $`q_T=.69991\,x^{-2.7}\exp[3.6(1-1/x)]`$. Its dark energy density peaks at redshift ⅓. Test this one target against every smooth positive $`q`$ that is nondecreasing throughout or nonincreasing throughout, on $`1\le x\le3.4`$. Both families include constants. These correspond to staying on either side of $`w=-1`$ under separate conservation, standard gravity and flat geometry. We make no claim about stability or perturbations.

Use [one volume ratio and six pairs of radial and transverse distance ratios](REFERENCES.md#which-coordinates). A preferred physical length in the matter distribution sets the acoustic ruler. In the primary version it is fixed at 147 Mpc. We vary the matter coefficient in [.28,.31] or [.288,.31], allow the present expansion rate to float, and compare three kinds of extra information.

* A Gaussian reading of $`m=\omega_m/.49`$ with standard deviation .00225. This is a density in **fixed reference units**, generally different from the fitted matter fraction today.
* [Two correlated physical density measurements](CALIBRATION.md#shared-ruler-sensitivity) centered on (.30,.02244) for $`(m,b)`$, with $`b=\omega_b`$. Test both a fixed ruler and $`147/r_d=(m/.30)^{.23}(b/.02244)^{.13}`$. Use the same transformed covariance in both versions. No angular scale from the microwave background. The second version makes the same density readings affect all acoustic predictions. They do not rescale the candles.
* An exact value of $`m=.30`$, with the fixed ruler. Every rival must have that value too.

In the ideal single-redshift convention and with distance duality, $`D_L=(1+z)D_M`$, where $`D_M=(299792.458/70)I`$ in Mpc. A known heliocentric prefactor in the two-frame convention cancels for the same object in two models evaluated at the same corrected redshift. We treat the released redshifts as the knots at which to evaluate the integral. We did not reconstruct individual redshift corrections.

The modeled difference from the target in magnitudes is

```math
c_i=5\log_{10}\frac{I(1+z_i)}{I_T(1+z_i)}+M.
```

Here $`M`$ is one arbitrary offset, unrelated to the notation for an acoustic transverse ratio in the first edition. Use one common positive definite Gaussian error law with all reported correlations inside each block. We assume block-independent errors between candles, acoustic measurements and additional calibration unless a stress case says otherwise. This assumption has no bearing on the shared parameters in the predictions.

## How the offset is removed

Let $`u`$ be one on the candle rows and zero elsewhere. For the full covariance $`C`$ and predicted difference $`v`$, minimize over all multiples of $`u`$. The resulting squared distance is

```math
 v^T C^{-1}v-\frac{(u^T C^{-1}v)^2}{u^T C^{-1}u}
 = (Tv)^T(TCT^T)^{-1}(Tv).
```

Any full-row-rank contrast matrix $`T`$ whose kernel is the span of $`u`$ works. Both expressions measure the distance to the offset line after whitening. The original calculation cross-checked adjacent differences, a shared reference knot and direct regression. The [reader](checks/candles.py) uses an exact rational inverse of each decimal block, followed by interval calculations. Remove excluded rows by taking the **marginal covariance** before forming contrasts. A submatrix of a precision matrix would condition on those rows. In this release all 22 knots are in range.

For an upper bound on any test, fix the target offset once and give each rival its best offset. Having to control false alarms for all offsets includes those choices. The positive guarantees use offset-invariant statistics. The extra free-drift sensitivity also removes $`\log(1+z)/\log(3.4)`$. We use only feasible-rival ceilings there. The two-parameter freedom invalidates a single-scale argument.

## What the release contains

The [Union3.1 / UNITY 1.8 guide](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/data_release/union31_unity18_binned_mu/README.md) describes 22 residual distance-modulus parameters for 2,085 supernovae. These are knots of a fitted curve. The distributed covariance is a sample covariance over 20,000 posterior draws. We use it as the **assumed noise of a new observation** for a design comparison. We do not have evidence of correct sampling coverage for every history.

The [paired files](checks/README.md#the-candle-forecast) agree on the binned model, run, count, redshifts and lack of a distance-ladder file. The ECSV gives the covariance in squared magnitudes. The FITS image gives the inverse. We skip the magnitude column in both. All 484 matrix entries enter each inverse check. In each multiplication order the largest absolute row sum of the residual from the identity is below $`4\times10^{-13}`$. The ECSV covariance is symmetric and has smallest eigenvalue above .00012. The reported per-knot standard deviations agree with its diagonal. The median SD is .02916 mag.

Using the printed decimal entries defines our design. The binary rounding differences are below $`10^{-18}`$ per covariance entry. Even $`10^{-16}`$ per entry would perturb the operator norm by at most $`22\times10^{-16}`$, changing any projected variance by a fraction below $`1.84\times10^{-11}`$. The FITS redshifts agree at their binary precision. These fine numerical checks do not address posterior sampling error or survey calibration.

## A surprisingly narrow direction

The arithmetic mean of the coefficients has SD **.00418214 mag**. It can be tempting to treat that as a determination of absolute distance. The [release description](https://github.com/rubind/union3/blob/850dab25cead339ba6c5355abca96529697b59a2/README.md) explains why the mode is so narrow.

The basis interpolates residuals relative to flat ΛCDM with matter fraction .3 and present rate 70. A virtual knot at zero is constrained to minus the sum of the 22 values. A uniform change of one unit at the physical knots therefore gives −22 at the virtual one, about **−15.24** at redshift .01 and **+2.40** at .075 under the documented quadratic interpolation. At each physical knot the change is exactly one. We checked this with the [quadratic spline implementation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.interp1d.html) and a [separate truncated-power calculation](checks/response.py). The latter puts the internal breaks at adjacent midpoints, omitting the first and last midpoint.

In an ideal spline through all 23 residuals with a free intercept, each of the 22 coefficients equals the corresponding residual minus the 23-point mean. Then 23 times the mean of the coefficients would measure the contrast of the nonzero-node mean against the origin, with SD .09619 mag. This algebra admits early shape information, but supplies no absolute scale. The zero-redshift residual here is the limit of a distance ratio. We do not assume the actual fit measures a rate at zero. Our primary experiment drops this direction.

**A check with consequences.** The [decreasing history at 0.309](MATCH.md) matches all 13 acoustic ratios. Against this single rival, fixing the magnitude offset at zero suggests 92.69% power. Freeing the offset leaves at most **75.81%**. For the [uniform rescaling at fixed matter](ONE-MORE.md#two-stronger-negative-controls) the wrong calculation gives 30.85 noise units in the candles. The correct distance is exactly zero.

## Exact matching before statistical optimization

For a perfect match to all relative magnitudes, require one positive scale $`k`$ with $`I_i=kI_{Ti}`$ at every candle knot. With ruler factor $`a=147/r_d`$ a transverse acoustic value fixes $`I=I_T/a`$, and a radial one fixes $`h=h_T/a`$. At $`t=1.295`$ introduce $`S=I(t)>0`$, require $`h(t)=(V_T/K)^3/(.295S^2)`$ with $`K=299792.458/(70r_d)`$, and include $`S`$ among the integral constraints.

Split at the union of all nodes. Each open interval and required point gives an effective density. [One ordered sequence is necessary and sufficient in closure](SHAPE-TESTS.md#from-a-continuous-history-to-a-finite-chain), with the same scale and matter parameters each time. A later positive acoustic integral prevents the whole candle scale collapsing to zero here because the final candle redshift is beyond the first transverse node. The upper bound on $`h`$ bounds the other end of the scale range.

[Three candles and two radial constraints](SUBSETS.md#what-this-implies-for-the-combined-experiment) already preclude simultaneous equality. The volume row stays in the finite-noise analysis.

## Stress cases

The hypothetical cross-correlation is ±.8 between the volume row and the contrast of .05 against .50. Couple just the corresponding standardized directions, leaving every orthogonal noise direction unchanged. A scalar contrast with marginal variance $`s^2`$ and covariance vector $`g`$ with acoustic noise $`B`$ has conditional variance $`s^2-g^T B^{-1}g`$. When means differ, also subtract $`g^T B^{-1}`$ times the difference of acoustic means. The two-block reader applies the equivalent inverse of the correlated two-by-two subspace.

In the 0.309 example the .05-to-.50 magnitude difference has absolute value .04744 mag, with noise SD .03121 or conditional SD .01873. Comparing just this contrast and the matching acoustic predictions gives about 45.03% or 81.28% power against that one rival. No actual cross-survey noise estimate is assumed from this exercise.

For drift and the step through .10, allow shifts independently on each side up to a stated amplitude. Also test a separate error at each knot. In these bias comparisons require a false-alarm rate of at most 5% under every allowed null bias and ask how much power a test can guarantee under the least favorable target bias. A separate response comparison assigns half-weight to the knot and a quarter to each adjacent midpoint. [What changes between knots](SYSTEMATICS.md) · [What reaches the power target](FORECAST.md)
