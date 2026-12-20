# What an unlimited survey could tell us

[Study guide](README.md) · [Measurement model](SURVEY.md) · [The 800-pair limit](OVERLAP.md)

There is a difference between two populations that are hard to distinguish and two that produce exactly the same records. For the chosen thermal population cut at eccentricity 0.9, **the two gravity models cannot give exactly identical distributions**, even though a sample of 800 can be inadequate.

This argument keeps the Gaussian velocity errors and the same screen guarantees. Allow the frequency of companions, their periods and their amplitudes to depend on orbit size and eccentricity. Keep the isotropic inner orientations and independent phases. Even a 100% hidden population in this support cannot remove every trace of the difference.

## Before the speed cut

Temporarily imagine seeing the high velocities. In the frame of the measured separation R, use

```math
 D=\frac{R}{V^2}(Y_T^2-Y_R^2).
```

The subscripts mean across and along the separation. The isotropic Gaussian noise cancels on averaging. First use the true projected length t and its axis. Given the outer motion, the inner projection has equal variances along both axes and zero mean. This cancellation needs no estimate of those variances.

With the log-uniform sizes and ignoring the upper size limit briefly, square the [velocity formula](OVERLAP.md#integrate-the-actual-observations) and average over the orientation and time. The averages of the normalized transverse and along-axis squares at unit force are π(1 − e²)/8 and π(1 + 2e²)/32. Averaging their difference over uniform squared eccentricity gives

```math
 d^2\frac{3\pi}{32}(1-2E e^2)=d^2\frac{3\pi}{32}\cdot0.19 .
```

The number 0.19 here comes from the eccentricity cutoff. It has nothing to do with the fraction of hidden systems. Without the cutoff the leading difference vanishes for the full thermal law.

## Allow the edges and the moving center

All costs here are before the geometric normalization, in [units of k](OVERLAP.md#geometry-and-finite-time). The upper size limit removes at most 0.00181 in absolute value at unit force. To check, the magnitude of the clean score is at most 1.9s, where s is the viewing sine. For u up to 0.96,

```math
 \int_0^u\frac{s^2\,ds}{\sqrt{1-s^2}}\le 0.58 u^3 .
```

Divide by u³ and substitute s = uv. The ratio increases to less than 0.576 at 0.96. Set u = t/(125000x). The third log-window moment of t/125000 is below 0.000512. With the time weight x we need the uniform-anomaly mean of x⁻² averaged over squared eccentricity, which is 2/[√0.19 (1 + √0.19)]. Multiplying gives the loss above.

**The sign matters.** Before time weighting, h = e cos E and k = e sin E are uniform on the disk of radius 0.9. Averaging the signed difference over rotation about the separation and multiplying by the time factor x = 1 − h gives, at unit force,

```math
 s^3[(1-h^2-k^2)/2-k^2].
```

At fixed h, k is uniform along a chord with second moment (0.81 − h²)/3. The conditional mean of the expression is therefore 0.095s³. The upper orbit-size cut depends only on h, s and t. It removes a nonnegative mean, so it cannot raise the Newtonian upper bound. We pay the full absolute loss on the faster side. The position perturbation costs are separate.

Before the measured cut and the upper size limit, the mean noiseless squared speed in units V²/t is below

```math
 1.3225\pi(5-2\cdot0.405)/32+
 (2/3)\,0.50^2\cdot12002/V^2 \lt 2.799 .
```

This holds everywhere on the expanded true interval 7,998.62–12,001.38 AU. Extend the inner prescription within its bounds outside the size range for this nonnegative estimate. The two edge bands have combined log width below 0.001419 times the nominal width. Use the full speed bound on those bands, including losses from crossing either edge. On the expanded interval, changing the matrix of the quadratic to use the measured axis and length costs at most 3 × 1.38/7998.62 times the normalized squared speed. This includes twice the sine of the rotation angle. Add 0.000001 for replacing the instantaneous outer velocity by the actual chord. Total cost below 0.0056.

Using geometric mass between 0.9947 and 1.001 gives **an uncensored mean below 0.0619 under ordinary gravity and above 0.0659 under the faster law**. Censored velocities cannot just be entered as zeros in this calculation.

## Put the speed cut back

At each measured position, the pre-cut conditional velocity density is a mixture of fixed-width Gaussians with bounded means. It is real analytic. If all recorded laws agreed, the position distributions would agree. At almost every such position the two velocity densities would agree almost everywhere on the open reporting disk. By continuity and real analyticity they would agree on the entire plane. This contradicts the different uncensored means.

One can even give a constructive finite version. Consider F(t), the expectation of D with contributions above t km/s set to zero. Values through 0.40 km/s are accessible from the censored records. Substitute Y = tz in the disk integral. This gives a factor t⁴ times an integral of entire Gaussian densities over the unit disk. On a complex circle of radius 2.8 about any point in [0,1.4], the resulting modulus is bounded by

```math
 14(4.2)^4\exp(2.8^2/(2\sigma^2))/(2\sigma^2)
```

since R/V² is below 14. Cauchy's derivative bound and the interpolation remainder give an error at 1.4 below this quantity times 2⁻³⁰⁰⁰ if we interpolate at the 3,000 points 0.4i/3000 for i from 1 through 3,000. This is below 10⁻⁵⁵. The tail above 1.4 costs less than 10⁻¹¹ in the uncensored moment because the largest true mean is below 1.04 km/s. Integrate the two-dimensional Gaussian radius beyond 0.36 km/s.

Thus a bounded linear combination of recorded quadratics can separate the laws. The coefficients are so large that this is a proof of existence only. Trying to extrapolate a measured histogram this way would be a terrible strategy. [Additional measurements](FIVE-VISITS.md) offer a more useful route.
