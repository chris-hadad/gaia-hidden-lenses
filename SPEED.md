# When speed can work

[Overview](README.md) · [Equal speeds](POWER.md) · [Check the bounds](checks/radial.py)

The equal-speed example gives every pair an additional motion. That matters. If some pairs have no such motion, a circular orbit of known radius can leave a recognizable signature even when the direction is discarded. We studied this objection after finding the equal-speed construction.

## A zero in the prediction

Use the [fixed units of the window experiment](WINDOW.md). Take circular orbits of radius two and condition on projected radius x. Put z = √(1−x²/4). The unperturbed projected vector is V times (z cos φ, sin φ), with uniform φ and Newtonian V = 1/√2.

Knowing only the speed is equivalent to observing the vector after a fresh uniform rotation. In the complex plane the clean velocity is the sum of two rotating vectors of lengths a = V(1+z)/2 and b = V(1−z)/2 with opposite phases and a fixed sign on one. The common random rotation makes their angles independent uniform. This follows by taking the integer Fourier coefficients of the sum and difference of two independent uniform angles modulo 2π.

Suppose the perturbation is circular and independent of the outer velocity at fixed position. The mean cosine along any axis of the randomly rotated measured vector Y then satisfies

```math
 \mathbb E[J_0(k|Y|)\mid x]=J_0(ka)J_0(kb)\chi(k),
 \qquad J_0(t)=\frac{1}{2\pi}\int_0^{2\pi}\cos(t\cos u)\,du .
```

Here χ is the perturbation's characteristic function. See [Bessel's integral](https://dlmf.nist.gov/10.9) and the [addition formulas](https://dlmf.nist.gov/10.23). Choosing a zero of the first factor removes the nuisance from the null mean. Related zero methods occur in [stellar spectroscopy](https://arxiv.org/abs/1407.6611), with important [limits](https://arxiv.org/abs/1310.4729).

If the probability of zero hidden motion is s, its transform tends to s as k increases, by dominated convergence. Remove any common known independent isotropic Gaussian measurement factor first. By the [large-argument expansion](https://dlmf.nist.gov/10.17), multiplying the remaining transform by k gives

```math
 \frac{s}{\pi\sqrt{ab}}[\cos((a-b)k)+\sin((a+b)k)]+o(1).
```

With a speed factor d = 1.15 multiply a and b by d and allow a different atom. Equality forces **both atoms to vanish**. Multiply by sin(d(a+b)k) and average over k from zero to an increasing bound. Only half the coefficient of that sine survives. Repeat for the remaining lower frequency. A common nondegenerate isotropic Gaussian even makes the rotated planar density real analytic by convolution, so equality on an open speed interval implies equality everywhere after normalization. Extrapolating this way from noisy finite samples could be extremely unstable.

## A finite test

Use 1 ≤ x ≤ √3, so 0.5 ≤ z ≤ √3/2. This retains 36.60% of clean orientations. Use independent systems, a common position law and additive circular contamination independent of orbital velocity at fixed position. Add independent Gaussian noise with standard deviation 0.04 in each fixed velocity coordinate, about 19 m/s at one solar mass. Under dilation assume contamination probability at most 20% **at each position**, with no bound on the strength. There is no fraction limit for the null. This is a different error model and a different window from the [500-record comparison](FIVE-HUNDRED.md).

Take j = 2.40482555769577 and k = j/a using the Newtonian value. Score a report by −J₀(k|Y|). Above the reporting limit of 2.5 projected circular speeds score −0.282. Keep all geometric slots. The Bessel argument at that cut is

```math
 B=\frac{5j}{(1+z)(1-z^2)^{1/4}}>8.35 .
```

The maximum of (1+z)⁵(1−z) occurs at 2/3. Above 8.35 the magnitude of J₀ is below 0.282. Censoring can only decrease a score. The uncut null mean is below one ten-billionth in absolute value. Under dilation the clean uncut mean is

```math
 A(z)e^{-0.04^2 k^2/2},\qquad A(z)=-J_0(dj)J_0(dj(1-z)/(1+z)).
```

The first factor in A is between 0.1707 and 0.171. The second argument is below 0.922. Use J₀(t) ≥ 1 − t²/4 from the cosine inequality and k below 4.54. The minimum speed cut exceeds 1.89 and dV is below 0.82, so the Gaussian tail costs less than a millionth. The clean mean after censoring exceeds 0.132.

For a contaminated pair let t be the length of the total added motion including noise, multiplied by k. Its direction is uniform. The true boosted motion has scaled length u at most 3.69. Conditional on t and position the uncut mean is A(z)J₀(t). For a given u the lost fraction is a circular arc fraction with cosine threshold (B²−u²−t²)/(2ut), clipped at the endpoints. Zero radii are immediate.

* For t up to 5.6 this fraction is below 0.30 since the threshold is at least 491/820. The mean is bounded below by −0.171 × 0.43 − 0.564 × 0.30, above −0.302.
* From 5.6 to 7.7 the uncut mean is nonnegative. The fraction is below 0.52 since the threshold is at least −379/6765. Each lost score changes by at most 0.564. The loss is below 0.302.
* Above 7.7 every argument exceeds four. There J₀ is less than 0.302. The debit also satisfies the lower bound.

The mean under dilation is at least 0.8 × 0.132 − 0.2 × 0.302 = 0.0452. The score lies in [−1, 0.43]. With **6,000 independent eligible pairs**, require a mean above 0.0281. The two one-sided Hoeffding exponents, twice the count times the squared mean gap divided by 1.43², exceed log 100 and log 5 respectively. This suffices for at most 1% false alarm and over 80% power.

[The integer check](checks/radial.py) bounds the Bessel series by consecutive sums. It covers finite intervals with cells of width 0.002 using the derivative bound one from the angle integral. It extends bounds to infinity since the derivative of J₀² + J₁² equals −2J₁²/t. Uncertain masses, sizes or eccentricities can move or remove the zero. This example does not settle which test is most useful on real pairs.
