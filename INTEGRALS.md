# Checking the full speed distribution

[The 500-pair test](FIVE-HUNDRED.md) · [Arithmetic](checks/replacement.py) · [Reproduce the results](checks/README.md)

We need two numbers of a different kind. For direction, how often does a point fall outside the test ellipse? For speed, could **any** choice of speed bins distinguish the models? This page gives bounds including the gaps between grid points.

## How often does the ellipse test fire?

Let σ = 0.12, τ = 1.075 and let f and F be the standard normal density and cumulative distribution. For fixed z and phase φ the mean of the measured point is (a,b) = d(z cos φ, sin φ). Parametrize the horizontal coordinate inside the ellipse by τ z cos θ and integrate the vertical coordinate first. The probability **inside** is

```math
\int_0^\pi \frac{\tau z\sin\theta}{\sigma}
 f\left(\frac{\tau z\cos\theta-a}{\sigma}\right)
 \left[F\left(\frac{\tau\sin\theta-b}{\sigma}\right)
 -F\left(\frac{-\tau\sin\theta-b}{\sigma}\right)\right]d\theta .
```

Average over phase and the uniform interval in z. Subtract from one for the hit probability. The evaluator uses integer sums and rational normalization.

* For z, use 64 equal trapezoid intervals on [0.35, 0.75] or 32 on [0.50, 0.60]. To see the error bound, divide the first measured coordinate by z. The event is then fixed. Its density in that coordinate is a normal with fixed mean and standard deviation σ/z. Two z derivatives multiply it by the fourth power of the standardized residual minus three times its square, divided by z squared. The integrated absolute derivative is at most 6 divided by z squared, below 49. The average trapezoid error is at most 49 times the squared grid spacing divided by 12.
* Use 128 equally spaced midpoints of the full circle for each angle and exploit reflection. The θ integrand is symmetric between the two half circles. Both periodic functions extend analytically. For a strip of half-width 0.2 and a bound M there, the error of a periodic **average** is at most 2M divided by exp(0.2 × 128) − 1. Indeed moving the Fourier integral to the corresponding edge bounds a coefficient of order k by M exp(−0.2 |k|). The midpoint average keeps only multiples of 128, up to signs.
* For complex φ, integrate the Gaussian over the real ellipse. The imaginary part of its center has length at most d sinh(0.2). The absolute integral is at most exp(2). For complex θ, write the vertical integral on a straight segment parametrized by a real multiplier between −1 and 1. The combined imaginary length is at most τ sinh(0.2). Including π to convert the θ average back to an integral, a bound is τ² z cosh²(0.2) exp(2) / σ², below 500. Apply the bounds one variable at a time, keeping the other real. Each error is below 0.00000001.

Including arithmetic, the error in each clean probability is below 0.00022.

## An upper bound for any speed rule

At fixed z and φ the clean speed has the distribution of

```math
 \sqrt{(m+\sigma G_1)^2+\sigma^2G_2^2},\qquad
 m=d\sqrt{z^2\cos^2\phi+\sin^2\phi}.
```

Start with the scalar m + σ G₁. Adding an independent G₂ and taking the norm cannot increase total variation, since the probability of any output event is the expectation of the same function valued in [0,1] under each input law. We therefore integrate the absolute difference of the **phase-averaged scalar densities**, before taking that norm. The phase itself is unavailable. Revealing it would give a different bound.

The two clean populations have the same z distribution, so their joint distance is the mean conditional distance. In the narrower window we bound the maximum conditional distance instead. The following terms bound the error in the upper estimate. All integrated derivative norms are in the scalar velocity variable.

1. Use 96 phase midpoints in the first quadrant. For the mean m the first derivative has magnitude at most 1.15 and the second at most 1.15 times (1 + 1/0.35), by differentiating a vector norm. A normal density differentiated in its mean has absolute integral at most 1/σ, and twice at most 2/σ². The phase second derivative thus has norm below 221. The midpoint error per law is at most 221 (π/192)² / 24.
2. On the z grid the corresponding bounds for the mean are 1.15 and 1.15/0.35. The density second derivative norm is below 212. Linearly interpolate between densities. Convexity bounds the norm of the interpolation by the interpolation of the norms. With spacing h, add at most 212 h²/12 for the average or 212 h²/8 for the maximum. The latter with the finer spacing fits within the former allowance for the wider window.
3. Use 192 equal intervals from −0.45 to 1.95 for the scalar variable, spacing 1/80. The omitted mass is below 0.000000001 by the normal tail bound, since the mean lies between 0.35 and 1.15. The second derivative norm of each density is below 139. The integrated error of linear interpolation is at most 139 / (8 × 80²). To see the 1/8, the absolute Green kernel for a second derivative on an interval of length h with zero boundary conditions integrates in the evaluation point to t(h−t)/2 for source point t. This is at most h²/8. Again use convexity before taking absolute values.
4. The same errors cover half the absolute difference by adding the two allowances and halving. An extra 0.00001 covers tails and arithmetic. The total addition is below 0.006.

## Rounding and checks

[Implementation](checks/replacement.py) · [Outward arithmetic](checks/bounds.py). The table spacing is 1/1,024 in standard normal units, up to nine. At each node reduce the exponent by 128, use consecutive Taylor sums of orders 17 and 18 and square seven times. Round to a trillionth with checked error no larger than two trillionths. Cumulative values use the trapezoid sums. Extend by zero density and limiting cumulative values beyond nine, where the omitted tail and density are below a trillionth.

The density and its first two derivatives are bounded in magnitude by one. Thus linear interpolation costs at most the squared spacing divided by eight. For the cumulative function allow ten times this, covering both integration up to nine and subsequent interpolation. Cosines on a quadrant use consecutive alternating bounds, and scalar speeds use integer square roots. The argument errors are below a billionth. Each expression combines at most two rounded trigonometric terms with multipliers at most 1.15 before division by 0.12, plus integer divisions rounded down by less than a tick apiece.

Allow 0.0000002 per density and 0.0000013 per cumulative value. In the ellipse integral the outside factor including π is below 22 and f is below 0.4. These errors and prefactor rounding cost less than 0.00005 in total. In the scalar integral the length divided by σ is 20. The allowance for arithmetic and tails covers both laws after halving.

| Window in z | Newtonian hit | Faster hit | Scalar distance on grid | Upper bound including errors |
|---|---:|---:|---:|---:|
| 0.35–0.75, average | 0.359600 | 0.701405 | 0.231943 or less | 0.238 |
| 0.50–0.60, maximum for distance only | 0.356893 | 0.701772 | 0.235542 or less | 0.242 |

Both hit columns are averages. The [test](FIVE-HUNDRED.md) uses the looser inequalities 0.361 and 0.700 and exact rational binomial tails. A separate polar integration of the outside probabilities gave 0.359598 and 0.701405 in the first window. Direct integration of the noisy speed density gave a joint distance near 0.232. The upper bounds above carry the conclusion.
