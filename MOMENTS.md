# From a projected velocity to a test at 800 pairs

[Four positions](CHORDS.md) · [Other orbital shapes](HARMONICS.md) · [Numerical calculation](checks/shifts/arc_price.py)

We use exponential moments to price the projection test. The calculation accounts for selection on the moving point of light, the time before follow-up, the uncertainty in the inferred direction and the possibility of too few complete sets.

## The ordinary projected moments

Ignore the upper cutoff on semimajor axis for the moment. Use true projected separation t and velocity scaling √t/V. Hold the wide eccentricity e fixed. Write E for eccentric anomaly, x = 1 − e cos E, k = e sin E and j = √(1 − e²). The sine s of the viewing angle of the separation has a uniform viewing cosine. Random rotation about the separation gives a uniform spin angle. A log-uniform size a gives the same log measure in t = asx. Average time by weighting uniform E by x.

Project the normalized instantaneous velocity at unit force onto a uniform sky axis at angle θ to the true separation. The component is

```math
y=\sqrt{s/x}\left[sk\cos\theta +
 j\sqrt{1-s^2\cos^2\theta}\cos\phi\right]
```

for an independent uniform φ. This is the radial and tangential decomposition. Write Mᵣ for the mean of y to the power 2r. For uniform e² on [0, 0.81], M₁ = 4.19π/64 and M₂ = 0.1027142857… . The maximum y² is 1.9 by the energy relation.

Here is a recipe for all the moments used in the calculation. In the binomial expansion retain even powers 2p and 2q with p + q = r. Multiply by the binomial coefficient and by the mean of cos to power 2q, which is the central binomial coefficient divided by 4 to power q. The other two factors are

```math
E\left[s^r(s\cos\theta)^{2p}
 (1-s^2\cos^2\theta)^q\right],
\qquad E\left[k^{2p} j^{2q} x^{1-r}\right].
```

The first uses the same cosine moments. The moments of s obey the recursion Iₙ = n Iₙ₋₂/(n+1), with I₀ = 1 and I₁ = π/4. In the second expression the time weight has already been included. Before time weighting, (e cos E, k) is uniform in the radius-0.9 disk. Conditional on l = e cos E, write k as a uniform variable on [−1,1] times √(0.81 − l²). Expand j² as 0.19 + 0.81 − l² − k². The remaining marginal integral uses l = 0.9 cos ψ, ψ uniform from zero to π, weighted by 2(0.81 − l²)/0.81. This reduces to powers of x including negative powers. For negative powers, let Aₘ be the mean of x to power −m in this last **unweighted** angle. Use A₀ = 1, A₁ = 1/√0.19 and

```math
A_m=\frac{(2m-3)A_{m-1}-(m-2)A_{m-2}}{0.19(m-1)} .
```

This follows by integrating the derivative of sin ψ divided by x to power m − 1. We used 75-decimal arithmetic for the cancelling polynomial terms and checked the answer by directly integrating projected Cartesian components.

## Put back the window

Use the geometric probability in units of log(1.5)/log(125000/3800). The measured position can differ from the true projected position by at most 1.38 AU. Expand both sides of the 8,000–12,000 AU interval by that amount for an upper bound. Contract both sides for a lower bound. Their log widths relative to the nominal width are less than 1.00072 and greater than 0.99928 respectively. Their difference is less than 0.00142.

The minimum semimajor axis cannot bind. For the upper cutoff at 125,000 AU the excluded polar mass at given t and x is

```math
1-\sqrt{1-b^2}
=\frac{b^2}{2}+\frac{b^4}{2(1+\sqrt{1-b^2})^2},
\qquad b=\frac{t}{125000x}.
```

On the original interval b is at most 0.96. Use the second and fourth log-window moments of t/125000. The required unweighted means over e and E of 1/x and 1/x³ are 2/(1 + √0.19) and 0.19 to the power −3/2. The lost mass is below 0.004553. This bounds the geometric denominator below by **0.99470**. Its upper bound is 1.00072.

The mean y² removed by the upper cutoff is below 0.00091. Indeed the angular mean at given projected speed is half its square, at most 0.95s. Integrate s²/√(1−s²) from zero to b to get at most 0.58b³, with the largest ratio at 0.96. Multiply by the log-window third moment of t/125000 and the unweighted mean 2/[√0.19(1+√0.19)] of 1/x².

The original 20% cap gives an upper bound H = 0.20 × 1.00072 + 0.00142 on hidden mass before cutting the expanded interval. No independence of the mass from a or e is needed. For each r, the integral of the hidden part of y to power 2r on this interval is at most

```math
B_r=\min\{1.00072 M_r,\ H(1.9)^r,\ \sqrt{H(1.00072)M_{2r}}\}.
```

Use positivity, the pointwise bound and Cauchy–Schwarz. The calculation does **not** assert that the direction of the contaminating orbit is still uniform after selection.

## Pay for the actual times

On these spans true wide acceleration is below 10⁻⁶ AU/yr² and speed below 0.12 AU/yr. In the scaled coordinates the change of the wide contribution to W from its initial value has norm at most

```math
\delta=10^{-6}(3+1.5h)\sqrt{12002}/(2\pi).
```

For D, the two centered chords cancel the linear term of the velocity. The time derivative of the acceleration has norm below 2 × 10⁻⁶ × 0.12/7990. Multiply by the sum of squared spans divided by 24 and by U = 4.74047 to get an upper velocity difference Δ in km/s. Comparing the corresponding Gaussian translations over n complete independent pairs costs at most √n Δ/(√(2π) times the coordinate SD of D) on each decision probability. This remains valid after projection and thresholding. At 610 complete sets and nine-year spacing with 50 microarcsecond errors it costs less than 0.0000081.

## Bound the two tails

The relative change from t to the measured radius is at most B = 0.000173. Use the expanded true interval for the nonnegative excess exp(λS) − 1. On the admitted records, replace the measured radius by the **smaller** of 12,000 AU and (1 + B)t. This still bounds it above. Only then drop the selection mask on the nonnegative excess. This replacement depends on the wide geometry alone. It bounds the noise conversion by √12000/V throughout the expanded interval, while the clean square can use the simpler factor 1 + B. The program retains the slightly larger √12002/V noise limit. With z = δ/√M₁, the squared noiseless component is at most Ay² + C, where

```math
A=(1+B)(1+z),\qquad C=(1+B)(1+1/z)\delta^2.
```

Let σ be the [bounded noise scale](CHORDS.md) in normalized units, using √12002/V for the conversion. For an ordinary system this is just the W error. For a hidden one add in quadrature the largest residual scale. Symmetry and absolute-tail ordering allow an upper Gaussian moment because the two-sign average of the positive exponential is increasing in the magnitude of the residual. Equivalently integrate a linear exponential against an independent standard Gaussian to use a sub-Gaussian bound.

With K = 1 − 2λσ² positive, completing the square gives the bound

```math
K^{-1/2}\exp(\lambda C/K)\,\exp((\lambda A/K)y^2).
```

Expand in y² through order ten, with remainder at most the leading prefactor times exp(x)x¹¹/11!, x = 1.9λA/K. Call the ordinary and larger coefficients pᵣ and qᵣ, and the larger remainder T. The coefficient differences are nonnegative. The null exponential moment is at most

```math
1+\frac{1.00072(\sum_{r=0}^{10}p_rM_r-1+T)
+\sum_{r=0}^{10}(q_r-p_r)B_r}{0.99470}.
```

For the faster law use f = 1.15². On the contracted interval bound the nonnegative gain 1 − exp(−ηS) from below, replacing the measured scaling by its lower limit before averaging. For a symmetric error with fixed magnitude u and noiseless component v, the average negative exponential is bounded by exp(−ηv²) whenever 2ηv² ≤ 1, by cosh(x) ≤ exp(x²/2). Check this condition including the drift. Use the even-order Taylor upper bound on exp(−ηfy²) through order ten. The lower bound on the gain is

```math
\frac{0.99928\sum_{r=1}^{10}-(-\eta f)^r M_r/r!
-\eta[0.00091f+B f M_1+2\delta\sqrt{fM_1}]}{1.00072}.
```

The last two costs use the derivative bound η for the gain as a function of squared speed and the lower bound on the square after drift. This gives an upper bound on the negative exponential moment by subtracting from one.

## Check the decision

With n = 610, h = 9 and 50 microarcsecond coordinate noise, the verified moment bounds at λ = 0.425 and η = 0.198 are about 1.101047 and 0.949837. Use the unrounded [values in the calculation](checks/shifts/arc_price.py). Raise each to the power n and multiply by exp(−λ times the cut) or exp(η times the cut) respectively. Include the Gaussian translation cost. The resulting false-alarm limit is below 1% and power is at least 0.84916 given enough complete sets. The exact binomial supply probability is 0.9959193…, giving the stated **84.57% floor** including incomplete follow-up. The 40 schedule and precision comparisons use deterministic bounds. No simulation confidence or observed discovery probability is implicit.
