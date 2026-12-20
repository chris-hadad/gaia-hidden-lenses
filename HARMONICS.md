# Which orbits have to be circular?

[Projection](CHORDS.md) · [Moments and costs](MOMENTS.md) · [Reproduce](checks/shifts/README.md)

There are two different eccentricities. One describes the path of the two widely separated systems around each other. The other describes the close pair inside one of those points of light. We can protect a test against either uncertainty at a price. We do not combine the two new guarantees.

## Let the wide eccentricity distribution change

Keep the wide orbital size law. The eccentricity can have **any distribution up to 0.9**, independent of size, different under each gravity law. The wide orientation is isotropic and time uniform. Conditional on the full wide orbit and inner scalars, the inner frame has an independent uniform rotation and an independent uniform phase. Keep the full conditional mixtures of circular inner orbits from [the four positions](CHORDS.md).

Multiply the score by an angular weight. Let θ be the angle between the measured separation and the unit vector across the observed velocity difference. Use

```math
w(\theta)=\frac{1+4\cos^2\theta}{3}.
```

For the proof, start with the true separation angle. Conditional on a fixed noiseless wide velocity, averaging the weighted squared component over the uniform direction gives (2vᵣ² + vₜ²)/3, with vᵣ along the projected separation and vₜ across it. This is a multiple of an established [projected mass estimator](https://arxiv.org/pdf/1111.2989#page=5). We need its value after the selection and noise costs.

In the uncut log-radius calculation at unit force, for fixed eccentricity e and j = √(1 − e²), the clean weighted score has mean π/16, independent of e. Its second moment is

```math
\frac{83}{1260}j^3+\frac{128}{315}j^2(1-j)
  +\frac{116}{315}(1/2-3j^2/2+j^3)<0.16 .
```

To reproduce this, use the projection formula in [the moment calculation](MOMENTS.md), multiplying its first and second squared moments by w and w² **inside** the angular average. The two first-moment coefficients are π/16 and π/8 on j² and the uniform-anomaly mean of (e sin E)² respectively. At second order, including the time weight gives powers j⁴, j²(e sin E)² and (e sin E)⁴ divided by 1 − e cos E. Averaging over E gives the three expressions displayed. The polynomial decreases with j over the allowed interval.

The principal direction can change with the displaced X. The absolute change in the squared direction cosine is bounded by the sine of the angle between true and measured position axes, at most 0.000173. Since w is at least 1/3, the ratio for length times weight differs from one by less than 0.0009. Use 0.987 and 1.001 as denominator limits and 0.0057 as the upper-size loss for the weighted mean. In the [mask argument](MOMENTS.md) use 1/j and 1/j³ at the worst permitted j and multiply the squared-velocity loss by at most 5/3.

For the positive exponential, replace the measured radius times its angular weight before dropping selection. Use the smaller of 12,000 × 5/3 and 1.0009 times t times the true angular weight. Both dominate the admitted product. The first caps the noise and the second bounds the noiseless motion. The uniformly random direction is independent of the signed residual before selection.

The weighted squared speed is bounded by F = 1.9 × 5/3 at unit force. In the positive exponential calculation, use drift and noise scales enlarged by √(5/3). If the coefficient on squared speed in the exponent is t, the quadratic coefficient that bounds every higher term on [0,F] is

```math
\frac{e^{tF}-1-tF}{F^2}.
```

Apply it to the ordinary term and to the coefficient differences for the hidden term. Bound the first hidden moment by Cauchy–Schwarz from the mass cap and second moment, and the second by the full second moment. For the negative exponential use 1 − exp(−x) ≥ x − x²/2 on the unperturbed score and pay the mask, rotation and drift costs separately.

At nine-year spacing, 50 microarcseconds and the same 1% size, **2,143 complete sets** give power above 84% conditional on supply. **2,831 geometric members** suffice for over 80% including losses by a conservative binomial bound. This covers more uncertainty at the price of a larger sample. [Full calculation](checks/shifts/angular_weight.py).

## Let the hidden orbit be eccentric instead

Restore the specified wide thermal law. Take the eccentricity of the hidden orbit up to 0.10. Use the same 40–80 year band. Here J labels the 5.5-year speed that its **circular counterpart** would have at the same semimajor axis and light ratio. It still ranges up to 0.50 km/s. Give the inner frame an independent uniform rotation conditional on the entire wide orbit and the inner scalars, with independent uniform mean anomaly. An ellipse introduces a term which need not lie along the velocity difference.

Use three-dimensional vectors Y and Z for the two inner chord velocities before projection. Write d = Y − Z and decompose W = (Y + 9Z)/10 as

```math
W=b_* d+C,\qquad C\cdot d=0.
```

A random orientation makes C uniform on the perpendicular circle conditional on d. Given d and the noisy projected direction, the transverse component of C has exponential moment at argument t bounded by exp(t²|C|²/4). Expand the cosine moments of a uniform angle to see this, since the k-th even term has denominator 4ᵏ(k!)². The [noise comparison](CHORDS.md) still handles the term along d. Thus a valid variance bound for linear exponentials of the combined residual is

```math
\sigma_W^2+b_*^2\sigma_D^2+|C|^2/2 .
```

Integrate the linear exponential against a standard normal multiplier to get the positive squared exponential bound. The negative bound still needs only symmetry. We next need **uniform** upper bounds on the two coefficients.

### Bound the harmonics

Put x = πh/P. In mean-anomaly coordinates M, the position divided by semimajor axis is (cos E − e, √(1−e²) sin E), with M = E − e sin E. In the derivative with respect to M, the k-th sine and cosine coefficients are

```math
-\{J_{k-1}(ke)-J_{k+1}(ke)\},\qquad
\sqrt{1-e^2}\{J_{k-1}(ke)+J_{k+1}(ke)\}.
```

Here J with a subscript is a Bessel function. Change variables back to E in the coefficient integrals. The derivative cancels the time Jacobian, and product-to-sum gives these formulas by the [Bessel integral](https://dlmf.nist.gov/10.9). A uniform bound on the magnitude of harmonic k is

```math
A_k=\frac{(ke/2)^{k-1}}{(k-1)!}
        +\frac{(ke/2)^{k+1}}{(k+1)!}.
```

Use the upper allowed e in this expression, by [the real-argument bound](https://dlmf.nist.gov/10.14). The smaller fundamental coefficient is at least √(1−e²)(1−3e²/8), using the alternating series for J₀ and the bound for J₂. After k = 16, each of the two terms has successive ratio below 0.2, directly from the factorials and (1+1/k) to the power k being below 3. Bound their entire remaining sum by A₁₇/0.8.

The short chord multiplies harmonic k by sinc(kx) = sin(kx)/(kx). The long chord uses sinc(3kx). The difference therefore has multiplier (4/3) sin²(kx) sinc(kx). Use the fundamental lower bound and subtract the sum of higher absolute bounds to get L, a positive lower bound on the length of d in units of circular speed. Now subtract b times d from W, using the **circular** b for that period in the proof. The fundamental cancels exactly. Bound the remaining magnitude in circular units by

```math
Q=\sum_{k\ge2} A_k\,|\mathrm{sinc}(kx)|
       \left|1-\frac{\sin^2(kx)}{\sin^2 x}\right|.
```

Then the absolute value of the fitted parallel coefficient is at most b + Q/L, and the magnitude of C is at most Q times circular speed. The latter speed is at most 0.50 divided by sinc(5.5π/P). These bounds remain finite for arbitrarily small nonzero light orbits by scaling. An ordinary system needs no division.

[The code](checks/shifts/ellipse.py) covers x by 192 intervals, bounding sin(kx) by the middle value plus or minus k times the half-width, with absolute value at most one. The tail uses the bound above. Each interval includes **all** its periods, amplitudes, phases and allowed eccentricities. Use the largest resulting variance bound. Expand the geometric margin to 1.52 AU for the extra excursion, use log widths 0.99920 and 1.00080, total edge allowance 0.00158, fractional length error 0.000191 and denominator floor 0.99460. Here the positive-tilt replacement for the measured radius is the smaller of 12,000 AU and 1.000191 times the true projected separation, made before dropping the mask. Follow every geometric member even if an early flag fires.

### Enough eligible pairs at 50 microarcseconds

| Maximum inner eccentricity | 27-year span | 36-year span |
|---|---:|---:|
| 0.025 | 930 | 775 |
| 0.050 | 1,279 | 917 |
| 0.075 | 2,417 | 1,265 |
| 0.100 | 8,647 | 2,140 |

These are sufficient geometric counts, charging the 80% completion lottery. In this table the rule searches for at least 84% conditional power and uses a conservative lower bound of 96% on supply. The [circular example](CHORDS.md) uses exact supply at 800. The counts are not lower limits on observing effort.

At larger eccentricity the two chords can point in quite different directions. This calculation gives no guarantee at 0.45. A real population needs a justified support for the extra motion or another observable. Even for circles, independent orientation, timing, additive Gaussian errors and calibration remain substantive assumptions. We cannot infer any of these requirements from the apparent agreement of a few velocities.
