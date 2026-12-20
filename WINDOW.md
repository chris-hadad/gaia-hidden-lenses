# Canceling hidden motion without fitting eccentricities

[Overview](README.md) · [A signal invisible to speed](POWER.md) · [A different limit on speed alone](SPEED.md)

There is a useful middle ground between an exactly known circular orbit and an arbitrary corrupted record. Suppose extra motion has **no preferred direction in the sky plane, conditional on the true outer orbit at the time of observation**. Its size can depend on the orbit. The difference between the squares of two perpendicular velocity components then has an unusual advantage. Averaged over the extra motion, the equal contributions cancel.

That is only half the problem. Even with the true motion in hand, we still need a prediction that holds across different orbital shapes. This page derives one. It uses only a finite interval of projected separations. It can also tolerate very large errors and the loss of some velocities, at a cost in sensitivity.

## What to measure

Measure separation in units of 4,000 AU. Let r denote the true separation and x the projected one. Take as velocity unit the circular speed at 4,000 AU for an assigned **upper bound** on total mass. Let c be the ratio of true mass to that bound. Under the null each pair follows a bound, noncollisional Kepler orbit with c at most one. Require a uniformly rotated orbital frame and uniform time on each orbit. The population may mix any such orbits, including different masses and eccentricities. The assigned mass bound must respect this sampling law.

Use a common sky plane. R is now the direction along projected separation, T the direction across. The velocity statistic is

```math
 D(v)=v_T^2-v_R^2 .
```

Keep every geometric pair with 1 ≤ x ≤ 8. Define two weights, with the positive part of a negative number taken as zero.

```math
 A=\sqrt{(x^2-1)_+},\quad B=\sqrt{(x^2-2.25)_+},
 \quad W=\frac{16(A-B)}{5\pi x^2},\quad
 H=\frac{16(A-1.5B)}{5\pi x^4}.
```

The clean score is S = 2 W D(v) − H. Both weights are bounded. Keep the sign of H. **The expected score under the null is at most zero.** This is a statement about a population averaged over time and orientation. The sign need not hold in each bin of projected separation.

## Projection and orbital time

Let F(s) be zero below 1, linear from zero to one between 1 and 2.25, and one above 2.25. First remove the upper edge at eight. At fixed r, the density of x is x / (r √(r² − x²)) for 0 < x < r. Average the remaining rotation about the separation. With three-dimensional radial velocity vᵣ and tangential **magnitude** vₜ, the resulting mean of D is (vₜ²/2 − vᵣ²)x²/r².

The weights satisfy two projection identities.

```math
 \int_0^r \frac{W(x)x^3}{\sqrt{r^2-x^2}}\,dx=F(r^2),
 \qquad
 \int_0^r \frac{H(x)x}{\sqrt{r^2-x^2}}\,dx=\frac{F(r^2)}{r^3}.
```

To verify them write u = x² and replace the ramp by a unit step at t in squared radius. Before averaging over t, the two weights are zero below t and otherwise

```math
 W_t=\frac{2}{\pi u\sqrt{u-t}},\qquad
 H_t=\frac{2(2t-u)}{\pi\sqrt t\,u^2\sqrt{u-t}} .
```

The first integral is the arcsine integral. For the second, integrate s to the power −3/2 against 1/√(u−s) from t to u. The result is 2√(u−t)/(u√t). Its derivative times 2/π equals the stated H weight. Integrating against the square-root kernel again recovers the target because two such convolutions integrate once with multiplier π. The derivative commutes with the second convolution since the intermediate expression vanishes at t. Averaging uniformly over t from 1 to 2.25 gives the bounded weights. The step values at single points do not affect the averages.

Write the inward central acceleration as γ(r)/r². In time units consistent with the chosen length and velocity units, differentiate along an orbit.

```math
 \frac{d}{dt}\left(\frac{v_r F(r^2)}{r^2}\right)
 = F(r^2)\left(\frac{v_t^2-2v_r^2}{r^3}-\frac{\gamma(r)}{r^4}\right)
   +\frac{2F'(r^2)v_r^2}{r}.
```

The derivative integrates to zero over a radial period. The corners of the ramp cause no jumps. For a circle use zero for the term with radial velocity. By the two projection identities, the mean score before conditioning on the window is

```math
 \left\langle\frac{(\gamma(r)-1)F(r^2)}{r^4}
       -\frac{2F'(r^2)v_r^2}{r}\right\rangle .
```

Both terms are nonpositive for γ = c ≤ 1. The second shows why highly radial orbits crossing the ramp can lose the signal even under stronger gravity. No inverse moment near the origin is needed because F vanishes there.

To restore the upper edge, the step weights have ratio Hₜ/Wₜ = (2t−x²)/(√t x²), at most −4/x for x ≥ (2 + √6)√t. Eight exceeds this limit for all steps. Thus H ≤ −4 W/x there. The Newtonian escape bound gives D(v) ≥ −2/x. Removing these nonnegative scores can only lower the null mean. The score is zero below one, so conditioning on geometric inclusion divides by a positive probability without changing the sign.

## The price of discarding a velocity

Now use the local velocity unit of the projected circular speed, which is the fixed unit divided by √x. Write Z for the true vector and Y for Z plus the perturbation in these local units. Under the null the length of Z is at most √2. Require circular symmetry of the **sum** of the errors conditional on the outer state. A mass bias, an error ellipse aligned with the pair, or a velocity-dependent initial selection can violate the conditions.

If a motion of length at most 2.5 is reported, take d = D(Y). Otherwise use **d = −8**. The score becomes

```math
 S_{\rm obs}=\frac{2W}{x}d-H .
```

Keep every position even if the velocity is missing. Arbitrary further losses can also receive −8. This protects the null inequality, though the cost can be enormous. It cannot be implemented on a survivor list whose original denominator and geometry are unknown.

### Why the debit is safe

First use the larger cutoff b = √8. At any fixed perturbation radius t, the full circle average equals D(Z). A completely rejected circle can be replaced by −8. On a partially rejected circle put s = |Z|, measure angle from Z and let the lost arc run from −θ to θ. Write c′ = cos θ. Then b² = s² + t² + 2st c′. The mean squared component along Z minus the other square on the lost arc is

```math
 A_* = s^2+(2st+t^2\cos\theta)\frac{\sin\theta}{\theta}.
```

The mixed term averages to zero, so the arc mean in any rotated frame has magnitude at most |A*|. If cos θ is negative the negative term is bounded in magnitude by t²/π, since θ ≥ π/2 and |sin θ cos θ| ≤ 1/2. As t ≤ 1.5 b, this is below b².

For the upper bound a nonpositive coefficient on the sine ratio is harmless. Otherwise use sin θ / θ ≤ (2 + cos θ)/3, obtained by differentiating θ(2 + cos θ) − 3 sin θ. Substitution gives

```math
 A_* - b^2 \le \frac{(1-\cos\theta)t}{3}
       [4s-(3+\cos\theta)t]\le0 .
```

For the last sign, b ≥ 2s gives s/t ≤ (c′ + √(c′²+3))/3. This convex function is below its chord (2+c′)/3, itself at most (3+c′)/4. The zero-radius and tangency cases follow directly.

Replacing the lost arc by −8 cannot raise the mean. The clipped score exists for an arbitrary distribution of the perturbation radius, even without a second moment. Since every retained d at this first cutoff is at least −8, lowering the reporting cutoff to 2.5 or losing more measurements is safe with the same debit. The escape bound was used on **true** motion only.

## A fixed test

For independent geometric slots, multiply the factors

```math
 1+0.14(S_{\rm obs}-10^{-12}).
```

Reject if the product reaches 100 at the specified sample size. The tiny subtraction is a numerical cushion. The bound concerns exact arithmetic. From the weight formulas W/x ≤ 8/(3√3 π × 1.25) and H ≤ 3√3/(4π × 1.25), so the score is above −6.61. Each factor is nonnegative and has mean at most one under the null. The product therefore has mean at most one and reaches the threshold with probability at most 1%.

[What power does that buy?](POWER.md) The result assumes a known upper mass and no unaccounted direction errors or common calibration. A failure to reject could reflect time spent on radial excursions, large errors or lost observations. It would not rule out stronger gravity.
