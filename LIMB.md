# A bound for every rotating map

[Guide](README.md) · [Experiment](FLASH.md) · [Grazing construction](GRAZING.md) · [Independent check](checks/README.md)

A single sinusoid is easy to distinguish from a brief flash. An arbitrary set of surface patches presents a harder problem. This proof bounds the score of a linear test without sampling spot sizes, inclinations or spin periods. It is for the even, centered comparisons in the table. All time variables below are in minutes.

## 1. Disk integration

Use the unit sphere with spin axis along the third coordinate. Write s = sin i and c = cos i, both nonnegative by reflection. The viewing direction at phase θ is v = (s cos θ, s sin θ, c). A surface normal n has projection μ = n · v. In a frame rotating with v, let x and y be its other components along (c cos θ, c sin θ, −s) and (−sin θ, cos θ, 0). Thus the axial coordinate of n is cμ − sx.

For a fixed band, subtract the midpoint of the allowed brightness range. The map I now has absolute value at most C/2. With positive part denoted by a subscript +, the two endpoint kernels are

```math
 K_1=\mu_+/\pi,\qquad K_2=3\mu_+^2/(2\pi),\qquad
 F(t)=\int I(n)K_k(n,\omega t)\,d\Omega.
```

Both integrate to one. The usual linear limb coefficient u between zero and one combines them with weights (1 − u)/(1 − u/3) and 2u/(3 − u). It is enough to bound both endpoints. The response law is constant within a band. It can differ between bands.

The angular speed ω is at most Ω = π/60. A score weights each exposure average by a coefficient. In one band let w be the sum of the corresponding rectangular densities, each multiplied by its coefficient. The checked coefficients are even and sum to zero per band, cancelling every constant and slope. Write T = 795/60 for the last exposure edge. On the positive half define

```math
 R(t)=\int_t^T w(x)\,dx,\quad
 A_z(t)=\int_t^T w(x)\frac{\sin(\sqrt z(x-t))}{\sqrt z}\,dx,\quad
 B_z(t)=\int_t^T A_z(x)\,dx.
```

Use the continuous limit at z = 0. A and B solve the oscillator equation with sources w and R respectively, with zero value and first derivative at T. Use I, J and H with a z subscript for the integrals of the absolute values of A and B over this half and the absolute value of B at zero, respectively. Solving from time zero and interchanging integrals gives

```math
 \int_{-T}^T wF=\int_{-T}^T A_z(|t|)\,[F''(t)+z(F(t)-F(0))]\,dt.
```

The initial slope cancels by symmetry. For discontinuous maps one can first smooth by averaging small rotations, prove the bounds for the smooth maps and take the limit in the original flux integral.

## 2. A patch entering view

For ordinary projection take z = ω². Define two integrals, one over the visible hemisphere and one over the limb, with arc length on the unit great circle.

```math
 U(t)=\frac{c}{\pi}\int_{\mu>0} I(c\mu-sx)\,d\Omega,\qquad
 V(t)=\frac{s^2}{\pi}\int_{\mu=0} I y^2\,d\ell .
```

In phase units the first two derivatives of μ are sy and −μ + c(cμ − sx). The clipped projection has an extra boundary term in its second derivative. In time units,

```math
 F''+\omega^2 F=\omega^2(U+V),\qquad
 U'=-\frac{\omega c s^2}{\pi}\int_{\mu=0}Ixy\,d\ell.
```

The integral of an absolute dot product over any hemisphere is π times the length of the fixed vector. Consequently the absolute value of U(0) − F(0) is at most sC/2. Charge that constant against twice H. In the remaining integral of U − U(0), integrate by parts with B on both halves. The sign differs between halves.

The crucial point is that **the same intensity on the limb** enters V and the derivative of U. Cauchy–Schwarz on the circle gives

```math
 \frac1\pi\int |y(A_z y\mp c\omega B_z x)|\,d\ell
 \le \sqrt{A_z^2+c^2\omega^2B_z^2}.
```

The absolute score divided by Cω² is therefore at most

```math
 sH_z+s^2\int_0^T\sqrt{A_z^2+c^2\omega^2B_z^2}\,dt. \tag{1}
```

## 3. Cover all periods and inclinations

For either kernel put z = k²ω² and let a star indicate the upper squared frequency z⋆ = k²Ω². Set r = ω²/Ω² and g = z⋆ T²/2. Subtract the two oscillator equations. The difference for either Y = A or B is the backward sine integral with source (z⋆ − z)Y⋆. Bounding the sine kernel by elapsed time gives

```math
 \|Y_z-Y_*\|_1\le (1-r)g\|Y_*\|_1,\qquad
 H_z\le H_*+(1-r)\min(gI_*,z_*T J_*).
```

For the second bound use either the integral of the A difference or the value of the B difference at zero. In (1) take k = 1. By the triangle inequality, reducing the speed adds at most

```math
 (1-r)g(2+\Omega T)I_*
```

to the maximum of (1) at the fastest spin. Here J⋆ ≤ T I⋆, ΩT ≤ 0.70, and g(2 + ΩT) < 1. That maximum is at least I⋆ by taking s = 1. Restoring the prefactor r gives at most the original maximum since r(2 − r) ≤ 1. Zero spin gives constant light. This argument bounds the entire period interval. It makes no monotonicity claim about a particular map.

Set κ = 0.8. Truncate the second component in the square root at cκ times the first component's magnitude. By the triangle inequality the remainder costs at most cD, where

```math
 D=\int_0^T(\Omega|B_*|-\kappa|A_*|)_+\,dt .
```

Use the square-root bound 1 + c²κ²/2 for the truncated norm relative to the first component. Multiply by 1 − c², discard the negative fourth-order term and complete the square in c. The linear-kernel score is bounded by C times

```math
 L_1=\Omega^2\left[I_*+H_*+
 \frac{D^2}{4(1-\kappa^2/2)I_*}\right]. \tag{2}
```

For a zero score set the bound to zero. An upper estimate for I⋆ is safe in both places. Increase its coefficient at each fixed c before completing the square, since that coefficient is nonnegative.

## 4. A dark limb

For the second kernel use z = 4ω². First bound the second derivative in **phase**. The negative second derivative of the kernel in the visible hemisphere is 3/π times

```math
 Q=s^2(\mu^2-y^2)+scx\mu.
```

There is no boundary mass at this derivative order. The eigenvalues of Q are (s² + s)/2, (s² − s)/2 and −s². They sum to zero and lie in [−1,1], so they are a convex combination of permutations of (1,0,−1). The integral of the positive part over a hemisphere is half the full-sphere value by evenness. It is convex and symmetric in these eigenvalues. At a vertex write the form as a squared planar radius times the cosine of twice the azimuth. The independent spherical means of that radius squared and the positive part of the cosine are 2/3 and 1/π. This bounds the hemisphere integral by 4/3. The kernel derivative integrates to zero over the sphere, giving an absolute curvature bound of 4C/π for the light.

Differentiating once more gives, still in phase units,

```math
 F'''+4F'=\frac{9cs}{\pi}\int_{\mu>0}I(c\mu-sx)y\,d\Omega
 +\frac{3s^3}{\pi}\int_{\mu=0}Iy^3\,d\ell.
```

The absolute geometric integrals are 4/3 and 8/3. Since 6cs + 4s³ ≤ 7, the right side is at most 7C/π in magnitude. In time units pay for the initial curvature against twice H and integrate the remaining term by parts against B. This gives Cω² times (8H + 14ωJ)/π. Use the period comparison above with k = 2. Here g ≤ 1.5, r(1 − r) ≤ 1/4 and r raised to 3/2 times 1 + (1 − r)g never exceeds one. The square-kernel score is bounded by C times

```math
 L_2=\frac{\Omega^2}{\pi}
 [8(H_*+z_*T J_*/4)+14\Omega J_*]. \tag{3}
```

## 5. Weather and instrument

Let the added weather W have magnitude at most m and local time derivative at most l in magnitude. The integrated absolute phase derivative of each kernel is at most h = 1 or 4/π, respectively. Integrate the derivative over the visible hemisphere to obtain these values. For ordinary projection the second phase derivative has total variation at most two. Its positive boundary mass is s². For the smooth part, the integral of the positive part of s²μ + scx over the visible hemisphere is π(s² + s)/2 by the absolute dot product identity. This bounds the negative mass by one and the full integral is zero.

One bound on the weather score is twice the integral of |R| times (l + hΩm), by a single integration by parts. For ordinary projection we have a sharper option. Split W into the initial map and the integral of its derivative. The initial map has span 2m. On the positive half each time derivative multiplies the remaining weighted kernel. With P equal to A at zero frequency, that kernel is

```math
 \int_t^T w(x)K(x)\,dx
 =R(t)K(t)+P(t)K'(t)+\int_t^T P(x)K''(x)\,dx .
```

The negative half is reflected. Combine the first two terms by the same absolute dot product identity. The second derivative term has integrated absolute mass at most 2Ω². The resulting weather bound is

```math
 2mL_1+2l\left[
 \int_0^T\sqrt{R^2+\Omega^2P^2}\,dt+
 2\Omega^2\int_0^T t|P|\,dt\right]. \tag{4}
```

Use the smaller valid weather bound for each endpoint. Add it to C times (2) or (3) and take the larger endpoint total per band. Sum over bands and add the detector allowance times the sum of absolute coefficients. This is the one-sided cost. Divide by the noise standard deviation of the contrast for the [test in the experiment](FLASH.md).

## 6. Why the numerical bounds cover the intervals

[The checker](checks/check_pulse.py) integrates backwards over constant-weight segments. With λ the square root of z it propagates the cosine transform X and the sine transform A with kernels cos(λt) and sin(λt)/λ. Then B = (R − X)/z. At zero frequency P is the integral of R. The grid includes every exposure edge.

On a cell of length d the integrated absolute error of linear interpolation is at most d²/8 times the integral of the absolute second derivative. To see this, a unit bend at distance x from the left endpoint gives area x(d − x)/2 between the function and the chord. Integrate the bound against the absolute bending measure. On the half-window let N be the integral of |w|. Safe error allowances for A and B are

```math
 \eta_A=\frac{d^2N}{8}(1+zT^2/2),\qquad
 \eta_B=\frac{d^2TN}{8}.
```

Use the oscillator equation for A and the bound N on the magnitude of its derivative for B. Trapezoids of endpoint absolute values dominate the absolute interpolant. In D bound |B| by the larger endpoint and |A| below by the minimum on the chord, then add Ω times the B error and κ times the A error. For (4) apply the triangle inequality to the two-component norm and use the right endpoint of time for each weighted trapezoid. Allow Ω and T times the zero-frequency interpolation error, respectively. R is piecewise linear on the grid.

[The integer interval arithmetic](checks/intervals.py) rounds outward separately from these integration allowances. The [reproduction notes](checks/README.md) describe the opposing maps, the Gaussian calculation and the limits of this check.
