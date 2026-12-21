# The cost of keeping just one component

[The experiment](TWO-MISSIONS.md) · [Instrument response](WINDOWS.md) · [Code and checks](checks/baseline/README.md)

For a circular orbit there is a striking geometric shortcut. Average the velocities at two instants. The result is parallel to the chord joining the two positions. Both point along the tangent at the middle time, up to a sign. Compare the mean Y with the chord velocity Z. A constant wide motion cancels in their difference D. Measuring Z perpendicular to D would remove the circular contaminant.

More precisely, for an inner period P, elapsed time T and midpoint velocity v, the instantaneous coefficients are

```math
 x=\pi T/P,\qquad Y=v\cos x,\qquad Z=v\,\sin(x)/x .
```

Identical, symmetrically timed, uniformly weighted two-coordinate fits also give parallel responses. For different scan times and directions the fitted positions and slopes apply different matrices to the two orbital axes. In the longer synthetic experiment a face-on circular orbit at 80 years with J = .50 km/s at phase 299.5 degrees leaves **9.91 m/s** perpendicular to its own measured difference, even with zero noise. The bigger problem is the older motion error. Its contribution dominates a difference measured to about 395 m/s. The [two earlier chords](CHORDS.md) in another experiment had very different precision.

## An upper bound for every rule using this reduction

Use the [specified parent and instruments](TWO-MISSIONS.md). At a clean return retain just

```math
 L=|n\cdot Z|\sqrt{|X|}/(2\pi U),\qquad
 n\perp D,\qquad |n|=1,\qquad D=(H+G)/2-Z.
```

G here denotes either recent slope. Otherwise keep a distinct speed-rejection or missing-packet bit. There is no separate X, direction, sign or discrepancy magnitude in this reduction. We bound even tests of L to unlimited precision. The [opposing laws](checks/baseline/rules.json) are the two probability arrays learned for this projection per instrument, shrinking every hidden probability by a factor of .965 and giving the rest to ordinary systems. Both clocks use the same wide parent. Either can choose its own hidden population.

For the affinity calculation define squared Hellinger distance and the resulting upper bound on power of a test with size at most α at n independent members as follows.

```math
 H^2=1-\int\sqrt{pq},\qquad A=(1-H^2)^n .
```

```math
 {\rm power}\le
  \left(\sqrt{\alpha}A+\sqrt{1-\alpha}\sqrt{1-A^2}\right)^2
  \quad\hbox{if } A>\sqrt{\alpha}.
```

Otherwise use one. Clip an upper bound on squared distance to one before taking a power. The affinity multiplies for independent pairs. Replacing the observations by the binary decision increases affinity by Cauchy–Schwarz. Inverting that inequality gives the formula. We need an **upper** bound on distance.

### Step 1 · Compare interval probabilities

In each arm use 8,388,608 new independent proposals from the [expanded aperture](FITTING.md). Generate one type on each row. Count the retained L in intervals of width .006 through 9, overflow and the speed-loss atom. Process the independent availability lottery last. The numbers passing the aperture range from 8,333,884 to 8,334,110. Conditional on that count the retained records are independent draws from the selected law.

For two categorical distributions p and q,

```math
 H^2\le Q={1\over2}\sum{(p_i-q_i)^2\over p_i+q_i}
 =\max_{|u_i|\le1}
  \{E_p(u-u^2/2)+E_q(-u-u^2/2)\}.
```

Take joint zeros as zero. The true maximizing coordinate is the difference of masses divided by their sum. At these fixed values, the two summands have range width at most 2 and variance at most 4.5 Q each. With failure allowance δ = .0001 per arm, put h equal to log(1/δ) divided by the number retained in that arm. Bernstein's inequality gives

```math
 Q\le\widehat Q+\sum_{\rm arms}\left(3\sqrt{Qh}+4h/3\right)+10^{-8}.
```

The empirical maximum dominates the empirical value at the fixed true maximizer. Solve the quadratic in the square root of Q. Check each conditional hidden probability separately by adding √(h/2) and the approximation and rounding charges. The four upper limits are below .194. [Simulation](checks/baseline/projection_loss.py) · [Full counts](checks/baseline/evidence.json).

### Step 2 · Pay for the values inside the intervals

Condition on the true orbit, measured X, G and D. Whether the velocity was rejected is now determined. The remaining Z is Gaussian. Use the Schur complement of their covariance to lower-bound its conditional SD along n. After scaling, the lower bounds on SD are .08157 and .08690. This remains true if the projected signal vanishes. A zero measured difference has probability zero. Before taking absolute values the clean part is therefore a mixture of Gaussians with a known lower SD.

Give each retained interval center either sign equally and add symmetric triangular noise of radius h, now denoting the interval width. Fold again. This is a common randomized reconstruction, so the distance between reconstructed laws cannot exceed the categorical distance. How close is each to its own original?

On a signed grid this reconstruction linearly interpolates the neighboring cell averages. It averages shifts u of the density by a probability kernel depending on location x. The shift has mean zero, second moment at most h²/3, density at most 1/h and absolute value at most 1.5 h. These follow from linear interpolation between two centers followed by uniform averaging within each cell. For a normal density f of SD s, Taylor expansion through the linear term gives the reconstruction bound

```math
 \int{(f_{\rm rec}-f)^2\over f}
 \le {3h^4\over16}\max_{|a|\le1.5h}
          \int {f''(x+a)^2\over f(x)}\,dx .
```

For detail, apply Cauchy to the second-order remainder with weight u² times the interpolation kernel times (1−t), 0 ≤ t ≤ 1. Its mass is at most h²/6. Replace the kernel in the second factor by 1/h and integrate over u and t. This contributes 9 h²/8. For a normal, completing the square gives the last integral exactly,

```math
 {e^z\over s^4}(2+4z+z^2),\qquad z=a^2/s^2 .
```

Half the resulting upper bound suffices for squared Hellinger loss. Use joint convexity for mixtures and contraction under folding. The Hellinger distance cost per side is below .002386 and .002098 respectively before the small overflow and orbit approximation charges.

The norm of the true chord velocity before Gaussian error is below 1.80 km/s on the expanded window, even allowing a factor 2.1 on a 1.50 AU light offset at either end and the wide acceleration remainder. Reaching 9 in scaled units requires more than 2.44 km/s. The largest chord error SD is below .045 km/s. Bound the two-dimensional tail by the standard normal radial survival function at the gap divided by that SD. Include outside-window leakage, divide by .97 and take a square root. Add the square root of the [orbit approximation charge](FITTING.md) divided inside the root by .97 and a distance margin of 0.00000001.

### Step 3 · Combine

Add both reconstruction costs to the upper bound on the square root of Q. Square and multiply by .80. Every missing packet has the same atom. At 800, size .01, the resulting power ceilings are **70.19%** and **65.70%**. The [joint rules](FITTING.md) on these same populations protect over more than the two opposing laws and exceed 80%. With no hidden orbits a separate projection rule can itself exceed 99%. The ceiling concerns a guaranteed detection over the stated uncertainty, not the performance on every particular population.

## What if only the old measurement is available?

Keep the geometric admission bit and, on return, both coordinates of the old position and slope. Do not reveal the numerical modern position or any modern-motion flag. An all-ordinary pair of parents suffices to give a ceiling. Here are details for [the calculation](checks/baseline/early_motion.py).

At the old epoch use stationarity to pair a true position and opposite velocities. The two signs are equally likely before the modern cut. Reveal the common old position and the unordered pair of **ordinary-clock** velocities {v, −v} under both laws. Keep the sign hidden. Internally the faster law uses {dv, −dv}, with d = 1.15. Revealing the actual speed would give away extra information. Also reveal the independent modern noise and shared trend. For a linear orbit, conditional on the position error the remaining old slope noise has minimum SD above .69 km/s. At a standardized ordinary velocity length squared w the two symmetric Gaussian mixtures have Hellinger loss at most

```math
 B(w)={\cosh w+\cosh(d^2w)-2\cosh(dw)\over
          2(e^{-w/4}+e^{-d^2w/4})^2},\qquad d=1.15 .
```

Relative to a standard Gaussian the signed-mixture density ratio is a hyperbolic cosine times a constant. Multiply the ratios and integrate, then rationalize the square-root difference and bound the denominator below by the two constant factors. The power series of the numerator has coefficients proportional to the squares of 1 minus even powers of d. Thus B(w)/w² increases. For old projected radius at least 7,996 AU, w is bounded by 1.9 times the circular speed squared there divided by .69². In the interior the mean fourth power in circular units is at most (2/3)(1−.405/2), before the upper size mask. Use the full speed squared in projected circular units bounded by sin i times (1+e cos E). Average its square with the time weight 1−e cos E and uniform orientation. Charge B at the maximum w times this fourth moment divided by 1.9².

In the edge bands of width 8 AU around 8,000 and 12,000 give away the sign, paying the ordinary Gaussian shift cost when both enter. Beyond them membership is certain or impossible except with negligible Gaussian tail. To bound mismatches use the midpoint clock 1.075 and a linearly advanced vector including the modern position error. At fixed orbital marks its length increases with the old projected radius at rate above .998 because the velocity scales as the inverse square root of that radius and total shifts are below 3.5 AU. Either actual eligibility radius differs from this midpoint result by at most .075 × .10 × T + .001 AU, allowing the fitted acceleration term. Pay half the mass in those strips for lost affinity. Finally pay for the old fit's curvature by the triangle inequality in H, allowing two millionths of an AU in each of 36 scans and at least .54 AU independent SD. Divide squared loss by .99 for geometric normalization and multiply by .8 for availability. This gives the old-only ceilings in the [table](TWO-MISSIONS.md).
