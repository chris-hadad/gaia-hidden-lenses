# When the extra orbit is independent

[Experiment](SURVEY.md) · [The coupled case](OVERLAP.md) · [Reproduce](checks/companions/README.md)

Keep the wide-orbit distribution fixed. Let at most 20% of the geometric members have a companion, independently of the wide orbit in the original parent. The period P can have **any** distribution on 40–80 years. The center-of-light chord amplitude J can depend on P and can have any distribution up to 0.50 km/s. Keep uniform phase, isotropic orientation and the measurement model.

With 800 independent members, one randomized count test has **at most 0.922% false alarm and at least 82.98% power** under these assumptions, with the numerical confidence cost below. This is enough to distinguish the two settings. The [coupled example](OVERLAP.md) has the same mass and outer-orbit law and obeys the same 20% limit, but no count or more elaborate test can guarantee 74% power there.

## One hit per record, at most

Use the measured speed in units of V/√R. Fold the angle between motion and separation into 0–90°.

* Count a hit for speeds from 0.75 through 1.5.
* Also count 0.60 through 0.75 if the angle is at least 45°.
* Remove the hit for speeds from 1.35 through 1.5 if the angle is less than 22.5°.
* A rejected velocity still carries information. For R below 8,000 × ∛1.5 AU, use an independent coin with hit probability 0.81. For other rejections count no hit.

Require at least 398 hits. The coin is how this rule gives fractional weight to some records while retaining an exact binomial calculation. It is a new independent draw for each applicable system. We chose the rule on training simulations and rounded the coin before the continuous check.

## Protect the gaps between simulated amplitudes

For a moment ignore the position shift from the center of light and the central error. Keep inner velocity, measurement noise, the actual speed selection and the missing bit. At fixed J this proxy no longer depends on P. Its inner velocity vector is simply a uniform three-dimensional direction times J, projected onto the sky.

At each of 129 equally spaced amplitudes from zero to 0.50 km/s use 8,388,608 proposals. The [generator](checks/companions/parents.py) samples the geometric length uniformly in log in the window and the other marks at uniform time and orientation. Invert to the true semimajor axis and assign zero mass outside its support. This estimates an unnormalized probability in the units of k in [the geometry calculation](OVERLAP.md#geometry-and-finite-time). Protect a null hit and an alternative miss separately, each with the one-sided Hoeffding addition √(log(129/0.0005)/(2 × 8,388,608)). The union bound works with shared proposals.

For any score in [0,1], smoothing by an isotropic Gaussian of coordinate SD σ bounds its second directional derivative by 1/(2σ²). Integrate the absolute second derivative of the normal density, halving because its signed integral is zero. This gives 2φ(1)/σ² with φ the standard normal density. Projection of a unit vector only reduces the bound. Linear interpolation therefore costs at most the following at any intermediate amplitude, for spacing Δ.

```math
 \frac{\Delta^2}{16\sigma^2}\lt 0.000471.
```

## Why the actual positions are covered

Use the [change of variables](OVERLAP.md#integrate-the-actual-observations) at fixed measured R. Write (a,b) for the two coordinates of the position shift divided by R, of norm at most ρ = 0.000173. Given the true velocity, a circular inner radius is uniform on a perpendicular circle, so the displacement plus the independent central error is conditionally symmetric. Here we use independence from the **entire** wide orbit.

Set u = √(1 − b²), h = u − a and w = 1/(hu). Let m be the wide velocity in the proxy and j the projected inner velocity in km/s. The Gaussian mean changes by

```math
 D=(u-ib)(m/\sqrt h+j)-(m+j).
```

For |m| ≤ 0.54 and |j| ≤ 0.50, use |u − 1| ≤ ρ², |w − 1| ≤ 1.01ρ, |w − 1 − a| ≤ 5ρ² and |1/√h − 1 − a/2| ≤ 2ρ² by Taylor expansion. Thus |D| ≤ 1.4ρ. Removing the linear term am/2 − ib(m + j) from wD leaves norm below 6ρ². The linear terms average to zero. A first derivative bound of 1/σ and the second derivative bound above give a cost at most

```math
 \rho^2\left(5+\frac6{\sigma}+\frac{1.001(1.4)^2}{4\sigma^2}\right).
```

This used the proxy mask for the upper semimajor axis. The actual mask can differ only in a band of viewing cosines of width at most 2.01ρ times (R/(125000x))² divided by 0.279. This follows by differentiating the cosine limit, since the largest argument is 0.96(1 + ρ). Multiply by 1.001 and average with time weight x. Together with the [finite wide-chord cost](OVERLAP.md#geometry-and-finite-time), **0.00005** in unnormalized probability covers all three changes. The geometric denominator for every component exceeds 1 − 0.004553 − 0.00005, so use 0.9953.

Take the larger adverse probability over amplitudes, add the guards and divide by the denominator. Mix the ordinary and worst hidden probabilities with the **post-geometry** fraction. This gives a null hit probability below 0.455311 and a faster hit probability above 0.513723. Use unrounded values for the [computed tails](checks/companions/README.md).

This is a claim about the specified continuous family. A companion preference for slow parts of the observed population, a different mass scale or a changed noise law can defeat it. The [extra visits](FIVE-VISITS.md) face a different set of assumptions.
