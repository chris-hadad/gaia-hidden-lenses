# When a perfect snapshot is not enough

[Overview](README.md) · [The circular comparison](FIVE-HUNDRED.md) · [Check the constants](checks/steady.py)

In the circular example, direction rescues a comparison that speed loses. Does it always help enough? Suppose an observer could obtain all three components of separation and velocity without measurement error for each clean pair. We can still construct two models whose **complete recorded snapshots have identical distributions** when up to 20% of the records can be arbitrary replacements.

The change is in the population of ordinary orbits. We keep known mass, random orientations, uniform time on each orbit, the 15% velocity dilation and the same contamination convention. Now there is a broad distribution of sizes and eccentricities. Even after excluding every orbit that ever comes within 250 AU, the example works at each projected separation from 4,000 to 32,000 AU.

## A population that stays put statistically

Let r denote actual separation in AU, v the three-dimensional relative velocity and μ the gravitational parameter. Use the following probability density in Cartesian position and velocity, up to a common normalizing constant. The positive part vanishes when the expression inside it is negative.

```math
 f_\mu(\mathbf r,\mathbf v)=\mu^{-3/2}
 \left(\frac1r-\frac1{64000}-\frac{|\mathbf v|^2}{2\mu}\right)_+.
```

This depends on the conserved binding energy, so the distribution is stationary and supported on bound Kepler orbits. The isotropic velocity at any position is particularly important. Before the closest-approach restriction the eccentricity density at fixed semimajor axis is 2e. One can see this by using specific angular momentum L. On a fixed energy surface the phase volume is proportional to L dL times the radial travel time. The common period leaves L² uniform, and L² is proportional to 1 − e².

Write s = 1/r − 1/64000. Integrating over velocity gives spatial density proportional to the positive part of s to the power 5/2. This is integrable even at the center because the volume element contributes r². The position distribution is identical for both laws. A change in μ just scales every conditional velocity by the square root of the ratio.

## Full velocity overlap

In units of the local Newtonian maximum speed in this model, √(2μs), the speed density at a fixed position is

```math
 p(w)=\tfrac{15}{2} w^2(1-w^2),\qquad w\in(0,1).
```

The faster model has density p(w/d)/d, with d = 1.15. Both have uniform directions. Their positive densities cross just once in the interior, at the square root of t.

```math
 t=\frac{1-d^{-3}}{1-d^{-5}},\qquad
 D=t^{3/2}(1-d^{-3})<0.19253.
```

The second expression is the difference between the two integrated probabilities up to that crossing. That is the total variation distance even for the **full velocity vector**. The value is independent of position. Since the spatial law agrees, it is also the joint distance on conditioning only on the projected position and still giving the observer the depth.

## Exclude tight passages

Restrict each population to pericenter, or closest approach, at least b. This property is conserved. It selects the same fraction in the two worlds at each radius because the rescaling preserves orbital shape. These are still steady populations.

If the orbit comes closer than b then L² is below 2μb, since for a bound orbit L² equals μ times pericenter times (1 + e). In the normalized velocity ball the squared speed in the two directions perpendicular to the **three-dimensional** separation has density 2.5 times (1 − u) to the power 1.5, for u in [0,1]. This follows by integrating the parabolic ball density along its remaining axis. Hence the fraction removed at a given r is at most

```math
 \frac{5b}{2r(1-r/64000)}.
```

At fixed projected radius R, write r = R + (64000 − R)y. The conditional density in y is proportional to

```math
 y^{-1/2}(1-y)^{5/2}r^{-3/2}(r+R)^{-1/2}.
```

The last two factors decrease with y. They can only decrease the mean of the increasing function 1/(1−y), by the sign of their covariance with it. Without them the beta integral gives 6/5. Bounding 1/r by 1/R thus bounds the removed fraction by 3b divided by R(1−R/64000). Throughout the stated range the denominator is at least 3,750. At b = 250, removal is at most 20%.

Here we can charge that loss just once. For a bound state with r above b, the pericenter condition is equivalent to

```math
 \left(\frac{r^2}{b^2}-1\right)v_t^2-v_r^2
 \ \ge\ 2\mu\left(\frac1b-\frac1r\right),
```

by asking whether the energy is low enough for the effective potential at b to bar the passage. The subscripts are true transverse magnitude and radial component. On the intersection of the original supports, passing this requirement under the stronger force implies passing it under the weaker one at the same physical state. The pointwise smaller density loses at most the rejected fraction f of the faster population. The two remaining laws both divide by 1 − f. Their new overlap is at least (1−D−f)/(1−f), so the new distance is at most D/(1−f).

| Minimum closest approach | Upper bound on removed fraction | Bound on distance | Replacement probability sufficient for a match |
|---:|---:|---:|---:|
| 20 AU | 1.6% | 0.19566 | 16.4% |
| 100 AU | 8% | 0.20927 | 17.4% |
| 250 AU | 20% | 0.24066 | 19.5% |

Apply [the common-density construction](FIVE-HUNDRED.md#why-a-speed-only-test-can-fail-completely) at each projected position. The clean projected position laws agree after the restriction. Thus the observer can know the projected position exactly and the bad records can keep it. Their reported depths and velocities can be arbitrary. Taking away information, adding the same measurement process or applying the same screen to those snapshots cannot break equality.

**What the example does not show.** The replacements are unrestricted errors in the reported state. They need not themselves be drawn from a stationary population or result from adding independent hidden stellar velocities. The frequency needed is a sufficient bound. There is no claim of that error rate in a survey. A measured acceleration, well-calibrated identification of companions, or positions at later times supply information outside this snapshot model. [What a second baseline can change](CLOCKS.md).
