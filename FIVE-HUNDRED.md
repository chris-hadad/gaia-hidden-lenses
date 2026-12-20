# A test that needs direction

[Overview](README.md) · [Why the integrals are reliable](INTEGRALS.md) · [A population that defeats the test](STEADY.md)

Consider an extreme comparison. Two models of wide stellar pairs predict **exactly the same distribution of apparent speeds, even if we also know the separation of each pair**. No amount of additional sampling of those quantities distinguishes them. Give us the two components of the same velocities, and a test on 500 independent systems has over 80% power at under 1% false alarm.

There is a price for that statement. The ordinary pairs here have circular orbits with a known common radius. A bad record is allowed to be almost anything. That freedom can describe a mistaken association or a corrupted measurement. We haven't proved that a particular class of undetected triple stars could produce the bad records. [A separate experiment](CLOCKS.md) treats physical inner orbits.

## A geometric check

Imagine a one-solar-mass pair in a circular orbit of radius 8,000 astronomical units (AU). The Newtonian relative speed V is about 0.333 km/s. Keep this as the unit of velocity in **both** models. The alternative multiplies the gravitational parameter of the outer orbit by 1.3225, so the speed factor d is 1.15. This is a comparison of inverse-square laws, with a known mass. The same scaling could come from changing that mass.

Choose a uniform orbital phase and a uniformly oriented orbital frame. Assume a common sky plane, known distance and exact projected separation R. Let z be the absolute cosine between the three-dimensional separation and the line of sight. On a sphere it is uniform between zero and one. We can infer it here only because we know the radius.

```math
z=\sqrt{1-(R/8000)^2}.
```

Use the interval 0.35 to 0.75 in z, corresponding to about 5,292–7,494 AU. It accepts 40% of clean orientations. At each z, one component of motion lies along the apparent separation and one across it. In units of V, the velocity lies on an ellipse before measurement error. The angle φ is uniform.

```math
(Y_R,Y_T)=d(z\cos\phi,\sin\phi)+0.12(G_R,G_T).
```

The two G variables are independent standard normal errors. This is close to 40 m/s per component. A circular orbit in space can have a low measured speed when much of the motion is along the line of sight. Along the projected separation the motion is reduced by z. Across it the motion is undiminished.

**Count a hit** if the point is outside an intermediate ellipse.

```math
(Y_R/z)^2+Y_T^2>1.075^2.
```

Before noise the left-hand side would be exactly the square of d. This is where keeping the direction helps. One can even censor velocities faster than 2.5 times the Newtonian circular speed at R. Every such record counts as a hit because that cutoff is above the whole ellipse. Keep the rejection bit and the original denominator. A discarded row with no record of why it disappeared is a different problem.

## What 20% means

For each independent record draw either from the clean law or, with probability at most 0.20, from an arbitrary replacement distribution in the chosen interval. This is a population mixture. It does not authorize an adversary to see 500 clean outcomes and rewrite the most useful 100 of them. The replacement distributions can differ between the two gravity models. The bound applies **after selecting the separation range and before looking at velocity**. It is a hypothetical error budget, not an estimate from a survey.

The [calculation](INTEGRALS.md) bounds the probability of a clean hit. Give all the bad records to the wrong side.

| Population | Clean hit probability | Worst allowed probability for the test |
|---|---:|---:|
| Newtonian | about 0.3596, below 0.361 | at most 0.4888 |
| 15% faster | about 0.7014, above 0.700 | at least 0.5600 |

Use **271 or more hits in 500**. Exact binomial tails at the two bounds give false alarm below 0.977% and power above 80.4%. Independent nonidentical hit probabilities obeying the same individual bounds also work by coupling to uniform random draws. A fixed count has a discrete threshold. More records require recomputing the rule.

## Why a speed-only test can fail completely

Let P and Q be the clean distributions of the retained geometry and speed, before any speed cut. Their total variation distance D is the largest difference between their probabilities of the same event. It is also half the integral of the absolute density difference. For contamination probability ε, the two mixture families intersect precisely when

```math
 D\le \frac{\epsilon}{1-\epsilon}.
```

Here is the construction. Take the larger of the two clean densities pointwise. Its integral is 1 + D. Multiply by 1 − ε. If the mass is at most one, fill the shortage with any common probability density scaled to fit. The result dominates each scaled clean density. The difference from either one is nonnegative and has mass ε, exactly what is needed for that model's bad records. Conversely any match must dominate both. Densities can be taken relative to the sum of the two measures. This is the usual [contamination model](SOURCES.md). Give each replacement any direction to extend it to a complete two-component record.

For ε = 0.20 the threshold is 0.25. Our [upper bound](INTEGRALS.md) on D is **below 0.238**. Therefore two allowed models give *the same entire speed and separation law*. The sky position angle can be kept uniform in both. Speed cuts, histograms, fitted curves and any number of independent draws cannot separate that pair. A size 1% test restricted to these inputs has at most 1% power against it. Additional fields that reveal corruption could change this.

### Keep the geometry identical at each position

A narrower version even keeps the same contamination probability at **every** separation. Use 0.50 to 0.60 in z, about 6,400–6,928 AU. The conditional speed distance is below 0.242 everywhere in that interval. Make the construction separately at each position. The same conservative hit bounds and 271-of-500 rule apply after averaging over the clean uniform z. This restriction accepts just 10% of clean orientations. A fixed list of 500 specified radii need not have the same hit probabilities.

## What would undo it?

The speed-only failure uses unconstrained bad measurements. If the error is an independent, circularly distributed velocity with a known bound on its frequency, [a stronger speed test](SPEED.md) is possible. The directional success also depends on a precise orbit model. Incorrect radius turns the division by z into the wrong correction. Eccentric orbits have an extra radial velocity. Even immaculate positions and velocities may then carry too little information in the wider model.

The [explorer](motion.html) shows how a change in mass calibration affects the count at the stated contamination allowance. The 500-record guarantee is for a specified experiment with the given clean law. We chose the interval, noise and statistic while studying synthetic examples. We have no evidence that 500 such independent calibrated pairs exist in a survey. This is a new design calculation, with no survey trial or evidence for either force law.
