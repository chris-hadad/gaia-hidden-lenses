# Four sky positions without choosing a period

[Study guide](README.md) · [Try the observing schedule](lines.html) · [Calculate the bound](MOMENTS.md) · [Changing orbital shapes](HARMONICS.md)

The [three-position test](POPULATIONS.md) gave strong guarantees for uniformly distributed hidden periods. Concentrating them at the long end of the very same interval broke the calibration. Can the sky reveal which part of the velocity to trust **without fitting a period**?

For a circular hidden orbit, two stretches of motion with the same midpoint are parallel in space. Projection onto the sky preserves the relation. The wide orbit changes very little during the observations. Subtract the two velocity vectors to estimate the line of the hidden motion. Then measure the component **across** that line.

The difference can be much noisier than the contaminating velocity. We need a guarantee that accounts for estimating the direction from the same positions.

## The price

Start with 800 independent geometric members. Book four relative positions on every member, regardless of any initial velocity loss. For each assume 50 microarcseconds of independent Gaussian error per coordinate and an independent 80% chance of a complete set. No spectral velocity is used. At years **3, 12, 21 and 30**, the following rule achieves at least **84.57% power** against 15% faster orbits at a 1% false-alarm limit. This is a different and longer experiment than measuring at years 3, 9 and 15.

* The original mass, distance, geometric selection and wide population from [the survey](SURVEY.md) remain. Sizes are log-uniform and the eccentricity distribution is truncated thermal. Use every eligible pair before the speed cut.
* Hidden systems are at most 20% of that population. Give them **any joint distribution** of period in 40–80 years and center-of-light chord speed from zero to 0.50 km/s over the original 5.5 years. They can favor particular wide sizes and eccentricities in completely different ways under the two gravities. There is no grid. The inner orbit is circular. Conditional on the full wide orbit and the inner scalar parameters, draw its frame by an independent uniform rotation and its phase uniformly and independently. The two light solutions are both allowed.
* Require 610 complete systems, keeping the first 610 in original order. Otherwise return no detection. The chance of enough sets is 99.59%. The result includes the chance of shortage.
* Timing, independent noise and direction matter. The [extended calculation](HARMONICS.md) allows uncertain wide eccentricities or small inner eccentricities at different prices. A real measurement would also need calibration of masses, distance, perspective, registration and the center of light. We have not demonstrated independent measurements on these scales.

## Compute the score

Let h be the number of years between adjacent positions. Form velocity Y over the short central interval of length h, velocity Z between the endpoints of length 3h, in km/s. Set

```math
D=Y-Z,\qquad W=(Y+9Z)/10.
```

Use a unit vector n perpendicular to the observed D, with a uniform random direction on a tie. For measured separation r in AU at the original middle date, the score is

```math
S=\frac{r(n\cdot W)^2}{V^2},\qquad V=2\pi(4.74047).
```

At h = 9 require a sum of at least **149.000878** on the 610 complete sets. The [calculation](checks/shifts/arc_price.py) keeps the unrounded cutoff. Rounding up by less than one millionth changes the final bound by less than one part in a million here.

## Why the unknown period can drop out

For a circular orbit, take the angle x = πh/P for true period P. The contribution to Z is the contribution to Y times a scalar ρ. The inner term of W is therefore b times the inner term of D.

```math
\rho=\frac{\sin(3x)}{3\sin x}
     =\frac{1+2\cos(2x)}{3},\qquad
b=\frac{1}{1-\rho}-0.9 .
```

This is an identity on a finite orbit segment. Over the menu of spacings, b is positive and largest at P = 80. The observed direction of D, rather than the value of b, defines the score.

Let s be the position error in AU. At 150 parsecs, 50 microarcseconds means s = 0.0075 AU. The long interval contains the short one. Y and Z use disjoint pairs of endpoint measurements. The coordinate errors in Y and Z have SDs u and u/3, where u = √2 × 4.74047s/h. Consequently W and D have **independent Gaussian errors**, with SDs u/√10 and u√(10/9). This independence results from the weights. Overlapping time spans by themselves do not make measurements independent.

## A noisy direction still gives a bound

Set aside the small true difference between the two wide chords and write D = d + ε, with d the inner contribution. We put the true wide difference back in the [probability calculation](MOMENTS.md). At fixed d, consider the event that the magnitude of the component of d perpendicular to D exceeds t.

For t between zero and the length of d, draw two rays from the origin at angles ±arcsin(t/|d|) to d. The event lies outside this cone. Each of the two exterior half-planes is at distance t from the true tip d. The probability is therefore bounded by twice the upper tail of one coordinate of ε. For t at or above the length of d, the event is impossible. The bound also holds at zero signal.

Thus the absolute residual from the hidden orbit has tails no larger than the absolute value of a normal variable of SD b times the D error. At h = 9 the component noise of D is **5.89 m/s** and b is at most 5.361. The resulting upper scale is **31.57 m/s**. At h = 6 it grows to **113.62 m/s**.

Before applying the displaced position cut, a uniform rotation about the line of sight makes n uniform independently of the signed residual, conditional on the wide orbit and the inner scalar parameters. Reflection about D gives both residual signs. The W noise is independent. Adding that Gaussian preserves the absolute-tail ordering because the probability of a centered interval decreases as a fixed shift moves away from zero. The unknown population can change the scale of the leakage. The bound holds even for an arbitrarily small true difference. The scale controls a Gaussian tail. Individual residuals can be larger.

Uniform orientations of either orbit considered separately do not suffice. If the planes coincide, an edge-on wide plane can also fix the apparent line of the inner motion. Such aligned-plane tests are outside this guarantee.

## Does the failed endpoint still satisfy the cap?

Yes, with the simulation qualification below. Changing the hidden periods to 80 years changes the starting light displacement. The previous selected fraction cannot simply be reused. Couple the original and new populations at fixed true wide geometry, occurrence and noise. For admission G and hidden indicator I the probability cap is equivalent to a nonpositive mean of G(I − 0.20). On the [earlier geometric proposal](checks/companions/parents.py) the two [one-sided bounds](checks/companions/results.json) for that mean are below −0.00253 and −0.03543.

Both displacements, including center error, are below 1.38 AU. Admission can change only on the two strips within 1.38 AU of 8,000 or 12,000. Under the same log-radius proposal their combined probability is below 0.00142. Even charging that entire amount to each mean leaves both negative. Thus the particular endpoint populations are covered by the new test. This connection uses the two earlier numerical allowances of 0.00025 each. The general analytical statement for any population satisfying the cap does not depend on the simulation.

## What this rules out and what remains

At 50 microarcseconds per coordinate the same calculation at six-year spacing does not demonstrate 80% power at 800. A sufficient price with that error and spacing is 5,630 complete sets. At ten microarcseconds the shorter schedule gives a lower bound above 88% including losses at 800. These are sufficient prices, neither necessary conditions nor a telescope specification.

The result protects the period and amplitude distribution within stated limits. It still needs a restriction on orbital shapes. In an ellipse the short and long chords need not point in the same direction. [How much that changes](HARMONICS.md) · [What each calculation checks](checks/shifts/README.md).
