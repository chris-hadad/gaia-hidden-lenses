# Can the sky measurements do the work?

[Study guide](README.md) · [Line velocities](VELOCITY.md) · [Statistical guarantee](CERTIFICATE.md) · [Reproduce](checks/shifts/README.md)

**Yes, under a particular distribution of orbits.** This comparison gives the ordinary and faster models separate choices of which systems contain a third star. With the original survey alone a [specific pair of those choices](OVERLAP.md) keeps the power of any test below 74% at 800. With more measurements we can get past 80% without a shared spectral reference. Here we show the gain and a reason to distrust its transfer to a real sample.

## What is being purchased?

Begin with **800 independent members** of the same [geometric window](SURVEY.md). Use a separate common-in-time radial velocity offset for each pair, except for the two known-reference controls. Randomly complete the new set for 80% of the systems. If a set is missing, use the initial velocity or its loss flag. Every row is calibrated at a 1% false-alarm limit for a single future test.

| Rule and added information | Power floor at 800 | A sufficient number of eligible pairs for 80% |
|---|---:|---:|
| One new sky position, year 15 | 84.06% | 738 |
| Three sky positions, years 3, 9, 15 | 99.99% | 239 |
| Three positions and two centroid velocities, using their difference | 99.99% | 232 |
| As above with velocities of the primary star | 99.81% | 304 |
| As above with the peak of a blended line | 99.99% | 236 |
| One rule allowing any of those three velocity responses | 99.79% | 306 |
| Known velocity reference, absolute centroid model | 99.99% | 161 |
| Known velocity reference, absolute blended peak | 98.26% | 433 |
| Four positions, years 3, 9, 15, 21 | 99.99% | 155 |

These are lower bounds rounded down to two percentage decimals and **sufficient** prices for different trained rules. A reader with both instruments can always ignore one. A worse number in a richer row shows a limitation of that particular solution. We make no claim that more information hurts the best test. The numbers include the independent missing records. They do not count two measurements of one pair as two systems.

For the 306-pair comparison each complete set buys three relative positions at 50 microarcseconds per coordinate and two differential velocities at 30 m/s, each requiring spectra of both components. The 800-member study attempts up to 2,400 positions and 1,600 differential velocities. The four-position row costs six more years. All assume a known total mass and distance and the same calibrated noise model. See [the observing conditions](VELOCITY.md).

## The two populations can both change

Keep the [original physical population](SURVEY.md). The wide semimajor axis is uniform in its logarithm from 3,800 to 125,000 AU. Eccentricity has density 2e/0.81 from zero to 0.9. Time and orientation are uniform. Use the measured separation, first velocity cut, original vetoes and all loss flags. The stars are at 150 parsecs and the total mass is one solar mass. Only the wide clock changes by 15%.

For each law, freely assign probabilities to ordinary pairs and inner orbits at 41 nodes equally spaced in log semimajor axis inside each of eight eccentricity intervals. Interpolate probabilities linearly between neighboring size nodes. Keep the probability of an inner orbit at most 20% **among the geometric members**, before the first velocity cut. The true proportion realized in a random survey can differ. There is no common set of fitted weights or required preferred region for companions.

The [settings](checks/shifts/settings.json) specify 16 positive speeds for the center-of-light chord over 5.5 years, up to 0.50 km/s. For each speed take the hidden period uniformly from 40 to 80 years. Solve for the mass ratio with the low or high solution of the light relation. Assign probabilities to both solutions where they matter. The combined rule allows one centroid, two primary and two blended responses per positive speed, or **81 choices at each node including ordinary**. These choices are made before generating the period and the independently rotated circular orbit. Conditional on the entire wide orbit and inner scalars, rotate the inner frame uniformly and independently and give it independent uniform phase. The population choices cannot anticipate the phase or the measurement noise.

## Use the early measurement a second way

Write Y for the slope between years 3 and 15 and B for the position at year 9 minus the average of those endpoints. The original position X alone tells us whether the observed later line would have reached the early measurement. Its discrepancy is

```math
X-X_3+\frac{3Y}{U},\qquad U=4.74047 .
```

The factor U converts AU per year to km/s. With an original velocity in hand, its difference from Y supplies another check. Compare these **jointly** with B. If the first velocity was suppressed, retain the discrepancy in position. Never enter a true velocity for a missing one.

For a circular contaminant, let p be its projected displacement at year 9 and q the projection of the equal-length perpendicular tangent. Write θ = 12π/P for period P in years. The inner terms of Y and B are

```math
Y_i=U\,q\,\sin\theta/6,\qquad B_i=(1-\cos\theta)p.
```

The position discrepancy has coefficients cos(1.5θ) − cos θ and 1.5 sin θ − sin(1.5θ) on p and q respectively. Remove the first coefficient using B and the result estimates the contaminating velocity, with a period-dependent gain. The first velocity contrast has a similar form.

The [summary code](checks/shifts/summaries.py) combines these estimates at a trial period of 60 years and shrinks the correction at low signal. It also keeps a low-curvature speed and direction score. The trial period may be wrong. We calibrate with the **whole** specified period distribution, including mistakes in the correction, the actual sky motion, the common measurement errors and the censored velocity. The [one-position rule](checks/shifts/single.py) instead compares the original velocity to the longer slope from X to year 15. Speed alone loses the diagnostic.

Every complete or incomplete observation gets a single bounded real score from a fixed [lookup table](checks/shifts/scores.json). The decision uses a sum and a small independent randomization. It can exploit differences spread across several cells that would vanish in one count. [How we bound the risk](CERTIFICATE.md).

## Tests that failed

Return to the [specific adverse populations](OVERLAP.md), use an independent full-parent generator and group the first 484,800 geometric records of each setting into 606 surveys of 800. Include the original losses and every missed set. The same random assignments across settings give paired comparisons. Do not aggregate them as independent confirmations.

| Change under ordinary gravity | Rule applied without recalibration | False alarms in 606 surveys |
|---|---|---:|
| Centroid line, calibrated | Known centroid | 1 |
| Fitted blend instead, half of the hidden systems on each mass branch in expectation | Known centroid | **547** |
| Fitted blend with only the faint branch | Known centroid | 1 |
| Fitted blend, using its own calibrated rule | Known blend | 0 |
| Random 100 m/s offsets reused on both dates, centroid response | Known centroid | 599 |
| Original uniform periods | Three positions | 2 |
| All hidden periods at 80 years | Three positions | **482** |
| Eccentricity 0.45 inside the close systems | Three positions | 606 |
| Faster apparent motions more likely to complete | Combined velocity changes | 136 |

[Recreated totals](checks/shifts/failures.json). A zero observed count does not establish zero probability. With one-sided simulation error 0.000002 per assigned stress endpoint, the 547 and 482 cases imply false-alarm probabilities above 83.6% and 71.2% respectively. These are **failures outside the assumed measurement or population model**. Reusing a good threshold in another model can be disastrous. At eccentricity 0.45 the original image or curvature flags can change as well. In the last row, completion is certain above a normalized new sky speed of 0.65 and 60% otherwise. The total number completed changes little. The selection effect does not.

The 80-year case motivated [a test with no chosen period distribution](CHORDS.md). It covers the full interval at a different time cost. The [depth counterexample](DEPTH.md) is a separate question about what happens if the wide viewing geometry is also free.
