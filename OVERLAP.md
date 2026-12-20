# Why 800 pairs can fall short

[Experiment](SURVEY.md) · [Independent population](INDEPENDENT.md) · [Follow-up](FIVE-VISITS.md) · [Reproduce](checks/companions/README.md)

**A test of the whole record.** In one artificial population the relative speed increases by 15%. In another, ordinary gravity and small inner orbits make almost the same predictions. The two populations have the same wide-orbit distribution and mass. Fewer than 20% of systems in each have inner companions, both before and after geometric selection. Those companions favor different wide orbits in the two populations.

At 1% false alarm, **no test of the recorded positions, velocities and rejection bits can guarantee 74% power** against this pair of laws with 800 independent geometric members. Here “guarantee” means worst-case detection probability. A test might do extremely well on a friendlier population. This is a one-sided numerical bound under the stated model. It does not prove exact equality or describe a measured catalogue.

## Where the ambiguity comes from

The [ordinary population](checks/companions/choices.json) puts much of the extra motion into wide orbits seen near their slow ends. A system with a small enough semimajor axis can enter a large projected window only when the components are far apart. The hidden subsystem can make the pair appear faster there. The alternative can fit a different population of hidden orbits. The calculation below lets position and both velocity directions expose any mismatch.

## Which distance matters?

Write p and q for probability densities relative to one measure, including a point mass for the censored velocity. The squared Hellinger distance and affinity are

```math
 H^2=\tfrac12\int(\sqrt p-\sqrt q)^2,\qquad
 A=\int\sqrt{pq}=1-H^2.
```

Affinity multiplies for independent records. A yes-or-no decision can only increase it, by Cauchy–Schwarz on each decision region. A randomized test gets an independent random input with the same law on each side, which leaves the original affinity unchanged. Put a = Aⁿ. For size at most α, if a exceeds √α the power is at most

```math
 \left(\sqrt{\alpha}\,a+\sqrt{(1-\alpha)(1-a^2)}\right)^2 .
```

This follows by taking the inner product of the two unit vectors of square roots of the outcome probabilities. Otherwise use the trivial bound one. We obtain a single-record H² below 0.000650. With the unrounded numerical bound the ceiling is 57.76% at 500 and 73.85% at 800. It remains below 80% through 964. No claim that 965 suffice.

## Integrate the actual observations

At eccentric anomaly E put x = 1 − e cos E. Uniform E proposals get time weight x. Take z uniform on [0,1] for the absolute viewing cosine of the separation, s = √(1 − z²) and φ uniform around that separation. The true projected radius is t = aₒ s x for outer semimajor axis aₒ. In units d V/√t the instantaneous sky velocity, written as along plus i times across, is

```math
 m=\sqrt{s/x}\,[s e\sin E+\sqrt{1-e^2}(z\cos\phi+i\sin\phi)] .
```

These are just the two projections of the radial and tangential Kepler velocities. The sign of the depth can be absorbed into the rotation. For the inner circle draw a random unit radius and a uniform perpendicular velocity direction in three dimensions. Keep both projections. Let δ be the inner position shift plus central error in the true projected frame. Its norm is below 1.38 AU.

At a fixed observed length R the preimage and Jacobian are

```math
 u=\sqrt{R^2-(\Im\delta)^2},\quad t=u-\Re\delta,\qquad
 \frac{d\log t}{d\log R}=\frac{R^2}{ut}.
```

Enforce the true limits on aₒ = t/(sx). Rotate the sum of the two projected velocities by (u − i Im δ)/R. The absolute angle of the observed separation stays uniform and independent of this rotated record. Reflection across the separation and reversal of time make each velocity sign a symmetry after conditioning on R. Average all four signs in the integral.

An implementation detail matters here. Drawing the hidden population at the *observed* radius could destroy stationarity. Let y be the log grid coordinate at aₒ = R/(sx), and b the correction log(t/R) in grid units, of magnitude below 0.0011. Draw w uniform on [−0.0011, 1.0011]. Use the row at floor(y + w), clamped to the grid. Draw a type from that row, solve for t, and keep it with weight 1.0022 if b ≤ w < 1 + b, zero otherwise. For each type separately, changing variables to w − b leaves a uniform integral over [0,1]. That gives exactly the specified linear interpolation at the true orbit size.

## Geometry and finite time

Use R uniform in log on [8,000,12,000] in the integral. The resulting masses before normalization are the geometric probabilities divided by

```math
 k=\log(1.5)/\log(125000/3800).
```

Both masses exceed 0.9947. First ignore δ. The lower orbit limit never binds. With b = R/(125000x) ≤ 0.96, the upper limit removes a fraction of viewing cosines

```math
 1-\sqrt{1-b^2}=\tfrac12 b^2+\frac{b^4}{2(1+\sqrt{1-b^2})^2}.
```

Average with time weight x. The uniform E means of 1/x and 1/x³, averaged also over uniform e², are 2/(1 + √0.19) and 1/(0.19√0.19). These follow by integrating the reciprocal of a constant minus e cos E, then differentiating twice in the constant. The log-window means of the second and fourth powers of R/125000 are below 0.006314 and 0.00004203. Loss is below 0.004553. Moving either edge by at most 1.38 AU costs in total less than 0.00072 for entry or for exit, by the two log-width ratios to log(1.5). Thus 0.9947 suffices. For two unnormalized measures of masses c and d, expanding the square shows that H² after normalization is at most the original squared-root integral divided by √(cd).

We keep the **finite inner chord**. The instantaneous wide velocity in the integration needs a correction. During these visits the wide separation stays above 7,990 AU by the escape-speed bound. The third derivative of position has norm at most twice the force parameter times the space speed divided by 7990³. Multiplying by UT²/24 bounds the chord error in km/s. For an equal-covariance Gaussian the Hellinger distance is at most the mean shift divided by √8 times the coordinate SD. Use 0.000001 on H for both laws combined, before powering.

## An upper bound without discarding velocity information

A close match of velocity bins gives a **lower** bound on the distance. We need the other direction. At one R average Gaussian densities over random orbits for each world. Sample a square lattice of spacing twice the error SD, translated uniformly over a cell, multiplying densities by cell area. Keep every node in the reporting disk. Pool all remaining weight into one outside atom.

For each interior point the squared-root loss on random mixture estimates is an upper bound **in expectation** by joint convexity. Averaging over translations integrates this interior loss exactly in expectation. At the outside atom apply the same convexity to both orbits and translation. This is why the comparison constrains a test that can use velocities between grid points.

[Integration code](checks/companions/integral.py). Pair E with E + π so the average time weight is one. The Jacobian and interpolation weight give total orbit weight below 1.003. In one coordinate the infinite lattice sum of the folded normal is

```math
 1+2\sum_{m=1}^\infty e^{-\pi^2m^2/2}
       \cos(2\pi m u)\cos(2\pi m v)
```

for center and grid phase u and v in step units, by Fourier expansion. Terms beyond m = 2 cost less than 2 × 10⁻¹⁹. The two-coordinate mass is below 1.003 × 1.01439², hence each batch loss is below 1.034.

### Pay separately for rare large losses

Let Lₙ be the random loss of an n-mark batch. Subdivide it into groups at the same R and translation, keeping opposite anomalies together. Convexity implies that the expected positive part of Lₙ − c is no greater than for a smaller group. Integrate over R and translation. The smaller groups can now be simulated independently. Twice using this observation gives an upper bound on the unnormalized H².

```math
 E\min(L_{32768},0.010)
 +E\min((L_{1024}-0.010)_+,0.060)
 +E(L_{128}-0.070)_+ .
```

For the three terms use 5,120, 32,768 and 327,680 independent batches respectively. They have ranges B of 0.010, 0.060 and 0.964. None of the excess is dropped. For n independent summands Xᵢ of one kind the product of (1 − Xᵢ/B) has expectation (1 − E Xᵢ/B)ⁿ. Markov's inequality gives the following upper confidence limit, with error 0.001 per term.

```math
 B\left[1-\exp\left(\frac{\log(0.001)+\sum_i\log(1-X_i/B)}{n}\right)\right].
```

Use B itself on saturation. Add 0.000003 to the sum for numerical tolerance, divide by 0.9947 and apply the outer chord correction on H. Separately verify the two 20% geometric caps with fresh proposals and one-sided Hoeffding bounds, error 0.00025 per population. The original caps follow by integrating the table weights. [Statistical and numerical limits](checks/companions/README.md).

[Why equality would be too strong](TRACE.md) · [How to change the experiment](FIVE-VISITS.md)
