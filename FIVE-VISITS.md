# Three positions, two radial velocities and a reference group

[Study guide](README.md) · [Original experiment](SURVEY.md) · [Why more information matters](OVERLAP.md) · [Check the calculations](checks/companions/README.md)

The first survey has a hard case with power below 74% at 800 eligible systems. Here is a way past it in a specified experiment. Let each of those 800 systems have an independent 80% chance of complete follow-up. With **160 complete systems to calibrate the velocities and 450 to test**, power is at least **83.55%** including the risk of too few measurements. False alarm stays below 0.972%. The calibration covers any *one constant* added to every line-of-sight reading.

Those numbers require the specified noise, orbits and selection. We have no verified list of eligible pairs, no evidence for that completion rate and no proof that real measurements can deliver these errors. The calculation prices three new relative positions and two spectroscopic epochs per system. Each relative reading requires both components. The spectra can be taken at two of the three position visits.

## What the instruments provide

The initial geometric selection finishes 2.75 years after its central date. Make three fresh measurements of relative position at years 3, 9 and 15, with independent Gaussian errors of 0.05 milliarcseconds per relative sky coordinate. At 150 pc this is 0.0075 AU. Use spectra at years 3 and 15 to give **relative** line velocities with independent Gaussian errors of 30 m/s each. Assume they track the same centers of light. This is especially uncertain for unresolved line blends.

From those readings compute the following.

* v is the two-coordinate relative velocity in km/s over 12 years. B is the middle position minus the average of the new endpoints, in AU.
* u is the mean of the two relative line velocities, after subtracting the estimated common offset. h is their signed difference, last minus first. The two noise contributions here are independent.
* Let w = (v, u). Form a three-dimensional estimate b of the bend by appending −12h/(8U) to B, with U = 4.74047. For the two sky components use the middle displacement itself.

On a circular inner orbit the instantaneous velocity is perpendicular to its acceleration. Projecting along the bend can remove much of the unwanted shift. **The finite measurements do not cancel it exactly.** Relative to the true line chord, the average instantaneous line velocity has gain θ cot θ for θ = 12π/P. The estimated third bend component has gain (θ/2) cot(θ/2) relative to the actual middle displacement. The [calculation](checks/companions/visits.py) uses positions and instantaneous line velocities at their respective dates. All the motion comes from the same wide and inner orbits.

## Count rule

Compute a bend strength by combining the measured sky bend and the line change in quadrature, in their own noise units.

```math
 S^2=\frac{|B|^2}{1.5(0.0075)^2}+\frac{h^2}{2(0.030)^2}.
```

Use the original measured separation R to normalize speed by V/√R. Take the absolute component along that original sky separation divided by |w| for an angle factor. Index it by 0 up to 0.5, by 1 up to √0.75 and by 2 above that. Read the probability of a hit from the 99 entries under `test.scores` in [the frozen choices](checks/companions/choices.json). The table starts at zero.

| Bend strength | Speed used | Start index | Final speed bin |
|---|---|---:|---:|
| At most 3.5 | Full length of w | 0 | 1.4 and up |
| Above 3.5 through 9 | Absolute component of w along b | 45 | 0.8 and up |
| Above 9 | Absolute component of w along b | 72 | 0.8 and up |

Use speed bins of 0.1 starting at zero. Add three times the speed bin and then the angle index to the start index. Even when using the projection, keep the original angle factor. Use an independent coin at the specified probability. The rule came from a linear program on synthetic training systems. A reader can test it directly without repeating the search for it.

## How much freedom the opponents have

Keep the shared mass, distance and wide-orbit law. Hidden systems can have different probabilities at 41 uniformly spaced nodes in log orbit size in each of eight eccentricity intervals. Bisect the original four [eccentricity intervals](SURVEY.md#how-we-let-the-population-change) and all the amplitude intervals, including the one between zero and 0.08 km/s. This gives 17 permitted amplitudes including zero. Interpolate the probabilities linearly in log orbit size. The period is uniform on 40–80 years independently of the selected amplitude. Orientation and phase are independent and isotropic or uniform as applicable.

Keep the aggregate 20% geometric cap. There is no extra cap in a single cell. The two populations from the [obstruction](OVERLAP.md) are included exactly by linear subdivision, repeated rows on both sides of each eccentricity split, and zero weights on new amplitudes. Even with their earlier tables revealed, the adversary can refit against this new measurement. A different dependence on orbital period or a new eccentricity distribution is outside the guarantee.

## A failed shortcut

If the relative velocities have the right zero point, 253 hits out of 800 *complete* systems suffice with no separate reference. Add 100 m/s to every line reading instead. Even on wide pairs with no inner orbits and ordinary gravity, the unchanged test can give **over 88% false alarms**. This is a deliberately imposed offset, not an estimate of any real bias. A constant cancels in h but survives in u.

Keep the first 160 complete systems as a reference. Average their uncorrected u values. Subtract this one estimate from all later u values, use **the next 450 complete systems only**, and require **152 hits**. Make no positive decision on shortage. The reference readings never enter the 450. The guarantee can fail if completion depends on a velocity, or if different systems have different zero points.

**What if the zero points differ?** We tried the repaired rule on 2,048 artificial surveys under ordinary gravity with no companions. One common shift of 100 m/s gave exactly the same decisions as zero shift. But with a separate Gaussian shift for each pair, fixed over its two dates with standard deviation 100 m/s, the rule gave **787 false alarms**. This puts the false-alarm probability above 34% with the stated simulation allowance. [Counterexample](checks/companions/robustness.py) · [Counts](checks/companions/offsets.json). We do not know the relevant distribution of real offsets.

## Protecting the test against every allowed mixture

At a fixed residual offset price a null hit or a faster miss. With G indicating geometric membership and H indicating a hidden orbit, average

```math
 G[\mathrm{cost}-\lambda(H-0.20)]
```

on proposals in the true projected annulus enlarged by 1.38 AU on each side. The [two multipliers](checks/companions/choices.json) in `test.dual` were set before validation. The expression has mean at least the desired unnormalized cost on every admissible population. At each of 328 nodes compute its average contribution for each of the 17 choices. Add the largest values, one per node.

Here is why this handles refitting. A population maximizing the *true* adjusted cost over all the simplices is fixed independently of the validation sample. The empirical maximum is at least the sample value of that one population. Apply Hoeffding to **that one fixed maximizer**, with width 1 + λ. The number of policies does not enter the probability bound. This reasoning would not validate the performance of an empirically selected winner on the same draws. It bounds a supremum from above.

Use 4,194,304 independent proposals, with an error allowance 0.00002 per force and offset. Divide the numerical limits by the geometric lower bound 0.9947 times the log-width ratio of the original to the enlarged window. Reflection of all the line components makes the sign of a common error immaterial. Check offsets from 0 to 80 m/s by 2.5 m/s. For errors between two values use the larger adverse bound plus Δ²/(16s²), where Δ is the spacing and s = 0.030/√2 km/s. The [Gaussian interpolation argument](INDEPENDENT.md#protect-the-gaps-between-simulated-amplitudes) applies because the error of u is independent of the change h. Charge one beyond the last point.

## What the reference costs

Reflection in the sky plane centers the physical line velocity at zero, even after selection. That symmetry depends on how the pair is ordered. Its true two-reading mean before adding the constant has absolute value below M = 1.04 km/s. We bound its second moment by the following quantity for each force. In this formula c = log(1.5).

```math
 v_d=\frac{1}{0.9947}\left[
 \left(dV\sqrt{\frac{\pi(3-0.81)(1/7998.62-1/12001.38)}{32c}}
 +0.000072\sqrt{1.002}\right)^2+
 \frac{0.2(1.001)+0.001419}{12}\right].
```

The viewing average for the squared line component, normalized by the true projected length, is π(3 − 2e²)/32. Integrate over the enlarged annulus and allow 0.000072 km/s for the outer velocity change by year 15. The inner line velocity averaged over the epochs has three-dimensional amplitude at most 0.5 km/s. Use one third of its square by isotropy, with the maximum hidden mass on the enlarged annulus. The cross term vanishes before the measured cut. Dropping the cut then bounds the nonnegative full square above.

The moment bounds are 0.03664 and 0.04300 in squared km/s, rounded up. For a single reference system after subtracting the true constant, symmetry, the even-power expansion and the independent Gaussian noise give this upper bound on the log moment-generating function.

```math
 K(t)=\log\left[1+\frac{v_d}{M^2}(\cosh(Mt)-1)\right]+s^2t^2/2.
```

At every offset x the two-sided tail for m reference systems is bounded by 2 exp(m [K(t) − tx]) at any positive t, capped at one. For each residual-error interval convert the adverse hit and miss probabilities to binomial tails for the decision sample. Moving out from zero, take cumulative maxima. Charge the first value plus every nonnegative jump times the corresponding reference tail. This accounts for the dependence induced by applying one random correction to the entire group.

The [check](checks/companions/anchor.py) gives false alarm below 0.009715 and conditional power above 0.83896. There is a 0.99591 or greater probability of reaching 610 complete systems in 800. Counting shortage as failure gives the advertised 0.8355 lower bound. The assumed availability is an input. It is not a claim about an actual survey.

[Study guide](README.md) · [Check the arithmetic or rerun the simulations](checks/companions/README.md)
