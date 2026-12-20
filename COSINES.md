# Why the first idea was tempting

[Overview](README.md) · [A more general window test](WINDOW.md) · [A small simulation](checks/cosines.py)

Suppose we measured two components of relative velocity, along the apparent separation and across it, in the same units. Consider averaging the cosine of each component multiplied by one fixed number k. A high value of k gives a pattern that cycles rapidly as velocity changes. Compare the two directions at **exactly the same scale**.

Call the two predicted averages A and B before adding independent hidden motion. If that motion has no preferred direction, both averages acquire the same multiplier. This is the cosine addition formula. The added sine averages to zero by symmetry. Its mean cosine χ is the same in either direction. A probability of no motion, several independent companions or a continuous range of amplitudes are all possible. For an isotropic vector of length J in three dimensions, one component is uniform on [−J,J], hence χ = sin(kJ)/(kJ) with limit one at zero.

Use the following score on a measured pair. It has mean zero under the stated conditions.

```math
 Z=B\cos(kY_R)-A\cos(kY_T).
```

This avoids dividing by a noisy mean. It also makes a failure easy to see. If χ is zero, **both** directional means vanish. Perfect cancellation need not leave any useful information.

## Two ways to break the argument

If the orbital velocity is itself isotropic at each position, both components have identical distributions. A speed dilation then gives no directional difference. This happens for the uncut energy population in [the snapshot example](STEADY.md). An error distribution changing with separation can also make a pooled comparison wrong. Even when the argument is exact within each of two equally sized groups, its pooled residual can be

```math
 \tfrac14(\chi_1-\chi_2)(A_1B_2-A_2B_1).
```

Use the right predictions for each group. If the act of selecting the group already used the measured speed, those predictions may need to include that selection.

## What a speed cut does

The [simulation](checks/cosines.py) uses the geometry and fixed velocity units from the [equal-speed study](POWER.md), but a **different** perturbation. In each trial 20% is the probability of an extra motion. Before projection its amplitude is either 0.663 or 2.265 fixed units, about 0.312 or 1.067 km/s. Draw a random direction in space, and add independent Gaussian noise of 0.04 fixed units per component to every pair. Use k = 2.5, with A about 0.8211 and B about 0.3587 for Newtonian circular motion.

Here are rounded means in one illustration with 120,000 geometric pairs per row, sharing draws across the four rows. Retain speeds at most 2.5 times the projected circular speed. The cosine column for survivors deliberately ignores the effect of this cut. The last column uses the window rule, charging a loss for every rejected velocity.

| Outer law | Extra amplitude | Reported | Cosine score before cut | Survivors only | Window score after losses |
|---|---|---:|---:|---:|---:|
| Newtonian | Smaller | 120,000 | −0.0003 | −0.0003 | −0.0003 |
| Newtonian | Larger | 108,556 | −0.0006 | 0.0090 | −0.2165 |
| Faster | Smaller | 120,000 | 0.0985 | 0.0985 | 0.0230 |
| Faster | Larger | 108,435 | 0.0828 | 0.1026 | −0.2045 |

The uncut cosine standard errors are about 0.0013–0.0015. After selection, the companion and orbital motions are coupled by a condition on their **sum**. Simply dropping the rejected velocities shifts the Newtonian mean in this example. Paying for every loss protects the window test but even its faster population can have a negative mean. These are simulated scores, not probabilities of detection.
