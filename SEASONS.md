# What does a wrong observing season cost?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Two possible masses](MASSES.md) · [Old forecast table](DR2.md) · [Reproduce the models](checks/README.md)

When a foreground star passes close to a background star, Earth's orbit can bring the pair close together more than once. The two smallest separations may be nearly tied. A tiny change in the predicted path can move the **date** of closest approach by many months.

[Klüter et al., §IV.1.3](https://arxiv.org/html/2112.12152v1#S4.SS1) already identified this effect in successive Gaia forecasts. They noted that the old date might still have a measurable signal. We asked a different question. After allowing for ordinary stellar motion, how much evidence would six visits on the old schedule retain?

## Two ways for the date to move

These are **synthetic examples** chosen to show the contrast. An ideal instrument can measure both coordinates of the brighter image relative to the foreground star, with independent Gaussian errors of 0.20 milliarcseconds (mas) per coordinate. It cannot use a visit when the unlensed separation falls to 150 mas or less. A real instrument has a more complicated response.

* **A near-tie.** The closest date moves 305.05 days. All six visits remain usable. The probability of detecting the modelled shift changes from 80.9337% to 80.9336%.
* **A change of availability.** The closest date moves 303.16 days. Two of the six visits fall below the resolution limit. The probability falls from 85.8% to 56.6%. A different schedule designed to tolerate motion errors keeps five visits and retains 82.3% power.

![Synthetic forecast with two nearly equal minima. The revised separation puts two observations below 150 mas. A more cautious schedule retains five measurements and much of its original power.](seasons.png)

For either example use $a=8.144(0.11)(90)$ in the [brighter-image formula](MASSES.md#the-measurement). In years $t$ the unlensed separation vector in mas is

$$
 d(t)=(180t+b-90\sin(2\pi t),\ c+40\cos(2\pi t)).
$$

The first example changes $(b,c)$ from $(.001,200)$ to $(-.001,200)$. The second changes it from $(1,190)$ to $(-1,170)$. Keep a Sun angle of at least 60°, with cosine $\sqrt{1-(40/90)^2}\cos(2\pi t)$. Use weekly offsets from −910 to +910 days around the **earlier** predicted closest date. These fixed examples and appointments are in the [independent reader](checks/seasons.py).

## How a large shift can carry little evidence

Six positions give twelve numbers. Allow both components of position and velocity to be unknown, together with one parallax coefficient multiplying the known annual motion. Let $X$ be that matrix of five columns. Write $P$ for the orthogonal projection removing their span.

Stack the lensing displacements on the available dates into a vector $s$. Adding any ordinary motion to $s$ leaves the residual $Ps$ unchanged. The squared length $`\|Ps\|^2`$ divided by the noise variance is the information here for the amplitude of a fixed signal. A long apparent displacement parallel to an ordinary motion can have zero information.

Let $s$ be the original prediction and $z$ the revised one. Use only the original direction, after removing ordinary motion on the dates that survive. Its expected score in mas is

```math
 A=\frac{(Ps)^Tz}{\|Ps\|}.
```

If we knew the revised direction, we could get $`B=\|Pz\|`$ on those same dates. The difference $B-A$ is the cost of misdirection. A change of dates can recover something different. The detection probability at a one-sided 5% false alarm rate is $\Phi(A/.20-\Phi^{-1}(.95))$, with $\Phi$ the standard normal distribution function. Use the size-only reference 5% for a zero direction. All power comparisons here are separate model experiments. We made no tests on observed positions.

On a common mask, $`|A-\|Ps\||\le\|P(z-s)\|`$. With a small change to the predicted curve, even a completely different closest date may have little effect. A change in whether the images can be separated removes this protection.

## The most costly cancellation

**In any set of six distinct visits with nonzero fitted information, at least one visit costs a quarter or more of that information if lost.** It need not be the observation at closest approach. In the near-tie example the earliest visit, 840 days before the old peak, costs 68.4%. Losing the visit 14 days before the peak costs 23.3%.

Here is a proof for $n>2$ dates with equal precision. Write $q=Ps$ and let $q_i$ denote its two entries for visit $i$. Project the dates onto the scalar intercept and time columns, with projection matrix $H$. Its diagonal entries are

$$
 h_i=1/n+(t_i-\bar t)^2/\sum_j(t_j-\bar t)^2 .
$$

Allow a free two-coordinate offset on visit $i$. This is equivalent to removing it. Even if the parallax stays fixed at its full-fit value, readjusting position and velocity reduces squared residual length by $`\|q_i\|^2/(1-h_i)`$. Indeed the residual of a unit offset after removing the line is column $i$ of $I-H$. Its squared length is $1-h_i$, and its inner products with the two residual coordinates are the entries of $q_i$. Minimize over both offsets. Refitting parallax can only increase the loss.

The denominators sum to $n-2$. Thus at least one loss is at least $`\|q\|^2/(n-2)`$. The [example in the reader](checks/seasons.py) shows sharpness for general two-coordinate signals, using a displacement entirely in the north direction and a parallax factor entirely east. The original squared length is four. Whichever visit is dropped, three remain in **squared length**. This is not a claim of sharpness for point lenses alone.

## How close can any schedule get?

Now allow the same total observing precision to be divided arbitrarily among the available dates. One precision unit gives standard deviation $\sigma$ in each coordinate, and $u$ units give $\sigma/\sqrt{u}$. Suppose the displacement $z(t)$ is known. For an ordinary path change $X(t)b$ put

```math
 \delta=\min_b\max_t\|z(t)-X(t)b\|.
```

On a finite grid the very best distance in standard errors for six precision units is **$`\sqrt6\,\delta/\sigma`$**. This is a two-coordinate application of [classical optimal discrimination design](REFERENCES.md#design-and-testing).

* Any one choice of $b$ gives a competing path on the whole grid. Its worst discrepancy times $\sqrt6/\sigma$ is an upper bound.
* At the minimum, zero lies in the convex hull of the gradients of the largest squared discrepancies. Otherwise a direction decreasing them all would reduce the maximum. A minimizer exists by restricting to the space of fitted vectors on the grid. This is a closed finite-dimensional space.
* There are five adjustable coefficients. By eliminating affine dependencies, at most six gradients suffice in that convex combination. Allocate the six units in those proportions. The weighted least-squares gradient now vanishes at this same $b$. The weighted residual sum is $6\delta^2$, since only maximizing dates received weight. The residual direction attains the Gaussian testing bound.

For the revised second example, one such allocation gives 0.6355147 mas before dividing by $\sigma$, or **93.73% power**. The reader checks a [set of four numerical witnesses](data/schedules.json) by testing a competing path at **every** legal date and a feasible design on at most six of them. It does not need the optimizer. The upper and lower distances agree to better than $10^{-7}$ mas. This price grants the revised geometry in advance. It cannot be credited to the observer who knew only the old path.

### Can feedback do better?

The upper bound still holds if later dates and precision depend on measurements already received. Assume independent Gaussian errors, a fixed available grid, a finite sequence of measurements and six precision units on **every** history. The schedule itself must follow the same rule under both explanations. No extra observations or information from whether a measurement is delivered.

Fix the true path and one particular competing ordinary path. At step $i$, whiten the conditional errors using the chosen precision. Let $v_i$ be the resulting vector difference between the two means, known given previous readings. If $`\sum\|v_i\|^2\le D^2`$ on every history, add one extra independent Gaussian coordinate whose standardized mean difference is the square root of the remaining allowance. This can only help a test. With the extra coordinate the sum equals $D^2$ exactly.

The log likelihood ratio now has the form $\sum v_i^T\epsilon_i\pm D^2/2$, where the $\epsilon_i$ are standard normal innovations under the respective explanations. Its random term has distribution $N(0,D^2)$. To see this, multiply each conditional characteristic function by $`\exp(u^2\|v_i\|^2/2)`$ at argument $u$. Each adjusted factor has conditional expectation one, and the total adjustment is deterministic. The usual Gaussian likelihood ratio bound follows. A variable stopping time with a fixed maximum can be padded by zero steps.

Take $`D=\sqrt6\,\delta/\sigma`$ and the best uniform competing path. This gives the same ceiling even with feedback. Related arguments appear in [adaptive Gaussian composition](REFERENCES.md#design-and-testing). This result depends on a **known** displacement template and an ordinary linear rival. Unknown companions can change [what the same positions mean](MASSES.md).

## A retrospective check on real forecasts

The following numbers compare **predictions**, not measurements of a real deflection. The earlier and later inputs overlap. Both lists select promising passages. We already knew summaries of the later list. This comparison cannot establish typical performance for a new telescope or a new sample.

1. We started with all 3,914 [DR2 forecasts](DR2.md) and the 4,842 [EDR3 forecasts](FORECASTS.md). We required both endpoints to agree under forward and backward propagation and a brightness check, allowing changes of identifier. We excluded ambiguous links and groups overlapping earlier investigations. Set the old Earth peak in J2021.5–J2065.5 so the whole five-year experiment starts after the first table's release. Among 3,462 forecasts in range, 1,939 were held for those earlier investigations, 249 were ambiguous and 276 lacked a suitable pair. **998** remained. They include repeated stars.
2. We fixed dates from the old predictions alone before scoring the revision. We used the same weekly calendar and precision as above, with Earth's position from DE440s, in the tangent plane of the old foreground star. We used the floor of zero on negative parallaxes, zero for missing DR2 motion and parallax, and the [displacement rule](FORECASTS.md) for the later missing parallaxes.
3. The nominal rule seeks the largest fitted norm on the old prediction. The motion hedge seeks the largest minimum signed score including eight velocity offsets in equally spaced directions. Use 1 mas per year with a reported motion and 10 without. The loss rule instead seeks the largest minimum fitted norm under deletion of any one appointment. These are multiple-start date-exchange searches. The first row below uses an explicit reference schedule, taking the nearest unused legal dates to offsets 0, −14, 14, −910, 910 and 365.25 days.
4. Keep the old direction, refitting ordinary motion on the remaining dates for each possible loss. A lost visit receives no replacement. Compare the mean power at the same size across these 998 forecasts, with each slot weighted equally. Mean power here is an average of separate experiments with six visits **per pair**.

| Six-visit rule | Mean under revision | Lose the worst one | Lose one at random |
|---|---:|---:|---:|
| Peak and reference dates | 22.05% | 10.07% | 17.48% |
| Nominal information | 27.13% | 10.28% | 21.51% |
| Motion hedge | 28.07% | 11.48% | 22.48% |
| Protect against one loss | 26.92% | 19.97% | 23.19% |

The motion hedge gained **0.94 percentage points** against a target of ten. For the nominal rule, knowing the revised direction on the same dates raised 27.13% to 27.99%. Granting the revision in advance and rebooking gave at least 33.38%. Even optimally dividing precision on the weekly grid gave only 34.15% on average.

**The baseline matters for false alarms.** These powers assume an ordinary path that lies in the five fitted columns. After internal review we also passed complete spherical stellar paths through the same test. The average changed very little, but on individual nominal schedules the intended 5% false alarm probability ranged from 3.71% to 9.01%. Subtracting the departure from the linear model predicted by the earlier spherical path reduced that range to 4.98%–5.02%, rounded outward. This is a check inside a simulator. It does not calibrate the test on the sky.

**The size of the date change is a poor explanation on its own.** Of 87 reported shifts of half a year to a year, 41 met our stricter test for an exchange of two similar minima. In each path we required a second minimum near the other path's winner and within 10% of its own minimum separation. Among 25 cases in which rebooking with the revised direction demonstrably gained ten points or more, 24 were outside those 41. Unavailable close visits and missing motion can matter more than the exchange itself.

### What about mass?

The [two-mass construction](MASSES.md) came after this comparison. Among the 998 nominal schedules, 766 retained all six visits in the revised model. Of those, 547 had a positive reported source parallax. We tried a specific ambiguity on each of these six-date designs. Fix both parallaxes and the heavier model’s reference path, allow a new line in the lighter model, and allow one dark companion per possible source. The source has one solar mass, the companion at most one. Each projected circular orbit has a period between a quarter-year and twelve years. Require both models to clear the same separation limit at all visits.

We constructed identical positions at half the lens mass in **533 of the 547**. The other 14 failed this particular equality test even when the orbital periods were allowed to vary continuously over that range. The [technical note](ORBIT-TEST.md) explains how we checked both directions. These counts describe what the models admit on those calendars. **They do not count actual binary stars, observed equalities or incorrect masses.**

These are conditional summaries from a development study. The individual alignments, dates and overlap exclusions are not distributed. **The public replay reproduces the mathematical examples and catalogue checks. It does not reconstruct the selected 998 pairs or their 547-case subset.** An independent test could repeat the earlier-only scheduling exercise with a new sample and a measured resolution law. Information on the missing groups could change a conclusion about the larger catalogue.

[Proof and numerical checks](checks/README.md) · [Research history](PROVENANCE.md) · [Sources](REFERENCES.md)
