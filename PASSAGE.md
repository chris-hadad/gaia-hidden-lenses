# Can a known foreground star settle the direction of lensing?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Move the observation](passage.html) · [Check the arithmetic](checks/passage.py)

Imagine two stars moving apart. Gravity makes the brighter image of the background star appear farther from the foreground star. Foreground light in its image pulls the measured position the other way. Surely those opposite signs should tell us which happened.

There is a catch. **We have to estimate how the two stars would have moved without lensing.** Even with a perfect measurement of the foreground, another straight path for the background can imitate the curve. A little unwanted light can do the rest. We can calculate the smallest amount that would suffice.

![Measured separation relative to the initial straight path, and the smallest remaining gap at different allowances for foreground light.](passage.png)

## An example in three observations

Consider a lens of half a solar mass with a relative parallax of 100 milliarcseconds (mas). Look along the line separating the stars at three equally spaced times, with the same viewing geometry each time. Suppose the unlensed separations would be 500, 1,000 and 1,500 mas. The predicted shifts of the brighter image are **0.8131, 0.4070 and 0.2714 mas**.

Allow the foreground star to supply at most a fraction $p$ of the measured light in the background image. That changes a true separation $s$ into a measurement between $(1-p)s$ and $s$. Allow this uncertainty in **both** explanations. The unknown response can differ between explanations. The example uses positions alone.

| Rule for foreground contamination | Smallest cap for an exact copy at these three times | Smallest cap for the whole interval |
|---|---:|---:|
| May vary independently | 67.57 ppm | 90.00 ppm |
| Must stay level or decrease as the stars move apart | 135.14 ppm | 180.00 ppm |

The units are parts per million of the light **in the measured background image**. Values are rounded. At 100 ppm, for instance, only one part in ten thousand comes from the other star. This says nothing about how often such leakage occurs. For a foreground star a hundred times brighter, a relative throughput of about one part per million could already supply that much light.

**What would help?** Constrain the light response with an independent measurement. Resolve the two stars with a differently calibrated instrument. Or measure the unlensed motion precisely enough to restrict the family of possible lines. Even then, a physical shift can disappear from the recorded position. If gravity increases the true separation by a factor $1+b$, a foreground fraction of $b/(1+b)$ in that image cancels it exactly.

## Exactly how the copy works

Here is the full calculation. It concerns a straight radial passage on one side of closest approach. Let the **unlensed** separation $x$ increase linearly from $A$ to $B$, with $0<A<B$. Assume a fixed direction and an observer for whom relative annual motion is absent, independently removed or the same at the visits. These restrictions make every competing unlensed path a positive increasing straight line in $x$. A constant angular velocity on a general two-dimensional trajectory would not do this.

For a point lens write $a=\theta_E^2$ in mas squared. The [brighter image](https://arxiv.org/html/2112.12152v1#S2) is at

$$
S(x)=\frac{x+\sqrt{x^2+4a}}{2},\qquad x=S-\frac{a}{S}.
$$

Take $a=8.144\times0.5\times100=407.2$ in the example. The curve is increasing and strictly convex. Write $C$ for the line through its endpoints, $P=S(A)$, $Q=S(B)$ and $w=(x-A)/(B-A)$, so $C=(1-w)P+wQ$.

Let $T$ be a competing straight path. The two measured separations are $g S$ and $v T$, where $u=1-p\le g,v\le1$. The letters $g$ and $v$ denote the fractions of light retained from the intended image. The ordered rule requires each to be nondecreasing along its own path. The instrument measures the foreground position independently in this example. There is no change of mass or physical law implied by the straight-line comparison. It asks whether the measured positions require a deflection term.

### Without an ordering rule

An exact copy requires $uS\le T\le S/u$ at every observation. The endpoint inequalities force $T\ge uC$ between them. Thus $u^2 C\le S$ is necessary. It is sufficient too. Take $T=uC$ and reduce the larger of $S,T$ to the smaller by adjusting its retention factor. This adjustment stays within the cap.

### With the ordering rule

For any interior observation, a straight path obeys

$$
(1-w)v(A)T(A)-v(x)T(x)+u w v(B)T(B)\le0.
$$

Indeed, both $v(A)$ and $u v(B)$ are at most $v(x)$. For the deflected path the same expression with $g,S$ in place of $v,T$ is at least $u C(x)-S(x)$. To see this, use $g(A)\ge u$, $g(B)\ge g(x)$ and $u w Q<S(x)$. The last inequality follows because $S(x)/x$ decreases and $x>wB$. An exact copy therefore requires $u C\le S$.

The condition suffices. Write $M=\max C/S$ on the interval or on just the observed points, including both endpoints. At the threshold $u=1/M$ take $T=C$. Up to the point of largest ratio use $v=u$ and $g=uC/S$. From that point on use $g=1$ and $v=S/C$. These are ordered because the ratio first rises and then falls. For a discrete sample, switch at a maximizing observed point. Between observations an ordered interpolation is possible.

### Which middle observation is most informative about contamination?

The chord has slope $m=1/(1+a/(PQ))$. Substituting $x=S-a/S$ gives

$$
 \frac{C}{S}=1+ma\left(\frac1P-\frac1S\right)\left(\frac1S-\frac1Q\right).
$$

This quadratic in $1/S$ proves the single maximum used above. It is attained when **the image separation is the harmonic mean of its endpoint values**. On a continuous interval,

$$
 M=1+\frac{ma}{4}\left(\frac1P-\frac1Q\right)^2.
$$

The exact caps are $1-1/\sqrt M$ without ordering and $1-1/M$ with ordering. For three fixed visits, use the ratio at the middle visit for $M$. This gives the first column of the table. In our example the most revealing intermediate visit for the exact ambiguity occurs at **750.41 mas**, about one quarter of the way through the interval. Observing continuously cannot raise the threshold any further.

## How much can noisy observations tell us?

Before the two explanations become identical there is a more practical question. With a given amount of observing time, which measurements make them easiest to distinguish?

Assume independent Gaussian errors in the measured relative position, with precision proportional to observing time. One unit gives standard deviation $\sigma$. Distribute $N$ units in any proportions among chosen times. The following result applies to a fixed design and a known deflected curve, with the competing line fitted. The separated-window and noise assumptions are part of the experiment. A scan schedule learned from the observed deviations is outside it.

For each $x$, evaluate the appropriate expression. The greatest positive value over the interval is $\delta$, or zero if none is positive.

| Leakage rule | Gap per square root of precision, in mas | Signed weights before normalization |
|---|---|---|
| Free | $(u^2 C-S)/(1+u)$ | $(1-w,-1/u,w)$ |
| Ordered | $(u C-S)/(2-(1-u)w)$ | $(1-w,-1,u w)$ |

Use the maximizing intermediate time together with the endpoints. Divide the signed weights by the sum of their absolute values. Allocate observing time in proportion to their **absolute** values. For example, clean data favour the geometric mean $\sqrt{PQ}$ in image coordinates, where $S'=m$. That puts the middle visit at an unlensed separation of **866.34 mas**.

For the half-solar-mass example, the optimal worst-case distance between the explanations is exactly $`\sqrt{N}\,\delta/\sigma`$. The result extends to other endpoints whenever the comparison line constructed below stays positive and increasing. At 0, 50, 100 and 150 ppm under the ordered rule, $\delta$ is 0.07244, 0.05124, 0.03093 and 0.01139 mas, respectively.

### Why the three measurements suffice

In the free case apply the first weight vector to the measured positions. Its mean on a straight path is at most zero since the middle retention is at least $u$ and the other two are at most one. The smallest signal mean is $u C-S/u$. In the ordered case use the inequality proved above. Normalizing gives the two table entries. Allocating precision as stated makes the standard deviation of the normalized contrast $\sigma/\sqrt N$.

For the matching upper bound, we can construct a *single pair* whose measured positions are everywhere within $\delta$. No fixed measurement schedule can then separate those means by more than $`\sqrt{N}\,\delta/\sigma`$ in Gaussian distance.

* With free leakage put $T=u C-\delta$. At every point $u S-T\le\delta$ and $u T-S\le\delta$. Reduce whichever path is higher until the measured positions match or its retained fraction reaches $u$.
* With ordered leakage take the line through $P-\delta/u$ and $Q-\delta$. At every point $uT-S\le\delta$ by the definition of $\delta$. Up to a maximizing interior point use $v=u$ and $g=\min(1,(uT+\delta)/S)$. From there on use $g=1$ and $v=\max(u,(S-\delta)/T)$. The two pieces meet because $uT-S=\delta$ at the maximizer. Each gives a discrepancy of at most $\delta$. To see the ordering, the derivative of $(uT+\delta)/S$ has numerator $uT'S-(uT+\delta)S'$, decreasing by strict convexity. The ratio starts at $u$ and reaches at least one by the switch. Its clipped version cannot decrease before that point. The derivative of $(S-\delta)/T$ has increasing numerator $S'T-(S-\delta)T'$. The ratio starts at or below $u$ at the switch and ends at one. Its clipped version cannot decrease afterward.

These formulas apply below the corresponding exact-copy threshold. Above it, use the copy at the threshold. The closest pair bounds every test of the stated false alarm probability by the Gaussian likelihood-ratio bound for those two means. The contrast attains it. If $\alpha$ is the one-sided false alarm probability, optimal worst-case power is $`\Phi(\sqrt N\,\delta/\sigma-\Phi^{-1}(1-\alpha))`$ with randomization allowed. The [program](checks/passage.py) verifies the two mixtures, ordering, contacts and zero-contrast line.

## What the calculation leaves open

The example assumes one-dimensional radial motion, a measured foreground, a point lens and an aperture responding like a linear light average. A curved path, a change of scan direction, an accelerating companion, a second lensed image entering the foreground window or calibration errors common to several visits change the calculation. Resolved images and the combined centre of light have different deflections. Nothing here establishes the level or shape of leakage in Gaia data, or a new lens detection.

[Explore the two paths](passage.html) · [Reproduction](checks/README.md) · [Prior work and credits](REFERENCES.md)
