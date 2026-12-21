# Can six positions tell two lens masses apart?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Move a visit](masses.html) · [Run the calculation](checks/two_masses.py) · [Choose six dates](SEASONS.md)

**Even if both distances are known and the images are clean, the answer can be no.** In the example below, gravity bends the light in both models. A foreground star with 0.80 times the mass of the Sun produces **exactly the same six relative positions** as a star with half that mass. Each explanation allows the background star to orbit one unseen companion.

![The east and north coordinates of two predicted paths coincide at all six marked dates and separate in between.](masses.png)

The foreground follows the same motion in both explanations. The background star has a different possible companion and ordinary motion in each. This is an existence result in a point-lens model. We do not know how common such systems are. We do not claim that any observed star has either companion.

**Try the [interactive model](masses.html)** by downloading the file and opening it locally. Switch to “One common path” to remove both orbits and the change of baseline. Then allow different orbits again and move the third visit 60 days later. The two frozen predictions now differ by 0.0933 milliarcseconds (mas). Moving one visit breaks this particular equality. Another choice of orbits might fit the new dates.

## The measurement

Assume that both angular coordinates of the **brighter lensed image relative to the foreground star** can be measured. The foreground lies at the origin at each observation. Let $d$ point from it toward the unlensed source and let $`r=\|d\|>0`$. Write $\pi_L,\pi_S$ for foreground and background parallaxes in mas, $M$ for lens mass in solar units, and $a=8.144M(\pi_L-\pi_S)>0$ in mas squared. We use the usual [point-lens equation](REFERENCES.md#forecasts-and-orbital-calculations).

$$
 y=F_a(d)=d+f_a(d),\qquad
 f_a(d)=\frac{2a}{r(r+\sqrt{r^2+4a})}d.
$$

At a given $y$, the **inverse** is particularly simple,

```math
 d=y-\frac{a}{\|y\|^2}y.
```

It follows that for $0<\lambda\le1$,

$$
 F_{\lambda a}\big(d+(1-\lambda)f_a(d)\big)=F_a(d).
$$

Indeed the new unlensed separation is exactly the inverse for the smaller mass. The old image lies outside both Einstein radii, so it remains the brighter image. The calculation uses this exact inverse. The wide-separation approximation $a/r$ is unnecessary.

The complication is motion. A different unlensed point at each time is easy to invent. **Can a single physical orbit supply all the required changes?**

## A construction with one companion in each model

The six observations are half a year apart. Index them by $j=0,\ldots,5$ and set $t_j=(j-2.5)/2$ years. Take $\pi_L=35$, $\pi_S=5$, and $M=.8$. Then $a=195.456$. At time $t$ use the reference path

$$
 d(t)=\big(180t-30\cos(2\pi(t+1.25)),\ 160\big)\ \text{mas}.
$$

The cosine represents relative parallax for a circular annual orbit projected onto a line. The two unperturbed stars are drifting by 180 mas per year relative to one another. This is an ideal experiment with no restriction on solar visibility.

Let $U$ have period 1.5 years and $V$ period 3 years. Each is an arbitrary projection of a circle, a two-vector cosine coefficient plus a two-vector sine coefficient at that period. Use the following unlensed paths.

| Lens mass | Unlensed relative position |
|---|---|
| $M$ | $d(t)+U(t)$ |
| $\lambda M$ | $d(t)+b+vt+V(t)$ |

The unknowns $b$ and $v$ change the source's reference position and velocity. The inverse formula reduces equality at the six times to

$$
 b+vt_j+V(t_j)-U(t_j)=(1-\lambda) f_a(d(t_j)+U(t_j)).
 \tag{1}
$$

The source orbit also enters the argument of the deflection. Adding an orbital curve to a deflection calculated on the original track alone would miss that change.

### How to solve the six equations

For a moment, suppose the right sides are known vectors $z_j$.

1. Take $b$ equal to the mean of the $z_j$. Both harmonics and the times sum to zero.
2. Take $v=-\frac23\sum_j(-1)^j z_j$. The alternating sum eliminates the two harmonics and the constant. The alternating sum of the times is $-3/2$ years.
3. Subtract $b+vt_j$ from the six vectors. What remains has only the first and second Fourier harmonics of this six-point sample. At each of the two periods, multiply by the cosine and sine, sum and divide by three. The coefficients at 3 years give $V$, and those at 1.5 years give **minus** $U$.

Start with zero $U$, form the right sides of (1), update with those three steps and repeat. [Python calculation](checks/two_masses.py) · [Checks](checks/test_masses.py). The diagram instead solves the six-by-six system directly.

### Why the agreement is exact

Use the largest vector norm over the six times. If each $z_j$ has norm at most $B$, the slope has norm at most $4B$ per year. For harmonic $k=1,2$, the matrix of two Fourier coefficients of $z$ has operator norm at most $\sqrt2 B$. The unscaled cosine and sine columns are orthogonal and have length $\sqrt3$, and the six-row input matrix has Frobenius norm at most $\sqrt6 B$.

Subtracting the slope adds at most $2B/\sin(k\pi/6)$ to that bound. To see this, differentiate the finite geometric sum to get

$$
 \left|\sum_{j=0}^5 t_j e^{2\pi i k j/6}\right|
 =\frac{3}{2\sin(k\pi/6)}.
$$

The constant term does not contribute. Consequently the two recovered orbit radii are at most $(\sqrt2+4)B$ for $V$ and $(\sqrt2+4/\sqrt3)B$ for $U$. The latter is the norm bound for the linear update from six right sides to the next six values of $U$.

Keep $`\|U(t_j)\|\le3`$ mas. Every point on every segment connecting two such choices is at least 157 mas from the foreground. The deflection length is at most $a/157$ there. Its derivative has operator norm at most $a/157^2$, obtained by differentiating in the radial and transverse directions. For $\lambda$ between .5 and 1 this gives

```math
 B\le\frac{195.456}{2\cdot157},\qquad
 \|U_{\rm next}\|_{\max}\lt2.33\ \text{mas},\qquad
 \text{contraction factor}\le
 \left(\sqrt2+\frac4{\sqrt3}\right)\frac{195.456}{2\cdot157^2}\lt.015 .
```

The update stays inside the ball and is a contraction. Its fixed point solves (1) exactly. The small printed difference in the replay comes from numerical rounding. A separate construction is made for each mass ratio. This does not give a single set of six measured points compatible with every mass ratio at once.

### Are the orbits possible?

Any real two-by-two coefficient matrix describes a projected circular orbit. In a singular value decomposition, the two orthogonal matrices set the sky orientation, sense and phase. The larger singular value is the angular radius. The ratio of smaller to larger is the absolute cosine of inclination.

For a one-solar-mass source orbited by a dark companion of mass $q$ in solar units and period $T$ in years, the angular radius of the source's orbit about their common centre is

$$
 \rho=\pi_S q \left(\frac{T}{1+q}\right)^{2/3}.
$$

This uses Kepler's law in solar units. As $q$ goes from zero to one, the formula increases continuously from zero to $\pi_S(T/2)^{2/3}$. The two bounds above fit within this range. At the factor-of-two example the actual required orbits are considerably smaller.

| Lens mass | Source period | Angular radius | Companion mass in solar units |
|---|---:|---:|---:|
| 0.80 | 1.5 years | 0.151956 mas | 0.023556 |
| 0.40 | 3 years | 0.188141 mas | 0.018310 |

The change to the ordinary source path is about 0.36491 mas north and 0.30455 mas per year east. We treat each companion as contributing no measured light. We hold distance fixed within each orbit, use the tangent-plane approximation and neglect perspective, propagation delays within the binary, finite-source effects and additional gravitational perturbations. The foreground is a single point lens in both models. No mass–luminosity, radial-velocity or prior astrometric constraint is used.

## A strong test of motion can still leave the mass ambiguous

Take independent Gaussian errors of .20 mas in each relative coordinate. Remove two position terms, two velocities and one scalar parallax factor. Project the nominal deflection onto the remaining directions and normalize it. On the shared six positions this signed test has a mean displacement of .70685 mas, giving about **97.1% power against ordinary motion alone** at a one-sided 5% false alarm rate.

The two masses nevertheless give identical data distributions. No decision using those six relative positions alone can distinguish this pair more often than chance under equal prior odds. An interval with at least 95% coverage in both models must contain **both** masses with probability at least 90% under their common distribution. More precision at those same six times cannot change that conclusion.

## What generalizes to other dates?

For **any six distinct times**, any fixed reference path with positive separation at the visits and a positive source parallax, there are ambiguities for sufficiently close masses in this model. Take the two frequencies inside any allowed open frequency interval. The six scalar columns are

$$
 1,\quad t,\quad \cos(\omega t),\quad \sin(\omega t),
 \quad\cos(\nu t),\quad \sin(\nu t).
$$

Their determinant is analytic in the two frequencies and is not identically zero. Set $\nu=2\omega$ and let $\omega$ tend to zero. Subtract the constant and linear parts. The first cosine and sine give powers two and three after rescaling. Subtract four times the first adjusted cosine from the second and eight times the first adjusted sine from the second. These give powers four and five. The limiting Vandermonde matrix is nonsingular because the times are distinct. The determinant therefore cannot vanish throughout any open rectangle of frequencies.

Choose an invertible pair. The left side of (1) now has a bounded inverse on the six sampled vectors. At $\lambda=1$ all corrections can be zero. In a small ball avoiding alignment, the derivative of the right side tends uniformly to zero as $\lambda$ tends to one. The same contraction argument gives solutions with arbitrarily small orbital radii and line adjustments. Both orbits can be realized if arbitrarily small positive companion masses are permitted, with zero amplitude allowed as the single-star limit. A strict resolution margin survives sufficiently small changes.

This is an obstruction to a **uniform** mass guarantee. The two explanatory paths are allowed to vary, and how close the masses need to be can depend on the dates. It does not imply a factor-of-two ambiguity on every schedule. It gives no guarantee that a seventh visit resolves the problem.

## Where the construction fails

Keep the numerical reference path and relative parallax but change the source parallax to .01 mas and the lens parallax to 30.01 mas. Now cap each companion at one solar mass and allow periods from .25 to 12 years. The possible source orbits have angular radius at most **.03302 mas**. Keep the heavier model's unperturbed reference path fixed, as in (1).

Remove just the constant and linear terms from the six displacements $f_a(d_j)$ and take the Euclidean norm. Half of this is **.4369 mas**. For (1) to hold, this quantity could not exceed

```math
 \sqrt6\,\rho_{\max}\left(2+\frac{a}{2\cdot150^2}\right)\lt.17\ \text{mas}.
```

The two orbits contribute at most the first term by the triangle inequality. The change of deflection along the small source orbit contributes the derivative term. Thus **no such copy** exists for these inputs and the specified restrictions. Other periods, eccentricity, free distances, extra light or a different reference trajectory are separate possibilities.

## How else could an observer tell?

**Brightness.** Even when the positions agree, the brighter-image magnification at $y$ equals $`1/(1-a^2/\|y\|^4)`$. Stable, calibrated light could distinguish the models. In this example a change of just **6.31 parts per million** either way in each source's light about its own unknown baseline can also make the six brighter-image fluxes coincide. If $R$ is the largest divided by the smallest ratio of the two magnifications across the visits, the required fractional half-range is $(\sqrt R-1)/(\sqrt R+1)$. Each source can vary by a factor $(1+p)/(1-p)$ across visits, giving the squared factor for their ratio. This condition suffices by centring the ratio on its geometric mean. It assumes brightness can vary freely within the bound.

**A second viewpoint.** Two simultaneous, independently registered positions can cancel the unknown instantaneous source location. Write $B$ for the known projected observer displacement in astronomical units, signed so that the change in unlensed separation is $(\pi_L-\pi_S)B$. Define $`G(y)=y/\|y\|^2`$ and let $\Delta$ mean second minus first. The inverse equation gives

```math
 \Delta y=(\pi_L-\pi_S)B+a\,\Delta G,\qquad
 M=\frac{\det(B,\Delta y)}{8.144\det(\Delta y,\Delta G)}.
```

This ideal mass formula needs a nonsingular geometry and the brighter image identified in both frames at the same effective stellar time. Parallel image vectors or equal image radii make the denominator zero. A small observer separation can make it too small to measure. Independent information on the companion or the unlensed trajectory can be more valuable.

[Source motion in earlier work](REFERENCES.md#forecasts-and-orbital-calculations) · [Model limitations and calculation order](PROVENANCE.md) · [Reproduce](checks/README.md)
