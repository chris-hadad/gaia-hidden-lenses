# What perfect light can identify

[Two views](TWO-VIEWS.md) · [Physical orbits](RIVALS.md) · [Finite experiment](JOINT-LIGHT.md) · [Gaia guide](README.md)

Suppose an unseen companion moves a star. With ideal light curves from **two** moving observers we can sometimes identify the parallax without knowing the star’s orbit or the source brightness in either band. The condition is on the directions of the projected baseline. It can fail even when both observers move.

The result below is an identifiability statement about a mathematical model. See [prior work on satellite parallax, blending and orbits](REFERENCES.md#two-view-photometry). No priority claim.

## Model

Use one dark point lens and one star contributing magnified light. In units of the angular Einstein radius the separation in the sky plane at observer i is

```math
u_i(t) = vt+b(t)+q R_i(t),\qquad q=(\pi_L-\pi_S)/\theta_E \gt 0 .
```

The constant vector v is nonzero. The projected position of the **observer** in astronomical units is R, the negative of the parallax factor used in [the annual note](ANNUAL.md). The bounded function b includes the offset and source orbit. The time coordinate is a common known barycentric time. Any light-travel delays must be included consistently.

Suppose the R and b functions are real analytic for all real times and continuous functions of finitely many phases advancing at constant rates. Rates can differ between the competing models. Elliptic motion qualifies, including an analytic periodic correction with a strictly positive clock derivative. Both models must avoid exact point alignment on the entire line.

On some open interval at each observer we know the exact instantaneous recorded brightness

```math
B_i(t)+f_i(t)h(x_i(t)),\quad x_i=|u_i|^2,
```

```math
h(x)=\frac{x+2}{\sqrt{x(x+4)}}-1.
```

The intervals can differ. The baseline B may be a polynomial plus another bounded function of the same analytic phase class. The source scale f may be an unknown positive constant, or a member of that bounded analytic class bounded away from zero. They may differ by observer and between models. Their forms must extend along the real line. We exclude an arbitrary instrument response, another independently magnified source, finite source size, secular acceleration and an unknown clock.

## The light fixes the dimensionless distance

Assume primed quantities give the same records. Analyticity extends each equality from its interval to all times. We use this only to compare mathematical solutions.

A fact about the phases will help. There are arbitrarily large positive time shifts that bring all the phases back arbitrarily close to their starting values. Divide the finite torus into small boxes and compare sufficiently many integer times. Two are in one box. As the boxes shrink, their positive differences either grow along a subsequence or repeat an exact period. In the latter case take multiples of the period.

So a continuous function of those phases that tends to zero must vanish everywhere. The same holds for a polynomial in time whose coefficients are such functions. Divide by its highest power first, then descend. Include the phases of **both** explanations.

1. Both lens excesses vanish far from the peak. The difference of the two baselines tends to zero. It must vanish identically by the phase argument.
2. Suppress the observer index. Write y = x + 2. Expansion gives

```math
h(x)=2y^{-2}+6y^{-4}+O(y^{-6}).
```

Multiply the equality of the two excesses by the fourth power of time. The difference between the two leading coefficients must vanish identically by recurrence. Consequently

```math
\frac{f'}{f}=k^2,\qquad k=\frac{|v'|^2}{|v|^2}.
```

3. To isolate the first possible change of scale, invert the leading term. We have

```math
\sqrt{2/h(x)}=y+O(1/y).
```

Consequently $y'=ky+O(1/y)$. But $y'-ky$ is a polynomial in time with recurrent coefficients. It vanishes identically.

4. Substitute $y'=ky$ in the expansion and use the next term. Multiplying by the fourth power of y after cancelling the leading term gives $6=6/k^2$. Hence k is one. The source scale, speed and squared distance agree. A leading-order approximation alone would have left an unknown scale.

## Subtraction removes the source orbit

The identical squared lengths have identical coefficients of t, again by recurrence. Subtract the two observers’ equations to eliminate the common motion of the source.

```math
(qv-q'v')\cdot (R_2-R_1)=0 .
```

If their baseline spans the sky plane over time, then the two vectors multiplying it are equal. Their speeds are already known to agree. Positivity gives the same q and v.

In fact the common motion b agrees as well. The component along v agrees from the linear term. Subtracting the two squared-distance identities now gives

```math
(b-b')\cdot(R_2-R_1)=0.
```

On an open interval where the baseline and v are independent, both components agree. By analyticity they agree everywhere. The angular Einstein radius and the source and lens distances separately still require other information.

## A moving baseline on a line

Put $D=R_2-R_1$. For two explanations with the same first path, the difference of squared radii in the second view is

```math
x'_2-x_2=2(q'-q)\left[u_1\cdot D+\frac{q+q'}{2}|D|^2\right].
```

The difference vanishes if the midpoint of the two positions is perpendicular to D. Let the observers be ideal test points on projected circles with the same annual phase and depth.

```math
R_1=(\cos\phi,0.35\sin\phi),\qquad R_2=(-\cos\phi,0.35\sin\phi).
```

Choose common depth $\sqrt{1-0.35^2}\sin\phi$ in au. Reception at phase zero corresponds to day zero. With the same barycentric light-time correction on both circles, take

```math
u_1=(0.15\cos\phi,\ t/180+0.055\sin\phi).
```

For q = 0.10 or 0.05, the second observer sees first coordinates of opposite sign and equal magnitude $0.05|\cos\phi|$. The other coordinate is common and strictly increasing, vanishing only on day zero. No point alignment occurs. Both observers have the same light under the two explanations, and a common lens and radius give exactly the same first-view centroid.

The required projected source orbits have angular cosine and sine coefficients on the two axes of $\theta_E(0.15-q)$ and $\theta_E(0.055-0.35q)$ respectively. [The physical construction](RIVALS.md#the-source-clock) gives companion masses 1.024 and 1.398 solar for unit solar primaries. The observers’ ideal paths intersect at isolated phases. The equality holds on arcs away from those intersections too.

A third observer at the projected midpoint would break the tie wherever D is nonzero. Replace D by D/2 in the factored difference. A registered angular position at the second observer would also separate the models. The two image centres can be almost **0.24 milliarcseconds** apart.

## Why a direction change can be too small

Let the second projected minor amplitude become a, very close to 0.35, adjusting depth to keep a circular orbit. At zero phase the baseline is horizontal. Its vertical velocity changes because the observer’s projected speed in that direction at phase zero is

```math
\frac{an}{1+n\sqrt{1-a^2}/c},
```

where n is the annual angular frequency and c the speed of light in au per day. This increases strictly with a. So the new baseline spans the plane. The difference between the two predicted light curves still tends to zero on any finite set of visits as a approaches 0.35. With fixed nonsingular Gaussian noise, even the best guaranteed power can approach the false alarm rate.

The [finite calculation](JOINT-LIGHT.md) therefore works with the observations that would actually arrive in a model of two short campaigns. It never attempts to estimate an infinite-time tail from a short light curve.

[Back to the study](TWO-VIEWS.md) · [All Gaia editions](README.md)
