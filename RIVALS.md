# When both lenses fit

[Two views](TWO-VIEWS.md) · [Perfect light](TWO-CURVES.md) · [Check the pairs](checks/two_views/README.md) · [Gaia guide](README.md)

We set out to falsify a tempting conclusion. If a lensed star moves around a companion, seeing the same event from elsewhere should distinguish its motion from our own. Exactly simultaneous observers do have a different view. But a short arc of brightness can be compatible with very different physical explanations.

## How to read a distance

Let d be the distance between two complete predicted records after accounting for noise and correlations. A unit is one standard deviation along the best direction separating them. If both laws have the same Gaussian covariance C, their mean difference is Δ, and we allow false alarms with probability α, then

```math
d^2=\Delta^T C^{-1}\Delta,\qquad
P_{\rm best}=\Phi\bigl(d-\Phi^{-1}(1-\alpha)\bigr).
```

The log likelihood ratio is a linear score. Standardized to have mean zero and variance one under the lighter lens, it has mean d and variance one under the heavier lens. Thresholding this score gives the most powerful test for the two named laws. This proves a ceiling for any test required to work against **all** rivals that include this pair. It assumes the noise model. A large d provides no guarantee against different rivals.

The [example file](checks/two_views/examples.json) and [replay](checks/two_views/viewcheck.py) give the systems and calculations. Each has a dark point lens with parallax .285 milliarcseconds and angular Einstein radius 1.6 milliarcseconds. Nine pairs use q = .10 and .05, giving source parallaxes .125 and .205 milliarcseconds. The two [individual satellite opponents](JOINT-LIGHT.md#what-an-individual-satellite-cannot-promise) use nearby values within intervals and have slightly different sources and masses. The mass in solar units is the angular radius in milliarcseconds divided by the product of 8.144 and q. Each source is a point emitter. Its brightness is specified by band. A stellar population, extinction or independent spectrum could further restrict those choices.

## A bright event with matching velocities

In the **High peak** example, one source orbits an unseen .813-solar-mass companion. So does the other. The orbits have the same period, shape, scale and depth. They differ by a 45° rotation on the sky. From Earth the two stars trace precisely the same apparent path in the ideal model.

To see how that can happen, let the two source parallaxes be p₀ and p₁. Let J give the observer’s projected cosine and sine coefficients in au. Apart from an affine offset, the source appears at its parallax times the difference between the projected reflex orbit and the observer position. Choose any sky rotation H. Set the physical reflex coefficients in au to

```math
U_0=(p_1-p_0)(p_1H-p_0 I)^{-1}J,\qquad U_1=HU_0 .
```

The matrix is invertible because the two parallaxes differ and a rotation preserves length. Then $p_1(U_1-J)=p_0(U_0-J)$. Give the lens the same path in both models. Their normalized Earth separations, both images and their total light will agree. The two orbits can have identical radial velocities **for all time**, since rotating the physical axes around the line of sight preserves the depth and the emission delay.

The primary orbits with a semimajor axis of .54673 au. The closest physical separation of the two stars is 1.219 au, with projected separation at least .106 au. The orbital radial velocities run from about −16.22 to +16.23 km/s. We assume a dark companion in each model. The example gives no estimate of how often such systems occur.

| Measurement | Contribution to d, in noise units |
|---|---:|
| Ground light | 0 |
| Light at the near-Earth scanner | .03182 |
| One-dimensional sky positions | .00965 |
| K2-like light, peak source magnifications 79.845 and 78.739 | .02719 |
| Spitzer-like light on the later wing | .00618 |
| Combined by summing squares | **.04340** |

In the K2 band the two fitted source scales are .50000 and .50698 reference units. In the Spitzer band they are .50973 and .50000. The [response model](checks/two_views/README.md#the-instruments) refits levels, slopes and pointing. Even including all 2,938 K2 visits and 28 Spitzer visits, the best possible power is below **1.122%** at a 1% false alarm rate. Identical radial velocities do not add information. In a separate pair with a single source on one side and a .515-solar-mass companion on the other, the ceiling is **1.181%**. A velocity measurement could help with that pair.

## What would separate the pair?

For the matching velocities, an unblended, registered centroid from the K2 viewpoint differs by .06051 milliarcseconds at peak and .09802 at the most favorable retained visit. The [calculator](two-views.html) uses only light from that position.

Suppose we can add one reading with known projected difference L and independent error SD σ. Its contribution to squared distance is $(L/\sigma)^2$. At 1% divided by 3,000, 80% power needs distance 5.34568. For the two fixed models this requires approximately

* **11.32 microarcseconds** or better in a known direction at peak, or 18.34 at the best visit, with perfect registration.
* **14.97 microarcseconds** or better for a separate measurement of source parallax, since the two predictions differ by 80 microarcseconds.

These are separate experiments, each added to the original comparison. An ordinary distance estimate from the same unresolved motion could share precisely the ambiguity we are testing. Known source colours can also help. Inspect **Fix both exactly** for the much easier comparison with one unit of source light and a known common background.

## Catching the peaks

The 171-day **Both peaks** example has an unseen companion of .56549 solar masses in each model, again with matched orbital velocities. The four predicted peak source magnifications in the two satellite windows all exceed five. They lie on days 3 to 7.04 of the common artificial clock. Each maximum retained source magnification exceeds 99.96% of its continuous maximum. Background light dilutes the change in total detector flux.

We checked the fraction by finding the smallest radius on a .01-day grid from day −600 to +600. Subtract a half step times an upper bound on the relative speed and a numerical guard. For affine Einstein time T, Earth radius one au, Earth angular frequency n, annual coefficient matrix M and light speed c in au per day, a speed bound is

```math
1/T+n(\|M\|+2q)/(1-n/c).
```

Both satellite speeds are below Earth’s here. Outside the interval the affine term minus the maximum annual and observer contributions gives a larger lower bound on radius. Monotonicity of magnification gives the upper bound on the true peak. Integrations at the retained times have either a rising or declining wing that changes by only about 1% in the hardest comparison. No baseline was supplied.

| Assumptions for this geometry | Full d | Best power at 1% | Best power at 1% divided by 3,000 |
|---|---:|---:|---:|
| Independently fitted source scales and drift | 1.67052 | 25.60% | .231% |
| Identical known .5-unit source scales, drift still fitted | 3.79751 | 92.94% | 24.0% |

The second row fixes the ground and satellite scales while keeping the G-like measurement as before. A known source brightness does not fix a fitted trend. Other examples with at least 10% decline on every wing were much farther apart. Our search did not show that this larger decline is sufficient in general.

## What the original fit would have to exclude

The [joint light test](JOINT-LIGHT.md) uses a very specific Earth shape and a high-precision error allowance. We tried to defeat its favorable target with a source orbit that changes that shape. For the following two pairs the test can use the **entire original ground, near-Earth and satellite record**. The target is the same positive-impact trajectory as in **Clear shift**. Let the rival have a different trajectory and orbital period. Both can change the source’s contribution to the near-Earth light. Keep its total baseline at 1.3 units and use this same mixture for the measured image centre.

| Rival orbit | Source contributions, lighter and heavier models | Full d | Power ceiling at search size |
|---|---|---:|---:|
| 182.63 days, eccentricity .631 | .500, .650 | 5.28123 | 78.15% |
| 125.20 days, eccentricity .548 | .500, .562 | 3.75102 | 22.58% |

Even giving the first pair a more generous one-test size of .01 would allow 99.84% power. The search cost matters. These two rivals require massive unseen source companions, 4.37 and 3.30 solar masses respectively. The shape discrepancies exceed .062 and .029 Einstein radii even before fitting the angular direction, far outside the .0005 allowed in the positive calculation. This is why that calculation requires independent support for its assumptions.

## The source clock

The construction follows [the annual observer argument](ANNUAL.md). In brief, let $c_\phi=(\cos\phi,\sin\phi)^T$ and let the apparent phase obey $\phi-h^T c_\phi=nt+\phi_0$. For either desired matrix U and $k=n/c$, solve

```math
w=\lambda_{\max}\left(U^TU+\frac{w}{1+wk^2}hh^T\right).
```

This is a contraction with constant at most $|h|^2$ below one. Subtract the matrix on the right from w times the identity. It is positive semidefinite with rank at most one, so write the difference as $jj^T$. Put

```math
z=-\frac{wk h}{1+wk^2}+\frac{j}{\sqrt{1+wk^2}},
\qquad(e\sin\delta,e\cos\delta)^T=h+kz .
```

Stack U above the row of depths $z^T$, with resulting columns F and G. Then $U^TU+zz^T+w(h+kz)(h+kz)^T=wI$. Rotating the columns by δ gives orthogonal physical axes A and B of lengths $\sqrt w$ and $\sqrt{w(1-e^2)}$. Specifically $A=F\cos\delta-G\sin\delta$ and $B=F\sin\delta+G\cos\delta$. Check $e\lt1$.

For the emission displacement $P=A(\cos E-e)+B\sin E$, the timing equation becomes

```math
 E-e\sin E + kP_z=nt+\phi_0+\delta-k e A_z .
```

Substitution gives $E=\phi+\delta$. Shift the primary’s reference position by the constant projected offset $e A_\perp$. This gives the chosen sky motion, including the change in emission time. For a one-solar-mass primary and a one-year period, the semimajor axis in au is $m/(1+m)^{2/3}$ for companion mass m in solar units.

The model neglects perspective evolution, radiation from the dark component and the companions lensing each other. It does not predict which binaries or detector errors actually occur in a selected sample.

[Back to two views](TWO-VIEWS.md) · [Examples and replay](checks/two_views/README.md)
