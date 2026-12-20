# How bright would a grazing patch have to be?

[Guide](README.md) · [Pulse experiment](FLASH.md) · [All-angle proof](LIMB.md) · [Checks](checks/README.md)

One region on a tilted sphere can come into view for an arbitrarily short time. For a grazing region there are two penalties. The area that can contribute is small, and it is seen almost edge-on. A third penalty appears if the surface also emits less toward the edge.

## A deliberately strict experiment

Assume a known **physical intensity floor** on the entire sphere. Subtract it. All excess intensities must lie between zero and C, in fixed reference units. The exposures immediately before and after the flash get exactly zero excess. A pair of measured points consistent with a fitted baseline does **not** establish this. [The statistical experiment](FLASH.md) works without equating the quiet flux to this floor.

Measure time in radians of spin. Three rectangular exposures have width b, spacing h and centers at −h, 0 and h, with 0 < b ≤ h < π/2. The interval between the neighboring exposures extends from −g to g, where g = h − b/2. It includes the central exposure and both gaps.

Write s and c for the sine and cosine of the inclination between the spin axis and our line of sight. For isotropic emission a surface element contributes in proportion to its positive projected cosine. For a linear limb law that goes to zero at the edge, the contribution is proportional to its square. Call those powers k = 1 and k = 2. Normalize each so a uniform unit map gives unit light.

## Fill the whole allowed region

A normal contributes over one connected arc of a rotation, if at all. Any arc that contributes in the middle box while avoiding both neighbors must fit inside the entire interval from −g to g. Fill **all** those normals at the cap C and leave the others at the floor. This maximizes the signal because every contribution is nonnegative. A reading inside a gap could shrink the allowed region.

To compute the light, give a normal a central longitude φ and a visible half-width δ. Its colatitude θ satisfies

```math
 \cot\theta=-\tan i\cos\delta,\qquad
 \mu(t)=\frac{sc[\cos(t-\phi)-\cos\delta]}{\sqrt{1-s^2\sin^2\delta}}.
```

Differentiate the cosine of the colatitude to get the element of solid angle

```math
 d\Omega=\frac{s c^2\sin\delta}{(1-s^2\sin^2\delta)^{3/2}}\,d\phi\,d\delta.
```

At time t let a be the time since the arc began and d the time until it ends. The Jacobian back to longitude and half-width is 1/2. Now a ranges from 0 to g + t and d from 0 to g − t, independently. Write angle brackets for a uniform average over the central exposure and set δ = (a + d)/2. With unit excess cap the maximum is

```math
 E_k=\frac{(k+1)2^{k-2}s^{k+1}c^{k+2}}{\pi}
 \left\langle\iint
 \frac{\sin\delta[\sin(a/2)\sin(d/2)]^k}
 {(1-s^2\sin^2\delta)^{(k+3)/2}}\,da\,dd\right\rangle .
```

At pole-on and equator-on views this localized excess is impossible. For any intermediate inclination the integral is positive.

## How fast does it shrink?

Replace each sine in the numerator by its argument and the denominator by one. Integrating the resulting polynomials gives

```math
 E_1^0=\frac{s^2c^3g}{24\pi}\langle(g^2-t^2)^2\rangle,\qquad
 E_2^0=\frac{3s^3c^4g}{192\pi}\langle(g^2-t^2)^3\rangle.
```

The largest leading coefficient has squared sine of inclination (k + 1)/(2k + 3). Each sine argument lies between zero and g. At each inclination,

```math
 \left(\frac{\sin g}{g}\right)^{2k+1}E_k^0
 \le E_k\le\frac{E_k^0}{(\cos g)^{k+3}}.
```

Use the maximizing inclination for the lower bound and the largest leading coefficient for the upper bound. Both outer multipliers approach one. At fixed live fraction b/h the answer therefore scales as the **fifth power** of the sampling interval for ordinary projection and the **seventh power** for the pure square law. As the interval becomes small, halving it reduces the capacity by factors approaching 32 and 128 respectively. With no gap the leading ordinary term is s²c³h⁵ divided by 1,440π.

Take a two-hour rotation, 64-second spacing and 54-second exposures. Under ordinary projection the maximum excess in the middle per unit of C is between 6.068 and 6.085 times 10⁻¹¹. A one-percent flash above that known floor therefore requires a local excess cap of roughly **164 to 165 million reference units**.

This enormous number is specific to the strict floor and the two perfectly dark flanks. The result explains both the mathematical freedom and its physical cost. With no cap at all we could fill a different small region visible only inside each of several nonoverlapping exposures in one turn. Scaling each region independently could reproduce any nonnegative list of readings. A repeated phase would constrain that trick, unless the pattern also changes.
