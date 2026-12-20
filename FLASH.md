# How much can the two bands tell us?

[Guide](README.md) · [All-angle proof](LIMB.md) · [A grazing patch](GRAZING.md) · [Checks](checks/README.md) · [Sources](SOURCES.md)

Imagine an observer who knows where to look in a light curve, the shape to expect, and the size of the pulse. Give a different observer millions of chances to be fooled and only the same total false-alarm allowance. Those are different experiments even when the light is identical.

## The signal

A time window contains 25 pairs of readings, with centers 64 seconds apart. The peak falls at the center of the middle pair. Each reading averages 54 seconds of light. The two wavelengths are 1.62 and 2.50 microns. The bands are idealized monochromatic probes. We use one external reference unit per band, fixed before the pulse.

The short-band excess is zero outside the pulse. For time t in seconds inside the pulse it is

```math
 f(t)=0.02\left(1+\cos(\pi t/128)\right),\qquad |t|\le128.
```

Its peak is 4%, full width at half maximum 128 seconds and full support 256 seconds. Its equivalent duration, the area under this curve, is **5.12 seconds**. Those three times answer different questions. Even with a measured flux the area would need a distance, extinction and spectral information to give a radiated energy.

Use Planck radiances at 880 and 920 K to set two brightness scales. Omit factors that cancel within each band. With wavelength in microns use

```math
 b(T,\lambda)=\left[\exp\!\left(\frac{14387.76877503934}{\lambda T}\right)-1\right]^{-1},
 \qquad C=\frac{2[b(920,\lambda)-b(880,\lambda)]}{b(920,\lambda)+b(880,\lambda)}.
```

The reference is the mean of the two radiances. The spans C are about 0.431915 and 0.282909. The long-band pulse is the short-band pulse times their long-to-short ratio, about 0.655011. Its peak is about 2.62%. This color is one that changing cloud cover could deliberately copy. It is not a universal prediction for a flare. The brightness temperatures set scales for a model, with no empirical assertion of a ±20 K limit.

## Opponents

A sphere rotates rigidly with a period of at least two hours. Within each band the normalized intensity at disk center for any surface element may be anywhere between 1 − C/2 and 1 + C/2. The maps in the two bands are unrestricted relative to each other. A linear limb coefficient from zero to one is constant in each band. The inclination is unknown. Both hypotheses can have different surfaces, spin, inclination, constant light levels and linear trends. The affine terms are arbitrary additions in measurement space. They do not rescale the reference units.

Depending on the experiment, we also allow the following on **both** sides.

* Weather can add or subtract up to 0.003 local intensity units, with rate at most 0.00075 per minute at each co-rotating position. The total intensity remains positive. No probability distribution on maps or weather is needed.
* Detector response can introduce an additive error of up to the stated fraction of the **fixed external reference in that band** for each reading. A tolerance of 500 parts per million (ppm) is 0.0005 in those units, independent of any fitted or instantaneous brightness. Any pattern of signs is allowed. The error can be coherent. No averaging it away.

The noise is a separate, known Gaussian law. For every reading the standard deviation is 0.005. Independent white noise supplies 70% of the variance. The other 30% comes from a process shared across the bands with correlation 0.6 per cadence step. For reading indices j and k and band labels a and b use

```math
 \Sigma_{aj,bk}=0.005^2\left(0.7\,{\bf 1}_{a=b,\,j=k}+0.3\,0.6^{|j-k|}\right).
```

When both central readings are missing, delete them and keep the old time indices. We assume the loss was decided independently of brightness and errors. No measured detector law, noise tail, period limit or weather cap is being claimed.

## The question we can bound

Fix a maximum false-alarm probability for **one** slot. Among all tests respecting it for every permitted no-pulse scene, how much detection probability can a test guarantee for every allowed scene with this particular pulse? A lower bound comes from constructing a test. An upper bound comes from giving the observer two permitted scenes so alike that even a test told their exact means could do no better.

| What the surface and camera can do | One test at 5% | One slot in the search |
|---|---:|---:|
| Rigid rotation | >99.999% | 92.4376–92.4381% |
| Rotation and 500 ppm error | >99.999% | 80.0377–80.0392% |
| Rotation and 502 ppm error | >99.999% | 79.9740–79.9755% |
| Rotation and weather | >99.99% | 63.27–68.69% |
| Rotation, weather and 500 ppm error | >99.99% | 44.48–47.84% |
| Same, both central readings missing | 89.35–90.51% | 0.408–0.494% |

The search illustration pays for 10 fields, 20 objects per field, 4 blocks, 56 possible centers per block, 4 phases, 3 durations, 2 shapes and 3 colors. Dividing 0.05 by their product gives about 1.55 × 10⁻⁸ per slot. This union bound needs no independence across the slots. These numbers apply to the exactly matching centered case at that price. They are **not** probabilities of finding something somewhere in a survey. Coverage between trial times, the selection of objects and windows, overlapping signals, wrong associations and physical classification all need additional work. This allocation is an example, not the only valid search design.

**The narrow change at 80% is deliberate.** The permitted detector error for reaching this goal with rigid maps crosses between 501.18 and 501.24 ppm. We located this sensitive region by comparing artificial opponents and tightening a conservative bound, then checked the inequalities separately. It is a diagnostic of the assumptions. A real program cannot infer a requirement this precise from the example.

## How to build the test

Let a be a contrast that cancels the level and trend in each band, normalized to have unit noise variance. Let H bound its mean in absolute value for every no-pulse model. Reject above H plus the upper normal quantile z for the allocated error. If f is the whole vector of averaged pulse readings, power is at least

```math
 \Phi(a^\mathsf{T} f-2H-z).
```

The two copies of H allow the competing scenes to put the underlying signal at opposite extremes. The [all-angle argument](LIMB.md) controls unobserved structure between surface elements and across integrations. It uses the difference between a smoothly changing projected area and a patch crossing the limb. This matters. Paying for arbitrary changes of curvature gave a much weaker first bound. Directions here were developed on noiseless artificial comparisons. They were never evaluated as a blind astronomical search.

For two particular means that differ by d the most powerful Gaussian test projects on their difference after removing the noise correlations. The likelihood ratio increases along that direction. Its power gives the ceiling

```math
 \Phi\!\left(\sqrt{d^\mathsf{T}\Sigma^{-1}d}-z\right).
```

The opponents used for this ceiling are equator-on, rotate in exactly two hours and emit isotropically. Choose piecewise constant intensities in longitude, uniform in latitude. Choose opposite departures from the reference on the two sides, including any weather, offsets and detector terms. The weather histories here are spatially uniform and piecewise linear in time. The search for such pairs used bounded least squares. The [independent checker](checks/README.md) integrates their fluxes directly and checks feasibility. An optimizer stopping early can leave a wider gap. Its stopping status cannot prove that all possible surfaces were covered.

## Two ways a plateau can disappear

This is a **separate challenge**. Give the no-pulse world a single positive rectangular change in addition to any small detector errors. Keep both underlying surfaces flat. The table above does not allow this large step.

**Clock centered.** In the short band call the peak exposure average F. The readings at ±64 s are 0.02, and those at ±128 s are e = (0.04 − F)/2. All others are zero. Here F is about 0.038568 and e about 0.000716004. Give the rectangle height F and duration 128 s. It copies the middle reading, gives half of F at either shoulder, and vanishes elsewhere. The four discrepancies are all e. Split them equally with opposite signs between the two worlds. An allowance of **358.002 ppm** per reading suffices for identical measurements. In the second band scale both curves and the corrections by the color ratio, requiring less than 235 ppm. No weather, level change or slope is needed.

With both level and slope fixed the price e/2 per side is sharp among positive single rectangles. A smaller allowance would require light in both outer exposures at ±128 s, forcing the central three to be entirely on the plateau. Their required heights differ by far too much. With a free constant level, whether or not a slope is also allowed, the sharp price falls to e/4, about 179 ppm. Add e/2 to the rectangle world's baseline, halving the maximum discrepancy. Conversely, to beat that residual a fitted affine difference must be below e/2 at both distant ends where the pulse is zero, and hence everywhere in between. The rectangle must again reach both outer exposures. A linear trend on the central three cannot reproduce their curvature. These minimum costs apply to flat surfaces and the stated rectangle class only.

Remove the three middle pairs instead. Only the two small readings e survive in the first band, with correspondingly smaller ones in the other band. The same split now works **without a rectangle**. Thus with those three pairs lost even the rotating-surface model with 500 ppm detector errors permits identical laws.

**Shifted by 32 seconds.** The [figure](pulse.svg) shows the gap widening when the original 4% plateau stays fixed. Allow a different height and duration, and the gap can disappear completely. The only illuminated integrations now have centers at ±32 and ±96 s. Call their respective averages H and J. Make the plateau height H and its half-width

```math
 d=96-b/2+b\,J/H,
```

where b is the live time in seconds. The inner pair is fully covered and the outer pair sees just the fraction J/H. At b = 54 this is a **3.313% plateau lasting 160.397 seconds**, rounded. Every reading agrees exactly using unrounded parameters, with **zero** detector error. The other band needs only the same change in units. The plateau's total area is now allowed to differ. This fits the shifted grid alone. A single rectangle would have to meet both sets of constraints to fool two clocks operating together.

Try **Match at +32 s** in [the calculator](pulse.html). These examples make no claim that the physical instrument can generate the particular error or step.

## When even noiseless measurements agree

A fixed patch near the limb can appear very briefly. [The price in intensity](GRAZING.md) depends strongly on how much we know about the baseline.

An **evolving** surface has an easier route. Start with equal portions of the two brightness states everywhere. Increase the visible fraction of the warmer state by the short-band pulse divided by the short-band span. The peak change is about **9.26 percentage points**. If it is uniform over the surface, both limb kernels integrate to one. The resulting color matches the other pulse at every instant. Every exposure average therefore agrees as well. The maximum rate in the short band would be about 2.95 percentage points of reference flux per minute, well outside the small weather allowance above. This is a geometrical construction. No mechanism for coordinating a whole atmosphere at that speed has been established.

Other causes include variable extinction, an unresolved neighbor and common throughput changes. For example, let a screen cover half the apparent disk and then uncover a peak fraction of 0.1 following the same unit pulse shape. For a desired relative height A choose attenuation on the covered part of A divided by (0.1 + 0.5 A). Both bands then agree exactly with their prescribed curves. This demonstration uses a uniform disk and different attenuations at the two wavelengths. It makes no claim about the occurrence or speed of such screens.

A useful extra measurement must predict something that these alternatives cannot also supply, at the right time and precision. A second reduction of the same photons cannot settle it. A particular independently measured line might help if its response to weather, extinction, contamination and the proposed energy source were known. No such validation is assumed here.
