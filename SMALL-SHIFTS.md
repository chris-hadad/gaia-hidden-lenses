# Fifteen meters per second is enough in one example

[Study guide](README.md) · [Full construction](DEPTH.md) · [Change of phase](TURNING.md) · [Calculation](checks/shifts/bounded.py)

Does the problem disappear if each pair has a **small**, independent offset? Here is a counterexample at 800 pairs with the same 1% false-alarm limit. All stars are ordinary binaries. There are no unseen companions, mass errors or unknown observing dates.

| Velocity reference | Power |
|---|---:|
| Known zero point | **At least 95.81%** using a count of small means |
| Unknown independent shifts, bounded by 15 m/s | **At most 34.09%** as a guarantee for any test |

The two possible populations have special orientations and a very narrow range of admitted phases. This is an existence example. We are not estimating the frequency of that geometry or claiming that a 15 m/s error has this effect on arbitrary populations.

## A pair of stars can exchange velocity distributions

Use the previous [turning-point construction](DEPTH.md), now at R = 8,000.2 AU, c = 0.40, z₀ = 0.10 and w₀ = 0.045. Keep the rotation, reflections, uniform time and outside population. The eccentricities are about 0.840 and 0.868. The two absolute radial velocities at the turning point are

```math
v_0=14.874\ \mathrm{m/s},\qquad v_1=3.848\ \mathrm{m/s}
```

to the displayed precision. Use the exact values in the calculations. Under ordinary gravity, add a randomly signed offset of magnitude the second velocity. Under faster motion, add a randomly signed offset of magnitude the first velocity. The offsets are independent of the orbital phase, orientation, measurements, availability and other systems. Each stays fixed for both dates.

At the turning point the velocity is now a sum of two independently signed numbers in **either** model. Their order makes no difference. Away from that point we need to pay for the mismatch. Both opposing offset distributions are allowed when the law is unknown under each hypothesis. Equivalently, a test required to work for every fixed vector of bounded shifts must work under both averages. The result does not assume one known common distribution of the shifts.

## Count every difference

The central error alone has radius 0.02 AU. Use the [same coordinate u](TURNING.md), replacing 1.38 by 0.02 AU in the two limits. The upper limit is 0.007417 or less. The selection rate is between 0.501% and 0.597%, so 800 selected members cost roughly 134,000–160,000 proposals **in expectation**. The example says little about a survey sampling a much wider range of phases.

The Jacobian bounds continue to hold since β stays between 1.72 and 1.87 and the earlier upper bound on ν still holds. Until the observation the absolute line-of-sight acceleration in dimensionless units is at most

```math
\frac{z+|w|\,g_{\max}}{0.989^3},\qquad
g_{\max}=s_{\max}+0.035\,s_{\max}^2/2,\qquad
s_{\max}=u_+/\sqrt{0.82}.
```

The absolute time since the turn is at most 1.005 times the absolute value of u divided by (0.9965 √0.82). Multiply by the velocity unit to bound the change up to selection. Then add up to 0.000001 AU/yr² through each observation. In the RMS bound the second moment of u is at most

```math
\frac{1.14\,u_+^3}{3(1.06)u_-}.
```

Couple the two independent signs so that each true radial sign is the other population's offset sign. Conditional on the common latent variables the radial difference at either epoch is the signed sum of the two changes from the turn. The cross term averages to zero. Add the two mean squares at both dates, divide by eight times the noise variance of a single reading, and multiply by 0.8 for completion. Keep the original sky, flags, losses and every new position as before. This time we include **both** absolute radial velocities. The unbounded-translation theorem is unnecessary.

The resulting squared Hellinger distance is at most 0.00017954 per eligible system. The [binary decision bound](DEPTH.md) gives the ceiling in the table.

## What the reference would buy

With zero offsets, the mean of the two readings has independent Gaussian noise of 30/√2 m/s. The absolute noiseless mean is at least 14.519 m/s on one side and at most 5.234 m/s on the other. Count complete pairs with absolute measured mean below 22 m/s. Using unrounded limits, the hit probabilities are below 0.476195 and above 0.548592. Require **415 hits from 800**, with each missing pair contributing zero. Direct binomial summation gives false alarm below 0.882% and power above 95.81%.

These comparisons give a reason to establish the distribution of stellar shifts before treating a precision specification as a velocity reference. They also motivate a [different measurement using only the sky](CHORDS.md) under different orbital assumptions.
