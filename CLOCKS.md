# When even the directions match

[Overview](README.md) · [The follow-up correction](CORRECTION.md) · [Numerical check](checks/clocks.py)

In the [500-pair experiment](FIVE-HUNDRED.md), bad measurements were unrestricted. Can a particular hidden orbit destroy even more information? Here is an example where the **entire recorded data** under two gravitational laws have the same distribution. The construction is severe. Every pair contains a hidden binary, and its mass-ratio law is deliberately chosen. It demonstrates a possibility, without estimating how common it is.

## Two positions

Measure the relative position in a common sky plane at the ends of 5.5 years, centered at time zero. Assume a known distance of 100 parsecs, one solar mass in total and perfect perspective correction. These are two ideal exposures. An astrometric fit to many differently oriented scans can contain other information.

Keep the midpoint of the two positions. Keep their difference divided by the elapsed time, converted to a velocity, only if the speed passes a cut. For a rejected speed we still know the midpoint and rejection bit. Individual masses, fluxes, residuals, spectra and other epochs are unavailable.

Use AU and years, with the solar gravitational parameter 4π² and 4.74047 km/s per AU/year. Treat inner and outer motions as independent Kepler problems, a hierarchical approximation. Only the outer law changes. In the two models its multiplier c is 1 or 1.3225.

### The wide orbit

Let T = 5.5 years. Draw a circular orbit with random phase and uniform orientation. In each model choose its radius a between 8,000 and 8,001 AU so that the **unprojected** midpoint has length exactly 8,000 AU. The two radii differ by less than a millionth of an AU. The angular rate n and the speed of the chord over a centered span D are

```math
 n=2\pi\sqrt{c/a^3},\qquad
 a\cos(nT/2)=8000,\qquad
 V_c(D)=\frac{2a\sin(nD/2)}{D}\,4.74047 .
```

The midpoint equation increases through the required value. The chord is perpendicular to that midpoint in space. Keep projected midpoint lengths R between 4,000 and 32,000 AU. Here the upper support is actually 8,000 AU.

### The hidden orbit

Make one component an unresolved binary of total mass 0.6 solar masses. Its period is 11 years, its orbit circular with independent random phase and frame. Its relative radius is about 4.172 AU, about 42 milliarcseconds before projection at this distance. Assume the instrument reports the center of light. The other wide component has mass 0.4.

The two offsets of the center of light are **opposite**, so the midpoint is unaffected. With mass ratio q at most 0.45 and light ratio q⁴ the velocity contribution before projection has amplitude

```math
 J(q)=\frac{2(0.6\times11^2)^{1/3}\,4.74047}{T}
 \left(\frac{q}{1+q}-\frac{q^4}{1+q^4}\right).
```

J increases from zero to over 1.94 km/s. The derivative of the parenthesis exceeds 1/1.45² − 4 × 0.45³. Draw J²/K² from a beta distribution with parameters 3/2 and 1/2, where K is 1.9 km/s, and invert for q. Use the same law for both worlds.

The resulting hidden vector has density proportional to the inverse square root of K² minus squared length, on a three-dimensional ball. At every interior projected point, integration along the third coordinate gives the same arcsine integral π. Thus the added velocity is **uniform on a disk** of radius K in the sky. Finally add an independent error uniform on the disk of radius 0.04 km/s. In positions use opposite half-displacements, so the error leaves the midpoint fixed.

## Why the cut erases the difference

Report a velocity Y if its length is at most

```math
 L(R)=2.5\times2\pi\times4.74047/\sqrt R\quad\text{km/s}.
```

The largest L, plus the faster wide chord and the largest error, is below K. The recording disk therefore lies entirely inside **every** translated hidden-motion disk. Given R the reporting probability is L²/K². The reported Y is uniform on the smaller disk, independent of the true wide direction and the first error. All these statements are identical for the two models. The same containment even holds with a multiplier of 3.

The joint law of midpoint, rejection bit and reported velocity agrees. For a success the two positions can be reconstructed from that information. Any number of independent recorded pairs is still insufficient. Measuring the rejected velocities, or changing the observation itself, can undo the equality.

## An extra measurement

Take a genuinely separate chord centered on the same time, now spanning **11 years**. Its endpoints have equal inner offsets. Use the first midpoint to define the transverse direction. The true transverse component is the long outer speed multiplied by the sine of a uniform angle, even conditional on the first record. Add independent Gaussian noise with standard deviation 0.04 km/s per coordinate.

The two long speeds are close to 0.333009 and 0.382961 km/s. Count absolute transverse components above 0.333 km/s. Integrating the two normal tails over the angle gives probabilities about 0.12970 and 0.30266. The elementary [count calculation](checks/clocks.py) gives the first sample size at which this fixed nonrandomized test clears 80% power at size 1%.

| Long velocity error per coordinate | Usable pairs | Required hits | Power |
|---:|---:|---:|---:|
| 20 m/s | 27 | 7 | 81.26% |
| 40 m/s | 55 | 14 | 82.14% |
| 80 m/s | 141 | 38 | 80.64% |
| 160 m/s | 443 | 142 | 80.19% |

At 40 m/s the false-alarm probability is about 0.911%. Only 20.11% of the original pairs are expected to pass both initial cuts. This follows by integrating L²/K² over absolute viewing cosine from zero through √3/2. If every success gets the extra measurement and we take the first 55 in order, 342 independent starting pairs suffice for 80% overall power including the risk of falling short.

**There is a catch.** When the period differs from the long span, some hidden motion remains. In particular it comes from the same orbit used in deciding whether to report the first velocity. An independent measurement error does not make the hidden motion independent. [A calculation that tolerates 5% period variation](CORRECTION.md) shows how the price changes. Neither result establishes adequate timing, precision or sample size in an actual survey.
