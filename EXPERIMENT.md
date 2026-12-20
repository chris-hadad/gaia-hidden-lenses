# The experiment behind the percentages

[Guide](README.md) · [Calibration calculation](CALIBRATION.md) · [Optical proof](OPTICS.md) · [Sources](SOURCES.md)

A crowded field presents two separate questions. Is there light with a particular spectrum? Does that light require another source at the predicted position? Here we give the observer a great deal of information and ask the second question.

## What we gave the observer

Two neighbors occupy fixed positions on either side of the origin. Each has constant flux density 12,000 microjanskys (µJy) across the wavelength range. The alternative adds a source at the origin with peak flux density 240 µJy at 4.10 microns. The camera knows the positions, the two neighbor spectra and the candidate shape. All three sources stay still. The lack of relative motion is one possible limit of a search that includes slow objects.

Both toy spectra put most of the light near 4–5 microns. The T-like curve also reaches 34% of the peak near 1.265 microns. The Y-like curve reaches just 2.7% there. We chose these shapes to compare strong and weak short-wave evidence. They are positive piecewise-linear curves in flux density per unit frequency, interpolated in wavelength. [All numerical inputs](checks/design.json) are included. Neither shape is a measured spectrum, an atmosphere model or a rule for assigning a spectral type.

A hypothetical star in a separate clean patch supplies the reference in some comparisons. It has a known flat spectrum, identical subpixel sampling and optical response, and an independent copy of the pixel noise. Its **gain** may or may not track the local sensitivity perfectly. This makes the extra information explicit.

## Camera and sampling

The [mission documentation](SOURCES.md#instrument) gives the six design bands, nominal resolving powers, 17 steps per band and a 6.15 arcsecond pixel scale. The last two columns below are **assumptions for this calculation**.

| Wavelength range in microns | Resolving power | Optical width in arcsec | Pixel noise in µJy |
|---|---:|---:|---:|
| 0.744–1.116 | 39 | 3.10 | 10 |
| 1.099–1.651 | 41 | 3.20 | 10 |
| 1.636–2.421 | 41 | 3.80 | 11 |
| 2.423–3.822 | 35 | 4.20 | 15 |
| 3.809–4.420 | 112 | 4.80 | 30 |
| 4.412–5.002 | 128 | 5.35 | 37 |

At each step integrate a circular Gaussian through each of 11 by 11 square pixels. Width means full width at half maximum, before pixel integration. The wings outside the stamp are lost. Every retained pixel gets independent centered Gaussian noise at the indicated standard deviation, even in a bright neighborhood. The background is known in detected units. The noise law does not depend on which source supplied the light or on the uncertain gain.

These are optimistic simplifications. A real reduction would need spatially varying effective point spread functions, spectral response curves, distortion, background estimation, crowding and flag behavior, including saturation and correlated residuals. An effective point spread function that already includes the pixel should not be integrated over the pixel a second time.

### Exact recipe

Number visits j from 0 through 3, bands b from 0 through 5 and steps k from 0 through 16. The middle position within the central pixel, in detector pixels, is

```math
 x_c=((7k+11b+13j+3)\bmod31-15)/31,
```

```math
 y_c=((13k+5b+7j+4)\bmod29-14)/29.
```

A positive displacement along the line of stars is horizontal. A 180° reversal swaps the two equal neighbors and leaves the pair unchanged. In detector row m from −5 to 5 use the center wavelength

```math
 \lambda=L+(H-L)\left(\frac{k+\phi_j}{17}+\frac{m}{2040}\right),
 \quad \phi=(0.2,0.8,0.7,0.3).
```

L and H are the band edges. Average the product of gain and spectrum uniformly over an interval of width λ divided by the resolving power, centered on λ. The phase shift in the last two visits represents the second year's half-step offset. These are synthetic placements. The real wavelength solution is curved and the actual position in a step matters.

**One repeat** means the third pass on its own. **All four** means a joint analysis of four hypothetical passes, including the third. There are 102 stamps per pass, or 12,342 pixel readings. Four passes give 49,368 readings. A reference doubles the readings. Simultaneous detectors need not give distinct epochs. The independence of the pixel noise is stipulated here. We have no evidence that all these readings exist at any particular place.

## Error budget

A false alarm means claiming the middle source when only the two neighbors are present. All probabilities are conditional on the model. At one prespecified location, allow at most 5% under **every** allowed gain curve. Power means the probability of detecting the middle source when it is present. We maximize the minimum power over allowed gains. An actual search cannot select a location from its own noise and then treat that location as prespecified.

The second setting illustrates the cost of searching. The strip within ten degrees of the Galactic plane has area

```math
 4\pi(180/\pi)^2\sin(10^\circ)\simeq7163.50
```

square degrees. Divide by a 6.15 arcsecond square and round up to 2,454,596,603 nominal spatial units. Allow four positions per unit, two spectral shapes, nine motion hypotheses, two ways to seed the search, two treatments of the background and one confirmation attempt. This gives **706,923,821,664 tests**. Use 5% divided by that number for each test. The calculator shows what a single specified comparison could do at this smaller allowance.

A union bound would control the family error if each comparison really controlled its own error under all applicable nulls, even with dependence between tests. That premise has not been validated. The count is a planning illustration, not a measured inventory, an optimal allocation or a claim that these two fixed scenes span the sky. Searching over more choices, claiming motion or identifying an object would require additional protection.

## Why the area cannot be read off a release

Survey coverage can count each sky position and wavelength separately. Missing just **one** of 102 wavelength samples over this **entire strip** consumes only about 0.170% of the all-sky position-by-wavelength total. Even 99.54% coverage by this metric could leave no location in the strip with every required channel. That is a possible arrangement of missing samples, not a statement that the mission missed this channel.

A reprocessed image supplies no new photons. A cube made from the first two surveys cannot independently confirm a detection made from those same inputs. Reversing the scan or shifting the wavelength sampling can help with specific ambiguities. Neither guarantees independence from calibration errors.

For scale, suppose objects follow a uniform Poisson process with intensity one per thousand square degrees. Suppose also that each object is retained independently with known probability depending on location, including detection and confirmation. Effective area weights each location by that probability. In this model the chance of zero discoveries is the exponential of minus intensity times effective area. An 80% chance of finding even one would need 1,609.44 **effective** square degrees. Zero discoveries would need 2,995.73 effective square degrees for a one-sided 95% upper limit of that intensity.

A common loss can change the answer. Imagine a 3,218.88 square degree survey with a 50% chance of losing **all** confirmation and otherwise retaining everything. The average effective area is still 1,609.44 square degrees, but the chance of a discovery is only about **48%**. We know neither the true intensity nor the joint efficiency. No upper limit on the sky population follows here.
