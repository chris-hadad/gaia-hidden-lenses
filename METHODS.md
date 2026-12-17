# From a pair of stars to a signed forecast

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Files and commands](checks/README.md) · [References](REFERENCES.md)

## Geometry

Use the two Gaia DR4 records in each row, from `all_source_astrometry`. The two records list each other in `source_ids_sharing_transits`. Catalogue consolidation can choose a different supplier of the published astrometric parameters. The standard epoch product uses the underlying source identifier.

| Event | Target | Neighbour | East, north at J2017.5 (mas) | Magnitude difference |
|---|---|---|---:|---:|
| #0834 | `5259294798082907904` | `5259294798075949952` | +394.55, −467.17 | +0.20 |
| #0996 | `5281198478449037312` | `5281198478449037184` | −15.59, −397.10 | +0.12 |

At each transit let $s=\sin\psi$ and $c=\cos\psi$ from the scan position angle, $p$ the along-scan parallax factor, and $t$ the time in Julian years from J2017.5. Use AF4 or its closest available astrometric-field detector to define geometry. Convert the observer time in integer nanoseconds to days and add the delivered barycentric correction once. Use $X=(s,c,p,ts,tc)$. Multiply $X$ by the neighbour-minus-target differences of east position, north position, parallax, east motion and north motion. Call this projected separation $d$ in mas. East position includes the cosine of declination.

For a magnitude difference $\Delta G$ from the raw mean magnitudes, use a constant flux ratio $q=10^{-0.4\Delta G}$. When both stars contribute fully to a linear centre of light, the expected shift from the target is

$$
\widehat{w}=\frac{q}{1+q}d.
$$

This predicts the sign as well as the scale. The factors are about 0.454 and 0.472. For example, on day 2335.46 in #0996 the neighbour projects to −17.53 mas. The formula gives −8.28 mas. The measured offset is −8.26 mas.

**Define the comparison before fitting the positions.** Near means $|d|\le 95$ mas and separated means $|d|\ge 300$ mas. Report the interval in between separately. Use these cutoffs as diagnostics. The centroid of a fitted image need not equal the flux-weighted mean. A full overlap prediction is inappropriate when the stars are resolved.

## Time and selection

Time is BJD(TCB) − 2455197.5 in days. The catalogue Level 2 values defining the early and late intervals are approximately (1700.40519, 23.47656) and (1704.83824, 28.45944) for peak time and Einstein crossing time, respectively. Early means within two crossing times. Late means more than three crossing times from peak. All late measurements here follow the peak. Start a new scan group after a gap longer than 0.35 day in the recorded geometry. Groups are bookkeeping units, with no assumption of statistical independence.

| Inventory | #0834 | #0996 |
|---|---:|---:|
| Delivered astrometric transits | 105 | 126 |
| Delivered photometric transits | 95 | 91 |
| Delivered images | 106 | 126 |
| Usable scan geometries before duplicates | 99 | 115 |
| Removed duplicate keys | 0 | 14 |
| Geometry rows in the table | 99 | 101 |
| Position averages | 98 | 101 |
| Early near visits | 12 | 38 |
| Later near visits | 5 | 6 |
| Later intermediate visits | 15 | 25 |
| Later separated geometry rows | 67 | 31 |

One #0996 row falls between the early and late periods. For duplicate detection use the union of photometric and astrometric identifiers. Drop both members of any pair with reference times within 60 seconds. The reference time comes from the high bits of the integer transit ID. In #0996 seven pairs differ by only milliseconds at acquisition, even though times at different detectors can be seconds apart.

## The reference trajectory

Use AF1 through AF9, excluding the Sky Mapper detector. Require usable acquisition, attitude, bias and image processing, finite geometry and positive finite errors on at least five detectors. Use inverse-variance averages of position, time, sine and cosine. The corresponding formal variance is the reciprocal sum of precisions. No cut on a lens residual or on the predicted answer. [The exact flag checks](checks/measure.py) are part of the definition.

Fit the five columns $X$ by generalized least squares on **separated late visits only**. Use each formal variance plus independent 0.04 mas noise, a 0.03 mas term shared within a scan group, and a 0.02 mas term shared across runs of visits separated by no more than 60 days. Add each term in variance units. Form those two correlation groups on the usable position sequence. These working scales do not certify uncertainty. Subtract this trajectory from all visits. Compare offsets at later near visits with $\widehat{w}$ and with zero. The principal errors are medians over visits. The median errors after taking a median within each group are 0.79 and 0.51 mas.

The alarm uses the unreduced detector samples relative to their weighted visit mean. Flag a chi-square divided by its degrees of freedom above five. The separate `blended` field means the same detected peak was matched to another catalogue source. The agreement of detectors within a visit therefore does not imply that all light came from a single star.

## Related measurements within Gaia

The narrow-window charges and the measured offsets use some of the same detector samples. G, the image products and the catalogue positions share mission data. Treat them as checks on a proposed mechanism. They cannot establish external confirmation.

* **G.** Join by exact target and transit. Retain positive calibrated flux and uncertainty, finite time and magnitude, one to nine contributing detectors and the stated processing flags. Divide by the median of separated late light measurements. All four available later near G values exceed 1.25. No formal flux errors enter that threshold.
* **Astrometric field.** In these faint class-3 images, subtract the median of the two samples at each end of each 12-sample AF2–9 strip. Sum the six central samples. Normalize each detector by its separated late median and take a median over at least four available detectors. Exclude missing or gated strips and geometrically invalid samples. These sums are affected by centring, window size, background and image shape. They are not measurements of total stellar luminosity.
* **Sky Mapper.** Take 20 along-scan blocks of three across-scan samples. Subtract the per-column median background estimated from the four blocks at each end. Sum blocks 6 through 13, counting from zero, across all three columns. Normalize to the separated late median. The two instruments share the spacecraft and observation. Their different windows provide a check on the mechanism, without external confirmation.
* **Other telescope.** Decode acquisition times, telescope, row and reference pixel from the [onboard detections](checks/detections.py). Require the target’s own detection in the response. On the same CCD row, count physical detections from the opposite telescope within 10 ms and 12 across-scan pixels, then within 20 ms and 60 pixels. The wider window allows for relative motion after AF1. These are proximity warnings. Unconfirmed detections, stars below the onboard limit, contamination from wings and exact crossing paths are outside this test.

## What failed

With full overlap the expected flux is $1+q$ times that of the target. For #0834, all four later near G measurements pass the 1.25 threshold but all fall below 1.832, with a range of 1.438–1.782 and median 1.657. The target flux here is estimated by the separated median. Partial recovery of the neighbour’s light, calibration, selection and variability can change these ratios. No usable later near G records test the 1.895 forecast for #0996. At #0834 only one later close measurement has negative projected separation. The original requirements of two bright scan groups for each star and at least two visits of each sign per star therefore fail.

In a supplemental profile check, we fitted symmetric Moffat profiles to separated images. We then compared the normalized squared residuals on each later close visit with the pair separation and brightness ratio fixed. A single profile with one additional fitted width parameter outperformed the fixed-width pair on all eleven by the median detector loss. This comparison is descriptive and does not correct for model complexity.

The ideal linear formula can miss by several formal errors even near alignment. At intermediate separations, objects can be partially resolved, windows can change and individual detectors can disagree. On day 3402.45 for #0834 one usable detector reported approximately +224 mas while the other seven were between −1.1 and +4.9 mas. The resulting visit residual was about +122 mas. We retain this failure. [The full table](data/visits.csv) includes all geometry regions. A threshold picked after seeing these results would need new controls.
