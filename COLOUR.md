# Can one pair of fixed spectra explain the light?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Results table](data/colour.csv) · [Reproduce](checks/README.md#repeat-the-three-rate-test) · [Mathematical example](TRACK.md)

Two stars look like one. Suppose each has a different colour and each can get brighter or dimmer by any amount. How could the light alone contradict that explanation?

Plot the blue rate divided by the broad-band rate on one axis and the red rate divided by the same broad-band rate on the other. The two stars would be two points. When their light mixes, the measured colour moves along the straight segment joining those points. We need no prediction about **when** the stars vary. If no line can pass through the observations within their errors, something in this description has failed.

We tried this on two known difficult [Gaia DR4 microlensing examples](https://arxiv.org/html/2612.04044v1#S4.SS5). We allowed a wide margin around each rate in all three bands. **In each example, one visit made the difference.** This is also a reason to be cautious about interpreting the failure.

## What the files show

We used rates in electrons per second. A margin of six allows every rate to move independently by up to six of its own corrected standard errors, in whichever direction helps the model. We then asked how large the common multiplier had to be. The reported value is the first passing step on a grid spaced by 0.001.

| GaiaDR4-ULENS | Selection | Visits with all three rates | First passing multiplier | Single visits whose deletion would restore agreement at six |
|---|---|---:|---:|---:|
| #0834 | Complete | 80 | 49.236 | 1 |
| | Primary | 55 | 43.352 | 1 |
| | Also exclude both photometers’ mean-source flags | 10 | 0.665 | Already fits |
| | Strict | 9 | 0.665 | Already fits |
| #0996 | Complete | 46 | 22.327 | 1 |
| | Primary and both narrower sets | 0 | No test | No test |

The multiplier describes the **best achievable fit to all rate intervals** in the stated model. It is neither the deviation of one measurement nor a statistical significance. At 43.351 the 55-visit set for #0834 still fails. At 43.352 it passes. The [independent calculation](checks/colours.py) tries every single deletion separately at six. This is a sensitivity check after the failure. We retain the original observations and the failure.

### Which measurements matter?

For **#0834**, the same visit changes the answer for both the complete and primary sets. Its G rate is within 10% of the median, while **both BP and RP exceed five times their respective medians**. This holds with the medians recomputed on each set. Both colour detectors carry the flag for exclusion before computing the source mean.

For **#0996**, the influential visit has G and BP within 10% of their complete-set medians. RP exceeds twice its median and carries the source-accumulation rejection flag. The primary selection retains no visit on which to repeat the comparison.

These are comparisons to each star’s own full selected set, including the visit in question. They locate the discrepancy. They cannot distinguish an astrophysical change from an instrumental effect.

There are two traps here.

* **The measurements are not simultaneous.** Among the 80 complete visits of #0834, the median blue time is 27.188 seconds later than G and the median red time 34.804 seconds later. For #0996 those delays are 27.186 and 34.826 seconds. G is an average from several detectors. Each of the two other bands has its own measurement time. Different windows can also admit different amounts of light. [Gaia epoch photometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html)
* **Removing data can remove genuine variation.** The source-mean flags record whether a measurement was excluded before averaging or rejected during accumulation. The epoch file can still contain that measurement. After the two-colour flag cut only 10 of 55 visits remain in #0834. A fit to those ten says little about the missing 45. In #0996 the primary set is already empty.

The necessary condition assumes two fixed spectra, common weights within each visit, linear response and adequate error margins. It does not decide which of these assumptions failed. A third source, genuine colour changes, unequal transmission, contamination or deficient error estimates can all matter. Neither a lens nor a third star follows from this calculation. The two examples were selected for their known difficulties. They do not measure a catalogue rate.

## How to repeat the selection

We used only the two original stars and the [existing archive products](checks/README.md). These samples differ from the [11 late close alignments](METHODS.md). Here we keep **all** scan directions and require calibrated rates. The early interval of the [detector study](EARLY.md) is excluded.

1. Start with 105 and 126 astrometric transit identifiers respectively. Match photometry by release, source and exact transit identifier. Use the same source for both epoch products, including the #0996 source ending in 312. The supplier of a consolidated catalogue parameter can be different.
2. Remove both sides of any same-source acquisition pair within 60 seconds. Check the recorded times for further near duplicates. Use only the later period from 1389.113 mission revolutions, with the transit identifier’s acquisition bucket. Require usable geometry and at least five valid AF positions with positive errors in the visit. See the [reader](checks/colours.py) for the processing flags. This leaves 86 and 63 positions.
3. **Complete** requires G, BP and RP with finite times and magnitudes, positive rates and positive quoted rate errors. G needs one to nine contributing measurements. We obtain 80 and 46 triples. These can include flagged observations.
4. **Primary** additionally rejects missing or truncated blue or red windows, hot or saturated inputs, unsupported flags and photometer processing bits 1, 3, 5, 8 or 13. Require a valid photometric transit, no default or dubious colour bit in either product, and explicitly false shared-peak and multiple-peak indicators in astrometry. Of the 46 complete triples for #0996, 30 fail at the peak indicators and the remaining 16 at the colour condition, in this order.
5. The **mean flags** comparison removes a primary visit if either BP or RP shows bit 6 or 7 in `phot_ccd_proc_flags`. The **strict** comparison excludes bits 0, 2, 4, 6, 7 and 14 on any AF, BP or RP detector. It also excludes low-nibble image-parameter processing classes 1 to 3 in either product and requires at least five AF positions used in the global astrometric solution. All bit numbers start at zero. These are multiple views of the same data.

Use the [CU5 error corrections](https://www.cosmos.esa.int/web/gaia/dr4-coefficients-for-photometric-error-renormalization) once on the original epoch flux errors. Interpolate the additional error linearly in the magnitude of each band, clamping to the table endpoints. Add it in quadrature. Use the G field-of-view table, BP and RP. The CU7 variability results already include error adjustments. The [release validation](https://gea.esac.esa.int/archive/documentation/GDR4/Catalogue_consolidation/chap_cu9val/sec_cu9val_phot/ssec_cu9val_epp.html) describes missing measurements and increased scatter, particularly in faint blue and red data. No calibration of individual tails is assumed here.

## The calculation uses rates directly

The blue and red ratios share the same G measurement. Putting independent error bars on those two ratios would lose this dependence.

Write the rate vector in a visit as $(G,B,R)$. Under the proposed model it is a nonnegative linear combination of two fixed three-vectors. These span at most a plane through zero. For each measured vector $y_i$, corrected error vector $s_i$ and multiplier $t$, give the true vector the full box of coordinate intervals

$$
l_i=\max(0,y_i-ts_i),\qquad h_i=y_i+ts_i.
$$

Ask whether one plane through zero meets every box. This relaxes the stellar model. It permits zero rates, for example. Failure rules out that model inside the boxes. Success does not demonstrate a particular physical pair.

There are only three choices to try. Up to reversing and scaling the normal, one coefficient is nonnegative and the other two nonpositive. A plane whose normal has just one sign can meet nonnegative boxes only by setting a rate to zero throughout. That case is covered too. For each choice of singled-out band $j$ and remaining bands $k,l$, normalize the absolute coefficients to sum to one. The candidate plane is

$$
(1-a-b)y_j=a y_k+b y_l,\quad a,b\ge0,\quad a+b\le1 .
$$

Start with this triangle of allowed coefficients. A box intersects the plane exactly when

$$
(1-a-b)l_{ij}\le a h_{ik}+b h_{il},\qquad
(1-a-b)h_{ij}\ge a l_{ik}+b l_{il}.
$$

Each condition cuts the triangle with a straight line. Keep the surviving polygon, including edges and isolated points. If it becomes empty, that choice of band has failed. If all three fail, no plane works. The reader uses rational arithmetic after computing the corrected errors in floating point. Independent elimination of one coefficient gave the same decisions and compatible brackets on the multipliers.

This exploratory check followed a comparison of position and light. It is not an independent validation of a search for new objects. [Sequence of checks](PROVENANCE.md) · [Credits and reuse](REFERENCES.md)
