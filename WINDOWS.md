# A position outside the image strip

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[First analysis](METHODS.md) · [Reproduce](checks/README.md) · [All 200 visits](data/windows.csv)

**Follow-up.** [The new detector test](EARLY.md) checks the pattern on a separate set of catalogue stars. It also asks how close the two original examples can come to agreement after giving every visit its own clock correction. The measurements below are preserved from the second edition.

We tried to recover small movements of one star in two pairs that Gaia sometimes sees as one peak. The first image fit failed on **every early close visit**. The failure led to a check that needs no fitted stellar trajectory, neighbour model or lensing calculation.

Gaia reports where an image strip starts, how far apart its samples are and where the fitted position of the star falls along the scan. On the early visits to these two objects, putting those numbers together often places the fitted position outside the entire strip. The discrepancy changes systematically from detector to detector.

![Nominal strip indices for two selected stars. Early positions descend from about index 19 at detector 2 to about minus 11 at detector 9. Late positions stay inside the strip around index 5.](windows.png)

## One detector, three numbers

Take GaiaDR4-ULENS-0834, transit `16220737711403032`, detector AF2. The fitted position is −15.04 milliarcseconds (mas), the first image sample is at −1,226.16 mas and the sample pitch is 58.93 mas. In units of the image grid the position would be

$$
i=\frac{w_{\rm fit}-w_0}{\Delta w}\simeq 20.55.
$$

The 12 sample centres run from 0 through 11. Including half a sample on either side gives a nominal interval of $[-0.5,11.5]$. On AF9 in the same visit the index is **−9.10**, beyond the opposite end. No common shift in sample units can put both positions inside. In fact the indices span more than 28 samples in every one of the 50 early visits.

Use `centroid_pos_al` in [epoch astrometry](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) and `sample_pos_al` and `sample_size_al` in [epoch images](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html). Match the release, source, transit, tangent point and detector slot. This checks consistency under the nominal coordinate mapping. The two products have different calibrations.

| Event | Period | Visits compared / listed | Usable detector pairs | Outside | Outside after adding a sample at each end |
|---|---|---:|---:|---:|---:|
| #0834 | Early | 12 / 12 | 94 | 61 | 58 |
| #0834 | Late | 83 / 87 | 639 | 0 | 0 |
| #0996 | Early | 38 / 38 | 299 | 191 | 185 |
| #0996 | Between | 1 / 1 | 8 | 0 | 0 |
| #0996 | Late | 62 / 62 | 484 | 0 | 0 |

Each early group contains many scans of the same star over a few days. Together these are **two early groups**. A detector pair is a comparison between two records of one measurement. The 393 comparisons are dependent. The 11 later close visits also have Gaia’s shared-peak flag. They supply 87 detector comparisons, all inside the strip. A shared peak alone does not explain the early pattern.

**Which observations entered?** Keep the [original time periods, duplicate handling and geometry](METHODS.md). Use AF2 through AF9 in the faint one-dimensional class. AF1 has only six samples. Require a full-width, untrimmed strip with finite, nonconstant charges, no missing window, edge loss, gate or pointing change, and a positive finite centroid error with the specified astrometric processing flags. Require the pitch to differ from 58.9 mas by less than 0.1 mas. This screen can retain image warnings about charge injection or damaged samples.

The early sample lost seven nonexistent AF9 slots in row 4. Of the 1,192 possible later slots, 1,123 were compared. Four later #0834 visits had no usable comparison at all. All four remain in [the table](data/windows.csv) with blank indices. The figure shows the range of available values.

**A stricter check.** Also exclude charge-injection warnings and the [profile test’s](checks/profiles.py) extra image-quality and geometry failures. This leaves **244 of 380** early positions outside and **zero of 1,088** later. The original eight mission files suffice to repeat both screens. [Exact checks](checks/windows.py)

## An internal timing check

The positions share observations with the clock. We can still ask whether two calculations of a **relative** detector index agree. For detectors $j$ and $k$ on a transit, compare

$$
 i_j-i_k \quad\text{with}\quad
 (t_j-t_k)/982800-(c_j-c_k).
$$

Here $t$ is the integer observing time at the spacecraft in nanoseconds, before barycentric correction. The reported window coordinate $c$ is in time-delay integration steps of 982,800 ns. Constant time origins and the coding offset in the window coordinate cancel. Use this as a numerical diagnostic. The two clocks and the exposure conventions need not be exactly equivalent.

Take the largest absolute difference over all detector pairs in a visit with at least two usable strips. The smallest early result is **27.69 samples**. Every measurable late result is **below 0.009 sample**. The gap is large enough to matter before trying to measure a displacement of one mas, about 0.017 sample.

The [Gaia astrometric solution, §2 and Table 2](https://arxiv.org/html/2612.03167v1#S2) excludes the first 77.7 days, including the initial ecliptic pole scanning period. Epoch products also cover dates outside the main solution. The early observations here fall between spacecraft revolutions 1166.31 and 1189.63. The next observation used in this comparison is after revolution 1499. The two cases leave a gap around the transition.

[ESA’s image guide](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_image.html) explains the geometric calibration of the samples. Fitted positions can use colour and magnitude, while one pixel can contain light from several objects. The [image schema](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) warns of some extreme values. We cannot assign the cause, say which record to change, or generalize beyond these two deliberately selected cases. In particular, using the measured centroid or its timing to register the image would forfeit an independent check of that same position.

## The later visits and a different pair solution

Gaia also publishes [joint astrometry for resolved pairs](https://arxiv.org/abs/2612.05719). Both pairs appear in [the joint table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_resolved_pair.html) under `ResolvedPairFixed`, with common proper motion and parallax. This check was added **after** the first analysis. Keep its original light ratios, reference fit, measured offsets and visits.

| Target | Joint separation | Position angle, secondary from primary | Target role | Median absolute prediction error |
|---|---:|---:|---|---:|
| #0834 | 611.2168 mas | 139.878225° | Primary | 0.535 mas |
| #0996 | 397.36642 mas | 2.259313° | Secondary | 0.464 mas |

Project the fixed vector as separation times the cosine of position angle minus scan angle. Reverse the sign for #0996. Multiplying by the neighbour’s light fraction preserves all eleven predicted signs. No visit crosses the 95 mas boundary. The smaller errors are a consistency check using the same mission. The joint solutions do not independently establish binding, a gravitational deflection or the cause of the early discrepancy.

[Next, can the images preserve a small shift of just one star?](COMPONENT.md)
