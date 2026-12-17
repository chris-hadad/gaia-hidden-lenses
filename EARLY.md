# Checking Gaia’s early image coordinates

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[The first two stars](WINDOWS.md) · [Try a clock correction](clock.html) · [Reproduce](checks/README.md)

**Before combining Gaia DR4 images and fitted positions, check where the fitted position falls on the image.** We predicted a large discrepancy at two particular detectors, with opposite signs. It appeared on every comparable early visit to the stars in our six-field position sample. The comparison was stable on every usable later visit.

The pattern also appeared in ordinary scanning after the special first month ended. All the comparable early visits to these new stars had both the shared-peak and multiple-peak flags off. Neither a prior warning about a particular star nor the special scan mode is needed to see it.

![Among 13 comparison stars, 1,095 early visits had a large signed discrepancy, 1,123 later visits were stable, and 198 visits had no usable pair.](periods.png)

The figure combines every admitted comparison star. The primary test used a narrower sample and time interval, described below. This study cannot determine which calibration to change.

## How a fitted position can miss a whole strip

The [original comparison](WINDOWS.md) began with two difficult stars. On one visit a position measured on detector AF2 came out at sample **20.55** on an image with just 12 samples, numbered 0 to 11. On AF9 the index was **−9.10**. Shifting the entire visit in one direction could fix one end only at the expense of the other.

A strip is a small patch of the sky read out while a star crosses a detector. The question here is whether we can put a position from one Gaia table onto a strip from another. Write $w$ for the fitted position from epoch astrometry, $p$ for the first sample centre and $d$ for the sample spacing from epoch images, all in milliarcseconds (mas). The nominal index is $i=(w-p)/d$. The central question is about this **combination** of the two data products.

The fitted position and image projection use different [calibrations](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_epoch_data/ssec_cu3ast_epoch_image.html). In particular, a single colour can be assigned to a star much more readily than to a pixel that receives light from several stars. The [image specification](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_image.html) also describes mixed reference times and occasional extreme values around gaps. The two original stars have neighbours. We wanted a test that could separate the effect of selecting difficult stars from a problem with the joint coordinates.

## A prediction made before reading the comparison stars

Let $c_j$ be the along-scan window address on detector $j$ in time-delay integration (TDI) steps, and $t_j$ the fitted observation time **at Gaia** in nanoseconds. For full, ungated AF2 and AF8 strips compare

$$
D=(i_2-i_8)-\left[\frac{t_2-t_8}{982800}-(c_2-c_8)\right].
$$

The first part uses positions on the nominal strip. The bracket uses the elapsed time after subtracting the difference in readout addresses. A fixed exposure offset, the window coding offset and the AF1 time origin cancel. The conversion of a spacecraft clock to coordinate time is only approximately linear. We check that assumption separately. No barycentric correction enters this difference.

* **Large and signed** requires $i_2>12.5$, $i_8<-1.5$ and $D>20$. These put the two positions beyond opposite ends, each more than one sample beyond the nominal strip.
* **Stable** requires both indices in $[-0.5,11.5]$ and $\lvert D\rvert<0.05$.

The test came from the original two objects. All 50 early pairs satisfied the first rule, but those observations were concentrated into just two groups. All 141 comparable later pairs met the second rule. Eight later visits lacked a pair. One visit between the original event-based periods also met the second rule.

## What happened on other stars

We chose six sky patches, including both ecliptic poles. In each patch we selected one star by position, coarse brightness, motion bounds and catalogue identity without a crowding cut. We also tried to select a separate, apparently isolated star. We fixed the order before looking at any of their images or fitted positions. [How stars were selected and lost](PROVENANCE.md) · [The 13 admitted stars](data/controls.csv)

The predictions apply to the original interval of spacecraft revolutions 1166 to 1190 and the later interval beginning at revolution 1389.113. One revolution of on-board mission time (OBMT) is six hours. We required at least 80% large among four or more early comparisons, and at least 95% stable among 20 or more later ones, on each sufficiently observed star.

| Main field | Position draw, early | Position draw, later | Isolated draw, early | Isolated draw, later |
|---|---:|---:|---:|---:|
| North pole (NP) | 48 / 48 | 59 / 71 | 44 / 44 | 64 / 74 |
| South pole (SP) | 41 / 41 | 68 / 79 | 45 / 45 | 67 / 82 |
| NM | 19 / 19 | 76 / 80 | Image layout excluded | Image layout excluded |
| SM | 17 / 19 | 69 / 84 | 21 / 21 | 69 / 84 |
| NC | 11 / 11 | 80 / 95 | No separate star | No separate star |
| SC | 10 / 10 | 101 / 114 | No separate star | No separate star |

**Read each cell as usable visits / delivered visit IDs.** On every usable visit the prediction was right. The position draw passed in all six fields, with 146 large early pairs and 453 stable later ones. The three isolated draws also gave the predicted result on 110 and 200 comparable visits, respectively. We needed four complete fields, at least two per hemisphere, to make the broader statement for both draws. We fell short. The two selections can overlap in character, as a position draw can itself be isolated.

An unusable visit is an unknown. For instance, only 653 of the 763 later visits in this table could be checked. If all the others disagreed, the fraction stable among all delivered keys would be just 85.6%. The 95% rule applies to **comparable pairs**. It is a descriptive criterion, not a confidence level.

**Timing matters.** The [special scanning mode](https://gea.esac.esa.int/archive/documentation/GDR4/Introduction/chap_cu0int/cu0int_sec_release_framework/cu0int_ssec_scanning_law_implementation.html) transitioned to ordinary scanning over revolutions 1189.3–1192.1. The [core astrometric solution](https://arxiv.org/html/2612.03167v1#S2) excluded the first 77.7 days, considerably longer. We predicted the discrepancy would persist beyond the mode change. We added four patches on the basis of planned coverage, before selecting any stars. Two of them supplied observations.

* The original interval shares all 24 spacecraft revolutions with the first two stars. It tests transfer across the sky. On earlier revolutions the new stars add 680 comparable visits, all large. The transition itself has 18 large pairs, four of which are already included in the original interval.
* During ordinary scanning before decontamination, the original patches supplied 18 usable pairs and the two added patches supplied 113. **All 131 were large**, spanning 43 revolutions outside the dates of the original examples. Both additional patches chosen to test faster motion across the detectors were lost. The broader speed comparison therefore remains unresolved.
* From revolution 1316.49 to 1389.113 none of ten delivered records supplied a usable pair. We cannot date the change inside this gap. From 1389.113 onward all 1,123 comparable visits were stable. The new sample has 198 unusable visit IDs in total.

The 1,095 comparable early visits and 1,123 later ones are repeated observations of **13 stars in eight patches**. Nearby stars and even distant fields can share a calibration. Removing any single main field leaves all remaining usable comparisons with the same outcome. Removing the entire connected time group in the original interval leaves none. No catalogue-wide percentage follows.

## What the images alone predict

The quantity

$$
E_{jk}=c_k-c_j+\frac{p_j}{d_j}-\frac{p_k}{d_k}
$$

uses only image metadata. It measures the effective spacing between detectors in units of the image grid. For example,

$$
D=\frac{t_8-t_2}{982800}-E_{28}+\frac{w_2}{d_2}-\frac{w_8}{d_8}.
$$

The last two terms together were smaller than 0.22 sample in absolute value on all 50 early visits to the original stars. The elapsed time was close to six steps of 4,945 lines each. The **image** term was close to six steps of **4,940.30** each. A difference of about 4.7 lines per step, six times, is about 28 lines.

This suggests a specific test. Estimate $E_{28}$ from the **later** images of the two original stars, by telescope and detector row. Subtract six steps of 4,940.30366. These [14 predictions](data/forecast.csv) range from 27.38 to 29.88 samples. They were fixed without the new stars’ positions, time differences, image origins or light. At evaluation the telescope and row choose the forecast. Check whether it gets $D$ right within one sample, the early image spacing per step is within 0.1 of 4,940.30366, and the signed discrepancy remains above 20 if we use the difference between the two charge peaks in place of the bracket in $D$. We locate a peak by interpolating through the brightest bin and its immediate neighbours. A peak at an edge stays there. A competing star can win this test for the brightest bin.

All 256 comparable visits in the six main fields in the original interval met all three conditions. **Only nine** forecasts were within the equivalent of 0.2 mas on the contrast, using 58.93 mas per sample. The prediction identifies a large discrepancy. It lacks the accuracy needed to correct a small movement.

**A check using only images.** On all 1,106 early images that met the AF2 and AF8 strip requirements, $E_{28}/6$ was within 0.1 of 4,940.30366. It exceeded 4,943 on every one of 1,139 later images. This includes images with no usable positional comparison. The spacing and $D$ share terms, so the two calculations are related diagnostics. In our data the first test was a useful warning even without fitting a star.

The mean across six steps can hide a misplaced interior detector. [Checking every step](data/steps.csv) from AF2 to AF8 on the same visit gave 1,101 of 1,106 complete early sets inside the narrow band on all six. Five missed at least one step. All 1,134 complete later sets were above the later threshold on every step. For this calculation the image masks need no astrometric fit. [Visit counts and missing pairs](data/strips.csv)

**Where the decimal came from.** After noticing the regular spacing, we converted the interval to an approximate physical pixel scale using the Sky Mapper’s across-scan increment. On the two original stars this gave about 4,939.987 to 4,940.019 on the early visits. A nominal 10 μm pixel subtends about 58.93 mas at a conventional 35 m focal length. In one TDI period that corresponds to 59.9641857803 arcsec per second, the value in the [commanded scan table description](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_auxiliary/ssec_dm_commanded_scan_law.html). The [operational description](https://gea.esac.esa.int/archive/documentation/GDR4/Introduction/chap_cu0int/cu0int_sec_release_framework/cu0int_ssec_scanning_law_implementation.html) gives 59.9605 arcsec per second for **both** scan modes. The working number is $4940\times59.9641857803/59.9605$. The two quoted rates account for only 0.30 line of the spacing. We inferred the integer from these examples. We have no direct evidence that a specific pipeline step used this number or that any detector changed physical position.

For this check, approximate the angular distance between neighbouring detector reference lines by

$$
A=\big[(c_8-c_2)(d_2+d_8)/2+p_2-p_8\big]/6.
$$

Use $P=\sqrt{(\Delta z_{\rm SM})^2+c_{w,\rm SM}^2}/12$, the length of the Sky Mapper’s transverse sample vector divided by twelve. A faint sample spans four 30 μm pixels in that direction. Require $58<P<60$ mas. With the reported across-scan field angle $\zeta$, the approximate ratio $A/(P\cos\zeta)$ was within 0.1 of 4,940 on all 1,095 comparable early visits and on zero of 1,110 later ones with a usable scale. The remaining 13 later comparisons lacked that scale. This check uses astrometric metadata and assumes comparable local scales. It is separate from the image-only test above.

## How much can we fix by changing the clock?

[Adjust a synthetic example](clock.html) · [Measured bounds](data/affine.csv) · [Calculation](checks/affine.py)

Imagine fitting a different offset and rate to each visit. Set $Y_j=c_j+i_j$. If a clock of that kind could exactly align every detector, the points $(t_j,Y_j)$ would lie on a straight line. Take a middle detector $k$ between $j$ and $h$. Its vertical distance from the line through the endpoints, with sign, is

$$
K=Y_k-(1-f)Y_j-fY_h,\qquad f=\frac{t_k-t_j}{t_h-t_j}.
$$

Changing the clock’s offset and rate leaves that distance unchanged. If the residual in every detector is at most $r$ sample widths, then $|K|\le 2r$. This also explains why checking a single difference or phase is insufficient. A whole-sample slip can preserve the fractional part.

Among the 13 comparison stars we predicted $K>2$ at AF2 between AF1 and AF8, and $K<-1.5$ at AF8 between AF2 and AF9. These inequalities held on all 1,091 and 840 usable early triples, respectively, checking the exposure gates in both products. Row 4 has no AF9. The corresponding later triples, 1,117 and 960, were all within 0.05 of zero. The interpolated charge peak did not always follow the fitted clock. In the six main fields during the original interval, four of 154 end triples missed our one-sample peak tolerance.

For the original stars we allowed the clock every advantage, fitting the best line on each visit separately. We minimized the largest angular error, using each strip’s own pitch. On the 50 early visits the smallest achievable worst error had a median of **78.51 mas**. Even the easiest visit left **7.72 mas**. On the 141 comparable later visits the median was **0.040 mas**. These are mismatches of coordinate descriptions. No star is known to have moved by that amount.

| Detectors on the original two stars | Early minimum | Early median | Later median | Later maximum |
|---|---:|---:|---:|---:|
| Usable AF2–9 | 7.719 mas | 78.506 mas | 0.040 mas | 0.237 mas |
| Also include the shorter AF1 | 94.223 mas | 106.621 mas | 0.047 mas | 0.238 mas |

To reproduce the optimum, suppose the allowed miss is $r$ mas. A pair of points permits a slope in an interval centred on $(Y_k-Y_j)/(t_k-t_j)$ with half-width $r(1/d_j+1/d_k)/(t_k-t_j)$. All slope intervals must intersect. Any slope in the intersection lets the separate intervals for the intercept overlap pairwise, so they too have a common point. The code finds the smallest $r$ for which this happens and verifies an actual line. A separate check with exact fractions gives the same rounded numbers by taking the largest over triples of $|K|/[(1-f)/d_j+1/d_k+f/d_h]$.

A clock can still be a poor **independent** reference for a position. Both come from the same observations. Moving a reported position by a quarter of a sample and its fitted time by a quarter of a TDI step leaves $D$ unchanged. A change shared by all detectors in a visit also cancels. Passing this check cannot certify the accuracy of a gravitational deflection.

## A correction table has a limit too

**No more than 18 of the 50 original early visits** can be aligned to 0.2 mas on every usable AF2–9 detector by the following generous procedure. That limit is attainable. We checked all 393 accepted detector comparisons on the two original stars. This is a separate calculation in hindsight. It uses none of the new stars.

Give every visit its own straight line in time. Also give every detector an arbitrary fixed offset, different for each telescope and row. Let the person making the table see every answer and choose the easiest subset of visits. First express the fixed offsets in sample units. Then repeat with offsets fixed in mas. Both calculations give the same ceiling.

Here is how to check it. For a pair of visits in the same telescope and row, subtract the two measurements at each shared detector. Its fixed offset cancels. The remaining differences must agree with the difference of the two clock lines. Each detector permits an interval of error, up to 0.2 mas from each visit. The [exact calculation](checks/static_fit.py) combines these intervals to prove an incompatibility or exhibits two clock lines and checks every original detector.

With offsets in sample units, **63 of 67** visit pairs in the same telescope and row are incompatible. With angular offsets, **62 of 67** are incompatible. Neither convention leaves three mutually compatible visits in any cell. In [ten of the 14 cells](data/static_fit.csv) the best possible choice is a single visit. The other four admit two each, giving $10+4\times2=18$.

This is an exact statement about fitting the recorded coordinate differences. It cannot tell us how much comes from noise, the scene, or calibration. A correction varying across the detector, with time or with source properties would be a different experiment. Fitting a static table this closely on recorded visits is also a more demanding task than estimating an average shift.

## What to do with an early image

Match the source, tangent point, transit and detector slot. Check the acquisition mask, the nominal indices and the image-only spacing before using the two tables together. In the regime studied here, we would leave the discrepant early pairs out of a precision position fit until an independent calibration explains the mismatch. Do not use the star’s own fitted time to set its origin and then present the recovered position as an independent measurement.

These results concern how the two tables combine. They do not show that the catalogue astrometry used bad early positions. None of the comparable early visits in this sample was used in Gaia’s core astrometric solution. Every comparable later visit used at least one astrometric-field detector. That difference is itself a possible explanation to investigate. On the two original stars, however, the 11 later close visits omitted from the solution still had consistent image coordinates.

[Reproduce the measurements](checks/README.md) · [Limits and order of tests](PROVENANCE.md) · [Data and references](REFERENCES.md)
