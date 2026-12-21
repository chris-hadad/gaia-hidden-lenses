# Which parallax goes into a microlensing forecast?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Eight groups](data/conventions.csv) · [Reproduce from the forecast table](checks/README.md#repeat-the-forecast-comparison)

A foreground star about to pass close to a background star can magnify its light and displace its image. Planning a measurement requires two calculations. **How close will the stars appear? How far will gravity move the image?** The difference in their parallaxes enters both.

We checked 4,842 published predictions based on Gaia Early Data Release 3. Two simple ways of handling a missing or negative background parallax reproduce different columns of the same table remarkably well. Carrying the geometry convention into the deflection calculation decreases the nominal brighter-image shift by more than 10% in **263** cases. For **128** of those, the decrease exceeds 10% at any common positive separation.

This is a sensitivity calculation on published inputs. It does not measure a true parallax, decide which convention is more accurate, or reproduce the authors’ uncertainty intervals.

## What we compared

We used [the final GAVO table](https://dc.g-vo.org/__system__/dc_tables/show/tableinfo/plc3.data) and [Klüter et al. (2022)](https://doi.org/10.3847/1538-3881/ac4fc0). The list contains 3,791 distinct foreground identifiers and 4,818 background identifiers. It spans many more years than Gaia DR4.

When distances are poorly constrained, a fitted parallax can be negative. Such an estimate can be meaningful as a noisy measurement even though it is not a physical distance. A missing parallax poses a different problem. We compared the following rules for the **background** star, leaving the foreground parallax and mass alone.

| Background record | Forecasts | Rule R for the radius | Rule G for the geometry |
|---|---:|---|---|
| Nonnegative parallax | 2,992 | As listed | As listed |
| Negative parallax | 1,027 | Signed value | Zero |
| Missing parallax, nonzero displacement | 598 | Zero | Estimate from displacement |
| Missing parallax, zero displacement | 225 | Zero | Zero |

For all 823 rows with missing parallax, the two motion entries equal the two columns of doubled displacement from DR2 to EDR3. The reference epochs differ by half a year. Treat the doubled displacement as an estimate of annual motion in milliarcseconds per year. Following [equations 16–17](https://arxiv.org/html/2112.12152v1#S3), use $4.74 |\mu|/75$ mas as a proxy, assuming a transverse speed of 75 km/s. A zero placeholder is not evidence of a stationary star.

**Radius check.** With parallaxes in mas and mass in solar masses, set

```math
 a = \theta_E^2 = (2.854062733172987)^2\, M (\pi_L-\pi_S).
```

We used the coefficient in the authors’ [published software](https://github.com/jkluter/amlensing/blob/12b092ac7fa73e6be39e68e39a1498a29eb4210a/src/microlensing.py#L4-L18). Rule R recovers **every** listed Einstein radius to better than seven parts in one hundred million in relative terms. That is an arithmetic agreement, far more precise than the estimated masses.

**Separation check.** At each listed L2 closest-approach time, we propagated both catalogue positions from J2016.0 along great circles. We applied the parallactic displacement using 1.01 times the vector from Earth to the Sun in astronomical units, as an approximation to the observing position at the Sun–Earth L2 point. We used the JPL DE440s ephemeris. We then measured the angle between the two resulting unit vectors.

Of the 1,625 rows where the rules differ, **1,610** give a closer match to the listed L2 separation with rule G and **15** with rule R. In 1,537 the improvement exceeds 0.01 mas. The largest absolute discrepancy over *all* rows falls from 7.072 to 0.055 mas, rounded. The 15 exceptions matter. This is evidence for a pattern, not a reconstruction of the exact software run that made the table.

The authors describe an approximate parallax for missing measurements. Their published [defaults](https://github.com/jkluter/amlensing/blob/12b092ac7fa73e6be39e68e39a1498a29eb4210a/src/setup.py#L60-L76), [motion fallback](https://github.com/jkluter/amlensing/blob/12b092ac7fa73e6be39e68e39a1498a29eb4210a/src/find_closest.py#L107-L116) and [handling of negative parallax](https://github.com/jkluter/amlensing/blob/12b092ac7fa73e6be39e68e39a1498a29eb4210a/src/astrometry.py#L157-L178) suggest why apparently similar calculations could differ. We inspected the cited version. We did not run it or verify the historical execution path.

## How much the choice changes a shift

For this comparison hold the **listed** L2 separation $D$ fixed under both rules. The displacement of the brighter image away from the foreground star is

$$
 h(a,D)=\frac{\sqrt{D^2+4a}-D}{2}.
$$

The rule changes only $a$. If a revised $a$ is zero or negative, the adopted distances do not place the supposed lens in front of the source. Set those cases aside and keep the count. Four displacement estimates have this outcome. We cannot conclude that these stars are actually in the opposite order.

| Rows compared | Positive relative parallax under both rules | Shift down by over 10% | Down by over 10% at every positive separation | From at least 0.1 mas to below 0.1 mas |
|---|---:|---:|---:|---:|
| Negative background estimate | 1,027 | 134 | 59 | 56 |
| Displacement estimate | 594 | 129 | 69 | 45 |
| Unchanged | 3,217 | 0 | 0 | 0 |
| **Total** | **4,838** | **263** | **128** | **101** |

**Why the third comparison is possible without trusting the separation.** Let $r=a_G/a_R$ lie between zero and one. The identity $h=2a/(\sqrt{D^2+4a}+D)$ bounds the ratio below by $r$. Writing $`h=\sqrt{a}\,h(1,D/\sqrt{a})`$ and using that $h(1,x)$ decreases bounds it above by $\sqrt r$. Therefore

$$
 r\le h(a_G,D)/h(a_R,D)\le\sqrt r .
$$

A ratio $r<0.81$ guarantees a reduction exceeding 10% at every common positive separation. This calculation uses the same fixed mass in both formulas. It does not assert that either measured distance or mass is exact.

The published L2 brighter-image column is at least 0.1 mas for all 4,842 rows. Simply plugging the tabulated masses, parallaxes and separations into rule R puts 4,809 there. Of these, four have no physical ordering under rule G and 101 fall below 0.1, leaving 4,704. **This does not remove 105 events from the published sample.** The authors report simulated effect quantiles. A function of nominal inputs need not equal a quantile of that function. Their selection also considered photometric and Earth-based effects. We do not rerun it.

## Which peaks could fall in Gaia DR4?

The [release interval](https://arxiv.org/html/2612.06191v1) spans J2014.5624599 through Julian date 2458869.417711 in barycentric coordinate time. Of the 4,842 L2 predictions, **90** peak before, **75** inside and **4,677** after it. The 75 involve 58 different foreground identifiers. Of those 75, 23 peak during the data span used for [EDR3](https://arxiv.org/abs/2012.01533) and 52 later. All predate publication of this forecast list.

Using the listed time errors as symmetric intervals, 73 intervals lie wholly inside DR4 and 76 intersect it. One nominal peak is only about five minutes from an edge. We interpret a decimal year as a Julian year for this comparison. Closest approach can occur during an interruption, and a peak outside the interval can still leave a signal inside it. No count here establishes that Gaia distinguished the two stars.

Within the 75, only two nominal shifts decrease by more than 10%. One does so at every separation. All 75 remain above 0.1 mas in both nominal comparisons. **The full-list sensitivity result is therefore mainly relevant outside this observing interval.**

No new observations were used. Resolving a physical lens requires checking the counterpart, source motion, mass, window response and calibration against independent evidence. Even a forecast with perfectly known direction has a [light and motion ambiguity](PASSAGE.md).

[Source terms and credits](REFERENCES.md) · [Method history](PROVENANCE.md)
