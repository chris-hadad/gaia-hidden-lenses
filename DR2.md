# Two uses of parallax in the earlier forecasts

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[EDR3 comparison](FORECASTS.md) · [Reproduction](checks/README.md) · [Sources](REFERENCES.md)

Parallax affects both **how closely** two stars pass on the sky and **how far** gravity moves the brighter image. We checked those two uses in the [GAVO forecast catalogue based on Gaia DR2](https://dc.g-vo.org/__system__/dc_tables/show/tableinfo/plc2.data).

**One numerical convention reproduces every listed Einstein radius. Another fits most of the affected closest separations better.** In the older table the practical effect is small for most rows. At the same listed Earth separation, using the geometry convention for the radius as well increases 62 of 3,914 nominal shifts by over 1%. None changes sides of 0.1 milliarcseconds (mas).

## Start from the radius

The catalogue gives the mass $M$ in solar units, the two parallaxes in degrees and the Einstein radius $\theta_E$ in mas. Convert degrees to mas by multiplying by 3,600,000. Invert the point-lens scale to find the effective source parallax

$$
 p_{\rm inferred}=\pi_L-\frac{\theta_E^2}{(2.854062733172987)^2 M}.
$$

We used the numerical constant from the [later published calculation](REFERENCES.md#forecasts-and-orbital-calculations). The comparison is an arithmetic reconstruction. It does not establish which software produced the older table.

The [DR2 paper, §3.2](https://arxiv.org/pdf/1807.11077#page=4) discusses a parallax zero point of −0.029 mas and missing motions. On inversion, the sign in the inferred **radius** convention for missing values is positive. Here are the rules we checked. Values refer to the background star in mas. Use the listed foreground parallax throughout.

| Source parallax | Rows | Radius convention | Geometry convention | Earth distance closer under geometry rule |
|---|---:|---:|---:|---:|
| Missing | 1,060 | +0.029 | −0.029 | 1,047 |
| Below −0.029 | 703 | +0.029 | 0 | 679 |
| From −0.029 to below zero | 48 | Listed | Listed | Same |
| Nonnegative | 2,103 | Listed | Listed | Same |

The maximum difference between the inferred source parallax and the radius convention is below **0.000047 mas**. Computing the radius forward gives a relative discrepancy below one part in ten million in all 3,914 rows. This level of agreement is about numerical precision in the table. It gives no such precision for a star's distance or mass.

## Check the paths

The DR2 motions are in degrees per year. Use the east component with the Gaia cosine factor already included. For the 1,060 rows with missing parallax both source motions are missing too. Set both to zero in this check. It is an assumption.

Propagate the two directions along great circles from J2015.5, with the Sun's geocentric position from DE440s for the parallax terms. Use 1.01 times that vector for the Sun–Earth L2 approximation. At each reported closest time compare the angular separation with the table.

* **Earth.** Among 1,763 rows with different conventions, 1,726 match more closely using the geometry rule. The absolute discrepancy falls by over .01 mas in 1,541 cases and rises by over .01 mas in eight.
* **L2.** The corresponding counts are 1,727, 1,548 and eight. The largest absolute discrepancy across **all** rows is below .048 mas in either geometry check.

We identified these numerical patterns after looking at the discrepancies. Recomputing a separation at a given date does not test whether the date is a global minimum or whether the reported errors cover it.

## What changes in the predicted displacement?

Hold the listed separation $r$ fixed and use the brighter-image shift

$$
 h=\frac{\sqrt{r^2+4\theta_E^2}-r}{2}.
$$

With the tabular radius, this reproduces the listed shifts to within two parts in ten million for both observers. Changing the source parallax in the radius from the third to the fourth column of the table above increases the nominal shift by more than 1% for 57 missing values and five of the more negative values at each observer. The largest relative increase is about 3.23%. The greatest absolute change is less than .044 mas. These changes differ even in **sign** from the [larger sensitivity in the EDR3 catalogue](FORECASTS.md), which uses other conventions.

We did not try to revise catalogue membership or establish a better physical parallax. The scheduling calculations used their separately specified input conventions.

## Two catalogues do not provide two independent measurements

There are 2,875 foreground identifiers and 3,882 background identifiers in the DR2 table. Counting rows with the same **ordered pair of integers** in the EDR3 list gives 2,555. The meaning of an identifier can change across Gaia releases. This count alone establishes neither a reliable match nor the absence of a star. The forecast comparisons in the later paper include different samples and an external neighbourhood catalogue. We do not try to reproduce their count by changing match rules.

[Run both catalogue checks](checks/README.md) · [What a wrong observing season can cost](SEASONS.md)
