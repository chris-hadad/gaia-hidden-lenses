# What is one comparison between surveys worth?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**The repeated observations help, but even perfect knowledge of all the relative offsets they connect cannot reach the goal.** A single new measurement between disconnected groups can. In this experiment, at a precision of 0.072 magnitude, **exactly two of 190 possible pairs** suffice. We used the measurement design to forecast power. We did not fit any observed distances.

[The measurement](REPEATS.md) · [Why two rivals matter](CALIBRATION-PRICE.md) · [The test](SURVEY-TEST.md) · [Precision and checks](SURVEY-PRECISION.md) · [Reproduction](checks/README.md#checking-the-survey-comparison)

[Explore the 190 choices offline](surveys.html) · [Source credits](REFERENCES.md#survey-calibration-and-repeated-candidates)

## What counts as success?

Suppose one particular dark energy density rises and then falls as we look further back in time. The test should recognize this turn at least 80% of the time, with at most 5% false alarms for **every** smooth positive density that only rises or only falls. Constant densities count as rivals. Allow any present expansion rate and arbitrarily steep changes. A guarantee is a lower bound on the worst power across the allowed calibration shifts on the turning history. An upper bound limits what any test could guarantee. The gap between the two describes our uncertainty about the optimum.

Use 2,884 rows of the unanchored Unite supernova design, 13 acoustic ratios, a fixed 147 Mpc ruler and an independent measurement of the matter coefficient with standard deviation 0.00225. Use the complete correlated supernova error matrix, with independent measurement blocks unless specified. In addition, allow **any constant shift in standardized brightness for each of 20 anonymous survey labels**. A label is a grouping convention here. Its physical adequacy is unverified. We did not fit measured brightness or acoustic distances.

## What repeats buy

| What a test can use with free survey offsets | Guaranteed power | Ceiling |
|---|---:|---:|
| All 2,884 rows | 77.81% | 78.07% |
| First eligible observation per candidate key | 77.37% | 77.64% |
| One arithmetic average per key | 76.91% | 77.78% |
| Discard every candidate measured more than once | 76.91% | 77.18% |
| Decorrelated averages alone | — | 77.35% |
| All rows plus exact knowledge of all repeat-linked differences | 77.81% | 78.92% |
| All rows with the wrong, diagonal noise model | 80.07% | 80.77% |

The full measurement beats the first-per-key rule by **at least 0.17 and less than 0.70 percentage point** in optimal guaranteed power. It beats even simple averages by at least 0.03 point. The average retains the observations with no repeat intact. That explains its conservative lower entry. The full test can ignore a perfect extra measurement. Every other claim about losing power compares a lower bound on the richer measurement with an upper bound on the poorer one.

The 111 repeated keys yield 142 linearly independent differences. Those differences carry no distance signal at the reported positions. They constrain the relative label levels. Subtract from the averages the noise predictable from the differences, **also transforming the offset response**. The resulting averages and differences have independent errors. Discard the differences at that point and even the best test is capped below 77.35%. Putting this pure calibration information back adds at least **0.46 percentage point** to the optimum. Merely deleting the second and later observations is a different operation.

The apparent paradox is instructive. Simple averages can retain part of the calibration information through the way different groups enter them. The decorrelated averages have lower noise but a different sensitivity to the offsets. Neither comparison treats pairs as independent draws. Pretending all the original rows were independent would turn a failure into an apparent success.

## Where to add a measurement

Twelve survey labels belong to one connected set. Eight have no link through repeated candidates. Even letting us know the exact difference between every two offsets in that connected set gives the 78.92% ceiling above. This also rules out rescuing the design with any number of independent, noisy readings of those same differences. It does not rule out collecting more supernovae, recalibrating the original noise or measuring a different quantity.

Now add **one** independent, unbiased Gaussian reading of the difference in standardized offsets between two labels. Each pair defines a separate experiment selected before looking at outcomes. With 20 labels there are 190 possibilities. No trial chooses the best result after measuring the sky.

* With a 0.072 mag standard deviation, two pairs have a test guaranteeing at least **80.013%**. The other 188 have ceilings below **79.991%**. The two passing pairs each connect different components. Neither is identified by name here. Membership stays local to the calculation.
* With 0.073 mag, at least one pair still works. With 0.080 mag, every pair fails. For a single more general measurement of a difference between two weighted average levels, 0.074 mag suffices and 0.082 mag fails even with the most favorable weights. These are brackets, not exact thresholds.
* The 0.072 example emerged during the precision study. Its narrow margins are real within the stated numerical assumptions. They are much too small to absorb uncontrolled measurement errors. For a less marginal example, one pair at 0.050 mag can guarantee at least **81.53%**.

A measurement here would have to track the **difference left after standardization**, on the same scale, independently of the existing data. A catalogue zero point, two filter calibrations, two observations of a common object or the difference of residual means relative to a fitted cosmology need not have this property.

## Bounding offsets directly

Keep the arbitrary common brightness level but limit each additional label shift to either sign within a stated radius. This radius applies separately to the turn and to every rival. It is an extra bias allowance **outside** the retained error model, not another charge for known calibration noise.

| Maximum magnitude shift per label per side | Guaranteed power | Ceiling if informative |
|---|---:|---:|
| 0.004 | 91.91% | — |
| 0.010 | 81.58% | 82.08% |
| 0.0107 | 80.06% | — |
| 0.01105 | — | 79.96% |

The shift that changes the decision lies in a narrow range under this convention. A 0.010 allowance permits two labels to differ by as much as 0.020 on one side of the test. This experiment supplies no empirical bound on their actual shifts.

## What else changes the answer?

* **Redshift.** With free offsets the 2,566 rows above 0.0233 give 76.08–76.35%. The 2,197 above 0.10 give 61.04–62.89%. Keeping the intervening 369 adds at least 13.19 points to the optimum. They still help when offsets float. Keeping only rows below 0.85 caps power at 77.74%.
* **What is free.** A [single jump through 0.10](UNBINNED.md) allowed 81.1–82.5%. Twenty arbitrary survey offsets instead give the 77.81–78.07% bracket. Letting both move drops the ceiling to 70.19%. Four groups straddle the jump. The former three contrasts do not cancel the new nuisance.
* **Matter and ruler.** Remove the separate matter reading and ceilings fall to 12.21% over the wider range and 37.52% over the narrower one. With the reading but using the paper's acoustic errors the ceiling is 78.53%. With two correlated density readings and a varying ruler the ceilings are 79.52% for release errors and 79.90% for paper errors. All other calibrated comparisons protect both ranges.
* **Dependence.** Correlating the lowest acoustic volume with one nearby-minus-middle brightness contrast gives ceilings of 78.31%, 77.92%, 78.36% and 80.79% at correlations −0.80, −0.20, +0.20 and +0.80, respectively. The last ceiling leaves the goal open. No such correlation was inferred.

[Full numerical scope](SURVEY-PRECISION.md) · [Source credits and limits](REFERENCES.md#survey-calibration-and-repeated-candidates). These are conditional forecasts with a fixed target, common Gaussian covariance, one specified matter split and point responses. They cannot establish that dark energy turned, that the required calibration exists or that the surveys respond uniformly to these histories.
