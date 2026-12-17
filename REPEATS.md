# Repeated candidates and offset information

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Result](SURVEYS.md) · [Source conditions](REFERENCES.md#survey-calibration-and-repeated-candidates) · [Geometric checks](checks/surveys/geometry.py) · [Fixed-pair decomposition](checks/surveys/repeat_value.py)

## What is observed in the forecast?

Use the [unanchored design](UNITE.md) with exactly the same two files and physical conventions. The only additional field is **equality of the survey token**. The [two text readers](checks/surveys/equality.py) compare the entire partition in file order, one by fixed spans and byte-key equality, one by token boundaries and sorted runs. Both verify the complete layout before conversion. Only the corrected and heliocentric redshifts become numbers. The two [precision readers](checks/surveys/readers.py) reconstruct the entire upper triangle, one by indices and one by row lengths. The independent acoustic order check reverses the final two coordinates on both axes. No object list or measured brightness enters the forecast.

All 2,884 rows passed, with 2,742 distinct candidate keys and 2,647 distinct corrected redshifts. Each of the 175 within-key pairs agrees on both frames. The frames differ on 2,879 rows. A repeated key and a repeated value of redshift are different relations. The release cannot establish every physical identity here. An intermediate subtraction in the published cuts table still leaves 100 unaccounted for. We use the final released sample. Selection, standardization and velocity corrections were not recomputed.

| Mask | Rows | Keys | Groups | Groups spanning 0.10 | Rank from repeat differences | Relative shape rank |
|---|---:|---:|---:|---:|---:|---:|
| Original | 2,884 | 2,742 | 20 | 4 | 11 | 2,643 |
| Above 0.0233 | 2,566 | 2,515 | 20 | 4 | 8 | 2,435 |
| Above 0.10 | 2,197 | 2,197 | 8 | 0 | 0 | 2,139 |
| Below 0.85 | 2,788 | 2,646 | 18 | 4 | 11 | 2,549 |
| First eligible per key | 2,742 | 2,742 | 20 | 4 | 0 | 2,642 |

No redshift cut splits a repeated key. Perturbing a position by half its final printed unit changes none of the nominal memberships. The first-per-key control intentionally splits 111. We verified all masks before reordering. Group sizes span 1–1,549. One singleton has no internal brightness contrast. Overlap in redshift range occurs for 116 label pairs. Only 23 pairs have direct same-key links. Fifty pairs overlap in range despite belonging to different repeat components. No rule equates similar redshifts with identical objects.

## Removing a nuisance without fixing a reference survey

Let $X$ be the row-by-label indicator matrix, $C$ the covariance of standardized magnitudes, $P=C^{-1}$ and $d$ a mean difference. With unbounded shifts choose $b$ to minimize the following quantity.

```math
(d+Xb)^tP(d+Xb), \qquad b=-(X^tPX)^{-1}X^tPd .
```

The remaining quadratic form uses $P-PX(X^tPX)^{-1}X^tP$. Equivalently whiten and remove the entire range of the whitened $X$. A third calculation picks independent reference rows and subtracts their predicted levels from each remaining row. The difference matrix $T$ contains an identity on the other rows and satisfies $TX=0$. It therefore has exactly the required kernel. Whiten $Td$ with $TCT^t$. Any of these implementations gives the same distance. A common intercept is already present. A step through 0.10 adds one column precisely when some group spans the cutoff. Here the ranks are 20 and 21 before removing offsets from 2,884 dimensions. The smallest scaled singular values after whitening exceed 0.63 and 0.20 respectively.

Make each cut by retaining the selected **covariance** submatrix. Equivalently take the Schur complement of the omitted block of precision. Simply slicing precision conditions on omitted noise. At the 0.10 cut the difference exceeds 247 in maximum absolute row sum. The correct covariance checks on all masks have residuals below $10^{-10}$ before numerical padding. Replacing the entire covariance by its diagonal is a separate wrong-law control.

### How many relative shapes remain?

Write $E$ for the matrix copying a value at each unique corrected redshift to all rows at that redshift. Put one edge per row between its redshift and its label. A vector lies in both column spaces exactly when its row values agree throughout each connected component. Thus the shape dimension after offset removal is the number of different redshifts minus this component count. The full graph has four components. Whitening is invertible, so the result holds with dense correlated errors. As in the [independent bump construction](COMPRESSION.md), either strict sign class gives a full-dimensional neighborhood of log integrals at finitely many distinct positions. This is a statement about the span of the possible means. A few selected scores can still work very well for one test.

Using redshift ties as calibration links would shrink nine actual repeat components to four. That would attribute the assumed equality of the cosmological predictions to common events. We keep the two graphs separate. Conversely, declaring every extra occurrence to have its own free offset is equivalent to retaining only the first eligible occurrence. Minimizing over the extra shifts produces exactly the Schur complement for the retained rows. [Independent controls](checks/surveys/test_projection.py) include both errors.

## What can the repeats calibrate?

Let $H$ copy one value per candidate key. For each key keep its first row as root and subtract it from every other member. Write $D$ for these differences and $A=(H^tH)^{-1}H^t$ for simple averages. The transformation $(A,D)$ is invertible. A group of four contributes three linearly independent differences even though it has six pairs. The 175 pairs give 142 independent coordinates and 33 redundant ones. Independence here is linear. The errors remain correlated.

All within-key pairs here cross labels. Form the label graph by joining every pair within the same key. The matrix $DX$ has a null vector for each component, constant there. There are 12 linked labels and 8 isolates, so its rank is 11. Define

```math
 U=DCD^t,\quad B=ACD^tU^{-1},\quad
 F=(DX)^t U^{-1}DX .
```

For any two labels in the same component, write $v$ for the difference of their unit vectors. The minimum variance of a linear unbiased estimate of their relative offset from these differences alone is $v^tF^+v$. This follows by whitening with $U$ and solving the minimum-norm equation for the weights. A contrast outside the range of $F$ is unidentified. Including all pairs with their singular covariance gives the same $F$. Treating them as independent gives about **1.50 times** its trace. This trace ratio is a diagnostic of the accounting error, not a universal multiplier on precision.

Of 190 relative levels, 66 are estimable by this route and 124 are not. Their finite standard deviations span **0.03343–0.32436 mag**, with median 0.11441. The ones above 0.0233 span 0.03712–0.19876. No difference from repeats survives above 0.10. The same-key median correlation in the original law is 0.3031. Cyclically shifting the two noise axes by one row changes it to 0.0079 and reduces the number above 0.20 from 124 to 26. This tests the order but cannot authenticate the producer's entire assignment.

## Keeping all the covariance

Subtract the predictable noise to get $R=A-BD$. Then $RH=1$ in the sense of an identity matrix, $RCD^t=0$, and

```math
 RCR^t=ACA^t-BUB^t,\qquad R=(H^t P H)^{-1}H^tP .
```

For the second identity, the displayed right side also maps $H$ to the identity and is uncorrelated with $D$. The difference of the two maps annihilates $H$, hence is a linear combination of the rows of $D$ and must vanish because $U$ is positive definite. Gaussian noise makes the two blocks independent. **Transform the calibration response to $RX$ as well.** Treating the original averages and the differences as independent would give a different experiment.

Both $AX$ and $RX$ have full column rank here. That can fail for completely paired samples. We verify a nonsingular minor of $H^tX$ and of $H^tPX$ independently of the floating singular values. Index choices come from numerical QR. Each check sums binary inputs as exact fractions and reduces modulo the prime 2,147,483,647. The nonzero determinants prove full rank. A small singular direction cannot be dropped merely because an offset along it would have to be large.

For a fixed pair the optimal shift without the difference block is $b_0$ and with it is $b_1$. Put $J=(RX)^t(RCR^t)^{-1}RX$. The increase in squared distance on adding the differences is exactly

```math
 b_1^t F b_1 + (b_1-b_0)^t J (b_1-b_0).
```

Complete the square in the first block. The first term is separation on the differences themselves. The second is the extra cost on the remaining measurements when the rival readjusts its offsets.

| Supernova part of squared separation for one fixed pair of rivals | Rising | Falling |
|---|---:|---:|
| First eligible row per key | 0.56360 | 6.26478 |
| Simple averages | 0.56563 | 6.29584 |
| Decorrelated averages | 0.56221 | 6.20237 |
| Direct contribution on differences | 0.00278 | 0.07208 |
| Cost of refitting the remaining means | 0.00259 | 0.08626 |
| Full law | 0.56758 | 6.36070 |
| Known within-component differences | 0.57830 | 6.55448 |

The direct and refitting contributions are added to **decorrelated** averages. For example, 0.07208 plus 0.08626 gives about 0.15833 before rounding. The other blocks contribute 9.36661 and 0.25539 respectively. With only a common brightness level the independent difference block carries no signal or offset information at all. The full measurement still improves on simple averages because of its correlated errors. The [power comparison](SURVEYS.md) refits rivals and tests separately. A change in distance for this pair alone does not establish a change in optimal power.
