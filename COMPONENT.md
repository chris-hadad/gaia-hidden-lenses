# Can we measure a small movement in a blended image?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[The coordinate check](WINDOWS.md) · [Reproduce](checks/README.md) · [Eleven trials](data/component.csv)

**A fit can respond to a small movement and still give the wrong position.** We tested that distinction on the eleven later close visits in the first note. We knew the two stars, their estimated separation and the exact amount of brightening we added to the target. All eleven visits already had Gaia’s shared-peak warning.

Take the first later visit to #0834. We added a brightening with no change in the position of the target. The fit gave **−2.95 mas**. When we also moved the target light by +1.33 mas, it gave **−1.47 mas**. The change between fits was close to the movement we put in. The final estimate still pointed the wrong way.

## Eleven controlled changes

Replace the modelled light of the target on its original strips in three ways. First brighten it without moving it. Then use a point lens to split it into two images, once with the displacement along the scan and once in the opposite direction. Keep the observed residuals, neighbour, background and window assignment. Integrate the changed light over the samples and refit the position.

| Target | Later close visits | Median response to a change | Median absolute estimate with brightening alone | Largest such estimate in magnitude |
|---|---:|---:|---:|---:|
| #0834 | 5 | 1.109 | 1.230 mas | 2.951 mas |
| #0996 | 6 | 1.022 | 0.253 mas | 3.784 mas |

The response divides the difference between the two signed fits by the injected separation of $8/3$ mas. A value of one means the change is transmitted exactly. A constant error cancels from this ratio. With a target of 0.2 mas for the brightening-only check, just **one of eleven** estimates fell inside that interval. Each choice of sign is a separate intervention at that visit. These eleven changes do not trace a single orbit or event.

The response can look good because the same approximate profile helped generate the change and recover it. For a harder version, insert the target using the normalized profile learned from the **other** object, keeping the original star’s brightness and the fitting model. The median responses are 1.081 and 1.059. The median absolute estimates with brightening alone are 1.280 and 0.381 mas. Both stars had already been examined. This check cannot establish performance on a fresh field.

These estimates retain whatever was in the real measurements, including any motion or profile error we failed to model. There is **no known zero-displacement truth for either real star**. The experiment tests the change to an assumed reference image. The original photon noise remains, even when the inserted star is brighter. We cannot measure how often Gaia would have acquired, censored or associated the changed scene differently. The 50 early close visits failed the [registration check](WINDOWS.md) and could not supply absolute positions for this experiment.

## Fitting the strips

1. Use the [original duplicate exclusions and five-parameter reference](METHODS.md). Only late visits with projected separation at least 300 mas train the response. A window can extend beyond 300 mas from its centre. Include the neighbour in the reference model too. Require four or more usable AF2–9 strips in a visit. Use full-width ungated strips with clean acquisition and reject unavailable, truncated, saturated or otherwise compromised samples under the [exact mask](checks/profiles.py).
2. In each strip let $w$ be along scan and $z$ across scan. At sample index $i$ use $w_0+i\Delta w$ and $z_0+i v_z$, including the delivered shear $v_z$. The single binned row does not resolve the internal across-scan structure. Approximate it by 12 pixels of width 176.8 mas, with a Gaussian of standard deviation 120 mas smeared uniformly over the across-scan speed times 4.4226 s. Integrate along scan with eight Gauss–Legendre nodes per sample. The image values are in electrons. The fitted background is separate for each strip.
3. For each star and detector number learn a nonnegative mixture of integrated Gaussian profiles of standard deviation 25 mas, centred every 30 mas from −240 through +240 mas. Register on the separated fitted position and include the second star at the propagated separation with the catalogue light ratio. Alternate six times between fitting the mixture and updating per-strip light scales, restricted to 0.4–1.8. Weight by the inverse of the nonnegative part of the count plus 25 in electron units, then downweight absolute standardized residuals above 2.5 in inverse proportion. The added variance and shape are working assumptions. Real Gaia responses also depend on the telescope, CCD row, colour and observation date.
4. On a later close visit, minimize weighted squared differences for a common position change of the target and a common multiplicative change in width. Dilate around each profile’s own mean. Refit a constant background and a nonnegative amplitude per strip. Use two starting positions, zero and the median position of the largest sample. Give the fit the inserted target-to-neighbour light ratio. The fitted target is a single translated profile. Convergence from these starts gives no global guarantee.

## Inserting a physical change

Use a point lens with angular Einstein radius 4 mas, separated from its source by one Einstein radius along the scan. Its total magnification is $A=3/\sqrt 5$. The two images have light factors $(A+1)/2$ and $(A-1)/2$ at offsets $2(\sqrt 5-1)$ and $-2(\sqrt 5+1)$ mas. Their light-weighted displacement is $4/3$ mas. For the other sign reflect both offsets. For the brightening-only comparison put all $A$ at zero.

If $Y$ is a recorded strip, $P(x)$ is the fraction of target light in each bin for offset $x$ and $F$ is the fitted reference light, use

$$
Y'=Y-FP(0)+F\sum_i a_iP(x_i).
$$

The position is changed before integrating the image. No shift is added to the measured position. Both the baseline subtraction and the insertion depend on the chosen profile. The method gives a reason to keep the warning on these visits. It cannot establish a universal resolution floor or identify either candidate as a lens.

[Two different skies can also have exactly the same centre of light.](AMBIGUITY.md)
