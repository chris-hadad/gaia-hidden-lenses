# Can Gaia distinguish two masses if the source is a binary?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Exact mathematical example](ANNUAL.md) · [What perfect scans identify](CONTINUOUS.md) · [Scope of reproduction](checks/README.md#check-the-annual-orbit-example)

**Two models with lenses of 5.23 and 8.00 solar masses fit the same 93 brightnesses and 89 scan positions of an already published event.** They give the background star the same distance and the same orbital velocity along the line of sight. The direction of its orbit on the sky differs.

This tests the sensitivity of a mass inference to assumptions about the source. We found no independent evidence for a companion. We have not estimated how often such systems occur or how much probability to assign to either fit. **We do not change the published black-hole classification.**

## What was known

For GaiaDR4-ULENS-0826, [Kaczmarek et al. (2026)](https://arxiv.org/html/2612.06217v1#S4.SS2) report a lens mass of $5.44^{+0.82}_{-0.70}$ solar masses. They fit the brightening together with shifts in the image, consider light from the lens and examine contamination. The earlier [Gaia catalogue paper](https://arxiv.org/abs/2612.04044) gave a much wider mass interval.

We used some of the same Gaia measurements. We had already investigated this case. Our starting point is a joint fit with an unblended single source and a dark lens. The best of our tested solutions has angular scale 4.756 milliarcseconds (mas), crossing time 108.30 days and microlensing parallax 0.11175. Together these imply a reference mass of 5.226 solar masses. The authors' result is a posterior estimate. Our number is a fitted reference for comparing explicitly specified alternatives. We use no catalogue parallax prior derived from the same photons.

## An orbit the velocity alone cannot identify

Suppose a faint companion causes the bright star to orbit their common centre. Turn the orbit about our line of sight. This changes the path across the sky while leaving both stars' motion toward and away from us unchanged. We required the two models to share the source system's ordinary position and proper motion, parallax, component masses, period, eccentricity, inclination, phase and orientation of closest approach within the orbit. Only its angle around the line of sight can differ. The lenses may have different paths and distances.

| Quantity | First model | Second model |
|---|---:|---:|
| Lens mass in solar units | 5.226 | 8.000 |
| Lens distance in kiloparsecs | 1.317 | 1.778 |
| Angular Einstein radius in mas | 4.890 | 4.878 |
| Microlensing parallax | 0.11490 | 0.07487 |
| Source distance in kiloparsecs | 5.072 | 5.072 |
| Primary's radial velocity semiamplitude in km/s | 6.994 | 6.994 |
| Joint squared residual cost | 147.77 | 149.31 |

Here the orbit turns by **69.3 degrees** between solutions. Its period is 0.994 years, inclination 30 degrees and eccentricity 0.200. The primary has 1.5 solar masses, the companion 0.8. The projected orbit changes both the magnification and the source's position before deflection. We fit the two models together, encouraging a small distance between their predictions as well as small residuals. They were selected after examining the main fits.

The light check uses an illustrative F1-like dwarf with radius 1.68 solar radii. At the assumed distance the observed brightness and median colour would require about 2.30 magnitudes of G extinction and 1.28 magnitudes of reddening in blue minus red. We included a model white dwarf at 8,000 K, with about 0.0051% of the combined unlensed G light. The scores above include the effects of both lensed components, a uniform disk for the primary, orbital light travel, perspective at zero systemic radial speed and an illustrative change in flux from the primary's velocity. The single-source comparison on the same scale costs 150.57.

The [stellar templates and cooling models](REFERENCES.md#annual-motion-and-mass) are consistency examples. They do not establish an actual stellar type, atmosphere, dust law, cooling age or history through binary evolution. The expression “same radial velocity” refers to the orbital velocities of the components. A spectrum can also reveal temperature, surface gravity, a second set of lines or a changing light mixture.

How likely is such a binary? [Yamaguchi, El-Badry & Shahaf](https://arxiv.org/abs/2505.14786) infer that about 0.4% of solar-type stars have white-dwarf companions with periods between 100 and 1,000 days. Only a fraction of those systems would give the orientation and orbital parameters considered here. That population is different from a selected, magnified source with an uncertain stellar type. We cannot transfer the percentage to this event. A good fit in a narrow range of orbits can have very little weight after averaging over plausible systems.

## How different are the predictions?

Measure distance in units of the noise assumed for this particular comparison. For two mean measurement vectors $\mu_1,\mu_2$ and the same covariance $V$ define

$$
 D^2=(\mu_2-\mu_1)^T V^{-1}(\mu_2-\mu_1).
$$

The brightnesses contribute 0.66279 and the positions 1.00580 to $D^2$. Thus **$D=1.292$**. Omitting the four brightnesses whose spacecraft position had to be estimated changes this by less than 0.0001. Removing each entire scan group in turn gives distances from 1.201 to 1.292. The largest change in one scan between the models is 0.104 mas.

With Gaussian errors, the projection along the whitened mean difference has unit variance and means $D$ apart. It contains the entire likelihood ratio for these two fixed alternatives. The best test at a 5% false alarm rate has power $\Phi(D-\Phi^{-1}(.95))$, about **36%**. Here $\Phi$ is the standard normal distribution function.

The two masses have disjoint ranges of answers within 20% of each. Any estimate correct within 20% therefore gives a correct decision between the two hypotheses. Even the optimal equal-prior decision succeeds only $`\Phi(D/2)=74.08\%`$ of the time on average. No method can guarantee higher accuracy in **both** worlds using this experiment. [Repeat the arithmetic](checks/annual.py).

This is a statement about repeated measurements of either of two specified skies on a fixed design. It is **not** the probability that the published estimate is correct, a survey error rate, or evidence that those skies have equal prior odds. Distributions of orbital parameters, selection into the catalogue, detector errors and other measurements could matter a great deal.

## Could the mass instead fall below three?

In our unblended model, fixing the mass at 2.99 without a source orbit adds 14.76 to the squared residual cost. Allowing a dark companion with up to 1.4 solar masses and eccentricity up to 0.85 removes that penalty in a fit that reaches both limits. A separate fit with light from a moving neighbour also weakens the apparent restriction. The latter requires assumptions about how much light enters the measurement.

We looked for one example that both changed the cost by at most one upward and had $D<2.4865$, the 80% power boundary in the comparison above. An exploratory 2.99 example with an F8-like primary and a 1.30-solar-mass compact companion gives a cost increase of 0.90 and $D=2.43$. This orbit has period 1.060 years, eccentricity 0.60 and radial velocity semiamplitude 25.3 km/s. Its assumed extinction-to-reddening ratio is at the low end of our tests. It clears both numerical benchmarks only narrowly. Using the measurements retained by the main astrometric solution instead raises the cost increase to 1.33 and $D$ to 2.52. The example does not establish a lighter object.

**The orbits did not predict omitted visits better.** We divided 43 groups of visits chronologically into five interleaved folds and refitted on the other four. Summed prediction costs were 185.4 for a free mass with a single source and 216.9, 200.7 and 208.9 for orbital fits with masses 2.99, 4.352 and 6.528. These are internal checks with known timing and selected data. They do not directly compare the two special rotated models in the table.

In 64 simulations from the fitted single-star reference, a limited search for an orbit with a 2.99 lens reduced the cost in 47 trials and by more than nine in six. With additional correlated errors ignored in the fit, the latter count rose to 33. The corresponding counts above nine for two planted orbital alternatives were 20 and 43. The simulations reuse the recorded sampling and errors and do not reproduce the original survey selection. They illustrate the danger of treating a better fit as the discovery of an orbit.

## What could distinguish the tilted pair?

At a second instrument with its own zero point, proper motion and parallax fit, eight hypothetical two-coordinate observations a quarter-year apart would need independent errors of about **0.05 mas per coordinate** to reach 80% power when combined with the Gaia example. We projected the difference off those five fitted terms. Across 16 starting phases the required error ranged from 0.046 to 0.052 mas. With a visit exactly one year apart each time, the requirement tightened to below 0.00066 mas. Nearly repeating the orbital phase leaves little beyond an ordinary fitted path.

This is an optimistic calculation with fixed alternatives, Earth as the observer, a new two-year sequence starting roughly eleven years after J2017.5, point sources and no independent demonstration of precision or visibility. It does not allow for uncertainty in the inferred period, a fresh fit of competing orbits or a real scheduling constraint. The actual need could be greater.

## Measurement details and limits of reproduction

* Start with 101 astrometric transit records and 99 matching photometric records. Remove four possible window overlaps and two early records in both channels. The earlier overlap screen checks nearby acquisition times and detector positions in the same row of either telescope. Require at least five usable detector positions per accepted scan. That leaves 89 positions from 788 detector readings, 89 matching G rates, four further G rates and two records with neither usable measurement. A separate published instrument check, GaiaDR4-ULENS-0015, gives 0.945 mas at the fixed catalogue light-curve shape, against the published 1.033 ± 0.105 mas.
* Use the [ESA local-plane conventions](REFERENCES.md#coordinates-timing-and-scanning). Positions are one-dimensional. Add the travel-time correction once to the astrometry. G times are already barycentric. Recover observer position from the two parallax factors and the delay. Advance the measured offset from Earth within each transit. Use the archived commanded scanning law on light-only visits as a scenario. Refit with those visits removed.
* Use a robust within-visit position with a transition at three quoted errors. Add in quadrature a 0.04 mas visit term, 0.03 mas shared by groups linked across gaps up to 0.35 days and 0.02 mas shared at 60 days. Use the [CU5 G correction](REFERENCES.md#gaia-data) once. Separate light and position errors in the reference calculation. Compare other reductions, stricter masks and shared shocks. The unmodified inverse-variance position fit gives a very poor cost above 4,300. A large discordant detector reading can dominate an entire visit. Similar predictions under that reduction do not imply adequate fits.
* Compare both signs of the impact parameter. Fit absolute motion and the light curves jointly. Search 18 initial orbital periods from 0.18 to 8 years, then refine selected periods freely. Recheck against direct calculations of both image positions. Later paired, colour and velocity tests have different restrictions. Some nonlinear solves failed, including competitive starts. No global exclusion follows.
* [Reproduction boundary](PROVENANCE.md#seventh-edition-16-december-2026-utc). The release includes the synthetic example and the arithmetic from the reported distance components. The individual measurements, overlap decisions and private fit records are not distributed. Readers cannot reconstruct the event fits from this repository alone.
