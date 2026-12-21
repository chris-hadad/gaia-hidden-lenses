# How much can an unseen source companion change a lens mass?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Previous pair of models](SENSITIVITY.md) · [Try the comparison](weights.html) · [Repeat the calculation](checks/README.md#how-much-does-an-orbit-change-the-estimate)

## From two fits to a distribution of orbits

A gravitational lens changes both the brightness and the apparent position of a star behind it. The observer’s changing vantage point helps measure the lens mass. If the background star orbits a companion, some of that motion can look like a shift caused by the observer.

In a [previous comparison](SENSITIVITY.md) two models with lens masses of 5.23 and 8 solar masses fit remarkably similar light and position measurements. They even gave the same orbital velocity along the line of sight. We picked them specifically to challenge the measurement. A small set of very convincing orbits can receive very little weight when we average over the orbits that could have occurred.

The example here is **GaiaDR4-ULENS-0826**, already studied by the Gaia team and by [Kaczmarek and colleagues](https://arxiv.org/html/2612.06217v1#S4.SS2). Their joint analysis reports a lens mass of 5.44 solar masses, with 16th and 84th percentiles of 4.74 and 6.26. We used their central value to define a question about precision. We did not use that estimate as an extra measurement.

We ask two questions about the probability distribution of the lens mass.

1. How much lies **outside 4.352 to 6.528 solar masses**, the range within 20% of 5.44?
2. How much lies **below three solar masses**?

A change of five percentage points is a decision scale chosen for this exercise. The second threshold is useful for discussing the lower tail. It does not define a black hole.

## What changed

The first two columns below give probabilities **conditional on a model**. The last two combine those models. The full period law covers 100 to 1,000 days. The near-year calculation restricts this same law to periods within 1.5% of one year.

| Model for the stars and periods | Single source | Binary source | Starting with 10% binary probability | Prior for a five-point change |
|---|---:|---:|---:|---:|
| Physical constraints, full range | 24.4% | 36.0% | 25.2% | 52% |
| Physical constraints, near one year | 24.4% | 45.5% | 27.3% | 18% |
| Broad logarithmic priors, full range | 21.8% | 24.9% | 22.1% | Never in this calculation |
| Broad logarithmic priors, near one year | 21.8% | 30.4% | 22.8% | 55% |

These are central numerical estimates for the probability **outside** the mass interval. [Move the starting probability](weights.html) to see the full curves. The underlying numerical tests and the assumptions about the stars are different kinds of uncertainty.

![Changes in the two period models as the prior binary probability runs from zero to one. The physical model crosses five points earlier than the logarithmic model.](weights.png)

**How close is the decision?** The two main methods give a numerical range for the five-point crossing of 47.1–57.3% in the full physical model and 15.4–19.3% in the near-year case. The corresponding near-year range with logarithmic priors is 47.8–57.0%. For the wider logarithmic model, the all-binary increase is 2.63–3.42 points in the main numerical checks. Including the [noisier probe](#what-counts-as-numerically-resolved) would fail the full physical model’s evidence precision test and leave a crossing open near 98.5% or higher in the full logarithmic model.

* At a starting chance of **0.4%** the full physical model gives an increase of **0.033 point**, with a numerical range of 0.030–0.036.
* At **10%** the increase is **0.85 point** (0.76–0.94). The measurements reduce the chance of this type of binary from 10% to 7.3% under these assumptions. The near-year case gives a 2.92 point increase (2.73–3.26).
* At **50%** the full physical model gives **4.82 points** (4.32–5.29). We cannot settle the five-point question there. At **75%** it gives **7.91 points** (7.06–8.65), clearing the threshold. The pure binary endpoint is higher still, but its numerical range of 10.34–12.68 points misses our one-point precision test.

These ranges check the integration. They do not include uncertainty in the stellar population, aperture or detector calibration.

**Most of the change is toward a heavier lens.** In the physical calculation, going from a single source to the full binary model raises the probability above 6.528 solar masses from 18.8% to 31.7%. The probability below 4.352 falls from 5.6% to 4.3%.

**The smaller-mass question has a different answer.** Under both main assumptions and in the near-year comparisons, the central estimates below three solar masses are less than 0.02% even when all sources are in the specified binaries. The two numerical methods can differ greatly in relative terms in this tiny tail. We would not rely on the last digits, or even the direction of a tiny change. Neither method supports a five-point change under these assumptions. These are not calibrated probabilities of the lens being a particular kind of object.

**Annual motion matters, but it does not explain everything.** The near-year interval contains only 1.18% of the binary period distribution we started with. After using the observations, it holds about 2.4% of the weight in the wider physical binary model. Removing the entire interval still leaves most of the increase in the upper mass tail. Concentrating *all* systems there is a large change of assumptions.

### What if we change the observations or the light entering the telescope?

These are additional checks on the same event under the physical assumptions. In **each row** the single and binary models use the same observations and errors. The binary column uses the full 100–1,000 day period distribution. The change starts with a 10% chance of this companion.

| Observation model | Single outside | Binary outside | Change in percentage points |
|---|---:|---:|---:|
| Main calculation | 24.4% | 36.0% | +0.85 |
| Drop four brightnesses without a matching position | 25.5% | 37.3% | +0.88 |
| Attribute 5% of baseline light to a moving foreground star | 39.3% | 50.6% | +0.93 |
| Attribute 2% of baseline light to the lens | 25.9% | 38.0% | +0.92 |
| Increase the assumed shared disturbances | 39.4% | 46.0% | +0.46 |

The starting probability of lying outside the mass interval can change by **about 15 points** just by changing the assumed light or noise. That is much larger than the change from introducing a 10% chance of orbital motion in any of these rows. We did not establish that a neighbour is present or that the largest disturbances are typical. The foreground example assumes a close alignment, with normally distributed initial offsets of scale 10 milliarcseconds in each coordinate. We used both numerical methods for the first three rows. The last two are exploratory. We did not compare likelihoods across different sets of observations.

**Other companions.** We also tried circular orbits, a wider period law, a dim star, a heavier white dwarf close to a year, and dark companions of 1.4 or 5 solar masses. A 1.3 solar mass white dwarf confined to 0.94–1.06 year orbits gave a central increase of 3.9 points at a 10% starting probability. These checks have only one numerical method and their separate single-source estimate failed a weight test. With the five-solar-mass companion a single draw carried more than 6% of the estimated binary evidence. Two other checks that removed suspect measurements also failed the weight test. We cannot use those runs to set a limit on all possible companions.

## How the odds work

Let $u$ be the probability of a chosen mass range if the source is a single star. Let $v$ be its probability if the source has the specified companion. Both quantities use the observations. Let $R$ be the likelihood of those observations averaged over the binary model’s prior, divided by the corresponding average for the single model. Thus $R=1$ leaves the odds between the models unchanged.

Suppose that before using the brightnesses and positions, we give the binary model probability $p$ and the single model probability $1-p$. The probability assigned to the binary after the measurements and the resulting change in the mass probability are

$$
 w=\frac{pR}{1-p+pR},\qquad
 \Delta=w(v-u).
$$

Even the best-fitting orbit may belong to a model with $R<1$. To change a probability by $d$ in either direction, the necessary starting probability is

$$
 p_*=\frac{d}{d+R(|v-u|-d)}.
$$

This applies when $|v-u|>d$. Equality requires every source to be a binary in this two-model comparison. A smaller difference cannot suffice. Starting at $p=.004$, a five-point change needs $R\ge13.1$ even with the maximum possible difference between $u$ and $v$.

**Why show 0.4%?** [Yamaguchi, El-Badry and Shahaf](https://arxiv.org/html/2505.14786v3) inferred roughly that fraction of solar-type stars with white-dwarf companions on 100–1,000 day orbits. A magnified star selected for publication, with uncertain stellar type, brightness and distance, need not follow that population. The earlier binary catalogue also has its own [selection effects](https://arxiv.org/abs/2411.00088). We did not infer $p$ from a catalogue match or a missing entry.

### Why the normalization matters

Imagine three equally probable binary configurations, two in the mass range of interest. Their likelihoods relative to the single model’s average are 9 and 1. The third, outside the range, also has likelihood 1. Set $p=u=1/2$.

* The increase from admitting binaries is $9/28$.
* Doubling the prior weight of the first configuration and renormalizing the three weights increases it to $3/8$.
* Doubling the weights of **both** favorable configurations gives only $19/52$.
* Doubling only the weaker favorable configuration increases the chance of the mass range *within the binary model*. Yet the combined increase falls to $5/16$ because that model loses support.

This [calculation](checks/weights.py) illustrates what a statement about selection needs to specify. A different distribution of orbits can change both $v$ and $R$. A different frequency of binaries changes $p$. Treating an event’s same discovery signal as an extra observation would count it twice.

### How much could selection matter?

Here is a deliberately extreme calculation. Keep the prior chance of a binary fixed. Allow a change of relative weights among binary systems by a factor up to $K$, followed by renormalization. Which assignments of those weights can achieve an increase of $d$? This is a question in [robust Bayesian analysis](https://scholars.duke.edu/publication/654187).

Write $L$ for the likelihood of an individual binary configuration divided by the average likelihood of the single model, and $I$ for the indicator of the mass range. Under the original binary distribution $E L=R$ and $E(LI)=Rv$. Let $b=(1-p)/p$ for $p>0$. Change the density by $s/E s$, where $1\le s\le K$. The required increase occurs exactly when

$$
 E[sX]\ge0,\qquad X=L(I-u-d)-bd.
$$

For any fixed set of bins, let $X_j$ be the integral of $X$ over bin $j$, including the bin probability. Assign $K$ to every bin with positive integral and one to all the rest. No other assignment constant on these bins gives a larger left side. The attainable increase therefore depends on which information selection is allowed to use. To test a decrease, use the complementary mass range.

With completely unrestricted selection, suppose $EX<0$ and $q=1-u-d>0$. The smallest possible factor is

$$
 K_*=1+\frac{-EX}{E X_+},\qquad
 E X_+=qRv-qE[I\min(L,bd/q)] .
$$

Here $X_+$ means the positive part. If there is none, no finite factor suffices. Even among favorable states, only those with enough likelihood to pay the cost of renormalization should get extra weight. This envelope allows a choice based on the very data being explained. It is a stress test, **not an estimate of what selection actually did**.

### A bound using just three fitted quantities

The last expectation looks like another difficult integral. We can bound it by the small volume available to a good fit. Fix all parameters except the two initial sky offsets and the total rate $F$. At those fixed parameters the model in noise units is affine in the three remaining quantities. Use the covariance square root that puts the brightness rows first. Suppose the offset columns form a matrix $A$ of rank two and the rate column is $g$. Let $Y$ be the length of the measured brightness vector in those noise units, and $T$ an upper bound on $L$ from setting every residual to zero.

For $h=bd/q>0$, take a small $\epsilon>0$ and set $r=\sqrt{2\ln(T/(\epsilon h))}$ when $T>\epsilon h$. A likelihood above $\epsilon h$ places the residual vector inside a ball of radius $r$. The region of the three parameters has volume at most

```math
 \frac{4\pi r^3}{3\sqrt{\det(A^T A)}\,\|g_\perp\|},
```

where $g_\perp$ is the part of $g$ perpendicular to the two offset columns. This follows from the determinant for the three columns, with any mismatch perpendicular to their span making the allowed ball smaller.

The offset columns are zero on the light rows. On the allowed region, $`F\|g_\perp\|\ge Y-r`$ by the triangle inequality on those rows. The offset prior density is bounded by $1/(2\pi\sigma^2)$ and the rate density by $c/F$, independently at fixed other parameters. Thus for $Y>r$, the chance under the binary prior of landing inside the allowed region is at most

$$
 C=\min\left(1,\frac{2cr^3}{3\sigma^2\sqrt{\det(A^T A)}(Y-r)}\right).
$$

This bound no longer involves the unknown magnification. Above the likelihood cutoff use $\min(L,h)\le h$, elsewhere use $\epsilon h$. Consequently the term subtracted from $qRv$ in the equation for $K_*$ is at most $bd[\epsilon+(1-\epsilon)C]$. If $T\le\epsilon h$, take $C=0$. If $Y\le r$, the volume argument gives only $C=1$. At $p=1$ the subtraction is zero. These inequalities need the stated Gaussian and density assumptions. Any numerical application also inherits the error of the original integrals.

**How large is that correction here?** Take a 0.4% starting chance, a five-point increase in the outside probability and the physical 100–1,000 day model. For this calculation use $\sigma=30$ mas and $c=1/\ln(10^{1.6})$. We supply three conservative numerical inputs from the observation design and the central integrated evidence, namely $Y>980$, $\sqrt{\det(A^TA)}>200$ in inverse square milliarcseconds and $\ln T<140$. With $\epsilon=10^{-7}$, the [reader](checks/weights.py) obtains a factor between 69.82 and 69.85 **if the central integrals are treated as exact**. The tightness is a property of this inequality. Uncertainty in the underlying evidence is much larger. Think of a factor of roughly **70**, for a worst-case choice allowed to depend even on lens mass, position and apparent brightness. This result concerns changing the distribution *within* the binary model at fixed odds. It differs from multiplying the prior odds of the binary model itself.

Allowing for the numerical ranges of the underlying probabilities and likelihoods in the main comparison widens the factor to about **67–73**. At a 10% starting chance the required factor is about **3.1–3.4**. What can selection depend on? We also restricted it to changing the relative frequency of six period bins with edges at 0.7, 0.985, 1.015, 1.4 and 2.25 years. Even putting all the weight in the most favorable bin did not suffice at either 0.4% or 10% in this calculation. These extra ranges are summaries of the analysis. They are not available from the smaller reader table, which omits the six-bin breakdown.

## What went into the two models

These are explicit alternatives for a sensitivity calculation. Neither is a measured population of binary sources in the Gaia microlensing sample.

**Same observations.** We reuse the [previous selection](SENSITIVITY.md#measurement-details-and-limits-of-reproduction) of 93 broad-band brightnesses and 89 along-scan positions, with 788 accepted detector readings. The reference astrometric reduction is robust within visits. It includes extra uncertainty shared within visits, scan groups and longer intervals. There are 43 short groups. We add the CU5 correction to the brightness errors once. Both hypotheses use the same masks, errors and spacecraft geometry within every comparison.

**Source motion.** The lens is a dark point in the main calculation. In both source models the primary has one of seven illustrative dwarf types, F1 through K5. We weight the seven types equally. The benchmark binary has a white dwarf of 0.60, 0.80 or 1.30 solar masses with probabilities 80%, 17% and 3%. We use absolute G magnitudes 13.0, 13.423 and 14.607 for those companions. Weights and stellar luminosities are assumptions. The [stellar models](REFERENCES.md#annual-motion-and-mass) give a scale for this exercise.

The period density per day is proportional to $P^{0.12}$ from 100 to 1,000 days. Eccentricity is 0.6 times a beta variate with shape parameters 2 and 6. Its density peaks at 0.10. Orientations are isotropic and mean orbital phase is uniform. Kepler’s law ties the orbital size to both masses and the period. We propagate the light time of each component and include its own magnification and image displacement. We include an illustrative velocity-dependent change in the primary’s flux. No evolutionary survival probability is implied. The approximation omits finite disks, eclipses, perspective and changes in the response of the telescope.

**Broad logarithmic priors.** We adopt most of the [published logarithmic ranges](https://arxiv.org/html/2612.06217v1#S3.SS2). Each factor of ten inside a range gets the same initial weight. The absolute impact parameter runs from 0.01 to 10. The timescale runs from 0.01 to $\sqrt{10}$ years. The angular Einstein radius runs from 0.1 to 10 milliarcseconds, source parallax from 0.01 to 1 milliarcsecond and microlensing parallax from $10^{-2.5}$ to 1. Source proper motion has independent normal components with means −3 and −5 and standard deviations of 5 milliarcseconds per year, truncated at three standard deviations. We give the baseline rate a log-uniform distribution from 10 to 400,000 electrons per second. This model does not tie apparent brightness to a stellar luminosity or impose Galactic velocities.

**Physical constraints.** Draw source distance $D$ in kiloparsecs with density proportional to $D^2\exp(-D/2.5)$ from 1 to 12.5. Draw the ratio $x$ of lens to source distance with density $3x^2$ between zero and one. Lens mass is log uniform from 0.5 to 30 solar masses. The two transverse velocity components are independent, centred normals with standard deviations 130 km/s at the source and 100 km/s at the lens. Extinction in G is uniform from zero to four magnitudes. Add both stars’ light before applying the distance and extinction.

We weight by the product of Einstein angle and relative angular speed, proportional to the area swept out per unit time. Use uniform absolute impact from 0.01 to 2 and the same limits on timescale, angular radius and microlensing parallax. Normalize after those restrictions. This prices encounters relative to the source system’s centre of mass. It leaves out Galactic rotation, much of the stellar population, correlations with dust and the process by which the event entered the catalogue. It is one physical scenario.

Both comparisons cover positive and negative impact separately with equal prior weights, all directions of motion, and a uniform time of closest approach across a slightly expanded release interval. Position offsets have independent, zero-centred normal priors with scale 30 milliarcseconds. The fitted event clock, average brightness and catalogue parallax are not separate evidence. We used no additional colour measurement in the two principal comparisons.

## Checking the integrals

We calculated likelihoods in the units of the original measurements. One route used independently randomized sets of points to sample the orbit and propose a locally suitable lens trajectory for each draw. It used the earlier single-star fits to locate proposals and corrected for the resulting sampling density. The other started at the full prior and gradually introduced the measurement likelihood. It learned a different coordinate origin for each run, with no starting orbit or lens solution from the earlier fits.

Both methods use a Gaussian calculation to handle reference position, proper motion and baseline flux. We account for the full determinant, then restore the complete orbital delay and velocity dependence and the desired prior with a density correction. The two routes share an optical model, checked independently by solving for both lensed images.

The main comparison used 48 independent randomized sets of proposals for each sign, including 16 sets at twice the initial size. This gave 14,417,920 configurations counting both signs, the ordinary source, the wider binary model and the restricted year calculation. We replayed these same draws with another calculation of the prior densities. The largest log difference was below $3\times10^{-14}$. The second method used 32 separate pairs of particle runs in the wider model, including 16 larger repeats, and 16 pairs in the restricted model.

In the physical single-source model, 251,253 configurations contributed finite log weight below three solar masses. Uneven weights reduced their effective size to **56** within that tail. The corresponding binary effective size was **269**. Outside the 20% interval the effective sizes were about 6,250 and 14,100. The tight question about this tiny tail is much harder than deciding whether a shift of five points is supported.

A deliberately difficult artificial example put 30% of the total weight into one billionth of the parameter interval. Both calculations missed that component. One incorrectly gave a probability near 40% even though all 4,096 of its starting particles still had descendants. Integrating the narrow region separately recovered the correct answer near 58%.

For this reason we also integrated the one-year window separately, checking both signs, the total weight and the two mass ranges. We compared the effect of replacing the corresponding contributions in the wider calculation. Good agreement cannot rule out an unknown solution elsewhere.

### What if both methods missed part of the evidence?

Suppose the estimates are exact on the part of each model that was explored. Let $q$ be the fraction of the **completed** mixture evidence attached to overlooked configurations. This measures weight after using the observations. Even a tiny region of the prior could produce a large $q$.

To give the largest possible increase in the mass probability, put every missed binary inside the chosen mass range and every missed single outside it. Let $a=(1-q)(1-w)$ be the recovered single contribution and $x$ the missing single contribution, both as shares of the completed evidence. The increase relative to the corrected single-source calculation is

$$
 au+(1-q)wv+q-x-\frac{au}{a+x}.
$$

The derivative with respect to $x$ is $au/(a+x)^2-1$. When $a\ge u$, it is best to put **all** the missing evidence in binaries. In this case a five-point target $d$ requires $q=(d-\Delta)/(1-u-\Delta)$, provided the original increase is too small and the condition on $a$ holds at that price.

For the full physical model at a 10% starting chance, a five-point increase in the outside probability would require about **5.55% of the final evidence** to have been missed, even with ideal placement. For the probability below three, the corresponding figure is about 5%. The [reader](checks/weights.py) checks the condition and both calculations. These are central estimates for a particular kind of error. They tell us how much it would take, not how much was missed. They say nothing about a wrong optical model or biased weighting of the configurations we did see.

### What counts as numerically resolved?

For each quantity we remove one whole repetition at a time, always keeping the two signs together. We use the largest of three checks on the error scale.

* The jackknife standard error times the 97.5th percentile of Student’s distribution with one fewer degree of freedom than the number of repetitions.
* Half the absolute difference between the results in the first and second halves.
* The largest change when one repetition is removed.

We take the interval covering both methods’ results with those allowances. The wider period model also includes the effect of replacing its near-year bin with the separately integrated result. In particular, each contribution from the restricted calculation is multiplied by its original period probability before adding it back. We enlarge the interval for the change at each specified starting probability using the most extreme combinations of the input ranges. A broad band can leave a decision open even when the central results agree.

To call a five-point comparison resolved, both methods must support a natural log evidence ratio within 0.25 of the reference calculation and a change within one percentage point of it. The entire interval must be on the same side of the five-point decision. For the importance calculation we also require a largest weight no greater than 1%, a largest repetition share no greater than 25%, no empty signed repetition and a pooled weight effective size of at least 400 in each arm. We apply those checks to the narrow calculation as well.

These are numerical diagnostics. They cannot assign a coverage probability to a population model or guarantee that all modes were found. The true calibration, missing observations and prior odds could matter more.

**One test gave a warning.** In four extra pairs of small particle calculations we omitted the change of coordinates that helps the two models find good fits together. These probes were designed to look for missed solutions. Simulations had already shown that they could be imprecise. Their logarithmic-prior estimate of the log evidence ratio was −0.219, against −0.180 and −0.178 from the two main methods. The numerical ranges did not overlap. Counting the extra probes in the ranges would leave a five-point crossing open at very high starting probabilities in the full logarithmic model. It would also fail the log-ratio precision target in the full physical model. At a starting chance of 10% even those larger ranges stay below 1.63 points for the wider physical model and 0.42 for the wider logarithmic model. The [reader table](data/weights.csv) covers the two main methods. This additional stress test uses separate calculations.

The [public calculation](checks/README.md#how-much-does-an-orbit-change-the-estimate) begins with the [integrated summaries](data/weights.csv). It repeats the combination of signs, the two mass questions, the odds calculation and the numerical checks. It cannot regenerate the filtered observations, likelihood evaluations or individual integrations. [Order of the work and limitations](PROVENANCE.md#eighth-edition-16-december-2026-utc) · [Data credit and methods](REFERENCES.md#weighting-physical-alternatives) · [Contributions](AI-ASSISTANCE.md)
