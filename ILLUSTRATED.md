# What can a quarter century of motion tell us?

[Back to all four studies](README.md) · [All five research topics](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md#explore-the-research)

**Wide stellar pairs · Fourth edition · 21 December 2026**

[Reproduce this study](checks/baseline/README.md) · [Sources and contributions](SOURCES.md) · [Gaia microlensing](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md) · [Cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · [Infrared](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/README.md)

**Two ways of using the same measurements fall on opposite sides of an 80% goal.** Imagine 800 wide pairs of stars. A closer companion can move one point of light much faster than the wide orbit. Could we still tell if the wide orbits ran 15% faster at fixed mass?

![On the same artificial records the absolute projected component cannot guarantee more than 70.19% power. A joint fit guarantees at least 93.31%.](baseline.svg)

## Fourth study · Two missions and the missing pairs

We used artificial systems, with the elapsed years of Hipparcos and Gaia and simulated fits to one-dimensional scans. Power means the chance of detecting the increase when it is present. We limit false alarms to 1%. Both hypotheses can choose different distributions of hidden companions. We have no measurement of gravity or verified count of suitable stars.

* **Keep the discrepancy.** The positions tell us about motion over 26.25 years. The recent slope describes a much shorter stretch. A [joint fit](TWO-MISSIONS.md) can use their disagreement. Keeping only [one projected component](ONE-COMPONENT.md) and the loss flags discards too much. [How we bounded the risks](FITTING.md).
* **Find out which pairs went missing.** The figure assumes independent delivery of 80% of the packets on average. If the chance of delivery can depend freely on the measurements, [the best guaranteed power can fall below 1.001%](MISSING.md) at that same overall rate. Even with no hidden stars.
* **Check what an old position means.** Two sets of positive scan weights can have [identical uncertainty matrices](WINDOWS.md) but report motions 28 m/s apart for one orbit. If only one star has an old position, [which star hides the companion](ONE-STAR.md) can decide whether the method works.

**Try it.** [Download the wide-pair study](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip), unzip it and open **[baseline.html](baseline.html)**. Compare two time windows, change the speed difference and find how much selective loss could erase the distinction in an ideal experiment. It runs offline.

The results require the [specified population, error model and selection](TWO-MISSIONS.md#the-population-in-the-calculation). The power bounds are conditional numerical guarantees with a [separate allowance for simulation uncertainty](FITTING.md#numerical-confidence). In the fourth study a failure to return some kinds of pairs, even with a high overall return rate, is a central risk. The three previous studies below use different measurements.

## Third study · A different zero point for every pair

[Reproduce the velocity and position comparisons](checks/shifts/README.md)

In an artificial binary, the velocity of the center of light changes by **53 m/s** over twelve years. A careful fit to a spectral line from the very same system reports a change of **2,879 m/s**. The two numbers disagree even without measurement noise.

![A near-twin binary at two dates. The best match to one spectral template moves much farther than the true center of light.](lines.svg)

A wide pair can hide a much closer pair inside one of its two points of light. Our artificial example follows both close stars around a single orbit. Their light nearly balances. Their absorption lines can pull a fitted velocity toward one star. [How to calculate the two readings](VELOCITY.md).

**Try it.** [Download the wide-pair study](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip), unzip it and open **[lines.html](lines.html)**. Change the widths of the lines or the orbital phase. Add an unknown shift to both dates. Then explore how many years it might take to do the experiment using sky positions alone. It runs offline.

Can we tell whether wide orbits are 15% faster at fixed mass? Start with 800 independent eligible systems and limit false alarms to 1%. Power is the chance of detecting the change when it is present. The answer depends on what we know about the orbits.

* **What can go missing.** We constructed two populations whose sky paths nearly coincide but whose depths and radial velocities differ. With a separate arbitrary shift for each pair, even the best test of the original survey and five extra readings can guarantee **at most 4.03% power** against this example. A genuinely independent and very precise [measurement of depth](DEPTH.md) can change the answer. A [second construction](SMALL-SHIFTS.md) needs offsets of less than 15 m/s to ruin a strong test. Both use specially chosen viewing geometries.
* **What the sky can still tell us.** In a different population with random directions and a specified mix of wide and close orbits, [one new position](POPULATIONS.md) combined with the original record gives a power floor of **84.06%**. The three-position rule is stronger under that model. Concentrating all hidden periods at 80 years, the long end of the allowed range, makes it falsely reject in 482 of 606 artificial surveys. [Tests, training and numerical uncertainty](CERTIFICATE.md).
* **How to avoid choosing the period distribution.** Compare two stretches of sky motion with the same midpoint. For circular hidden orbits the contamination points along a common line. Measure across that line. [Four positions over 27 years](CHORDS.md) give **at least 84.57% power** in the specified wide population, including losses, across every permitted mixture of hidden periods and amplitudes. [The calculation](MOMENTS.md) · [What changes for ellipses](HARMONICS.md).

These are conditional mathematical and numerical results, with no real stars or claim about which gravity law is correct. The four-position result assumes independent errors of 50 microarcseconds per relative coordinate, 80% completion, known mass and distance, and isotropic wide orientations. The hidden orbit must have an independent, uniformly rotated frame and independent phase even after fixing the wide orbit, period and amplitude. We have not established a survey that supplies those observations.

## Second study · Which wide pairs hide companions?

Two stars thousands of astronomical units apart move so slowly that a survey sees only a short stretch of their orbit. An unseen companion can move one point of light faster than the star system it represents. Could that imitate a change in gravity?

**Yes, for a survey of a given size.** Suppose at most one in five wide pairs has a hidden companion. Which pairs have one can change the answer. We constructed two populations of physical orbits that defeat an 80% detection goal, and a way past that limit using extra measurements. All systems are artificial. No inference about actual stars or gravity follows.

### Three comparisons at 800 pairs

Suppose a change in gravity would make wide orbits 15% faster. Start with 800 independent pairs inside a projected separation window, with known mass and distance. Keep the chance of a false alarm at most 1%. **Power** is the chance of detecting the change when it is present.

![Power with 800 pairs. At least 82.98% under independence, at most 73.85% against two allowed populations with correlated companions, and at least 83.55% with five new measurements under the stated assumptions.](comparison.svg)

* **If companions occur independently of the wide orbit**, a rule that counts velocity measurements and some of the rejected records clears 80% power. It allows a continuous range of periods and speeds. [Counting rule and uncertainty](INDEPENDENT.md).
* **If companions favor particular sizes and shapes of wide orbit**, we can put them where they hide most of the difference. Two specific populations put a ceiling below 74% on the power of **every** test using the first survey, including its positions, both velocity components and every rejection. [Orbits and selection](SURVEY.md) · [Full-record bound](OVERLAP.md) · [Why the laws still differ](TRACE.md).
* **With three new sky positions and two relative radial velocities**, the bend of the apparent path helps us decide which component of the motion to trust. The guarantee covers a specified family containing the two hard populations. It includes a separate reference group for an unknown shared velocity offset and an independent 80% chance of completing each system. [The five readings and the cost of a wrong reference](FIVE-VISITS.md).

[Download the study](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip), unzip it and open **[companions.html](companions.html)** in a browser. Change the number of pairs, miss some of the follow-up and inspect exactly where the two populations put their companions. It runs offline.

Each row is a one-sided bound under its stated assumptions. The arrows point toward possible power values, with the axis enlarged around the 80% goal. The [numerical checks](checks/companions/README.md) have a separate combined simulation error allowance below 0.8%. The follow-up assumes 12 years of relative astrometry at 0.05 milliarcseconds per coordinate and spectroscopy at 30 m/s. In one control, velocity offsets that differed between pairs produced 787 false alarms in 2,048 artificial surveys, even after correcting for a shared shift. Mass, orbital shape and selective losses matter too. We have not established that such a survey exists.

## First study · What speed leaves out

How much do we lose if we keep the speed and throw away the direction?

**In one artificial population, any number of speeds can miss a difference that 500 velocity vectors reveal.** In another, even a perfect snapshot in three dimensions can leave the answer undecided. The difference between these results is what we know about the orbits and the errors.

We used no stellar observations. These are mathematical and numerical experiments. They do not tell us which law of gravity describes wide binaries.

### Try one pair

The two arrows below have the same length. A motion across the apparent separation is visible in full in this circular model. A motion along the separation can be partly hidden from view. The ellipse accounts for the difference.

![The same speed across the pair falls inside the counting ellipse. Turn the arrow to 45 degrees and the tip falls outside.](geometry.svg)

[Download this study](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip), unzip it and open **[motion.html](motion.html)** in a browser. Rotate the arrow without changing speed. Then change the mass by 1% in the population experiment. Both changes can alter a decision. The calculator runs offline.

### What the tests show

**1. An advantage for direction.** Give the clean pairs circular orbits of known radius, an accurate mass and about 40 m/s of velocity error per component. Let up to 20% of the records come from an arbitrary bad population. For two chosen separation windows we can make the entire joint distribution of separation and speed identical under ordinary gravity and a model with 15% faster orbits. Yet a directional count on 500 independent records has at most 0.977% false alarm and at least 80.4% power. [The counting rule](FIVE-HUNDRED.md) · [Full distribution check](INTEGRALS.md).

**2. A limit even with extra information.** Allow a broader mix of sizes and eccentricities. We construct a steady population in which 19.5% arbitrary replacements suffice to make all three position and all three velocity coordinates agree in distribution. Every clean orbit stays at least 250 AU apart. The stated fractions are allowances in a model. They do not estimate the number of triples or mistaken identifications. [Why the snapshot can fail](STEADY.md).

**3. A different question about hidden motion.** Suppose the added velocity has no preferred direction, conditional on the outer orbit. Its size can be unknown. A weighted difference of two squared velocity components gives a one-sided test across arbitrary mixtures of bound Kepler orbits, with a cost for missing velocities. For a particular equal-speed comparison the fixed test clears 80% power by 6,000 eligible pairs. Its sensitivity can vanish on other populations. [The first idea and where it fails](COSINES.md) · [How cancellation works](WINDOW.md) · [Power bounds](POWER.md) · [When speed itself can work](SPEED.md).

**4. A measurement that changes the answer.** Put a hidden binary in every system, with an engineered distribution of masses and a particular period. A speed cut can erase all differences in the recorded positions, velocities and rejected counts. A second measurement covering the full inner orbit can separate the models. Moving away from the exact period changes the cost sharply. [The two-position example](CLOCKS.md) · [A correction for uncertain periods](CORRECTION.md).

## What is still missing

The 500-record calculation is deliberately sensitive. At the maximum contamination allowance, if the true mass is 1% higher than assumed, the worst false-alarm probability rises to about 2.31%. If it is 1% lower, worst-case power falls to about 68.43%. Changing orbital shapes also changes the calibration. A real analysis would have to establish a population of eligible systems, errors and selection, distances, masses, orbital shapes, multiple-star frequencies and independent checks.

The 15% comparison is an effective change in an inverse-square law at fixed mass. It is **not** a calculation of modified Newtonian dynamics in the Galactic field. We have no priority claim. [Prior work, limits and contributions](SOURCES.md) · [What the software checks](checks/README.md).
