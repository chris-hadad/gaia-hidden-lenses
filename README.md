# What speed leaves out

**Wide stellar pairs · First edition · 20 December 2026**

[Reproduce the results](checks/README.md) · [Sources and contributions](SOURCES.md) · [Gaia microlensing](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md) · [Cosmic distances](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · [Infrared](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/README.md)

Two stars orbit each other so slowly that we see only a short stretch of their motion. If they are moving faster than expected, is gravity stronger, or did an unseen companion move the center of light? How much do we lose if we keep the speed and throw away the direction?

**In one artificial population, any number of speeds can miss a difference that 500 velocity vectors reveal.** In another, even a perfect snapshot in three dimensions can leave the answer undecided. The difference between these results is what we know about the orbits and the errors.

We used no stellar observations. These are mathematical and numerical experiments. They do not tell us which law of gravity describes wide binaries.

## Try one pair

The two arrows below have the same length. A motion across the apparent separation is visible in full in this circular model. A motion along the separation can be partly hidden from view. The ellipse accounts for the difference.

![The same speed across the pair falls inside the counting ellipse. Turn the arrow to 45 degrees and the tip falls outside.](geometry.svg)

[Download this study](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip), unzip it and open **[motion.html](motion.html)** in a browser. Rotate the arrow without changing speed. Then change the mass by 1% in the population experiment. Both changes can alter a decision. The calculator runs offline.

## What the tests show

**1. An advantage for direction.** Give the clean pairs circular orbits of known radius, an accurate mass and about 40 m/s of velocity error per component. Let up to 20% of the records come from an arbitrary bad population. For two chosen separation windows we can make the entire joint distribution of separation and speed identical under ordinary gravity and a model with 15% faster orbits. Yet a directional count on 500 independent records has at most 0.977% false alarm and at least 80.4% power. [The counting rule](FIVE-HUNDRED.md) · [Full distribution check](INTEGRALS.md).

**2. A limit even with extra information.** Allow a broader mix of sizes and eccentricities. We construct a steady population in which 19.5% arbitrary replacements suffice to make all three position and all three velocity coordinates agree in distribution. Every clean orbit stays at least 250 AU apart. The stated fractions are allowances in a model. They do not estimate the number of triples or mistaken identifications. [Why the snapshot can fail](STEADY.md).

**3. A different question about hidden motion.** Suppose the added velocity has no preferred direction, conditional on the outer orbit. Its size can be unknown. A weighted difference of two squared velocity components gives a one-sided test across arbitrary mixtures of bound Kepler orbits, with a cost for missing velocities. For a particular equal-speed comparison the fixed test clears 80% power by 6,000 eligible pairs. Its sensitivity can vanish on other populations. [The first idea and where it fails](COSINES.md) · [How cancellation works](WINDOW.md) · [Power bounds](POWER.md) · [When speed itself can work](SPEED.md).

**4. A measurement that changes the answer.** Put a hidden binary in every system, with an engineered distribution of masses and a particular period. A speed cut can erase all differences in the recorded positions, velocities and rejected counts. A second measurement covering the full inner orbit can separate the models. Moving away from the exact period changes the cost sharply. [The two-position example](CLOCKS.md) · [A correction for uncertain periods](CORRECTION.md).

## What is still missing

The 500-record calculation is deliberately sensitive. At the maximum contamination allowance, if the true mass is 1% higher than assumed, the worst false-alarm probability rises to about 2.31%. If it is 1% lower, worst-case power falls to about 68.43%. Changing orbital shapes also changes the calibration. A real analysis would have to establish a population of eligible systems, errors and selection, distances, masses, orbital shapes, multiple-star frequencies and independent checks.

The 15% comparison is an effective change in an inverse-square law at fixed mass. It is **not** a calculation of modified Newtonian dynamics in the Galactic field. We have no priority claim. [Prior work, limits and contributions](SOURCES.md) · [What the software checks](checks/README.md).
