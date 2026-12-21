# Can a quarter-century baseline replace a new observing program?

[Study guide](README.md) · [Time response](WINDOWS.md) · [Reproduction](checks/baseline/README.md)

A very wide binary moves slowly. At 10,000 astronomical units from a solar mass, a circular orbit runs at about 298 metres per second. An extra 15% is 45 metres per second. A much closer companion inside one point of light can move that point several times faster.

We have two kinds of evidence about motion. One is a slope fitted during a mission. The other is a velocity estimated by subtracting positions from two missions and dividing by the time between them. **Their disagreement can tell us which velocity to trust.**

These are synthetic experiments. We use the nominal dates of Hipparcos and two Gaia releases, artificial one-dimensional scans and explicitly assigned errors. We have no measured distribution of suitable pairs or of the hidden systems in them.

## A comparison on the same pairs

Imagine 800 independent eligible pairs. A test can falsely report a speed increase with probability at most 1%. How often can we be confident it would recognize a genuine 15% increase? Permit either hypothesis to choose its own distribution of hidden companions. The instrument independently returns a packet on 80% of eligible pairs on average. The test counts every miss.

| Information | 26.25 years | 24.75 years |
|---|---:|---:|
| Best possible guarantee with the old fit alone, knowing membership | At most 49.75% | At most 49.20% |
| Best possible guarantee with one projected component and the loss flags | **At most 70.19%** | **At most 65.70%** |
| Joint fit with a coarser description of the discrepancy | At least 91.45% | At least 77.64% |
| Joint fit using its direction and magnitude | **At least 93.31%** | **At least 83.79%** |
| Same classification without the old slope | At least 93.72% | At least 84.82% |
| A different instrument that also returns fast velocities, coarser fit | At least 96.59% | At least 92.68% |

The upper bound for [the projection](ONE-COMPONENT.md) concerns even an unrounded absolute component. The lower bounds come from [specific rules](FITTING.md). The two kinds of bound fall on opposite sides of 80%. That establishes a loss of information from using just this projection in the stated experiment. We cannot rank the best possible versions of the two joint fits by comparing their lower bounds. A fit with both slopes could simply ignore one.

Each column has its own time response, measurement precision and admission calculation. Changing the column changes more than elapsed time. The same old observation underlies the two experiments. No pooling.

## The population in the calculation

The birth distribution is uniform in the logarithm of the wide semimajor axis from 3,800 to 125,000 AU. Wide eccentricity has density 2e/0.81 up to 0.9. Choose a uniform rotation in three dimensions and uniform time along the orbit. Put the system at 150 parsecs with known total mass one solar mass. In AU and Julian years the two wide gravitational coefficients are

```math
4\pi^2 d^2,\qquad d=1\quad\hbox{or}\quad 1.15 .
```

This scales the entire Kepler clock. It does not model a radius-dependent force in the Galactic field. The 0.6 solar mass component can contain a closer pair. In that case split its mass at ratio q, use a light ratio of q to the fourth power and retain ordinary Kepler motion for the inner pair. The center of light moves by a fraction of the relative vector from secondary to primary,

```math
\kappa={q\over1+q}-{q^4\over1+q^4}.
```

A small secondary or nearly balanced stars can give the same fraction. The inner semimajor axis, period P and amplitude label J obey

```math
a_i=(0.6P^2)^{1/3},\qquad
\kappa a_i={5.5 J\over 2U\sin(5.5\pi/P)},\qquad U=4.74047 .
```

U converts AU per year to km/s. J is a speed for a 5.5-year chord of the circular counterpart. We propagate the actual orbit through every scan, including the eccentric cases. Use periods 40, 60 or 80 years, J equal to 0.08, 0.16, 0.30 or 0.50 km/s, and inner eccentricity 0 or 0.10. The required fraction is below .14. The light law increases on 0 to .45 and decreases on .70 to 1. Both inner endpoints .45 and .70 give fractions above .20. Both solutions are possible in this model.

Allow an arbitrary mixture of the 24 possibilities and ordinary stars at each of 21 equally spaced log-size nodes in each of four wide eccentricity bands, with boundaries .45, .70 and .82. Interpolate mixture weights linearly in log size. Cap hidden incidence at 20% **in probability among geometric members**, before velocity losses. This is neither a maximum per orbital group nor a maximum in a particular draw of 800. Inner rotation and phase must be uniform and independent even after fixing the entire wide orbit and inner parameters. The two gravity hypotheses can choose different weights throughout.

There is no guarantee between grid points. Our model keeps all these close pairs unresolved below 120 milliarcseconds. The largest inner separation is under 17.23 AU, the closest wide pericenter at least 380 AU. This hierarchy makes a two-orbit approximation useful over the short measurement interval. Neither long-term stability nor detectability in an image or a spectrum follows.

## What survives the instrument

Measure relative quantities in a common tangent plane, after exact common-motion and perspective corrections. Fit position, motion and nuisance parameters on the [specified windows](WINDOWS.md). Use the recent fitted relative position X converted to AU. A member has length between 8,000 and 12,000 AU. Record X even on the independent 20% loss. On a return retain the old relative position and slope and the recent relative slope unless its speed exceeds

```math
 1.5\,{2\pi U\over\sqrt{|X|}} .
```

In that event report the rejection and omit the recent velocity. Fit to what was returned. Missing records receive a fixed score. The old-only comparison knows membership and has no numerical recent reading.

For [the shorter-window prediction](checks/baseline/forecast.py), we fixed a decision before generating a new population at the faster clock. Give each original pair an independent .18 chance of an inner orbit with P = 80, J = .30, eccentricity .10. From 32,768 proposals 3,742 passed geometry. In the first 800, 633 packets arrived. Of these, 25 lacked a recent velocity. The sum after one prespecified Gaussian randomization was **107.80** against **19.05** required. Two independent reductions agreed on the categories. One realization illustrates a prediction. The bounds come from the separate validation experiments.

## Two reasons to withhold a claim about stars

**How the sample was formed.** Preferentially returning fast pairs gave 275 false alarms in 605 surveys even with slightly better than 80% delivery. More generally, [a selective 20% loss](MISSING.md) can destroy the guarantee of every test of these packets even without any hidden stars. An independent return rate of 60% can suffice for the longer joint fit at a recalibrated threshold. How pairs go missing matters more than the headline percentage.

**Who could supply these measurements.** The old survey was bright-star selected. At 150 parsecs the 0.4 solar mass example would typically be far too faint. A brighter scaled population or [only one historical position](ONE-STAR.md) would need a different eligibility argument. No independent supply, membership calibration or real instrument precision established.

[What to reproduce](checks/baseline/README.md) · [Prior work and credits](SOURCES.md)
