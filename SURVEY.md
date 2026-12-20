# The same sky survey in both worlds

[Study guide](README.md) · [Population choices](checks/companions/choices.json) · [Why the records are hard to tell apart](OVERLAP.md) · [Follow-up](FIVE-VISITS.md)

Imagine pairs of stars moving across the sky. You know the distance and the total mass of each pair exactly. One alternative to ordinary gravity makes the wide orbits 15% faster. Another leaves gravity alone and adds a small orbit inside one of the points of light. We ask how far the second explanation can imitate the first.

The difficult case gives each gravity model the freedom to fit its own population of hidden companions. They can prefer particular sizes and shapes of wide orbit. They cannot choose a new motion for each viewing direction or observing date. We keep both velocity components and count even the velocities that fail the speed cut.

## Stars and clocks

* Work in AU, years and solar masses. Set the gravitational parameter for one solar mass to 4π² and convert AU per year to km/s with U = 4.74047. Write V = 2πU. Use 150 pc and an orthographic sky plane. We assume perfect corrections for depth, perspective, common motion and parallax.
* Draw the wide semimajor axis uniformly in log from 3,800 to 125,000 AU. Draw the squared eccentricity independently and uniformly from 0 to 0.81. Rotate the orbit uniformly in three dimensions and start at a uniform time. This is a thermal eccentricity law cut at 0.9. The same distribution of orbits applies to both gravity models.
* Put 0.6 solar masses on one side and 0.4 on the other. Use the true mass even if the first side is a hidden pair. Multiply the **wide** force by d² with d = 1 or 1.15. This scales its velocities by d and divides the times by d at fixed orbital elements. The **inner** force stays Newtonian. The experiment specifies two effective Kepler problems. It does not model the Galactic external field, nor a transition in the force along an eccentric orbit.
* One system can have at most one hidden pair. Its circular orbit has an independent uniform phase and isotropic orientation. For period P and mass ratio q, the relative radius is aᵢ. Light in the measured band is proportional to the fourth power of mass. Subtracting the light fraction from the mass fraction gives the size A of the motion of the center of light. J is its displacement over T = 5.5 years divided by T, in km/s, before projection.

```math
 a_i=(0.6P^2)^{1/3},\qquad
 A=a_i\left(\frac{q}{1+q}-\frac{q^4}{1+q^4}\right),\qquad
 J=\frac{2UA}{T}\sin\frac{\pi T}{P}.
```

Use periods from 40 to 80 years and amplitudes up to 0.50 km/s. For the examples with discrete amplitudes, pick J first, P uniformly and independently second, and invert on the increasing branch from q = 0 to 0.45. Zero means no companion. The smallest wide pericenter is 380 AU. The largest inner semimajor axis is 15.66 AU. This exceeds a standard [hierarchy criterion](https://arxiv.org/pdf/2207.03151#page=3) by a considerable margin in the separation ratio. Both orbits can avoid physical contact. This check cannot establish stability for billions of years. The calculations neglect tides, encounters, eclipses and interactions between the two orbits.

### Two ways to move the same point of light

For J = 0.50 km/s and P = 80 years, q can be about 0.0947 **or** 0.8886. Both choices give the same sky displacement at every instant with the same phase and pole. In this light model an observer interpreting the subsystem as one star would assign the *whole wide pair* about 0.948 or 0.759 solar masses respectively. Its actual total mass is one in either case.

Every nonzero amplitude in the discrete comparison has both a low-ratio and a high-ratio solution. The extra members in the first construction are substellar. Replacing them by the high-ratio solutions gives stellar companions with identical center-of-light records in this experiment. The second construction would be more conspicuous in brightness or resolved spectra. Neither the light law for low masses nor invisibility of near twins in a real catalogue is established. A constraint on actual multiplicity has to model how it was measured.

### Force scale over the observations

The closest selected outer orbits stay beyond 7,990 AU throughout the observations by the escape-speed bound. As a check, even allowing 0.54 solar masses in the distant component and multiplying its tidal field by 1.3225, the differential acceleration across the inner orbit, relative to its internal attraction, is at most

```math
 \frac{2(0.54)(1.3225)}{0.6}
 \left(\frac{15.66}{7990-15.66}\right)^3 \lt 1.81\times10^{-8}.
```

This follows by bounding the derivative of the inverse-square field between the two inner stars. The estimate describes direct forcing on the ideal paths, not long-term stability or an error bound on the evolution of a three-body system.

## The record

Observe the relative center of light of the two wide components at the center of the survey and at both ends. Keep the central position X with independent error uniform on a disk of radius 0.02 AU. Its measured length R in AU must be between 8,000 and 12,000. The comparison at 800 uses 800 independent systems **inside this geometric window**. We also consider the cost from a fixed number of proposed systems when a geometric miss reports only that fact.

1. Record an image flag if any inner separation reaches 120 milliarcseconds in projection at a visit. Flag a bend if the central position differs from the average of the endpoints by more than 0.10 AU.
2. Compute the change between the two endpoint positions divided by 5.5 years. Add independent Gaussian errors with standard deviation 0.045 km/s per component of relative velocity. One measurement law that does this puts equal and opposite position errors on the endpoints, each the velocity error times T/(2U). Their average stays fixed.
3. Retain X, the flags, and both velocity components for an unflagged pair if the measured speed in units of V/√R is at most 1.5. Above the limit, keep X and the rejection bit. No access to the numerical bend, the rejected velocity, fluxes or raw endpoints is assumed. Every eligible member counts.

In the primary examples the first two flags are always off. Before projection the inner separation reaches at most 104.4 milliarcseconds. The inner center moves at most 1.354 AU from the barycenter. Its largest midpoint discrepancy is below 0.064 AU, since it equals JT tan(πT/(2P))/(2U). Add 0.02 AU of central error and under 0.000004 AU from the wide orbit. The speed cut, in contrast, removes actual information. Stronger screens change the experiment.

At 10,000 AU the circular speed for a solar mass is 298 m/s. Fifteen percent of that is about 45 m/s. The velocity noise corresponds to about 0.063 milliarcseconds per year in each relative coordinate. Real astrometry involves scan orientation, fitted parameters, missingness and correlated errors. This is an artificial observation rule with a physical clock.

## How we let the population change

**Independent.** The chance of a hidden system and its distribution of periods and amplitudes are independent of the wider orbit. The [counting result](INDEPENDENT.md) covers every joint distribution in the stated P and J ranges with the specified isotropic directions, conditional on being hidden. At most 20% of geometric members can be hidden.

**Coupled.** A companion can be more likely at some sizes and shapes of wide orbit. We supply [two full probability tables](checks/companions/choices.json), ordinary gravity first. Each has four groups of 21 rows, with eccentricity boundaries 0, 0.45, 0.70, 0.82 and 0.90. Within each interval the rows run along an equally spaced grid in log semimajor axis from the minimum to maximum. Interpolate the probabilities linearly. The eight columns give probabilities in hundred-thousandths for J = 0.08, 0.14, 0.20, 0.26, 0.32, 0.38, 0.44 and 0.50 km/s. The rest of each row is the probability of no extra orbit. The last eccentricity interval includes the upper endpoint.

We found the tables by minimizing a distance between **binned** predictions on artificial training draws. We tried seven limits on the probability at any one orbital size and shape. We fixed the tables with a 50% local limit before checking them on new draws. Only the [continuous record calculation](OVERLAP.md) establishes the ceiling. No claim that these are the most confusable populations possible.

| Fraction with companions | Ordinary gravity | Faster orbits |
|---|---:|---:|
| All original proposals, from the table weights | 19.99% | 14.02% |
| Inside the geometric window, estimated | 19.67% | 16.37% |
| Among velocities that pass, estimated | 16.68% | 13.59% |

The 20% limit is a probability in each population. It does not guarantee that a random draw of 800 contains at most 160 triples. The [extra measurement](FIVE-VISITS.md) must work on a larger set of populations that includes this particular pair. Counts quoted in other studies do not establish these fractions.

[What the measurements leave open](OVERLAP.md) · [What an independent measurement can recover](FIVE-VISITS.md) · [Reproduction](checks/companions/README.md)
