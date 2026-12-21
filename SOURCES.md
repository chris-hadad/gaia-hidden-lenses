# What was known and what was constructed

[Study guide](README.md) · [Credit and AI assistance](AI-ASSISTANCE.md)

## Why ask about nights in an archive?

[Han and colleagues, November 2026, version 1](https://arxiv.org/abs/2611.18452)
searched 572 detector fields in 95 TESS observing sectors.
They linked tracks between sectors before seeking ground
confirmation. The paper reports eleven discoveries with
support from other telescopes and eight remaining candidates.
Its checks include links between detections of *different*
known bodies. That is a strong reason to take competing
paths seriously.

The earlier [Rice and Laughlin search](https://arxiv.org/abs/2010.13791)
and [ground follow-up](https://doi.org/10.1093/mnrasl/slac036)
also illustrate the distinction between a plausible path and
a recovered object. [Geringer-Sameth, Golovich and Iwabuchi](https://arxiv.org/abs/2509.25428)
analyze how trial-orbit mismatch affects stacked image signal
and the computation needed to cover orbits. [Bernstein and
Khushalani](https://arxiv.org/abs/astro-ph/0008348) describe the
short-arc distance and radial velocity ambiguities and how
they change recovery timing.

Adaptive observing has a history in astronomy too.
[Loredo](https://arxiv.org/abs/astro-ph/0409386) gives a Bayesian
design approach with a simulated orbital application.
[Hees and colleagues](https://arxiv.org/abs/1906.03099) use
Fisher information to schedule observations for a particular
physical question and consider lost measurements. The issue
here is how many dated images a rule needs for a specified
pair of error requirements, even if another rule could use
the same archive differently.

Our question grew out of asking what one space sector and
a separate ground season might predict. The [ZTF camera
description](https://www.ztf.caltech.edu/ztf-camera.html)
motivates the pixel scale, seeing, 30-second exposure and
depth scale. The [release notes](https://irsa.ipac.caltech.edu/data/ZTF/docs/releases/dr24/ztf_release_notes_dr24.pdf)
motivate looking at repeated nights, with losses and gaps.
The 20.4 magnitude depth is a model input inspired by the
quoted R-band figure. We assume no astronomical band conversion,
actual dates, overlap, calibration, or detection efficiency.
Only the ground experiment enters the five-versus-eight claim.

## Which part of the statistical result is new here?

Choosing measurements using earlier outcomes is a long-standing
idea. [Nitinawarat, Atia and Veeravalli](https://arxiv.org/abs/1205.0858)
give a three-hypothesis example where adaptive sensing improves
an asymptotic error exponent. [Naghshvar and Javidi](https://arxiv.org/abs/1211.2291)
distinguish choice of measurement from choice of stopping time.
[Kartik, Nayyar and Mitra](https://arxiv.org/abs/1911.06912)
study fixed-horizon error constraints and [non-asymptotic
testing for anomalies](https://arxiv.org/abs/2005.07696).
[Vijayan and Mandal](https://arxiv.org/abs/2610.36657)
study optimal error exponents for active hypothesis testing.

Here two physical alternatives require the **same answer**
about where to look. The result gives explicit minimum
numbers of distinct nights at finite error targets for this
constructed image problem. It includes a randomized-calendar
bound, a five-night witness, a bound even against fully adaptive
four-night rules, and a brightness check. We make no claim
to have originated adaptive sensing, orbital ranging or
matched filtering. Literature coverage is limited and priority
is open.

## How the example was found

This is a designed example. We looked for two alternatives
that were cheap to hide on different parts of the same
calendar. Derivatives of the two-body paths suggested directions
in which to change the initial state. We adjusted the nonlinear
orbits to agree on a destination. The search tested thirteen
displacement scales from 4.2 to 425 arcseconds and 72 directions
at each scale. The example uses the 21-arcsecond scale and
a displacement 5° north of east. The calculation here starts
from the resulting three fixed states.

We explored schedules, score choices, thresholds and numerical
approximations before choosing the examples. No observed record
or random test outcome determines a reported error rate.
The proofs and sums concern the final laws. The tests give no
estimate of how often this pattern occurs in a population.
They also do not pay for finding a target in a sky survey.
Using this rule after searching many targets would require
a separate selection and false-alarm analysis.
