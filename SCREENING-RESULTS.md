# What must be known about selection?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**At a 2% limit on rejection probability per draw, the
selection rule changes the answer.** Draw independent,
centered normal innovations until **2,815 have been
retained**. Could we still detect a 7% reduction
in their parent standard deviations, requiring at most
5% false alarms? If a screen can use the deviations
arbitrarily, **no rule can guarantee even 61%**. If the
screen only favors small absolute deviations, a protected
rule can achieve **more than 85%**. This is a comparison
of specified experiments. We found no such retention
guarantee for the survey in the material we examined.

[Derivation and algorithms](SCREENING.md) · [Numerical
brackets](checks/scatter/study.py) · [Joint rounding checks](checks/scatter/rounded.py)
· [What was selected](SCATTER-SOURCES.md).

## Why the fractions matter

The 2,815 are the values entering the test. The number
of attempts and how many actually fail are random. A
fixed initial sample followed by deletion of a prescribed
number of values would give a different experiment.
Throughout, a loss limit bounds rejection probability
per draw before seeing its value.

The two experiments allow loss on both hypotheses, with
potentially different screens. For each scalar innovation the
marginal probability of acceptance is bounded below, including
when conditioning on preceding retained innovations. Under
the unrestricted screen any admissible accepted density is
allowed. Under the outlier restriction acceptance cannot
increase with absolute deviation. A constant acceptance
probability is permitted. Use a fixed basis in each experiment.
Neither assumption follows from a count of survey cuts.

For the unrestricted version losing **3.51046%** is enough
for *exactly the same* final distribution at $`s=.93`$.
The overlap is .9648954383 to ten places. The cutoff for
$`s=1/1.07`$ is about **3.27304%** loss. The threshold
rises to 7% and about 6.5421%, respectively, under the
outlier restriction. At or above the applicable loss there
is an exact match even of the ordered sample and acceptance
flags. That permits no guaranteed improvement on a random
5% alert, at any sample size.

The following centered power ranges round outward over
two numerical methods. Arbitrary means are permitted on
the null sides. Every entry concerns a **separate** rule
chosen for its declared maximum loss and SD ratio.

| Maximum rejection probability per draw | Arbitrary, .93 | Favors small deviations, .93 | Arbitrary, 1/1.07 | Favors small deviations, 1/1.07 |
|---|---:|---:|---:|---:|
| 0 | 99.994–99.995% | 99.994–99.995% | 99.974–99.975% | 99.974–99.975% |
| .1% | 99.97–99.98% | 99.98–99.99% | 99.91–99.92% | 99.92–99.93% |
| 22/2,996 | 98.57–98.58% | 99.31–99.33% | 96.68–96.70% | 98.27–98.29% |
| 1% | 95.90–95.92% | 98.30–98.33% | 91.85–91.87% | 96.25–96.28% |
| 2% | 60.31–60.33% | 85.88–85.92% | 47.85–47.86% | 77.86–77.90% |
| 112/2,996 | 5% | 40.39–40.42% | 5% | 31.12–31.15% |

For an **80%** goal the required minimum retention lies
in the following intervals. We use the wider independently
checked brackets here.

| SD convention | Arbitrary | Favors small deviations |
|---|---:|---:|
| .93 | 98.40–98.43% | 97.72–97.75% |
| 1/1.07 | 98.62–98.65% | 98.07–98.10% |

One experiment in the table changes sides when the words
“7% too large” are interpreted differently. At 2% loss with
outlier screening, the .93 case reaches the goal and the
reciprocal case cannot. None of these optima was estimated
by applying multiple tests to a data set.

## The naive reference can be badly misleading

Take a standard normal parent. Retain a central fraction by
magnitude, then use the original chi-square threshold without
correction. The chance of a warning would be **92.08%**
at .99 retention. At an actual cutoff of four standard
deviations in this artificial law it is about **5.36%**.
Keeping $`1-22/2996`$ centrally instead gives about **75.38%**
and a cutoff of about **2.68**. These calculations
deliberately ask different questions. Four-sigma rejection
in a fitted, contaminated, selected diagram and a loss count
are not interchangeable specifications.

The [published sequence](SCATTER-SOURCES.md#what-went-into-the-distribution)
drops 22 at one step, then 30 and 60 for other reasons.
We used both fractions to illustrate scale. Actual row
deletions are neither independent rejection of whitened
coordinates nor measured upper bounds on that rejection.
A common calibration, sample construction and which fits
are retained could all operate upstream of the proposed
coordinates. A covariance for the selected observations
might already account for some of this. No assertion
of bias, error or anomalous observed scatter follows.

## A single test allowing both a wrong mean and rounding

The centered calculations already bracket what any test
could achieve in the two games. An additional calculation
after the original comparisons asks whether the *positive*
answers can survive prediction and rounding errors at once.
We kept the original $`s=.93`$ alternative and studied .98
retention with preference for small deviations and .99 with
arbitrary screening. Only **one** of these replacements
could be preselected for any future observation.

Use the [smooth power class](SCATTER-TEST.md#a-smooth-family-for-power-only).
It allows squared miss up to 2.4872, including the coordinate
rounding and .001 mag residual error per measurement. Suppose
the retained unrounded innovations have the specified
conditional caps with this fixed shift, and rounding the
outcome moves the whole vector by at most $`\rho=.00905018`$
in Euclidean norm. In the calculation use the slightly
tighter $`5\,10^{-6}\sqrt{2884(1136)}`$. A possible basis
would be the ordered orthogonal complement in the [covariance
calculation](checks/scatter/contrast.py) followed by triangular whitening.
The screen assumption must hold in **that basis**. The
physical sequence giving such a law remains to be established.

Use $`T`$ from [the clipped comparison](SCREENING.md), with
squared endpoints $`a^2,b^2`$. The map from coordinates to
the vector of absolute values clamped between the radii
is nonexpansive. Thus $`\sqrt{\sum T}`$ moves by at most
$`\rho`$. We use a deterministic threshold on the **sum**,
with no need to randomize any observation.

For the probability calculation only, round each clipped
square randomly to either end of its mesh interval,
preserving its conditional expectation. Use independent
coins. Let $`h=(b^2-a^2)/J`$ and $`Z`$ be the sum after this
randomization. By the bounded-variable exponential inequality,
either named one-sided error exceeds

```math
u=h\sqrt{r\log(1/\epsilon)/2}
```

with probability at most $`\epsilon=10^{-5}`$. For example,
the log moment-generating function of each centered error has
second derivative at most $`h^2/4`$ by the variance bound under
exponential tilting. Sum and minimize the exponential bound.
The rounded score is monotone in the original score at fixed
coin. Thus the same least favorable comparison applies.

Write $`z_j=r a^2+jh`$. Choose a lattice quantile with
$`\Pr_0(Z\le z_j)\le .05-2\epsilon`$ under the adverse null.
Use a threshold $`t`$ just below
$`(\sqrt{z_j-u}-\rho)^2`$. If the rounded observation passes,
the clean score is at most $`z_j-u`$. For power, count lattice
successes through $`z_k\le(\sqrt t-\rho)^2-u`$, less the
one-sided tail, numerical allowance and [mean penalty](SCREENING.md#a-nonzero-target-miss).
Pay the mean penalty using the cumulative probabilities at
$`k,k-J,k-2J,\ldots`$, allowing $`.00002`$ extra per difference.
No independence between the deterministic rounding and the
signal is needed. The change from the known mean to a bounded
miss is before screening. The outcome displacement is after it.

| Maximum loss and class | Mesh | Threshold on sum | Lower power |
|---|---:|---:|---:|
| 2%, favors small deviations | 128 | 1874.895 | 79.56% |
| Same | 256 | 1875.800 | 80.91% |
| Same | 512 | 1876.253 | 81.56% |
| 1%, arbitrary | 128 | 2614.007 | 91.52% |
| Same | 256 | 2615.286 | 92.22% |
| Same | 512 | 2615.936 | 92.54% |

The coarse verification fell short in the first scenario.
Refining the grid changes the **verified cut**, reducing
the allowance for discretization. We did not adjust any
observed reading. [Two methods](checks/scatter/rounded.py) use an analytic
truncated second moment with Fourier convolution and positive
integrals with direct summation. All six choices agreed on
the threshold and to within $`10^{-8}`$ in probability.
These bounds assume the numerical tolerances given in
[the calculation](SCREENING.md#numerical-brackets). No
end-to-end survey calibration or response under a change
of parent variance has been measured.
