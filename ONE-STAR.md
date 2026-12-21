# What if only one star has an old position?

[Two missions](TWO-MISSIONS.md) · [Calculator](baseline.html) · [Numerical checks](checks/baseline/README.md)

Star A has an old position. Star B does not. We can still combine A’s displacement with the current motion of B. Is the comparison protected if we do not know **which** star hosts the extra orbit?

In this experiment, whether the companion is on A or B matters enormously.

| Upper chance the hidden subsystem is on B, within each hidden type and group | Guaranteed power at 800 | Sufficient pairs for 80% power |
|---|---:|---:|
| 0 | 94.09% | 551 |
| 5% | 89.10% | 649 |
| 25% | 39.24% | 1,630 |
| 50% | No positive floor | 20,686 |
| 100% | No positive floor | No certificate through 409,600 on the tested grid |

The percentages in the middle column are **lower** bounds for separately calibrated uses of one fixed score. The last column gives sufficient sample sizes without claiming that they are necessary. A missing guarantee leaves open the possibility of a better method. At the 5% setting, at most 5% of the hidden systems can be on B within every group. The overall 20% incidence cap still applies.

## Why switching sides matters

Use the longer instrument and its 26.25-year span T. Before censoring any recent velocity, construct a relative position at the old epoch and a long velocity,

```math
 X'_H=A_H-B_G+T\mu_{BG},\qquad
 Z'=U\left({A_G-A_H\over T}-\mu_{BG}\right).
```

The same B slope also enters the recent relative motion G. Its contribution cancels **exactly** from G−Z′. The discrepancy can look reassuring even when both velocities contain the same hidden motion. A perturbation on A instead contributes through two different time responses.

Keep the derived position, the recent relative position, and the recent relative motion or rejection bit. The instrument must form the derived statistic before the relative-speed cut, even for a later velocity loss. Otherwise this is a different experiment. Use the same independent delivery, retaining the recent position on failure.

Use the [two-orbit model](TWO-MISSIONS.md), the same amplitude labels and the corresponding host mass, .6 for A and .4 for B. Only one hidden pair per system. The wide motion has coefficients .4 and −.6 on A and B respectively. Reverse the light axes on B to couple the two placements to the same apparent relative perturbation on G. The recent selection and rejection probabilities then agree. The fit still has to pay for the real curvature of both components.

Before adding the shared differential trend, let C be the covariance of the four recent B parameters, D that of the difference between the recent stars and F that of the old A position including a stipulated independent, centered Gaussian registration error of SD .20 mas per coordinate. With K the horizontal stack of −I and T times I, the covariance blocks for the derived position and the recent difference are

```math
 \begin{pmatrix}
 F+KCK^T & -KD/2 \\[3pt]
 -DK^T/2 & D
 \end{pmatrix}.
```

The cross term follows by exchange symmetry. Add the shared linear trend on A. [Checks with independent noise columns](checks/baseline/anchor.py) include common scans, independent colour terms and the individual old position.

## Held score, new validation

Use the **unchanged** four-component rule trained for two old positions. In its working fit use the original covariance and omit the H slope. Recalibrate its threshold on fresh simulations of the new measurement with its actual covariance. For every physical type allow either A alone or the mixture with the stated upper probability on B. Mixing those two options covers the intervening probabilities. Each side can choose a different combination at each node.

On 5,242,880 fresh proposals, [the same bounds](FITTING.md) cost .00168 in numerical risk for these five comparisons. Before drawing, we also specified two mistakes to try. Take ordinary wide gravity with .18 independent hidden incidence, P = 80 years, J = .50 km/s and inner eccentricity .10. Put the hidden orbit on B half the time or always. The modern admission bounds keep the selected hidden probability below .183. Use the **A-only** threshold of 10.144149, which assumes the opposite placement.

The first case gave no positive lower bound on false alarms. In the second, false alarms have probability **at least 45.85%**. Bound the exponential moment at eight negative tilts with one-sided allowance .00001 each per case and charge the same small approximation error. Apply the exponential Markov bound to non-rejection including the Gaussian randomization. This costs another .00016 in numerical risk.

The counterexample violates the assumption of the A-only calibration. No equivalent failure is claimed for the procedure recalibrated over either possible host. In a real search, establishing the side of hidden motion could be harder than obtaining the old position.
