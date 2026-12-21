# What if the brightness is wrong?

[Study guide](README.md) · [Six-night calculation](checks/brightness.py) · [Failure test](checks/mismatch.py)

The [five-night rule](ADAPTIVE.md) uses the brightness of the
body in each image. Keep that rule fixed, but reduce the flux
in all three models by a factor $10^{-0.004}$, a change of just
0.01 magnitude. Recompute the two score distributions on each
date, including the motion model the test subtracts. The means
shift. The background noise stays fixed.

| Test quantity | At the design brightness | 0.01 magnitude fainter |
|---|---:|---:|
| False-alarm probability | below .00983 | above .01022 |
| Power under A | above .80169 | below .79724 |
| Power under B | above .80202 | below .79731 |

Why can the false-alarm probability go **up**? On the reference
path the filter now subtracts too much light. The difference
between an alternative image and the reference image is negative
near the reference position. The missing light can therefore
count as evidence for a different path. This is a failure of
one fixed rule. An observer told the new brightness could
recalculate the rule.

## A clock error and a missing night

Two [additional sensitivity checks](checks/timing_loss.py)
also use the three-orbit problem. In each, the rule remains
tuned to the original signals.

* Move all actual exposure centers **15 seconds earlier**,
  keeping the nominal filter clock. The calculated false-alarm
  probability exceeds .01012 and power under A drops below .79845.
* Suppose the first listed date, −56, is known to be unavailable.
  Start A at −54 and append −44 at the end of its list. Use the
  correct models for those nights but the same score updates and
  thresholds. False alarms exceed .01040 and power under A
  falls below .76315.

These are numerical checks on the fixed procedure, not new
thresholds for other calendars. They do not rule out a different
rule after removing a night or correcting the clock.

## A six-night rule for a brightness floor

Suppose each night's true flux is at least the reference
brightness used in the [experiment](EXPERIMENT.md). Allow any
larger scale factor on each night, separately under each
hypothesis. The measurement errors must still follow the same
background-dominated Gaussian model. No uniform guarantee is
claimed for changing noise, saturation or a missing night.

Subtract the original reference image from every record used.
Use days **−56, −54 and 2** as the first three measurements.
On this block, let $a$ and $b$ be the two concatenated image
differences and $Y$ the centered data. Take

```math
 U=\frac{(a-b)^TY}{\|a-b\|}.
```

* If $U\ge.68$, read −52, −48 and −46. Use the normalized
  projection along A on **all six** nights.
* Otherwise read −2, 4 and 6. Use the normalized projection
  along B on **all six** nights.

Report the alternative if the chosen projection reaches
2.58. At the brightness floor the two possible projections
are each standard normal under 0 before branch selection.
The false-alarm probability is at most $2\Phi(-2.58)$,
below .00989. No independence between choice and test is assumed.

Under A, $U$ has mean 2.0551 or more and the A projection
has mean at least 3.7434. Under B use $-U$, with mean at least
.9424, and the B projection, with mean at least 3.6093.
Each pair has positive correlation because the first contrast
also enters the second. More precisely, the covariance is
the mean of the signed first statistic divided by the mean of
the corresponding full projection. Each statistic has variance
one. Threshold events for positively correlated normal variables
have joint probability at least their product. Conditional on
the first variable, both probabilities are increasing in it.

Counting only selection of the appropriate branch and success
on that branch gives

```math
\begin{aligned}
 P_A &\ge \Phi(2.0551-.68)\,\Phi(3.7434-2.58),\\
 P_B &\ge \Phi(.9424+.68)\,\Phi(3.6093-2.58).
\end{aligned}
```

Both exceed .8034. The opposite branch can also report the
correct location.

## Why brighter is safe here

The argument uses a sign check specific to these images.
On every date used by a branch, its contrast has negative
inner product with the reference image and positive inner
product with its corresponding alternative. On each of the
three first dates, the contrast A minus B is positive on A
and negative on B. The smallest signed margin is above
.00017 in pixel-noise units squared. See the [independent
calculation](checks/orbit_enclosure.py).

Holding the noise fixed, extra flux cannot increase either
potential branch score under 0. Under A or B, extra flux can
only help the appropriate branch selection and its test.
The bounds therefore hold for arbitrary nightly increases
within the stated noise law. The eight-night fixed rule has
the same favorable test signs. The seven-night obstruction
survives because the constant-brightness case is still allowed.
This argument left the adaptive minimum at **five or six**.
The [draft preprint](paper/five-nights.pdf) settles it at
**five**, compared with exactly eight fixed nights. The
new rule changes the choice threshold and rounds the two
increments with a common random offset. Its proof allows a
brighter image to change which night is read next.
[Check the new result](paper/PROOF.md). The simpler rule in
this section makes just one intermediate choice.

## Size of an additional error

There is also a small neighborhood where the comparison
persists. Allow a further additive change of Euclidean norm
at most .005 in the *complete* vector of expected whitened
pixels across the 43 nights, with no covariance change.
An event of probability $p$ under a normal law can then
have probability at most $\Phi(\Phi^{-1}(p)+.005)$ and at
least the corresponding expression with a minus sign.
Project along the shift and take the most powerful
likelihood-ratio test. One can generate the full set of
images first and run any of the reading strategies on it.

Using 2.582 for the six-night cut and .00582 and .00388
as the fixed eight-night tail probabilities preserves both
targets. In the [seven-night bound](FIXED.md), first raise
the allowed size by the same normal shift, then transfer
the resulting power ceiling. It stays below .794. This is
a small total error allowance. It does not establish an
accuracy level attained by a real instrument.
