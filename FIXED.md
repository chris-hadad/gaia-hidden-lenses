# Why seven nights chosen in advance fall short

[Study guide](README.md) · [Experiment](EXPERIMENT.md) · [Calculation](checks/calendar_bound.py)

We know the 43 available dates. Each gives three numbers,
the entries of the [two-by-two matrix](EXPERIMENT.md#from-images-to-two-scores)
of inner products. A night can be very good for one alternative
but give almost no information about the other.

| Eight nights in the first season | Distance from reference to A | Distance from reference to B |
|---|---:|---:|
| Near the middle | 0.120 | 5.037 |
| Near the two ends | 4.306 | 0.708 |
| A mixed schedule | 3.457 | 3.626 |

Distances are in units of noise on the complete pixel record.
The middle dates are −6, −4, −2, 2, 4, 6, 8, 12. The ends are
−56, −54, −52, −48, 52, 54, 56, 58. The mixed set uses the first
four of those early dates and −2, 2, 4, 6.

## Eight are sufficient

Subtract the reference image on each selected night. Concatenate
the differences between each alternative and the reference across
the selected dates, giving vectors $a,b$ as in the experiment.
For A, project the centered image onto the unit vector along
$a$. This gives a standard normal under the reference and a
normal of unit variance and mean $\lVert a\rVert$ under A. Likewise for B.

Use the mixed set. Allow .006 false-alarm probability for the
A test and .004 for B. Choose the alternative direction if
either fires. The total false-alarm probability is at most
.01. With $\Phi$ the standard normal CDF, the chance of the
correct test firing is at least

```math
\Phi(3.4565+\Phi^{-1}(.006)) > .827
\quad\text{or}\quad
\Phi(3.6260+\Phi^{-1}(.004)) > .834,
```

respectively. No independence between the tests is needed.

## A bound against every fixed schedule

Any rule using fewer than seven dates can be given seven and
ignore the extra data. We will even allow a random choice of
calendar, independent of the images, with the false-alarm
probability controlled only **on average** over that choice.

For now fix seven dates. Let $X=\lVert a\rVert^2$, $Y=\lVert b\rVert^2$,
$D=\lVert a-b\rVert^2$. Write $\alpha$ for the probability of reporting
the alternative location under 0, and $\beta_A,\beta_B$
for the corresponding probabilities under A and B.

**Split the decision.** Whenever the rule chooses the alternative
location, give that choice to A or B according to which of their
two likelihoods is larger. The chance of assigning to the other
orbit under either alternative is at most
$\Phi(-\sqrt{D}/2)$. This follows by projecting onto the difference
of the two means and cutting halfway. The two assigned events are
disjoint under 0.

**Charge for each false alarm.** At a positive price $\lambda$,
the chance of an event under A minus $\lambda$ times its chance
under 0 is at most the integral of the positive part of the
difference of those weighted densities. For Gaussian means
separated by squared distance $s$, the answer is

```math
 H(s)=\Phi(z)-\lambda\Phi(z-\sqrt s),\qquad
 z=\tfrac12\sqrt{s}-\frac{\log\lambda}{\sqrt{s}}.
```

Use $\lambda=20$ and $H(0)=0$. Apply the bound to the two
assigned events. Even a randomized test satisfies

```math
 \min(\beta_A,\beta_B)
 \le \frac{\beta_A+\beta_B}{2}
 \le 10\alpha+\frac{H(X)+H(Y)}2+\Phi(-\sqrt{D}/2).
```

The middle quantity is useful because it averages over a
random calendar. Avoid taking the minimum before averaging.

## Why sorting 43 weights suffices

All three squared distances add over dates. It is enough to
bound each function above by a line. Use the tangents to
$H/2$ at 10.3 and 12.3 for $X$ and $Y$, respectively.
These are global upper bounds on the nonnegative axis.

To see this, write $\phi$ for the standard normal density.
The derivative of $H/2$ is $\phi(z)/(4\sqrt{s})$. The logarithmic
derivative of this slope is

```math
-\frac18-\frac{1}{2s}+\frac{(\log\lambda)^2}{2s^2}.
```

Thus the function is convex up to $2\sqrt{1+(\log\lambda)^2}-2$,
and concave afterward. The tangencies are in the concave region.
Their intercepts are positive, so the bounds also hold on the
convex part by comparison at its endpoints. Denote the two lines
by $pX+b_1$ and $qY+b_2$.

The seven smallest and seven largest nightly contributions to $D$
give $12.33\le D\le22.33$. The decreasing function
$\Phi(-\sqrt{D}/2)$ is convex on this interval. Use its secant
$mD+r$ there. The result is

```math
 \frac{\beta_A+\beta_B}{2}
 \le 10\alpha+b_1+b_2+r+
 \sum_{t\ {\rm chosen}}(pX_t+qY_t+mD_t).
```

| Quantity | Approximate value |
|---|---:|
| First slope, intercept | .0248080, .0632362 |
| Second slope, intercept | .0189779, .1288902 |
| Secant slope, intercept | −.00304990, .0771747 |
| Sum of the seven largest weights | .4209417 |

The largest seven weights occur on −56, −54, −52, 2, 4,
−2 and 6. They bound the sum on *every* calendar. The same
bound holds after averaging. At 1% false alarms, including the
[numerical allowance](ERRORS.md), the average power is **below
.79027**. At least one alternative must miss the target.
Eight is therefore the fixed minimum for this experiment.

Choosing a date using an earlier image changes the argument.
Conditioning on which calendar was selected could then tell
us something about the earlier pixels. The fixed-schedule
Gaussian calculation would no longer apply.

[How five nights work](ADAPTIVE.md) · [Why brightness matters](BRIGHTNESS.md)
