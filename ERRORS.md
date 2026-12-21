# Numerical checks and allowances

[Study guide](README.md) · [Reproduction](checks/README.md)
· [Five-night rule](ADAPTIVE.md)

The five-night power is close to the specified 80% threshold.
Here is how we checked the inputs, the integration and the sums.
All intervals refer to this artificial experiment. The checks
use ordinary software and explicit error allowances. No proof
assistant or independent human review is being claimed.

## Orbits and images

[The short calculation](checks/three_orbits.py) uses orbital axes
and bisection on Kepler's equation. [The second calculation](checks/orbit_enclosure.py)
works in a grid of multiples of $10^{-38}$, rounding the lower
and upper endpoints outward. It uses the decimal representations
of the parameters and the gravitational constant. The image model
has three equally weighted shutter nodes. A continuous shutter
would be a different experiment.

The second calculation propagates the eccentric anomaly
increment $D$. With initial radius $r$, semimajor axis $a$,
initial eccentricity components $e_s=e\sin E_0$ and
$e_c=e\cos E_0$, and mean motion $n$, it solves

```math
D-e_c\sin D+e_s(1-\cos D)=n t
```

and combines initial position and velocity with coefficients
$1-a(1-\cos D)/r$ and $t-(D-\sin D)/n$. The derivative in
$D$ is at least $1-e$, above .75 here. Twice the residual
bounds the error in the proposed root. The light-time equation
has derivative at least one minus the maximum orbital speed
divided by light speed, above .99. Again use twice the residual.
The guesses do not need a convergence assumption.

Trigonometric series are checked after range reduction to
absolute arguments below four. For the normal density $\phi$
on a local interval, its Taylor coefficients satisfy
$k c_k=-x c_{k-1}-c_{k-2}$ with $c_0=\phi(x)$ and $c_1=-x\phi(x)$.
The Fourier integral for the normal density bounds its derivative
of even order $k$ in absolute value by
$(k-1)!!/\sqrt{2\pi}$. Integrating the series for each pixel
edge over at most 1/8 with 24 terms costs under $10^{-34}$
in truncation. This checks the light normalization, which
pixel centers to use, the two return locations and all three
inner products on every date. The absolute difference from
the short calculation is required to be below $4\times10^{-10}$
per entry. The [brightness](BRIGHTNESS.md) signs are checked
using the original images.

## Gaussian cells

[The integration](checks/finite_scores.py) uses the joint
normal law of the two log likelihood increments. It needs a
361 by 361 array per date and hypothesis. Use nearest tenths
for the five-night witness and round down for the four-night
bound. Each axis ranges from −180 to 180 in integer units.
Mass outside the box is assigned the specified zero value.
It is never redistributed as usable observations.

**Input error.** The matrices have smallest eigenvalue above
.00025, checked by a two-dimensional determinant. An error
of at most $4\times10^{-10}$ in each entry gives a relative
operator error $r\le3.2\times10^{-6}$ after whitening.
The mean displacement in the same coordinates is below
$10^{-7}$. For the two Gaussian laws the relative entropy
is bounded by

```math
 \frac12\left(10^{-14}+\frac{r^2}{1-r}\right).
```

Apply $x-\log(1+x)\le x^2/(2(1-r))$ on $|x|\le r$ to
the two relative eigenvalue changes. Total variation is at
most the square root of half this entropy, below .0000017.
Thus any next value in $[0,1]$ changes by less than that
amount. Nominal error in a score mean is at most
$1.5\cdot4\times10^{-10}$ per coordinate.

The [clock check](checks/timing_loss.py) keeps the filters
fixed. For each of the nine reachable nights, recompute all
three true images with all three shutter nodes shifted
by exactly −15 seconds. Subtract the nominal images on the
union of the two supports and project each difference onto
both original score directions. Check all 54 scalar shifts
against independent fixed-point intervals before integrating
the changed laws. The additional mean error per coordinate
must be below $4\times10^{-10}$. In the separate dimming
case a brightness projection error below $10^{-8}$ is
multiplied by a fractional flux change below .01 in absolute
value. In either control the combined error is at most
$10^{-9}$ per coordinate. Thus the whitened norm is at most
$\sqrt{2}\cdot10^{-9}/\sqrt{.00025}$, still below $10^{-7}$.
The covariance is unchanged. The missing-date replacement
uses only the original 43 laws.

**Quadrature.** Standardize the larger-variance coordinate,
integrate the other by conditional normal CDF differences,
and divide each outer bin into four panels. A three-node
Gauss rule integrates degree five exactly. For standardized
correlation $\rho$, each panel width $h$ satisfies
$h/\sqrt{1-\rho^2}\lt .046$. Dropping full rows or columns
beyond ten standard deviations costs less than $10^{-21}$.

For a panel and one conditional cell, subtract the degree-five
Taylor polynomial about the center. The absolute error of both
the integral and the positive quadrature together is at most
$h^6/1920$ times the integral of the absolute sixth derivative.
This follows from the integral remainder, distance at most
$h/2$ and total weight $h$ for each of the two operations.
Summing over the inner cells costs at most the corresponding
integral for the joint density. Conditional on the inner
coordinate, the outer law is normal of variance $1-\rho^2$.
Cauchy–Schwarz and the squared norm $6!$ of the sixth
probabilists' Hermite polynomial bound the total error by

```math
 .046^6\,\frac{\sqrt{720}}{1920} \lt 1.4\times10^{-10}.
```

**Floating point.** The implementation assumes ordinary
binary64 arithmetic. A 60-digit density and CDF table at
multiples of 1/64 anchors a local polynomial of degree seven
for the density and its integral. The same even-derivative
bound gives a density remainder below $4\times10^{-17}$.
Tails past 12 use the endpoint. The conditional standard
deviation is at least $1/\sqrt 2$. Standardized edges
have magnitude below 1,600, and retained outer arguments
are smaller than 11 in magnitude. There is no subtraction
of nearly equal *variances* in the conditioning formula.

We allow $10^{-9}$ absolute error per conditional CDF
evaluation including its argument. This is conservative
relative to binary64 rounding of the elementary operations
here. The normalizing divisions use scales of at least
$\sqrt{.00025}$ and the local series uses steps at most
1/64. The 361 differences, with two edges each, cost
less than $8\times10^{-7}$ after weighting. Allow another
$3\times10^{-7}$ for density weights, summation, clipping
and mass bookkeeping. The control calculation used a
different two-node rule with shorter panels and the SciPy
normal CDF, checking every transition used for the four-night
bound and both alternative branches. The largest summed
absolute discrepancy was below $5.4\times10^{-9}$.
The control is a cross-check, separate from the allowances.

## Discrete sums

Round cell masses down in trillionths. The loss across the
array is at most $361^2/10^{12}$. A check ensures that the
stored mass is at most one. Clipping the negative tail of an
approximation and removing a possible overshoot can only
reduce one-sided excess mass, with the error already allowed
above. Round each continuation value down in hundred-millionths.
Convolve the arrays with **exact integer products**. Pack rows
with zero padding into base $10^{21}$. Each coefficient is at
most $10^{12}10^8=10^{20}$ since the total kernel mass is
bounded. No carry can cross to the next coefficient. Trap
inexact multiplication. Taking only the high digits implements
the downward division. The [small tests](checks/test_replay.py)
compare this with direct sums.

Use a combined allowance of .000005 per step. A probability
average with total mass at most one, a pointwise choice and
a minimum are nonexpansive in maximum absolute error. Add
the allowances across the horizon. The five-night intervals
include .000025 each way. The four-night calculation lowers
the normalized cost by .000020 before converting to power.
For [fixed choices](FIXED.md) and the simpler six-night check,
the displayed bounds use conservative rounding and the code
allows a further .00002 for the relevant norms or final sum.

A separate forward calculation propagated probability from
the starting state using ordinary floating-point Fourier
convolutions. It gave .00979890, .80171875 and .80205464
for the reference, A and B. The quoted bounds come from
the backward calculation. Neither calculation uses a random
sample of successful histories.
