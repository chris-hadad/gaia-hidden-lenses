# What supplies the numerical bounds?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

Changing a numerical optimizer, or even using one that stops early,
must leave a valid, possibly wide, bracket. The proposed densities
and score weights are decimal numbers. Re-evaluate them from scratch.
[Quadrature](checks/analytic.py) · [interval arithmetic](checks/bounds.py) ·
[pressure tests](checks/test_reader.py) · [replay](checks/README.md).

## Integrals

On $`1\le x\le3.4`$ take $`0\le m\le1`$, $`0\le c\le1000`$ for
**evaluation** at finite constants. The analytic inequalities
range over all $`c\ge0`$ including the limit at infinity.
In a complex circle of radius .08 about a real center, each
positive monomial up to degree four changes by at most
$`(1.08)^4-1<.361`$ times its center value.
For $`q_T`$, the modulus of the change in its analytic logarithm
is at most $`(2.7+3.6)\,.08/.92<.548`$. The relative change in
$`q_T`$ is below .731. For the first linear join segment
the absolute change is at most $`.005(.08)`$ with center
above .75. Hence each total squared expansion rate stays
inside a disk of relative radius .74 around a positive
center at least .00009. The real branch of its inverse square
root extends analytically. The modulus of either $`h`$ or $`h^3`$
is below $`10^7`$. The argument applies to each open cell separately.
It does not require the approximated history or survey response
to be analytic across a jump.

Use at most 96 panels of length at most .025 in the full interval.
On each, rescale to $`[-1,1]`$. The Taylor coefficients at the
midpoint are bounded by $`10^7(5/32)^j`$ by Cauchy's inequality.
The [24 positive weights](checks/analytic.py) integrate the **average**
on this interval. Their nodes lie inside it. Their exact rational
moment residuals through degree 47 are smaller than $`10^{-58}`$,
checked independently of the iteration that creates them.
The worst absolute integral error is therefore below

```math
\frac{2.4\cdot10^7}{1-5/32}
\left[10^{-58}+(2+10^{-58})(5/32)^{48}\right] < 10^{-29}.
```

The checker uses 65 significant digits, nearest-even arithmetic,
and the correctly rounded decimal square root, log and exponential.
Here is a conservative ledger for rounding in the integrands.
There are fewer than 2,400 abscissae. With endpoints given as
decimals, all node shifts are below $`10^{-59}`$ and absolute
weight errors below $`10^{-60}`$ (under 20 arithmetic operations,
all intermediates below 200). Even $`|d(h^3)/dx|`$ is below
$`10^9`$ by the same disk bound. The target logarithm uses arguments
in $`[1,3.4]`$, depends on quantities below 10, and is stable
in **absolute** error at $`x=1`$. Even allowing $`10^{-55}`$ absolute
roundoff in the squared expansion rate, the derivative of
$`u^{-3/2}`$ on $`u\ge.000089`$ is smaller than $`3\cdot10^{10}`$.
Positive weighted summation, elementary powers at most four,
and division thus leave ample room inside $`10^{-35}`$ for
roundoff.

## Which error allowance applies?

* The ordinary integrals are enclosed with $`10^{-23}`$
  absolute padding. [The chain calculation](checks/geometry.py)
  uses this also for point values and $`10^{-55}`$ for $`K`$.
  The steeper [power ramps](SLOPE.md) have a separate disk
  estimate and $`10^{-22}`$ padding.
* [The scalar endpoint calculation](checks/edges.py)
  uses $`10^{-50}`$ for the target density, direct point
  heights and $`K`$. For these heights the squared rate
  exceeds .25 throughout the actual evaluations, including
  the low-redshift and window checks. The derivative of
  $`u^{-1/2}`$ there has magnitude at most 4. The
  $`10^{-55}`$ roundoff budget on the squared rate thus
  contributes less than $`4\cdot10^{-55}`$ to the height.
  Taking its square root and reciprocal adds less than
  $`10^{-60}`$. The target log and exponential use bounded
  arguments as above. The only rounding in $`K`$ is the
  division of 299792.458 by 10290, with error below
  $`10^{-62}`$. The tighter point calculation is never
  used in place of an integral enclosure.
* [The first matching check](checks/linear.py) pads each
  difference by $`3\cdot10^{-23}`$. Two terms cover the
  two integrals and one covers the join value and subtraction.
  Both endpoints of the slope bracket still have sign
  margins above $`4.5\cdot10^{-14}`$. For the window
  comparison the corresponding differences carry
  $`10^{-21}`$ padding. In the external-calibration
  calculations a preassembled target BAO coordinate
  is padded by $`10^{-18}`$ after scaling and transformation.

The [geometry check](checks/geometry.py) uses these padded quantities
and outward rounding at every subsequent interval operation.
An interval inverse must exclude zero. A square root only
clips a negative lower endpoint on a known nonnegative argument.
A cube root bracket must also pass exact rational cubing.
A covariance solve uses interval elimination with strictly
positive pivots. Inputs to a claimed bound must be exact
decimals, enclosed quantities or exact transforms of them.
Display brackets round outwards. Multiple tests in the same
floating library would not supply that guarantee.

## Probabilities

For $`|s|\le12`$ use the integrated series of $`\exp(-t^2/2)`$
through term 360. The absolute error is less than
$`12\cdot72^{361}/361!<10^{-85}`$, by Taylor's theorem on
the negative real axis. The sum of absolute term magnitudes
is below $`12\exp(72)<2.3\cdot10^{32}`$. With fewer than
3,000 rounded operations along any recurrence and summation
path, a $`10^{-28}`$ allowance includes roundoff, the stated
digits of $`\pi`$ and truncation. For $`|s|<2`$ the same accounting
gives error below $`10^{-55}`$. Check the .95 and .80 quantiles
by moving $`10^{-28}`$ to either side in this smaller region.
Use $`10^{-25}`$ padding in prices. Outside 12 use the Gaussian
tail bound $`\phi(12)/12<2\cdot10^{-33}`$. These controls concern
a specified Gaussian law. They give no accuracy guarantee for
survey compression, physical calibration or representativeness.

## A second calculation

[The independent example](checks/independent.py) solves the volume and first integral with a different smooth step and a numerical bisection. It integrates in scale factor $`a=1/x`$ with weight $`1/\sqrt{ma+r+a^4 q(1/a)}`$. It checks the example in the figure to a finite tolerance. The proof of exact agreement uses the opposing signs on either side of the solution.
