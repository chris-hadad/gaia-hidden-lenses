# The two rulers and the observation law

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

## Fixed late experiment

Set $`x=1+z`$, $`L=3.4`$, $`A_m=mx^3+.00009x^4`$,
$`h=(A_m+q)^{-1/2}=70/H`$ in conventional Hubble units,
$`I(x)=\int_1^x h`$, $`U=299792.458/70`$ Mpc. Use flat geometry,
standard photon propagation and separate conservation. The fixed
turn has $`m=.30`$, $`b=.02244`$ and

```math
q_T(x)=.69991 x^{-2.7}\exp(3.6(1-1/x)).
```

For this split $`w=-1+xq'/(3q)`$ crosses −1 at redshift ⅓.
Retain the full union of positive smooth nondecreasing and
nonincreasing densities over $`[1,L]`$ including constants,
no bound on the present rate or slope. Use $`m`$ in [.28,.31]
and separately [.288,.31], $`b`$ in [.020,.025]. A rival in
the narrower band also works in the wider one. A positive
test must cover the entire stated band.

* At .295 use $`(U/r_d)(zI^2h)^{1/3}`$. At .510, .706, .934,
  1.321, 1.484 and 2.330 use $`(U/r_d)(I,h)`$ in that order.
  Retain the full v2.6 law and separately Table 4 errors.
* Keep all 2,884 nominal rows at corrected position `zHD`.
  The [heliocentric factor](UNITE.md) cancels in
  $`5\log_{10}(I/I_T)`$ mag. Add a free constant per survey
  label under each hypothesis. Keep the entire published
  precision and all repeats, with no duplication of a noise
  or calibration allowance. Use a single target offset vector
  for all rivals. Zero is a feasible choice. Refit the rivals
  in the actual joint metric. No additional link assumed.
* Stipulate one Gaussian vector with common known covariance
  centered at **each** predicted vector. Initially independent
  candle, acoustic ratio and early blocks. No fit of measured
  means, no inference from the published posterior as a sampling
  law. Keep [the older control](CALIBRATION-PRICE.md), fixed 147 Mpc
  with independent reading of $`m`$ at .00225 SD, separate.

## New coordinates and two rulers

Use $`d=(\omega_{bc},b)=(.49m,b)`$ in this idealized split.
Consider the three-coordinate law $`(d,t)`$ with $`t=100r_*/D_M(s)`$,
$`s=1091`$ in **x**, $`D_M(s)=U I(s)`$, $`t`$ in 100 times radians.
Do not add an independent matter measurement or a second draw
of either ruler. Delete the angle in covariance to recover the
two-coordinate design. Compare [the two orders](checks/angle/early.py),
the transform to $`(m,b)`$, exact rational pivots and regression
against full whitening. Perturb axis order, sign, the factor of 100,
the use of a conditional precision slice, the independent-angle
shortcut and a wrong horizon. Under $`V=\operatorname{cov}(d)`$,
$`c=\operatorname{cov}(d,t)`$, $`a=c^tV^{-1}`$ and
$`\sigma^2=C_{tt}-ac`$, the additional whitened difference is

```math
u_j=(t_j-t_T-a(d_j-d_T))/\sigma.
```

Use the same $`a,\sigma`$ on both sides. A unit conversion requires
both covariance axes. Retain the [physical limitations](RULERS.md#what-was-compressed)
of these explicit laws.

1. **Scaled.** Use $`r_d=147(m/.30)^{-.23}(b/.02244)^{-.13}`$ Mpc
   and $`r_*=r_d/1.02`$. These are definitions. The first comparison
   therefore adds only the angle to the inherited shared-ruler
   measurement. The assumption that neither ruler responds to the
   tiny residual at early times is part of this law.
2. **Integrated.** Keep exactly the same $`A_m`$ and ideal massless
   radiation term, take $`\omega_\gamma=.49(.00009)/ (1+(7/8)(4/11)^{4/3}3.044)`$ and set $`d_{\rm drag}=1061`$ in $`x`$.
   For $`y=d_{\rm drag},s`$ set the respective rulers to

```math
r(y)=U\int_y^\infty
 \frac{h(x)}{\sqrt{3(1+3b/(4\omega_\gamma x))}}\,dx .
```

Use both outputs together. Keep the same *late history* target
but recompute its ratios too. This changes the forward model,
so compare angle present and absent within that law. Fixed
indicative epochs, radiation extrapolated to infinity and
simplified sound speed are deliberate idealizations. See the
[truncation and differential response checks](TRANSFER.md).

## Who chooses the unmeasured distance?

Use the same positive smooth extension domain for all histories
except for the sign restrictions under test. For $`x\ge B=11`$
cap $`q\le E=2`$ so the early excess relative to $`A_m`$ is at
most $`2/(.28x^3)`$ on both sides. This is a chosen early condition,
not a bound inferred from data. For $`L<x<B`$ there is no such cap.
The **local** null has no further sign condition. The **global**
null continues the given sign throughout. In each compare first
to the analytic $`q_T`$ continued as written. Also consider worst
power over continuations of that same late turn, arbitrary in
the local experiment and continuing its last, falling sign in
the global one. All must meet the same early condition.
One target at a time. A fixed-extension failure does not depend
on giving the target additional freedom. A worst-case failure
need not hold for a specified other extension.

[Attainable distances](RIVALS.md) · [Why the unobserved path matters](HIDDEN-DISTANCE.md)

**The printed covariance can define a synthetic experiment. It does
not certify that experiment.** See [sources and credits](REFERENCES.md#the-microwave-background-angle). Only
uncertainties and physical definitions enter from the new literature.
Aggregate fitted values were visible in reading papers. No use of
their measured means as data or to choose a test. The baryon reference
0.02244 is inherited from [the original synthetic design](CALIBRATION.md).
It coincides with a rounded published number. This is an informed
design study without any claim of blind selection.

## What was compressed?

[Lodha, Jiang, Mukherjee & Shafieloo, v1, §§II–V](https://arxiv.org/html/2611.33334v1)
combine primary Planck PR4, ACT DR6 and SPT-3G D1 spectra with a
joint lensing reconstruction. The baseline uses scale cuts to limit
overlap, low-multipole polarization and lensing cross-covariances.
It marginalizes foregrounds, calibration, primordial parameters,
optical depth, residual integrated Sachs–Wolfe amplitude and a flexible
six-node lensing spectrum. The priors include broad uniform choices
on sampled parameters including a proxy angle and separate baryon
and cold densities. The delivered angle and summed density are
derived. Appendix C checks lensing priors. The fit assumes standard
recombination and early perturbations.

[Equation 19](https://arxiv.org/html/2611.33334v1#S4.E19) and
[PDF p. 10](https://arxiv.org/pdf/2611.33334#page=10) were read
in opposite orders for [the two transcriptions](checks/angle/early.py).
Both renderings are of the same source. In the order $`100\theta_*`$,
$`\omega_b`$, $`\omega_{bc}`$ the entries are

```math
10^{-9}\begin{pmatrix}
 44.434&4.1749&-79.866\\
 4.1749&9.8960&-42.219\\
 -79.866&-42.219&1221.7
 \end{pmatrix}.
```

The object is a marginal posterior for use as an acoustic prior.
Gaussian posterior diagnostics, agreement with a full comparison in
a parametrization, and stability across a cosmological constant,
floating neutrino mass, two-parameter evolution, five bins and
interacting matter do not supply the distribution of an estimator
under repeated observations at arbitrary truth. Even with flat
sampling priors, parameter transformations, nuisance integration
and conditioning persist. To move beyond a forecast would require
a defined estimator or likelihood with a calibrated conditional
response, covariance, tails, nuisance treatment, selection and
coverage over the histories being tested. The source warns against
a frequentist significance from this prior's cost. No inversion
of that cost into an observed significance here.

Section VI uses DESI and Union3.1 for later joint studies.
The baseline covariance comes from the CMB analysis. We do not
use the later posterior, add a second matter or ruler datum, assume
Union3.1 equals Unite, or count the lensing samples twice.
Separate inputs do not certify independent errors. Large-scale
structure is seen in [galaxy and microwave lensing cross
correlations](https://arxiv.org/abs/2111.09898). [Unite §7.1](https://arxiv.org/html/2609.05053v2#S7.SS1)
uses a line-of-sight correction. Neither gives a cross block
between the three specific summaries used here. Block independence
is a choice to challenge, with [an explicit alternative](TRANSFER.md#dependence-and-sampling).

## Physical transfer

Write $`x=1+z`$. The coefficient of $`x^3`$ in $`H^2/70^2`$ multiplied
by $`(70/100)^2`$ is the present physical density of the separately
conserved pressureless component. $`H_0`$ need not be 70.
Only in the assumed split without nonrelativistic neutrinos or
interactions is this $`\omega_{bc}=0.49m`$. Baryons are a part
of it, not an extra term. For evolving cold matter, [Eqs. 15–16](https://arxiv.org/html/2611.33334v1#S4.E16)
require the density at the model's last scattering diluted to
today as if it were conserved thereafter. The baseline has
$`N_{\rm eff}=3.044`$ and one 0.06 eV massive neutrino. It does not
put that mass into $`\omega_{bc}`$. Relativistic, transitioning and
late massive neutrino backgrounds need a distinct term. A single
constant shift of all predicted density readings would cancel in
our comparison, but a change in the background, response or ruler
generally does not. [Pedrotti et al.](https://arxiv.org/abs/2610.08728)
test failures of a different CMB compression for altered matter
evolution. [CMBComp](https://arxiv.org/abs/2606.18455) studies other
compressed likelihoods. Neither validates a uniform law here.

In flat geometry $`D_M=(1+z)D_A=c\int_0^z dz'/H(z')`$ in Mpc.
The acoustic angle in radians is $`r_s(z_*)/D_M(z_*)`$.
[Lodha et al., Appendix A](https://arxiv.org/html/2611.33334v1#A1)
use CAMB's derived angle with CosmoRec and unity Thomson optical
depth **excluding** reionization. CLASS's maximum of visibility
is a different choice, and its total-depth option needs reionization
off to match this convention. The authors report a shift near 15
posterior standard deviations if left at default. A fixed redshift
in our control is only a stipulated epoch.

[DESI 2024 VI, §2.1, Eqs. 3–5 and 44](https://arxiv.org/html/2404.03002v3)
distinguish baryon drag near $`z=1060`$ from photon last scattering
near 1090. Integrate sound speed divided by $`H`$ **from** the chosen
epoch in redshift **to infinity**. The baryon loading uses photon
density, not all radiation. The earlier epoch has the shorter ruler.
The local fit for $`r_d`$ uses total physical matter today under
standard assumptions. Its slopes and the approximate 1.02 ratio
from [Lodha et al., §II](https://arxiv.org/html/2611.33334v1#S2)
provide transparent control laws. Neither formula is a uniform
error estimate. We use a second, explicitly simplified two-integral
law with fixed epochs. It cannot substitute for a recombination
calculation or the massive-species transfer.
