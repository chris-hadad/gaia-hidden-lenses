# The exact match

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[All monotone histories](GEOMETRY.md) · [Noise and power](CALIBRATION.md) · [Reproduce](checks/README.md)

The question is whether a particular turn in dark-energy density can be distinguished from **every** history that stays on one side of $`w=-1`$. We use a flat homogeneous background in general relativity with separately conserved matter, radiation and positive dark-energy density. This is a kinematic example. We do not assume a stable field theory for the turning history or its rivals.

## The experiment

Use $`x=1+z`$ between 1 and 3.4, $`H_{\rm ref}=70`$ km/s/Mpc, $`r_d=147`$ Mpc and $`r=.00009`$. Let $`m`$ and $`q(x)`$ be the matter coefficient and dark-energy density in reference critical units. With $`c=299792.458`$ km/s, define

```math
A_m(x)=m x^3+rx^4,\quad h(x)=(A_m(x)+q(x))^{-1/2},\quad K=\frac{c}{H_{\rm ref} r_d}.
```

The dimensional expansion rate is $`H_{\rm ref}/h(x)`$. In this note the shorthand $`H`$ denotes the *radial distance ratio*, not the dimensional rate. The ideal measurements are

```math
H=D_H/r_d=Kh,\quad M=D_M/r_d=K\int_1^x h(u)\,du,\quad V=D_V/r_d=(zM^2H)^{1/3}.
```

The [seven redshifts](REFERENCES.md#which-coordinates) give six $`M,H`$ pairs and one $`V`$. We use the first pair at .510, the last at 2.330 and the volume ratio at .295. The reference rate is a unit. We allow the present expansion rate to vary under the null. In the usual physical-density convention $`m=\omega_m/.49`$. It need not equal a matter fraction normalized by the fitted present rate.

## The turning model

Use one fixed target at $`m=.30`$,

```math
q_T(x)=.69991\,x^{-2.7}\exp[3.6(1-1/x)].
```

The present total is one. Conservation of the residual gives $`w=-1+xq'/(3q)`$. Here $`q_T'/q_T=(3.6-2.7x)/x^2`$, hence $`w_T=-1.9+1.2/x`$. The density peaks at $`x=4/3`$.

For rivals let $`m`$ range over $`[.28,.31]`$ or $`[.288,.31]`$. These are sensitivity bands. Every smooth positive density that is nondecreasing in redshift has $`w\ge-1`$, and every nonincreasing one has $`w\le-1`$. We call these the increasing and decreasing families, allowing flat segments in both. An exact member of either family defeats discrimination against their union. A zero density may occur in limits of observables. We never assign it a logarithmic derivative.

## First match the six pairs

Take $`m=.308`$ and $`b=1.5`$. For $`x\ge b`$ use
$`q_R=q_T-.008x^3`$. The two changes cancel in $`h^{-2}`$.
The derivative of $`q_R`$ is strictly negative there and the
endpoint at 3.4 is between .01190 and .01191. The last
radial node is only 3.330. On $`[1,b]`$ use
$`q_L=q_R(b)+a(b-x)`$, $`0\le a\le.005`$. The join value is
between .75058 and .75060. Subtract the target integral
from the rival integral from 1 to $`b`$, **without** $`K`$.
The [endpoint calculations](checks/linear.py) give

| Slope | Difference |
|---:|---:|
| 0 | (.00007393, .00007394) |
| .005 | (−.00015419, −.00015417) |

The integral is continuous and strictly decreasing in $`a`$,
so a unique root exists. For the piecewise join it is
within $`10^{-12}`$ of .0016193462262731244. At those two
ends the signs are again opposite with magnitudes above
$`4.5\cdot10^{-14}`$. The corresponding present rate is
about 72.052 km/s/Mpc. The rate is allowed to differ from
70. Every subsequent integral agrees because only this
first offset had to be matched.

**Remove the kink.** Extend $`q_L`$ through $`b+\delta`$ with
$`\delta=10^{-6}`$. On that small interval interpolate from
$`q_L`$ to $`q_R`$ using a nondecreasing smooth step with all
derivatives flat at the ends. One is the cumulative integral
of $`\exp[-1/(u(1-u))]`$ on $`0<u<1`$, normalized to one.
There $`q_R'\le-.024b^2<-.005`$, so $`q_R\le q_L`$ and the
derivative term from the step is nonpositive. Positivity
holds and $`0<h<2`$. The integral change has modulus less
than $`2\delta`$, far smaller than both original sign margins.
Adjust the slope again by continuity to match through
$`b+\delta`$. It is strictly between the original endpoints.
Every point and integral from $`x=1.510`$ onward now agrees
**exactly for a smooth, strictly decreasing positive history**.
The quoted numerical slope locates the original kinked root.
No numerical slope is asserted to give mathematical equality.

## What adding the low-redshift row actually changes

Write $`t=1.295`$, $`X=1.510`$, $`B=3.330`$ and
$`v_m(x)=q_T(x)+(.3-m)x^3`$. Every radial equality fixes
the residual at that node to $`v_m`$. Write $`D`$ for the
target integral through $`X`$, $`L_m(c),R_m(c)`$ for the
constant-density integrals before and after $`t`$ through
$`X`$, and $`h_m(t,c)`$ for the corresponding radial height.
All three are in reference units. The last radial point
requires $`m<m_{\rm end}=.3+q_T(B)/B^3`$ for positivity.

* For a decreasing density, $`D\le L_m(v_m(X))+R_m(v_m(X))`$.
  The right side increases strictly with $`m`$ since fixing the
  final height replaces the matter term by $`m(x^3-X^3)`$
  plus a fixed function. This is the complete prefix test
  when only the six pairs are required.
* Restore the isotropic BGS measurement. Define $`u_m`$ by
  $`K^3(t-1)L_m(u_m)^2 h_m(t,u_m)=V_T^3`$. This equation
  is strictly decreasing in the unknown. The effective
  constant on the first interval is at least the density at
  $`t`$, so the measured volume at any given first integral is
  at least the constant-density volume there. Consequently
  a volume match requires $`a=\int_1^t h\le L_m(u_m)`$. Hence
  **$`D\le L_m(u_m)+R_m(v_m(X))`$**. At fixed $`a`$, increasing
  $`m`$ and adjusting the constant to preserve $`a`$ makes
  $`h(t)`$ smaller. Indeed the two denominator curves differ
  by an increasing affine function of $`x^3`$ crossing zero
  inside the cell. Thus the first term on this new right
  side increases too. All required inverses are interior,
  as can also be checked at the two band extremes.

At .308 the original slack +.00042149 becomes **−.00005223**.
No decreasing history at that matter value can match the
additional measurement. At .309 the revised slack is positive,
+.000007889. This distinction would be lost by checking
just one rival. The following endpoints characterize the
**closure**, including histories with arbitrarily narrow
layers. Values in a row are simultaneous constraints.

| Required ratios | Lowest $`m`$ for a decreasing copy | Highest $`m`$ |
|---|---|---|
| 12 | [.30633500889, .30633500890] | [.3091424512749, .3091424512750] |
| 13 | [.30886880024, .30886880025] | Same |

For sufficiency, at the lower endpoint use a constant
through $`X`$ for 12. For 13 use $`u_m`$ through $`t`$, then
$`v_m(X)`$ up to $`X`$. Their downward jump exceeds .0058,
and the second condition is saturated. From $`X`$ to $`B`$ use
$`v_m(x)`$, already strictly decreasing. Extend constantly
after $`B`$. Raising $`m`$ from either minimum subtracts
$`\Delta m\,x^3`$ through $`B`$, preserving every prediction
and the order. Positivity follows from the final value for
any strict interior $`m`$. On each open cell the adjusted
history is now strictly decreasing, so its integral lies
strictly between the constant endpoint integrals. Keep
the nodes fixed, approximate a constant plateau with smooth
steps flat at the ends and tune its height by continuity to
give the exact integral. This works independently in every
cell, including the one following the jump. Extend flat
beyond the last node. At the 12-row minimum a flat prefix
works exactly with the same later construction. At the
13-row minimum both equalities force the jump, which excludes
a continuous match. At the upper endpoint the final residual
vanishes. Neither endpoint exception changes a positive-noise
power ceiling.

### An explicit 13-row match

Set $`m=.309`$. The following numbers locate parameters
defined by equations, from the [checked bracket](checks/edges.py).
Keep $`q=u_m\simeq.7510479990052`$ through $`t`$.
It predicts the exact volume $`V_T\simeq7.58641702`$ and
$`H_0\simeq72.07410`$ km/s/Mpc. Set a plateau on $`(t,X)`$ at
the unique $`c`$ solving $`R_m(c)=D-L_m(u_m)`$, approximately
.745158821961. Its right endpoint must be
$`v_m(X)\simeq.745011281914`$. Keep $`v_m(x)`$ from $`X`$ through
$`B`$, where it is still .00526016.

To retain the entire high-redshift curve, make the first
smooth step on $`[t,t+10^{-7}]`$ and blend into $`v_m`$ on
$`[X-10^{-7},X]`$. Use the endpoints returned by the checker, approximately
.74513882 and .74517882. The original sign margins exceed
$`10^{-6}`$. Smoothing changes the integral by less than
$`4\cdot10^{-7}`$ since $`0<h<2`$. On the latter step the
adjusted target is below both plateaus ($`|v'_m|<1`$ there),
so both blends are decreasing or flat. Adjust the plateau
to restore exact equality. After $`B`$, multiply the derivative
by a smooth cutoff from one to zero in .0001 and integrate
it, then keep the residual constant. The drop is below
.0002 by the derivative formula. The history is smooth,
positive and nonincreasing through 3.4. It need not obey
the cancelling formula after the last measured redshift.


[An independent calculation](checks/independent.py) repeats the solution with composite Simpson integration in the scale factor. Its smooth plateau is approximately .74515882036. The thirteen ratio differences must be below $`2\cdot10^{-9}`$ in the numerical check. The opposite signs above establish exact existence independently of this tolerance.

## Consequence

Any procedure with a false-positive probability of at most 5% under every non-crossing history must have power at most 5% against this target if the thirteen predicted coordinates determine the noise law. The smooth copy gives the same distribution. A 5% random decision attains that ceiling. Reducing measurement errors cannot remove this particular ambiguity. [Bounding the allowed rate of change](SLOPE.md) is a different restriction.
