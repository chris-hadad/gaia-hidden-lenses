# Does the copy require an extreme equation of state?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**For exact agreement, yes. For losing almost all power at
the released noise level, no.** This is an additional physical stress
test prompted by the thin layers in the [exact match](MATCH.md).
It does not change the original families, volume row,
fixed target or inference. [Numerical brackets](checks/README.md)
· [Checks](checks/slope.py).

Define $`k`$ by $`0\le -d\log q/d\log x\le k`$, or
$`-1-k/3\le w\le-1`$. We ask for the infimum of the
maximum logarithmic slope over smooth positive decreasing
(including flat) histories giving the exact target. Both
matter bands give the same bounds.

| Required distances | Impossible through $`k`$ | A smooth match exists at $`k`$ | Least extreme required minimum $`w`$, approximately |
|---|---:|---:|---:|
| Six pairs | 5.92129 | 5.92131 | −2.97377 |
| Six pairs and BGS | 18.8810 | 18.8811 | −7.2937 |

The extra measurement pushes the matter coefficient up.
The final radial point then leaves very little residual
density. Reproducing the integral as well forces much of
the fall toward the end of the last interval. This is
stronger than just comparing two endpoint densities. No
assertion that either extreme equation of state describes
a stable field.

## Sharp cell envelopes

For a cell $`[a,b]`$ with densities $`u>v>0`$ at its endpoints,
$`d=\log(u/v)`$ must not exceed $`k\log(b/a)`$. Integration
of the two derivative bounds gives

```math
 \max(v,u(a/x)^k)\le q(x)\le\min(u,v(b/x)^k).
```

The two sides correspond to the fastest early fall
and the fastest late fall. Each gives an extremal
integral, with the **largest** integral on the left.
For a strict endpoint inequality and a target strictly
between the integrals, an exact smooth solution exists.
In log redshift place a rectangular pulse of height $`k`$
and width $`d/k`$ in the negative log derivative. Move
it a small distance inside the cell and convolve with
a compactly supported nonnegative smooth unit-mass
kernel of still smaller radius. This preserves the
drop and the bound, and leaves both ends flat.
Slide the pulse from one end to the other. In the
limit these positions give the two extremal histories.
For small finite smoothing they still straddle the
target. Continuity in pulse position proves exact
attainment. Join cells at their fixed endpoints.

For the twelve-row first cell only the right level is
specified. Use a constant or a full-slope curve ending
at it. Smooth the slope near the ends, scale its height
between 0 and $`k`$ and integrate backwards. For 13 rows
take the exact constant $`u_m`$ from the volume constraint
through $`t=1.295`$, then apply the two-endpoint argument
to $`[t,X]`$, $`X=1.510`$. Both constructions extend flat
past 3.330. The upper witnesses use $`m=.306335009`$ and
$`.308876433`$ respectively. All six integral slacks in
both directions are strictly positive in each case.
The smallest exceed $`2.6\cdot10^{-11}`$ in reference units.

## Why no smaller slope works

For the lower tests split the band at .30633500889
for twelve and .3088764320 for thirteen, denoted $`m_s`$.
Keep $`k`$ fixed at the corresponding impossible value.
All smaller $`k`$ give subsets.

**Below the split.** For twelve the unrestricted first
integral cap at $`m_s`$ already misses by over
$`1.48\cdot10^{-12}`$ and decreases as $`m`$ falls.
For thirteen the [unrestricted calculation](MATCH.md)
excludes everything through .3088688. It remains to
cover $`[.3088688,m_s]`$.

Let $`u=q(t)`$ and $`v=v_m(X)`$. The first integral required by
the volume is
$`a(u)=V_T^{3/2}(A_m(t)+u)^{1/4}/(K^{3/2}\sqrt{t-1})`$.
As before, $`v\le u\le u_m`$. Here $`u_m\in(.751,.752)`$
and $`v\in(.744,.746)`$, including all intermediate $`m`$
since both levels decrease with $`m`$. The largest allowed
next integral uses $`\max(v,u(t/x)^k)`$. The ramp lasts
less than .001 in $`x`$ by these level bounds. The sum of
$`a(u)`$ and that integral increases in $`u`$. Indeed,
$`a(u)>.26`$ from $`a(u_m)>.265`$ and the fourth-root
ratio, so $`a'(u)=a(u)/(4(A_m(t)+u))>.043`$.
The moving switch cancels in differentiation and the
negative term has magnitude below .0005 since $`h<1`$
on the short ramp. Thus the best prefix uses $`u=u_m`$.

This maximal prefix increases with matter. The first
integral increases by the volume argument and
$`-t^3\le u'_m\le-1`$ by implicit differentiation. In the
ramp the possibly negative derivative of the integrated
height is at worst $`-.001(1.296)^3/2`$. In the rest
the derivative is positive. The portion on $`[1.30,1.40]`$
alone contributes at least
$`.1(X^3-1.4^3)(.70)^3/2`$, since the total squared
rate stays below 2 there. This exceeds the ramp loss.
At $`m_s`$ the maximum is still below target by more
than $`5.34\cdot10^{-12}`$. This covers the entire low side.

**At and above the split.** Put $`a=2.484,b=3.330`$,
$`u=v_m(a),v=v_m(b)`$. Positivity and the endpoint drop
test exclude infeasible endpoints immediately. Otherwise
the *smallest* last integral has its switch at
$`j=b(v/u)^{1/k}`$. This decreases with $`m`$, since
$`v/u`$ does. For twelve $`j<2.64`$, for thirteen $`j<2.75`$.
Call these upper bounds $`J`$. Twice the derivative of
the minimum integral in $`m`$ is

```math
-\int_a^j (x^3-a^3)h^3dx+
\int_j^b [b^3(b/x)^k-x^3]h^3 dx.
```

The first magnitude is at most $`(J-a)(J^3-a^3)/9`$.
In the second keep just $`[J,3]`$ and use
$`(3-J)b^3((b/3)^p-1)/52`$ as a lower bound, with
$`p=5`$ or 18 respectively. These use the checked bounds
$`h^3<1/9`$ and $`h^3>1/52`$. The net lower bounds exceed
.12 and .82 respectively. At the split the minimum
is already too high by more than $`10^{-9}`$ in either
experiment. This proves the exclusion on the high side.

**Numerics.** Split the cells at the analytic switch.
For a power ramp use the [same moment test](ACCURACY.md)
with disk radius .02 and panels no wider than .005.
On the disk, the relative change of $`(y/x)^k`$ for
$`k\le19`$ is at most $`\exp(19\cdot.02/.98)-1<.48`$.
The modulus of the inverse square root is below 3.
The Taylor ratio is at most .125. Decimal logs, exponentials
and algebra use 65 digits. Switch levels here exceed .009
on the paired cells, ratios and powers stay below $`10^3`$,
there are fewer than 5,000 abscissae per ramp and all
denominators are bounded away from zero. Even allowing
$`10^{-45}`$ absolute error in switch positions and in each
evaluated height leaves ample room inside the $`10^{-22}`$
ramp allowance. Bound the two extremal integrals by evaluating
both ends of the density brackets. The sign tests use the analytic enclosures at the stated trial values.

## A much gentler failure at present precision

Set $`m=.30`$, $`q=.7672`$ through $`x\simeq1.55944363133`$,
then follow $`q_T`$ on its decreasing branch. Define the
join by $`q_T(x)=.7672`$. The maximum log slope is at most
$`2.7-3.6/3.4<1.642`$. For a smooth version, on $`x\ge4/3`$
use $`\log q=\log(.7672)-f(\log(.7672)-\log q_T)`$ where
$`f`$ is the positive part convolved with a symmetric smooth
probability kernel supported in $`[-10^{-10},10^{-10}]`$.
It agrees with the positive part outside this interval,
has derivative in $`[0,1]`$, and is within $`10^{-10}`$
everywhere. Keep the early plateau. No measured radial node
or BGS cell intersects the tiny join. The density decrease
is at most $`10^{-10}`$ in absolute units and the height
increases by less than $`4\cdot10^{-10}`$. Bound all five
subsequent transverse changes with the positive inverse
blocks and the triangle inequality.

This **smooth** history with $`-1.55<w\le-1`$ is within
.135820 of the target in the full release metric. It
bounds power by **.065646**, even with perfect matter
information. Regularity can defeat exact agreement
without making the question observable at the stated
noise. A specified bound on the derivative of $`w`$ or a
microphysical model is a different restriction.
