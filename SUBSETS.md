# Three candles can suffice where sixteen fail

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

Take the 22 Union3.1 knot locations, the [fixed synthetic
turn](MATCH.md#the-turning-model), a free magnitude and **perfect relative distances**.
Only two of the 1,540 triples rule out every nonincreasing
residual. Both use the lowest and highest knots, together
with the second or third. Two particular sets of 16 knots
still allow a smooth exact match. Every subset of 17 rules
one out. No subset rules out nondecreasing residuals.
These are statements about **possibility of equality** in
an ideal operator. One of the decisive nodes carries
especially large noise in the release.

[Run the full calculation](checks/README.md#the-candle-forecast) ·
[Checker](checks/subsets.py) · [Rounded grid](checks/candle_forecast.py)
· [Root proposals](proposals/candles/roots.json) · [Model](CANDLES.md)

[Open the calculator file](candles.html) and save it locally to try any selection. The rounded display grid and full-precision grid give the same classifications for all 8,855 patterns.

## The short proof for three

Let $`a,b,c`$ be increasing positions in $`x=1+z`$. Take
$`z_a=.05`$, $`z_b=.1`$ or $`.15000000000000002`$, and
$`z_c=2.2622599999999995`$. All denominators in the
argument are positive. Write $`T(x)=I_T(x)`$ and
$`T(x,y)=T(y)-T(x)`$. Equality of relative distances requires
$`I(x)=k T(x)`$ at all three locations for some single
$`k>0`$. Divide $`h`$ by $`k`$ and call the new squared
denominator

```math
B(x)+p(x)=\beta x^3+\gamma x^4+p(x),
\qquad (\beta,\gamma,p)=k^2(m,r,q).
```

Allow **any** nonnegative cubic and quartic coefficients
for the exclusion. Positivity on the last interval gives
a cap on $`L=\beta+4b\gamma/3`$. Put $`d=4b/3`$. At fixed $`L>0`$,
$`B`$ is a convex combination of $`L x^3`$ and $`Lx^4/d`$.
Since $`u^{-1/2}`$ is convex and $`p\ge0`$,

```math
\sqrt{L}\ T(b,c)\ \le\ \max\left\{2(b^{-1/2}-c^{-1/2}),\sqrt d(1/b-1/c)\right\}.
```

This also holds if $`L=0`$. It applies even if the residual
can fall abruptly. Choose $`w>L`$. On $`[1,b]`$ the function
$`B(x)-wx^3`$ is nonincreasing because $`3\beta+4\gamma x\le3L`$.
Thus the residual relative to $`wx^3`$, namely
$`p+B-wx^3`$, must be nonincreasing if $`p`$ is.

For each row integrate $`1/\sqrt{wx^3+u}`$ and subtract
the target integral on each specified interval. The signs
are rigorous. Gaps are in unscaled integral units, rounded
with headroom.

| Middle redshift | Upper bound on $`L`$ | $`w`$ | $`u`$ | Gap to $`a`$ | Gap from $`a`$ to $`b`$ |
|---:|---:|---:|---:|---:|---:|
| .10 | .450545 | .4506 | .55260 | less than −.00000514 | above .00000574 |
| .15 | .437620 | .43764 | .56638 | less than −.00000118 | above .00000218 |

To recover the required first integral the effective
residual must fall below $`u`$ somewhere in the first
interval. It must be above $`u`$ somewhere in the second.
That is impossible in this order. Strict gaps also exclude
a limit of relative predictions. Normalize each approximant
by its first cumulative ratio. The last increment then
converges to a positive value, so eventually the same
$`w`$ and the same two signs apply. No logarithm is evaluated
at zero. No particular scale prior is needed.

## Why the outside four indices decide the entire roster

This is a two-sided certificate on these knots and this
target. A loose bound in another experiment could give
undecided cases. Let $`a,b`$ be the **first two** selected
nodes and $`s,t`$ the **last two**. A triple has $`b=s`$.
Use $`F(x,y;u)`$ for the integral with a constant
residual $`u`$ and $`F(x;u)=F(1,x;u)`$. Use the physical
background $`A=.30x^3+.00009x^4`$ for existence and a
second comparison $`A=.30x^3`$ for exclusion.

For either background find the unique positive root $`u`$
of $`F(b;u)/T(b)=F(a;u)/T(a)`$, and put $`K_{ab}=F(a;u)/T(a)`$.
Here $`K_{ab}`$ is a **scale threshold**, distinct from
the acoustic conversion factor. The ratio $`F(b;u)/F(a;u)`$
increases strictly with $`u`$. The logarithmic derivative of
the later increment is minus half a weighted average of
$`(A+u)^{-1}`$, less negative than the earlier one. Existence
is checked by strict opposite signs at both ends of
the stored root bracket for every pair.

**Existence.** With physical $`A`$, require
$`F(s,t;0)/T(s,t)>K_{ab}`$. The left side exceeds one
by positivity of $`q_T`$. Choose $`k`$ strictly between
$`\max(1,K_{ab})`$ and that upper limit. Each cell then
has a unique positive effective level $`u_i`$ giving
$`k`$ times its target increment. Indeed the ratio of
the zero-residual height to the target height,
$`\sqrt{1+q_T/A}`$, decreases strictly since $`q_T/x^3`$
does. The last interval has the smallest allowed
upper scale.

The first two effective levels satisfy $`u_1>u_2`$.
The level matching the first cell is below the
pair root since $`k>K_{ab}`$. At that level the ratio
through $`b`$ relative to $`a`$ is too small. The second
cell therefore needs a lower level. The rest follow
automatically. The pointwise matching level

```math
v(x)=\{q_T(x)-(k^2-1)A(x)\}/k^2
```

decreases throughout or rises once and then falls.
On $`1\le x\le4/3`$, $`q_T'/x^2=q_T(3.6-2.7x)/x^4`$
decreases while $`A'/x^2`$ increases. Subsequently
$`q_T'\le0`$. Each effective level lies strictly between
the extrema of $`v`$ on its cell by continuity and strict
monotonicity of the integrand in the level.
If the peak were after $`b`$, the first order would be
impossible. If it lies in the second cell, $`v(a)>u_1>u_2`$,
forcing $`v(b)<u_2`$. If it lies earlier, $`v(b)<u_2`$
also. All subsequent cells now have strictly decreasing
positive levels. Choose each interior node level strictly
between the adjacent effective levels. Choose the
initial one above the first and the final one strictly
between zero and the last. A smooth, flat-ended transition
in each open cell can move from one end almost to the
other. Its integrals straddle the required one. Place it by
continuity and extend flat after the last node. This yields
**exact smooth matches at $`m=.30`$**, within both bands.

**Exclusion.** Now take the pair threshold $`K^0_{ab}`$
for pure cubic $`A=.30x^3`$. Apply the preceding last-cell
cap on $`[s,t]`$ with $`d=4b/3`$. If

```math
\frac{\max\{2(s^{-1/2}-t^{-1/2}),\sqrt d(1/s-1/t)\}}
     {\sqrt{.30}\ T(s,t)}
< K^0_{ab},
```

then $`L<.30(K^0_{ab})^2`$. Rewrite the normalized
denominator relative to $`.30(K^0_{ab})^2 x^3`$.
The matching constant on both early cells is
$`(K^0_{ab})^2 u`$. The actual adjusted residual would
be strictly decreasing there, an impossibility.
For a strict contradiction stable to small errors,
choose a comparison scale slightly **below** $`K^0_{ab}`$
still above the displayed cap. At its matching first
level the comparison predicts too much second distance,
by monotonicity of the ratio. Raise that level slightly.
Now the first integral is too small and the second
too large, as in the short proof. The argument applies
to limits as well.

## Census and checks

The checker evaluated 231 pairs twice, with a bracket
radius of $`10^{-9}`$ around each proposed level. It
verified strict signs with [padded quadrature](ACCURACY.md)
and outward interval arithmetic. Removing the radiation
term in the pure comparison leaves the same complex-disk
bound since the cubic coefficient is .30. For the upper
zero-residual scale in that comparison use the elementary
integral. Each of 8,855 distinct index patterns passed
exactly one criterion. The smallest certified scale
gaps were above .00003218 for a match and .00010634
for exclusion. Singletons permit any normalization.
All pairs have the checked physical constant match.
For $`s>b`$ all intermediate positions strictly between
$`b`$ and $`s`$ are arbitrary. Count by binomial coefficients.
There is no statistical trials adjustment here. No observed
outcome was examined.

| Nonempty sets | Smooth decreasing or flat match | Excluded even in closure |
|---|---:|---:|
| All sizes | 327,695 | 3,866,608 |
| Three | 1,538 | 2 |
| Four | 6,418 | 897 |
| Sixteen | 2 | 74,611 |
| Seventeen or more | 0 | 35,443 |

Index from one. The largest matches are 5–20 and
6–21 inclusive. Of the 897 excluded quartets, 860 have
no excluded triple. In particular **1, 2, 6, 21** has
all four triples separately attainable. A different
absolute scale in each triple is insufficient for one
history. Removing the last, noisy node does not reinstate
the ambiguity for the other 21.

An independent numerical check integrated in scale
factor and instead solved one prefix equation through $`b`$
at the maximal last-cell physical scale. At fixed $`k`$,
the sign of the predicted minus required prefix at $`a`$
then determines the order of the first two levels.
All size counts agree, with smallest absolute gap above
$`6.4\times10^{-7}`$. Only the interval calculations set
the exclusions.

## What this implies for the combined experiment

The increasing rescaling at $`m=.30`$ matches every relative
candle distance, even continuously. The exact radial
acoustic measurements at .706 and .934 require
$`q=q_T+(.30-m)x^3`$ at both nodes with the fixed ruler.
The required drop exceeds .0177454 even at $`m=.28`$,
and increases as $`m`$ rises. This excludes nondecreasing
histories. With a shared ruler and the two density
readings, exact equality of the full mean fixes both
density coefficients at target and restores the same
ruler. Thus the combined mean is outside both closures.
The entire argument uses a subset of the constraints,
so the additional volume row cannot restore equality.
[The general simultaneous test](CANDLES.md#exact-matching-before-statistical-optimization)
retains it for noisy comparisons.

These numerical statements are conditional on the
positive residual, expansion law, point response and
redshift conventions. [The power comparison](FORECAST.md)
asks how much discrimination survives finite precision.
