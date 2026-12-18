# One decision from all the inequalities

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[What each sign implies](SIGN-TESTS.md) · [Power of the closest case](SHARPENING.md)
· [Numerical checks](ANGLE-PRECISION.md)

The two lists of inequalities share the same measurements.
Each null satisfies at least one inequality or a guard condition.
The rule requires **all** the rejections. There is no search for
a favorable outcome. The [two-dimensional Gaussian argument](SURVEY-TEST.md#joining-the-two-lists)
extends to the new measurement because only a few directions in
the observed vector change as we move along a list.

## Calibrating a pair

Write $`E U_i\le u_i`$ for the rising list and $`E V_j\le v_j`$
for the falling list. In each choose the inequality with upper
mean closest to zero in its own noise units. Divide the entire
list by the chosen standard deviation and call the unit-noise
references $`U,V`$. The actual linear forms and their covariance
are given by [the construction](checks/angle/rules.py). They use five
coordinates. These are the rising score excluding the density
terms, the baryon and matter readings, the falling auxiliary
and the falling brightness score. Include the full error
covariance when changing basis.

For fixed $`a,b>0`$ with $`k=1-ab>0`$, let $`P=U-aV`$, $`Q=V-bU`$.
The basic region, with $`T>0`$ and $`D\ge0`$, requires

```math
P>c,\quad Q>d,\quad (P-c)+T(Q-d)>D.
```

For each rising inequality use the same region with $`P,c`$
replaced by $`P_i=k U_i-a Q,c_i`$. Keep $`Q,d`$ fixed.
For the falling list reverse the roles, using $`Q_j=kV_j-bP`$,
$`1/T,D/T`$. Include both references. If the rising inequality
is true, $`E(P_i+a Q)\le k u_i`$. After subtracting the thresholds
and dividing by the respective noise SDs $`s_i,s_Q`$, the new
means satisfy $`x+\alpha y\le(k u_i-c_i-a d)/s_i`$ with
$`\alpha=a s_Q/s_i`$.

For marginal unit variances, correlation $`\rho`$, slope
$`t=T s_Q/s_i`$ and height $`h=D/s_i`$, call the probability
of passing the three faces $`F(x,y)`$. Put

```math
s=\sqrt{1+2\rho t+t^2},\quad u=(x+ty-h)/s,\quad
 \rho'=(1+\rho t)/s.
```

Splitting the first coordinate at zero and $`h`$ gives the formula
in terms of bivariate standard normal lower probabilities.

```math
F(x,y)=\Phi_{\rho'}(x,u)-\Phi_{\rho'}(x-h,u)+\Phi_\rho(x-h,y).
```

Choose $`g`$ so $`x+\alpha y\le-g`$ implies $`F(x,y)\le.05`$.
Then set $`c_i=k u_i+s_i g-a d`$. The two reference equalities
determine $`c,d`$. The partner of every extra cut is the
corresponding fixed reference. No independent measurement of it
is required.

The probability of a translated convex event under a Gaussian
is log concave in the means by [Prékopa's theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC4847755/).
The tangent to $`\log F`$ at a point with $`F=.05`$ and
$`F_y=\alpha F_x`$ bounds it globally by an affine function
of $`x+\alpha y`$. [Choose and recheck the contact](checks/angle/corner.py).
The code allows for residual errors in both equations.
A violating point must have both means above −1.645 by the
marginal bounds. This also bounds $`y`$ above by $`1.645/\alpha`$
on the half-plane when $`g>0`$. See [numerical limits](ANGLE-PRECISION.md)
and [direct conditional integration](checks/angle/boundary.py).

## Bounding target power

The reference region has a bivariate Gaussian probability.
For one list an additional inequality can increase the
threshold of $`P`$ by at most

```math
M=\max(0,\max_i(c_i-c+P-P_i)).
```

The increment depends only on varying coordinates $`Z`$,
the matter reading for the rising list and the falling
auxiliary for the other. The sharper version also uses
the baryon reading in the second list. These are Gaussian
variables with their actual joint covariance.

For a reference form $`A`$ at threshold $`a_0`$ with conditional
SD $`s_c`$ given $`Z`$, the probability of a lost strip is at most

```math
f_A(a_0) E[M\mid A=a_0] + .1211 E[M^2]/s_c^2 .
```

Condition on $`Z`$, expand the normal CDF through its linear
term and use $`\sup|\phi'|<.2422`$. The density identity gives
the first term. Both $`M`$ and $`M^2`$ are convex. Use upper
chords on independent normal coordinates and bound the tails.
[One-dimensional calculation](checks/angle/joint.py) ·
[Two-dimensional calculation](checks/angle/neighbors.py).

Charge this once with $`A=P`$ and once with $`A=P+TQ`$ at
$`c+Td+D`$. The latter strip can matter after the first only
when $`d<Q<d+D/T`$. Indeed otherwise either the partner fails
or $`P>c+M`$ already ensures the diagonal inequality.
Condition on $`Z,P+TQ`$. The probability of this partner
interval is at most its width times $`.399`$ divided by the
remaining partner SD, capped at one. Multiply the second
strip bound by that factor. Repeat with the roles exchanged.
Subtract both losses, guard failure bounds and numerical
allowances. The result is an actual power guarantee for
the specified test.

## Letting the target continue to fall

For the global question with an unknown target continuation,
$`q_T(L)`$ is fixed and the density is positive and nonincreasing
thereafter. Bracket its distance to last scattering by extending
with that level or with zero. Use the long-distance limit only
as an endpoint. At first hold the two early radii at their
constant-extension values. In the main five coordinates the
change in target mean is then an interval in the **first**
coordinate alone. Its sign is positive there because the
coefficient on the angle is negative and a longer distance
means a smaller angle.

The intersection of the main half-planes is convex. Its
probability at any intermediate shift is at least the smaller
of the endpoint probabilities by log concavity. Check both.
All the rising thresholds move by the same amount in centered
noise units **before** their individual standardizations,
and likewise all the falling thresholds. The difference
between a reference and a varying cut depends only on
unshifted coordinates. Evaluate the same strip integrals at
the moved reference thresholds. Charge the outer guards
separately. The [ruler drift allowance](ANGLE-PRECISION.md)
covers the small change in the integrated radii. In particular
the claim does not assume a shared value of the angle between
two different target histories.

[Pricing partial knowledge](checks/angle/distance_price.py) works the same
way for a symmetric interval of target distance about the
analytic continuation. If the admitted distance changes by
$`\Delta`$ from $`D_0`$, the first coordinate moves by
$`k_t t_T\Delta/(D_0+\Delta)`$ at fixed radii, for angular
coefficient $`-k_t`$. The rule and its null classes are unaltered.
Changing the target's permissible distance and acquiring another
observation of that distance are different experiments.

[Direct diagnostic](checks/angle/integrate_rule.py) conditions on all the
varying coordinates jointly. If $`M,N`$ are the two threshold
increments, the remaining bivariate problem has thresholds
$`c+M,d+N`$ and corner height $`\max(0,D-\min(M,TN))`$.
This follows by taking the larger of the two diagonal
requirements. The check uses Gaussian quadrature over the
conditioning variables and direct conditional integration
in the other two. Only the inequalities above and the
[sharper construction](SHARPENING.md) supply the guarantees.
