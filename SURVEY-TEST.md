# One protected decision for both directions

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Forecast](SURVEYS.md) · [Model and ceilings](CALIBRATION-PRICE.md) · [Numerical checks](SURVEY-PRECISION.md) · [Reproduction](checks/README.md#checking-the-survey-comparison)

The rule below can recognize the chosen turn at least 77.81% of the time with arbitrary survey offsets. With one specified new comparison it can exceed 80%. The false-alarm limit is 5% against **each** rival. We use the same 13 acoustic measurements, matter reading and three brightness contrasts in one decision. In the calibration examples we also use the new reading. All coefficients are chosen on the design, without using measured distances.

## Removing unknown offsets exactly

Write $X$ for label indicators. If the brightness score uses row weights $s$, its response to the label offsets is $g=X^t s$. The score completely ignores those offsets precisely when $g=0$. Check this before combining tied redshifts. The [old three comparisons](THREE.md) fail this test. Their responses have rank three, so no nonzero combination of them alone cancels all survey levels.

The new early guard and increasing-family score each cancel every label. There are three options for the decreasing-family score. In all cases the weights sum to zero.

1. With free shifts alone require $g=0$.
2. If an independent reading measures a difference between two weighted averages, put $`a=\|g\|_1/2`$ and use $v=g/a$ for $a>0$. Subtract $a$ times the reading. This cancels every shift and adds independent variance $a^2\tau^2$. A pair requires that $g$ have exactly two nonzero entries. If $a=0$, no reading is needed.
3. With extra signed shifts of at most $\epsilon$ on each side, add $`\epsilon\|g\|_1`$ to the observed score. Its unknown mean addition is now in $`[0,2\epsilon\|g\|_1]`$. Use the upper endpoint in every affected null bound and check **both endpoints** for target power.

The [construction](checks/surveys/directions.py) rounds both score vectors to integers in units of $10^{-9}$ and removes the remaining sums within each needed group. For the paired calibration, merge just that pair for centering, then verify the two original sums. The guard uses integer ratios. The [active constraints](checks/surveys/protect.py) suggest weights. We check signs again on the actual weights. If an optimization stopped early, a surviving statistic is still valid.

For the two successful comparisons at 0.072 mag, use the [pair selection](checks/surveys/bridge.py) on the marginal through 1.20. Consider all 105 cross-component pairs present there. For a proposed decreasing contrast use the synthetic constant level 0.707 at matter 0.28. With freely minimizing offset difference $b$ and group information $H$, order the pairs by $(v^t b)^2/(\tau^2+v^t H^{-1}v)$. Take the first two separately, one extra reading per experiment. This is a proposal mechanism. The check of their power covers all nulls. The reverse bound covers all 190 pairs on the full design, including those absent from this proposal step.

## Ordering the integrals

Use $A_m,h,I,K$ from the [model](CALIBRATION-PRICE.md). Transform each rival at matter $m$ to a fixed matter $m_0$ with residual

```math
 \bar q=(m_0/m)q+0.00009(m_0/m-1)x^4 .
```

The barred heights and integrals are the originals times $\sqrt{m/m_0}$. A centered brightness score is unchanged. Recover acoustic means by the inverse scale factor. Use $m_0=0.31$ to preserve increasing order and positivity and $m_0=0.28$ to preserve decreasing order. In the latter case $\bar q$ can be negative but exceeds $-0.0013$. We use constant effective levels on intervals and actual levels at acoustic heights. Together these inherit the order.

## Increasing histories

Here is how the [earlier ordered-layer proof](THREE.md#increasing-histories) changes. Use the first interval through 0.10 for the main test. Its effective level is a single scalar even though the shape within the interval is unknown. The increasing score uses rows above this join. A separate guard handles an excessively long first integral. In the cut above 0.10 the join moves to 0.15.

**Guard.** If the effective first level is at most the chosen floor, 0.41 in the main rule, all earlier effective levels are at most the floor. Splitting off a later, no lower part proves the claim. Actual earlier distances are therefore at least their constant-floor predictions at matter 0.31. Compare earlier observations with those in $0.44<z\le0.58$ using only labels represented in both bands. In each such label, if the counts are $n,l$, assign $l/(n+l)$ to each earlier row and $-n/(n+l)$ to each middle row, round, center exactly and normalize the positive sum to one.

For a middle observation use $KI(1+z)\le M+(z-0.51)H$, where $M,H$ are the acoustic distance and height at 0.51. This tangent inequality follows from decreasing $h$ on either side of the contact. Use the upper log tangent about the target's acoustic pair and add the corresponding centered linear acoustic term to the contrast. Its null mean is bounded below. Require the guard to be low. The separation in the main case exceeds 6.10 noise standard deviations.

If any level exceeds 5, the last radial measurement is at least that far along the ordered list. Its predicted height is at most $K\sqrt{0.31/0.28}/\sqrt{A_{0.31}(3.33)+5}$. Require a high last radial measurement. For each guard here and below subtract 0.0001 from the standardized gap and use a one-sided critical value of 1.644854. Require all guards and charge their individual failure probabilities on the target.

**Inside the guards.** Keep the derivation of the [log allocation and derivative bounds](THREE.md#increasing-histories). For clarity, start at an ordered reference on open cells and point heights. Let $m_1$ be its reference matter, $w$ the acoustic weights and $S$ the increasing brightness score. For an atom with barred integral or height $g_i(u)$ including $K$, use $y_i=g_i\sqrt{0.31/m_1}$ before the final change of scale. The acoustic volume coefficient is negative. The inequality $\exp(t)\ge1+t$ bounds its change above by negative-weighted log changes with shares ⅔ and ⅓ on its distance and height.

Combine the prefix log coefficients including magnitudes. If $M_j$ is the cumulative integral through $j$, convexity of negative log gives, for $i<j$ and $a>0$,

```math
 -aM_j^*\log(M_j/M_j^*)\le
 -aM_i^*\log(M_i/M_i^*)-
 a\sum_{i<k\le j} y_k^*\log(y_k/y_k^*).
```

Here $`*`$ denotes the reference. Omit point atoms from integrals. Match each negative log coefficient with available earlier positive coefficients in reverse order, measured in units of reference distance. Unmatched negative terms use the origin, omitting its log. Upper-bound remaining positive logs by their tangents. This bounds the score change by a sum of $`A_i(g_i-g_i^*)-B_i\log(g_i/g_i^*)`$ with $B_i\ge0$.

For $D_i=-g_i'>0$, the derivative is $D_i(B_i/g_i-A_i)$. At each level the atoms above it form a suffix. On a layer interval $[l,r]$ with no reference break, one can add a suffix of the reference-low atoms, or remove a prefix of the reference-high ones. Bound additions by the largest suffix sum of $D_i(l)(B_i/g_i(r)-A_i)$ including zero. For removals take the largest prefix sum of $D_i(r)(A_i-B_i/g_i(l))$ including zero, multiplied by $((0.28+r)/(0.28+l))^2$. Indeed $D_i(u)/D_i(l)$ increases along ordered supports and is at most one for $l\le u\le r$. This follows by averaging $((A+l)/(A+u))^{3/2}$ on each support. The ratio to $D_i(r)$ decreases and is bounded by the displayed factor. Summation by parts allows signed derivatives. Integrate the larger bound by multiplying by width and summing. It is safe to maximize independently at each level.

**New restriction.** Partition the possible first effective level into 20 intervals $[L,U]$. In each, use its own ordered reference with first level in the interval and every other level at least that large. There is no contribution below $L$. Above $U$ an added suffix cannot contain the first atom, because its true level is at most $U$. Split at both endpoints and every reference break. Bound each interval with 320 layer subintervals and take the **largest** of the 20 supports. This preserves the full family and rules out incompatible choices of the initial integral. [Implementation](checks/surveys/layers.py).

Finally bound the uncentered acoustic score plus $S$ at the reference scale by $s$. Set $\theta=\sqrt{m_1/m}$. With target acoustic vector $Y_T$, the mean of the centered acoustic score plus $\theta S$ is at most $\theta s-w^tY_T$. On each of 130 scale intervals add a positive multiple of the centered matter observation. Its expected contribution is $\lambda(m_1/\theta^2-0.30)$. The right side is convex in $\theta$ and the left is affine. If the inequality holds at the true scale, it holds at one of the endpoints. These 260 necessary alternatives cover all remaining increasing histories.

## Decreasing histories

Write $I_u$ for the integral at transformed matter 0.28 and constant residual $u$. Choose $u$ to reproduce the actual barred integral through redshift 0.20. Aggregate the falling weights $s_i$ at identical redshifts for the shape checks. We require every prefix through the pivot to be nonnegative and every suffix strictly above it to have **nonpositive sum of $s_i/z_i$**.

Then the log score is at most its value at the constant level $u$. Before the pivot, the effective levels are nonincreasing and at least $u$. At each intervening level, raising the earlier levels adds a prefix. The negative log derivative with respect to a constant level $v$ is

```math
 B(x,v)=\frac{\int_1^x (A_{0.28}+v)^{-3/2}}
 {2\int_1^x(A_{0.28}+v)^{-1/2}} .
```

It is positive and decreases with $x$ since it is half a weighted average of a decreasing function. Summation by parts gives a nonnegative weighted derivative magnitude. The movement can only lower the score.

After the pivot, write $\bar I=I_u+J$. The function $J$ starts at zero and is nondecreasing since $\bar q\le u$ there. Then

```math
 \log(\bar I/I_u)=\int_0^{J}\frac{db}{I_u+b}.
```

At each $b$ the contributing positions form a suffix. For constant $u$, $I_u(1+z)/z$ decreases because the integrand decreases. Thus $z/(I_u+b)$ increases. Multiply the signed suffix weights $s_i/z_i$ by this factor and apply summation by parts. The suffix contribution is nonpositive. This proves the bound directly, without a slope restriction or a linear approximation of the log.

Multiplying by $z_i$ shows every ordinary late suffix is nonpositive too. Total zero implies all ordinary prefixes are nonnegative. The constant-curve log score $S(u)$ is decreasing and convex. Its derivative uses $-B$. Its second derivative at a position is $(3E[R^2]-E[R]^2)/4$ with $R=1/(A_{0.28}+u)$ under the prefix height weights. Adding a smaller value $v$ changes the numerator at a rate proportional to $`3(v^2-E[R^2])-2E[R]\,(v-E[R])\le0`$. Thus the second derivative decreases with position. Apply prefix summation again.

The acoustic coefficients $b$ of the decreasing test are nonpositive and all their positions follow the pivot. Actual barred integrals and heights there are at least those at the constant level. With $G(u)$ the constant acoustic vector, $L(u)=-b^tG(u)$ and $w_m<0$ the matter coefficient, the negative of the centered auxiliary mean is bounded below by

```math
 P(u)=b^tY_T+\min_{0.28\le m\le0.31}
 \left(\sqrt{0.28/m}\,L(u)-w_m(m-0.30)\right).
```

Use the stationary point of this convex function clipped to the interval. Below 0.52 guard with the auxiliary alone, above 1.30 with the candle score alone. On each remaining interval of width 0.001, use a chord upper bound for $S(u)$, including any worst-case bias. Lower the chord for $P(u)$ by $1.1(0.75)L(l)10^{-6}/(8(0.28+l)^2)$ for left endpoint $l$. The second derivative of each constant distance is at most 0.75 times its value divided by $(0.28+l)^2$. Concavity and homogeneity of the geometric mean give the same bound on volume. A common downward allowance at fixed matter survives minimization. Choose a positive multiple of the auxiliary on each interval and maximize the combined mean at the two adjusted endpoints. This gives 780 alternatives. [Construction](checks/surveys/protect.py).

## Joining the two lists

Normalize each list by the noise standard deviation of its weakest standardized inequality. Denote the two unit-noise reference scores by $U,V$. Let $P=U-aV$, $Q=V-bU$, $k=1-ab>0$, with $a,b>0$. These symbols are local to the probability calculation. In the main test require

```math
 P>c,\qquad Q>d,\qquad (P-c)+t(Q-d)>h ,
```

where $t>0$, $h\ge0$. The third line trims the corner of the two tilted boundaries. It approximates a curve of constant weighted likelihood ratio. The main choice is $(a,b,t,h)=(0.149,0.071,1.05,0.47)$. For bounded shifts use the simpler two-face case $h=0$.

For each increasing inequality $E U_i\le u_i$, require the same three conditions with $P_i=kU_i-aQ$ and a threshold $c_i$ replacing $P,c$. The partner $Q,d$ stays fixed. For the decreasing list exchange the roles with coefficients $b,1/t,h/t$. This requires both families together. A true null satisfies an outer guard bound or at least one of these paired mean bounds. We never need to add separate false-alarm probabilities over all the alternatives.

Center the two faces at their thresholds and divide each by its own noise standard deviation. With resulting means $x,y$, correlation $r$, put $T=t\sigma_Q/\sigma_{P_i}$ and $D=h/\sigma_{P_i}$. Write $F_r$ for the bivariate standard normal lower CDF. The three-face acceptance probability for reporting the turn is

```math
 F_{r'}(x,u)-F_{r'}(x-D,u)+F_r(x-D,y),
 \quad u=(x+Ty-D)/s,\quad
 s=\sqrt{1+2rT+T^2},\quad r'=(1+rT)/s .
```

Split on the first standardized coordinate at zero and $D$. To choose $c_i$ put $\alpha=a\sigma_Q/\sigma_{P_i}$ and find $g$ making this probability at most 0.05 whenever $x+\alpha y\le-g$. Since $E(P_i+aQ)\le k u_i$, take $c_i=k u_i+\sigma_{P_i}g-a d$. Solve the two reference threshold equalities and recheck every pair including the reference. The event is convex, so its Gaussian probability is log concave in the means. The [log tangent argument](JOINT-TEST.md#certifying-each-support-constant) applies to this probability as well. Both standardized coordinates must exceed −1.645 for a violation. The formulas in [corner.py](checks/surveys/corner.py) check the contact derivatives and charge a margin. The [direct integral](checks/surveys/boundary.py) separately maximizes each boundary probability.

### Cost of the other faces

Start with the three reference inequalities at the target. Define the threshold increment $M=\max(0,\max_i(c_i-c+P-P_i))$. It depends only on the rising candle score and the matter coordinate. Its analogue for the other family depends only on the descending auxiliary score. Let $Z$ denote those varying coordinates. Given $Z$, the reference score $P$ has constant conditional variance $s_c^2$. The probability lost in $c<P\le c+M$ is at most

```math
 f_P(c)\,E[M\mid P=c] + 0.1211\, E[M^2]/s_c^2 .
```

Expand the conditional normal CDF about $c$, using $\sup|\phi'|<0.2422$ for the standard normal density. The first term follows by the conditional density identity. Compute the two moments with [upper chords](checks/surveys/joint.py) on a normal grid. Maxima of affine functions including zero, and their squares, are convex. In two variables rotate the normal directions, split the intercepts between them and add the two separate maxima. For the square use the triangle inequality in mean square.

For the third face use the same strip argument with $P+tQ$ and threshold $c+td+h$. This face can bind only for $d<Q<d+h/t$ once the first strip is charged. Given $Z$ and $P+tQ$, the chance of this interval is at most its length times 0.399 divided by the conditional standard deviation of $Q$, capped at one. Use this factor on the second strip. Apply the same argument with the roles reversed. No independence of rejection events is needed.

For the signed design the entire rejection event is convex. The only target shift left after recentering is in the descending candle coordinate. The worst probability lies at an endpoint by log concavity. At the other endpoint use the uniform conditional density bound for each varying strip. The varying coordinates are unchanged. Subtract all guard failures and numerical allowances. This is one prespecified rule per design. [Full checks](SURVEY-PRECISION.md).
