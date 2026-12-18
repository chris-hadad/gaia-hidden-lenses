# Three brightness contrasts can suffice

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**One test, size at most .05 on the entire union, power above .811 on the turn.** Assume a separate matter reading with SD .00225, fixed ruler, independent blocks and the [specified Gaussian experiment](UNBINNED.md#model-and-notation). In addition to an arbitrary magnitude zero, allow any added offset through redshift .10. The additive offsets can differ between the null and alternative. They cancel exactly. No adjustment for a survey label, a moving transition or an unknown response curve.

[Score parameters](proposals/unbinned/step-score.json) · [Check](checks/unbinned/certified.py) · [Joint probabilities](checks/README.md#checking-the-unbinned-forecast) · [Verification](PRECISION.md) · [Upper bound](LIMITS.md)

## Which three contrasts?

Take the candle observations relative to the target. Use the following three scalars. The weights depend on redshift, the prescribed design and its precision. No measured brightness was used to design them.

1. The mean over $.10<z\le.15$ minus the mean over $.44<z\le.58$. This guards the integral through .15.
2. A score above .15 testing the increasing family.
3. A score with **separate zero sums** below or at .10 and above .10 testing the decreasing family. Its early and late signs obey the prefix and suffix conditions proved below.

The last two weights come from applying the appropriate marginal precision to a synthetic difference after removing nuisance columns. The third starts with the marginal through .80 and adjusts cumulative signs. [Construction and rounding](checks/unbinned/certified.py) specify their actual weights on the whole vector, in integer units of $10^{-9}$, verified before use. Sums are exact, including after the sign repair. Tied redshifts are processed in the original file order. No claim of a minimum number. The test also uses the 13 acoustic ratios and the independent matter reading. These remain available under every compression compared here.

## Turning a smooth function into an ordered problem

Put $x=1+z$, $A_m(x)=mx^3+.00009x^4$ and $h=(A_m+q)^{-1/2}$. Write $I(x)=\int_1^x h$ and $K=299792.458/(70\times147)$. Between two successive positions there is a unique constant $q$ giving the same integral, because the integral falls continuously with the constant. This effective level lies between the endpoint values. Include individual heights at the acoustic positions, including the height inside volume. These levels inherit the order of the function. For an upper bound on all tests, any positive ordered list is attainable in closure by smoothing a staircase on each side of its specified point values. Integral errors vanish since $h<2$. All witness integrals are positive, so the logarithms converge. No extrapolation to equality with noiseless data.

For either direction choose $m_0$ and replace $m,q$ by

```math
 m_0,\quad \bar q=(m_0/m)q+
 .00009(m_0/m-1)x^4 .
```

The barred heights and integrals are the originals times $\sqrt{m/m_0}$. All candle contrasts are invariant. To recover the acoustic means, including volume, multiply the barred means by $\sqrt{m_0/m}$. Use $m_0=.31$ on the increasing side to preserve increasing order and positivity. Use $m_0=.28$ on the decreasing side to preserve decreasing order. There $\bar q$ may be negative but exceeds $-.0013$ throughout $[1,3.4]$. All comparison integrals are well defined.

## Increasing histories

Use the [ordered support argument](SHAPE-TESTS.md#increasing-density) with a new lower guard and the unbinned positions. The first cell is the **whole** interval through .15. There are no earlier positions in the second score. Consider the effective level in that cell.

**Lower guard.** If the level is at most .525, the effective constant through every earlier position is at most .525. This follows by splitting off the later part with its no smaller density. Therefore the actual early distances in $K$ units are at least their constant-.525 values at matter .31, since $\sqrt{.31/m}\ge1$. For a middle position $(z>.44)$ use that $h$ decreases. Then

```math
 K I(1+z)\le M+(z-.51)H,\qquad
 (M,H)=K(I(1.51),h(1.51)).
```

This also holds below .51. Take the upper tangent of the natural log on the right at the turning target's $M,H$. After multiplication by $5/\log 10$ and averaging, add that linear acoustic term in centered observations to the first contrast. Its null mean is now bounded **below**, by the early constant lower log difference minus the average middle tangent intercept relative to the target. Require a low observation to exclude this case. [Computation](checks/unbinned/guard.py) gives over 5.642 noise SDs of separation. One may use the larger SD bound $\sqrt{1+|\rho|}$ times the independent SD under the specified rank-one noise coupling.

**Upper guard.** If any ordered level exceeds 5, the last radial height has at least that level since all measured candle positions precede it. Its mean is at most $K\sqrt{.31/.28}/\sqrt{A_{.31}(3.33)+5}$. Require a high last radial observation. For each guard and for the two outer guards below, subtract 1.644854 SDs from its mean gap and use that one-sided test. Require **all** guards, charging each failure probability under the target.

**Remaining levels.** On $[.525,5]$ use [this implementation](checks/unbinned/layers3.py). Let $m_1$ be the selected reference and $g_i(u)$ the barred integral or height on one ordered cell or point, including $K$. Write $y_i=g_i\sqrt{.31/m_1}$, and star an ordered reference, constant per cell. Use the acoustic weights $w$, the second brightness score $S$ and the reference scale. Bound the uncentered acoustic score plus $S$ above by $s$. For a negative coefficient on volume, bound its change by that coefficient times the reference volume times $`(2\log(I/I^*)+\log(h/h^*))/3`$. This follows from the lower tangent of the exponential.

Combine the cumulative log terms, including their $5/\log 10$ conversion. For a prefix $M_i$ of the interval values, save a positive log coefficient divided by $`M_i^*`$. Match any later negative coefficient to these credits from latest to earliest. Indeed, for $i<j$ and $a>0$, convexity gives

```math
 -a M_j^* \log (M_j/M_j^*)\le
 -a M_i^* \log (M_i/M_i^*)-
 a\sum_{i<k\le j} y_k^*\log(y_k/y_k^*).
```

This is Jensen with the reference shares, omitting point atoms. It cancels $`a M_i^*`$ of positive coefficient. Unmatched negative coefficients use the origin. Bound remaining positive logs by their upper tangents. The resulting upper bound on the change is a sum of functions $`f_i=A_i(g_i-g_i^*)-B_i\log(g_i/g_i^*)`$ with $B_i\ge0$.

For completeness, $f_i'=D_i(B_i/g_i-A_i)$ with $D_i=-g_i'>0$. At level $u$ the cells above it form a suffix. Relative to the reference one either adds a suffix of the low group or removes a prefix of the high group. Allow the best change independently at every level. On a subinterval $[l,r]$ containing no reference break, bound additions by the largest nonnegative suffix sum of $D_i(l)(B_i/g_i(r)-A_i)$. Bound removals by the largest nonnegative prefix sum of $D_i(r)(A_i-B_i/g_i(l))$ times $((.28+r)/(.28+l))^2$. Indeed $D_i(u)/D_i(l)$ is an increasing sequence bounded by one, since it averages $((A+l)/(A+u))^{3/2}$ on ordered supports. For removals the ratio to $D_i(r)$ decreases and is bounded by the displayed square. Summation by parts justifies the signed bounds. Multiply the larger by width and sum, **including every residual term**. The 640 intervals give increase below .154 on a reference near 308.34338 before numerical padding.

Define $\theta=\sqrt{m_1/m}$. If $A$ is the centered acoustic score, then $E(A+\theta S)\le\theta s-w^tY_T$, where $Y_T$ contains the target acoustic predictions. On each scale interval use a positive coefficient $\lambda$ on the centered matter reading. Add $\lambda(m_1/\theta^2-.30)$ to the right. It is convex in $\theta$, so at least one endpoint inequality must hold for the actual means. The left is affine. Covering the scale range uses 260 endpoint tests.

## Decreasing histories

The following signed-weight argument avoids discarding a noisy observation just because its coefficient has the opposite sign to a nearby one's. It matters when the first group must have **zero** weight in total.

Use the transformed matter .28. Write $u_i$ for the effective level from the origin through $x_i$. Then $u_i$ is nonincreasing and $u_i\ge\bar q(x_i)$. Take $u$ through redshift .20. For the candle weights $s_i$ aggregated at equal redshift require

* every prefix sum through .20 is nonnegative,
* every suffix strictly above .20 has nonpositive sum of $s_i/(A_{.28}(x_i)-.0013)$.

The log score is **at most its value on the constant curve at $u$**. Here is a proof. The negative derivative of log cumulative distance with respect to a constant level $v$ equals

```math
 B(x,v)=\frac{\int_1^x(A+v)^{-3/2}}{2\int_1^x(A+v)^{-1/2}}.
```

It is positive and decreases with $x$. Raising earlier levels from $u$ to $u_i$ adds prefixes at each layer. Their weighted $B$ sums are nonnegative by summation by parts. Later levels are lowered from $u$ to $u_i$, adding suffixes. For these, $(A-.0013)B$ increases with $x$. In fact for constant $v\ge-.0013$,

```math
 -\partial_x\log B=\frac{h}{I}
 \left(1-\frac{h^2}{2B}\right)
 \le\frac{A(x)-A(1)}{(x-1)(A(x)+v)}
 \le\frac{A'(x)}{A(x)-.0013}.
```

We used $h/I\le1/(x-1)$ and $2B\le1/(A(1)+v)$. Thus the later weighted $B$ sums are nonpositive. Both movements can only lower the score.

All ordinary suffix sums above .20 are also nonpositive, by the increasing factor $A-.0013$. Total zero now implies **all** prefix sums are nonnegative. Consequently the constant-curve log score $S(u)$ is decreasing and convex. Its first derivative is a negative weighted sum of the decreasing $B$. Its second derivative uses $(3E[R^2]-E[R]^2)/4$, $R=1/(A+u)$ under the prefix height weights. This decreases with the endpoint: adding a smaller value $v$ changes the numerator at a rate proportional to $`3(v^2-E[R^2])-2E[R]\,(v-E[R])\le0`$. Summation by parts gives convexity. Constant terms and positive magnitude units preserve these signs.

All negative-weight acoustic terms are at redshifts above the pivot. There the actual barred integral and height are at least the constant ones, including both inputs to volume. Write $G(u)$ for those constant means, $b\le0$ for the acoustic coefficients, $L=-b^tG$, and $w_m<0$ for the matter coefficient. The negative of the centered auxiliary score has mean at least

```math
 P(u)=b^tY_T+\min_{.28\le m\le.31}
 \left\{\sqrt{.28/m}L(u)-w_m(m-.30)\right\}.
```

The bracket is convex in matter. Use the stationary point clipped to the interval. Below .52 guard by the auxiliary alone and above 1 by the candle score alone. In between, take cells of width .001. The chord upper-bounds $S$. For $P$ subtract from the chord $1.1(.75)L(l)(.001)^2/[8(.28+l)^2]$ in each cell. Each constant distance has second derivative at most $.75$ times its value divided by $(.28+l)^2$. Concavity and homogeneity of the geometric mean carry this through volume. A common downward allowance for each fixed matter passes to their minimum. Choose a positive multiplier for the auxiliary on each cell and maximize the resulting combined mean at either adjusted endpoint. This gives 480 inequalities.

## One rule for both lists

Use the [two-boundary proof](JOINT-TEST.md) and [implementation](checks/unbinned/joint3.py). Require every guard and rejection. Within each list normalize by the SD of its weakest standardized inequality. Denote the two reference scores by $U,V$ with unit SDs. Set $a=.11$, $t=.06$, $k=1-at$, $P=U-aV$ and $Q=V-tU$. Require $P>c_P,Q>c_Q$. For each rising inequality $E U_i\le u_i$, also require $P_i=kU_i-aQ>c_i$. For a falling inequality reverse the roles and use $t$ in place of $a$.

For standard bivariate Gaussian lower probability $F_r$, let $g$ satisfy $F_r(x,y)\le.05$ when $x+\alpha y\le-g$. Set $\alpha=a\sigma_Q/\sigma_{P_i}$ and $c_i=k u_i+\sigma_{P_i}g-a c_Q$ with actual correlation. Since $E(P_i+aQ)\le k u_i$, that pair has rejection probability at most .05. One such pair or one guard covers every null. The two base thresholds solve the reference equalities. The other pairs still require the same fixed partner. The [log-concavity and tangent calculation](JOINT-TEST.md#certifying-each-support-constant) controls every nuisance mean along each boundary.

The base target probability is .81404. Extra cuts raise the required threshold by maxima of affine functions of the rising candle score and matter or of the descending auxiliary. Condition on those coordinates. The reference conditional densities are bounded by $.399/\sigma_{\rm cond}$. Multiply by the expected positive threshold increments. For two coordinates split the intercepts and sum the two one-coordinate maxima, including zero. Integrate above by chords on $[-8,8]$, charging the tails directly. The [two losses](checks/README.md#checking-the-unbinned-forecast) are below .001881 and .000557. The guards together cost below .000034. After [numerical allowances](PRECISION.md) the power exceeds .811. The result holds for every step and intercept. It is conditional on the rest of the measurement law. No independence between rejections was used.
