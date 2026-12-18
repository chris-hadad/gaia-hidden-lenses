# Pricing a calibration measurement

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

[Main comparison](SURVEYS.md) · [What repeats measure](REPEATS.md) · [Constructive test](SURVEY-TEST.md) · [Numerical checks](SURVEY-PRECISION.md)

## One target, two complete sign classes

Write $x=1+z$, $A_m(x)=mx^3+0.00009x^4$, $h(x)=(A_m(x)+q(x))^{-1/2}$ and $`I(x)=\int_1^x h(t)\,dt`$ on $1\le x\le3.4$. The dimensionless matter coefficient is the physical density in units of 0.49. The illustrative target has $m=0.30$ and

```math
 q_T(x)=0.69991x^{-2.7}\exp(3.6(1-1/x)).
```

In this flat, separately conserved model with standard light propagation, $w=-1+xq'/(3q)$ crosses −1 at redshift ⅓. Protect all smooth positive nondecreasing and all smooth positive nonincreasing residuals, free present rate, $m$ in either [0.28, 0.31] or [0.288, 0.31]. The claim is conditional on this split.

The acoustic observations are one $K(zI^2 h)^{1/3}$ at 0.295 and six pairs $K(I,h)$ at 0.510, 0.706, 0.934, 1.321, 1.484 and 2.330, where $K=299792.458/(70r_d)$. A supernova mean difference is $5\log_{10}(I/I_T)$ in magnitudes at the corrected redshift, plus the offset difference. The observed heliocentric factors cancel. Treat the full observations as one Gaussian vector with common known covariance. Use independent blocks in the primary design, a 147 Mpc ruler and a separate independent reading of $m$ with standard deviation 0.00225.

For the coupled alternative use baryon coefficient $b$ in [0.020, 0.025], target 0.02244, two readings with covariance

```math
 10^{-9}D\begin{pmatrix}1221.7&-42.219\\-42.219&9.896\end{pmatrix}D,
 \quad D=\operatorname{diag}(1/0.49,1),
 \quad 147/r_d=(m/0.30)^{0.23}(b/0.02244)^{0.13}.
```

This uses the scale of the [published posterior covariance, Eq. 19](https://arxiv.org/html/2611.33334v1), discards the angular coordinate and recenters on our synthetic model. It does not infer that the posterior is the sampling law of a measurement. The other acoustic errors come separately from [the paper](https://arxiv.org/html/2503.14738v3). Both versions include their full off-diagonal entries.

For a shared-noise stress, take the difference of the arithmetic mean through 0.10 and the mean above 0.35 through 0.70. Correlate its standardized noise with the standardized volume noise and leave their orthogonal complements independent. This rank-one completion has correlation $\rho$ in the stated comparison. We refit the offsets in the **joint** metric. In particular, divide the whitened volume residual minus $\rho$ times the standardized contrast residual by $\sqrt{1-\rho^2}$. Dropping the change to the conditional mean would be wrong.

## A ceiling using complete observations

Between successive measurement positions, one effective constant level gives exactly the same integral of $h$ as the varying density. It lies between the endpoint levels because the integral decreases continuously with the constant. Keep the actual heights separately at all seven acoustic positions. For constructing a rival we may choose **any** positive ordered list of interval and point levels. It is in the closure of the smooth family. Smooth the staircase in arbitrarily small neighborhoods on both sides of each prescribed point, using monotone transitions flat at the joins. Keep the point values fixed. Integrands are bounded, integrals converge and the finite positive prefix distances keep the logs continuous. A Gaussian with positive noise then converges in total variation. The size constraint extends to these limiting distributions.

The [numerical construction](checks/surveys/profiles.py) uses a fixed list of additional breaks. Integrate on every intervening measurement cell even when the density stays constant. Each candidate is a whole history. It need not be the nearest one. Distances and order are [rechecked separately](checks/surveys/independent.py).

For one rival at whitened distance $d$, the Gaussian likelihood ratio gives maximum power $\Phi(d-z_{0.95})$. The single test we need must also control the other sign. Take **one common target law**. Let $L_1,L_2$ be the two rivals' likelihood ratios under it. For any test $0\le\psi\le1$ of the specified size and nonnegative weights,

```math
 E_T\psi\le0.05(\lambda_1+\lambda_2)+
 E_T(1-\lambda_1 L_1-\lambda_2 L_2)_+ .
```

Expand the test against these three terms. The two weighted parts cost at most their size allowances. The remaining term is bounded by its positive part. The minimum target power cannot exceed the power at the chosen target shifts.

All we need from the full Gaussian vectors is the two-by-two Gram matrix of their whitened mean differences. In the main comparison it is approximately

```math
 \begin{pmatrix}9.93418&-0.84407\\-0.84407&6.61609\end{pmatrix}.
```

Each rival by itself has a power ceiling above 82%. Using both, with multipliers about 0.8460 and 2.2443, gives at most **78.07%**. This uses the [two different Gaussian integrations](JOINT-TEST.md#integration-for-either-sign-of-the-correlation) and an outward allowance. No random mixture of physical histories is needed.

For free offsets set the target levels to zero and let each rival choose its own levels. For bounded label shifts, one common target vector and two rival vectors must all be in the same box. We optimize these jointly, subtract the same target from both rivals, and allow a free global intercept. Two individually acceptable shift differences might require opposite ends of the target box. We never insert them as if they were jointly feasible.

## All the relative levels that repeats can identify

Suppose a separate source tells us every offset difference inside each repeat component, without error. Choose target and rivals with all those differences zero, leaving the component levels free. The readings are identical, so the joint upper bound for nine component levels also applies with this perfect information. Conversely we can subtract any revealed within-component differences to leave just those nine levels. This controls the best possible guarantee even if the full original supernova covariance and the original repeats are retained. Any additional independent readings whose distributions depend only on those differences can be simulated from the perfect answer. A new measurement that also informs the original noise or the distances is outside this argument.

## One new comparison

An external device supplies $v^t\beta+\eta$, where $\beta$ is the vector of unknown label offsets and $\eta$ is an independent Gaussian error in magnitudes with standard deviation $\tau$. Require $v^t1=0$ and $`\|v\|_1=2`$. The positive and negative parts are each probability weights. A pair of labels is the special case with one weight on each side. Fix the comparison in advance of any response. There is no search for a favorable measured outcome.

Take the full candle design $X$, $H=X^tPX$, and matrix $B$ whose two columns are the freely minimizing group differences for these two rival histories. Let $G_0$ be the resulting Gram matrix including the other measurements. The enhanced experiment after refitting all the offsets has

```math
 G(v)=G_0+zz^t,\qquad z=\frac{B^tv}{\sqrt{\tau^2+v^tH^{-1}v}} .
```

For any linear combination $a$ of the differences, choose an adjustment $u$ to $Ba$. Completing the square reduces the increment to the minimum of

```math
 u^t H u + (v^t(Ba+u))^2/\tau^2 .
```

Its minimizer is $-H^{-1}v(v^t Ba)/(\tau^2+v^tH^{-1}v)$, linear in $a$. Thus the matrix identity holds simultaneously for both rivals with the same target. All measurement blocks are present. This is one lower-dimensional calculation on the original experiment.

### Checking all 190 pairs

For each unordered pair of labels compute the enlarged Gram for five sets of two feasible histories. Take the smallest verified ceiling for that pair. The same test has to protect each such pair of rivals. [Enumeration](checks/surveys/census_links.py) also uses direct solutions for the level adjustment. [Separate check](checks/surveys/audit_prices.py) augments the whitened row design with the proposed measurement and solves the two least-squares problems together from scratch. It checks **the sets of surviving choices**, locally, against the two constructive tests.

At $\tau=0.072$ the largest ceiling among the 188 excluded choices is below 0.79991. The smaller guarantee among the two selected tests exceeds 0.80013. At $\tau=0.080$ the largest ceiling among all 190 choices is below 0.7999. The grid and additional rival choices were refined during the forecast. The classification is for this specified experiment. Neither the small separation at 0.072 nor selection among synthetic designs establishes a physically preferred survey.

### Excluding every weighted comparison

For any direction $a$ in this two-dimensional plane and any group vector $b$,

```math
 |a^tz|^2\le(Ba-b)^t H(Ba-b)
       +(\max b-\min b)^2/\tau^2 .
```

Use $u=b-Ba$ in the minimization and the difference-of-averages condition. Each trial $b$ gives a valid support bound even if an optimizer stops early. We choose trial vectors by minimizing a quadratic with a penalty on their range. Only this inequality is needed.

Cover directions of $z$ modulo sign by equal cells with center $e$, half-width $\delta$ in radians and perpendicular $f$. If $|a^tz|\le h_a$ for a unit vector $a$, then $`\|z\|\le h_a/(|a^te|-\delta)`$ whenever the denominator is positive. Take the smallest such bound $R$. On the entire cell,

```math
 zz^t\preceq R^2(1+\delta)(ee^t+\delta ff^t).
```

Apply the squared sum inequality with parameter $\delta$ to the components along $e$ and $f$. The perpendicular component of a unit direction has magnitude at most $\delta$. The zero vector is covered too. An enlarged Gram is a more informative Gaussian experiment. The map taking its two signals to the originals is a contraction on their span. Transform the Gaussian noise by the same map and add independent noise to restore identity. This simulates the smaller experiment.

[Computation](checks/surveys/pricing.py) at 0.082 mag uses 64 support directions and 2,048 cells. The independent refinement uses 99 directions and 4,096 cells. Both put every weighted comparison below 79.98% power. A noisier reading can be simulated by adding noise. The [constructive test](SURVEY-TEST.md) prices the other end of the interval.
