# Fitting two populations to the same measurements

[Overview](TWO-MISSIONS.md) · [Time response](WINDOWS.md) · [Reproduction](checks/baseline/README.md)

We want one rule whose chance of a false report stays below 1% for **every** allowed ordinary population. Its power floor must also survive **every** allowed faster population. A population that hides the signal well on one side need not do so on the other.

## What enters the fit

Let Z be the displacement divided by elapsed time, G the recent fitted motion and H the old one, each in two sky coordinates in km/s. For a complete, uncensored packet, the recent position X and (Z,G,H) recover all the fitted information in our experiment. Let A be a vertical stack of two-dimensional identity matrices. Given covariance C, fit a common velocity to these motion vectors y using

```math
 (A^T C^{-1}A)^{-1}A^T C^{-1}y .
```

Use two working covariances. The first propagates the [instrument noise](WINDOWS.md). The second adds orbital motion. At each of 40, 60 and 80 years, map the two projected unit axes of a circular orbit to y, per unit amplitude J, by applying the actual fits to sine and cosine. For matrix B of this map use 0.30² times B times its transpose divided by three, and average these contributions equally over the periods. Each axis component has second moment 1/3 with uniform rotations. The two axes are orthogonal with zero cross moment.

Use the squared length of G−Z in the inverse covariance of that difference as the discrepancy. Below 4.6 keep the speed and angle to X from the first fit in fine cells. Otherwise use the second fit, classifying the magnitude of the discrepancy, the velocity’s alignment with it, the speed and the direction relative to X. For a rejected recent velocity use a separate class from H and Z. On a missing packet use just a missing score. This is the **joint fit** in the table.

The comparison without H uses the same method but omits H throughout, using only Z on a speed rejection. A coarser comparison classifies the whole residual including H, keeps less detail about alignment, and uses [different bins](checks/baseline/cells.py). The actual [profile classifications](checks/baseline/profiles.py) and [fixed score vectors](checks/baseline/rules.json) define the tests. The Gaussian orbital approximation guides classification only. The error bounds use the full specified physical populations.

## Training and independent validation

In each window, use 1,572,864 training proposals. For two trial cell distributions p and q choose scores near log(q/p) divided by .159, clipped to [−2.25,4.5]. This minimizes the sum over cells of

```math
 p(e^{as}-1)/a+q(e^{-bs}-1)/b,\qquad a=.105,\quad b=.054
```

within those bounds. Alternate with linear maximization over the two hidden populations separately, under an approximate occurrence cap. Retain the final scores rounded to .0001. The signed discrepancy classification followed an initial coarser fit. The test of the old speed alone reached a constant in training, so we also gave it a capped increasing speed score. The results do not require a global training optimum. The longer reproduction uses the frozen scores as inputs.

Lock the rules before validating them on **5,242,880** fresh proposals per window in 160 blocks of 32,768, sharing marks between comparisons. Draw true projected radius t uniformly in log between 7,996 and 12,004 AU. At fixed orbital marks, log t and log size have equal differentials. Use the semimajor axis

```math
 a=t/[(1-e\cos E)\sin i]
```

at eccentric anomaly E and angle i of the radius to the sight line. Enforce the actual size limits. Randomly choose an adjacent size node with the interpolation probabilities at a. Apply the measured geometric mask and speed rejection to every possible type. Integrate the independent availability coin. Each proposal contributes at most one row for any particular population.

### Accuracy of the sky paths

The recent fitted position receives at most 2.1 times the largest non-linear shift, by summing the response norms. The inner light displacement is below 1.50 AU. Even allowing .0004 AU/year² for wide acceleration at the smallest pericenter and a 2.8-year modern half-window, the remainder after the fit is below 3.2 AU including inner light. The largest modern position SD is below .01 AU. Charge less than 10⁻¹⁸ of proposal mass for entry from outside the expanded interval.

The wide orbit stays beyond 7,990 AU over all 28 years around the recent epoch needed here. The escape speed there is below .123 AU/year. Use a cubic Taylor expansion in time and bound the fourth derivative of position by twice differentiating the acceleration at force coefficient μ,

```math
 \|r^{(4)}\|\le {24\mu \|\dot r\|^2\over |r|^4}
                    +{2\mu\|\ddot r\|\over |r|^3}.
```

An eccentric inner orbit uses a periodic grid of 16,384 mean anomalies and a cubic interpolant on four consecutive points. The same bound in unit semimajor axis and mean anomaly uses μ = 1, minimum radius .9 and speed squared at most 1.1/.9. Multiply the derivative bound by four times the fourth power of grid spacing divided by 24. Propagate the errors in both orbits through the independent scan errors. Divide the standardized norm by √(2π). The [result](checks/baseline/sky.py) is below the allowed total variation cost of 3 × 10⁻⁸ per proposal. The [second calculation](checks/baseline/original.py) generates physical positions by solving Kepler's equation.

## How a finite simulation covers every mixture

For one signed bounded function f of the score, let r be its largest true conditional expectation given admission. Write G here for the geometric indicator and I for hidden status. Choose a true maximizing population before inspecting the integration draws. Such a population exists by compactness and the positive lower bound on admission. For that fixed choice the expectations of G(f−r) and G(I−.20) are zero and nonpositive respectively. Their widths are at most the range w of f and one.

Apply a one-sided Hoeffding bound in each direction needed, at δ = .0000005 each. With N validation proposals put

```math
 \epsilon=\sqrt{-\log(\delta)/(2N)}+3\times10^{-8}.
```

For any nonnegative m we obtain

```math
 0\le \sum_i\max_j \widehat E
 [1_i G_j(f_j-r-m(I_j-.20))]+(w+m)\epsilon .
```

Here i is the assigned node and j the hidden or ordinary type. The maximum is above the empirical value of the **fixed true maximizer**. This avoids a separate confidence charge for every possible choice of mixture weights. The multiplier m can be chosen using the same inequalities. The [code](checks/baseline/risk.py) uses the empirical ordinary mean as center and divides the change by the sum of minimum eligible masses for a positive numerator or maxima for a negative numerator. Every reported upper bound can be checked by [direct substitution](checks/baseline/validate_tail.py). An ordinary-only comparison uses its own normalization.

## From one score to a tail probability

For S the measured score, take Y = S for a false alarm and Y = −S for a miss. Bound the exponential moment M at a positive tilt λ, its first derivative on both sides, and its second derivative below. Under the law weighted in proportion to the exponential these give a lower bound v on variance and an upper bound c on absolute mean.

For n independent members add one centered Gaussian randomization of SD τ equal to .75 times the score range R to the **sum**. The upper tail at z is bounded by

```math
 e^{n\log M+\lambda^2\tau^2/2-\lambda z}
       \min(1,I(v)).
```

```math
 I(v)={1\over\pi}\int_0^\infty
 { \exp[-\tau^2 t^2/2-2nv\sin^2(Rt/2)1_{t\le\pi/R}/R^2]
   \over\sqrt{\lambda^2+t^2}}\,dt .
```

For a derivation, take two independent copies under the tilted law. The squared modulus of the characteristic function is the expected cosine at their difference. Up to π/R the function (1−cos x)/x² decreases on the relevant absolute range. This bounds the squared modulus by exp(−4v sin²(Rt/2)/R²). Beyond that interval use one. The Gaussian randomization makes the inversion absolutely integrable. Undo the tilt and integrate the resulting exponential over the upper tail to get the denominator in I. Use 4,096 upper rectangles through π/R, then bound the rest by

```math
 {e^{-\tau^2 T^2/2}\over\pi\tau^2 T^2},\qquad T=\pi/R .
```

Use the same score vector, threshold and randomization under both signs. The two signs can use different valid tilt bounds. Choose a threshold rounded upward to a millionth in sum units. The 800-member thresholds for the longer and shorter primary tests are 11.638725 and 19.045248 respectively, with τ = 5.0625.

### Two refinements before validation

For the exponential moment use [a variance charge](checks/baseline/extra_charge.py) as well as the range charge. At the fixed true maximizing policy, the second moment of G(f−r) is at most the unnormalized mean of G(f−1)². Bound that mean above by a separate Hoeffding event at this same policy, the hidden charge and the same node maximum, without dividing by geometric probability. Add 3 × 10⁻⁸ times w² for the second moment under the approximate integration law. With variance bounded by B, Bernstein gives a downward deviation bound

```math
 \sqrt{2Bh}+2wh/3,\qquad h=-\log(\delta)/N .
```

Apply the probability bound at the fixed true integration variance first, then insert the upper limit B. Pay the mean approximation cost as well. This refinement can only improve the previous bound.

The largest exponential moment need not be attainable at the smallest tilted variance. [Use the same population for both](checks/baseline/tails.py). For β equal to .001, .0025 or .005 bound one further moment as above with its own maximizing policy,

```math
 E[e^{\lambda Y}(1-\beta Y^2)]\le B_\beta.
```

Let U be the upper bound on M. At actual tilted variance u,

```math
 M\le\min\left(U,{B_\beta\over 1-\beta(u+c^2)}\right).
```

The denominator stays positive up to R²/4. The upper sum for I before capping at one is a positive sum of exponentials of affine functions of u. Its logarithm is convex by Hölder. So is minus the log of the denominator. On the interval where the fraction controls M it suffices to check the endpoints. Where U controls it the upper sum only decreases. Evaluate at v and at the crossing clipped to the allowed variance interval. Take the best valid bound across β and the earlier estimate. For the shorter-window primary score at 800, the range-only calculation gives a floor of 65.89%. The two refinements raise it to 83.79%.

## Numerical confidence

We used the same preassigned scores and the same validation marks for the two versions of each inequality. Ten scores per window, two signs, 16 tilts, five functions and two one-sided events cost .0032 at the stated δ. Eight of the 20 questions also use two extra events for the exponential moment and three events for each of three further moments, costing .001408.

The joint numerical allowance used is .009124, giving at least **99.08%** simultaneous confidence under the specified independent sampling assumptions. This includes .0008 for the [projection](ONE-COMPONENT.md), .0009 for an earlier numerical selection check superseded by the [analytic result](MISSING.md), .0004 for enrollment and hidden frequency checks, .000576 for failure controls, and .00184 for the [one-star comparison](ONE-STAR.md). No independence between these bounds is required. These are Monte Carlo confidence costs. They do not calibrate the telescope or change the 1% size for a single future test.

The validation uses arithmetic cushions including 2 × 10⁻⁸ on computed moments and tails, with a separate integral and physical implementation. We have not enclosed every machine rounding or formally verified a random generator. [Reproduce and challenge the calculation](checks/baseline/README.md).
