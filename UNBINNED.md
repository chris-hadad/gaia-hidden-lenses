# A calibration step changes the value of compression

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**Keep the shape within the nearby sample.** In the specified forecast, after a completely free brightness jump through redshift .10, the full experiment reaches **at least 81.1%** power. A particular smooth compression of the very same rows can reach **at most 78.6%**. Three weighted brightness comparisons designed for this test already suffice for the positive result.

[Measurement](UNITE.md) · [Model](UNBINNED.md#model-and-notation) · [Proof of the test](THREE.md) · [Upper limits](LIMITS.md) · [Numerical checks](PRECISION.md) · [Limits](#limits)

## The question

Fix one history with dark energy density turning at $z=1/3$, in a flat background with conventional light propagation, conserved matter, fixed radiation and a positive separately conserved residual. Control false alarms at 5% for **each** smooth nondecreasing or nonincreasing residual, including constants and unbounded slopes. Power is the probability of recognizing the chosen turn. With unknown shifts we bound the best **minimum** power over shifts on the turning history, still controlling every null shift. One synthetic Gaussian observation per design. No measurement of a crossing in nature.

Use [13 acoustic ratios and 2,884 unanchored rows](UNITE.md). Remove a free intercept. The main design includes a 147 Mpc drag ruler and a separate independent reading of the physical matter coefficient $m$ in units of .49, with SD .00225. Assume no cross-block noise unless stated. The calibrated results in this section work for both [.28,.31] and [.288,.31]. All necessary witnesses used for them fit the narrower band and the guarantees protect the wider one. Earlier [Union3.1 results](FORECAST.md) use a different experiment. No joint fit or pooling.

## Where the information lives

| Experiment with that matter reading | Guaranteed power | Upper bound |
|---|---:|---:|
| All rows, no added bias | 88.3% | 93.1% |
| Keep only $z>.0233$ | 88.3% | 93.1% |
| Keep only $z>.10$ | 68.4% | 77.7% |
| Keep only $z<.85$ | 83.2% | 92.6% |
| Keep the first eligible row per key | 84.5% | 93.1% |
| All rows, arbitrary step at .10 | 81.1% | 82.5% |
| Same step, spline summary | — | 78.6% |

The intervals bound optimal power. Their width measures what the argument has yet to resolve. The first five rows have **no added step**. A test using a selected subvector is also available on the full sample. In particular we can ignore the nearest 318 and **then** compress. Once a particular compression has already been made, that operation may no longer be possible. Retaining the 369 rows between .0233 and .10 in the uncompressed experiment makes a difference of at least **10.6 percentage points** compared with removing them too. This does not identify any one key or establish the population or calibration behind that leverage.

In the last row the smooth projection retains a constant and the quadratic spline through 22 physical knots with one virtual origin constraint. Its rank falls from 23 to 22 after removing the zero point. The [three contrasts](THREE.md) were designed for this one question, with the same acoustic and matter readings. A higher-rank generic summary can have **less power**. Exact retention for *all* relative Gaussian likelihoods here would take [2,646 linear contrasts](COMPRESSION.md).

## Calibration is doing real work

* **No separate matter reading.** Even with no extra step an increasing rival caps optimal power at 12.3% for the broad matter range and 38.1% for the narrow one. Those limits apply to the uncompressed data and any compression or cut. The matter reading in the positive design is substantial external information.
* **Price with an unrestricted step.** Fixed ruler and otherwise unchanged errors. An independent matter SD of .0025 suffices. At .003125 the best guarantee is below 79.8%. The threshold is not identified to the last decimal. A bound near .80 at .00305 is on the wrong side for an exclusion. See the [full-rule checks](checks/README.md#checking-the-unbinned-forecast) and [jointly chosen rivals](checks/README.md#checking-the-unbinned-forecast).
* **Other acoustic errors.** Using the separate DESI paper metric gives at least 81.6% with a free step on the full design. With no added step on $z>.10$ the ceiling is 78.1%. With two correlated physical density readings and a varying ruler as in [the design](UNBINNED.md#model-and-notation), the ceiling there is 79.1% under the release metric and 79.4% under the paper metric. In contrast keeping $z>.0233$ suffices for 90.7% in that varying-ruler design at release errors.
* **Prespecified shared noise.** Correlate the .295 volume with the specified low-minus-middle magnitude contrast. With a free step, tests using each known correlation attain at least 80.7% at −.20, 81.4% at +.20 and 82.0% at +.80. The chosen rule gives only 79.1% at −.80. This last lower bound does not establish failure. With a bounded .004 step the $z>.0233$ test can instead guarantee 86.0% over **any** positive semidefinite acoustic–candle completion, by using the worst variance. Matter noise remains independent in that comparison.

## Why the same rows behave differently

Treat one step in standardized brightness as an unknown fixed offset between the two sets of redshifts. It removes the comparison of their average levels, while retaining **changes within each set**. A spline projection optimized for smooth histories can use some of its remaining information to fit a sharp edge.

| Additional uncertainty | All-row spline, guaranteed | Cut at .0233 first, then spline, guaranteed |
|---|---:|---:|
| None | 83.4% | 88.3% |
| Signed step up to .004 mag per side | 80.5% | 88.1% |
| Signed step up to .010 mag per side | 75.4% | 85.1% |
| Additional random step, .004 mag SD | 83.1% | 88.3% |
| Additional random step, .010 mag SD | 81.9% | 87.4% |

These are different achievable bounds. Their ordering does not prove which optimal test is better. In particular the .010 signed case on the full spline is undecided. Neither the bounded errors nor the additional independent random mode is identified with a contribution already inside Unite’s total. The release does not isolate that component. [Signed, stochastic and cross-block results](checks/README.md#checking-the-unbinned-forecast).

For one fixed decreasing example on the full sample, the squared distance lost to the spline was .000082 in the unbiased design. For the decreasing example chosen against an unrestricted step it was 1.1913. These are **different pairs**. For the latter pair, retaining the one extra step direction cuts the loss from 1.1913 to .0000851, recovering over 99.99% of that lost squared distance. [Why the identity holds](COMPRESSION.md) · [Same-pair comparisons](checks/README.md#checking-the-unbinned-forecast). That fact alone gives no guaranteed power for the enlarged summary. The three-contrast rule has its own proof.

## Limits

These results concern this fixed turn, Gaussian planning law, point response, sharp step at a known location, and specified density decomposition. They do not certify the released estimation pipeline on extreme histories, known calibration, independent surveys, or a correct model for selection, photon propagation, velocities and noise. Unknown response or dependence could change the result. A successful forecast does not license an observed-mean fit.

## Model and notation

Write $x=1+z$ over $1\le x\le3.4$. Set $A_m=mx^3+.00009x^4$, $h=(A_m+q)^{-1/2}$ and $I(x)=\int_1^x h$. The expansion rate is $70/h$ in km/s/Mpc. The turn has $m=.30$ and $q_T=.69991x^{-2.7}\exp(3.6(1-1/x))$. The pressure to density ratio is $w=-1+xq'/(3q)$ for the specified split. The alternatives have any smooth positive $q$ of either monotonicity. Present expansion is free.

Use the [original acoustic coordinates](REFERENCES.md), with $K=299792.458/(70r_d)$ and a fixed ruler $r_d=147$ Mpc unless varied explicitly. Relative to the turn, predict $5\log_{10}(I/I_T)$ at each corrected redshift with a free common magnitude. If specified, allow an extra constant through redshift .10. Positive definite Gaussian errors are common under the two hypotheses. The [coupled ruler](CALIBRATION.md) uses the same recentered pair of density readings and $147/r_d=(m/.30)^{.23}(b/.02244)^{.13}$, with no CMB angle.

The [compression](COMPRESSION.md) projects model predictions with the marginal inverse covariance onto a constant plus the quadratic spline of the [second edition](CANDLES.md), continuing the last knot flat. Its virtual node at zero is minus the sum of the 22 coefficients. Project the step and the predictions by the same map before fitting out the intercept. Redshift cuts always use the marginal covariance of the surviving rows.

For cross-block stress let $a$ select acoustic volume and let $v$ give equal positive weights summing to one at $z\le.1$ and equal negative weights summing to minus one at $.35<z\le.70$. With acoustic covariance $B$ and candle covariance $C$ the assumed cross block is $\rho(Ba)(Cv)^t/\sqrt{(a^tBa)(v^tCv)}$. No such correlation was estimated.

[Open the brightness calculator](compression.html) · [Conditions and credit](REFERENCES.md#unite-and-the-unbinned-forecast) · [Reproduction](checks/README.md#checking-the-unbinned-forecast)
