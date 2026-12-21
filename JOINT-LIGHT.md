# A case where the two satellite records work together

[Two views](TWO-VIEWS.md) · [Check all comparisons](checks/two_views/README.md) · [Physical counterexamples](RIVALS.md) · [Gaia guide](README.md)

In the following artificial experiment neither satellite alone can guarantee 80% power. A rule using both guarantees **at least 84.4%**. This is a comparison of the additional measurements, with the same information supplied about the original event and the same probability of delivery.

| Additional record | Guarantee or limit | With a larger numerical allowance |
|---|---:|---:|
| K2-like | At most 79.4% | At most 79.6% |
| Spitzer-like | At most 12.3% | At most 12.5% |
| Both | At least 84.4% | At least 83.5% |

This is a conditional numerical bound under a specified measurement model. We do not know whether the required initial information can be obtained from real observations. A broader experiment, allowing uncertainty in the **shape** of the trajectory and using the original measurements again, admits [a much harder pair](RIVALS.md#what-the-original-fit-would-have-to-exclude).

## What is given?

Suppose an earlier analysis supplies a description of the curve on the sky. No original measurements or actual direction are passed to this test. The reference paths in Einstein units are

```math
 u_s(t)=\bigl((t+10)/180,\ 0.075s\bigr)
 +0.10\,[R_E(t)-R_E(-10)],\quad s=\pm1 .
```

Here $R_E$ is the projected Earth position in au at reception. Allow a constant rotation about the origin, and a further unknown path departure of up to **.0005** in Euclidean norm at each instant including the clock padding. This envelope can contain more motions than physical binaries. The rule has to tolerate all of them.

* **Null, lighter lens.** Parallax amplitude 0.0995–0.1005. Any rotation, either impact sign.
* **Target, heavier lens.** Parallax amplitude 0.0495–0.0505. Either sign and any rotation from −3.75° to +3.75°.
* Each instrument has an unknown source brightness from .5 to 1.5 reference units. Allow an unknown level, trend and the prescribed pointing terms, with coefficient norm at most 100 per instrument. Allow a further additive mean error up to .002 at each measurement.
* Clock uncertainty of up to two minutes applies to the predicted **sky signal** at each visit. Keep the measured pointing, roll and drift columns, visit masks and covariance fixed at their recorded values. An error in those columns would need its own bound.
* One measurement-independent decision delivers the **whole requested packet** with probability .90, otherwise only a flag. This probability applies whether one or both curves are requested. Conditional on delivery the errors are jointly Gaussian with the [specified covariance](checks/two_views/README.md#the-instruments) and independent across bands.
* The false alarm allowance is 1% for a hypothetical search over 1,000 assigned slots with three decisions per slot. Each decision gets $\alpha=.01/3000$, even for a rare geometry. No reduction for selecting only favorable results. No assumption of independence between decisions.

We compare the minimum power a test can guarantee for this entire target family when it must protect every null. A **lower** bound exhibits a working test. For an **upper** bound one allowed pair of indistinguishable or nearly indistinguishable laws suffices.

## How much can an interval change the light?

At a quadrature time take the vector u on the reference Earth path and the known projected baseline D, satellite minus Earth. For rotation γ and parallax q the squared satellite radius is

```math
 |u|^2 + q^2 |D|^2 + 2 q (R_\gamma u)\cdot D .
```

The dot product is a sinusoid in γ. Bound it by testing the endpoints and any extrema inside the angle interval. With the lower dot product, minimize the resulting quadratic on the q interval by clipping its vertex to the interval. With the upper product, take the larger endpoint value. Extend both radii by the path allowance and a clock allowance. With annual rate n, light speed c in au per day, and the largest allowed parallax in the cell, a conservative radius change is

```math
 .0005+\frac{1}{720}\left[\frac1{180}
 +(0.10+2q_{\max})\frac{n}{1-n/c}\right].
```

Both satellite speeds are below the Earth speed used in this bound. Apply the decreasing magnification function to the interval endpoints and average within an exposure afterwards. Treat a channel that might hit zero radius as unavailable for this contrast. Independent extremes for each visit enlarge the set, which is safe for this lower bound.

## What the rule does

Divide the null circle into 720 half-degree intervals per sign. Divide the target arc into 15 half-degree intervals per sign. The endpoints are included. This makes **1,440 null cells, 30 target cells and 43,200 pairs of cells**. Each cell covers a continuum.

For each pair construct a linear combination of the light samples. Start by whitening correlated noise and projecting away all fitted pointing and background columns. Take the direction between the closest two remaining predictions at the central parameter values, allowing both source brightnesses to vary. For small margins try further directions by moving the difference toward zero and clipping each report to its allowed range. These steps need not find the best direction. The next check determines what an actual direction guarantees.

For a weight vector w in detector units, the largest and smallest possible scores follow by taking the appropriate end of each brightness interval according to the sign of its weight. Test both source-flux endpoints, using the **same scale across visits in one band**. Include the extra .002 times the sum of absolute weights on each side. Charge leakage of the instrument columns X using 100 times the norm of their dot products with w.

Use variance-one scores in each band. Drop any band without a positive verified gap, and combine the others in proportion to their guaranteed gaps. Normalize the combined score by the square root of its variance under the full covariance. The bands are independent here. Independently recalculate the largest null and smallest target scores. Allow an extra .0005 score unit at each end, and take the smaller separation from the two calculations. No joint comparison lost both channels.

For each cell pair put the rejection threshold above the guarded null maximum by

```math
 z=\Phi^{-1}(1-\alpha/30),
```

rounded upwards to 5.179717561. If the guarded gap is d, failure under the target has probability at most $\Phi(z-d)$.

1. For one proposed target cell require rejection against **every** null cell. Whichever null is true belongs to at least one of them. This costs at most α/30 in false alarms.
2. Accept if **any** target cell passes that requirement. The total cost is at most α. Abstain on a missing packet.
3. Under a true target count only its own cell. Sum all 1,440 miss probabilities and subtract from one. Multiply by .90 for delivery. Take the lowest result over all 30 target cells.

The limiting target has negative sign and centre −3.5°. The smallest gap is about 7.774 against the positive-sign interval centred at 49.25°. The sum of misses is below .06189. The resulting power floor is above **.84429**. Subtracting another .05 score unit from every margin still gives at least .83511. The [checker](checks/two_views/certify.py) recalculates the geometry, flux intervals, variance and column leakage before summing the tails. The arithmetic is floating point. We do not claim machine-verified interval bounds.

## What an individual satellite cannot promise

The physical systems for the two separate tests are in [the example file](checks/two_views/examples.json). They use constant trajectory offsets within .0005, positive source fluxes, fitted responses and additional per-report errors no greater than .001999. Each uses the [same equations](RIVALS.md#the-source-clock) with its own orbit. Their error norms include every retained measurement in that instrument.

The K2 pair has q values **.099501 and .050499**, and the Spitzer pair **.099501 and .049501**, rounded to six decimals. Each pair belongs to the specified intervals. Its ceiling applies to a test required to work throughout those intervals. The same ceilings have not been established for exactly .10 versus .05.

| Record | Null angle | Target angle | Source scales | Distance |
|---|---:|---:|---:|---:|
| K2 | 32.596° | −3.74999° | 1.43743 and .5 | 5.66445 |
| Spitzer | 83.239° | −3.74999° | 1.5 and .5 | 3.38285 |

The likelihood ratio on nondelivery is one. Given a delivered pair at distance d, the optimal threshold on log likelihood ratio is positive in both examples because

```math
z_0=\Phi^{-1}(1-\alpha/.90) \gt d/2 .
```

The most powerful test therefore rejects only on deliveries. Its power is $.90\Phi(d-z_0)$. Add .00001 to each distance before calculating the ceiling. These give at most .793405 and .122342. Adding .01 instead gives at most .79518 and .12432.

The K2 margin is small. With guaranteed delivery this same rival would allow more than 87% power. Permitting 1% across 1,000 single decisions instead of 3,000 also removes this particular obstruction to 80%. The two-band result concerns the experiment as specified. It gives no general ranking of observing programs.

[Back to the overview](TWO-VIEWS.md) · [How to reproduce the bounds](checks/two_views/README.md)
