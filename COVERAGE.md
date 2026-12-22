# A check over every colour

[Held positions](CALIBRATION.md) · [Code and examples](checks/calibration/README.md) · [Sources](REFERENCES.md#held-position-forecasts)

**What if we got to see a held measurement before choosing its prediction?** For the two models below, an exact test of whether any colour can cover that measurement needs only a polynomial of degree at most four. A plot at a few colours can give the wrong answer.

## From detectors to a hidden position

A transit is one passage across the camera. We use detectors AF1 through AF9 in Gaia’s astrometric field. AGIS is the mission’s main solution for stellar positions and motions. “Used by AGIS” is a flag supplied with the measurements. A rejection upstream of this experiment cannot be reversed by planting a signal here.

Each field crossing supplies up to nine measurements along the scan. Use the [OpenOrbit](https://arxiv.org/pdf/2612.30798#page=5) detector criteria for ordinary brightness. Exclude shared and multiple peaks. Require at least three AF measurements used by AGIS, three after checking values and excluding detector flags 4 and 6 (counting from zero), and three after rejecting values farther from their median than five of their own quoted errors. Average positions, barycentric times and circular scan directions with inverse variance weights. The formal variance of a position is the reciprocal sum of those weights.

Keep the entire connected group of visits out of training. We join consecutive preselection times at gaps of at most 0.35 day plus a two-minute margin for the different weighted times. We require thirteen accepted training visits spanning twelve periods separated by more than four days. Times for the motion fit are in years from J2017.5. The five columns are sine and cosine of scan angle, the along-scan parallax factor and the two angular columns multiplied by time. Use a separate fit for each star.

The earlier detector warning uses a separate plain average of at least five valid detector readings. Subtract that inverse-variance average from each reading, divide by its formal error and sum the squares. With $n$ readings, flag the visit when this sum exceeds $5(n-1)$. The warning can miss an offset shared by all detectors. A visit with no valid plain average has no warning classification.

The [published pattern](https://arxiv.org/pdf/2612.30798#page=47) is linear in a dimensionless colour coordinate. Clip the difference between Gaia’s blue and red magnitudes (BP minus RP) to [−0.7, 4.5], subtract 1.9 and divide by 2.6. Call the result $x$. Its range is [−1, 1].

For each telescope, interpolate the offset and its across-scan gradient in time. Each is affine in $x$. Add the gradient times the signed across-scan location. Use the original transit identifier’s telescope, detector row and reference pixel. Beyond the supplied time range, use the nearest endpoint. Our calculation used that convention on seven early gradient values.

In the ordinary selection test, split accepted **training** visits at gaps over 0.3 day. Subtract the weighted mean of the template in each such group. Fit that centred column together with the five motion terms. With at least 20 accepted training visits and an absolute coefficient at least four times its standard error, refit the full, uncentred pattern with a free signed coefficient. Select again inside every held group and every injection. We assumed the central colour coordinate and a common multiplier of 1.05 for the main comparison. No catalogue colour or perspective correction entered the fit.

## Give the analyst hindsight

We now allow either fit at any colour, regardless of the selection test. Both fits use diagonal formal errors multiplied by the same constant within a star. We include uncertainty in the fitted coefficients. The intervals use 1.959963985 times that prediction error. The narrow question is whether they contain the recorded held values. We make no assumption that visits follow independent Gaussian laws in reality.

Divide the training rows by their formal errors. Project off the five motion columns in these coordinates. Write $y$ for the projected training observations and $t(x)$ for the projected full telescope column. Before adding that column, a held observation has residual $r$ and prediction error $s$ at unit scale. Let $l(x)$ be the held template minus the prediction of that template from the five training columns. Define

```math
q(x)=t(x)^{\mathsf T}t(x),\qquad a(x)=t(x)^{\mathsf T}y.
```

The fitted amplitude is $a/q$. The part of the template projected off in training changes the five fitted coefficients, which is why the held loading is $l$ rather than the raw template. The projected template is orthogonal to the training motion. Its amplitude contributes variance $1/q$ at unit scale. The new residual and variance are therefore

```math
r_1=r-l a/q,\qquad s_1^2=s^2+l^2/q.
```

These expressions require positive $q$. Singular or poorly conditioned fits would require a separate disposition. Neither occurred in this comparison. Multiplying all formal errors by a positive constant leaves the centres and the training projection fixed. It multiplies both standard errors by that constant.

Let $z$ be the chosen interval multiplier times the maximum allowed error scale. If the first fit covers the measurement, count it. Otherwise the second can cover at some allowed colour precisely when the following polynomial is nonpositive somewhere on the interval.

```math
P(x)=(r q-l a)^2-z^2 q(s^2q+l^2).
```

Both $l$ and $a$ are affine in colour, and $q$ is quadratic. Multiplication by the positive square of $q$ preserves the comparison. We can choose the largest allowed error scale because smaller ones cannot help either fixed fit. We can sum the individual best choices because we have explicitly given up consistency across visits. The resulting count is attainable in this hindsight exercise and an upper bound for any choice restricted to these same fitted models and error formulas.

**How we checked every colour.** We represented the quartic on the interval in the Bernstein basis. Its values are convex combinations of the five coefficients. All positive coefficients certify a miss. A nonpositive value at a tested endpoint certifies a possible cover. Otherwise bisect and check both halves. The recorded comparisons resolved in at most five subdivision levels. The [public checker](checks/calibration/check.py) uses a different argument. If both endpoints are positive, the polynomial stays positive if and only if there is no interior real root. Counting roots by Sturm’s method catches a curve that merely touches zero.

The polynomial tests used exact fractions for the numerical inputs after projection. Detector averaging, time interpolation and the fits used floating point. We repeated the calculation with QR and singular-value decompositions, and checked stationary points separately. The two exact tests agreed on the counts. This does not certify every rounding operation back to the original observations. The public data contain [aggregate counts](checks/calibration/counts.json) only.

## An artificial case you can reproduce

Take a projected training template with components $(1,x)$, training residuals $(0,4)$, held template loading 1 and ordinary prediction error 1. The held residual in the first fit is 4.675. The corrected residual in units of its error after a 10% adjustment is

```math
\frac{\left|4.675-4x/(1+x^2)\right|}{1.10\sqrt{1+1/(1+x^2)}}.
```

At −1, 0 and 1 it is above 1.959963985. At 0.8 it is below. Change 4.675 to 4.700 and it stays above the threshold throughout. [Try both](calibration.html). These are artificial coordinates in a residual space, with no source or telescope attached.

## What survives the fit

A gravitational deflection changes the predicted position. How much can the extra telescope column remove?

Take two artificial dates of closest approach, 2,350 and 3,050 days from JD 2455197.5 TCB. Use crossing times of 30, 150 and 600 days, each with signed impact ±0.4 in Einstein radii. For time $u$ from closest approach in crossing times and impact $b$, rotate the vector below through the velocity angle and project it onto the detector direction.

```math
\theta_{\mathrm E}\,\frac{(-u,b)}{u^2+b^2+2}.
```

Assume one luminous source, rectilinear relative motion and no alteration to upstream recording. Recompute detector cuts, fits and selection. Subtract the unperturbed held residual from the result. Stack those differences into $D$ for the ordinary fit and $E$ for the procedure including the telescope term. The signed response is

```math
G=\frac{D^{\mathsf T} W E}{D^{\mathsf T} W D},
```

where $W$ is diagonal with the inverse ordinary prediction variances. A value of one means that the component along the original residual change is preserved. There may still be a perpendicular change. This measure can exceed one. It does not measure mass accuracy or discovery probability.

We first used eight angles and three radii. After seeing the results we checked the continuum on the same twelve clocks and the same recorded backgrounds.

1. **Clipping.** The shift of the median lies between the smallest and largest detector additions. The change in a detector’s difference from that median cannot exceed the largest possible pairwise shift difference. For radius at most 8 mas, that bound is eight times the largest length of the difference between the two angular coefficient vectors. Every tested cut retained a positive margin.
2. **Selection.** At unit scale the centred score is a linear numerator in colour divided by the norm of an affine vector. Its square is a ratio of quadratics. The largest possible change from any direction of motion has the same form after squaring. We bounded both on the full colour interval. In every held fit the score stayed on its original side of the threshold for all error scales from 1 to 1.10. Only 97 of 3,352 fits used the full term. Added telescope offsets or another stellar trajectory can invalidate this stability.
3. **Response.** On stable selections, both residual changes are linear in the two direction components. Divide out the common radius. Normalize coordinates so the denominator of $G$ is the squared length of the new direction vector. The smallest response is the smaller eigenvalue of the symmetric numerator matrix. Each correction to that matrix is a quadratic matrix divided by a positive quadratic in colour. We checked 1,025 equally spaced colour values and charged the gap to the nearest point using a derivative bound. For each term, sum the matrix norms of the coefficients of the derivative’s numerator and divide by the squared minimum denominator. Add those bounds over folds, then multiply by 1/1,024. This bounds the change in the extremal eigenvalue as well.

The lowest numerical bound was 0.9786 before rounding down to 0.978. This is a calculation with fixed recorded visits and nonzero planted signals through 8 mas, conditional on the measurement reductions and numerical precision. It extends the angular grid, not the set of clocks, stars or possible measurement processes. At zero radius the ratio is undefined. Repeated measurements of a single star do not become independent confirmations.

[What happened on the measurements](CALIBRATION.md) · [Verification limits](checks/calibration/README.md) · [Research history](PROVENANCE.md)
