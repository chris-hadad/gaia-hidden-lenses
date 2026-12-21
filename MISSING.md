# The pairs we did not get back

[Study guide](README.md) · [Observation law](TWO-MISSIONS.md) · [Calculation](checks/baseline/full_state.py)

When 20% of the measurements are lost, what do we know about the missing pairs?

Under **independent** loss, [a fit](FITTING.md) using the longer baseline guarantees at least 93.31% power to detect 15% faster motion at known mass. Keep the instrument, 800 eligible systems, a 1% false-alarm limit and the same average delivery rate. Now allow the chance of delivery to depend on the measurements. The best power we can guarantee drops below **1.001%**. This can happen even without a single hidden star.

The two hypotheses are allowed to refit unknown delivery probabilities. They can discard different records. The conclusion need not hold if the selection function is known or if the missing systems have other measured velocities. The calculation below shows why calibrating even an incomplete survey can matter.

## How much common ground is there?

If two probability laws have densities p and q, the maximum mass they can both retain with identical results is the integral of their pointwise minimum. For a desired retention below that limit, scale the minimum down to a density R of the desired mass. Deliver a record with probability R/p in one population and R/q in the other, taking zero on a zero denominator. No common submeasure can exceed the minimum. This is the [trimming principle](https://arxiv.org/pdf/1205.1950#page=5).

Our first calculation considers perfect three-dimensional positions and velocities with no hidden companions. Fix a projected separation and temporarily ignore the upper limit on orbital size. Use the same uniform distribution in log size locally, random orientation, time uniform over the orbit and eccentricity density 2e/b² with b = 0.9. We will restore the actual limits below. If a lost measurement leaves only a bit in this ideal experiment, the largest common retention for the two speed laws is **80.43369%**.

### A disk calculation

Let R be true distance between the stars. Measure the velocity w in units of the circular speed at that R under its own clock. Let E denote eccentric anomaly. Put

```math
 x=R/a=1-e\cos E=2-|w|^2,\qquad k=e\sin E .
```

At fixed phase and direction, projected separation is a fixed multiple of the semimajor axis a. Changing from log a to log projected separation introduces no weight. The two variables (1−x,k) fill the disk of radius b with density proportional to the time factor x. The radial velocity component and the magnitude perpendicular to the **three-dimensional** radius are

```math
 w_r=k/\sqrt{x},\qquad w_t=\sqrt{1-e^2}/\sqrt{x}.
```

The absolute Jacobian from these two velocity coordinates to (x,k) is 2 times the transverse speed times √x. Include the uniform transverse angle and divide by the cylindrical volume factor. The density per unit velocity volume and its angular restriction are

```math
 f(w)={x^{3/2}\over\pi^2 b^2},\qquad
 x>0,\qquad x w_t^2\ge 1-b^2 .
```

Write s for speed squared in **ordinary** circular units and d for the factor 1.15. At the same physical velocity the two density factors are

```math
 (2-s)^{3/2},\qquad d^{-3}(2-s/d^2)^{3/2}
```

on their respective supports. The angular restriction requires the squared sine of the velocity's angle to the separation times s(2−s) to be at least 1−b². Replace s by s/d² on the faster side.

Both the density factors and the angular restrictions change order at exactly

```math
 s_*={2d^2\over 1+d^2}.
```

Below this value the faster population has both the smaller density and the narrower angular support. Above, the ordinary one does. Thus the common mass equals the faster probability below this cutoff plus the ordinary probability above it.

For either clock in its own units the squared speed is 1 + e cos E. The unmatched fraction is the probability of the symmetric strip

```math
 |e\cos E| \lt h,\qquad h={d^2-1\over d^2+1} .
```

By symmetry the term in the time weight that is odd in e cos E integrates to zero on the strip. Its probability is the ratio of ordinary areas,

```math
 1-C={2\over\pi}
 \left[\arcsin(h/b)+(h/b)\sqrt{1-(h/b)^2}\right].
```

At the specified speed change **19.56631%** is enough to lose exact identification. The [interactive disk](baseline.html) changes d. It shows the amount of probability that must be lost, without identifying which individual records to drop.

## The finite window and noisy position

Now restore the [measurement model](WINDOWS.md). Use probability units equal to log(1.5) divided by log(125000/3800). At true projected radius t from 8,000 to 12,000 AU the lower size cutoff cannot bind. At a matched velocity x is smaller on the ordinary side. Consequently the ordinary upper-size cutoff covers the union of the two exclusions. Its loss L also bounds the loss of common mass. Each original law has mass 1−L in the window.

At given t and x the deleted fraction over directions of separation is

```math
 1-\sqrt{1-u^2}\le u^2/1.28,\qquad
 u=t/(125000 x)\le.96.
```

Average t² under the log measure. The time-weighted average of the reciprocal of x² is 2/(1+√.19), from integrating first in E and then in e². This gives L below .006871. Direct integration in physical velocity units gives about .004471.

The recent fitted position differs from the true projected vector through curvature and noise. For an ordinary orbit, even allowing acceleration .0004 AU/year² over 2.8 years either way and an intercept response norm sum of 2.1, the curvature correction is below .0033 AU. Gaussian position SD in every direction is below .01 AU. Use a .20 AU margin and charge the remaining Gaussian probability. Contracting or expanding the edges costs at most B = .000104 in the chosen log units.

Give the two populations identical true states on the common part. Their accelerations then differ in magnitude by at most

```math
 {4\pi^2(d^2-1)\over 8000^2}\ {\rm AU/yr^2}.
```

The change of acceleration per year has norm below 2 × 10⁻⁶ × .123 / 7990 in AU and years for either orbit. Use half the squared elapsed time times the first bound, plus one sixth the cubed absolute time times both derivative bounds. Divide by the independent relative error SD on each scan. The Euclidean norm of these standardized shifts divided by √(2π) bounds the total variation loss T from showing **all** noisy relative scans. It is below .00027 for either set of dates. Passing the scans through the fits and adding independent errors cannot increase that loss.

Thus the common fraction of would-be observations after conditioning on admission is at least

```math
 { (C-L-B)(1-T)-10^{-12}\over 1-L+B+10^{-12}}
 > .8025 .
```

Use the unrounded limits in [the calculation](checks/baseline/full_state.py). Each population can therefore deliver exactly the same submeasure of mass .80. This construction could work even if the packet included the full state at the reference time, provided the loss mechanism could depend on it. For the actual fitted record one can choose the retention probability on the measured values alone.

### Does the position on a miss give the game away?

When a packet fails, its recent measured position X remains visible. The delivered submeasure is the same. Subtracting its X marginal from the two complete X distributions leaves exactly their original difference on the failures. We only have to control this difference.

Restrict true projected radii to 7,996–12,004 AU. The probability of entering from farther away is negligible under the previous noise bound. Hold fixed eccentricity, anomaly, viewing cosine and spin about the radius. The planar position has uniform argument and log radius on a subinterval of this annulus, without renormalizing. Through third order in time, the fitted intercept is the original vector plus two corrections. The linear motion has zero intercept contribution. The acceleration and jerk corrections have the form

```math
 w(t,\phi)=A\,t^{-p}R_\phi v,\qquad p=2\ \hbox{or}\ 7/2.
```

Here the matrix and vector are fixed, and the angle rotates the orbit on the sky. At fixed marks, velocity scales as the inverse square root of radius. The fitted response matrix to squared time has norm below 3. Bound the cubic one by 2.1 times 2.8 cubed. With force parameter below 60, bounds on the relative displacement of each term are

```math
 h_2={60\cdot3\over 2\cdot7996^3},\qquad
 h_3={2.1\,(2.8)^3\over 6\cdot7996}
       {2\,(10^{-6})(.123)\over7990}.
```

Let h be their sum. The displacement is Lipschitz with constant l at most 2h₂ + 3.5h₃. To check on the whole annulus, express squared distance as the squared radial difference plus the product of radii times twice one minus the cosine of the angle difference. Apply the radial derivative and product bounds separately. As l is below one the map is injective.

At points sent into the same subinterval, the original log-area density evaluated at the image and multiplied by the Jacobian is at least (1−l)²/(1+h)² times its original value. The part sent outside has mass at most log((1+h)/(1−h))/log(1.5). Charge the density loss on the whole expanded width. Adding the same Gaussian does not increase total variation. The fourth-derivative bound in [the numerical calculation](FITTING.md) contributes less than 8.1 × 10⁻¹² per unit mass after dividing the intercept error by .0015 AU and √(2π).

Compare each clock to the common original position law this way. The total discrepancy on any subset of the aperture is below 3.88 × 10⁻⁹ in our normalization. Conditioning costs at most division by 1−L−B−10⁻¹². To see this, for an event with unequal conditional probabilities, take the larger denominator and use either the event or its complement so that subtracting the normalization difference can only decrease the bound.

The conditional total variation is below 3.90 × 10⁻⁹. Even adding this cost 800 times leaves **less than 1.001% power** for any uniformly valid test at 1% size. This is an analytical argument, with arithmetic controls. The bound is on a guarantee under unknown selection. It is not an observed false-alarm rate.

## What would change the answer?

An independently selected audit could reveal measurements that selection hides. A different observing program might also have higher, verified completeness. As a control, return perfect three-dimensional states on **87.5%** of systems, using true geometric membership, no speed rejection and no hidden companions. Even selective loss at this rate allows a simple test. Count delivered speeds above the earlier cutoff at their true separations. Count each miss as zero.

Before the size limit the two probabilities are about .21796 and .41362. Bound the first by dividing by 1−L. Bound the second below by subtracting L before dividing, then subtracting the whole missing fraction. At 204 hits out of 800 the binomial tails give size below .00937 and power above 97.18%. These are different measurements from two noisy mission fits.
