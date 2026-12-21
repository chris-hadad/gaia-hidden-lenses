# What could a perfect record tell us?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Annual example](ANNUAL.md) · [Measured comparison](SENSITIVITY.md)

The [annual example](ANNUAL.md) trades distance for orbital motion. Suppose we somehow knew the source distance exactly. Could two different masses **still** agree at every instant if the instrument measured only one sky coordinate at a time?

Under the conditions below, **no**. A continuous perfect record would identify the mass. A finite noisy survey can still have great difficulty doing so. Here is the distinction in the mathematical model.

## Conditions

* One dark point lens, one star supplying all the light, no intrinsic variability or extra light. Its positive baseline flux is constant and may be unknown. Use the [unresolved point-lens equations](ANNUAL.md#start-with-the-positions).
* Time is barycentric. Both true angular tracks in the tangent plane consist of a straight line plus bounded real-analytic terms. The lens has only parallax beyond its line. Allow the source parallax and orbital motion. Require nonzero relative velocity of the two **lines**.
* Each bounded term, the parallax factor $P(t)$ and the unit scan vector $s(t)$ is a continuous function of finitely many phases $\omega_jt$ modulo $2\pi$, real analytic in $t$ on the real line. The frequencies can differ between models. Periodic elliptic motion with a monotone analytic timing correction is an example.
* The five functions $s_E,s_N,t s_E,t s_N,s\cdot P$ are linearly independent. Brightness and the absolute scan coordinate of the light centre are known continuously on an open time interval. Measurements from different times are on a consistent angular reference system.

## Result

Under those assumptions, two models agreeing on the observed interval must have identical **apparent source and lens paths**, lens parallax and angular Einstein radius. If the source parallax is known too, the mass is unique.

### A fact about repeated motion

For a bounded term $f$ of the stated form, there are arbitrarily large shifts $T$ returning every phase arbitrarily close to its starting value. To see this, divide the finite phase torus into small boxes and look at many integer times. Two lie in the same box. Their positive difference returns near zero. As the boxes shrink, either some such differences grow without bound or one repeats infinitely often, in which case it is an exact period and we may take its multiples.

Consequently $f(t)\to0$ as $t\to+\infty$ implies $f$ vanishes identically. At any chosen time, the returning shifts take its value arbitrarily close to itself. The same conclusion applies to $t f(t)+g(t)$ tending to zero, with $f,g$ of this form. Divide by $t$ first, then apply the fact twice.

### Step 1. The light determines a common dimensionless distance

Write $r=S-L$ and $`z=\|r\|^2/\theta^2`$ in each model. The square of the brightness equals the squared baseline times

$$
 1+\frac{4}{z(z+4)} .
$$

Cross-multiply the two models' denominators. The result is an equality of real-analytic functions on an interval, so it holds on the whole line. Both $z$ grow quadratically at large times because the relative velocities are nonzero. The positive baselines must therefore agree. Strict monotonicity then gives the same $z$ in both models wherever they are away from alignment, and analytic continuation gives it everywhere.

### Step 2. The scan recovers both projected tracks

Set $k=1/(z+2)$. Equal measured positions mean

```math
 s\cdot(S_1-S_2)=-k\,s\cdot(r_1-r_2).
```

This analytic equality again extends to all times. The right side tends to zero, since $k$ decays quadratically while the separation grows at most linearly. By the fact above, the left side vanishes identically. In particular the projected secular velocities of the sources agree. The scan spans the plane, so the source velocities are equal.

Since $k>0$, the relative scan projections agree too. Subtract to obtain equal **lens** scan projections. Independence of the five functions gives identical lens positions, velocities and parallax.

### Step 3. The reflected path cannot stay reflected

The two relative velocities of the lines now equal the same nonzero vector $V$. The common limit of $z/t^2$ is $`\|V\|^2/\theta^2`$, so $\theta$ is the same in both models. Thus the vectors $r_1,r_2$ have equal lengths and equal scan projections.

For the perpendicular direction $n$, obtained by turning $s$ by a quarter turn, we have

```math
 [n\cdot(r_1-r_2)]\, [n\cdot(r_1+r_2)]=0 .
```

One analytic factor must vanish identically. If it were the second, division by $t$ and recurrence would imply $n\cdot V=0$ for all times. That is impossible because the perpendicular directions span the plane. Hence the first factor vanishes, the two relative tracks agree, and so do the full source tracks. Finally $M=\theta^2/[8.144(\pi_L-\pi_S)]$ gives the assertion about mass.

The proof's extension to large time is a property of the analytic functions in the model. It does not require real stars to follow a tangent-plane model indefinitely.

## Where this argument can fail

**A missing parallax direction.** Let $P(t)$ trace a unit circle and always scan perpendicular to $P(t)$. Increase lens parallax by $d>0$ and decrease lens mass to keep $\theta$ fixed. At unchanged source distance give the source an extra face-on circular motion $dP(t)$. Both apparent positions change together and the scan sees none of that change. Light and scan coordinate still agree. The fifth function in the rank condition vanishes.

**A source distance inferred from the same measurements.** The theorem identifies the apparent source path. It does not separate two terms that have exactly the same time dependence. The [annual example](ANNUAL.md) is one such failure.

There is a useful opposing case. Suppose each explanation has at most one periodic source orbit. If the source parallaxes differ, subtraction of the two identical source tracks expresses the observer factor as a constant plus at most two periodic terms. Each can contribute only integer multiples of its own fundamental frequency to a long-time Fourier average, as is seen by summing a geometric progression over periods. Three nonzero frequencies with pairwise irrational ratios would therefore prevent this exact compensation. A short survey cannot verify such irrationality.

**Finite data.** The proof depends on continuous agreement and gives no bound on the effect of measurement error. The finite-data [sensitivity study](SENSITIVITY.md) shows why the distinction matters even when the source distance is the same in both explanations.
