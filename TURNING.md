# Matching positions without matching depths

[The example](DEPTH.md) · [Numerical inequalities](checks/shifts/depth_guard.py) · [Power calculation](checks/shifts/depth.py)

The orbits in this example were chosen to look alike over the part of the path that enters the survey. Uniform time puts different weights on different parts of an ellipse. The weights matter even if the positions agree. Here we bound both effects.

## A common coordinate for the two orbits

Use the units and initial state from [the construction](DEPTH.md). The true starting radius is L and the gravitational coefficient is L cubed. Energy and angular momentum give semimajor axis RL/β in AU and

```math
e^2=1-\beta(2-\beta-\nu^2).
```

Throughout the box, 1.72 < β < 1.87 and ν < 0.035. Both orbits have eccentricity below 0.9 and are inside the permitted size interval of 3,800–125,000 AU.

Measure eccentric anomaly from its value at the specified turning point. For an increment E from −π to π, set

```math
s=\frac{2\sin(E/2)}{\sqrt{\beta}},\quad
h=\sqrt{1-\beta s^2/4},\quad
N=1+(1-\beta)s^2/2+\nu s h .
```

The orbit is f times the initial position plus g times the initial velocity, where

```math
f=1-s^2/2,\qquad g=s h+\nu s^2/2,\qquad
\frac{dt}{ds}=\frac{N}{h}.
```

For example, the initial eccentric anomaly E₀ satisfies e cos E₀ = 1 − β and e sin E₀ = ν√β. Kepler's equation gives the elapsed dimensionless time by dividing the next expression by β to the power 3/2.

```math
E+(\beta-1)\sin E+\nu\sqrt{\beta}(1-\cos E).
```

Substituting the starting Cartesian basis into the usual sine and cosine ellipse gives f and g. N is the distance divided by L. The projected radius in units R is √(1 − u²) with the signed coordinate

```math
u=s\sqrt{D},\qquad D=1-c^2-c^2\nu s h-Ks^2,\qquad
K=\frac{1+c^2(\nu^2-\beta)}{4}.
```

A central displacement of at most 1.38 AU includes the 0.02 AU disk error and even the original allowed motion of a center of light. Only true projected radii at least 7,998.62 AU can enter, so the absolute value of u is below 0.102. For the whole orbit the absolute value of s is below 1.53. Using K < 0.182, substitute 1.53 in the lower bound on D, then 0.17, obtaining successively bounds 0.17 and 0.12 on the absolute value of s. This rules out an additional contributing arc.

## The density

Set F = D + s D′/2 with the prime denoting derivative in s. In the relevant interval

```math
D\in(0.820,0.841),\quad F\in(0.816,0.842),\quad
J=\frac{dt}{du}=\frac{N\sqrt{D}}{h F}\in(1.06,1.14) .
```

In particular u is increasing. The orbital time density is β to the power 3/2 divided by 2π. Multiplying by the specified probability of drawing that orbit leaves the same factor 1.70 to the power 3/2 divided by 2π in both models. Thus the two latent densities in u have only J left to compare.

At common u, the derivative in β includes the motion of s. In the formula below the partial derivatives hold the other argument fixed.

```math
\frac{d\log J}{d\beta}
=\frac{N_\beta}{N}-\frac{h_\beta}{h}
 +\frac{D_\beta}{2D}-\frac{F_\beta}{F}
 -\frac{sD_\beta}{2F}\,\partial_s\log J .
```

The [arithmetic check](checks/shifts/depth_guard.py) bounds the absolute value by 0.51 s² and evaluates the combined bound before rounding. For detail, the absolute values of the derivatives in s of h, N, D and F are below 0.057, 0.141, 0.051 and 0.10. In the β derivative, divide by s² and use continuity at zero. The N term is negative, of magnitude at most 0.507. Subtracting the h derivative adds at least 0.125. The D term is positive, with D subscript β divided by s² between 0.039 and 0.045. The absolute value of F subscript β divided by s² is at most 0.09. These inequalities follow by differentiating the displayed functions on the stated box. The implementation keeps tighter values. Over a β interval of length at most 0.15 this gives

```math
|\log J_1-\log J_0|\le 0.094\,u^2.
```

For a given R, every phase with absolute u below the first limit here is admitted. No phase above the second limit is admitted.

```math
u_-=\sqrt{1-(8001.38/R)^2},\qquad
u_+=\sqrt{1-(7998.62/R)^2}.
```

Integrate the two limits over the uniform R interval using the bounds on J. An antiderivative of √(1 − (a/R)²) is √(R² − a²) − a arccos(a/R). This gives geometric probability between 0.05238 and 0.06044. Even if a common 10% of the wide part of each parent is assigned an isotropic hidden subsystem independently, its geometric share is bounded by 0.10 times the upper probability divided by the sum of this term and 0.90 times the lower probability. That is below 11.37%.

## What actually reaches the observer

At fixed u, align both true projected positions by the uniform rotation in the sky. Give them the same central error. The measured position, geometric decision, and orientation in the sky then match exactly. A common additional close orbit can be attached in the same sky frame and carried through all visits. For example use a circular 0.26 km/s first chord with uniform 40–80 year period and either mass branch with equal probability. Both early vetoes remain inactive. For the parallax calculation use the ordinary population.

Write b = 0.094 × 0.102². Conditioning on admission changes the density ratio by a second factor bounded by exp(b) in either direction. The squared Hellinger cost of the latent mismatch is therefore at most (exp(b) − 1)²/2. For any additional readings the conditional squared distance integrates against the geometric mean of the two densities. This is bounded by averaging the two ordinary conditional integrals.

The sky transverse velocity is exactly c/√(1 − u²) up to reflection in both models, by conservation of projected angular momentum. The sky radial component in these units is

```math
-\frac{u}{J\sqrt{1-u^2}} .
```

The unit velocity lies between 0.328 and 0.332 km/s. The absolute difference is at most 0.030 times the cube of the absolute value of u in km/s. To get an RMS bound integrate the sixth power of u out to the outer limit and divide by at least the mass out to the inner limit. The ratio of the two limits is below 1.34. The result is

```math
s_v=0.030\,(0.102)^3\sqrt{\frac{1.14(1.34)}{7(1.06)}}
<0.00001446\ \mathrm{km/s}.
```

At matching positions the projected acceleration difference is bounded by 4π²/R² times the range of the inverse cube of N. The wide separation stays above 7,990 AU. Its speed is below 0.12 AU/yr. Each acceleration has time derivative of norm at most twice 0.000001 times 0.12 divided by 7,990. Over all these times a bound on the acceleration difference is 3.4 × 10⁻⁸ AU/yr². Call it a. Divide the following RMS differences by the respective measurement SDs for the Gaussian comparison, with U = 4.74047.

```math
s_v+2.75 U a/2 \quad\text{for the first chord},\qquad
t\,s_v/U+a t^2/2 \quad\text{for each position at year }t .
```

The first expression uses the mean absolute time over the first chord. The position bounds use the same initial position, the velocity difference and the integrated acceleration. Include every coordinate by using the Euclidean vector bound. Revealing the whole noisy chord before censoring can only make discrimination easier.

Finally the depth in AU is R(fz + gw) before reflection. Use the interval for s and allow another 9 × 0.12 AU to reach the parallax epoch. This yields absolute parallax at most 0.257 microarcseconds on one side and between 0.770 and 0.835 on the other. The same formula differentiated, using dt/ds and allowing 15 years of acceleration, bounds the ordinary absolute radial mean below by 87 m/s and the faster one above by 52 m/s.

The [calculation](checks/shifts/depth.py) adds the latent and conditional costs. Only 80% of records have the added readings. For a comparison counting original proposals, use the unnormalized latent cost, at most half the square of exp(b/2) − 1 times the larger admission bound. Multiply the conditional cost by that same upper admission probability. The outside atom adds at most the squared difference of admission probabilities divided by eight times the smaller outside probability. The admission difference is bounded by the larger admission bound times exp(b) − 1.

These estimates deliberately give the observer all usable velocity components. The limitation comes from the hidden depth and the loss of an absolute velocity reference.
