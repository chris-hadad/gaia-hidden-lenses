# Two destinations from three orbits

[Study guide](README.md) · [Orbital calculation](checks/three_orbits.py)
· [Independent enclosures](checks/orbit_enclosure.py)

Suppose a previous investigation has left exactly three possible
orbits. We know the three options, the point spread function, the
sky background and the source brightness. We want to know where
the object will be at the center of the next season. We can pay for
specific nights from the first season. All nights already exist, so
we can read a later one before an earlier one. Each night costs one,
however many pixels from it we use.

## Success

There is a reference orbit, denoted 0, and two alternatives A
and B. On day 365, A and B agree to within a millionth of an
arcsecond. Orbit 0 puts the object about 21 arcseconds away.

| Assumed orbit | East on day 365 | North on day 365 |
|---|---:|---:|
| 0 | 5488.5472″ | 215.9596″ |
| A | 5509.4673″ | 217.7899″ |
| B | 5509.4673″ | 217.7899″ |

Coordinates are angular offsets on a fictional tangent plane.
A procedure reports **reference** or **alternative**, for example
by returning one of two one-arcsecond circles. No choice between
A and B is required. Its probability of reporting alternative
must be at most .01 under 0 and at least .80 under A and under B.
There is no prior on which path is true. Use a hard maximum
number of nights, with each date usable once. No position from
the second season goes into the decision.

A fixed schedule can randomize a set of dates before seeing any
pixels. Its final decision can use everything on those nights.
An adaptive rule may choose the next date using all previous
readings. Both can use independent random numbers. Both pay
for the whole procedure, including any choice based on an earlier
success.

## The three trajectories

Time is in uniform days. At day zero the center of the Earth is at
$(1,0,0)$ in astronomical units, moving at $(0,k,0)$ with
$k=0.01720209895$. It follows a unit circle. The fictitious tangent
point is 8° east and 5° north in ecliptic coordinates in this frame.
Use orthonormal east and north axes. The initial state is defined
at **emission** for the ray received at the geocenter on day zero.

| Orbit | East, north in arcsec | Rates in arcsec/day | Range in au | Radial coefficient |
|---|---|---|---:|---:|
| 0 | 4.410, −3.780 | −74.508, 1.701 | 39.2500 | .1400 |
| A | 4.422, −3.789 | −74.506, 1.705 | 39.2392 | .0597 |
| B | 5.715, −3.767 | −74.507, 1.705 | 39.2441 | .0368 |

Only the decimal values in [STATES](checks/three_orbits.py) define
the example. The table is rounded. Let $b$ be the tangent direction,
$E$ the matrix with the two tangent axes as columns, $p$ and $g$
the two offsets and rates above, $d$ the range, $w$ the final
column, and $s$ one arcsecond in radians. Form $a=b+sEp$,
$n=a/\lVert a\rVert$ and $P=I-nn^T$. With initial Earth state $O,V$,

```math
r=O+d n,\qquad
v=P\left(V+\frac{d s E g}{\|a\|}\right)
    + w n\frac{k}{\sqrt{\|r\|}} .
```

The rates specify a velocity before light-time corrections. The
radial coefficient scales the Sun-centered velocity along the line
of sight by the local circular speed. All three paths are bound,
prograde ellipses with eccentricities below .19 and inclinations
near 5.4°. Propagate by the two-body equation with solar
gravitational parameter $k^2$.

At reception time $t$, add a rotating site at latitude 33° with
obliquity 23.44° and radius 6371 km to the Earth position. Use
rotation phase $(2\pi+k)t$, a local midnight convention. Let $o(t)$
be the resulting position. Solve for the elapsed emission time $u$,

```math
 u=t+\frac{d-\|r(u)-o(t)\|}{c},
 \qquad c=\frac{299792.458\cdot86400}{149597870.7}.
```

For the direction $z$ from observer to body the camera coordinate
is $E^T z/(s b^Tz)$. The clock is an artificial uniform dynamical
time. The model neglects other bodies, the eccentricity of Earth's
orbit, atmospheric refraction, observer aberration and uncertainty
in registration. It is not an ephemeris.

## From images to two scores

The [43 dates](checks/three_orbits.py) are day offsets between
−56 and +58. Start at even days from −60 to +60, remove every
fifth visit centered on zero and the interval from −16 through
−8, then apply a 28° altitude cut on the field center. These are
assumed available nights.

A night provides an image of the whole indicated field with
independent unit Gaussian errors in background-subtracted pixels.
The model takes a uniform tangent grid in one-arcsecond pixels
with centers at integers. Integrate a circular Gaussian with
two-arcsecond full width at half maximum over each pixel. Average
three positions at −10, 0 and +10 seconds about mid-exposure.
Use the 13 by 13 pixel square about the nearest center to the
mean position, with zero outside. This finite shutter and
truncation are part of the experiment. All relevant positions
on a date fit in a small common field.

A stationary source of magnitude 20.4 centered on a pixel has
normalized signal five in a matched filter. Use magnitude 21.4,
so multiply its flux by $10^{-0.4}$. Keep apparent flux constant
in the first experiment. The [brightness study](BRIGHTNESS.md)
changes that assumption.

Let $m_0,m_A,m_B$ be the three possible vectors of expected pixel
values for a given night. Put $a=m_A-m_0$, $b=m_B-m_0$ and write
$Y$ for the data after subtracting $m_0$. The two log likelihood
ratios relative to 0 are

```math
 \ell_A=a^T Y-\tfrac12\|a\|^2,\qquad
 \ell_B=b^T Y-\tfrac12\|b\|^2 .
```

The covariance of this pair is the same under all three laws,

```math
 G=\begin{pmatrix}
 \|a\|^2 & a^T b\\
 a^T b & \|b\|^2
 \end{pmatrix}.
```

Under 0 the means are minus half the diagonal. Under A or B,
add the first or second column respectively. Everything outside
the span of these two image differences has the same distribution
under all hypotheses. The likelihood ratios retain all the
information about this choice, including when picking the next
night. Pixel values are independent across dates in this model.

[Which dates work?](FIXED.md) · [An adaptive strategy](ADAPTIVE.md)
· [How the example was found](SOURCES.md)
