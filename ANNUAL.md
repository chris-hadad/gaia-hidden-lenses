# How an orbit can hide a change of mass

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Interactive example](annual.html) · [Calculation](checks/annual.py) · [A comparison with Gaia](SENSITIVITY.md)

**An ideal observer can see exactly the same brightening and exactly the same image motion for two different lens masses, at every instant.** In one version, the line-of-sight velocities of the two possible background stars agree as well.

This is a mathematical example. We choose the distances and orbits to make the signals agree. The effect of an orbiting source on microlensing is often called *xallarap*. Its relation to annual parallax and the danger it poses to mass estimates are [established problems](REFERENCES.md#annual-motion-and-mass).

## Start with the positions

A foreground object, the **lens**, bends the light of a more distant **source**. In the example both images of the source enter a single measurement. The lens and any companion to the source contribute negligible light.

Write the apparent positions of the unlensed source and the foreground lens as $S$ and $L$. Use milliarcseconds (mas) for angles, solar masses for mass and astronomical units (au) for the observer's position. Let $\pi_S$ and $\pi_L$ be the parallaxes, with $\pi_L>\pi_S>0$. A larger parallax means a nearer object. Put

```math
 \theta^2=8.144 M(\pi_L-\pi_S),\qquad r=S-L,\qquad z=\|r\|^2/\theta^2 .
```

For a single point lens of mass $M$, the magnification and unresolved light centre are

$$
 A=\frac{z+2}{\sqrt{z(z+4)}},\qquad C=S+\frac{r}{z+2}.
$$

Keep the lens's apparent path fixed. Double its mass while halving the difference in parallax between lens and source.

| Model | Lens mass | Source parallax | Lens parallax | $\theta^2$ |
|---|---:|---:|---:|---:|
| First | 5 | 0.25 mas | 0.75 mas | 20.36 mas² |
| Second | 10 | 0.50 mas | 0.75 mas | 20.36 mas² |

The angular scale is unchanged. Can the **entire apparent source path** stay the same too?

## Move the star to cancel the new parallax

Let the projection of the observer's orbit on the sky be $R(t)$. Parallax contributes $-\pi_S R(t)$ to the apparent position. Increasing $\pi_S$ by 0.25 mas therefore adds $-0.25 R(t)$ mas. A matching source orbit can supply precisely the opposite motion. In the second model, a one-au source displacement spans 0.50 mas. A primary orbit of **half an au** has the required scale.

Kepler's law permits this. Use a one-year period, with a one-solar-mass primary. For a companion of $q$ solar masses the semimajor axis of the primary in au is $q/(1+q)^{2/3}$ in the conventional solar units used here. This increases continuously. A companion of about **0.717 solar masses** supplies the half-au orbit. We have to get the phase, shape, sky orientation and light-travel time right as well.

![Brightness and east position agree throughout the two-year example. The radial velocity of one source varies with a semiamplitude of nearly 13 kilometres per second.](annual.png)

This diagram has a single star in the first model. The varying radial velocity of the other star could separate them. In [the interactive version](annual.html) choose **Two rotated orbits**. The first source now also has a companion. The two possible orbits turn in the same sense and are rotated by half a turn around the line of sight. Their sky motions have opposite signs. Their distances from their respective orbital centres along the line of sight agree. So do their radial velocities.

The required semimajor axis is now $0.25/(0.25+0.50)=1/3$ au in **each** system. Both companions have about 0.421 solar masses and the common velocity semiamplitude is 8.60 km/s. This second construction has its own common light curve and position track. It does not add companions to the first example while holding that example's observations fixed.

## Why the light times agree

Here are the inputs to reproduce the example. The observer travels on a one-year orbit with eccentricity $e=0.0167$. Define

```math
 Y=\tfrac12\sqrt{1-e^2},\quad Z=\sqrt{3}\,Y,\quad
 R=(\cos\phi-e,Y\sin\phi),\quad R_z=Z\sin\phi.
```

The positive depth coordinate points away from us toward the star. Measure time in years. The observer anomaly satisfies $\phi-e\sin\phi=2\pi t$. For a fixed source direction in the distant-source approximation the barycentric arrival time is $t_B=t+R_z/c$, where $c$ is the speed of light in au per year. With $k=2\pi/c$ and $h=e-kZ$,

$$
 \phi-h\sin\phi=2\pi t_B .
$$

Let $d=\pi'_S-\pi_S$. Set $a=d/\pi'_S$ for one orbit or $a=d/(\pi'_S+\pi_S)$ for two. A negative value reverses the sky axes. Choose the second source's physical orbit as

$$
 (a(\cos\psi-e_s),aY\sin\psi,H\sin\psi).
$$

For two orbits change the signs of both sky coordinates in the first model, keeping the same depth. To be a projected Kepler ellipse with semimajor axis $|a|$ and emission phase $\psi=\phi$, we need

$$
 H^2+a^2Y^2=a^2(1-e_s^2),\qquad e_s=h+kH .
$$

The first equation is the length of the three-dimensional minor axis. The second follows by substituting the source emission time $t_B-H\sin\psi/c$ into Kepler's equation. Constant travel times are absorbed in the choice of orbital phase. Substitution gives the quadratic

$$
 (1+a^2k^2)H^2+2a^2hkH-a^2(1-h^2-Y^2)=0.
$$

For the entire slider $|a|\le1$. Since $h^2+Y^2<1$, both signs of the depth are possible for nonzero $a$. The roots have $|H|\le|a|$ and $0<e_s<1$. Kepler's equation with the effective eccentricity $h$ has a unique solution, so the source and observer phases agree. At $a=0$ use a single star.

Finally add a constant east offset $d(e_s-e)$ to the second source. The difference of the source orbits in angular units, including this offset, is exactly $d R$. The two apparent source positions now coincide for **all** times. They give identical light and both coordinates of the image centre. Every one-dimensional scan agrees too.

The foreground line in the diagram is $(14t_B-0.7,-2.4)$ mas before parallax. The [Python reader](checks/annual.py) solves for the two images and adds their light. The [interactive diagram](annual.html) computes the unresolved centroid directly.

## How to distinguish the examples

An observer displaced east by $b$ au, with the same depth and arrival time, sees an additional source-position difference $-db$ mas eastward. The foreground path still agrees between hypotheses at this second site. With **One orbit** at the default masses and a displacement of 0.01 au, the largest differences sampled over two years are 392 parts per million in light and 3.58 microarcseconds in sky position. These are differences between noiseless predictions. Neither sensitivity nor visibility is assumed.

[What perfect scans could recover](CONTINUOUS.md) explains why an independently established source distance changes the ideal question. [The Gaia comparison](SENSITIVITY.md) asks how well this distinction survives real sampling and measurement errors.

## What the example leaves open

The two distances are 4 and 2 kiloparsecs. Equal apparent brightness therefore requires suitable intrinsic luminosities or extinction. We allow the same apparent baseline without a stellar-evolution constraint. The examples assume a dark companion, constant received unlensed light, local tangent-plane coordinates, constant distance within each binary, a single point lens and no differential time delay between images. They omit perspective changes, changes in brightness from velocity, stars of finite size, interactions within the binary and response from the detector. The observer follows one exact ellipse. Real spacecraft do not. No claim about the frequency of such a coincidence follows.
