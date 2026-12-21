# How little must two stars change to copy a lens?

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Interactive example](exchange.html) · [Run the checks](checks/exchange.py) · [What the Gaia files show](COLOUR.md)

A single point lens produces a distinctive curve in the sky. Can two unresolved stars travelling in straight lines produce that very curve if they vary in brightness?

[One construction](AMBIGUITY.md) already says yes. It keeps a star at the origin and puts the other on the line from the lens to the source. Now we ask a harder question. **Among every pair that can copy the entire track, what is the smallest possible swing in their shares of the light?**

For a 4 milliarcsecond (mas) Einstein radius, impact parameter 0.5, and a pair no farther apart than 25 mas over six crossing times on each side of the peak, the minimum half-range is **8.89 percentage points**. The familiar construction needs 20.15 points. The more economical pair shares the light equally at closest approach.

![The two stars move vertically in opposite directions. The centre of light follows the lens curve. Their brightness shares can cross at half, with less change than in a pair whose second star peaks at closest approach.](exchange.png)

The plot shows the second star supplying 58.9% of the light at 1.5 crossing times after the peak. It supplied 41.1% at the corresponding earlier time. The centre of the pair follows the lens prediction **throughout the interval**, including between visits. Both stars can stay luminous. We have chosen coordinated light curves, with no assumption that such coordination is common.

The minimum is for an ideal measurement of **both coordinates over the full interval**. A sequence of single-coordinate scans can admit other copies requiring a smaller change. The constructed pairs still work when projected onto any scan direction. A calibrated image can contain additional information beyond the centre of light.

## Build the pair

In the frame of the unlensed source, let $t$ be the time from closest approach in units of the Einstein crossing time, $u$ the signed nonzero impact parameter, and $r>0$ the Einstein radius. Write $a=2+u^2$ and $D=t^2+a$. In the [rectilinear point-lens model](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_ml/ssec_cu7var_ml_intro.html) the unresolved images have total light and position

$$
A=\frac{D}{\sqrt{D^2-4}},\qquad w=\frac{r(t,u)}{D}.
$$

For the example above, put the midpoint of the two stars at $(0,8/9)$ mas and their separation vector at

$$
g(t)=(15,-10t/3)\ \mathrm{mas}.
$$

Their positions are the midpoint minus and plus $g/2$. Give star B the fraction

$$
f(t)=\frac12+\frac{4t}{15(t^2+2.25)}
$$

of the total light $A(t)$, and star A the rest. In the horizontal direction the light centre is $15(f-1/2)=4t/D$. In the vertical direction it is $8/9-(10t/3)(f-1/2)=2/D$. The separation is 15 mas at closest approach and 25 mas at the endpoints. The extreme shares occur at $t=\pm1.5$.

## Classify all exact copies

Let the first star have position $b(t)$ and the second $b(t)+g(t)$, both affine in time. Require $b+fg=r(t,u)/D$. Put $n=(t,u)$. The two-dimensional determinant eliminates the unknown light curve,

$$
D\det(b,g)=r\det(n,g).
$$

The right side has degree at most two, so $\det(b,g)$ is constant and the right side is a multiple of $D$. Equating coefficients gives the entire family of possible separation vectors,

$$
g(t)=(Pt+Q,\ uP-uQt/a).
$$

Here $P,Q$ cannot both vanish, since a single affine position cannot equal $w$. With $J=aP^2+Q^2$ one solution is

$$
f_0(t)=\frac{r(aP+Qt)}{JD},\qquad
b_0=\frac rJ(-PQ,uQ^2/a).
$$

Substitute to check the identity. The two coefficient vectors of $g$ are independent because their determinant is $-uJ/a$. In the basis of those vectors $g$ has coordinates $(1,t)$. Every affine difference $b-b_0$ must be parallel to $(1,t)$. Its first coordinate must be constant, or the second would contain a quadratic term. Hence we can only add a constant to $f_0$ and subtract that multiple of $g$ from $b_0$.

This freedom lets us centre the extremes of $f$ on $1/2$. Fractions between zero and one are possible exactly when the half-range of $f_0$ is at most $1/2$. For both stars to be strictly luminous, use the strict inequality. No variability law went into this calculation.

## Minimize the swing

Cap the separation by $L$ on $[-T,T]$ with $x=T/\sqrt a\ge1$. Scaling up the separation divides the required change in fraction by the same factor. Use the largest allowed scale. Before scaling, set $P=\cos\theta/\sqrt a$ and $Q=\sin\theta$. Reflection of time and exchange of labels allow $0\le\theta\le\pi/2$. Put $k=u^2/a$.

The greatest unscaled length $M$ occurs at an endpoint, with

$$
M^2=1+kx^2+(1-k)\big[(x\cos\theta+\sin\theta)^2-1\big].
$$

Scale $g$ by $L/M$. The required fraction, before adding a constant, is

```math
\frac{rM}{2L\sqrt a}\{\cos\theta+\cos(\varphi-\theta)\},
\qquad \varphi=2\arctan(t/\sqrt a).
```

The moving cosine reaches one. Its range increases until $\theta_c=2\arctan(1/x)$, when it first reaches minus one as well. On $[0,\theta_c]$ the quantity $x\cos\theta+\sin\theta$ is at least $x$, its value at both endpoints. Thus the product of the range and $M$ on that interval is least at zero. On $[\theta_c,\pi/2]$ the range stays at two and $M$ is least at $\pi/2$.

We need only the two endpoint constructions. The minimum half-range is

```math
H=\frac{r}{2L\sqrt a}
\min\left\{\frac{x^2}{1+x^2}\sqrt{x^2+k},\ \sqrt{1+kx^2}\right\}.
```

The first choice has the fraction peak at closest approach. The second has it cross halfway there. Either can win for different intervals and impact parameters. The [numerical checks](checks/test_exchange.py) compute extrema by differentiating the original fractions. The [arithmetic checks](checks/exchange.py) compare polynomial coefficients exactly.

## How colour could tell the difference

Define a colour vector as two rates divided by the rate in the position-measuring band. The two stars have fixed vectors a distance $\Delta>0$ apart. The weight of star B in the position measurement differs from its share of the reference light used for colour by at most $h$. Let $\epsilon$ be the largest distance of the observed noiseless colour from a constant target colour.

The photometric fraction can change by at most $2\epsilon/\Delta$. The position weights can gain at most another $2h$ in total range. Thus every copy requires

$$
h+\epsilon/\Delta\ge H.
$$

The bound is attainable when both spectra can be placed symmetrically about the target. Centre the position weights on $1/2$ and clip them into $[1/2-\epsilon/\Delta,1/2+\epsilon/\Delta]$ to form the photometric weights. At equal weighting across instruments and $\Delta=.25$, the example needs a colour excursion of at least .02222 in linear rate ratios. At a 400 mas cap the **position weight** need differ by only .00556 from a constant half share to hide the colour change entirely.

### What defeats that argument?

* **The sampling.** If the two spectra differ only in the red band, keep the exact weights when measuring position and reset them to half whenever red is measured. For distinct point samples one can interpolate continuously and retain the same total light at all times. A bound on rates of change, or overlapping exposure intervals with known response, matters. This construction could require extraordinarily fast coordinated variability.
* **Additional stars.** Give four stars colours $(.79,.75)$ plus $(\pm.2,0)$ and $(0,\pm.2)$. Place the first pair symmetrically about the origin, the other pair symmetrically about $rn/2$, with fixed small offsets. Share light equally within each pair. Give the second pair the fraction $2/D$ of the total and the first pair the rest. All are positive, each pair has the same mean colour, and the overall centre is exactly $rn/D$. Even four distinct colours with no collinear triple can do this. The example specifies three rates, with no claim that individual stars have these particular spectra.

### What if the observer moves?

For a finite check, let every stellar track be a constant plus a velocity times $t$ plus a scalar multiple of one known two-coordinate parallax factor $P(t)$. Take $n$ in the same five-dimensional space $V$, with $`D=2+\|n\|^2`$. For $N$ complete vector measurements let $S$ have columns $1,t,t^2,P_x,P_y,tP_x,tP_y$, and let $K$ represent $g\mapsto\det(n,g)$ on $V$.

If $S$ has rank seven and $[\mathrm{diag}(D)S,K]$ has rank eleven, every exact pair has **both positions proportional to $n$**, with constant multipliers. Indeed determinants of any two stellar tracks are in the span of $S$ since $\det(P,P)=0$. The kernel of $K$ contains $n$, so its rank is at most four. The rank assumptions force rank four and disjoint column spaces for the two blocks. The determinant identity above forces $\det(n,g)=0$, so $g$ is a constant multiple of $n$. This multiple is nonzero, since $rn/D$ in $V$ would put all of $K$ in the first block’s span. Now $\det(b,g)=0$ gives the same proportionality for $b$.

The [exact example](checks/exchange.py) uses 11 observations spaced by half a crossing time, beginning at $t=-2.5$. Use $P=(\cos\phi,.6\sin\phi)$ and increase $\phi$ from zero by $\arctan(4/3)$ at each step. With $n=(t,.5)+.1 P$, the combined rank is eleven. Removing the .1 term gives ten. Annual parallax can take away the cheaper construction. The proportional pair remains when its fractions are feasible. Rank alone gives no guarantee of useful precision, and the argument needs vector positions.

[Back to the two Gaia examples](COLOUR.md) · [Data and credits](REFERENCES.md)
