# Two skies with the same measured track

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Interactive example](twins.html) · [Measurement experiment](COMPONENT.md) · [Reproduce](checks/README.md)

**Follow-up.** [The smallest possible change of light](TRACK.md) classifies the full family of straight-line pairs. [The three-rate test](COLOUR.md) checks one of their assumptions on the original observations.

A star brightens. Its measured position moves along a curve, turns and returns toward its original track. Even if we could measure both the light and the position perfectly, would that prove gravitational lensing?

Here are two ways a measurement could be ambiguous. The first requires **two stars with coordinated light curves**. The second requires **uncertainty about the instrument response** on a single visit. These are mathematical examples. Neither is a proposed classification of the two Gaia sources.

## One point lens or two variable stars

In the frame of the unlensed source, let $\mathbf u=(\tau,u_0)$ be the vector from lens to source in Einstein radii. Time $\tau$ is measured from closest approach in crossing times. Write $`s=\|\mathbf u\|^2`$ and $r$ for the angular Einstein radius. A dark point lens produces total light $A$ in units of the original source and a shift $\boldsymbol\delta$ of the unresolved centre of light.

$$
A=\frac{s+2}{\sqrt{s(s+4)}},\qquad
\boldsymbol\delta=\frac{r\mathbf u}{s+2}.
$$

See [Gaia’s microlensing conventions](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_ml/ssec_cu7var_ml_intro.html). Now remove the lens. Put two stars at positions $\mathbf 0$ and $kr\mathbf u$. The second moves in a straight line. Give them the following brightnesses.

$$
F_1=A-\frac{A}{k(s+2)},\qquad F_2=\frac{A}{k(s+2)}.
$$

For $k=1/2$ or $k=1$ and nonzero impact, both are positive at all finite times. Total light is exactly $A$. Their centre of light is $F_2kr\mathbf u/A=\boldsymbol\delta$. Every projection onto a scan axis agrees. Adding another known neighbour to both scenes preserves the agreement in total light and first moment.

Try the [interactive example](twins.html) offline. At the initial setting both skies give 1.4223 times the original light and the same +1.0667 mas displacement. Move to the opposite side of the peak. The sign reverses in both. The projected spreads remain different.

**What would distinguish them?** Along the instantaneous direction of $\mathbf u$, the light-weighted second moment about the source is $2r^2/(s+2)$ for the lens and $ksr^2/(s+2)$ for the pair. For the lens, square the image positions $r(\pm\sqrt{s+4}-\sqrt{s})/2$ and weight them by $(A\pm1)/(2A)$. For the pair, only the moving star contributes. The moments coincide at $s=2/k$, so even a width measurement can miss the difference at particular times. A calibrated series of images or an independent measurement of the separate sources can test this construction.

**How artificial is the alternative?** At $k=1/2$, one star must dim to $\sqrt{s/(s+4)}$ while the other brightens to $2/\sqrt{s(s+4)}$. Matching all colours could require similar spectra too. The construction sets no probability for this coordination. Ordinary [variability-induced motion](https://arxiv.org/abs/2611.14690) often involves just one variable source.

In fact, with one variable source, any number of constant-light companions, and only straight-line motion at constant velocity, this exact continuous match is impossible. After removing any known common light, the centre at total flux $A$ would have the form $p(\tau)+q(\tau)/A$ with affine vectors $p,q$. To see this, assign the remaining light to the variable source at $p$, then sum each constant companion’s flux times its offset from $p$ to get $q$.

If this were the lens track on an interval, multiplying by $s+2$ would equate a polynomial vector to $q(\tau)\sqrt{(\tau^2+u_0^2)(\tau^2+u_0^2+4)}$. Squaring a nonzero component would give a polynomial square with odd multiplicity at four distinct complex roots, impossible for $u_0\ne0$. Thus $q=0$. No affine vector times $s+2$ can equal the nonzero linear track numerator. This argument assumes continuous two-dimensional measurements. It gives no detection threshold for a few noisy scans or for accelerated motion.

## A finite window can hide a shift

There is a second difficulty even with the target brightness known exactly. Suppose only a finite along-scan interval is observed. The instrument’s line response is positive and normalized with known centre and variance, but its detailed shape is uncertain. The following example produces exactly the same intensity throughout that interval for a real shift and a brightening alone.

[Run the numerical check](checks/window_alias.py) with the standard library. Both directions of a $4/3$ mas shift are included.

<details>
<summary>Construction and positivity check</summary>

Let $L$ be the distribution of the [two image offsets](COMPONENT.md) at $u=1$, with their fluxes divided by $A$. Denote its mean by $\delta$, variance by $V$, and set $h=\delta/2$. Let $B$ be a centred unit density. Use the following two candidate instrument responses, before applying the lens.

```math
K_1(x)=B(x+h)+H(x),\qquad
K_0(x)=\int B(x+h-y)\,dL(y)-H(x).
```

Choose $H$ supported outside $|x|\le600$ mas, with integral zero and first and second raw moments $h,V/2$. Then both responses are centred and normalized with the same variance $\mathrm{Var}(B)+h^2+V/2$. Every image offset has magnitude less than 7 mas, so for $|x|\le520$ mas both $H(x)$ and $H(x-y)$ vanish. Consequently $K_1*L=K_0$ pointwise on that interval. Every integrated bin there agrees. The same background and unchanged neighbouring light can be added in both scenes.

Here is an explicit choice that keeps both kernels positive. Use normalized Moffat densities proportional to $(1+x^2/b^2)^{-\beta}$. Take $B$ to be a mixture with weight $79/80$ at $(b,\beta)=(105,4.5)$ and weight $1/80$ at $(600,2)$. Call the second density $g$. Define

```math
E_d(x)=g(x)\left[\frac{x^2-d^2}{600^2+x^2}\right]_+^2.
```

Let $m_j,n_j$ be the integrals against $|x|^j$ of $E_{600},E_{1200}$ respectively. Put $b_0=n_0/m_0$, $a=h/m_1$ and $c=V/[2(n_2-b_0m_2)]$. The denominator in the last expression is positive since the ratio $E_{1200}/E_{600}$ grows with $|x|$. Then

```math
H=a\,\mathrm{sgn}(x)E_{600}+c(E_{1200}-b_0E_{600}).
```

The required moments follow by symmetry. The [code](checks/window_alias.py) integrates the moments with the substitution $x=600\tan t$. Both final responses have variance about 6,319.42 mas². The integrated absolute size of the tail adjustment alone is at most 0.000397. The central profiles differ too.

Inside 600 mas the responses are positive mixtures. In the tails, $|E_d'|\le |g'|$ by differentiating the expression above. The maximum shift of any translated copy of $g$ in the construction is $\ell=\max(|h|,\max_{y\in\mathrm{supp}(L)}|y-h|)$. For $|x|>600$, each translated derivative points downhill away from the centre. Its magnitude is at least $(1-\ell/600)\exp(-3\ell/600)|g'(x)|$ by bounding the ratio of the linear factors in the derivative and the log slope of $(600^2+x^2)^{-3}$. Including the mixture weight gives a factor greater than 0.01191. The adjustment contributes at most $|a|+|c|(1+b_0)<0.01056$. Both tails therefore decrease to zero and remain positive.

</details>

This example lets the target response differ between hypotheses. It would fail if an independent calibration fixed that shape. A second star known to have the same profile, a wider aperture or a response tied across many dates could also expose the difference. The calculation says what assumptions need testing. It gives no evidence that either constructed profile describes Gaia.

[Sources and credits](REFERENCES.md) · [How the examples were developed](PROVENANCE.md)
