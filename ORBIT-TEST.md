# How to check a six-date mass ambiguity

[Gaia guide](README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

[Start with the worked example](MASSES.md) · [The forecast comparison](SEASONS.md#what-about-mass)

Here are the tests behind the factor-of-two calculation. They apply to a specified, fixed reference path. The results do not generalize to all astrophysically credible orbits, and failure of exact equality does not imply useful statistical power.

## Model

Take six distinct real times $t_i$ in years, positive source parallax $\pi_S$ in milliarcseconds, positive $a=\theta_E^2$ and specified two-coordinate **unlensed** positions $d_i$ relative to the foreground. The heavier model starts at $d_i$, adding an unknown projected circular orbit $U$. The lighter model has half the lens mass and adds a free line $b+vt_i$ and another possible projected circular orbit $V$. Both have the same parallaxes and a single foreground lens.

Each source is a one-solar-mass star with a dark companion of up to one solar mass. Use the circular two-body relation in [the example](MASSES.md#are-the-orbits-possible). For frequency $f$ in cycles per year the radius cap is

$$
 R(f)=\pi_S(4 f^2)^{-1/3},\qquad 1/12\le f\le4 .
$$

A two-by-two sine and cosine coefficient matrix describes an allowed orbit exactly when its largest singular value is at most this cap. Orientation, phase and sense are free. Positions must clear 150 mas in both explanations. The question is whether **there exist** two such explanations with the same six brighter-image positions. We are not fitting a prescribed series of measured positions.

## Checking existence

Use $h=f_a$ from [the image equation](MASSES.md#the-measurement). A candidate has frequencies $f,g$ for the lighter and heavier models, respectively. The rows of $A$ are

$$
 (1,t_i,\cos(2\pi f t_i),\sin(2\pi f t_i),\cos(2\pi g t_i),\sin(2\pi g t_i)).
$$

Stack the two coefficients of the line, the two coefficients of $V$, and the **negatives** of the two coefficients of $U$ as six rows of a matrix $C$. Let $W(C)$ be the negative of the contribution from the last two columns, so it equals the sampled $U$. The equations to solve are

$$
 E(C)=AC-\tfrac12 h(d+W(C))=0.
$$

Try a numerical inverse $M$ and a numerical solution $C_0$. The following check does not require either to be exact. Use the largest Euclidean norm of a row for a six-by-two matrix, the maximum absolute row sum for a six-by-six matrix. Let a ball of radius $e$ about $C_0$ satisfy the orbit caps and the heavier model's separation constraint throughout. For example, a change in either orbit's coefficient matrix has operator norm at most $\sqrt2 e$. Let $r_*$ be a positive lower bound on all heavier separations on the ball.

For the map $C\mapsto C-ME(C)$, a sufficient Lipschitz constant is

```math
 q=\|I-MA\|_\infty+\|M\|_\infty\,\frac{\sqrt2 a}{2r_*^2}.
```

Indeed the last two columns give a change at most $\sqrt2$ times the matrix change, and $`\|Dh\|\le a/r_*^2`$. If $q<1$ and $`\|ME(C_0)\|\lt(1-q)e`$, the map contracts the closed ball into itself. The matrix $M$ is invertible because $`\|I-MA\|_\infty\lt1`$. The fixed point therefore solves the original equations. At the solution the lighter separation exceeds the heavier one because the required correction points outward. This is why checking the heavier separation on the whole ball suffices.

## Ruling out equality across a range of periods

The converse calculation needs more than a search over trial periods. For each of the six positions write

$$
 S_i=\tfrac12 h(d_i),\qquad J_i=I+\tfrac12 Dh(d_i).
$$

If equality holds, then $S_i=b+vt_i+V_i-J_i U_i+\eta_i$. For a rectangle of possible frequencies let $R_g$ be the **largest** possible heavy-model orbit radius there. With $`m_i=\|d_i\|-R_g>0`$,

```math
 \|\eta_i\|\le 2aR_g^2/m_i^3 .
```

To check the remainder, put $h(x)=k(r)x$, $k=(\sqrt{1+4a/r^2}-1)/2$ and $n=x/r$. Then $Dh=kI+rk' nn^T$. In a unit direction, the derivative of $nn^T$ has operator norm at most $1/r$. Use $|k'|\le2a/r^3$ and $|(rk')'|\le4a/r^3$ to bound the second derivative of $h$ by $8a/r^3$. Taylor's factor of one half and the mass factor of one half give the displayed bound.

Choose six two-vectors $w_i$ with $\sum w_i=\sum t_i w_i=0$. Denote by $B_f$ the sampled two-column sine and cosine matrix and by $Jw$ the rows $J_i^T w_i$. For fixed frequencies a necessary inequality is

```math
 \left|\sum_i w_i^T S_i\right|
 \le R(f)\|B_f^T w\|_*+R(g)\|B_g^T Jw\|_*
 +\sum_i\|w_i\|\,2aR_g^2/m_i^3 .
```

The star denotes the sum of singular values. This follows by taking the inner product of the six equations with $w$, eliminating the line, then using the duality between operator and nuclear norms. Any strict violation excludes the two frequencies. Different rectangles can use different directions.

For a whole interval of half-width $s$ around $f_0$, rephase the basis at an arbitrary common time $c$. Bound the first nuclear norm by the larger of the two endpoint values of the **linearized** matrix $B_{f_0}^Tw\pm s B'_{f_0}{}^Tw$, plus

```math
 2\pi^2s^2\sum_i(t_i-c)^2\|w_i\|.
```

The endpoint maximum follows from convexity. The remainder follows from the norm of the second derivative of each circular basis vector and the nuclear norm of a rank-one matrix. Use the same calculation with the second frequency and $Jw$, and the largest radius caps on the rectangle. Subdivide rectangles that are not yet excluded. This includes equal frequencies, arbitrarily close frequencies and the ends of the allowed ranges.

## Extent of the check

The [schedule study](SEASONS.md) supplied six dates for each of 547 retained examples. The first frequency search used 20 periods, or 380 ordered pairs of different periods. It found 530 copies. An expanded search and tighter solution bounds supplied three more. The solution checks used a radius of .0001 in the row norm, or .00001 for the last case. The 14 other cases required 22,017 final rectangles in total. Each root partition covered the full frequency square. Every unsolved rectangle was replaced by four children.

We rounded the proposed coefficients and approximate inverse, bounded the changes of the image equation, checked the contractions and verified each separating inequality with integer or rational bounds. For the separating directions the middle four weights determine the endpoints exactly from the two zero-sum constraints. The arithmetic check starts at the six modelled input positions and times. It cannot certify the real stars, a measurement probability or the physical correctness of the synthetic observing rules.

The [public program](checks/two_masses.py) independently constructs the explicit example by solving for the Fourier coefficients. [Its tests](checks/test_masses.py) also check the distant-source obstruction without a frequency grid. The underlying individual schedules and proof records of the restricted comparison are not included in this release.
