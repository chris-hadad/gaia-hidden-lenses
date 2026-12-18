# Which information can be compressed exactly?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

There are two distinct questions about a Gaussian measurement with known noise. One concerns a few specific histories. The other asks to preserve the likelihood for every smooth monotone history. An accurate answer to the first can coexist with an arbitrarily bad answer to the second.

## A sharp dimension count

Let $r$ be the number of distinct positive redshifts. Index all rows, including repetitions, by a matrix $E$ with one unit entry in each row selecting its redshift. Let $L^tL=C^{-1}$, where $C$ is positive definite. Use independent acoustic and candle errors here. Model means relative to any fixed reference are $E d+M1$ in magnitudes. In whitened space the unrestricted offset is the line $L1$. Let $R$ be orthogonal projection away from that line.

**Exactly $r-1$ linear contrasts suffice to preserve the entire relative Gaussian experiment**, for both monotonicities and arbitrary positive smooth densities. Take an orthonormal basis of the range of $RLE$ and project the whitened observations onto it. The remaining relative coordinates have zero mean and independent unit noise and can be simulated back. This is an exact reduction even with unequal correlated replicates. It does not license deletion of rows or ordinary averaging. The identical input to the distance integral is what permits the reduction.

Fewer linear coordinates lose some pairwise relative likelihood information even for one monotonicity. Fix matter and begin with a strictly decreasing positive linear density. In each open interval between consecutive distinct positions, starting at the origin, perturb it by a small independent multiple of a smooth positive bump supported inside. Positivity and strict decrease persist in a neighborhood of zero. The Jacobian of the resulting cumulative log distances is lower triangular with nonzero diagonal, since a bump first changes its own integral by the integral of $-h^3/2$ times that bump. Thus the possible means contain an open set in the $r$ redshift coordinates. The same proof starts at a strictly increasing profile. Every nonzero missing direction loses information. Adding independent acoustic data cannot restore the lost *amount* of pairwise information, since the squared whitened distances add. It may still give a good test for a selected alternative.

## Exact collisions, even with the acoustic ratios

There is a stronger obstruction under the unrestricted falling family. Take any linear map of the magnitude rows with rank $k$. Suppose more than $k$ distinct redshifts are outside the seven acoustic redshifts. Then for every prescribed positive separation in noise units there are **two smooth, positive, decreasing or flat residual histories** with the same matter, present rate, acoustic ratios and compressed means, but at least this separation in the full relative experiment. This includes the constant in $k$ if the compression keeps it. If all candle positions avoid the acoustic list, require at least two dimensions left over, to ensure a nonconstant kernel vector.

Merge the two lists, writing $x_1<\dots<x_s$ and $x_0=1$. Choose a nonconstant vector $v$ supported only at candle positions outside the acoustic list, with the repeated-row vector in the kernel of the compression. Scale it so $|v_i|\le1$. For $T>0$ prescribe

```math
 I_i^{(1)}=\exp(-T b_i),\qquad
 I_i^{(2)}=\exp[-T(b_i-v_i)],\qquad b_i=3(s+1-i).
```

Both start from zero at the origin. For either history each successive increment equals its terminal value times a factor tending to one as $T$ increases. All increments tend to zero. Take the positive constant level on each interval that gives the requested increment. It exists for large enough $T$. For width $\ell_i=x_i-x_{i-1}$ the level equals $(\ell_i/\Delta I_i)^2-A_m(\xi_i)$ at some point of that interval. The smaller of the two levels in cell $i$ therefore exceeds the larger of the two in cell $i+1$ for all sufficiently large $T$. The exponent gap is at least one and there are finitely many cells.

At each join choose one common density strictly between these separated groups. Start above both initial levels and end strictly between zero and the smaller final level. Within each interval slide a smooth monotone transition, flat near both ends, between these common values. Placing it very early or very late brackets the desired integral strictly. Continuity gives the exact increment independently in every cell. Extend flat to the end of the physical interval.

The heights at all nodes agree. The cumulative integrals at all acoustic nodes agree. In the candle rows the difference is $(5T/\log 10)Ev$, where $E$ now selects the candle positions of the merged list. Its compressed value is exactly zero. Its full offset-free norm grows linearly in $T$, since $v$ is nonconstant on the candle positions. This is an existence proof. It allows extreme densities, free present expansion and rapid changes. Both examples are **inside the same null**. It gives no ceiling on power for the selected turn.

## Saving a single step

Write $P$ for the orthogonal projection onto the whitened spline space including the constant. Take $y=RLd$ here to mean a centered difference vector and $`s=RL1_{\{z\le.10\}}`$ for the centered step. For any shift difference $a$, the squared pair loss from compression is exactly $`\|(1-P)(y+a s)\|^2`$. If the part of the step outside the spline is nonzero, add its single unit direction to the compression. Call the enlarged projection $P_+$. The remaining loss is then exactly $`\|(1-P_+)y\|^2`$ **for every** $a$. This constant passes unchanged through minimization over any common set of permitted shifts, including an unrestricted step. One additional scalar protects the whole step direction, without requiring every shape to be a spline. For a random added step the same discarded part also remains independent. These statements use the fixed original whitening before adding that mode.

## Check a pair yourself

[Download the calculator](compression.html) and open the file locally. For a fixed rival, call the squared distance at zero extra step $D$, the squared norm of the centered step template $A$ and the unconstrained minimizing shift difference $b$. With an allowed radius $e$ per history, clip $b$ to $[-2e,2e]$ to obtain $a$. The squared distance is $D+A a(a-2b)$. The calculator uses these [aggregate constants](proposals/unbinned/calculator.json) from the two full-data examples, keeping each history fixed across the three views. The [complete test](THREE.md) has to handle every rival simultaneously.
