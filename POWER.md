# Same speeds, different directions

[Overview](README.md) · [Window test](WINDOW.md) · [Arithmetic](checks/power.py)

This example uses circularly distributed additive motion. It is separate from [arbitrary bad records among 500 pairs](FIVE-HUNDRED.md). Here we allow a different distribution of extra motion for each model at each projected separation. All systems can be affected.

## A rotation that preserves every speed

Keep circular outer orbits of radius 8,000 AU, uniform phase and orientation, and the [window's fixed velocity unit](WINDOW.md). At fixed projected position let X and X′ be two independent draws of the unperturbed Newtonian velocity vector in the sky. Let Q rotate through an independent uniform angle. Let E be an independent uniform measurement error in a disk of radius 0.04. Use d = 1.15.

```math
 Y_0=X+d QX'+E,\qquad Y_1=d X'+Q^{-1}X+Q^{-1}E .
```

In the first model the true outer motion is X. In the second it is d X′. In each model the extra motion is independent of the true one at fixed position and has no preferred direction. In particular rotating E back leaves it independent of the other variables. The two formulas couple the possible observations only to demonstrate equality.

**The second vector is exactly the first one rotated back.** They have the same length on every draw. The position laws agree as well. No test using those positions and speeds can distinguish the two populations. The circular error distribution here is an abstract construction. We have not shown that stationary inner binaries produce it.

All speeds are below the reporting limit since the maximum speed in local circular units is at most 1 + d + √2 × 0.04. None are lost. The [window identity](WINDOW.md#projection-and-orbital-time) gives mean score zero under ordinary gravity and a positive mean under dilation. With p = √3/2 the chance of entering the window, the second mean is

```math
 (d^2-1)/(16p)=0.0232744327\ldots .
```

The difference in the squares of two components sees what the length misses. This would cease to be an equal-speed comparison if we independently knew the radial distribution of the added motion. [When speed can work](SPEED.md).

## Finite sample power

Use the product in [the fixed test](WINDOW.md#a-fixed-test). For this alternative, **5,400 or fewer independent eligible systems cannot give that test 80% power. At 6,000 it clears 80%.** This brackets the first crossing for this rule, without assuming monotonicity of its exact power. The calculation does not optimize over all possible tests.

| Systems | Lower power bound | Upper power bound |
|---:|---:|---:|
| 5,400 | 76.12% | 79.58% |
| 6,000 | 80.44% | 83.72% |
| 8,192 | 90.28% | 93.05% |

Here is how to check it. Let z be uniform on [0,p] and φ uniform on a circle. The clean vector in the faster world is d times (z cos φ, sin φ) divided by √2. Its perturbation is a uniform rotation of an independent Newtonian vector drawn with that same z, plus E. The only shared variable in that conditional calculation is z. The projected separation is twice √(1−z²).

For any i and j the average of cos φ to power 2i times sin φ to power 2j is

```math
 \frac{(2i)!(2j)!}{4^{i+j}i!j!(i+j)!}.
```

Odd powers of either component vanish by reflection. For the rotated copy, multiply that angle moment by the moment of the squared length to power i + j using a **separate** phase. For E the corresponding radial moment is 0.04 to power 2(i+j) divided by i+j+1. Expand the moments of the sum by independence and then the difference of squares. [The evaluator](checks/bounds.py) uses rational polynomials in z². Over 16,384 equal cells in z it bounds the weights and all terms by integer intervals with outward rounding. It uses the exact mean above after checking that it lies within the computed interval.

Put u = 0.14 times the score less its tiny cushion. From W ≤ 0.51, |H| ≤ 0.50 and the maximum speed in fixed units, |u| ≤ 0.42. Write L = log(1+u). To enclose the first four raw moments of L, expand its powers through degree five. For power j, the coefficients in absolute value come from the series for the jth power of −log(1−u). At 0.42 sum the remaining positive coefficients with their powers of 0.42. Divide by 0.42 to the sixth power and multiply by the upper bound on the sixth moment of u. This bounds the contribution of **the whole remainder**. The logarithm itself is bounded by 72 terms of the positive series and a geometric remainder.

Write m and s² for mean and variance of L. They lie between 0.0014769 and 0.0014825, and between 0.003597 and 0.003616 respectively. Cauchy–Schwarz bounds the standardized third absolute central moment β by the square root of the fourth central moment divided by the variance. The computed upper bound is below 3.077.

For n independent identically distributed slots, [Shevtsova's Theorem 2](https://arxiv.org/pdf/1111.6554#page=3) bounds the difference between power and the stated normal probability.

```math
 \left|\Pr\left(\sum_i L_i\ge\log 100\right)-
 \Phi\left(\frac{nm-\log100}{s\sqrt n}\right)\right|
 \le \frac{0.33554(\beta+0.415)}{\sqrt n}.
```

The code bounds the normal integral using the adjacent Taylor sums for the exponential of a negative argument of orders 65 and 66. From 1,001 through 5,400 use the increasing normal argument at the right end of each block, with the error at its left end. The four upper bounds through 4,000, 5,000, 5,300 and 5,400 are below 0.674, 0.765, 0.789 and 0.796. For the first 1,000 use the mean product divided by 100, below 0.30. The lower bound from 6,000 onward increases.

The probability bounds use model assumptions, not repeated observations. The first calculation used four moments and gave a conservative sufficient count of 10,980. The six-moment refinement above followed it. An independent integration of the velocity moments and an artificial repeated-sampling check agreed with the bounds.
