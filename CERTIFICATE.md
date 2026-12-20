# How a fitted rule earns a probability bound

[Survey comparison](POPULATIONS.md) · [Fixed scores](checks/shifts/scores.json) · [Summary inputs](checks/shifts/forecasts.json) · [Scalar replay](checks/shifts/certificate.py)

This note explains a finite-sample guarantee for the isotropic survey. It does not require the search for good scores to succeed at finding an optimum. We pay separately for numerical uncertainty and future false alarms.

## Find a rule on artificial training records

Use a coarser grid of 21 log-size nodes in four eccentricity intervals and eight positive inner amplitudes. Form joint cells of the recorded variables, giving missed observations their own cells. Take 4,194,304 proposals on seed 908367. The one-position comparison was added after seeing training performance and used the same marks. No evidence credit for overlap. Freeze the lookup functions before a different validation draw.

A way to search is to fit the two mixtures against each other. For empirical cell weights p and q, maximize over mixtures the sum over cells of the following minimum, with a = 0.105 and b = 0.054.

```math
\min_{-2.25\le s\le4.50}
\left\{p\,\frac{e^{as}-1}{a}+q\,\frac{e^{-bs}-1}{b}\right\}.
```

The minimizing s is the log ratio of q to p divided by a + b, clipped to the stated interval. We added a shared floor of 10⁻⁹ per cell in training. Use each current score to propose adverse mixtures on both sides by linear optimization with an approximate incidence cost and move toward them by line search. We used up to 320 steps and rounded the resulting scores to four decimals. The score tables alone define the decisions. The tables are fixed inputs to the reproduction. Training approximations and training rates play no role in the guarantees.

## Bound the population that is worst for a given function

Draw true projected radius uniformly in log on 7,998.62–12,001.38 AU. At fixed orbital shape, phase and orientation it is proportional to the semimajor axis. Check the actual axis limits and use its true value to select an interpolation node. The change in log width cancels in a conditional expectation. Generate each hidden type, its displacement on the original date, all new readings, and apply the measured geometric window separately. Integrate completion with weights 0.8 and 0.2. All types may share underlying random numbers. A single proposal still contributes **one** independent row.

For a bounded function f of the fixed score, let r be its largest conditional mean over all admissible mixtures. Before any validation draws there exists a fixed population P attaining r, by compactness and a positive geometric denominator. Let G indicate admission, I indicate a hidden companion, and let hats denote validation averages including the chosen type weights. With N independent rows and a risk δ for each of two inequalities, put

```math
\epsilon=\sqrt{-\log(\delta)/(2N)}.
```

The width of the range of f is R. Hoeffding's inequality applied **only at this population** gives simultaneously, except for probability at most 2δ,

```math
\widehat E_P G(f-r)\ge -R\epsilon,\qquad
\widehat E_P G(I-0.20)\le\epsilon .
```

The true means are zero and nonpositive respectively, and the range widths are at most R and one. Averaging over choices within one draw preserves the bounds.

For any nonnegative cost m, add the two inequalities with the second subtracted after multiplying by m. The empirical maximum at each node is at least the contribution from P. With i indexing nodes and j types, this implies

```math
0\le \sum_i \max_j \widehat E\left[
 1_i G_j(f_j-r-m(I_j-0.20))\right]+(R+m)\epsilon .
```

The free m can now be chosen using the validation table. To calculate an upper bound, replace r by a fixed center c in the sum and call the whole right side D. Take the sum of the smallest empirical geometric masses at the nodes if D is positive, or of the largest if D is negative. Call this denominator A. Then r ≤ c + D/A. This follows by evaluating the expression at the unknown maximizer P before maximizing each node. Both denominators are positive. Use the lesser of this result and the pointwise maximum. Lower bounds use the negative of the function. Add numerical margins.

This argument controls the **maximum** over mixtures. It does not certify the true risk of an empirical winner by its own empirical performance. A new score chosen using validation would require its own protection.

## Control the tail of the sum

For the false alarm use X = S, the fixed score. To bound a miss use X = −S. Add a single independent centered Gaussian draw to the sum of n scores, with standard deviation τ equal to 0.90 times the score range. A positive decision requires the randomized sum to reach the stated cut. The dither is part of the rule. It is separate from instrument noise.

For each of 14 positive tilts λ, use the previous bound on the five signed functions

```math
e^{\lambda X},\quad -e^{\lambda X},\quad
X e^{\lambda X},\quad -X e^{\lambda X},\quad -X^2e^{\lambda X}.
```

They give an upper bound M for the exponential moment and a lower bound v for the variance under weighting proportional to exp(λX). Bound the second moment from below and subtract an upper bound on the squared mean, clipping v at zero.

Let W be the width of the score and ψ the tilted characteristic function. For two independent tilted scores the squared modulus is the expected cosine of their difference times frequency. For frequencies up to π/W, monotonicity of sin(x)/x on [0, π/2] gives

```math
|\psi(t)|^2\le 1-vt^2 g(t)\le \exp[-vt^2g(t)],\qquad
g(t)=\left(\frac{\sin(tW/2)}{tW/2}\right)^2.
```

Beyond π/W take g = 0. Invert the tilted density of the sum with the independent normal added. Its Gaussian factor makes the integral absolutely convergent. Integrating the exponential weight from threshold x to infinity introduces the denominator in

```math
\Pr(\mathrm{sum}\ge x)\le
e^{n\log M+\lambda^2\tau^2/2-\lambda x}
\frac{1}{\pi}\int_0^\infty
\frac{e^{-\tau^2t^2/2-nvt^2g(t)/2}}
 {\sqrt{\lambda^2+t^2}}\,dt .
```

The integrand is decreasing up to T = π/W. Use 4,096 left rectangles, then add exp(−τ²T²/2)/(πτ²T²) for the remaining integral including the factor 1/π. The elementary exponential Markov bound also permits replacing the whole integral factor by one. For misses reverse the sign of the threshold along with the score. The same calibration covers any number of systems, so a sufficient price can be found by searching thresholds and rechecking the displayed count. No minimum is claimed.

## Accounting

We used N = 16,777,216 fresh marks on seed 11778311. The 20 assigned comparisons, both directions, 14 tilts, five functions and two inequalities at 0.0000005 each cost **0.0028** in combined numerical error probability. The nine released rules are covered by this larger accounting. The transfer experiment charged up to 0.001 for probability endpoints and another 0.001 for separate geometry and incidence checks. Together these give at least **99.52%** numerical confidence under the stipulated independent simulation model. Transferring the two specific earlier population caps to all 80-year periods uses an extra 0.0005 already allocated in the [previous study](checks/companions/README.md). Including it gives at least 99.47% confidence for this larger collection. Other studies have separate budgets. The same simulated stars enter multiple comparisons. They do not supply new independent groups.

Checked numerical margins of 2 × 10⁻⁸ on conditional means, variance, integral and tail calculations cover small arithmetic differences. This is a mathematical argument implemented with checked floating-point calculations. It does not certify all machine arithmetic. The full reproduction generates the synthetic observations and repeats the maximization checks. The short reproduction starts with the stored adjusted sums. Neither establishes that a real survey meets the model.
