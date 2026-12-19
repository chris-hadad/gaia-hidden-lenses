# Checking the shared-variance price

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

**The first numerical approach failed its own check.**
A simultaneous primal and dual search produced two witnesses
for the unchanged question. Only their inequalities matter.
[Trace argument and error allowances](COMPONENTS.md#how-much-shared-variance-is-forced)
· [Proposals](checks/scatter/paired_solver.py) · [Checks](checks/scatter/trace_bound.py)
· [Record](checks/README.md#checking-scatter).

## What changed

We seek the largest $`\mathrm{tr}(RD)`$ for a block-diagonal
positive semidefinite covariance $`D`$ by candidate, subject to
$`G=C-D\succeq0`$. The two log determinants in the first method
keep both matrices positive. At a stationary point their
gradients give a natural dual proposal proportional to
$`G^{-1}`$. This approach worked on the fabricated controls,
including a case with a known optimum, and on the full-size
invented example.

On the survey covariance the Newton corrections failed to
settle. The first two barrier values took 15 and 23 updates
or checks. Each of the next seven reached the 35-step limit.
The estimated squared decrement still exceeded four at the
end. The candidate failed the joint dual cost and accuracy
check. A longer sequence with a factor .6 between levels
also stalled and failed that check. Giving each large step
a margin on both positive matrices stopped with the decrement
above .88 at the sixth level. We accepted no endpoint from
those attempts. They concern the search, without a change to
the protected projection or statistical question.

A small change to a matrix near a singular face can change
its inverse dramatically. Following the primal path alone
and taking the dual from that inverse was unnecessary.
Instead **carry the dual matrix throughout**. Keep a positive
$`Y`$ with $`A=\Pi Y-\Pi R`$ positive, where $`\Pi`$ discards all
cross-key entries. Then $`\mathrm{tr}(CY)`$ bounds the local
objective from above. Work in correlation units, changing
the objective by the inverse change of variables. Scaling
back restores the same problem.

## Two coupled steps

The primal and dual pairs are $`(D,A)`$ and $`(G,Y)`$. Their
total inner product equals the difference between dual
and primal values. Seek to make both matrix products
approximately $`\mu I`$. For either pair $`(X,Z)`$, multiply
the linearized product equation on the left by $`X^{-1}`$
and symmetrize. With $`\mathrm{sym}(M)=(M+M^t)/2`$ this gives

```math
\Delta Z=\mu X^{-1}-Z + K_X
    -\mathrm{sym}(X^{-1}\Delta X Z).
```

Here $`K_X`$ is zero in the first proposal. The second proposal
uses $`-\mathrm{sym}(X^{-1}\Delta X_0\Delta Z_0)`$ from the
first. Take $`\Delta D=H`$, $`\Delta G=-H`$ and
$`\Delta A=\Pi\Delta Y`$. Solve on the 3,059 independent
block entries for $`H`$ using the positive curvature map

```math
H\longmapsto
 \Pi\,\mathrm{sym}(D^{-1} H A+G^{-1} H Y).
```

The right side is $`\Pi[R+\mu(D^{-1}-G^{-1})+K_D-K_G]`$.
The two copies of each free off-diagonal entry are
counted. The curvature is positive on nonzero symmetric
directions by the trace of a squared matrix norm. Check
the matrix representation against direct multiplication
in the small examples.

Start with the local multiple .2 of identity or halve
until feasible, and $`Y=\Pi R+I`$. First try $`\mu=0`$ and
price the feasible step lengths separately for primal
and dual by Cholesky checks and bisection. From the predicted
gap ratio use its cube clipped to [.005,.5] as the fraction
of the current mean complementarity in the second proposal.
Use 98% of each selected step. A safeguard can fall back to
the first proposal. Stop at gap below .002 or after 70
steps, and always run the [original checks](COMPONENTS.md#arithmetic-safeguards).
This follows the predictor-corrector approach to interior
point optimization. See [the SDPT3 authors](https://www.math.cmu.edu/~reha/sdpt3.html)
and [Yang on symmetrization](https://hankyang.seas.harvard.edu/Semidefinite/sdp)
for background. We wrote the block calculation here.
Scaling, centering, a small diagonal
addition to the equilibrated system and stopping tolerance
affect which witnesses are tried. They grant no accuracy
to either witness.

## Witnesses in the original units

The successful search took 25 steps. It proposed a local
trace contribution of 2657.22654 before the final certification
allowances. Use $`D/1.00001`$ from the verification. The
corresponding dual cost computed two ways was 2657.22749
before block repairs and numerical charges. The exact
small-block tests cover 2,742 groups. The 175 off-diagonal
entries are free within keys, with no other local entries.
The proposed covariance feasibility factor was below
1.00000026. The separate precision-space error was below
.000000078. The relative operator charge on the residual
projection was below .000000361, costing less than .00104
variance units in each direction.

The smallest possible $`\mathrm{tr}(RG)`$ is therefore
between **157.76 and 157.81** out of 2,815. More closely,
the two numerical endpoints rounded outward are
157.7644 and 157.8012. Convex combinations with the
zero-local split allow every larger value through 2,815
once the actual minimum is reached. A purely statistical
error correlated across keys belongs to $`G`$ under this
definition. A common term can also contain uncertainty
confined to one key. None of this certifies a specific
random effect or instrument.
