# Five nights, chosen one at a time

[Study guide](README.md) · [Experiment](EXPERIMENT.md)
· [Computation](checks/adaptive_bound.py) · [Numerical checks](ERRORS.md)

This page gives the original rule with known brightness.
The [draft paper](paper/five-nights.pdf) gives another
five-night rule for a known minimum brightness and arbitrary
nightly increases. [New calculations](paper/README.md).

A and B lead to the same choice of location next year. They
are easiest to distinguish from the reference at different times.
The rule keeps both explanations in play and spends the next
night on whichever currently has the stronger evidence.

## The five-night rule

Start both scores at zero. Keep two ordered lists of unused dates.

| If this score leads | Take the next unused date in this row |
|---|---|
| A, including ties | −56, −54, −52, −48, −46 |
| B | 2, 4, −2, 6 |

The first choice is always −56. Reading a night supplies **both**
[log likelihood increments](EXPERIMENT.md#from-images-to-two-scores).
Round each increment to the nearest tenth, then add each to its
own score. Use half up on ties. Keep scores as integer numbers of
tenths. Stop and choose the reference if either rounded increment
exceeds 18 in absolute value or either accumulated score exceeds
22 in absolute value.

After five nights choose the alternative if the A score is at
least 3.1 **or** the B score is at least 2.6. Otherwise choose
the reference. A sequence such as −56, 2, 4, −54, −2 is
allowed. This is a choice of images in an archive. It would
be impossible to take them in that order on a telescope.

## The cost of following the scores

For a particular true orbit, we know the two-dimensional normal
distribution of each night's increments. Compute the probability
of every pair of rounded increments. Start at the final decision,
with value one for choosing the alternative and zero otherwise.
For each earlier score pair, the sign of the score difference
specifies the next date, given how many choices have come from
each row. Average the next value over that night's distribution.
Move back one night at a time. Out-of-bounds transitions have
value zero. Read the starting value at two zero scores.

| True orbit | Probability of reporting the alternative, rounded outward |
|---|---:|
| Reference | .0097738 to .0098239 |
| A | .8016937 to .8017438 |
| B | .8020296 to .8020797 |

This is a sum over choices and measurements. There is no
Monte Carlo uncertainty. The intervals include integration
and arithmetic allowances. A rule using the same nights but
chosen on a different score history would need its own calculation.

## Why four cannot work

Give the investigator an advantage. Allow any one of all 43 dates
at each step, even a repeat with fresh independent measurement
noise. Let $P_0,P_A,P_B$ be the three laws of the resulting
transcript, including the chosen dates. Write $L_A,L_B$ for the
two likelihood ratios to $P_0$. Each ratio is the product of its
nightly factors. The policy that chooses the next observation
from the past is the same under all hypotheses, so its probabilities
cancel in the ratios. Internal randomness can be included in
the transcript.

Take $\pi=.525$ and $\lambda=8.6$. For any test, with size
$\alpha$ and powers $\beta_A,\beta_B$, its weighted miss probability
plus the price of a false alarm satisfies

```math
 1-\pi\beta_A-(1-\pi)\beta_B+\lambda\alpha
 \ \ge\ \mathbb E_0\min(\lambda,\pi L_A+(1-\pi)L_B).
```

At each complete record, the minimum chooses the cheaper
of its two possible decisions. We need a **lower** bound on
this cost even for the best adaptive policy.

1. Round each nightly log likelihood ratio **down** to a tenth.
   Exponentiating the sums can only reduce the terminal cost.
   Also set the cost to zero upon leaving the same grid as above.
   This is a relaxation for a proof, separate from the five-night rule.
2. Divide the resulting cost by $\lambda$. Evaluate its minimum
   under 0 by averaging backward over the rounded increments for
   each of the 43 date choices and taking the smallest average at
   every step.
3. This bounds even rules that use the complete unrounded past.
   Under 0, conditional on that past and the choice, the next
   increments have the chosen night's law. The relaxed payoff
   depends on the past only through the two rounded sums and
   whether the grid has been left. No extra knowledge of the
   earlier pixels can beat the smallest conditional continuation
   cost. The same reasoning covers randomized choices.

After four decisions the normalized cost at the origin is at
least .03560719, including the [error allowance](ERRORS.md).
Consequently at size .01,

```math
 \min(\beta_A,\beta_B)
 \le 1+8.6(.01-.03560719)
 \lt .780 .
```

This rules out all four-night procedures under the stated laws.
A shorter one could ignore the remaining measurements. The
five-night witness therefore meets the minimum without any
assertion that its individual choices are optimal.

[Seven fixed nights still miss](FIXED.md) · [A simpler six-night rule](BRIGHTNESS.md)
