# How to check the five and the eight

[Paper](five-nights.pdf) · [Commands](README.md) · [Earlier explanation](../README.md)

The [paper source](main.tex) is the statement. The numbers below are for
the three possible paths, grouped into **two answers**.
Power is required separately against A and B. The light can equal the
specified level or be larger by an arbitrary factor on each night.
The rule sees only a single image on each chosen night. Repeated readings
with fresh independent noise are a relaxation used only to rule out four.

## Map from claims to checks

| Claim | Inputs and check | Margin or falsification test |
|---|---|---|
| Three ellipses, common answer and 43 nights | Appendix A, [decimal states and days](../checks/three_orbits.py), [integer enclosures](../checks/orbit_enclosure.py) and [inputs](inputs.py) | Two rival positions within a millionth of an arcsecond. Reference more than 20.99 away. Check the entire menu and the center and end comparisons |
| Seven fixed fail | Lemma 2 and [shorter](inputs.py) | The two endpoint sums for the chord lie strictly inside 12.33 to 22.33. Tangencies have positive intercept. Sort upper weight endpoints. Total with size below .790243. [Tests](test_paper.py) reject a collapsed chord |
| Eight fixed succeed | Section 2, [eight dates](inputs.py) and the same pixel products | Cuts 2.53 and 2.67 leave false-alarm probability below .00950 with each power above .8229. These differ slightly from the [earlier allocation](../FIXED.md) to leave room for error |
| Five succeed uniformly | [Trace the controller](policy.py), Lemmas 3 and 4, [all 54 signs](inputs.py), [conditional integration](cells.py) and [success recursion](floor.py) | Require success above .99011, .80313 and .80140. Reject an incorrect root bracket, small mass or an error in the cap. Check the shared offset coupling including ties |
| Four adaptive fail | Lemma 5, [terminal cost and minimum](certificate.py), [integer correlation](../checks/finite_scores.py) | Normalized cost above .03562, even with fresh repeats. Cross-check terminal floors, all 43 transitions and origin cost |
| Six after one choice | Last paragraph of Section 4, [projection checks](inputs.py) | Correlations positive. Both products exceed .8034. False-alarm bound below .00989 |
| Old rule and failure cases | Section 6, [older rule](../ADAPTIVE.md), [altered images](inputs.py) and [integration](certificate.py) | Decrease flux by a factor of 10 to the power −.004, advance actual nodes by 15 seconds, or replace the first A night as specified. Each breaks both size and at least one power requirement |
| Small families with the same minima | Lemma 6, [quantile bracketing](certificate.py), [family, constants and signs](inputs.py) | Change both the size allowed in a converse and the power after transfer. The top-eight Euclidean limits are .006 for fixed light and .004 on floor vectors for the broader class. Return discs must still contain their states |
| Other algorithms | [Force equation and forward audit](crosscheck.py), [failure audit](cross_floor.py) | Compare 127 ordinary kernels and 27 mixed kernels. Repeat all 12 operating probabilities, the four-read bound and three robust success bounds. These floating checks do not set the proof intervals |

## The numerical argument

The outward input calculation starts from the decimal numerals in
Appendix A. The arithmetic checks trigonometric and normal-function
remainders, both implicit roots, pixel choices, integrated flux and
Gram products. Floating-point root guesses and guesses of which cells
to keep need no precision assumption. The first must pass residual or
bracket checks. The second can only lose probability, and loss is
measured. The constants in the CDF table are checked by integer or
rational arithmetic. In the fifth-power flux root, a centered signal at
the reference magnitude has the specified length. The dimming control
uses a separate 250th root.

The proof uses **lower sums for positive quadrature**, with an
independent error allowance for replacing an integral by quadrature.
A lower sum for the quadrature need not be a lower sum for the true
law. After correcting both quadratures, one unit in a hundred million
per step covers possible overstatement of success in the brighter
case. The 27 mixtures use all 20 nodes. None loses five million
trillionths of probability. Success beyond the square is treated exactly
as specified in Lemma 4. No clipped score is fed back to the controller.

For the original controller, the maximum missing mass permitted for
one kernel is 300,000 trillionths. Use the complementary payoff on the
entire plane including discarded transitions for the upper bound.
With the quadrature error and one floor of the continuation value,
40 hundred-millionths cover a step. The same allowance more than
suffices on the lower side for the four-read cost. The terminal cost
in that calculation is rounded down before use. In all cases the
coefficient packing in the original integer correlation is reused.
The original floating-point probability integrator is **not** used by
the new certificates.

## What should reproduce?

The new integer calculations gave the following values before the
per-step allowances. Divide by 100,000,000. The first four rows give
probabilities of reporting the second disc. The last gives three
lower calculations for **correct decisions**, including a correct
reference report in the first column.

| Experiment | 0 | A | B |
|---|---:|---:|---:|
| Earlier rule at fixed brightness | 979878 | 80171811 | 80205406 |
| Earlier rule with less light | 1025014 | 79720526 | 79728041 |
| Earlier rule with earlier receptions | 1015099 | 79841938 | 80876909 |
| Earlier rule missing its first night | 1042966 | 76312302 | 80040987 |
| Shared rounding, uniform success | 99011695 | 80313875 | 80141219 |

Normalize the four-night cost by the same scale. It gave 3562708.
The separate calculations obtain about .03562723, and .99011832,
.80313993 and .80141321 for the three shared-rounding success bounds.
The calculations share the input states and the stated experiment.
The audit integrates Cartesian accelerations and solves for emission
by bracketing. Its bivariate CDF integrates the normal density over
correlation from zero, using a sine substitution. It moves mass
forward for the original policy and bounds failure using reversed
coordinates and independent convolution code for the brightness
policy. Agreement checks the implementation under the model.

[Tests](test_paper.py) use exact rational scores for both algorithms,
including the five decisions in Section 3. They include extreme light,
an uncalibrated number, both equality thresholds, an
incorrect interval, nearly singular covariance, lost probability and
asymmetric boundary padding. See the [earlier tests](../checks/test_replay.py)
for direct integer sums and changes to dates, plot values and clock
projections. These programs check this construction. They do not
control the probability of selecting a real object from a sky search.
