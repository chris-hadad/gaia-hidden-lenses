# Which measurement could settle this example?

[Distance guide](README.md) (`cosmology`) · [Switch to Gaia](https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md)

The target is the fixed turning history in [the construction](MATCH.md). We allow both full monotone families. In each test the noise is Gaussian with the same known covariance for all histories. We require a false-positive probability of at most 5% under every history that stays on one side. Power is the probability of rejecting those histories when the target generates the measurements. We ask for 80%. These are hypothetical tests. The full survey response, attainable precision and independence of external calibrations would have to be demonstrated before using them for observations.

[Separate measurements](proposals/single.json) · [Paired measurements](proposals/paired.json) · [Proof of power](POWER.md) · [Run the checks](checks/README.md)

## One measurement

A single extra perfect value of $`M`$, $`H`$ or $`V`$ anywhere
from zero to 2.33 cannot produce .80 power, even choosing
the redshift optimally in advance. [Proof for the whole
interval](ONE-MORE.md). An independent *matter* measurement
fails for a different reason. Fixing $`m=.300`$ exactly
makes the increasing family easy to reject in this
example. A decreasing history at that same $`m`$ still
comes within .128673 on all 13 rows.
Even on 13, power against the union is at most **.064737**.
This witness survives any independent noise on the matter
reading. It can also set $`b=.02244`$ in the shared-ruler
experiment. Strong evidence against the increasing family
can coexist with almost no ability to identify crossing.

### The separate signs

The table gives achievable bounds and ceilings for the
increasing side alone. All include the BGS volume row
and the v2.6 covariance. The first three rows use
[fixed-ruler support](POWER.md#including-the-volume-distance).
The rest use a [cover of the matter band](POWER.md#varying-matter).
For an independent $`m`$ reading use its stated SD in
reference units. The two physical-density rows use the
same covariance. Only the last one varies the ruler.
Every entry is a planning quantity.

| Calibration | Power at least | Power at most | A decreasing rival caps joint power at |
|---|---:|---:|---:|
| .28 floor | .101306 | .101307 | .05 |
| .288 floor | .266432 | .266433 | .05 |
| .30 fixed | .926289 | .926290 | .064737 |
| $`m`$ SD .005 | .729519 | .735651 | .064622 |
| $`m`$ SD .00225 | .883778 | .885725 | .064714 |
| $`m`$ SD .001 | .917906 | .918507 | .064733 |
| Two densities, fixed ruler | .883564 | .885514 | .064714 |
| Two densities, shared ruler | .910321 | .911163 | .064728 |

The five noisy calibration rows cover both bands.
The test works on the wider one and the displayed
adversaries also lie in the narrower one. Just the
existence of exact copies places necessary upper limits
on matter SD even if all BAO errors vanish under a fixed
ruler. They are .002548 on twelve and .003567 on thirteen
for .80 power. Divide the gap from .30 to the lower
copy edge by 2.48647486. This is only a necessary condition
as the current-noise witnesses demonstrate.

As a check, the constant-density restriction gives a
feasible 13-row distance .840293 at $`m\simeq.285161`$
in the wider band. Its best feasible value in these
runs was 1.021215 at the .288 floor and 3.093555 at
fixed .30. These last two also attain the unrestricted
increasing bounds to the reported precision. Treating
constants alone as the null misses the decreasing copies.

### If only the distance errors improve

Use an independent physical measurement of $`p=h(1)=70/H_0`$.
Do not silently assume Gaussian errors on $`H_0`$ instead.
At the target $`p=1`$, SD .005 corresponds locally to
.35 km/s/Mpc. With that extra channel alone, a decreasing
score on the first seven BAO rows has power at least
.94023, while even exact $`p`$ barely changes the **increasing**
ceiling. The first open cell can start in an arbitrarily
thin layer next to the fixed origin. In the stored exact
witnesses the origin is always $`q(1)=1-m-r`$, including
through smoothing.

Divide all 13 ratio errors by $`f`$, retaining correlations.
The table brackets the factor needed for .80 power against
the union. The necessary side uses the increasing rival
that matches $`p`$ exactly. On the sufficient side use its
separate rising score and the decreasing score and require
both to reject. The miss probabilities add conservatively.

| Matter floor | $`f`$ necessary | $`f`$ sufficient | Power floor at sufficient $`f`$, .005 anchor | If also improving the anchor by $`f`$ |
|---|---:|---:|---:|---:|
| .28 | 6.70731 | 6.71 | .80016 | .80024 |
| .288 | 2.43482 | 2.44 | .80018 | .80144 |

**Other single-distance choices.** Compare radial height
and the transverse integral divided by redshift at three
fixed redshifts. At .5% fractional standard deviation, these
are *upper* distances from individual feasible decreasing
histories with all 13 rows, and a separate sufficient score
where available. The last column is the largest allowed SD
from just the explicit .309 exact copy if improving the
13 rows without limit. It can be overoptimistic. All SDs
in this column are relative to the target.

| Independent channel | Decreasing distance at most | Guaranteed decreasing power | Necessary SD at most |
|---|---:|---:|---:|
| $`p`$ today | 3.23774 | .94023 | 1.158% |
| Radial .05 | .38391 | — | .607% |
| Transverse .05 | 2.38020 | .75857 | .870% |
| Radial .10 | .08235 | — | .216% |
| Transverse .10 | 1.71253 | .51082 | .639% |
| Radial .20 | .08538 | — | .202% |
| Transverse .20 | .79908 | .19171 | .318% |

[Proposed densities](proposals/single.json) cover both directions for these comparisons.
A dash leaves only a ceiling for that comparison. The
test using a cumulative average leverages the entire
early integral. An isolated radial point can be accompanied
by a rapid change in the next interval. These comparisons
favor the present-rate measurement against decreasing rivals.
They establish no universal ordering at different costs.
In particular, a different transverse measurement can
help more on the increasing side. The whole-interval
bound rules out the .80 **joint** objective for every
single choice at the present BAO noise.

## Two measurements

Add one independent absolute low-redshift distance and
a separate constraint on physical matter. Keep the BAO
covariance fixed. The two columns below differ in calibration
assumptions. The first uses $`m`$ SD .00225 and fixed $`r_d`$.
The second uses the [two-density covariance and varying ruler](#shared-ruler-sensitivity).
$`T_z=\int_1^{1+z}h(x)\,dx/z`$ is a calibrated average of
inverse expansion, in fixed units. Every row is a separate
test, with known marginal SD equal to the indicated fraction
of the fixed target. The decision rules are fixed before any realization.

| Absolute channel | Joint power guaranteed, fixed ruler | Joint power guaranteed, shared ruler |
|---|---:|---:|
| $`p`$ at .5% | .87485 | .90158 |
| $`p`$ at .8% | .81359 | .83767 |
| $`T_{.05}`$ at .5% | .81046 | .83405 |
| $`T_{.10}`$ at .2% | .78828 | .80887 |

At .5% on $`p`$, the corresponding [two-rival ceilings](POWER.md#an-upper-bound-using-both-signs)
are **.881862 and .908095**. These are bounds on the best
test under each law. Since a more precise Gaussian reading
can always be degraded to a less precise one, the noise
thresholds for .80 are bracketed as follows.

| Assumption | Sufficient SD on $`p`$ | Guaranteed power | SD already too large | Power ceiling there |
|---|---:|---:|---:|---:|
| Fixed ruler | .835% | .80119 | .950% | .799649 |
| Shared ruler | .890% | .80231 | 1.010% | .799548 |

The upper bounds use both signs at once. Both individual
rivals in the fixed-ruler failure case allow over .85 power
in their own simple tests. The same decision must have
size at most .05 under both. The two constraints together
rule out .80. [The likelihood argument](POWER.md) does
not replace either mean by an averaged history.

## Shared-ruler sensitivity

Use a separate synthetic two-coordinate Gaussian measurement
of $`(m,b)`$ with $`b=\omega_b`$, independent of the BAO noise.
For this illustration assign all nonrelativistic matter to
baryons and cold dark matter, $`\omega_{bc}=.49m`$, with
zero massive-neutrino matter density. Fix the radiation
term at .00009 in reference units. Center on $`(.30,.02244)`$ and allow
$`b\in[.020,.025]`$ with either full matter band. In
$`(\omega_{bc},b)`$ coordinates adopt the marginal covariance
$`10^{-9}\left(\begin{smallmatrix}1221.7&-42.219\\-42.219&9.8960\end{smallmatrix}\right)`$
from [Acoustic Priors, Eq. 19](https://arxiv.org/html/2611.33334v1), omitting the
angle. Transform on both sides by $`\mathrm{diag}(1/.49,1)`$.
Take as the **definition** of a sensitivity model

```math
r_d/147=(m/.30)^{-.23}(b/.02244)^{-.13}.
```

Fix the relativistic species convention and apply this
same factor in the denominator of every BAO ratio of a
given history. The independent inverse expansion rate uses
no drag ruler. Compare with a fixed 147 at the same
calibration precision. The target still has the original
distance predictions. These are [rescaled local powers from DESI 2024, Eq. 5](https://arxiv.org/html/2404.03002v3)
and a recentered covariance, with no claim that an arbitrary
late-time density has the early extension or perturbations
needed for that acoustic prior.

## How fragile is the positive result?

For every original BAO coordinate $`j`$ allow a different
unknown mean error at most $`\epsilon |y_{Tj}|`$ in absolute
value, uniformly over every null and separately at the
target. Error signs can differ between histories. Keep
the noise law unchanged. These are **assumed** bounds on
the measurement operator, not observed calibration budgets.
Move the thresholds to protect size. Other stress rows
vary one type of error at a time in the extra measurements.

| Assumed error cap | Fixed, $`p`$ | Shared, $`p`$ | Fixed, $`T_{.05}`$ | Shared, $`T_{.05}`$ |
|---|---:|---:|---:|---:|
| None | .8748 | .9015 | .8104 | .8340 |
| .01% per BAO mean | .8643 | .8923 | .7972 | .8219 |
| .03% per BAO mean | .8414 | .8719 | .7690 | .7959 |
| .05% per BAO mean | .8161 | .8490 | .7386 | .7676 |
| .10% per BAO mean | .7424 | .7801 | .6536 | .6869 |
| .0005 on $`m`$ | .8300 | .8803 | .7622 | .8078 |
| .10% on absolute channel | .8660 | .8928 | .7682 | .7894 |

The numbers are conservative power floors at .5% random
uncertainty on the absolute channel. Falling below .80
withdraws the guarantee. It does not establish failure of
all tests. A shift of .10% of the target ratio must not
be confused with .10% of the statistical error bar.

The finite-redshift version is attractive because no actual
distance ladder observes a point at $`z=0`$. Its margin is
smaller. Real candles, sirens or rulers have selection,
shared calibration and broad response. Any interpretation
as dark energy needs the entire [assumption set](MATCH.md),
including a physically justified early extension.
