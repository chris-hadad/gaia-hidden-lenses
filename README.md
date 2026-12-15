# When Gaia sees two stars as one

**A scan-angle check on two published microlensing candidates**

15 December 2026 • First research note • [Methods](METHODS.md) · [Reproduce](checks/README.md) · [Data and credits](REFERENCES.md)

**[Explore the measurements](explore.html)** · Download the HTML file and open it locally to rotate the scan axis and inspect every visit. It works offline.

GaiaDR4-ULENS-0834 and GaiaDR4-ULENS-0996 both appeared to brighten early in the mission. The catalogue team already warned that the astrometry was unreliable and that light from Gaia’s other telescope could be involved. [Catalogue §4.5](https://arxiv.org/html/2612.04044v1#S4.SS5) · [ESA validation](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu7var/sec_cu7var_ml/ssec_cu7var_ml_qa.html)

Each target also has a nearly equally bright neighbour in **the same patch of sky**. Gaia measures positions most accurately along its direction of scan. As that direction changes, two stars can be well apart in one measurement and almost superimposed in the next. If their light merges, the measured position should move toward the neighbour. The sign should reverse when the neighbour projects to the other side.

We used the catalogue positions, motions and brightnesses to predict that shift. We then looked long after the reported peaks, when the scan direction brought the two stars close together again.

## What repeated

**The predicted direction agreed in all 11 later close visits**, spanning nine scan groups. Offsets are measured along the scan in milliarcseconds (mas), relative to a stellar motion fit using well-separated visits. The simple prediction uses the flux-weighted position of the two stars, with no scale fitted to the close visits.

| Published event | Pair separation on the sky | Later close visits | Median absolute error of the pair prediction | Median error with zero shift |
|---|---:|---:|---:|---:|
| [#0834](data/visits.csv) | 612 mas | 5 in 4 groups | 0.83 mas | 28.94 mas |
| [#0996](data/visits.csv) | 397 mas | 6 in 5 groups | 0.55 mas | 27.47 mas |

![Eleven late scans. Predicted and measured positions agree in sign in each row. All 11 narrow-window charge ratios exceed 1.25. None of the wider Sky Mapper ratios does.](alignment.png)

The **image samples** help interpret the shifts. The central charge in the narrow astrometric windows rose by more than 25% in all 11 visits. None of the wider Sky Mapper sums rose that much, and two fell by more than 25%. The wider aperture can include both stars even when the narrow measurement separates them. The narrow sums and positions use overlapping detector samples. These ratios are uncalibrated, and profile shape alone does not distinguish a pair from a broader single image. [See every row](data/visits.csv).

**The original two-event light test failed.** The four available later close G-band measurements for #0834 all brightened, against zero of 67 separated visits. One other close visit for #0834 and all six for #0996 had no matching G measurement for the target. We recorded this failure, then checked the seven position predictions without requiring G. Images cannot fill in a missing calibrated light curve. [Order of the tests](PROVENANCE.md)

**The simple model overpredicts the light.** Full overlap predicts 1.832 times the separated brightness for #0834. All four measured ratios were lower, from 1.438 to 1.782 with a median of 1.657. The prediction of 1.895 for #0996 cannot be tested on the later close visits.

## What the check changes

The geometry explains the direction and approximate size of repeated shifts in these two examples. All 11 later close visits carry Gaia’s same-peak blend flag. None of their along-scan detector measurements was used in Gaia’s global astrometric solution. A check for disagreement between detectors missed all 11 because a whole visit can move coherently.

We also searched the [onboard detection records](data/near.csv) for nearby detections through the other telescope. One of 50 early close visits and none of the 11 later ones met our wider proximity rule. A missing detection cannot rule out stray light, a fainter source or an earlier loss. Both effects can coexist.

**The simple model has a limited range.** At intermediate separations some visits depart dramatically from a single-star trajectory, including one by 122 mas. The pair formula does not describe all of them. The two stars in a pair need not be gravitationally bound. This check cannot exclude an additional lensing event, establish a new lens, measure a lens mass or give a contamination rate for the catalogue.

## Challenge the result

Run the offline audit with Python 3.10 or newer.

```sh
python3 -BS checks/replay.py
```

The [full reproduction](checks/README.md) starts with ESA’s public files and recomputes the table. The most useful challenges would test whether a different treatment of the windows preserves the signed shifts, whether a realistic image model can predict the intermediate visits, and whether the rule transfers to stars chosen without a prior warning.

Chris Hadad directed the project. OpenAI Codex developed the analysis, software and text and performed internal checks. No external review or priority claim. [AI assistance](AI-ASSISTANCE.md) · [Evidence and limitations](PROVENANCE.md) · [ESA/Gaia/DPAC credits](REFERENCES.md)
