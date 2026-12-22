# Evidence, checks and citations

[Five topics](README.md#explore-the-research) · [Gaia](#gaia-microlensing) · [Cosmic distances](#cosmic-distances) · [Infrared](#infrared) · [Wide pairs](#wide-stellar-pairs) · [Moving objects](#moving-objects) · [Cite a result](#cite-a-result)

**Checking one claim?** Follow its check link below. Use that branch’s files and run the commands from its top-level directory. On GitHub, the ZIP for one branch does not contain the others. If you want to explore the ideas without Python, each guide also links to offline HTML examples.

**What counts as evidence here?** A measurement is a result on the specified records. A forecast uses a stated model to ask what an experiment could distinguish. A proof or artificial example can establish what is possible without establishing how often it happens. An aggregate check begins with published summaries and cannot recover omitted observations.

## Gaia microlensing

[Illustrated guide](ILLUSTRATED.md) · [History and decisions](PROVENANCE.md) · [Mission credit and data terms](REFERENCES.md) · [Contributors](AI-ASSISTANCE.md) · [ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/main.zip)

### Can a telescope offset fix missed positions?

[72 comparison stars](CALIBRATION.md) and [all-colour bound](COVERAGE.md). Published counts and synthetic examples only.

**Check** · [Interval checker](checks/calibration/README.md)

### Does a second observer separate two masses?

[Synthetic light curves](TWO-VIEWS.md), [conditional power](JOINT-LIGHT.md) and [physical alternatives](RIVALS.md).

**Check** · [Examples and full angular calculation](checks/two_views/README.md)

### Can a source orbit hide the mass?

[Exact annual example](ANNUAL.md), [measured sensitivity](SENSITIVITY.md) and [probability assumptions](WEIGHTS.md). The observed-event calculation starts from supplied fit summaries.

**Check** · [Annual example](checks/README.md#check-the-annual-orbit-example) and [aggregate odds](checks/README.md#how-much-does-an-orbit-change-the-estimate)

### When should one observe?

[Six-position construction](MASSES.md), [seasonal designs](SEASONS.md) and [catalogue revisions](DR2.md). The 998-pair and 547-case comparisons are reported in aggregate only.

**Check** · [Schedules](checks/README.md#six-visits-and-two-possible-masses) and [earlier catalogue](checks/README.md#check-the-earlier-catalogue)

### What does a forecast measure?

[Predicted passages](FORECASTS.md) and [motion from foreground light](PASSAGE.md). Catalogue and model sensitivity.

**Check** · [Assumptions and input files](checks/README.md#repeat-the-forecast-comparison)

### Can a blend reproduce a deflection?

[Exact track](TRACK.md), [colour test](COLOUR.md), [image experiment](COMPONENT.md) and [ambiguity proof](AMBIGUITY.md).

**Check** · [Analytic examples](checks/README.md#earlier-mathematical-examples-and-tests), [three-band comparison](checks/README.md#repeat-the-three-rate-test) and [image shifts with `--profiles`](checks/README.md#repeat-the-original-two-star-study-from-the-esa-archive) (NumPy and SciPy)

### Are image and detector coordinates consistent?

[Original cases](METHODS.md), [windows](WINDOWS.md) and [early discrepancy](EARLY.md). Sample-specific.

**Check** · [Two-source reconstruction](checks/README.md#repeat-the-original-two-star-study-from-the-esa-archive) and [detector study](checks/README.md#repeat-the-detector-study)

The [calibration checker](checks/calibration/check.py) is a short starting point. Run `python3 -BS checks/calibration/check.py` on the `main` branch with Python 3.10 or newer. It checks supplied totals and two artificial positions. The ESA reconstruction covers the earlier two-source study.

## Cosmic distances

[Distance guide](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md) · [Methods and history](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/PROVENANCE.md) · [Sources](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/REFERENCES.md) · [ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/cosmology.zip)

These are forecasts with published redshift and uncertainty information. No observed distance fit.

* [An exact acoustic match](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/MATCH.md) and [a relative brightness curve](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/FORECAST.md) · [Offline checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#what-runs-without-downloads) · [Candle inputs](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#the-candle-forecast)
* [Compressed versus unbinned](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/UNBINNED.md) · [Check compression](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#checking-the-unbinned-forecast)
* [Shifts between surveys](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/SURVEYS.md) · [Check calibration](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#checking-the-survey-comparison)
* [A distant angle and an unknown continuation](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/ANGLE.md) · [Check angular information](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#checking-the-angle)
* [Shared errors](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/NOISE.md) and [low scatter](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/SCATTER.md) · [Covariance checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#checking-shared-errors) · [Screening checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/checks/README.md#checking-scatter)

## Infrared

[Infrared guide](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/README.md) · [Sources](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/SOURCES.md) · [ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/infrared.zip)

[Hiding a cold source](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/BLEND.md) and [a short flash](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/FLASH.md) use synthetic images and light curves. [Check both experiments](https://github.com/chris-hadad/gaia-hidden-lenses/blob/infrared/checks/README.md#run-both-studies) with the Python standard library.

## Wide stellar pairs

[Wide-pair guide](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/README.md) · [Sources](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/SOURCES.md) · [ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/wide-binaries.zip)

The populations and observations are artificial. Claims about detection probability depend on the population, selection and error law. Each study has a distinct verification route.

* [Direction and speed](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/FIVE-HUNDRED.md) · [First study checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/checks/README.md)
* [Physical hidden companions](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/SURVEY.md) · [Second study checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/checks/companions/README.md)
* [Velocity reference and sky positions](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/VELOCITY.md) · [Third study checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/checks/shifts/README.md)
* [Two missions and missing measurements](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/TWO-MISSIONS.md) · [Fourth study checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/wide-binaries/checks/baseline/README.md)

## Moving objects

[Motion guide](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/README.md) · [Sources](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/SOURCES.md) · [ZIP](https://github.com/chris-hadad/gaia-hidden-lenses/archive/refs/heads/moving-objects.zip)

[Five nights or eight?](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/paper/five-nights.pdf) is a mathematical result on three possible orbits, fixed noise and a finite archive. [The original calendar checks](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/checks/README.md) use known light levels. Use the [proof index](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/paper/PROOF.md) and [paper commands](https://github.com/chris-hadad/gaia-hidden-lenses/blob/moving-objects/paper/README.md#run-the-checks) for the stronger brightness guarantee.

## Cite a result

For the paper, cite **Chris Hadad (2026), *Five nights or eight? A finite adaptivity gap for predicting a moving point*, [doi:10.5281/zenodo.25530700](https://doi.org/10.5281/zenodo.25530700)**. The [Hexagon version](https://hexagonmath.org/2612.06041v1) includes the source.

For a research note, include the study title, edition and date, section or table, and a link to the exact revision. Open the article on GitHub and press **Y** to change a branch URL to a commit permalink, then copy the section link. Cite the upstream data and methods listed in that study. The preprint DOI is specific to the moving-object paper.

When reporting a discrepancy, give the permalink, the assumption or command you used, expected and observed results, and the software version. For a numerical disagreement, include a small reproducible example if possible. Keep private records and unpublished target information out of public reports.

[Return to all five topics](README.md#explore-the-research)
