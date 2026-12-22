# Reproduce the check

[Gaia guide](../README.md) (`main`) · [Switch to cosmology](https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md)

Run from the repository root with Python 3.10 or newer. For the tenth edition, start with the [prediction interval check](calibration/README.md). It uses only the standard library. For the ninth edition, see the [satellite checks](two_views/README.md). The eleven examples, figure and calculator inputs need only the standard library. The proof over the full range of angles also uses NumPy and SciPy.

The following original audit is offline and uses only the standard library.

```sh
python3 -BS checks/replay.py
```

It verifies the four original tables, the six files from the detector study, the three-rate table and the forecast counts. It also checks the optimal three-observation design. It recomputes the expected shifts, checks the eleven late visits and prints the failures and missing light. Expect 5/5 and 6/6 signs and median absolute errors of 0.834 and 0.552 mas. The second pair solution gives 0.535 and 0.464 mas. Expect 61 and 191 early detector positions outside the nominal strip, zero later. The median responses to the added motion are 1.109 and 1.022. It also verifies the two moving-star constructions and checks the table of smallest passing error multipliers. To repeat the measurements, start with the mission files.

## How much does an orbit change the estimate?

The [weight comparison](../WEIGHTS.md) has a new [table](../data/weights.csv) and an [offline calculator](../weights.html). Run the calculation and tests from the repository root. The first two commands use only the standard library. The third redraws the plot with Matplotlib installed.

```sh
python3 -BS checks/weights.py
python3 -BS checks/test_weights.py
python3 -B checks/weight_figure.py reproduced-weights.png
```

The table supplies **model integrals** in a common relative scale within each prior family. The average single-source evidence of the full-period net calculation sets that scale. Each row is one sign in one numerical repetition. Give each sign half the weight. An index in the particle calculation does not designate the same draws as that index in the net calculation.

* `physical` uses a model for distance, luminosity and transverse speed. `log` uses broad priors on logarithms. `net` denotes randomized importance sampling. `particle` is the comparison that starts at the prior and gradually introduces the measurements. `range` uses 100–1,000 days. `annual` restricts that distribution to within 1.5% of one year.
* `single` and `binary` are the two evidences. The columns with suffixes `_below` and `_outside` give the parts of the corresponding evidence in the mass range in question. These are unnormalized contributions. Sum them before dividing. `window` gives the binary contribution from the annual window, which equals the full binary contribution in the annual runs. The single-source numbers repeat across the two net period laws because that calculation has no orbital period. Do not add them together.
* `largest_` is the largest normalized weight in that sign and repetition. `ess_` is the inverse sum of squared normalized weights. In a particle calculation, this last number only measures the final weighting step. Several particles can descend from the same earlier draw.

The [reader](weights.py) combines both signs and the independent repetitions, reconstructs the two probability curves under each prior, checks the narrow window against the corresponding part of the wider model and repeats the numerical uncertainty tests. It checks the missed weight needed for a five-point increase in the main physical comparison. It also calculates the selection factor at the central inputs, taking the three aggregate bounds in [the derivation](../WEIGHTS.md#a-bound-using-just-three-fitted-quantities) as supplied. Use `--json` for the values behind the diagram. The [tests](test_weights.py) check the mixture, endpoints, changes of scale, weight concentration, annual subset, omitted contributions and two selection examples.

These checks begin **after** integration. They do not reproduce the individual exposures, the filtered sample, the light and position fits, the galaxy model, or the search for missed solutions. No archive request is needed. The earlier instructions below apply to the separate studies as described.

## Check the annual orbit example

These commands use only the Python standard library.

```sh
python3 -BS checks/annual.py
python3 -BS checks/test_annual.py
```

The [calculation](annual.py) solves separately for the observer and source emission phases and adds the absolute magnifications of the two image roots. For the default [example](../ANNUAL.md), expect a companion of 0.716919 solar masses and a radial velocity semiamplitude of 12.8992 km/s. With a binary in both models, expect 0.421394 solar masses and 8.5995 km/s in each. [Seven tests](test_annual.py) check the two clocks, Kepler’s law, rotations, individual images, the displaced viewpoint and the statistical comparison.

The [offline diagram](../annual.html) uses the unresolved centroid formula and the common effective phase equation. Download the file and open it in a browser. Switch between the source options and change the viewpoint. With one orbit, the default masses and a 0.01 au shift, expect a maximum sky separation of 3.581 microarcseconds on the sampled times.

For the [observational comparison](../SENSITIVITY.md), the reader starts with the two reported contributions to squared distance. It recomputes the distance, conditional power, bound on accuracy and additional separation needed. No measured time series, excluded keys, private assignments or full fit parameters are supplied for this case. The reader does not reconstruct the data reductions or the fitted models. [Selection and limitations](../PROVENANCE.md#seventh-edition-16-december-2026-utc)

To redraw the annual example with Matplotlib installed, run the following in a fresh output location.

```sh
python3 -B checks/annual_figure.py reproduced-annual.png
```

## Six visits and two possible masses

The [two masses](../MASSES.md) and [two seasons](../SEASONS.md) examples use no catalogue. These commands run offline with the standard library.

```sh
python3 -BS checks/two_masses.py
python3 -BS checks/test_masses.py
python3 -BS checks/seasons.py
python3 -BS checks/test_seasons.py
```

The [source orbit calculation](two_masses.py) uses six-point Fourier coefficients. The [interactive diagram](../masses.html) instead solves a six-by-six system. Download the HTML file to open locally. The two relative positions should agree at every original date to within $10^{-10}$ mas. When only the third date moves 60 days later the two fixed predictions should differ by about .093304 mas. The test also checks the distant-source counterexample, the projected orbits, companion masses and light adjustment.

The [schedule reader](seasons.py) uses the stated synthetic appointments, finds the two reference minima, computes the lensing shifts, removes a fresh motion fit on the surviving dates and checks the single-loss bound. It also recomputes the best attainable power with fractional allocation using [four numerical witnesses](../data/schedules.json). Each lists signed days from the original forecast, precision units adding to six and a competing ordinary path in the order east and north position, east and north velocity, parallax. The lower check uses the visits listed. The upper check includes every legal date in the 261-date grid. They are independent of the optimization code that found the allocations.

The [reported forecast stress test](../SEASONS.md#a-retrospective-check-on-real-forecasts) is an aggregate result from a restricted sample. The selected pairs, individual appointments and overlap exclusions are not included. Neither the 998-pair comparison nor the 547-case orbital check is reproduced by these public scripts.

## Check the earlier catalogue

The [DR2 reader](dr2.py) uses only the standard library and shares the scalar ephemeris helper below. For access to the original public data, check [the credits and usage terms](../REFERENCES.md). The following command prints a single HTTPS address without using the network.

```sh
python3 -BS checks/dr2.py --url
```

Save that response once as `raw/plc2.xml`. Use the same `raw/de440s.bsp` kernel as for the later forecast calculation below. Run the first command to repeat the [DR2 calculation](../DR2.md) or the second to include the exact-key count once the EDR3 table is also present.

```sh
python3 -BS checks/dr2.py --table raw/plc2.xml --kernel raw/de440s.bsp
python3 -BS checks/dr2.py --table raw/plc2.xml --kernel raw/de440s.bsp --later raw/plc3.xml
```

The reader checks the 41 requested fields, units, version by sorted-value digest and exact identifiers. It uses decimal arithmetic for the radius and displacement and spherical propagation for the closest separations. Expect 3,914 radii verified, 62 nominal increases over 1% at each observer and, optionally, 2,555 recurring ordered identifiers. Changed serialization or a new version should be investigated before comparing results.

## Repeat the forecast comparison

[Catalogue comparison](../FORECASTS.md) · [Straight-line calculation](../PASSAGE.md) · [Credits](../REFERENCES.md)

These checks use the standard library. The first verifies the aggregate arithmetic only. The other two independently exercise the mathematical example without the catalogue.

```sh
python3 -BS checks/forecast_counts.py
python3 -BS checks/passage.py
python3 -BS checks/test_passage.py
```

To recompute the numbers from the **original forecast inputs**, start with the public [GAVO table](https://dc.g-vo.org/__system__/dc_tables/show/tableinfo/plc3.data) and the JPL [DE440s ephemeris](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp). The following command prints a single HTTPS link. It does not access the network.

```sh
python3 -BS checks/forecast_counts.py --url
```

Open that link once and save the returned VOTable as `raw/plc3.xml`. Keep the ephemeris unmodified as `raw/de440s.bsp`. Create the local `raw` directory if necessary. Use the same files for subsequent runs. From the repository root run

```sh
python3 -BS checks/forecast_counts.py --table raw/plc3.xml --kernel raw/de440s.bsp
```

The [reader](forecast_counts.py) checks the complete table, decimal identifier strings, field types and units, all 4,842 unique pairs, a digest of the sorted 30-column values and the ephemeris digest. Metadata and transport headers may differ. A change to even the text representation of a returned number can trigger a refusal. Investigate the input version and formatting before comparing different data.

Expect 3,791 foreground and 4,818 background identifiers. The last steps recompute each nominal shift, evaluate each L2 separation using a scalar Chebyshev recurrence, and compare all eight groups with [the summary](../data/conventions.csv). The largest discrepancy under the geometry rule should round to 0.054882 mas. The 23 earlier and 52 later peaks both lie within the DR4 interval.

Each CSV row is a group within a scope. `window` is a subset of `all`. `changed` counts different parallaxes under the two conventions, `closer` counts improved separation agreement and `reversed` counts nonpositive relative parallaxes under the alternative. `over_ten` and `any_distance` count reductions exceeding 10% at the nominal separation and by the uniform ratio bound. `old_above` and `new_above` count nominal shifts at least 0.1 mas. `crossed` counts shifts moving below that level while keeping positive relative parallax.

The [interactive example](../passage.html) works offline. The synthetic calculation uses the analytic derivative to optimize the middle visit. The browser independently searches the function values. With no leakage the middle is at 866.34 mas. The exact-copy thresholds are about 90.00 or 180.00 parts per million depending on the ordering assumption. The reported precision units illustrate 80% power at a one-sided false alarm probability of 0.04/4,842 in the Gaussian example. They allow fractional time allocation within a whole total. No sky search is performed.

## Earlier mathematical examples and tests

Run the other examples and targeted tests without NumPy or network access.

```sh
python3 -BS checks/window_alias.py
python3 -BS checks/test_examples.py
python3 -BS checks/test_strips.py
python3 -BS checks/exchange.py
python3 -BS checks/colours.py
python3 -BS checks/test_exchange.py
```

The [finite-strip example](../AMBIGUITY.md) tests the stated moment and derivative bounds and compares the two intensities at 10,401 locations for each sign. The [offline diagram](../twins.html) is a separate example using the full light. Download it and open the file locally.

## Repeat the three-rate test

[Mathematical derivation](../TRACK.md) · [Rate intervals and selections](../COLOUR.md) · [Results](../data/colour.csv)

The [motion checks](exchange.py) compare polynomial coefficients in rational arithmetic, reconstruct total light and both coordinates through the event and verify the parallax ranks. The [tests](test_exchange.py) check independent angle projections, extrema and boundary cases, including a plane that just touches a data box. Download [the diagram](../exchange.html) and open it locally to move the two stars.

For the observations, use the two astrometric and two photometric files from the [original two-star download](#repeat-the-original-two-star-study-from-the-esa-archive). You do not need the image files, joint solution, onboard detections or the 13 additional stars for this calculation. Download the [DR4 CU5 coefficients](https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-coefficients-for-photometric-error-renormalization.zip) once as `raw/coefficients.zip`, without unzipping. Check the [instructions and attribution](../REFERENCES.md). With that cache, run offline using the standard library.

```sh
python3 -BS checks/colours.py --raw raw --calibration raw/coefficients.zip
```

The reader checks the release, source identities, versions, units, keys and the original coefficient digest. It selects visits, computes the corrected uncertainties and tests a common plane using exact polygon intersections after the floating-point error calculation. It regenerates all eight rows and checks the individual deletion, rate ratios and flags described in the [note](../COLOUR.md). A changed input or comparison should be investigated before reusing any threshold. No file is downloaded by this command.

In [colour.csv](../data/colour.csv), `millisteps` counts thousandths of a corrected-error multiplier. For example, 43352 means 43.352. `deletions` counts individual visits that would restore a fit at six, computed only if the original set fails. `bp_s` and `rp_s` are median differences in seconds relative to G. Blank fields on an empty set indicate that there was no comparison. The primary, mean-flag and strict rows are nested subsets of the complete row.

## Repeat the detector study

[Methods, definitions and limits](../EARLY.md) · [Catalogue stars](../data/controls.csv) · [Original stars’ clock fits](../data/affine.csv)

The following commands use only the Python standard library. The first is offline. The second makes serial requests to the public ESA archive. Check the [quota](https://www.cosmos.esa.int/web/gaia-users/archive/collaborate) and [terms](../REFERENCES.md). The third repeats the reduction from an existing cache without network access.

```sh
python3 -BS checks/strips.py
python3 -BS checks/strips.py --raw raw --fetch
python3 -BS checks/strips.py --raw raw
```

Use an empty directory or the same cache as the two-star reduction. In addition to the original eight files, the optional download requests epoch astrometry, epoch images and epoch photometry once per listed comparison star. Only the transit IDs of the additional photometry products are read. Files can take minutes. The reader keeps existing files and refuses a wrong identity, unverified data version or unsupported layout. Do not change the sample to make a rerun pass.

The program uses the [published source list](../data/controls.csv) as its starting point. It does not redo catalogue selection or the exclusions from other investigations. It regenerates five derived tables and compares their bytes, including rounded numerical columns. Use the following commands to repeat the two fits on just the two original stars, with their eight files already available.

```sh
python3 -BS checks/affine.py raw
python3 -BS checks/static_fit.py raw
```

* In [controls.csv](../data/controls.csv) read Gaia DR4 source identifiers as text or exact integers. A star label ends in 1 for the position draw, 2 for the additional isolated draw. The first two letters denote a sky patch. `g_bin_start` is the lower edge of a half-magnitude bin.
* [forecast.csv](../data/forecast.csv) gives the 14 detector predictions. `late` counts the late AF2–AF8 pairs on the two original stars used in each median. Predictions are rounded to seven decimals for display. The raw reduction uses full precision.
* [strips.csv](../data/strips.csv) has one row per star per disjoint interval. `offered` counts the union of delivered keys, `compared` the eligible pairs. `large`, `stable`, `regular`, `wide`, `clock_free` and `predicted` count the signed, stable, early spacing, later spacing, interpolated peak and combined forecast checks. A zero denominator means no comparison. `single` requires both blend and multi-peak flags to be explicitly false. `agis` counts visits with at least one AF measurement used in the astrometric solution. `fast` means recorded absolute across-scan rate at least 0.15 pixel/s. `ungated` requires matching ungated exposures in both products.
* `start` and `end` count common ungated AF1,2,8 and AF2,8,9 triples. The high and low tests use +2 and −1.5 sample thresholds, the small test absolute value below .05, and the peak test absolute value below one. `scaled` counts usable transverse comparisons. `near_4940` counts differences below .10 from 4,940.
* `within_02` compares the absolute difference between the early forecast and the measured contrast, multiplied by 58.93 mas per sample, with 0.2 mas. The `images` columns describe the image-only AF2–AF8 calculation, retaining records for which no fitted-position comparison is possible.
* [steps.csv](../data/steps.csv) counts every measurable adjacent step from AF2 to AF8, regardless of astrometric coverage. In the visit table, `six` counts complete sets of six steps on the same visit. `joint` additionally needs the two positions and ungated AF2–8 in both products. The joint early count requires all six early spacings, the large signed rule and combined forecast. The joint late count requires all six later spacings and stability.
* [affine.csv](../data/affine.csv) gives the distribution of minimum possible largest misses in mas. [static_fit.csv](../data/static_fit.csv) gives compatible-pair and simultaneous-visit counts in each telescope and row. Both use only the original stars. [The exact test](static_fit.py) uses rational arithmetic on the numeric data received, without claiming exact measurements of nature.

## Repeat the original two-star study from the ESA archive

This optional step needs NumPy, a network connection and access to the [public ESA archive](https://gea.esac.esa.int/archive/). Check the [current quotas](https://www.cosmos.esa.int/web/gaia-users/archive/collaborate) and [source terms](../REFERENCES.md). No account is required for the requests used here.

```sh
python3 -B checks/replay.py --raw raw --fetch --onboard --pairs
```

The reader requests two small position tables, six individual DataLink products, 61 short intervals in six queries for the onboard audit and one joint-pair table. It uses one anonymous HTTPS request at a time. Omitting `--onboard` skips the six interval requests. Omitting `--pairs` uses the two published constants without checking the additional catalogue file. The archive may take minutes. A failed or empty response cannot establish an absence. The program keeps existing files and stops on failure. On a suspect response or a release change use a fresh directory and inspect the difference.

Once the files are present, repeat without network access. The optional `--profiles` fit requires SciPy as well as NumPy. The tests used Python 3.14.8, NumPy 2.4.3 and SciPy 1.17.1.

```sh
python3 -B checks/replay.py --raw raw --onboard --pairs --profiles
```

[The reader](gaia.py) checks product identities, release, units, query status and exact integer keys. [The reduction](measure.py) reconstructs both stars’ geometry, reference fits, light and charge ratios, and the same-peak, scatter and detector counts. It checks every row against the included table within an absolute tolerance of 0.000002 in the stated units. [The detection check](detections.py) joins selected visits back to the onboard records. It requires each target’s own record and recomputes both proximity indicators from telescope, acquisition time, row and reference pixel. Survey updates, changed numeric inputs or schema changes may require investigation.

[The window check](windows.py) recomputes the nominal sample indices, internal timing ranges and fixed pair projections, checking every stored number within 0.0000002 of the indicated unit. The original eight inputs suffice for this step. With `--pairs`, it also checks the two source identities, order, solution type and relative geometry in Gaia’s joint table. [The profile fit](profiles.py) relearns the detector profiles from both sources’ reference strips and regenerates the controlled changes. Its position and response tolerances are 0.0002 mas and 0.0002 respectively. The fit can be sensitive to numerical and library changes. Investigate any disagreement before using it.

## Reading the tables

* [visits.csv](../data/visits.csv) has 200 geometry rows. `day` is BJD(TCB) − 2455197.5. `group` is local to the event. `phase` is the interval relative to its published peak. `separation`, `prediction` and `residual` are signed, in mas. The full-overlap prediction is tabulated at every angle for inspection. Compare it only where the overlap assumption applies. The three ratios are normalized separately by the separated reference observations. `alarm` flags detector disagreement and `blended` is Gaia’s shared-peak indicator. `agis_count` counts AF detector positions used by Gaia’s Astrometric Global Iterative Solution. Empty cells are unavailable.
* [near.csv](../data/near.csv) contains the 61 near visits. `inner` and `outer` indicate at least one confirmed physical detection from the other field of view in the respective search window. The outer window includes the inner one. Treat both the event and transit identifier as text when importing into a spreadsheet.

* [windows.csv](../data/windows.csv) follows the same 200 rows as the visit table. `obmt_rev` is on-board mission time in six-hour revolutions. `scan_deg` is the reference scan position angle. `joint_mas` is the projected separation, before light weighting. `af2` through `af9` give dimensionless sample indices. `timing_range` is the largest pairwise disagreement in sample units. Blank entries mean the corresponding comparison was unavailable. [Definitions](../WINDOWS.md)
* [component.csv](../data/component.csv) uses the eleven late close visits. The first position fit uses the recorded image. The next three estimates use the same brightening with zero, negative and positive motion. `transmission` is the difference of the signed estimates divided by 8/3 mas. The `other_` columns change only the profile used for the insertion and subtraction. [Assumptions and limits](../COMPONENT.md)

To rebuild the original explorer with the standard library and redraw the seven figures with Matplotlib installed, run the following commands.

```sh
python3 -BS checks/explore.py reproduced.html
python3 -B checks/figure.py reproduced.png
python3 -B checks/window_figure.py reproduced-windows.png
python3 -B checks/period_figure.py reproduced-periods.png
python3 -B checks/exchange_figure.py reproduced-exchange.png
python3 -B checks/passage_figure.py reproduced-passage.png
python3 -B checks/season_figure.py reproduced-seasons.png
python3 -B checks/mass_figure.py reproduced-masses.png
```

See the [measurement details](../METHODS.md) and [test order](../PROVENANCE.md) before interpreting a successful replay.
