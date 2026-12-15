# Reproduce the check

Run from the repository root with Python 3.10 or newer. The first command is offline and uses only the standard library.

```sh
python3 -BS checks/replay.py
```

It verifies four derived files, recomputes the expected shifts, checks the eleven late visits and prints the failures and missing light. Expect 5/5 and 6/6 signs and median absolute errors of 0.834 and 0.552 mas. The second pair solution gives 0.535 and 0.464 mas. Expect 61 and 191 early detector positions outside the nominal strip, zero later. The median responses to the added motion are 1.109 and 1.022. This checks the recorded tables. To repeat the measurement, start with the mission files.

Run the mathematical example and targeted tests without NumPy or network access.

```sh
python3 -BS checks/window_alias.py
python3 -BS checks/test_examples.py
```

The [finite-strip example](../AMBIGUITY.md) tests the stated moment and derivative bounds and compares the two intensities at 10,401 locations for each sign. The [offline diagram](../twins.html) is a separate example using the full light. Download it and open the file locally.

## From the ESA archive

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

To rebuild the original explorer with the standard library and redraw both figures with Matplotlib installed, run the following commands.

```sh
python3 -BS checks/explore.py reproduced.html
python3 -B checks/figure.py reproduced.png
python3 -B checks/window_figure.py reproduced-windows.png
```

See the [measurement details](../METHODS.md) and [test order](../PROVENANCE.md) before interpreting a successful replay.
