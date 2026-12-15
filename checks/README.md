# Reproduce the check

Run from the repository root with Python 3.10 or newer. The first command is offline and uses only the standard library.

```sh
python3 -BS checks/replay.py
```

It verifies the two derived files, recomputes the expected shift from the projected separation and brightness ratio, checks the eleven late visits and prints the failures and missing light. Expect 5/5 and 6/6 signs and median absolute errors of 0.834 and 0.552 mas. This checks the recorded table. To repeat the measurement, start with the mission files.

## From the ESA archive

This optional step needs NumPy, a network connection and access to the [public ESA archive](https://gea.esac.esa.int/archive/). Check the [current quotas](https://www.cosmos.esa.int/web/gaia-users/archive/collaborate) and [source terms](../REFERENCES.md). No account is required for the requests used here.

```sh
python3 -B checks/replay.py --raw raw --fetch --onboard
```

The reader requests two small position tables, six individual DataLink products and 61 short intervals in six queries for the onboard audit. It uses one anonymous HTTPS request at a time. Omitting `--onboard` skips the last six requests. The archive may take minutes. A failed or empty response is not evidence for a missing observation. The program keeps existing files and stops on failure. On a suspect response or a release change use a fresh directory and inspect the difference.

Once the files are present, repeat without network access.

```sh
python3 -B checks/replay.py --raw raw --onboard
```

[The reader](gaia.py) checks product identities, release, units, query status and exact integer keys. [The reduction](measure.py) reconstructs both stars’ geometry, reference fits, light and charge ratios, and the same-peak, scatter and detector counts. It checks every row against the included table within an absolute tolerance of 0.000002 in the stated units. [The detection check](detections.py) joins selected visits back to the onboard records. It requires each target’s own record and recomputes both proximity indicators from telescope, acquisition time, row and reference pixel. Survey updates, changed numeric inputs or schema changes may require investigation.

## Reading the tables

* [visits.csv](../data/visits.csv) has 200 geometry rows. `day` is BJD(TCB) − 2455197.5. `group` is local to the event. `phase` is the interval relative to its published peak. `separation`, `prediction` and `residual` are signed, in mas. The full-overlap prediction is tabulated at every angle for inspection. Compare it only where the overlap assumption applies. The three ratios are normalized separately by the separated reference observations. `alarm` flags detector disagreement and `blended` is Gaia’s shared-peak indicator. `agis_count` counts AF detector positions used by Gaia’s Astrometric Global Iterative Solution. Empty cells are unavailable.
* [near.csv](../data/near.csv) contains the 61 near visits. `inner` and `outer` indicate at least one confirmed physical detection from the other field of view in the respective search window. The outer window includes the inner one. Treat both the event and transit identifier as text when importing into a spreadsheet.

To rebuild the offline explorer with the standard library and redraw the figure with Matplotlib installed, run the following commands.

```sh
python3 -BS checks/explore.py reproduced.html
python3 -B checks/figure.py reproduced.png
```

See the [measurement details](../METHODS.md) and [test order](../PROVENANCE.md) before interpreting a successful replay.
