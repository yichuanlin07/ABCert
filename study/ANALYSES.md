# Rechecking the study tables

Run these commands from the root of a **disposable copy of `study/`**. Some
commands replace tables, figures and run metadata in place. Check
`MANIFEST.sha256` as described in [the study README](README.md) **before**
running any commands that write results. Use Python 3.12.10 with assertions
enabled. The commands assume an active virtual environment.

```sh
python -m pip install -r requirements-full.txt
python -B -X utf8 fetch_data.py
python -B screen/restore.py
```

The download step checks the six external files. To reuse an existing set,
set `ABCERT_DATA_DIR` to its directory before running the commands. Keep
`derived/` in place. It holds fixed sample selections, conformers, coordinate
pairs and log metadata. The precision analysis starts from the saved NCI
conformers. It does not optimize new conformers from the structure list.

The restore step uses only the Python standard library. It verifies SHA-256
after combining each pair of volumes and refuses to replace a different file.

| Restored file | Source | Contents |
| --- | --- | --- |
| `screen/moments.csv` | `screen/moments-{1,2}.csv.gz` | 133,885 rows, 51,950,071 bytes |
| `isotopes/ratios.csv` | `isotopes/ratios-{1,2}.csv.gz` | 51,723 rows, 112,101,101 bytes |
| `screen/bounds.jsonl.gz` | `screen/bounds.jsonl.gz.001` and `.002` | 81,911 records, 22,476,213 compressed bytes |

Each compressed CSV volume has its own header. The bounds volumes are
binary portions of one gzip stream. The smaller `screen/moments.csv.gz` and
`isotopes/ratios.csv.gz` contain selected columns for `screen/check.py`.
They retain all rows. Historical SHA-256 entries in run records identify
the inputs and software at the time of each calculation. Paths beginning
with `historical/` are labels for previous versions. Use the manifest to
verify the distributed files.

## Precision, calibration and storage

Run these commands against the archived tables and fixed inputs.

```sh
python -B precision_scan/summarize.py
python -B precision_scan/compare.py
python -B storage_history/compare.py
python -B storage_history/storage_check.py
python -B storage_history/interlacing.py
python -B calibration/check.py
```

- The precision comparison uses the two earlier tables in
  `precision_scan/historical/` and checks 13,117 records across 481 integer
  thresholds from 20 to 500 parts per million (ppm). It writes
  `classification_checks.csv`, `numeric_changes.csv` and `comparison.json`.
- The storage comparison uses `regression.csv` for 4,693 tests.
  `storage_check.py` uses `archive.csv` for 2,048 records and writes the
  certificates used in the enclosure tests. The expected classification
  changes concern two models for each of files 31178, 99400 and 129070.
- To repeat the full precision scan, including 131,170,000 Monte Carlo
  draws, run `python -B precision_scan/compute.py` before the commands above.
  The comparison and summary alone do not repeat those draws.

## Truncation cells, orientation and linear molecules

```sh
python -B enclosure/sample.py
python -B enclosure/enclosure.py
python -B enclosure/summarize.py
python -B orientation/lee.py
python -B orientation/summary.py
python -B linear/recheck.py
```

The enclosure scripts use the three archived truncation certificates or
those just written by the storage check. They test 100,000 random interior
points per file and check all three axes independently. Run the three
scripts in order so their hashes agree. The orientation summary uses
the supplied QM9 tables. To regenerate these, run
`python -B orientation/qm9.py` before the summary. The linear-molecule
check verifies the digest of `orientation/lee.csv`.

## QM9 pair screen

```sh
python -B screen/baseline/run.py
python -B screen/candidates.py
python -B screen/verify.py
python -B screen/classify.py
python -B screen/audit.py
python -B screen/shifts.py
python -B screen/tables.py
python -B screen/check.py
```

The first command independently reconstructs the 100 ppm baseline from
the downloaded archives. It writes to `screen/baseline/`. Compare
`moments.csv`, `pairs.csv`, `proofs.jsonl` and `single_exceedances.csv`
with their counterparts in `screen/`, and compare the baseline `counts.csv`
with `screen/groups-100.csv`. The remaining commands read the frozen baseline
in `screen/`, including the restored moments table.

The three thresholds produce 389, 2,259 and 409,285 candidate pairs from
8,961,860,260 possible pairs of 133,880 eligible records. The restored
bounds cover 81,909 records selected for refinement and two additional
baseline checks. To recompute the bounds, insert
`python -B screen/bounds.py` between candidate generation and verification.
Without this command, verification checks the restored bounds against
the downloaded structures. The final check also uses the archived isotope
and precision tables.

## Isotopologue ratios

```sh
python -B isotopes/axes.py --witnesses
python -B isotopes/review.py
python -B isotopes/check.py
python -B isotopes/plot.py
python -B linear/recheck_axes.py
```

The first command recomputes the 44 ordered trials from the saved sites.
Compare its output, `preliminary.csv`, with `witnesses.csv`. The next four
commands use the restored 51,723-row table and check the classification
counts and 83 selected cases. For the full calculation, run `python -B isotopes/sites.py` and then
`python -B isotopes/axes.py` before the sequence above. The first
regenerates the site representatives. The second replaces the restored
ratio table and witnesses. The figure script here concerns the isotope
analysis. Use `figures/draw.py` as described in the README to reproduce
the five submission figures.
