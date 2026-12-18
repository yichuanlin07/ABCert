# Timing data for Table S8

The measurements in Table S8 were collected on 17 December 2026 from 21:17:03.921
through 21:17:11.953 (UTC−05:00) on Windows 11 with GHC 9.6.7. The driver
`Measure.hs` calls the ABCert library directly. Each of the seven atom counts
and four storage models has two warmups and eleven timed generation and
verification pairs. The table contains 56 medians from 308 timed pairs.

## Verify the archived measurements

Run from `study/` with Python 3.12. The first command uses only the standard library.

```bash
python -B -X utf8 -S performance/summarize.py
```

The script checks the historical source modules, timing driver, seven synthetic
inputs and three recorded outputs. It recomputes the duration-weighted CPU
utilization, each median, and the two decimal places displayed in the table.
Its output goes to `results/performance/`. The archived CSV files remain unchanged.

The library that produced these measurements predates the change to the order
of the binary32 feasibility and transverse-separation tests. To reconstruct it,
we removed 37 Haddock documentation lines beginning with `-- |` from the eight
library modules in Git commit `40a0be3e19d5e82c1ea714e025c53643881f740d`.
The SHA-256 digests of all eight reconstructed modules match the values recorded
at measurement time. The files and license are in `benchmark-sources.zip`.

`load.json` retains the original 18 input digests and all measured CPU means.
It omits the local process names. The current monitoring script records aggregate
load only, and the distributed `inputs/source.json` omits a private directory
name. The original digests of those two files are historical provenance.
The other 16 original input digests are checked directly. The public input
specification has a separate digest in `load.json`. The study manifest covers
both current files. The earlier medians in `previous.csv` are included for the
comparison report only and do not enter Table S8.

## Run a fresh benchmark

The commands below also require GHC on the search path and the full Python
dependencies. The two measurements use separate directories. The timing
values depend on the machine, operating system, compiler and concurrent load.

```bash
python -B -X utf8 performance/observe.py --sources current
python -B -X utf8 -S performance/summarize.py --run results/benchmark --output results/current-summary
python -B -X utf8 performance/observe.py --sources archived --output results/benchmark-archived
python -B -X utf8 -S performance/summarize.py --run results/benchmark-archived --output results/archived-summary
```

The `current` measurement builds the library in the repository root. The
`archived` measurement builds the exact library sources used for Table S8.
Neither command replaces the published timings.
