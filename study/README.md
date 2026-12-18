# ABCert 0.1.0rc1 study materials

This directory contains the data analysis, Python reference verifier, intermediate tables and checks for Yichuan Lin's manuscript *ABCert bounds rounding errors in molecular rotational constants from stored Cartesian coordinates*. The software and derived results are distributed separately from the manuscript. Section 3 gives the commands for a fresh working copy.

## 1. Results and manuscript locations

Line numbers refer to the corresponding TeX sources. A tolerance in parts per million (ppm) refers to relative error. In the pair screen, each threshold has its own set of open pairs.

| Analysis and archived result | Manuscript location | Numerical check |
|---|---|---|
| `precision_scan/rule.csv`, `d_before_export` | Table 1, `article.tex` lines 77–78 | At 100 ppm, radii of 1.00 and 2.00 angstroms require five and four decimal places, respectively. |
| `precision_scan/scan.csv`, `rule_pre_n` and `mixed_cert_n` | Abstract, `article.tex` line 6 and Figure 1, lines 119–121. Table S2, `studies.tex` lines 60–76 | At five places and 100 ppm the radius rule covers 2,616 structures. File-specific tests certify all 2,618 exports (2,048 QM9, 58 Lee, 512 NCI). |
| `precision_scan/direct.csv`, `actual_ppm` and `prop_ppm` | Table 2, `typical.tex` line 6. Figure 2, `article.tex` lines 134–136 | For 2,017 compatible QM9 files the medians are 13.94 and 112.51 ppm. |
| `precision_scan/direct_all_scan.csv`, `first_n` and `mixed_cert_n` | `article.tex` lines 141–143 and `studies.tex` lines 80–81 | At 100 ppm first order passes 921 files and certification passes 919 of 2,645. Over 481 tolerances there are 126 disagreements in 42 files and 12 missed excesses in 11 files. |
| `calibration/calibration.csv` | Table S3, `calibration.tex` lines 4–7 | Of 2,017 QM9 files, 113 (5.60%) exceed the simulated 95th percentile and 15 (0.74%) exceed the 99th. For NCI, 26 of 512 (5.08%) exceed the 95th. |
| `vertices/vertices.csv` and `vertices/summary.json` | `article.tex` line 138 and Section S5, `supplement.tex` line 280 | 30 files, 15 geometries, 1,871,872 vertices at 70 decimal digits. The separate three-point example has 512 vertices. |
| `storage_history/storage.csv` and `validation/storage.csv` | Table 3, `branches.tex` lines 6–9 and `article.tex` line 156 | Of 2,048 files, 407 pass the binary32 model, three pass truncation and the same three pass the union. |
| `enclosure/validation.csv` | Table S7, `cell.tex` lines 4–6 and `remaining.tex` line 58 | For 31178, 99400 and 129070 the upper bounds are 87.725885, 98.368752 and 99.203373 ppm. Each test uses 100,000 random points and 12 directional trials. |
| `orientation/summary.json` and `linear/transverse.csv` | `article.tex` line 191, `studies.tex` line 24 and Table S9, `transverse.tex` lines 9–18 and 21–30 | Four-place rewrites change individual decisions in five of 68 Lee logs. Ten geometries enter the two-constant comparison. |
| `screen/counts.csv`, `records` and `pairs` | `article.tex` line 166, Table 4, `thresholds.tex` lines 6–8 and Table S10, `union.tex` lines 4–6 | 133,880 records yield 8,961,860,260 pairs. At 1%, 660 gains and 618 losses make 1,278 changes among 53,830 open pairs. The test guarantees 335,928 matches. |
| `screen/groups-100.csv` and `screen/pairs.csv` | Figure 3, `article.tex` lines 171–173. Tables S4 and S11, `screening.tex` lines 4–6 and `shift.tex` lines 5–21 | At 0.01% there are 201 original and 203 stored matches. The 295 open pairs contain all 14 changes (8 gained and 6 lost). The unflagged sample contains 130,826 files. |
| `isotopes/counts.csv` and `isotopes/plot.json` | `studies.tex` lines 147 and 204, `article.tex` lines 182–184, Table S12 and Figure S1, `assignment.tex` lines 55–72 | The median rank-based upper bound is 3.05 ppm for 51,723 sites. Direction matching excludes 56. Among the other 51,667, the counts at 10 ppm are 50,004 certain, 1,487 counterexamples and 176 open. There are 44 rank-based counterexamples at 100 ppm. |
| `performance/performance.csv` and `performance/medians.csv` | Section S11, `remaining.tex` lines 69–78 and Table S8, `timingtable.tex` lines 4–10 | From 308 timed pairs, direct generation and verification take 1.88 and 2.77 ms for three atoms, 9.96 and 24.52 ms for 200. Union times for 200 atoms are 36.37 and 77.55 ms. |
| `validation/archives.json` and `validation/cross.json` | `article.tex` line 110 and `remaining.tex` lines 69–71 | The replay covers 2,645 direct and 2,048 union certificates (4,693 total). Each implementation verifies 40 certificates from the other. Haskell runs nine default groups and three with local inputs. |
| `figures/data/`, `figures/extract.py` and `figures/draw.py` | Figures 1–3, Figure S1 and graphical abstract | The six plotting tables produce `Figure-1.pdf`, `Figure-2.pdf`, `Figure-3.pdf`, `Figure-S1.pdf` and `Graphical-abstract.pdf`. |

## 2. Sources and attribution

`fetch_data.py` records the six download locations and SHA-256 digests. It checks existing files and verifies downloads before installing them. The raw archives remain with the data providers.

- R. Ramakrishnan, P. O. Dral, M. Rupp and O. A. von Lilienfeld, [QM9](https://doi.org/10.1038/sdata.2014.22), [coordinates](https://doi.org/10.6084/m9.figshare.978904_D12) and [uncharacterized records](https://doi.org/10.6084/m9.figshare.978904_D10), [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The files are `dsgdb9nsd.xyz.tar.bz2` and `uncharacterized.txt`. The validation examples include records 17954 and 42139.
- [DeepChem QM9](https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/gdb9.tar.gz), `gdb9.tar.gz`, distributed through [MoleculeNet](https://doi.org/10.1039/C7SC02664A). Record 14208 supplies the V2000 example. The software license does not establish additional rights in third-party data.
- K. L. K. Lee, [Zenodo 3827465](https://doi.org/10.5281/zenodo.3827465), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The files `raw_outputs.tar.xz` and `lee_bayesian_dataset.csv` supply calculation logs and reference data. Derived geometries, rounded exports and results include transformations of these data.
- RDKit contributors, [release 2026.09.3](https://doi.org/10.5281/zenodo.24569577), [NCI input](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Data/NCI/first_5K.smi), `first_5K.smi`. RDKit is BSD-3-Clause software. The selected conformers are in `derived/nci.json`.

## 3. Quick reproduction

Use a fresh copy of the full repository. Build the executable as described in the [root README](../README.md) or copy `bin/abcert.exe` from the Windows download into the repository's `bin` directory. Run all commands below from `study/` with Python 3.12.10. For another platform, replace `../bin/abcert.exe` with the executable path. Leave Python assertions enabled.

Create and activate a virtual environment outside the repository. In PowerShell the following example uses a new sibling directory.

```powershell
python -m venv ../../abcert-env
../../abcert-env/Scripts/Activate.ps1
python -m pip install -r requirements.txt
```

Run the checks in order. The first uses only the standard library. Network access is needed for new downloads.

```console
python -B -X utf8 verify_results.py
python -B -X utf8 fetch_data.py
python -B -m pytest -q -p no:cacheprovider reference_verifier
python -B -X utf8 figures/draw.py
python -B -X utf8 validation/cross.py --exe ../bin/abcert.exe
```

Expect six verified downloads, 76 tests passed and five PDFs in `results/figures/`. The Windows figures use Arial. For pixel comparisons use the same fonts, library versions and rasterizer at 300 dots per inch. The cross-check reports `python_to_haskell=40`, `haskell_to_python=40` and `rejected_by=1`. Both implementations reject the additional case because a decimal cell has no binary32 preimage. An explicit binary32 request returns code 2 without a certificate. The union omits an infeasible branch.

## 4. Additional checks

For the full Python dependencies install `requirements-full.txt`. Use `ABCERT_DATA_DIR` for downloads and `ABCERT_WORK_DIR` for scratch files, or set paths in `config.toml`. Use a separate copy for analyses that write alongside the archived tables. `MANIFEST.sha256` identifies the distributed files. Historical digests in the result records describe the scripts and inputs used at measurement time. Paths beginning with `historical/` identify earlier inputs.

```console
python -m pip install -r requirements-full.txt
python -B -X utf8 validation/archives.py --exe ../bin/abcert.exe
python -B -X utf8 validation/compare.py
python -B -X utf8 -S performance/summarize.py
python -B -X utf8 screen/restore.py
python -B -X utf8 figures/extract.py
python -B -X utf8 figures/draw.py --inputs results/figures/data --output results/redraw
python -B -X utf8 vertices/check_vertices.py --workers 3
python -B -X utf8 vertices/compare.py
python -B -X utf8 vertices/nonvertex.py
```

`screen/restore.py` reconstructs the complete moments, ratios and bounds files from numbered parts and verifies each digest. The smaller `moments.csv.gz` and `ratios.csv.gz` contain selected columns. See the [analysis instructions](ANALYSES.md), [certificate replay](validation/README.md) and [timing protocol](performance/README.md) for the remaining procedures. The timing protocol distinguishes the original source used for Table S8 from the subsequent correction to the binary32 feasibility check.
