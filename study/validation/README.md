# Validation

Run the commands from `study/`. The example executable path assumes the Windows
package has been extracted or the program has been built in the repository root.
For Linux or macOS, substitute the path to the compiled executable.

```bash
python -B -X utf8 validation/cross.py --exe ../bin/abcert.exe
python -B -X utf8 fetch_data.py
python -B -X utf8 validation/archives.py --exe ../bin/abcert.exe
python -B -X utf8 validation/compare.py
```

All three validation commands use `results/validation/` by default. A shared
`--output` argument selects another directory. Run with assertions enabled.

The cross-check uses the Python implementation in `reference_verifier/src`,
the two repository water examples, three QM9 inputs and four synthetic
geometries. Forty feasible cases are verified in each direction. Both programs
reject one additional case with no binary32 preimage.

The archive replay requires the Lee `raw_outputs.tar.xz` and QM9 `gdb9.tar.gz`
archives, and the included `derived/nci.json` conformers. The `--data` option
selects the directory of downloaded archives, and `--nci` selects a different
conformer file. Each input is checked against its recorded source digest.
The script issues and verifies 2,645 direct certificates and 2,048 union
certificates, and compares their statuses and exact interval endpoints with
`precision_scan/direct.csv` and `storage_history/storage.csv`.

`compare.py` compares the replay with the published rows, including the file
and coordinate digests, statuses and endpoint counts. A certificate payload
digest can change with the proposed directions, so this count is reported
separately. Each certificate must still pass source-bound verification.
The two validation runs must use the same executable.
