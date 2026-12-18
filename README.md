# ABCert

ABCert bounds the error in a molecule's rotational constants *A*, *B* and *C* when Cartesian coordinates are rounded or truncated. It reads one geometry and works offline.

[Download for Windows x64](https://github.com/yichuanlin07/ABCert/raw/main/downloads/ABCert-0.1.0rc1-windows-x64.zip) · [Build from source](#build-and-test) · [License](LICENSE)

## Example

Extract the Windows package or build the program. In PowerShell, run these commands from the `ABCert` directory.

```powershell
.\bin\abcert.exe examples/water.xyz --digits 4 --model direct --out four.json
.\bin\abcert.exe examples/water.xyz --digits 4 --model direct --verify four.json
.\bin\abcert.exe examples/water_6.xyz --digits 6 --model direct
```

At the default limit of 100 parts per million (ppm), the four-place file returns `counterexample`. A geometry that rounds to those coordinates can exceed the limit. The original geometry may still meet it.

The six-place file returns `certain`. Even the largest upper bound, for *A*, is only 3.428596 ppm.

Use a new path for each certificate. ABCert refuses to overwrite files. To set a limit of 50 ppm, use `--ppm 50` or `--tolerance 0.00005`.

## Results

| Exit code | Result | Interpretation |
|---:|---|---|
| 0 | `certain` | All assessed constants meet the limit for every feasible storage process in the model. |
| 1 | `counterexample` | At least one compatible geometry exceeds the limit for an assessed constant. |
| 2 | Error | Check the input, options, output path or certificate. |
| 3 | `undetermined` | The bounds do not resolve the decision. |

Read `assessed_constants` before using a result. For a linear or nearly linear file, ABCert can assess B and C alone
if it proves that the two larger moments remain positive and separate from the smallest moment.
Otherwise the decision can remain unresolved.

Where both endpoints are present, `trial_ppm` and `upper_ppm` enclose the worst relative error for that constant.
The reference denominator is the constant before storage. The lower endpoint follows from feasible trials.
The upper endpoint follows from sufficient inequalities. ABCert compares the bounds with the specified limit before display rounding.

## Specify the input

Use a single complete molecule in angstroms, including all hydrogen atoms.
Set `--digits` to the effective number of decimal places, from 0 through 10.
Trailing zeros alone cannot establish this precision. The program rejects coordinates outside the specified grid.

| `--format` | Coordinate selection |
|---|---|
| `xyz` | One frame with an atom count, a comment and one element symbol plus three coordinates per atom. |
| `v2000` | One MOL or SDF record. Convert explicit isotope tags or mass offsets to an XYZ file and supply the isotope masses. |
| `pdb` | One Protein Data Bank model. Use element columns, full occupancy and no alternate sites. |
| `mmcif` | One macromolecular crystallographic information file data block with one Cartesian atom-site loop. Select one model and remove alternate sites. |
| `gaussian` | Select the last table of the required type with `--orientation input` or `--orientation standard`. |
| `orca` | The last `CARTESIAN COORDINATES (ANGSTROEM)` table. Omit `--orientation`. |

ABCert normally selects the format from the file extension and log headings.
Check that the selected table represents the intended geometry. The program does not test optimization convergence.

The [default isotope masses](src/Formats.hs) are fixed decimal values.
Use `--masses path.json` to supply a JavaScript Object Notation (JSON) array in atom order or an object keyed by element.
Use parent element symbols and positive masses in unified atomic mass units.
For example, `[15.99491462, 2.014101778, 1.007825032]` assigns deuterium to atom 2 in the water example.

## Select the storage process

| `--model` | Assumption |
|---|---|
| `direct` | Round each coordinate to the nearest decimal grid point. |
| `truncate` | Truncate toward zero. A stored zero allows either sign. |
| `binary32` | Round to a finite single-precision binary value, then to the nearest decimal grid point. |
| `unknown` | Take the union of these three processes. Other conversion sequences remain outside the model. |

A nearest rounding step permits either choice at a tie.
The explicit `binary32` model rejects a decimal field with no binary32 preimage before testing separation of the principal moments.
The union omits infeasible branches and requires all remaining branches to pass.

## Verify a certificate

Use `--verify` with the same original file and settings. The file digest includes line endings.
If the original file is unavailable, use the following command for a rotational-constant certificate.

```powershell
.\bin\abcert.exe --model direct --check-math four.json
```

This checks only the embedded data and the mathematical argument.
The certificate contains recoverable coordinates. Its checksum cannot establish authorship or storage history.

## Change one isotope

```powershell
.\bin\abcert.exe ratio examples/water.xyz --digits 4 --atom 2 --mass 2.014101778 --out ratio.json
.\bin\abcert.exe ratio examples/water.xyz --digits 4 --atom 2 --mass 2.014101778 --verify ratio.json
```

Atom numbers start at one. Both mass assignments must have three eligible moments.
Under direct rounding, `ratio` bounds the relative error in each substituted-to-parent constant ratio for the same coordinate displacements.
It pairs constants by rank. It does not track physical axis directions across isotope substitution.
It gives upper limits only. Exit code 0 means the calculation or verification succeeded. Exit code 2 indicates an error.

## Build and test

The Windows build uses the Glasgow Haskell Compiler (GHC) 9.6.7 and its bundled libraries.
Put `ghc` on the search path. Run the following commands in the directory that contains `abcert.cabal`.

```powershell
New-Item -ItemType Directory -Force -Path bin,build,build-tests
ghc -O2 -Wall -Werror -isrc '-optl-Wl,--no-insert-timestamp' '-optl-Wl,--strip-all' -outputdir build -o bin/abcert.exe app/Main.hs
ghc -O2 -Wall -Werror -isrc -outputdir build-tests -o build-tests/tests.exe tests/Main.hs
.\build-tests\tests.exe
```

The two Windows linker options omit the executable timestamp and debugging symbols. On Linux and macOS, omit both options and use the executable name appropriate to the platform.

The executable and certificates use version `0.1.0rc1`. Cabal uses `0.1.0` for the build.
Windows uses native exclusive file creation. The Unix implementation requires `unix` 2.8 or later. [GitHub Actions run 50235699527](https://github.com/yichuanlin07/ABCert/actions/runs/50235699527) tested commit `40a0be3` on Ubuntu 24.04 and macOS 15 with GHC 9.6.7 and `unix` 2.8.6.0. That run predates the binary32 feasibility fix.
The default test run executes nine groups. To run three additional QM9 checks, copy the three files from [study/validation/inputs](https://github.com/yichuanlin07/ABCert/tree/main/study/validation/inputs) into a new `local-inputs` directory beside `abcert.cabal` and run the tests again. These inputs are in the repository and are omitted from the standalone downloads.

## Reproduce the study

The repository includes [study/README.md](https://github.com/yichuanlin07/ABCert/blob/main/study/README.md), the Python reference verifier, analysis scripts, derived tables and checksums. Use a separate working copy for reproduction. The Windows package runs without Python.

## Provenance and license

The water examples adapt the final Input orientation and archive geometry from `calcs/10/fudging/calc.log`.
The source is K. L. K. Lee, [Zenodo 3827465](https://doi.org/10.5281/zenodo.3827465),
[Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/).

ABCert is distributed under the [BSD 3-Clause License](LICENSE).

Yichuan Lin, Independent Researcher, Ottawa, Canada · [ylin.jobs@gmail.com](mailto:ylin.jobs@gmail.com)
