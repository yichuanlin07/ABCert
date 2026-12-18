# ABCert Python reference verifier

Version 0.1.0rc1 implements the certificate specification in Python. The [BSD 3-Clause License](LICENSE) covers the software. See the [study instructions](../README.md) for the data sources, tests and cross-checks.

## Scope

The program checks the effect of storing Cartesian coordinates on the ordered rigid-rotor constants.
Read `assessed_constants` before using the result.
For a linear or nearly linear rotor, the program can assess B and C alone.
It then reports `BC` and marks A as `not_applicable`.
It requires a complete atom list, fixed isotope masses and a stated storage model.
The maximum relative error for each constant uses the original constant as its denominator.

A report gives an interval for the worst possible error.
The lower endpoint comes from a feasible trial.
The upper endpoint comes from an integer comparison.
Neither endpoint measures the historical error of the original export.

## Installation

Use Python 3.12 or later.
Run the following command in the directory that contains pyproject.toml.

```console
python -m pip install ".[generate,logs,cif]"
```

An installation with no extras can check proofs with the Python standard library.
The generator uses NumPy to propose directions.
The log reader requires cclib.
The mmCIF reader requires Gemmi.
The application uses no network service.

## Water example

Use a new output path.
The program never replaces an existing proof.

```console
python -m reference_verifier examples/water.xyz --digits 4 --model direct --out four.json
python -m reference_verifier examples/water.xyz --digits 4 --model direct --verify four.json
python -m reference_verifier examples/water_6.xyz --digits 6 --model direct --out six.json
python -m reference_verifier examples/water_6.xyz --digits 6 --model direct --verify six.json
```

The first two commands return code 1 because the program finds a counterexample.
The last two return code 0 because the six-place file meets the test.
The default tolerance is 100 parts per million (ppm).
Use `--ppm 50` to change it or `--tolerance 0.00005` for the same dimensionless limit.

| Exit code | Result | Meaning |
|---|---|---|
| 0 | certain | All assessed constants meet the limit under each feasible model. |
| 1 | counterexample | A compatible geometry exceeds the limit for at least one constant. |
| 2 | error | Invalid input, inconsistent settings, unavailable reader or failed proof replay. |
| 3 | undetermined | The test leaves the question open or the geometry fails the eligibility screen. |

A valid counterexample retains code 1 after verification.
A valid undetermined record retains code 3.
An out-of-scope geometry has null endpoints.
The program writes JSON to standard output for completed checks.
The `certificate` field is null if the caller omits `--out` during generation.

## Gaussian and ORCA logs

For Gaussian, specify `--orientation input` or `--orientation standard` for generation and replay.
Each command reads the last table of the requested type.
If that table is absent, the command fails.
For ORCA, omit the option and check that the final Cartesian table in angstroms contains the intended structure.

```console
python -m reference_verifier calc.log --orientation input --digits 6 --model direct --out input.json
python -m reference_verifier calc.log --orientation input --digits 6 --model direct --verify input.json
```

## One isotope substitution

The ratio command assumes direct decimal rounding and the same coordinate errors for both isotope assignments.
The following commands replace the mass of atom 2 in water.
Atom numbers start at one.

```console
python -m reference_verifier.ratio examples/water.xyz --digits 4 --atom 2 --mass 2.014101778 --out ratio.json
python -m reference_verifier.ratio examples/water.xyz --digits 4 --atom 2 --mass 2.014101778 --verify ratio.json
```

Read `upper_ppm` for each substituted-to-parent constant ratio.
The command gives upper limits only. It does not search for counterexamples.
It requires three eligible moments for each isotope assignment.
Use a single XYZ frame for a geometry selected from a Gaussian log.
The ratio command uses exit code 0 for a completed calculation or replay and 2 for invalid input or a failed check.

## Verification scopes

The option `--verify` checks all mathematics and binds the record to the source file and declared settings.
Use the same orientation, isotope table, decimal precision, model and tolerance for both commands.
An exact digest of the source bytes binds even the line endings.

The option `--check-math` checks the embedded coordinates and masses alone.
It cannot establish how a parser selected the coordinates from a log.
From the source tree, these commands disable third-party packages.

```console
cd src
python -S -m reference_verifier --model direct --check-math ../four.json
python -S -m reference_verifier ../examples/water.xyz --digits 4 --model direct --verify ../four.json
```

The checksum detects corruption.
It does not authenticate a person or prove the history of a file.
The proof contains recoverable coordinates and isotope masses.
Apply the source permissions to proof files.

## Documentation

- [Input models and limitations](docs/inputs.md)
- [Exact comparisons and certificates](docs/mathematics.md)
- [Reproduction, timings and data attribution](docs/reproduction.md)
