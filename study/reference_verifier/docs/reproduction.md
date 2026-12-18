# Reproduction and attribution

Install the dependencies in the [study instructions](../../README.md). From the study directory run the following commands. The last command assumes a Windows executable in the repository's bin directory.

```console
python -B -m pytest -q -p no:cacheprovider reference_verifier
python -B -X utf8 validation/cross.py --exe ../bin/abcert.exe
```

The tests use three records in [validation/inputs](../../validation/inputs). The two water examples adapt the last Input orientation and the archive geometry from `calcs/10/fudging/calc.log` in [K. L. K. Lee's data](https://doi.org/10.5281/zenodo.3827465), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [study documentation](../../README.md) describes the QM9 records. Synthetic fixtures test the input readers without running electronic structure calculations.

The Python and Haskell implementations share a specification and were both written with OpenAI Codex. Cross-verification tests implementation agreement. Table S8 reports Haskell timings only.
