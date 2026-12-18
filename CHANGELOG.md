# ABCert 0.1.0rc1

Initial release candidate.

- Added exact integer-verified error bounds and feasible counterexample construction for ordered molecular rotational constants (A, B, C) under direct rounding, truncation toward zero, binary32-to-decimal conversion, and their union.
- Added coordinate readers for XYZ, V2000 (MOL/SDF), PDB, mmCIF, Gaussian, and ORCA files, with built-in default isotope masses and custom JSON mass overrides.
- Added standalone certificate generation (`--out`), source-bound verification (`--verify`), embedded mathematical verification (`--check-math`), and single-substitution isotopologue ratio bounds (`ratio`).
- Added regression tests and two water geometries adapted from K. L. K. Lee (CC BY 4.0).
- Check binary32 feasibility before the transverse separation test. Exclude infeasible branches from the union radius and report them even when the result remains undetermined.
- Include the study materials and the three optional QM9 regression inputs in the repository.
