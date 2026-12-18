# Changelog

## 0.1.0rc1 — 2026-12-18

- Reject infeasible binary32 inputs before the moment gap test.
- Bound truncation about the center of each coordinate interval.
- Retain a two-sided interval at zero when the file does not preserve a sign.
- Compare the ordered moments with the recorded file in every model.
- Assess B and C alone when a strict gap separates those two moments from the first.
- Accept diatomics and retain both ordered transverse roots at equality.
- Require an explicit Input or Standard orientation for Gaussian logs and bind it to the certificate.
- Provide separate upper bounds for constant ratios after one isotope substitution under direct rounding.

## 0.1.0.dev0 — 2026-12-17

Local tests only. No public release.

- The verifier replays integer comparisons for each ordered rotational constant.
- Each report includes two outward endpoints in parts per million.
- The input model can specify direct decimal rounding, truncation, one binary32 conversion or the union of these histories.
- The input readers accept one XYZ frame, V2000 record, PDB model or mmCIF table.
- Optional cclib support checks the final coordinate table in Gaussian and ORCA logs.
- The certificate binds the declared model and exact isotope masses to the input bytes.
- Separate exit codes identify a proof, a counterexample, an unresolved test or an error.
- A binary32 counterexample must use coordinates that follow a valid storage path.
