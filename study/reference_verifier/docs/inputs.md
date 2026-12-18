# Accepted data and assumptions

Use one complete molecule in angstroms.
The input must include all hydrogen atoms and at least two atoms in total.
It does not infer bond orders, add atoms, identify a molecular fragment or reconstruct a periodic image.

## File formats

File suffixes normally select the format.
An explicit `--format` can select `xyz`, `v2000`, `pdb`, `mmcif`, `gaussian` or `orca`.

| Format | Coordinate selection |
|---|---|
| XYZ | A single frame with an atom count and a comment line. Each row has an element symbol and three coordinates. |
| V2000 | A single MOL or SDF record. The parser checks counts and bond indices. Explicit mass offsets and isotope tags require conversion to XYZ. |
| Protein Data Bank (PDB) | A single model. The parser includes ATOM and HETATM rows and requires element columns, occupancy 1 and no alternate locations. |
| Macromolecular Crystallographic Information File (mmCIF) | Gemmi reads one block with atom_site.type_symbol and Cartn_x, Cartn_y and Cartn_z. No alternate positions or multiple models. If the occupancy column exists, all values must equal one. |
| Gaussian | Use `--orientation input` or `--orientation standard`. The last table with the selected heading must exist. The certificate records this choice. |
| ORCA | Use the final CARTESIAN COORDINATES (ANGSTROEM) table. Omit `--orientation`. |

For a log, cclib must reproduce the atom sequence and numeric values of the selected decimal table.
The parser rejects disagreement, unsupported tables and off-grid fields.
The program does not test whether an optimization converged.
It makes no inference about a different orientation or a later conversion.
The user must check whether the selected table represents the intended structure.

## Isotope masses and decimal grid

The default JSON table contains the decimal values for the most abundant isotopes of 19 elements.
The table comes from the local reconstruction that checked RDKit 2026.09.3.
Use `--masses path.json` for a list in atom order or a mapping by element.
For example, the list below assigns deuterium to the first hydrogen in the supplied O, H, H order.

```json
[15.99491462, 2.014101778, 1.007825032]
```

Use parent element symbols.
Specify the effective number of decimal places with `--digits` from 0 through 10.
Trailing zeros cannot establish the precision of an earlier storage step.

## Storage assumptions

Let h equal half a decimal step in angstroms.

| Model | Possible original positions in each component |
|---|---|
| direct | Nearest decimal rounding. Distance from the file field is at most h. |
| truncate | Truncation toward zero. The change from the file points away from zero and has magnitude less than 2h. At a zero field, either sign is possible. |
| binary32 | One finite nearest binary32 conversion with gradual underflow, then nearest decimal rounding. |
| unknown | The union of the three specified histories. The result excludes other conversion chains. |

Both nearest operations permit either choice at an exact tie.
A signed zero represents numeric zero.
The binary32 trial search uses representable values in the decimal cell.
Their binary conversion returns the same value.
A decimal cell can contain only a tied binary value.
If a cell has no binary32 value, the explicit binary32 model reports an error.
The union omits that impossible branch and records the omission.

In the union, one feasible trial from any branch can refute a universal guarantee.
Certification requires every feasible branch to pass.
The maximum of the lower endpoints and the maximum of the upper endpoints enclose the worst error over the union.
A guarantee says nothing about a file with a different history, units, omitted atoms, uncertain masses or additional transformations.

## Linear and nearly linear molecules

For the three-axis test, the file and accepted trial points must have a proven smallest-to-largest moment ratio above 10⁻⁹.
If the file fails this screen, the program checks whether the second moment exceeds the first throughout the cell.
A strict gap proves that both larger moments stay positive.
The result then covers only B and C. These labels follow the ordered values even at a repeated root.
The A field has status `not_applicable` and null endpoints.
The file status covers the two assessed constants.
If the gap test fails, the result is `undetermined` with null endpoints.

The coordinates in a file cannot establish whether the original molecule was exactly linear.
A compatible trial can bend the molecule.
Thus a counterexample concerns the specified coordinate cell and does not assume the original was exactly collinear.
The [mathematical description](mathematics.md) gives the gap test.
