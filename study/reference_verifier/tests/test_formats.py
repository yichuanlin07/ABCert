"""Round-trip checks on a synthetic three-atom geometry in each supported format."""

from fractions import Fraction
from pathlib import Path

import pytest

from reference_verifier.formats import read
from reference_verifier.proof import evaluate, propose, save, verify

POSITIONS = [("O", 0.0, 0.0, 0.0), ("H", 0.0, 0.0, 1.0), ("H", 0.0, 1.0, 0.0)]
V2000 = (
    """Synthetic test
simple

  3  2  0     1  0  0  0  0  0999 V2000
"""
    + "".join(
        f"{x:10.4f}{y:10.4f}{z:10.4f} {symbol:3} 0  0\n"
        for symbol, x, y, z in POSITIONS
    )
    + """  1  2  1  0
  1  3  1  0
M  END
$$$$
"""
)
PDB = "".join(
    f"HETATM{i:5} {s:>4} HOH A   1    {x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}          {s:>2}\n"
    for i, (s, x, y, z) in enumerate(POSITIONS, 1)
)
CIF = """data_test
loop_
_atom_site.type_symbol
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.label_alt_id
O 0.000 0.000 0.000 .
H 0.000 0.000 1.000 .
H 0.000 1.000 0.000 .
"""
GAUSSIAN = """ Synthetic parser fixture. No calculation took place.
 NAtoms=    3
                         Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          8           0        0.000000    0.000000    0.000000
      2          1           0        0.000000    0.000000    1.000000
      3          1           0        0.000000    1.000000    0.000000
 ---------------------------------------------------------------------
"""
ORCA = """Synthetic parser fixture. No calculation took place.
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000     0.000000     0.000000
  H      0.000000     0.000000     1.000000
  H      0.000000     1.000000     0.000000

"""
XYZ = "3\nSynthetic geometry\nO 0 0 0\nH 0 0 1\nH 0 1 0\n"
LIMIT = Fraction(1, 10000)


@pytest.mark.parametrize(
    ("name", "text", "digits"),
    [
        ("m.xyz", XYZ, 4),
        ("m.sdf", V2000, 4),
        ("m.pdb", PDB, 3),
        ("m.cif", CIF, 3),
        ("m.log", GAUSSIAN, 6),
        ("m.out", ORCA, 6),
    ],
    ids=["xyz", "v2000", "pdb", "mmcif", "gaussian", "orca"],
)
def test_file(tmp_path: Path, name: str, text: str, digits: int) -> None:
    """Parse, generate, save and replay each supported format."""
    path = tmp_path / name
    path.write_text(text, "ascii")
    selection = "standard" if name == "m.log" else None
    frame = read(path, digits, orientation=selection)
    assert frame["elements"] == ["O", "H", "H"]
    assert frame["grid"] == [[0, 0, 0], [0, 0, 2 * 10**digits], [0, 2 * 10**digits, 0]]
    payload = evaluate(frame, propose(frame["mass"], frame["grid"]), "direct", LIMIT)
    proof = tmp_path / "proof.json"
    save(payload, proof)
    assert (
        verify(proof, "direct", LIMIT, read(path, digits, orientation=selection))
        == payload
    )
    assert payload["status"] == ("certain" if digits == 6 else "counterexample")


@pytest.mark.parametrize(
    ("name", "text"),
    [
        ("m.sdf", V2000.replace("  1  2  1", "  1  4  1")),
        ("m.sdf", V2000.replace("M  END", "M  ISO  1   1  18\nM  END")),
        ("m.sdf", V2000 + V2000),
        ("m.pdb", "MODEL 1\n" + PDB + "ENDMDL\nMODEL 2\n" + PDB),
        ("m.pdb", PDB.replace("  1.00  ", "  0.50  ")),
        ("m.cif", CIF.replace(" .\n", " A\n")),
        ("m.cif", CIF.replace("Cartn_x", "fract_x")),
        ("m.xyz", XYZ + XYZ),
        ("m.xyz", XYZ.replace("H 0 0 1", "D 0 0 1")),
        ("m.xyz", XYZ.replace("H 0 0 1", "H 0 0 NaN")),
        ("m.xyz", XYZ.replace("H 0 0 1", "H 0 0 1.00001")),
        ("m.xyz", XYZ.replace("H 0 0 1", "H 0 0 1 2")),
    ],
)
def test_reject(tmp_path: Path, name: str, text: str) -> None:
    """Ambiguous, incomplete and off-grid fields must fail."""
    path = tmp_path / name
    path.write_text(text, "ascii")
    with pytest.raises(ValueError):
        read(path, 4)


def test_request_orientation(tmp_path: Path) -> None:
    """Require one explicit Gaussian heading, reject missing tables and reject ORCA overrides."""
    path = tmp_path / "m.log"
    path.write_text(GAUSSIAN, "ascii")
    with pytest.raises(ValueError, match="orientation"):
        read(path, 6)
    with pytest.raises(ValueError, match="Missing Gaussian input"):
        read(path, 6, orientation="input")
    path.write_text(ORCA, "ascii")
    with pytest.raises(ValueError, match="only to Gaussian"):
        read(path, 6, orientation="standard")


@pytest.mark.parametrize("same", [True, False])
def test_bind_orientation(tmp_path: Path, same: bool) -> None:
    """Use the final table in each orientation. Bind that choice even for equal coordinates."""
    path = tmp_path / "m.log"
    heading = GAUSSIAN.replace("Standard orientation", "Input orientation")
    final = heading if same else heading.replace("1.000000", "2.000000")
    path.write_text(heading.replace("1.000000", "3.000000") + GAUSSIAN + final, "ascii")
    chosen = read(path, 6, orientation="input")
    standard = read(path, 6, orientation="standard")
    assert chosen["grid"][1][2] == (2_000_000 if same else 4_000_000)
    assert standard["grid"][1][2] == 2_000_000
    proof = tmp_path / "proof.json"
    save(
        evaluate(chosen, propose(chosen["mass"], chosen["grid"]), "direct", LIMIT),
        proof,
    )
    assert verify(proof, "direct", LIMIT, chosen)["status"] == "certain"
    with pytest.raises(ValueError, match="disagree"):
        verify(proof, "direct", LIMIT, standard)
