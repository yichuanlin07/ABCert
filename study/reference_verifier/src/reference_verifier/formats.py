"""Read a single complete geometry. Decimal fields remain exact strings."""

import hashlib
import io
import json
import logging
import re
from fractions import Fraction
from math import lcm
from pathlib import Path
from typing import Any

ELEMENTS = """H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr
Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb
Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt
Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db
Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og""".split()
SUFFIX = {
    ".xyz": "xyz",
    ".mol": "v2000",
    ".sdf": "v2000",
    ".pdb": "pdb",
    ".ent": "pdb",
    ".cif": "mmcif",
    ".mmcif": "mmcif",
    ".log": "log",
    ".out": "log",
}
RowsText = list[list[str]]
Record = dict[str, Any]


def unique_keys(pairs: list[tuple[str, Any]]) -> Record:
    """Reject duplicate keys instead of using the last value."""
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("Duplicate JSON key.")
        result[key] = value
    return result


def xyz(lines: list[str]) -> RowsText:
    """Read one XYZ frame, with the comment line present."""
    rows = [line.split() for line in lines[2:] if line.strip()]
    if len(lines) < 3 or not lines[0].strip().isdigit() or len(rows) != int(lines[0]):
        raise ValueError("Expected one XYZ frame with the declared atom count.")
    return rows


def v2000(lines: list[str]) -> RowsText:
    """Read a single fixed-column V2000 molecule and validate bond indices."""

    def count(field: str) -> int:
        if len(field) != 3 or not re.fullmatch(r" *[0-9]+", field):
            raise ValueError("Invalid V2000 count or bond field.")
        return int(field)

    if len(lines) < 5 or not lines[3].rstrip().endswith("V2000"):
        raise ValueError("V2000 header missing.")
    natoms = count(lines[3][:3])
    nbonds = count(lines[3][3:6])
    end = [i for i, x in enumerate(lines) if x.strip() == "M  END"]
    stop = [i for i, x in enumerate(lines) if x.strip() == "$$$$"]
    if (
        len(end) != 1
        or end[0] < 4 + natoms + nbonds
        or stop not in ([], [len(lines) - 1])
    ):
        raise ValueError("One complete V2000 record required.")
    atoms = lines[4 : 4 + natoms]
    if any(len(row) < 34 or row[30] != " " for row in atoms):
        raise ValueError("Invalid V2000 atom field.")
    bonds = set()
    for line in lines[4 + natoms : 4 + natoms + nbonds]:
        left, right, kind = (count(line[k : k + 3]) for k in (0, 3, 6))
        pair = min(left, right), max(left, right)
        if not (1 <= pair[0] < pair[1] <= natoms and 1 <= kind <= 8) or pair in bonds:
            raise ValueError("Invalid V2000 bond.")
        bonds.add(pair)
    extra = lines[4 + natoms + nbonds : end[0]]
    if any(re.match(r"\s*[0-9]", line) for line in extra):
        raise ValueError("Unexpected extra atom or bond.")
    if any(int(row[34:36].strip() or 0) for row in atoms) or any(
        re.match(r"\s*M\s+ISO\b", line) for line in extra
    ):
        raise ValueError(
            "Use parent symbols in XYZ with a per-atom mass file for isotopes."
        )
    return [
        [row[31:34].strip()] + [row[k : k + 10].strip() for k in (0, 10, 20)]
        for row in atoms
    ]


def pdb(lines: list[str]) -> RowsText:
    """Read one PDB model with element columns, no alternatives and full occupancy."""
    rows = []
    if sum(line[:6].strip() == "MODEL" for line in lines) > 1:
        raise ValueError("Select one PDB model first.")
    for line in lines:
        if line[:6].strip() not in ("ATOM", "HETATM"):
            continue
        if (
            len(line) < 78
            or line[16] != " "
            or not line[54:60].strip()
            or Fraction(line[54:60].strip()) != 1
        ):
            raise ValueError(
                "Require PDB element columns, full occupancy and no alternate locations."
            )
        rows.append(
            [line[76:78].strip()] + [line[k : k + 8].strip() for k in (30, 38, 46)]
        )
    return rows


def mmcif(text: str) -> RowsText:
    """Read exact Cartesian tokens from a single mmCIF atom_site table via Gemmi."""
    import gemmi

    block = gemmi.cif.read_string(text).sole_block()

    def column(name: str) -> list[str]:
        return [gemmi.cif.as_string(v) for v in block.find_values("_atom_site." + name)]

    columns = [
        column(name) for name in ["type_symbol", "Cartn_x", "Cartn_y", "Cartn_z"]
    ]
    if not all(columns):
        raise ValueError("Missing mmCIF Cartesian or element column.")
    if len(set(column("pdbx_PDB_model_num"))) > 1 or any(column("label_alt_id")):
        raise ValueError("Select one mmCIF model with no alternate locations.")
    if any(not value or Fraction(value) != 1 for value in column("occupancy")):
        raise ValueError("Partial or unknown mmCIF occupancy.")
    return [list(row) for row in zip(*columns, strict=True)]


def log_geometry(text: str, kind: str, orientation: str | None) -> RowsText:
    """Cross-check the selected decimal table against cclib's parsed coordinates."""
    from cclib.parser import ORCA, Gaussian

    lines = text.splitlines()
    if kind == "gaussian":
        if orientation not in ("input", "standard"):
            raise ValueError("Gaussian input requires --orientation input or standard.")
        heading = orientation.title() + " orientation:"
        indices = [i for i, line in enumerate(lines) if line.strip() == heading]
        if not indices:
            raise ValueError(f"Missing Gaussian {orientation} orientation table.")
        start = indices[-1] + 5
        if "Angstroms" not in " ".join(lines[start - 4 : start]):
            raise ValueError("Expected Gaussian coordinates in angstroms.")
        # Pass the selected block alone. cclib otherwise prioritizes
        # Standard orientation and can trim repeated optimization frames.
        end = next(
            (i for i in range(start, len(lines)) if set(lines[i].strip()) == {"-"}),
            None,
        )
        if end is None:
            raise ValueError("Incomplete Gaussian coordinate table.")
        text = "\n".join(lines[start - 5 : end + 1]) + "\n"
        parser = Gaussian
    else:
        start = (
            max(
                i
                for i, line in enumerate(lines)
                if line.startswith("CARTESIAN COORDINATES (ANGSTROEM)")
            )
            + 2
        )
        parser = ORCA
    rows = []
    for line in lines[start:]:
        fields = line.split()
        if not fields or set(line.strip()) == {"-"}:
            break
        if kind == "gaussian":
            if len(fields) != 6 or not 1 <= int(fields[1]) <= len(ELEMENTS):
                raise ValueError("Invalid Gaussian atom row.")
            fields = [ELEMENTS[int(fields[1]) - 1]] + fields[-3:]
        if len(fields) != 4:
            raise ValueError("Missing coordinate column.")
        rows.append(fields)
    # StringIO prevents the parser from opening secondary files or URLs.
    data = parser(io.StringIO(text, newline=None), loglevel=logging.CRITICAL).parse()
    for fields, number, xyz in zip(
        rows, data.atomnos, data.atomcoords[-1], strict=True
    ):
        if fields[0] != ELEMENTS[number - 1] or list(map(float, fields[1:])) != list(
            xyz
        ):
            raise ValueError(
                "cclib did not reproduce the last printed coordinate table."
            )
    return rows


def mass_list(symbols: list[str], path: Path | None) -> tuple[list[int], int]:
    """Scale positive decimal isotope masses to a common integer denominator."""
    mass_path = path or Path(__file__).with_name("masses.json")
    values = json.loads(
        mass_path.read_text("utf-8-sig"), parse_float=str, object_pairs_hook=unique_keys
    )
    if isinstance(values, dict):
        if not all(s in values for s in symbols):
            raise ValueError("A mass is required for each element.")
        values = [values[s] for s in symbols]
    if not isinstance(values, list) or len(values) != len(symbols):
        raise ValueError("Use a mass list in atom order or a mapping by element.")
    weights = [Fraction(str(item)) for item in values]
    if min(weights) <= 0:
        raise ValueError("Each mass must be positive.")
    denominator = lcm(*(m.denominator for m in weights))
    return [int(x * denominator) for x in weights], denominator


def read(
    path: Path,
    digits: int,
    masses: Path | None = None,
    kind: str = "auto",
    orientation: str | None = None,
) -> Record:
    """Parse local input only. Reject fields inconsistent with the declared grid."""
    if type(digits) != int or not 0 <= digits <= 10:
        raise ValueError("Specify 0 to 10 decimal places.")
    raw = path.read_bytes()
    text = raw.decode("utf-8-sig")
    lines = text.rstrip().splitlines()
    if kind == "auto":
        kind = SUFFIX.get(
            path.suffix.lower(),
            "v2000" if len(lines) > 3 and lines[3].endswith("V2000") else "xyz",
        )
    if kind == "log":
        kind = "orca" if "CARTESIAN COORDINATES (ANGSTROEM)" in text else "gaussian"
    if kind != "gaussian" and orientation is not None:
        raise ValueError("--orientation applies only to Gaussian logs.")
    if kind in ("gaussian", "orca"):
        rows = log_geometry(text, kind, orientation)
    elif kind == "mmcif":
        rows = mmcif(text)
    else:
        rows = {"xyz": xyz, "v2000": v2000, "pdb": pdb}[kind](lines)
    if len(rows) < 2 or any(len(row) != 4 for row in rows):
        raise ValueError(
            "Require at least two atoms and exactly three coordinates per atom."
        )
    symbols = [row[0].title() for row in rows]
    if any(
        not row[0].isascii() or symbol not in ELEMENTS
        for row, symbol in zip(rows, symbols, strict=True)
    ):
        raise ValueError("Use element symbols only. Specify isotopes in a mass list.")
    if any(
        not re.fullmatch(
            r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]{1,3})?", v
        )
        for row in rows
        for v in row[1:]
    ):
        raise ValueError("Invalid decimal coordinate.")
    grid = [[2 * 10**digits * Fraction(v) for v in row[1:]] for row in rows]
    if any(v.denominator != 1 or int(v) % 2 for row in grid for v in row):
        raise ValueError("Coordinate does not lie on the declared grid.")
    weights, denominator = mass_list(symbols, masses)
    return dict(
        sha256=hashlib.sha256(raw).hexdigest(),
        format=kind,
        **({"orientation": orientation} if kind == "gaussian" else {}),
        digits=digits,
        elements=symbols,
        grid=[[int(v) for v in row] for row in grid],
        mass=weights,
        mass_denominator=denominator,
    )
