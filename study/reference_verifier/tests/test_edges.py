"""Additional contract checks for isotope assignments, ties and history mismatch."""

import json
from fractions import Fraction
from pathlib import Path

import pytest

from reference_verifier.formats import mmcif, pdb, read
from reference_verifier.proof import evaluate, propose, save, verify
from reference_verifier.storage import binary32_options

ROOT = Path(__file__).resolve().parents[1]
LIMIT = Fraction(1, 10000)


def test_proportional_masses(tmp_path: Path) -> None:
    """The relative error is scale invariant, but the exact input masses are bound."""
    path = ROOT / "examples/water.xyz"
    masses = tmp_path / "mass.json"
    proof = tmp_path / "proof.json"
    masses.write_text("[16,1,1]", "ascii")
    frame = read(path, 4, masses)
    result = evaluate(frame, propose(frame["mass"], frame["grid"]), "direct", LIMIT)
    save(result, proof)
    masses.write_text("[8,0.5,0.5]", "ascii")
    changed = read(path, 4, masses)
    assert frame["mass"] == changed["mass"]
    with pytest.raises(ValueError, match="masses"):
        verify(proof, "direct", LIMIT, changed)


def test_pdb_missing_occupancy() -> None:
    """An empty PDB occupancy must not silently become one."""
    with pytest.raises(ValueError):
        pdb(["ATOM  " + " " * 70 + " H"])


def test_mmcif_unknown_occupancy() -> None:
    """An explicit mmCIF unknown must not silently become full occupancy."""
    with pytest.raises(ValueError):
        mmcif(
            "data_test\nloop_\n_atom_site.type_symbol\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n_atom_site.occupancy\nH 0 0 0 ?\n"
        )


def test_binary32_tie() -> None:
    """The model permits either nearest decimal at a tie."""
    candidates = binary32_options(20480626, 4)
    assert set(candidates.values()) == {Fraction(20480625)}


def test_nonrealizable_branch() -> None:
    """An infeasible binary32 branch cannot invalidate two other feasible histories."""
    frame = dict(
        grid=[[2 * 10**10 + 2, 0, 0], [0, 2 * 10**10, 0], [0, 0, 2 * 10**10]],
        mass=[1, 1, 1],
        digits=10,
    )
    basis = propose(frame["mass"], frame["grid"])
    result = evaluate(frame, basis, "unknown", LIMIT)
    assert result["infeasible"] == ["binary32"]
    assert result["status"] == "certain"
    with pytest.raises(ValueError, match="preimage"):
        evaluate(frame, basis, "binary32", LIMIT)


def test_record_scope(tmp_path: Path) -> None:
    """The input hash binds source bytes. The package never overwrites a record."""
    source = ROOT / "examples/water.xyz"
    data = read(source, 4)
    result = evaluate(data, propose(data["mass"], data["grid"]), "direct", LIMIT)
    path = tmp_path / "record.json"
    save(result, path)
    with pytest.raises(FileExistsError):
        save(result, path)
    assert json.loads(path.read_bytes())["payload"]["input"]["mass_denominator"] > 0
