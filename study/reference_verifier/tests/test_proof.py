"""Numerical and exact tests for files, comparisons, storage models and certificate handling."""

import hashlib
import json
import os
import struct
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from reference_verifier.cli import main
from reference_verifier.formats import read
from reference_verifier.integer import SCALE, brackets, count_below, inertia
from reference_verifier.proof import (
    canonical,
    evaluate,
    propose,
    report,
    save,
    verify,
)
from reference_verifier.storage import MODELS, binary32_options

ROOT = Path(__file__).resolve().parents[1]
LIMIT = Fraction(1, 10000)


@pytest.mark.parametrize(
    ("file", "digits", "model", "status", "code"),
    [
        ("examples/water.xyz", 4, "direct", "counterexample", 1),
        ("examples/water_6.xyz", 6, "direct", "certain", 0),
        ("../validation/inputs/14208.sdf", 4, "binary32", "certain", 0),
        ("../validation/inputs/42139.xyz", 4, "direct", "undetermined", 3),
        ("../validation/inputs/17954.xyz", 4, "direct", "counterexample", 1),
    ],
)
def test_examples(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    file: str,
    digits: int,
    model: str,
    status: str,
    code: int,
) -> None:
    """Exercise CLI and separate processes with site-packages disabled."""
    proof = tmp_path / "proof.json"
    args = [str(ROOT / file), "--digits", str(digits), "--model", model]
    assert main([*args, "--out", str(proof)]) == code
    out = json.loads(capsys.readouterr().out)
    assert out["status"] == status
    assert out["certificate"] == str(proof)
    for axis in "ABC":
        record = out["axes"][axis]
        assert 0 <= float(record["trial_ppm"]) <= float(record["upper_ppm"])
    if file.endswith("17954.xyz"):
        assert out["axes"]["B"]["upper_ppm"] == "129.022947"
    for invocation in [
        [*args, "--verify", str(proof)],
        ["--model", model, "--check-math", str(proof)],
    ]:
        proc = subprocess.run(
            [sys.executable, "-S", "-m", "reference_verifier", *invocation],
            env=dict(os.environ, PYTHONPATH=str(ROOT / "src")),
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == code, proc.stderr
        assert json.loads(proc.stdout)["axes"] == out["axes"]


@pytest.mark.parametrize(
    "change",
    ["mode", "file", "digits", "tolerance", "mass", "payload", "rehashed", "duplicate"],
)
def test_tampering(tmp_path: Path, change: str) -> None:
    """Reject a changed source, proof or assumption even if the checksum was recomputed."""
    proof = tmp_path / "proof.json"
    xyz = tmp_path / "water.xyz"
    xyz.write_bytes((ROOT / "examples" / "water.xyz").read_bytes())
    args = [str(xyz), "--digits", "4", "--model", "direct"]
    assert main([*args, "--out", str(proof)]) == 1
    if change == "mode":
        args[-1] = "unknown"
    elif change == "file":
        xyz.write_bytes(xyz.read_bytes() + b"\n")
    elif change == "digits":
        args[2] = "5"
    elif change == "tolerance":
        args += ["--ppm", "120"]
    elif change == "mass":
        mass = tmp_path / "mass.json"
        mass.write_text("[16,1,2]", "ascii")
        args += ["--masses", str(mass)]
    elif change == "duplicate":
        proof.write_text('{"payload":{},' + proof.read_text("ascii")[1:], "ascii")
    else:
        record = json.loads(proof.read_bytes())
        record["payload"]["axes"]["A"]["upper_ticks"] -= 1
        if change == "rehashed":
            record["sha256"] = hashlib.sha256(canonical(record["payload"])).hexdigest()
        proof.write_text(json.dumps(record), "ascii")
    assert main([*args, "--verify", str(proof)]) == 2


@pytest.mark.parametrize("model", MODELS)
def test_trials(tmp_path: Path, model: str) -> None:
    """Check every saved trial by an independent forward conversion."""
    data = read(ROOT / "examples/water.xyz", 4)
    basis = propose(data["mass"], data["grid"])
    result = evaluate(data, basis, model, LIMIT)
    proof = tmp_path / "proof.json"
    save(result, proof)
    assert verify(proof, model, LIMIT, data) == result
    for mode, entry in result["branches"].items():
        for axis in "ABC":
            witness = entry["axes"][axis]["witness"]
            assert witness
            for row, recorded in zip(
                witness["grid_numerator"], data["grid"], strict=True
            ):
                for numerator, output in zip(row, recorded, strict=True):
                    trial = Fraction(numerator, 20000 * witness["grid_denominator"])
                    if mode == "truncate":
                        assert int(10000 * trial) * 2 == output
                    elif mode == "binary32":
                        value = struct.unpack("f", struct.pack("f", float(trial)))[0]
                        assert Fraction(value) == trial
                        assert abs(trial * 20000 - output) < 1
                    else:
                        assert abs(trial * 20000 - output) < 1


def test_unknown_means_union() -> None:
    """A witness in any feasible branch refutes universal reuse."""
    data = read(ROOT / "../validation/inputs/14208.sdf", 4)
    result = evaluate(data, propose(data["mass"], data["grid"]), "unknown", LIMIT)
    for name, record in result["axes"].items():
        for key in ("trial_floor_ticks", "upper_ticks"):
            assert record[key] == max(
                v["axes"][name][key] for v in result["branches"].values()
            )
    assert result["status"] == "counterexample" and "truncate" in result["branches"]


@pytest.mark.parametrize("digits", range(11))
def test_binary32_feasibility(digits: int) -> None:
    """Only exact first-step fixed points qualify for the binary trials."""
    for value in [0, 2, -2, 2 * 10**digits, -2 * 10**digits, 12 * 10**digits]:
        for candidate in binary32_options(value, digits).values():
            actual = candidate / (2 * 10**digits)
            cast = struct.unpack("f", struct.pack("f", float(actual)))[0]
            assert Fraction(cast) == actual
            assert abs(candidate - value) <= 1


def test_binary32_impossible() -> None:
    """A decimal cell between adjacent single-precision values can be empty."""
    with pytest.raises(ValueError, match="preimage"):
        binary32_options(2 * 10**10 + 2, 10)


@pytest.mark.parametrize("height", ["0.000000", "0.000001"])
def test_linear(tmp_path: Path, height: str) -> None:
    """Linear or very nearly linear input has no finite three-axis guarantee."""
    path = tmp_path / "carbon.xyz"
    path.write_text(f"3\nlinear\nO -1 0 0\nC 0 {height} 0\nO 1 0 0\n", "ascii")
    data = read(path, 6)
    result = evaluate(data, propose(data["mass"], data["grid"]), "direct", LIMIT)
    assert result["status"] == "certain"
    assert result["reason"] == "transverse_only"
    assert result["assessed_constants"] == "BC"
    assert result["axes"]["A"]["status"] == "not_applicable"
    assert report(result, None, "generation")["axes"]["A"]["upper_ppm"] is None


def test_strict_counts() -> None:
    """Check strict inequalities for repeated, zero and exactly shifted roots."""
    for diagonal in [(0, 0, 0), (1, 1, 1), (2, 2, 3), (3, 8, 0), (4, 20, 5)]:
        matrix = np.diag(diagonal).tolist()
        for s in range(-1, 23):
            assert count_below(matrix, s) == sum(x < s for x in diagonal)
        assert brackets(matrix) == [
            (x * SCALE, x * SCALE + 1) for x in sorted(diagonal)
        ]
    assert count_below([[2, 1, 0], [1, 2, 0], [0, 0, 1]], 1) == 0
    assert count_below([[2, 1, 0], [1, 2, 0], [0, 0, 1]], 3) == 2


def test_numerical_spot_checks() -> None:
    """Check sample displacements against all three exact upper bounds."""
    rng = np.random.default_rng(20261217)
    for n in (3, 6, 20, 200):
        mass = rng.integers(1, 40, n).tolist()
        grid = (rng.integers(-10000, 10000, (n, 3)) * 2).tolist()
        frame = dict(grid=grid, mass=mass, digits=4)
        result = evaluate(frame, propose(mass, grid), "direct", LIMIT)
        upper = np.array(
            [result["axes"][name]["upper_ticks"] / 10**12 for name in "ABC"]
        )
        initial = np.linalg.eigvalsh(inertia(mass, grid)[0])
        for _ in range(20):
            trial = np.asarray(grid) * 10 + rng.integers(-10, 11, (n, 3))
            final = np.linalg.eigvalsh(inertia(mass, trial.tolist())[0]) / 100
            assert np.all(np.abs(final / initial - 1) <= upper + 1e-12)
