"""Test the direct-rounding isotope-ratio entry point."""

import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def test_mass_bound_replay(tmp_path: Path) -> None:
    """Reject a different replacement mass even if the source bytes agree."""
    proof = tmp_path / "ratio.json"
    args = [
        "-m",
        "reference_verifier.ratio",
        str(ROOT / "examples/water.xyz"),
        "--digits",
        "4",
        "--atom",
        "2",
        "--mass",
    ]
    mass = "2.014101778"
    result = subprocess.run(
        [sys.executable, *args, mass, "--out", str(proof)],
        env=dict(os.environ, PYTHONPATH=str(ROOT / "src")),
        capture_output=True,
        text=True,
        check=True,
    )
    axes = json.loads(result.stdout)
    assert set(axes) == set("ABC")
    assert all(float(axis["upper_ppm"]) > 0 for axis in axes.values())
    for candidate in [mass, "2.014101779"]:
        replay = subprocess.run(
            [sys.executable, "-S", *args, candidate, "--verify", str(proof)],
            env=dict(os.environ, PYTHONPATH=str(ROOT / "src")),
            capture_output=True,
            text=True,
            check=False,
        )
        if candidate == mass:
            assert replay.returncode == 0
            assert json.loads(replay.stdout) == axes
        else:
            assert replay.returncode == 2 and "isotope" in replay.stderr
