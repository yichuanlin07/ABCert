"""Check ordered transverse constants near and at a repeated root."""

from fractions import Fraction
from pathlib import Path

import pytest

from reference_verifier.formats import read
from reference_verifier.proof import evaluate, propose, report, save, verify
from reference_verifier.storage import MODELS

LIMIT = Fraction(1, 10000)


def replay(tmp_path: Path, text: str, digits: int, model: str) -> dict:
    """Read the synthetic XYZ, issue a proof and recheck it against the source."""
    path = tmp_path / "m.xyz"
    path.write_text(text, "ascii")
    data = read(path, digits)
    result = evaluate(data, propose(data["mass"], data["grid"]), model, LIMIT)
    proof = tmp_path / "proof.json"
    save(result, proof)
    assert verify(proof, model, LIMIT, read(path, digits)) == result
    return report(result, proof, "test")


@pytest.mark.parametrize("digits,expected", [(4, "counterexample"), (6, "certain")])
def test_diatomic_known_maximum(tmp_path: Path, digits: int, expected: str) -> None:
    """Both nonzero moments are proportional to the squared bond length."""
    result = replay(tmp_path, "2\nSynthetic\nH -0.5 0 0\nH 0.5 0 0\n", digits, "direct")
    assert result["assessed_constants"] == "BC"
    assert result["status"] == expected
    assert result["axes"]["A"] == dict(
        status="not_applicable", trial_ppm=None, upper_ppm=None
    )
    step = Fraction(1, 10**digits)
    maximum = 10**6 * (2 * step + 3 * step**2)
    for key in "BC":
        axis = result["axes"][key]
        assert axis["status"] == expected
        assert 0 < Fraction(axis["trial_ppm"]) <= maximum <= Fraction(axis["upper_ppm"])


@pytest.mark.parametrize("model", MODELS)
@pytest.mark.parametrize("bend", ["0", "0.000001"])
def test_linear_or_nearly_linear(tmp_path: Path, model: str, bend: str) -> None:
    """A small transverse bend does not justify a bound for A."""
    text = f"3\nSynthetic\nO -1.2 0 0\nC 0 {bend} 0\nO 1.2 0 0\n"
    result = replay(tmp_path, text, 6, model)
    assert result["status"] == "certain"
    assert result["assessed_constants"] == "BC"
    assert result["reason"] == "transverse_only"
    assert result["axes"]["A"]["status"] == "not_applicable"


def test_insufficient_gap(tmp_path: Path) -> None:
    """This cell permits coincident atoms, so even the second moment can vanish."""
    result = replay(tmp_path, "2\nSynthetic\nH 0 0 0\nH 1 0 0\n", 0, "direct")
    assert result["status"] == "undetermined"
    assert result["assessed_constants"] is None
    assert result["reason"] == "unproven_transverse_gap"
    assert all(axis["upper_ppm"] is None for axis in result["axes"].values())


@pytest.mark.parametrize(
    "x,expected", [("20000000.75", "counterexample"), ("20000000.02", "undetermined")]
)
def test_preimage_before_gap(tmp_path: Path, x: str, expected: str) -> None:
    """Exclude an impossible binary32 model before comparing the transverse gap."""
    text = f"2\nSynthetic\nH 20000000.01 0 0\nH {x} 0 0\n"
    with pytest.raises(ValueError, match="no binary32 preimage"):
        replay(tmp_path, text, 2, "binary32")
    result = replay(tmp_path, text, 2, "unknown")
    assert result["infeasible"] == ["binary32"]
    assert result["status"] == expected
    if expected == "undetermined":
        assert result["reason"] == "unproven_transverse_gap"
        assert result["branches"] == {}
    else:
        assert result["assessed_constants"] == "BC"
        assert result["branches"] == {"direct": expected, "truncate": expected}
