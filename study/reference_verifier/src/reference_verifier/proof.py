"""Generate and replay a proof for the worst relative error of each ordered constant."""

import hashlib
import json
from collections.abc import Iterator
from fractions import Fraction
from pathlib import Path

from . import __version__
from .formats import Record, unique_keys
from .integer import (
    AXES,
    SCALE,
    TICKS,
    Bounds,
    Rows,
    brackets,
    eligible,
    inertia,
    lower,
)
from .storage import MODELS, NoBinary32Preimage, Trial, enclosing_radius, trials

NAMES = "ABC"


def propose(mass: list[int], grid: Rows) -> Rows:
    """Use floating point only to suggest independent trial directions."""
    import numpy as np

    weight = np.array(mass, dtype=float)
    weight /= weight.sum()
    relative = np.array(
        [[a - b for a, b in zip(row, grid[0], strict=True)] for row in grid],
        dtype=float,
    )
    relative -= weight @ relative
    second = relative.T @ (weight[:, None] * relative)
    _, vectors = np.linalg.eigh(np.eye(3) * second.trace() - second)
    return np.rint(vectors.T * 10**12).astype(np.int64).tolist()


def classify(states: list[str]) -> str:
    """A single witness refutes a universal claim. Every case must pass to certify."""
    if "counterexample" in states:
        return "counterexample"
    if all(state == "certain" for state in states):
        return "certain"
    return "undetermined"


def transverse_gap(bounds: Bounds, radius: Fraction) -> bool:
    """Prove the two larger moments stay positive and separated from the first.

    Use the singular-value perturbation norm W sqrt(3) r in grid units.
    A strict gap of more than twice that norm suffices. Compare the two
    sides by squaring only nonnegative quantities, with scaled brackets.
    """
    square = 3 * bounds.total**2 * radius**2 * SCALE
    first_upper = bounds.moments[0][1]
    second_lower = bounds.moments[1][0]
    gap = second_lower - first_upper - 4 * square
    return gap > 0 and gap**2 > 16 * square * first_upper


def branch(
    data: Record,
    basis: Rows,
    bounds: Bounds,
    points: Iterator[Trial],
    model: str,
    limit: Fraction,
    active: range = AXES,
) -> Record:
    """Check each trial and compute both outward endpoints for a single model."""
    radius = enclosing_radius(data["grid"], model)
    centered = None
    if model == "truncate":
        centered = Bounds.prepare(data["mass"], data["grid"], basis, truncation=True)
    best = [Fraction(0) for _ in AXES]
    witness = [None, None, None]
    for axis, sign, point, denominator in points:
        tensor, _ = inertia(data["mass"], point)
        candidate = brackets(tensor)
        if active == AXES and not eligible(candidate):
            continue
        for j in active:
            error = lower(bounds.moments[j], candidate[j], denominator)
            if error > best[j]:
                best[j] = error
                witness[j] = dict(
                    direction=NAMES[axis],
                    sign=sign,
                    grid_numerator=point,
                    grid_denominator=denominator,
                )
    axes = {}
    for j in active:
        name = NAMES[j]
        upper = bounds.ceiling(j, radius)
        lower_ticks = int(best[j] * TICKS)
        certain = bounds.proves(j, radius, limit)
        if centered is not None:
            upper = min(upper, centered.ceiling(j, Fraction(1)))
            certain = certain or centered.proves(j, Fraction(1), limit)
        if lower_ticks > upper or (certain and best[j] > limit):
            raise ArithmeticError("Contradictory bounds.")
        status = (
            "certain"
            if certain
            else "counterexample"
            if best[j] > limit
            else "undetermined"
        )
        axes[name] = dict(
            trial_floor_ticks=lower_ticks,
            upper_ticks=upper,
            status=status,
            witness=witness[j],
        )
    result = dict(radius=list(radius.as_integer_ratio()), axes=axes)
    if centered is not None:
        result["cell"] = dict(
            center=[[y + (y > 0) - (y < 0) for y in row] for row in data["grid"]],
            widths=[[1 if y else 2 for y in row] for row in data["grid"]],
            quadratic=centered.cell_quadratic,
        )
    return result


def evaluate(data: Record, basis: Rows, model: str, limit: Fraction) -> Record:
    """Evaluate all comparisons using integer or rational arithmetic only."""
    if model not in MODELS or not 0 < limit < 1:
        raise ValueError("Invalid model or tolerance.")
    if len(basis) != 3 or any(
        len(v) != 3 or any(type(t) != int for t in v) for v in basis
    ):
        raise ValueError("Invalid integer basis.")
    grid = data["grid"]
    mass = data["mass"]
    if (
        type(data["digits"]) != int
        or not 0 <= data["digits"] <= 10
        or len(grid) < 2
        or len(mass) != len(grid)
        or type(data.get("mass_denominator", 1)) != int
        or data.get("mass_denominator", 1) <= 0
        or any(type(m) != int or m <= 0 for m in mass)
        or any(
            len(row) != 3 or any(type(v) != int or v % 2 for v in row) for row in grid
        )
    ):
        raise ValueError("Invalid embedded grid or masses.")
    base = dict(
        version=__version__,
        input=data,
        model=model,
        tolerance=list(limit.as_integer_ratio()),
        basis=basis,
        ticks_per_unit=TICKS,
    )
    bounds = Bounds.prepare(mass, grid, basis)
    active = AXES if eligible(bounds.moments) else range(1, 3)
    _, offsets = inertia(mass, grid)
    feasible = {}
    omitted = []
    for choice in MODELS[:3] if model == "unknown" else [model]:
        try:
            feasible[choice] = trials(grid, offsets, basis, choice, data["digits"])
        except NoBinary32Preimage:
            if model != "unknown":
                raise
            omitted.append(choice)
    if active != AXES and not transverse_gap(
        bounds, max(enclosing_radius(grid, name) for name in feasible)
    ):
        if omitted:
            base["infeasible"] = omitted
        return dict(
            **base,
            reason="unproven_transverse_gap",
            branches={},
            status="undetermined",
            axes={
                k: dict(status="undetermined", trial_floor_ticks=None, upper_ticks=None)
                for k in NAMES
            },
        )
    if active != AXES:
        base.update(assessed_constants="BC", reason="transverse_only")
    branches = {
        choice: branch(data, basis, bounds, points, choice, limit, active)
        for choice, points in feasible.items()
    }
    combined = {}
    for j in active:
        name = NAMES[j]
        cases = [record["axes"][name] for record in branches.values()]
        combined[name] = dict(
            status=classify([item["status"] for item in cases]),
            trial_floor_ticks=max(item["trial_floor_ticks"] for item in cases),
            upper_ticks=max(item["upper_ticks"] for item in cases),
        )
    status = classify([item["status"] for item in combined.values()])
    if active != AXES:
        combined = {
            "A": dict(
                status="not_applicable", trial_floor_ticks=None, upper_ticks=None
            ),
            **combined,
        }
    return dict(
        **base,
        branches=branches,
        infeasible=omitted,
        axes=combined,
        status=status,
    )


def canonical(record: Record) -> bytes:
    """Serialize one proof unambiguously for an accidental-corruption check."""
    return json.dumps(
        record, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("ascii")


def save(record: Record, path: Path) -> None:
    """Create a new proof. Never replace the source file or an earlier proof."""
    wrapper = dict(payload=record, sha256=hashlib.sha256(canonical(record)).hexdigest())
    with path.open("x", encoding="utf8") as stream:
        json.dump(wrapper, stream, indent=2, allow_nan=False)
        stream.write("\n")


def verify(
    path: Path, model: str, limit: Fraction, expected: Record | None = None
) -> Record:
    """Replay every integer comparison. Supply expected to bind the file and settings."""
    wrapper = json.loads(path.read_bytes(), object_pairs_hook=unique_keys)
    record = wrapper["payload"]
    serialized = canonical(record)
    if (
        set(wrapper) != {"payload", "sha256"}
        or hashlib.sha256(serialized).hexdigest() != wrapper["sha256"]
    ):
        raise ValueError("Certificate checksum mismatch.")
    if (
        model != record["model"]
        or list(limit.as_integer_ratio()) != record["tolerance"]
    ):
        raise ValueError("Model or tolerance mismatch.")
    if expected is not None and canonical(expected) != canonical(record["input"]):
        raise ValueError("Source, digits, format or isotope masses disagree.")
    checked = evaluate(record["input"], record["basis"], model, limit)
    if canonical(checked) != serialized:
        raise ValueError("Proof does not reproduce the supplied result.")
    return checked


def ppm(ticks: int | None) -> str | None:
    """Format fixed decimal parts per million without inward conversion error."""
    if ticks is None:
        return None
    whole, remainder = divmod(ticks, 10**6)
    return f"{whole}.{remainder:06d}"


def report(result: Record, path: Path | None, scope: str) -> Record:
    """Build a compact machine-readable result with exact decimal endpoints."""
    axes = {
        key: dict(
            status=axis["status"],
            trial_ppm=ppm(axis["trial_floor_ticks"]),
            upper_ppm=ppm(axis["upper_ticks"]),
        )
        for key, axis in result["axes"].items()
    }
    return dict(
        status=result["status"],
        assessed_constants=result.get(
            "assessed_constants", "ABC" if result["branches"] else None
        ),
        orientation=result["input"].get("orientation"),
        model=result["model"],
        digits=result["input"]["digits"],
        relative_tolerance=result["tolerance"],
        scope=scope,
        reason=result.get("reason"),
        certificate=str(path) if path else None,
        axes=axes,
        branches={
            key: classify([axis["status"] for axis in b["axes"].values()])
            for key, b in result["branches"].items()
        },
        infeasible=result.get("infeasible", []),
    )
