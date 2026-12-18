"""Exact upper limits for a single isotope change in a direct decimal export.

Generate a record with a common coordinate displacement. Replay with Python -S.
"""
import argparse
import json
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path

from . import __version__
from .formats import read, unique_keys
from .integer import AXES, SCALE, TICKS, Rows, brackets, dot, eligible, inertia
from .proof import canonical, ppm, propose, save


def ceiling(value: F) -> int:
    """Round a rational number up."""
    return -(-value.numerator // value.denominator)


def sqrt_up(n: int) -> int:
    """Bound a nonnegative square root by an integer."""
    return 1 + isqrt(n - 1) if n else 0


@dataclass
class Axis:
    """Linear coefficients divided by a common denominator, plus proven margins."""
    coeff: list[int]
    denominator: int
    remainder: F | None
    independent: F


def linear(mass: list[int], grid: Rows, basis: Rows) -> list[Axis]:
    """Compute an exact Rayleigh linear part and a residual remainder for each axis."""
    if len(basis) != 3 or any(
        len(v) != 3 or all(t == 0 for t in v) or any(type(t) is not int for t in v)
        for v in basis
    ):
        raise ValueError("Supply three nonzero integer directions.")
    b, offsets = inertia(mass, grid)
    bounds = brackets(b)
    if not eligible(bounds):
        raise ValueError("Ratio calculation requires three positive, eligible file moments.")
    q = 3 * sum(mass) ** 2
    eta = q + 2 * sqrt_up(q * ceiling(F(bounds[2][1], SCALE)))
    result = []
    for j, u in enumerate(basis):
        norm = dot(u, u)
        bu = [dot(row, u) for row in b]
        d = dot(bu, u)
        rayleigh = F(d, norm)
        coeff = []
        for m, p in zip(mass, offsets, strict=True):
            projection = dot(p, u)
            coeff.extend(2 * m * (p[k] * norm - projection * u[k]) for k in AXES)
        low, high = [F(n, SCALE) for n in bounds[j]]
        distances = []
        if j > 0:
            distances.append(rayleigh - F(bounds[j - 1][1], SCALE))
        if j < 2:
            distances.append(F(bounds[j + 1][0], SCALE) - rayleigh)
        separated = min(distances) - 2 * eta
        deviation = max(abs(rayleigh - low), abs(rayleigh - high))
        singular = F(q + 2 * sqrt_up(q * ceiling(high)), 1) / low
        remainder = None
        if separated > 0:
            residue_sq = F(dot(bu, bu), norm) - rayleigh**2
            residue = sqrt_up(ceiling(residue_sq)) + eta
            penalty = residue**2 / separated
            slope = F(sum(map(abs, coeff)), d)
            remainder = (q + penalty + deviation * (1 + slope)) / low
        result.append(Axis(coeff, d, remainder, singular))
    return result


def joint(parent: Axis, changed: Axis) -> tuple[F, F, str, list[int]]:
    """Subtract derivatives before taking absolute values, then bound the quotient."""
    if parent.independent >= 1 or changed.independent >= 1:
        raise ValueError("The singular-value bounds do not establish positive moments.")
    numerator = [
        b * parent.denominator - a * changed.denominator
        for a, b in zip(parent.coeff, changed.coeff, strict=True)
    ]
    signs = [(x > 0) - (x < 0) for x in numerator]
    linear_part = F(sum(map(abs, numerator)), parent.denominator * changed.denominator)
    value = parent.independent + changed.independent
    method = "singular"
    if parent.remainder is not None and changed.remainder is not None:
        shared = linear_part + parent.remainder + changed.remainder
        if shared < value:
            value = shared
            method = "joint"
    return linear_part, value / (1 - parent.independent), method, signs


def substitute(data: dict, atom: int, target: F) -> list[int]:
    """Set a one-based isotope mass without rounding the remaining masses."""
    if type(atom) is not int or not 1 <= atom <= len(data["mass"]) or target <= 0:
        raise ValueError("Provide a valid one-based atom number and a positive mass.")
    scale = lcm(data["mass_denominator"], target.denominator)
    mass = [m * (scale // data["mass_denominator"]) for m in data["mass"]]
    mass[atom - 1] = int(scale * target)
    return mass


def certificate(data: dict, atom: int, target: F, directions: list[Rows] | None = None) -> dict:
    """Generate or replay three exact upper bounds for the substituted-to-parent ratio."""
    grid = data["grid"]
    masses = [data["mass"], substitute(data, atom, target)]
    if directions is None:
        directions = [propose(m, grid) for m in masses]
    parent, changed = [linear(m, grid, u) for m, u in zip(masses, directions, strict=True)]
    axes = {}
    for name, a, b in zip("ABC", parent, changed, strict=True):
        slope, upper, method, _ = joint(a, b)
        axes[name] = dict(method=method, upper_ppm=ppm(ceiling(upper * TICKS)),
                          linear_numerator=slope.numerator, linear_denominator=slope.denominator)
    return dict(version=__version__, model="direct", input=data, atom=atom, target=str(target),
                directions=directions, axes=axes)


def main() -> None:
    """Require the source file, effective precision, replacement site and mass on replay."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--digits", type=int, required=True)
    parser.add_argument("--atom", type=int, required=True)
    parser.add_argument("--mass", type=F, required=True)
    parser.add_argument("--masses", type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--out", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    try:
        data = read(args.file, args.digits, args.masses)
        if args.verify:
            import hashlib
            record = json.loads(args.verify.read_bytes(), object_pairs_hook=unique_keys)
            proof = certificate(data, args.atom, args.mass, record["payload"]["directions"])
            expected = dict(payload=proof, sha256=hashlib.sha256(canonical(proof)).hexdigest())
            if canonical(record) != canonical(expected):
                raise ValueError("The source, isotope or proof differs from the supplied record.")
        else:
            proof = certificate(data, args.atom, args.mass)
            save(proof, args.out)
        print(json.dumps(proof["axes"]))
    except (KeyError, OSError, TypeError, ValueError, ArithmeticError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
