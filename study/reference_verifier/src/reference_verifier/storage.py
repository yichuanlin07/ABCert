"""Storage models and exact trial coordinates in half-steps."""

from collections.abc import Iterator
from fractions import Fraction
from math import lcm

from .integer import AXES, Rows, dot

MODELS = ("direct", "truncate", "binary32", "unknown")
FRACTION = 100000
Trial = tuple[int, int, Rows, int]


class NoBinary32Preimage(ValueError):
    """No finite binary32 number rounds to a declared coordinate."""


def enclosing_radius(grid: Rows, model: str) -> Fraction:
    """Return a symmetric outer radius before any change of origin."""
    if model == "direct":
        return Fraction(1)
    if model == "truncate":
        return Fraction(2)
    if model == "binary32":
        peak = max(abs(v) for row in grid for v in row)
        return Fraction(2**24 + peak + 1, 2**24 - 1)
    raise ValueError("Unknown storage branch.")


def representable(target: Fraction) -> Fraction:
    """Choose a finite binary32 number near a rational value without hardware casts."""
    if not target:
        return Fraction(0)
    positive = abs(target)
    exponent = positive.numerator.bit_length() - positive.denominator.bit_length()
    if positive < Fraction(2) ** exponent:
        exponent -= 1
    # Normal spacing is 2^(e-23). The subnormal spacing is 2^-149.
    step = Fraction(2) ** max(-149, exponent - 23)
    largest = Fraction((2**24 - 1) * 2**104)
    rounded = min(round(positive / step) * step, largest)
    return -rounded if target < 0 else rounded


def binary32_options(component: int, digits: int) -> dict[int, Fraction]:
    """Construct feasible points whose first conversion is the identity."""
    units = 2 * 10**digits
    middle = representable(Fraction(component, units)) * units
    if abs(middle - component) > 1:
        raise NoBinary32Preimage("The decimal field has no binary32 preimage.")
    choices = {0: middle}
    for sign in (-1, 1):
        goal = (component + Fraction(sign * (FRACTION - 1), FRACTION)) / units
        value = representable(goal) * units
        if abs(value - component) >= 1:
            # Move inward by one local binary spacing. At a binade
            # boundary this can skip one representable interior point.
            magnitude = abs(value / units)
            exponent = (
                magnitude.numerator.bit_length() - magnitude.denominator.bit_length()
            )
            if magnitude < Fraction(2) ** exponent:
                exponent -= 1
            step = Fraction(2) ** max(-149, exponent - 23)
            value = representable(value / units - sign * step) * units
            if abs(value - component) >= 1:
                value = middle
        choices[sign] = value
    return choices


def truncation_options(component: int) -> dict[int, Fraction]:
    """Truncate toward zero, including the open two-sided cell at zero."""
    offset = Fraction(2 * (FRACTION - 1), FRACTION)
    return {
        0: Fraction(component),
        -1: component - (offset if component <= 0 else 0),
        1: component + (offset if component >= 0 else 0),
    }


def trials(
    grid: Rows, offsets: Rows, basis: Rows, model: str, digits: int
) -> Iterator[Trial]:
    """Check every decimal field immediately and generate trial points on demand."""
    if model == "direct":

        def options(value: int) -> dict[int, Fraction]:
            return {
                sign: value + Fraction(sign * (FRACTION - 1), FRACTION)
                for sign in (-1, 0, 1)
            }
    elif model == "truncate":
        options = truncation_options
    elif model == "binary32":

        def options(value: int) -> dict[int, Fraction]:
            return binary32_options(value, digits)
    else:
        raise ValueError("Unknown storage branch.")
    fields = [[options(v) for v in row] for row in grid]
    return _points(fields, offsets, basis)


def _points(
    fields: list[list[dict[int, Fraction]]], offsets: Rows, basis: Rows
) -> Iterator[Trial]:
    """Generate both directional trials for each axis using exact integer signs."""
    denominator = lcm(
        *(
            frac.denominator
            for atom in fields
            for choices in atom
            for frac in choices.values()
        )
    )
    for axis, vector in enumerate(basis):
        norm2 = dot(vector, vector)
        directions = []
        for row in offsets:
            projection = dot(vector, row)
            values = [row[k] * norm2 - projection * vector[k] for k in AXES]
            directions.append([(v > 0) - (v < 0) for v in values])
        for sign in (1, -1):
            point = [
                [int(atom[i][sign * direction[i]] * denominator) for i in AXES]
                for atom, direction in zip(fields, directions, strict=True)
            ]
            yield axis, sign, point, denominator
