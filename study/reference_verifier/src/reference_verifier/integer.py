"""Self-contained exact Rayleigh comparisons. No numerical library is required."""

from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction

AXES = range(3)
Vector = list[int]
Rows = list[Vector]
Bracket = tuple[int, int]
SHIFT = 64
SCALE = 1 << SHIFT
TICKS = 10**12


def dot(left: Vector, right: Vector) -> int:
    """Return the exact inner product of two 3-vectors."""
    return sum(a * b for a, b in zip(left, right, strict=True))


def matrix(entry: Callable[[int, int], int]) -> Rows:
    """Build a three by three matrix from indexed entries."""
    return [[entry(j, k) for k in AXES] for j in AXES]


def positive_definite(tensor: Rows) -> bool:
    """Use leading principal minors of a symmetric matrix of order one to three."""
    if tensor[0][0] <= 0:
        return False
    if len(tensor) > 1 and tensor[0][0] * tensor[1][1] <= tensor[0][1] ** 2:
        return False
    if len(tensor) < 3:
        return True
    (a, b, c), (_, d, e), (_, _, f) = tensor
    return a * d * f + 2 * b * c * e - a * e**2 - d * c**2 - f * b**2 > 0


def inertia(mass: Vector, positions: Rows) -> tuple[Rows, Rows]:
    """Return the centered tensor and offsets, both multiplied by total mass."""
    total = sum(mass)
    sums = [sum(w * r[k] for w, r in zip(mass, positions, strict=True)) for k in AXES]
    offsets = [[total * row[k] - sums[k] for k in AXES] for row in positions]
    second = matrix(
        lambda j, k: sum(
            w * r[j] * v[k] for w, r, v in zip(mass, positions, offsets, strict=True)
        )
    )
    trace = sum(second[j][j] for j in AXES)
    return matrix(lambda j, k: (trace if j == k else 0) - second[j][k]), offsets


def count_below(tensor: Rows, point: int) -> int:
    """Count eigenvalues strictly below point, with multiplicity.

    det(t I + tensor - point I) has only real roots. Discard zero
    coefficients. Descartes gives upper bounds on both nonzero sign
    counts via variations at t and -t. A degree gap k contributes one
    variation in total for odd k or at most two for even k. The sum
    cannot exceed the degree after removing zero roots. All remaining
    roots are real, so both bounds are exact.
    """
    a, b, c = (tensor[j][j] - point for j in AXES)
    u, v, w = tensor[0][1], tensor[0][2], tensor[1][2]
    coefficients = (
        1,
        a + b + c,
        a * b + b * c + a * c - u * u - v * v - w * w,
        a * b * c + 2 * u * v * w - a * w * w - b * v * v - c * u * u,
    )
    signs = [value > 0 for value in coefficients if value]
    return sum(left != right for left, right in zip(signs, signs[1:]))


def brackets(tensor: Rows) -> list[Bracket]:
    """Bracket the three ordered nonnegative moments in units of 2**-64."""
    scaled = [[val * SCALE for val in row] for row in tensor]
    result = []
    for j in AXES:
        low = 0
        high = 1 + sum(scaled[i][i] for i in AXES)
        while high - low > 1:
            mid = (high + low) // 2
            if count_below(scaled, mid) <= j:
                low = mid
            else:
                high = mid
        result.append((low, high))
    return result


def eligible(intervals: list[Bracket]) -> bool:
    """Require the smallest/largest moment ratio to exceed one part per billion."""
    return intervals[0][0] * 10**9 > intervals[-1][1]


@dataclass
class Bounds:
    """Integer matrices shared by every tolerance test on the same geometry."""

    total: int
    gram: Rows
    projected: Rows
    linear: Rows
    moments: list[Bracket]
    cell_quadratic: int | None = None

    @classmethod
    def prepare(
        cls,
        mass: Vector,
        grid: Rows,
        basis: Rows,
        *,
        truncation: bool = False,
    ) -> "Bounds":
        """Keep the denominator at the file and expand at the cell center."""
        tensor, offsets = inertia(mass, grid)
        file_moments = brackets(tensor)
        widths = [[1, 1, 1] for _ in mass]
        quadratic = None
        if truncation:
            # A zero field has a two-sided preimage in the absence of signed zeros.
            center = [[y + (y > 0) - (y < 0) for y in row] for row in grid]
            widths = [[1 if y else 2 for y in row] for row in grid]
            # The tensor at the center includes the exact shift from the file.
            tensor, offsets = inertia(mass, center)
            quadratic = sum(mass) * sum(
                w * dot(width, width) for w, width in zip(mass, widths, strict=True)
            )
        gram = matrix(lambda j, k: dot(basis[j], basis[k]))
        if not positive_definite(gram):
            raise ValueError("The basis must have full rank.")
        projected = matrix(
            lambda j, k: dot(basis[j], [dot(row, basis[k]) for row in tensor])
        )
        components = [[dot(row, vector) for vector in basis] for row in offsets]

        def radius(j: int, k: int) -> int:
            return sum(
                w
                * sum(
                    width[i] * abs(
                        2 * offset[i] * gram[j][k]
                        - component[j] * basis[k][i]
                        - component[k] * basis[j][i]
                    )
                    for i in AXES
                )
                for w, offset, component, width in zip(
                    mass, offsets, components, widths, strict=True
                )
            )

        return cls(sum(mass), gram, projected, matrix(radius), file_moments, quadratic)

    def proves(self, axis: int, radius: Fraction, tolerance: Fraction) -> bool:
        """Test a singular-value bound, then the two projected comparisons."""
        low, high = self.moments[axis]
        num, den = tolerance.as_integer_ratio()
        r, s = radius.as_integer_ratio()
        quadratic = 3 * self.total**2 * r * r * SCALE
        shifted = self.cell_quadratic is not None
        if shifted:
            if radius != 1:
                raise ValueError("Truncation radii are included in the cell coefficients.")
            quadratic = self.cell_quadratic * SCALE
        # The singular-value shortcut below applies only at the file origin.
        # 2 sqrt(v) + v <= tau iff tau >= v and (tau-v)^2 >= 4v.
        divisor = low * s * s
        gap = num * divisor - den * quadratic
        if not shifted and gap >= 0 and gap * gap >= 4 * quadratic * divisor * den * den:
            return True
        for upper in (True, False):
            # The lower side can use 2 sqrt(v) - v for v <= 1 even
            # if only the projected upper comparison succeeds.
            if not upper and (
                num >= den
                or (
                    not shifted and quadratic <= divisor
                    and (num * divisor + den * quadratic) ** 2
                    >= 4 * quadratic * divisor * den * den
                )
            ):
                continue
            indices = range(axis + 1) if upper else range(axis, 3)
            test = []
            for j in indices:
                row = []
                for k in indices:
                    gram = self.gram[j][k]
                    value = den * SCALE * s * s * self.projected[j][k]
                    if upper:
                        margin = (
                            (den + num) * low * s * s - den * quadratic
                        ) * gram - value
                    else:
                        margin = value - (den - num) * high * s * s * gram
                    diagonal_or_penalty = margin if j == k else -abs(margin)
                    row.append(
                        diagonal_or_penalty - den * SCALE * r * s * self.linear[j][k]
                    )
                test.append(row)
            if not positive_definite(test):
                return False
        return True

    def ceiling(self, axis: int, radius: Fraction) -> int:
        """Find a proven ceiling on the 10^-12 relative grid by exact bisection."""
        low = 0
        high = TICKS // 10000
        while not self.proves(axis, radius, Fraction(high, TICKS)):
            low = high
            high *= 2
        while high - low > 1:
            mid = (high + low) // 2
            if self.proves(axis, radius, Fraction(mid, TICKS)):
                high = mid
            else:
                low = mid
        return high


def lower(file: Bracket, candidate: Bracket, denominator: int) -> Fraction:
    """Return a rigorous lower bound on the error of one rational trial."""
    a, b = file
    c, d = candidate
    return max(
        Fraction(0),
        Fraction(c, b * denominator**2) - 1,
        1 - Fraction(d, a * denominator**2),
    )
