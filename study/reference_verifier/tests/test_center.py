"""Check the truncation box at coordinate fields of both signs and at zero."""
from fractions import Fraction
from itertools import product

import numpy as np

from reference_verifier.integer import Bounds, TICKS, inertia
from reference_verifier.proof import evaluate, propose


def test_zero_component_and_signed_cell() -> None:
    """A zero field needs radius two. Check every corner of a three-atom box."""
    grid = [[0, -7000, 9000], [-200, 400, 0], [8000, -2000, -200]]
    mass = [16, 1, 2]
    basis = propose(mass, grid)
    answer = evaluate(dict(grid=grid, mass=mass, digits=4), basis, "truncate", Fraction(1,10000))
    cell = answer["branches"]["truncate"]["cell"]
    assert cell["center"] == [[0,-7001,9001],[-201,401,0],[8001,-2001,-201]]
    assert cell["widths"] == [[2,1,1],[1,1,2],[1,1,1]]
    assert cell["quadratic"] == 19 * (16*6 + 6 + 2*3)
    reference = np.linalg.eigvalsh(inertia(mass,grid)[0])
    shifted = Bounds.prepare(mass, grid, basis, truncation=True)
    assert shifted.moments == Bounds.prepare(mass, grid, basis).moments
    upper = np.array([shifted.ceiling(j,Fraction(1)) / TICKS for j in range(3)])
    for signs in product((-1,1),repeat=9):
        point = np.array(cell["center"]) + np.array(cell["widths"]) * np.reshape(signs,(3,3))
        actual = np.linalg.eigvalsh(inertia(mass,point.tolist())[0])
        assert np.all(abs(actual/reference - 1) <= upper+1e-12)
