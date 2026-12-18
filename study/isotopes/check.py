"""Recheck selected assignments and ratios by pairwise inertia at 75 decimal digits."""
import csv
import json
from fractions import Fraction as F
from itertools import permutations

import mpmath as mp

from axes import (AXES, HERE, INPUTS, ROOT, code, digest, formats,
                  now, ratio, read_tasks, save)
from review import get_rows, key

mp.mp.dps = 75
ABC = (0, 1, 2)


def floating(x):
    x = F(x)
    return mp.mpf(x.numerator) / x.denominator


def solve(masses, xyz):
    """Use pairwise displacements to build the inertia independently of the verifier."""
    x = [[floating(t) for t in v] for v in xyz]
    z = mp.zeros(3)
    for i in range(len(x)):
        for j in range(i):
            w = masses[i] * masses[j]
            v = [a - b for a, b in zip(x[i], x[j], strict=True)]
            for p in AXES:
                for q in AXES:
                    z[p, q] += v[p] * v[q] * w
    z /= sum(masses)
    return mp.eigsy(mp.eye(3)*sum(z[i,i] for i in AXES) - z)


class Axes:
    def __init__(self, weights, points):
        (self.a, x), (self.b, y) = [solve(row, points) for row in weights]
        c = x.T*y
        scores = sorted((sum(c[j,p[j]]**2 for j in ABC),p) for p in permutations(ABC))
        self.order = scores[-1][1]
        self.margin = scores[-1][0] - scores[-2][0]
        assert self.margin > 0

    def compare(self, ref, order):
        # The isotope-dependent mass scale is constant in both file and reference ratios.
        return max(abs((self.a[j]/self.b[k]) / (ref.a[j]/ref.b[k]) - 1) for j,k in enumerate(order))


def moved(grid, a, b, p, t):
    trial = int(t)
    changes = ratio.joint(a[trial%3], b[p[trial%3]])[-1]
    direction = 1 if trial < 3 else -1
    return [[v + direction*F(99999,100000)*changes[3*i+j] for j,v in enumerate(row)]
            for i,row in enumerate(grid)]


def verify(r, task, witness):
    _, elems, origins, _, target = task
    grid = [[2*round(F(x)*10000) for x in row] for row in origins]
    q = [[20000*F(x) for x in row] for row in origins]
    assert all(abs(a-b)<=1 for u,v in zip(grid,q) for a,b in zip(u,v))
    site = int(r["site"])
    ma, den = formats.mass_list(elems, None)
    mb = ratio.substitute(dict(mass=ma, mass_denominator=den), site, target[elems[site-1]])
    weights = (ma, mb)
    ref, file = Axes(weights, q), Axes(weights, grid)
    a, b = [ratio.linear(w, grid, ratio.propose(w, grid)) for w in weights]
    usual = Axes(weights, moved(grid, a, b, ABC, r["trial_index"]))
    old = file.compare(usual, ABC)
    assert abs(old-floating(r["ordered_lower"])) < mp.mpf('1e-22')
    assert old <= floating(r["ordered_upper"])
    assert abs(file.compare(ref, ABC)*10**6 - floating(r["actual_ppm"])) < mp.mpf('0.00001')
    if witness is not None:
        assert old > mp.mpf('0.0001')
        assert [code(item.order) for item in (ref, file, usual)] == [witness[k] for k in ("reference","file","trial")]
    tests = [ref, file, usual]
    trial = None
    matched = None
    if r["stable"]=="True":
        matched = file.compare(ref, file.order)
        assert code(file.order) == r["assignment"]
        assert matched <= floating(r["matched_upper"])
        assert abs(matched*10**6 - floating(r["matched_actual_ppm"])) < mp.mpf('0.00001')
        if r["matched_trial_index"].startswith("matched-"):
            t = r["matched_trial_index"].split("-")[-1]
            trial = Axes(weights, moved(grid, a, b, file.order, t))
            tests.append(trial)
        else:
            trial = usual
        assert all(c.order == file.order for c in tests)
        candidate = file.compare(trial, file.order)
        assert abs(candidate-floating(r["matched_lower"])) < mp.mpf('1e-22')
        assert candidate <= floating(r["matched_upper"])
    return dict(source=r["source"],id=r["id"],site=r["site"],isotope=r["isotope"],
                stable=r["stable"],ordered_witness=witness is not None,
                ordered_trial_ppm=mp.nstr(old*10**6, 22), reference=code(ref.order), file=code(file.order),
                trial=code(usual.order), scores_gap_min=mp.nstr(min(a.margin for a in tests), 22),
                matched_error_ppm=mp.nstr(matched*10**6,22) if trial is not None else None,
                matched_trial_ppm=mp.nstr(candidate*10**6,22) if trial is not None else None)


def main():
    started = now()
    paths = [*INPUTS, HERE / "ratios.csv", HERE / "witnesses.csv", HERE / "review.py", HERE / "check.py"]
    selected = {key(r): r for r in get_rows("witnesses.csv")}
    test = []
    with (HERE / "ratios.csv").open(encoding="utf8", newline="") as stream:
        for r in csv.DictReader(stream):
            if key(r) in selected or (r["stable"]=="True" and r["assignment"]!="ABC"):
                test.append(r)
    groups = {task[0]: task for task in read_tasks()}
    checks = [verify(r, groups[(r["source"], r["id"])], selected.get(key(r))) for r in test]
    assert len(checks) == 44 + 51 - 12
    save("check.csv", checks)
    summary = dict(start=started, finish=now(), seed=None, mpmath=mp.__version__, digits=mp.mp.dps,
                   software="0.1.0rc1", ordered_witnesses=len(selected),
                   stable_nonidentity=sum(r["stable"]=="True" and r["file"]!="ABC" for r in checks),
                   unique_checks=len(checks), overlap_mismatches=0, upper_limit_failures=0,
                   input_sha256={p.relative_to(ROOT.parent).as_posix():digest(p) for p in paths},
                   output_sha256={"check.csv":digest(HERE / "check.csv")})
    (HERE / "check.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n","utf8")
    print(summary["unique_checks"], "checks complete.")


if __name__ == "__main__":
    main()
