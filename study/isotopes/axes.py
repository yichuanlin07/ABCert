"""Ordered and direction-matched ratios. This script imports the unchanged local candidate."""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp
import argparse
import csv
import datetime
import hashlib
import itertools
import json
import math
import os
import sys
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = _sp.STUDY_ROOT
DATA = _sp.STUDY_ROOT / "derived"
SOFTWARE = _sp.REFERENCE_VERIFIER_SRC / 'reference_verifier'
PROVENANCE = {"NCI": DATA / "nci.json", "Lee": DATA / "gaussian.json", "QM9": DATA / "archive_pairs.json"}
TIER = BASE / "isotopes/sites.csv"
OLD = BASE / "isotopes/summary.json"
INPUTS = [Path(__file__).resolve(), OLD, TIER, *PROVENANCE.values(),
          *sorted(SOFTWARE.glob("*.py")), SOFTWARE / "masses.json"]
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
sys.dont_write_bytecode = True
sys.path.insert(0, str(SOFTWARE.parent))
import numpy as np
from reference_verifier import __version__, formats, ratio
from reference_verifier.integer import SCALE, TICKS, AXES, dot, inertia, brackets

ORDER = tuple(AXES)
ORDERS = list(itertools.permutations(ORDER))
LABELS = {"H": "D", "C": "13C", "N": "15N", "O": "18O"}
LEVELS = (1, 10, 100)
STATES = ("certain", "counterexample", "undetermined")
MILLION = 10**6


def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(name, records):
    with (HERE/name).open("w", newline="", encoding="utf8") as file:
        writer = csv.DictWriter(file, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def matrix(masses, points):
    tensor = inertia(masses, points)[0]
    return tensor, brackets(tensor)


class Directions:
    """Exact sin-angle bound from an integer trial vector to the corresponding eigenspace."""
    def __init__(self, masses, points, moving):
        self.tensor, self.cells = matrix(masses, points)
        self.basis = ratio.propose(masses, points)
        self.norm = [dot(u, u) for u in self.basis]
        self.fixed_error = []
        self.error = []
        q = 3 * sum(masses)**2
        eta = q + 2 * ratio.sqrt_up(q * ratio.ceiling(F(self.cells[2][1], SCALE))) if moving else 0
        for j, u in enumerate(self.basis):
            bu = [dot(row, u) for row in self.tensor]
            r = F(dot(u, bu), self.norm[j])
            residual = ratio.sqrt_up(ratio.ceiling(F(dot(bu, bu), self.norm[j]) - r**2))
            distances = [max(F(lo, SCALE) - r, r - F(hi, SCALE)) for k, (lo, hi)
                         in enumerate(self.cells) if k != j]
            gap = min(distances)
            self.fixed_error.append(F(residual)/gap if gap > residual else F(1))
            self.error.append((residual + eta)/(gap - eta) if gap > residual + 2 * eta else F(1))


def pair(a, b, moving=False):
    """Certify the unique assignment by cancelling shared terms between rival scores."""
    overlaps = [[F(dot(a.basis[j], b.basis[k])**2, a.norm[j]*b.norm[k]) for k in AXES] for j in AXES]
    scores = [sum(overlaps[j][p[j]] for j in AXES) for p in ORDERS]
    best = ORDERS[scores.index(max(scores))]
    da = a.error if moving else a.fixed_error
    db = b.error if moving else b.fixed_error
    # Unique principal axes are required even for the chosen permutation.
    if max(*da, *db) >= 1:
        return best, None, overlaps
    margins = []
    for p, score in zip(ORDERS, scores):
        if p == best:
            continue
        cost = 2 * sum(da[j] + db[best[j]] for j in AXES if p[j] != best[j])
        margins.append(max(scores) - score - cost)
    return best, min(margins), overlaps


def code(p):
    return "".join("ABC"[k] for k in p)


def classify(low, upper, tolerance):
    if upper <= F(tolerance, MILLION):
        return "certain"
    if low > F(tolerance, MILLION):
        return "counterexample"
    return "undetermined"


def shifts(ma, mb, grid, joint, index):
    signs = joint[index % 3][-1]
    step = 99999 if index < 3 else -99999
    frame = [[v * 100000 + signs[3*i+j]*step for j, v in enumerate(row)] for i, row in enumerate(grid)]
    assert all(abs(t-100000*s) < 100000 for a, b in zip(frame, grid) for t, s in zip(a, b))
    return frame, matrix(ma, frame)[1], matrix(mb, frame)[1]


def interval(a0, b0, ax, bx, p):
    """Bound each signed relative ratio error by exact rational endpoints."""
    result = []
    for j, k in enumerate(p):
        l, h = a0[j]
        m, n = b0[k]
        v, w = ax[j]
        x, y = bx[k]
        result.append((F(x*l, w*n)-1, F(y*h, v*m)-1))
    return result


def lower(bounds):
    return max(max(F(0), left, -right) for left, right in bounds)


def max_error(bounds):
    return max(max(-left, right) for left, right in bounds)


def read_tasks():
    target = {k: F(v) for k, v in json.loads(OLD.read_bytes())["masses"].items()}
    groups = defaultdict(list)
    with TIER.open(encoding="utf8", newline="") as file:
        for row in csv.DictReader(file):
            groups[(row['source'], row['id'])].append(row)
    jobs = []
    for source, path in PROVENANCE.items():
        raw = json.loads(path.read_bytes(), parse_float=float if source == "NCI" else F)
        for record in raw:
            key = (source, str(record["id"]))
            if key in groups:
                jobs.append((key, record["atoms"], record["origin"], groups.pop(key), target))
    assert not groups and len(jobs) == 2618
    return jobs


def fields(p, joint, trial, ma, mb, grid, a0, b0, stored_trial=None):
    upper = max(item[1] for item in joint)
    if stored_trial is None:
        stored_trial = shifts(ma, mb, grid, joint, trial)
    frame, ax, bx = stored_trial
    bounds = interval(a0, b0, ax, bx, p)
    low = lower(bounds)
    assert low <= upper and max_error(bounds) <= upper
    return upper, low, (frame, ax, bx), bounds


def resolve_task(task):
    key, symbols, origins, rows, target = task
    grid = [[2 * round(F(x) * 10000) for x in row] for row in origins]
    ma, denominator = formats.mass_list(symbols, None)
    data = dict(mass=ma, mass_denominator=denominator)
    a = Directions(ma, grid, True)
    parent = ratio.linear(ma, grid, a.basis)
    output = []
    details = []
    for row in rows:
        site = int(row["site"])
        element = symbols[site-1]
        assert LABELS[element] == row["isotope"]
        mb = ratio.substitute(data, site, target[element])
        b = Directions(mb, grid, True)
        sub = ratio.linear(mb, grid, b.basis)
        joint = [ratio.joint(parent[j], sub[j]) for j in AXES]
        trial = int(row["trial_index"])
        upper, low, point, bounds = fields(ORDER, joint, trial, ma, mb, grid, a.cells, b.cells)
        old_low, old_upper = F(row["trial_ppm"])/MILLION, F(row["upper_ppm"])/MILLION
        assert old_low * TICKS == int(low * TICKS) and old_upper * TICKS == ratio.ceiling(upper * TICKS), key
        assert classify(low, upper, 100) == classify(old_low, old_upper, 100), key
        assert F(row["actual_ppm"]) / MILLION <= upper
        order, margin, _ = pair(a, b, True)
        certified = margin is not None and margin > 0
        item = {k: row[k] for k in ("source", "id", "site", "isotope", "trial_index", "actual_ppm", "trial_ppm", "upper_ppm")}
        item.update(assignment=code(order), stable=certified, margin=None if margin is None else float(margin),
                    ordered_lower=str(low), ordered_upper=str(upper))
        for level in LEVELS:
            item[f"ordered_{level}"] = classify(low, upper, level)
        if item["ordered_100"] == "counterexample":
            detail = inspect(row, ma, mb, a, b, origins, point, bounds, certified)
            details.append(detail)
        pair_upper = pair_low = pair_trial = pair_actual = None
        if certified:
            pair_upper, pair_low, pair_trial = upper, low, trial
            pair_actual = float(row["actual_ppm"])
            if order != ORDER:
                oriented = [ratio.joint(parent[j], sub[k]) for j, k in enumerate(order)]
                # Retain the ordered witness and additionally test both directions of the matched derivatives.
                pair_upper = max(x[1] for x in oriented)
                pair_low = lower(interval(a.cells, b.cells, point[1], point[2], order))
                pair_trial = "ordered-" + str(trial)
                for index in range(6):
                    _, candidate_low, _, _ = fields(order, oriented, index, ma, mb, grid, a.cells, b.cells)
                    if candidate_low > pair_low:
                        pair_low, pair_trial = candidate_low, f"matched-{index}"
                ref = integer_coordinates(origins)
                true = interval(a.cells, b.cells, matrix(ma, ref)[1], matrix(mb, ref)[1], order)
                assert max_error(true) <= pair_upper
                pair_actual = float(max_error(true) * MILLION)
        item.update(matched_lower=pair_low, matched_upper=pair_upper, matched_trial_index=pair_trial,
                    matched_actual_ppm=pair_actual,
                    matched_upper_ppm=ratio.ceiling(pair_upper * TICKS)/MILLION if certified else None)
        for level in LEVELS:
            item[f"matched_{level}"] = classify(pair_low, pair_upper, level) if certified else "excluded"
        output.append(item)
    return output, details


def integer_coordinates(origins):
    denom = math.lcm(*(F(u).denominator for row in origins for u in row))
    return [[int(F(x) * denom) for x in row] for row in origins]


def established(a, b):
    p, margin, overlap = pair(a, b)
    assert margin is not None and margin > 0
    return p, float(margin), [float(x) for row in overlap for x in row]


def ppm(x):
    return float(x*MILLION)


def inspect(row, ma, mb, a, b, origins, point, bounds, certified):
    frame = point[0]
    ref = integer_coordinates(origins)
    ar, br = Directions(ma, ref, False), Directions(mb, ref, False)
    at, bt = Directions(ma, frame, False), Directions(mb, frame, False)
    assert at.cells == point[1] and bt.cells == point[2]
    result = {k: row[k] for k in ("source", "id", "site", "isotope", "trial_index", "actual_ppm", "upper_ppm")}
    mappings = {}
    for name, x, y in (("reference", ar, br), ("file", a, b), ("trial", at, bt),
                       ("parent_file_trial", a, at), ("sub_file_trial", b, bt),
                       ("parent_file_reference", a, ar), ("sub_file_reference", b, br)):
        p, gap, squares = established(x, y)
        mappings[name] = p
        result[name] = code(p)
        result[name + "_margin"] = gap
        result[name + "_overlaps_squared"] = " ".join(f"{v:.16g}" for v in squares)
    order = mappings["file"]
    matched = interval(a.cells, b.cells, at.cells, bt.cells, order)
    fixed_excess = lower(matched) > F(1, 10000)
    if not fixed_excess:
        assert max_error(matched) <= F(1, 10000)
    i = max(AXES, key=lambda j: lower([bounds[j]]))
    def signed(original, tested):
        return F(sum(tested.cells[i]), sum(original.cells[i])*100000**2)-1
    parent, changed = signed(a, at), signed(b, bt)
    result.update(stable=certified, dominant="ABC"[i], parent_error_ppm=ppm(parent),
                  substituted_error_ppm=ppm(changed), ordered_ppm=ppm(lower(bounds)),
                  file_assignment_ppm=ppm(lower(matched)), file_assignment_above_100=fixed_excess,
                  sign_relation="opposite" if parent*changed < 0 else "same",
                  assignment_at_trial_changes=order != mappings["trial"])
    return result


def stats(rows, label):
    out = {}
    for level in LEVELS:
        counts = Counter(r[f"{label}_{level}"] for r in rows)
        out[str(level)] = {k: counts[k] for k in (*STATES, "excluded")}
    return out


def main():
    if not __debug__ or __version__ != "0.1.0rc1":
        raise RuntimeError("Use 0.1.0rc1 without optimized mode.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--witnesses", action="store_true")
    args = parser.parse_args()
    start = now()
    assert Path(ratio.__file__).resolve().parent == SOFTWARE
    inputs = {path.relative_to(ROOT.parent).as_posix(): digest(path) for path in INPUTS}
    jobs = read_tasks()
    if args.witnesses:
        jobs = [(k, a, x, [r for r in group if F(r["trial_ppm"]) > 100], masses)
                for k, a, x, group, masses in jobs if any(F(r["trial_ppm"]) > 100 for r in group)]
    rows, details = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i, (items, detail) in enumerate(pool.map(resolve_task, jobs, chunksize=3), 1):
            rows.extend(items)
            details.extend(detail)
            if i % 250 == 0:
                print(now(), i, len(rows), flush=True)
    assert len(details) == 44
    if args.witnesses:
        print(Counter((t["file"], t["trial"], t["stable"], t["file_assignment_above_100"]) for t in details))
        save("preliminary.csv", details)
        return
    assert len(rows) == 51723
    assert stats(rows, "ordered")["100"] == dict(certain=51661, counterexample=44, undetermined=18, excluded=0)
    save("ratios.csv", rows)
    save("witnesses.csv", details)
    result = dict(start=start, finish=now(), software=__version__, python=sys.version, numpy=np.__version__,
                  seed=None, input_sha256=inputs, workers=args.workers,
                  output_sha256={key:digest(HERE/key) for key in ("ratios.csv", "witnesses.csv")},
                  representative_count=len(rows), ordered=stats(rows, "ordered"), matched=stats(rows, "matched"),
                  established_assignments=dict(Counter(r["assignment"] for r in rows if r["stable"])),
                  files_excluded=len({(r["source"], r["id"]) for r in rows if not r["stable"]}),
                  levels_ppm=list(LEVELS), original_reversals=0)
    assert inputs == {path.relative_to(ROOT.parent).as_posix(): digest(path) for path in INPUTS}
    (HERE / "results.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", "utf8")
    print(result["ordered"], result["matched"], result["established_assignments"])


if __name__ == "__main__":
    main()
