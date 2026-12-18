"""Check the 44 ordered witnesses with pair differences and high-precision eigensolutions.

Use only the release candidate's initial numerical basis proposal. The gradient,
candidate displacements, inertia tensors, scores and errors are evaluated here.
"""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp

import csv
import hashlib
import itertools
import json
import math
import os
import platform
import sys
from collections import Counter
from datetime import datetime
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BASE = ROOT.parent
INPUT = ROOT / "isotopes"
RAW = _sp.STUDY_ROOT / "derived"
PRIOR = _sp.STUDY_ROOT / "isotopes"
SOURCE = _sp.REFERENCE_VERIFIER_SRC / "reference_verifier"
PRECISION = 115
MICRO = 10**6
NAMES = "ABC"
INDICES = range(3)
LEVELS = (1, 10, 100)
STATES = ("certain", "counterexample", "undetermined", "excluded")
FILES = [
    Path(__file__).resolve(),
    PRIOR / "summary.json", PRIOR / "sites.csv",
    RAW / "gaussian.json", RAW / "archive_pairs.json",
    INPUT / "ratios.csv", INPUT / "causes.csv", INPUT / "witnesses.csv", INPUT / "counts.csv",
    INPUT / "results.json", INPUT / "review.json",
    *sorted(SOURCE.glob("*.py")), SOURCE / "masses.json",
]
for setting in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[setting] = "1"
sys.dont_write_bytecode = True
sys.path.insert(0, str(SOURCE.parent))

import mpmath
import numpy
from mpmath import mp
from reference_verifier import __version__, proof


def time_now():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def digest_inputs():
    return {p.relative_to(BASE).as_posix(): sha(p) for p in FILES}


def read_table(path):
    with path.open(newline="", encoding="utf-8-sig") as handle:
        yield from csv.DictReader(handle)


def key(row):
    return row["source"], row["id"], row["site"]


def value(x):
    fraction = Fraction(x)
    return mp.mpf(fraction.numerator) / fraction.denominator


def evaluate_decisions():
    """Compare integer products without using decimal approximations or upstream classifications."""
    previous = {key(row): row for row in read_table(PRIOR / "sites.csv")}
    groups = Counter()
    mapping = Counter()
    selected = {}
    for record in read_table(INPUT / "ratios.csv"):
        uid = key(record)
        prior = previous.pop(uid)
        for field in ("trial_ppm", "actual_ppm", "trial_index", "upper_ppm"):
            assert record[field] == prior[field], (uid, field)
        eligible = record["stable"] == "True"
        if eligible:
            assert Fraction(record["margin"]) > 0
            mapping[record["assignment"]] += 1
        for method in ("ordered", "matched"):
            included = method == "ordered" or eligible
            if included:
                lower = Fraction(record[method + "_lower"])
                upper = Fraction(record[method + "_upper"])
                assert 0 <= lower <= upper
                if method == "ordered":
                    assert int(lower * 10**12) == Fraction(record["trial_ppm"]) * MICRO
                    assert math.ceil(upper * 10**12) == Fraction(record["upper_ppm"]) * MICRO
            for threshold in LEVELS:
                if not included:
                    result = "excluded"
                elif upper.numerator * MICRO <= upper.denominator * threshold:
                    result = "certain"
                elif lower.numerator * MICRO > lower.denominator * threshold:
                    result = "counterexample"
                else:
                    result = "undetermined"
                assert result == record[f"{method}_{threshold}"], (uid, method, threshold)
                for isotope in ("all", record["isotope"]):
                    groups[method, threshold, isotope, result] += 1
                if method == "ordered" and threshold == 100 and result == "counterexample":
                    selected[uid] = record
    assert not previous
    summaries = []
    for row in read_table(INPUT / "counts.csv"):
        group = row["method"], int(row["tolerance_ppm"]), row["isotope"]
        counts = {label: groups[(*group, label)] for label in STATES}
        assert all(int(row[label]) == n for label, n in counts.items()), group
        assert int(row["included"]) == sum(counts.values()) - counts["excluded"]
        if group[2] == "all":
            summaries.append(dict(method=group[0], ppm=group[1], **counts))
    assert len(summaries) == 6 and len(selected) == 44
    return summaries, mapping, selected


def slopes(weights, points):
    """Compute relative derivatives using explicitly centered integer displacements."""
    total = sum(weights)
    center = [sum(m * row[k] for m, row in zip(weights, points, strict=True)) for k in INDICES]
    offsets = [[total * row[k] - center[k] for k in INDICES] for row in points]
    derivatives = []
    for vector in proof.propose(weights, points):
        length_squared = sum(x * x for x in vector)
        coeff = []
        energy = 0
        for mass, r in zip(weights, offsets, strict=True):
            projection = sum(x * y for x, y in zip(vector, r, strict=True))
            energy += mass * (length_squared * sum(x * x for x in r) - projection**2)
            coeff.extend(2 * total * mass * (length_squared * x - projection * v)
                         for x, v in zip(r, vector, strict=True))
        derivatives.append([Fraction(term, energy) for term in coeff])
    return derivatives


def displacement(grid, original, changed, index, order):
    """Replay a stored direction index. Check the interior constraint in exact arithmetic."""
    assert 0 <= index < 6
    axis = index % 3
    direction = 1 if index < 3 else -1
    delta = [y - x for x, y in zip(original[axis], changed[NAMES.index(order[axis])], strict=True)]
    xyz = []
    for i, row in enumerate(grid):
        point = []
        for j, field in enumerate(row):
            slope = delta[3*i+j]
            sign = int(slope > 0) - int(slope < 0)
            point.append((field + Fraction(99999 * direction * sign, 100000)) / 20000)
            assert abs(point[-1] - Fraction(field, 20000)) < Fraction(1, 20000)
        xyz.append(point)
    return xyz


def eigensystem(weights, xyz):
    """Construct the total-mass-scaled inertia from atom pairs in a fixed Cartesian frame."""
    tensor = mp.matrix(3)
    for i, j in itertools.combinations(range(len(xyz)), 2):
        dr = mp.matrix([value(a-b) for a, b in zip(xyz[i], xyz[j], strict=True)])
        tensor += weights[i] * weights[j] * (mp.eye(3) * (dr.T * dr)[0] - dr * dr.T)
    return mp.eigsy(tensor)


def assignment(x, y):
    overlap = x[1].T * y[1]
    scores = sorted((sum(overlap[j, p[j]]**2 for j in INDICES), p)
                    for p in itertools.permutations(INDICES))
    assert scores[-1][0] > scores[-2][0]
    return "".join(NAMES[k] for k in scores[-1][1])


def error(file_a, file_b, trial_a, trial_b, order):
    parent = [trial_a[0][j] / file_a[0][j] - 1 for j in INDICES]
    substitute = [trial_b[0][j] / file_b[0][j] - 1 for j in INDICES]
    ratios = [abs((1 + substitute[NAMES.index(k)]) / (1 + parent[j]) - 1) for j, k in enumerate(order)]
    j = ratios.index(max(ratios))
    return ratios[j], NAMES[j], parent[j], substitute[NAMES.index(order[j])]


def mass_sets(symbols, site, normal, heavy):
    masses = [Fraction(normal[s]) for s in symbols]
    denominator = math.lcm(*(x.denominator for x in masses))
    parent = [int(x * denominator) for x in masses]
    masses[site] = Fraction(heavy[symbols[site]])
    modified = math.lcm(denominator, masses[site].denominator)
    return parent, [int(x * modified) for x in masses]


def ppm(x):
    return mp.nstr(x * MICRO, 55)


def check_case(record, witness, site_row, geometry, normal, heavy):
    symbols = geometry["atoms"]
    a, b = mass_sets(symbols, int(record["site"])-1, normal, heavy)
    origin = geometry["origin"]
    grid = [[2 * round(Fraction(t) * 10000) for t in v] for v in origin]
    stored = [[Fraction(x, 20000) for x in row] for row in grid]
    da, db = slopes(a, grid), slopes(b, grid)
    trial = displacement(grid, da, db, int(witness["trial_index"]), NAMES)
    af, bf = eigensystem(a, stored), eigensystem(b, stored)
    ar, br = eigensystem(a, origin), eigensystem(b, origin)
    at, bt = eigensystem(a, trial), eigensystem(b, trial)
    tests = [
        ("file", af, bf), ("reference", ar, br), ("trial", at, bt),
        ("parent_file_trial", af, at), ("sub_file_trial", bf, bt),
        ("parent_file_reference", af, ar), ("sub_file_reference", bf, br),
    ]
    assignments = {tag: assignment(x, y) for tag, x, y in tests}
    assert all(p == witness[tag] for tag, p in assignments.items())
    threshold = value("1/10000")
    mx, which, x, y = error(af, bf, at, bt, NAMES)
    assert value(record["ordered_lower"]) <= mx <= value(record["ordered_ceiling"])
    assert mx > threshold and x * y < 0 and which == record["dominant_ordered_axis"]
    assert abs(x * MICRO - value(record["parent_ppm"])) < value("1e-10")
    assert abs(y * MICRO - value(record["substituted_ppm"])) < value("1e-10")
    fixed = assignments["file"]
    assert fixed == assignments["reference"]
    matched = None
    alternative = None
    if assignments["trial"] == fixed:
        matched = error(af, bf, at, bt, fixed)[0]
        assert value(record["matched_lower"]) <= matched <= value(record["matched_ceiling"])
        if fixed != NAMES:
            assert matched < threshold
    else:
        assert record["matched_100"] == "excluded"
    if record["matched_100"] == "counterexample" and fixed != NAMES:
        mode, index = site_row["matched_trial_index"].split("-")
        assert mode == "matched"
        frame = displacement(grid, da, db, int(index), fixed)
        ax, bx = eigensystem(a, frame), eigensystem(b, frame)
        assert assignment(ax, bx) == fixed
        alternative = error(af, bf, ax, bx, fixed)[0]
        assert threshold < value(site_row["matched_lower"]) <= alternative <= value(site_row["matched_upper"])
    return dict(
        source=record["source"], id=int(record["id"]), site=int(record["site"]), isotope=record["isotope"],
        trial_index=int(witness["trial_index"]), assignments=assignments, dominant=which,
        parent_error_ppm=ppm(x), substituted_error_ppm=ppm(y), ordered_error_ppm=ppm(mx),
        matched_same_trial_ppm=ppm(matched) if matched is not None else None,
        matched_alternative_ppm=ppm(alternative) if alternative is not None else None,
        matched_100=record["matched_100"],
    )


def run():
    if not __debug__ or __version__ != "0.1.0rc1" or Path(proof.__file__).resolve().parent != SOURCE:
        raise RuntimeError("Use the local release candidate without -O.")
    started = time_now()
    inputs = digest_inputs()
    for name in ("results.json", "review.json"):
        provenance = json.loads((INPUT / name).read_bytes())
        for filename, expected in provenance["output_sha256"].items():
            assert sha(INPUT / filename) == expected, filename
    mp.dps = PRECISION
    totals, permutations, selected = evaluate_decisions()
    cases = {key(r): r for r in read_table(INPUT / "causes.csv")}
    witnesses = {key(r): r for r in read_table(INPUT / "witnesses.csv")}
    assert set(cases) == set(witnesses) == set(selected)
    required = {uid[:2] for uid in cases}
    geometries = {}
    for source, name in (("Lee", "gaussian"), ("QM9", "archive_pairs")):
        for obj in json.loads((RAW / (name + ".json")).read_bytes(), parse_float=Fraction):
            idx = source, str(obj["id"])
            if idx in required:
                geometries[idx] = obj
    assert set(geometries) == required
    normal = json.loads((SOURCE / "masses.json").read_bytes(), parse_float=Fraction)
    heavy = json.loads((PRIOR / "summary.json").read_bytes())["masses"]
    checked = [check_case(row, witnesses[uid], selected[uid], geometries[uid[:2]], normal, heavy)
               for uid, row in cases.items()]
    assert len(checked) == 44
    tally = Counter((r["assignments"]["file"], r["assignments"]["trial"], r["matched_100"])
                    for r in checked)
    assert sum(r["matched_alternative_ppm"] is not None for r in checked) == 4
    assert digest_inputs() == inputs
    output = dict(
        started=started, finished=time_now(), seed=None, software=__version__, input_sha256=inputs,
        python=platform.python_version(), numpy=numpy.__version__, mpmath=mpmath.__version__, digits=PRECISION,
        exact_classification_counts=totals, stable_permutations=permutations, ordered_trials=len(checked),
        groups=[dict(file=k[0], trial=k[1], matched_100=k[2], n=v) for k, v in sorted(tally.items())],
        cases=checked,
    )
    (HERE / "axes_check.json").write_text(json.dumps(output, ensure_ascii=False, indent=2) + "\n", "utf8")
    print(started, output["finished"], tally, totals)


if __name__ == "__main__":
    run()
