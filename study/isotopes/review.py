"""Audit the 44 ordered witnesses against exact intervals and classify their axis correspondence."""
import csv
import json
from collections import Counter, defaultdict
from fractions import Fraction as F

from axes import (HERE, ROOT, INPUTS, ORDER, AXES, LEVELS, MILLION,
                  Directions, classify, code, digest, established, formats,
                  integer_coordinates, interval, lower, max_error, now, ratio,
                  read_tasks, save, shifts)


def get_rows(name):
    with (HERE / name).open(encoding='utf8', newline='') as file:
        return list(csv.DictReader(file))


def key(r):
    return r["source"], r["id"], int(r["site"])


def per_error(a, t, j):
    base_l, base_h = a.cells[j]
    test_l, test_h = t.cells[j]
    return (F(test_l, base_h * 100000**2)-1, F(test_h, base_l * 100000**2)-1)


def signed(x):
    if x[0] > 0:
        return 1
    if x[1] < 0:
        return -1
    raise ArithmeticError("The certified interval does not determine the sign.")


def plot_value(x):
    return float((x[0]+x[1])*(MILLION/2))


def phase(groups, r, cohort):
    name, rid, atom = key(r)
    _, elements, origins, _, target = groups[(name, rid)]
    grid = [[2 * round(F(x) * 10000) for x in row] for row in origins]
    ma, den = formats.mass_list(elements, None)
    mb = ratio.substitute(dict(mass=ma, mass_denominator=den), atom, target[elements[atom-1]])
    a = Directions(ma, grid, False)
    b = Directions(mb, grid, False)
    p, _, _ = established(a, b)
    u = ratio.linear(ma, grid, a.basis)
    v = ratio.linear(mb, grid, b.basis)
    reference = integer_coordinates(origins)
    ar, br = Directions(ma, reference, False), Directions(mb, reference, False)
    pr, _, _ = established(ar, br)
    derivatives = [ratio.joint(x, y) for x, y in zip(u, v, strict=True)]
    frame, _, _ = shifts(ma, mb, grid, derivatives, int(r["trial_index"]))
    at, bt = Directions(ma, frame, False), Directions(mb, frame, False)
    pt, _, _ = established(at, bt)
    assert all(r[name] == code(test) for name, test in zip(("reference","file","trial"),(pr,p,pt)))
    assert pr == p
    same = p == pt
    ordered = interval(a.cells, b.cells, at.cells, bt.cells, ORDER)
    j = "ABC".index(r["dominant"])
    assert lower([ordered[j]]) > max(max_error([ordered[i]]) for i in AXES if i != j)
    assert lower([ordered[j]]) > F(1, 10000)
    pe, se = per_error(a, at, j), per_error(b, bt, j)
    assert signed(pe) == -signed(se)
    match = interval(a.cells, b.cells, at.cells, bt.cells, p)
    if p != ORDER:
        assert same and max_error(match) < F(1,10000)
        kind = "A and B exchanged" if code(p) == "BAC" else "B and C exchanged"
    elif same:
        kind = "Same order"
        assert lower(match) > F(1,10000)
    else:
        kind = "Assignment differs between file and trial"
        assert cohort["stable"] == "False"
    return dict(source=name, id=rid, isotope=r["isotope"], site=atom, cause_group=kind,
                reference=code(pr), file=code(p), trial=code(pt), stable=cohort["stable"],
                dominant_ordered_axis=r["dominant"], parent_ppm=plot_value(pe),
                substituted_ppm=plot_value(se), ordered_ppm=float(lower(ordered)*MILLION),
                matched_same_trial_ppm=float(lower(match)*MILLION) if same else None,
                matched_100=cohort["matched_100"], matched_10=cohort["matched_10"], matched_1=cohort["matched_1"],
                ordered_lower=str(lower(ordered)), ordered_ceiling=str(max_error(ordered)),
                matched_lower=str(lower(match)) if same else None, matched_ceiling=str(max_error(match)) if same else None)


def main():
    start = now()
    inputs = [*INPUTS, HERE / "results.json", HERE / "ratios.csv", HERE / "witnesses.csv",
              HERE / "review.py"]
    hashes = {p.relative_to(ROOT.parent).as_posix():digest(p) for p in inputs}
    groups = {task[0]:task for task in read_tasks()}
    records = get_rows("ratios.csv")
    witness = get_rows("witnesses.csv")
    selected = {key(r):r for r in records if r["ordered_100"]=="counterexample"}
    assert len(selected) == len(witness) == 44
    resolved = [phase(groups, row, selected[key(row)]) for row in witness]
    save("causes.csv", resolved)
    stats = defaultdict(Counter)
    for row in resolved:
        stats[row["cause_group"]][row["matched_100"]] += 1
    counts = []
    for method in ("ordered", "matched"):
        for n in LEVELS:
            for isotope in ("D", "13C", "15N", "18O", "all"):
                cases = [row for row in records if isotope=="all" or row["isotope"] == isotope]
                tally = Counter(r[f"{method}_{n}"] for r in cases)
                counts.append(dict(method=method, tolerance_ppm=n, isotope=isotope,
                                   included=len(cases)-tally["excluded"], certain=tally["certain"],
                                   counterexample=tally["counterexample"], undetermined=tally["undetermined"],
                                   excluded=tally["excluded"]))
    save("counts.csv", counts)
    stable = [r for r in records if r["stable"]=="True"]
    checks = {s:Counter(r[f"{s}_100"] for r in stable) for s in ("ordered","matched")}
    summary = dict(start=start, end=now(), seed=None, software="0.1.0rc1", input_sha256=hashes,
                   selected_ordered_witnesses=len(selected), by_cause=stats, sign_opposed=len(selected),
                   matched_file_trial_differences=sum(r["file"]!=r["trial"] for r in resolved),
                   matched_file_reference_differences=sum(r["file"]!=r["reference"] for r in resolved),
                   by_dominant=Counter(r["dominant_ordered_axis"] for r in resolved),
                   same_population_100ppm=checks,
                   certified_permutation_counts=Counter(r["assignment"] for r in stable),
                   included_representatives=len(stable), excluded_representatives=len(records)-len(stable),
                   assignment_changes=[{k:r[k] for k in ("source","id","isotope","site")}
                                       for r in resolved if r["file"]!=r["trial"]],
                   output_sha256={name:digest(HERE/name) for name in ("causes.csv","counts.csv")})
    (HERE / "review.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n","utf8")
    print(dict(stats), checks)


if __name__ == "__main__":
    main()
