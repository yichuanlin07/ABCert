"""Decompose all 100 ppm flips into signed file errors and a paired normalized difference."""
from collections import Counter
from fractions import Fraction as F
from math import pi
import csv
import gzip
import json
from candidates import HERE, OLD, PPM, __version__, digest, timestamp, metadata
from bounds import FINE

MILLION = 10**6
CONVERSION = 6.62607015e-34 / (8 * pi**2 * 1.66053906892e-27 * 1e-20 * 1e6)


def middle(interval):
    return (interval[0]+interval[1]) / 2


def signed_interval(a, b):
    return a[0]/b[1] - 1, a[1]/b[0] - 1


def denominator_and_gap(a, b):
    assert a[0] > b[1] or b[0] > a[1]
    h, lo = (a, b) if a[0] > b[1] else (b, a)
    gap = (1-lo[1]/h[0], 1-lo[0]/h[1])
    return ("i" if h == a else "j"), gap


def check_display(q, interval):
    assert interval[0] <= q <= interval[1]
    assert interval[1]-interval[0] < F(1, 10**18)
    assert round(interval[0]*MILLION, 8) == round(interval[1]*MILLION, 8)


def axis_report(i, j, a, rows):
    k = 2 * a
    def frequencies(h, field):
        lo, hi = rows[h][field][k:k+2]
        return F(FINE, hi), F(FINE, lo)
    xi, xj = frequencies(i, "xyz"), frequencies(j, "xyz")
    yi, yj = frequencies(i, "sdf"), frequencies(j, "sdf")
    h, gx = denominator_and_gap(xi, xj)
    g, gy = denominator_and_gap(yi, yj)
    left, right, stored_left, stored_right = map(middle, (xi, xj, yi, yj))
    e_i, e_j = stored_left/left - 1, stored_right/right - 1
    check_display(e_i, signed_interval(yi, xi))
    check_display(e_j, signed_interval(yj, xj))
    old, new = max(left, right), max(stored_left, stored_right)
    sx = (left-right)/old
    sy = (stored_left-stored_right)/new
    check_display(abs(sx), gx)
    check_display(abs(sy), gy)
    ei = left*e_i/new
    ej = -right*e_j/new
    norm = sx*(old/new-1)
    assert sy == sx + ei + ej + norm
    q = left/right
    qs = q*(1+e_i)/(1+e_j)
    assert 1-min(q, 1/q) == abs(sx)
    assert 1-min(qs, 1/qs) == abs(sy)
    row = dict(i=i, j=j, axis="ABC"[a], higher_xyz=h, higher_sdf=g)
    row.update(xyz_i_MHz=float(left)*CONVERSION, xyz_j_MHz=float(right)*CONVERSION,
               sdf_i_MHz=float(stored_left)*CONVERSION, sdf_j_MHz=float(stored_right)*CONVERSION)
    terms = dict(e_i=e_i, e_j=e_j, signed_xyz=sx, signed_sdf=sy, i_term=ei, j_term=ej,
                 denominator_term=norm, xyz_gap=abs(sx), sdf_gap=abs(sy), axis_change=abs(sy)-abs(sx))
    for label, val in terms.items():
        row[label + "_ppm"] = f"{float(val*MILLION):.10f}"
    return row, gx, gy


def main():
    start = timestamp()
    old_source = OLD / "proofs.jsonl"
    with old_source.open(encoding="ascii") as stream:
        rows = {d["id"]: d for d in map(json.loads, stream)}
    with gzip.open(HERE / "pairs-100.csv.gz", "rt", encoding="ascii") as stream:
        switches = [r for r in csv.DictReader(stream) if r["xyz"] != r["sdf"]]
    assert len(switches) == 14 and all(p["union"] == "unresolved" for p in switches)
    with (OLD / "pairs.csv").open(encoding="ascii") as stream:
        previous = {(int(p["i"]), int(p["j"])): p for p in csv.DictReader(stream)}
    long, pairs = [], []
    for p in switches:
        i, j = int(p["i"]), int(p["j"])
        details, xgap, ygap = zip(*(axis_report(i, j, a, rows) for a in range(3)))
        leaders = []
        for gaps, key in [(xgap, "xyz"), (ygap, "sdf")]:
            head = max(range(3), key=lambda a: gaps[a][0])
            assert all(a == head or gaps[a][1] < gaps[head][0] for a in range(3))
            lo, hi = gaps[head]
            assert (hi*MILLION < 100) if int(p[key]) else (lo*MILLION > 100)
            assert abs(float(previous[(i, j)][key+"_hi_ppm"]) - float(middle(gaps[head])*MILLION)) < 1e-10
            leaders.append(head)
        x, y = leaders
        dx = middle(xgap[x])
        dy = middle(ygap[y])
        row = dict(i=i, j=j, outcome=p["outcome"], xyz_axis="ABC"[x], sdf_axis="ABC"[y],
                   xyz_max_ppm=float(dx*MILLION), sdf_max_ppm=float(dy*MILLION),
                   change_ppm=float((dy-dx)*MILLION),
                   original_axis_change_ppm=float((middle(ygap[x])-dx)*MILLION),
                   reselection_ppm=float((dy-middle(ygap[x]))*MILLION))
        pairs.append(row)
        for r in details:
            long.append({**row, **r})
    for label, values in (("flips.csv", pairs), ("axes.csv", long)):
        with (HERE / label).open("wt", encoding="ascii", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(values[0]))
            writer.writeheader()
            writer.writerows(values)
    top = sorted(pairs, key=lambda x: -abs(x["change_ppm"]))[:3]
    for a in top:
        assert a["xyz_axis"] == a["sdf_axis"] == "A"
        r = next(r for r in long if r["i"]==a["i"] and r["j"]==a["j"] and r["axis"] == "A")
        assert float(r["e_i_ppm"]) * float(r["e_j_ppm"]) < 0
    meta = dict(started=start, finished=timestamp(), software=__version__, seed=None,
                inputs_sha256={str(p):digest(q) for p, q in
                 [("third/screen/proofs.jsonl", old_source), ("third/screen/pairs.csv", OLD / "pairs.csv"),
                  ("pairs-100.csv.gz", HERE / "pairs-100.csv.gz"), ("shifts.py", HERE / "shifts.py"),
                  ("bounds.py", HERE / "bounds.py"), ("candidates.py", HERE / "candidates.py")]},
                outputs_sha256={f:digest(HERE / f) for f in ("axes.csv","flips.csv")},
                pairs=len(pairs), axis_rows=len(long), major_shifts=top,
                dominant_before=Counter(r["xyz_axis"] for r in pairs),
                dominant_after=Counter(r["sdf_axis"] for r in pairs),
                changed_axis=sum(r["xyz_axis"]!=r["sdf_axis"] for r in pairs),
                higher_file_changed=[(r["i"], r["j"], r["axis"]) for r in long if r["higher_xyz"]!=r["higher_sdf"]])
    metadata("shifts.json", meta)
    print(meta)


if __name__ == "__main__":
    main()
