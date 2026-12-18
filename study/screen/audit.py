"""Cross-check the pair list by descending C upper endpoint, then B and A."""
import csv
import gzip
import json
from collections import Counter
from candidates import HERE, OLD, PPM, __version__, digest, metadata, moments, np, timestamp


def reverse(ids, intervals, den):
    """Keep every pair that can pass according to the outer intervals."""
    columns = intervals[ids, 12:]
    ordering = np.argsort(-columns[:, 5], kind="stable")
    x = columns[ordering]
    ordered = ids[ordering].tolist()
    lower = x[:, ::2] * (den - 1)
    upper = x[:, 1::2] * den
    ends = np.searchsorted(-upper[:, 2], -lower[:, 2], side="right").tolist()
    checks = [0, 0, 0]
    selected = set()
    for i, stop in enumerate(ends):
        start = i + 1
        assert stop >= start
        if stop == start:
            continue
        checks[0] += stop - start
        b = ((upper[start:stop, 1] >= lower[i, 1]) & (lower[start:stop, 1] <= upper[i, 1]))
        checks[1] += int(b.sum())
        select = b & (upper[start:stop, 0] >= lower[i, 0]) & (lower[start:stop, 0] <= upper[i, 0])
        for j in np.nonzero(select)[0].tolist():
            selected.add(tuple(sorted((ordered[i], ordered[start+j]))))
            checks[2] += 1
    assert checks[2] == len(selected)
    return selected, checks


def decision(p, q, den):
    """Compare endpoint differences against the larger moment in integer arithmetic."""
    sure = True
    for k in (0, 2, 4):
        p0, p1 = p[k:k+2]
        q0, q1 = q[k:k+2]
        if (p0-q1)*den > p0 or (q0-p1)*den > q0:
            return "nonmatch"
        if (p1-q0)*den > p1 or (q1-p0)*den > q1:
            sure = False
    return "match" if sure else "unresolved"


def run():
    start = timestamp()
    ids, intervals = moments()
    fine = {}
    with gzip.open(HERE / "bounds.jsonl.gz") as f:
        for record in map(json.loads, f):
            fine[record["id"]] = record["union"]
    xyz = intervals[:, :6].tolist()
    sdf = intervals[:, 6:12].tolist()
    broad = intervals[:, 12:].tolist()
    results = {}
    for ppm in PPM:
        den = 10**6 // ppm
        selected, checks = reverse(ids, intervals, den)
        totals = Counter()
        with gzip.open(HERE / f"pairs-{ppm}.csv.gz", "rt", encoding="ascii") as stream:
            for r in csv.DictReader(stream):
                i, j = int(r["i"]), int(r["j"])
                selected.remove((i, j))
                x, y = (decision(v[i], v[j], den) for v in (xyz, sdf))
                assert x == ("match" if r["xyz"] == "1" else "nonmatch")
                assert y == ("match" if r["sdf"] == "1" else "nonmatch")
                z = decision(broad[i], broad[j], den)
                if z == "unresolved":
                    z = decision(fine[i], fine[j], den)
                assert z == r["union"], r
                assert x == y or z == "unresolved"
                totals["both"] += x == y == "match"
                totals["added"] += x == "nonmatch" and y == "match"
                totals["lost"] += x == "match" and y == "nonmatch"
                totals["open"] += z == "unresolved"
        assert not selected
        results[ppm] = {"axis_counts_C_B_A":checks, "counts":totals}
        print(ppm, results[ppm], flush=True)
    inputs = [OLD / "moments.csv", HERE / "bounds.jsonl.gz", HERE / "audit.py", HERE / "candidates.py"]
    inputs += [HERE / f"pairs-{p}.csv.gz" for p in PPM]
    metadata("audit.json", dict(started=start, finished=timestamp(), version=__version__, seed=None,
             inputs_sha256={p.name:digest(p) for p in inputs}, results=results, mismatches=0))


if __name__ == "__main__":
    run()
