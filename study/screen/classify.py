"""Classify pair sets with outward intervals and verify the previous 100 ppm decisions."""
import csv
import gzip
import json
from io import TextIOWrapper
from collections import Counter

from candidates import HERE, OLD, PPM, SCALE, __version__, digest, metadata, moments, np, timestamp
from bounds import FINE


def certified(u, v, denominator):
    """Return 1, -1, or 0 for guaranteed match, guaranteed nonmatch or unresolved."""
    a, b = denominator - 1, denominator
    if all(u[k] * b >= v[k+1] * a and v[k] * b >= u[k+1] * a for k in (0, 2, 4)):
        return 1
    if any(u[k+1] * b < v[k] * a or v[k+1] * b < u[k] * a for k in (0, 2, 4)):
        return -1
    return 0


def run():
    start = timestamp()
    source = HERE / "bounds.jsonl.gz"
    info = json.loads((HERE / "bounds.json").read_bytes())
    assert digest(source) == info["output_sha256"]
    ids, values = moments()
    wide = values[:, 12:].tolist()
    baseline = {d["id"]: d for d in map(json.loads, (OLD / "proofs.jsonl").read_bytes().splitlines())}
    fine = {}
    multiplier = FINE // SCALE
    with gzip.open(source) as handle:
        for d in map(json.loads, handle):
            k = d["id"]
            assert k not in fine
            if k in baseline:
                assert all(d[f] == baseline[k][f] for f in d), k
            u = d["union"]
            for j in (0, 2, 4):
                assert u[j] <= int(values[k, j+1]) * multiplier and u[j+1] >= int(values[k, j]) * multiplier
                assert int(values[k, j+6]) * multiplier <= d["sdf"][j] <= d["sdf"][j+1] <= int(values[k, j+7]) * multiplier
                assert u[j] <= d["sdf"][j] and d["sdf"][j+1] <= u[j+1]
            if u[0] == 0:
                assert k in baseline and k in (485, 14564)
            fine[k] = u
    assert len(fine) == info["records"] and baseline.keys() <= fine.keys()
    with (OLD / "pairs.csv").open(encoding="ascii") as f:
        old = {(int(r["i"]), int(r["j"])): r for r in csv.DictReader(f)}
    config = json.loads((HERE / "candidates.json").read_bytes())
    summary = []
    for ppm in PPM:
        den = 10**6 // ppm
        path = HERE / f"candidates-{ppm}.npy"
        assert digest(path) == config["temporary_sha256"][path.name]
        rows = np.load(path, allow_pickle=False)
        now = Counter()
        title = "i j xyz sdf outcome union method".split()
        dest = HERE / f"pairs-{ppm}.csv.gz"
        with gzip.GzipFile(dest, "wb", mtime=0, compresslevel=6) as binary, TextIOWrapper(binary, encoding="ascii", newline="") as out:
            writer = csv.writer(out)
            writer.writerow(title)
            for i, j, x, y, broad in rows.tolist():
                assert broad in (0, 1) and certified(wide[i], wide[j], den) == broad
                tag = broad or certified(fine[i], fine[j], den)
                assert not tag or x == y == tag, (i, j, ppm, tag, x, y)
                outcome = ("retained" if x > 0 else "neither") if x == y else ("gained" if y > x else "lost")
                verdict = {1: "match", -1: "nonmatch", 0: "unresolved"}[tag]
                if ppm == 100:
                    ref = old[(i, j)]
                    assert ref["union"] == verdict and ref["outcome"] == outcome, (i, j)
                writer.writerow([i, j, int(x > 0), int(y > 0), outcome, verdict, "broad" if broad else "refined"])
                now[outcome] += 1
                now[verdict] += 1
                if not tag:
                    now["stored_open" if y > 0 else "extra_open"] += 1
                    now["open_flips"] += int(x != y)
        total = len(ids) * (len(ids)-1) // 2
        item = dict(ppm=ppm, records=len(ids), pairs=total,
                    candidates=len(rows), xyz=now["retained"] + now["lost"], sdf=now["retained"] + now["gained"],
                    gained=now["gained"], lost=now["lost"], retained=now["retained"],
                    certified_match=now["match"], certified_nonmatch=now["nonmatch"]+total-len(rows),
                    unresolved=now["unresolved"], stored_open=now["stored_open"],
                    extra_open=now["extra_open"], flips=now["lost"]+now["gained"], open_flips=now["open_flips"])
        assert item["unresolved"] == item["stored_open"] + item["extra_open"]
        assert item["flips"] == item["open_flips"]
        assert item["unresolved"] + item["certified_match"] + item["certified_nonmatch"] == total
        assert all(item[k] == config["screens"][str(ppm)][k] for k in ("xyz", "sdf", "retained", "lost", "gained"))
        if ppm == 100:
            assert len(old) == len(rows)
            assert [item[k] for k in ("xyz", "sdf", "gained", "lost", "retained", "unresolved")] == [201,203,8,6,195,295]
        print(item, flush=True)
        summary.append(item)
    with (HERE / "counts.csv").open("wt", encoding="ascii", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    files = ["candidates.json", "bounds.json", "bounds.jsonl.gz", "classify.py"]
    outputs = ["counts.csv", *[f"pairs-{p}.csv.gz" for p in PPM]]
    metadata("classification.json", dict(started=start, finished=timestamp(), version=__version__, seed=None,
             verified_100ppm=len(old), changed_100ppm=0, checks=summary,
             inputs_sha256={f: digest(HERE / f) for f in files},
             outputs_sha256={f: digest(HERE / f) for f in outputs}))


if __name__ == "__main__":
    run()
