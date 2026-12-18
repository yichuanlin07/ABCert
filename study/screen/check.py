"""Check the reported counts against the frozen 0.1.0rc1 tables."""
import csv
import gzip
import json
import statistics
from collections import Counter
from datetime import datetime
from decimal import Decimal
from pathlib import Path

from candidates import HERE, __version__, digest

INPUTS = BASE = HERE.parent


def read(path: Path):
    return json.loads(path.read_bytes())


def rows(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as source:
        yield from csv.DictReader(source)


def eligibility():
    """Use existing eligibility and QM9 flag fields, before any pair filtering."""
    folder = INPUTS / "screen"
    assert read(folder / "inputs.json")["version"] == __version__
    measure = read(folder / "moments.json")
    eligible = set()
    flagged = set()
    n = 0
    for n, r in enumerate(rows(folder / "moments.csv.gz"), 1):
        identifier = int(r["id"])
        assert identifier == n
        if r["xyz_eligible"] == r["sdf_eligible"] == "1":
            eligible.add(identifier)
        if r["flagged"] == "1":
            flagged.add(identifier)
    assert n == measure["n"]
    assert len(flagged) == measure["sums"]["flagged"]
    assert flagged <= eligible
    return eligible, flagged


def screen():
    """Recount recorded outcomes. Omitted candidates are guaranteed nonmatches."""
    eligible, flagged = eligibility()
    folder = INPUTS / "screen"
    checks = read(folder / "classification.json")
    audit = read(folder / "audit.json")
    assert checks["version"] == audit["version"] == __version__
    assert checks["changed_100ppm"] == audit["mismatches"] == 0
    totals = [{k:int(v) for k,v in r.items()} for r in rows(folder / "counts.csv")]
    assert totals == checks["checks"]
    original = {(int(r["i"]), int(r["j"])):r for r in rows(BASE / "screen/pairs.csv")}
    clean = Counter()
    for row in totals:
        ppm = row["ppm"]
        path = folder / f"pairs-{ppm}.csv.gz"
        assert digest(path) == checks["outputs_sha256"][path.name]
        assert len(eligible) == row["records"]
        counts = Counter()
        visited = set()
        for r in rows(path):
            i, j = int(r["i"]), int(r["j"])
            assert i in eligible and j in eligible and i < j and (i,j) not in visited
            visited.add((i,j))
            x, y = int(r["xyz"]), int(r["sdf"])
            result = {(1,1):"retained", (1,0):"lost", (0,1):"gained", (0,0):"neither"}[x,y]
            assert result == r["outcome"]
            verdict = r["union"]
            if verdict != "unresolved":
                assert x == y and verdict == ("match" if x else "nonmatch")
            counts[result] += 1
            counts[verdict] += 1
            if ppm == 100:
                old = original.pop((i,j))
                assert all(old[key] == r[key] for key in ("xyz", "sdf", "outcome", "union"))
                keep = i not in flagged and j not in flagged
                assert keep == bool(int(old["unflagged"]))
                if keep:
                    clean[result] += 1
                    clean[verdict] += 1
        assert len(visited) == row["candidates"]
        assert all(counts[k] == row[k] for k in ("gained","lost","retained","unresolved"))
        assert row["xyz"] == counts["retained"] + counts["lost"]
        assert row["sdf"] == counts["retained"] + counts["gained"]
        assert row["flips"] == row["open_flips"] == counts["gained"] + counts["lost"]
        assert row["pairs"] == len(eligible)*(len(eligible)-1)//2
        assert row["certified_match"] == counts["match"]
        assert row["certified_nonmatch"] == row["pairs"]-len(visited)+counts["nonmatch"]
    assert not original
    group = next(r for r in rows(BASE / "screen/groups-100.csv")
                 if (r["group"], r["model"], r["scope"]) == ("unflagged","union","conditional_all"))
    n = len(eligible - flagged)
    selected = dict(records=n, pairs=n*(n-1)//2, removed=len(flagged),
                    xyz=clean["retained"]+clean["lost"], sdf=clean["retained"]+clean["gained"],
                    gained=clean["gained"], lost=clean["lost"], retained=clean["retained"],
                    unresolved=clean["unresolved"], certified_match=clean["match"])
    labels = {"records":"n", "xyz":"xyz_match", "sdf":"sdf_match", "unresolved":"unresolved_total"}
    assert all(int(group[labels.get(k,k)]) == v for k,v in selected.items() if k!="removed")
    one = next(r for r in totals if r["ppm"] == 10000)
    return totals, one["unresolved"]/one["pairs"], selected


def isotope_comparison():
    """Compare two previously reported descriptive medians with different units of analysis."""
    folder = INPUTS / "isotopes"
    plot, counts = read(folder / "plot.json"), read(folder / "results.json")
    main = read(BASE / "precision_scan/summary.json")
    assert plot["software"] == counts["software"] == main["software"] == __version__
    group = next(r for r in rows(folder / "counts.csv")
                 if (r["method"],r["tolerance_ppm"],r["isotope"]) == ("matched","10","all"))
    reported = counts["matched"]["10"]
    assert all(int(group[k]) == v for k,v in reported.items())
    decisions = Counter()
    upper = []
    for r in rows(folder / "ratios.csv.gz"):
        decisions[r["matched_10"]] += 1
        if r["stable"] == "True":
            assert r["matched_10"] != "excluded"
            upper.append(Decimal(r["matched_upper_ppm"]))
        else:
            assert r["matched_10"] == "excluded" and not r["matched_upper_ppm"]
    assert decisions == Counter(reported)
    assert len(upper) == int(group["included"]) == sum(counts["established_assignments"].values())
    ratio_median = plot["percentiles_ppm"]["matched"]["upper"]["50"]
    assert statistics.median(upper) == Decimal(str(ratio_median))
    assert digest(BASE / "precision_scan/direct.csv") == main["hashes"]["direct.csv"]
    direct = next(r for r in main["direct"] if r["source"] == "QM9" and r["d"] == 4)
    file_bounds = []
    for r in rows(BASE / "precision_scan/direct.csv"):
        if r["source"] == "QM9" and r["d"] == "4":
            upper_ppm = max(Decimal(r[f"prop_{axis}_ppm"]) for axis in "ABC")
            assert upper_ppm == Decimal(r["prop_ppm"])
            file_bounds.append(upper_ppm)
    constant_median = direct["summaries"]["prop_ppm"]["median"]
    assert len(file_bounds) == direct["n"]
    assert statistics.median(file_bounds) == Decimal(str(constant_median))
    return dict(ratio_upper_median_ppm=ratio_median, constant_upper_median_ppm=constant_median,
                compatible_files=direct["n"], paired_samples=False, included=len(upper), **reported,
                percent_certified_10ppm=100*reported["certain"]/len(upper))


def main():
    if not __debug__ or __version__ != "0.1.0rc1":
        raise RuntimeError("Use 0.1.0rc1 with assertions enabled")
    inputs = {
        "screen": ["check.py", "inputs.json", "moments.json", "moments.csv.gz",
                   "classification.json", "audit.json", "counts.csv", "pairs.csv",
                   "groups-100.csv", "pairs-100.csv.gz", "pairs-1000.csv.gz", "pairs-10000.csv.gz"],
        "isotopes": ["plot.json", "results.json", "counts.csv", "ratios.csv.gz"],
        "precision_scan": ["summary.json", "direct.csv"],
    }
    hashes = {f"{folder}/{name}": digest(BASE / folder / name)
              for folder, names in inputs.items() for name in names}
    records, fraction, selected = screen()
    comparison = isotope_comparison()
    result = dict(executed=datetime.now().astimezone().isoformat(), version=__version__, seed=None,
                  input_sha256=hashes, screen=records, one_percent_review_fraction=fraction,
                  isotopologues=comparison, unflagged_100ppm=selected, changes_to_prior_decisions=0)
    (HERE / "summary.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("Review fraction", fraction)
    print("Ratio comparison", comparison)
    print("Without flagged records", selected)


if __name__ == "__main__":
    main()
