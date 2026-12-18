"""Check the study manifest and recompute selected manuscript counts."""
import csv
from decimal import Decimal
from hashlib import file_digest
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def record(name):
    return json.loads((ROOT / name).read_bytes())


def check(label, actual, expected):
    if actual != expected:
        raise ValueError(f"{label} expected {expected}, found {actual}")
    print(label, actual)


def main():
    entries = set()
    for line in (ROOT / "MANIFEST.sha256").read_text("utf8").splitlines():
        expected, name = line.split("  ", 1)
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT) or name in entries:
            raise ValueError(f"Invalid manifest entry {name}")
        entries.add(name)
        with path.open("rb") as f:
            if file_digest(f, "sha256").hexdigest() != expected:
                raise ValueError(f"SHA-256 mismatch for {name}")
    print("Verified manifest entries", len(entries))

    replay = record("validation/archives.json")
    counts = []
    for model in ("direct", "storage"):
        table = rows(f"validation/{model}.csv")
        if replay[model]["reverified"] != len(table) or replay[model]["changed_status"] != 0:
            raise ValueError(f"Incomplete replay for {model}")
        if any(int(v) for r in table for k, v in r.items() if k.endswith("_delta")):
            raise ValueError(f"Changed endpoint for {model}")
        counts.append(len(table))
    check("Certificates (direct, union, total)", counts + [sum(counts)], [2645, 2048, 4693])
    check("Cross-check", record("validation/cross.json")["summary"],
          {"python_to_haskell": 40, "haskell_to_python": 40, "rejected_by": 1})

    controlled = rows("precision_scan/files.csv")
    check("Controlled exports", len(controlled), 10472)
    five = [r for r in rows("precision_scan/scan.csv") if r["d"] == "5" and r["ppm"] == "100"]
    check("Five places at 100 ppm (radius rule, file-specific)",
          [sum(int(r[k]) for r in five) for k in ("rule_pre_n", "mixed_cert_n")], [2616, 2618])
    direct = rows("precision_scan/direct_all_scan.csv")
    check("Tolerances, disagreements, missed excesses",
          [len(direct), sum(int(r["first_mixed_diff_n"]) for r in direct),
           sum(int(r["first_pass_trial_exceeds_n"]) for r in direct)], [481, 126, 12])
    qm9 = [r for r in rows("precision_scan/direct.csv") if r["source"] == "QM9"]
    check("Compatible QM9 count and medians (ppm)",
          [len(qm9)] + [f"{median(Decimal(r[key]) for r in qm9):.2f}"
                        for key in ("actual_ppm", "prop_ppm")], [2017, "13.94", "112.51"])
    vertices = rows("vertices/vertices.csv")
    check("Files, geometries and vertices",
          [len(vertices), len({r["id"] for r in vertices}), sum(int(r["vertices"]) for r in vertices)],
          [30, 15, 1871872])
    for r in vertices:
        if not Decimal(r["software_lower"]) < Decimal(r["vertex_max"]) < Decimal(r["software_upper"]):
            raise ValueError(f"Vertex outside bounds for {r['id']}")

    screen = {int(r["ppm"]): r for r in rows("screen/counts.csv")}
    for ppm, expected in [(100, [8, 6, 14, 0, 295]), (1000, [11, 9, 20, 541, 1092]),
                          (10000, [660, 618, 1278, 335928, 53830])]:
        r = screen[ppm]
        n, pairs = int(r["records"]), int(r["pairs"])
        if (n, pairs) != (133880, 8961860260) or pairs != n * (n - 1) // 2:
            raise ValueError("Incorrect pair count")
        if int(r["flips"]) != int(r["open_flips"]) or sum(int(r[k]) for k in
                ("certified_match", "certified_nonmatch", "unresolved")) != pairs:
            raise ValueError(f"Inconsistent screen for {ppm} ppm")
        check(f"{ppm} ppm (gains, losses, open changes, guaranteed matches, open pairs)",
              [int(r[k]) for k in ("gained", "lost", "open_flips", "certified_match", "unresolved")], expected)

    isotopes = rows("isotopes/counts.csv")
    matched, = [r for r in isotopes if (r["method"], r["tolerance_ppm"], r["isotope"]) == ("matched", "10", "all")]
    check("Direction pairing at 10 ppm", [int(matched[k]) for k in
          ("included", "certain", "counterexample", "undetermined", "excluded")], [51667, 50004, 1487, 176, 56])
    check("Timed pairs, medians", [len(rows("performance/performance.csv")),
                                  2 * len(rows("performance/medians.csv"))], [308, 56])


if __name__ == "__main__":
    main()
