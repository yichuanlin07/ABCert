"""Derive descriptive facts from the source tables and verify their stored digests."""

import json
from decimal import Decimal

from common import HERE, csv_rows, digest, finish, metadata


def run():
    files = []
    for name in ("lee", "storage", "five"):
        path = HERE / f"{name}.json"
        record = json.loads(path.read_bytes())
        files.append(path)
        for filename, expected in record["output_sha256"].items():
            if digest(HERE / filename) != expected:
                raise ValueError(f"Hash mismatch: {filename}")
            files.append(HERE / filename)
    meta = metadata("summary.py", files)
    rows = csv_rows(HERE / "lee.csv")
    meta["missing_tables"] = {
        k: [
            r["id"]
            for r in rows
            if r["source"] == k and r["digits"] == "6" and r["available"] == "False"
        ]
        for k in ("input", "standard")
    }
    meta["linear_four_place"] = {}
    for k in ("input", "standard", "archive"):
        subset = [
            r
            for r in rows
            if r["source"] == k and r["digits"] == "4" and r["group"] == "linear"
        ]
        meta["linear_four_place"][k] = {
            status: [r["id"] for r in subset if r["status"] == status]
            for status in ("certain", "counterexample", "undetermined")
        }
    meta["excluded_undetermined"] = [
        dict(id=r["id"], digits=r["digits"], source=r["source"])
        for r in rows
        if r["group"] == "excluded" and r.get("status") == "undetermined"
    ]
    rows = csv_rows(HERE / "five.csv")
    meta["five_tie_files"] = [
        r["id"] for r in rows if r["model"] == "direct" and int(r["ties"])
    ]
    meta["largest_five_place_upper_ppm"] = {}
    for mode in ("direct", "truncate", "binary32", "unknown"):
        high, i, k = max(
            (Decimal(r[a + "_upper_ppm"]), r["id"], a)
            for r in rows
            if r["model"] == mode
            for a in "ABC"
        )
        meta["largest_five_place_upper_ppm"][mode] = dict(
            upper_ppm=str(high), id=i, constant=k
        )
    finish("summary.json", meta, [])


if __name__ == "__main__":
    run()
