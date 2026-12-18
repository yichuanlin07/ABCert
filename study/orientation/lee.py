"""Recheck both Gaussian orientations for each Lee log, with separate re-export controls."""

import hashlib
import json
import re
import tarfile
import tempfile
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

from common import (
    _sp,
    HERE,
    ORIGINAL,
    PREVIOUS,
    compact,
    counts,
    csv_rows,
    finish,
    generate,
    metadata,
    store,
)
import cclib
import numpy as np


def rewrite(
    folder: Path, name: str, elements: list[str], coords: list, key: str, ties: list
) -> Path:
    """Use nearest decimal with ties to even from the named source only."""
    out = [str(len(elements)), f"Lee {key} d=4 from {name} ties-to-even"]
    for i, (element, vector) in enumerate(zip(elements, coords, strict=True), 1):
        tokens = [element]
        for axis, number in zip("xyz", vector, strict=True):
            units = Fraction(number) * 10000
            value = f"{Decimal(round(units)) / 10000:.4f}"
            if units.denominator == 2:
                ties.append(
                    dict(
                        id=key,
                        source=name,
                        atom=i,
                        element=element,
                        axis=axis,
                        source_A=str(Decimal(units.numerator) / 20000),
                        rewrite_A=value,
                    )
                )
            tokens.append(value)
        out.append(" ".join(tokens))
    path = folder / (name + ".xyz")
    path.write_bytes(("\n".join(out) + "\n").encode("ascii"))
    return path


def moments(coords: list, masses: list) -> np.ndarray:
    xyz = np.array(coords, float)
    weights = np.array(masses, float)
    xyz -= np.average(xyz, axis=0, weights=weights)
    scatter = (xyz.T * weights) @ xyz
    return np.linalg.eigvalsh(np.eye(3) * np.trace(scatter) - scatter)


def coordinates(data: dict) -> list:
    return [
        [Fraction(x, 2 * 10 ** data["digits"]) for x in row] for row in data["grid"]
    ]


def run():
    raw = _sp.data_file("lee_raw_archive", "raw_outputs.tar.xz")
    logs = ORIGINAL / "gaussian.json"
    issues = ORIGINAL / "log_flow.json"
    exclusions = ORIGINAL / "G16_excluded.json"
    history = PREVIOUS / "regression.csv"
    meta = metadata("lee.py", [raw, logs, issues, exclusions, history])
    meta.update(
        cclib=cclib.__version__,
        model="direct",
        ppm=100,
        source="Last selected six-place table. Separate nearest-even four-place rewrites from each table and from archive origin where available.",
        actual_ppm="Numerical ordered moment ratio against the named source. Six-place Input vs archive origin only when paired. No reference for six-place Standard.",
        missing="Unavailable or absent orientations excluded from denominators. Cohorts follow archived exclusions.",
    )
    flow = json.loads(issues.read_text())
    known = {r["id"]: r for r in json.loads(logs.read_text(), parse_float=str)}
    linear = set(json.loads(exclusions.read_text()))
    excluded = {path.split("/")[1]: reason for path, reason in flow["failures"]}
    excluded.update({i: "duplicate of " + j for i, j in flow["duplicates"]})
    old = {
        (row["id"], row["source"]): row
        for row in csv_rows(history)
        if row["source"] in ("G4", "G16")
    }
    rows = []
    ties = []
    paired = []
    replayed = 0
    unchanged = 0
    with (
        tempfile.TemporaryDirectory(dir=HERE) as folder,
        tarfile.open(raw, "r|xz") as archive,
    ):
        folder = Path(folder)
        path = folder / "lee.log"
        for item in archive:
            match = re.fullmatch(r"calcs/(\d+)/fudging/calc\.log", item.name)
            if not match:
                continue
            key = match[1]
            rawlog = archive.extractfile(item).read()
            logsha = hashlib.sha256(rawlog).hexdigest()
            path.write_bytes(rawlog)
            if key not in known and key not in excluded:
                raise ValueError(f"Unknown log {key}.")
            enrolled = key in known
            if enrolled and logsha != known[key]["sha256"]:
                raise ValueError(f"Source hash mismatch at {key}.")
            group = (
                "excluded"
                if not enrolled
                else "linear"
                if key in linear
                else "nonlinear"
            )
            base = dict(
                id=key,
                group=group,
                previous_exclusion=excluded.get(key),
                member=item.name,
                log_sha256=logsha,
            )
            current = {}
            for heading in ("input", "standard", "archive"):
                if heading == "archive" and not enrolled:
                    continue
                if heading != "archive":
                    tag = (heading.title() + " orientation:").encode("ascii")
                    if not any(line.strip() == tag for line in rawlog.splitlines()):
                        for d in (6, 4):
                            rows.append(
                                dict(
                                    **base,
                                    source=heading,
                                    digits=d,
                                    available=False,
                                    reason="missing table",
                                )
                            )
                        continue
                for d in [4] if heading == "archive" else [6, 4]:
                    source = None
                    nties = len(ties)
                    if d == 6:
                        record, sha = generate(path, 6, "direct", heading)
                        elements = record["input"]["elements"]
                        coords = coordinates(record["input"])
                        if enrolled and heading == "input":
                            source = known[key]["origin"]
                            expected = [
                                [Fraction(x) for x in row]
                                for row in known[key]["printed"]
                            ]
                            if elements != known[key]["atoms"] or coords != expected:
                                raise ValueError(f"Input coordinates changed at {key}.")
                    else:
                        if heading == "archive":
                            elements = known[key]["atoms"]
                            coords = known[key]["origin"]
                        source = coords
                        xyz = rewrite(folder, heading, elements, coords, key, ties)
                        record, sha = generate(xyz, 4, "direct")
                    replayed += 1
                    data = record["input"]
                    row = dict(
                        **base,
                        source=heading,
                        digits=d,
                        available=True,
                        reason=record.get("reason"),
                        constants=record.get("assessed_constants", "ABC"),
                        n_atoms=len(data["grid"]),
                        ties=len(ties) - nties,
                        file_sha256=data["sha256"],
                        proof_sha256=sha,
                        **compact(record["axes"]),
                    )
                    if source is not None:
                        diff = (
                            np.abs(
                                moments(source, data["mass"])[-len(row["constants"]) :]
                                / moments(coordinates(data), data["mass"])[
                                    -len(row["constants"]) :
                                ]
                                - 1
                            )
                            * 1e6
                        )
                        row["actual_max_ppm"] = float(max(diff))
                        for axis, val in zip(row["constants"], diff, strict=True):
                            row["actual_" + axis + "_ppm"] = float(val)
                    prior = (
                        "G16"
                        if heading == "input" and d == 6
                        else "G4"
                        if heading == "archive"
                        else None
                    )
                    if (key, prior) in old:
                        expected = old[key, prior]
                        for name in ("status", "A_status", "B_status", "C_status"):
                            if expected[name] != row[name]:
                                raise ValueError(
                                    f"Definitive decision changed at {key}, {heading} d={d}, {name}."
                                )
                        unchanged += 1
                    rows.append(row)
                    current[heading, d] = row
            for d in (6, 4):
                a = current.get(("input", d))
                b = current.get(("standard", d))
                ref = current.get(("archive", d))
                if a and b:
                    paired.append(
                        dict(
                            id=key,
                            group=group,
                            digits=d,
                            input_status=a["status"],
                            standard_status=b["status"],
                            different_file_decision=a["status"] != b["status"],
                            different_axis_decision=any(
                                a[x + "_status"] != b[x + "_status"] for x in "ABC"
                            ),
                            input_max_upper_ppm=max(
                                float(a[x + "_upper_ppm"]) for x in a["constants"]
                            ),
                            standard_max_upper_ppm=max(
                                float(b[x + "_upper_ppm"]) for x in b["constants"]
                            ),
                            archive_status=ref["status"] if ref else None,
                            archive_input_decisions_differ=ref["status"] != a["status"]
                            if ref
                            else None,
                        )
                    )
    if len(set(r["id"] for r in rows)) != 82 or unchanged != 116:
        raise ValueError(
            f"Missing logs or controls. Historical comparisons {unchanged}."
        )
    meta.update(
        logs=82, issued_and_replayed=replayed, unchanged_prior_records=unchanged
    )
    meta["tables"] = {}
    meta["paired"] = {}
    for group in ("nonlinear", "linear", "enrolled", "excluded", "all"):

        def select(r):
            return (
                group == "all"
                or r["group"] == group
                or (group == "enrolled" and r["group"] != "excluded")
            )

        for d in (6, 4):
            for heading in ("input", "standard", "archive"):
                selected = [
                    r
                    for r in rows
                    if r["source"] == heading
                    and r["digits"] == d
                    and select(r)
                    and r["available"]
                ]
                if not selected:
                    continue
                actual = [r for r in selected if r.get("actual_max_ppm") is not None]
                meta["tables"][f"{group}_{heading}{d}"] = dict(
                    **counts(selected),
                    ties=sum(r["ties"] for r in selected),
                    tie_files=[r["id"] for r in selected if r["ties"]],
                    observed_n=len(actual),
                    observed_excess_ids=[
                        r["id"] for r in actual if r["actual_max_ppm"] > 100
                    ]
                    if actual
                    else None,
                )
            pairs = [r for r in paired if r["digits"] == d and select(r)]
            meta["paired"][f"{group}_{d}"] = dict(
                n=len(pairs),
                file_changes=[r["id"] for r in pairs if r["different_file_decision"]],
                axis_changes=[r["id"] for r in pairs if r["different_axis_decision"]],
                archive_changes=[
                    r["id"] for r in pairs if r["archive_input_decisions_differ"]
                ]
                if d == 4
                else None,
            )
    store("lee.csv", rows)
    store("lee-ties.csv", ties)
    store("lee-paired.csv", paired)
    finish("lee.json", meta, ["lee.csv", "lee-ties.csv", "lee-paired.csv"])
    for key, tab in meta["tables"].items():
        print(key, tab["status"], tab["ties"], tab["observed_excess_ids"])
    print(meta["paired"])


if __name__ == "__main__":
    run()
