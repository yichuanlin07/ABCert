"""Replay two declared storage models against the preceding 4,693-row software run.

Run from study/ with python -B storage_history/compare.py.
Only local sources are read. This compares implementation versions, not reference errors.
"""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import sys
import tarfile
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from datetime import datetime
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
REVISION = HERE.parent
SOURCE = _sp.REFERENCE_VERIFIER_SRC
LEE = _sp.data_file("lee_raw_archive", "raw_outputs.tar.xz")
QM9 = _sp.data_file("qm9_sdf_archive", "gdb9.tar.gz")
MODULE = SOURCE / "reference_verifier"
sys.dont_write_bytecode = True
sys.path.insert(0, str(SOURCE))
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy as np
import reference_verifier as package
from reference_verifier.formats import ELEMENTS, read
from reference_verifier.proof import evaluate, propose, report

VERSION = "0.1.0rc1"
SETTINGS = {
    "NCI4": ("direct", 4, 512),
    "G16": ("direct", 6, 58),
    "G4": ("direct", 4, 58),
    "QM9": ("direct", 4, 2017),
    "expanded": ("binary32", 4, 2048),
}
LIMIT = Fraction(1, 10000)


@dataclass(frozen=True)
class Frame:
    """A read-only, in-memory coordinate record for the package reader."""
    suffix: str
    content: bytes

    def read_bytes(self) -> bytes:
        return self.content


def digest(path: Path) -> str:
    """Hash one source without loading a complete archive into memory."""
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(condition: bool, description: str) -> None:
    if not condition:
        raise ValueError(description)


def indexed(path: Path) -> dict:
    with path.open(encoding="utf-8-sig") as stream:
        rows = json.load(stream, parse_float=str)
    lookup = {str(r["id"]): r for r in rows}
    require(len(lookup) == len(rows), f"Duplicate input ID in {path.name}")
    return lookup


def read_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def check_version() -> None:
    require(Path(package.__file__).resolve().parent == MODULE, "Incorrect import path.")
    require(package.__version__ == VERSION, f"Expected {VERSION} in {MODULE}")


def lee_frames(data: Path, ids: set[str]) -> dict:
    """Re-read the final Input orientation and the high-precision archive fields."""
    expected = indexed(data / "gaussian.json")
    selected = {}
    with tarfile.open(LEE, "r|xz") as archive:
        for entry in archive:
            match = re.fullmatch(r"calcs/(\d+)/fudging/calc\.log", entry.name)
            if not match or match[1] not in ids:
                continue
            key = match[1]
            payload = archive.extractfile(entry).read()
            sha = hashlib.sha256(payload).hexdigest()
            require(sha == expected[key]["sha256"], f"Lee digest mismatch {key}")
            text = payload.decode("latin1")
            lines = text.rsplit("Input orientation:", 1)[1].splitlines()
            printed = []
            for line in lines[5:]:
                if line.strip().startswith("----"):
                    break
                tokens = line.split()
                require(len(tokens) == 6, f"Unexpected input orientation {key}")
                printed.append([ELEMENTS[int(tokens[1])-1], *tokens[3:]])
            block = "".join(x.strip() for x in text[text.rindex("1\\1\\"):].splitlines())
            atoms = block.split("\\\\")[3].split("\\")[1:]
            rewritten = []
            for field in atoms:
                values = field.split(",")
                rounded = [f"{Decimal(x):.4f}" for x in values[-3:]]
                rewritten.append([values[0].split("(")[0], *rounded])
            for source, rows in (("G16", printed), ("G4", rewritten)):
                require((source, key) not in selected, f"Duplicate Lee log {key}")
                require([x[0] for x in rows] == expected[key]["atoms"], f"Atom mismatch {key}")
                text = f"{len(rows)}\n{source} {key}\n" + "".join(" ".join(row)+"\n" for row in rows)
                selected[source, key] = Frame(".xyz", text.encode("ascii"))
    require(len(selected) == 2*len(ids), "Missing Lee log.")
    return selected


def source_frames(data: Path, entries: list[dict]) -> dict:
    """Read archived QM9 SDF bytes, the original NCI XYZ exports and Lee logs."""
    groups = {name: {r["id"] for r in entries if r["source"] == name} for name in SETTINGS}
    require(groups["G4"] == groups["G16"], "Lee IDs no longer paired.")
    require(groups["QM9"] <= groups["expanded"], "Unpaired QM9 IDs.")
    frames = lee_frames(data, groups["G4"])
    nci = indexed(data / "nci.json")
    for key in groups["NCI4"]:
        frames["NCI4", key] = Frame(".xyz", nci[key]["xyz"].encode("ascii"))
    with tarfile.open(QM9, "r|gz") as archive:
        for entry in archive:
            if entry.name != "gdb9.sdf":
                continue
            lines = []
            for line in archive.extractfile(entry):
                lines.append(line)
                if line.strip() != b"$$$$":
                    continue
                key = str(int(lines[0].split(b"_")[1]))
                if key in groups["expanded"]:
                    require(("expanded", key) not in frames, f"Duplicate QM9 record {key}")
                    record = Frame(".sdf", b"".join(lines))
                    frames["expanded", key] = record
                    if key in groups["QM9"]:
                        frames["QM9", key] = record
                lines = []
    require(len(frames) == len(entries), "Input frame count mismatch.")
    return frames


def compare_one(job: tuple[dict, Frame]) -> dict:
    """Run the current package without supplying previous directions or endpoints."""
    check_version()
    old, frame = job
    source, key, model = old["source"], old["id"], old["model"]
    digits = SETTINGS[source][1]
    data = read(frame, digits)
    basis = propose(data["mass"], data["grid"])
    computed = evaluate(data, basis, model, LIMIT)
    require(computed["version"] == VERSION, "Proof version mismatch.")
    result = report(computed, None, "generation")
    record = dict(source=source, id=key, model=model, digits=digits, input_sha256=data["sha256"],
                  old_status=old["status"], new_status=result["status"])
    changed_status = []
    changed_ppm = []
    if result["status"] != old["status"]:
        changed_status.append("file")
    for axis in "ABC":
        fields = result["axes"][axis]
        status = axis + "_status"
        record["old_"+status] = old[status]
        record["new_"+status] = fields["status"]
        if old[status] != fields["status"]:
            changed_status.append(axis)
        for endpoint in ("trial_ppm", "upper_ppm"):
            column = f"{axis}_{endpoint}"
            record["old_"+column] = old[column]
            record["new_"+column] = fields[endpoint]
            if fields[endpoint] is None:
                record["delta_"+column] = ""
                changed_ppm.append(column)
            else:
                difference = Decimal(fields[endpoint]) - Decimal(old[column])
                record["delta_"+column] = str(difference)
                if difference != 0:
                    changed_ppm.append(column)
    record["changed_status"] = ",".join(changed_status)
    record["changed_endpoints"] = ",".join(changed_ppm)
    return record


def describe(rows: list[dict]) -> dict:
    """Count changed file and axis decisions and exact ppm endpoint differences."""
    def axis_summary(axis: str) -> dict:
        out = dict(classification_changes=sum(r["old_"+axis+"_status"] != r["new_"+axis+"_status"] for r in rows))
        for endpoint in ("trial_ppm", "upper_ppm"):
            name = "delta_"+axis+"_"+endpoint
            differences = [abs(Decimal(r[name])) for r in rows if r[name] != ""]
            out[endpoint] = dict(changes=sum(v != 0 for v in differences)+len(rows)-len(differences),
                                 missing=len(rows)-len(differences),
                                 max_absolute_delta_ppm=str(max(differences)) if differences else None)
        return out
    return dict(rows=len(rows), old_status=dict(Counter(r["old_status"] for r in rows)),
                new_status=dict(Counter(r["new_status"] for r in rows)),
                file_status_changes=sum(r["old_status"] != r["new_status"] for r in rows),
                rows_with_status_changes=sum(bool(r["changed_status"]) for r in rows),
                rows_with_endpoint_changes=sum(bool(r["changed_endpoints"]) for r in rows),
                axes={axis:axis_summary(axis) for axis in "ABC"})


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    check_version()
    started = datetime.now().astimezone().isoformat()
    previous = HERE / "regression.csv"
    origin = REVISION / "derived"
    entries = read_rows(previous)
    require(len(entries) == len({(row["source"],row["id"]) for row in entries}) == 4693, "Wrong record keys.")
    expected = {
        previous: "5399a1687ead092229cf1096930f13baa53bff5a30b6aec3dd96b140d2aa2dba",
        origin / "nci.json": "9b27331edbb1e194f1f90b7902a8568b18d556a8c91b8835dbdc81d44c20f6c8",
        origin / "gaussian.json": "f10bf4b59f3484d7f82701e42d428939a141c2faaa301be5855988676567818d",
    }
    for path, value in expected.items():
        require(digest(path) == value, f"Input digest mismatch at {path.name}.")
    hashes = {path.name: digest(path) for path in [*expected, Path(__file__), QM9, LEE]}
    for path in [*MODULE.glob("*.py"),MODULE/"masses.json"]:
        hashes[path.relative_to(REVISION).as_posix()] = digest(path)
    for name,(model,_,size) in SETTINGS.items():
        selected = [r for r in entries if r["source"] == name]
        require(len(selected) == size and all(r["model"] == model for r in selected), f"Unexpected cohort {name}.")
    frames = source_frames(origin, entries)
    print(f"{len(frames)} inputs ready. Package {package.__version__}.",flush=True)
    jobs = [(row, frames[row["source"],row["id"]]) for row in entries]
    results = []
    output = HERE / "compare.csv"
    with output.open("w",newline="",encoding="utf8") as stream:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for index,row in enumerate(pool.map(compare_one,jobs,chunksize=8)):
                if index == 0:
                    writer = csv.DictWriter(stream,list(row))
                    writer.writeheader()
                writer.writerow(row)
                results.append(row)
                if row["changed_status"]:
                    stream.flush()
                    print("CLASSIFICATION CHANGE",json.dumps(row),flush=True)
                if len(results)%512 == 0:
                    stream.flush()
                    print(len(results), flush=True)
    for path in [*MODULE.glob("*.py"),MODULE/"masses.json"]:
        require(hashes[path.relative_to(REVISION).as_posix()] == digest(path), "Software changed during test.")
    summary = dict(started=started,finished=datetime.now().astimezone().isoformat(),
                   version=package.__version__,previous_version="0.1.0.dev0",
                   python=platform.python_version(),numpy=np.__version__,seed=None,tolerance_ppm=100,
                   scopes=["direct","binary32"],inputs_sha256=hashes,output_sha256=digest(output),
                   previous_comparator="status, A/B/C_status, A/B/C_trial_ppm, A/B/C_upper_ppm",
                   precision="Printed decimal endpoints in ppm. Differences are new minus old.",
                   data_sources="QM9 archived SDF, Lee final Input orientation and a four-place archive rewrite, NCI saved XYZ exports.",
                   total=describe(results),
                   models={model:describe([r for r in results if r["model"]==model]) for model in ("direct","binary32")},
                   cohorts={name:describe([r for r in results if r["source"]==name]) for name in SETTINGS})
    (HERE / "compare.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
    print(json.dumps(summary["total"]),flush=True)
    if summary["total"]["rows_with_status_changes"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
