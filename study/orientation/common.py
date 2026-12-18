"""Shared, local-only arithmetic and provenance for orientation and storage checks."""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp

import csv
import hashlib
import json
import os
import platform
import sys
from collections import Counter
from datetime import datetime
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOFTWARE = _sp.REFERENCE_VERIFIER_DIR
SOURCE = _sp.REFERENCE_VERIFIER_SRC / "reference_verifier"
ORIGINAL = _sp.STUDY_ROOT / "derived"
PREVIOUS = _sp.STUDY_ROOT / "storage_history"
sys.dont_write_bytecode = True
sys.path.insert(0, str(SOFTWARE / "src"))
os.environ["OPENBLAS_NUM_THREADS"] = "1"

import numpy
import reference_verifier
from reference_verifier.formats import read
from reference_verifier.proof import evaluate, propose, save, verify, classify, ppm

LIMIT = Fraction(1, 10000)
if (
    Path(reference_verifier.__file__).resolve().parent != SOURCE
    or reference_verifier.__version__ != "0.1.0rc1"
):
    raise RuntimeError("Use the local release candidate.")


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def metadata(script: str, files: list[Path], seed: int | None = None) -> dict:
    code = [
        SOURCE / name
        for name in [
            "__init__.py",
            "formats.py",
            "proof.py",
            "storage.py",
            "integer.py",
            "masses.json",
        ]
    ]
    inputs = {
        (p.relative_to(HERE.parent).as_posix() if p.is_relative_to(HERE.parent) else "data/" + p.name): digest(p)
        for p in [*files, *code, HERE / "common.py", HERE / script]
    }
    return dict(
        executed=datetime.now().astimezone().isoformat(),
        version=reference_verifier.__version__,
        python=platform.python_version(),
        numpy=numpy.__version__,
        seed=seed,
        input_sha256=inputs,
    )


def csv_rows(path: Path) -> list[dict]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def store(name: str, rows: list[dict]) -> None:
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with (HERE / name).open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, columns)
        writer.writeheader()
        writer.writerows(rows)


def finish(name: str, meta: dict, files: list[str]) -> None:
    meta["output_sha256"] = {f: digest(HERE / f) for f in files}
    meta["finished"] = datetime.now().astimezone().isoformat()
    (HERE / name).write_text(
        json.dumps(meta, indent=2, ensure_ascii=False) + "\n", "utf8"
    )


def generate(
    path: Path, digits: int, model: str, orientation: str | None = None
) -> tuple[dict, str]:
    """Replay the persisted proof against the source file. Do not distribute coordinates."""
    data = read(path, digits, orientation=orientation)
    basis = propose(data["mass"], data["grid"])
    answer = evaluate(data, basis, model, LIMIT)
    target = path.with_suffix(".proof.json")
    save(answer, target)
    replay = verify(target, model, LIMIT, read(path, digits, orientation=orientation))
    if answer != replay:
        raise RuntimeError("Certificate replay mismatch.")
    sha = digest(target)
    target.unlink()
    return answer, sha


def compact(axes: dict) -> dict:
    active = {k: v for k, v in axes.items() if v["status"] != "not_applicable"}
    state = classify([value["status"] for value in active.values()])
    out = {"status": state}
    for axis in "ABC":
        out[axis + "_status"] = (
            axes[axis]["status"] if axis in axes else "not_applicable"
        )
        for metric, field in (("trial_floor_ticks", "trial"), ("upper_ticks", "upper")):
            out[axis + "_" + field + "_ppm"] = (
                ppm(axes[axis][metric]) if axis in axes else None
            )
    return out


def counts(rows: list[dict]) -> dict:
    keys = ["status", "A_status", "B_status", "C_status"]
    return {
        "n": len(rows),
        **{key: dict(Counter(r[key] for r in rows)) for key in keys},
    }
