"""Rebuild both archived storage comparisons and test five-place exports of the first sample."""

import argparse
import hashlib
import json
import tarfile
import tempfile
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D, ROUND_HALF_EVEN
from fractions import Fraction
from pathlib import Path

from common import (
    _sp,
    HERE,
    ORIGINAL,
    compact,
    counts,
    csv_rows,
    finish,
    generate,
    metadata,
    store,
)
from reference_verifier.storage import representable


def parse_sources(sdf: Path, xyz: Path, want: set[int]) -> tuple[dict, dict]:
    archived = {}
    originals = {}
    with tarfile.open(sdf, "r|gz") as archive:
        for item in archive:
            if item.name != "gdb9.sdf":
                continue
            lines = []
            for line in archive.extractfile(item):
                lines.append(line)
                if line.strip() != b"$$$$":
                    continue
                key = int(lines[0].split(b"_")[1])
                if key in want:
                    if key in archived:
                        raise ValueError("Duplicate SDF identifier.")
                    n = int(lines[3][:3])
                    frame = [
                        (
                            r[31:34].decode().strip(),
                            *[r[k : k + 10].decode().strip() for k in (0, 10, 20)],
                        )
                        for r in lines[4 : 4 + n]
                    ]
                    archived[key] = (frame, hashlib.sha256(b"".join(lines)).hexdigest())
                lines = []
    with tarfile.open(xyz, "r|bz2") as archive:
        for item in archive:
            if not item.name.endswith(".xyz"):
                continue
            key = int(item.name.rsplit("_", 1)[1][:-4])
            if key not in want:
                continue
            text = archive.extractfile(item).read()
            lines = text.decode("ascii").replace("*^", "e").splitlines()
            if key in originals or int(lines[1].split()[1]) != key:
                raise ValueError("XYZ identifier mismatch.")
            n = int(lines[0])
            frame = [line.split()[:4] for line in lines[2 : 2 + n]]
            originals[key] = (frame, hashlib.sha256(text).hexdigest())
    if set(archived) != want or set(originals) != want:
        raise ValueError("Incomplete matched archival files.")
    return archived, originals


def five(job: tuple[int, list, str]) -> list[dict]:
    """Issue the union proof. Each constituent branch has its own verified axes."""
    key, frame, reference_sha = job
    lines = [str(len(frame)), f"QM9 {key} d=5 ties-to-even"]
    ties = 0
    for atom, *xyz in frame:
        raw = [D(x) for x in xyz]
        ties += sum(abs(x * 100000 - int(x * 100000)) == D("0.5") for x in raw)
        values = [str(x.quantize(D("0.00001"), rounding=ROUND_HALF_EVEN)) for x in raw]
        lines.append(" ".join([atom, *values]))
    with tempfile.TemporaryDirectory(dir=HERE) as folder:
        path = Path(folder) / "five.xyz"
        path.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
        record, sha = generate(path, 5, "unknown")
    if set(record["branches"]) != {"direct", "binary32", "truncate"}:
        raise ValueError(f"Missing branch at {key}")
    return [
        dict(
            id=key,
            model=mode,
            xyz_sha256=reference_sha,
            input_sha256=record["input"]["sha256"],
            ties=ties,
            proof_sha256=sha,
            replayed=True,
            **compact(value["axes"]),
        )
        for mode, value in {**record["branches"], "unknown": record}.items()
    ]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    archives = [_sp.data_file("qm9_sdf_archive", "gdb9.tar.gz"),
                _sp.data_file("qm9_xyz_archive", "dsgdb9nsd.xyz.tar.bz2")]
    selection = [
        ORIGINAL / f"{key}_ids.json" for key in ("archive", "second")
    ]
    sources = [
        ORIGINAL / f"{key}_flow.csv" for key in ("archive", "second")
    ]
    meta = metadata("qm9.py", archives + selection + sources)
    groups = [set(json.loads(p.read_bytes())) for p in selection]
    if [len(g) for g in groups] != [2048, 4096] or groups[0] & groups[1]:
        raise ValueError("Unexpected sample selection.")
    meta["original_sample_seeds"] = [20261217, 20261218]
    files, raw = parse_sources(*archives, set.union(*groups))
    detail = []
    gaps = []
    summaries = []
    for batch, ids in enumerate(groups, 1):
        historic = {int(r["id"]): r for r in csv_rows(sources[batch - 1])}
        for key in sorted(ids):
            table, sdf_sha = files[key]
            frame, xyz_sha = raw[key]
            maximum = D(0)
            ties = outside = errors = direct = 0
            for index, (xyz, sdf) in enumerate(zip(frame, table, strict=True), 1):
                if xyz[0] != sdf[0]:
                    raise ValueError("Element mismatch.")
                for axis, original, stored in zip("xyz", xyz[1:], sdf[1:], strict=True):
                    x = D(original)
                    y = D(stored)
                    target = Fraction(y) * 10000
                    midpoint = representable(Fraction(x))
                    rounded = round(midpoint * 10000)
                    delta = abs(x - y)
                    maximum = max(maximum, delta)
                    error = rounded != target
                    errors += error
                    direct += round(Fraction(x) * 10000) != target
                    outside += delta > D("0.00005")
                    ties += delta == D("0.00005")
                    if error or delta >= D("0.00005"):
                        gaps.append(
                            dict(
                                batch=batch,
                                id=key,
                                atom=index,
                                axis=axis,
                                input=original,
                                stored=stored,
                                binary32=str(midpoint),
                                output_grid=rounded,
                                gap=str(delta),
                                is_tie=delta == D("0.00005"),
                            )
                        )
            if (
                errors
                or bool(outside) != (historic[key]["status"] == "difference")
                or maximum != D(historic[key]["max_abs_difference"])
            ):
                raise ValueError(f"Historical storage disagreement at {key}.")
            detail.append(
                dict(
                    id=key,
                    batch=batch,
                    xyz_sha256=xyz_sha,
                    sdf_sha256=sdf_sha,
                    components=3 * len(frame),
                    direct_tie_even_mismatches=direct,
                    excess=outside,
                    ties=ties,
                    binary_mismatches=errors,
                    max_gap=str(maximum),
                )
            )
        d = [r for r in detail if r["batch"] == batch]
        summary = {
            k: sum(r[k] for r in d)
            for k in (
                "components",
                "direct_tie_even_mismatches",
                "excess",
                "ties",
                "binary_mismatches",
            )
        }
        summary.update(
            files=len(d),
            exception_files=sum(bool(r["excess"]) for r in d),
            max_gap=str(max(D(r["max_gap"]) for r in d)),
        )
        summaries.append(summary)
        print(summary, flush=True)
    store("storage.csv", detail)
    store("exceptions.csv", gaps)
    meta["batches"] = summaries
    finish("storage.json", meta, ["storage.csv", "exceptions.csv"])
    jobs = [(key, *raw[key]) for key in sorted(groups[0])]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows = [row for case in pool.map(five, jobs, chunksize=4) for row in case]
    store("five.csv", rows)
    meta["five"] = {
        mode: counts([r for r in rows if r["model"] == mode])
        for mode in ("direct", "truncate", "binary32", "unknown")
    }
    meta["five_ties"] = sum(r["ties"] for r in rows if r["model"] == "direct")
    meta["five_replays"] = len({r["id"] for r in rows if r["replayed"]})
    meta["five_construction"] = (
        "XYZ decimal reference -> 5 decimal places, nearest ties to even. No binary conversion of input."
    )
    finish("five.json", meta, ["five.csv"])
    print(meta["five"], flush=True)


if __name__ == "__main__":
    main()
