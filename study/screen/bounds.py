"""Refine broad undecided cases by the frozen 0.1.0rc1 individual ceilings."""
import gzip
import json
import math
import multiprocessing as mp
import os
import tarfile
from fractions import Fraction as F

from candidates import HERE, OLD, PPM, SDF, SCALE, __version__, digest, formats, metadata, np, timestamp
from reference_verifier import integer, storage, proof

WEIGHTS, MASS_SCALE = formats.mass_list(list("HCNOF"), None)
MASS = dict(zip("HCNOF", WEIGHTS))
FILE_SCALE = 20000
FINE = 10**24


def get_records(needs):
    seen = set()
    with tarfile.open(SDF, "r|gz") as archive:
        for member in archive:
            if member.name != "gdb9.sdf":
                continue
            source = archive.extractfile(member)
            while line := source.readline():
                key = int(line.split(b"_")[1])
                body = [line]
                for atom in source:
                    body.append(atom)
                    if atom.strip() == b"$$$$":
                        break
                if key in needs:
                    assert key not in seen
                    seen.add(key)
                    yield key, b"".join(body)
    assert seen == needs


def file_bounds(record):
    key, body = record
    atoms = formats.v2000(body.decode("ascii").rstrip().splitlines())
    weights = [MASS[x[0]] for x in atoms]
    divisor = math.gcd(MASS_SCALE, *weights)
    weights = [m // divisor for m in weights]
    scale = MASS_SCALE // divisor
    assert all(len(x.partition(".")[2]) == 4 for atom in atoms for x in atom[1:])
    grid = [[2 * int(x.replace(".", "")) for x in atom[1:]] for atom in atoms]
    basis = proof.propose(weights, grid)
    bounds = integer.Bounds.prepare(weights, grid, basis)
    assert integer.eligible(bounds.moments)
    cell = integer.Bounds.prepare(weights, grid, basis, truncation=True)
    assert cell.moments == bounds.moments
    radii = [storage.enclosing_radius(grid, m) for m in storage.MODELS[:3]]
    assert radii[0] == 1 and radii[1] == 2 and 1 <= radii[2] <= 2
    unit = sum(weights) * scale * FILE_SCALE**2 * integer.SCALE
    fine = [k for a, b in bounds.moments for k in (a * FINE // unit, -(-b * FINE // unit))]
    result = dict(id=key, basis=basis, sdf=fine)
    for branch, r in zip(storage.MODELS[:3], radii, strict=True):
        ticks = []
        for j in integer.AXES:
            endpoint = bounds.ceiling(j, r)
            if branch == "truncate":
                endpoint = min(endpoint, cell.ceiling(j, F(1)))
            ticks.append(endpoint)
        result[branch + "_ticks"] = ticks
    ticks = [max(result[k + "_ticks"][j] for k in storage.MODELS[:3]) for j in integer.AXES]
    result["union_ticks"] = ticks
    u = integer.TICKS
    result["union"] = [v for j, t in enumerate(ticks) for v in
                       (max(0, u-t) * fine[2*j] // u, -(-(u+t) * fine[2*j+1] // u))]
    return result


def run():
    start = timestamp()
    config = json.loads((HERE / "candidates.json").read_bytes())
    inputs = {k.split("/")[-1]: v for k, v in config["sha256"].items()}
    assert digest(SDF) == inputs[SDF.name]
    assert digest(OLD / "proofs.jsonl") == inputs["proofs.jsonl"]
    needs = set()
    for ppm in PPM:
        path = HERE / f"candidates-{ppm}.npy"
        assert digest(path) == config["temporary_sha256"][path.name]
        cases = np.load(path, allow_pickle=False)
        needs.update(np.unique(cases[cases[:, 4] == 0, :2]).tolist())
    assert len(needs) == config["refinement_count"]
    with (OLD / "proofs.jsonl").open("rt", encoding="utf8") as handle:
        old = {p["id"]: p for p in map(json.loads, handle)}
    needs.update(old)
    workers = int(os.environ.get("QM9_WORKERS", 7))
    out = HERE / "bounds.jsonl.gz"
    print(timestamp(), "Refining", len(needs), "files on", workers, "workers", flush=True)
    with mp.Pool(workers) as pool, gzip.GzipFile(out, "wb", compresslevel=2, mtime=0) as stream:
        for n, d in enumerate(pool.imap(file_bounds, get_records(needs), chunksize=40), 1):
            if d["id"] in old:
                assert all(v == old[d["id"]][k] for k, v in d.items()), d["id"]
            stream.write((json.dumps(d, separators=(",", ":")) + "\n").encode("ascii"))
            if n % 5000 == 0 or n == len(needs):
                print(timestamp(), n, flush=True)
    assert len(needs) == n
    metadata("bounds.json", dict(started=start, finished=timestamp(), workers=workers,
             version=__version__, inputs={"candidates.json":digest(HERE / "candidates.json"),
             "bounds.py":digest(HERE / "bounds.py"), "candidates.py":digest(HERE / "candidates.py")},
             seed=None, fine_units=FINE, ticks=integer.TICKS,
             records=n, compared_to_third=len(old), changed=0, output_sha256=digest(out)))


if __name__ == "__main__":
    run()
