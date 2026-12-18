"""Replay stored direction and upper-bound records against the original SDF in integer arithmetic."""
import gzip
import json
import multiprocessing as mp
import os
from fractions import Fraction as F

from candidates import HERE, OLD, SDF, __version__, digest, formats, metadata, moments, np, timestamp
from bounds import FINE, get_records
from reference_verifier import integer, storage


def verify_position(bounds, axis, radius, tick):
    """Validate the supplied upper tick and the immediately preceding grid point."""
    assert bounds.proves(axis, radius, F(tick, integer.TICKS))
    assert tick > 0 and not bounds.proves(axis, radius, F(tick - 1, integer.TICKS))


def verify_record(task):
    body, record, reference = task
    atoms = formats.v2000(body.decode("ascii").rstrip().splitlines())
    masses, denom = formats.mass_list([atom[0] for atom in atoms], None)
    grid = [[int(F(v)*20000) for v in atom[1:]] for atom in atoms]
    assert all(n == F(v)*20000 for p, atom in zip(grid, atoms, strict=True)
               for n, v in zip(p, atom[1:], strict=True))
    origin = integer.Bounds.prepare(masses, grid, record["basis"])
    center = integer.Bounds.prepare(masses, grid, record["basis"], truncation=True)
    low_moments = origin.moments[0][0]
    total = sum(masses)
    assert integer.eligible(origin.moments)
    radii = {m:storage.enclosing_radius(grid, m) for m in storage.MODELS[:3]}
    for j in range(3):
        verify_position(origin, j, radii["direct"], record["direct_ticks"][j])
        verify_position(origin, j, radii["binary32"], record["binary32_ticks"][j])
        u = record["truncate_ticks"][j]
        assert (origin.proves(j, radii["truncate"], F(u, integer.TICKS)) or
                center.proves(j, F(1), F(u, integer.TICKS)))
        assert not origin.proves(j, radii["truncate"], F(u-1, integer.TICKS))
        assert not center.proves(j, F(1), F(u-1, integer.TICKS))
        tick = max(record[m+"_ticks"][j] for m in storage.MODELS[:3])
        assert tick == record["union_ticks"][j]
        floor, ceiling = origin.moments[j]
        den = integer.SCALE * total * denom * 20000**2
        a, b = record["sdf"][2*j:2*j+2]
        assert a * den <= floor * FINE < (a+1) * den
        assert (b-1) * den < ceiling * FINE <= b * den
        c, d = record["union"][2*j:2*j+2]
        assert c * integer.TICKS <= a * max(0, integer.TICKS-tick)
        assert d * integer.TICKS >= b * (integer.TICKS+tick)
        assert c <= reference[2*j] and d >= reference[2*j+1]
    if record["union"][0] == 0:
        for branch in ["direct", "binary32"]:
            assert low_moments > 3 * integer.SCALE * total**2 * radii[branch]**2
        shifted = [[v + (v > 0) - (v < 0) for v in row] for row in grid]
        m = integer.brackets(integer.inertia(masses, shifted)[0])[0][0]
        assert m > integer.SCALE * center.cell_quadratic
    return record["id"]


def run():
    start = timestamp()
    proofs = {}
    with gzip.open(HERE / "bounds.jsonl.gz") as inp:
        for r in map(json.loads, inp):
            proofs[r["id"]] = r
    ids, raw = moments()
    reference = {i: row for i, row in enumerate(raw[:, :6].tolist()) if i in proofs}
    for k in reference:
        reference[k] = [n*10**13 for n in reference[k]]
    with (OLD / "proofs.jsonl").open(encoding="ascii") as src:
        for r in map(json.loads, src):
            reference[r["id"]] = r["xyz"]
    workers = int(os.environ.get("QM9_WORKERS", 7))
    iterator = ((b, proofs[k], reference[k]) for k, b in get_records(set(proofs)))
    with mp.Pool(workers) as pool:
        checked = set(pool.imap(verify_record, iterator, chunksize=64))
    assert checked == set(proofs)
    inputs = [SDF, OLD / "proofs.jsonl", OLD / "moments.csv", HERE / "bounds.jsonl.gz",
              HERE / "verify.py", HERE / "bounds.py", HERE / "candidates.py", HERE / "candidates.json"]
    result = dict(started=start, finished=timestamp(), workers=workers, version=__version__, seed=None,
                  inputs_sha256={p.name:digest(p) for p in inputs},
                  verified=len(checked), branch_axis_comparisons=9*len(checked), failures=0,
                  special_positivity_checks=sorted(k for k, r in proofs.items() if r["union"][0] == 0))
    metadata("verify.json", result)
    print(result)


if __name__ == "__main__":
    run()
