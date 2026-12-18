"""Three exact screens of the outward archived and reference moment intervals."""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp
import csv
import datetime
import hashlib
import json
import os
import sys
from pathlib import Path

for var in ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "OPENBLAS_NUM_THREADS"]:
    os.environ[var] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE
SDF = _sp.data_file("qm9_sdf_archive", "gdb9.tar.gz")
SOURCE = _sp.REFERENCE_VERIFIER_SRC
sys.path.insert(0, str(SOURCE))
from reference_verifier import __version__, formats

assert Path(formats.__file__).resolve().is_relative_to(SOURCE)
assert __version__ == "0.1.0rc1"
PPM = (100, 1000, 10000)
SCALE = 10**11


def timestamp():
    return datetime.datetime.now().astimezone().isoformat()


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def metadata(path, values):
    (HERE / path).write_text(json.dumps(values, ensure_ascii=False, indent=2) + "\n", "utf8")


def checked_inputs():
    expected = {
        "moments.csv": "e86f8089850a6347ef2a5bebf151833cfb79de406e9c0a948f31fc0774953013",
        "proofs.jsonl": "496496c04d319d769bc4c6ec4e3a034e76862002df4c1b653439f10b655cf877",
        "pairs.csv": "347cbabdc700e3890ba52fd5409663b11a64d3af126fa23250e6fd6ad351ae30",
        "groups-100.csv": "567ffdce4e6a2f3816f2f050312fc42b1647de97570f113318879a6c73f5a041",
        "inputs.json": "9a41e16469b4f4cc528a02242d5d501069934f08107e6ba90c7574369abf4c5b",
    }
    inputs = [OLD / name for name in expected]
    for p in inputs:
        assert digest(p) == expected[p.name], p
    original = json.loads((OLD / "inputs.json").read_bytes())["files"]
    assert digest(SDF) == original["gdb9.tar.gz"], SDF
    inputs.extend([SDF, *sorted((SOURCE / "reference_verifier").glob("*.py")),
                   SOURCE / "reference_verifier/masses.json"])
    return {p.name: digest(p) for p in inputs}


def moments():
    values = np.zeros((133886, 18), np.int64)
    valid = []
    excluded = []
    seen = set()
    with (OLD / "moments.csv").open(encoding="ascii", newline="") as handle:
        rows = csv.reader(handle)
        columns = next(rows)
        assert columns[15] == "xyz_A_lo" and columns[32] == "cover_C_hi"
        for row in rows:
            k = int(row[0])
            assert k not in seen and row[7] == "1"
            seen.add(k)
            if row[2:4] != ["1", "1"]:
                excluded.append(k)
                continue
            values[k, :] = row[15:33]
            valid.append(k)
    assert len(seen) == 133885
    assert excluded == [4, 5, 23, 24, 486]
    assert values.min() >= 0 and int(values.max()) * 10000 < 2**63
    ids = np.array(valid, np.int64)
    for start in (0, 6):
        assert np.all(values[ids, start:start+6:2] >= values[ids, 12:18:2])
        assert np.all(values[ids, start+1:start+6:2] <= values[ids, 13:18:2])
    return ids, values


def sweep(ids, values, ppm, axes=(0, 2, 4)):
    """Sort by the first lower endpoint. All products fit in signed 64-bit words."""
    den = 10**6 // ppm
    num = den - 1
    key = axes[0]
    order = ids[np.argsort(values[ids, key], kind="stable")]
    lo = values[order, key] * num
    hi = values[order, key+1] * den
    width = np.searchsorted(lo, hi, side="right") - np.arange(len(order)) - 1
    assert width.min() >= 0
    counts = [int(width.sum()), 0, 0]
    selected = []
    block = 384
    for first in range(0, len(order), block):
        stop = min(first + block, len(order))
        sizes = width[first:stop]
        i = np.repeat(np.arange(first, stop), sizes)
        j = i + 1 + np.arange(len(i)) - np.repeat(np.cumsum(sizes) - sizes, sizes)
        i, j = order[i], order[j]
        for n, axis in enumerate(axes[1:], 1):
            keep = ((values[i, axis+1] * den >= values[j, axis] * num) &
                    (values[j, axis+1] * den >= values[i, axis] * num))
            i, j = i[keep], j[keep]
            counts[n] += len(i)
        if len(i):
            selected.append(np.stack((np.minimum(i, j), np.maximum(i, j)), axis=1))
    pairs = np.concatenate(selected)
    pairs = pairs[np.lexsort((pairs[:, 1], pairs[:, 0]))]
    assert not np.any(np.all(pairs[:-1] == pairs[1:], axis=1)) and np.all(pairs[:, 0] < pairs[:, 1])
    return pairs, counts


def statuses(values, pairs, ppm):
    """Return +1 for guaranteed matches, -1 for guaranteed nonmatches and 0 otherwise."""
    den = 10**6 // ppm
    num = den - 1
    i, j = pairs.T
    certain = np.ones(len(i), bool)
    nonmatch = np.zeros(len(i), bool)
    for a in (0, 2, 4):
        certain &= ((den * values[i, a] >= num * values[j, a+1]) &
                    (den * values[j, a] >= num * values[i, a+1]))
        nonmatch |= ((den * values[i, a+1] < num * values[j, a]) |
                     (den * values[j, a+1] < num * values[i, a]))
    assert not (certain & nonmatch).any()
    return certain.astype(np.int8) - nonmatch.astype(np.int8)


def calculate():
    start = timestamp()
    hashes = checked_inputs()
    ids, values = moments()
    with (OLD / "pairs.csv").open(encoding="ascii", newline="") as handle:
        baseline = {(int(r["i"]), int(r["j"])): (int(r["xyz"]), int(r["sdf"])) for r in csv.DictReader(handle)}
    keys = set()
    results = {}
    for ppm in PPM:
        pairs, counts = sweep(ids, values[:, 12:], ppm)
        xyz = statuses(values[:, :6], pairs, ppm)
        sdf = statuses(values[:, 6:12], pairs, ppm)
        broad = statuses(values[:, 12:], pairs, ppm)
        assert (xyz != 0).all() and (sdf != 0).all()
        assert (broad >= 0).all()
        assert ((broad == 0) | ((xyz == 1) & (sdf == 1))).all()
        if ppm == 100:
            assert baseline == {tuple(ij): (int(x > 0), int(y > 0)) for ij, x, y in zip(pairs, xyz, sdf, strict=True)}
        refine = np.unique(pairs[broad == 0])
        keys.update(refine.tolist())
        result = dict(ppm=ppm, records=len(ids), pairs=len(ids)*(len(ids)-1)//2,
                      candidate_counts=counts, candidate_ids=int(len(np.unique(pairs))),
                      certain_broad=int((broad == 1).sum()), refine_ids=len(refine),
                      xyz=int((xyz == 1).sum()), sdf=int((sdf == 1).sum()),
                      gained=int((sdf > xyz).sum()), lost=int((sdf < xyz).sum()),
                      retained=int(((sdf == 1) & (xyz == 1)).sum()))
        results[ppm] = result
        print(result, flush=True)
        np.save(HERE / f"candidates-{ppm}.npy", np.column_stack((pairs, xyz, sdf, broad)).astype(np.int32),
                allow_pickle=False)
    metadata("candidates.json", dict(started=start, finished=timestamp(), seed=None, version=__version__,
             numpy=np.__version__, python=sys.version, sha256=hashes, script_sha256=digest(Path(__file__)),
             screens=results, refinement_count=len(keys),
             temporary_sha256={f.name: digest(f) for f in sorted(HERE.glob("candidates-*.npy"))}))
    print("Files for refinement", len(keys), flush=True)


if __name__ == "__main__":
    calculate()
