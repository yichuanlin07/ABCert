"""Regenerate software endpoints and separately verify finite vertex maxima."""
import argparse
import csv
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
import mpmath as mp
from enumerate_math import DPS, eigen, enumerate_one, number

from vertex_paths import HERE, STUDY, REFERENCE_VERIFIER_SRC as SOURCE, output_directory

DERIVED = STUDY / "derived"
DIRECT = STUDY / "precision_scan" / "direct.csv"
MASSES = SOURCE / "reference_verifier" / "masses.json"
getcontext().prec = 84
mp.mp.dps = 100


def stamp():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs():
    paths = [HERE / "vertices.csv", HERE / "summary.json", DIRECT, MASSES]
    paths += [DERIVED / f"{name}.json" for name in ("gaussian", "nci", "archive_pairs")]
    return {p.relative_to(STUDY).as_posix(): p for p in paths}


def read_json(p):
    return json.loads(p.read_text("utf-8-sig"), parse_float=D)


def table(path):
    with path.open("r",encoding="utf-8-sig",newline="") as src:
        return list(csv.DictReader(src))


def select():
    """Apply the six-atom cutoff to all direct evaluations, then check the published IDs."""
    files = {"NCI4":"nci","G16":"gaussian","G4":"gaussian","QM9":"archive_pairs"}
    refs = {}
    for name in sorted(set(files.values())):
        data = read_json(DERIVED / f"{name}.json")
        refs[name] = {str(r["id"]):r for r in data}
        assert len(data)==len(refs[name])
    original = table(DIRECT)
    assert len(original)==len(set((r["source"],r["id"]) for r in original))==2645
    keep = {}
    for row in original:
        key = row["source"],row["id"]
        ref = refs[files[key[0]]][key[1]]
        assert len(ref["atoms"]) == int(row["n_atoms"])
        if len(ref["atoms"])<=6:
            assert key[0] in {"G4", "G16"}
            keep[key] = ref, row
    prior = table(HERE / "vertices.csv")
    old = {(r["source"],r["id"]):r for r in prior}
    meta = read_json(HERE / "summary.json")
    assert digest(HERE / "vertices.csv") == meta["output_sha256"]
    assert digest(MASSES) == meta["software_sha256"]["masses.json"]
    assert len(prior)==len(old)==len(keep)==30 and old.keys()==keep.keys()
    return old, keep


def software_results(old,keep):
    import reference_verifier as pkg
    from reference_verifier.formats import read
    from reference_verifier.proof import evaluate, propose, save, verify
    from reference_verifier.storage import trials
    from reference_verifier.integer import inertia

    assert pkg.__version__=="0.1.0rc1"
    assert Path(pkg.__file__).resolve().parent==SOURCE/"reference_verifier"
    limit = F(1,10000)
    rows, jobs = [], []
    masses = read_json(MASSES)
    for (kind,ident),(ref,direct) in keep.items():
        previous = old[kind,ident]
        d = 4 if kind=="G4" else 6
        n = len(ref["atoms"])
        assert int(direct["d"]) == d
        points = ref["origin"] if d==4 else ref["printed"]
        text = f"{n}\nLee {ident} {d} decimals\n"
        for name,xyz in zip(ref["atoms"], points, strict=True):
            text += name+" "+" ".join(f"{D(x):.{d}f}" for x in xyz)+"\n"
        with TemporaryDirectory() as folder:
            xyz = Path(folder)/"m.xyz"
            proof = Path(folder)/"certificate.json"
            xyz.write_text(text,encoding="ascii",newline="\n")
            data = read(xyz, d)
            w, y = data["mass"], data["grid"]
            assert all(abs(2*10**d*F(x)-v)<1 for point,obs in zip(ref["origin"],y)
                       for x,v in zip(point,obs))
            assert data["sha256"] == previous["input_sha256"]
            assert all(F(masses[e])==F(t,data["mass_denominator"])
                       for e,t in zip(ref["atoms"],w))
            basis = propose(w,y)
            cert = evaluate(data, basis, "direct", limit)
            save(cert,proof)
            assert verify(proof,"direct",limit,read(xyz,d))==cert
        assert direct["decision"] == cert["status"] == previous["software_status"], (kind,ident)
        ticks = cert["ticks_per_unit"]
        assert ticks==10**12
        axes = cert["axes"]
        L = max(a["trial_floor_ticks"] for a in axes.values())
        U = max(a["upper_ticks"] for a in axes.values())
        assert L == int(direct["trial_floor_ticks"]) == D(previous["software_lower"])*ticks
        assert U == int(direct["upper_ticks"]) == D(previous["software_upper"])*ticks
        nominal = eigen(w,y)
        errors = []
        _, offsets = inertia(w,y)
        for j,sgn,point,den in trials(y,offsets,basis,"direct",d):
            assert all(abs(a-den*b)<den for v,z in zip(point,y) for a,b in zip(v,z))
            values = eigen(w,point)
            assert values[0] > values[2]*mp.mpf("1e-9")
            errors.append([abs(t/(b*den**2)-1) for t,b in zip(values,nominal)])
        assert len(errors)==6
        best = [max(trial[j] for trial in errors) for j in range(3)]
        for j,k in enumerate("ABC"):
            assert 0<=best[j]*ticks-axes[k]["trial_floor_ticks"]<1
        # Retain the historical comparison columns. No reference extremum enters a job.
        info = dict(source=kind,id=ident,digits=d,n=n,
                    previous_status=previous["previous_status"],software_status=cert["status"],
                    input_sha256=data["sha256"],software_lower=str(D(L)/ticks),
                    software_upper=str(D(U)/ticks),software_six_trial_maximum=number(max(best)),
                    previous_trial=previous["previous_trial"],previous_prop=previous["previous_prop"],
                    previous_vertex=previous["previous_vertex"])
        for k in "ABC":
            info[k+"_lower"]=str(D(axes[k]["trial_floor_ticks"])/ticks)
            info[k+"_upper"]=str(D(axes[k]["upper_ticks"])/ticks)
        rows.append(info)
        jobs.append((f"{kind}_{ident}",w,y,L,U,ticks))
    print(stamp(),len(rows),"source-bound proofs. Classification changes: 0",flush=True)
    return rows,jobs


def compare(record,finite):
    record.update(finite)
    V = D(record["vertex_max"])
    L,U = D(record["software_lower"]),D(record["software_upper"])
    trial,prop = D(record["previous_trial"]),D(record["previous_prop"])
    prior = D(record["previous_vertex"])
    prior_trial = D(record["software_six_trial_maximum"])
    record.update(vertex_minus_lower=str(V-L),upper_minus_vertex=str(U-V),
                  vertex_minus_six_trial=str(V-prior_trial),
                  previous_vertex_minus_trial=str(prior-trial),
                  previous_prop_minus_vertex=str(prop-prior),
                  vertex_delta=str(V-prior),lower_delta=str(L-trial),upper_delta=str(U-prop),
                  lower_over_vertex=str(L/V),upper_over_vertex=str(U/V))
    assert abs(V-prior)<D("1e-48")
    assert L<V-D("1e-48")<V+D("1e-48")<U
    assert all(D(record[k+"_vertex"])<D(record[k+"_upper"]) for k in "ABC")
    return record


def stats(rows):
    measures = {}
    for key in ("vertex_minus_lower","upper_minus_vertex","vertex_minus_six_trial",
                "previous_vertex_minus_trial","previous_prop_minus_vertex",
                "vertex_delta","lower_delta","upper_delta","lower_over_vertex","upper_over_vertex"):
        seq = sorted(rows,key=lambda r:D(r[key]))
        measures[key]=dict(minimum=seq[0][key],minimum_file=[seq[0]["source"],seq[0]["id"]],
                           median=str(median(D(r[key]) for r in seq)),
                           maximum=seq[-1][key],maximum_file=[seq[-1]["source"],seq[-1]["id"]])
    return measures


def main():
    if not __debug__:raise ValueError("Assertions must be enabled.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--out", type=Path, help="Separate directory for regenerated tables.")
    a = parser.parse_args()
    output = output_directory(a.out)
    start=stamp()
    sys.path.insert(0,str(SOURCE))
    import reference_verifier as pkg
    import numpy as np
    src=SOURCE/"reference_verifier"
    def package_hashes():
        return {p.name:digest(p) for p in src.glob("*.*") if p.suffix in {".py",".json"}}
    hashes = package_hashes()
    original_inputs = {key:digest(p) for key,p in inputs().items()}
    old, keep = select()
    rows,jobs = software_results(old,keep)
    order = sorted(range(len(jobs)),key=lambda i:-len(jobs[i][1]))
    with ProcessPoolExecutor(max_workers=a.workers) as workers:
        for i,result in zip(order,workers.map(enumerate_one,[jobs[k] for k in order]),strict=True):
            compare(rows[i],result)
            published = old[rows[i]["source"], rows[i]["id"]]
            for key in ("vertex_max", "A_vertex", "B_vertex", "C_vertex"):
                assert abs(D(result[key]) - D(published[key])) < D("1e-48"), (i,key)
    rows.sort(key=lambda r:(r["digits"],int(r["id"])))
    assert hashes==package_hashes(), "Software changed during calculation."
    assert original_inputs=={key:digest(p) for key,p in inputs().items()}
    total=sum(r["vertices"] for r in rows)
    verified=sum(r["integer_vertices"] for r in rows)
    expected=sum(1<<(3*r["n"]) for r in rows)
    assert total==verified==expected==1871872
    out=output/"vertices.csv"
    with out.open("w",encoding="utf8",newline="") as fp:
        wr=csv.DictWriter(fp,fieldnames=rows[0].keys())
        wr.writeheader()
        wr.writerows(rows)
    meta = dict(start=start,finish=stamp(),seed=None,workers=a.workers,version=pkg.__version__,
                python=sys.version,numpy=np.__version__,mpmath=mp.__version__,
                precision=DPS,eigsy_precision=100,integer_halfwidth="1e-48",model="direct",
                tolerance="0.0001",ticks_per_unit=10**12,
                n_files=len(rows),n_configurations=len({r["id"] for r in rows}),
                n_vertices=total,integer_verified_vertices=verified,integer_tests_per_vertex=6,
                source_bound_replays=len(rows),classification_changes=sum(
                  r["previous_status"]!=r["software_status"] for r in rows),
                previous_vertex_outside_check_interval=sum(abs(D(r["vertex_delta"]))>=D("1e-48") for r in rows),
                counts={s:dict(atom_counts=dict(Counter(r["n"] for r in rows if r["source"]==s)),
                               vertices=sum(r["vertices"] for r in rows if r["source"]==s),
                               status=dict(Counter(r["software_status"] for r in rows if r["source"]==s)))
                        for s in ["G4","G16"]},
                strictly_bracketed=sum(D(r["vertex_minus_lower"])>0 and D(r["upper_minus_vertex"])>0 for r in rows),
                max_eigsy_relative_difference=max((r["eigsy_max_difference"] for r in rows),key=D),
                measures=stats(rows),software_sha256=hashes,input_sha256=original_inputs,
                script_sha256={p.name:digest(p) for p in HERE.glob("*.py")},output_sha256=digest(out))
    (output/"summary.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False)+"\n",encoding="utf8")
    for name in ("vertex_minus_lower","upper_minus_vertex","vertex_minus_six_trial"):
        print(name,meta["measures"][name]["minimum"],meta["measures"][name]["minimum_file"])
    print(stamp(),"complete",total,"vertices in",output,flush=True)


if __name__=="__main__":
    main()
