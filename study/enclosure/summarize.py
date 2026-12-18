"""Check all records, then give outward file-level bounds in ppm."""
from pathlib import Path
from datetime import datetime
from decimal import Decimal as D, getcontext
import hashlib,json,csv
getcontext().prec=96
P=Path(__file__).resolve().parent
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
rows=[]
for uid in (31178,99400,129070):
    f=P/f"sample-{uid}.json"
    a=json.loads(f.read_text("utf8"))
    b=json.loads((P/f"enclosure-{uid}.json").read_text("utf8"))
    assert a["script_sha256"]==sha(P/"sample.py") and b["script_sha256"]==sha(P/"enclosure.py")
    assert b["inputs_sha256"][f.name]==sha(f)
    assert b["strict_all_axis_enclosure"] and a["reaches_or_exceeds_bound"]==0
    assert b["directions"]=="independent_file_eigenvectors_10^34"
    assert a["point_evaluations"]==dict(vertex=1,certificate=3,near_endpoint=12,random=100000)
    assert a["T"]==a["axes"]["A"]["T"] and a["U"]==a["axes"]["A"]["U"]
    U=max(D(r["U"]) for r in a["axes"].values())
    T=max(D(r["T"]) for r in a["axes"].values())
    assert U==D(a["U"]) and T==D(a["T"])
    iv=b["feasible_lower_checks"]["A"]
    floor=D(iv["T_floor_times_10_to_48"])/10**48
    ceil=D(iv["T_ceiling_times_10_to_48"])/10**48
    gap=D(iv["relative_gap_ceiling_times_10_to_42"])/10**42
    assert 0<floor<=T<=ceil<U and gap>=U/floor-1
    rows.append(dict(id=uid,atoms=a["n"],seed=a["seed"],feasible_vertices=1,
        closure_vertices_covered=2**(3*a["n"]),random_interior=100000,directional_interior_evaluations=12,
        certificate_trial_evaluations=3,random_max_ppm=max(D(x["error"]) for x in a["maxima"]["random"].values())*10**6,
        T_ppm=T*10**6,U_ppm=U*10**6,relative_gap=a["relative_gap"],
        T_floor_ppm=floor*10**6,relative_gap_ceiling=gap,
        strict_positive_comparisons=len(b["strict_comparisons"]),reached_or_exceeded=0))
with (P/"validation.csv").open("w",encoding="utf8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys())
    w.writeheader()
    w.writerows(rows)
files={p.name:sha(p) for p in sorted(P.iterdir()) if p.is_file() and p.name!="sha256.json"}
(P/"sha256.json").write_text(json.dumps(dict(executed=datetime.now().astimezone().isoformat(timespec="seconds"),sha256=files),indent=2)+"\n",encoding="utf8")
print("files",len(rows),"random",sum(r["random_interior"] for r in rows),"reached or exceeded",sum(r["reached_or_exceeded"] for r in rows))
