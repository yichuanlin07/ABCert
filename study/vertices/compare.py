"""Summarize filewise and per-constant margins without importing the software."""
from datetime import datetime
from decimal import Decimal as D, getcontext
from hashlib import sha256
from pathlib import Path
import csv
import json

import argparse
from vertex_paths import HERE, output_directory

parser = argparse.ArgumentParser()
parser.add_argument("--out", type=Path, help="Directory for regenerated tables.")
root = output_directory(parser.parse_args().out)
getcontext().prec=84
def digest(p):
    return sha256(p.read_bytes()).hexdigest()

data_path=root/"vertices.csv"
summary_path=root/"summary.json"
main=json.loads(summary_path.read_text("utf8"))
assert main["output_sha256"]==digest(data_path)
with data_path.open(encoding="utf8",newline="") as fp:
    rows=list(csv.DictReader(fp))
assert len(rows)==30

def extrema(gaps):
    ordered=sorted(gaps)
    assert ordered[0][0]>D("1e-48")
    assert ordered[1][0]-ordered[0][0]>D("2e-48")
    return dict(minimum=str(ordered[0][0]),key=list(ordered[0][1:]),count=len(ordered))

all_margins={}
for name,fields in (("file",("software_lower","vertex_max","software_upper")),
                    ("constant",("lower","vertex","upper"))):
    left=[]
    right=[]
    for row in rows:
        for k in ("ABC" if name=="constant" else [""]):
            index=[row['source'],row['id']]
            prefix=k+"_" if k else ""
            if k:index.append(k)
            lo,vertex,hi=(D(row[prefix+f]) for f in fields)
            left.append((vertex-lo,*index))
            right.append((hi-vertex,*index))
    all_margins[name]=dict(vertex_minus_lower=extrema(left),upper_minus_vertex=extrema(right))

per_size=[]
for n in range(3,7):
    count=sum(int(r["n"])==n for r in rows)
    vertices=sum(int(r["vertices"]) for r in rows if int(r["n"])==n)
    assert vertices==count*(1<<(3*n))
    per_size.append(dict(n=n,files=count,vertices_per_file=1<<(3*n),vertices=vertices))
assert sum(r["vertices"] for r in per_size)==main["n_vertices"]==main["integer_verified_vertices"]
report=dict(date=datetime.now().astimezone().isoformat(timespec="seconds"),seed=None,
            sha256={p.name:digest(p) for p in (data_path,summary_path,Path(__file__))},
            strata=per_size,total=main["n_vertices"],margins=all_margins,
            max_abs_vertex_delta=str(max(abs(D(r["vertex_delta"])) for r in rows)),
            lower_delta_over_one_tick=[
                dict(source=r['source'],id=r["id"],delta=r["lower_delta"]) for r in rows
                if abs(D(r['lower_delta']))>D('1e-12')])
historical = json.loads((HERE / "comparison.json").read_bytes())
for key in ("total", "strata", "margins"):
    assert report[key] == historical[key], key
(root/"comparison.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
print(json.dumps(report,indent=2))
