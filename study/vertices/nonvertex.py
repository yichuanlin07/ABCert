"""A mathematical example, not a molecule. Exact integer comparisons at all 512 vertices and one interior point."""
from pathlib import Path
from itertools import product
from datetime import datetime
from fractions import Fraction as F
import math,hashlib,json
import argparse
from vertex_paths import HERE, output_directory

parser = argparse.ArgumentParser()
parser.add_argument("--out", type=Path, help="Directory for regenerated tables.")
root = output_directory(parser.parse_args().out)
source=HERE/'three_points.json'
a=json.loads(source.read_bytes())
assert a['mass']==[1]*3
y=a['file']
direction=a['direction']
def moments(x,scale=1):
    """Enclose eigenvalues of three times the centered inertia tensor. For three points the covariance has rank at most two."""
    s,t,u=[[x[i][j]-x[k][j] for j in range(3)] for i,k in [(0,1),(0,2),(1,2)]]
    total=sum(v*v for row in (s,t,u) for v in row)
    area2=sum((s[i]*t[j]-s[j]*t[i])**2 for i,j in [(0,1),(0,2),(1,2)])
    # The squared area appears three times in the second elementary symmetric function.
    den=10**35
    num=math.isqrt((total**2-12*area2)*den**2)
    lo=F(num,den)
    hi=F(num+1,den)
    w=scale**2
    return [((total-hi)/(2*w),(total-lo)/(2*w)),((total+lo)/(2*w),(total+hi)/(2*w)),(F(total,w),F(total,w))]
base=moments(y)
def evaluate(signs,mult,scale):
    x=[[scale*y[i][j]+mult*signs[i][j]for j in range(3)]for i in range(3)]
    intervals=moments(x,scale)
    assert intervals[0][0]*10**9>intervals[-1][1]
    boxes=[(c/b-1,d/a-1) for (a,b),(c,d) in zip(base,intervals)]
    low=max(max(0,l,-r)for l,r in boxes)
    high=max(max(abs(l),abs(r))for l,r in boxes)
    return low,high
corner=[]
for v in product((-1,1),repeat=9):
    corner.append(evaluate([v[:3],v[3:6],v[6:]],1,1))
m,b=a['factor']
assert all(abs(m*j)<b for row in direction for j in row)
inside=evaluate(direction,m,b)
sep=F(*a['separator'])
worst=[max(i) for i in zip(*corner)]
assert worst[1]<sep<inside[0]
res=dict(date=datetime.now().astimezone().isoformat(),input_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),seed=None,vertices=len(corner),vertex_interval=list(map(str,worst)),interior_interval=list(map(str,inside)),vertex_max=float(worst[1]),threshold=float(sep),interior=float(inside[0]),strict_separation=True)
historical = json.loads((HERE / "nonvertex.json").read_bytes())
for key in ("vertices", "vertex_interval", "interior_interval", "strict_separation"):
    assert res[key] == historical[key], key
(root/'nonvertex.json').write_text(json.dumps(res,indent=2),'utf8')
print(res)
