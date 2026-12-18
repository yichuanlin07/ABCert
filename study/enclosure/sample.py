"""Independent, deterministic feasibility checks for three unidirectional truncation cells.

No tested software code is imported. All reported errors are dimensionless.
"""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from fractions import Fraction as F
from hashlib import sha256
import json
import random
from pathlib import Path
import sys
import mpmath as mp

HOME = Path(__file__).resolve().parent
INPUT = _sp.STUDY_ROOT / "derived"
CERT = HOME.parent/"storage_history"/"certificates"
FILES = (31178,99400,129070)
DRAWS = 100000
DPS = 70
RNG_DEN = 1 << 32
BASE = 20261217
AXES = range(3)
mp.mp.dps = DPS


def stamp():
    return datetime.now().astimezone().isoformat(timespec="seconds")


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def output(path,value):
    path.write_text(json.dumps(value,indent=2,ensure_ascii=False)+"\n",encoding="utf8")


def read_input(uid):
    p = CERT/f"{uid}-truncate.json"
    raw = INPUT/"archive_pairs.json"
    ma = _sp.REFERENCE_VERIFIER_SRC/"reference_verifier"/"masses.json"
    wrapper = json.loads(p.read_bytes())
    rec = wrapper["payload"]
    assert wrapper["sha256"] == sha256(json.dumps(rec,sort_keys=True,separators=(",",":")).encode("ascii")).hexdigest()
    assert rec["version"]=="0.1.0rc1" and rec["model"]=="truncate"
    assert rec["ticks_per_unit"]==10**12 and rec["tolerance"]==[1,10000]
    a = rec["input"]
    assert a["digits"]==4
    v, = [r for r in json.loads(raw.read_bytes(),parse_float=F) if r["id"]==str(uid)]
    mt = json.loads(ma.read_bytes(),parse_float=F)
    assert v["atoms"]==a["elements"]
    y = [[int(t*20000) for t in pt] for pt in v["printed"]]
    assert all(F(t)*20000==b and b%2==0 and b for pt,row in zip(v["printed"],y) for t,b in zip(pt,row))
    w = a["mass"]
    assert len(w)==len(y)==len(v["atoms"]) and y==a["grid"]
    assert all(F(mi,a["mass_denominator"])==mt[s] for mi,s in zip(w,v["atoms"]))
    signs = [[1 if t>0 else -1 for t in v] for v in y]
    center = [[t+s for t,s in zip(v,d)] for v,d in zip(y,signs)]
    assert center==rec["branches"]["truncate"]["cell"]["center"]
    assert all(val==1 for r in rec["branches"]["truncate"]["cell"]["widths"] for val in r)
    assert rec["branches"]["truncate"]["cell"]["quadratic"]==3*sum(w)**2
    ct = [rec["axes"][s]["upper_ticks"] for s in "ABC"]
    assert all(rec["axes"][s]["status"]=="certain" and rec["branches"]["truncate"]["axes"][s]["upper_ticks"]==ct[j]
               for j,s in enumerate("ABC"))
    return rec,w,y,signs,center,ct,{p.name:sha(p),raw.name:sha(raw),ma.name:sha(ma)}


def scatter(w,x):
    """Exact integer centered scatter scaled by the total mass."""
    sx=sy=sz=xx=yy=zz=xy=xz=yz=0
    for m,(a,b,c) in zip(w,x):
        ma,mb,mc = m*a,m*b,m*c
        sx+=ma
        sy+=mb
        sz+=mc
        xx+=ma*a
        yy+=mb*b
        zz+=mc*c
        xy+=ma*b
        xz+=ma*c
        yz+=mb*c
    W=sum(w)
    return W*xx-sx*sx, W*yy-sy*sy, W*zz-sz*sz, W*xy-sx*sy, W*xz-sx*sz, W*yz-sy*sz


def moments(g,rt3):
    """Ordered inertia moments from an integer traceless cubic, in tripled units."""
    a,b,c,x,y,z=g
    trace=a+b+c
    a,b,c=3*a-trace,3*b-trace,3*c-trace
    x,y,z=3*x,3*y,3*z
    p=(a*a+b*b+c*c+2*(x*x+y*y+z*z))//6
    if not p:return (mp.mpf(2*trace),)*3
    det=a*b*c-a*z*z-b*y*y-c*x*x+2*x*y*z
    delta=4*p**3-det*det
    assert delta>=0
    cos,sin=mp.cos_sin(mp.atan2(mp.sqrt(delta),det)/3)
    r=mp.sqrt(p)
    h1=2*r*cos
    h2=r*(rt3*sin-cos)
    return 2*trace-h1,2*trace-h2,2*trace+h1+h2


def matrix(w,points):
    """Independent pairwise Gram sums for symmetric eigensolver checks."""
    pairs=[(i,k) for i in range(len(w)) for k in range(i)]
    def cell(i,j):
        return sum(w[k]*w[l]*(points[k][i]-points[l][i])*(points[k][j]-points[l][j]) for k,l in pairs)
    g=[[cell(i,j) for j in AXES] for i in AXES]
    tr=sum(g[j][j] for j in AXES)
    return [[(tr if i==j else 0)-g[i][j] for j in AXES] for i in AXES]


def run(uid):
    start=stamp()
    rec,w,y,sgn,center,ct,hashes=read_input(uid)
    scaled=[mp.mpf(t)/10**12 for t in ct]
    rt3=mp.sqrt(3)
    ref=moments(scatter(w,y),rt3)
    assert min(ref)>0
    seed=BASE+uid
    rnd=random.Random(seed)
    maxima={}
    seen={}
    checks=[]
    trial_max=[mp.mpf(0)]*3
    n=len(y)
    num0=[0]*n
    def point(x,den,group,label,interior=False):
        for r,obs,s in zip(x,y,sgn):
            for value,b,d in zip(r,obs,s):
                directed=d*(value-b*den)
                assert (0<directed if interior else 0<=directed) and directed<2*den
        m=moments(scatter(w,x),rt3)
        assert 0<m[0]<=m[1]<=m[2]
        err=[abs(a-b*den**2)/(b*den**2) for a,b in zip(m,ref)]
        for j,v in enumerate(err):
            if v>=scaled[j]:
                failure=dict(uid=uid,axis="ABC"[j],group=group,label=label,error=str(v),bound=str(scaled[j]),date=stamp())
                output(HOME/f"STOP-{uid}.json",failure)
                print(failure,flush=True)
                raise ArithmeticError("Stop: computed error reaches or exceeds a new upper bound.")
            if group not in maxima:maxima[group]=[None]*3
            if maxima[group][j] is None or v>maxima[group][j][0]:
                maxima[group][j]=(v,label,x,den)
        seen[group]=seen.get(group,0)+1
        return err

    # Every nonzero truncation field has one included and one excluded endpoint.
    # The Cartesian product has just one admissible vertex.
    assert point(y,1,"vertex",0)==[0,0,0]
    for key,entry in rec["branches"]["truncate"]["axes"].items():
        m=entry["witness"]
        point(m["grid_numerator"],m["grid_denominator"],"certificate",key)
    # Use principal axes of both the file and the translated center to propose
    # endpoints. Shrink every coordinate from each endpoint toward the center.
    for basis_name, p in (("file",y),("center",center)):
        _, vec=mp.eigsy(mp.matrix(matrix(w,p)))
        shift=[sum(mi*r[j] for mi,r in zip(w,p)) for j in AXES]
        for j in AXES:
            u=vec[:,j]
            grad=[]
            for row in p:
                a=mp.matrix([sum(w)*v-r for v,r in zip(row,shift)])
                g=a-u*(a.T*u)[0]
                grad.append([int(mp.sign(t)) for t in g])
            for sign in (1,-1):
                den=10**14
                xt=[[v*den+sign*o*(den-1) for v,o in zip(t,q)] for t,q in zip(center,grad)]
                point(xt,den,"near_endpoint",f"{basis_name}-{'ABC'[j]}-{sign:+d}",True)
    # Independent random components on the strict 32-bit dyadic interior.
    for k in range(DRAWS):
        if k%10000==0:
            if any(HOME.glob("STOP-*.json")):raise ArithmeticError("Peer failure.")
        x=[[a*RNG_DEN+2*s*rnd.randrange(1,RNG_DEN) for a,s in zip(u,v)] for u,v in zip(y,sgn)]
        point(x,RNG_DEN,"random",k,True)
    diff=mp.mpf(0)
    summaries={}
    with mp.workdps(105):
        root=mp.eigsy(mp.matrix(matrix(w,y)),eigvals_only=True)
        for arm,items in maxima.items():
            report={}
            for j,(calc,index,p,d) in enumerate(items):
                val=mp.eigsy(mp.matrix(matrix(w,p)),eigvals_only=True)[j]
                check=abs(val/(root[j]*d*d)-1)
                diff=max(diff,abs(calc-check))
                assert check < scaled[j]
                if check>trial_max[j]:trial_max[j]=check
                report["ABC"[j]]=dict(error=mp.nstr(check,59),label=index)
            summaries[arm]=report
        assert diff<mp.mpf("1e-60")
        T=max(trial_max)
        U=max(scaled)
        summary=dict(start=start,finish=stamp(),source="QM9",id=uid,n=n,version=rec["version"],model="truncate",digits=4,
                     half_step="0.00005",seed=seed,interior_denominator=RNG_DEN,inputs_sha256=hashes,
                     script_sha256=sha(Path(__file__)),python=sys.version,mpmath=mp.__version__,dps=DPS,recheck_dps=105,
                     closure_vertices=1<<(3*n),admissible_vertices=1,point_evaluations=seen,maxima=summaries,
                     max_recheck_absolute_difference=mp.nstr(diff,8),T=mp.nstr(T,56),U=mp.nstr(U,18),
                     relative_gap=mp.nstr(U/T-1,45),axes={k:dict(T=mp.nstr(trial_max[j],56),U=mp.nstr(scaled[j],18),
                         relative_gap=mp.nstr(scaled[j]/trial_max[j]-1,45)) for j,k in enumerate("ABC")},
                     reaches_or_exceeds_bound=0)
    output(HOME/f"sample-{uid}.json",summary)
    print(uid,stamp(),summary["T"],summary["U"],summary["relative_gap"],flush=True)
    return summary


if __name__=="__main__":
    if not __debug__:raise ValueError("Enable assertions.")
    if any(HOME.glob("STOP-*.json")):raise ArithmeticError("A stop record exists.")
    with ProcessPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(run,FILES))
    print(stamp(),sum(r["point_evaluations"]["random"] for r in results),"random points",flush=True)
