"""All one-site substitutions, direct four-decimal exports. No sampled molecules or sites."""
import sys, json, csv, datetime, math, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from fractions import Fraction as F
here = Path(__file__).resolve().parent
root = here.parent
sys.path.insert(0,str(root/'precision_scan'))
import rebuild as raw
import numpy as np
from rdkit import Chem, rdBase
from reference_verifier import ratio
from reference_verifier.integer import inertia, brackets, TICKS

def stamp():
    return datetime.datetime.now().astimezone().isoformat()

def heavy():
    table=Chem.GetPeriodicTable()
    return {symbol:(name,F(str(table.GetMassForIsotope(table.GetAtomicNumber(symbol),number)))) for
            symbol,number,name in [('H',2,'D'),('C',13,'13C'),('N',15,'15N'),('O',18,'18O')]}
isotopes=heavy()

def orbits(elements,x):
    """Color edges by the reference distance to the nearest 0.001 A. Test whole-graph permutations."""
    n=len(x)
    distances = np.rint(1000*np.linalg.norm(x[:,None,:]-x[None,:,:],axis=-1)).astype(int)
    labels = [(s,tuple(sorted(zip(elements,d)))) for s,d in zip(elements,distances)]
    candidates = [[i for i in range(n) if labels[i]==key] for key in labels]
    def same(i,j):
        maps={i:j}
        def extend():
            if len(maps)==n:
                return True
            a=min((k for k in range(n) if k not in maps),key=lambda k:len(candidates[k]))
            for b in candidates[a]:
                if b in maps.values():
                    continue
                if all(distances[a,k]==distances[b,v] for k,v in maps.items()):
                    maps[a]=b
                    if extend():
                        return True
                    del maps[a]
            return False
        return extend()
    groups={}
    for i,s in enumerate(elements):
        if s not in isotopes:
            continue
        representative=next((j for j in candidates[i] if j<i and j in groups and same(i,j)),i)
        groups.setdefault(representative,[]).append(i)
    return groups

def moments(x,m):
    weights=np.array(m,dtype=float)
    y=x-np.einsum('i,...ij->...j',weights,x)[...,None,:]/weights.sum()
    mat=y.swapaxes(-1,-2)@(y*weights[:,None])
    return np.linalg.eigvalsh(np.trace(mat,axis1=-2,axis2=-1)[...,None,None]*np.eye(3)-mat)

def limits(m,y):
    return brackets(inertia(m,y)[0])

def trial_lower(ma,mb,Y,frame,ma0):
    """For one feasible point enclose (mu_b beta_a)/(mu_a beta_b) outwards."""
    mb0=limits(mb,Y)
    a,b=limits(ma,frame),limits(mb,frame)
    return max(max(F(0),F(u*p,V*Q)-1,1-F(U*P,v*q)) for (p,P),(q,Q),(v,V),(u,U)
               in zip(ma0,mb0,a,b,strict=True))

def work(task):
    source,key,symbols,xq,*_=task
    x=np.array(xq,float)
    Y=raw.grid(xq,4)
    y=np.array(Y,float)/20000
    ma,den=raw.formats.mass_list(symbols,None)
    data=dict(mass=ma,mass_denominator=den)
    parent=ratio.linear(ma,Y,ratio.propose(ma,Y))
    ma0=limits(ma,Y)
    ref_a=moments(x,ma)
    base_a=moments(y,ma)
    out=[]
    for site,group in orbits(symbols,x).items():
        name,mass=isotopes[symbols[site]]
        mb=ratio.substitute(data,site+1,mass)
        changed=ratio.linear(mb,Y,ratio.propose(mb,Y))
        shared=[ratio.joint(u,v) for u,v in zip(parent,changed)]
        bound=max(z[1] for z in shared)
        signs=np.array([z[-1] for z in shared],dtype=np.int64).reshape(3,len(y),3)
        frames=np.array(Y,dtype=np.int64)*100000+np.concatenate([signs,-signs])*99999
        base_b=moments(y,mb)
        ref_b=moments(x,mb)
        actual=np.max(np.abs((ref_b/base_b)/(ref_a/base_a)-1))*1e6
        trial=frames/2000000000.
        errors=np.max(np.abs((moments(trial,mb)/base_b)/(moments(trial,ma)/base_a)-1),axis=1)
        best=int(np.argmax(errors))
        low=trial_lower(ma,mb,Y,frames[best].tolist(),ma0)
        if low>bound or actual>float(bound)*1e6+1e-6:
            raise ArithmeticError((source,key,site,low,bound,actual))
        out.append(dict(source=source,id=key,isotope=name,site=site+1,
            equivalent_sites=' '.join(str(j+1) for j in group),multiplicity=len(group),
            actual_ppm=actual,trial_ppm=int(low*TICKS)/1e6,upper_ppm=ratio.ceiling(bound*TICKS)/1e6,
            slope_ppm=float(max(z[0] for z in shared))*1e6,
            trial_index=best,paths=' '.join(z[2] for z in shared),
            **{'upper_'+axis+'_ppm':ratio.ceiling(z[1]*TICKS)/1e6 for axis,z in zip('ABC',shared)}))
    return out

def summarize(a):
    return dict(classes=len(a),sites=sum(t['multiplicity'] for t in a),
                all_joint=sum('singular' not in t['paths'] for t in a),
                certified=sum(t['upper_ppm']<=100 for t in a),
                counterexamples=sum(t['trial_ppm']>100 for t in a),
                median={k:float(np.median([r[k] for r in a])) for k in ('actual_ppm','slope_ppm','trial_ppm','upper_ppm')})

if __name__=='__main__':
    assert __debug__ and raw.__version__=='0.1.0rc1'
    start=stamp()
    jobs,_=raw.tasks()
    rows=[]
    with ProcessPoolExecutor(max_workers=5) as pool:
        for i,items in enumerate(pool.map(work,jobs,chunksize=4),1):
            rows.extend(items)
            if i%250==0:
                print(stamp(),i,len(rows),flush=True)
    with (here/'sites.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    sources=[Path(__file__),Path(raw.__file__),*raw.INPUTS,*[raw.SRC/'reference_verifier'/p for p in
              ('integer.py','ratio.py','proof.py','formats.py','masses.json')]]
    summary=dict(version=raw.__version__,start=start,finish=stamp(),rdkit=rdBase.rdkitVersion,
                 input_sha256={p.name:raw.digest(p) for p in sources},
                 seed=None,masses={k:str(float(a[1])) for k,a in isotopes.items()},geometry_count=len(jobs),
                 all=summarize(rows),classes={k:summarize([r for r in rows if r['isotope']==k]) for k,_ in isotopes.values()})
    (here/'summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),'utf8')
    print(summary['all'])
