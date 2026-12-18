"""Enumerate all principal subspaces using one set of derivative radii in both comparisons."""
import sys,itertools,json,csv,datetime
from pathlib import Path
p=Path(__file__).resolve()
sys.path.insert(0,str(p.parents[1]/'precision_scan'))
import rebuild as raw
import numpy as np
from reference_verifier.proof import canonical
def bound(a,L,eps,all_sets):
    upper=np.diag(a)+L
    lower=np.diag(a)-L
    risk=[]
    for j in range(3):
        S=list(itertools.combinations(range(3),j+1)) if all_sets else [list(range(j+1))]
        T=list(itertools.combinations(range(3),3-j)) if all_sets else [list(range(j,3))]
        high=min(np.linalg.eigvalsh(upper[np.ix_(s,s)])[-1] for s in S)+eps
        low=max(np.linalg.eigvalsh(lower[np.ix_(t,t)])[0] for t in T)
        lo=max(low,max(0,np.sqrt(a[j])-np.sqrt(eps))**2)
        hi=min(high,(np.sqrt(a[j])+np.sqrt(eps))**2)
        risk.append(max(hi/a[j]-1,1-lo/a[j]))
    return float(max(risk))
if __name__=='__main__':
    file=p.parents[1]/'precision_scan/direct.csv'
    recs={(r['source'],r['id']):r for r in csv.DictReader(file.open(encoding='utf8'))}
    rows=[]
    for s,k,names,x,y,_,matched in raw.tasks()[0]:
        if not matched:
            continue
        mass,den=raw.formats.mass_list(names,None)
        for key,d,Y in ([('G4',4,raw.grid(x,4)),('G16',6,raw.grid_stored(y,6))] if s=='Lee' else
                        [('NCI4' if s=='NCI' else 'QM9',4,raw.grid_stored(y,4))]):
            rec=recs.pop((key,k))
            assert rec['input_grid_sha256']==raw.sha(canonical(dict(digits=d,grid=Y,elements=names,mass=mass,mass_denominator=den)))
            m=np.array(mass,dtype=float)/den
            h=.5*10**-d
            z=np.array(Y,float)*h
            z-=m@z/m.sum()
            b=z.T@(m[:,None]*z)
            a,V=np.linalg.eigh(b.trace()*np.eye(3)-b)
            E=2*np.eye(3)[:,:,None,None]*z-np.einsum('ij,ak->jkia',z@V,V)-np.einsum('ik,aj->jkia',z@V,V)
            L=h*(abs(E)*m[None,None,:,None]).sum(axis=(2,3))
            vals=[bound(a,L,3*m.sum()*h*h,flag) for flag in (False,True)]
            rows.append(dict(source=key,id=k,ordered=vals[0],enumerated=vals[1],delta=vals[0]-vals[1]))
    assert len(rows)==2645 and not recs
    with p.with_suffix('.csv').open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    results=dict(version=raw.__version__,executed=datetime.datetime.now().astimezone().isoformat(),seed=None,
             input_sha256={f.name:raw.digest(f) for f in raw.INPUTS+[p,Path(raw.__file__),file,raw.SRC/'reference_verifier/masses.json']},
             observations=len(rows),max_gap=max(abs(r['delta'])for r in rows))
    p.with_suffix('.json').write_text(json.dumps(results,indent=2),'utf8')
    print(results['observations'],results['max_gap'])
