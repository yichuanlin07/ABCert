"""Run the direct branch of the release candidate on controlled and matched files.
No archived software is imported. The comparison hook is optional and cannot supply inputs.
"""
import rebuild as raw
from rebuild import F,HERE,SRC,np,math,formats,sha,digest
from reference_verifier import proof,integer
import csv,sys,datetime,json,argparse,multiprocessing as mp
from collections import Counter
from pathlib import Path
CODES={'NCI':1,'Lee':2,'QM9':3,'NCI4':4,'G4':5,'G16':6,'QM9_direct':7}
COUNT=10000
SEED=20261217
TICKS=integer.TICKS
UNIT=TICKS//10**6
POINTS=(20,50,100,200,500)
def stamp():return datetime.datetime.now().astimezone().isoformat(timespec='seconds')
def write(name,obj):
    (HERE/name).write_text(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=2)+'\n',encoding='utf8')
def table(name,rows):
    with (HERE/name).open('w',encoding='utf8',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
def tensor(x,m):
    z=x-m@x/m.sum()
    b=z.T@(m[:,None]*z)
    return b.trace()*np.eye(3)-b
def monte_carlo(y,m,w,h,key):
    rng=np.random.Generator(np.random.PCG64(np.random.SeedSequence(key)))
    r=np.zeros(COUNT)
    for i in range(0,COUNT,1000):
        a=rng.uniform(-h,h,(1000,*y.shape))+y
        z=a-(m@a/m.sum())[:,None,:]
        b=z.transpose(0,2,1)@(m[:,None]*z)
        s=np.linalg.eigvalsh(np.trace(b,axis1=1,axis2=2)[:,None,None]*np.eye(3)-b)
        r[i:i+1000]=np.max(abs(s-w)/w,axis=1)*10**6
    return r
def threshold(t):
    return min(501,max(20,math.ceil(t)))
def classify(t,passed,open_at):
    if t>=passed:return 'certain'
    if t<open_at:return 'counterexample'
    return 'undetermined'
def exact_certificate(s,k,d,symbols,mass,den,Y):
    base=dict(mass=mass,mass_denominator=den,grid=Y,digits=d,elements=symbols)
    U=proof.propose(mass,Y)
    result=proof.evaluate(base,U,'direct',F(1,10000))
    assert result['version']=='0.1.0rc1' and result['ticks_per_unit']==10**12
    axes=result['branches']['direct']['axes']
    upper=max(a['upper_ticks']for a in axes.values())
    B=integer.Bounds.prepare(mass,Y,U)
    # A positive definite comparison matrix remains so as tolerance increases:
    # the change is bounded below in quadratic form by a positive multiple of C(G).
    G=B.gram
    assert all(G[i][i]>sum(abs(v) for j,v in enumerate(row) if i!=j) for i,row in enumerate(G))
    limits=[]
    for j,key in enumerate('ABC'):
        item=axes[key]
        wit=item['witness']
        if wit is None:t=F(0)
        else:
            X=wit['grid_numerator']
            D=wit['grid_denominator']
            assert all(abs(a-D*b)<D for r,v in zip(X,Y,strict=True) for a,b in zip(r,v,strict=True))
            C=integer.brackets(integer.inertia(mass,X)[0])
            assert integer.eligible(C)
            t=integer.lower(B.moments[j],C[j],D)
        assert int(TICKS*t)==item['trial_floor_ticks']
        limits.append(t)
        hi=item['upper_ticks']
        assert B.proves(j,F(1),F(hi,TICKS)) and not B.proves(j,F(1),F(hi-1,TICKS))
    low=max(limits)
    floored=int(low*TICKS)
    # A strict comparison to the full fraction handles a trial floor on a grid boundary.
    open_at=threshold(low*10**6)
    passed=threshold(F(upper,UNIT))
    assert open_at<=passed and result['status']==classify(100,passed,open_at)
    for t in sorted(set(POINTS)|{p for p in (passed,passed-1,open_at,open_at-1) if 20<=p<=500}):
        th=F(t,10**6)
        cases=[]
        for j in range(3):
            ok=B.proves(j,F(1),th)
            assert ok==(axes['ABC'[j]]['upper_ticks']<=t*UNIT)
            cases.append('certain' if ok else 'counterexample' if limits[j]>th else 'undetermined')
        assert proof.classify(cases)==classify(t,passed,open_at)
    row=dict(decision=result['status'],trial_floor_ticks=floored,upper_ticks=upper,
             trial_numerator=low.numerator,trial_denominator=low.denominator,
             trial_clear_min_ppm=open_at,mixed_cert_min_ppm=passed,cert_min_ppm=passed,
             trial_ppm=proof.ppm(floored),prop_ppm=proof.ppm(upper))
    for j,key in enumerate('ABC'):
        row['trial_'+key+'_ppm']=proof.ppm(axes[key]['trial_floor_ticks'])
        row['prop_'+key+'_ppm']=proof.ppm(axes[key]['upper_ticks'])
        row['status_'+key]=axes[key]['status']
    return row
def calculate(task):
    s,k,symbols,xq,yq,hash_,compatible=task
    mass,den=formats.mass_list(symbols,None)
    m=np.asarray([float(F(a,den)) for a in mass])
    x=np.array(xq,float)
    mu=np.linalg.eigvalsh(tensor(x,m))
    assert mu[0]>1e-9*mu[-1]
    controlled=[];direct=[]
    def single(source,d,Y,original):
        h=.5*10.**(-d)
        y=np.array(Y,float)/(2*10**d)
        assert np.max(abs(x-y))<=h+1e-13
        proof_row=exact_certificate(source,k,d,symbols,mass,den,Y)
        p=float(proof_row['prop_ppm'])
        t=float(proof_row['trial_ppm'])
        w,V=np.linalg.eigh(tensor(y,m))
        pos=y-m@y/m.sum()
        rho=math.sqrt(w[0]/m.sum())
        ratio=math.sqrt(3*m.sum()/w[0])*h
        deriv=2*np.eye(3)[:,:,None,None]*pos-np.einsum('ij,ak->jkia',pos@V,V)-np.einsum('ik,aj->jkia',pos@V,V)
        sensitivity=np.diag(h*(abs(deriv)*m[None,None,:,None]).sum(axis=(2,3)))/w*1e6
        first=max(sensitivity)
        actual=max(abs(mu-w)/w)*1e6
        code=CODES['QM9_direct' if source=='QM9' and original else source]
        mc=monte_carlo(y,m,w,h,[SEED,code,int(k),d])
        assert max(actual,t,mc.max())<=p+1e-6
        q95,q99=np.quantile(mc,[.95,.99],method='linear')
        row=dict(source=source,id=k,d=d,rho_min=rho,h_over_rho=h/rho,first_ppm=first,
                 sv_ppm=(2*ratio+ratio*ratio)*1e6,actual_ppm=actual,mc95_ppm=q95,mc99_ppm=q99,
                 mcmax_ppm=max(mc),actual_over_prop=actual/p,first_minus_trial_ppm=first-t,
                 prop_minus_first_ppm=p-first,mc95_over_prop=q95/p,mc99_over_prop=q99/p,
                 rel_eigengap=min(np.diff(w)/w[1:]),prop_over_h_rho=p*1e-6*rho/h,n_atoms=len(m),
                 rho_ref=math.sqrt(mu[0]/m.sum()),mc100_violations=int((mc>100).sum()),
                 **{'first_'+key+'_ppm':sensitivity[j] for j,key in enumerate('ABC')},**proof_row)
        row['input_grid_sha256']=sha(proof.canonical(dict(digits=d,grid=Y,elements=symbols,mass=mass,mass_denominator=den)))
        if original:row['stored_source_sha256']=hash_ if source!='G4' else ''
        else:
            row['n_ties']=sum((q*10**d).denominator==2 for a in xq for q in a)
            row['matches_record']=int(Y==raw.grid_stored(yq,d)) if d==(6 if s=='Lee'else 4) else ''
        return row,y
    for d in (3,4,5,6):
        row,y=single(s,d,raw.grid(xq,d),False)
        controlled.append(row)
    if compatible:
        d=6 if s=='Lee'else 4
        if s=='Lee':direct.append(single('G4',4,raw.grid(xq,4),True)[0])
        label=dict(Lee='G16',NCI='NCI4',QM9='QM9')[s]
        direct.append(single(label,d,raw.grid_stored(yq,d),True)[0])
    return controlled,direct
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=6)
    parser.add_argument('--compare',type=Path,help='Optional read-only directory of previously reported comparison tables')
    args=parser.parse_args()
    assert raw.__version__=='0.1.0rc1' and __debug__
    code=[f for f in sorted((SRC/'reference_verifier').iterdir()) if f.suffix in ('.py','.json')]
    start=stamp()
    hashes={f.name:digest(f) for f in raw.INPUTS+code+[HERE/'compute.py',HERE/'rebuild.py']}
    print(start,'version',raw.__version__,'loading input',flush=True)
    jobs,inputs=raw.tasks()
    print(stamp(),'geometries',len(jobs),inputs,flush=True)
    audit=None
    if args.compare:
        from compare import Audit
        audit=Audit(args.compare)
    controlled=[];direct=[]
    with mp.Pool(args.workers)as pool:
        for n,(group,matched) in enumerate(pool.imap(calculate,jobs,chunksize=4),1):
            if audit:
                audit.test('controlled',group)
                audit.test('direct',matched)
            controlled.extend(group)
            direct.extend(matched)
            if n%200==0:print(stamp(),n,flush=True)
    assert len(controlled)==10472 and len(direct)==2645
    assert {f.name:digest(f) for f in raw.INPUTS+code+[HERE/'compute.py',HERE/'rebuild.py']}==hashes
    for filename,rows in [('files.csv',controlled),('direct.csv',direct)]:table(filename,rows)
    run=dict(start=start,end=stamp(),software=raw.__version__,python=sys.version,numpy=np.__version__,
             input_sha256=hashes,input_flow=inputs,seed=SEED,source_codes=CODES,mc_per_test=COUNT,
             controlled=len(controlled),direct=len(direct),monte_carlo_draws=COUNT*(len(controlled)+len(direct)),
             thresholds=481,decisions=481*(len(controlled)+len(direct)),
             checked_fixed_thresholds=POINTS,direct_100ppm=Counter(r['decision']for r in direct),
             ticks_per_unit=TICKS,workers=args.workers)
    write('run.json',run)
    print(stamp(),run['direct_100ppm'],flush=True)
    if audit:audit.finish()
if __name__=='__main__':main()
