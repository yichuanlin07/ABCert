"""Run 0.1.0rc1 union proofs for candidates. Use file-relative upper bounds for each axis."""
from moments import *
from search import read,strict
from collections import Counter
AX='ABC'
def ceildiv(a,b):
    return -(-a//b)
def exact_moments(w,r,v,d):
    return integer.brackets(integer.inertia(w,rows(v))[0]),sum(w)*r*d*d*integer.SCALE
def scaled(h,den):
    return [k for a,b in h for k in ((a*10**24)//den,ceildiv(b*10**24,den))]
def proof_item(data):
    k,w,r,x,y=read_pair(data)
    grid=rows(y)
    record=dict(mass=w,mass_denominator=r,grid=grid,digits=4)
    basis=proof.propose(w,grid)
    p=proof.evaluate(record,basis,'unknown',F(1,10000))
    assert p['infeasible']==[] and integer.eligible(integer.brackets(integer.inertia(w,grid)[0]))
    xf=scaled(*exact_moments(w,r,x,X));yf=scaled(*exact_moments(w,r,y,Y))
    out=dict(id=k,basis=basis,xyz=xf,sdf=yf)
    for branch in ['direct','truncate','binary32','union']:
        vals=(p if branch=='union'else p['branches'][branch])['axes']
        ticks=[vals[j]['upper_ticks'] for j in AX]
        out[branch]=[v for j,e in enumerate(ticks)for v in (max(0,U-e)*yf[2*j]//U,ceildiv((U+e)*yf[2*j+1],U))]
        out[branch+'_ticks']=ticks
        compatible=(branch=='union' or branch=='binary32'
                    or (branch=='direct' and all(abs(a-b*(X//Y))<=X//Y for a,b in zip(x,y)))
                    or (branch=='truncate' and all((1 if a>=0 else -1)*(abs(a)//(X//10000))*2==b for a,b in zip(x,y))))
        if compatible:
            for j in (0,2,4):
                assert out[branch][j]<=xf[j] and xf[j+1]<=out[branch][j+1],('bound fail',k,branch,xf,out[branch])
    # Ensure all possible source moments are positive, including near-linear cases.
    if not out['union'][0]:
        for branch in storage.MODELS[:3]:
            if branch=='truncate':
                z=[v+(v>0)-(v<0)for v in y]
                c=integer.brackets(integer.inertia(w,rows(z))[0])[0][0]
                H=sum(w)*sum(m*sum(1 if j else 4 for j in row)for m,row in zip(w,grid))
            else:
                c=integer.brackets(integer.inertia(w,grid)[0])[0][0]
                H=3*sum(w)**2*storage.enclosing_radius(grid,branch)**2
            assert c>H*integer.SCALE,(k,branch,c,H)
    return out
def gap(u,v):
    # Tight absolute comparison for positive moment intervals; return ppm for display.
    lo=max(max(F(0),1-F(u[j+1],v[j]),1-F(v[j+1],u[j]))for j in (0,2,4))
    hi=max(max(1-F(u[j],v[j+1]),1-F(v[j],u[j+1]))for j in (0,2,4))
    assert (hi<=F(1,10000))==(strict(u,v)>0)
    assert (lo>F(1,10000))==(strict(u,v)<0)
    return [max(0.0,math.nextafter(float(lo*10**6),-math.inf)), math.nextafter(float(hi*10**6),math.inf)]
def main():
    t=time.perf_counter()
    data,exc=read()
    broad_ex={r[0]for r in data.tolist()if r[21]*10**9<=r[26]}
    with (ROOT/'candidates.tmp').open('rt')as f:candidates=[list(map(int,row)) for row in csv.reader(f)]
    ids={k for i,j,x,y in candidates for k in [i,j]}
    print('Records with pair candidates',len(ids),'additional positivity checks',sorted(broad_ex),flush=True)
    items={}
    with (ROOT/'proofs.jsonl').open('w',encoding='ascii')as f,mp.Pool(NWORK)as pool:
        for rec in pool.imap(proof_item,pair_iter(ids|broad_ex),chunksize=4):
            items[rec['id']]=rec
            f.write(json.dumps(rec,separators=(',',':'))+'\n')
    flags={r[0]:r for r in data.tolist()}
    pairs=[]
    for i,j,raw,file in candidates:
        p,q=items[i],items[j]
        assert strict(p['xyz'],q['xyz'])==2*raw-1 and strict(p['sdf'],q['sdf'])==2*file-1
        a=flags[i];b=flags[j]
        entry=dict(i=i,j=j,direct_compatible=a[4]*b[4],union_compatible=a[7]*b[7],
                   unflagged=(1-a[-2])*(1-b[-2]),subset=a[-1]*b[-1],
                   xyz=raw,sdf=file)
        entry['outcome']=['neither','gained','lost','retained'][raw*2+file]
        for key in ('xyz','sdf','direct','union'):
            tag=strict(p[key],q[key])
            if key in ('direct','union'):
                entry[key]=['unresolved','match','nonmatch'][tag]
                if tag:
                    assert tag==(2*file-1)
                    if entry[key+'_compatible']:assert tag==(2*raw-1),('Contradiction',entry)
            lo,hi=gap(p[key],q[key])
            entry[key+'_lo_ppm']=lo
            entry[key+'_hi_ppm']=hi
        if entry['union']!='unresolved':assert entry['direct']==entry['union']
        pairs.append(entry)
    with (ROOT/'pairs.csv').open('w',encoding='ascii',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=pairs[0].keys())
        wr.writeheader();wr.writerows(pairs)
    out=[]
    for group in ('all','unflagged','subset'):
        for model in ('direct','union'):
            for subset in (False,True):
                ids={i for i,v in flags.items() if (group=='all' or (group=='unflagged'and not v[-2]) or (group=='subset'and v[-1]))and(not subset or v[4 if model=='direct'else 7])}
                sub=[p for p in pairs if p['i']in ids and p['j']in ids]
                n=len(ids);m=n*(n-1)//2
                ct=Counter(p[model] for p in sub)
                x=sum(p['xyz']for p in sub);y=sum(p['sdf']for p in sub)
                ycert=ct['match'];ncert=m-len(sub)+ct['nonmatch']
                stat=dict(group=group,model=model,scope=('compatible_only' if subset else 'conditional_all'),n=n,pairs=m,
                    candidates=len(sub),xyz_match=x,sdf_match=y,xyz_nonmatch=m-x,sdf_nonmatch=m-y,
                    retained=sum(p['outcome']=='retained'for p in sub),gained=sum(p['outcome']=='gained'for p in sub),lost=sum(p['outcome']=='lost'for p in sub),
                    neither=sum(p['outcome']=='neither' for p in sub)+m-len(sub),certified_match=ycert,certified_nonmatch=ncert,
                    unresolved_match=y-ycert,unresolved_nonmatch=m-y-ncert,unresolved_total=ct['unresolved'])
                assert ycert+ncert+ct['unresolved']==m and stat['unresolved_match']+stat['unresolved_nonmatch']==ct['unresolved']
                assert stat['gained']+stat['retained']==y and stat['lost']+stat['retained']==x
                assert sum(stat[s]for s in ['neither','retained','gained','lost'])==m
                out.append(stat)
                if group=='all':print(stat,flush=True)
    with (ROOT/'counts.csv').open('w',encoding='ascii',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=out[0].keys());wr.writeheader();wr.writerows(out)
    near={}
    for key in ('xyz','sdf'):
        best=min(pairs,key=lambda p:min(abs(p[key+'_lo_ppm']-100),abs(p[key+'_hi_ppm']-100)))
        near[key]={k:best[k]for k in ['i','j',key+'_lo_ppm',key+'_hi_ppm']}
    note=dict(ended=datetime.datetime.now().astimezone().isoformat(),n_proofs=len(items),near=near,moment_units_per_u_A2=10**24,extra_checks=sorted(broad_ex),seconds=round(time.perf_counter()-t,3))
    print(note,flush=True)
    (ROOT/'certify.json').write_text(json.dumps(note,indent=2)+'\n','utf8')
if __name__=='__main__':main()
