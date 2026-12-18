"""Find candidates by an exact sorted sweep over outward broad intervals."""
from moments import ROOT,np,csv,time,json,datetime
A,B=9999,10000
def read():
    keys=[];exc=[]
    with (ROOT/'moments.csv').open('r',encoding='ascii')as f:
        reader=csv.reader(f)
        head=next(reader)
        for row in reader:
            if row[2:4]!=['1','1']:
                exc.append(int(row[0]))
                continue
            keys.append(list(map(int,row[:9]+row[15:])))
    data=np.array(keys,np.int64)
    assert len(keys)+len(exc)==133885
    assert 0<=data[:,9:-2].min() and int(data[:,9:-2].max())*B<2**63
    return data,exc
def sweep(data):
    ids=data[:,0]
    band=data[:,21:27]
    axis=0
    permutations=np.argsort(band[:,axis],kind='stable')
    sorted_band=band[permutations]
    indices=ids[permutations]
    n=len(indices)
    end=np.searchsorted(sorted_band[:,axis]*A,sorted_band[:,axis+1]*B,side='right')
    widths=end-np.arange(n)-1
    assert widths.min()>=0
    pairs=[]
    after_first=int(widths.sum())
    after_second=0
    for base in range(0,n,2048):
        stop=min(n,base+2048)
        ws=widths[base:stop]
        p=np.repeat(np.arange(base,stop),ws)
        q=p+1+np.arange(len(p))-np.repeat(np.cumsum(ws)-ws,ws)
        for j in (2,4):
            keep=(sorted_band[p,j+1]*B>=sorted_band[q,j]*A)&(sorted_band[q,j+1]*B>=sorted_band[p,j]*A)
            p,q=p[keep],q[keep]
            if j==2:after_second+=len(p)
        pairs.extend((min(i,k),max(i,k))for i,k in zip(indices[p].tolist(),indices[q].tolist()))
    assert len(pairs)==len(set(pairs))
    return sorted(pairs),[after_first,after_second,len(pairs)]
def strict(u,v):
    # +1 = every combination matches, -1 = every combination fails, 0 = insufficient.
    ok=all(B*u[j]>=A*v[j+1] and B*v[j]>=A*u[j+1]for j in (0,2,4))
    no=any(B*u[j+1]<A*v[j] or B*v[j+1]<A*u[j]for j in (0,2,4))
    assert not(ok and no)
    return int(ok)-int(no)
if __name__=='__main__':
    t=time.perf_counter()
    data,exc=read()
    sel,counts=sweep(data)
    rec={row[0]:row for row in data.tolist()}
    print('Eligible',len(data),'excluded',exc,'counts after axes',counts,flush=True)
    pairs=[];molecules=set()
    for i,k in sel:
        x=strict(rec[i][9:15],rec[k][9:15])
        y=strict(rec[i][15:21],rec[k][15:21])
        assert x and y,(i,k,x,y)
        pairs.append((i,k,int(x>0),int(y>0)))
        molecules.update((i,k))
    note=dict(ended=datetime.datetime.now().astimezone().isoformat(),n=len(data),exclusions=exc,ids=len(molecules),counts=counts,seconds=round(time.perf_counter()-t,3))
    for mode,d in [('all',data),('direct',data[data[:,4]==1]),('unflagged',data[data[:,-2]==0]),('subset',data[data[:,-1]==1])]:
        ids=set(d[:,0].tolist())
        stats=dict(n=len(ids),pairs=len(ids)*(len(ids)-1)//2,direct_n=int(d[:,4].sum()),union_n=int(d[:,7].sum()),xyz_n=0,sdf_n=0,gained=0,lost=0,retained=0)
        for i,k,x,y in pairs:
            if i not in ids or k not in ids:continue
            stats['xyz_n']+=x;stats['sdf_n']+=y
            stats['gained']+=int(x<y);stats['lost']+=int(x>y);stats['retained']+=x*y
        note[mode]=stats
    with (ROOT/'candidates.tmp').open('w',encoding='ascii',newline='')as f:csv.writer(f).writerows(pairs)
    print(note,flush=True)
    (ROOT/'search.json').write_text(json.dumps(note,indent=2)+'\n','utf8')
