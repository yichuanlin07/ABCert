"""Independent sorted check of observed matches and exact one-file threshold comparisons."""
from certify import *
from extract import paths
D=9000   # inclusive threshold 1/9000, wider than 1/10000
def verify(data,offset,expected):
    # Independently order by the largest MOMENT and sweep an expanded tolerance.
    # Standard Python integers make the comparisons exact, regardless of scale.
    rows=sorted(((v[offset+4],v[0],v[offset:offset+6])for v in data.tolist()))
    from bisect import bisect_right
    key=[(D-1)*v[0] for v in rows]
    after=[0,0,0]
    potential=set()
    for i,(z,j,u) in enumerate(rows):
        stop=bisect_right(key,D*u[5])
        after[0]+=stop-i-1
        for k in range(i+1,stop):
            _,l,v=rows[k]
            if u[3]*D<(D-1)*v[2]or v[3]*D<(D-1)*u[2]:continue
            after[1]+=1
            if u[1]*D<(D-1)*v[0]or v[1]*D<(D-1)*u[0]:continue
            after[2]+=1
            potential.add(tuple(sorted((j,l))))
    rec={r[0]:r[offset:offset+6]for r in data.tolist()}
    tags={p:strict(rec[p[0]],rec[p[1]])for p in potential}
    assert 0 not in tags.values()and {k for k,v in tags.items() if v>0}==expected
    near=[]
    for i,j in potential:
        lo,hi=gap(rec[i],rec[j])
        near.append((min(abs(100-lo),abs(100-hi)),i,j,lo,hi))
    near.sort()
    assert near[0][0]<10**6/D-100 and near[0][0]+1e-5<near[1][0]
    return dict(axis_candidates=after,verified=len(expected),near=near[:3])
def main():
    t=time.perf_counter()
    data,exc=read()
    with (ROOT/'pairs.csv').open('rt',encoding='ascii')as f:
        all_pairs=list(csv.DictReader(f))
    wider={}
    for key,offset in [('xyz',9),('sdf',15)]:
        matches={(int(p['i']),int(p['j']))for p in all_pairs if p[key]=='1'}
        wider[key]=verify(data,offset,matches)
    input2=paths.STUDY_ROOT/'derived/second_ids.json'
    second=set(json.loads(input2.read_bytes()))
    assert len(second)==4096
    ids2=[v for v in data.tolist()if v[0]in second]
    assert len(ids2)==4096 and sum(1-v[4]for v in ids2)==61 and not any(v[-1] for v in ids2)
    assert sum(1-v[4]for v in data.tolist()if v[-1])==31
    above={}
    for v in data.tolist():
        i=v[0];x=v[9:15];y=v[15:21]
        below=all(10000*x[j+1]<=10001*y[j] and 10000*x[j]>=9999*y[j+1]for j in (0,2,4))
        higher=any(10000*x[j]>10001*y[j+1]or 10000*x[j+1]<9999*y[j]for j in (0,2,4))
        assert below!=higher,(i,x,y)
        if higher:above[i]=v
    events=[]
    for line in pair_iter(set(above)):
        p=proof_item(line)
        i=p['id'];v=above[i];x=p['xyz'];y=p['sdf']
        err=[max(F(0),F(x[j],y[j+1])-1,1-F(x[j+1],y[j]))for j in (0,2,4)]
        idx=err.index(max(err))
        j=2*idx
        lo=err[idx]*10**6
        hi=max(max(1-F(x[j],y[j+1]),F(x[j+1],y[j])-1)for j in (0,2,4))*10**6
        assert lo>100 and hi-lo<F(1,10**8)
        event=dict(id=i,axis=AX[idx],direct=v[4],union=v[7],subset=v[-1],second=int(i in second),flagged=v[-2],actual_ppm=float((lo+hi)/2),direct_ceiling_ppm=max(p['direct_ticks'])/10**6,union_ceiling_ppm=max(p['union_ticks'])/10**6)
        events.append(event)
    with (ROOT/'single_exceedances.csv').open('w',encoding='ascii',newline='')as f:
        wr=csv.DictWriter(f,fieldnames=events[0].keys());wr.writeheader();wr.writerows(events)
    meta=dict(ended=datetime.datetime.now().astimezone().isoformat(),second_ids_sha256=sha(input2),second_n=len(ids2),second_direct_incompatible=sum(1-v[4]for v in ids2),
        second_first_intersection=sum(v[-1]for v in ids2),single_actual_over_100_ppm=len(above),in_subset=sum(v['subset'] for v in events),
        in_second=sum(v['second'] for v in events),in_flagged=sum(v['flagged']for v in events),wider_search=wider,seconds=round(time.perf_counter()-t,3))
    (ROOT/'audit.json').write_text(json.dumps(meta,indent=2)+'\n','utf8')
    print(meta)
if __name__=='__main__':main()
