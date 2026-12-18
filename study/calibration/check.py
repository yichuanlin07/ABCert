"""Calculate file-level calibration and joint intervals for nearby ordered moments."""
from pathlib import Path
from fractions import Fraction as F
import sys,csv,json,datetime,hashlib,statistics,collections
here=Path(__file__).resolve().parent
root=here.parent
sys.path.insert(0,str(root/'precision_scan'))
import rebuild as raw
from reference_verifier import ratio
from reference_verifier.integer import SCALE,inertia,brackets
from scipy.stats import binomtest
import scipy

def read(p):
    with (root/p).open(encoding='utf8') as f:
        return list(csv.DictReader(f))
def write(name,rows):
    with (here/name).open('w',encoding='utf8',newline='') as f:
        writer=csv.DictWriter(f,list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
def pair(r,m,Y,den):
    file,offset=inertia(m,Y)
    bounds=[(F(a,SCALE),F(b,SCALE)) for a,b in brackets(file)]
    i=min(range(2),key=lambda j:1-bounds[j][0]/bounds[j+1][0])
    j=i+1
    k=3-j-i
    assert 1000*bounds[i][0]>999*bounds[j][1]
    lim=[F(r['prop_'+s+'_ppm'])/1000000 for s in 'ABC']
    lo=[a*(1-t) for (a,b),t in zip(bounds,lim)]
    hi=[b*(1+t) for (a,b),t in zip(bounds,lim)]
    original=(lo[i]+lo[j],hi[i]+hi[j])
    original_split=(max(F(0),lo[j]-hi[i]),hi[j]-lo[i])
    isolated=ratio.linear(m,Y,ratio.propose(m,Y))[k]
    assert isolated.remainder is not None
    bk,ek=bounds[k]
    coeff=[4*w*p for w,P in zip(m,offset) for p in P]
    slopes=[F(z,isolated.denominator)for z in isolated.coeff]
    W=sum(m)
    linear=sum(abs(a-bk*b)for a,b in zip(coeff,slopes))
    margin=linear+(ek-bk)*sum(map(abs,slopes))+ek*isolated.remainder
    low=max(original[0],bounds[i][0]+bounds[j][0]-margin)
    high=min(original[1],bounds[i][1]+bounds[j][1]+margin+6*W*W)
    split_low=max(original_split[0],low-2*hi[i],2*lo[j]-high)
    split_high=min(original_split[1],high-2*lo[i],2*hi[j]-low)
    assert low<=high and split_low<=split_high
    norm=W*den*(2*10**int(r['d']))**2
    a,b=(low+0)/2,high/2
    return dict(source=r['source'],id=r['id'],axes='ABC'[i:j+1],
          gap=r['rel_eigengap'],unit='u angstrom^2',
          mean_lo=float(a/norm),mean_hi=float(b/norm),
          mean_initial_width=float((original[1]-original[0])/2/norm),
          mean_width=float((b-a)/norm),mean_reduction=float(1-2*(b-a)/(original[1]-original[0])),
          split_lo=float(split_low/norm),split_hi=float(split_high/norm),
          split_initial_width=float((original_split[1]-original_split[0])/norm),
          split_width=float((split_high-split_low)/norm),
          split_reduction=float(1-(split_high-split_low)/(original_split[1]-original_split[0])),
          file_relative_width=float(r['prop_ppm'])/float(r['trial_ppm'])-1,
          exact_rational_limits=' '.join(map(str,(a/norm,b/norm,split_low/norm,split_high/norm))))
def main():
    direct=read('precision_scan/direct.csv')
    controlled=read('precision_scan/files.csv')
    branches=read('storage_history/storage.csv')
    narrowed=[r for r in direct if float(r['rel_eigengap'])<.001]
    old=read('precision_scan/scan.csv')
    calibration=[]
    stats={}
    for s in ('QM9','G4','G16','NCI4'):
        group=[r for r in direct if r['source']==s]
        n=len(group)
        row=dict(source=s,n=n)
        for p in (95,99):
            count=sum(float(r['actual_ppm'])>float(r['mc'+str(p)+'_ppm']) for r in group)
            interval=binomtest(count,n).proportion_ci(.95,method='exact')
            row.update({str(p)+'_'+k:v for k,v in zip(('exceed','rate','lower','upper'),
                (count,count/n,interval.low,interval.high))})
        calibration.append(row)
        stats[s]=dict(medians={k:statistics.median(float(r[k])for r in group) for k in
            ('actual_ppm','mc95_ppm','mc99_ppm','trial_ppm','prop_ppm','actual_over_prop')},
            median_width=statistics.median(float(r['prop_ppm'])/float(r['trial_ppm'])-1 for r in group),
            widths_below=sum(int(r['upper_ticks'])*1000<int(r['trial_floor_ticks'])*1001 for r in group),
            certain=sum(r['decision']=='certain' for r in group),
            counterexample=sum(r['decision']=='counterexample' for r in group))
    write('calibration.csv',calibration)
    ca={r['id'] for r in controlled if r['source']=='QM9' and r['d']=='4' and r['decision']=='certain'}
    ar={r['id'] for r in branches if r['direct']=='certain'}
    same={r['id'] for r in controlled if r['source']=='QM9' and r['d']=='4' and r['matches_record']=='1'}
    assert len(ca)==len(ar)==430
    both=sorted(ca&ar,key=int)
    overlap=dict(shared=both,only_controlled=sorted(ca-ar),only_archived=sorted(ar-ca),
                 same_fields=len(same),different_among_shared=sorted((ca&ar)-same,key=int))
    data={(s,k): (raw.formats.mass_list(sym,None),x,y) for s,k,sym,x,y,_,_ in raw.tasks()[0]}
    rows=[]
    for r in narrowed:
        s=r['source']
        (m,den),x,y=data[('Lee' if s in ('G4','G16') else 'NCI' if s=='NCI4' else s,r['id'])]
        grid=raw.grid(x,4) if s=='G4' else raw.grid_stored(y,int(r['d']))
        rows.append(pair(r,m,grid,den))
    write('pairs.csv',rows)
    scale={}
    for s in ('QM9','Lee','NCI'):
        ids=lambda d,p:{r['id'] for r in controlled if r['d']==str(d) and r['source']==s and int(r['mixed_cert_min_ppm'])<=p}
        assert ids(4,200)==ids(5,20) and ids(3,500)==ids(4,50)
        scale[s]=[len(ids(4,200)),len(ids(3,500))]
    values=[root/p for p in ['precision_scan/files.csv','precision_scan/direct.csv','precision_scan/scan.csv','storage_history/storage.csv',
           'precision_scan/rebuild.py','reference_verifier/src/reference_verifier/ratio.py','reference_verifier/src/reference_verifier/integer.py',
           'reference_verifier/src/reference_verifier/masses.json']]+raw.INPUTS+[Path(__file__)]
    res=dict(executed=datetime.datetime.now().astimezone().isoformat(),seed=None,
        input_sha256={p.name:raw.digest(p) for p in values},scipy=scipy.__version__,
        software=raw.__version__,binomial='Clopper-Pearson, two-sided 95%',direct=stats,calibration=calibration,
        scaling=scale,comparison=overlap,close_threshold=.001,close_count=len(rows),close_geometries=len(set((r['source'] if r['source'] not in ('G16','G4') else 'Lee',r['id'])for r in rows)))
    (here/'results.json').write_text(json.dumps(res,indent=2,ensure_ascii=False),'utf8')
    print({**overlap,'shared':len(both)},scale)
    print([(r['id'],r['axes'],r['mean_reduction'],r['split_reduction']) for r in rows])
if __name__=='__main__':
    main()
