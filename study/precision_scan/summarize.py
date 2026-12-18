"""Scan integer ppm thresholds by exact upper ticks and unrounded rational trial limits."""
import csv,math,json,sys,hashlib,datetime
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as F
import numpy as np
from compute import HERE,table,write,stamp,POINTS,COUNT,UNIT,SEED,threshold
from rebuild import digest
def load(name):
    with (HERE/name).open(encoding='utf8',newline='')as f:return list(csv.DictReader(f))
def vals(rows,k):return np.array([float(r[k])for r in rows])
def quantile(x):
    return dict(zip(['min','q05','median','q95','q99','max'],map(float,np.quantile(x,[0,.05,.50,.95,.99,1]))))
def kappa(t):
    x=t*1e-6
    return x/(1+math.sqrt(1+x))
def digits(r,t,pre):
    return math.ceil(math.log10(math.sqrt(3)*(1/kappa(t)+int(pre))/(2*r)))
def split(rows,columns):
    groups=defaultdict(list)
    for r in rows:groups[tuple(r[k]for k in columns)].append(r)
    return groups
def scan(rows,s,d):
    ticks=np.array([int(r['upper_ticks'])for r in rows],np.int64)
    stop=np.array([threshold(F(int(r['trial_numerator'])*10**6,int(r['trial_denominator']))) for r in rows])
    assert np.array_equal(stop,vals(rows,'trial_clear_min_ppm'))
    assert np.array_equal(np.clip((ticks+UNIT-1)//UNIT,20,501),vals(rows,'mixed_cert_min_ppm'))
    first,actual,sv=map(lambda k:vals(rows,k),['first_ppm','actual_ppm','sv_ppm'])
    rho0=vals(rows,'rho_ref')
    h=.5*10.**(-vals(rows,'d'))
    out=[]
    for t in range(20,501):
        cert=ticks<=t*UNIT
        witness=t<stop
        open_=~(cert|witness)
        a=first<=t
        b=actual<=t
        c=sv<=t
        pre=rho0>=math.sqrt(3)*h*(1+1/kappa(t))
        assert not np.any(cert&witness) and not np.any(cert&~b)
        assert not np.any(pre&~c)
        out.append(dict(source=s,d=d,ppm=t,n=len(rows),cert_n=int(cert.sum()),cert_fraction=float(cert.mean()),
           first_n=int(a.sum()),trial_n=int((~witness).sum()),prop_n=int(cert.sum()),sv_n=int(c.sum()),actual_n=int(b.sum()),
           first_prop_diff_n=int((a^cert).sum()),first_trial_diff_n=int((a^~witness).sum()),first_cert_diff_n=int((a^cert).sum()),
           first_pass_trial_exceeds_n=int((a&witness).sum()),first_fails_trial_within_n=int((~a&~witness).sum()),
           first_pass_not_cert_n=int((a&~cert).sum()),cert_not_first_n=int((cert&~a).sum()),
           first_pass_actual_exceeds_n=int((a&~b).sum()),rule_pre_n=int(pre.sum()),rule_pre_not_cert_n=int((pre&~cert).sum()),
           mixed_cert_n=int(cert.sum()),mixed_cert_fraction=float(cert.mean()),first_mixed_diff_n=int((a^cert).sum()),
           counterexample_n=int(witness.sum()),undetermined_n=int(open_.sum())))
    return out
def summarize(s,d,rows,sc):
    q={k:quantile(vals(rows,k))for k in ('actual_ppm','mc95_ppm','mc99_ppm','mcmax_ppm','first_ppm','trial_ppm',
        'prop_ppm','actual_over_prop','mc95_over_prop','mc99_over_prop','prop_over_h_rho','prop_minus_first_ppm',
        'first_minus_trial_ppm','rel_eigengap','rho_min','sv_ppm','h_over_rho')}
    f=vals(rows,'first_ppm')
    t=vals(rows,'trial_ppm')
    u=vals(rows,'prop_ppm')
    a=vals(rows,'actual_ppm')
    x=vals(rows,'h_over_rho')
    y=u*1e-6
    gap=[F(int(r['upper_ticks']),int(r['trial_floor_ticks']))-1 for r in rows]
    high=rows[np.argmax(gap)]
    return dict(source=s,d=d,n=len(rows),summaries=q,relative_width=quantile(np.array(gap,float)),
        narrow_n=sum(v<F(1,1000)for v in gap),widest=[high['source'],high['id']],
        pearson=float(np.corrcoef(x,y)[0,1]),linear_slope_through_zero=float(x@y/(x@x)),
        first_lt_trial_floor_n=int((f<t).sum()),actual_above_mc95_n=int((a>vals(rows,'mc95_ppm')).sum()),
        actual_above_mc99_n=int((a>vals(rows,'mc99_ppm')).sum()),
        first_grid_file_differences=sum(threshold(float(r['first_ppm']))!=int(r['mixed_cert_min_ppm']) for r in rows),
        first_grid_pairs=sum(v['first_mixed_diff_n']for v in sc),
        first_pass_witness_files=sum(threshold(float(r['first_ppm']))<int(r['trial_clear_min_ppm']) for r in rows),
        first_pass_witness_pairs=sum(v['first_pass_trial_exceeds_n'] for v in sc),
        selected_thresholds=[v for v in sc if v['ppm'] in POINTS])
def main():
    run=json.loads((HERE/'run.json').read_bytes())
    c,h=map(load,['files.csv','direct.csv'])
    assert run['software']=='0.1.0rc1'
    assert run['monte_carlo_draws']==(len(c)+len(h))*10000==131170000
    assert len(c)==10472 and len(h)==2645
    result=dict(date=stamp(),software=run['software'],seed=SEED,mc_draws_per_file=COUNT,mc_draws=run['monte_carlo_draws'])
    selected=[]
    for label,data,name in [('controlled',c,'scan.csv'),('direct',h,'direct_scan.csv')]:
        summary=[];grid=[]
        for (s,d),one in split(data,['source','d']).items():
            sweep=scan(one,s,int(d))
            grid.extend(sweep)
            summary.append(summarize(s,int(d),one,sweep))
        result[label]=summary
        table(name,grid)
        selected.extend(dict(experiment=label,**r)for r in grid if r['ppm']in POINTS)
    table('selected.csv',selected)
    all_scans=scan(h,'all','mixed')
    table('direct_all_scan.csv',all_scans)
    result['direct_all']=summarize('all','mixed',h,all_scans)
    controls={(r['source'],r['d'],r['ppm']):r for r in selected if r['experiment']=='controlled'}
    result['scaling']=[]
    for s,rows in split(c,['source']).items():
        for lo,t in ((4,200),(3,500)):
            s0=s[0]
            ra=controls[s0,lo,t]
            rb=controls[s0,lo+1,t//10]
            a={r['id'] for r in rows if int(r['d'])==lo and int(r['mixed_cert_min_ppm'])<=t}
            b={r['id'] for r in rows if int(r['d'])==lo+1 and int(r['mixed_cert_min_ppm'])<=t//10}
            rec=dict(source=s0,first=[lo,t,ra['cert_n']],second=[lo+1,t//10,rb['cert_n']],
                     count_equal=ra['cert_n']==rb['cert_n'],different_ids=sorted(a^b))
            assert rec['count_equal'],rec
            result['scaling'].append(rec)
    small=[r for r in h if int(r['n_atoms'])<=6]
    total=sum(2**(3*int(r['n_atoms'])) for r in small)
    assert len(small)==30 and total==1871872
    result['vertex_count_from_eligible_sizes']=dict(files=len(small),atoms=Counter(r['n_atoms']for r in small),
        vertices=total,enumeration_in_this_script=False)
    table('rule.csv',[dict(rho_min_angstrom=x,ppm=t,d_known_file=digits(x,t,False),d_before_export=digits(x,t,True))
        for x in [.1,.2,.25,.3,.4,.5,.6,.75,1.,1.25,1.5,1.75,2.,2.5,3.,5.,10.] for t in POINTS])
    table('rule_radii.csv',[dict(d=d,ppm=t,min_file_radius=math.sqrt(3)*.5*10**(-d)/kappa(t),
          min_pre_export_radius=math.sqrt(3)*(1/kappa(t)+1)*.5*10**(-d)) for d in (3,4,5,6)for t in POINTS])
    out=[]
    for (s,k),rows in split(c,['source','id']).items():
        for t in POINTS:
            r0=float(rows[0]['rho_ref'])
            passes=[int(r['d'])for r in rows if int(r['mixed_cert_min_ppm'])<=t]
            out.append(dict(source=s,id=k,ppm=t,rho_ref=r0,d_rule=digits(r0,t,True),
                       first_cert_3_to_6=min(passes,default=''),cert_pattern=''.join('Y' if d in passes else 'N' for d in (3,4,5,6))))
    table('digits.csv',out)
    table('digits_counts.csv',[dict(source=s,ppm=t,n=len(rows),**{'cert_d'+str(d):sum(r['first_cert_3_to_6']==d for r in rows)
       for d in range(3,7)},none=sum(r['first_cert_3_to_6']=='' for r in rows),**{'rule_d'+str(d):sum(r['d_rule']==d for r in rows)
       for d in range(3,8)})for (s,t),rows in split(out,['source','ppm']).items()])
    result['hashes']={k:digest(HERE/k)for k in ['rebuild.py','compute.py','summarize.py','run.json','files.csv','direct.csv',
        'scan.csv','direct_scan.csv','direct_all_scan.csv','selected.csv','rule.csv','rule_radii.csv','digits.csv','digits_counts.csv']}
    write('summary.json',result)
    print(result['scaling'],result['vertex_count_from_eligible_sizes'])
    for s in result['direct']+[result['direct_all']]:
        print(s['source'],s['n'],s['narrow_n'],s['relative_width']['median'],s['first_lt_trial_floor_n'],s['first_grid_file_differences'],
              s['first_grid_pairs'],s['first_pass_witness_files'],s['first_pass_witness_pairs'])
if __name__=='__main__':main()
