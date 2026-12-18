"""Optional regression comparison. Reads results, never an old implementation or input geometry."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal,localcontext
import math,csv,json,datetime
from rebuild import HERE,digest
def ix(r):return r['source'],str(r['id']),int(r['d'])
def load_csv(f):
    with f.open(encoding='utf8',newline='') as q:return list(csv.DictReader(q))
def clamp(v):return max(20,min(501,math.ceil(F(str(v)))))
def group(t,lo,up):
    if up<=t:return 'certain'
    if t<lo:return 'counterexample'
    return 'undetermined'
def reason(k):
    if k in ('first_ppm','first_A_ppm','first_B_ppm','first_C_ppm','sv_ppm','actual_ppm','rho_min','rho_ref','rel_eigengap','h_over_rho'):
        return 'recomputed_eigenvalues_and_arithmetic_order'
    if k in ('mc95_ppm','mc99_ppm','mcmax_ppm','mc100_violations'):return 'recomputed_independent_draws_same_seed'
    if k in ('first_minus_trial_ppm','trial_ppm'):return 'integer_direction_and_outward_trial_floor'
    return 'verified_per_side_ceiling_and_derived_statistics'
class Audit:
    def __init__(self,path):
        self.path=path
        self.data={k:{ix(r):r for r in load_csv(path/name)} for k,name in [('controlled','files.csv'),('direct','historical.csv')]}
        self.totals=Counter()
        self.maxima={}
        self.changed=[]
        self.checks=[]
    def test(self,kind,rows):
        for r in rows:
            a=self.data[kind].pop(ix(r))
            # The prior analysis used mixed_cert_min_ppm, not the isolated projection column.
            old_low=clamp(a['trial_ppm'])
            old_up=int(a['mixed_cert_min_ppm'])
            new_low=int(r['trial_clear_min_ppm'])
            new_up=int(r['mixed_cert_min_ppm'])
            info=dict(experiment=kind,source=r['source'],id=r['id'],d=r['d'],old_trial_clear=old_low,
                      new_trial_clear=new_low,old_cert=old_up,new_cert=new_up)
            for t in (20,50,100,200,500):
                info['old_'+str(t)]=group(t,old_low,old_up)
                info['new_'+str(t)]=group(t,new_low,new_up)
            if (old_low,old_up)!=(new_low,new_up) or ('decision' in a and a['decision']!=r['decision']):
                info['differences']=[(t,group(t,old_low,old_up),group(t,new_low,new_up)) for t in range(20,501) if group(t,old_low,old_up)!=group(t,new_low,new_up)]
                (HERE/'classification_change.json').write_text(json.dumps(info,indent=2),'utf8')
                raise RuntimeError('CLASSIFICATION CHANGED '+json.dumps(info))
            self.checks.append(info)
            for key,val in a.items():
                if key not in r or val=='' or key in ('id','source','decision','cert_min_ppm'):continue
                if str(r[key])==val:continue
                delta=Decimal(str(r[key]))-Decimal(val)
                if delta==0:continue
                record=[kind,*ix(r),key,val,r[key],str(delta),reason(key)]
                self.changed.append(record)
                tag=kind+'.'+key
                self.totals[tag]+=1
                if tag not in self.maxima or abs(delta)>abs(Decimal(self.maxima[tag][7])):self.maxima[tag]=record
    def finish(self):
        assert not any(self.data.values()) and len(self.checks)==13117
        from compute import table,write,stamp
        table('classification_checks.csv',self.checks)
        with (HERE/'numeric_changes.csv').open('w',encoding='utf8',newline='')as f:
            q=csv.writer(f)
            q.writerow(['experiment','source','id','d','field','before','after','delta','reason'])
            q.writerows(self.changed)
        write('comparison.json',dict(date=stamp(),keys=len(self.checks),grid_decision_pairs=481*len(self.checks),
              classification_changes=0,numeric_changes=self.totals,largest_by_field=self.maxima,
              comparison_source_sha256={k:digest(self.path/k)for k in ['files.csv','historical.csv']},script_sha256=digest(Path(__file__))))

if __name__ == "__main__":
    audit = Audit(HERE / "historical")
    # Preserve the original geometry order, including direct rows after each export group.
    from collections import defaultdict
    from itertools import groupby
    direct = defaultdict(list)
    for row in load_csv(HERE / "direct.csv"):
        source = {"NCI4": "NCI", "G4": "Lee", "G16": "Lee", "QM9": "QM9"}[row["source"]]
        direct[source, row["id"]].append(row)
    for key, rows in groupby(load_csv(HERE / "files.csv"), lambda r: (r["source"], r["id"])):
        audit.test("controlled", rows)
        audit.test("direct", direct.pop(key, []))
    assert not direct
    audit.finish()
    print(f"Checked {len(audit.checks):,} records at 481 thresholds. No classification changed.")
