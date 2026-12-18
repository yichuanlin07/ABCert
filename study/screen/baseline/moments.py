"""Build exact outward moment intervals. The numerical eigensolver suggests endpoints only."""
from extract import ROOT,SRC,FLAGS,SUB,sha
import os,sys,math,datetime,time,json,multiprocessing as mp,csv
from decimal import Decimal
for p in ('OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[p]='1'
import numpy as np
from reference_verifier import integer,formats,storage,proof
from fractions import Fraction as F
NWORK=int(os.environ.get('QM9_WORKERS','7'))
MASS,R=formats.mass_list(list('HCNOF'),None)
M=dict(zip('HCNOF',MASS))
Q=10**11 # moment in units of 1e-11 u Angstrom^2
X=10**18 # reference coordinates in units of 1e-18 Angstrom
Y=20000 # archived coordinates in half-steps
U=integer.TICKS
K=6.62607015e-34/(8*math.pi**2*1.66053906892e-27*1e-20*1e6)
def rows(vec):
    return [vec[i:i+3]for i in range(0,len(vec),3)]
def read_pair(data):
    line,other=data
    k,names,raw=line.split(' ',2)
    key,symbols,fields=other.split(' ',2)
    assert k==key and names==symbols
    w=[M[i]for i in names]
    g=math.gcd(R,*w)
    w=[v//g for v in w]
    xyz=[Decimal(v) for v in raw.split()]
    assert all(v.as_tuple().exponent>=-18 and len(v.as_tuple().digits)<=20 for v in xyz)
    x=[int(v*X) for v in xyz]
    y=list(map(int,fields.split()))
    assert len(x)==len(y)==3*len(names)
    return int(k),w,R//g,x,y
def half_even(a,b):
    q,r=divmod(a,b)
    return q+(2*r>b or (2*r==b and q%2))
def replay(x):
    # x/X is at most a few angstroms. All nonzero entries are normal.
    if x==0:return 0
    a=abs(x)
    b=X.bit_length()-a.bit_length()
    shift=b+23+((a<<b)<X) if b>=0 else b+23+(a<(X<<(-b)))
    assert 0<=shift<=149 and (1<<23)<=((a<<shift)//X)<(1<<24)
    z=half_even(a<<shift,X)
    return (2 if x>0 else -2)*half_even(z*10000,1<<shift)
def limits(w,r,v,d):
    tensor=integer.inertia(w,rows(v))[0]
    unit=sum(w)*r*d*d
    guess=np.linalg.eigvalsh(np.array(tensor,float)/float(unit))
    S=[[a*Q for a in row]for row in tensor]
    ls=[]
    for j,value in enumerate(guess):
        p=round(float(value)*Q)
        e=1
        while True:
            lo=max(0,p-e)
            hi=max(1,p+e)
            if integer.count_below(S,lo*unit)<=j and integer.count_below(S,hi*unit)>j:break
            e*=2
        ls.append((lo,hi))
    eligible=ls[0][0]*10**9>ls[2][1]
    if not eligible or ls[0][0]*10**5<=ls[2][1]:
        fine=integer.brackets(tensor)
        eligible=integer.eligible(fine)
        guess=[(a+b)/(2*unit*integer.SCALE)for a,b in fine]
    return eligible,guess,ls
def cover(w,r,m):
    # Singular-value perturbation gives |sqrt(I')-sqrt(I)| <= sqrt(12 M)/Y.
    # In Q-moment units |I'-I| <= 2 sqrt(H * I) + H, H=12 M Q/Y^2.
    H=12*sum(w)*Q
    D=r*Y*Y
    limits=[]
    for a,b in m:
        err=1+math.isqrt(4*H*b//D)+(H+D-1)//D
        limits.extend((max(0,a-err),b+err))
    return limits
def calc(data):
    k,w,r,x,y=read_pair(data)
    direct=max(abs(a-b*(X//Y))for a,b in zip(x,y))
    nearest=direct<=X//Y
    b32=all(replay(a)==b for a,b in zip(x,y))
    trunc=all((1 if a>=0 else -1)*(abs(a)//(X//10000))*2==b for a,b in zip(x,y))
    union=nearest or b32 or trunc
    assert max(abs(v)for v in y)<(1<<24)-3
    ok1,xv,xm=limits(w,r,x,X)
    ok2,yv,ym=limits(w,r,y,Y)
    broad=cover(w,r,ym)
    for j,(a,b)in enumerate(xm):
        if union:
            assert broad[2*j]<=a and b<=broad[2*j+1],('outside broad certificate',k,j,a,b,broad)
        broad[2*j]=min(broad[2*j],a)
        broad[2*j+1]=max(broad[2*j+1],b)
    ax=[format(K/v,'.11g')for v in xv] if ok1 else ['']*3
    ay=[format(K/v,'.11g')for v in yv] if ok2 else ['']*3
    return [k,len(w),int(ok1),int(ok2),int(nearest),int(b32),int(trunc),int(union),direct,*ax,*ay,*[j for m in (xm,ym)for axis in m for j in axis],*broad]
def load_lines(kind,ids=None):
    out={}
    with (ROOT/(kind+'.tmp')).open('rt',encoding='ascii')as f:
        for line in f:
            i=int(line.partition(' ')[0])
            if ids is None or i in ids:out[i]=line
    return out
def pair_iter(ids=None):
    x=load_lines('xyz',ids)
    y=load_lines('sdf',ids)
    assert x.keys()==y.keys() and (len(x)==133885 if ids is None else x.keys()==ids)
    for i in sorted(x):yield x[i],y[i]
def main():
    t=time.perf_counter()
    flags={int(s.split()[0]) for s in FLAGS.read_text().splitlines() if s.split() and s.split()[0].isdigit()}
    sub=set(json.loads(SUB.read_bytes()))
    counts={}
    print('Starting exact moment brackets',NWORK,len(flags),len(sub),flush=True)
    names='id atoms xyz_eligible sdf_eligible direct binary32 truncate union max_abs_delta_1e_18_A xyz_A_MHz xyz_B_MHz xyz_C_MHz sdf_A_MHz sdf_B_MHz sdf_C_MHz'.split()+[f'{kind}_{j}_{side}'for kind in ('xyz','sdf','cover')for j in 'ABC'for side in ('lo','hi')]+['flagged','subset']
    with (ROOT/'moments.csv').open('w',encoding='ascii',newline='')as f,mp.Pool(NWORK)as pool:
        write=csv.writer(f)
        write.writerow(names)
        for row in pool.imap(calc,pair_iter(),chunksize=256):
            k=row[0]
            row.extend([int(k in flags),int(k in sub)])
            write.writerow(row)
            for j in [2,3,4,5,6,7,-2,-1]:counts[names[j]]=counts.get(names[j],0)+row[j]
            if k%20000==0:print(k,counts,flush=True)
    note=dict(ended=datetime.datetime.now().astimezone().isoformat(),workers=NWORK,python=sys.version,numpy=np.__version__,n=k,sums=counts,factor_MHz_u_A2=K,moment_units_per_u_A2=Q,seconds=round(time.perf_counter()-t,3))
    print(note,flush=True)
    (ROOT/'moments.json').write_text(json.dumps(note,indent=2)+'\n','utf8')
if __name__=='__main__':main()
