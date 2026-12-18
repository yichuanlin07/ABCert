"""Strict proof over each closed truncation cell. No tested solver code is imported.

Use shifted determinants, exact rational combinations of test vectors, and
exact LDL pivots. A separate shift check brackets attainable interior errors.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json,sys
import mpmath as mp
from sample import HOME,FILES,read_input,stamp,sha,output,AXES,matrix

S=10**65
TICKS=10**12
TRIAL=10**14
PRECISION=110
mp.mp.dps=PRECISION


def det(A):
    return (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
           -A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
           +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))


def below(A,scale,shift):
    """Strict counts by Jacobi's signature criterion, including singular pivots.

    The signs of leading minors of A*scale - shift*I + epsilon*I at
    infinitesimal positive epsilon exclude zero eigenvalues from the count.
    """
    B=[[A[i][k]*scale-(shift if k==i else 0) for k in AXES] for i in AXES]
    minors=[B[i][i]*B[j][j]-B[i][j]**2 for i,j in ((0,1),(0,2),(1,2))]
    terms=((1,), (B[0][0],1), (minors[0],B[0][0]+B[1][1],1),
           (det(B),sum(minors),sum(B[i][i] for i in AXES),1))
    signs=[next(v for v in row if v)<0 for row in terms]
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def floors(A):
    ans=[]
    for j in AXES:
        a,b=0,S*sum(A[i][i] for i in AXES)+1
        while b>a+1:
            m=(a+b)//2
            if below(A,S,m)>j:b=m
            else:a=m
        assert 0<a<b and below(A,S,a)<=j<below(A,S,b)
        ans.append(a)
    assert ans[0]*10**9>ans[-1]+1
    return ans


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def ldl(A):
    """Exact Schur complements with rational pivots."""
    x=[[F(t) for t in row] for row in A]
    assert all(x[i][j]==x[j][i] for i,j in product(range(len(x)),repeat=2))
    pivots=[]
    while x:
        d=x[0][0]
        if d<=0:return None
        pivots.append(d)
        x=[[x[i][j]-x[i][0]*x[0][j]/d for j in range(1,len(x))] for i in range(1,len(x))]
    return pivots


def propose(A):
    _,vectors=mp.eigsy(mp.matrix(A))
    return [[int(mp.nint(vectors[k,j]*10**34)) for k in AXES] for j in AXES]


def compare(w,C,roots,U,V):
    """Six strict Rayleigh inequalities. Every operation here is rational."""
    center=matrix(w,C)
    weighted=[[w[i]*sum(w[k]*(C[i][a]-C[k][a]) for k in range(len(w))) for a in AXES]
              for i in range(len(w))]
    G=[[dot(a,b) for b in V] for a in V]
    assert ldl(G)
    R=[[dot(a,[dot(r,b) for r in center]) for b in V] for a in V]
    L=[[sum(abs(2*G[j][k]*p[a]-dot(V[j],p)*V[k][a]-dot(V[k],p)*V[j][a])
            for p in weighted for a in AXES) for k in AXES] for j in AXES]
    Q=3*sum(w)**2
    proof=[]
    for i in AXES:
        target=F(U[i],TICKS)
        for upper in (False,True):
            indices=range(i+1) if upper else range(i,3)
            factor=((1+target)*F(roots[i],S)-Q if upper else (1-target)*F(roots[i]+1,S))
            def cell(j,k):
                value=factor*G[j][k]-R[j][k] if upper else R[j][k]-factor*G[j][k]
                return (value if j==k else -abs(value))-L[j][k]
            test=[[cell(j,k) for k in indices] for j in indices]
            ds=ldl(test)
            if ds is None:
                return None
            # Record compact lower bounds on the pivots relative to the corresponding
            # diagonal moment. These are diagnostics. The signs above are exact.
            ratios=[v/R[j][j] for v,j in zip(ds,indices)]
            proof.append(dict(axis="ABC"[i],side="upper" if upper else "lower",positive_pivots=len(ds),
                        scaled_pivot_floor_10_to_36=[int(v*10**36) for v in ratios]))
    return proof


def interior_check(w,Y,C,base,roots,sample):
    """The observed maxima are three specific strictly feasible interior points."""
    _,vectors=mp.eigsy(mp.matrix(base))
    W=sum(w)
    off=[sum(m*r[i] for m,r in zip(w,Y)) for i in AXES]
    out={}
    for j,key in enumerate("ABC"):
        assert sample["maxima"]["near_endpoint"][key]["label"]=="file-"+key+"-+1"
        v=vectors[:,j]
        P=[]
        for r,c in zip(Y,C):
            p=mp.matrix([x*W-s for x,s in zip(r,off)])
            g=p-v*(p.T*v)[0]
            x=[TRIAL*t+int(mp.sign(q))*(TRIAL-1) for t,q in zip(c,g)]
            assert all(0<(a-b*TRIAL)*(1 if b>0 else -1)<2*TRIAL for a,b in zip(x,r))
            P.append(x)
        vals=floors(matrix(w,P))
        lo=F(vals[j],TRIAL**2*(roots[j]+1))-1
        hi=F(vals[j]+1,TRIAL**2*roots[j])-1
        assert 0<lo<hi
        assert abs(F(sample["axes"][key]["T"])-lo)<F(1,10**55)
        assert hi-lo<F(1,10**60)
        T=F(int(lo*10**48),10**48)
        U=F(sample["axes"][key]["U"])
        assert 0<T<=lo<hi<U
        out[key]=dict(T_floor_times_10_to_48=int(T*10**48),
                      T_ceiling_times_10_to_48=1+int(hi*10**48),
                      relative_gap_ceiling_times_10_to_42=1+int((U/T-1)*10**42))
    return out


def run(uid):
    start=stamp()
    rec,w,y,d,center,ct,hashes=read_input(uid)
    path=HOME/f"sample-{uid}.json"
    sample=json.loads(path.read_text("utf8"))
    assert hashes==sample["inputs_sha256"] and sample["script_sha256"]==sha(HOME/"sample.py")
    assert sample["reaches_or_exceeds_bound"]==0
    assert all(F(sample["axes"][k]["U"])==F(ct[i],TICKS) for i,k in enumerate("ABC"))
    file_tensor=matrix(w,y)
    roots=floors(file_tensor)
    source=None
    for label,vec in (("independent_file_eigenvectors_10^34",propose(file_tensor)),
                      ("independent_center_eigenvectors_10^34",propose(matrix(w,center))),
                      ("recorded_certificate_basis",rec["basis"])):
        proof=compare(w,center,roots,ct,vec)
        if proof is not None:
            source=label
            break
    if source is None: raise ArithmeticError((uid,"enclosure not established"))
    interior=interior_check(w,y,center,file_tensor,roots,sample)
    result=dict(start=start,finish=stamp(),id=uid,version=rec["version"],model=rec["model"],seed=None,
                inputs_sha256={**hashes,path.name:sha(path),"sample.py":sha(HOME/"sample.py")},
                python=sys.version,mpmath=mp.__version__,mp_dps=PRECISION,script_sha256=sha(Path(__file__)),
                covered_closed_cell_vertices=1<<(3*len(y)),enumerated_feasible_vertices=1,
                directions=source,root_scaling=str(S),strict_comparisons=proof,
                strict_all_axis_enclosure=True,feasible_lower_checks=interior)
    print(uid,source,len(proof),sum(len(r["scaled_pivot_floor_10_to_36"]) for r in proof),flush=True)
    output(HOME/f"enclosure-{uid}.json",result)


if __name__=="__main__":
    if not __debug__:raise ValueError("Keep assertions enabled.")
    if any(HOME.glob("STOP-*.json")):raise ArithmeticError("Point sample stopped.")
    for uid in FILES:run(uid)
