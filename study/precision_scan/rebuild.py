"""Read the selected reference geometries and the numerical fields of stored structures.
No previous implementation is loaded. No database is contacted. Coordinate text stays in memory.
"""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp
import hashlib, json, math, os, re, sys, tarfile
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

sys.dont_write_bytecode=True
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
HERE=Path(__file__).resolve().parent
TOP=HERE.parents[1]
ROOT = _sp.STUDY_ROOT
PROTOCOL = ROOT / 'derived'
SRC = _sp.REFERENCE_VERIFIER_SRC
LEE = _sp.data_file('lee_raw_archive', 'raw_outputs.tar.xz')
QM9_SDF = _sp.data_file('qm9_sdf_archive', 'gdb9.tar.gz')
QM9_XYZ = _sp.data_file('qm9_xyz_archive', 'dsgdb9nsd.xyz.tar.bz2')
sys.path.insert(0,str(SRC))
from reference_verifier import __version__,formats
from reference_verifier.integer import eligible,inertia,brackets
assert Path(formats.__file__).resolve().is_relative_to(SRC)
SEED=20261217
INPUTS = [PROTOCOL/'nci.json', LEE, QM9_SDF, QM9_XYZ, PROTOCOL/'archive_ids.json', PROTOCOL/'sample.json']
def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def sha(b):return hashlib.sha256(b).hexdigest()
def load(path):return json.loads(path.read_bytes())
def exact(rows):return [[F(v) for v in row] for row in rows]
def grid(x,d):
    unit=10**d
    return [[2*round(v*unit)for v in row] for row in x]
def grid_stored(x,d):
    Y=grid(x,d)
    assert all(F(k,2*10**d)==a for r,w in zip(Y,x,strict=True) for k,a in zip(r,w,strict=True))
    return Y
def within(x,y,d):
    half=F(1,2*10**d)
    return all(abs(v-w)<=half for a,b in zip(x,y,strict=True) for v,w in zip(a,b,strict=True))
def formula_rows(rows):
    assert all(len(row)==4 for row in rows)
    return [row[0]for row in rows],exact([row[1:] for row in rows])
def nci():
    # Input is the frozen double-precision array from the optimized conformer, not a bound table.
    rows=load(PROTOCOL/'nci.json')
    assert load(PROTOCOL/'sample.json')==[v['smiles'] for v in rows]
    tasks=[]
    for j,r in enumerate(rows):
        assert r['seed']==SEED+j
        x=exact(r['origin'])
        a,y=formula_rows(formats.xyz(r['xyz'].rstrip().splitlines()))
        b,z=formula_rows(formats.v2000(r['molblock'].rstrip().splitlines()))
        assert a==b==r['atoms'] and y==z and within(x,y,4)
        tasks.append(('NCI',str(r['id']),a,x,y,sha(r['xyz'].encode()),True))
    assert len(tasks)==512
    return tasks,dict(n=512,matching_xyz_v2000=512,reference='Stored full precision NCI conformer arrays')
def lee():
    found=0
    logs=0
    outside=defaultdict(list)
    pairs={}
    with tarfile.open(LEE,'r|xz')as tar:
        for f in tar:
            logs+=f.name.endswith('.log')
            m=re.fullmatch('calcs/([0-9]+)/fudging/calc[.]log',f.name)
            if not m:continue
            k=m.group(1)
            found+=1
            raw=tar.extractfile(f).read()
            txt=raw.decode('latin1')
            if 'Normal termination of Gaussian' not in txt:outside['abnormal'].append(k);continue
            if 'Optimization completed.' not in txt:outside['optimization'].append(k);continue
            if 'Input orientation:' not in txt:outside['orientation'].append(k);continue
            rows=[]
            for line in txt.rsplit('Input orientation:',1)[1].splitlines()[5:]:
                if '---' in line:break
                rows.append(line.split())
            assert rows and all(len(row)==6 and all(len(a.partition('.')[2])==6 for a in row[3:]) for row in rows)
            table_elements=[formats.ELEMENTS[int(row[1])-1] for row in rows]
            y=exact([row[3:] for row in rows])
            part=txt[txt.rindex('1\\1\\'):]
            section=''.join(line.strip()for line in part.splitlines()).split('\\\\')[3]
            rec=[line.split(',')for line in section.split('\\')[1:]]
            a=[r[0].split('(')[0]for r in rec]
            x=exact([r[-3:]for r in rec])
            assert a==table_elements
            pairs[k]=(a,x,y,sha(raw))
    assert found==82 and logs==7443
    tasks=[];seen=defaultdict(list)
    for k in sorted(pairs,key=int):
        a,x,y,digest_=pairs[k]
        q=np.array(x,float)
        ii,jj=np.triu_indices(len(a),1)
        vec=np.sort(np.linalg.norm(q[ii]-q[jj],axis=1))
        key=tuple(sorted(a))
        duplicate=next((k0 for k0,v in seen[key] if max(abs(vec-v),default=0)<1e-6),None)
        if duplicate is not None:outside['duplicate'].append([k,duplicate]);continue
        seen[key].append((k,vec))
        masses,den=formats.mass_list(a,None)
        T=inertia(masses,grid_stored(y,6))[0]
        T0=inertia(masses,[[int(t*10**12)for t in row]for row in x])[0]
        assert all((v*10**12).denominator==1 for row in x for v in row)
        if not eligible(brackets(T)) or not eligible(brackets(T0)):
            outside['moment_ratio'].append(k)
            continue
        assert within(x,y,6),k
        tasks.append(('Lee',k,a,x,y,digest_,True))
    assert len(tasks)==58
    return tasks,dict(logs=logs,selected=found,exclusions=dict(outside),n=len(tasks))
def reference_qm9():
    ids=set(load(PROTOCOL/'archive_ids.json'))
    items={}
    with tarfile.open(QM9_XYZ,'r|bz2')as tar:
        for f in tar:
            if not f.name.endswith('.xyz'):continue
            k=int(f.name.split('_')[-1].split('.')[0])
            if k not in ids:continue
            raw=tar.extractfile(f).read()
            lines=raw.decode().replace('*^','e').splitlines()
            assert int(lines[1].split()[1])==k and k not in items
            a,x=formula_rows([r.split()[:4] for r in lines[2:2+int(lines[0])]])
            assert len(a)==int(lines[0])
            items[k]=(a,x)
    assert len(items)==2048
    return items
def archive_qm9():
    ids=set(load(PROTOCOL/'archive_ids.json'))
    entries={}
    with tarfile.open(QM9_SDF,'r|gz')as tar:
        for member in tar:
            if member.name!='gdb9.sdf':continue
            f=tar.extractfile(member)
            while head:=f.readline():
                k=int(head.split(b'_')[1])
                kept=[head] if k in ids else None
                for line in f:
                    if kept is not None:kept.append(line)
                    if line.strip()==b'$$$$':break
                if kept is None:continue
                raw=b''.join(kept)
                rows=formats.v2000(raw.decode('ascii').rstrip().splitlines())
                assert k not in entries and all(len(v.partition('.')[2])==4 for row in rows for v in row[1:])
                a,y=formula_rows(rows)
                entries[k]=(a,y,sha(raw))
    assert len(entries)==2048
    return entries
def tasks():
    with ProcessPoolExecutor(max_workers=4)as ex:
        ff=[ex.submit(f) for f in [nci,lee,reference_qm9,archive_qm9]]
        (a,info_n),(b,info_l),ref,arch=[f.result() for f in ff]
    qm=[];outside=[]
    for i in sorted(ref):
        names,x=ref[i]
        elements,y,s=arch[i]
        assert elements==names
        direct=within(x,y,4)
        if not direct:outside.append(i)
        qm.append(('QM9',str(i),names,x,y,s,direct))
    assert len(outside)==31
    return a+b+qm,dict(NCI=info_n,Lee=info_l,QM9=dict(n=len(qm),outside=outside))
