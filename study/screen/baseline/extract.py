"""Parse two local QM9 archives and prepare temporary files in the local work directory."""
from pathlib import Path
import os,sys,tarfile,hashlib,json,datetime,time,multiprocessing as mp
from decimal import Decimal
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parents[1]))
import study_paths as paths
SRC=paths.REFERENCE_VERIFIER_SRC
sys.path.insert(0,str(SRC))
from reference_verifier import formats,__version__
assert __version__=='0.1.0rc1' and Path(formats.__file__).resolve().is_relative_to(SRC)
XYZ=paths.data_file('qm9_xyz_archive','dsgdb9nsd.xyz.tar.bz2')
SDF=paths.data_file('qm9_sdf_archive','gdb9.tar.gz')
FLAGS=paths.data_file('qm9_uncharacterized','uncharacterized.txt')
SUB=paths.STUDY_ROOT/'derived/archive_ids.json'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def extract(kind):
    t=time.perf_counter()
    ids=set()
    with (ROOT/(kind+'.tmp')).open('wb')as out:
        if kind=='xyz':
            with tarfile.open(XYZ,'r|bz2')as tar:
                for f in tar:
                    if not f.name.endswith('.xyz'):continue
                    k=int(f.name.split('_')[-1].split('.')[0])
                    lines=tar.extractfile(f).read().replace(b'*^',b'e').splitlines()
                    assert int(lines[1].split()[1])==k and k not in ids
                    ids.add(k)
                    rows=[r.split()[:4]for r in lines[2:2+int(lines[0])]]
                    assert len(rows)==int(lines[0]) and all(len(r)==4 for r in rows)
                    out.write(str(k).encode()+b' '+b''.join(r[0] for r in rows)+b' '+b' '.join(v for r in rows for v in r[1:])+b'\n')
        else:
            with tarfile.open(SDF,'r|gz')as tar:
                for f in tar:
                    if f.name!='gdb9.sdf':continue
                    stream=tar.extractfile(f)
                    while head:=stream.readline():
                        k=int(head.split(b'_')[1])
                        assert k not in ids
                        ids.add(k)
                        body=[head]
                        for line in stream:
                            body.append(line)
                            if line.strip()==b'$$$$':break
                        rows=formats.v2000(b''.join(body).decode('ascii').rstrip().splitlines())
                        assert all(len(v.partition('.')[2])==4 for r in rows for v in r[1:])
                        out.write((str(k)+' '+''.join(r[0]for r in rows)+' '+' '.join(str(2*int(v.replace('.','')))for r in rows for v in r[1:])+'\n').encode())
    assert ids==set(range(1,133886)),(len(ids),max(ids))
    print(kind,len(ids),time.perf_counter()-t,flush=True)
    return kind,round(time.perf_counter()-t,3)
if __name__=='__main__':
    t=time.perf_counter()
    start=datetime.datetime.now().astimezone().isoformat()
    with mp.Pool(2)as pool:stats=dict(pool.map(extract,['xyz','sdf']))
    note=dict(version=__version__,start=start,seed=None,files={p.name:sha(p) for p in [XYZ,SDF,FLAGS,SUB,*sorted((SRC/'reference_verifier').glob('*.py')),SRC/'reference_verifier/masses.json']},extraction_worker_seconds=stats,seconds=round(time.perf_counter()-t,3))
    (ROOT/'inputs.json').write_text(json.dumps(note,indent=2)+'\n','utf8')
