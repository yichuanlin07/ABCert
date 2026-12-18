"""Run the five deterministic stages in the current Python environment."""
from pathlib import Path
import sys,subprocess,hashlib,datetime,json,time
HERE=Path(__file__).resolve().parent
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
if __name__=='__main__':
    t=time.perf_counter()
    started=datetime.datetime.now().astimezone().isoformat()
    old={p.name:sha(p)for p in HERE.glob('*.csv')if p.name in ('counts.csv','single_exceedances.csv')}
    caches=[HERE/f for f in ('sdf.tmp','xyz.tmp','candidates.tmp')]
    if any(p.exists()for p in caches):raise FileExistsError('A temporary file already exists.')
    stages=['extract','moments','search','certify','audit']
    try:
        for stage in stages:
            subprocess.run([sys.executable,'-X','utf8','-B',str(HERE/(stage+'.py'))],cwd=HERE,check=True)
            for name,digest in old.items():
                if sha(HERE/name)!=digest:raise ArithmeticError('Changed result: '+name)
    finally:
        for p in caches:
            if p.is_file()and p.parent==HERE:p.unlink()
    meta=dict(start=started,end=datetime.datetime.now().astimezone().isoformat(),seed=None,seconds=round(time.perf_counter()-t,3),prior_checked=old,
              sha256={p.name:sha(p)for p in sorted(HERE.iterdir())if p.is_file()and p.suffix in ('.py','.json','.jsonl','.csv')and p.name!='run.json'})
    (HERE/'run.json').write_text(json.dumps(meta,indent=2)+'\n','utf8')
    print('Finished after',meta['seconds'],'seconds.')
