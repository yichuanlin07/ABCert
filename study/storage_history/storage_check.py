"""Check the four storage models on the same 2048 archived files. No network."""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp
import csv, datetime, hashlib, json, os, subprocess, sys, tarfile
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from pathlib import Path
from fractions import Fraction
from statistics import median
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parents[1]
src = _sp.REFERENCE_VERIFIER_SRC
out = root/'storage_history'
previous = out/'archive.csv'
archive = _sp.data_file('qm9_sdf_archive','gdb9.tar.gz')
selection = root/'derived/archive_ids.json'
proofs = out/'certificates'
modes = ('direct','binary32','truncate','unknown')
sys.path.insert(0,str(src))
os.environ["OPENBLAS_NUM_THREADS"]="1"
from reference_verifier import __version__
from reference_verifier.formats import read
from reference_verifier.integer import Bounds
from reference_verifier.proof import evaluate, ppm, propose, report, save

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def now():
    return datetime.datetime.now().astimezone().isoformat()

def write(name, rows, cols):
    with (out/name).open('w',newline='',encoding='utf8') as f:
        writer = csv.DictWriter(f,cols)
        writer.writeheader()
        writer.writerows(rows)

def evaluate_one(job):
    i, raw, check = job
    with TemporaryDirectory() as work:
        path = Path(work)/'record.sdf'
        path.write_bytes(raw)
        data = read(path,4)
        basis = propose(data['mass'],data['grid'])
        limit = Fraction(1,10000)
        result = evaluate(data,basis,'unknown',limit)
        summary = report(result,None,'generation')
        row = dict(id=i,file_sha256=data['sha256'],**summary['branches'],unknown=summary['status'])
        for mode, values in {**result['branches'],'unknown':result}.items():
            for key in ('trial_floor_ticks','upper_ticks'):
                row[f'{mode}_{key}'] = max(r[key] for r in values['axes'].values())
        control = Bounds.prepare(data['mass'],data['grid'],basis)
        row['file_center_upper_ticks'] = max(control.ceiling(j,Fraction(2)) for j in range(3))
        row['zero_fields'] = sum(v==0 for point in data['grid'] for v in point)
        evidence = []
        if check:
            for model in ('truncate','unknown'):
                record = result if model=='unknown' else evaluate(data,basis,model,limit)
                certificate = proofs/f'{i}-{model}.json'
                temp = Path(work)/f'verify-{model}.json'
                save(record,temp)
                validation = subprocess.run(
                    [sys.executable,'-B','-X','utf8','-S','-m','reference_verifier',str(path),
                     '--digits','4','--model',model,'--verify',str(temp)],
                    capture_output=True,cwd=src,check=False)
                answer = json.loads(validation.stdout)
                assert answer['status'] == row[model] == record['status']
                assert validation.returncode == dict(certain=0,counterexample=1,undetermined=3)[row[model]]
                assert answer['scope']=='source_and_mathematics'
                certificate.write_bytes(temp.read_bytes())
                evidence.append(dict(id=i,model=model,axes=answer['axes'],status=answer['status'],
                                     source_verified=True,exit_code=validation.returncode,
                                     proof=certificate.relative_to(root).as_posix(),sha256=sha(certificate)))
    return row,evidence

def main():
    assert __debug__ and __version__ == '0.1.0rc1'
    start = now()
    proofs.mkdir(parents=True,exist_ok=True)
    assert sha(previous) == '3cdb194afd9f0ce8e83b27c285cf1a5ecd96c28f3b8875c22f88b0857f7bfde2'
    with previous.open(encoding='utf8') as stream:
        old = {int(x['id']):x for x in csv.DictReader(stream)}
    assert set(old)==set(json.loads(selection.read_bytes())) and len(old)==2048
    jobs = []
    with tarfile.open(archive,'r|gz') as tar:
        for member in tar:
            if member.name!='gdb9.sdf':
                continue
            lines = []
            for line in tar.extractfile(member):
                lines.append(line)
                if line.strip()!=b'$$$$':
                    continue
                i = int(lines[0].split(b'_')[1])
                if i in old:
                    jobs.append((i,b''.join(lines),old[i]['truncate']=='undetermined'))
                lines=[]
    assert len(jobs)==2048 and {i for i,_,_ in jobs}==set(old)
    with ProcessPoolExecutor(max_workers=5) as pool:
        data = list(pool.map(evaluate_one,jobs,chunksize=5))
    rows = [r for r,_ in data]
    verified = [p for _,group in data for p in group]
    numbers = []
    categories = []
    for r in rows:
        prior = old[r['id']]
        assert prior['file_sha256'] == r['file_sha256']
        assert int(prior['truncate_upper_ticks']) == r['file_center_upper_ticks']
        assert r['truncate_upper_ticks'] <= r['file_center_upper_ticks']
        for mode in modes:
            reason = 'cell-center enclosure' if mode=='truncate' else 'maximum across feasible models'
            if mode in ('direct','binary32'):
                reason='direct or binary32 regression'
            if r[mode]!=prior[mode]:
                categories.append(dict(id=r['id'],model=mode,old=prior[mode],new=r[mode],reason=reason))
            for field in ('trial_floor_ticks','upper_ticks'):
                key = mode+'_'+field
                before,after = int(prior[key]), r[key]
                if before!=after:
                    numbers.append(dict(id=r['id'],model=mode,field=field,old_ppm=ppm(before),
                                        new_ppm=ppm(after),reason=reason))
    write('storage.csv',rows,list(rows[0]))
    write('storage_numbers.csv',numbers,['id','model','field','old_ppm','new_ppm','reason'])
    write('storage_classes.csv',categories,['id','model','old','new','reason'])
    comparison = {m:dict(before=dict(Counter(r[m] for r in old.values())),
                         after=dict(Counter(r[m] for r in rows))) for m in modes}
    earlier = [r['file_center_upper_ticks'] for r in rows]
    current = [r['truncate_upper_ticks'] for r in rows]
    files = [previous,archive,selection,Path(__file__),*(src/'reference_verifier').glob('*.py'),
             src/'reference_verifier/masses.json']
    changes = dict(version=__version__,start=start,finish=now(),seed=None,selection_seed=20261217,
                   input_sha256={p.name:sha(p) for p in files},
                   records=len(rows),digits=4,tolerance_ppm=100,conditions=comparison,
                   changed_numbers=len(numbers),changed_classes=categories,
                   distinct_changed_files=len({r['id'] for r in categories}),
                   old_median_upper_ppm=median(earlier)/1e6,
                   new_median_upper_ppm=median(current)/1e6,
                   median_file_reduction=median(1-a/b for a,b in zip(current,earlier,strict=True)),
                   prior_undetermined=verified,stop=bool(categories))
    accepted = [dict(id=i, model=m, old='undetermined', new='certain', reason=reason)
                for i in (31178, 99400, 129070)
                for m, reason in (('truncate', 'cell-center enclosure'),
                                  ('unknown', 'maximum across feasible models'))]
    changes['accepted_changes'] = accepted
    changes['stop'] = categories != accepted or not all(t['source_verified'] for t in verified) or len(verified) != 6
    (out/'storage.json').write_text(json.dumps(changes,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print(comparison)
    print('Changed classifications',categories[:10],flush=True)
    if changes['stop']:
        raise SystemExit(3)

if __name__=='__main__':
    main()
