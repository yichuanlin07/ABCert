import argparse
import csv
import hashlib
import json
import re
import subprocess
import sys
import tarfile
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from fractions import Fraction
from pathlib import Path
from threading import Event

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import study_paths as paths


def default_exe():
    if paths.ABCERT_EXE:
        return paths.STUDY_ROOT / paths.ABCERT_EXE
    return paths.STUDY_ROOT.parent / 'bin' / ('abcert.exe' if sys.platform == 'win32' else 'abcert')


OUTPUT = paths.STUDY_ROOT / 'results' / 'validation'
ROOT = HERE.parent
WORK = paths.WORK_DIR
DATA = paths.DATA_DIR
TABLES = ['precision_scan/direct.csv', 'storage_history/storage.csv']
KEYS = ['digits', 'elements', 'grid', 'mass', 'mass_denominator']
MODELS = ['direct', 'truncate', 'binary32', 'unknown']
EXIT = {'certain': 0, 'counterexample': 1, 'undetermined': 3}
stop = Event()


def now():
    return datetime.now().astimezone().isoformat(timespec='seconds')


def digest(file):
    with file.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read_table(file):
    with file.open('r', encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def sources(folder, data, direct, storage, conformers):
    files = {}

    def save(source, key, suffix, raw):
        if not key.isascii() or not key.isdecimal() or (source, key) in files:
            raise ValueError(f'Invalid or repeated record {source} {key}')
        path = folder / f'{source}_{key}.{suffix}'
        path.write_bytes(raw)
        files[source, key] = path

    for record in json.loads(conformers.read_bytes()):
        save('NCI4', str(record['id']), 'xyz', record['xyz'].encode())

    ids = {row['id'] for row in direct if row['source'] == 'G16'}
    with tarfile.open(data / 'raw_outputs.tar.xz', 'r|xz') as archive:
        for member in archive:
            match = re.fullmatch(r'calcs/(\d+)/fudging/calc\.log', member.name)
            if not match or match[1] not in ids:
                continue
            raw = archive.extractfile(member).read()
            save('G16', match[1], 'log', raw)
            block = raw.decode('latin1').rsplit('1\\1\\', 1)[1]
            sections = ''.join(line.strip() for line in block.splitlines()).split('\\\\')
            atoms = [a.split(',') for a in sections[3].split('\\')[1:]]
            lines = [str(len(atoms)), 'Lee']
            for atom in atoms:
                grid = [round(Fraction(v) * 10000) for v in atom[-3:]]
                lines.append(' '.join([atom[0].split('(')[0], *(f'{v / 10000:.4f}' for v in grid)]))
            save('G4', match[1], 'xyz', ('\n'.join(lines) + '\n').encode())

    ids = {row['id'] for row in storage}
    with tarfile.open(data / 'gdb9.tar.gz', 'r|gz') as archive:
        for member in archive:
            if member.name != 'gdb9.sdf':
                continue
            f = archive.extractfile(member)
            while head := f.readline():
                key = str(int(head.split(b'_')[1]))
                keep = key in ids
                lines = [head]
                for line in f:
                    if keep:
                        lines.append(line)
                    if line.strip() == b'$$$$':
                        break
                if keep:
                    save('QM9', key, 'sdf', b''.join(lines))
            break
    return files


def check(old, new, source, key, model):
    if old != new:
        stop.set()
        raise RuntimeError(f'{source} {key} {model}: {old} -> {new}')


def run(row, files, exe):
    if stop.is_set():
        return
    source, key = row.get('source', 'QM9'), row['id']
    model = 'direct' if 'source' in row else 'unknown'
    path = files[source, key]
    cert = path.with_suffix(f'.{model}.json')
    actual = digest(path)
    want = row.get('stored_source_sha256') or row.get('file_sha256')
    if want and actual != want:
        raise ValueError(f'{path}: source hash')
    cmd = [exe, path, '--digits', row.get('d', '4'), '--ppm', '100', '--model', model, '--out', cert]
    if source == 'G16':
        cmd.extend(['--orientation', 'input'])
    p = subprocess.run(cmd, capture_output=True)
    if p.returncode not in EXIT.values():
        raise RuntimeError(f'{path}: {p.stderr.decode()}')
    result = json.loads(p.stdout)
    cmd[cmd.index('--out')] = '--verify'
    replay = subprocess.run(cmd, capture_output=True)
    assert replay.returncode == p.returncode, (path, replay.stderr)
    assert json.loads(replay.stdout) == dict(result, scope='source_and_mathematics'), path
    doc = json.loads(cert.read_bytes())
    proof = doc['payload']
    data = proof['input']
    canonical = json.dumps({k: data[k] for k in KEYS}, sort_keys=True, separators=(',', ':'))
    grid = hashlib.sha256(canonical.encode()).hexdigest()
    assert data['sha256'] == actual and grid == row.get('input_grid_sha256', grid), path
    assert proof['tolerance'] == [1, 10000] and proof['model'] == model
    assert proof['ticks_per_unit'] == 10**12 and not proof['infeasible']
    assert result['status'] == proof['status'] and p.returncode == EXIT[proof['status']]
    out = dict(source=source, id=key, file_sha256=actual, input_grid_sha256=grid,
               payload_sha256=doc['sha256'])
    for m in (['direct'] if model == 'direct' else MODELS):
        status = result['status'] if m == model else result['branches'][m]
        axes = proof['axes'] if m == model else proof['branches'][m]['axes']
        old = row['decision'] if model == 'direct' else row[m]
        check(old, status, source, key, m)
        out[m] = status
        for field in ['trial_floor_ticks', 'upper_ticks']:
            column = field if model == 'direct' else f'{m}_{field}'
            tick = max(a[field] for a in axes.values())
            out[column] = tick
            out[column + '_delta'] = tick - int(row[column])
    if model == 'direct':
        for axis, a in proof['axes'].items():
            check(row[f'status_{axis}'], a['status'], source, key, axis)
            out[f'status_{axis}'] = a['status']
            for name, field in [('trial', 'trial_floor_ticks'), ('prop', 'upper_ticks')]:
                ppm = row[f'{name}_{axis}_ppm']
                field_name = f'{name}_{axis}_ticks'
                out[field_name] = a[field]
                out[field_name + '_delta'] = a[field] - int(Fraction(ppm) * 10**6)
    return out


def compare(label, table, files, exe, folder, workers):
    with ThreadPoolExecutor(workers) as pool:
        results = list(pool.map(lambda row: run(row, files, exe), table))
    output = folder / f'{label}.csv'
    with output.open('w', encoding='utf8', newline='') as f:
        writer = csv.DictWriter(f, results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    counts = {k: Counter(row[k] for row in results) for k in results[0]
              if k in MODELS or k.startswith('status_')}
    deltas = {}
    for k in results[0]:
        if k.endswith('_delta'):
            differences = [abs(row[k]) for row in results if row[k]]
            deltas[k] = dict(changed=len(differences), max_abs=max(differences, default=0))
    print(now(), label, counts, deltas, flush=True)
    if any(x['changed'] for x in deltas.values()):
        raise ValueError(f'{label}: endpoint differences from the reference tables')
    return dict(rows=len(results), reverified=len(results), by_source=Counter(r['source'] for r in results),
                counts=counts, changed_status=0, ticks_delta=deltas, sha256=digest(output))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--exe', type=Path, default=default_exe())
    parser.add_argument('--work', type=Path, default=WORK / 'validation-archives')
    parser.add_argument('--data', type=Path, default=DATA)
    parser.add_argument('--nci', type=Path, default=ROOT / 'derived/nci.json')
    parser.add_argument('--output', type=Path, default=OUTPUT)
    parser.add_argument('--workers', type=int, choices=range(1, 7), default=6)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep all validation checks enabled.")
    exe = args.exe.resolve()
    args.work.mkdir(parents=True, exist_ok=True)
    args.output.mkdir(parents=True, exist_ok=True)
    meta = dict(start=now(), executable_sha256=digest(exe), script_sha256=digest(Path(__file__)),
                version=subprocess.check_output([exe, '--version']).decode().strip(),
                python=sys.version, workers=args.workers, seed=None, ppm=100, ticks_per_ppm=10**6,
                input_sha256={}, csv_sha256={})
    meta['input_sha256']['nci.json'] = digest(args.nci)
    for name in ['raw_outputs.tar.xz', 'gdb9.tar.gz']:
        meta['input_sha256'][name] = digest(args.data / name)
    meta['csv_sha256'] = {name: digest(ROOT / name) for name in TABLES}
    direct, storage = [read_table(ROOT / k) for k in TABLES]
    assert len(direct) == 2645 and len(storage) == 2048
    assert Counter(r['source'] for r in direct) == {'NCI4': 512, 'G16': 58, 'G4': 58, 'QM9': 2017}
    assert len({(r['source'], r['id']) for r in direct}) == 2645
    assert len({r['id'] for r in storage}) == 2048
    with tempfile.TemporaryDirectory(dir=args.work) as folder:
        files = sources(Path(folder), args.data, direct, storage, args.nci)
        print(now(), 'Inputs ready', len(files), flush=True)
        for name, table in [('direct', direct), ('storage', storage)]:
            meta[name] = compare(name, table, files, exe, args.output, args.workers)
    assert digest(exe) == meta['executable_sha256']
    meta['end'] = now()
    print('Reverified', sum(meta[key]['reverified'] for key in ('direct', 'storage')),
          'certificates. No changes in status or endpoints.')
    (args.output / 'archives.json').write_text(json.dumps(meta, indent=2, ensure_ascii=False) + '\n', 'utf8')


if __name__ == '__main__':
    main()
