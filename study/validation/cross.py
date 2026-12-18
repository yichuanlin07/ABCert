import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import study_paths as paths


def default_exe():
    if paths.ABCERT_EXE:
        return paths.STUDY_ROOT / paths.ABCERT_EXE
    return paths.STUDY_ROOT.parent / 'bin' / ('abcert.exe' if sys.platform == 'win32' else 'abcert')


OUTPUT = paths.STUDY_ROOT / 'results' / 'validation'
REPOSITORY = paths.STUDY_ROOT.parent
REFERENCE = paths.REFERENCE_VERIFIER_DIR
WORK = paths.WORK_DIR
MODELS = ['direct', 'truncate', 'binary32', 'unknown']
FILES = {
    'examples/water.xyz': (4, 2, '2.014101778'),
    'examples/water_6.xyz': (6, 1, '17.999161'),
    'inputs/14208.sdf': (4, 6, '15.0001089'),
    'inputs/17954.xyz': (4, 1, '13.00335484'),
    'inputs/42139.xyz': (4, 10, '2.014101778'),
}
SYNTHETIC = {
    'linear.xyz': (6, '3\nSynthetic\nO -1.2 0 0\nC 0 0 0\nO 1.2 0 0\n'),
    'bent.xyz': (6, '3\nSynthetic\nO -1.2 0 0\nC 0 0.000001 0\nO 1.2 0 0\n'),
    'gap.xyz': (0, '2\nSynthetic\nH 0 0 0\nH 1 0 0\n'),
    'infeasible.xyz': (10, '3\nSynthetic\nC 1.0000000001 0 0\nC 0 1 0\nC 0 0 1\n'),
}
EXIT = {'certain': 0, 'counterexample': 1, 'undetermined': 3}
ENV = dict(os.environ, PYTHONPATH=str(REFERENCE / 'src'), OPENBLAS_NUM_THREADS='1')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def now():
    return datetime.now().astimezone().isoformat(timespec='seconds')


def run(program, args, proof, action, ratio, reject):
    if program == 'python':
        module = 'reference_verifier.ratio' if ratio else 'reference_verifier'
        flags = ['-S'] if action == '--verify' else []
        cmd = [sys.executable, '-B', '-X', 'utf8', *flags, '-m', module]
    else:
        cmd = [program, 'ratio'] if ratio else [program]
    p = subprocess.run([*cmd, *args, action, proof], env=ENV, cwd=proof.parent, capture_output=True)
    if reject:
        assert p.returncode == 2 and b'no binary32 preimage' in p.stderr and not proof.exists(), p
        return None
    if p.returncode == 2:
        raise RuntimeError(f'{args} {action}: {p.stderr.decode()}')
    report = json.loads(p.stdout)
    assert p.returncode == (0 if ratio else EXIT[report['status']]), p
    if not ratio:
        assert report.pop('scope') == ('generation' if action == '--out' else 'source_and_mathematics')
        assert Path(report.pop('certificate')) == proof
    return report


def cross(folder, exe, path, digits, model, atom=None, mass=None):
    ratio = model == 'ratio'
    reject = path.name == 'infeasible.xyz' and model == 'binary32'
    args = [path, '--digits', str(digits)]
    args += ['--atom', str(atom), '--mass', mass] if ratio else ['--model', model, '--ppm', '100']
    result = dict(file=path.name, digits=digits, model=model)
    if ratio:
        result.update(atom=atom, mass_u=mass)
    reports = []
    for source, target, label in [('python', exe, 'python_to_haskell'), (exe, 'python', 'haskell_to_python')]:
        proof = folder / f'{path.stem}-{model}-{label}.json'
        issued = run(source, args, proof, '--out', ratio, reject)
        if reject:
            continue
        replay = run(target, args, proof, '--verify', ratio, False)
        assert issued == replay, (args, label, issued, replay)
        result[label] = dict(verified=True, payload_sha256=json.loads(proof.read_bytes())['sha256'])
        reports.append(issued)
    if reject:
        result.update(rejected_by=['python', 'haskell'], reason='no binary32 preimage')
    elif ratio:
        bounds = [{k: axis['upper_ppm'] for k, axis in report.items()} for report in reports]
        assert bounds[0] == bounds[1], (args, bounds)
        result.update(upper_ppm=bounds[0])
    else:
        old, new = reports
        assert old['status'] == new['status'], (args, old['status'], new['status'])
        assert old == new, (args, old, new)
        result.update(status=old['status'], assessed_constants=old['assessed_constants'],
                      reason=old['reason'], infeasible=old['infeasible'], axes=old['axes'])
        if path.name == 'infeasible.xyz' and model == 'unknown':
            assert old['infeasible'] == ['binary32'] and old['status'] == 'certain'
        if path.name in ('linear.xyz', 'bent.xyz'):
            assert old['assessed_constants'] == 'BC' and old['status'] == 'certain'
        if path.name == 'gap.xyz':
            assert old['reason'] == 'unproven_transverse_gap'
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--exe', type=Path, default=default_exe())
    parser.add_argument('--output', type=Path, default=OUTPUT)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to keep all validation checks enabled.")
    exe = args.exe.resolve()
    reference = paths.REFERENCE_VERIFIER_SRC / 'reference_verifier'
    assert reference.is_dir()
    info = dict(start=now(), script_sha256=sha(Path(__file__)), executable_sha256=sha(exe),
                haskell_program=subprocess.check_output([exe, '--version']).decode().strip(),
                python=sys.version, reference='reference_verifier/src/reference_verifier',
                reference_sha256={p.name: sha(p) for p in sorted(reference.iterdir()) if p.is_file()},
                input_sha256={}, seed=None, tolerance_ppm=100, cases=[])
    WORK.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=WORK) as temp:
        folder = Path(temp)
        code = 'import reference_verifier as s,numpy,json;print(json.dumps([s.__file__,s.__version__,numpy.__version__]))'
        environment = subprocess.check_output([sys.executable, '-B', '-X', 'utf8', '-c', code], cwd=folder, env=ENV)
        module, info['reference_version'], info['numpy'] = json.loads(environment)
        assert Path(module).resolve().parent == reference
        for name, (digits, *isotope) in (FILES | SYNTHETIC).items():
            if name in FILES:
                path = (HERE / name) if name.startswith('inputs/') else (REPOSITORY / name)
                if name.startswith('examples/'):
                    assert sha(path) == sha(REFERENCE / name), name
            else:
                path = folder / name
                path.write_bytes(SYNTHETIC[name][1].encode('ascii'))
            info['input_sha256'][name] = sha(path)
            for model in MODELS:
                info['cases'].append(cross(folder, exe, path, digits, model))
            if name in FILES:
                info['cases'].append(cross(folder, exe, path, digits, 'ratio', *isotope))
    assert sha(exe) == info['executable_sha256']
    info['end'] = now()
    info['summary'] = {key: sum(key in row for row in info['cases'])
                       for key in ('python_to_haskell', 'haskell_to_python', 'rejected_by')}
    assert info['summary'] == dict(python_to_haskell=40, haskell_to_python=40, rejected_by=1)
    args.output.mkdir(parents=True, exist_ok=True)
    print(info['summary'])
    (args.output / 'cross.json').write_text(json.dumps(info, ensure_ascii=False, indent=2) + '\n', 'utf8')


if __name__ == '__main__':
    main()
