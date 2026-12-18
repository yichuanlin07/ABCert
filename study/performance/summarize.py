"""Verify the archived measurements or summarize the output of observe.py."""
import argparse
from sources import inputs, sources
import csv
import hashlib
import json
from datetime import datetime
from decimal import Decimal
from pathlib import Path
from statistics import median

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--run', type=Path, default=here, help='Directory containing load.json, cpu.csv and performance.csv')
parser.add_argument('--output', type=Path, default=here.parent / 'results/performance')
args = parser.parse_args()
if not __debug__:
    parser.error('Run without -O to keep all validation checks enabled.')
run, output = args.run.resolve(), args.output.resolve()
if output == here:
    parser.error('Choose a separate directory to preserve the archived timing tables.')
output.mkdir(parents=True, exist_ok=True)
raw = json.loads((run / 'load.json').read_bytes())
spec = json.loads((here / 'inputs/source.json').read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(name):
    directory = here if name == 'previous.csv' else run
    with (directory / name).open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def save(name, rows):
    with (output / name).open('w', encoding='utf8', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


variant = raw.get('source_set', 'archived')
actual = inputs(sources(variant))
if 'source_set' in raw:
    assert actual == raw['input_sha256']
else:
    # The public monitor and redacted metadata were prepared after the measurement.
    # Every original library module, the timing driver and all seven XYZ files must match.
    archived = raw['input_sha256']
    replaced = {'performance/observe.py', 'performance/inputs/source.json'}
    retained = {k: v for k, v in archived.items() if k not in replaced}
    assert len(retained) == 16 and retained.keys() == actual.keys() - replaced - {'performance/sources.py'}
    for name, expected in retained.items():
        assert actual[name] == expected, name
    assert actual['performance/inputs/source.json'] == raw['public_source_spec_sha256']
for name, expected in raw['output_sha256'].items():
    assert digest(run / name) == expected, name
for name, expected in spec['input_sha256'].items():
    assert digest(here / 'inputs' / name) == expected, name
for phase in ('baseline', 'benchmark'):
    samples = [r for r in records('cpu.csv') if r['phase'] == phase]
    total = sum(float(s['elapsed_s']) for s in samples)
    mean = sum(float(s['elapsed_s']) * float(s['machine_percent']) for s in samples) / total
    assert mean == raw[phase + '_mean_pct']
assert (spec['seed'], spec['warmups'], spec['repeats']) == (20261217, 2, 11)
timings = records('performance.csv')
assert len(timings) == 308
assert digest(here / 'previous.csv') == '724790697fd0425b341972fbfe254fc3165ce8daa3c150380440b5099361b16e'
previous = {(int(r['atoms']),r['model']): r for r in records('previous.csv')}
comparison = []
summary = []
table = [r'\datahead{Median times for ABCert in Haskell (ms). Each cell gives generation and verification times, respectively.}{lrrrr}',
         r'Atoms & Direct & Binary32 & Truncation & Union\\', r'\midrule']
for atoms in (3, 6, 10, 20, 50, 100, 200):
    row = [str(atoms)]
    for model in ('direct', 'binary32', 'truncate', 'unknown'):
        group = [r for r in timings if int(r['atoms']) == atoms and r['model'] == model]
        assert [int(r['repeat']) for r in group] == list(range(1, 12))
        assert len({r['bytes'] for r in group}) == 1 and int(group[0]['bytes']) > 0
        medians = {}
        for metric in ('generation_ms', 'verification_ms'):
            values = [Decimal(r[metric]) for r in group]
            assert min(values) > 0
            current = medians[metric] = median(values)
            prior = Decimal(previous[atoms,model][metric])
            change = 100 * (current / prior - 1)
            comparison.append(dict(atoms=atoms, model=model, metric=metric, previous_ms=prior,
                                   current_ms=current, change_pct=f'{change:.4f}', above_20_pct=abs(change)>20))
        summary.append(dict(atoms=atoms, model=model, **{k:float(v) for k,v in medians.items()}))
        row.append(' / '.join(f'{v:.2f}' for v in medians.values()))
    table.append(' & '.join(row) + r'\\')
table.append(r'\dataend')


def pair(atoms, model):
    row = next(r for r in summary if r['atoms'] == atoms and r['model'] == model)
    return tuple(f"{row[key]:.2f}" for key in ('generation_ms', 'verification_ms'))


g3, v3 = pair(3, 'direct')
g200, v200 = pair(200, 'direct')
gu, vu = pair(200, 'unknown')
hardware = raw['hardware']
machine = hardware['cpu'].split(' 8-Core')[0]
system = ' '.join(hardware['system'].split('-')[:2])
timing = [
    f"On an {machine} running {system}, the median time to generate a direct certificate was {g3}~ms for three atoms.",
    f"The median was {g200}~ms for 200 atoms.",
    f"Verification took {v3} and {v200}~ms, respectively.",
    f"For 200 atoms, generation and verification under the union of all three models took {gu} and {vu}~ms, respectively.",
    "These times include file access, parsing and formatting the result. They exclude process startup and terminal output (Section S11, Table~S8)."
]
for name, lines in [('timingtable.tex', table), ('timing.tex', timing)]:
    (output / name).write_bytes(('\n'.join(lines) + '\n').encode('utf8'))
save('medians.csv', summary)
save('comparison.csv', comparison)
report = dict(checked=datetime.now().astimezone().isoformat(), executed=raw['benchmark_stop'],
              version=raw['version'], seed=spec['seed'], warmups=spec['warmups'], repeats=spec['repeats'],
              hardware=raw['hardware'], measured_pairs=len(timings), warmup_pairs=len(summary)*spec['warmups'],
              source_set=variant,
              input_sha256={k:digest((here if k in ('summarize.py','sources.py','previous.csv') else run) / k)
                            for k in ('summarize.py','sources.py','load.json','performance.csv','cpu.csv','previous.csv')},
              output_sha256={k:digest(output / k) for k in ('medians.csv','timingtable.tex','timing.tex','comparison.csv')},
              changes_above_20_pct=sum(row['above_20_pct'] for row in comparison),
              summary=summary)
(output / 'performance.json').write_text(json.dumps(report, indent=2) + '\n', 'utf8')
if run == here:
    assert records('medians.csv') == list(csv.DictReader((output / 'medians.csv').read_text().splitlines()))
    assert (here / 'timingtable.tex').read_text() == (output / 'timingtable.tex').read_text()
print('\n'.join(table))
