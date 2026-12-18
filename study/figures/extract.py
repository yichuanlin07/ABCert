import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp
import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
from datetime import datetime
from fractions import Fraction
from pathlib import Path

import numpy as np

base = Path(__file__).resolve().parent
original = _sp.STUDY_ROOT
parser = argparse.ArgumentParser(description="Recompute the six numerical tables used for the figures.")
parser.add_argument("--output", type=Path, default=original / "results/figures/data")
target = parser.parse_args().output
target.mkdir(exist_ok=True, parents=True)
inputs = {}
outputs = {}
manifest = {n: h for h, n in (line.split("  ", 1) for line in
                              (original / "MANIFEST.sha256").read_text("utf8").splitlines())}
manifest["isotopes/ratios.csv"] = json.loads((original / "isotopes/plot.json").read_bytes())["input_sha256"]["ratios.csv"]


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def recorded(name):
    path = original / name
    if not path.is_file():
        raise FileNotFoundError(f"{name} missing. Run python -B screen/restore.py from study/ first.")
    inputs[name] = digest(path)
    assert inputs[name] == manifest[name], name
    return path


def read(name):
    with recorded(name).open('r', encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def export(name, fields, rows):
    data = io.StringIO()
    writer = csv.DictWriter(data, fieldnames=fields, lineterminator='\n', extrasaction='ignore')
    writer.writeheader()
    writer.writerows(rows)
    path = target / (name + '.csv.gz')
    path.write_bytes(gzip.compress(data.getvalue().encode('utf8'), mtime=0))
    outputs[path.name] = digest(path)


export('scan', ['source','d','ppm','n','mixed_cert_n','mixed_cert_fraction'],
       read('precision_scan/scan.csv'))
export('direct', ['source','id','trial_ppm','prop_ppm','actual_ppm'],
       read('precision_scan/direct.csv'))
changes = [r for r in read('screen/pairs.csv') if r['outcome'] in ('gained','lost')]
assert len(changes) == 14
export('pairs', ['i','j','outcome','xyz_lo_ppm','sdf_lo_ppm'], changes)
export('totals', ['ppm','pairs','gained','lost','unresolved','flips','open_flips','certified_match'],
       read('screen/counts.csv'))
stats = json.loads(recorded('isotopes/plot.json').read_bytes())
assert stats['software'] == '0.1.0rc1'
groups = {'ordered': [], 'matched': []}
for row in read('isotopes/ratios.csv'):
    for name, prefix in [('ordered',''), ('matched','matched_')]:
        if prefix and row['stable'] != 'True':
            continue
        trial = int(Fraction(row[name + '_lower']) * 10**12) / 1e6
        values = dict(observed=row[prefix + 'actual_ppm'], lower=trial, upper=row[prefix + 'upper_ppm'])
        assert 0 < max(float(values['observed']), trial) <= float(values['upper'])
        groups[name].append(values)
for name, values in groups.items():
    for key in ('observed', 'lower', 'upper'):
        series = np.sort([float(r[key]) for r in values])
        for q, expected in stats['percentiles_ppm'][name][key].items():
            assert np.percentile(series, int(q)) == expected
    export(name, ['observed', 'lower', 'upper'], values)
report = dict(executed=datetime.now().astimezone().isoformat(), version='0.1.0rc1', seed=None,
              source='study', script_sha256=digest(Path(__file__)), input_sha256=inputs,
              output_sha256=outputs, ratios={name:len(values) for name,values in groups.items()},
              percentiles_verified=stats['percentiles_ppm'])
(target / 'inputs.json').write_text(json.dumps(report, indent=2, ensure_ascii=False) + '\n', 'utf8')
print("Verified figure inputs", report["ratios"], "tables", len(outputs))
