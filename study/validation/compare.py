"""Compare a new archive replay and bidirectional check with the distributed results."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare(replay):
    if replay.resolve() == HERE:
        raise ValueError('Select an independent replay directory.')
    summary = json.loads((replay / 'archives.json').read_bytes())
    for label, expected in [('direct', 2645), ('storage', 2048)]:
        path = replay / f'{label}.csv'
        if hashlib.sha256(path.read_bytes()).hexdigest() != summary[label]['sha256']:
            raise ValueError(f'Digest mismatch for {label}')
        differences = 0
        count = 0
        with (HERE / path.name).open(newline='', encoding='utf-8') as ref, path.open(newline='', encoding='utf-8') as new:
            for old, row in zip(csv.DictReader(ref), csv.DictReader(new), strict=True):
                differences += old.pop('payload_sha256') != row.pop('payload_sha256')
                if old != row or any(int(x) for k, x in row.items() if k.endswith('_delta')):
                    raise ValueError(f"{label} {row['source']} {row['id']}: input, status or bound changed")
                count += 1
        if count != expected or summary[label]['reverified'] != count:
            raise ValueError(f'Incomplete replay for {label}')
        print(f'{label}: {count} rows, 0 input/status/endpoint differences, {differences} payload digest differences')

    cross = json.loads((replay / 'cross.json').read_bytes())
    reference = json.loads((HERE / 'cross.json').read_bytes())
    if cross['executable_sha256'] != summary['executable_sha256']:
        raise ValueError('Cross-check and archive replay used different executables.')
    if cross['input_sha256'] != reference['input_sha256'] or cross['summary'] != reference['summary']:
        raise ValueError('Cross-check inputs or counts changed.')
    for old, new in zip(reference['cases'], cross['cases'], strict=True):
        for key in ('python_to_haskell', 'haskell_to_python'):
            if key in new:
                old[key].pop('payload_sha256')
                new[key].pop('payload_sha256')
        if old != new:
            raise ValueError(f"Cross-check results changed for {new['file']} {new['model']}")
    print(cross['summary'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE.parent / 'results/validation',
                        help='Directory containing the output of archives.py and cross.py')
    compare(parser.parse_args().output)
