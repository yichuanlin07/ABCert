"""Run a new benchmark in a temporary build directory, collecting aggregate CPU load."""
import argparse
import csv
import hashlib
import json
import os
import platform
import random
import shutil
import subprocess
import tempfile
import time
from sources import inputs, sources
from datetime import datetime
from pathlib import Path

import psutil

here = Path(__file__).resolve().parent
spec = json.loads((here / 'inputs/source.json').read_bytes())
cpu_count = psutil.cpu_count()


def now():
    return datetime.now().astimezone().isoformat(timespec='milliseconds')


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def prepare(temp):
    rng = random.Random(spec['seed'])
    for name, sha in spec['input_sha256'].items():
        count = int(name.split('.')[0])
        rows = [str(count), 'Synthetic coordinates for timing only']
        for _ in range(count):
            xyz = [rng.randint(-50000, 50000) / 10000 for _ in range(3)]
            rows.append('C ' + ' '.join(f'{v:.4f}' for v in xyz))
        path = temp / name
        path.write_bytes(('\n'.join(rows) + '\n').encode('ascii'))
        assert digest(path) == sha == digest(here / 'inputs' / name)


def sample(job=None):
    stamp, tick = now(), time.monotonic()
    if job is None:
        time.sleep(1)
    else:
        try:
            job.wait(timeout=1)
        except subprocess.TimeoutExpired:
            pass
    return dict(time=stamp, phase='baseline' if job is None else 'benchmark',
                elapsed_s=time.monotonic() - tick, machine_percent=psutil.cpu_percent())


def mean(items):
    return sum(x['elapsed_s'] * x['machine_percent'] for x in items) / sum(x['elapsed_s'] for x in items)


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--sources', choices=['current', 'archived'], default='current')
parser.add_argument('--output', type=Path, default=here.parent / 'results/benchmark')
args = parser.parse_args()
if not __debug__:
    parser.error('Run without -O to keep the benchmark checks enabled.')
output = args.output.resolve()
if output == here:
    parser.error('Choose a separate output directory to preserve the archived timings.')
output.mkdir(exist_ok=True, parents=True)
modules = sources(args.sources)
hashes = inputs(modules)
build = ['ghc', '-O2', '-Wall', '-Werror', '-isrc', 'Measure.hs']
cpu = platform.processor()
if os.name == 'nt':
    import winreg
    with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as key:
        cpu = winreg.QueryValueEx(key, 'ProcessorNameString')[0].strip()
compiler = subprocess.check_output(['ghc', '--version'], text=True).strip()
hardware = dict(cpu=cpu, logical_cpus=cpu_count, physical_cores=psutil.cpu_count(logical=False),
                system=platform.platform(), ghc=compiler)
with tempfile.TemporaryDirectory() as path:
    temp = Path(path)
    program = temp / ('measure.exe' if os.name == 'nt' else 'measure')
    command = [*build, '-outputdir', str(temp), '-o', str(program)]
    (temp / 'src').mkdir()
    for name, source in modules.items():
        (temp / 'src' / name).write_bytes(source)
    shutil.copyfile(here / 'Measure.hs', temp / 'Measure.hs')
    subprocess.run(command, cwd=temp, check=True)
    executable_hash = digest(program)
    prepare(temp)
    started = now()
    psutil.cpu_percent()
    idle = [sample() for _ in range(5)]
    psutil.cpu_percent()
    benchmark_start = now()
    readings = []
    with (output / 'benchmark.txt').open('wb') as f:
        f.write((' '.join(build) + ' -outputdir <temp> -o <temp>/measure\n' + compiler + '\n').encode())
        f.flush()
        job = subprocess.Popen([program], cwd=temp, stdout=f, stderr=f)
        while job.poll() is None:
            readings.append(sample(job))
    benchmark_stop = now()
    assert job.returncode == 0 and readings
    shutil.copyfile(temp / 'performance.csv', output / 'performance.csv')

with (output / 'cpu.csv').open('w', encoding='utf8', newline='') as file:
    writer = csv.DictWriter(file, fieldnames=idle[0].keys())
    writer.writeheader()
    writer.writerows(idle + readings)
assert hashes == inputs(sources(args.sources))
record = dict(started=started, benchmark_start=benchmark_start, benchmark_stop=benchmark_stop,
              version='0.1.0rc1', seed=spec['seed'], hardware=hardware, monitor_psutil=psutil.__version__,
              monitor_python=platform.python_version(), baseline_mean_pct=mean(idle),
              benchmark_mean_pct=mean(readings), benchmark_peak_pct=max(x['machine_percent'] for x in readings),
              source_set=args.sources,
              executable_sha256=executable_hash,
              input_sha256=hashes,
              output_sha256={x: digest(output / x) for x in ('cpu.csv', 'performance.csv', 'benchmark.txt')})
(output / 'load.json').write_text(json.dumps(record, indent=2) + '\n', 'utf8')
print(benchmark_start, benchmark_stop, mean(idle), mean(readings))
