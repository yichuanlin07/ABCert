"""Select the exact library sources for the archived benchmark or a fresh measurement."""
import hashlib
import json
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / 'benchmark-sources.zip'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sources(variant):
    if variant == 'current':
        return {p.name: p.read_bytes() for p in sorted((HERE.parents[1] / 'src').glob('*.hs'))}
    if variant != 'archived':
        raise ValueError(f'Unknown benchmark source set: {variant}')
    original = json.loads((HERE / 'load.json').read_bytes())
    if digest(ARCHIVE.read_bytes()) != original['benchmark_sources']['sha256']:
        raise ValueError('Benchmark source archive digest mismatch')
    modules = {}
    with zipfile.ZipFile(ARCHIVE) as archive:
        for key, expected in original['input_sha256'].items():
            if key.startswith('software/src/'):
                name = Path(key).name
                content = archive.read('src/' + name)
                if digest(content) != expected:
                    raise ValueError(f'Unexpected historical source: {name}')
                modules[name] = content
    if len(modules) != 8:
        raise ValueError('Incomplete historical source set')
    return modules


def inputs(modules):
    hashes = {'software/src/' + name: digest(content) for name, content in modules.items()}
    for p in [HERE / 'Measure.hs', HERE / 'observe.py', HERE / 'sources.py',
              HERE / 'inputs/source.json', *sorted((HERE / 'inputs').glob('*.xyz'))]:
        hashes[p.relative_to(HERE.parent).as_posix()] = digest(p.read_bytes())
    return hashes
