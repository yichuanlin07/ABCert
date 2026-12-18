"""Download and SHA-256 verify third-party datasets referenced by the ABCert study.

Sources:
- QM9 XYZ coordinates (Ramakrishnan et al., 2014): Figshare 10.6084/m9.figshare.978904_D12 (CC0 1.0)
- QM9 uncharacterized list (Ramakrishnan et al., 2014): Figshare 10.6084/m9.figshare.978904_D10 (CC0 1.0)
- DeepChem QM9 SDF archive (Wu et al., 2018): gdb9.tar.gz (DeepChem)
- Lee rotational-constant archive (Lee & McCarthy, 2020): Zenodo 10.5281/zenodo.3827465 (CC BY 4.0)
- RDKit NCI structure list (RDKit 2026.09.3): GitHub Release_2026_09_3/Data/NCI/first_5K.smi (BSD-3-Clause)
"""
from __future__ import annotations

import argparse
import hashlib
import sys
import tempfile
import urllib.request
from pathlib import Path

from study_paths import DATA_DIR

DATASETS: list[dict[str, str]] = [
    {
        "name": "dsgdb9nsd.xyz.tar.bz2",
        "source": "QM9 XYZ coordinates (DOI: 10.6084/m9.figshare.978904_D12, CC0 1.0)",
        "url": "https://ndownloader.figshare.com/files/3195389",
        "sha256": "3a63848ac80691bdb8d41834b575afad345b9300d7a2db0c38adb7f6eaa8360c",
    },
    {
        "name": "uncharacterized.txt",
        "source": "QM9 uncharacterized list (DOI: 10.6084/m9.figshare.978904_D10, CC0 1.0)",
        "url": "https://ndownloader.figshare.com/files/3195404",
        "sha256": "3aa5115d540b356de94791d4a74c3bf1ed91c469ecf52a4f5d7cc0506fe02e24",
    },
    {
        "name": "gdb9.tar.gz",
        "source": "DeepChem QM9 V2000 SDF archive (gdb9.sdf)",
        "url": "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/gdb9.tar.gz",
        "sha256": "45255048ac6d83ea4b923ecdf7d6fb6dc62bfec5e80fbc5bcfd93a62157a31db",
    },
    {
        "name": "raw_outputs.tar.xz",
        "source": "Lee rotational-constant raw outputs (DOI: 10.5281/zenodo.3827465, CC BY 4.0)",
        "url": "https://zenodo.org/api/records/3827465/files/raw_outputs.tar.xz/content",
        "sha256": "46793b22a0914b11affbb48540d9f9163f1d9b663ee3620727df73c575673eba",
    },
    {
        "name": "lee_bayesian_dataset.csv",
        "source": "Lee rotational-constant table (DOI: 10.5281/zenodo.3827465, CC BY 4.0)",
        "url": "https://zenodo.org/api/records/3827465/files/lee_bayesian_dataset.csv/content",
        "sha256": "0956a0c4560527d3b6c5374bd83da5fbf0cd970e916f6a7c56d5d7252cd39940",
    },
    {
        "name": "first_5K.smi",
        "source": "RDKit 2026.09.3 NCI structure list (DOI: 10.5281/zenodo.24569577, BSD-3-Clause)",
        "url": "https://raw.githubusercontent.com/rdkit/rdkit/Release_2026_09_3/Data/NCI/first_5K.smi",
        "sha256": "91e71c015f14939837f2943dcc904f7c87e5a3a0124d82b05c28ad2f23004def",
    },
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path, expected: str) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "ABCert-Study-Fetch/1.0"})
    with tempfile.TemporaryDirectory(dir=dest.parent) as cache:
        tmp = Path(cache) / dest.name
        with urllib.request.urlopen(req, timeout=180) as resp, tmp.open("wb") as out:
            while chunk := resp.read(1 << 20):
                out.write(chunk)
        if sha256_file(tmp) != expected:
            raise ValueError(f"Download did not match its recorded SHA-256: {dest.name}")
        tmp.replace(dest)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Fetch and SHA-256 verify third-party datasets.")
    parser.add_argument("--out", type=Path, default=DATA_DIR, help="Destination directory (default: config.toml data_dir).")
    parser.add_argument("--force", action="store_true", help="Re-download files even if already present.")
    args = parser.parse_args(argv)

    out_dir = args.out.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    failures = 0

    for item in DATASETS:
        dest = out_dir / item["name"]
        if args.force or not dest.is_file():
            print(f"Downloading {item['name']} ({item['source']})...", flush=True)
            download(item["url"], dest, item["sha256"])
        actual = sha256_file(dest)
        expected = item["sha256"]
        size = dest.stat().st_size
        if actual != expected:
            print(f"MISMATCH {item['name']}: expected {expected}, got {actual}", file=sys.stderr, flush=True)
            failures += 1
        else:
            print(f"OK       {item['name']}: {size:,} bytes  sha256={actual}", flush=True)

    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
