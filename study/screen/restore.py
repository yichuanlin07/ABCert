"""Reassemble the full input tables and bounds archive. Run from study/."""
from hashlib import sha256
import gzip
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def full_table(path):
    with gzip.open(path.with_name(path.stem + "-1.csv.gz"), "rb") as first, \
         gzip.open(path.with_name(path.stem + "-2.csv.gz"), "rb") as second:
        header = first.readline()
        if second.readline() != header:
            raise ValueError(f"Different column headers in {path.name} parts")
        yield header
        yield first.read()
        yield second.read()


def archive(path):
    for suffix in (".001", ".002"):
        yield path.with_name(path.name + suffix).read_bytes()


def restore(name, parts, expected):
    path = ROOT / name
    if path.exists():
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise FileExistsError(f"Refusing to overwrite a different file at {path}")
        print(f"Verified {name}")
        return
    data = b"".join(parts(path))
    if sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch for {name}")
    with path.open("xb") as stream:
        stream.write(data)
    print(f"Restored {name} ({len(data):,} bytes)")


if __name__ == "__main__":
    restore("screen/moments.csv", full_table,
            "e86f8089850a6347ef2a5bebf151833cfb79de406e9c0a948f31fc0774953013")
    restore("isotopes/ratios.csv", full_table,
            "265dc3513a869160dd6bdf8f76e8fe7b1dce60b7212564acbd899f1e4fc86213")
    restore("screen/bounds.jsonl.gz", archive,
            "559649448d75b1b601c29ce9957dbe880a13c6e242271925c56360d02362448f")
