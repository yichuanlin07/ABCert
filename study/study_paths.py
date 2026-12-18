"""Central path loader reading study/config.toml (with ABCERT_DATA_DIR override)."""
from __future__ import annotations

import os
import tempfile
import tomllib
from pathlib import Path

STUDY_ROOT = Path(__file__).resolve().parent
CONFIG_PATH = STUDY_ROOT / "config.toml"
REFERENCE_VERIFIER_DIR = STUDY_ROOT / "reference_verifier"
REFERENCE_VERIFIER_SRC = REFERENCE_VERIFIER_DIR / "src"


def _load() -> dict[str, str]:
    if CONFIG_PATH.is_file():
        with CONFIG_PATH.open("rb") as fh:
            return dict(tomllib.load(fh).get("paths", {}))
    return {}


def _resolve(raw: str, default: Path) -> Path:
    if not raw:
        return default
    p = Path(raw)
    return p.resolve() if p.is_absolute() else (STUDY_ROOT / p).resolve()


_CFG = _load()
DATA_DIR = _resolve(os.environ.get("ABCERT_DATA_DIR", _CFG.get("data_dir", "data")), STUDY_ROOT / "data")
WORK_DIR = _resolve(os.environ.get("ABCERT_WORK_DIR", _CFG.get("work_dir", "")), Path(tempfile.gettempdir()) / "abcert-study-work")
ABCERT_EXE = _CFG.get("abcert_exe", "")


def data_file(key: str, default_name: str) -> Path:
    if "ABCERT_DATA_DIR" in os.environ:
        return DATA_DIR / default_name
    raw = _CFG.get(key, "")
    return _resolve(raw, DATA_DIR / default_name)
