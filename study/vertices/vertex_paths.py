"""Locate the published study files and keep regenerated results separate."""

from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
sys.path.insert(0, str(STUDY))
from study_paths import REFERENCE_VERIFIER_SRC, WORK_DIR


def output_directory(requested: Path | None) -> Path:
    if not __debug__:
        raise RuntimeError("Assertions must be enabled for vertex verification.")
    out = (requested if requested is not None else WORK_DIR / "vertices").resolve()
    if out == HERE:
        raise ValueError("Choose an output directory separate from the published results.")
    out.mkdir(parents=True, exist_ok=True)
    return out
