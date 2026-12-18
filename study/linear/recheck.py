"""Recompute the finite constants in the ten transverse-only Lee records."""
import sys as _sys
from pathlib import Path as _Path
if str(_Path(__file__).resolve().parents[1]) not in _sys.path:
    _sys.path.insert(0, str(_Path(__file__).resolve().parents[1]))
import study_paths as _sp

import csv
import hashlib
import json
import os
import platform
import re
import statistics
import sys
import tarfile
import tempfile
from collections import Counter
from datetime import datetime
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
RAW = _sp.STUDY_ROOT / "derived"
PREVIOUS = _sp.STUDY_ROOT
SOURCE = _sp.REFERENCE_VERIFIER_SRC
LOGS = _sp.data_file("lee_raw_archive", "raw_outputs.tar.xz")
INDEX = RAW / "gaussian.json"
SELECTION = RAW / "G16_excluded.json"
PRIOR = PREVIOUS / "orientation/lee.csv"
TOLERANCE = Fraction(1, 10000)

sys.dont_write_bytecode = True
sys.path.insert(0, str(SOURCE))
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import cclib
import numpy as np
import reference_verifier as rc
from reference_verifier.formats import read
from reference_verifier.integer import inertia
from reference_verifier.proof import evaluate, ppm, propose, save, verify

if Path(rc.__file__).resolve().parent != SOURCE / "reference_verifier" or rc.__version__ != "0.1.0rc1":
    raise RuntimeError("Use release candidate 0.1.0rc1 from this revision.")


def sha(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def now() -> str:
    return datetime.now().astimezone().isoformat(timespec="seconds")


def decimal(value: Fraction, places: int) -> str:
    with localcontext() as context:
        context.prec = max(places + 15, 40)
        return f"{Decimal(value.numerator) / value.denominator:.{places}f}"


def archive_geometry(raw: bytes, reference: dict) -> list[list[Fraction]]:
    """Take the more precise fields from the selected log and compare them with the index."""
    lines = raw.decode("latin1")
    block = "".join(line.strip() for line in lines[lines.rindex("1\\1\\") :].splitlines())
    fragments = block.split("\\\\")[3].split("\\")
    if fragments[0] != "0,1" or reference["charge_multiplicity"] != fragments[0]:
        raise ValueError("Unexpected charge or multiplicity.")
    elements = []
    position = []
    for fragment in fragments[1:]:
        fields = fragment.split(",")
        elements.append(fields[0].split("(")[0])
        position.append(list(map(Fraction, fields[-3:])))
    expected = [list(map(Fraction, row)) for row in reference["origin"]]
    if elements != reference["atoms"] or expected != position:
        raise ValueError("Archive coordinate mismatch.")
    return position


def rewrite(path: Path, uid: str, atoms: list[str], original: list) -> None:
    """Generate a four-place test file directly from the archive coordinates."""
    rows = [str(len(atoms)), f"Lee {uid} d=4 from archive ties-to-even"]
    for symbol, xyz in zip(atoms, original, strict=True):
        fields = [decimal(Fraction(round(x * 10000), 10000), 4) for x in xyz]
        rows.append(" ".join([symbol, *fields]))
    path.write_bytes(("\n".join(rows) + "\n").encode("ascii"))


def formula(elements: list[str]) -> str:
    """Check each displayed formula against the atom counts. No bond perception."""
    names = {
        "CHN": "HCN", "C3HN": "HC3N", "C5HN": "HC5N", "C4H2": "C4H2", "COS": "OCS",
        "CO": "CO", "N2O": "N2O", "C2H2": "C2H2", "OSi": "SiO", "CSi": "SiC",
    }
    counts = Counter(elements)
    key = "".join(el + (str(number) if number > 1 else "") for el, number in sorted(counts.items()))
    result = names[key]
    if {s: int(n or 1) for s, n in re.findall(r"([A-Z][a-z]?)(\d*)", result)} != counts:
        raise ValueError("Formula does not match the coordinate list.")
    return result


def transverse(mass: list[int], xyz: list) -> tuple[Fraction, int]:
    """Determine the molecular direction from differences and check collinearity exactly."""
    axes = [j for j in range(3) if any(row[j] != xyz[0][j] for row in xyz)]
    if len(axes) != 1:
        raise ValueError("Expected one varying Cartesian component in this sample.")
    axis = axes[0]
    moment = sum(mass[i] * mass[j] * (xyz[i][axis] - xyz[j][axis]) ** 2
                 for i in range(len(xyz)) for j in range(i))
    if moment <= 0:
        raise ValueError("Nonpositive transverse moment.")
    return moment, axis


def measurement(path: Path, prior: dict, reference: dict, origin: list, logfile_sha: str) -> dict:
    """Evaluate the two axes, replay the proof and compare with the third revision."""
    uid, digits, source = prior["id"], int(prior["digits"]), prior["source"]
    orientation = "input" if digits == 6 else None
    data = read(path, digits, orientation=orientation)
    if (prior["log_sha256"] != logfile_sha or data["sha256"] != prior["file_sha256"]
            or data["elements"] != reference["atoms"]):
        raise ValueError(f"Input mismatch in record {uid}, {source}.")
    positions = [[Fraction(v, 2 * 10**digits) for v in row] for row in data["grid"]]
    if orientation and positions != [list(map(Fraction, row)) for row in reference["printed"]]:
        raise ValueError("Input orientation mismatch.")
    if any(abs(a - b) * 2 * 10**digits > 1 for r, q in zip(origin, positions, strict=True)
           for a, b in zip(r, q, strict=True)):
        raise ValueError("Archive reference is outside the direct rounding cell.")
    mass = data["mass"]
    file_moment, file_axis = transverse(mass, positions)
    ref_moment, ref_axis = transverse(mass, origin)
    matrix, _ = inertia(mass, data["grid"])
    scalar = file_moment * (2 * 10**digits) ** 2
    expected = [[scalar if i == j and i != file_axis else 0 for i in range(3)] for j in range(3)]
    if file_axis != ref_axis or matrix != expected:
        raise ValueError(f"Pairwise and centered moments disagree at {uid}.")
    signed_error = (ref_moment / file_moment - 1) * 10**6
    answer = evaluate(data, propose(mass, data["grid"]), "direct", TOLERANCE)
    certificate = path.with_suffix(".proof.json")
    save(answer, certificate)
    checked = verify(certificate, "direct", TOLERANCE, read(path, digits, orientation=orientation))
    if answer != checked or answer["assessed_constants"] != "BC":
        raise ValueError(f"Proof replay mismatch at {uid}.")
    result = dict(id=uid, formula=formula(data["elements"]), source=source, digits=digits,
                  ratio_lambda1_lambda3=0, molecular_axis="xyz"[file_axis],
                  status=answer["status"], log_sha256=logfile_sha,
                  file_sha256=data["sha256"], proof_sha256=sha(certificate), source_verified=True)
    for key in "ABC":
        result[key + "_status"] = answer["axes"][key]["status"]
    for field in ("status", "A_status", "B_status", "C_status"):
        if prior[field] != result[field]:
            raise ArithmeticError(f"Classification changed: {uid}, {source}, {field}, {prior[field]} -> {result[field]}")
    if prior["proof_sha256"] != result["proof_sha256"]:
        raise ArithmeticError(f"Proof content changed at {uid}, {source}.")
    for key in "BC":
        item = answer["axes"][key]
        trial = item["trial_floor_ticks"]
        upper = item["upper_ticks"]
        if ppm(trial) != prior[key + "_trial_ppm"] or ppm(upper) != prior[key + "_upper_ppm"]:
            raise ArithmeticError(f"Endpoint mismatch at {uid}, {source}, {key}.")
        if not 0 < trial <= upper or abs(signed_error) > Fraction(upper, 10**6):
            raise ArithmeticError(f"Inconsistent bounds at {uid}, {source}, {key}.")
        result[key + "_T_ppm"] = ppm(trial)
        result[key + "_U_ppm"] = ppm(upper)
        result[key + "_R_ref_ppm"] = decimal(abs(signed_error), 15)
        result[key + "_U_minus_T_ppm"] = ppm(upper - trial)
        result[key + "_relative_width"] = decimal(Fraction(upper - trial, trial), 18)
        if abs(Fraction(prior[f"actual_{key}_ppm"]) - abs(signed_error)) >= Fraction(1, 10**8):
            raise ArithmeticError("Observed error differs by at least 1e-8 ppm.")
    result["signed_ref_error_ppm"] = str(signed_error)
    return result


def summary(rows: list[dict], axis: str) -> dict:
    """File-level endpoints are maxima across axes before the width is computed."""
    keys = axis if axis in ("B", "C") else "BC"
    field = "status" if keys == "BC" else keys + "_status"
    counts = Counter(row[field] for row in rows)
    limits = [(max(Fraction(r[k + "_T_ppm"]) for k in keys),
               max(Fraction(r[k + "_U_ppm"]) for k in keys)) for r in rows]
    return dict(
        n=len(rows),
        counts={key: counts[key] for key in ("certain", "counterexample", "undetermined")},
        median_relative_width=decimal(statistics.median(u / t - 1 for t, u in limits), 18),
        median_absolute_width_ppm=decimal(statistics.median(u - t for t, u in limits), 7),
        max_R_ref_ppm=float(max(Fraction(r[k + "_R_ref_ppm"]) for k in keys for r in rows)),
        actual_excess=sum(max(Fraction(r[k + "_R_ref_ppm"]) for k in keys) > 100 for r in rows),
    )


def table(rows: list[dict]) -> None:
    """Use the certificate endpoints at their full printed precision."""
    lines = [
        r"\begingroup",
        r"\setlength{\tabcolsep}{2pt}",
        r"\datahead{The two finite constants in ten Lee structures. "
        r"The limits $T,U$ and the absolute reference error $R_{\rm ref}$ are in ppm. "
        r"Both precisions use the same reference geometry for each molecule."
        r"\label{tab:linear}}{rlrrrrrrr}",
        r"& & & \multicolumn{3}{c}{$B$} & \multicolumn{3}{c}{$C$}\\",
        r"\cmidrule(lr){4-6}\cmidrule(lr){7-9}",
        r"Lee & Formula & $\lambda_1/\lambda_3$ & $T$ & $U$ & $R_{\rm ref}$ & "
        r"$T$ & $U$ & $R_{\rm ref}$\\",
    ]
    for digits, title in [(6, "Six places from the last Input orientation table"),
                           (4, "Four places from the archive coordinates")]:
        lines.extend([r"\midrule", r"\multicolumn{9}{l}{\textit{" + title + r"}}\\"])
        for item in rows:
            if item["digits"] != digits:
                continue
            name = re.sub(r"(\d+)", r"_{\1}", item["formula"])
            fields = [item["id"], r"$\mathrm{" + name + "}$", str(item["ratio_lambda1_lambda3"])]
            for key in "BC":
                fields.extend([item[key + "_T_ppm"], item[key + "_U_ppm"],
                               decimal(Fraction(item[key + "_R_ref_ppm"]), 6)])
            lines.append(" & ".join(fields) + r"\\")
    lines.extend([r"\dataend", r"\endgroup"])
    (HERE / "transverse.tex").write_text("\n".join(lines) + "\n", "utf8")


def main() -> None:
    started = now()
    files = [Path(__file__).resolve(), LOGS, INDEX, SELECTION, PRIOR]
    modules = sorted(p for p in (SOURCE / "reference_verifier").iterdir() if p.suffix in (".py", ".json"))
    if sha(PRIOR) != "d818a43c21edccfb3e7c66b92986b51669db5a14ca375634fb98a118f0eae234":
        raise ValueError("Modified historical decisions.")
    inputs = {f.name: sha(f) for f in files + modules}
    selected = set(json.loads(SELECTION.read_bytes()))
    refs = {r["file"]: r for r in json.loads(INDEX.read_bytes(), parse_float=str) if r["id"] in selected}
    with PRIOR.open(encoding="utf-8-sig", newline="") as file:
        prior = {(r["id"], r["source"], int(r["digits"])): r for r in csv.DictReader(file) if r["group"] == "linear"}
    if len(selected) != len(refs) or len(refs) != 10 or {k[0] for k in prior} != selected:
        raise ValueError("The transverse-only cohort is inconsistent.")
    rows = []
    with tarfile.open(LOGS, "r|xz") as archive:
        for item in archive:
            if item.name not in refs:
                continue
            ref = refs[item.name]
            uid = ref["id"]
            log = archive.extractfile(item).read()
            digest = hashlib.sha256(log).hexdigest()
            if digest != ref["sha256"]:
                raise ValueError(f"Log changed at {uid}.")
            origin = archive_geometry(log, ref)
            with tempfile.TemporaryDirectory(dir=HERE) as folder:
                six = Path(folder) / "lee.log"
                four = Path(folder) / "archive.xyz"
                six.write_bytes(log)
                rewrite(four, uid, ref["atoms"], origin)
                rows.append(measurement(six, prior[uid, "input", 6], ref, origin, digest))
                rows.append(measurement(four, prior[uid, "archive", 4], ref, origin, digest))
    rows.sort(key=lambda row: (-row["digits"], int(row["id"])))
    if len(rows) != 20 or {r["id"] for r in rows} != selected:
        raise ValueError("Missing or duplicate files.")
    result = {
        str(digits): {axis: summary([r for r in rows if r["digits"] == digits], axis) for axis in ("B", "C", "BC")}
        for digits in (6, 4)
    }
    with (HERE / "transverse.csv").open("w", newline="", encoding="utf8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    table(rows)
    metadata = dict(
        started=started, finished=now(), seed=None, software=rc.__version__,
        python=platform.python_version(), cclib=cclib.__version__, numpy=np.__version__,
        units="angstroms", storage="direct nearest", tolerance_ppm=100, input_sha256=inputs,
        output_sha256={k: sha(HERE / k) for k in ["transverse.csv", "transverse.tex"]},
        n_structures=len(selected), files=len(rows), proofs_verified=len(rows),
        proofs_byte_identical_to_round_three=len(rows), changed_statuses=[],
        changed_endpoints=[], results=result,
    )
    (HERE / "summary.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n", "utf8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
