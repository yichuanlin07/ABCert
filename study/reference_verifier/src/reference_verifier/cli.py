"""Check ordered rotational constants under a declared storage model."""

import argparse
import json
import sys
from fractions import Fraction
from pathlib import Path

from . import __version__
from .formats import read
from .proof import evaluate, propose, report, save, verify
from .storage import MODELS


def main(argv: list[str] | None = None) -> int:
    """Read a file, replay a certificate or check its embedded mathematics."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("file", type=Path, nargs="?")
    parser.add_argument(
        "--digits", type=int, help="Decimal places in angstroms. Required with file."
    )
    parser.add_argument(
        "--format",
        choices=["auto", "v2000", "xyz", "pdb", "mmcif", "gaussian", "orca"],
        default="auto",
    )
    parser.add_argument(
        "--masses", type=Path, help="JSON list by atom or dictionary by element."
    )
    parser.add_argument(
        "--orientation",
        choices=["input", "standard"],
        help="Required for Gaussian logs only. Select the final table of this type.",
    )
    parser.add_argument("--model", choices=MODELS, required=True)
    tolerance = parser.add_mutually_exclusive_group()
    tolerance.add_argument(
        "--ppm", default=None, help="Tolerance in parts per million. Default 100."
    )
    tolerance.add_argument(
        "--tolerance", default=None, help="Dimensionless relative tolerance."
    )
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--out", type=Path, help="New proof path.")
    modes.add_argument(
        "--verify", type=Path, help="Bind to the file and check all proof calculations."
    )
    modes.add_argument(
        "--check-math",
        type=Path,
        help="Check embedded mathematics without parsing a source.",
    )
    args = parser.parse_args(argv)
    try:
        limit = (
            Fraction(args.tolerance)
            if args.tolerance is not None
            else Fraction(args.ppm if args.ppm is not None else "100") / 10**6
        )
        if args.check_math:
            if (
                args.file
                or args.masses
                or args.digits is not None
                or args.format != "auto"
                or args.orientation is not None
            ):
                raise ValueError("Use --verify for input-bound verification.")
            result = verify(args.check_math, args.model, limit)
            scope = "embedded_mathematics_only"
        else:
            if args.file is None or args.digits is None:
                raise ValueError("Provide a source file and --digits.")
            data = read(
                args.file, args.digits, args.masses, args.format, args.orientation
            )
            if args.verify:
                result = verify(args.verify, args.model, limit, data)
                scope = "source_and_mathematics"
            else:
                basis = propose(data["mass"], data["grid"])
                result = evaluate(data, basis, args.model, limit)
                if args.out:
                    save(result, args.out)
                scope = "generation"
        print(
            json.dumps(
                report(result, args.out or args.verify or args.check_math, scope)
            )
        )
        return {"certain": 0, "counterexample": 1, "undetermined": 3}[result["status"]]
    except Exception as exc:
        print(json.dumps({"error": str(exc) or type(exc).__name__}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
