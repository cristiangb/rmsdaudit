"""Command line interface.

Exit status is the worst verdict found, so a pipeline can gate on it:

    0  every pose audited is trustworthy
    1  at least one pose is suspect
    2  at least one pose could not be verified
    3  the command itself failed
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .audit import SUCCESS_THRESHOLD, SUSPECT, TRUSTWORTHY, UNVERIFIED, audit_pose
from .correspondence import AUDITABLE_REGIME, REGIMES, NoCorrespondence, build_reference
from .readers import read, read_pdb

EXIT = {TRUSTWORTHY: 0, SUSPECT: 1, UNVERIFIED: 2}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="rmsdaudit",
        description="Audit the atom correspondence behind a redocking RMSD.",
        epilog="A redocking RMSD is computed over pairs of atoms. This tool "
               "recomputes it under all four pairing regimes and reports "
               "whether the choice changes the verdict.")
    p.add_argument("pose", help="docked pose (.pdbqt, .pdb)")
    p.add_argument("crystal", help="crystallographic reference ligand (.pdb)")
    p.add_argument("-t", "--template", metavar="SDF",
                   help="connectivity template for the same ligand (.sdf, .mol), "
                        "for example the CCD ideal component. Without it, "
                        "symmetry cannot be corrected and atoms cannot be paired "
                        "by name.")
    p.add_argument("--threshold", type=float, default=SUCCESS_THRESHOLD,
                   metavar="A", help=f"success threshold in angstrom "
                                     f"(default {SUCCESS_THRESHOLD})")
    p.add_argument("--crystal-records", default="HETATM",
                   help="comma-separated PDB records to read the crystal ligand "
                        "from (default HETATM; use ATOM,HETATM when the ligand "
                        "sits in ATOM records)")
    p.add_argument("--json", metavar="FILE", help="write the audit as JSON")
    p.add_argument("--report", metavar="FILE",
                   help="write a self-contained HTML report")
    p.add_argument("-q", "--quiet", action="store_true",
                   help="print the verdict only")
    p.add_argument("--version", action="version", version=f"rmsdaudit {__version__}")
    return p


def _print(result, quiet: bool) -> None:
    rmsd = result.auditable_rmsd
    if rmsd is None:
        outcome = "the redocking outcome cannot be established"
    else:
        outcome = (f"auditable RMSD {rmsd:.3f} A, "
                   f"{'within' if rmsd < result.threshold else 'above'} the "
                   f"{result.threshold} A threshold")
    print(f"{result.identifier}: {result.verdict} ({outcome})")
    if quiet:
        return
    print(f"  heavy atoms {result.n_atoms}, threshold {result.threshold} A, "
          f"no superposition")
    width = max(len(r) for r in REGIMES)
    for regime in REGIMES:
        value = result.values.get(regime)
        mark = " <- auditable" if regime == AUDITABLE_REGIME else ""
        if value is None:
            print(f"  {regime:<{width}}  not computable{mark}")
            continue
        verdict = "pass" if value < result.threshold else "fail"
        flip = "  flips the verdict" \
            if regime in result.regimes_that_flip_the_verdict else ""
        print(f"  {regime:<{width}}  {value:7.3f} A  {verdict}{mark}{flip}")
    for finding in result.findings:
        print(f"  {finding}")


def main(argv=None) -> int:
    args = _build_parser().parse_args(argv)
    records = tuple(r.strip().upper() for r in args.crystal_records.split(",") if r.strip())
    try:
        pose = read(args.pose)
        crystal = read_pdb(args.crystal, records)
        if not len(crystal):
            raise ValueError(
                f"no heavy atoms were read from {args.crystal} in records "
                f"{','.join(records)}; if the ligand sits in ATOM records, pass "
                f"--crystal-records ATOM,HETATM")
        reference = build_reference(crystal, args.template)
        result = audit_pose(pose, crystal, reference,
                            Path(args.pose).stem, args.threshold)
    except (OSError, ValueError, NoCorrespondence) as exc:
        print(f"rmsdaudit: {exc}", file=sys.stderr)
        return 3

    _print(result, args.quiet)
    if args.json:
        Path(args.json).write_text(json.dumps(result.as_dict(), indent=2),
                                   encoding="utf-8")
    if args.report:
        from .report import render
        Path(args.report).write_text(render([result]), encoding="utf-8")
    return EXIT[result.verdict]


if __name__ == "__main__":
    raise SystemExit(main())
