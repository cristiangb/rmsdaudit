"""Validate rmsdaudit against the Shi and Yuan redocking set.

Zenodo 10.5281/zenodo.23590868 / github.com/Bowen2485/vina-redock-benchmark (MIT).

The tool must reproduce the RMSD values the authors published, under their own
pairing regime. If it does not reproduce them, it is in no position to audit
anyone else.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from rmsdaudit import audit_pose, readers                             # noqa: E402
from rmsdaudit.correspondence import (REGIMES, NoCorrespondence,  # noqa: E402
                                      build_reference)

p = argparse.ArgumentParser()
p.add_argument("--repo", required=True)
p.add_argument("--refs", required=True)
p.add_argument("--threshold", type=float, default=2.0)
args = p.parse_args()
REPO, REFS = Path(args.repo), Path(args.refs)

publicado = {}
with open(REPO / "data/primary_poses_log.csv", encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        if row["status"] == "ok" and row["rmsd"]:
            publicado[(row["pdb"], row["ligand"])] = float(row["rmsd"])

audits, skipped = [], []
for pose_file in sorted((REPO / "poses_primary").glob("*.pdbqt")):
    m = re.match(r"^([0-9A-Za-z]{4})_([0-9A-Za-z]{1,3})_(\d+)\.pdbqt$", pose_file.name)
    pdb, lig = m.group(1), m.group(2)
    crystal_path, template_path = REFS / f"{pdb}_{lig}_crystal.pdb", REFS / f"{lig}_ideal.sdf"
    if not crystal_path.exists() or not template_path.exists():
        skipped.append((pdb, lig, "reference files missing"))
        continue
    pose = readers.read_pdbqt(pose_file)
    crystal = readers.read_pdb(crystal_path)
    ref = build_reference(crystal, template_path if template_path.exists() else None)
    try:
        a = audit_pose(pose, crystal, ref, f"{pdb}_{lig}", args.threshold)
    except NoCorrespondence as exc:
        skipped.append((pdb, lig, str(exc)))
        continue
    a.publicado = publicado.get((pdb, lig))
    audits.append(a)

print(f"poses audited: {len(audits)}   skipped: {len(skipped)}")
for d in skipped:
    print("   skipped:", d)

comp = [a for a in audits if a.publicado is not None and a.auditable_rmsd is not None]
dif = [abs(a.auditable_rmsd - a.publicado) for a in comp]
print(f"\nvalidation against primary_poses_log.csv ({len(comp)} with a published value)")
print(f"  |auditable - published|   median {np.median(dif):.4f} A   max {max(dif):.4f} A")
print(f"  within 0.01 A: {sum(1 for d in dif if d <= 0.01)}/{len(comp)}")

print(f"\n{'regime':22} {'hits':>10} {'rate':>8}")
print("-" * 42)
for r in REGIMES:
    vals = [a.values[r] for a in audits if a.values[r] is not None]
    ok = sum(1 for v in vals if v < args.threshold)
    print(f"{r:22} {ok:>4}/{len(vals):<5} {100.0*ok/len(vals):>7.1f}%")

from collections import Counter                                   # noqa: E402
print("\nverdicts:", dict(Counter(a.verdict for a in audits)))
cod = Counter(h.code for a in audits for h in a.findings)
print("findings: ", dict(cod))
