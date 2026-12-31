"""What the tool has to get right, stated as falsifiable checks.

Each test names the failure it would catch. A test that passes for the wrong
reason is worse than no test, so the cases are built so that the expected RMSD
is known in advance rather than read off the implementation.
"""
from __future__ import annotations

import json
import subprocess
import sys

import pytest

from rmsdaudit import (SUSPECT, TRUSTWORTHY, UNVERIFIED, audit_pose,
                       build_reference, element_from_ad_type, read_pdb,
                       read_pdbqt)
from rmsdaudit.correspondence import (AUDITABLE_REGIME, NoCorrespondence,
                                      is_identity, pairing_permutation)


# --- the AutoDock type table -------------------------------------------------

@pytest.mark.parametrize("ad_type,element", [
    ("A", "C"),      # aromatic carbon: taking the first letter would give "A"
    ("OA", "O"), ("NA", "N"), ("SA", "S"),
    ("CL", "Cl"), ("BR", "Br"),   # first letter would give "C" and "B"
    ("C", "C"), ("N", "N"), ("F", "F"),
])
def test_autodock_types_map_to_the_right_element(ad_type, element):
    assert element_from_ad_type(ad_type) == element


# --- the thing the tool exists to detect -------------------------------------

def test_reordered_pose_is_exact_by_name_and_wrong_by_order(case):
    """A pose identical to the crystal but reordered: by name the RMSD is zero.

    Catches a regression where name-based pairing silently falls back to file
    order, which would make the auditable number equal the broken one.
    """
    pose = read_pdbqt(case["pose"])
    crystal = read_pdb(case["crystal"])
    reference = build_reference(crystal, case["template"])
    result = audit_pose(pose, crystal, reference)

    assert result.values["name+symmetry"] == pytest.approx(0.0, abs=1e-6)
    assert result.values["name"] == pytest.approx(0.0, abs=1e-6)
    assert result.values["order"] > 1.0
    assert "ORDER_DIFFERS" in {f.code for f in result.findings}


def test_a_displaced_pose_gives_back_the_displacement(tmp_path):
    """Shift the whole pose by a known amount: the RMSD must equal it.

    Catches superposition creeping in. An aligning RMSD would return zero here,
    because a rigid translation is exactly what alignment removes.
    """
    from conftest import build_case
    c = build_case(tmp_path, "CC(=O)Nc1ccc(O)cc1", permute=True, displace=1.5)
    result = audit_pose(read_pdbqt(c["pose"]), read_pdb(c["crystal"]),
                        build_reference(read_pdb(c["crystal"]), c["template"]))
    assert result.values[AUDITABLE_REGIME] == pytest.approx(1.5, abs=1e-6)


def test_symmetry_is_what_separates_the_two_name_regimes(symmetric_case):
    """On a symmetric ligand the two name regimes may differ; order regimes too.

    Catches automorphism enumeration silently returning only the identity.
    """
    crystal = read_pdb(symmetric_case["crystal"])
    reference = build_reference(crystal, symmetric_case["template"])
    assert reference.has_nontrivial_symmetry
    assert len(reference.automorphisms) > 1


def test_order_differs_tracks_the_permutation_not_the_atom_names(tmp_path):
    """Same atoms in the same order under different names: no ORDER_DIFFERS.

    Catches the defect where the finding compared the two files' name sequences.
    A deposited crystal and a pose built from a template routinely disagree on
    naming while listing every atom in the same position, and reporting that as
    a difference in order is a false positive: pairing by list position is
    correct for such a pair.
    """
    from conftest import build_case
    c = build_case(tmp_path, "CC(=O)Nc1ccc(O)cc1", permute=False,
                   rename_crystal=True)
    pose, crystal = read_pdbqt(c["pose"]), read_pdb(c["crystal"])
    reference = build_reference(crystal, c["template"])

    assert list(pose.names) != list(crystal.names), \
        "the fixture must give the two files different names"
    assert is_identity(pairing_permutation(pose, reference)), \
        "the fixture must leave the atoms in the same order"

    result = audit_pose(pose, crystal, reference)
    assert "ORDER_DIFFERS" not in {f.code for f in result.findings}
    assert result.values["order"] == pytest.approx(
        result.values[AUDITABLE_REGIME], abs=1e-9), \
        "with the identity permutation both pairings must give one number"


def test_order_differs_fires_when_the_pose_is_reordered(tmp_path):
    """The other side of the same check: a genuinely reordered pose is flagged."""
    from conftest import build_case
    c = build_case(tmp_path, "CC(=O)Nc1ccc(O)cc1", permute=True,
                   rename_crystal=True)
    pose, crystal = read_pdbqt(c["pose"]), read_pdb(c["crystal"])
    reference = build_reference(crystal, c["template"])

    assert not is_identity(pairing_permutation(pose, reference))
    result = audit_pose(pose, crystal, reference)
    assert "ORDER_DIFFERS" in {f.code for f in result.findings}


def test_no_order_finding_when_the_correspondence_is_unknown(case):
    """Without a template the order cannot be decided, so nothing is claimed."""
    pose, crystal = read_pdbqt(case["pose"]), read_pdb(case["crystal"])
    result = audit_pose(pose, crystal, build_reference(crystal, None))
    assert result.verdict == UNVERIFIED
    assert "ORDER_DIFFERS" not in {f.code for f in result.findings}


# --- failing closed ----------------------------------------------------------

def test_without_a_template_the_verdict_is_unverified(case):
    """No connectivity: the tool must refuse, not fall back to file order."""
    pose = read_pdbqt(case["pose"])
    crystal = read_pdb(case["crystal"])
    result = audit_pose(pose, crystal, build_reference(crystal, None))

    assert result.verdict == UNVERIFIED
    assert result.values["name+symmetry"] is None
    assert result.auditable_rmsd is None
    assert "NO_TOPOLOGY" in {f.code for f in result.findings}


def test_a_different_ligand_raises_instead_of_truncating(case, tmp_path):
    """Mismatched atom counts must raise, not silently compare the first n.

    Truncating is the original defect this package was extracted from.
    """
    lines = case["pose"].read_text().splitlines()
    shorter = tmp_path / "short.pdbqt"
    shorter.write_text("\n".join(lines[:-3] + ["ENDMDL"]), encoding="utf-8")
    crystal = read_pdb(case["crystal"])
    with pytest.raises(NoCorrespondence):
        audit_pose(read_pdbqt(shorter), crystal,
                   build_reference(crystal, case["template"]))


def test_a_template_in_the_wrong_atom_order_is_rejected(case, tmp_path):
    """Same atom count, elements no longer aligned: the template must be refused.

    This is the check most pipelines omit. The counts agree, nothing raises, and
    the coordinates get attached to the wrong atoms. Rejecting on atom count
    alone would let this through, so the case is built with the count preserved.
    """
    from rdkit import Chem

    mol = Chem.MolFromMolFile(str(case["template"]), removeHs=True)
    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    # Move one heteroatom to the front, so the count is untouched and the
    # element sequence stops matching the crystal's.
    hetero = next(i for i, e in enumerate(elements) if e != "C")
    order = [hetero] + [i for i in range(mol.GetNumAtoms()) if i != hetero]
    scrambled = tmp_path / "scrambled.sdf"
    scrambled.write_text(Chem.MolToMolBlock(Chem.RenumberAtoms(mol, order)),
                         encoding="utf-8")

    crystal = read_pdb(case["crystal"])
    reference = build_reference(crystal, scrambled)

    assert mol.GetNumAtoms() == len(crystal), "the fixture must keep the count"
    assert not reference.has_topology
    assert any("atom order" in w for w in reference.warnings)

    result = audit_pose(read_pdbqt(case["pose"]), crystal, reference)
    assert result.verdict == UNVERIFIED


# --- the verdict -------------------------------------------------------------

def test_verdict_is_suspect_when_the_threshold_decides_it(case):
    """At a threshold between the auditable and the broken number: SUSPECT."""
    pose = read_pdbqt(case["pose"])
    crystal = read_pdb(case["crystal"])
    reference = build_reference(crystal, case["template"])
    broken = audit_pose(pose, crystal, reference).values["order"]

    result = audit_pose(pose, crystal, reference, threshold=broken / 2)
    assert result.verdict == SUSPECT
    assert "order" in result.regimes_that_flip_the_verdict
    assert "VERDICT_DEPENDS_ON_REGIME" in {f.code for f in result.findings}


def test_verdict_is_trustworthy_when_no_regime_flips_it(case):
    """Threshold above every regime: all agree, so nothing is suspect."""
    result = audit_pose(read_pdbqt(case["pose"]), read_pdb(case["crystal"]),
                        build_reference(read_pdb(case["crystal"]),
                                        case["template"]),
                        threshold=1000.0)
    assert result.verdict == TRUSTWORTHY
    assert result.regimes_that_flip_the_verdict == []


# --- the command line --------------------------------------------------------

def test_cli_exit_status_and_json(case, tmp_path):
    """Exit status must carry the verdict, so a pipeline can gate on it."""
    out = tmp_path / "audit.json"
    proc = subprocess.run(
        [sys.executable, "-m", "rmsdaudit.cli", str(case["pose"]),
         str(case["crystal"]), "-t", str(case["template"]),
         "--json", str(out), "--threshold", "1000"],
        capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    payload = json.loads(out.read_text())
    assert payload["verdict"] == TRUSTWORTHY
    assert payload["auditable_rmsd_A"] == pytest.approx(0.0, abs=1e-6)

    unverified = subprocess.run(
        [sys.executable, "-m", "rmsdaudit.cli", str(case["pose"]),
         str(case["crystal"])], capture_output=True, text=True)
    assert unverified.returncode == 2


def test_cli_reports_a_missing_file_instead_of_crashing(case, tmp_path):
    proc = subprocess.run(
        [sys.executable, "-m", "rmsdaudit.cli", str(tmp_path / "nope.pdbqt"),
         str(case["crystal"])], capture_output=True, text=True)
    assert proc.returncode == 3
    assert "rmsdaudit:" in proc.stderr


def test_html_report_is_self_contained(case, tmp_path):
    """No external asset and no network: the report has to open from disk."""
    from rmsdaudit.report import render
    pose, crystal = read_pdbqt(case["pose"]), read_pdb(case["crystal"])
    html = render([audit_pose(pose, crystal,
                              build_reference(crystal, case["template"]))])
    assert "<style>" in html and "</html>" in html
    for forbidden in ("http://", "https://", "<script", "<link", "<img"):
        assert forbidden not in html
