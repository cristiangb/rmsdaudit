"""Synthetic fixtures, so the test suite runs on a clean checkout.

Each fixture writes the three files a redocking validation involves: the
connectivity template, the crystal ligand, and a docked pose. The pose carries
the reference's canonical atom names but in a different file order, which is
what a docking program actually produces and what the whole audit is about.
"""
from __future__ import annotations

import random

import pytest

pytest.importorskip("rdkit")


def _pdb_line(serial, name, element, xyz, resname="LIG"):
    x, y, z = xyz
    return (f"HETATM{serial:>5} {name:<4} {resname:>3} A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2}")


def _pdbqt_line(serial, name, ad_type, xyz, resname="LIG"):
    x, y, z = xyz
    return (f"ATOM  {serial:>5} {name:<4} {resname:>3} A   1    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 {ad_type:<2}")


def build_case(tmp_path, smiles, *, permute=True, displace=0.0, seed=0,
               rename_crystal=False):
    """Write template.sdf, crystal.pdb and pose.pdbqt for one ligand.

    `permute` shuffles the pose's file order while keeping each atom's name and
    coordinates, which is the defect the tool exists to detect. `displace`
    shifts the whole pose, so the RMSD is known in advance and equals it.
    `rename_crystal` writes the crystal under a different naming convention
    while leaving its order, elements and coordinates untouched, which is what
    a deposited structure often looks like beside a pose built from a template.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=0xC0FFEE)
    AllChem.MMFFOptimizeMolecule(mol)
    mol = Chem.RemoveHs(mol)

    template = tmp_path / "template.sdf"
    template.write_text(Chem.MolToMolBlock(mol), encoding="utf-8")

    # The canonical names are the ones build_reference will derive, so the pose
    # has to carry exactly these for name-based pairing to be possible.
    pdb_block = Chem.MolToPDBBlock(mol).splitlines()
    atoms = [(line[12:16].strip(), line[76:78].strip().capitalize(),
              (float(line[30:38]), float(line[38:46]), float(line[46:54])))
             for line in pdb_block if line.startswith(("ATOM", "HETATM"))]

    crystal_atoms = atoms
    if rename_crystal:
        crystal_atoms = [(f"X{i}", e, c) for i, (_, e, c) in enumerate(atoms, 1)]
    crystal = tmp_path / "crystal.pdb"
    crystal.write_text("\n".join(
        _pdb_line(i, n, e, c)
        for i, (n, e, c) in enumerate(crystal_atoms, 1)) + "\nEND\n",
        encoding="utf-8")

    pose_atoms = list(atoms)
    if permute:
        rng = random.Random(seed)
        while True:
            shuffled = pose_atoms[:]
            rng.shuffle(shuffled)
            if shuffled != pose_atoms or len(pose_atoms) < 2:
                pose_atoms = shuffled
                break
    if displace:
        pose_atoms = [(n, e, (c[0] + displace, c[1], c[2]))
                      for n, e, c in pose_atoms]

    ad = {"C": "C", "N": "N", "O": "OA", "S": "SA", "Cl": "Cl", "F": "F", "Br": "Br"}
    pose = tmp_path / "pose.pdbqt"
    pose.write_text("MODEL 1\n" + "\n".join(
        _pdbqt_line(i, n, ad.get(e, e), c)
        for i, (n, e, c) in enumerate(pose_atoms, 1)) + "\nENDMDL\n",
        encoding="utf-8")

    return {"template": template, "crystal": crystal, "pose": pose,
            "n_atoms": len(atoms)}


@pytest.fixture
def case(tmp_path):
    """A ligand with no symmetry, pose reordered and otherwise identical."""
    return build_case(tmp_path, "CC(=O)Nc1ccc(O)cc1")       # paracetamol


@pytest.fixture
def symmetric_case(tmp_path):
    """A ligand whose symmetry changes the RMSD: para-disubstituted ring."""
    return build_case(tmp_path, "Clc1ccc(Cl)cc1")           # 1,4-dichlorobenzene
