"""The four ways of pairing the atoms of a pose with those of a crystal.

A redocking RMSD is computed over pairs of atoms. Choosing the pairs is an
implementation decision that papers almost never state, and one the number
depends on more than on any docking parameter. This module builds the four
combinations of the two independent decisions:

  how atoms are paired     by atom name        /  by file order
  what is done about       minimised over the  /  symmetry is ignored
  symmetry                 automorphisms

No superposition is performed. A redocking RMSD measures whether the pose landed
where the ligand sits in the crystal, in the same coordinate frame. Aligning
before measuring would answer a different question, whether the conformation
resembles the reference, and would accept a pose in the wrong place.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

REGIMES = ("name+symmetry", "name", "order+symmetry", "order")

#: The reference regime: the only one that pairs by chemical structure and also
#: corrects for symmetry. The other three are what a pipeline produces when one
#: of the two pieces is missing, or both.
AUDITABLE_REGIME = "name+symmetry"


class NoCorrespondence(Exception):
    """These two atom sets cannot be paired at all."""


@dataclass
class Reference:
    """The crystal ligand together with its topology, where one was established."""

    coords: np.ndarray
    elements: list[str]
    file_names: list[str]
    canonical_names: list[str] | None
    automorphisms: tuple[tuple[int, ...], ...]
    warnings: list[str]

    @property
    def has_topology(self) -> bool:
        return len(self.automorphisms) > 0 and self.canonical_names is not None

    @property
    def has_nontrivial_symmetry(self) -> bool:
        return len(self.automorphisms) > 1


def _strip_hydrogens(mol):
    from rdkit import Chem
    editable = Chem.RWMol(mol)
    for idx in sorted((a.GetIdx() for a in editable.GetAtoms()
                       if a.GetAtomicNum() == 1), reverse=True):
        editable.RemoveAtom(idx)
    return editable.GetMol()


def build_reference(crystal, template=None, max_automorphisms=5000) -> Reference:
    """Build the reference from the crystal and, if available, a topology template.

    `crystal` is a `readers.AtomSet`. `template` is an `.sdf` or `.mol` carrying
    the connectivity of the same ligand, for example the CCD ideal component.
    Without a template there is no symmetry and no canonical naming, so only the
    two file-order regimes remain: the result says so rather than assuming it.
    """
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    warnings = list(crystal.warnings)
    n = len(crystal)
    identity = (tuple(range(n)),)

    if template is None:
        warnings.append("no topology template: symmetry cannot be corrected and "
                        "atoms cannot be paired by name")
        return Reference(crystal.coords, crystal.elements, crystal.names,
                         None, identity, warnings)

    block = Path(template).read_text(errors="ignore").split("$$$$")[0]
    mol = Chem.MolFromMolBlock(block, removeHs=True, sanitize=True)
    if mol is None:
        warnings.append(f"template {Path(template).name} could not be parsed as a "
                        "molecule; continuing without topology")
        return Reference(crystal.coords, crystal.elements, crystal.names,
                         None, identity, warnings)

    mol = _strip_hydrogens(mol)
    if mol.GetNumAtoms() != n:
        warnings.append(f"the template has {mol.GetNumAtoms()} heavy atoms and the "
                        f"crystal has {n}: they do not describe the same ligand")
        return Reference(crystal.coords, crystal.elements, crystal.names,
                         None, identity, warnings)

    # The template's atom order must agree with the crystal's element by element,
    # or coordinates would be attached to the wrong atom. This is the check most
    # pipelines omit: the counts agree and the mapping is taken on trust.
    template_elements = [a.GetSymbol() for a in mol.GetAtoms()]
    mismatches = [(i, a, b) for i, (a, b)
                  in enumerate(zip(template_elements, crystal.elements)) if a != b]
    if mismatches:
        detail = ", ".join(f"position {i}: template {a} vs crystal {b}"
                           for i, a, b in mismatches[:5])
        warnings.append(f"template and crystal disagree on element at "
                        f"{len(mismatches)} of {n} positions ({detail}): the "
                        "template is not in the crystal's atom order")
        return Reference(crystal.coords, crystal.elements, crystal.names,
                         None, identity, warnings)

    conformer = Chem.Conformer(n)
    for i, position in enumerate(crystal.coords):
        conformer.SetAtomPosition(i, [float(v) for v in position])
    reference = Chem.Mol(mol)
    reference.RemoveAllConformers()
    reference.AddConformer(conformer, assignId=True)

    try:
        automorphisms = reference.GetSubstructMatches(
            reference, uniquify=False, maxMatches=max_automorphisms)
    except Exception as exc:                                   # pragma: no cover
        warnings.append(f"automorphisms could not be enumerated: {exc}")
        automorphisms = ()
    if not automorphisms:
        warnings.append("no automorphisms were found, not even the identity; "
                        "falling back to the identity permutation")
        automorphisms = identity
    elif len(automorphisms) >= max_automorphisms:
        warnings.append(f"automorphism enumeration was truncated at "
                        f"{max_automorphisms}: the symmetry-corrected minimum may "
                        "be an upper bound")

    # Canonical names are the ones RDKit writes when the reference is dumped to
    # PDB. They are the names a pipeline that builds the ligand from the template
    # ends up placing in the pose file, so they are the key for name-based
    # pairing.
    canonical_names = [line[12:16].strip()
                       for line in Chem.MolToPDBBlock(reference).splitlines()
                       if line.startswith(("ATOM", "HETATM"))]
    if len(set(canonical_names)) != n or len(canonical_names) != n:
        canonical_names = None
        warnings.append("the reference's canonical atom names are not unique; "
                        "atoms cannot be paired by name")

    return Reference(crystal.coords,
                     [a.GetSymbol() for a in reference.GetAtoms()],
                     crystal.names, canonical_names, tuple(automorphisms),
                     warnings)


def _rmsd(pose_coords, ref_coords, automorphisms) -> float:
    """The smallest RMSD over the given automorphisms. No superposition."""
    return min(float(np.sqrt(((pose_coords - ref_coords[list(perm)]) ** 2)
                             .sum(axis=1).mean()))
               for perm in automorphisms)


def pairing_permutation(pose, reference: Reference) -> tuple[int, ...] | None:
    """The permutation taking the reference's atom order to the pose's.

    Entry ``i`` is the position in the pose file of the atom that corresponds to
    atom ``i`` of the reference, so the identity permutation means the two files
    list the same atoms in the same order. ``None`` means the correspondence
    could not be established at all, which is also when no regime depending on
    it can be computed.

    Whether the orders agree is a question about this permutation and not about
    atom names. Two files can name the same atom differently, ``CAG`` against
    ``C1``, while listing every atom in the same position; comparing the name
    sequences would report a difference in order where there is none.
    """
    if reference.canonical_names is None or not pose.names_are_unique:
        return None
    index = {name: i for i, name in enumerate(pose.names)}
    if not all(name in index for name in reference.canonical_names):
        return None
    return tuple(index[name] for name in reference.canonical_names)


def is_identity(permutation) -> bool:
    """Whether a permutation leaves every position where it was."""
    return permutation is not None and \
        permutation == tuple(range(len(permutation)))


def measure(pose, reference: Reference) -> dict[str, float | None]:
    """The pose's RMSD against the reference under each regime.

    Returns `None` for any regime that cannot be computed from what is available,
    instead of falling back to another one: a number computed the wrong way is
    worse than no number.
    """
    if len(pose) != len(reference.coords):
        raise NoCorrespondence(
            f"the pose has {len(pose)} heavy atoms and the reference has "
            f"{len(reference.coords)}: they are not the same ligand")

    ref_coords = reference.coords
    identity = (tuple(range(len(ref_coords))),)
    automorphisms = reference.automorphisms or identity

    by_order = pose.coords
    values: dict[str, float | None] = {
        "order+symmetry": _rmsd(by_order, ref_coords, automorphisms),
        "order": _rmsd(by_order, ref_coords, identity),
    }

    permutation = pairing_permutation(pose, reference)
    if permutation is None:
        values["name+symmetry"] = None
        values["name"] = None
    else:
        by_name = pose.coords[list(permutation)]
        values["name+symmetry"] = _rmsd(by_name, ref_coords, automorphisms)
        values["name"] = _rmsd(by_name, ref_coords, identity)

    return values
