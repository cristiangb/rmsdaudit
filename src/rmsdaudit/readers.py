"""Readers for the three file formats involved in a redocking validation.

None of these functions interprets chemistry. They return coordinates, atom
names and element symbols exactly as the file states them. Interpretation
happens in `correspondence`, where it can be audited.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

# AutoDock atom types are not element symbols. `A` is aromatic carbon, and the
# two-letter types encode the hydrogen-bonding role: `OA` acceptor oxygen, `NA`
# acceptor nitrogen, `SA` acceptor sulfur. Taking the first character happens to
# work for `OA` and `NA` and fails for `A`, which is the most frequent type in
# any ligand containing an aromatic ring.
AD_TYPE_TO_ELEMENT = {
    "A": "C", "OA": "O", "NA": "N", "SA": "S",
    "NS": "N", "OS": "O", "G": "C", "J": "C", "Q": "C",
    "GA": "C", "CG": "C", "G0": "C", "G1": "C", "G2": "C", "G3": "C",
}

# Two-letter elements that occur in ligands and must be kept whole, because
# `atom_type[:1]` would split them (CL -> C, BR -> B).
TWO_LETTER_ELEMENTS = {
    "CL", "BR", "FE", "ZN", "MG", "MN", "CU", "CA", "SE", "SI",
    "NI", "CO", "CD", "HG", "AS", "LI", "PT", "RU",
}

AD_HYDROGEN_TYPES = {"H", "HD", "HS"}


def element_from_ad_type(atom_type: str) -> str:
    """The element symbol an AutoDock atom type stands for."""
    atom_type = atom_type.strip().upper()
    if atom_type in AD_TYPE_TO_ELEMENT:
        return AD_TYPE_TO_ELEMENT[atom_type]
    if atom_type in TWO_LETTER_ELEMENTS:
        return atom_type.capitalize()
    return atom_type[:1].capitalize()


@dataclass
class AtomSet:
    """Heavy atoms read from one file, in file order."""

    names: list[str]
    elements: list[str]
    coords: np.ndarray
    source: Path
    file_format: str
    warnings: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.names)

    @property
    def names_are_unique(self) -> bool:
        return len(set(self.names)) == len(self.names)


def _xyz(line: str) -> list[float]:
    return [float(line[30:38]), float(line[38:46]), float(line[46:54])]


def read_pdb(path, records=("HETATM",)) -> AtomSet:
    """Heavy atoms of a PDB, by fixed columns and in deposition order.

    Reads HETATM only by default, which is where the PDB puts the ligand. A PDB
    written by RDKit or by a docking program may put the ligand in ATM records
    instead: for those, pass records=("ATOM", "HETATM").
    """
    path = Path(path)
    names, elements, coords, warnings = [], [], [], []
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(records):
            continue
        symbol = line[76:78].strip().capitalize()
        if not symbol:
            symbol = line[12:16].strip()[:1].capitalize()
            warnings.append("this PDB has no element column (77-78); the element "
                            "was inferred from the atom name")
        if symbol == "H":
            continue
        names.append(line[12:16].strip())
        elements.append(symbol)
        coords.append(_xyz(line))
    return AtomSet(names, elements, np.array(coords, dtype=float), path, "pdb",
                   sorted(set(warnings)))


def read_pdbqt(path) -> AtomSet:
    """Heavy atoms of the first MODEL of a `.pdbqt`.

    The element is translated from the AutoDock atom type (columns 78-79). The
    order is the file's own, which for an AutoDock pose is the torsion-tree
    order and not the crystal's.
    """
    path = Path(path)
    names, elements, coords, warnings = [], [], [], []
    for line in path.read_text(errors="ignore").splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        atom_type = line[76:].strip().upper()
        if atom_type in AD_HYDROGEN_TYPES:
            continue
        if not atom_type:
            warnings.append("this PDBQT carries no atom type in column 77; the "
                            "element cannot be verified")
            element = ""
        else:
            element = element_from_ad_type(atom_type)
            if (atom_type not in AD_TYPE_TO_ELEMENT
                    and atom_type not in TWO_LETTER_ELEMENTS
                    and len(atom_type) > 1):
                warnings.append(f"unrecognised AutoDock atom type {atom_type!r}, "
                                f"read as element {element!r}")
        names.append(line[12:16].strip())
        elements.append(element)
        coords.append(_xyz(line))
    return AtomSet(names, elements, np.array(coords, dtype=float), path, "pdbqt",
                   sorted(set(warnings)))


def read(path, records=("HETATM",)) -> AtomSet:
    """Dispatch on extension: `.pdbqt` as an AutoDock pose, `.pdb` as a crystal."""
    path = Path(path)
    if path.suffix.lower() == ".pdbqt":
        return read_pdbqt(path)
    if path.suffix.lower() in (".pdb", ".ent"):
        return read_pdb(path, records)
    raise ValueError(f"unsupported file format {path.suffix!r} "
                     f"(expected .pdb, .ent or .pdbqt)")
