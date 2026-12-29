"""rmsdaudit: audit the atom correspondence behind a redocking RMSD.

Extracted from OpenDD (https://github.com/cristiangb/opendd) and shipped
standalone: this package has no dependency on OpenDD.
"""
from .audit import (SUCCESS_THRESHOLD, SUSPECT, TRUSTWORTHY, UNVERIFIED, Audit,
                    Finding, audit_pose)
from .correspondence import (AUDITABLE_REGIME, REGIMES, NoCorrespondence,
                             Reference, build_reference, measure)
from .readers import AtomSet, element_from_ad_type, read, read_pdb, read_pdbqt

__version__ = "0.1.0"
__all__ = [
    "audit_pose", "Audit", "Finding", "TRUSTWORTHY", "SUSPECT", "UNVERIFIED",
    "SUCCESS_THRESHOLD", "build_reference", "measure", "Reference", "REGIMES",
    "AUDITABLE_REGIME", "NoCorrespondence", "read", "read_pdb", "read_pdbqt",
    "AtomSet", "element_from_ad_type",
]
