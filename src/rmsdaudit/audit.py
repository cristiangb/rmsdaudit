"""The verdict: whether the RMSD of this redocking validation can be audited.

This tool does not replace the RMSD calculation. What it does is say whether the
number a pipeline produced can be sustained, by comparing it against the one
obtained by pairing atoms through chemical structure and correcting for
symmetry, and by naming the symptom when the two disagree.

Three states, with the unverified one a first-class state:

  TRUSTWORTHY   name-based correspondence was established and symmetry was
                corrected; the regimes do not diverge enough to change a verdict
  SUSPECT       a number could be computed, but a pipeline pairing atoms
                differently obtains one that falls on the other side of the
                threshold
  UNVERIFIED    the auditable correspondence could not be established; this does
                not assert that the number is wrong, it asserts that the number
                cannot be verified
"""
from __future__ import annotations

from dataclasses import dataclass, field

from .correspondence import (AUDITABLE_REGIME, NoCorrespondence, Reference,
                             is_identity, measure, pairing_permutation)

TRUSTWORTHY = "TRUSTWORTHY"
SUSPECT = "SUSPECT"
UNVERIFIED = "UNVERIFIED"

#: The success threshold conventional in the redocking literature, in angstrom.
SUCCESS_THRESHOLD = 2.0


@dataclass
class Finding:
    """One concrete symptom, with the datum that supports it."""

    code: str
    message: str

    def __str__(self) -> str:
        return f"[{self.code}] {self.message}"


@dataclass
class Audit:
    identifier: str
    n_atoms: int
    values: dict[str, float | None]
    verdict: str
    findings: list[Finding] = field(default_factory=list)
    threshold: float = SUCCESS_THRESHOLD

    @property
    def auditable_rmsd(self) -> float | None:
        """The RMSD under the one regime that pairs by name and fixes symmetry."""
        return self.values.get(AUDITABLE_REGIME)

    @property
    def regimes_that_flip_the_verdict(self) -> list[str]:
        baseline = self.auditable_rmsd
        if baseline is None:
            return []
        passes = baseline < self.threshold
        return [regime for regime, value in self.values.items()
                if value is not None and regime != AUDITABLE_REGIME
                and (value < self.threshold) != passes]

    def as_dict(self) -> dict:
        return {
            "id": self.identifier,
            "heavy_atoms": self.n_atoms,
            "verdict": self.verdict,
            "threshold_A": self.threshold,
            "auditable_rmsd_A": self.auditable_rmsd,
            "rmsd_by_regime_A": dict(self.values),
            "regimes_that_flip_the_verdict": self.regimes_that_flip_the_verdict,
            "findings": [{"code": f.code, "message": f.message}
                         for f in self.findings],
        }


def audit_pose(pose, crystal, reference: Reference, identifier="",
              threshold=SUCCESS_THRESHOLD) -> Audit:
    """Audit one pose against its crystal and return the verdict with its reasons."""
    # A reader warning that a later finding restates in full is noise:
    # NO_TOPOLOGY already says the same thing with more context.
    subsumed = ("no topology template",)
    findings = [Finding("READER_WARNING", w)
                for w in (*pose.warnings, *reference.warnings)
                if not w.startswith(subsumed)]

    if len(crystal) != len(reference.coords):
        raise NoCorrespondence(
            f"the crystal has {len(crystal)} heavy atoms and the reference "
            f"built from it has {len(reference.coords)}: they are not the same "
            f"structure")

    values = measure(pose, reference)
    result = Audit(identifier or pose.source.stem, len(pose), values,
                   UNVERIFIED, findings, threshold)

    if values[AUDITABLE_REGIME] is None:
        if not reference.has_topology:
            findings.append(Finding(
                "NO_TOPOLOGY",
                "no usable connectivity template is available for this ligand, so "
                "atoms cannot be paired by structure and symmetry cannot be "
                "corrected; whatever RMSD the pipeline reports is not auditable"))
        else:
            findings.append(Finding(
                "NO_NAME_MAPPING",
                "the pose's atom names do not cover the reference's, so atoms can "
                "only be paired by file order, which need not be the same order"))
        return result

    # Does the pose list its atoms in the reference's order? The question is
    # about the permutation between them, not about their names: two files can
    # name the same atom differently while listing every atom in the same
    # position, and comparing name sequences would report a difference in order
    # where there is none. Where the permutation is the identity, pairing by
    # list position happens to be correct and there is nothing to report.
    if not is_identity(pairing_permutation(pose, reference)):
        findings.append(Finding(
            "ORDER_DIFFERS",
            "the pose's atom order is not the reference's: a pipeline pairing "
            "atoms by list position compares different atoms"))

    if reference.has_nontrivial_symmetry:
        findings.append(Finding(
            "NONTRIVIAL_SYMMETRY",
            f"this ligand admits {len(reference.automorphisms)} automorphisms: "
            "without symmetry correction the RMSD is overestimated"))

    flipped = result.regimes_that_flip_the_verdict
    if flipped:
        baseline = values[AUDITABLE_REGIME]
        worst = max((abs(values[r] - baseline) for r in flipped), default=0.0)
        findings.append(Finding(
            "VERDICT_DEPENDS_ON_REGIME",
            f"at a {threshold} A threshold the outcome depends on how atoms are "
            f"paired: {', '.join(flipped)} give the opposite verdict, differing "
            f"from the auditable regime by up to {worst:.3f} A"))
        result.verdict = SUSPECT
    else:
        result.verdict = TRUSTWORTHY

    return result
