# rmsdaudit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25777106.svg)](https://doi.org/10.5281/zenodo.25777106)
[![tests](https://github.com/cristiangb/rmsdaudit/actions/workflows/tests.yml/badge.svg)](https://github.com/cristiangb/rmsdaudit/actions/workflows/tests.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

Audit the atom correspondence behind a redocking RMSD.

A redocking RMSD is computed over pairs of atoms. Choosing the pairs is an
implementation decision that papers almost never state, and one the number
depends on more than on any docking parameter: on a published 103-pose benchmark
it moves the reported success rate from 27.7% to 1.9%, on the same coordinates.

`rmsdaudit` does not compute a better RMSD. Use
[DockRMSD](https://doi.org/10.1186/s13321-019-0362-7) or
[spyrmsd](https://doi.org/10.1186/s13321-020-00455-2) for that. What this tool
does is tell you whether the number your pipeline already produced can be
sustained: it recomputes the RMSD under all four pairing regimes and names the
symptom when they disagree.

## Install

```
pip install rmsdaudit
```

From a checkout, with the test suite:

```
pip install -e ".[dev]"
pytest
```

Requires Python 3.10 or later, NumPy and RDKit.

## Use

```
rmsdaudit POSE CRYSTAL --template LIGAND.sdf
```

`POSE` is the docked pose (`.pdbqt` or `.pdb`), `CRYSTAL` the crystallographic
reference ligand (`.pdb`), and the template carries the connectivity of the same
ligand, for example the CCD ideal component. Without a template, symmetry cannot
be corrected and atoms cannot be paired by name, and the tool says so instead of
assuming otherwise.

```
$ rmsdaudit pose.pdbqt crystal.pdb -t ligand.sdf
pose: SUSPECT (auditable RMSD 1.412 A, within the 2.0 A threshold)
  heavy atoms 33, threshold 2.0 A, no superposition
  name+symmetry     1.412 A  pass <- auditable
  name              1.455 A  pass
  order+symmetry    6.909 A  fail  flips the verdict
  order             6.976 A  fail  flips the verdict
  [ORDER_DIFFERS] the pose's atom order is not the crystal's: a pipeline pairing
  atoms by list position compares different atoms
  [VERDICT_DEPENDS_ON_REGIME] at a 2.0 A threshold the outcome depends on how
  atoms are paired
```

Add `--json FILE` for machine-readable output and `--report FILE` for a
self-contained HTML report. Exit status carries the verdict, so a pipeline can
gate on it: `0` trustworthy, `1` suspect, `2` unverified, `3` command failure.

## Verdicts

| verdict | meaning |
| --- | --- |
| `TRUSTWORTHY` | atoms were paired by chemical structure and symmetry was corrected; no regime gives the opposite verdict at this threshold |
| `SUSPECT` | a number could be computed, but a pipeline pairing atoms differently lands on the other side of the threshold |
| `UNVERIFIED` | the auditable correspondence could not be established |

`UNVERIFIED` is a first-class result. It does not assert that a number is wrong:
it asserts that the number cannot be verified. A number computed the wrong way
is worse than no number, so the tool returns no value rather than a plausible
one obtained by a different route.

No superposition is performed. A redocking RMSD measures whether the pose landed
where the ligand sits in the crystal, in the same coordinate frame. Aligning
before measuring would answer a different question and would accept a pose in the
wrong place.

## Validation

Validated against the 103-pose redocking set of Shi and Yuan
([Zenodo 10.5281/zenodo.23590868](https://doi.org/10.5281/zenodo.23590868), MIT),
reproducing the published RMSD values to a median of 0.0025 A and a maximum of
0.0049 A. `tests/validate_benchmark.py` runs that comparison; the unit suite in
`tests/test_rmsdaudit.py` needs no downloads.

## Cite

García Bauza, C. (2026). *rmsdaudit: auditing the atom correspondence behind a redocking RMSD* (version 0.1.0) [software]. doi:10.5281/zenodo.25777106

`CITATION.cff` carries the machine-readable form, which GitHub and Zenodo both read.

## Origin

Extracted from OpenDD and shipped standalone: this package does not depend on
OpenDD.

## Licence

MIT.
