# rmsdaudit

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25845929.svg)](https://doi.org/10.5281/zenodo.25845929)
[![tests](https://github.com/cristiangb/rmsdaudit/actions/workflows/tests.yml/badge.svg)](https://github.com/cristiangb/rmsdaudit/actions/workflows/tests.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

Audit the atom correspondence behind a redocking RMSD.

A redocking RMSD is computed over pairs of atoms, in a coordinate frame. Both
choices are implementation decisions that papers almost never state, and the
number depends on them more than on any docking parameter. On 101 poses of a
published benchmark, measured on identical coordinates, the reported success
rate is 27.7% with the atoms paired by structure in the crystal's frame and
2.0% with them paired by file order.

`rmsdaudit` does not compute a better RMSD. Use
[DockRMSD](https://doi.org/10.1186/s13321-019-0362-7) or
[spyrmsd](https://doi.org/10.1186/s13321-020-00455-2) for that. It does not read
the RMSD your pipeline reported either, and so cannot check it. What it does is
recompute the deviation for one pose under the four pairing and symmetry
conditions, all in the crystal's frame, and name the symptom when they disagree,
so that you can see whether your verdict survives the decision your protocol did
not record.

It never superposes the two structures, deliberately. A fit can only lower the
deviation, since the identity transform is in the space it searches, so it turns
a pose in the wrong pocket into a passing one. If your pipeline calls RDKit's
`GetBestRMS` or `AlignMol` against the crystallographic ligand, that is what it
is doing; `CalcRMS` is the one that leaves the structures where they are.

## Install

Not on PyPI. Install from the repository:

```
pip install git+https://github.com/cristiangb/rmsdaudit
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

Validated against the redocking benchmark of Shi and Yuan
([Zenodo 10.5281/zenodo.23590868](https://doi.org/10.5281/zenodo.23590868), MIT),
which deposits 104 poses. For the 101 it can measure, those with a usable
connectivity template, it reproduces the published RMSD values to a median
difference of 0.0025 A and a maximum of 0.0049 A; the other three are reported
as unverified rather than measured under a subset of the conditions. `tests/validate_benchmark.py` runs that comparison; the unit suite in
`tests/test_rmsdaudit.py` needs no downloads.

## Cite

García Bauza, C. (2026). *rmsdaudit: auditing the atom correspondence behind a redocking RMSD* (version 0.1.1) [software]. doi:10.5281/zenodo.25845929

`CITATION.cff` carries the machine-readable form, which GitHub and Zenodo both read.

## Origin

Extracted from OpenDD and shipped standalone: this package does not depend on
OpenDD.

## Licence

MIT.
