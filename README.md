# rmsdaudit

Audit the atom correspondence behind a redocking RMSD.

A redocking RMSD is computed over pairs of atoms. Choosing the pairs is an
implementation decision that papers almost never state, and one the number
depends on more than on any docking parameter. `rmsdaudit` does not replace the
RMSD calculation: it tells you whether the number your pipeline produced can be
sustained, by recomputing it under all four pairing regimes and naming the
symptom when they disagree.

Verdicts are `TRUSTWORTHY`, `SUSPECT` or `UNVERIFIED`. The unverified state is a
first-class result: it does not assert that a number is wrong, it asserts that
the number cannot be verified.

## Validation

Validated against the 103-pose redocking set of Shi and Yuan
(Zenodo 10.5281/zenodo.23590868, MIT), reproducing the published RMSD values to
a median of 0.0025 A and a maximum of 0.0049 A.

## Origin

Extracted from OpenDD and shipped standalone: this package does not depend on
OpenDD.
