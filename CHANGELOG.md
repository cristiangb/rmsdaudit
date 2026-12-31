# Changelog

## 0.1.1

### Fixed

- `ORDER_DIFFERS` no longer fires when the pose and the crystal list the same
  atoms in the same order under different naming conventions.

  The finding decided whether the two files agreed on atom order by comparing
  their atom-name sequences as strings. A deposited crystal and a pose built
  from a connectivity template routinely disagree on naming, `CAG` against
  `C1`, while listing every atom in the same position, and those cases were
  reported as a difference in order that did not exist. Pairing by list
  position is correct for such a pair, so the finding was claiming a defect
  where there was none.

  The question is now decided by the permutation taking the reference's atom
  order to the pose's, which `correspondence.pairing_permutation` makes
  explicit and which `measure` already relied on implicitly. The finding is
  emitted when that permutation is not the identity, and is withheld where the
  correspondence cannot be established at all, since the order cannot be
  decided there.

  Measured effect on the Shi and Yuan redocking benchmark
  (doi:10.5281/zenodo.23590868): `ORDER_DIFFERS` drops from 101 poses to 97.
  The four that no longer carry it are 4L1X, 5HRX, 5MA0 and 7GPW, each with the
  identity permutation. In the first three the two pairings return the same
  RMSD to six decimal places, which is what exposed the defect; 5MA0 has
  non-trivial symmetry, so its regimes differ for that reason while its atom
  order does not.

  No RMSD, success rate or verdict changes. The benchmark still reproduces the
  published values to a median of 0.0025 A and a maximum of 0.0049 A, with
  28/101, 24/101, 3/101 and 2/101 under the four regimes and 75 trustworthy,
  26 suspect and 3 unverified.

### Changed

- The README said the tool tells you whether the RMSD your pipeline already
  produced can be sustained. It never receives that number and cannot check
  it; it recomputes the deviation itself under the four crystal-frame
  conditions. The claim is gone.

- The README now states that the tool never superposes the two structures, and
  why: a fit minimises over a space containing the identity transform, so it
  can only lower the deviation and will accept a pose in the wrong pocket. The
  three RDKit functions an analyst chooses between are named.

- Benchmark figures in the README were quoted over the deposit's own
  denominator, 103 poses and 1.9%. They now use the 101 the tool measures and
  the 2.0% it reports, and the validation section explains the three
  denominators in circulation.

- The install section promised a PyPI package that does not exist. It now
  installs from the repository.

### Added

- `pairing_permutation` and `is_identity` in `rmsdaudit.correspondence`, both
  exported from the package, so callers can ask directly whether two files list
  their atoms in the same order.
- `audit_pose` now rejects a crystal whose heavy-atom count disagrees with the
  reference built from it, rather than accepting it as an unused argument.
- Three tests covering the fix: identical order under different names must not
  be flagged, a genuinely reordered pose must be, and nothing is claimed about
  order when no correspondence can be established.

## 0.1.0

First release.
