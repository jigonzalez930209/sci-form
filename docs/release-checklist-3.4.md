# Release checklist `3.4.0` — correctness review

**Status: published on 2026-12-24.** 3.4.0 fixes the errors found by
auditing the calculation algorithms. No public function or type was removed;
several numerical results change because the old ones were wrong. The full list
is in the [changelog](https://github.com/jigonzalez930209/sci-form/blob/main/CHANGELOG.md).

## Frozen scope

| Item | Delivered surface | Evidence |
|---|---|---|
| Corrections | EHT, ReaxFF, CIP, periodic and triclinic cells, thermostats and barostats, HF/DFT/PM3/xTB, GB/ALPB, SMILES perception, MMFF94/UFF, spectroscopy, ML descriptors | One regression test per fix, each reproduced as a failure against `v3.1.0` |
| HF-3c basis | `Hf3cBasis::{Sto3g, Minix}` and `solve_hf3c_with_basis`; STO-3G stays the default | MINIX against PySCF: 2e-7 Ha |
| Born radii | `BornRadiiSet::{Obc2, Cosmo}` and `compute_alpb_solvation_with_radii` | F84 against tblite with its own radii and charges: tolerance 2e-3 kcal/mol (was 5.0) |
| DFT | Genuine Lebedev-Laikov rules (50/302/590), spin-resolved SVWN and PBE | Open-shell energies no longer depend on the molecular orientation |
| Compatibility | The twelve removed `Mmff94AtomType` names and `svwn_spin` stay as deprecated aliases | Alias tests; public signatures compared with `v3.1.0` |

## What users will notice

- Stored EHT gaps, dipoles, MMFF94 energies, GB/ALPB solvation energies and DFT
  energies from 3.3 or earlier must be recomputed.
- Kekulé SMILES come back aromatic, as in RDKit.
- PM3 returns an error for odd electron counts.
- Code that builds `Thermochemistry` or `LiveMolecularSystem` with a literal, or
  matches `ShellType` or `Mmff94AtomType` exhaustively, needs the new field or arm.

## Gate checks

- [x] Version `3.4.0` in every published package (`scripts/ci/check_versions.sh`), `Cargo.lock` and the README status line.
- [x] `CHANGELOG.md` has a `v3.4.0` section with the behaviour changes and known gaps.
- [x] Validation report current: core 125/125 PASS; experimental 40/43 with 3 documented gaps.
- [x] `scripts/release-check.sh`: ALL CHECKS PASSED for the release commit.
- [x] `v3.4.0` tagged; every job of the Release workflow succeeded.
- [x] Smoke test from the registries (crates.io, PyPI, npm), on Linux x86_64.

## Known gaps

- CIP rules 3 to 5 (pseudoasymmetric inositols) are unsupported.
- The three experimental gaps are F108, F117 (relative pKa without a thermodynamic
  cycle) and F130 (Raman positions from UFF frequencies).
