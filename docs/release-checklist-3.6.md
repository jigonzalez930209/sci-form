# Release checklist `3.6.0` — results measured against references

**Status: published on 2026-12-27.** 3.6.0 corrects or replaces the methods whose results did not agree with
measured values or with other programs, and makes the slowest ones faster. Code written for 3.4 and
3.5 compiles and runs without changes. The full list is in the
[changelog](https://github.com/jigonzalez930209/sci-form/blob/main/CHANGELOG.md).

## Frozen scope

| Item | Delivered surface | Evidence |
|---|---|---|
| NMR shifts | Additivity tables for ¹H and ¹³C, measured parents for the other nuclei; solvent, pH and geometry | nmrshiftdb2 compounds kept apart: 0.46 ppm for ¹H, 4.4 ppm for ¹³C |
| Empirical pKa | Hammett and Taft equations, new classes of acids and bases | About 3000 molecules of the IUPAC dataset: median 0.26 to 0.39 in acids, phenols, anilines and amines; 0.75 in aromatic nitrogens; 1.7 in amidines |
| Excited states | Published sTDA; CISD up to 200 000 determinants | PySCF: sTDA 1.15 eV of mean error, CISD 4e-8 Ha |
| Fingerprints and SMILES | ECFP bits of RDKit, strict SMILES | RDKit on 55 455 molecules: 6 differ |
| Raman, VCD and ROA | GFN2-xTB normal modes at their own minimum | Measured fundamentals: 69 cm⁻¹ (82 before) |
| Molecular dynamics | Canonical thermostat, rigid bonds to hydrogen | Fluctuations of the canonical ensemble |
| CIF | Every atom of the unit cell, from the operations or the space-group symbol | spglib: 564 of 564 settings |
| Surface area | Exact, independent of the orientation | Analytic values |

## Compatibility with 3.5

| Surface | What was kept |
|---|---|
| Rust | Every public item of the seven crates of 3.5.0 |
| Python, WASM and CLI | The same functions and arguments; new arguments are optional |

`tests/compat_3_4.rs` uses the 3.4 calls and runs with the rest of the tests.

## What users will notice

- Stored ECFP fingerprints must be computed again, and similarity thresholds reviewed.
- Stored NMR shifts, empirical pKa, sTDA energies, Raman spectra and surface areas change.
- Malformed SMILES that used to be read in part are now errors.
- The temperature of a small molecule fluctuates in constant-temperature dynamics, as it should.

## Gate checks

- [x] Version `3.6.0` in every published package (`scripts/ci/check_versions.sh`), `Cargo.lock` and the README status line.
- [x] `CHANGELOG.md` has a `v3.6.0` section with the behaviour changes.
- [x] `scripts/release-check.sh`: ALL CHECKS PASSED for the release commit.
- [x] `v3.6.0` tagged; every job of the Release workflow succeeded.
- [x] Smoke test from the registries (crates.io, PyPI, npm), on Linux x86_64.

## Known gaps

- Empirical pKa values of amidines and fused diazines are for screening only, and sulfonamides, oximes
  and the N-H acids of purines have no site.
- sTDA has a mean error of 1.15 eV; `compute_stda_with_exchange` equals the TDA.
- Shifts of metals are reliable only for coordination shells close to the measured ones.
