# Release checklist `3.5.0` — ReaxFF, CPM and EHT against references

**Status: published on 2026-12-25.** 3.5.0 replaces three models whose results did not agree
with their references. Code written for 3.4 compiles and runs without changes. The full list
is in the [changelog](https://github.com/jigonzalez930209/sci-form/blob/main/CHANGELOG.md).

## Frozen scope

| Item | Delivered surface | Evidence |
|---|---|---|
| ReaxFF | Full energy expression with the published C/H/O parameters; `ReaxffForceField::from_ffield` for other files | LAMMPS `reaxff` on 67 geometries: 7e-7 kcal/mol, 3e-12 e |
| Constant potential | Gaussian charges, absolute potential scale, `molecular` mode | LAMMPS `electrode/conp`: plate charges within 0.1 % |
| EHT geometry and IR | Charge self-consistent surface with an analytic gradient | Experiment, 12 molecules outside the fit: 1.6 % in bonds, 2.7° in angles; frequencies 16 % |
| Optimisers | `optimize_framework` and `optimize_geometry_eht` stop after ten flat steps | 96 perturbed starts, none fails |

## Compatibility with 3.4

| Surface | What was kept |
|---|---|
| Rust | Every public item of the seven crates of 3.4.0, with the same signature (compared from the rustdoc output of both versions). The old ReaxFF model is deprecated |
| CPM potentials | A negative potential, such as the old default −4.44, is read as the energy of the electron |
| ReaxFF with nitrogen | Python and WASM use the simplified model of 3.4 and say so in `model` |

`tests/compat_3_4.rs` uses the 3.4 calls and runs with the rest of the tests.

## What users will notice

- Stored ReaxFF energies, EEM and CPM charges, EHT optimised geometries and EHT frequencies
  must be computed again.
- Rust code that uses the old ReaxFF types gets deprecation warnings.

## Gate checks

- [x] Version `3.5.0` in every published package (`scripts/ci/check_versions.sh`), `Cargo.lock` and the README status line.
- [x] `CHANGELOG.md` has a `v3.5.0` section with the behaviour changes.
- [x] `scripts/release-check.sh`: ALL CHECKS PASSED for the release commit.
- [x] `v3.5.0` tagged; every job of the Release workflow succeeded.
- [x] Smoke test from the registries (crates.io, PyPI, npm), on Linux x86_64.

## Known gaps

- ReaxFF has no published nitrogen parameters, and its set was fitted for combustion.
- The EHT surface is not validated for metals, and multiple-bond frequencies are about
  30 % low.
- CPM underestimates the polarity of bonds.
