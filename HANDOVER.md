# `sci-form` Engineering Handover

> **Generated:** 2026-12-03  
> **Branch:** `dev` (synced with `origin/dev`)  
> **Latest commits on `dev`:**
> - `b9b2c53` — `docs(validation): document comprehensive library limitations and Round 2 source/algorithm audit`
> - `b2c86d9` — `test(parity): harden parity assertions, fix allene E/Z false positives, NaN validator, and GPU silent fallbacks`
> - `33453ad` — `feat(python): rename to sci-form-rs, add zero-copy NumPy buffer reader, RDKit/ASE interop, and multi-arch wheels (Stage 3 Phase 4)`
> - `aab5303` — `feat(api): add unified Geometry/CoordsRef and eV-default Energy/Length/Gradient units (Stage 3 Phase 3)`
> - `459b82d` — `feat(validation): close validation GAPs and add automated release error report (Stage 3 Phase 2)`
> - `a58e842` — `feat(core): enforce stable vs experimental boundary with experimental-ani gate (Stage 3 Phase 1)`

---

## 1. Current State Summary

### Completed & Verified
1. **Stage 3 (`docs/plan-stage-3.md` Phases 1–4) is 100% complete and pushed to `origin/dev`:**
   - Strict `stable` vs `experimental` boundary (`experimental-ani` opt-in gate, `src/experimental_status.rs`, `docs/guide/stability-matrix.md`).
   - Validation pipeline (`scripts/validation/collect.py --check`, `docs/validation/error-report.md`, `docs/validation/full-matrix.md` split Core/Experimental, CI gate in `.github/workflows/release.yml`).
   - Unified Rust ergonomics (`src/geometry.rs`: `CoordsRef`, `IntoCoordsRef`, `Geometry`; `src/units.rs`: `Energy`, `EnergyUnit`, `Length`, `Gradient` with eV default).
   - Python interoperability (`sci-form-rs` in `crates/python/`, zero-copy `F64ReadBuffer` for `(N, 3)` and `(3N,)` `float64` NumPy arrays in `crates/python/src/buffer.rs` & `coords.rs`, `sci_form.interop.{rdkit,ase}`, `crates/python-shim/` for `sciforma`, multi-arch CI wheel matrix).
2. **Round 1 Audit & Parity Hardening (`b2c86d9`):**
   - Fixed cumulated allene E/Z false positive in `src/stereo.rs` (`find_ez_double_bonds`).
   - Fixed `NaN`-swallowing `validate_gradients` in `src/forcefield/mmff94.rs`.
   - Removed silent CPU fallbacks in `tests/gpu_parity.rs` (`periodic_bloch_assembly_matches_cpu`, `edl_profiles_match_cpu`) via `assemble_periodic_operators_gpu_with_report` (`src/periodic_linear/gpu.rs`), and tightened Vulkan tolerances to `5e-5`.
   - Tightened loose/tautological assertions and removed silent skips across `tests/cross_validation.rs`, `tests/rdkit_parity.rs`, `tests/rdkit_chem_parity.rs`, `tests/mmff94_validation.rs`, `tests/eht_eeq_parity.rs`, `tests/validation_gap_closure.rs`, `scripts/validation/collect.py`, and `crates/python/tests/`.
3. **Round 2 Deep Source/Algorithm Audit (`b9b2c53`) & Waves 1–3 + F103/F105 Closure:**
   - **Wave 1 (`76542d4`):** Fixed `hessian_gpu.rs`, `irc.rs`, `rism.rs`, `raman.rs`, `materials/cell.rs::void_percolates`, `gcmc.rs`, and `nmr/{hose,shifts,coupling}.rs`.
   - **Wave 2 (`baf6159`, `50cf0db`):** Added complex Hermitian `build_bloch_hamiltonian_complex` (`kmesh.rs`), fixed ANI-2x 1008 AEVs & TM-ANI symmetry (`ani/`), updated MLFF/GIAO docs, fixed GPU kernels (`ani_aev_gpu.rs`, `hct_born_gpu.rs`, `alpb_born_gpu.rs`, `mmff94_gpu.rs`, `isosurface.rs`, `marching_cubes.rs`), upgraded ReaxFF (`energy.rs`, `nonbonded.rs`, `analytic.rs`), and implemented Sigalov–Fenley–Onufriev ALPB (`solvation_alpb/`).
   - **Wave 3 (`d1f9840`):** Closed Round 2 test-integrity gaps across `test_smirks_reactions.rs`, `gsm/string.rs` + `alpha_gsm_validation.rs` (un-ignored `F82b`), `alpha_dynamics_conservation.rs`, `reaction_battery.rs`, `beta_mbh_validation.rs`, and `v21_validation.rs` (live `F121` GCMC).
   - **F103 / F105 & Secondary Fixes:** Added UHF `H_core` perturbation (`scf/uhf.rs`), electrostatic QM/MM embedding (`qmmm.rs`, closing `F103`), coupled finite-field polarizability (`raman.rs`, closing `F105`), `stda_gpu.rs` length validation + Vulkan test, acyclic rotatable-bond ring filtering (`ml/descriptors.rs`), and CIF oxidation-state parsing (`materials/cif.rs`).

---

## 2. Remaining Roadmap Items

1. **Remaining 3 Physical/Level-of-Theory GAPs (`F100+`, `docs/validation/error-report.md`):**
   - `F108` / `F117`: Relative `pKa` requires geometry optimization + ZPE/entropy thermo cycle.
   - `F130`: Experimental Raman positions require QM harmonic frequencies instead of UFF.
2. **Stage 4 (`v3.0`, `docs/plan-stage-4.md`) — implemented; see `docs/stage-4-implementation.md`:**
   - **Workstream A:** Cargo workspace (`crates/{core,ff,conformer,qm,spectroscopy,dynamics}` + facade) with a 41.6% fresh-target compile reduction and the `PeriodicBackend` xtalforge boundary trait.
   - **Workstream B:** One-SCC xTB gradient engine (GFN1 fixed-charge Hellmann–Feynman, GFN2 warm one-step SCC), STO multipole derivatives and D4 ATM gradients; 10.86× on N=50.
   - **Workstream C:** `sci-form-core::io` (SDF V2000/V3000, PDB, mmCIF, extXYZ, QCSchema) and SHA-256-verified `.safetensors` / ONNX MLIP loading.
   - **Workstream D:** Typed-array hot paths, 139 KB Brotli `@sci-form/conformer`, browser-thread initialization with graceful fallback.

---

## 2. Setting Up on the New PC

```bash
git clone https://github.com/jigonzalez930209/sci-form.git
cd sci-form
git checkout dev

# 1. Rust toolchain (>= 1.89, see Cargo.toml)
rustup update stable

# 2. Python validation environment (PySCF + NumPy + SciPy + maturin)
python3 -m venv .venv-validation
.venv-validation/bin/pip install --upgrade pip numpy scipy pyscf maturin
# Optional for full RDKit/ASE interop tests:
# .venv-validation/bin/pip install rdkit ase pytest

# 3. Build & install editable sci-form-rs wheel into .venv-validation
VIRTUAL_ENV="$PWD/.venv-validation" .venv-validation/bin/maturin develop \
  --manifest-path crates/python/Cargo.toml --release
```

### Standard Verification Commands
```bash
# Formatting, lint & validation consistency
cargo fmt --check
cargo clippy --all-targets -- -D warnings
python3 scripts/check_feature_parity.py
python3 scripts/validation/collect.py --check
python3 -m unittest scripts/validation/test_collect.py -v

# Rust parity suites
cargo test --release --test cross_validation --test rdkit_parity --test rdkit_chem_parity \
  --test gradient_parity --test mmff94_validation --test eht_eeq_parity --test pyscf_parity \
  --test validation_gap_closure --test validation_gates --test api_ergonomics

# Feature-gated DFT & GPU parity (requires Vulkan/GPU adapter)
cargo test --release --features alpha-dft --test alpha_dft_pyscf --test gradient_parity
SCIFORM_REQUIRE_GPU=1 cargo test --release --features experimental-gpu,alpha-kinetics,alpha-periodic-linear \
  --test gpu_parity -- --nocapture

# Python interop & live PySCF parity
.venv-validation/bin/python -m unittest discover -s crates/python/tests -p "test_*_interop.py" -v
```

---

## 3. Prioritized Backlog for Next Session (from `docs/validation/limitations-and-audit.md`)

### Wave 1 — Critical Mathematical & Physical Bugs in `src/` (P0)
1. **Hessian off-diagonal formula & missing GPU implementation (`src/gpu/hessian_gpu.rs:69-88`)**
   - Currently 100% CPU; `assemble_hessian_from_energies` attempts off-diagonal `H_ij` from 1D `(±i)`, `(±j)` displacements and adds `+ e_ref / h²`.
   - Fix: compute off-diagonals from 4-point central differences of gradients `(g_j(x+h·e_i) - g_j(x-h·e_i)) / (2h)` or true 4-corner energy differences `(E(+i,+j) - E(+i,-j) - E(-i,+j) + E(-i,-j)) / (4h²)`.
2. **IRC TS mode finder (`src/alpha/reaction_dynamics/irc.rs:181-200`)**
   - `compute_ts_mode` uses unshifted power iteration on `-H`, finding the highest-frequency *positive* stretch mode instead of the negative imaginary mode.
   - Fix: use full symmetric eigendecomposition (`nalgebra::SymmetricEigen`) or shifted inverse/Rayleigh-quotient iteration targeting the most negative eigenvalue (`λ < 0`), and fix forward-difference Hessian labeled as central difference (`L127-128`).
3. **3D-RISM OZ equation & FFT scaling (`src/rism.rs:243-256, 378-442`)**
   - Fix `h(k) = c(k) * χ(k)` (linear 3D-RISM solute-solvent OZ, not `c / (1 - χ·Re[c])`), include full complex arithmetic, multiply/divide by voxel volume `ΔV = L³/N`, and test `F107` with non-zero `χ(k)`.
4. **Raman Placzek anisotropy & mass weighting (`src/raman.rs:203-226`)**
   - Replace `(∂γ/∂Q)²` with the true invariant anisotropy `γ'²` computed from the polarizability derivative tensor `∂α_ij/∂Q`, and normalize modes in mass-weighted coordinates `1/√μ_k`.
5. **Porosity periodic percolation (`src/materials/cell.rs:806-849`)**
   - `void_percolates` gives false positives for isolated pockets straddling `ix = 0`. Track unwrapped integer cell offsets `(dx, dy, dz)` in BFS so percolation requires revisiting a site at a non-zero periodic image shift.
6. **GCMC Haar SO(3) rotations & fallback Ewald (`src/gcmc.rs:1343-1474`)**
   - Replace uniform Euler angles in `random_rotation` with Shoemake uniform quaternion sampling; subtract intramolecular Coulomb in fallback `ewald_energy`.
7. **NMR HOSE deduplication, dead `${}^{15}\text{N}$` nitro branch, & unwired HLA (`src/nmr/hose.rs:139-167`, `shifts.rs:777-782`, `coupling.rs:145`)**
   - Replace `BTreeSet` with sorted `Vec` / `BTreeMap` frequency list so `"C/H,H,H,C"` is preserved; reorder `"nitro_N"` condition before `has_double`; wire `hla_coupling` into `predict_j_couplings`.

### Wave 2 — Physics & GPU Module Upgrades (P1)
1. **Periodic complex Hermitian `H(k)` (`src/kmesh.rs:472-486`):** Keep `sin_phase` in `Complex<f64>` Bloch matrices.
2. **Untested/Divergent GPU Kernels (`src/gpu/`):** Fix `ani_aev_gpu.rs` OOB length passing & angular AEVs; fix `hct_born_gpu.rs` WGSL integral; fix `mmff94_gpu.rs` Halgren combination rules, `0.75` 1-4 scaling, and `i32` overflow; wire `marching_cubes_gpu` into `isosurface.rs`; add tests to `tests/gpu_parity.rs`.
3. **ANI-2x / TM-ANI (`src/ani/aev_params.rs`, `ani_tm.rs`):** Fix `default_ani2x_params()` AEV dimension (`1,008` vs `4,032`) and fix `ani_tm.rs` symmetric `(i, j)` pair accumulation + `2^(1-ζ)` factor.
4. **MLFF & ReaxFF (`src/ml/mlff.rs`, `src/forcefield/reaxff/`):** Either implement true AEV-Jacobian + network backprop in `compute_mlff_forces` or correct docstrings; wire `torsion_energy`, `pi`/`pipi` bond orders, and Morse vdW (removing `bo_sigma = 0.3` discontinuity) in ReaxFF.
5. **ALPB Solvation (`src/solvation_alpb/`):** Implement true Sigalov–Fenley–Onufriev electrostatic size `A` & `α·β/A` term, element HCT scales `S_j`, `ΔG_HB`, and `ΔG_shift` to close the `3.14 / 11.66 kcal/mol` gap vs `tblite`.
6. **GIAO NMR (`src/spectroscopy/giao_nmr.rs`):** Label explicitly as empirical/heuristic or implement real London-orbital GIAO integrals + CPHF.

### Wave 3 — Close Remaining Round 2 Test-Integrity Gaps
- Replace frozen JSON tests (`F116, F117, F120, F121, F131, F132` in `tests/v21_validation.rs`) with live `sci_form` calls.
- Make `tests/test_smirks_reactions.rs` assert actual canonical product SMILES (`result.products`).
- Un-ignore and fix `alpha_gsm_validation::f82_ts_matches_ase_neb` (climb/refinement on Müller-Brown).
- Add real NVE energy conservation & Langevin checks to `tests/alpha_dynamics_conservation.rs`.
- Remove silent `Err => skipped` & `NaN => 0.0` in `tests/reaction_battery.rs`.
- Add rigid-block MBH parity vs full Hessian in `tests/beta_mbh_validation.rs`.

---

## 4. Starter Prompt for the New PC

Copy and paste this into your agent session on the new machine:

> Read `HANDOVER.md` and `docs/validation/limitations-and-audit.md` on branch `dev`. Verify the environment with `cargo clippy --all-targets -- -D warnings` and `python3 scripts/validation/collect.py --check`, then execute **Wave 1** (fixing `hessian_gpu.rs`, `irc.rs`, `rism.rs`, `raman.rs`, `cell.rs::void_percolates`, `gcmc.rs`, and `nmr/{hose,shifts,coupling}.rs`) with real parity/unit tests for each fix.
