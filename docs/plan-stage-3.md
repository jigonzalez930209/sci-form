# Stage 2 → 3 Operational Blueprint: Consolidation, Focus & Ergonomics

> **Status:** Planning / Organizational phase on branch `dev` (no code changes or tests executed yet).
> **Parent roadmap:** [`docs/maturity-roadmap.md`](./maturity-roadmap.md)

## Progress Checklist

- [x] **Phase 1:** Strict `stable` vs `experimental` boundary (`experimental-ani` gate, 3-tier stability matrix)
- [x] **Phase 2:** Validation GAP closure (`122/129` → `129/129` baseline) & automated release error report
- [ ] **Phase 3:** Unified Rust API ergonomics (`src/geometry.rs` + `src/units.rs` with eV default & user-selectable units)
- [ ] **Phase 4:** Python interoperability (`sci-form-rs` brand, zero-copy NumPy, RDKit/ASE bridges, multi-arch wheels)

## Locked-In Design Decisions

1. **Canonical Energy Unit (`src/units.rs`):** `Energy` stores **eV** internally by default (`Energy::from_ev` / `as_ev()`), while providing explicit conversions (`as_hartree()`, `as_kcal_mol()`, `as_kj_mol()`, `as_cm1()`) and a user-selectable `EnergyUnit::{Ev, Hartree, KcalMol, KjMol}` enum (`energy.in_unit(unit)`) so callers can opt into any unit cleanly.
2. **PyPI Brand Resolution:** Replace `sciforma` with **`sci-form-rs`** (verified available on PyPI; imports remain `import sci_form`), while shipping a lightweight `sciforma` transition shim package that depends on `sci-form-rs` and emits `DeprecationWarning`.
3. **Execution Order on `dev`:** Strictly sequential **Phase 1 → Phase 2 → Phase 3 → Phase 4**, completing and verifying each phase before starting the next.

---

## Phase 1 — Strict `stable` vs `experimental` Boundary

### Current Code Diagnosis
- `src/lib.rs` compiles and exports `pub mod ani` unconditionally in the default build, even though its bundled weights are test weights.
- `Cargo.toml` retains many `alpha-*` / `beta-*` flags as no-op aliases for modules already promoted to core, while `ani` has no feature gate at all.
- `src/experimental_status.rs` already tracks module readiness internally, but this is not surfaced as a clear 3-tier stability matrix in `README.md` or `docs/`.

### Files to Touch & Changes

| File | Action | Planned Changes |
| :--- | :--- | :--- |
| `Cargo.toml` | Modify | Add opt-in `experimental-ani = []` (not in `default`). Audit `alpha-*` / `beta-*` aliases and document which are legacy no-ops vs active gates. |
| `src/lib.rs` | Modify | Gate `pub mod ani;` and root entry points `compute_ani`, `compute_aevs_tm` behind `#[cfg(feature = "experimental-ani")]`. Add a 3-tier **Stability Matrix** (`Stable` / `Beta` / `Experimental`) to the crate-level rustdoc for `docs.rs`. |
| `crates/cli/Cargo.toml`, `crates/python/Cargo.toml`, `crates/wasm/Cargo.toml` | Modify | Propagate `experimental-ani = ["sci-form/experimental-ani"]` and gate ANI wrappers in `crates/python/src/hf_ani_esp.rs`, `crates/wasm/src/`, and `crates/cli/src/`. |
| `src/experimental_status.rs` | Modify | Standardize the ledger into three tiers (`Stable`, `Beta`, `Experimental`) with feature flag, expected accuracy, validation oracle, and valid use cases per module. |
| `docs/guide/stability-matrix.md` | Create | Public stability matrix page synchronized with `src/experimental_status.rs`, linked from `docs/.vitepress/config.mts` and `README.md`. |
| `README.md` | Modify | Add a concise stability summary table (`Stable` / `Beta` / `Experimental`) and link to `stability-matrix`. |
| `scripts/check_feature_parity.py` | Modify | Enforce that `experimental-ani` and all feature flags match across root, CLI, Python, and WASM manifests. |

### Test Design (Phase 1)
1. **Feature-matrix compilation contract (`tests/feature_gate_contract.rs`)**:
   - `cargo check` (default `parallel`): compiles cleanly; verify `ani` symbols are absent from the default public surface.
   - `cargo check --no-default-features`: compiles cleanly without `rayon`.
   - `cargo check --features experimental-ani`: compiles cleanly and exposes `ani` + `compute_ani`.
2. **Cross-surface feature parity (`scripts/check_feature_parity.py`)**:
   - Automated check failing if any feature in root `Cargo.toml` is missing from `crates/{cli,python,wasm}/Cargo.toml`.

---

## Phase 2 — Validation Gap Closure & Automated Release Error Report

### Current Code Diagnosis
`docs/validation/full-matrix.md` currently records **13 `GAP` rows** (0 `FAIL`):
- **7 baseline gaps (v1 / v2.0):**
  - `F44` (`gfn1_gfn2_fixture_provenance` vs `tblite 0.7.0`)
  - `F46` (`d4d3_dispersion_fixture_provenance` vs `dftd4 4.3.0`)
  - `F71` (`bounds_matrix_max_abs` vs RDKit `GetMoleculeBoundsMatrix`)
  - `F82` (`ml_descriptors_vs_rdkit`)
  - `F83` (`canonical_smiles_vs_rdkit`)
  - `F84` (`alpb_solvation_vs_tblite`)
  - `F85` (`variable_cell_stress_vs_ase`)
- **6 v2.x candidate gaps (v2.3):**
  - `F103` (`electrostatic_embedding_total_energy`, 4.2 kcal/mol without MM→QM polarization)
  - `F105` (`coupled_isotropic_polarizability`, 21.3% without coupled CPHF)
  - `F108` / `F117` (`relative_pka_carboxylic_acids` / `pbe0_3_21g`, single-point on unoptimized ETKDG geometries)
  - `F121` (`co2_multisite_empty_box_loading_lj`, 0.207 relative error vs ideal gas)
  - `F130` (`raman_positions_vs_experiment`, MAE 82.3 cm⁻¹ without harmonic scaling)

### Files to Touch & Changes

| File | Action | Planned Changes |
| :--- | :--- | :--- |
| `scripts/validation/collect.py` | Modify | Extend the aggregator to compute per-method and per-chemical-family metrics: `MAE`, `RMSE`, `Max Error`, `Convergence Rate (%)`, and `PASS / GAP / FAIL` counts. |
| `docs/validation/error-report.md` | Create (auto-generated) | Release-time quantitative error report generated by `collect.py`, registered in `docs/.vitepress/config.mts`. |
| `src/distgeom/bounds.rs`, `src/ml/`, `src/canonical_smiles.rs`, `src/solvation_alpb/`, `src/periodic.rs` | Modify (targeted) | Resolve implementation discrepancies for `F71`, `F82`, `F83`, `F84`, `F85`, and regenerate provenance fixtures for `F44`, `F46` via the oracle scripts (or explicitly document physical model boundaries where definitions intentionally differ). |
| `docs/validation/full-matrix.md`, `docs/validation/scientific-validation.md` | Modify | Regenerate after closing the 7 baseline gaps and clearly separate **Core (`Stable`)** validation from **Experimental (`alpha-v2`)** validation. |
| `.github/workflows/release.yml` | Modify | Add a release gate ensuring `docs/validation/error-report.md` is up to date and `FAIL == 0`. |

### Test Design (Phase 2)
1. **Gap-closure regression suite (`tests/validation_gap_closure.rs`)**:
   - `test_f71_bounds_matrix_matches_rdkit_within_tol`
   - `test_f82_ml_descriptors_match_rdkit`
   - `test_f83_canonical_smiles_roundtrip_and_rdkit_parity`
   - `test_f84_alpb_solvation_vs_tblite`
   - `test_f85_variable_cell_stress_finite_diff_and_ase`
2. **Report generator unit test (`scripts/validation/test_collect.py`)**:
   - Feeds synthetic `PASS`/`GAP`/`FAIL` validation JSON and asserts exact `MAE`, `RMSE`, `max_error`, `convergence_rate`, and deterministic Markdown rendering.

---

## Phase 3 — Unified Rust API Ergonomics (Coordinates & Units)

### Current Code Diagnosis
- `src/lib.rs` currently mixes **16 root `pub fn`s** taking flat `&[f64]` (`compute_rmsd`, `compute_uff_energy`, `compute_mmff94_energy`, `compute_md_trajectory`, etc.) with **46 root `pub fn`s** taking `&[[f64; 3]]` (`compute_population`, `compute_dipole`, `compute_esp`, `compute_dos`, `compute_pm3`, `compute_xtb`, etc.).
- `src/lib.rs` explicitly warns *"Units are not uniform across the crate"* (`kcal/mol`, `eV`, `Hartree`).
- **Stage 3 → 4 forward compatibility:** `src/geometry.rs` and `src/units.rs` will be written with zero dependencies on QM/FF modules so they move directly into `sci-form-core` in `v3.0` with zero rework.

### Files to Touch & Changes

| File | Action | Planned Changes |
| :--- | :--- | :--- |
| `src/geometry.rs` | Create | Zero-cost coordinate abstraction:<br>- `pub enum CoordsRef<'a> { Flat(&'a [f64]), Triples(&'a [[f64; 3]]) }`<br>- `pub trait IntoCoordsRef<'a> { fn into_coords_ref(self) -> CoordsRef<'a>; }`<br>- Impls for `&'a [f64]`, `&'a Vec<f64>`, `&'a [[f64; 3]]`, `&'a Vec<[f64; 3]>`, `CoordsRef<'a>`.<br>- Validation helpers: `n_atoms() -> Result<usize, SciFormError>` (checks `len % 3 == 0` and finiteness), `as_triples() -> Cow<'a, [[f64; 3]]>`, `as_flat() -> Cow<'a, [f64]>`.<br>- `pub struct Geometry { pub elements: Vec<u8>, pub coords: Vec<[f64; 3]> }` with `from_flat`, `from_triples`, `from_conformer(&ConformerResult)`. |
| `src/units.rs` | Create | Typed physical quantities with **eV** internal default:<br>- `pub enum EnergyUnit { Ev, Hartree, KcalMol, KjMol }`<br>- `pub struct Energy(f64)` (backed by eV) with `from_ev`, `from_hartree`, `from_kcal_mol`, `from_kj_mol`, `as_ev()`, `as_hartree()`, `as_kcal_mol()`, `as_kj_mol()`, `as_cm1()`, and `in_unit(EnergyUnit) -> f64`.<br>- `pub struct Length(f64)` (`from_angstrom`, `from_bohr`, `as_angstrom()`, `as_bohr()`).<br>- `pub struct Gradient(Vec<[f64; 3]>)` (`as_ev_per_angstrom()`, `as_hartree_per_bohr()`, `as_kcal_mol_per_angstrom()`).<br>- Centralized CODATA constants (`HARTREE_TO_EV`, `KCAL_MOL_TO_EV`, `BOHR_TO_ANGSTROM`). |
| `src/lib.rs` | Modify | Export `geometry` and `units` (`CoordsRef`, `Geometry`, `IntoCoordsRef`, `Energy`, `EnergyUnit`, `Length`, `Gradient`). Add `.energy() -> Energy` convenience accessors on `UffEnergyResult`, `Mmff94EnergyResult`, `Pm3Result`, `XtbResult`, `Hf3cResult`, and accept `impl IntoCoordsRef<'_>` (or non-breaking `*_geom` helpers where type inference on `&vec![]` would otherwise break). Update the crate-level units table. |
| `docs/api/rust.md`, `docs/guide/rust.md` | Modify | Document `Geometry`, `CoordsRef`, `Energy`, and `EnergyUnit` with concise examples. |

### Test Design (Phase 3)
1. **Coordinate ergonomics (`tests/api_ergonomics.rs`)**:
   - Bit-identical outputs when calling `compute_uff_energy`, `compute_mmff94_energy`, `compute_population`, `compute_xtb`, and `compute_pm3` with flat `&[f64]` vs `&[[f64; 3]]`.
   - Deterministic `SciFormError` on `flat.len() % 3 != 0`, `NaN`/`Inf` coordinates, and `elements.len() != n_atoms`.
2. **Unit conversions (`src/units.rs` unit tests + `tests/api_ergonomics.rs`)**:
   - Round-trip `eV ↔ Hartree ↔ kcal/mol ↔ kJ/mol` within `< 1e-12`.
   - CODATA constant checks (`1 Ha = 27.211386245988 eV`, `1 Bohr = 0.529177210903 Å`).
   - `.energy().in_unit(...)` consistency across UFF, MMFF94, PM3, xTB, and HF-3c results.

---

## Phase 4 — Python Interoperability, Brand Resolution (`sci-form-rs`) & Multi-Arch Wheels

### Current Code Diagnosis
- `crates/python/pyproject.toml` publishes as `sciforma` (colliding with Microsoft `SciForma`).
- `crates/python/src/buffer.rs` implements `F64Buffer::writable_f64` for `abi3-py38`, but lacks read-only buffer views (`numpy.ndarray` 1D/2D input) and RDKit/ASE adapters.
- `.github/workflows/release.yml` and `publish-pypi.yml` currently build wheels only for `[ubuntu-latest, macos-latest, windows-latest]`, missing `manylinux aarch64` and `macos x86_64`.

### Files to Touch & Changes

| File | Action | Planned Changes |
| :--- | :--- | :--- |
| `crates/python/src/buffer.rs` | Modify | Add `F64ReadBuffer` (accepts 1D `(3N,)` and 2D `(N, 3)` C-contiguous `float64` buffers such as `numpy.ndarray`, `array.array`, `memoryview`) and `U8ReadBuffer` / `I64ReadBuffer` for `elements`. |
| `crates/python/src/coords.rs` | Create | `extract_coords(obj)` and `extract_coords_flat(obj)` trying zero-copy `F64ReadBuffer` first and falling back to Python sequences (`list[float]` / `list[list[float]]`). |
| `crates/python/pyproject.toml` | Modify | Rename package to `name = "sci-form-rs"` and configure `python-source = "python"` in `[tool.maturin]`. |
| `crates/python-shim/` | Create | Minimal transition package `sciforma` depending on `sci-form-rs` and emitting `DeprecationWarning` on import. |
| `crates/python/python/sci_form/__init__.py` | Create | Re-exports the native extension module and exposes `sci_form.interop` (`from_rdkit_mol`, `to_rdkit_mol`, `from_ase_atoms`, `to_ase_atoms`, `SciFormCalculator`). |
| `crates/python/python/sci_form/interop/rdkit.py` | Create | `from_rdkit_mol(mol, conf_id=-1)` and `to_rdkit_mol(smiles_or_mol, coords)` with lazy `rdkit` import and clear error if missing. |
| `crates/python/python/sci_form/interop/ase.py` | Create | `from_ase_atoms(atoms)`, `to_ase_atoms(elements, coords, cell=None, pbc=False)`, and `SciFormCalculator(ase.calculators.calculator.Calculator)` supporting `uff`, `mmff94`, `pm3`, `gfn0`, `gfn1`, `gfn2` with `implemented_properties = ["energy", "forces", "charges", "dipole"]` returning **eV** and **eV/Å**. |
| `.github/workflows/release.yml`, `.github/workflows/publish-pypi.yml` | Modify | Expand wheel matrix to Linux `x86_64` (`manylinux`), Linux `aarch64` (`manylinux`), macOS `arm64`, macOS `x86_64`, and Windows `x86_64`, plus a post-build `pip install dist/*.whl` smoke test. |
| `docs/guide/python.md`, `docs/api/python.md` | Modify | Document `pip install sci-form-rs` and `< 10`-line examples with NumPy, RDKit, and ASE (`BFGS(atoms).run()`). |

### Test Design (Phase 4)
1. **NumPy buffer tests (`crates/python/tests/test_numpy_interop.py`)**:
   - Pass `(N, 3)` and `(3N,)` C-contiguous `float64` `np.ndarray` to `compute_uff_energy`, `compute_mmff94_energy`, `compute_xtb`, `compute_pm3`, `compute_esp_grid`.
   - Assert non-contiguous slices (`arr[::2]`), wrong dtypes (`float32`), or read-only targets raise `ValueError` cleanly.
   - Assert `embed_coords_into` and `compute_esp_grid_into` mutate caller buffers in-place (`arr.ctypes.data` unchanged).
2. **RDKit bridge tests (`crates/python/tests/test_rdkit_interop.py`)**:
   - Guarded by `pytest.importorskip("rdkit")`.
   - Round-trip `SMILES → sci_form.embed → to_rdkit_mol → from_rdkit_mol` with RMSD `< 1e-12 Å`.
3. **ASE calculator tests (`crates/python/tests/test_ase_interop.py`)**:
   - Guarded by `pytest.importorskip("ase")`.
   - Verify `SciFormCalculator(method="gfn2")` and `SciFormCalculator(method="uff")` forces against finite-difference `get_potential_energy()` (`max |F_calc - F_fd| < 1e-3 eV/Å`) and run 5 steps of `ase.optimize.BFGS` asserting monotonic energy decrease.
