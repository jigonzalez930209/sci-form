# sci-form API Surface Map

This is a compact map of the major public surfaces. For exact signatures and current field names, read the source before editing.

---

## Production APIs (always available)

### Geometry and topology

- `embed` → ConformerResult
- `embed_batch` → Vec<ConformerResult>
- `parse` → {num_atoms, num_bonds, ...}
- `compute_rmsd` → f64

### Charges, surface, population, and electrostatics

- `compute_charges` → ChargeResult
- `compute_charges_configured` → ChargeResult
- `compute_sasa` → SasaResult
- `compute_population` → PopulationResult
- `compute_dipole` → DipoleResult
- `compute_esp` → EspGrid (JSON or typed grid)
- `compute_dos` → DosResult

### Force fields and alignment

- `compute_uff_energy` → f64 (kcal/mol)
- `compute_mmff94_energy` → f64 (kcal/mol)

### Semi-empirical and tight-binding

- `compute_pm3` → Pm3Result (energies, charges, orbital_energies)
- `compute_xtb` → XtbResult (GFN0)
- `solve_gfn1` → Gfn1Result (GFN1 + D3)
- `solve_gfn2` → Gfn2Result (GFN2 + D4 + XB)

### EHT and related electronic structure

- `eht_calculate` → EhtResult (Hamiltonian, overlap, orbital energies)
- `eht_orbital_mesh` → OrbitalMesh (vertices, normals, isosurface)
- `eht_orbital_grid_typed` → Float32Array (zero-copy from WASM)
- `compute_esp_grid_typed` → Float64Array (zero-copy from WASM)
- `compute_esp_grid_info` → {origin, spacing, dims}
- `compute_dos_multimethod` → DosResult (method-agnostic)
- `compute_eht_gradient` → EhtGradient (forces)
- `optimize_geometry_eht` → EhtOptResult (optimized positions, energy history)
- `compute_band_structure` → BandStructure (k-points, bands, Fermi level)

### Ab initio and excited states

- `solve_hf3c` → Hf3cResult (energies, D3/gCP/SRB corrections, optional CISD)
- `compute_cisd` → CisdResult (excited states, oscillator strengths)

### ANI potentials

- `compute_ani` → AniResult (energy, forces, atomic energies from ML net)
- `compute_aevs_tm` → Vec<Vec<f64>> (ANI-TM atomic environment vectors, 24 elements)

### ML descriptors and models

- `compute_ml_descriptors` → MolecularDescriptors (MW, Wiener, Balaban, FSP3, ...)
- `predict_ml_properties` → MlPropertyResult (LogP, MR, solubility, Lipinski, druglikeness)
- `compute_whim` → WhimDescriptors (eigenvalues, spread, anisotropy with mass/volume/EN weighting)
- `compute_rdf` → RdfDescriptors (radial distribution functions)
- `compute_getaway` → GetawayDescriptors (GETAWAY leverage, autocorrelation, information content)
- `train_random_forest` → RandomForest (regressor with variance predictions)
- `train_gradient_boosting` → GradientBoosting (regressor)

### Stereochemistry and reactivity

- `analyze_stereo` → StereoAnalysis (R/S priorities, E/Z, helical, atropisomeric)
- `compute_frontier_descriptors` → FrontierDescriptors (HOMO/LUMO atom contributions, dual descriptor)
- `compute_fukui_descriptors` → FukuiDescriptors (condensed Fukui indices for reactivity)
- `compute_reactivity_ranking` → ReactivityRanking (nucleophilic, electrophilic, radical attack sites)
- `compute_empirical_pka` → EmpiricalPkaResult (predicted acidic/basic sites)

### Spectroscopy

- `compute_stda_uvvis` → StdaUvVisSpectrum (broadened UV-Vis, peaks)
- `compute_vibrational_analysis` → VibrationalAnalysis (frequencies, modes, ZPVE, thermochemistry)
- `compute_ir_spectrum` → IrSpectrum (broadened IR, peaks with functional group assignment)
- `assign_peaks` → PeakAssignment (C=O, O-H, N-H, etc.)
- `compute_ensemble_j_couplings` → Vec<JCoupling> (Karplus ensemble-averaged)
- `predict_nmr_shifts` → NmrShiftResult (predicted ¹H, ¹³C, ¹⁹F, etc.)
- `predict_nmr_couplings` → Vec<JCoupling> (predicted ²J, ³J, etc.)
- `compute_nmr_spectrum` → NmrSpectrum (broadened NMR axis, peaks)

### Solvation

- `compute_nonpolar_solvation` → Result<NonPolarSolvation> (SASA-based energy, kcal/mol)
- `compute_gb_solvation` → Result<GbSolvation> (electrostatic + non-polar, kcal/mol)

### Rings, fingerprints, and clustering

- `compute_sssr` → SssrResult (smallest set of smallest rings, aromatic flags)
- `compute_ecfp` → ECFPFingerprint (Morgan fingerprint, sparse or dense)
- `compute_tanimoto` → f64 (0.0 to 1.0 similarity)
- `butina_cluster` → ClusterResult (centroid indices, cluster assignments)
- `compute_rmsd_matrix` → Vec<Vec<f64>> (all-pairs RMSD)
- `filter_diverse` → Vec<usize> (Butina diversity filtering)

### Materials and periodic systems

- `create_unit_cell` → UnitCell (a, b, c, α, β, γ)
- `assemble_framework` → CrystalStructure (MOF assembly from SBUs)
- `space_group_by_number` → Option<SpaceGroup> (1–230 ITC groups)
- `space_group_by_symbol` → Option<SpaceGroup> ("Fm-3m", etc.)
- `build_periodic_molecule` → PeriodicMolecule (fractional coords with PBC)
- `detect_hapticity` → HapticityAnalysis (metal-ligand interactions, metallocene flag)
- `optimize_framework` → FrameworkOptResult (BFGS/steepest descent with PBC)

### Reactions and transport

- `parse_smirks` → SmirksTransform (atom-mapped pattern)
- `apply_smirks` → SmirksResult (products from reaction template)
- `pack_conformers` → Arrow RecordBatch (columnar format for batch transport)
- `split_worker_tasks` → Vec<{smiles, seed}> (work split across N workers)
- `estimate_workers` → usize (recommended thread count)

---

## Alpha Module APIs (`alpha-*` feature gates)

### A1 — DFT (`alpha-dft`)

- Rust: `dft::ks_fock::solve_ks_dft(elements, positions, config)` → `DftResult`; validates geometry, `Z=1..=118`, SCF controls, charge/multiplicity and basis
- Python: `sci_form.alpha.alpha_compute_dft(elements, coords, method="pbe")` (deprecated alias `dft_calculate`); validates 3N coordinates and atomic numbers
- WASM: `alpha_compute_dft(elements_json, coords_json, method)`; parser validates 3N and the core validates Z/SCF inputs
- Methods: SVWN/LDA, PBE/GGA, plus PBE0 when `alpha-dft-hybrid` is built
- Returns: total energy (Ha and eV), electronic/nuclear/xc/Coulomb terms, HOMO/LUMO/gap, convergence, iterations, basis/electron/grid counts, alpha/beta occupations, unrestricted flag, method, Mulliken charges, orbital energies, dense density/coefficients

### A2 — ReaxFF (`alpha-reaxff`)

- Rust: `forcefield::reaxff::compute_reaxff_energy_and_gradient(positions_flat, elements, &ReaxffForceField::cho())` → `(ReaxffTerms, gradient_flat)`; `ReaxffParams` and `compute_reaxff_gradient` are the deprecated simplified model of 3.4; validates 3N/finite geometry and element coverage
- Python: `sci_form.alpha.alpha_compute_reaxff_gradient(elements, coords)` (alias `reaxff_gradient`) → `ReaxffGradientResult(energy_kcal_mol, gradient)`; `alpha_compute_reaxff_energy` returns `bonded`, `coulomb`, `van_der_waals`, `total`, `terms` (by name), `charges` and `model`; with nitrogen it uses the simplified model and warns
- WASM: `alpha_compute_reaxff_gradient(elements_json, coords_json)` → `{energy_kcal_mol, gradient}`; `alpha_compute_reaxff_energy` returns `{bonded, coulomb, van_der_waals, total, terms, charges, model}`; `alpha_compute_eem_charges` returns `{charges, total_charge}`.
- Gradient/energy reject elements outside H/C/N/O; EEM has specific H/C/N/O parameters and a generic fallback for other valid Z.
- EEM validates 3N finite coordinates, non-empty geometry, `Z=1..=118`, and finite parameters; the binding fixes total charge at 0.
  - **Parallelized** (with `features = ["parallel"]`): each coordinate displacement independent
  - Binding helpers expose energy breakdown `{ bonded, coulomb, van_der_waals, total }` and EEM charges

### A3 — MLFF (`alpha-mlff`)

- Rust: `mlff::compute_aevs_checked(elements, positions, params)` → `Result<Vec<Aev>, String>`; unchecked `compute_aevs` remains for internal callers
- Rust: `mlff::compute_mlff(elements, positions, config)` → `MlffResult`; validates AEV params, element coverage, network dimensions/finiteness and outputs
- Python: `alpha_compute_aevs(elements, coords, radial_cutoff=5.2, angular_cutoff=3.5)` and `alpha_compute_mlff(elements, coords, config_dict)`
- WASM: `alpha_compute_aevs(elements_json, coords_json, params_json)`, `alpha_compute_mlff(elements_json, coords_json, config_json)`
  - AEV payload `{n_atoms, aev_length, aevs}`; default is 320 values/atom
  - MLFF forces are nested `[n_atoms][3]` in WASM and flat `3N` in Python
  - **Parallelized** (with `features = ["parallel"]`): outer atom loop via rayon

### A4 — Obara-Saika (`alpha-obara-saika`)

- Rust: `boys_function_checked`, `eri_ssss_checked`, `schwarz_bound_checked` and `ShellPairData::new_checked`; unchecked variants remain for internal callers
- Python: `alpha_boys_function(n, x)`, `alpha_eri_ssss(...)`, `alpha_schwarz_bound(...)`; invalid inputs raise `ValueError`
- WASM: `alpha_boys_function`, `alpha_eri_ssss`, `alpha_schwarz_bound`; invalid inputs return `{error}`
- Units: exponents Bohr⁻², centers Bohr, ERI Hartree, Schwarz √Hartree; the bindings do **not** convert Å
- Boys limit: `n <= 10000`, `x` finite ≥ 0; shell exponents finite > 0 and centers finite

### A5 — CGA (`alpha-cga`)

- Rust: `dihedral_motor_checked`, `apply_motor_to_subtree_checked`; `refine_torsion_cga` is a 2π scan returning snapshots
- Python: `alpha_rotate_dihedral_cga(coords, subtree, axis_a, axis_b, angle_rad)` → flat coords; `alpha_refine_torsion_cga(elements, coords, bonds, torsion, target_rad)` → flat coords targeting the dihedral
- WASM: `alpha_rotate_dihedral_cga(...)` and `alpha_refine_torsion_cga(...)` → `{coords}`; invalid inputs return `{error}`
- Coordinates Å, angles radians; mirror dihedral convention: positive motor angle decreases the dihedral
- Validation: finite coordinates/axes/angles, distinct axis points, in-range subtree/torsion/bond indices, SMILES/element count match

### A6 — GSM (`alpha-gsm`)

- Rust: `interpolate_node_checked`, `GsmConfig::validate`, `find_transition_state_with_backend`; unchecked `interpolate_node` remains
- Python: `alpha_gsm_interpolate`, `alpha_gsm_backend_plan`, `alpha_gsm_compare_backends`, `alpha_gsm_find_ts(smiles, reactant, product, n_nodes=9, method="uff")`
- WASM: `alpha_gsm_interpolate` → `{coords}`; `alpha_gsm_backend_plan`; `alpha_gsm_compare_backends`; `alpha_gsm_find_ts` (UFF) and `alpha_gsm_find_ts_with_method`
- `GsmResult` fields: backend, ts_coords/energy, activation_energy, reverse_barrier, path_energies/coords, ts_node_index, n_nodes, energy_evaluations
- Validation: endpoints 3N/matching/finite, `t ∈ [0,1]`, `max_nodes >= 3`, positive `step_size`/`fd_step`, non-negative `grad_tol`, `max_iter >= 1`
- Endpoints must be minimized; raw ETKDG geometries can give non-physical barriers

### A7 — SDR (`alpha-sdr`)

- Rust: `sdr_embed_checked(n_atoms, distance_pairs, config)` → `Result<SdrResult, String>`; unchecked `sdr_embed` remains
- Python: `alpha_sdr_embed(distance_pairs, n_atoms, max_iterations=500, tolerance=1e-6)`; invalid input raises `ValueError`
- WASM: `alpha_sdr_embed(distance_pairs_json, n_atoms, config_json)` → `{coords, num_atoms, convergence{...}, max_distance_error, retries_avoided}`; partial config uses defaults
- Input: `(i, j, d_ij)` triples in Å; indices must be in range and distinct, distances finite and > 0
- Validation: `max_iter >= 1`, `tol > 0`, `svt_tau >= 0`, `svt_decay ∈ (0,1]`

### A8 & A9 — Dynamics-Live & IMD (`alpha-dynamics-live`, `alpha-imd`)

- WASM exposes `LiveSimulation` from `crates/wasm/src/dynamics_live.rs`
- Core Rust implementation lives under `dynamics_live/` with IMD steering support
- Use the alpha docs for the full interactive API because this surface is class-based rather than a single free function

---

## Beta Module APIs (`beta-*` feature gates)

### B1 — KPM (`beta-kpm`)

- Rust: `beta::kpm::compute_kpm_dos(h, config, e_min, e_max, n_points)` → `KpmDosResult`
- Python: `kpm_dos(elements, coords, order=100, temperature=0.0)`
- WASM: `beta_compute_kpm_dos(elements_json, coords_json, config_json)`
  - **Parallelized** (with `features = ["parallel"]`): random probe vectors via rayon
  - O(N) scaling for sparse matrices, stochastic trace estimation
- Rust: `beta::kpm::compute_kpm_mulliken(h, s, n_electrons, z_per_site, config)` for
  one-orbital-per-atom models; `compute_kpm_mulliken_atoms(h, s, n_electrons,
  z_per_atom, orbital_atom, config)` for EHT bases (valence Z, atom aggregation)
- Python/WASM build EHT internally before running KPM helper functions

### B2 — MBH (`beta-mbh`)

- `beta::mbh::compute_mbh_frequencies_checked(elements, positions, rings, energy_fn, config)` → `Result<MbhResult, String>`
  - `energy_fn: Fn(&[f64]) -> Result<f64, String>`; validates 3N geometry, elements, `fd_step`, rings and finite energies
  - Returns `frequencies_cm⁻¹`, `n_blocks`, `n_flexible`, `n_dof_reduced`, `n_dof_full`, `speedup`
- `compute_mbh_frequencies` is the legacy non-fallible variant (empty result on invalid input)
- Python: `beta_compute_mbh_frequencies(elements, coords, smiles, fd_step=0.005)`
- WASM: `beta_compute_mbh_frequencies(elements_json, coords_json, smiles)` (fixed 0.005 Å step)
- Fused rings merge into one block; rings >8 atoms and non-ring atoms stay flexible

### B3 — RandNLA (`beta-randnla`)

- Rust: `beta::rand_nla::solve_eht_randnla(h, overlap, config)` → `(eigenvalues, eigenvectors, info)`; `solve_eht_randnla_checked` validates matrices/config and output finiteness
- Python: `beta_solve_eht_randnla(elements, coords, sketch_size=None, max_error=0.001)` (full spectrum; exact fallback when residual > max_error)
- WASM: `beta_solve_eht_randnla(elements_json, coords_json, config_json)`; partial config JSON uses serde defaults
- Includes `residual_error` and `used_fallback`; the full-spectrum path still diagonalizes the transformed N×N Hamiltonian, while `solve_eht_randnla_lowrank` avoids it

### B4 — Riemannian (`beta-riemannian`)

- `psd_distance_checked(A, B)` → `Result<f64, String>`; **Frobenius proxy**, not the affine-invariant geodesic
- `psd_projection_checked(M)` → `Result<Matrix, String>`; requires a non-empty square finite symmetric matrix
- Unchecked `psd_distance`/`psd_projection` remain for internal callers
- WASM: `beta_psd_distance(a_json, b_json, dim)`, `beta_psd_projection(matrix_json, dim)`; `dim=0`, non-finite/mismatched/asymmetric inputs are errors
- No Python binding for these two functions

### B5 — CPM (`beta-cpm`)

- Rust: `beta::cpm::compute_cpm_charges_checked(elements, positions, config)` → `Result<CpmResult, String>`; unchecked `compute_cpm_charges` remains for internal callers
- Python: `beta_compute_cpm_charges(elements, coords, potential=4.44)`; canonical `compute_cpm_charges(elements, coords, mu_ev=4.44, dielectric=78.5, molecular=False)`
- WASM: `beta_compute_cpm_charges(elements_json, coords_json, potential)`; canonical `compute_cpm_charges(elements_json, coords_json, mu_ev, dielectric, molecular?)`
  - Fields: charges, total_charge, grand_potential (legacy `energy`), electrostatic_energy, mu_ev, iterations, converged
  - Fixed-potential CPM; total charge is not constrained to zero. `mu` is the absolute electrode potential (SHE 4.44); a negative value is read as the electron energy (-4.44 = 4.44)
  - `molecular`: neutral between the PM3 HOMO and LUMO (`cpm_molecular`); own levels with `cpm::compute_cpm_charges_in_window`

---

## Surface-specific notes

### Rust

- Returns native structs and result types: `Result<T, String>` for errors.
- Coordinates always flat: `Vec<f64>` or slices `&[f64]`.
- Parallel execution activated by `features = ["parallel"]` in `Cargo.toml` used at build time.
- Alpha algorithms are split between feature-gated top-level modules (`dft`, `mlff`, `dynamics_live`, `forcefield::reaxff`) and `alpha::*` research namespaces (`cga`, `gsm`, `sdr`).

### Python (PyO3 0.22)

- Returns PyO3 wrapper objects with attribute access (`.property`).
- Submodule imports: `from sci_form.alpha import ...`, `from sci_form.beta import ...`.
- Errors raised as `PyRuntimeError` for `Result<_, String>` mappings.

### WASM (wasm-bindgen)

- Structured inputs/outputs use JSON strings: `JSON.stringify(...)`, `JSON.parse(...)`.
- Performance-critical paths use typed arrays: `Float64Array`, `Float32Array` (zero-copy from WASM memory).
- Subpath imports: `import {...} from 'sci-form-wasm/alpha'`, `import {...} from 'sci-form-wasm/beta'`.
- All functions have generated TypeScript declarations (`.d.ts` files).

### CLI

- Subcommands mirror Rust APIs: `sci-form embed CCO --seed 42 --format xyz`.
- Alpha/beta commands available when library compiled with features.
- JSON output by default; format flags (`--format xyz|sdf|json`) where applicable.

---

## Feature gate reference

| Feature | What it enables | Modules |
|---------|-----------------|---------|
| `parallel` | rayon multithreading in compute-intensive loops | AEV, KPM probes |
| `experimental-gpu` | wgpu-based GPU acceleration (CPU fallback) | MMFF94 nonbonded, experimental AEV offload |
| `alpha-dft` | Kohn-Sham DFT solver (requires Obara-Saika) | A1 |
| `alpha-reaxff` | ReaxFF force field + EEM charges | A2 |
| `alpha-mlff` | Neural FF with AEVs | A3 |
| `alpha-obara-saika` | ERI engine, Boys function, Schwarz bounds | A4 |
| `alpha-cga` | Conformal GA motor rotations | A5 |
| `alpha-gsm` | Growing String Method | A6 |
| `alpha-sdr` | SDP-based embedding | A7 |
| `alpha-dynamics-live` | Interactive MD (required by IMD) | A8 |
| `alpha-imd` | IMD wire protocol (includes A8) | A9 |
| `beta-kpm` | Chebyshev polynomial DOS | B1 |
| `beta-mbh` | Mobile Block Hessian | B2 |
| `beta-randnla` | Randomized sparse EHT | B3 |
| `beta-riemannian` | Riemannian PSD geometry | B4 |
| `beta-cpm` | Constant Potential Method | B5 |
