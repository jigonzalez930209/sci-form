# Library-only functionality audit

Functions in the Rust export inventory that have no CLI command. Each row was
checked with a real geometry, its limit/error paths, its documentation and a
regression test. Python/WASM parity is noted where the binding exists.

| ID | Function | Status | Evidence |
|---|---|---|---|
| LIB-001 | `compute_md_trajectory`, `compute_md_trajectory_nvt` | FIXED | **Validation:** `dt_fs` NaN/Inf/≤0, `target_temp_k` ≤0/NaN, `thermostat_tau_fs` ≤0/NaN and non-finite coordinates are now rejected before integration. **Behaviour:** CC NVE 100×0.25 fs → 101 frames, last time 25 fs, finite drift; CCO NVT 500×0.25 fs, 300 K, τ=10 fs → tail mean 323.8 K. **Parity:** Python `MdTrajectory` now exposes `energy_drift_percent` (was missing; WASM already had it). **Docs:** new [molecular dynamics](/algorithm/molecular-dynamics) page with NVE/NVT equations, Mermaid pipeline and limits. **Tests:** `test_md_trajectory_frame_times_and_nvt_thermostat`, `test_md_trajectory_rejects_invalid_controls`, Python and Node integration cases. |
| LIB-002 | `search_conformers_with_uff` | FIXED | **Validation:** `rmsd_threshold` now must be finite and >0 (NaN/Inf slipped through); `n_samples=0`, invalid SMILES and bad thresholds rejected. **Behaviour:** CCCC sampled/refined/ranked by UFF, clusters and representative seeds are consistent, energies sorted. **Docs:** UFF-search section in [conformer ensembles](/algorithm/conformer-ensembles) with pipeline and limits. **Tests:** `test_search_conformers_with_uff_rejects_invalid_controls`, existing ranking/cluster tests, Python and Node integration cases. |
| LIB-003 | `evaluate_mlip` | FIXED | **Contract:** root wrapper delegates to `MlipModel::evaluate`; manifest, element coverage, stress flag, force count/finiteness and unit conversion already checked. **Fix:** non-finite or zero-volume cells are now rejected; eV→kcal/mol conversion is covered by a root-level test. **Docs:** [MLIP contract](/algorithm/mlip) now has a pipeline diagram, current status and cell/unit validation rows. **Tests:** `ev_units_are_converted_at_the_boundary`, `invalid_cells_are_rejected`, registry/manifest tests. Python/WASM callbacks are intentionally not exposed. |
| LIB-004 | `compute_ani_with_models` | FIXED | **Behaviour:** root wrapper validates geometry and maps engine errors; custom per-element networks produce finite energy, one force per atom and atomic energies summing to the total. **Limits:** cutoff NaN/Inf/≤0, missing model, unsupported element and AEV/model dimension mismatch are rejected. **Docs:** [machine-learning potentials](/algorithm/machine-learning-potentials) now documents the root wrapper and its checks; the test-weight caveat remains explicit. **Tests:** `test_compute_ani_with_models_validates_the_contract`, existing finite-difference force tests. Python/WASM expose only the built-in test-weight `compute_ani`, not custom model maps. |

## Remaining library-only candidates

The next library-only rows are taken from `export-inventory.md`, in order:
`compute_md_trajectory_with_method`, `compute_reaction_dynamics`,
`compute_bond_orders`, `compute_topology`, `compute_ecfp_batch`,
`compute_orbital_mesh`, `compute_md_trajectory_npt` (if/when implemented),
`evaluate_mlip` ONNX path, and the `beta_*`/`alpha_*` research exports.
