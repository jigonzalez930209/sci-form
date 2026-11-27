//! **BETA** — WASM bindings for all beta-tier experimental modules.
//!
//! Import separately from the stable API:
//!
//! ```js
//! import { compute_kpm_dos, compute_mbh_frequencies, solve_eht_randnla_wasm }
//!   from 'sci-form-wasm/beta';
//! ```
//!
//! Each function is individually gated; only the ones compiled with the
//! matching feature flag are available in a given build.

#[allow(unused_imports)]
use crate::helpers::{
    bad_json, json_error, parse_elements_and_positions, parse_flat_coords, smiles_error,
};
#[allow(unused_imports)]
use wasm_bindgen::prelude::*;

fn build_eht_matrices(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> (
    Vec<sci_form::eht::basis::AtomicOrbital>,
    nalgebra::DMatrix<f64>,
    nalgebra::DMatrix<f64>,
) {
    let basis = sci_form::eht::basis::build_basis(elements, positions);
    let overlap = sci_form::eht::build_overlap_matrix(&basis);
    let hamiltonian = sci_form::eht::build_hamiltonian(&basis, &overlap, None);
    (basis, hamiltonian, overlap)
}

// ─── B1: KPM — Kernel Polynomial Method ─────────────────────────────────────

/// Compute EHT Density of States using the Kernel Polynomial Method (O(N)).
///
/// Builds the EHT Hamiltonian internally from geometry, then runs KPM.
///
/// `config_json` fields (all optional):
/// - `order` (int, default 100): Chebyshev expansion order
/// - `n_points` (int, default 200): Energy grid points
/// - `e_min` (float): Override spectral minimum
/// - `e_max` (float): Override spectral maximum
/// - `temperature` (float, default 0): Electronic temperature in K
///
/// Returns JSON `KpmDosResult`:
/// ```json
/// { "energies": [...], "total_dos": [...], "e_min": -30.0, "e_max": 5.0,
///   "order": 100 }
/// ```
#[wasm_bindgen]
pub fn beta_compute_kpm_dos(
    elements_json: &str,
    coords_flat_json: &str,
    config_json: &str,
) -> String {
    use sci_form::kpm::{compute_kpm_dos_checked, KpmConfig};

    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };

    let (_basis, hamiltonian, _overlap) = build_eht_matrices(&elems, &positions);
    if hamiltonian.nrows() == 0 {
        return json_error("empty Hamiltonian");
    }

    // Optional config override
    #[derive(serde::Deserialize, Default)]
    struct KpmConfigInput {
        order: Option<usize>,
        n_points: Option<usize>,
        e_min: Option<f64>,
        e_max: Option<f64>,
        temperature: Option<f64>,
    }
    let user: KpmConfigInput = if config_json.trim().is_empty() || config_json.trim() == "{}" {
        KpmConfigInput::default()
    } else {
        match serde_json::from_str(config_json) {
            Ok(value) => value,
            Err(error) => return json_error(&bad_json("'config'", config_json, &error)),
        }
    };

    let config = KpmConfig {
        order: user.order.unwrap_or(100),
        n_vectors: 0, // exact
        seed: 42,
        temperature: user.temperature.unwrap_or(0.0),
    };

    let result = match compute_kpm_dos_checked(
        &hamiltonian,
        &config,
        user.e_min.unwrap_or(-30.0),
        user.e_max.unwrap_or(5.0),
        user.n_points.unwrap_or(200),
    ) {
        Ok(result) => result,
        Err(error) => return json_error(&error),
    };

    serde_json::json!({
        "energies": result.energies,
        "total_dos": result.total_dos,
        "e_min": result.e_min,
        "e_max": result.e_max,
        "order": result.order
    })
    .to_string()
}

/// Compute EHT Mulliken populations using KPM (O(N) stochastic trace).
///
/// Returns JSON: `{ "mulliken_charges": [...], "orbital_populations": [...] }`
#[wasm_bindgen]
pub fn beta_compute_kpm_mulliken(elements_json: &str, coords_flat_json: &str) -> String {
    use sci_form::kpm::{compute_kpm_mulliken_atoms, KpmConfig};

    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let (basis, hamiltonian, overlap) = build_eht_matrices(&elems, &positions);
    let eht = match sci_form::eht::solve_eht(&elems, &positions, None) {
        Ok(r) => r,
        Err(e) => return json_error(&format!("EHT failed: {}", e)),
    };

    let config = KpmConfig::default();
    // EHT itself counts valence electrons (O contributes 6, not Z=8).
    let nuclear_charges: Vec<f64> = elems
        .iter()
        .map(|&z| sci_form::eht::atom_valence_electrons(z) as f64)
        .collect();
    let orbital_atom: Vec<usize> = basis.iter().map(|orbital| orbital.atom_index).collect();
    let result = match compute_kpm_mulliken_atoms(
        &hamiltonian,
        &overlap,
        eht.n_electrons,
        &nuclear_charges,
        &orbital_atom,
        &config,
    ) {
        Ok(result) => result,
        Err(error) => return json_error(&error),
    };

    serde_json::json!({
        "mulliken_charges": result.charges,
        "orbital_populations": result.orbital_populations,
        "n_electrons_kpm": result.n_electrons_kpm,
        "n_electrons_target": result.n_electrons_target,
        "fermi_level": result.fermi_level
    })
    .to_string()
}

// ─── B2: MBH — Mobile Block Hessian ─────────────────────────────────────────

/// Compute vibrational frequencies using Mobile Block Hessian (reduced DOF).
///
/// Uses UFF as the energy evaluator internally.
///
/// Returns JSON `MbhResult`:
/// ```json
/// { "frequencies": [...], "n_blocks": 3, "n_flexible": 2,
///   "n_dof_reduced": 12, "n_dof_full": 24, "speedup": 2.0 }
/// ```
#[cfg(feature = "beta-mbh")]
#[wasm_bindgen]
pub fn beta_compute_mbh_frequencies(
    elements_json: &str,
    coords_flat_json: &str,
    smiles: &str,
) -> String {
    use sci_form::beta::mbh::hessian::{compute_mbh_frequencies_checked, MbhConfig};

    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };

    let mol = match sci_form::graph::Molecule::from_smiles(smiles) {
        Ok(mol) => mol,
        Err(error) => return json_error(&smiles_error(&error, smiles)),
    };
    let smiles_elements: Vec<u8> = mol
        .graph
        .node_indices()
        .map(|index| mol.graph[index].element)
        .collect();
    if smiles_elements != elems {
        return json_error(&format!(
            "Invalid 'elements': SMILES '{smiles}' has {} atoms {:?}, got {} atoms {:?}.",
            smiles_elements.len(),
            smiles_elements,
            elems.len(),
            elems
        ));
    }

    // Get ring info from SMILES
    let rings: Vec<(Vec<usize>, bool)> = match sci_form::compute_sssr(smiles) {
        Ok(sssr) => sssr
            .rings
            .iter()
            .map(|r| (r.atoms.clone(), r.is_aromatic))
            .collect(),
        Err(error) => return json_error(&smiles_error(&error.to_string(), smiles)),
    };

    let config = MbhConfig::default();

    // UFF energy evaluator; surface its error instead of pretending E = 0.
    let energy_fn = |coords: &[f64]| -> Result<f64, String> {
        sci_form::compute_uff_energy(smiles, coords).map_err(|error| error.to_string())
    };

    let result =
        match compute_mbh_frequencies_checked(&elems, &positions, &rings, &energy_fn, &config) {
            Ok(result) => result,
            Err(error) => return json_error(&error),
        };

    serde_json::json!({
        "frequencies": result.frequencies,
        "n_blocks": result.n_blocks,
        "n_flexible": result.n_flexible,
        "n_dof_reduced": result.n_dof_reduced,
        "n_dof_full": result.n_dof_full,
        "speedup": result.speedup
    })
    .to_string()
}

// ─── B3: RandNLA — Randomized EHT ───────────────────────────────────────────

/// Solve EHT with a randomized Nyström eigensolver instead of O(N³) exact diag.
///
/// `config_json` fields (all optional):
/// - `sketch_size` (int): Nyström rank k. Default: √N
/// - `seed` (int, default 42)
/// - `max_error` (float, default 0.001): Max relative residual before fallback
/// - `fallback_enabled` (bool, default true)
///
/// Returns JSON:
/// ```json
/// { "orbital_energies": [...], "homo_index": 4, "homo_energy": -0.5,
///   "lumo_energy": 0.1, "gap": 0.6,
///   "k": 12, "residual_error": 0.0003, "used_fallback": false }
/// ```
#[wasm_bindgen]
pub fn beta_solve_eht_randnla(
    elements_json: &str,
    coords_flat_json: &str,
    config_json: &str,
) -> String {
    use sci_form::rand_nla::RandNlaConfig;

    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };

    let cfg: RandNlaConfig =
        if config_json.trim().is_empty() || config_json == "null" || config_json == "{}" {
            RandNlaConfig::default()
        } else {
            match serde_json::from_str(config_json) {
                Ok(c) => c,
                Err(e) => return json_error(&bad_json("'config'", config_json, &e)),
            }
        };

    let (eht, info) = match sci_form::eht::solve_eht_randnla(&elems, &positions, None, &cfg) {
        Ok(result) => result,
        Err(error) => return json_error(&error),
    };

    serde_json::json!({
        "orbital_energies": eht.energies,
        "homo_index": eht.homo_index,
        "homo_energy": eht.homo_energy,
        "lumo_energy": eht.lumo_energy,
        "gap": eht.gap,
        "k": info.k,
        "residual_error": info.residual_error,
        "used_fallback": info.used_fallback
    })
    .to_string()
}

// ─── B4: Riemannian Geometry ─────────────────────────────────────────────────

/// Compute Riemannian distance between two PSD matrices.
///
/// `matrix_a_json` / `matrix_b_json` — flat row-major arrays with `dim` dimension.
///
/// Returns JSON: `{ "distance": 0.12 }`
#[cfg(feature = "beta-riemannian")]
#[wasm_bindgen]
pub fn beta_psd_distance(matrix_a_json: &str, matrix_b_json: &str, dim: usize) -> String {
    let flat_a: Vec<f64> = match serde_json::from_str(matrix_a_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'matrix a'", matrix_a_json, &e)),
    };
    let flat_b: Vec<f64> = match serde_json::from_str(matrix_b_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'matrix b'", matrix_b_json, &e)),
    };
    if dim == 0 {
        return json_error("dim must be >= 1");
    }
    if flat_a.len() != dim * dim || flat_b.len() != dim * dim {
        return json_error("matrix flat length must equal dim*dim");
    }
    let a = nalgebra::DMatrix::from_row_slice(dim, dim, &flat_a);
    let b = nalgebra::DMatrix::from_row_slice(dim, dim, &flat_b);
    match sci_form::riemannian::psd_distance_checked(&a, &b) {
        Ok(distance) => serde_json::json!({ "distance": distance }).to_string(),
        Err(error) => json_error(&error),
    }
}

/// Project a symmetric matrix onto the PSD (positive semidefinite) cone.
///
/// `matrix_json` — flat row-major array with `dim` dimension.
///
/// Returns JSON: `{ "matrix": [...flat psd projection...], "was_psd": false }`
#[cfg(feature = "beta-riemannian")]
#[wasm_bindgen]
pub fn beta_psd_projection(matrix_json: &str, dim: usize) -> String {
    let flat: Vec<f64> = match serde_json::from_str(matrix_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'matrix'", matrix_json, &e)),
    };
    if dim == 0 {
        return json_error("dim must be >= 1");
    }
    if flat.len() != dim * dim {
        return json_error("matrix flat length must equal dim*dim");
    }
    let m = nalgebra::DMatrix::from_row_slice(dim, dim, &flat);
    let projected = match sci_form::riemannian::psd_projection_checked(&m) {
        Ok(projected) => projected,
        Err(error) => return json_error(&error),
    };
    let was_psd = (&m - &projected).norm() < 1e-10;
    serde_json::json!({
        "matrix": projected.as_slice().to_vec(),
        "was_psd": was_psd
    })
    .to_string()
}

// ─── B5: CPM — Constant Potential Method ────────────────────────────────────

/// Compute constant-potential charges using the CPM model.
///
/// `potential` — target electrode potential in eV.
///
/// Returns JSON: `{ "charges": [...], "total_charge": 0.5, "energy": -1.2 }`
#[cfg(feature = "beta-cpm")]
#[wasm_bindgen]
pub fn beta_compute_cpm_charges(
    elements_json: &str,
    coords_flat_json: &str,
    potential: f64,
) -> String {
    use sci_form::beta::cpm::grand_potential::{compute_cpm_charges_checked, CpmConfig};

    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let config = CpmConfig {
        mu_ev: potential,
        ..Default::default()
    };
    let r = match compute_cpm_charges_checked(&elems, &positions, &config) {
        Ok(result) => result,
        Err(error) => return json_error(&error),
    };
    serde_json::json!({
        "charges": r.charges,
        "total_charge": r.total_charge,
        "energy": r.grand_potential,
        "grand_potential": r.grand_potential,
        "electrostatic_energy": r.electrostatic_energy,
        "mu_ev": r.mu_ev,
        "iterations": r.iterations,
        "converged": r.converged
    })
    .to_string()
}

// ─── Metadata ────────────────────────────────────────────────────────────────

/// Return beta module metadata.
///
/// Returns JSON: `{ "beta_modules": ["kpm", "mbh", "randnla", "riemannian", "cpm"] }`
#[wasm_bindgen]
pub fn beta_modules_info() -> String {
    // KPM, RandNLA and CPM are re-exported from core and always present in
    // the beta subpath; MBH and Riemannian remain feature-gated.
    let mut modules = vec!["kpm", "randnla", "cpm"];
    if cfg!(feature = "beta-mbh") {
        modules.push("mbh");
    }
    if cfg!(feature = "beta-riemannian") {
        modules.push("riemannian");
    }
    serde_json::json!({
        "beta_modules": modules,
        "stability": "beta — validated, approaching stable",
        "version": env!("CARGO_PKG_VERSION"),
    })
    .to_string()
}
