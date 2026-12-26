//! Reaction-focused WASM bindings — SMIRKS transforms, multi-method NEB,
//! single-point energy queries, and configurable MD for reaction dynamics.

use crate::helpers::*;
use wasm_bindgen::prelude::*;

// ─── SMIRKS ─────────────────────────────────────────────────────────────────

/// Parse a SMIRKS reaction transform string.
///
/// Returns JSON `SmirksTransform`:
/// ```json
/// {
///   "reactant_smarts": ["[C:1](=O)[OH:2]"],
///   "product_smarts":  ["[C:1](=O)[O-:2]"],
///   "atom_map": {1: 1, 2: 2},
///   "bond_changes": [...],
///   "smirks": "[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]"
/// }
/// ```
#[wasm_bindgen]
pub fn parse_smirks(smirks: &str) -> String {
    match sci_form::smirks::parse_smirks(smirks) {
        Ok(transform) => serialize_or_error(&transform),
        Err(e) => json_error(&e),
    }
}

/// Apply a SMIRKS reaction transform to a molecule.
///
/// Returns JSON `SmirksResult`:
/// ```json
/// {
///   "products": ["[C](=O)[O-]"],
///   "atom_mapping": {0: 0, 1: 1},
///   "n_transforms": 1,
///   "success": true,
///   "messages": []
/// }
/// ```
#[wasm_bindgen]
pub fn apply_smirks(smirks: &str, smiles: &str) -> String {
    match sci_form::smirks::apply_smirks(smirks, smiles) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

// ─── Multi-method NEB ───────────────────────────────────────────────────────

/// Build a simplified NEB path with a configurable energy backend.
///
/// `method`: `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
///
/// Returns JSON `NebPathResult` with images, energies, TS info.
#[wasm_bindgen]
pub fn compute_neb_path_with_method(
    smiles: &str,
    start_coords_json: &str,
    end_coords_json: &str,
    n_images: f64,
    n_iter: f64,
    spring_k: f64,
    step_size: f64,
    method: &str,
) -> String {
    if !n_images.is_finite() || n_images < 2.0 || n_images.fract() != 0.0 {
        return json_error("n_images must be an integer >= 2");
    }
    if !n_iter.is_finite() || n_iter < 1.0 || n_iter.fract() != 0.0 {
        return json_error("n_iter must be an integer >= 1");
    }
    let n_images = n_images as usize;
    let n_iter = n_iter as usize;
    let start = match parse_flat_coords(start_coords_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let end = match parse_flat_coords(end_coords_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_simplified_neb_path_configurable(
        smiles, &start, &end, n_images, n_iter, spring_k, step_size, method,
    ) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

// ─── Single-point energy query ──────────────────────────────────────────────

/// Evaluate the energy (kcal/mol) of a geometry with a given NEB backend.
///
/// `method`: `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
///
/// Returns JSON `{"energy": <f64>, "method": "<str>"}`.
#[wasm_bindgen]
pub fn neb_single_point_energy(method: &str, smiles: &str, coords_json: &str) -> String {
    let coords = match parse_flat_coords(coords_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::neb_backend_energy_kcal(method, smiles, &coords) {
        Ok(energy) => serde_json::json!({
            "energy": energy,
            "method": method,
        })
        .to_string(),
        Err(e) => json_error(&e),
    }
}

/// Evaluate the energy (kcal/mol) and gradient of a geometry with a given NEB backend.
///
/// `method`: `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
///
/// Returns JSON `{"energy": <f64>, "gradient": [<f64>...], "method": "<str>"}`.
#[wasm_bindgen]
pub fn neb_energy_and_gradient(method: &str, smiles: &str, coords_json: &str) -> String {
    let coords = match parse_flat_coords(coords_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::neb_backend_energy_and_gradient(method, smiles, &coords) {
        Ok((energy, gradient)) => serde_json::json!({
            "energy": energy,
            "gradient": gradient,
            "method": method,
        })
        .to_string(),
        Err(e) => json_error(&e),
    }
}

// ─── Multi-method MD ────────────────────────────────────────────────────────

/// Run velocity-Verlet MD with a configurable energy backend.
///
/// `backend`: `"uff"`, `"pm3"`, `"xtb"`.
/// `target_temp_k`: if > 0, enables the canonical thermostat with 100 fs coupling.
/// `seed`: 32-bit random seed (use [`compute_md_trajectory_with_method_seed64`]
/// for the full 64-bit range).
///
/// Returns JSON `MdTrajectory`.
#[wasm_bindgen]
pub fn compute_md_trajectory_with_method(
    smiles: &str,
    coords_json: &str,
    elements_json: &str,
    n_steps: usize,
    dt_fs: f64,
    seed: f64,
    target_temp_k: f64,
    backend: &str,
) -> String {
    match crate::helpers::seed32(seed) {
        Ok(seed) => compute_md_trajectory_with_method_seed64(
            smiles,
            coords_json,
            elements_json,
            n_steps,
            dt_fs,
            seed as u64,
            target_temp_k,
            backend,
        ),
        Err(error) => json_error(&error),
    }
}

/// Run velocity-Verlet MD with a configurable energy backend, 64-bit seed.
///
/// `seed` is a JavaScript `BigInt` (e.g. `42n`).
#[wasm_bindgen]
pub fn compute_md_trajectory_with_method_seed64(
    smiles: &str,
    coords_json: &str,
    elements_json: &str,
    n_steps: usize,
    dt_fs: f64,
    seed: u64,
    target_temp_k: f64,
    backend: &str,
) -> String {
    let flat = match parse_flat_coords(coords_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let elements = match parse_elements(elements_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };

    let md_backend: sci_form::dynamics::MdBackend = match backend.parse() {
        Ok(b) => b,
        Err(e) => return json_error(&e),
    };

    let thermostat = if target_temp_k > 0.0 {
        Some((target_temp_k, 100.0)) // (target_temp, tau_fs)
    } else if target_temp_k == 0.0 {
        None
    } else {
        return json_error("target_temp_k must be >= 0 (0 disables the thermostat)");
    };

    match sci_form::dynamics::simulate_velocity_verlet(
        smiles, &flat, &elements, n_steps, dt_fs, seed, thermostat, md_backend,
    ) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// List available NEB backend methods for a given set of elements.
///
/// `available` means that every element in the input has parameters for that
/// backend. It does not guarantee SCF convergence; a supported composition can
/// still fail for an individual geometry.
///
/// Returns JSON array of `{"method": string, "available": bool, "note": string}`.
/// Empty element lists and atomic numbers outside `1..=118` are rejected.
#[wasm_bindgen]
pub fn list_neb_backends(elements_json: &str) -> String {
    let elements = match parse_elements(elements_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    if elements.is_empty() {
        return json_error("elements must contain at least one atomic number");
    }
    if let Some(&z) = elements.iter().find(|&&z| z == 0 || z > 118) {
        return json_error(&format!("atomic number {z} is out of range 1..=118"));
    }

    let all = |supported: fn(u8) -> bool| elements.iter().all(|&z| supported(z));
    let uff = all(sci_form::forcefield::atom_typer::is_uff_supported);
    let mmff94 = all(sci_form::forcefield::mmff94::is_mmff94_supported);
    let pm3 = all(sci_form::pm3::is_pm3_supported);
    let gfn2 = all(sci_form::xtb::gfn2_params::is_gfn2_supported);
    let gfn1 = all(|z| sci_form::xtb::gfn1_params::get_gfn1_params(z).is_some());
    let hf3c = all(sci_form::hf::hf3c_supports_element);

    let backends = vec![
        serde_json::json!({
            "method": "uff",
            "available": uff,
            "note": "Universal Force Field — fastest, broadest element coverage"
        }),
        serde_json::json!({
            "method": "mmff94",
            "available": mmff94,
            "note": "MMFF94 — organic molecules and Fe ions only"
        }),
        serde_json::json!({
            "method": "pm3",
            "available": pm3,
            "note": "PM3 semi-empirical SCF"
        }),
        serde_json::json!({
            "method": "xtb",
            "available": gfn2,
            "note": "GFN2-xTB tight-binding (compute_xtb)"
        }),
        serde_json::json!({
            "method": "gfn1",
            "available": gfn1,
            "note": "GFN1-xTB with D3 dispersion"
        }),
        serde_json::json!({
            "method": "gfn2",
            "available": gfn2,
            "note": "GFN2-xTB with D4 dispersion — most accurate"
        }),
        serde_json::json!({
            "method": "hf3c",
            "available": hf3c,
            "note": "HF-3c minimal-basis Hartree-Fock — H, C, N, O, F, P, S, Cl only"
        }),
    ];

    serde_json::to_string(&backends).unwrap_or_else(|e| json_error(&e.to_string()))
}

// ─── Full reaction dynamics ─────────────────────────────────────────────────

/// Compute a full reaction dynamics path: embed reactant + product fragments,
/// build oriented complexes, run NEB for the reactive zone, and generate
/// approach/departure frames — all energies computed in Rust.
///
/// `reactant_smiles_json`: JSON array of reactant SMILES, e.g. `["CC(=O)O", "N"]`.
/// `product_smiles_json`:  JSON array of product SMILES, e.g. `["CC(=O)N", "O"]`.
/// `method`: energy backend — `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
/// `config_json`: optional JSON `ReactionDynamicsConfig`; pass `""` or `"{}"` for defaults.
///
/// Returns JSON `ReactionDynamicsResult` with frames, energies, TS info.
#[wasm_bindgen]
pub fn compute_reaction_dynamics(
    reactant_smiles_json: &str,
    product_smiles_json: &str,
    method: &str,
    config_json: &str,
) -> String {
    let reactants: Vec<String> = match serde_json::from_str(reactant_smiles_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'reactant smiles'", reactant_smiles_json, &e)),
    };
    let products: Vec<String> = match serde_json::from_str(product_smiles_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'product smiles'", product_smiles_json, &e)),
    };

    let config: sci_form::dynamics::ReactionDynamicsConfig =
        if config_json.is_empty() || config_json == "{}" {
            sci_form::dynamics::ReactionDynamicsConfig::default()
        } else {
            match serde_json::from_str(config_json) {
                Ok(c) => c,
                Err(e) => return json_error(&bad_json("'config'", config_json, &e)),
            }
        };

    let r_refs: Vec<&str> = reactants.iter().map(String::as_str).collect();
    let p_refs: Vec<&str> = products.iter().map(String::as_str).collect();

    match sci_form::compute_reaction_dynamics(&r_refs, &p_refs, method, &config) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}
