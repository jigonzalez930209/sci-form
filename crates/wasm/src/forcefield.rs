//! Force field and pKa WASM bindings: UFF, MMFF94, empirical pKa.

use crate::helpers::*;
use wasm_bindgen::prelude::*;

/// Compute UFF force field energy.
#[wasm_bindgen]
pub fn compute_uff_energy(smiles: &str, coords: &str) -> String {
    let flat = match parse_flat_coords(coords) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_uff_energy(smiles, &flat) {
        Ok(energy) => format!("{{\"energy\":{energy},\"unit\":\"kcal/mol\"}}"),
        Err(e) => json_error(&e),
    }
}

/// Compute UFF energy with aromaticity-informed heuristic correction metadata.
#[wasm_bindgen]
pub fn compute_uff_energy_with_aromatic_heuristics(smiles: &str, coords: &str) -> String {
    let flat = match parse_flat_coords(coords) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_uff_energy_with_aromatic_heuristics(smiles, &flat) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Compute MMFF94 force field energy.
#[wasm_bindgen]
pub fn compute_mmff94_energy(smiles: &str, coords: &str) -> String {
    let flat = match parse_flat_coords(coords) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_mmff94_energy(smiles, &flat) {
        Ok(energy) => format!("{{\"energy\":{energy},\"unit\":\"kcal/mol\"}}"),
        Err(e) => json_error(&e),
    }
}

/// Estimate acidic/basic pKa sites from graph and charge heuristics.
#[wasm_bindgen]
pub fn compute_empirical_pka(smiles: &str) -> String {
    match sci_form::compute_empirical_pka(smiles) {
        Ok(result) => crate::helpers::serialize_for_smiles(smiles, &result),
        Err(e) => json_error(&e),
    }
}

/// Per-term-type UFF energy breakdown (kcal/mol).
///
/// The terms are `bond`, `angle`, `torsion`, `inversion` and `vdw` (plus any
/// diagnostic term), in first-seen order; the values sum to
/// `compute_uff_energy`.
#[wasm_bindgen]
pub fn compute_uff_energy_breakdown(smiles: &str, coords: &str) -> String {
    let flat = match parse_flat_coords(coords) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_uff_energy_breakdown(smiles, &flat) {
        Ok(terms) => serde_json::json!({
            "terms": terms
                .iter()
                .map(|(kind, energy)| serde_json::json!({ "term": kind, "energy": energy }))
                .collect::<Vec<_>>(),
            "unit": "kcal/mol"
        })
        .to_string(),
        Err(e) => json_error(&e),
    }
}

/// Per-term-type MMFF94 energy breakdown (kcal/mol).
///
/// The values sum to `compute_mmff94_energy`.
#[wasm_bindgen]
pub fn compute_mmff94_energy_breakdown(smiles: &str, coords: &str) -> String {
    let flat = match parse_flat_coords(coords) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_mmff94_energy_breakdown(smiles, &flat) {
        Ok(terms) => serde_json::json!({
            "terms": terms
                .iter()
                .map(|(kind, energy)| serde_json::json!({ "term": kind, "energy": energy }))
                .collect::<Vec<_>>(),
            "unit": "kcal/mol"
        })
        .to_string(),
        Err(e) => json_error(&e),
    }
}

/// Compute UFF energy from a `Float64Array` coordinate buffer (no JSON).
#[wasm_bindgen]
pub fn compute_uff_energy_typed(smiles: &str, coords: &[f64]) -> Result<f64, JsValue> {
    sci_form::compute_uff_energy(smiles, coords).map_err(crate::typed::js_error)
}

/// Compute MMFF94 energy from a `Float64Array` coordinate buffer (no JSON).
#[wasm_bindgen]
pub fn compute_mmff94_energy_typed(smiles: &str, coords: &[f64]) -> Result<f64, JsValue> {
    sci_form::compute_mmff94_energy(smiles, coords).map_err(crate::typed::js_error)
}

/// Compute UFF energy and its analytic gradient in one pass.
///
/// Returns a [`crate::typed::TypedForceField`] whose `gradients` getter is a
/// `Float64Array` in kcal/mol/Å.
#[wasm_bindgen]
pub fn compute_uff_energy_and_gradient_typed(
    smiles: &str,
    coords: &[f64],
) -> Result<crate::typed::TypedForceField, JsValue> {
    use sci_form::graph::Molecule;
    let molecule = Molecule::from_smiles(smiles).map_err(crate::typed::js_error)?;
    let n_atoms = molecule.graph.node_count();
    if coords.len() != n_atoms * 3 {
        return Err(JsValue::from_str(&format!(
            "coordinate buffer has {} values; expected {} for {} atoms",
            coords.len(),
            n_atoms * 3,
            n_atoms
        )));
    }
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(JsValue::from_str("coordinates must be finite"));
    }
    let force_field = sci_form::forcefield::builder::build_uff_force_field(&molecule);
    let mut gradients = vec![0.0; n_atoms * 3];
    let energy = force_field.compute_system_energy_and_gradients(coords, &mut gradients);
    if !energy.is_finite() || gradients.iter().any(|value| !value.is_finite()) {
        return Err(JsValue::from_str("UFF energy or gradient is not finite"));
    }
    Ok(crate::typed::TypedForceField { energy, gradients })
}
