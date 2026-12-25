//! WASM bindings for ring detection (SSSR), ECFP fingerprints, Tanimoto
//! similarity, and Butina clustering.

use crate::helpers::{bad_json, json_error, serialize_for_smiles_list, serialize_or_error};
use wasm_bindgen::prelude::*;

/// Compute the Smallest Set of Smallest Rings (SSSR) for a SMILES string.
///
/// Returns JSON `SssrResult`.
#[wasm_bindgen]
pub fn compute_sssr(smiles: &str) -> String {
    match sci_form::compute_sssr(smiles) {
        Ok(r) => crate::helpers::serialize_for_smiles(smiles, &r),
        Err(e) => json_error(&e),
    }
}

fn ecfp_params(radius: f64, n_bits: f64) -> Result<(usize, usize), String> {
    if !radius.is_finite() || radius < 0.0 || radius.fract() != 0.0 {
        return Err("radius must be an integer >= 0".to_string());
    }
    if !n_bits.is_finite() || n_bits < 64.0 || n_bits.fract() != 0.0 {
        return Err("n_bits must be an integer >= 64".to_string());
    }
    Ok((radius as usize, n_bits as usize))
}

/// Compute ECFP fingerprint for a SMILES string.
///
/// radius=2 → ECFP4. Returns JSON `ECFPFingerprint`.
#[wasm_bindgen]
pub fn compute_ecfp(smiles: &str, radius: f64, n_bits: f64) -> String {
    let (radius, n_bits) = match ecfp_params(radius, n_bits) {
        Ok(value) => value,
        Err(error) => return json_error(&error),
    };
    match sci_form::compute_ecfp(smiles, radius, n_bits) {
        Ok(fp) => crate::helpers::serialize_for_smiles(smiles, &fp),
        Err(e) => json_error(&e),
    }
}

/// Compute ECFP fingerprints for a batch of SMILES strings.
///
/// `smiles_list_json`: JSON array of SMILES strings.
/// Returns a JSON array of `ECFPFingerprint` objects, in input order.
#[wasm_bindgen]
pub fn compute_ecfp_batch(smiles_list_json: &str, radius: f64, n_bits: f64) -> String {
    let (radius, n_bits) = match ecfp_params(radius, n_bits) {
        Ok(value) => value,
        Err(error) => return json_error(&error),
    };
    let smiles: Vec<String> = match serde_json::from_str(smiles_list_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'smiles list'", smiles_list_json, &e)),
    };
    let refs: Vec<&str> = smiles.iter().map(|s| s.as_str()).collect();
    match sci_form::compute_ecfp_batch(&refs, radius, n_bits) {
        Ok(fps) => serialize_for_smiles_list(&refs, &fps),
        Err(e) => json_error(&e),
    }
}

/// Compute Tanimoto similarity between two ECFP fingerprint JSON objects.
///
/// Returns JSON `{"tanimoto": 0.85}`.
#[wasm_bindgen]
pub fn compute_tanimoto(fp1_json: &str, fp2_json: &str) -> String {
    let fp1: sci_form::rings::ecfp::ECFPFingerprint = match serde_json::from_str(fp1_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'fp1'", fp1_json, &e)),
    };
    let fp2: sci_form::rings::ecfp::ECFPFingerprint = match serde_json::from_str(fp2_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'fp2'", fp2_json, &e)),
    };
    match sci_form::rings::ecfp::try_compute_tanimoto(&fp1, &fp2) {
        Ok(t) => serde_json::json!({ "tanimoto": t }).to_string(),
        Err(error) => json_error(&error),
    }
}

/// Butina clustering on conformers (flat coordinate arrays in JSON).
///
/// `conformers_json`: JSON array of arrays, e.g. `[[x0,y0,z0,...], [x0,y0,z0,...]]`.
/// Returns JSON `ClusterResult`.
#[wasm_bindgen]
pub fn butina_cluster(conformers_json: &str, rmsd_cutoff: f64) -> String {
    let conformers: Vec<Vec<f64>> = match serde_json::from_str(conformers_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'conformers'", conformers_json, &e)),
    };
    match sci_form::clustering::butina_cluster_checked(&conformers, rmsd_cutoff) {
        Ok(r) => serialize_or_error(&r),
        Err(e) => json_error(&e),
    }
}

/// Compute all-pairs RMSD matrix for conformers.
///
/// Returns JSON 2D array.
#[wasm_bindgen]
pub fn compute_rmsd_matrix(conformers_json: &str) -> String {
    let conformers: Vec<Vec<f64>> = match serde_json::from_str(conformers_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'conformers'", conformers_json, &e)),
    };
    match sci_form::clustering::compute_rmsd_matrix_checked(&conformers) {
        Ok(m) => serialize_or_error(&m),
        Err(e) => json_error(&e),
    }
}

/// Filter a conformer ensemble to keep only the diverse cluster centroids.
///
/// Returns a JSON array of representative conformer indices.
#[wasm_bindgen]
pub fn filter_diverse(conformers_json: &str, rmsd_cutoff: f64) -> String {
    let conformers: Vec<Vec<f64>> = match serde_json::from_str(conformers_json) {
        Ok(v) => v,
        Err(e) => return json_error(&bad_json("'conformers'", conformers_json, &e)),
    };
    match sci_form::clustering::filter_diverse_conformers_checked(&conformers, rmsd_cutoff) {
        Ok(indices) => serialize_or_error(&indices),
        Err(e) => json_error(&e),
    }
}
