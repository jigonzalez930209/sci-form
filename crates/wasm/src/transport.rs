//! Transport/streaming WASM bindings: Arrow batch, worker tasks.

use wasm_bindgen::prelude::*;

/// Pack a batch of conformer results into sci-form's columnar (Arrow-like) format.
///
/// This is not the Apache Arrow IPC format: the payload is a JSON
/// serialisation of sci-form's own columnar layout.
#[wasm_bindgen]
pub fn pack_batch_arrow(results_json: &str) -> String {
    let results: Vec<sci_form::ConformerResult> = match serde_json::from_str(results_json) {
        Ok(r) => r,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json(
                "'results'",
                results_json,
                &e,
            ))
        }
    };
    match sci_form::transport::pack_conformers(&results) {
        Ok(batch) => crate::helpers::serialize_or_error(&batch),
        Err(error) => crate::helpers::json_error(error.message()),
    }
}

/// Pack a batch of conformer results into sci-form's columnar format.
///
/// Alias of [`pack_batch_arrow`], the name of the Rust root function
/// `sci_form::transport::pack_conformers` (blocker C-H1).
#[wasm_bindgen]
pub fn pack_conformers(results_json: &str) -> String {
    pack_batch_arrow(results_json)
}

/// Split a batch of SMILES into worker tasks for Web Worker dispatch.
///
/// `seed` is a 32-bit random seed; use [`split_worker_tasks_seed64`] for the
/// full 64-bit range.
#[wasm_bindgen]
pub fn split_worker_tasks(smiles_json: &str, n_workers: f64, seed: f64) -> String {
    match crate::helpers::seed32(seed) {
        Ok(seed) => split_worker_tasks_seed64(smiles_json, n_workers, seed as u64),
        Err(error) => crate::helpers::json_error(&error),
    }
}

/// Split a batch of SMILES into worker tasks for Web Worker dispatch, 64-bit seed.
///
/// `seed` is a JavaScript `BigInt` (e.g. `42n`).
#[wasm_bindgen]
pub fn split_worker_tasks_seed64(smiles_json: &str, n_workers: f64, seed: u64) -> String {
    if !n_workers.is_finite() || n_workers < 1.0 || n_workers.fract() != 0.0 {
        return crate::helpers::json_error("n_workers must be an integer >= 1");
    }
    let n_workers = n_workers as usize;
    let smiles: Vec<String> = match serde_json::from_str(smiles_json) {
        Ok(s) => s,
        Err(e) => {
            return crate::helpers::json_error(&crate::helpers::bad_json(
                "'smiles'",
                smiles_json,
                &e,
            ))
        }
    };
    let tasks = sci_form::transport::split_batch(&smiles, n_workers, seed);
    crate::helpers::serialize_or_error(&tasks)
}

/// Estimate optimal number of Web Workers for a batch size.
#[wasm_bindgen]
pub fn estimate_workers(n_items: f64, max_workers: f64) -> usize {
    if !n_items.is_finite()
        || !max_workers.is_finite()
        || n_items < 0.0
        || max_workers < 0.0
        || n_items.fract() != 0.0
        || max_workers.fract() != 0.0
    {
        return 0;
    }
    sci_form::transport::estimate_workers(n_items as usize, max_workers as usize)
}
