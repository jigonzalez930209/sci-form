//! `sci-form-conformer` (npm) — the lightweight WASM profile.
//!
//! Only conformer embedding and UFF force-field evaluation are linked into
//! this cdylib. Every hot path is typed-array based; no JSON is produced or
//! parsed.

use js_sys::{Float64Array, Uint8Array};
use wasm_bindgen::prelude::*;

/// Typed embedding result.
#[wasm_bindgen]
pub struct Embedding {
    coords: Vec<f64>,
    elements: Vec<u8>,
    num_atoms: usize,
}

#[wasm_bindgen]
impl Embedding {
    /// Flat coordinates `[x0,y0,z0,...]` in Å.
    #[wasm_bindgen(getter)]
    pub fn coords(&self) -> Float64Array {
        let array = Float64Array::new_with_length(self.coords.len() as u32);
        array.copy_from(&self.coords);
        array
    }

    /// Atomic numbers in atom order.
    #[wasm_bindgen(getter)]
    pub fn elements(&self) -> Uint8Array {
        Uint8Array::from(self.elements.as_slice())
    }

    /// Number of atoms.
    #[wasm_bindgen(getter)]
    pub fn num_atoms(&self) -> usize {
        self.num_atoms
    }
}

/// Generate a conformer and return typed buffers.
#[wasm_bindgen]
pub fn embed_typed(smiles: &str, seed: u64) -> Result<Embedding, JsValue> {
    let result = sci_form::embed(smiles, seed);
    if let Some(error) = result.error {
        return Err(JsValue::from_str(&error));
    }
    Ok(Embedding {
        coords: result.coords,
        elements: result.elements,
        num_atoms: result.num_atoms,
    })
}

/// Compute UFF energy from a `Float64Array` coordinate buffer.
#[wasm_bindgen]
pub fn compute_uff_energy_typed(smiles: &str, coords: &[f64]) -> Result<f64, JsValue> {
    sci_form::compute_uff_energy(smiles, coords).map_err(|error| JsValue::from_str(error.message()))
}

/// Compute UFF energy and analytic gradient in one pass.
#[wasm_bindgen]
pub fn compute_uff_energy_and_gradient_typed(
    smiles: &str,
    coords: &[f64],
) -> Result<UffResult, JsValue> {
    let molecule = sci_form::graph::Molecule::from_smiles(smiles)
        .map_err(|error| JsValue::from_str(&error))?;
    let n_atoms = molecule.graph.node_count();
    if coords.len() != n_atoms * 3 {
        return Err(JsValue::from_str(&format!(
            "coordinate buffer has {} values; expected {}",
            coords.len(),
            n_atoms * 3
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
    Ok(UffResult { energy, gradients })
}

/// UFF energy plus gradient.
#[wasm_bindgen]
pub struct UffResult {
    energy: f64,
    gradients: Vec<f64>,
}

#[wasm_bindgen]
impl UffResult {
    /// Energy in kcal/mol.
    #[wasm_bindgen(getter)]
    pub fn energy(&self) -> f64 {
        self.energy
    }

    /// Flat gradient in kcal/mol/Å.
    #[wasm_bindgen(getter)]
    pub fn gradients(&self) -> Float64Array {
        let array = Float64Array::new_with_length(self.gradients.len() as u32);
        array.copy_from(&self.gradients);
        array
    }
}
