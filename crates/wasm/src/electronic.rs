//! Electronic structure method WASM bindings: PM3, xTB, GFN1, GFN2, HF-3c, ANI.

use crate::helpers::*;
use wasm_bindgen::prelude::*;

/// Run a PM3 semi-empirical calculation.
#[wasm_bindgen]
pub fn compute_pm3(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_pm3(&elements, &positions) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Run an xTB tight-binding calculation.
#[wasm_bindgen]
pub fn compute_xtb(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_xtb(&elements, &positions) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Run a GFN1-xTB tight-binding calculation.
#[wasm_bindgen]
pub fn compute_gfn1(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::xtb::solve_gfn1(&elements, &positions) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Run a GFN2-xTB tight-binding calculation.
#[wasm_bindgen]
pub fn compute_gfn2(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::xtb::solve_gfn2(&elements, &positions) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Run a HF-3c calculation with default configuration.
#[wasm_bindgen]
pub fn compute_hf3c(elements_json: &str, coords_flat_json: &str) -> String {
    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let config = sci_form::hf::HfConfig::default();
    match sci_form::compute_hf3c(&elems, &positions, &config) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Run a HF-3c calculation with custom configuration.
#[wasm_bindgen]
pub fn compute_hf3c_custom(
    elements_json: &str,
    coords_flat_json: &str,
    max_scf_iter: f64,
    n_cis_states: f64,
    corrections: bool,
) -> String {
    if !max_scf_iter.is_finite() || max_scf_iter < 1.0 || max_scf_iter.fract() != 0.0 {
        return json_error("max_scf_iter must be an integer >= 1");
    }
    if !n_cis_states.is_finite() || n_cis_states < 0.0 || n_cis_states.fract() != 0.0 {
        return json_error("n_cis_states must be an integer >= 0");
    }
    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let config = sci_form::hf::HfConfig {
        max_scf_iter: max_scf_iter as usize,
        diis_size: 6,
        n_cis_states: n_cis_states as usize,
        corrections,
    };
    match sci_form::compute_hf3c(&elems, &positions, &config) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// A trained ANI model (TorchANI's ANI-2x, Devereux et al., J. Chem. Theory
/// Comput. 2020, 16, 4192; weights from aiqm/ani-model-zoo, MIT).
///
/// Fetch the converted file from the sci-form `ani2x-weights-1` release
/// (`ani2x-8x.safetensors`, or `ani2x-member0.safetensors` for a single
/// network) and pass its bytes to `AniModel.fromBytes`.
#[cfg(feature = "experimental-ani")]
#[wasm_bindgen]
pub struct AniModel {
    inner: sci_form::ani::AniModel,
}

#[cfg(feature = "experimental-ani")]
#[wasm_bindgen]
impl AniModel {
    /// Load from the bytes of a weights file; throws on an invalid file.
    #[wasm_bindgen(js_name = fromBytes)]
    pub fn from_bytes(bytes: &[u8]) -> Result<AniModel, JsValue> {
        sci_form::ani::AniModel::from_bytes(bytes)
            .map(|inner| AniModel { inner })
            .map_err(|e| JsValue::from_str(&e))
    }

    /// The file's model id (e.g. `ani2x-8x`).
    #[wasm_bindgen(getter, js_name = modelId)]
    pub fn model_id(&self) -> String {
        self.inner.model_id().to_string()
    }

    /// Human-readable label.
    #[wasm_bindgen(getter)]
    pub fn label(&self) -> String {
        self.inner.label().to_string()
    }

    /// Whether this is an official file with a verified checksum.
    #[wasm_bindgen(getter)]
    pub fn verified(&self) -> bool {
        self.inner.verified()
    }

    /// Energy (Hartree) and forces (Hartree/Å) as JSON, or `{"error": ...}`.
    pub fn compute(&self, elements_json: &str, coords_flat_json: &str) -> String {
        let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
        {
            Ok(v) => v,
            Err(e) => return json_error(&e),
        };
        match sci_form::compute_ani(&elems, &positions, &self.inner) {
            Ok(result) => serialize_or_error(&result),
            Err(e) => json_error(&e),
        }
    }
}

/// Compute CISD excited states from an internal STO-3G RHF calculation.
///
/// Runs the shared SCF engine and the validated two-electron integral engine
/// internally, then feeds the canonical orbitals and ERIs to the CISD driver.
#[wasm_bindgen]
pub fn compute_cisd(elements_json: &str, coords_flat_json: &str, n_states: f64) -> String {
    if !n_states.is_finite() || n_states < 1.0 || n_states.fract() != 0.0 {
        return json_error("n_states must be an integer >= 1");
    }
    let n_states = n_states as usize;
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::hf::compute_cisd_from_geometry(&elements, &positions, n_states) {
        Ok(result) => serialize_or_error(&result.cisd),
        Err(error) => json_error(&error),
    }
}

/// Compute ANI-TM atomic environment vectors (24-element extended set).
///
/// Uses the built-in transition-metal AEV parameter set.
#[cfg(feature = "experimental-ani")]
#[wasm_bindgen]
pub fn compute_aevs_tm(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let params = sci_form::ani::ani_tm::default_ani_tm_params();
    let aevs = match sci_form::ani::ani_tm::compute_aevs_tm_checked(&elements, &positions, &params)
    {
        Ok(aevs) => aevs,
        Err(error) => return json_error(&error),
    };
    let aev_length = aevs.first().map(|a| a.len()).unwrap_or(0);
    serialize_or_error(&serde_json::json!({
        "n_atoms": elements.len(),
        "aev_length": aev_length,
        "aevs": aevs,
    }))
}

/// **ALPHA** — Run Kohn-Sham DFT calculation.
///
/// `method`: `"svwn"` (LDA) or `"pbe"` (GGA).
/// Returns JSON DftResult with energy, orbital energies, gap, Mulliken charges.
#[cfg(feature = "alpha-dft")]
#[wasm_bindgen]
pub fn compute_dft(elements_json: &str, coords_flat_json: &str, method: &str) -> String {
    let (elems, positions) = match parse_elements_and_positions(elements_json, coords_flat_json) {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    let dft_method: sci_form::dft::DftMethod = match method.parse() {
        Ok(m) => m,
        Err(e) => return json_error(&e),
    };
    let config = sci_form::dft::ks_fock::DftConfig {
        method: dft_method,
        ..Default::default()
    };
    match sci_form::dft::solve_ks_dft(&elems, &positions, &config) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Run an Unrestricted Hartree-Fock (UHF) calculation for open-shell systems.
///
/// `charge` is the total molecular charge and `multiplicity` the spin
/// multiplicity (1 = singlet, 2 = doublet, 3 = triplet).
///
/// The dense matrices of the result are not part of the payload: they are
/// `n_basis × n_basis` and would dominate the JSON. The scalar results,
/// the orbital energies and the Mulliken charges are.
#[wasm_bindgen]
pub fn compute_uhf(
    elements_json: &str,
    coords_flat_json: &str,
    charge: i32,
    multiplicity: u32,
) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_uhf(&elements, &positions, charge, multiplicity) {
        Ok(r) => serialize_or_error(&r.summary()),
        Err(e) => json_error(&e),
    }
}

/// Run a Restricted Open-shell Hartree-Fock (ROHF) calculation.
///
/// Same arguments as `compute_uhf`; ROHF uses the canonical projection, so
/// the spin contamination is zero by construction.
#[wasm_bindgen]
pub fn compute_rohf(
    elements_json: &str,
    coords_flat_json: &str,
    charge: i32,
    multiplicity: u32,
) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_rohf(&elements, &positions, charge, multiplicity) {
        Ok(r) => serialize_or_error(&r.summary()),
        Err(e) => json_error(&e),
    }
}

/// Compute the PM3 energy gradient (eV/Å per atom).
#[wasm_bindgen]
pub fn compute_pm3_gradient(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_pm3_gradient(&elements, &positions) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Compute the xTB (GFN2) energy gradient (eV/Å per atom).
#[wasm_bindgen]
pub fn compute_xtb_gradient(elements_json: &str, coords_flat_json: &str) -> String {
    let (elements, positions) = match parse_elements_and_positions(elements_json, coords_flat_json)
    {
        Ok(v) => v,
        Err(e) => return json_error(&e),
    };
    match sci_form::compute_xtb_gradient(&elements, &positions) {
        Ok(result) => serialize_or_error(&result),
        Err(e) => json_error(&e),
    }
}

/// Compute xTB and return typed energy, charges and optional gradient.
///
/// When `with_gradient` is true the analytic gradient is evaluated as well and
/// exposed through the `gradients` getter (eV/Å). Without it the call is
/// energy-only and the gradient array is empty.
#[wasm_bindgen]
pub fn compute_xtb_typed(
    elements: &[u8],
    coords: &[f64],
    with_gradient: bool,
) -> Result<crate::typed::TypedXtb, JsValue> {
    let positions = crate::typed::flat_to_positions(coords, elements.len())?;
    let result = sci_form::compute_xtb(elements, &positions).map_err(crate::typed::js_error)?;
    let gradients = if with_gradient {
        Some(
            sci_form::compute_xtb_gradient(elements, &positions)
                .map_err(crate::typed::js_error)?
                .gradients
                .iter()
                .flat_map(|gradient| gradient.iter().copied())
                .collect(),
        )
    } else {
        None
    };
    Ok(crate::typed::TypedXtb {
        total_energy: result.total_energy,
        electronic_energy: result.electronic_energy,
        repulsive_energy: result.repulsive_energy,
        orbital_energies: result.orbital_energies,
        mulliken_charges: result.mulliken_charges,
        gradients,
        converged: result.converged,
    })
}
