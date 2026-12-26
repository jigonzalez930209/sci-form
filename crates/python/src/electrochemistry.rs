//! Electrochemistry bindings: relative pKa and redox potentials.

use pyo3::prelude::*;

use crate::errors::{engine_error, value_error};

#[pyclass(name = "PkaReferenceResult")]
#[derive(Clone)]
pub(crate) struct PkaReferenceResultPy {
    #[pyo3(get)]
    acid_smiles: String,
    #[pyo3(get)]
    base_smiles: String,
    #[pyo3(get)]
    pka: f64,
    #[pyo3(get)]
    delta_g_kcal_mol: f64,
    #[pyo3(get)]
    acid_energy_kcal_mol: f64,
    #[pyo3(get)]
    base_energy_kcal_mol: f64,
    #[pyo3(get)]
    acid_spread_kcal_mol: f64,
    #[pyo3(get)]
    base_spread_kcal_mol: f64,
}

#[pyclass(name = "PkaResult")]
#[derive(Clone)]
pub(crate) struct PkaResultPy {
    #[pyo3(get)]
    pka: f64,
    #[pyo3(get)]
    delta_g_kcal_mol: f64,
    #[pyo3(get)]
    relative: bool,
    #[pyo3(get)]
    reference: Option<PkaReferenceResultPy>,
    #[pyo3(get)]
    acid_smiles: String,
    #[pyo3(get)]
    base_smiles: String,
    #[pyo3(get)]
    temperature_k: f64,
    #[pyo3(get)]
    proton_solvation_kcal_mol: f64,
    #[pyo3(get)]
    acid_energy_kcal_mol: f64,
    #[pyo3(get)]
    base_energy_kcal_mol: f64,
    #[pyo3(get)]
    acid_spread_kcal_mol: f64,
    #[pyo3(get)]
    base_spread_kcal_mol: f64,
    #[pyo3(get)]
    notes: Vec<String>,
}

#[pymethods]
impl PkaResultPy {
    fn __repr__(&self) -> String {
        format!(
            "PkaResult(pKa={:.3}, relative={}, dG={:.3} kcal/mol)",
            self.pka, self.relative, self.delta_g_kcal_mol
        )
    }
}

#[pyclass(name = "RedoxReferenceResult")]
#[derive(Clone)]
pub(crate) struct RedoxReferenceResultPy {
    #[pyo3(get)]
    oxidized_smiles: String,
    #[pyo3(get)]
    reduced_smiles: String,
    #[pyo3(get)]
    potential_v: f64,
    #[pyo3(get)]
    delta_g_kcal_mol: f64,
    #[pyo3(get)]
    oxidized_energy_kcal_mol: f64,
    #[pyo3(get)]
    reduced_energy_kcal_mol: f64,
    #[pyo3(get)]
    oxidized_spread_kcal_mol: f64,
    #[pyo3(get)]
    reduced_spread_kcal_mol: f64,
}

#[pyclass(name = "RedoxResult")]
#[derive(Clone)]
pub(crate) struct RedoxResultPy {
    #[pyo3(get)]
    potential_vs_reference_v: f64,
    #[pyo3(get)]
    absolute_potential_v: f64,
    #[pyo3(get)]
    delta_g_kcal_mol: f64,
    #[pyo3(get)]
    n_electrons: u32,
    #[pyo3(get)]
    relative: bool,
    #[pyo3(get)]
    reference: Option<RedoxReferenceResultPy>,
    #[pyo3(get)]
    oxidized_smiles: String,
    #[pyo3(get)]
    reduced_smiles: String,
    #[pyo3(get)]
    reference_absolute_potential_v: f64,
    #[pyo3(get)]
    oxidized_energy_kcal_mol: f64,
    #[pyo3(get)]
    reduced_energy_kcal_mol: f64,
    #[pyo3(get)]
    notes: Vec<String>,
}

#[pymethods]
impl RedoxResultPy {
    fn __repr__(&self) -> String {
        format!(
            "RedoxResult(E={:.3} V, relative={}, n={})",
            self.potential_vs_reference_v, self.relative, self.n_electrons
        )
    }
}

fn method(value: &str) -> PyResult<sci_form_core::electrochemistry::ElectrochemistryMethod> {
    match value.to_ascii_lowercase().as_str() {
        "uhf" | "hf" => Ok(sci_form_core::electrochemistry::ElectrochemistryMethod::Uhf),
        "xtb" | "gfn2" => Ok(sci_form_core::electrochemistry::ElectrochemistryMethod::Xtb),
        other => Err(value_error(format!(
            "unknown electrochemistry method '{other}'; expected 'uhf' or 'xtb'"
        ))),
    }
}

/// Malformed inputs and unsupported requests are `ValueError`; only engine
/// failures (SCF, embedding) are `RuntimeError`.
fn core_error(error: sci_form_core::SciFormError) -> PyErr {
    if error.is_parse() || error.is_validation() || error.is_geometry() || error.is_unsupported() {
        value_error(error.message())
    } else {
        engine_error(error.message())
    }
}

fn pka_result(result: sci_form_core::electrochemistry::PkaResult) -> PkaResultPy {
    PkaResultPy {
        pka: result.pka,
        delta_g_kcal_mol: result.delta_g_kcal_mol,
        relative: result.relative,
        reference: result.reference.map(|reference| PkaReferenceResultPy {
            acid_smiles: reference.acid_smiles,
            base_smiles: reference.base_smiles,
            pka: reference.pka,
            delta_g_kcal_mol: reference.delta_g_kcal_mol,
            acid_energy_kcal_mol: reference.acid.selected_kcal_mol,
            base_energy_kcal_mol: reference.base.selected_kcal_mol,
            acid_spread_kcal_mol: reference.acid.spread_kcal_mol,
            base_spread_kcal_mol: reference.base.spread_kcal_mol,
        }),
        acid_smiles: result.acid_smiles,
        base_smiles: result.base_smiles,
        temperature_k: result.temperature_k,
        proton_solvation_kcal_mol: result.proton_solvation_kcal_mol,
        acid_energy_kcal_mol: result.acid.selected_kcal_mol,
        base_energy_kcal_mol: result.base.selected_kcal_mol,
        acid_spread_kcal_mol: result.acid.spread_kcal_mol,
        base_spread_kcal_mol: result.base.spread_kcal_mol,
        notes: result.notes,
    }
}

#[pyclass(name = "CalibratedPkaResult")]
#[derive(Clone)]
pub(crate) struct CalibratedPkaResultPy {
    #[pyo3(get)]
    pka: f64,
    #[pyo3(get)]
    acid_class: String,
    #[pyo3(get)]
    expected_error: f64,
    #[pyo3(get)]
    training_size: usize,
    #[pyo3(get)]
    cycle: PkaResultPy,
}

#[pymethods]
impl CalibratedPkaResultPy {
    fn __repr__(&self) -> String {
        format!(
            "CalibratedPkaResult(pKa={:.2} ± {:.2}, {})",
            self.pka, self.expected_error, self.acid_class
        )
    }
}

/// pKa in water from the GFN2-xTB cycle, calibrated for the class of the acid.
#[pyfunction]
fn compute_calibrated_pka(acid_smiles: &str, base_smiles: &str) -> PyResult<CalibratedPkaResultPy> {
    crate::errors::warn_dropped_fragments_in(&[acid_smiles, base_smiles])?;
    let result =
        sci_form_core::compute_calibrated_pka(acid_smiles, base_smiles).map_err(core_error)?;
    Ok(CalibratedPkaResultPy {
        pka: result.pka,
        acid_class: result.acid_class,
        expected_error: result.expected_error,
        training_size: result.training_size,
        cycle: pka_result(result.cycle),
    })
}

/// Relative or absolute pKa from an explicit acid/conjugate-base pair.
#[pyfunction]
#[pyo3(signature = (
    acid_smiles,
    base_smiles,
    reference_acid=None,
    reference_base=None,
    reference_pka=None,
    method_name="uhf",
    n_conformers=1,
))]
fn compute_pka(
    acid_smiles: &str,
    base_smiles: &str,
    reference_acid: Option<&str>,
    reference_base: Option<&str>,
    reference_pka: Option<f64>,
    method_name: &str,
    n_conformers: i64,
) -> PyResult<PkaResultPy> {
    if n_conformers < 1 {
        return Err(value_error("n_conformers must be >= 1"));
    }
    let reference = match (reference_acid, reference_base, reference_pka) {
        (Some(acid), Some(base), Some(pka)) => {
            Some(sci_form_core::electrochemistry::PkaReference {
                acid_smiles: acid.to_string(),
                base_smiles: base.to_string(),
                pka,
            })
        }
        (None, None, None) => None,
        _ => {
            return Err(value_error(
                "reference_acid, reference_base and reference_pka must be supplied together",
            ))
        }
    };
    let config = sci_form_core::electrochemistry::ElectrochemistryConfig {
        method: method(method_name)?,
        n_conformers: n_conformers as usize,
        ..Default::default()
    };
    let mut inputs = vec![acid_smiles, base_smiles];
    inputs.extend(reference_acid.into_iter().chain(reference_base));
    crate::errors::warn_dropped_fragments_in(&inputs)?;
    let result = sci_form_core::compute_pka(acid_smiles, base_smiles, reference.as_ref(), &config)
        .map_err(core_error)?;
    Ok(pka_result(result))
}

/// Relative or absolute redox potential from an explicit oxidised/reduced pair.
#[pyfunction]
#[pyo3(signature = (
    oxidized_smiles,
    reduced_smiles,
    n_electrons=1.0,
    reference_oxidized=None,
    reference_reduced=None,
    reference_potential=None,
    method_name="uhf",
    n_conformers=1,
))]
fn compute_redox_potential(
    oxidized_smiles: &str,
    reduced_smiles: &str,
    n_electrons: f64,
    reference_oxidized: Option<&str>,
    reference_reduced: Option<&str>,
    reference_potential: Option<f64>,
    method_name: &str,
    n_conformers: i64,
) -> PyResult<RedoxResultPy> {
    if !n_electrons.is_finite() || n_electrons.fract() != 0.0 || !(1.0..=4.0).contains(&n_electrons)
    {
        return Err(value_error(
            "n_electrons must be an integer between 1 and 4",
        ));
    }
    let n_electrons = n_electrons as u32;
    if n_conformers < 1 {
        return Err(value_error("n_conformers must be >= 1"));
    }
    let reference = match (reference_oxidized, reference_reduced, reference_potential) {
        (Some(oxidized), Some(reduced), Some(potential)) => {
            Some(sci_form_core::electrochemistry::RedoxReference {
                oxidized_smiles: oxidized.to_string(),
                reduced_smiles: reduced.to_string(),
                n_electrons,
                potential_v: potential,
            })
        }
        (None, None, None) => None,
        _ => {
            return Err(value_error(
                "reference_oxidized, reference_reduced and reference_potential must be supplied together",
            ))
        }
    };
    let config = sci_form_core::electrochemistry::ElectrochemistryConfig {
        method: method(method_name)?,
        n_conformers: n_conformers as usize,
        ..Default::default()
    };
    let mut inputs = vec![oxidized_smiles, reduced_smiles];
    inputs.extend(reference_oxidized.into_iter().chain(reference_reduced));
    crate::errors::warn_dropped_fragments_in(&inputs)?;
    let result = sci_form_core::compute_redox_potential(
        oxidized_smiles,
        reduced_smiles,
        n_electrons,
        reference.as_ref(),
        &config,
    )
    .map_err(core_error)?;
    Ok(RedoxResultPy {
        potential_vs_reference_v: result.potential_vs_reference_v,
        absolute_potential_v: result.absolute_potential_v,
        delta_g_kcal_mol: result.delta_g_kcal_mol,
        n_electrons: result.n_electrons,
        relative: result.relative,
        reference: result.reference.map(|reference| RedoxReferenceResultPy {
            oxidized_smiles: reference.oxidized_smiles,
            reduced_smiles: reference.reduced_smiles,
            potential_v: reference.potential_v,
            delta_g_kcal_mol: reference.delta_g_kcal_mol,
            oxidized_energy_kcal_mol: reference.oxidized.selected_kcal_mol,
            reduced_energy_kcal_mol: reference.reduced.selected_kcal_mol,
            oxidized_spread_kcal_mol: reference.oxidized.spread_kcal_mol,
            reduced_spread_kcal_mol: reference.reduced.spread_kcal_mol,
        }),
        oxidized_smiles: result.oxidized_smiles,
        reduced_smiles: result.reduced_smiles,
        reference_absolute_potential_v: result.reference_absolute_potential_v,
        oxidized_energy_kcal_mol: result.oxidized.selected_kcal_mol,
        reduced_energy_kcal_mol: result.reduced.selected_kcal_mol,
        notes: result.notes,
    })
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(compute_pka, m)?)?;
    m.add_function(wrap_pyfunction!(compute_calibrated_pka, m)?)?;
    m.add_function(wrap_pyfunction!(compute_redox_potential, m)?)?;
    m.add_class::<PkaResultPy>()?;
    m.add_class::<CalibratedPkaResultPy>()?;
    m.add_class::<PkaReferenceResultPy>()?;
    m.add_class::<RedoxResultPy>()?;
    m.add_class::<RedoxReferenceResultPy>()?;
    Ok(())
}
