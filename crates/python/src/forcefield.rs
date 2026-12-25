//! UFF, MMFF94, and empirical pKa bindings.

use pyo3::prelude::*;

#[pyclass(name = "UffHeuristicEnergy")]
#[derive(Clone)]
pub(crate) struct UffHeuristicEnergyPy {
    #[pyo3(get)]
    raw_energy_kcal_mol: f64,
    #[pyo3(get)]
    aromatic_stabilization_kcal_mol: f64,
    #[pyo3(get)]
    corrected_energy_kcal_mol: f64,
    #[pyo3(get)]
    aromatic_bond_count: usize,
    #[pyo3(get)]
    notes: Vec<String>,
}

#[pyclass(name = "EmpiricalPkaSite")]
#[derive(Clone)]
pub(crate) struct EmpiricalPkaSitePy {
    #[pyo3(get)]
    atom_index: usize,
    #[pyo3(get)]
    site_type: String,
    #[pyo3(get)]
    environment: String,
    #[pyo3(get)]
    estimated_pka: f64,
    #[pyo3(get)]
    confidence: f64,
}

#[pyclass(name = "EmpiricalPkaResult")]
#[derive(Clone)]
pub(crate) struct EmpiricalPkaResultPy {
    #[pyo3(get)]
    acidic_sites: Vec<EmpiricalPkaSitePy>,
    #[pyo3(get)]
    basic_sites: Vec<EmpiricalPkaSitePy>,
    #[pyo3(get)]
    notes: Vec<String>,
}

#[pyfunction]
fn compute_uff_energy(smiles: &str, coords: &Bound<'_, PyAny>) -> PyResult<f64> {
    let coords = crate::coords::extract_coords_flat(coords)?;
    sci_form_core::compute_uff_energy(smiles, &coords)
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

/// UFF energy and its Cartesian gradient (kcal/mol, kcal/mol/Å).
///
/// The gradient is the derivative of the same UFF surface used by
/// [`compute_uff_energy`]; `gradient[3*i + k]` is dE/dx for atom `i`.
#[pyfunction]
fn compute_uff_gradient(smiles: &str, coords: &Bound<'_, PyAny>) -> PyResult<(f64, Vec<f64>)> {
    let coords = crate::coords::extract_coords_flat(coords)?;
    let mol = sci_form_core::parse(smiles)
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))?;
    let n_atoms = mol.graph.node_count();
    if coords.len() != n_atoms * 3 {
        return Err(crate::errors::value_error(format!(
            "coords length {} != 3 * atoms {}",
            coords.len(),
            n_atoms
        )));
    }
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(crate::errors::value_error("coordinates must be finite"));
    }
    let force_field = sci_form_core::forcefield::builder::build_uff_force_field(&mol);
    let mut gradient = vec![0.0; coords.len()];
    let energy = force_field.compute_system_energy_and_gradients(&coords, &mut gradient);
    if !energy.is_finite() || gradient.iter().any(|value| !value.is_finite()) {
        return Err(crate::errors::engine_error(
            "UFF energy or gradient is not finite",
        ));
    }
    Ok((energy, gradient))
}

/// Per-term-type UFF energy breakdown (kcal/mol).
///
/// The terms are `bond`, `angle`, `torsion`, `inversion` and `vdw` (plus any
/// diagnostic term), in first-seen order; the values sum to
/// `compute_uff_energy`.
#[pyfunction]
fn compute_uff_energy_breakdown(smiles: &str, coords: Vec<f64>) -> PyResult<Vec<(String, f64)>> {
    sci_form_core::compute_uff_energy_breakdown(smiles, &coords)
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

/// Per-term-type MMFF94 energy breakdown (kcal/mol).
///
/// The values sum to `compute_mmff94_energy`.
#[pyfunction]
fn compute_mmff94_energy_breakdown(smiles: &str, coords: Vec<f64>) -> PyResult<Vec<(String, f64)>> {
    sci_form_core::compute_mmff94_energy_breakdown(smiles, &coords)
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

#[pyfunction]
fn compute_uff_energy_with_aromatic_heuristics(
    smiles: &str,
    coords: Vec<f64>,
) -> PyResult<UffHeuristicEnergyPy> {
    sci_form_core::compute_uff_energy_with_aromatic_heuristics(smiles, &coords)
        .map(|r| UffHeuristicEnergyPy {
            raw_energy_kcal_mol: r.raw_energy_kcal_mol,
            aromatic_stabilization_kcal_mol: r.aromatic_stabilization_kcal_mol,
            corrected_energy_kcal_mol: r.corrected_energy_kcal_mol,
            aromatic_bond_count: r.aromatic_bond_count,
            notes: r.notes,
        })
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

#[pyfunction]
fn compute_empirical_pka(smiles: &str) -> PyResult<EmpiricalPkaResultPy> {
    crate::errors::warn_dropped_fragments(smiles)?;
    sci_form_core::compute_empirical_pka(smiles)
        .map(|r| {
            let map_site = |s: sci_form_core::reactivity::EmpiricalPkaSite| EmpiricalPkaSitePy {
                atom_index: s.atom_index,
                site_type: s.site_type,
                environment: s.environment,
                estimated_pka: s.estimated_pka,
                confidence: s.confidence,
            };
            EmpiricalPkaResultPy {
                acidic_sites: r.acidic_sites.into_iter().map(map_site).collect(),
                basic_sites: r.basic_sites.into_iter().map(map_site).collect(),
                notes: r.notes,
            }
        })
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

#[pyfunction]
fn compute_mmff94_energy(smiles: &str, coords: &Bound<'_, PyAny>) -> PyResult<f64> {
    let coords = crate::coords::extract_coords_flat(coords)?;
    sci_form_core::compute_mmff94_energy(smiles, &coords)
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(compute_uff_energy, m)?)?;
    m.add_function(wrap_pyfunction!(compute_uff_gradient, m)?)?;
    m.add_function(wrap_pyfunction!(compute_uff_energy_breakdown, m)?)?;
    m.add_function(wrap_pyfunction!(compute_mmff94_energy_breakdown, m)?)?;
    m.add_function(wrap_pyfunction!(
        compute_uff_energy_with_aromatic_heuristics,
        m
    )?)?;
    m.add_function(wrap_pyfunction!(compute_empirical_pka, m)?)?;
    m.add_function(wrap_pyfunction!(compute_mmff94_energy, m)?)?;
    m.add_class::<UffHeuristicEnergyPy>()?;
    m.add_class::<EmpiricalPkaSitePy>()?;
    m.add_class::<EmpiricalPkaResultPy>()?;
    Ok(())
}
