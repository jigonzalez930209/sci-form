//! NMR: chemical shifts, J-couplings, spectra, HOSE codes.

use pyo3::prelude::*;
use pyo3::types::PyDict;

#[pyclass(name = "ChemicalShift")]
#[derive(Clone)]
pub(crate) struct ChemicalShiftPy {
    #[pyo3(get)]
    atom_index: usize,
    #[pyo3(get)]
    element: u8,
    #[pyo3(get)]
    shift_ppm: f64,
    #[pyo3(get)]
    environment: String,
    #[pyo3(get)]
    confidence: f64,
}

#[pyclass(name = "NmrShiftResult")]
#[derive(Clone)]
pub(crate) struct NmrShiftResultPy {
    #[pyo3(get)]
    h_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    c_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    f_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    p_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    n_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    b_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    si_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    se_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    o_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    s_shifts: Vec<ChemicalShiftPy>,
    #[pyo3(get)]
    other_shifts: Vec<NucleusShiftSeriesPy>,
    #[pyo3(get)]
    notes: Vec<String>,
}

#[pyclass(name = "NucleusShiftSeries")]
#[derive(Clone)]
pub(crate) struct NucleusShiftSeriesPy {
    #[pyo3(get)]
    nucleus: String,
    #[pyo3(get)]
    shifts: Vec<ChemicalShiftPy>,
}

#[pyclass(name = "JCoupling")]
#[derive(Clone)]
pub(crate) struct JCouplingPy {
    #[pyo3(get)]
    h1_index: usize,
    #[pyo3(get)]
    h2_index: usize,
    #[pyo3(get)]
    j_hz: f64,
    #[pyo3(get)]
    n_bonds: usize,
    #[pyo3(get)]
    coupling_type: String,
}

#[pyclass(name = "NmrPeak")]
#[derive(Clone)]
pub(crate) struct NmrPeakPy {
    #[pyo3(get)]
    shift_ppm: f64,
    #[pyo3(get)]
    intensity: f64,
    #[pyo3(get)]
    atom_index: usize,
    #[pyo3(get)]
    multiplicity: String,
    #[pyo3(get)]
    environment: String,
}

#[pyclass(name = "NmrSpectrum")]
#[derive(Clone)]
pub(crate) struct NmrSpectrumPy {
    #[pyo3(get)]
    ppm_axis: Vec<f64>,
    #[pyo3(get)]
    intensities: Vec<f64>,
    #[pyo3(get)]
    peaks: Vec<NmrPeakPy>,
    #[pyo3(get)]
    nucleus: String,
    #[pyo3(get)]
    gamma: f64,
    #[pyo3(get)]
    notes: Vec<String>,
}

#[pyclass(name = "GiaoNmrEntry")]
#[derive(Clone)]
pub(crate) struct GiaoNmrEntryPy {
    #[pyo3(get)]
    atom_index: usize,
    #[pyo3(get)]
    element: u8,
    #[pyo3(get)]
    tensor: Vec<Vec<f64>>,
    #[pyo3(get)]
    isotropic: f64,
    #[pyo3(get)]
    anisotropy: f64,
    #[pyo3(get)]
    chemical_shift: f64,
}

#[pyclass(name = "GiaoNmrResult")]
#[derive(Clone)]
pub(crate) struct GiaoNmrResultPy {
    #[pyo3(get)]
    nucleus: String,
    #[pyo3(get)]
    target_atomic_number: u8,
    #[pyo3(get)]
    method: String,
    #[pyo3(get)]
    basis_set: String,
    #[pyo3(get)]
    charge: i32,
    #[pyo3(get)]
    multiplicity: u32,
    #[pyo3(get)]
    scf_converged: bool,
    #[pyo3(get)]
    scf_iterations: usize,
    #[pyo3(get)]
    total_energy_hartree: f64,
    #[pyo3(get)]
    n_basis: usize,
    #[pyo3(get)]
    n_target_atoms: usize,
    #[pyo3(get)]
    chemical_shifts: Vec<f64>,
    #[pyo3(get)]
    shieldings: Vec<GiaoNmrEntryPy>,
    #[pyo3(get)]
    fallback_elements: Vec<u8>,
    #[pyo3(get)]
    notes: Vec<String>,
}

fn map_shifts(shifts: &[sci_form_core::nmr::ChemicalShift]) -> Vec<ChemicalShiftPy> {
    shifts
        .iter()
        .map(|s| ChemicalShiftPy {
            atom_index: s.atom_index,
            element: s.element,
            shift_ppm: s.shift_ppm,
            environment: s.environment.clone(),
            confidence: s.confidence,
        })
        .collect()
}

fn map_shift_series(
    series: &[sci_form_core::nmr::NucleusShiftSeries],
) -> Vec<NucleusShiftSeriesPy> {
    series
        .iter()
        .map(|entry| NucleusShiftSeriesPy {
            nucleus: entry.nucleus.canonical().to_string(),
            shifts: map_shifts(&entry.shifts),
        })
        .collect()
}

fn map_giao_result(result: sci_form_core::GiaoNmrResult) -> GiaoNmrResultPy {
    GiaoNmrResultPy {
        nucleus: result.nucleus,
        target_atomic_number: result.target_atomic_number,
        method: result.method,
        basis_set: result.basis_set,
        charge: result.charge,
        multiplicity: result.multiplicity,
        scf_converged: result.scf_converged,
        scf_iterations: result.scf_iterations,
        total_energy_hartree: result.total_energy_hartree,
        n_basis: result.n_basis,
        n_target_atoms: result.n_target_atoms,
        chemical_shifts: result.chemical_shifts,
        shieldings: result
            .shieldings
            .into_iter()
            .map(|entry| GiaoNmrEntryPy {
                atom_index: entry.atom_index,
                element: entry.element,
                tensor: entry.tensor.iter().map(|row| row.to_vec()).collect(),
                isotropic: entry.isotropic,
                anisotropy: entry.anisotropy,
                chemical_shift: entry.chemical_shift,
            })
            .collect(),
        fallback_elements: result.fallback_elements,
        notes: result.notes,
    }
}

/// Predict the shifts of every NMR-active nucleus in the molecule.
///
/// Args:
///     smiles: Molecule. Atom indices in the result follow it.
///     solvent: "chloroform", "dmso" or "water" (or a name such as "DMSO-d6").
///         Moves O-H, N-H and S-H protons.
///     ph: pH of an aqueous sample; averages over the protonated forms and
///         sets the solvent to water.
///     pka: pKa by atom index, in place of the class values used with `ph`.
///     coords: Flat coordinates in Å of every atom, hydrogens included. Adds
///         ring currents and axial/equatorial positions of that conformer.
#[pyfunction]
#[pyo3(signature = (smiles, solvent="chloroform", ph=None, pka=None, coords=None))]
fn predict_nmr_shifts(
    smiles: &str,
    solvent: &str,
    ph: Option<f64>,
    pka: Option<std::collections::BTreeMap<usize, f64>>,
    coords: Option<Vec<f64>>,
) -> PyResult<NmrShiftResultPy> {
    crate::errors::warn_dropped_fragments(smiles)?;
    let positions = match coords {
        Some(coords) if !coords.len().is_multiple_of(3) => {
            return Err(crate::errors::value_error(format!(
                "Invalid 'coords' length {}. Expected a multiple of 3 (x, y, z triplets).",
                coords.len()
            )))
        }
        Some(coords) => Some(coords.as_chunks::<3>().0.to_vec()),
        None => None,
    };
    let conditions = sci_form_core::nmr::ShiftConditions {
        solvent: sci_form_core::nmr::NmrSolvent::parse(solvent)
            .map_err(crate::errors::core_error)?,
        ph,
        pka: pka.unwrap_or_default().into_iter().collect(),
        positions,
    };
    sci_form_core::predict_nmr_shifts_with_conditions(smiles, &conditions)
        .map(|r| NmrShiftResultPy {
            h_shifts: map_shifts(&r.h_shifts),
            c_shifts: map_shifts(&r.c_shifts),
            f_shifts: map_shifts(&r.f_shifts),
            p_shifts: map_shifts(&r.p_shifts),
            n_shifts: map_shifts(&r.n_shifts),
            b_shifts: map_shifts(&r.b_shifts),
            si_shifts: map_shifts(&r.si_shifts),
            se_shifts: map_shifts(&r.se_shifts),
            o_shifts: map_shifts(&r.o_shifts),
            s_shifts: map_shifts(&r.s_shifts),
            other_shifts: map_shift_series(&r.other_shifts),
            notes: r.notes,
        })
        .map_err(|e| {
            if e.is_validation() {
                crate::errors::core_error(e)
            } else {
                crate::errors::smiles_or_engine_error(e, smiles)
            }
        })
}

#[pyfunction]
fn predict_nmr_shifts_for_nucleus(smiles: &str, nucleus: &str) -> PyResult<Vec<ChemicalShiftPy>> {
    crate::errors::warn_dropped_fragments(smiles)?;
    sci_form_core::predict_nmr_shifts_for_nucleus(smiles, nucleus)
        .map(|shifts| map_shifts(&shifts))
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

#[pyfunction]
#[pyo3(signature = (elements, coords, nucleus="1H", charge=0, multiplicity=1, max_scf_iter=100, allow_basis_fallback=false, use_parallel_eri=false, options=None))]
fn compute_giao_nmr(
    elements: Vec<u8>,
    coords: Vec<f64>,
    nucleus: &str,
    charge: i32,
    multiplicity: u32,
    max_scf_iter: i64,
    allow_basis_fallback: bool,
    use_parallel_eri: bool,
    options: Option<&Bound<'_, PyDict>>,
) -> PyResult<GiaoNmrResultPy> {
    // The optional `options` mapping overrides the positional arguments
    // (blocker C-M3).
    const KEYS: &[&str] = &[
        "nucleus",
        "charge",
        "multiplicity",
        "max_scf_iter",
        "allow_basis_fallback",
        "use_parallel_eri",
    ];
    crate::options::reject_unknown(options, KEYS)?;
    let nucleus = &crate::options::str_from(options, "nucleus", nucleus)?;
    let nucleus = nucleus.as_str();
    let charge = crate::options::i32_from(options, "charge", charge)?;
    let multiplicity = u32::try_from(crate::options::usize_from(
        options,
        "multiplicity",
        multiplicity as usize,
    )?)
    .map_err(|_| crate::errors::value_error("multiplicity is too large"))?;
    if multiplicity == 0 {
        return Err(crate::errors::value_error("multiplicity must be >= 1"));
    }
    if max_scf_iter < 1 {
        return Err(crate::errors::value_error("max_scf_iter must be >= 1"));
    }
    let max_scf_iter = crate::options::usize_from(options, "max_scf_iter", max_scf_iter as usize)?;
    crate::errors::check_coords_len(&coords, elements.len())?;
    if elements.is_empty() {
        return Err(crate::errors::value_error(
            "empty geometry: at least one atom is required",
        ));
    }
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(crate::errors::value_error("coordinates must be finite"));
    }
    let positions: Vec<[f64; 3]> = coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    let config = sci_form_core::GiaoNmrConfig {
        charge,
        multiplicity,
        max_scf_iterations: max_scf_iter,
        use_parallel_eri,
        allow_basis_fallback,
    };

    sci_form_core::compute_giao_nmr_configured(&elements, &positions, nucleus, &config)
        .map(map_giao_result)
        .map_err(crate::errors::core_error)
}

#[pyfunction]
#[pyo3(signature = (smiles, coords=vec![]))]
fn predict_nmr_couplings(smiles: &str, coords: Vec<f64>) -> PyResult<Vec<JCouplingPy>> {
    crate::errors::warn_dropped_fragments(smiles)?;
    if !coords.len().is_multiple_of(3) {
        return Err(crate::errors::value_error(format!(
            "Invalid 'coords' length {}. Expected a multiple of 3 (x, y, z triplets).",
            coords.len()
        )));
    }
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(crate::errors::value_error("coordinates must be finite"));
    }
    let positions: Vec<[f64; 3]> = coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    if !positions.is_empty() {
        // The core validates the geometry too, but its message leaks the
        // Rust field name `positions`; the binding reports the canonical
        // message instead (blocker C-H9).
        let n_atoms = sci_form_core::parse(smiles)
            .map(|m| m.graph.node_count())
            .map_err(|e| crate::errors::value_error(crate::errors::smiles_error(&e, smiles)))?;
        if positions.len() != n_atoms {
            return Err(crate::errors::value_error(format!(
                "Invalid 'coords' length {}. Expected {} values (3 per atom).",
                coords.len(),
                n_atoms * 3
            )));
        }
    }
    sci_form_core::predict_nmr_couplings(smiles, &positions)
        .map(|couplings| {
            couplings
                .iter()
                .map(|c| JCouplingPy {
                    h1_index: c.h1_index,
                    h2_index: c.h2_index,
                    j_hz: c.j_hz,
                    n_bonds: c.n_bonds,
                    coupling_type: c.coupling_type.clone(),
                })
                .collect()
        })
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

/// Predict J-couplings averaged over a conformer ensemble (Boltzmann weighting).
///
/// `conformer_coords` is a list of conformers, each a flat xyz coordinate
/// array; `energies_kcal` holds the corresponding conformer energies in
/// kcal/mol.
#[pyfunction]
#[pyo3(signature = (smiles, conformer_coords, energies_kcal, temperature_k=298.15))]
fn compute_ensemble_j_couplings(
    smiles: &str,
    conformer_coords: Vec<Vec<f64>>,
    energies_kcal: Vec<f64>,
    temperature_k: f64,
) -> PyResult<Vec<JCouplingPy>> {
    sci_form_core::compute_ensemble_j_couplings(
        smiles,
        &conformer_coords,
        &energies_kcal,
        temperature_k,
    )
    .map(|couplings| {
        couplings
            .iter()
            .map(|c| JCouplingPy {
                h1_index: c.h1_index,
                h2_index: c.h2_index,
                j_hz: c.j_hz,
                n_bonds: c.n_bonds,
                coupling_type: c.coupling_type.clone(),
            })
            .collect()
    })
    .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

#[pyfunction]
#[pyo3(signature = (smiles, coords=vec![], nucleus="1H", gamma=0.02, ppm_min=0.0, ppm_max=12.0, n_points=1000))]
fn compute_nmr_spectrum(
    smiles: &str,
    coords: Vec<f64>,
    nucleus: &str,
    gamma: f64,
    ppm_min: f64,
    ppm_max: f64,
    n_points: i64,
) -> PyResult<NmrSpectrumPy> {
    crate::errors::warn_dropped_fragments(smiles)?;
    if n_points < 2 {
        return Err(crate::errors::value_error(format!(
            "n_points must be >= 2 (got {n_points})"
        )));
    }
    let n_points = n_points as usize;
    if !coords.len().is_multiple_of(3) {
        return Err(crate::errors::value_error(format!(
            "Invalid 'coords' length {}. Expected a multiple of 3 (x, y, z triplets).",
            coords.len()
        )));
    }
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(crate::errors::value_error("coordinates must be finite"));
    }
    sci_form_core::nmr::validate_nmr_spectrum_params(gamma, ppm_min, ppm_max, n_points)
        .map_err(crate::errors::value_error)?;
    let positions: Vec<[f64; 3]> = coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    sci_form_core::compute_nmr_spectrum_with_coords(
        smiles, &positions, nucleus, gamma, ppm_min, ppm_max, n_points,
    )
    .map(|r| NmrSpectrumPy {
        ppm_axis: r.ppm_axis,
        intensities: r.intensities,
        peaks: r
            .peaks
            .iter()
            .map(|p| NmrPeakPy {
                shift_ppm: p.shift_ppm,
                intensity: p.intensity,
                atom_index: p.atom_index,
                multiplicity: p.multiplicity.clone(),
                environment: p.environment.clone(),
            })
            .collect(),
        nucleus: format!("{:?}", r.nucleus),
        gamma: r.gamma,
        notes: r.notes,
    })
    .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

#[pyfunction]
#[pyo3(signature = (smiles, max_radius=2))]
fn compute_hose_codes(smiles: &str, max_radius: i64) -> PyResult<Vec<(usize, u8, String)>> {
    crate::errors::warn_dropped_fragments(smiles)?;
    if max_radius < 1 {
        return Err(crate::errors::value_error("max_radius must be >= 1"));
    }
    let max_radius = max_radius as usize;
    sci_form_core::compute_hose_codes(smiles, max_radius)
        .map(|codes| {
            codes
                .iter()
                .map(|c| (c.atom_index, c.element, c.full_code.clone()))
                .collect()
        })
        .map_err(crate::errors::core_error)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(predict_nmr_shifts, m)?)?;
    m.add_function(wrap_pyfunction!(predict_nmr_shifts_for_nucleus, m)?)?;
    m.add_function(wrap_pyfunction!(compute_giao_nmr, m)?)?;
    m.add_function(wrap_pyfunction!(predict_nmr_couplings, m)?)?;
    m.add_function(wrap_pyfunction!(compute_ensemble_j_couplings, m)?)?;
    m.add_function(wrap_pyfunction!(compute_nmr_spectrum, m)?)?;
    m.add_function(wrap_pyfunction!(compute_hose_codes, m)?)?;
    m.add_class::<ChemicalShiftPy>()?;
    m.add_class::<NucleusShiftSeriesPy>()?;
    m.add_class::<NmrShiftResultPy>()?;
    m.add_class::<JCouplingPy>()?;
    m.add_class::<NmrPeakPy>()?;
    m.add_class::<NmrSpectrumPy>()?;
    m.add_class::<GiaoNmrEntryPy>()?;
    m.add_class::<GiaoNmrResultPy>()?;
    Ok(())
}
