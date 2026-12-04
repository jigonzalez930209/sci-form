//! `sci-form-spectroscopy` — IR, NMR, Raman, EPR and XPS pipelines.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub use ir::compute_vibrational_analysis_uff;
pub use raman::compute_raman_spectrum;
pub use sci_form_core::{
    alignment, canonical_smiles, clustering, distgeom, error, geometry, graph, method, rings,
    smiles, stereo, topology, units, validation,
};
pub use sci_form_dynamics::dynamics;
pub use sci_form_ff::compute_charges;
pub use sci_form_ff::{charges, forcefield, solvation, solvation_alpb};
pub use sci_form_qm::{
    compute_uhf, dipole, dos, eht, esp, hf, materials, pm3, population, reactivity, scf, xtb,
};

/// UFF energy from a flat coordinate buffer.
pub fn compute_uff_energy(smiles: &str, coords: &[f64]) -> Result<f64, SciFormError> {
    sci_form_ff::compute_uff_energy_flat(smiles, coords)
}

pub mod epr;
pub mod ir;
pub mod nmr;
pub mod raman;
pub mod spectroscopy;
pub mod vcd_roa;
pub mod xps;

#[cfg(feature = "alpha-nmr-all")]
pub mod nmr_all;

pub use error::SciFormError;

#[cfg(test)]
pub use sci_form_conformer::embed;

/// Generate a complete NMR spectrum from a SMILES string.
pub fn compute_nmr_spectrum(
    smiles: &str,
    nucleus: &str,
    gamma: f64,
    ppm_min: f64,
    ppm_max: f64,
    n_points: usize,
) -> Result<nmr::NmrSpectrum, SciFormError> {
    compute_nmr_spectrum_with_coords(smiles, &[], nucleus, gamma, ppm_min, ppm_max, n_points)
}

/// Generate a complete NMR spectrum from a SMILES string and optional 3D coordinates.
pub fn compute_nmr_spectrum_with_coords(
    smiles: &str,
    positions: &[[f64; 3]],
    nucleus: &str,
    gamma: f64,
    ppm_min: f64,
    ppm_max: f64,
    n_points: usize,
) -> Result<nmr::NmrSpectrum, SciFormError> {
    nmr::spectrum::validate_nmr_spectrum_params(gamma, ppm_min, ppm_max, n_points)?;
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let molecule = graph::Molecule::from_smiles(smiles)?;
    if !positions.is_empty() {
        let elements: Vec<u8> = (0..molecule.graph.node_count())
            .map(|i| molecule.graph[graph::NodeIndex::new(i)].element)
            .collect();
        validation::validate_geometry(&elements, positions)?;
    }
    let couplings = nmr::predict_j_couplings(&molecule, positions);
    let nucleus = nmr::NmrNucleus::parse(nucleus).map_err(SciFormError::from)?;
    let shifts = nmr::predict_chemical_shifts_for_nucleus(&molecule, nucleus);
    Ok(nmr::spectrum::compute_nmr_spectrum_for_shifts(
        &shifts, &couplings, nucleus, gamma, ppm_min, ppm_max, n_points,
    ))
}
