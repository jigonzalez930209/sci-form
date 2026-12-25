//! `sci-form-qm` — electronic-structure engines.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub use sci_form_conformer::{embed, embed_diverse, embed_diverse_checked};
pub use sci_form_core::ConformerResult;
pub use sci_form_core::IntoCoordsRef;
pub use sci_form_core::{
    alignment, canonical_smiles, clustering, distgeom, error, experimental_status, fd_gradient,
    geometry, graph, io, method, rings, smiles, stereo, topology, units, validation,
};
pub use sci_form_ff::{
    charges, charges_eeq, cpm, forcefield, optimization, potentials, solvation, solvation_alpb,
    surface,
};

#[cfg(feature = "experimental-ani")]
pub mod ani;
pub mod cga;
pub mod cpm_molecular;
pub mod dipole;
pub mod dispersion;
pub mod dos;
pub mod edl;
pub mod eht;
pub mod esp;
pub mod gpu;
pub mod hf;
pub mod kmesh;
pub mod kpm;
pub mod materials;
pub mod mbh;
pub mod mesh;
pub mod periodic;
pub mod periodic_linear;
pub mod pm3;
pub mod population;
pub mod rand_nla;
pub mod reactivity;
pub mod riemannian;
pub mod rism;
pub mod scf;
pub mod transport;
pub mod xtb;

#[cfg(feature = "alpha-dft")]
pub mod dft;
#[cfg(feature = "alpha-redox-pka")]
pub mod electrochemistry;
#[cfg(feature = "alpha-mp2")]
pub mod mp2;
#[cfg(feature = "alpha-qmmm")]
pub mod qmmm;

pub use error::SciFormError;

/// Compute a PM3 single point.
pub fn compute_pm3<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<pm3::Pm3Result, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    pm3::solve_pm3(elements, &triples).map_err(SciFormError::from)
}

/// Compute a GFN2-xTB single point.
pub fn compute_xtb<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<xtb::XtbResult, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    let gfn2 = xtb::gfn2::solve_gfn2(elements, &triples).map_err(SciFormError::from)?;
    Ok(xtb::XtbResult {
        energy_unit: "eV".to_string(),
        orbital_energies: gfn2.orbital_energies,
        electronic_energy: gfn2.electronic_energy,
        repulsive_energy: gfn2.repulsive_energy,
        total_energy: gfn2.total_energy,
        n_basis: gfn2.n_basis,
        n_electrons: gfn2.n_electrons,
        homo_energy: gfn2.homo_energy,
        lumo_energy: gfn2.lumo_energy,
        gap: gfn2.gap,
        mulliken_charges: gfn2.mulliken_charges,
        scc_iterations: gfn2.scc_iterations,
        converged: gfn2.converged,
        notes: Vec::new(),
    })
}

/// Compute a GFN1-xTB single point.
pub fn compute_gfn1<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<xtb::gfn1::Gfn1Result, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    xtb::gfn1::solve_gfn1(elements, &triples).map_err(SciFormError::from)
}

/// Compute a GFN2-xTB single point (explicit name).
pub fn compute_gfn2<'a>(
    elements: &[u8],
    positions: impl IntoCoordsRef<'a>,
) -> Result<xtb::gfn2::Gfn2Result, SciFormError> {
    let triples = positions.into_coords_ref().as_triples()?;
    validation::validate_molecular_geometry(elements, &triples)?;
    xtb::gfn2::solve_gfn2(elements, &triples).map_err(SciFormError::from)
}

/// Run an unrestricted Hartree-Fock calculation.
pub fn compute_uhf(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    multiplicity: u32,
) -> Result<scf::uhf::UhfResult, SciFormError> {
    let system =
        scf::types::MolecularSystem::try_from_angstrom(elements, positions, charge, multiplicity)?;
    scf::uhf::run_uhf_parallel(&system).map_err(SciFormError::from)
}

/// Run a restricted open-shell Hartree-Fock calculation.
pub fn compute_rohf(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    multiplicity: u32,
) -> Result<scf::uhf::UhfResult, SciFormError> {
    let system =
        scf::types::MolecularSystem::try_from_angstrom(elements, positions, charge, multiplicity)?;
    scf::uhf::run_rohf(&system).map_err(SciFormError::from)
}

/// Run UHF/ROHF with an explicit configuration.
pub fn compute_uhf_configured(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    multiplicity: u32,
    config: &scf::uhf::UhfConfig,
) -> Result<scf::uhf::UhfResult, SciFormError> {
    let system =
        scf::types::MolecularSystem::try_from_angstrom(elements, positions, charge, multiplicity)?;
    scf::uhf::run_uhf(&system, config).map_err(SciFormError::from)
}

/// Run a complete HF-3c calculation.
pub fn compute_hf3c(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &hf::HfConfig,
) -> Result<hf::Hf3cResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    config.validate()?;
    hf::solve_hf3c(elements, positions, config).map_err(SciFormError::from)
}

#[cfg(test)]
pub use sci_form_ff::compute_charges;

/// Analytic GFN1-xTB nuclear gradient (eV/Å).
pub fn compute_gfn1_gradient(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<xtb::gradients::XtbGradientResult, SciFormError> {
    validation::validate_molecular_geometry(elements, positions)?;
    validation::validate_atomic_numbers(elements)?;
    xtb::gfn1::compute_gfn1_gradient(elements, positions).map_err(SciFormError::from)
}

/// Parse a SMILES string into a molecular graph.
pub fn parse(smiles: &str) -> Result<graph::Molecule, SciFormError> {
    graph::Molecule::from_smiles(smiles).map_err(SciFormError::from)
}
