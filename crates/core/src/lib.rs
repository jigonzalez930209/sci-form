//! `sci-form-core` — the stable molecular foundation of the `sci-form` workspace.
//!
//! This crate owns the data model and the cheap, dependency-light layers:
//!
//! * molecular graphs, SMILES, canonical SMILES, SMARTS/SMIRKS primitives,
//!   stereochemistry and ring perception;
//! * geometry and unit types ([`geometry`], [`units`]);
//! * distance geometry, Kabsch alignment and RMSD clustering;
//! * typed errors ([`error`]) and shared input validation;
//! * standard chemical IO ([`io`]): SDF/MOL, PDB, mmCIF, XYZ and QCSchema.
//!
//! It deliberately has **no** quantum-chemistry, force-field or spectroscopy
//! dependency, so tools that only need molecular parsing compile in a fraction
//! of the full workspace time.

#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub mod alignment;
pub mod canonical_smiles;
pub mod clustering;
pub mod distgeom;
pub mod error;
pub mod experimental_status;
pub mod fd_gradient;
pub mod geometry;
pub mod graph;
pub mod io;
pub mod method;
pub mod periodic_boundary;
pub mod rings;
pub mod safetensors;
pub mod smiles;
pub mod stereo;
pub mod topology;
pub mod units;
pub mod validation;

pub use error::SciFormError;
pub use geometry::{CoordsRef, Geometry, IntoCoordsRef};
pub use units::{Energy, EnergyUnit, Gradient, Length};

use serde::{Deserialize, Serialize};

/// Result of a 3D conformer generation for a single molecule.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConformerResult {
    /// Input SMILES string.
    pub smiles: String,
    /// Number of atoms in the molecule.
    pub num_atoms: usize,
    /// Flat xyz coordinates: [x0, y0, z0, x1, y1, z1, ...].
    /// Empty on failure.
    pub coords: Vec<f64>,
    /// Atom elements (atomic numbers) in the same order as coords.
    pub elements: Vec<u8>,
    /// Bond list as (start_atom, end_atom, order_string).
    pub bonds: Vec<(usize, usize, String)>,
    /// Error message if generation failed.
    pub error: Option<String>,
    /// Generation time in milliseconds.
    pub time_ms: f64,
}

/// Compute an ECFP fingerprint for a SMILES string.
pub fn compute_ecfp(
    smiles: &str,
    radius: usize,
    n_bits: usize,
) -> Result<rings::ecfp::ECFPFingerprint, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    rings::ecfp::validate_ecfp_params(radius, n_bits).map_err(SciFormError::validation)?;
    ecfp_with_isotopes(smiles, radius, n_bits)
}

fn ecfp_with_isotopes(
    smiles: &str,
    radius: usize,
    n_bits: usize,
) -> Result<rings::ecfp::ECFPFingerprint, SciFormError> {
    let (molecule, isotopes) = graph::Molecule::from_smiles_isotopes(smiles)?;
    Ok(rings::ecfp::compute_ecfp_with_isotopes(
        &molecule, &isotopes, radius, n_bits,
    ))
}

/// Compute ECFP fingerprints for a batch of SMILES strings.
pub fn compute_ecfp_batch(
    smiles_list: &[&str],
    radius: usize,
    n_bits: usize,
) -> Result<Vec<rings::ecfp::ECFPFingerprint>, SciFormError> {
    rings::ecfp::validate_ecfp_params(radius, n_bits).map_err(SciFormError::validation)?;
    if let Some(smiles) = smiles_list.iter().find(|smiles| smiles.trim().is_empty()) {
        return Err(SciFormError::parse(format!(
            "empty SMILES: at least one atom is required (got {smiles:?})"
        )));
    }
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        smiles_list
            .par_iter()
            .map(|smiles| ecfp_with_isotopes(smiles, radius, n_bits))
            .collect()
    }
    #[cfg(not(feature = "parallel"))]
    smiles_list
        .iter()
        .map(|smiles| ecfp_with_isotopes(smiles, radius, n_bits))
        .collect()
}
