//! `sci-form-ff` — classical force fields and charges.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub use sci_form_core::{
    alignment, canonical_smiles, clustering, distgeom, error, experimental_status, fd_gradient,
    geometry, graph, io, method, rings, smiles, stereo, topology, units, validation,
};

pub mod charges;
pub mod charges_eeq;
pub mod cpm;
pub mod forcefield;
pub mod optimization;
pub mod potentials;
pub mod solvation;
pub mod solvation_alpb;
pub mod surface;

pub use error::SciFormError;

/// UFF energy from a flat coordinate buffer (kcal/mol).
pub fn compute_uff_energy_flat(smiles: &str, coords: &[f64]) -> Result<f64, SciFormError> {
    let molecule = graph::Molecule::from_smiles(smiles)?;
    let elements: Vec<u8> = molecule
        .graph
        .node_weights()
        .map(|atom| atom.element)
        .collect();
    validation::validate_flat_geometry(&elements, coords).map_err(SciFormError::geometry)?;
    let n = molecule.graph.node_count();
    let force_field = forcefield::builder::build_uff_force_field(&molecule);
    let mut gradient = vec![0.0; n * 3];
    let energy = force_field.compute_system_energy_and_gradients(coords, &mut gradient);
    if !energy.is_finite() {
        return Err(SciFormError::numerical("UFF energy is not finite"));
    }
    Ok(energy)
}

/// MMFF94 energy from a flat coordinate buffer (kcal/mol).
pub fn compute_mmff94_energy_flat(smiles: &str, coords: &[f64]) -> Result<f64, SciFormError> {
    let molecule = graph::Molecule::from_smiles(smiles)?;
    let elements: Vec<u8> = molecule
        .graph
        .node_weights()
        .map(|atom| atom.element)
        .collect();
    validation::validate_flat_geometry(&elements, coords).map_err(SciFormError::geometry)?;
    let terms = forcefield::mmff94::Mmff94Builder::build_typed(
        &molecule,
        forcefield::mmff94::Mmff94Variant::Mmff94,
    );
    let (energy, _gradient) = forcefield::mmff94::Mmff94Builder::total_energy(&terms, coords);
    if !energy.is_finite() {
        return Err(SciFormError::numerical("MMFF94 energy is not finite"));
    }
    Ok(energy)
}

/// Gasteiger partial charges for a SMILES string.
pub fn compute_charges(smiles: &str) -> Result<charges::gasteiger::ChargeResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let molecule = graph::Molecule::from_smiles(smiles)?;
    let n = molecule.graph.node_count();
    let mut elements = Vec::with_capacity(n);
    let mut formal_charges = Vec::with_capacity(n);
    let mut modes = Vec::with_capacity(n);
    for index in 0..n {
        let atom = &molecule.graph[petgraph::graph::NodeIndex::new(index)];
        elements.push(atom.element);
        formal_charges.push(atom.formal_charge);
        modes.push(match atom.hybridization {
            graph::Hybridization::SP => charges::gasteiger::GasteigerMode::Sp,
            graph::Hybridization::SP2 => charges::gasteiger::GasteigerMode::Sp2,
            graph::Hybridization::SP3 => charges::gasteiger::GasteigerMode::Sp3,
            _ => charges::gasteiger::GasteigerMode::Default,
        });
    }
    let bonds: Vec<(usize, usize, u8)> = molecule
        .graph
        .edge_indices()
        .map(|edge| {
            let (a, b) = molecule.graph.edge_endpoints(edge).unwrap();
            let order = match molecule.graph[edge].order {
                graph::BondOrder::Single => 1u8,
                graph::BondOrder::Double => 2,
                graph::BondOrder::Triple => 3,
                graph::BondOrder::Aromatic => 4,
                _ => 1,
            };
            (a.index(), b.index(), order)
        })
        .collect();
    charges::gasteiger::gasteiger_marsili_charges_full(
        &elements,
        &bonds,
        &formal_charges,
        Some(&modes),
        &charges::gasteiger::GasteigerConfig::default(),
    )
    .map_err(SciFormError::from)
}
