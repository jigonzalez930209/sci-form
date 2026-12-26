//! `sci-form-dynamics` — MD, reaction paths, kinetics and ML potentials.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub use sci_form_conformer::{embed, smirks};
pub use sci_form_core::{
    alignment, canonical_smiles, clustering, distgeom, error, experimental_status, fd_gradient,
    geometry, graph, method, rings, smiles, stereo, topology, units, validation, ConformerResult,
};
pub use sci_form_ff::{
    charges, charges_eeq, cpm, forcefield, optimization, potentials, solvation, solvation_alpb,
    surface,
};
#[cfg(feature = "experimental-ani")]
pub use sci_form_qm::ani;
pub use sci_form_qm::{
    dipole, dos, eht, esp, gpu, hf, kmesh, kpm, materials, mbh, mesh, pm3, population, rand_nla,
    reactivity, riemannian, scf, xtb,
};

pub mod active_learning;
pub mod dynamics;
pub mod dynamics_live;
pub mod enhanced_sampling;
pub mod enhanced_sampling_multi;
pub mod free_energy;
pub mod gcmc;
pub mod gsm;
pub mod imd;
pub mod kinetics;
pub mod kmc;
mod md;
pub mod ml;
pub mod mlip;
pub mod networks;

#[cfg(feature = "mlip-onnx")]
pub mod mlip_onnx;
#[cfg(feature = "mlip-safetensors")]
pub mod mlip_safetensors;

/// Backwards-compatible beta aliases used by kinetics.
pub mod beta {
    pub use sci_form_ff::cpm;
    pub use sci_form_qm::kpm;
    pub use sci_form_qm::{mbh, rand_nla, riemannian};
}

pub use error::SciFormError;

/// UFF energy from a flat coordinate buffer.
pub fn compute_uff_energy(smiles: &str, coords: &[f64]) -> Result<f64, SciFormError> {
    sci_form_ff::compute_uff_energy_flat(smiles, coords)
}

/// MMFF94 energy from a flat coordinate buffer.
pub fn compute_mmff94_energy(smiles: &str, coords: &[f64]) -> Result<f64, SciFormError> {
    sci_form_ff::compute_mmff94_energy_flat(smiles, coords)
}

/// PM3 single point (re-exported from `sci-form-qm`).
pub use sci_form_qm::compute_pm3;
/// GFN2-xTB single point (re-exported from `sci-form-qm`).
pub use sci_form_qm::compute_xtb;

/// Smallest set of smallest rings for a SMILES string.
pub fn compute_sssr(smiles: &str) -> Result<rings::sssr::SssrResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let molecule = graph::Molecule::from_smiles(smiles)?;
    Ok(rings::sssr::compute_sssr(&molecule))
}

/// Energy (kcal/mol) from any NEB-capable backend.
pub fn neb_backend_energy_kcal(
    method: &str,
    smiles: &str,
    coords: &[f64],
) -> Result<f64, SciFormError> {
    dynamics::neb_backend_energy_kcal(method, smiles, coords).map_err(SciFormError::from)
}

type ElementsAndBonds = (Vec<u8>, Vec<(usize, usize, u8)>, Vec<bool>);

fn elements_and_bonds(smiles: &str) -> Result<ElementsAndBonds, SciFormError> {
    let molecule = graph::Molecule::from_smiles(smiles)?;
    let n = molecule.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| molecule.graph[graph::NodeIndex::new(i)].element)
        .collect();
    let bonds: Vec<(usize, usize, u8)> = molecule
        .graph
        .edge_indices()
        .map(|edge| {
            let (a, b) = molecule
                .graph
                .edge_endpoints(edge)
                .expect("edge endpoints exist");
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
    let aromatic_atoms: Vec<bool> = (0..n)
        .map(|i| {
            molecule
                .graph
                .edges(graph::NodeIndex::new(i))
                .any(|edge| matches!(edge.weight().order, graph::BondOrder::Aromatic))
        })
        .collect();
    Ok((elements, bonds, aromatic_atoms))
}

/// Topological polar surface area from a SMILES string.
pub fn compute_tpsa_from_smiles(smiles: &str) -> Result<f64, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let (elements, bonds, _) = elements_and_bonds(smiles)?;
    ml::try_compute_tpsa(&elements, &bonds).map_err(SciFormError::validation)
}

/// Topological polar surface area with explicit validation.
pub fn compute_tpsa_checked(
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
) -> Result<f64, SciFormError> {
    ml::try_compute_tpsa(elements, bonds).map_err(SciFormError::validation)
}

/// Ensemble property prediction from a SMILES string.
pub fn predict_ensemble_from_smiles(smiles: &str) -> Result<ml::EnsembleResult, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let (elements, bonds, aromatic_atoms) = elements_and_bonds(smiles)?;
    ml::predict_ensemble_checked(&elements, &bonds, &[], &aromatic_atoms)
}

/// Evaluate a user-supplied MLIP model through the documented contract.
pub fn evaluate_mlip(
    model: &dyn mlip::MlipModel,
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    cell: Option<&[[f64; 3]; 3]>,
) -> Result<mlip::MlipResult, SciFormError> {
    let manifest = model.manifest();
    manifest.validate()?;
    validation::validate_geometry(elements, positions_angstrom)?;
    validation::validate_atomic_numbers(elements)?;
    if !manifest.covers(elements) {
        let missing: Vec<u8> = elements
            .iter()
            .copied()
            .filter(|z| !manifest.elements.contains(z))
            .collect();
        return Err(SciFormError::unsupported(format!(
            "model '{}' does not cover element(s) {missing:?}",
            manifest.name
        )));
    }
    let result = model.evaluate(elements, positions_angstrom, cell)?;
    if !result.energy_kcal_mol.is_finite() {
        return Err(SciFormError::numerical("MLIP energy is not finite"));
    }
    if result.forces_kcal_mol_per_angstrom.len() != elements.len()
        || result
            .forces_kcal_mol_per_angstrom
            .iter()
            .any(|force| force.iter().any(|value| !value.is_finite()))
    {
        return Err(SciFormError::numerical(
            "MLIP forces must contain one finite vector per atom",
        ));
    }
    if let Some(stress) = result.stress_kcal_mol_per_angstrom3 {
        if stress
            .iter()
            .any(|row| row.iter().any(|value| !value.is_finite()))
        {
            return Err(SciFormError::numerical("MLIP stress is not finite"));
        }
    } else if manifest.supports_stress {
        return Err(SciFormError::numerical(
            "MLIP manifest declares stress but the model returned none",
        ));
    }
    Ok(result)
}
