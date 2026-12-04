//! `sci-form-conformer` — ETKDG embedding, distance geometry and alignment.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

pub use error::SciFormError;
pub use sci_form_core::{
    alignment, canonical_smiles, clustering, distgeom, error, experimental_status, fd_gradient,
    geometry, graph, method, rings, smiles, stereo, topology, units, validation, ConformerResult,
};
pub use sci_form_ff::forcefield;

pub mod conformer;
pub mod etkdg;
pub mod sdr;
pub mod smarts;
pub mod smirks;

/// Generate a 3D conformer from a SMILES string.
pub fn embed(smiles: &str, seed: u64) -> ConformerResult {
    #[cfg(not(target_arch = "wasm32"))]
    let start = std::time::Instant::now();
    let mol = match graph::Molecule::from_smiles(smiles) {
        Ok(molecule) => molecule,
        Err(error) => {
            return ConformerResult {
                smiles: smiles.to_string(),
                num_atoms: 0,
                coords: Vec::new(),
                elements: Vec::new(),
                bonds: Vec::new(),
                error: Some(error),
                #[cfg(not(target_arch = "wasm32"))]
                time_ms: start.elapsed().as_secs_f64() * 1000.0,
                #[cfg(target_arch = "wasm32")]
                time_ms: 0.0,
            }
        }
    };
    let n = mol.graph.node_count();
    let elements: Vec<u8> = (0..n)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();
    let bonds: Vec<(usize, usize, String)> = mol
        .graph
        .edge_indices()
        .map(|edge| {
            let (a, b) = mol.graph.edge_endpoints(edge).unwrap();
            let order = match mol.graph[edge].order {
                graph::BondOrder::Single => "SINGLE",
                graph::BondOrder::Double => "DOUBLE",
                graph::BondOrder::Triple => "TRIPLE",
                graph::BondOrder::Aromatic => "AROMATIC",
                graph::BondOrder::Unknown => "UNKNOWN",
                _ => "UNKNOWN",
            };
            (a.index(), b.index(), order.to_string())
        })
        .collect();
    let mut last_error = String::new();
    for retry in 0..3u64 {
        let current_seed = seed.wrapping_add(retry.wrapping_mul(997));
        match conformer::generate_3d_conformer(&mol, current_seed) {
            Ok(coords) => {
                let mut flat = Vec::with_capacity(n * 3);
                for i in 0..n {
                    flat.push(coords[(i, 0)] as f64);
                    flat.push(coords[(i, 1)] as f64);
                    flat.push(coords[(i, 2)] as f64);
                }
                return ConformerResult {
                    smiles: smiles.to_string(),
                    num_atoms: n,
                    coords: flat,
                    elements,
                    bonds,
                    error: None,
                    #[cfg(not(target_arch = "wasm32"))]
                    time_ms: start.elapsed().as_secs_f64() * 1000.0,
                    #[cfg(target_arch = "wasm32")]
                    time_ms: 0.0,
                };
            }
            Err(error) => last_error = error,
        }
    }
    ConformerResult {
        smiles: smiles.to_string(),
        num_atoms: n,
        coords: Vec::new(),
        elements,
        bonds,
        error: Some(last_error),
        #[cfg(not(target_arch = "wasm32"))]
        time_ms: start.elapsed().as_secs_f64() * 1000.0,
        #[cfg(target_arch = "wasm32")]
        time_ms: 0.0,
    }
}

/// Generate multiple conformers and keep one representative per RMSD cluster.
pub fn embed_diverse(
    smiles: &str,
    n_conformers: usize,
    rmsd_cutoff: f64,
    base_seed: u64,
) -> Vec<ConformerResult> {
    let all_results: Vec<ConformerResult> = (0..n_conformers as u64)
        .map(|i| embed(smiles, base_seed.wrapping_add(i)))
        .collect();
    let successful: Vec<(usize, &ConformerResult)> = all_results
        .iter()
        .enumerate()
        .filter(|(_, result)| result.error.is_none() && !result.coords.is_empty())
        .collect();
    if successful.is_empty() {
        return all_results;
    }
    if successful.len() == 1 {
        return successful.into_iter().map(|(_, r)| r.clone()).collect();
    }
    let coords: Vec<Vec<f64>> = successful
        .iter()
        .map(|(_, result)| result.coords.clone())
        .collect();
    let cluster = clustering::butina_cluster(&coords, rmsd_cutoff);
    cluster
        .centroid_indices
        .iter()
        .map(|&index| {
            let (original, _) = successful[index];
            all_results[original].clone()
        })
        .collect()
}

/// Checked variant of [`embed_diverse`].
pub fn embed_diverse_checked(
    smiles: &str,
    n_conformers: usize,
    rmsd_cutoff: f64,
    base_seed: u64,
) -> Result<Vec<ConformerResult>, SciFormError> {
    clustering::validate_rmsd_cutoff(rmsd_cutoff).map_err(SciFormError::validation)?;
    Ok(embed_diverse(smiles, n_conformers, rmsd_cutoff, base_seed))
}
