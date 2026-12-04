//! `sci-form-conformer` — ETKDG embedding, distance geometry and alignment.
#![allow(clippy::too_many_arguments)]
#![allow(clippy::needless_range_loop)]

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
