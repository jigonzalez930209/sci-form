//! The clean-up RDKit runs on a parsed molecule before anything else reads it.

use crate::graph::{BondOrder, Molecule};
use crate::rings::aromaticity::sanitize_aromaticity;
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;

pub(super) fn apply(mol: &mut Molecule) {
    charge_separate_nitro(mol);
    single_out_chain_aromatic_bonds(mol);
    sanitize_aromaticity(mol);
}

/// `N(=O)=O` has no valid valence for nitrogen: write it `[N+](=O)[O-]`.
fn charge_separate_nitro(mol: &mut Molecule) {
    for n in 0..mol.graph.node_count() {
        let n = NodeIndex::new(n);
        if mol.graph[n].element != 7 || mol.graph[n].formal_charge != 0 {
            continue;
        }
        let valence: f64 = mol
            .graph
            .edges(n)
            .map(|edge| match edge.weight().order {
                BondOrder::Double => 2.0,
                BondOrder::Triple => 3.0,
                BondOrder::Aromatic => 1.5,
                _ => 1.0,
            })
            .sum();
        if valence < 5.0 {
            continue;
        }
        let oxo = mol.graph.edges(n).find_map(|edge| {
            let other = if edge.source() == n {
                edge.target()
            } else {
                edge.source()
            };
            (edge.weight().order == BondOrder::Double && mol.graph[other].element == 8)
                .then_some((edge.id(), other))
        });
        if let Some((bond, oxygen)) = oxo {
            mol.graph[bond].order = BondOrder::Single;
            mol.graph[n].formal_charge = 1;
            mol.graph[oxygen].formal_charge = -1;
        }
    }
}

/// Two aromatic atoms written side by side outside a ring (biphenyl) share a single bond.
fn single_out_chain_aromatic_bonds(mol: &mut Molecule) {
    let chain: Vec<_> = mol
        .graph
        .edge_indices()
        .filter(|&edge| mol.graph[edge].order == BondOrder::Aromatic)
        .filter(|&edge| {
            let Some((a, b)) = mol.graph.edge_endpoints(edge) else {
                return false;
            };
            // In a ring when the ends stay connected without this bond.
            let without = petgraph::algo::astar(
                &petgraph::visit::EdgeFiltered::from_fn(&mol.graph, |e| e.id() != edge),
                a,
                |node| node == b,
                |_| 1,
                |_| 0,
            );
            without.is_none()
        })
        .collect();
    for edge in chain {
        mol.graph[edge].order = BondOrder::Single;
    }
}
