//! UFF atom typing compatible with the canonical RDKit implementation
//! (`ForceFieldHelpers/UFF/AtomTyper.cpp`).
//!
//! Labels follow `getAtomLabel`: an element symbol plus a hybridization digit
//! (`1` sp, `2` sp2, `3` sp3, `R` conjugated sp2) and, for sulfur/phosphorus,
//! a formal-valence flag (`S_3+6`, `P_3+5`, ...).

use crate::graph::{BondOrder, Hybridization, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;

pub(crate) fn order_value(order: &BondOrder) -> f64 {
    match order {
        BondOrder::Single => 1.0,
        BondOrder::Double => 2.0,
        BondOrder::Triple => 3.0,
        BondOrder::Aromatic => 1.5,
        BondOrder::Unknown => 1.0,
        _ => 1.0,
    }
}

/// Determine whether a given atom is part of an aromatic ring by checking if any of its
/// bonds have `BondOrder::Aromatic`.
pub fn is_atom_aromatic(mol: &Molecule, idx: usize) -> bool {
    let node = NodeIndex::new(idx);
    mol.graph
        .edges(node)
        .any(|e| e.weight().order == BondOrder::Aromatic)
}

/// Total valence as used by RDKit's UFF typer (sum of bond orders, aromatic = 1.5).
pub fn atom_total_valence(mol: &Molecule, idx: usize) -> f64 {
    let node = NodeIndex::new(idx);
    mol.graph
        .edges(node)
        .map(|e| order_value(&e.weight().order))
        .sum()
}

/// Conjugation flags for all edges (parallel to `mol.graph.edge_indices()`),
/// see [`crate::rings::conjugated_bonds`].
pub fn conjugated_bond_flags(mol: &Molecule) -> Vec<bool> {
    crate::rings::conjugated_bonds(mol)
}

/// True when any incident bond of `idx` is conjugated.
pub fn atom_has_conjugated_bond(mol: &Molecule, idx: usize) -> bool {
    let node = NodeIndex::new(idx);
    let flags = conjugated_bond_flags(mol);
    mol.graph
        .edge_references()
        .any(|e| flags[e.id().index()] && (e.source() == node || e.target() == node))
}

/// Whether the UFF typer has a real atom type for `z`.
///
/// Elements outside this set currently fall back to a carbon type in
/// [`assign_uff_type`], so callers that need an honest availability answer
/// (for example `list_neb_backends`) must use this predicate instead.
pub fn is_uff_supported(z: u8) -> bool {
    matches!(
        z,
        1 | 5
            | 6
            | 7
            | 8
            | 9
            | 14
            | 15
            | 16
            | 17
            | 22..=30
            | 32..=35
            | 42
            | 46
            | 47
            | 50..=53
            | 78
            | 79
    )
}

/// Assign a UFF atom type label following RDKit's `getAtomLabel`.
pub fn assign_uff_type(
    element: u8,
    hyb: &Hybridization,
    is_aromatic: bool,
    has_conjugated_bond: bool,
    total_valence: f64,
) -> &'static str {
    match element {
        1 => "H_",
        5 => match hyb {
            Hybridization::SP2 => "B_2",
            _ => "B_3",
        },
        6 => match hyb {
            Hybridization::SP if !is_aromatic => "C_1",
            Hybridization::SP2 => {
                if is_aromatic || has_conjugated_bond {
                    "C_R"
                } else {
                    "C_2"
                }
            }
            _ => "C_3",
        },
        7 => match hyb {
            Hybridization::SP if !is_aromatic => "N_1",
            Hybridization::SP2 => {
                if is_aromatic || has_conjugated_bond {
                    "N_R"
                } else {
                    "N_2"
                }
            }
            _ => "N_3",
        },
        8 => match hyb {
            Hybridization::SP if !is_aromatic => "O_1",
            Hybridization::SP2 => {
                if is_aromatic || has_conjugated_bond {
                    "O_R"
                } else {
                    "O_2"
                }
            }
            _ => "O_3",
        },
        9 => "F_",
        14 => "Si3",
        15 => match total_valence.round() as i32 {
            3 => "P_3+3",
            // Also phosphonium, which has no type of its own.
            _ => "P_3+5",
        },
        16 => match hyb {
            Hybridization::SP2 => {
                if is_aromatic || has_conjugated_bond {
                    "S_R"
                } else {
                    "S_2"
                }
            }
            _ => match total_valence.round() as i32 {
                6 => "S_3+6",
                4 => "S_3+4",
                2 => "S_3+2",
                // Sulfonium and other valences without a type of their own.
                _ => "S_3+6",
            },
        },
        17 => "Cl",
        // Transition metals
        22 => "Ti3+4",
        23 => "V_3+5",
        24 => "Cr6+3",
        25 => "Mn6+2",
        26 => "Fe3+2",
        27 => "Co6+3",
        28 => "Ni4+2",
        29 => "Cu3+1",
        30 => "Zn3+2",
        // Additional main-group elements
        32 => "Ge3",
        33 => "As3",
        34 => "Se3",
        35 => "Br",
        42 => "Mo3+6",
        46 => "Pd4+2",
        47 => "Ag1+1",
        50 => "Sn3",
        51 => "Sb3",
        52 => "Te3",
        53 => "I_",
        78 => "Pt4+2",
        79 => "Au4+3",
        _ => "C_3",
    }
}

#[cfg(test)]
mod tests {
    use super::is_uff_supported;

    #[test]
    fn uff_support_matches_the_typer_table() {
        for z in [1u8, 5, 6, 7, 8, 9, 14, 15, 16, 17, 22, 26, 35, 53, 78, 79] {
            assert!(is_uff_supported(z), "Z={z} should be supported");
        }
        for z in [
            0u8, 2, 10, 11, 12, 13, 18, 19, 20, 36, 54, 92, 118, 119, 255,
        ] {
            assert!(!is_uff_supported(z), "Z={z} should not be supported");
        }
    }
}
