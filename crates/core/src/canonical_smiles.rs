//! Canonical SMILES generation using the Morgan algorithm.
//!
//! Implements deterministic SMILES output via:
//! 1. Morgan-like atom ranking for canonical numbering
//! 2. DFS traversal of the molecular graph
//! 3. Ring closure handling with minimal digit assignment
//!
//! The output is *canonical* in the sense that it only depends on the
//! molecular graph and not on the order in which the atoms were supplied:
//! the ring-closure digits are handed out in the order in which the ring
//! closures are opened in the output string and every ring-closure bond is
//! written at a deterministic position.

use crate::graph::{BondOrder, BondStereo, ChiralType, Isotopes, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use std::collections::HashMap;

mod writer;

/// Generate a canonical SMILES string for a molecule.
///
/// Uses Morgan-like invariants to produce a deterministic atom ordering,
/// then performs DFS traversal to build the SMILES string.
pub fn to_canonical_smiles(mol: &Molecule) -> String {
    to_canonical_smiles_with_isotopes(mol, &Isotopes::new())
}

/// [`to_canonical_smiles`] for a molecule whose atoms carry `isotopes`.
///
/// Labelled atoms are written in brackets with their mass number, and two
/// isotopologues get different strings.
pub fn to_canonical_smiles_with_isotopes(mol: &Molecule, isotopes: &Isotopes) -> String {
    let n = mol.graph.node_count();
    if n == 0 {
        return String::new();
    }

    let heavy: Vec<usize> = (0..n)
        .filter(|&i| !isotopes.is_implicit_hydrogen(mol, NodeIndex::new(i)))
        .collect();
    if heavy.is_empty() {
        return match n {
            1 => "[H]".to_string(),
            2 => "[H][H]".to_string(),
            _ => String::new(),
        };
    }

    // Atoms the graph cannot tell apart can still differ in their stereochemistry, so
    // where there is some every way of breaking the tie is written and the smallest
    // string kept.
    let stereo = mol
        .graph
        .node_weights()
        .any(|a| a.chiral_tag != ChiralType::Unspecified)
        || mol
            .graph
            .edge_weights()
            .any(|b| b.stereo != BondStereo::None);
    let labellings = if stereo { MAX_LABELLINGS } else { 1 };
    compute_morgan_ranks(mol, isotopes, labellings)
        .into_iter()
        .filter_map(|ranks| {
            // The traversal starts at the atom of lowest rank.
            let start = heavy.iter().copied().min_by_key(|&i| ranks[i])?;
            Some(writer::write(mol, isotopes, &ranks, start))
        })
        .min()
        .unwrap_or_default()
}

/// Generate canonical SMILES for every connected component of a molecule.
///
/// Components are canonicalised independently and joined with `.` in
/// lexicographic order, so salts and other multi-fragment inputs keep **all**
/// atoms instead of silently dropping every component but one.
pub fn to_canonical_smiles_all(mol: &Molecule) -> String {
    to_canonical_smiles_all_with_isotopes(mol, &Isotopes::new())
}

/// [`to_canonical_smiles_all`] for a molecule whose atoms carry `isotopes`.
pub fn to_canonical_smiles_all_with_isotopes(mol: &Molecule, isotopes: &Isotopes) -> String {
    let n = mol.graph.node_count();
    if n == 0 {
        return String::new();
    }
    let mut seen = vec![false; n];
    let mut fragments = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        seen[start] = true;
        let mut component = Vec::new();
        while let Some(atom) = stack.pop() {
            component.push(atom);
            for neighbor in mol.graph.neighbors(NodeIndex::new(atom)) {
                if !seen[neighbor.index()] {
                    seen[neighbor.index()] = true;
                    stack.push(neighbor.index());
                }
            }
        }
        component.sort_unstable();
        let mut sub = Molecule::new("fragment");
        let mut sub_isotopes = Isotopes::new();
        let mut local = HashMap::new();
        for &atom in &component {
            let idx = sub.graph.add_node(mol.graph[NodeIndex::new(atom)].clone());
            sub_isotopes.set(idx, isotopes.get(NodeIndex::new(atom)));
            local.insert(atom, idx);
        }
        // In the order they were added: chiral tags are stated relative to it.
        for edge in mol.graph.edge_references() {
            let ends = (
                local.get(&edge.source().index()),
                local.get(&edge.target().index()),
            );
            if let (Some(&a), Some(&b)) = ends {
                sub.graph.add_edge(a, b, edge.weight().clone());
            }
        }
        fragments.push(to_canonical_smiles_with_isotopes(&sub, &sub_isotopes));
    }
    fragments.sort();
    fragments.join(".")
}

/// How many tie-breaks are tried for one molecule with stereochemistry.
const MAX_LABELLINGS: usize = 128;

/// Compute the canonical atom labellings.
///
/// The Morgan invariants are refined with the Weisfeiler–Leman operator until the
/// partition is stable.  Atoms that remain equivalent (they are related by a molecular
/// symmetry) are separated by *individualisation*: one atom of the first non-singleton
/// cell is given a unique rank and the refinement is repeated, keeping only the
/// individualisations with the smallest signature.  Up to `limit` of the resulting
/// labellings are returned; they depend only on the molecular graph, never on the order
/// in which the atoms were supplied.
fn compute_morgan_ranks(mol: &Molecule, isotopes: &Isotopes, limit: usize) -> Vec<Vec<u64>> {
    let n = mol.graph.node_count();
    let mut pending = vec![refine_to_stability(mol, initial_ranks(mol, isotopes))];
    let mut labellings = Vec::new();
    while let Some(ranks) = pending.pop() {
        if labellings.len() >= limit {
            break;
        }
        // The first cell (ordered by rank value) that holds more than one heavy atom;
        // the cell order is a property of the graph, not of the input order.
        let mut cells: std::collections::BTreeMap<u64, Vec<usize>> =
            std::collections::BTreeMap::new();
        for i in 0..n {
            if !isotopes.is_implicit_hydrogen(mol, NodeIndex::new(i)) {
                cells.entry(ranks[i]).or_default().push(i);
            }
        }
        let Some(members) = cells.into_values().find(|v| v.len() > 1) else {
            labellings.push(ranks);
            continue;
        };
        let candidates: Vec<(Vec<u64>, Vec<u64>)> = members
            .iter()
            .map(|&atom| {
                // Put the chosen atom just before the rest of its cell.
                let keys: Vec<(u64, bool)> = ranks
                    .iter()
                    .enumerate()
                    .map(|(i, &rank)| (rank, i != atom))
                    .collect();
                let candidate = refine_to_stability(mol, dense_ranks(&keys));
                let mut signature = candidate.clone();
                signature.sort_unstable();
                (signature, candidate)
            })
            .collect();
        let smallest = candidates.iter().map(|c| &c.0).min().cloned();
        let mut kept = candidates
            .into_iter()
            .filter(|c| Some(&c.0) == smallest.as_ref())
            .map(|c| c.1);
        if limit == 1 {
            pending.extend(kept.next());
        } else {
            pending.extend(kept);
        }
    }
    labellings
}

/// Initial invariants, compared in this order: heavy-atom degree, atomic number,
/// bond orders, hydrogen count, formal charge, aromaticity.
///
/// Degree comes first so that strings start at the end of a chain.
fn initial_ranks(mol: &Molecule, isotopes: &Isotopes) -> Vec<u64> {
    let keys: Vec<_> = mol
        .graph
        .node_indices()
        .map(|idx| {
            let atom = &mol.graph[idx];
            let h_count = mol
                .graph
                .neighbors(idx)
                .filter(|nb| isotopes.is_implicit_hydrogen(mol, *nb))
                .count();
            // The bond-order sum separates atoms that differ only by the
            // order of their bonds (for example the two terminal oxygens of
            // ozone), which degree alone cannot distinguish.
            let bond_signature: u64 = mol
                .graph
                .edges(idx)
                .map(|edge| order_code(edge.weight().order))
                .sum();
            let is_aromatic = mol
                .graph
                .edges(idx)
                .any(|e| e.weight().order == BondOrder::Aromatic);
            (
                mol.graph.edges(idx).count() - h_count,
                atom.element,
                bond_signature,
                h_count,
                atom.formal_charge,
                is_aromatic,
                isotopes.get(idx),
            )
        })
        .collect();
    dense_ranks(&keys)
}

/// A rank for every atom that depends on the molecular graph and not on the
/// order of its atoms. Heavy atoms get different ranks; those that a symmetry of
/// the graph exchanges are interchangeable in the result.
pub fn canonical_ranks(mol: &Molecule) -> Vec<u64> {
    compute_morgan_ranks(mol, &Isotopes::new(), 1)
        .pop()
        .unwrap_or_default()
}

/// Atoms with the same number have the same surroundings in the whole graph,
/// stereochemistry aside.
pub(crate) fn symmetry_classes(mol: &Molecule, isotopes: &Isotopes) -> Vec<u64> {
    refine_to_stability(mol, initial_ranks(mol, isotopes))
}

fn order_code(order: BondOrder) -> u64 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Aromatic => 4,
        BondOrder::Unknown => 0,
    }
}

/// Replace every key by the number of distinct keys below it.
fn dense_ranks<K: Ord>(keys: &[K]) -> Vec<u64> {
    let mut sorted: Vec<&K> = keys.iter().collect();
    sorted.sort_unstable();
    sorted.dedup();
    keys.iter()
        .map(|key| sorted.partition_point(|k| *k < key) as u64)
        .collect()
}

/// One Weisfeiler–Leman refinement step: rank the atoms by their current rank and
/// then by the sorted ranks of their neighbours. The order of the ranks is kept.
fn refine_ranks(mol: &Molecule, ranks: &[u64]) -> Vec<u64> {
    let keys: Vec<_> = mol
        .graph
        .node_indices()
        .map(|idx| {
            // Bond order is part of the invariant: two atoms with the same
            // neighbours but different bond orders are not equivalent.
            let mut neighbors: Vec<(u64, u64)> = mol
                .graph
                .edges(idx)
                .map(|edge| {
                    (
                        order_code(edge.weight().order),
                        ranks[edge.target().index()],
                    )
                })
                .collect();
            neighbors.sort_unstable();
            (ranks[idx.index()], neighbors)
        })
        .collect();
    dense_ranks(&keys)
}

/// Refine until the partition (the number of distinct ranks) is stable.
fn refine_to_stability(mol: &Molecule, mut ranks: Vec<u64>) -> Vec<u64> {
    let classes = |ranks: &[u64]| ranks.iter().max().copied();
    for _ in 0..ranks.len() {
        let new_ranks = refine_ranks(mol, &ranks);
        let stable = classes(&new_ranks) == classes(&ranks);
        ranks = new_ranks;
        if stable {
            break;
        }
    }
    ranks
}

/// Element symbol for common organic atoms.
pub(crate) fn element_symbol(z: u8) -> &'static str {
    match z {
        1 => "H",
        2 => "He",
        3 => "Li",
        4 => "Be",
        5 => "B",
        6 => "C",
        7 => "N",
        8 => "O",
        9 => "F",
        10 => "Ne",
        11 => "Na",
        12 => "Mg",
        13 => "Al",
        14 => "Si",
        15 => "P",
        16 => "S",
        17 => "Cl",
        18 => "Ar",
        19 => "K",
        20 => "Ca",
        21 => "Sc",
        22 => "Ti",
        23 => "V",
        24 => "Cr",
        25 => "Mn",
        26 => "Fe",
        27 => "Co",
        28 => "Ni",
        29 => "Cu",
        30 => "Zn",
        31 => "Ga",
        32 => "Ge",
        33 => "As",
        34 => "Se",
        35 => "Br",
        36 => "Kr",
        37 => "Rb",
        38 => "Sr",
        39 => "Y",
        40 => "Zr",
        41 => "Nb",
        42 => "Mo",
        43 => "Tc",
        44 => "Ru",
        45 => "Rh",
        46 => "Pd",
        47 => "Ag",
        48 => "Cd",
        49 => "In",
        50 => "Sn",
        51 => "Sb",
        52 => "Te",
        53 => "I",
        54 => "Xe",
        55 => "Cs",
        56 => "Ba",
        57 => "La",
        58 => "Ce",
        59 => "Pr",
        60 => "Nd",
        61 => "Pm",
        62 => "Sm",
        63 => "Eu",
        64 => "Gd",
        65 => "Tb",
        66 => "Dy",
        67 => "Ho",
        68 => "Er",
        69 => "Tm",
        70 => "Yb",
        71 => "Lu",
        72 => "Hf",
        73 => "Ta",
        74 => "W",
        75 => "Re",
        76 => "Os",
        77 => "Ir",
        78 => "Pt",
        79 => "Au",
        80 => "Hg",
        81 => "Tl",
        82 => "Pb",
        83 => "Bi",
        84 => "Po",
        85 => "At",
        86 => "Rn",
        87 => "Fr",
        88 => "Ra",
        89 => "Ac",
        90 => "Th",
        91 => "Pa",
        92 => "U",
        93 => "Np",
        94 => "Pu",
        95 => "Am",
        96 => "Cm",
        97 => "Bk",
        98 => "Cf",
        99 => "Es",
        100 => "Fm",
        101 => "Md",
        102 => "No",
        103 => "Lr",
        104 => "Rf",
        105 => "Db",
        106 => "Sg",
        107 => "Bh",
        108 => "Hs",
        109 => "Mt",
        110 => "Ds",
        111 => "Rg",
        112 => "Cn",
        113 => "Nh",
        114 => "Fl",
        115 => "Mc",
        116 => "Lv",
        117 => "Ts",
        118 => "Og",
        _ => "?",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_supported_atomic_numbers_have_a_symbol() {
        for z in 1..=118 {
            assert_ne!(super::element_symbol(z), "?", "missing symbol for Z={z}");
        }
    }

    #[test]
    fn all_fragments_survive_canonicalisation() {
        let mol = Molecule::from_smiles_all("[Na+].[Cl-]").unwrap();
        let canonical = super::to_canonical_smiles_all(&mol);
        assert_eq!(canonical, "[Cl-].[Na+]");
        let reversed = Molecule::from_smiles_all("[Cl-].[Na+]").unwrap();
        assert_eq!(super::to_canonical_smiles_all(&reversed), canonical);
        assert!(super::to_canonical_smiles_all(&Molecule::new("empty")).is_empty());
    }

    #[test]
    fn test_canonical_ethanol() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let smiles = to_canonical_smiles(&mol);
        assert!(!smiles.is_empty());
        // Should parse back to the same molecule
        let mol2 = Molecule::from_smiles(&smiles).unwrap();
        // Same number of heavy atoms
        let heavy1 = mol
            .graph
            .node_indices()
            .filter(|&i| mol.graph[i].element != 1)
            .count();
        let heavy2 = mol2
            .graph
            .node_indices()
            .filter(|&i| mol2.graph[i].element != 1)
            .count();
        assert_eq!(heavy1, heavy2);
    }

    #[test]
    fn test_canonical_deterministic() {
        let mol1 = Molecule::from_smiles("CCO").unwrap();
        let mol2 = Molecule::from_smiles("OCC").unwrap();
        let s1 = to_canonical_smiles(&mol1);
        let s2 = to_canonical_smiles(&mol2);
        // Both should produce the same canonical SMILES
        assert_eq!(
            s1, s2,
            "Canonical SMILES should be deterministic: {} vs {}",
            s1, s2
        );
    }

    #[test]
    fn test_canonical_benzene() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        let smiles = to_canonical_smiles(&mol);
        assert!(!smiles.is_empty());
        // Parse back should give same number of atoms
        let mol2 = Molecule::from_smiles(&smiles).unwrap();
        let heavy1 = mol
            .graph
            .node_indices()
            .filter(|&i| mol.graph[i].element != 1)
            .count();
        let heavy2 = mol2
            .graph
            .node_indices()
            .filter(|&i| mol2.graph[i].element != 1)
            .count();
        assert_eq!(heavy1, heavy2);
    }

    #[test]
    fn test_canonical_double_bond() {
        let mol = Molecule::from_smiles("C=C").unwrap();
        let smiles = to_canonical_smiles(&mol);
        assert!(
            smiles.contains('='),
            "Should contain double bond: {}",
            smiles
        );
    }

    #[test]
    fn test_canonical_acetic_acid() {
        let mol = Molecule::from_smiles("CC(=O)O").unwrap();
        let smiles = to_canonical_smiles(&mol);
        assert!(!smiles.is_empty());
        assert!(
            smiles.contains('='),
            "Acetic acid should have a double bond: {}",
            smiles
        );
    }
}

#[cfg(test)]
mod radical_tests {
    use super::to_canonical_smiles;
    use crate::graph::Molecule;

    #[test]
    fn preserves_single_atom_radicals() {
        for (smiles, expected) in [
            ("[H]", "[H]"),
            ("[O]", "[O]"),
            ("[OH]", "[OH]"),
            ("[H][H]", "[H][H]"),
        ] {
            let molecule = Molecule::from_smiles(smiles).unwrap();
            assert_eq!(to_canonical_smiles(&molecule), expected, "{smiles}");
        }
    }
}

#[test]
fn radical_species_survive_template_roundtrip() {
    use crate::graph::Molecule;
    use std::collections::BTreeMap;

    fn composition(molecule: &Molecule) -> BTreeMap<u8, usize> {
        let mut counts = BTreeMap::new();
        for atom in molecule.graph.node_weights() {
            *counts.entry(atom.element).or_insert(0) += 1;
        }
        counts
    }

    for smiles in [
        "O=O",
        "O",
        "[O]O",
        "[C-]#[O+]",
        "[C]#[O]",
        "[C]=[O]",
        "[C-]#[O]",
        "CO",
        "C=O",
        "[CH3]",
        "[CH2]",
        "C",
    ] {
        let molecule = Molecule::from_smiles(smiles).unwrap();
        let canonical = to_canonical_smiles(&molecule);
        let reparsed = Molecule::from_smiles(&canonical)
            .unwrap_or_else(|error| panic!("{smiles} -> {canonical}: {error}"));
        assert_eq!(
            composition(&molecule),
            composition(&reparsed),
            "{smiles} -> {canonical}"
        );
        assert_eq!(
            molecule.graph.edge_count(),
            reparsed.graph.edge_count(),
            "{smiles} -> {canonical}"
        );
    }
}

#[test]
fn canonical_smiles_is_independent_of_input_order_for_radicals() {
    use crate::graph::Molecule;
    for (a, b) in [
        ("O=O[O]", "[O]O=O"),
        ("[N][O]", "[O][N]"),
        ("[Cl][O]", "[O][Cl]"),
        ("[C]#[O]", "[O]#[C]"),
        ("[H]OO", "OO[H]"),
    ] {
        let first = to_canonical_smiles(&Molecule::from_smiles(a).unwrap());
        let second = to_canonical_smiles(&Molecule::from_smiles(b).unwrap());
        assert_eq!(first, second, "{a} vs {b}");
    }
}

#[test]
fn isotopes_survive_canonicalisation() {
    let canonical = |smiles: &str| {
        let (mol, isotopes) = Molecule::from_smiles_all_isotopes(smiles).unwrap();
        to_canonical_smiles_all_with_isotopes(&mol, &isotopes)
    };
    assert_eq!(canonical("[13CH4]"), "[13CH4]");
    assert_eq!(canonical("[2H]O[2H]"), "[2H]O[2H]");
    assert_eq!(canonical("O[13CH2]C"), canonical("C[13CH2]O"));
    assert_ne!(canonical("[13CH3]CO"), canonical("C[13CH2]O"));
    let again = canonical(&canonical("C[13C@H](N)O"));
    assert_eq!(again, canonical("C[13C@H](N)O"));
    assert_ne!(again, canonical("C[C@H](N)O"));
}
