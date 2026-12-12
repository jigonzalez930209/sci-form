//! Aromaticity perception, following RDKit's default model.
//!
//! The SMILES parser perceives aromaticity (Hückel's 4n+2 rule) like RDKit's
//! sanitization. Molecules built by hand can call [`perceive_aromaticity`] (or
//! [`perceived_aromaticity`]), which marks the bonds of Hückel-aromatic rings
//! as [`BondOrder::Aromatic`] and promotes their atoms to sp².
//!
//! A ring or set of fused rings is aromatic when the atoms on its outline hold
//! 4n+2 π electrons; only the outline bonds are marked.
//!
//! The electron bookkeeping follows the RDKit default model for the elements
//! the validated corpus exercises (B, C, N, O, P, S):
//!
//! * carbon contributes 1 π electron when it carries a ring double bond,
//!   0 with an exocyclic double bond (e.g. the C2 of oxazole), 2 as a
//!   carbanion and 0 as a carbocation;
//! * nitrogen/phosphorus contribute 1 with a ring double bond and 2 when
//!   they only donate a lone pair (pyrrole-type), and never when they are
//!   four-coordinate;
//! * oxygen/sulfur contribute 2 (furan/thiophene-type);
//! * boron contributes 0 (empty p orbital).

use super::sssr::compute_sssr;
use crate::graph::{BondOrder, Hybridization, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use std::collections::{BTreeMap, BTreeSet};

/// Mark the Hückel-aromatic rings of `mol` in place.
///
/// Ring bonds become [`BondOrder::Aromatic`] and their atoms sp². Molecules
/// parsed from lowercase aromatic SMILES are unchanged.
pub fn perceive_aromaticity(mol: &mut Molecule) {
    let bonds = unmarked(mol);
    mark_aromatic(mol, &bonds);
}

/// Return an aromatized copy of `mol` when Kekulé aromatic rings are detected.
///
/// `None` means there is nothing left to mark, so callers can keep using the original.
/// Molecules read from SMILES are already aromatized by the parser.
pub fn perceived_aromaticity(mol: &Molecule) -> Option<Molecule> {
    let bonds = unmarked(mol);
    if bonds.is_empty() {
        return None;
    }
    let mut out = mol.clone();
    mark_aromatic(&mut out, &bonds);
    Some(out)
}

/// What the SMILES reader does: perceive aromaticity, and write as Kekulé bonds the
/// ring bonds that were written aromatic but are in no aromatic ring or set of
/// rings (the closures of biphenylene, the ring of alloxan), as RDKit does.
pub(crate) fn sanitize_aromaticity(mol: &mut Molecule) {
    let outline = aromatic_bonds(mol);
    let leftover: Vec<_> = mol
        .graph
        .edge_indices()
        .filter(|&edge| mol.graph[edge].order == BondOrder::Aromatic)
        .filter(|&edge| {
            mol.graph
                .edge_endpoints(edge)
                .is_some_and(|(a, b)| !outline.contains(&key(a.index(), b.index())))
        })
        .collect();
    for &edge in &leftover {
        mol.graph[edge].order = BondOrder::Single;
    }
    kekulize(mol, &leftover);
    mark_aromatic(mol, &outline);
}

/// Give a double bond to as many unsaturated atoms as possible among `bonds`.
fn kekulize(mol: &mut Molecule, bonds: &[petgraph::graph::EdgeIndex]) {
    let wants = |mol: &Molecule, atom: NodeIndex| {
        let data = &mol.graph[atom];
        let valence: f64 = mol
            .graph
            .edges(atom)
            .map(|edge| match edge.weight().order {
                BondOrder::Double => 2.0,
                BondOrder::Triple => 3.0,
                BondOrder::Aromatic => 1.5,
                _ => 1.0,
            })
            .sum();
        let full = match data.element {
            6 => 4 - data.formal_charge.abs() as i32,
            7 | 15 => 3 + i32::from(data.formal_charge),
            _ => return false,
        };
        valence + 0.5 < f64::from(full)
    };
    let mut needy: BTreeSet<usize> = BTreeSet::new();
    for &edge in bonds {
        if let Some((a, b)) = mol.graph.edge_endpoints(edge) {
            for atom in [a, b] {
                if wants(mol, atom) {
                    needy.insert(atom.index());
                }
            }
        }
    }
    let mut chosen = Vec::new();
    if pair_up(mol, bonds, &mut needy, &mut chosen) {
        for edge in chosen {
            mol.graph[edge].order = BondOrder::Double;
        }
    }
}

fn pair_up(
    mol: &Molecule,
    bonds: &[petgraph::graph::EdgeIndex],
    needy: &mut BTreeSet<usize>,
    chosen: &mut Vec<petgraph::graph::EdgeIndex>,
) -> bool {
    let Some(&first) = needy.iter().next() else {
        return true;
    };
    for &edge in bonds {
        let Some((a, b)) = mol.graph.edge_endpoints(edge) else {
            continue;
        };
        let other = if a.index() == first {
            b.index()
        } else if b.index() == first {
            a.index()
        } else {
            continue;
        };
        if !needy.contains(&other) {
            continue;
        }
        needy.remove(&first);
        needy.remove(&other);
        chosen.push(edge);
        if pair_up(mol, bonds, needy, chosen) {
            return true;
        }
        chosen.pop();
        needy.insert(first);
        needy.insert(other);
    }
    false
}

/// Fused systems with more rings than this are only searched ring by ring and in pairs.
const LARGE_SYSTEM: usize = 12;

/// Bonds, as pairs of atom indices, of every Hückel-aromatic ring or fused set of rings.
///
/// Like RDKit, rings that are not aromatic on their own (azulene) are also tried
/// together, counting the atoms on the outline of the set.
fn aromatic_bonds(mol: &Molecule) -> BTreeSet<(usize, usize)> {
    let rings: Vec<BTreeSet<(usize, usize)>> = compute_sssr(mol)
        .rings
        .iter()
        .map(|ring| {
            let n = ring.atoms.len();
            (0..n)
                .map(|i| key(ring.atoms[i], ring.atoms[(i + 1) % n]))
                .collect()
        })
        .collect();
    let ring_atoms: BTreeSet<usize> = rings.iter().flatten().flat_map(|&(a, b)| [a, b]).collect();
    let electrons: BTreeMap<usize, Option<u32>> = ring_atoms
        .iter()
        .map(|&atom| (atom, pi_electrons(mol, atom, &rings)))
        .collect();
    // A ring takes part only if each of its atoms can sit in a conjugated system.
    let candidates: Vec<&BTreeSet<(usize, usize)>> = rings
        .iter()
        .filter(|ring| {
            ring.iter()
                .all(|&(a, b)| electrons[&a].is_some() && electrons[&b].is_some())
        })
        .collect();

    let mut aromatic = BTreeSet::new();
    let mut seen = BTreeSet::new();
    let limit = if candidates.len() > LARGE_SYSTEM {
        2
    } else {
        6
    };
    let mut pending: Vec<Vec<usize>> = (0..candidates.len()).map(|i| vec![i]).collect();
    while let Some(set) = pending.pop() {
        let mut count: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for &i in &set {
            for &bond in candidates[i] {
                *count.entry(bond).or_default() += 1;
            }
        }
        let outline: Vec<(usize, usize)> = count
            .iter()
            .filter(|(_, &n)| n == 1)
            .map(|(&bond, _)| bond)
            .collect();
        let atoms: BTreeSet<usize> = outline.iter().flat_map(|&(a, b)| [a, b]).collect();
        let total: u32 = atoms.iter().filter_map(|atom| electrons[atom]).sum();
        if total >= 2 && (total - 2).is_multiple_of(4) {
            aromatic.extend(outline);
        }
        if set.len() == limit {
            continue;
        }
        for (next, ring) in candidates.iter().enumerate() {
            let fused = !set.contains(&next) && ring.iter().any(|bond| count.contains_key(bond));
            if fused {
                let mut larger = set.clone();
                larger.push(next);
                larger.sort_unstable();
                if seen.insert(larger.clone()) {
                    pending.push(larger);
                }
            }
        }
    }
    aromatic
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// The π electrons `atom` gives a ring, or `None` when it breaks conjugation.
fn pi_electrons(mol: &Molecule, atom: usize, rings: &[BTreeSet<(usize, usize)>]) -> Option<u32> {
    let node = NodeIndex::new(atom);
    let data = &mol.graph[node];
    let degree = mol.graph.edges(node).count();
    let mut ring_pi = false;
    let mut aromatic_written = false;
    let mut exocyclic = None;
    for edge in mol.graph.edges(node) {
        let other = if edge.source() == node {
            edge.target()
        } else {
            edge.source()
        };
        let in_ring = rings
            .iter()
            .any(|ring| ring.contains(&key(atom, other.index())));
        match edge.weight().order {
            // Lowercase input already carries aromatic bonds.
            BondOrder::Aromatic if in_ring => {
                ring_pi = true;
                aromatic_written = true;
            }
            BondOrder::Double | BondOrder::Triple if in_ring => ring_pi = true,
            BondOrder::Double => exocyclic = Some(mol.graph[other].element),
            _ => {}
        }
    }
    // A double bond to a more electronegative atom draws the electron out of the ring.
    let pulled_out = matches!(exocyclic, Some(7 | 8 | 9 | 16 | 17 | 34 | 35));
    let charge = data.formal_charge;
    match data.element {
        0 => Some(1),
        5 => (degree <= 3).then_some(0),
        6 if degree > 3 => None,
        6 if charge < 0 => Some(2),
        6 if exocyclic.is_some() => Some(u32::from(!pulled_out)),
        6 if ring_pi => Some(1),
        6 if charge > 0 => Some(0),
        7 | 15 | 33 => {
            let limit = if charge > 0 {
                3
            } else if charge < 0 {
                2
            } else {
                3
            };
            if degree > limit {
                None
            } else if exocyclic.is_some() {
                Some(u32::from(!pulled_out))
            } else if aromatic_written {
                // Lowercase input does not say which bonds are double: a
                // substituted or protonated atom gives its lone pair.
                Some(match charge {
                    1.. => 1,
                    0 if degree == 3 => 2,
                    0 => 1,
                    _ => 2,
                })
            } else if ring_pi {
                Some(1)
            } else {
                Some(2)
            }
        }
        8 | 16 | 34 | 52 => {
            if charge > 0 {
                (degree <= 3 && ring_pi).then_some(1)
            } else {
                (degree <= 2).then_some(2)
            }
        }
        _ => None,
    }
}

/// Mark the bonds aromatic and promote their atoms to sp².
fn mark_aromatic(mol: &mut Molecule, bonds: &BTreeSet<(usize, usize)>) {
    for &(a, b) in bonds {
        let (a, b) = (NodeIndex::new(a), NodeIndex::new(b));
        if let Some(edge) = mol.graph.find_edge(a, b) {
            mol.graph[edge].order = BondOrder::Aromatic;
        }
        for node in [a, b] {
            if mol.graph[node].hybridization != Hybridization::SP {
                mol.graph[node].hybridization = Hybridization::SP2;
            }
        }
    }
}

/// The aromatic bonds not yet marked as such.
fn unmarked(mol: &Molecule) -> BTreeSet<(usize, usize)> {
    let mut bonds = aromatic_bonds(mol);
    bonds.retain(|&(a, b)| {
        mol.graph
            .find_edge(NodeIndex::new(a), NodeIndex::new(b))
            .is_some_and(|edge| mol.graph[edge].order != BondOrder::Aromatic)
    });
    bonds
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Molecule;

    fn perceived(smiles: &str) -> Molecule {
        let mut mol = Molecule::from_smiles(smiles).unwrap();
        perceive_aromaticity(&mut mol);
        mol
    }

    fn aromatic_bonds_of(mol: &Molecule) -> usize {
        mol.graph
            .edge_references()
            .filter(|e| e.weight().order == BondOrder::Aromatic)
            .count()
    }

    #[test]
    fn kekule_pyrrole_is_perceived() {
        assert_eq!(aromatic_bonds_of(&perceived("C1=CC=CN1")), 5);
    }

    #[test]
    fn kekule_furan_is_perceived() {
        assert_eq!(aromatic_bonds_of(&perceived("C1=COC=C1")), 5);
    }

    #[test]
    fn kekule_benzene_is_perceived() {
        assert_eq!(aromatic_bonds_of(&perceived("C1=CC=CC=C1")), 6);
    }

    #[test]
    fn saturated_rings_are_not_perceived() {
        assert_eq!(aromatic_bonds_of(&perceived("C1CCCCC1")), 0);
        assert_eq!(aromatic_bonds_of(&perceived("C1=CCCC1")), 0);
    }

    #[test]
    fn cyclobutadiene_is_not_perceived() {
        assert_eq!(aromatic_bonds_of(&perceived("C1=CC=C1")), 0);
    }

    #[test]
    fn fused_systems_are_tried_together() {
        // Neither ring of azulene is aromatic alone; the ten atoms around them are.
        assert_eq!(aromatic_bonds_of(&perceived("C1=CC=C2C=CC=C2C=C1")), 10);
        assert_eq!(aromatic_bonds_of(&perceived("N=C1NC=CO1")), 5);
    }

    #[test]
    fn alloxan_ring_is_not_aromatic() {
        assert_eq!(
            aromatic_bonds_of(&perceived("O=c1[nH]c(=O)c(=O)[nH]c1=O")),
            0
        );
        let pyridone = perceived("O=c1cccc[nH]1");
        assert_eq!(aromatic_bonds_of(&pyridone), 6);
    }

    #[test]
    fn bonds_between_aromatic_rings_stay_single() {
        // The two bonds joining the benzene rings of biphenylene.
        assert_eq!(aromatic_bonds_of(&perceived("c1ccc2c(c1)c1ccccc12")), 12);
    }

    #[test]
    fn lowercase_input_is_untouched() {
        let mol = perceived("c1ccccc1");
        assert_eq!(aromatic_bonds_of(&mol), 6);
        assert!(perceived_aromaticity(&mol).is_none());
    }
}
