//! Bond-order normalisation: kekulisation, aromaticity, conjugation and
//! hybridisation.
//!
//! The SMILES parser calls [`sanitize`], so a molecule has the same graph
//! whether it was written with Kekulé bonds or with aromatic (lowercase)
//! atoms. The steps and rules are those of RDKit's sanitisation:
//!
//! 1. pentavalent nitrogen, hypervalent halogens and `C=P=O` are written with
//!    separated charges: `N(=O)=O` becomes `[N+](=O)[O-]`;
//! 2. aromatic bonds are assigned alternating single and double bonds;
//! 3. the default aromaticity model marks every fused ring system of up to six
//!    rings with 4n+2 π electrons, where exocyclic double bonds to a more
//!    electronegative atom withdraw the electron of the ring atom;
//! 4. conjugation is perceived, and lone-pair donors next to a π system are
//!    sp² (amide N, ester O, aniline N, ...).

use super::sssr::compute_sssr;
use crate::graph::{BondOrder, Hybridization, Molecule};
use petgraph::algo::maximum_matching;
use petgraph::graph::{NodeIndex, UnGraph};
use petgraph::visit::EdgeRef;
use std::collections::BTreeSet;

/// Largest number of fused rings that are tested together.
const MAX_FUSED_RINGS: usize = 6;
/// Larger rings do not take part in fused systems.
const MAX_FUSED_RING_SIZE: usize = 24;

/// Normalise bond orders, aromaticity and hybridisation in place.
///
/// If the aromatic bonds have no Kekulé structure (for example pyrrole written
/// without its hydrogen, `c1ccnc1`), they are kept as they were written.
pub fn sanitize(mol: &mut Molecule) {
    separate_charges(mol);
    let has_ring = mol.graph.edge_count() >= mol.graph.node_count()
        || mol.graph.edge_count() + petgraph::algo::connected_components(&mol.graph)
            > mol.graph.node_count();
    let rings = if has_ring { ring_atoms(mol) } else { vec![] };
    // The bond that joins two aromatic rings may be left implicit in SMILES.
    let ring_bonds: BTreeSet<(usize, usize)> = rings.iter().flat_map(|r| ring_edges(r)).collect();
    for edge in mol.graph.edge_indices().collect::<Vec<_>>() {
        let (a, b) = mol.graph.edge_endpoints(edge).expect("existing edge");
        if mol.graph[edge].order == BondOrder::Aromatic
            && !ring_bonds.contains(&edge_key(a.index(), b.index()))
        {
            mol.graph[edge].order = BondOrder::Single;
        }
    }
    if !rings.is_empty() && kekulize_in_place(mol) {
        mark_aromatic_systems(mol, &rings);
    }
    assign_hybridization(mol);
}

/// Write neutral pentavalent nitrogen (nitro, azide, N-oxide) and the halogen
/// oxoacids with formal charges instead of too many bonds.
fn separate_charges(mol: &mut Molecule) {
    for node in mol.graph.node_indices().collect::<Vec<_>>() {
        let atom = &mol.graph[node];
        if atom.formal_charge != 0 || !matches!(atom.element, 7 | 17 | 35 | 53) {
            continue;
        }
        let nitrogen = atom.element == 7;
        let normal = if nitrogen { 3 } else { 1 };
        let edges: Vec<_> = mol
            .graph
            .edges(node)
            .map(|e| (e.id(), e.target()))
            .collect();
        // Iodoso compounds (`CI=O`) keep their double bonds, as in RDKit.
        if !nitrogen && edges.iter().any(|&(_, n)| mol.graph[n].element != 8) {
            continue;
        }
        for (edge, other) in edges.into_iter().rev() {
            // One bond is enough for nitrogen; a halogen gives up all of them.
            if valence_sum(mol, node) <= normal + i32::from(nitrogen) {
                break;
            }
            let terminal = mol.graph.edges(other).count() == 1;
            let lower = match (mol.graph[other].element, mol.graph[edge].order) {
                (8, BondOrder::Double) if terminal => BondOrder::Single,
                (7, BondOrder::Triple) if nitrogen && terminal => BondOrder::Double,
                _ => continue,
            };
            if mol.graph[other].formal_charge == 0 {
                mol.graph[edge].order = lower;
                mol.graph[other].formal_charge = -1;
                mol.graph[node].formal_charge += 1;
            }
        }
    }
    for node in mol.graph.node_indices().collect::<Vec<_>>() {
        if mol.graph[node].element == 15 {
            separate_phosphorus_charges(mol, node);
        }
    }
}

/// `CN=P(=O)R` becomes `CN=[P+]([O-])R`.
fn separate_phosphorus_charges(mol: &mut Molecule, phosphorus: NodeIndex) {
    let heavy = |atom| {
        let neighbors = mol.graph.neighbors(atom);
        neighbors.filter(|&n| mol.graph[n].element != 1).count()
    };
    if mol.graph[phosphorus].formal_charge != 0 || heavy(phosphorus) != 3 {
        return;
    }
    let mut oxide = None;
    let mut ylidene = false;
    for edge in mol.graph.edges(phosphorus) {
        let other = edge.target();
        if edge.weight().order == BondOrder::Double {
            match mol.graph[other].element {
                8 if heavy(other) == 1 && mol.graph[other].formal_charge == 0 => {
                    oxide = Some((edge.id(), other));
                }
                6 | 7 if heavy(other) >= 2 => ylidene = true,
                _ => {}
            }
        }
    }
    if let (Some((bond, oxygen)), true) = (oxide, ylidene) {
        mol.graph[bond].order = BondOrder::Single;
        mol.graph[oxygen].formal_charge = -1;
        mol.graph[phosphorus].formal_charge = 1;
    }
}

/// Mark the aromatic rings of a molecule with Kekulé bonds in place.
///
/// Ring bonds become [`BondOrder::Aromatic`] and their atoms sp². Molecules
/// that already carry aromatic bonds, such as every parsed SMILES, are
/// unchanged.
pub fn perceive_aromaticity(mol: &mut Molecule) {
    if let Some(perceived) = perceived_aromaticity(mol) {
        *mol = perceived;
    }
}

/// Return an aromatized copy of `mol` when Kekulé aromatic rings are detected.
///
/// `None` means the molecule already carries aromatic bonds (or has no
/// aromatic ring), so callers can keep using the original.
pub fn perceived_aromaticity(mol: &Molecule) -> Option<Molecule> {
    let is_aromatic = |m: &Molecule| {
        m.graph
            .edge_weights()
            .any(|b| b.order == BondOrder::Aromatic)
    };
    if is_aromatic(mol) || mol.graph.edge_count() < 3 {
        return None;
    }
    let mut out = mol.clone();
    mark_aromatic_systems(&mut out, &ring_atoms(mol));
    if !is_aromatic(&out) {
        return None;
    }
    for node in out.graph.node_indices().collect::<Vec<_>>() {
        if is_aromatic_atom(&out, node) {
            out.graph[node].hybridization = Hybridization::SP2;
        }
    }
    Some(out)
}

/// Copy of `mol` with alternating single and double bonds in place of the
/// aromatic ones, or `None` if there is no such structure.
pub fn kekulized(mol: &Molecule) -> Option<Molecule> {
    let mut out = mol.clone();
    kekulize_in_place(&mut out).then_some(out)
}

/// Per-bond conjugation flags, indexed by edge index.
///
/// Aromatic bonds are conjugated, and so are a multiple bond and its
/// neighbouring bond when the three atoms can take part in a π system.
pub fn conjugated_bonds(mol: &Molecule) -> Vec<bool> {
    let mut flags: Vec<bool> = mol
        .graph
        .edge_indices()
        .map(|e| mol.graph[e].order == BondOrder::Aromatic)
        .collect();
    for node in mol.graph.node_indices() {
        let degree = mol.graph.edges(node).count();
        if !(2..=3).contains(&degree) || !can_conjugate(mol, node) {
            continue;
        }
        for first in mol.graph.edges(node) {
            if bond_order(&first.weight().order) < 1.5 || !can_conjugate(mol, first.target()) {
                continue;
            }
            for second in mol.graph.edges(node) {
                let other = second.target();
                if second.id() != first.id()
                    && mol.graph.edges(other).count() <= 3
                    && can_conjugate(mol, other)
                {
                    flags[first.id().index()] = true;
                    flags[second.id().index()] = true;
                }
            }
        }
    }
    flags
}

fn ring_atoms(mol: &Molecule) -> Vec<Vec<usize>> {
    compute_sssr(mol)
        .rings
        .into_iter()
        .map(|r| r.atoms)
        .collect()
}

fn edge_key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Bonds of a ring given in cycle order.
fn ring_edges(ring: &[usize]) -> Vec<(usize, usize)> {
    (0..ring.len())
        .map(|i| edge_key(ring[i], ring[(i + 1) % ring.len()]))
        .collect()
}

fn is_aromatic_atom(mol: &Molecule, node: NodeIndex) -> bool {
    mol.graph
        .edges(node)
        .any(|e| e.weight().order == BondOrder::Aromatic)
}

fn bond_order(order: &BondOrder) -> f64 {
    match order {
        BondOrder::Single | BondOrder::Unknown => 1.0,
        BondOrder::Aromatic => 1.5,
        BondOrder::Double => 2.0,
        BondOrder::Triple => 3.0,
    }
}

/// Lowest normal valence of a main-group element.
fn default_valence(z: i32) -> Option<i32> {
    match z {
        1 | 9 | 17 | 35 | 53 => Some(1),
        2 | 10 | 18 | 36 | 54 => Some(0),
        8 | 16 | 34 | 52 => Some(2),
        5 | 7 | 13 | 15 | 31 | 33 | 49 | 51 => Some(3),
        6 | 14 | 32 | 50 => Some(4),
        _ => None,
    }
}

/// Number of valence-shell electrons of a main-group element.
fn outer_electrons(z: u8) -> i32 {
    match z {
        1 => 1,
        5 | 13 | 31 | 49 => 3,
        6 | 14 | 32 | 50 => 4,
        7 | 15 | 33 | 51 => 5,
        8 | 16 | 34 | 52 => 6,
        9 | 17 | 35 | 53 => 7,
        _ => 8,
    }
}

/// Default valence of the neutral atom with the same number of electrons.
fn charged_valence(mol: &Molecule, node: NodeIndex) -> Option<i32> {
    let atom = &mol.graph[node];
    default_valence(i32::from(atom.element) - i32::from(atom.formal_charge))
}

/// Sum of the bond orders, where aromatic bonds count 1.5.
fn valence_sum(mol: &Molecule, node: NodeIndex) -> i32 {
    let orders = mol.graph.edges(node).map(|e| bond_order(&e.weight().order));
    orders.sum::<f64>().round() as i32
}

/// [`valence_sum`], but the carbon of 2-pyridone, with an exocyclic double
/// bond, is still tetravalent.
fn total_valence(mol: &Molecule, node: NodeIndex) -> i32 {
    let sum = valence_sum(mol, node);
    match charged_valence(mol, node) {
        Some(normal) if is_aromatic_atom(mol, node) => sum.min(normal),
        _ => sum,
    }
}

/// Unpaired electrons implied by a bracket atom with missing hydrogens.
fn radical_electrons(mol: &Molecule, node: NodeIndex) -> i32 {
    if !mol.graph[node].no_implicit_h {
        return 0;
    }
    charged_valence(mol, node).map_or(0, |v| (v - total_valence(mol, node)).max(0))
}

/// Replace the aromatic bonds by a Kekulé structure. Leaves `mol` unchanged
/// and returns `false` if there is none.
fn kekulize_in_place(mol: &mut Molecule) -> bool {
    let aromatic: Vec<_> = mol
        .graph
        .edge_indices()
        .filter(|&e| mol.graph[e].order == BondOrder::Aromatic)
        .collect();
    if aromatic.is_empty() {
        return true;
    }
    // Every atom with a free valence must take exactly one double bond.
    let mut candidates: UnGraph<usize, usize> = UnGraph::new_undirected();
    let mut local = vec![None; mol.graph.node_count()];
    for node in mol.graph.node_indices() {
        if !is_aromatic_atom(mol, node) {
            continue;
        }
        let used: i32 = mol
            .graph
            .edges(node)
            .map(|e| match e.weight().order {
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                _ => 1,
            })
            .sum();
        // Phosphorus, sulfur and the elements below them can expand their valence.
        let atom = &mol.graph[node];
        let expands = matches!(
            i32::from(atom.element) - i32::from(atom.formal_charge),
            15 | 16 | 33 | 34 | 51 | 52
        );
        if charged_valence(mol, node)
            .is_some_and(|v| v > used || (expands && used > v && (used - v) % 2 == 1))
        {
            local[node.index()] = Some(candidates.add_node(node.index()));
        }
    }
    for &edge in &aromatic {
        let (a, b) = mol.graph.edge_endpoints(edge).expect("existing edge");
        if let (Some(a), Some(b)) = (local[a.index()], local[b.index()]) {
            candidates.add_edge(a, b, edge.index());
        }
    }
    let matching = maximum_matching(&candidates);
    if 2 * matching.len() != candidates.node_count() {
        return false;
    }
    for &edge in &aromatic {
        mol.graph[edge].order = BondOrder::Single;
    }
    for (a, b) in matching.edges() {
        let edge = mol
            .graph
            .find_edge(NodeIndex::new(candidates[a]), NodeIndex::new(candidates[b]))
            .expect("matched atoms are bonded");
        mol.graph[edge].order = BondOrder::Double;
    }
    true
}

/// Electrons that an atom can give to a π system, `None` if it cannot take
/// part in one.
fn available_electrons(mol: &Molecule, node: NodeIndex) -> Option<i32> {
    let atom = &mol.graph[node];
    let valence = default_valence(i32::from(atom.element)).filter(|&v| v > 1)?;
    let degree = mol.graph.edges(node).count() as i32;
    if degree > 3 {
        return None;
    }
    let lone_pairs =
        (outer_electrons(atom.element) - valence - i32::from(atom.formal_charge)).max(0);
    let electrons = valence - degree + lone_pairs - radical_electrons(mol, node);
    if electrons > 1 && total_valence(mol, node) - degree > 1 {
        return Some(1);
    }
    (electrons >= 0).then_some(electrons)
}

/// Whether `a` attracts electrons more strongly than `b`.
fn more_electronegative(a: u8, b: u8) -> bool {
    let (na, nb) = (outer_electrons(a), outer_electrons(b));
    na > nb || (na == nb && a < b)
}

/// π electrons that an atom contributes to a ring, `None` if it cannot be
/// aromatic.
fn ring_contribution(
    mol: &Molecule,
    node: NodeIndex,
    ring_bonds: &BTreeSet<(usize, usize)>,
) -> Option<i32> {
    let atom = &mol.graph[node];
    let electrons = available_electrons(mol, node)?;
    let mut multiple_bonds = 0;
    let mut cyclic = false;
    let mut exocyclic = None;
    for edge in mol.graph.edges(node) {
        if bond_order(&edge.weight().order) > 1.0 {
            multiple_bonds += 1;
            if ring_bonds.contains(&edge_key(node.index(), edge.target().index())) {
                cyclic = true;
            } else {
                exocyclic = Some(mol.graph[edge.target()].element);
            }
        }
    }
    let withdrawn = exocyclic.is_some_and(|other| more_electronegative(other, atom.element));
    let contribution = match electrons {
        0 if exocyclic.is_some() => 0,
        0 if cyclic => 1,
        0 => return None,
        1 if exocyclic.is_some() => i32::from(!withdrawn),
        1 if multiple_bonds > 0 => 1,
        1 if atom.formal_charge == 1 => 0,
        1 => return None,
        n => 2 - (n - i32::from(withdrawn)) % 2,
    };
    let allowed = (atom.element <= 18 || matches!(atom.element, 34 | 52))
        && charged_valence(mol, node).is_none_or(|v| total_valence(mol, node) <= v)
        && (radical_electrons(mol, node) == 0 || (atom.element == 6 && atom.formal_charge == 0))
        && multiple_bonds <= 1;
    allowed.then_some(contribution)
}

/// Find the aromatic ring systems of a Kekulé structure and mark their
/// perimeter bonds.
fn mark_aromatic_systems(mol: &mut Molecule, rings: &[Vec<usize>]) {
    let ring_bonds: BTreeSet<(usize, usize)> = rings.iter().flat_map(|r| ring_edges(r)).collect();
    let mut electrons = vec![None; mol.graph.node_count()];
    for &atom in rings.iter().flatten() {
        electrons[atom] = ring_contribution(mol, NodeIndex::new(atom), &ring_bonds);
    }
    let rings: Vec<&Vec<usize>> = rings
        .iter()
        .filter(|r| r.iter().all(|&a| electrons[a].is_some()))
        // As in RDKit, O and S do not close large aromatic rings.
        .filter(|r| {
            r.len() < 9
                || !r.iter().any(|&a| {
                    let element = mol.graph[NodeIndex::new(a)].element;
                    electrons[a] == Some(2) && matches!(element, 8 | 16)
                })
        })
        .collect();
    let edges: Vec<BTreeSet<(usize, usize)>> = rings
        .iter()
        .map(|r| ring_edges(r).into_iter().collect())
        .collect();
    let fused = |a: usize, b: usize| {
        rings[a].len() <= MAX_FUSED_RING_SIZE
            && rings[b].len() <= MAX_FUSED_RING_SIZE
            && edges[a].intersection(&edges[b]).count() == 1
    };

    let mut aromatic: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut assigned = vec![false; rings.len()];
    for start in 0..rings.len() {
        if assigned[start] {
            continue;
        }
        assigned[start] = true;
        let mut system = vec![start];
        let mut next = 0;
        while next < system.len() {
            for other in 0..rings.len() {
                if !assigned[other] && fused(system[next], other) {
                    assigned[other] = true;
                    system.push(other);
                }
            }
            next += 1;
        }
        system.sort_unstable();
        let system_bonds: BTreeSet<_> = system.iter().flat_map(|&r| &edges[r]).copied().collect();

        // Connected subsets of increasing size, until every bond is aromatic.
        let mut subsets: BTreeSet<Vec<usize>> = system.iter().map(|&r| vec![r]).collect();
        for _ in 0..MAX_FUSED_RINGS {
            for subset in &subsets {
                let mut atom_count = std::collections::BTreeMap::new();
                for &atom in subset.iter().flat_map(|&r| rings[r]) {
                    *atom_count.entry(atom).or_insert(0) += 1;
                }
                // Atoms shared by three rings lie inside the perimeter.
                let total: i32 = atom_count
                    .iter()
                    .filter(|(_, &count)| count <= 2)
                    .filter_map(|(&atom, _)| electrons[atom])
                    .sum();
                if total >= 2 && (total - 2) % 4 == 0 {
                    let mut bond_count = std::collections::BTreeMap::new();
                    for &bond in subset.iter().flat_map(|&r| &edges[r]) {
                        *bond_count.entry(bond).or_insert(0) += 1;
                    }
                    aromatic.extend(bond_count.iter().filter(|(_, &c)| c == 1).map(|(&b, _)| b));
                }
            }
            if system_bonds.iter().all(|b| aromatic.contains(b)) {
                break;
            }
            subsets = subsets
                .iter()
                .flat_map(|subset| {
                    system
                        .iter()
                        .filter(|r| !subset.contains(r) && subset.iter().any(|&s| fused(s, **r)))
                        .map(|&r| {
                            let mut larger = subset.clone();
                            larger.push(r);
                            larger.sort_unstable();
                            larger
                        })
                        .collect::<Vec<_>>()
                })
                .collect();
        }
    }
    for (a, b) in aromatic {
        if let Some(edge) = mol.graph.find_edge(NodeIndex::new(a), NodeIndex::new(b)) {
            // An aryne keeps its triple bond.
            if mol.graph[edge].order != BondOrder::Triple {
                mol.graph[edge].order = BondOrder::Aromatic;
            }
        }
    }
}

/// Whether an atom can be part of a conjugated system.
fn can_conjugate(mol: &Molecule, node: NodeIndex) -> bool {
    let atom = &mol.graph[node];
    if atom.formal_charge == 0
        && default_valence(i32::from(atom.element)).is_some_and(|v| total_valence(mol, node) > v)
    {
        return false;
    }
    // Heavier pnictogens and chalcogens do not pass conjugation on, except
    // for terminal chalcogens (C=S).
    let row_allows = atom.element <= 10
        || match outer_electrons(atom.element) {
            5 => false,
            6 => mol.graph.edges(node).count() < 2,
            _ => true,
        };
    row_allows && available_electrons(mol, node).is_some_and(|n| n > 0)
}

/// Assign the hybridisation of every main-group atom from its number of
/// neighbours and lone pairs.
fn assign_hybridization(mol: &mut Molecule) {
    let conjugated = conjugated_bonds(mol);
    for node in mol.graph.node_indices().collect::<Vec<_>>() {
        let atom = &mol.graph[node];
        if atom.element == 1 || default_valence(i32::from(atom.element)).is_none() {
            continue;
        }
        let degree = mol.graph.edges(node).count() as i32;
        let valence = total_valence(mol, node);
        let charge = i32::from(atom.formal_charge);
        let outer = outer_electrons(atom.element);
        let free = outer - (valence + charge);
        let orbitals = if valence + outer - charge < 8 {
            let radicals = radical_electrons(mol, node);
            degree + (free - radicals) / 2 + radicals
        } else {
            degree + free / 2
        };
        let is_conjugated = mol.graph.edges(node).any(|e| conjugated[e.id().index()]);
        mol.graph[node].hybridization = match orbitals {
            ..=2 => Hybridization::SP,
            3 => Hybridization::SP2,
            4 if degree <= 3 && is_conjugated => Hybridization::SP2,
            4 => Hybridization::SP3,
            5 => Hybridization::SP3D,
            _ => Hybridization::SP3D2,
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Molecule;

    fn perceived(smiles: &str) -> Molecule {
        Molecule::from_smiles(smiles).unwrap()
    }

    fn aromatic_bonds(mol: &Molecule) -> usize {
        mol.graph
            .edge_references()
            .filter(|e| e.weight().order == BondOrder::Aromatic)
            .count()
    }

    #[test]
    fn kekule_pyrrole_is_perceived() {
        assert_eq!(aromatic_bonds(&perceived("C1=CC=CN1")), 5);
    }

    #[test]
    fn kekule_furan_is_perceived() {
        assert_eq!(aromatic_bonds(&perceived("C1=COC=C1")), 5);
    }

    #[test]
    fn kekule_benzene_is_perceived() {
        assert_eq!(aromatic_bonds(&perceived("C1=CC=CC=C1")), 6);
    }

    #[test]
    fn large_rings_and_expanded_valences_follow_rdkit() {
        assert_eq!(aromatic_bonds(&perceived("N1C=CC=CC=CC=C1")), 9);
        assert_eq!(aromatic_bonds(&perceived("O1C=CC=CC=CC=C1")), 0);
        assert_eq!(aromatic_bonds(&perceived("O1C=COC=CC=C1")), 8);
        for (aromatic, kekule) in [
            ("Cs1nccn1C", "CS1=NC=CN1C"),
            ("c1coc(n1=O)O", "[O-][n+]1ccoc1O"),
            ("CN=P(=O)C", "CN=[P+]([O-])C"),
        ] {
            let canonical = |s| crate::canonical_smiles::to_canonical_smiles(&perceived(s));
            assert_eq!(canonical(aromatic), canonical(kekule), "{aromatic}");
        }
        // A terminal methylene and P=S stay as they are.
        for smiles in ["C=P(=O)C", "CC=P(=S)C"] {
            assert!(perceived(smiles)
                .graph
                .node_weights()
                .all(|a| a.formal_charge == 0));
        }
    }

    #[test]
    fn saturated_rings_are_not_perceived() {
        assert_eq!(aromatic_bonds(&perceived("C1CCCCC1")), 0);
        assert_eq!(aromatic_bonds(&perceived("C1=CCCC1")), 0);
    }

    #[test]
    fn cyclobutadiene_is_not_perceived() {
        assert_eq!(aromatic_bonds(&perceived("C1=CC=C1")), 0);
    }

    #[test]
    fn lowercase_input_is_untouched() {
        let mol = perceived("c1ccccc1");
        assert_eq!(aromatic_bonds(&mol), 6);
        assert!(perceived_aromaticity(&mol).is_none());
    }

    /// (SMILES, aromatic bonds) as given by RDKit.
    #[test]
    fn fused_and_heterocyclic_systems_match_rdkit() {
        for (smiles, expected) in [
            ("C1=CC2=CC=CC=C2C=C1", 11),          // naphthalene
            ("C1=CC2=CC=CC2=C1", 0),              // pentalene
            ("c1ccc2cccc2cc1", 10),               // azulene: perimeter only
            ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 10), // caffeine
            ("O=c1cccccc1", 7),                   // tropone
            ("O=C1C=CC=CC=C1", 7),
            ("C1=CC(=O)C=CC1=O", 0),       // benzoquinone
            ("C1=CC=CC=CC=C1", 0),         // cyclooctatetraene
            ("c1ccccc1c1ccccc1", 12),      // implicit bond between rings
            ("c1ccc2c(c1)Cc1ccccc12", 12), // fluorene
            ("C1=CC=C[CH+]C=C1", 7),       // tropylium
            ("[CH-]1C=CC=C1", 5),          // cyclopentadienyl
            ("O=S1(=O)C=CC=C1", 0),        // thiophene dioxide
            ("C1=C[Se]C=C1", 5),
            ("N=C1NC=CO1", 5),
            ("O=c1[nH]c(=O)c(=O)[nH]c1=O", 0), // alloxan
            ("O=c1cccc[nH]1", 6),              // 2-pyridone
            ("c1ccc2c(c1)c1ccccc12", 12),      // biphenylene
        ] {
            let mol = Molecule::from_smiles(smiles).unwrap();
            assert_eq!(aromatic_bonds(&mol), expected, "{smiles}");
        }
    }

    #[test]
    fn kekule_structure_has_one_double_bond_per_carbon() {
        for smiles in ["c1ccccc1", "c1ccc2cccc2cc1", "c1ccc2[nH]ccc2c1"] {
            let mol = kekulized(&Molecule::from_smiles(smiles).unwrap()).unwrap();
            assert_eq!(aromatic_bonds(&mol), 0);
            for node in mol.graph.node_indices() {
                if mol.graph[node].element == 6 {
                    assert_eq!(total_valence(&mol, node), 4, "{smiles}");
                }
            }
        }
        let invalid = Molecule::from_smiles("c1ccnc1").unwrap();
        assert!(kekulized(&invalid).is_none());
    }

    #[test]
    fn hybridization_matches_rdkit() {
        use Hybridization::*;
        for (smiles, atom, expected) in [
            ("c1ccsc1", 3, SP2),
            ("CC(=O)[S-]", 3, SP2),
            ("CS(C)=O", 1, SP3),
            ("NC(C)=O", 0, SP2),
            ("C=C=C", 1, SP),
            ("C[CH2]", 1, SP3),
            ("FP(F)(F)(F)F", 1, SP3D),
            ("FS(F)(F)(F)(F)F", 1, SP3D2),
        ] {
            let mol = Molecule::from_smiles(smiles).unwrap();
            assert_eq!(
                mol.graph[NodeIndex::new(atom)].hybridization,
                expected,
                "{smiles}"
            );
        }
    }

    #[test]
    fn hypervalent_groups_are_charge_separated() {
        let charges = |smiles: &str| {
            let mol = Molecule::from_smiles(smiles).unwrap();
            let list: Vec<i8> = mol
                .graph
                .node_weights()
                .filter(|a| a.element > 1)
                .map(|a| a.formal_charge)
                .collect();
            list
        };
        assert_eq!(charges("CN(=O)=O"), [0, 1, -1, 0]);
        assert_eq!(charges("CN=N#N"), [0, 0, 1, -1]);
        assert_eq!(charges("OCl(=O)(=O)=O"), [0, 3, -1, -1, -1]);
        assert_eq!(charges("CS(C)(=O)=O"), [0; 5]);
        // A halogen only gives up its double bonds when every neighbour is oxygen.
        assert_eq!(charges("OI=O"), [0, 1, -1]);
        assert_eq!(charges("CI=O"), [0; 3]);
    }
}
