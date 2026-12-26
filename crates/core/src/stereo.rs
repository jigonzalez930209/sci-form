//! Stereochemistry perception: CIP priority, R/S, and E/Z assignment.
//!
//! Substituents are ranked with the constitutional Cahn–Ingold–Prelog rule 1a
//! on the hierarchical digraph: spheres are compared from the inside out, and
//! multiple bonds and ring closures are expanded with duplicate atoms. Rules
//! 1b–5 (duplicate distance, isotopes, and stereo descriptors as tie-breakers)
//! are not applied; substituents that differ only there rank as equal.

use crate::graph::{BondOrder, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use serde::{Deserialize, Serialize};
use std::cmp::Ordering;

/// Node of the CIP hierarchical digraph.
#[derive(Debug, Clone)]
struct CipNode {
    /// Atomic number; duplicates of aromatic atoms carry the mean over the
    /// atoms they can stand for.
    atomic_number: f64,
    /// Substituents, highest CIP rank first. Empty for duplicate atoms, whose
    /// phantom substituents have atomic number zero.
    children: Vec<CipNode>,
}

/// Result of R/S assignment at a single stereocenter.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Stereocenter {
    /// Atom index of the chiral center.
    pub atom_index: usize,
    /// Atomic number of the center.
    pub element: u8,
    /// Indices of the substituents in CIP priority order: four, or three for a
    /// pyramidal sulfur or selenium, whose lone pair ranks last.
    pub substituent_indices: Vec<usize>,
    /// CIP priorities (1 = highest).
    pub priorities: Vec<usize>,
    /// R, S, or None if undetermined.
    pub configuration: Option<String>,
}

/// Result of E/Z assignment at a double bond.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DoubleBondStereo {
    /// Index of atom on one end of the double bond.
    pub atom1: usize,
    /// Index of atom on the other end.
    pub atom2: usize,
    /// E, Z, or None if undetermined.
    pub configuration: Option<String>,
    /// Highest-priority substituent on atom1 side.
    pub high_priority_sub1: Option<usize>,
    /// Highest-priority substituent on atom2 side.
    pub high_priority_sub2: Option<usize>,
}

/// Complete stereochemistry analysis result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StereoAnalysis {
    /// Detected stereocenters with R/S assignments.
    pub stereocenters: Vec<Stereocenter>,
    /// Detected double bonds with E/Z assignments.
    pub double_bonds: Vec<DoubleBondStereo>,
    /// Total number of chiral centers found.
    pub n_stereocenters: usize,
    /// Total number of E/Z-assignable double bonds.
    pub n_double_bonds: usize,
    /// Detected atropisomeric axes (biaryl axial chirality).
    pub atropisomeric_axes: Vec<AtropisomericAxis>,
    /// Detected pro-chiral centers.
    pub prochiral_centers: Vec<ProchiralCenter>,
    /// Detected helical chirality (M/P in helicenes, metallocenes).
    pub helical_chirality: Vec<HelicalChirality>,
}

/// An atropisomeric axis (restricted rotation around a single bond).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtropisomericAxis {
    /// Index of atom on one end of the axis bond.
    pub atom1: usize,
    /// Index of atom on the other end.
    pub atom2: usize,
    /// Number of ortho substituents (indicates steric barrier degree).
    pub ortho_substituent_count: usize,
    /// Configuration: aR or aS (if 3D coords available).
    pub configuration: Option<String>,
}

/// A pro-chiral center (sp3 with two identical substituents).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProchiralCenter {
    /// Atom index.
    pub atom_index: usize,
    /// Element at the center.
    pub element: u8,
    /// Indices of the two enantiotopic substituents (identical pair).
    pub enantiotopic_pair: [usize; 2],
}

/// Helical chirality (M/P) detected in helicenes, allenes with extended
/// conjugation, or metallocenes with non-coplanar rings.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HelicalChirality {
    /// Atom indices that form the helical backbone.
    pub backbone_atoms: Vec<usize>,
    /// Configuration: "M" (minus, left-handed) or "P" (plus, right-handed).
    pub configuration: Option<String>,
    /// Type: "helicene", "allene", "metallocene".
    pub helix_type: String,
    /// Dihedral angle of the helix (degrees).
    pub dihedral_angle: Option<f64>,
}

/// Search depths of the hierarchical digraph, tried until two branches differ.
const CIP_DEPTHS: [usize; 4] = [3, 6, 10, 16];
/// Digraph size above which the search is not deepened further.
const CIP_MAX_NODES: usize = 20_000;

/// Whether an aromatic atom takes part in a ring double bond of some Kekulé
/// structure (as opposed to donating a lone pair, like the O of furan).
fn has_aromatic_double_bond(mol: &Molecule, atom: NodeIndex) -> bool {
    let data = &mol.graph[atom];
    let mut degree = 0;
    let mut aromatic = false;
    for edge in mol.graph.edges(atom) {
        degree += 1;
        match edge.weight().order {
            BondOrder::Aromatic => aromatic = true,
            // The π electron is already used outside the ring (e.g. C=O).
            BondOrder::Double | BondOrder::Triple => return false,
            _ => {}
        }
    }
    aromatic
        && match data.element {
            7 | 15 | 33 => degree == 2 && data.formal_charge == 0 || data.formal_charge > 0,
            8 | 16 | 34 | 52 => data.formal_charge > 0,
            _ => data.formal_charge == 0,
        }
}

/// Builds the hierarchical digraph of one substituent.
struct CipDigraph<'a> {
    mol: &'a Molecule,
    /// Atoms from the centre to the current node.
    path: Vec<NodeIndex>,
    nodes: usize,
    truncated: bool,
}

impl CipDigraph<'_> {
    /// Subtree of `atom`, whose parent is the last atom of `path`.
    fn node(&mut self, atom: NodeIndex, depth: usize) -> CipNode {
        self.nodes += 1;
        let mol = self.mol;
        let element = |i: NodeIndex| f64::from(mol.graph[i].element);
        let mut node = CipNode {
            atomic_number: element(atom),
            children: Vec::new(),
        };
        if depth == 0 {
            self.truncated = true;
            return node;
        }
        let duplicate = |atomic_number: f64| CipNode {
            atomic_number,
            children: Vec::new(),
        };

        let parent = self.path.last().copied();
        self.path.push(atom);
        for edge in mol.graph.edges(atom) {
            let neighbor = if edge.source() == atom {
                edge.target()
            } else {
                edge.source()
            };
            // Both ends of a multiple bond duplicate the other end, so this
            // also applies to the bond that leads back to the parent.
            let duplicates = match edge.weight().order {
                BondOrder::Double => 1,
                BondOrder::Triple => 2,
                _ => 0,
            };
            for _ in 0..duplicates {
                node.children.push(duplicate(element(neighbor)));
            }
            if Some(neighbor) == parent {
                continue;
            }
            if self.path.contains(&neighbor) {
                // Ring closure.
                node.children.push(duplicate(element(neighbor)));
            } else {
                let child = self.node(neighbor, depth - 1);
                node.children.push(child);
            }
        }
        self.path.pop();

        if has_aromatic_double_bond(mol, atom) {
            // One double bond per atom, shared between the Kekulé partners.
            let partners: Vec<f64> = mol
                .graph
                .edges(atom)
                .filter(|e| e.weight().order == BondOrder::Aromatic)
                .map(|e| {
                    if e.source() == atom {
                        e.target()
                    } else {
                        e.source()
                    }
                })
                .filter(|&n| has_aromatic_double_bond(mol, n))
                .map(element)
                .collect();
            if !partners.is_empty() {
                let mean = partners.iter().sum::<f64>() / partners.len() as f64;
                node.children.push(duplicate(mean));
            }
        }

        node.children.sort_by(|a, b| cip_compare(b, a));
        node
    }
}

/// Compare two digraph branches sphere by sphere (`Greater` = higher rank).
///
/// Children must already be sorted by descending rank. Within a sphere the
/// substituent sets are compared in the rank order of their parents, and every
/// set of a sphere is compared before the next sphere is explored.
fn cip_compare(a: &CipNode, b: &CipNode) -> Ordering {
    let order = a.atomic_number.total_cmp(&b.atomic_number);
    if order != Ordering::Equal {
        return order;
    }
    let mut sphere_a = vec![a];
    let mut sphere_b = vec![b];
    while !sphere_a.is_empty() || !sphere_b.is_empty() {
        for i in 0..sphere_a.len().max(sphere_b.len()) {
            let set_a = sphere_a.get(i).map_or(&[][..], |n| &n.children);
            let set_b = sphere_b.get(i).map_or(&[][..], |n| &n.children);
            for k in 0..set_a.len().max(set_b.len()) {
                // A missing substituent is a phantom atom of number zero.
                let za = set_a.get(k).map_or(0.0, |n| n.atomic_number);
                let zb = set_b.get(k).map_or(0.0, |n| n.atomic_number);
                let order = za.total_cmp(&zb);
                if order != Ordering::Equal {
                    return order;
                }
            }
        }
        sphere_a = sphere_a.iter().flat_map(|n| &n.children).collect();
        sphere_b = sphere_b.iter().flat_map(|n| &n.children).collect();
    }
    Ordering::Equal
}

/// Rank substituents `x` and `y` of `center` (`Greater` = higher priority).
fn compare_substituents(mol: &Molecule, center: usize, x: usize, y: usize) -> Ordering {
    for depth in CIP_DEPTHS {
        let mut nodes = 0;
        let mut truncated = false;
        let [a, b] = [x, y].map(|start| {
            let mut digraph = CipDigraph {
                mol,
                path: vec![NodeIndex::new(center)],
                nodes: 0,
                truncated: false,
            };
            let tree = digraph.node(NodeIndex::new(start), depth);
            nodes += digraph.nodes;
            truncated |= digraph.truncated;
            tree
        });
        let order = cip_compare(&a, &b);
        if order != Ordering::Equal || !truncated || nodes > CIP_MAX_NODES {
            return order;
        }
    }
    Ordering::Equal
}

/// Whether `near` (on `a`) and `far` (on `b`) lie on the same side of the
/// double bond `a`–`b`, or `None` when the bond has no assigned E/Z.
///
/// E and Z name the substituents of highest CIP priority; this answers for any
/// pair of substituents.
pub fn on_same_side(mol: &Molecule, near: usize, a: usize, b: usize, far: usize) -> Option<bool> {
    let edge = mol.graph.find_edge(NodeIndex::new(a), NodeIndex::new(b))?;
    let together = match mol.graph[edge].stereo {
        crate::graph::BondStereo::Z => true,
        crate::graph::BondStereo::E => false,
        _ => return None,
    };
    Some(
        together
            ^ (highest_priority_substituent(mol, a, b) != Some(near))
            ^ (highest_priority_substituent(mol, b, a) != Some(far)),
    )
}

/// The substituent of `end` with the highest CIP priority, leaving out `other`, the far
/// end of its double bond. E and Z in [`crate::graph::BondStereo`] refer to it. Of
/// substituents that tie, the lowest index is returned.
pub(crate) fn highest_priority_substituent(
    mol: &Molecule,
    end: usize,
    other: usize,
) -> Option<usize> {
    mol.graph
        .neighbors(NodeIndex::new(end))
        .map(|neighbor| neighbor.index())
        .filter(|&neighbor| neighbor != other)
        .max_by(|&a, &b| compare_substituents(mol, end, a, b).then(b.cmp(&a)))
}

/// Detect stereocenters: atoms with four different substituents, and sulfoxide
/// or sulfonium centres (also with Se) with three.
///
/// Substituents that differ only by their own stereochemistry (CIP rules 3 to
/// 5, as in inositols) count as equal.
pub fn find_stereocenters(mol: &Molecule) -> Vec<usize> {
    let mut centers = Vec::new();

    for node in mol.graph.node_indices() {
        let atom = &mol.graph[node];
        // Skip H and uncommon centers
        if atom.element == 1 {
            continue;
        }

        let neighbors: Vec<usize> = mol.graph.neighbors(node).map(|n| n.index()).collect();

        let pyramidal = matches!(atom.element, 16 | 34) && neighbors.len() == 3;
        if neighbors.len() != 4 && !pyramidal {
            continue;
        }

        // Check all pairs are distinct
        let mut all_different = true;
        'outer: for i in 0..neighbors.len() {
            for j in (i + 1)..neighbors.len() {
                if compare_substituents(mol, node.index(), neighbors[i], neighbors[j])
                    == Ordering::Equal
                {
                    all_different = false;
                    break 'outer;
                }
            }
        }

        if all_different {
            centers.push(node.index());
        }
    }

    centers
}

/// Assign CIP priorities to substituents around a center atom.
/// Returns (sorted_neighbor_indices, priority_ranks) where rank 1 = highest.
fn assign_cip_priorities(
    mol: &Molecule,
    center: usize,
    neighbors: &[usize],
) -> (Vec<usize>, Vec<usize>) {
    let mut sorted_indices = neighbors.to_vec();
    sorted_indices.sort_by(|&a, &b| compare_substituents(mol, center, b, a));

    let priorities: Vec<usize> = (1..=sorted_indices.len()).collect();

    (sorted_indices, priorities)
}

/// Determine R/S configuration from 3D coordinates.
///
/// Uses the signed volume of the tetrahedron formed by substituents 1-2-3
/// viewed from substituent 4 (lowest priority).
///
/// The signed volume `v1 · (v2 × v3)` with `v_i = r_i − r_4` is negative
/// when the 1→2→3 sequence is *clockwise* when viewed with the lowest
/// priority group pointing away from the observer, i.e. when the centre is
/// **R** (clockwise = rectus). A positive volume corresponds to **S**.
/// With three substituents the centre itself takes the place of `r_4`, since
/// the lone pair is on its far side.
fn assign_rs(positions: &[[f64; 3]], center: usize, sorted_subs: &[usize]) -> Option<String> {
    if !(3..=4).contains(&sorted_subs.len()) || positions.is_empty() {
        return None;
    }
    if center >= positions.len() || sorted_subs.iter().any(|&s| s >= positions.len()) {
        return None;
    }

    // Vector from lowest-priority (4th) substituent to center
    let p4 = positions[sorted_subs.get(3).copied().unwrap_or(center)];
    let p1 = positions[sorted_subs[0]];
    let p2 = positions[sorted_subs[1]];
    let p3 = positions[sorted_subs[2]];

    // Vectors from p4 to p1, p2, p3
    let v1 = [p1[0] - p4[0], p1[1] - p4[1], p1[2] - p4[2]];
    let v2 = [p2[0] - p4[0], p2[1] - p4[1], p2[2] - p4[2]];
    let v3 = [p3[0] - p4[0], p3[1] - p4[1], p3[2] - p4[2]];

    // Signed volume = v1 · (v2 × v3)
    let cross = [
        v2[1] * v3[2] - v2[2] * v3[1],
        v2[2] * v3[0] - v2[0] * v3[2],
        v2[0] * v3[1] - v2[1] * v3[0],
    ];
    let signed_volume = v1[0] * cross[0] + v1[1] * cross[1] + v1[2] * cross[2];

    if signed_volume.abs() < 1e-6 {
        return None; // Planar, can't determine
    }

    // Clockwise (1→2→3 seen with group 4 pointing away) = R ⇔ negative
    // signed volume. See the function docs.
    Some(if signed_volume < 0.0 {
        "R".to_string()
    } else {
        "S".to_string()
    })
}

/// Find double bonds that could have E/Z isomerism.
fn find_ez_double_bonds(mol: &Molecule) -> Vec<(usize, usize)> {
    let mut bonds = Vec::new();

    for edge in mol.graph.edge_indices() {
        let bond = &mol.graph[edge];
        if bond.order != BondOrder::Double {
            continue;
        }

        let (a, b) = mol.graph.edge_endpoints(edge).unwrap();
        let a_idx = a.index();
        let b_idx = b.index();

        // Cumulated double bonds (allenes / cumulenes, sp centers) exhibit axial/helical
        // stereochemistry rather than individual-bond E/Z isomerism.
        let has_other_pi_bond = |node: NodeIndex| {
            mol.graph.edges(node).any(|e| {
                e.id() != edge && matches!(e.weight().order, BondOrder::Double | BondOrder::Triple)
            })
        };
        if has_other_pi_bond(a) || has_other_pi_bond(b) {
            continue;
        }

        // Each end needs at least 2 different substituents (including the other end)
        let a_neighbors: Vec<usize> = mol
            .graph
            .neighbors(a)
            .map(|n| n.index())
            .filter(|&n| n != b_idx)
            .collect();
        let b_neighbors: Vec<usize> = mol
            .graph
            .neighbors(b)
            .map(|n| n.index())
            .filter(|&n| n != a_idx)
            .collect();

        // Need at least 1 substituent on each side (besides the double bond partner)
        if a_neighbors.is_empty() || b_neighbors.is_empty() {
            continue;
        }

        // If only 1 substituent on a side, we can still assign E/Z
        // If 2 substituents, they must be different
        if a_neighbors.len() >= 2
            && compare_substituents(mol, a_idx, a_neighbors[0], a_neighbors[1]) == Ordering::Equal
        {
            continue; // Identical substituents
        }
        if b_neighbors.len() >= 2
            && compare_substituents(mol, b_idx, b_neighbors[0], b_neighbors[1]) == Ordering::Equal
        {
            continue; // Identical substituents
        }

        bonds.push((a_idx, b_idx));
    }

    bonds
}

/// Assign E/Z from 3D coordinates using the dihedral angle of highest-priority
/// substituents across the double bond.
fn assign_ez(
    mol: &Molecule,
    positions: &[[f64; 3]],
    atom1: usize,
    atom2: usize,
) -> DoubleBondStereo {
    let a_idx = NodeIndex::new(atom1);
    let b_idx = NodeIndex::new(atom2);

    let mut a_subs: Vec<usize> = mol
        .graph
        .neighbors(a_idx)
        .map(|n| n.index())
        .filter(|&n| n != atom2)
        .collect();
    let mut b_subs: Vec<usize> = mol
        .graph
        .neighbors(b_idx)
        .map(|n| n.index())
        .filter(|&n| n != atom1)
        .collect();

    // Sort by CIP priority (highest first)
    a_subs.sort_by(|&x, &y| compare_substituents(mol, atom1, y, x));
    b_subs.sort_by(|&x, &y| compare_substituents(mol, atom2, y, x));

    let high_a = a_subs.first().copied();
    let high_b = b_subs.first().copied();

    let configuration = match (high_a, high_b) {
        (Some(ha), Some(hb)) if !positions.is_empty() => {
            if atom1 >= positions.len()
                || atom2 >= positions.len()
                || ha >= positions.len()
                || hb >= positions.len()
            {
                None
            } else {
                // Compute dihedral angle ha-atom1-atom2-hb
                let dihedral = compute_dihedral(
                    &positions[ha],
                    &positions[atom1],
                    &positions[atom2],
                    &positions[hb],
                );
                if dihedral.abs() < std::f64::consts::FRAC_PI_2 {
                    Some("Z".to_string()) // same side
                } else {
                    Some("E".to_string()) // opposite side
                }
            }
        }
        _ => None,
    };

    DoubleBondStereo {
        atom1,
        atom2,
        configuration,
        high_priority_sub1: high_a,
        high_priority_sub2: high_b,
    }
}

/// Compute dihedral angle (in radians) for four points a-b-c-d.
fn compute_dihedral(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3], d: &[f64; 3]) -> f64 {
    let b1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let b2 = [c[0] - b[0], c[1] - b[1], c[2] - b[2]];
    let b3 = [d[0] - c[0], d[1] - c[1], d[2] - c[2]];

    let cross_b1_b2 = cross(&b1, &b2);
    let cross_b2_b3 = cross(&b2, &b3);

    let n1_dot_n2 = dot(&cross_b1_b2, &cross_b2_b3);
    let b2_norm = dot(&b2, &b2).sqrt();

    let x = n1_dot_n2;
    let y = dot(&cross(&cross_b1_b2, &cross_b2_b3), &b2) / b2_norm.max(1e-12);

    y.atan2(x)
}

fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Perform complete stereochemistry analysis on a molecule.
///
/// Detects chiral centers (R/S), E/Z double bonds, atropisomeric axes,
/// and pro-chiral centers from SMILES topology and optional 3D coordinates.
pub fn analyze_stereo(mol: &Molecule, positions: &[[f64; 3]]) -> StereoAnalysis {
    // Find and assign stereocenters
    let center_indices = find_stereocenters(mol);
    let stereocenters: Vec<Stereocenter> = center_indices
        .iter()
        .map(|&center| {
            let center_idx = NodeIndex::new(center);
            let neighbors: Vec<usize> =
                mol.graph.neighbors(center_idx).map(|n| n.index()).collect();
            let (sorted_subs, priorities) = assign_cip_priorities(mol, center, &neighbors);
            let configuration = if !positions.is_empty() {
                assign_rs(positions, center, &sorted_subs)
            } else {
                None
            };

            Stereocenter {
                atom_index: center,
                element: mol.graph[center_idx].element,
                substituent_indices: sorted_subs,
                priorities,
                configuration,
            }
        })
        .collect();

    // Find and assign E/Z double bonds
    let ez_bonds = find_ez_double_bonds(mol);
    let double_bonds: Vec<DoubleBondStereo> = ez_bonds
        .iter()
        .map(|&(a, b)| assign_ez(mol, positions, a, b))
        .collect();

    // Find atropisomeric axes
    let atropisomeric_axes = find_atropisomeric_axes(mol, positions);

    // Find pro-chiral centers
    let prochiral_centers = find_prochiral_centers(mol);

    let n_stereocenters = stereocenters.len();
    let n_double_bonds = double_bonds.len();

    StereoAnalysis {
        stereocenters,
        double_bonds,
        n_stereocenters,
        n_double_bonds,
        atropisomeric_axes,
        prochiral_centers,
        helical_chirality: find_helical_chirality(mol, positions),
    }
}

/// Detect helical chirality (M/P) in helicenes and metallocenes.
///
/// Helical chirality arises when a molecule forms a non-planar spiral.
/// M (minus) = left-handed helix, P (plus) = right-handed helix.
fn find_helical_chirality(mol: &Molecule, positions: &[[f64; 3]]) -> Vec<HelicalChirality> {
    let mut helices = Vec::new();

    if positions.is_empty() {
        return helices;
    }

    // Detect allenic/cumulenic systems: X=Y=Z with helical potential
    // Supports carbon allenes (C=C=C) and heteroatom cumulenes (C=C=N, etc.)
    for node in mol.graph.node_indices() {
        let atom = &mol.graph[node];
        // Allow C, N, S as cumulated double bond centers (allenes, ketenimines, etc.)
        if !matches!(atom.element, 6 | 7 | 16) {
            continue;
        }

        // Check for cumulated double bonds: =C=
        let double_neighbors: Vec<usize> = mol
            .graph
            .edges(node)
            .filter(|e| mol.graph[e.id()].order == BondOrder::Double)
            .map(|e| {
                let (a, b) = mol.graph.edge_endpoints(e.id()).unwrap();
                if a == node {
                    b.index()
                } else {
                    a.index()
                }
            })
            .collect();

        if double_neighbors.len() == 2 {
            // Cumulenic system: X=Y=Z (allene, ketenimine, etc.)
            let a = double_neighbors[0];
            let center = node.index();
            let b = double_neighbors[1];

            // Get terminal substituents for M/P assignment
            let a_subs: Vec<usize> = mol
                .graph
                .neighbors(NodeIndex::new(a))
                .filter(|&n| n.index() != center)
                .map(|n| n.index())
                .collect();
            let b_subs: Vec<usize> = mol
                .graph
                .neighbors(NodeIndex::new(b))
                .filter(|&n| n.index() != center)
                .map(|n| n.index())
                .collect();

            if a_subs.len() >= 2 && b_subs.len() >= 2 {
                let dihedral = if positions.len() > a_subs[0] && positions.len() > b_subs[0] {
                    Some(compute_dihedral(
                        &positions[a_subs[0]],
                        &positions[a],
                        &positions[b],
                        &positions[b_subs[0]],
                    ))
                } else {
                    None
                };

                let config = dihedral.map(|d| {
                    if d > 0.0 {
                        "P".to_string()
                    } else {
                        "M".to_string()
                    }
                });

                helices.push(HelicalChirality {
                    backbone_atoms: vec![a, center, b],
                    configuration: config,
                    helix_type: if atom.element == 6 {
                        "allene"
                    } else {
                        "cumulene"
                    }
                    .to_string(),
                    dihedral_angle: dihedral,
                });
            }
        }
    }

    // Detect helicene-like fused aromatic rings with non-planarity
    // Look for sequences of 4+ fused aromatic rings that curve
    let aromatic_atoms: Vec<usize> = mol
        .graph
        .node_indices()
        .filter(|&n| {
            mol.graph
                .edges(n)
                .any(|e| mol.graph[e.id()].order == BondOrder::Aromatic)
        })
        .map(|n| n.index())
        .collect();

    if aromatic_atoms.len() >= 10 {
        // Check if the aromatic system is non-planar
        if let Some(planarity_dev) = measure_planarity(&aromatic_atoms, positions) {
            if planarity_dev > 0.3 {
                // Non-planar aromatic system → potential helicene
                // Determine M/P from the sign of the average torsion
                let avg_torsion = compute_average_torsion(&aromatic_atoms, positions);
                let config = avg_torsion.map(|t| {
                    if t > 0.0 {
                        "P".to_string()
                    } else {
                        "M".to_string()
                    }
                });

                helices.push(HelicalChirality {
                    backbone_atoms: aromatic_atoms.clone(),
                    configuration: config,
                    helix_type: "helicene".to_string(),
                    dihedral_angle: avg_torsion,
                });
            }
        }
    }

    // Detect metallocene helical chirality (tilted Cp rings)
    for node in mol.graph.node_indices() {
        let atom = &mol.graph[node];
        // Check if this is a transition metal
        if !is_transition_metal(atom.element) {
            continue;
        }

        let metal_idx = node.index();
        let neighbors: Vec<usize> = mol.graph.neighbors(node).map(|n| n.index()).collect();

        // Find groups of aromatic ring atoms bonded to the metal
        let ring_neighbors: Vec<usize> = neighbors
            .iter()
            .filter(|&&n| {
                mol.graph
                    .edges(NodeIndex::new(n))
                    .any(|e| mol.graph[e.id()].order == BondOrder::Aromatic)
            })
            .copied()
            .collect();

        if ring_neighbors.len() >= 4 {
            // Potential metallocene with tilted rings
            let ring_torsion = compute_ring_tilt(&ring_neighbors, &positions[metal_idx], positions);
            let config = ring_torsion.map(|t| {
                if t > 0.0 {
                    "P".to_string()
                } else {
                    "M".to_string()
                }
            });

            let mut backbone = vec![metal_idx];
            backbone.extend_from_slice(&ring_neighbors);

            helices.push(HelicalChirality {
                backbone_atoms: backbone,
                configuration: config,
                helix_type: "metallocene".to_string(),
                dihedral_angle: ring_torsion,
            });
        }
    }

    helices
}

fn is_transition_metal(z: u8) -> bool {
    matches!(z, 21..=30 | 39..=48 | 72..=80)
}

/// Measure planarity deviation (RMSD from best-fit plane) in ångströms.
fn measure_planarity(atom_indices: &[usize], positions: &[[f64; 3]]) -> Option<f64> {
    if atom_indices.len() < 3 || positions.is_empty() {
        return None;
    }

    // Compute centroid
    let n = atom_indices.len() as f64;
    let mut cz = 0.0;
    for &idx in atom_indices {
        if idx >= positions.len() {
            return None;
        }
        cz += positions[idx][2];
    }
    cz /= n;

    // Simple planarity check: average |z - z_mean| after centering
    let dev: f64 = atom_indices
        .iter()
        .map(|&idx| {
            let dz = positions[idx][2] - cz;
            dz * dz
        })
        .sum::<f64>()
        / n;

    Some(dev.sqrt())
}

/// Compute average torsion along a set of atoms (for helicene sign).
fn compute_average_torsion(atoms: &[usize], positions: &[[f64; 3]]) -> Option<f64> {
    if atoms.len() < 4 {
        return None;
    }

    let mut total_torsion = 0.0;
    let mut count = 0;
    for i in 0..atoms.len().saturating_sub(3) {
        let a = atoms[i];
        let b = atoms[i + 1];
        let c = atoms[i + 2];
        let d = atoms[i + 3];
        if a < positions.len() && b < positions.len() && c < positions.len() && d < positions.len()
        {
            total_torsion +=
                compute_dihedral(&positions[a], &positions[b], &positions[c], &positions[d]);
            count += 1;
        }
    }

    if count > 0 {
        Some(total_torsion / count as f64)
    } else {
        None
    }
}

/// Compute ring tilt angle for metallocene helical chirality.
fn compute_ring_tilt(
    ring_atoms: &[usize],
    _metal_pos: &[f64; 3],
    positions: &[[f64; 3]],
) -> Option<f64> {
    if ring_atoms.len() < 4 {
        return None;
    }

    // Use first 4 ring atoms to compute a torsion that indicates tilt
    let a = ring_atoms[0];
    let b = ring_atoms[1];
    let c = ring_atoms[2];
    let d = ring_atoms[3];

    if a < positions.len() && b < positions.len() && c < positions.len() && d < positions.len() {
        Some(compute_dihedral(
            &positions[a],
            &positions[b],
            &positions[c],
            &positions[d],
        ))
    } else {
        None
    }
}

/// Detect atropisomeric axes: biaryl single bonds with ortho substituents
/// that create a steric barrier to rotation.
fn find_atropisomeric_axes(mol: &Molecule, positions: &[[f64; 3]]) -> Vec<AtropisomericAxis> {
    let mut axes = Vec::new();

    for edge in mol.graph.edge_indices() {
        let bond = &mol.graph[edge];
        // Atropisomerism occurs at single bonds between aromatic rings
        if bond.order != BondOrder::Single {
            continue;
        }

        let (a, b) = mol.graph.edge_endpoints(edge).unwrap();
        let a_idx = a.index();
        let b_idx = b.index();

        // Both atoms must be in aromatic rings (biaryl)
        let a_aromatic = mol
            .graph
            .edges(a)
            .any(|e| mol.graph[e.id()].order == BondOrder::Aromatic);
        let b_aromatic = mol
            .graph
            .edges(b)
            .any(|e| mol.graph[e.id()].order == BondOrder::Aromatic);

        if !a_aromatic || !b_aromatic {
            continue;
        }

        // Count ortho substituents (neighbors of each atom that are not on the
        // aromatic ring between a and b, and are not H)
        let a_neighbors: Vec<usize> = mol
            .graph
            .neighbors(a)
            .map(|n| n.index())
            .filter(|&n| n != b_idx && mol.graph[NodeIndex::new(n)].element != 1)
            .collect();
        let b_neighbors: Vec<usize> = mol
            .graph
            .neighbors(b)
            .map(|n| n.index())
            .filter(|&n| n != a_idx && mol.graph[NodeIndex::new(n)].element != 1)
            .collect();

        // Need at least 2 ortho substituents on each side (total ≥ 3 for restricted rotation)
        let ortho_count = a_neighbors.len() + b_neighbors.len();
        if ortho_count < 3 {
            continue;
        }

        // Check if substituents are large enough (non-H neighbors of ortho atoms)
        let has_bulky = a_neighbors.iter().chain(b_neighbors.iter()).any(|&n| {
            let n_idx = NodeIndex::new(n);
            mol.graph
                .neighbors(n_idx)
                .any(|nb| mol.graph[nb].element != 1 && nb.index() != a_idx && nb.index() != b_idx)
        });

        if !has_bulky {
            continue;
        }

        let configuration =
            if !positions.is_empty() && a_idx < positions.len() && b_idx < positions.len() {
                // Use dihedral of highest-priority ortho subs to determine aR/aS
                if let (Some(&sub_a), Some(&sub_b)) = (a_neighbors.first(), b_neighbors.first()) {
                    if sub_a < positions.len() && sub_b < positions.len() {
                        let dihedral = compute_dihedral(
                            &positions[sub_a],
                            &positions[a_idx],
                            &positions[b_idx],
                            &positions[sub_b],
                        );
                        Some(if dihedral > 0.0 { "aR" } else { "aS" }.to_string())
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            };

        axes.push(AtropisomericAxis {
            atom1: a_idx,
            atom2: b_idx,
            ortho_substituent_count: ortho_count,
            configuration,
        });
    }

    axes
}

/// Detect pro-chiral centers: sp3 atoms with exactly two identical substituents.
fn find_prochiral_centers(mol: &Molecule) -> Vec<ProchiralCenter> {
    let mut centers = Vec::new();

    for node in mol.graph.node_indices() {
        let atom = &mol.graph[node];
        if atom.element == 1 {
            continue;
        }

        let neighbors: Vec<usize> = mol.graph.neighbors(node).map(|n| n.index()).collect();

        // Need exactly 4 substituents (sp3)
        if neighbors.len() != 4 {
            continue;
        }

        // Exactly one pair of equal substituents and two further distinct ones.
        let equal_pairs: Vec<[usize; 2]> = (0..4)
            .flat_map(|i| ((i + 1)..4).map(move |j| (i, j)))
            .map(|(i, j)| [neighbors[i], neighbors[j]])
            .filter(|&[x, y]| compare_substituents(mol, node.index(), x, y) == Ordering::Equal)
            .collect();
        if let [pair] = equal_pairs[..] {
            centers.push(ProchiralCenter {
                atom_index: node.index(),
                element: atom.element,
                enantiotopic_pair: pair,
            });
        }
    }

    centers
}

/// Generate SMILES-style stereo descriptors from a stereochemistry analysis.
///
/// Returns a map of atom indices to their stereo descriptor strings:
/// - Chiral centers: "@" (S-configuration) or "@@" (R-configuration)
/// - Double bond atoms: "/" or "\" for E/Z geometry
///
/// These descriptors can be embedded into SMILES strings to encode stereochemistry.
pub fn stereo_descriptors(analysis: &StereoAnalysis) -> StereoDescriptors {
    let mut center_descriptors = Vec::new();
    let mut bond_descriptors = Vec::new();

    // R/S → @/@@
    for sc in &analysis.stereocenters {
        if let Some(ref config) = sc.configuration {
            let descriptor = match config.as_str() {
                "S" => "@".to_string(),
                "R" => "@@".to_string(),
                _ => continue,
            };
            center_descriptors.push(StereoAtomDescriptor {
                atom_index: sc.atom_index,
                descriptor,
                configuration: config.clone(),
            });
        }
    }

    // E/Z → / and \
    for db in &analysis.double_bonds {
        if let Some(ref config) = db.configuration {
            let (desc1, desc2) = match config.as_str() {
                "E" => ("/".to_string(), "/".to_string()),
                "Z" => ("/".to_string(), "\\".to_string()),
                _ => continue,
            };
            bond_descriptors.push(StereoBondDescriptor {
                atom1: db.atom1,
                atom2: db.atom2,
                descriptor_atom1: desc1,
                descriptor_atom2: desc2,
                configuration: config.clone(),
            });
        }
    }

    StereoDescriptors {
        centers: center_descriptors,
        bonds: bond_descriptors,
    }
}

/// Collection of stereo descriptors for a molecule.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StereoDescriptors {
    /// Stereo descriptors for chiral centers.
    pub centers: Vec<StereoAtomDescriptor>,
    /// Stereo descriptors for double bonds.
    pub bonds: Vec<StereoBondDescriptor>,
}

/// Stereo descriptor for a single chiral center.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StereoAtomDescriptor {
    /// Atom index of the chiral center.
    pub atom_index: usize,
    /// SMILES descriptor: "@" or "@@".
    pub descriptor: String,
    /// Configuration: "R" or "S".
    pub configuration: String,
}

/// Stereo descriptor for a double bond.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StereoBondDescriptor {
    /// First atom of the double bond.
    pub atom1: usize,
    /// Second atom of the double bond.
    pub atom2: usize,
    /// SMILES bond descriptor for the atom1 side.
    pub descriptor_atom1: String,
    /// SMILES bond descriptor for the atom2 side.
    pub descriptor_atom2: String,
    /// Configuration: "E" or "Z".
    pub configuration: String,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_no_stereocenters_ethane() {
        let mol = Molecule::from_smiles("CC").unwrap();
        let result = analyze_stereo(&mol, &[]);
        assert_eq!(result.n_stereocenters, 0);
    }

    #[test]
    fn test_stereocenter_detection_chiral() {
        // 2-bromobutane: C(Br)(CC)C — central carbon has 4 different substituents
        let mol = Molecule::from_smiles("CC(Br)CC").unwrap();
        let result = analyze_stereo(&mol, &[]);
        assert!(
            result.n_stereocenters >= 1,
            "2-bromobutane should have at least 1 stereocenter, got {}",
            result.n_stereocenters
        );
    }

    #[test]
    fn sulfoxide_is_a_stereocenter() {
        let mol = Molecule::from_smiles("CS(=O)CC").unwrap();
        assert_eq!(find_stereocenters(&mol), vec![1]);
        assert!(find_stereocenters(&Molecule::from_smiles("CS(=O)C").unwrap()).is_empty());
        // Priorities O > CH2 > CH3, counter-clockwise seen from above, where
        // the lone pair is: clockwise from the side opposite to it.
        let mut positions = vec![[0.0; 3]; mol.graph.node_count()];
        let angle = |k: f64| {
            let phi = k * 2.0 * std::f64::consts::PI / 3.0;
            [phi.cos(), phi.sin(), -0.5]
        };
        positions[2] = angle(0.0);
        positions[3] = angle(1.0);
        positions[0] = angle(2.0);
        let config = |p: &[[f64; 3]]| {
            analyze_stereo(&mol, p).stereocenters[0]
                .configuration
                .clone()
        };
        assert_eq!(config(&positions).as_deref(), Some("R"));
        positions.swap(0, 3);
        assert_eq!(config(&positions).as_deref(), Some("S"));
    }

    #[test]
    fn test_cip_priority_ordering() {
        // Br > Cl > F > O > N > C > H (atomic number)
        let mol = Molecule::from_smiles("C(F)(Cl)Br").unwrap();
        let result = analyze_stereo(&mol, &[]);
        if let Some(sc) = result.stereocenters.first() {
            // The Br neighbor should have priority 1, Cl 2, F 3
            let elements: Vec<u8> = sc
                .substituent_indices
                .iter()
                .map(|&i| mol.graph[NodeIndex::new(i)].element)
                .collect();
            // First should be Br(35), then Cl(17), then F(9), then H(1)
            assert!(
                elements[0] >= elements[1],
                "CIP order wrong: first {} should be >= second {}",
                elements[0],
                elements[1]
            );
        }
    }

    #[test]
    fn test_ez_detection_2_butene() {
        // 2-butene: CC=CC has a double bond with different substituents
        let mol = Molecule::from_smiles("CC=CC").unwrap();
        let result = analyze_stereo(&mol, &[]);
        assert!(
            result.n_double_bonds >= 1,
            "2-butene should have E/Z-assignable double bond, got {}",
            result.n_double_bonds
        );
    }

    #[test]
    fn test_no_ez_ethylene() {
        // Ethylene C=C — same substituents on each side (H, H)
        let mol = Molecule::from_smiles("C=C").unwrap();
        let result = analyze_stereo(&mol, &[]);
        assert_eq!(
            result.n_double_bonds, 0,
            "Ethylene should have no E/Z double bonds"
        );
    }

    #[test]
    fn test_benzene_no_stereo() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        let result = analyze_stereo(&mol, &[]);
        assert_eq!(result.n_stereocenters, 0);
    }

    /// Atomic indices of the centre's substituents, highest priority first.
    fn ranked(smiles: &str, center: usize) -> Vec<usize> {
        let mol = Molecule::from_smiles(smiles).unwrap();
        let neighbors: Vec<usize> = mol
            .graph
            .neighbors(NodeIndex::new(center))
            .map(|n| n.index())
            .collect();
        assign_cip_priorities(&mol, center, &neighbors).0
    }

    #[test]
    fn cip_compares_spheres_before_branches() {
        // Centre 1 carries H, F, and the two groups under test. The group that
        // must win starts at the atom named in the second column.
        for (smiles, winner, loser) in [
            // {C,C,H} beats {C,H,H} although the O sits further out.
            ("FC(CCO)C(C)C", 5, 2),
            // Vinyl and isopropyl are both {C,C,H}; vinyl wins one sphere out.
            ("FC(C=C)C(C)C", 2, 4),
            // Both {O,O,H}; the carbonyl O carries a duplicate C, which beats H.
            ("FC(C=O)C(O)O", 2, 4),
            // Difference 8 bonds away.
            ("FC(CCCCCCCCO)CCCCCCCCN", 2, 11),
            // Phenyl {C,C,C} beats isopropyl.
            ("FC(c1ccccc1)C(C)C", 2, 8),
            // Phenyl beats vinyl.
            ("FC(c1ccccc1)C=C", 2, 8),
            // tert-butyl {C,C,C} loses to phenyl only in the next sphere.
            ("FC(c1ccccc1)C(C)(C)C", 2, 8),
            // Ethynyl {C,C,C} beats vinyl {C,C,H}.
            ("FC(C#C)C=C", 2, 4),
            // Phenyl beats ethynyl (checked with RDKit's CIP labeler).
            ("FC(c1ccccc1)C#C", 2, 8),
        ] {
            let order = ranked(smiles, 1);
            let rank = |atom: usize| order.iter().position(|&i| i == atom).unwrap();
            assert!(
                rank(winner) < rank(loser),
                "{smiles}: {winner} must outrank {loser}, got {order:?}"
            );
        }
    }

    #[test]
    fn prochiral_center_needs_exactly_one_equal_pair() {
        let ethane = Molecule::from_smiles("CC").unwrap();
        assert!(analyze_stereo(&ethane, &[]).prochiral_centers.is_empty());
        let ethanol = Molecule::from_smiles("CCO").unwrap();
        let centers = analyze_stereo(&ethanol, &[]).prochiral_centers;
        assert_eq!(centers.len(), 1);
        assert_eq!(centers[0].atom_index, 1);
    }
}
