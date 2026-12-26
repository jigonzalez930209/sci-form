//! Molecular graph representation backed by `petgraph`.
//!
//! Defines [`Atom`], [`Bond`], and [`Molecule`] — the core data model consumed by
//! conformer generation, force fields, electronic methods, and all property modules.
//! Atoms carry hybridization, chirality, and aromaticity; bonds carry order and stereo.

use nalgebra::Vector3;
pub use petgraph::graph::NodeIndex;
use petgraph::graph::UnGraph;
use petgraph::visit::EdgeRef;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
/// Hybridization state of an atom, used to compute bond angles and geometry.
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum Hybridization {
    /// sp hybridised: two σ-bonds, linear geometry (180°).
    SP,
    /// sp² hybridised: three σ-bonds, trigonal-planar geometry (120°).
    SP2,
    /// sp³ hybridised: four σ-bonds, tetrahedral geometry (109.5°).
    SP3,
    /// sp³d hybridised: five σ-bonds, trigonal-bipyramidal geometry.
    SP3D,
    /// sp³d² hybridised: six σ-bonds, octahedral geometry.
    SP3D2,
    /// Not assigned yet (e.g. before SMILES parsing) or not one of the
    /// five classical states.
    Unknown,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
/// Tetrahedral chirality type derived from the SMILES `@`/`@@` specification.
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum ChiralType {
    /// No tetrahedral stereochemistry assigned.
    Unspecified,
    /// Clockwise (`@@`) tetrahedral configuration: seen from the first neighbour, the
    /// others turn clockwise. Neighbours count in the order their bonds were added,
    /// which the SMILES parser converts to from the order they were written in.
    TetrahedralCW,
    /// Counter-clockwise (`@`) tetrahedral configuration, counted the same way.
    TetrahedralCCW,
    /// A stereochemistry that is not tetrahedral. The SMILES parser does not
    /// currently produce this variant.
    Other,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
/// E/Z (cis/trans) stereochemistry of a double bond.
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum BondStereo {
    /// No double-bond stereochemistry specified.
    None,
    /// *E* configuration: the higher-priority substituents are on opposite sides.
    E,
    /// *Z* configuration: the higher-priority substituents are on the same side.
    Z,
    /// Stereochemistry not fixed to one configuration: the bond may be either
    /// *E* or *Z*. The SMILES parser does not currently produce this variant.
    Any,
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
/// Bond order: single, double, triple, aromatic, or unknown.
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum BondOrder {
    /// Single bond (σ only).
    Single,
    /// Double bond (one σ plus one π).
    Double,
    /// Triple bond (one σ plus two π).
    Triple,
    /// Aromatic bond, as used in the aromatic SMILES form.
    Aromatic,
    /// Bond order not determined.
    Unknown,
}

#[derive(Clone, Debug)]
/// A single atom node in the molecular graph.
pub struct Atom {
    /// Atomic number (proton number Z) of the element, e.g. 6 for carbon.
    pub element: u8,
    /// Cartesian coordinates of the atom in **Ångström**.
    pub position: Vector3<f32>,
    /// Net atomic charge carried by the atom, in units of the elementary
    /// charge (**e**).
    ///
    /// A freshly parsed molecule carries the SMILES formal charge here (0 for
    /// a neutral atom); the field is a float so that a partial charge can be
    /// stored instead. The GPU force-field paths read it: MMFF94 uses it in
    /// its Coulomb term and the GPU nuclear-attraction matrix uses it as the
    /// nuclear charge.
    pub charge: f32,
    /// Formal integer charge in units of the elementary charge (**e**).
    ///
    /// Negative for anions, positive for cations, 0 for a neutral atom.
    pub formal_charge: i8,
    /// Hybridization state assigned during SMILES parsing.
    pub hybridization: Hybridization,
    /// Tetrahedral stereochemistry assigned during SMILES parsing.
    pub chiral_tag: ChiralType,
    /// Hydrogen count written inside the SMILES brackets of this atom.
    ///
    /// It is 0 for atoms that were not written in brackets and for the
    /// hydrogen atoms that the parser adds for implicit-hydrogen
    /// completion: those are added as separate graph nodes. For a bracketed
    /// atom the value is the exact hydrogen count of that atom.
    pub explicit_h: u8,
    /// True for atoms written inside SMILES brackets: their hydrogen count is
    /// exactly `explicit_h` and no implicit hydrogens are added.
    pub no_implicit_h: bool,
}

#[derive(Clone, Debug)]
/// A bond edge in the molecular graph.
pub struct Bond {
    /// Bond order of the connection.
    pub order: BondOrder,
    /// Double-bond stereochemistry of the connection.
    pub stereo: BondStereo,
}

impl Atom {
    /// Construct a new atom with the given atomic number at the given 3D position.
    /// Hybridization defaults to `Unknown` and is assigned during SMILES parsing.
    pub fn new(atomic_number: u8, x: f32, y: f32, z: f32) -> Self {
        Atom {
            element: atomic_number,
            position: Vector3::new(x, y, z),
            charge: 0.0,
            formal_charge: 0,
            hybridization: Hybridization::Unknown,
            chiral_tag: ChiralType::Unspecified,
            explicit_h: 0,
            no_implicit_h: false,
        }
    }
}

// Representing Molecule utilizing petgraph
/// Molecular graph: atoms as nodes, bonds as edges.
/// Constructed from a SMILES string via [`Molecule::from_smiles`].
#[derive(Clone)]
pub struct Molecule {
    /// Undirected multigraph whose nodes are [`Atom`]s and whose edges are
    /// [`Bond`]s. Node indices are the atom indices used throughout the
    /// crate.
    pub graph: UnGraph<Atom, Bond>,
    /// Name of the molecule; for molecules parsed from SMILES this is the
    /// original SMILES string.
    pub name: String,
}

/// Mass numbers of the atoms written with an isotope, by atom index.
///
/// Kept apart from [`Molecule`] and [`Atom`] so that code building either by
/// hand keeps compiling; a later major release moves the mass number into
/// [`Atom`]. Read it with [`Molecule::from_smiles_all_isotopes`] and hand it
/// to [`crate::canonical_smiles::to_canonical_smiles_all_with_isotopes`].
/// Atoms of natural abundance have no entry.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Isotopes(std::collections::BTreeMap<usize, u16>);

impl Isotopes {
    /// No labelled atom.
    pub fn new() -> Self {
        Self::default()
    }

    /// Mass number of an atom, such as `13` for `[13C]`; `None` at natural abundance.
    pub fn get(&self, atom: NodeIndex) -> Option<u16> {
        self.0.get(&atom.index()).copied()
    }

    /// Set the mass number of an atom; `None` restores natural abundance.
    pub fn set(&mut self, atom: NodeIndex, mass_number: Option<u16>) {
        match mass_number {
            Some(mass) => self.0.insert(atom.index(), mass),
            None => self.0.remove(&atom.index()),
        };
    }

    /// True when no atom is labelled.
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// A hydrogen that SMILES leaves implicit: bonded to one atom and unlabelled.
    pub(crate) fn is_implicit_hydrogen(&self, mol: &Molecule, atom: NodeIndex) -> bool {
        mol.graph[atom].element == 1
            && self.get(atom).is_none()
            && mol.graph.neighbors(atom).count() == 1
    }
}

impl Molecule {
    /// Create an empty molecule with the given name.
    pub fn new(name: &str) -> Self {
        Self {
            graph: UnGraph::new_undirected(),
            name: name.to_string(),
        }
    }

    /// Parse a SMILES string into a molecule.
    ///
    /// Automatically adds implicit hydrogens, assigns hybridization, detects
    /// ring membership (SSSR), and retains only the largest fragment if the
    /// SMILES contains multiple disconnected components (e.g. salts);
    /// [`Molecule::dropped_fragments_warning`] tells what was left out.
    pub fn from_smiles(smiles: &str) -> Result<Self, String> {
        let mut mol = Self::from_smiles_all(smiles)?;
        // If molecule has disconnected fragments (salts etc.), keep only the largest
        let components = petgraph::algo::connected_components(&mol.graph);
        if components > 1 {
            mol = mol.largest_fragment();
        }
        Ok(mol)
    }

    /// Parse a SMILES string while keeping every disconnected fragment.
    ///
    /// Use this for multi-fragment reaction paths where the coordinates and
    /// force field must include all components (e.g. `CC=O.O`). The regular
    /// [`Molecule::from_smiles`] intentionally keeps only the largest fragment
    /// for single-molecule chemistry.
    pub fn from_smiles_all(smiles: &str) -> Result<Self, String> {
        let mut mol = Self::new(smiles);
        let mut parser = crate::smiles::SmilesParser::new(smiles, &mut mol);
        parser.parse()?;
        Ok(mol)
    }

    /// Message for a SMILES whose smaller fragments [`Molecule::from_smiles`]
    /// drops, or `None` when it keeps every atom (or cannot be parsed).
    ///
    /// ```
    /// use sci_form_core::graph::Molecule;
    ///
    /// assert!(Molecule::dropped_fragments_warning("CCO").is_none());
    /// let warning = Molecule::dropped_fragments_warning("CCO.O").unwrap();
    /// assert!(warning.contains("3 of 12 atoms"));
    /// ```
    pub fn dropped_fragments_warning(smiles: &str) -> Option<String> {
        if !smiles.contains('.') {
            return None;
        }
        let all = Self::from_smiles_all(smiles).ok()?;
        let total = all.graph.node_count();
        let fragments = petgraph::algo::connected_components(&all.graph);
        if fragments < 2 {
            return None;
        }
        let dropped = total - all.largest_fragment().graph.node_count();
        Some(format!(
            "SMILES '{smiles}' has {fragments} disconnected fragments; only the largest is used and {dropped} of {total} atoms are ignored"
        ))
    }

    /// Like [`Molecule::from_smiles_all`], also returning the isotopes written in the string.
    pub fn from_smiles_all_isotopes(smiles: &str) -> Result<(Self, Isotopes), String> {
        let mut mol = Self::new(smiles);
        let mut parser = crate::smiles::SmilesParser::new(smiles, &mut mol);
        parser.parse()?;
        let isotopes = parser.into_isotopes();
        Ok((mol, isotopes))
    }

    /// Like [`Molecule::from_smiles`], also returning the isotopes of the atoms that are kept.
    pub fn from_smiles_isotopes(smiles: &str) -> Result<(Self, Isotopes), String> {
        let (mol, isotopes) = Self::from_smiles_all_isotopes(smiles)?;
        if petgraph::algo::connected_components(&mol.graph) <= 1 {
            return Ok((mol, isotopes));
        }
        let (fragment, new_index) = mol.largest_fragment_with_indices();
        let mut kept = Isotopes::new();
        for (old, new) in new_index.into_iter().enumerate() {
            if let Some(new) = new {
                kept.set(new, isotopes.get(NodeIndex::new(old)));
            }
        }
        Ok((fragment, kept))
    }

    /// Returns a new Molecule containing only the largest connected component.
    fn largest_fragment(self) -> Molecule {
        self.largest_fragment_with_indices().0
    }

    /// The largest connected component and the index in it of each atom of `self`.
    fn largest_fragment_with_indices(self) -> (Molecule, Vec<Option<NodeIndex>>) {
        use petgraph::visit::EdgeRef;
        let n = self.graph.node_count();
        // BFS to find connected components
        let mut component = vec![usize::MAX; n];
        let mut comp_sizes = Vec::new();
        let mut comp_id = 0;
        for start in 0..n {
            if component[start] != usize::MAX {
                continue;
            }
            let mut size = 0;
            let mut queue = std::collections::VecDeque::new();
            queue.push_back(start);
            component[start] = comp_id;
            while let Some(cur) = queue.pop_front() {
                size += 1;
                for nb in self.graph.neighbors(NodeIndex::new(cur)) {
                    if component[nb.index()] == usize::MAX {
                        component[nb.index()] = comp_id;
                        queue.push_back(nb.index());
                    }
                }
            }
            comp_sizes.push(size);
            comp_id += 1;
        }
        let best_comp = comp_sizes
            .iter()
            .enumerate()
            .max_by_key(|(_, &s)| s)
            .map(|(i, _)| i)
            .unwrap_or(0);

        // Build new molecule with only atoms from the largest component
        let mut new_mol = Molecule::new(&self.name);
        let mut old_to_new = vec![None; n];
        for old_idx in 0..n {
            if component[old_idx] == best_comp {
                let atom = self.graph[NodeIndex::new(old_idx)].clone();
                let new_idx = new_mol.graph.add_node(atom);
                old_to_new[old_idx] = Some(new_idx);
            }
        }
        for edge in self.graph.edge_references() {
            let a = edge.source().index();
            let b = edge.target().index();
            if let (Some(na), Some(nb)) = (old_to_new[a], old_to_new[b]) {
                new_mol.graph.add_edge(na, nb, edge.weight().clone());
            }
        }
        (new_mol, old_to_new)
    }

    /// Add an atom node to the graph, returning its index.
    pub fn add_atom(&mut self, atom: Atom) -> NodeIndex {
        self.graph.add_node(atom)
    }

    /// The neighbours of `atom` in the order its [`ChiralType`] refers to: the order in
    /// which their bonds were added.
    pub(crate) fn tag_neighbors(&self, atom: NodeIndex) -> Vec<usize> {
        let mut edges: Vec<_> = self
            .graph
            .edges(atom)
            .map(|edge| {
                let other = if edge.source() == atom {
                    edge.target()
                } else {
                    edge.source()
                };
                (edge.id().index(), other.index())
            })
            .collect();
        edges.sort_unstable();
        edges.into_iter().map(|(_, other)| other).collect()
    }

    /// Add a bond edge between two atom indices.
    pub fn add_bond(&mut self, a: NodeIndex, b: NodeIndex, bond: Bond) {
        self.graph.add_edge(a, b, bond);
    }
}

// =============== ATOMIC CONSTANTS ==================

/// Returns the covalent radius (in Å) for a given atomic number
/// Data derived from RDKit's atomic_data.cpp
pub fn get_covalent_radius(atomic_number: u8) -> f64 {
    match atomic_number {
        1 => 0.31,  // H
        2 => 0.28,  // He
        3 => 1.28,  // Li
        4 => 0.96,  // Be
        5 => 0.84,  // B
        6 => 0.76,  // C
        7 => 0.71,  // N
        8 => 0.66,  // O
        9 => 0.57,  // F
        10 => 0.58, // Ne
        11 => 1.66, // Na
        12 => 1.41, // Mg
        13 => 1.21, // Al
        14 => 1.11, // Si
        15 => 1.07, // P
        16 => 1.05, // S
        17 => 1.02, // Cl
        18 => 1.06, // Ar
        19 => 1.96, // K
        20 => 1.71, // Ca
        21 => 1.48, // Sc
        22 => 1.36, // Ti
        23 => 1.34, // V
        24 => 1.22, // Cr
        25 => 1.19, // Mn
        26 => 1.16, // Fe
        27 => 1.11, // Co
        28 => 1.10, // Ni
        29 => 1.12, // Cu
        30 => 1.18, // Zn
        31 => 1.24, // Ga
        32 => 1.21, // Ge
        33 => 1.21, // As
        34 => 1.16, // Se
        35 => 1.20, // Br
        36 => 1.16, // Kr
        37 => 2.10, // Rb
        38 => 1.85, // Sr
        39 => 1.63, // Y
        40 => 1.54, // Zr
        41 => 1.47, // Nb
        42 => 1.38, // Mo
        43 => 1.28, // Tc
        44 => 1.25, // Ru
        45 => 1.25, // Rh
        46 => 1.20, // Pd
        47 => 1.28, // Ag
        48 => 1.36, // Cd
        49 => 1.42, // In
        50 => 1.40, // Sn
        51 => 1.40, // Sb
        52 => 1.36, // Te
        53 => 1.39, // I
        54 => 1.40, // Xe
        55 => 2.32, // Cs
        56 => 1.96, // Ba
        72 => 1.50, // Hf
        73 => 1.38, // Ta
        74 => 1.37, // W
        75 => 1.35, // Re
        76 => 1.26, // Os
        77 => 1.27, // Ir
        78 => 1.23, // Pt
        79 => 1.24, // Au
        80 => 1.33, // Hg
        81 => 1.44, // Tl
        82 => 1.46, // Pb
        83 => 1.48, // Bi
        84 => 1.46, // Po
        85 => 1.45, // At
        86 => 1.50, // Rn
        _ => 0.76,  // Fallback to Carbon's radius if unknown mostly
    }
}

/// Returns the Van der Waals radius (in Å)
pub fn get_vdw_radius(atomic_number: u8) -> f64 {
    // RDKit's PeriodicTable::getRvdw values
    match atomic_number {
        1 => 1.20,  // H
        2 => 1.40,  // He
        3 => 1.82,  // Li
        4 => 1.53,  // Be
        5 => 1.92,  // B
        6 => 1.70,  // C
        7 => 1.60,  // N (was 1.55)
        8 => 1.55,  // O (was 1.52)
        9 => 1.50,  // F (was 1.47)
        10 => 1.54, // Ne
        11 => 2.27, // Na
        12 => 1.73, // Mg
        14 => 2.10, // Si
        15 => 1.80, // P
        16 => 1.80, // S
        17 => 1.80, // Cl (was 1.75)
        18 => 1.88, // Ar
        35 => 1.90, // Br (was 1.85)
        53 => 2.10, // I (was 1.98)
        _ => 2.0,
    }
}

/// Returns the ideal bond angle (in radians) for a given hybridization
pub fn get_ideal_angle(hybridization: &Hybridization) -> f64 {
    match hybridization {
        Hybridization::SP => std::f64::consts::PI, // 180 degrees
        Hybridization::SP2 => 2.0 * std::f64::consts::PI / 3.0, // 120 degrees
        Hybridization::SP3 => 109.5 * std::f64::consts::PI / 180.0, // 109.5 degrees
        Hybridization::SP3D => 105.0 * std::f64::consts::PI / 180.0, // 105 degrees (approx)
        Hybridization::SP3D2 => 90.0 * std::f64::consts::PI / 180.0, // 90 degrees
        Hybridization::Unknown => 109.5 * std::f64::consts::PI / 180.0, // Fallback to tetrahedral
    }
}

/// BFS shortest path (in bonds) from `start` to `target` in the molecular graph,
/// excluding the node `exclude`. Used to detect ring membership and ring sizes.
/// Returns `None` if no path exists within `limit` bonds.
pub fn min_path_excluding(
    mol: &Molecule,
    start: petgraph::graph::NodeIndex,
    target: petgraph::graph::NodeIndex,
    exclude: petgraph::graph::NodeIndex,
    limit: usize,
) -> Option<usize> {
    if mol.graph.contains_edge(start, target) {
        return Some(1);
    }
    // `Vec<bool>` visited flags instead of a `HashSet`: these BFS helpers are
    // called per bond/atom during conformer generation and hashing dominated
    // their profile (~8 % of `embed` before this change).
    let mut queue = std::collections::VecDeque::new();
    let mut visited = vec![false; mol.graph.node_count()];
    queue.push_back((start, 0));
    visited[start.index()] = true;

    while let Some((curr, dist)) = queue.pop_front() {
        if dist >= limit {
            continue;
        }
        for n in mol.graph.neighbors(curr) {
            if n == target {
                return Some(dist + 1);
            }
            if n != exclude && !visited[n.index()] {
                visited[n.index()] = true;
                queue.push_back((n, dist + 1));
            }
        }
    }
    None
}

/// BFS shortest path from start to target, excluding two intermediate nodes.
pub fn min_path_excluding2(
    mol: &Molecule,
    start: petgraph::graph::NodeIndex,
    target: petgraph::graph::NodeIndex,
    excl1: petgraph::graph::NodeIndex,
    excl2: petgraph::graph::NodeIndex,
    limit: usize,
) -> Option<usize> {
    let mut queue = std::collections::VecDeque::new();
    let mut visited = vec![false; mol.graph.node_count()];
    visited[excl1.index()] = true;
    visited[excl2.index()] = true;
    visited[start.index()] = true;

    // Always start from neighbors, skipping target to avoid counting the direct bond
    for n in mol.graph.neighbors(start) {
        if n == target {
            continue; // Skip direct bond — we want an alternative path
        }
        if !visited[n.index()] {
            visited[n.index()] = true;
            queue.push_back((n, 1usize));
        }
    }

    while let Some((curr, dist)) = queue.pop_front() {
        if dist >= limit {
            continue;
        }
        for n in mol.graph.neighbors(curr) {
            if n == target {
                return Some(dist + 1);
            }
            if !visited[n.index()] {
                visited[n.index()] = true;
                queue.push_back((n, dist + 1));
            }
        }
    }
    None
}

/// Whether an atom belongs to a ring of any size.
pub fn atom_in_ring(mol: &Molecule, atom: petgraph::graph::NodeIndex) -> bool {
    // It does when a walk that leaves through one neighbour, without coming back
    // through the atom, reaches another one.
    let ends: Vec<NodeIndex> = mol.graph.neighbors(atom).collect();
    let mut visited = vec![false; mol.graph.node_count()];
    visited[atom.index()] = true;
    for &start in &ends {
        if visited[start.index()] {
            return true;
        }
        let mut pending = vec![start];
        visited[start.index()] = true;
        while let Some(at) = pending.pop() {
            for next in mol.graph.neighbors(at) {
                if !std::mem::replace(&mut visited[next.index()], true) {
                    pending.push(next);
                }
            }
        }
    }
    false
}

/// [`atom_in_ring`] for every atom at once, in linear time.
pub fn atoms_in_rings(mol: &Molecule) -> Vec<bool> {
    let n = mol.graph.node_count();
    let mut depth = vec![usize::MAX; n];
    let mut parent = vec![usize::MAX; n];
    let mut order = Vec::with_capacity(n);
    for root in 0..n {
        if depth[root] != usize::MAX {
            continue;
        }
        let mut pending = vec![(root, usize::MAX)];
        while let Some((atom, from)) = pending.pop() {
            if depth[atom] != usize::MAX {
                continue;
            }
            depth[atom] = if from == usize::MAX {
                0
            } else {
                depth[from] + 1
            };
            parent[atom] = from;
            order.push(atom);
            for next in mol.graph.neighbors(NodeIndex::new(atom)) {
                if depth[next.index()] == usize::MAX {
                    pending.push((next.index(), atom));
                }
            }
        }
    }
    // Every bond outside the depth-first tree closes a ring over the tree path
    // between its ends, and one end is an ancestor of the other.
    let mut closures = vec![0i64; n];
    for edge in mol.graph.edge_references() {
        let (a, b) = (edge.source().index(), edge.target().index());
        if parent[a] != b && parent[b] != a {
            let (low, high) = if depth[a] > depth[b] { (a, b) } else { (b, a) };
            closures[low] += 1;
            closures[high] -= 1;
        }
    }
    let mut in_ring = vec![false; n];
    for &atom in order.iter().rev() {
        if closures[atom] > 0 {
            in_ring[atom] = true;
            in_ring[parent[atom]] = true;
        }
        if parent[atom] != usize::MAX {
            closures[parent[atom]] += closures[atom];
        }
    }
    in_ring
}

/// Check if a bond (edge between a and b) is in a ring of exactly the given size.
pub fn bond_in_ring_of_size(
    mol: &Molecule,
    a: petgraph::graph::NodeIndex,
    b: petgraph::graph::NodeIndex,
    ring_size: usize,
) -> bool {
    // min_path_excluding2 skips the direct a-b bond and finds the shortest alternative path.
    // For a ring of size `ring_size`, the alternative path has ring_size - 1 edges.
    min_path_excluding2(mol, a, b, a, a, ring_size).is_some_and(|d| d == ring_size - 1)
}

/// Returns the ideal bond angle accounting for rings topological constraints
/// Helper: compute the ring interior angle for a given hybridization and ring size.
/// Matches RDKit's _setRingAngle logic.
fn ring_angle_for(ahyb: &Hybridization, ring_size: usize) -> f64 {
    use std::f64::consts::PI;
    if ring_size == 3 || ring_size == 4 || (*ahyb == Hybridization::SP2 && ring_size <= 8) {
        PI * (1.0 - 2.0 / ring_size as f64)
    } else if *ahyb == Hybridization::SP3 {
        if ring_size == 5 {
            104.0 * PI / 180.0
        } else {
            109.5 * PI / 180.0
        }
    } else if *ahyb == Hybridization::SP3D {
        105.0 * PI / 180.0
    } else {
        // RDKit's _setRingAngle defaults to 120° for unhandled hybridizations (SP, SP3D2, etc.)
        120.0 * PI / 180.0
    }
}

/// Returns the ideal 1–2–3 bond angle (radians) between atoms `n1`–`center`–`n2`,
/// accounting for ring strain in small rings (3-, 4-, 5-membered).
pub fn get_corrected_ideal_angle(
    mol: &Molecule,
    center: petgraph::graph::NodeIndex,
    n1: petgraph::graph::NodeIndex,
    n2: petgraph::graph::NodeIndex,
) -> f64 {
    use std::f64::consts::PI;
    let ahyb = &mol.graph[center].hybridization;

    // Check if n1 and n2 are in a ring through center
    let dist = min_path_excluding(mol, n1, n2, center, 8);

    match dist {
        Some(1) => return 60.0 * PI / 180.0, // 3-ring
        Some(2) => return 90.0 * PI / 180.0, // 4-ring
        _ => {}
    }

    // RDKit special case: exocyclic angles at SP3 atoms in small rings.
    // When n1-n2 are NOT in a 3- or 4-ring through center, but center IS in a 3- or 4-ring,
    // the exocyclic angle is widened: 116° for 3-ring, 112° for 4-ring.
    // dist > 2 means the pair is not directly in any 3-ring (dist=1) or 4-ring (dist=2),
    // so it's either in a larger ring envelope (fused system) or truly exocyclic.
    if *ahyb == Hybridization::SP3 && dist.is_none_or(|d| d > 2) {
        let nbs: Vec<_> = mol.graph.neighbors(center).collect();
        let mut smallest_ring = 0usize;
        for i in 0..nbs.len() {
            for j in (i + 1)..nbs.len() {
                if let Some(p) = min_path_excluding(mol, nbs[i], nbs[j], center, 8) {
                    let rs = p + 2;
                    if rs == 3 {
                        smallest_ring = if smallest_ring == 0 {
                            3
                        } else {
                            smallest_ring.min(3)
                        };
                    } else if rs == 4 && smallest_ring != 3 {
                        smallest_ring = if smallest_ring == 0 {
                            4
                        } else {
                            smallest_ring.min(4)
                        };
                    }
                }
            }
        }
        if smallest_ring == 3 {
            return 116.0 * PI / 180.0;
        } else if smallest_ring == 4 {
            return 112.0 * PI / 180.0;
        }
    }

    // For SP2 atoms with exactly 3 neighbors: use RDKit's approach of
    // distributing 360° among all neighbor pairs based on ring membership.
    // angleTaken = sum of ring angles, exo = (2π - angleTaken) / remaining_pairs
    if *ahyb == Hybridization::SP2 {
        let nbs: Vec<_> = mol.graph.neighbors(center).collect();
        if nbs.len() == 3 {
            // Find ring size for each pair
            let pairs = [(0, 1, 2), (0, 2, 1), (1, 2, 0)];
            let mut ring_angles = [0.0f64; 3]; // angles for pairs (0,1), (0,2), (1,2)
            let mut in_ring = [false; 3];

            for (idx, &(a, b, _)) in pairs.iter().enumerate() {
                let d = min_path_excluding(mol, nbs[a], nbs[b], center, 8);
                if let Some(p) = d {
                    let rs = p + 2;
                    if rs <= 8 {
                        ring_angles[idx] = ring_angle_for(ahyb, rs);
                        in_ring[idx] = true;
                    }
                }
            }

            let ring_count = in_ring.iter().filter(|&&x| x).count();
            // Identify which pair index corresponds to (n1, n2)
            let target_idx = if (nbs[0] == n1 && nbs[1] == n2) || (nbs[1] == n1 && nbs[0] == n2) {
                0
            } else if (nbs[0] == n1 && nbs[2] == n2) || (nbs[2] == n1 && nbs[0] == n2) {
                1
            } else {
                2
            };

            if in_ring[target_idx] && ring_count <= 1 {
                // Only this pair in a ring — return ring angle directly
                return ring_angles[target_idx];
            } else if !in_ring[target_idx] && ring_count > 0 {
                // This pair is NOT in a ring, but other pairs are:
                // exo angle = (2π - sum_of_ring_angles) / non_ring_pairs
                let angle_taken: f64 = ring_angles.iter().sum();
                let non_ring = 3 - ring_count;
                if non_ring > 0 {
                    let exo = (2.0 * PI - angle_taken) / non_ring as f64;
                    if exo > 0.0 {
                        return exo;
                    }
                }
            } else if ring_count >= 2 && in_ring[target_idx] {
                // This pair AND other pairs are in rings.
                // For fused junctions: check if this pair's "ring" is
                // actually the fused envelope. If the other two pairs
                // account for the full angle, use ring angles directly.
                let other_angle: f64 = (0..3)
                    .filter(|&i| i != target_idx && in_ring[i])
                    .map(|i| ring_angles[i])
                    .sum();
                let this_ring_expected = 2.0 * PI - other_angle;
                // If this pair's ring angle differs significantly from expected exo,
                // it's a fused envelope — use exo angle
                if (ring_angles[target_idx] - this_ring_expected).abs() > 0.05 {
                    return this_ring_expected;
                }
                return ring_angles[target_idx];
            }
        }
    }

    // Non-SP2 or fallback: use ring angle if in a ring
    if let Some(ring_path) = dist {
        let ring_size = ring_path + 2;
        if ring_size <= 8 {
            return ring_angle_for(ahyb, ring_size);
        }
    }

    get_ideal_angle(ahyb)
}
