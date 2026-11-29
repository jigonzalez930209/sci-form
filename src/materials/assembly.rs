//! Framework assembly: connecting SBUs into periodic crystal structures.
//!
//! The assembly process:
//! 1. Define metal-node SBUs and organic-linker SBUs
//! 2. Specify a target topology (e.g., cubic pcu for MOF-5)
//! 3. Place nodes at predefined positions within the unit cell
//! 4. Connect them via linkers along edges of the topology net
//! 5. Output the assembled periodic structure

use super::cell::UnitCell;
use super::sbu::Sbu;
use serde::{Deserialize, Serialize};

/// Maximum atom count accepted by the framework supercell wrappers.
///
/// One million atoms is large enough for the documented topologies and keeps
/// `make_supercell` from exhausting memory on an accidental huge replication.
pub const MAX_FRAMEWORK_ATOMS: usize = 1_000_000;

/// A placed atom in the assembled crystal structure.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrystalAtom {
    /// Atomic number.
    pub element: u8,
    /// Fractional coordinates in the unit cell.
    pub frac_coords: [f64; 3],
}

/// An assembled periodic crystal structure.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrystalStructure {
    /// Unit cell definition.
    pub cell: UnitCell,
    /// All atoms in the asymmetric unit (fractional coordinates).
    pub atoms: Vec<CrystalAtom>,
    /// Labels for tracking which SBU each atom came from.
    pub labels: Vec<String>,
}

/// Topology definition: positions and edges for a network.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Topology {
    /// Name of the topology (e.g., "pcu", "dia", "sql").
    pub name: String,
    /// Node positions in fractional coordinates.
    pub nodes: Vec<[f64; 3]>,
    /// Edges as (node_i, node_j, cell_offset_j).
    /// cell_offset_j = [da, db, dc] for the periodic image of node_j.
    pub edges: Vec<(usize, usize, [i32; 3])>,
    /// Edge-type index for each entry in [`Topology::edges`].
    ///
    /// Nets with inequivalent edges use distinct values; the assembler selects
    /// the linker SBU by this index. Older serialized topologies default to
    /// one type (`0`).
    #[serde(default)]
    pub edge_types: Vec<u8>,
}

impl Topology {
    /// The canonical names of the supported topologies.
    pub const SUPPORTED: &'static [&'static str] = &[
        "pcu",
        "dia",
        "sql",
        "bcu",
        "fcu",
        "nbo",
        "pts",
        "kgm",
        "hxl",
        "pillared_sql",
        "acs",
        "afw",
        "sod",
        "xah",
        "tfy",
    ];

    /// Primitive cubic (pcu) topology: single node at origin with 6 edges.
    /// Common for MOF-5 type structures.
    pub fn pcu() -> Self {
        Self {
            name: "pcu".to_string(),
            nodes: vec![[0.0, 0.0, 0.0]],
            edges: vec![
                (0, 0, [1, 0, 0]), // +a
                (0, 0, [0, 1, 0]), // +b
                (0, 0, [0, 0, 1]), // +c
            ],
            edge_types: vec![0; 3],
        }
    }

    /// Diamond (dia) topology: two nodes with tetrahedral connectivity.
    pub fn dia() -> Self {
        Self {
            name: "dia".to_string(),
            nodes: vec![[0.0, 0.0, 0.0], [0.25, 0.25, 0.25]],
            edges: vec![
                (0, 1, [0, 0, 0]),
                (0, 1, [-1, 0, 0]),
                (0, 1, [0, -1, 0]),
                (0, 1, [0, 0, -1]),
            ],
            edge_types: vec![0; 4],
        }
    }

    /// Square lattice (sql) for 2D frameworks.
    pub fn sql() -> Self {
        Self {
            name: "sql".to_string(),
            nodes: vec![[0.0, 0.0, 0.0]],
            edges: vec![(0, 0, [1, 0, 0]), (0, 0, [0, 1, 0])],
            edge_types: vec![0; 2],
        }
    }

    /// Body-centered cubic (bcu) topology: 2 nodes, 8-connected.
    /// Each corner node bonds to all 8 body centers around it
    /// (CsCl-like net, RCSR `bcu`, coordination 8 verified in F67).
    pub fn bcu() -> Self {
        Self {
            name: "bcu".to_string(),
            nodes: vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            edges: vec![
                (0, 1, [0, 0, 0]),
                (0, 1, [-1, 0, 0]),
                (0, 1, [0, -1, 0]),
                (0, 1, [0, 0, -1]),
                (0, 1, [-1, -1, 0]),
                (0, 1, [-1, 0, -1]),
                (0, 1, [0, -1, -1]),
                (0, 1, [-1, -1, -1]),
            ],
            edge_types: vec![0; 8],
        }
    }

    /// Face-centered cubic (fcu) topology: 4 nodes, 12-connected.
    /// Nodes at fcc positions; every node bonds to its 12 nearest
    /// neighbours at distance a/sqrt(2) (RCSR `fcu`, e.g. UiO-66;
    /// coordination 12 verified in F67).
    pub fn fcu() -> Self {
        Self {
            name: "fcu".to_string(),
            nodes: vec![
                [0.0, 0.0, 0.0],
                [0.0, 0.5, 0.5],
                [0.5, 0.0, 0.5],
                [0.5, 0.5, 0.0],
            ],
            edges: vec![
                (0, 1, [0, -1, -1]),
                (0, 1, [0, -1, 0]),
                (0, 1, [0, 0, -1]),
                (0, 1, [0, 0, 0]),
                (0, 2, [-1, 0, -1]),
                (0, 2, [-1, 0, 0]),
                (0, 2, [0, 0, -1]),
                (0, 2, [0, 0, 0]),
                (0, 3, [-1, -1, 0]),
                (0, 3, [-1, 0, 0]),
                (0, 3, [0, -1, 0]),
                (0, 3, [0, 0, 0]),
                (1, 2, [-1, 0, 0]),
                (1, 2, [-1, 1, 0]),
                (1, 2, [0, 0, 0]),
                (1, 2, [0, 1, 0]),
                (1, 3, [-1, 0, 0]),
                (1, 3, [-1, 0, 1]),
                (1, 3, [0, 0, 0]),
                (1, 3, [0, 0, 1]),
                (2, 3, [0, -1, 0]),
                (2, 3, [0, -1, 1]),
                (2, 3, [0, 0, 0]),
                (2, 3, [0, 0, 1]),
            ],
            edge_types: vec![0; 24],
        }
    }

    /// NbO (nbo) topology: 2 nodes with square-planar 4-connectivity.
    /// Found in MOF-101 and HKUST-1 (partially).
    pub fn nbo() -> Self {
        Self {
            name: "nbo".to_string(),
            nodes: vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            edges: vec![
                (0, 1, [0, 0, 0]),
                (0, 1, [-1, 0, 0]),
                (0, 1, [0, -1, 0]),
                (0, 1, [0, 0, -1]),
            ],
            edge_types: vec![0; 4],
        }
    }

    /// PtS (pts) topology: 2 nodes — one tetrahedral (4-conn) and one square-planar (4-conn).
    /// Found in MOF-11 and related pillared structures.
    pub fn pts() -> Self {
        Self {
            name: "pts".to_string(),
            nodes: vec![
                [0.0, 0.0, 0.0], // tetrahedral node
                [0.5, 0.5, 0.0], // square-planar node
            ],
            edges: vec![
                (0, 1, [0, 0, 0]),
                (0, 1, [0, -1, 0]),
                (0, 1, [0, 0, 1]),
                (0, 1, [0, -1, 1]),
            ],
            edge_types: vec![0; 4],
        }
    }

    /// Kagomé (kgm) topology: 3 nodes in 2D hexagonal Kagomé lattice.
    /// 4-connected, found in many layered MOFs.
    pub fn kgm() -> Self {
        Self {
            name: "kgm".to_string(),
            nodes: vec![[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.5, 0.5, 0.0]],
            edges: vec![
                (0, 2, [0, 0, 0]),
                (1, 2, [0, 0, 0]),
                (0, 1, [1, 0, 0]),
                (0, 1, [0, -1, 0]),
                (1, 2, [-1, 1, 0]),
                (0, 2, [0, -1, 0]),
            ],
            edge_types: vec![0; 6],
        }
    }

    /// Hexagonal (hxl) topology: single node with 6-connected hexagonal lattice.
    /// 2D honeycomb-like, found in layered coordination polymers.
    pub fn hxl() -> Self {
        Self {
            name: "hxl".to_string(),
            nodes: vec![[0.0, 0.0, 0.0]],
            edges: vec![(0, 0, [1, 0, 0]), (0, 0, [0, 1, 0]), (0, 0, [1, -1, 0])],
            edge_types: vec![0; 3],
        }
    }

    /// Simple cubic with pillars (pcu-pillar): pcu with additional vertical pillaring.
    /// Used for pillared-layer MOFs.
    pub fn pillared_sql() -> Self {
        Self {
            name: "pillared_sql".to_string(),
            nodes: vec![[0.0, 0.0, 0.0]],
            edges: vec![(0, 0, [1, 0, 0]), (0, 0, [0, 1, 0]), (0, 0, [0, 0, 1])],
            edge_types: vec![0; 3],
        }
    }

    /// Build a topology from a data-driven RCSR net.
    ///
    /// The assembler uses the symmetry-expanded node set and the unique edges
    /// with their periodic offsets, so multi-node and multi-edge nets
    /// (`afw`, `xah`, `tfy`, …) can be assembled by
    /// [`assemble_framework_with_linkers`].
    pub fn from_net(net: &super::topology_data::NetData) -> Self {
        Self {
            name: net.name.to_string(),
            nodes: net.assembly_nodes.iter().map(|n| n.frac).collect(),
            edges: net
                .assembly_edges
                .iter()
                .map(|e| (e.a, e.b, e.offset))
                .collect(),
            edge_types: net.assembly_edges.iter().map(|e| e.edge_type).collect(),
        }
    }

    /// Look up a topology by name string.
    ///
    /// The comparison is case-insensitive. Built-in homogeneous nets take
    /// precedence; the remaining RCSR nets from
    /// [`super::topology_data::TOPOLOGY_NETS`] are returned with their
    /// symmetry-expanded graph.
    ///
    /// # Errors
    ///
    /// Returns `Err` when the name is not one of [`Topology::SUPPORTED`].
    pub fn from_name(name: &str) -> Result<Self, String> {
        match name.to_ascii_lowercase().as_str() {
            "pcu" => Ok(Self::pcu()),
            "dia" => Ok(Self::dia()),
            "sql" => Ok(Self::sql()),
            "bcu" => Ok(Self::bcu()),
            "fcu" => Ok(Self::fcu()),
            "nbo" => Ok(Self::nbo()),
            "pts" => Ok(Self::pts()),
            "kgm" => Ok(Self::kgm()),
            "hxl" => Ok(Self::hxl()),
            "pillared_sql" => Ok(Self::pillared_sql()),
            other => {
                if let Some(net) = super::topology_data::TOPOLOGY_NETS
                    .iter()
                    .find(|net| net.name.eq_ignore_ascii_case(other))
                {
                    Ok(Self::from_net(net))
                } else {
                    Err(crate::method::unknown_method(
                        "'topology'",
                        name,
                        Self::SUPPORTED,
                    ))
                }
            }
        }
    }
}

impl CrystalStructure {
    /// Number of atoms in the structure.
    pub fn num_atoms(&self) -> usize {
        self.atoms.len()
    }

    /// Get all Cartesian coordinates (Å).
    pub fn cartesian_coords(&self) -> Vec<[f64; 3]> {
        self.atoms
            .iter()
            .map(|a| self.cell.frac_to_cart(a.frac_coords))
            .collect()
    }

    /// Get all atomic numbers.
    pub fn elements(&self) -> Vec<u8> {
        self.atoms.iter().map(|a| a.element).collect()
    }

    /// Generate a supercell by replicating the structure.
    pub fn make_supercell(&self, na: usize, nb: usize, nc: usize) -> CrystalStructure {
        let (new_cell, offsets) = self.cell.supercell(na, nb, nc);
        let mut new_atoms = Vec::new();
        let mut new_labels = Vec::new();

        let na_f = na as f64;
        let nb_f = nb as f64;
        let nc_f = nc as f64;

        for offset in &offsets {
            for (i, atom) in self.atoms.iter().enumerate() {
                new_atoms.push(CrystalAtom {
                    element: atom.element,
                    frac_coords: [
                        (atom.frac_coords[0] + offset[0]) / na_f,
                        (atom.frac_coords[1] + offset[1]) / nb_f,
                        (atom.frac_coords[2] + offset[2]) / nc_f,
                    ],
                });
                new_labels.push(self.labels[i].clone());
            }
        }

        CrystalStructure {
            cell: new_cell,
            atoms: new_atoms,
            labels: new_labels,
        }
    }
}

/// Assemble a framework by placing SBUs on a topology.
///
/// `node_sbu`: the SBU placed at each topology node
/// `linker_sbu`: the SBU placed along each topology edge
/// `topology`: the periodic net topology
/// `cell`: the unit cell for the framework
///
/// Returns the assembled crystal structure.
///
/// This is the single-linker convenience wrapper around
/// [`assemble_framework_with_linkers`].
pub fn assemble_framework(
    node_sbu: &Sbu,
    linker_sbu: &Sbu,
    topology: &Topology,
    cell: &UnitCell,
) -> CrystalStructure {
    assemble_framework_with_linkers(node_sbu, std::slice::from_ref(linker_sbu), topology, cell)
}

/// Validate an SBU and a cell before assembling a framework.
fn validate_sbu(sbu: &Sbu, role: &str) -> Result<(), String> {
    if sbu.elements.len() != sbu.positions.len() {
        return Err(format!(
            "{role} SBU '{}' has {} elements but {} positions",
            sbu.label,
            sbu.elements.len(),
            sbu.positions.len()
        ));
    }
    for (i, &element) in sbu.elements.iter().enumerate() {
        if element == 0 || element > 118 {
            return Err(format!(
                "{role} SBU '{}' atom {i} has invalid atomic number Z={element}",
                sbu.label
            ));
        }
    }
    for (i, position) in sbu.positions.iter().enumerate() {
        if position.iter().any(|value| !value.is_finite()) {
            return Err(format!(
                "{role} SBU '{}' atom {i} has a non-finite position",
                sbu.label
            ));
        }
    }
    Ok(())
}

fn validate_assembly_cell(cell: &UnitCell) -> Result<(), String> {
    if cell
        .lattice
        .iter()
        .flatten()
        .any(|value| !value.is_finite())
    {
        return Err("cell lattice must contain finite values".to_string());
    }
    let [a, b, c] = cell.lattice;
    let volume = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]);
    if volume.abs() < 1e-12 {
        return Err(format!("cell lattice is singular (volume = {volume})"));
    }
    Ok(())
}

/// Checked framework assembly for untrusted SBU/cell input.
///
/// Validates that each SBU has matching element/position arrays with finite
/// positions and Z=1..=118, and that the cell lattice is finite and
/// non-singular. Topology nodes must be finite. Invalid node indices and
/// missing linkers follow the unchecked assembler's documented fallback.
pub fn assemble_framework_with_linkers_checked(
    node_sbu: &Sbu,
    linkers: &[Sbu],
    topology: &Topology,
    cell: &UnitCell,
) -> Result<CrystalStructure, String> {
    validate_sbu(node_sbu, "node")?;
    for (index, linker) in linkers.iter().enumerate() {
        validate_sbu(linker, &format!("linker[{index}]"))?;
    }
    for (index, node) in topology.nodes.iter().enumerate() {
        if node.iter().any(|value| !value.is_finite()) {
            return Err(format!("topology node {index} has a non-finite position"));
        }
    }
    validate_assembly_cell(cell)?;
    Ok(assemble_framework_with_linkers(
        node_sbu, linkers, topology, cell,
    ))
}

/// Assemble a framework using one linker SBU per inequivalent edge type.
///
/// `linkers[type]` is used for an edge whose [`Topology::edge_types`] entry is
/// `type`. When `linkers` has fewer entries than the type index, the last
/// linker is reused; an empty slice places no linker atoms. Nets from
/// [`super::topology_data::TOPOLOGY_NETS`] carry their edge types through
/// [`Topology::from_net`], so `afw`, `xah` and `tfy` can combine different
/// linkers in the same framework.
///
/// Invalid node indices in a hand-built topology are skipped instead of
/// panicking.
pub fn assemble_framework_with_linkers(
    node_sbu: &Sbu,
    linkers: &[Sbu],
    topology: &Topology,
    cell: &UnitCell,
) -> CrystalStructure {
    let mut atoms = Vec::new();
    let mut labels = Vec::new();

    // 1. Place node SBUs at each topology node position
    for (ni, node_frac) in topology.nodes.iter().enumerate() {
        let node_cart = cell.frac_to_cart(*node_frac);

        for (ai, &elem) in node_sbu.elements.iter().enumerate() {
            let atom_cart = [
                node_cart[0] + node_sbu.positions[ai][0],
                node_cart[1] + node_sbu.positions[ai][1],
                node_cart[2] + node_sbu.positions[ai][2],
            ];
            let frac = cell.cart_to_frac(atom_cart);
            atoms.push(CrystalAtom {
                element: elem,
                frac_coords: frac,
            });
            labels.push(format!("node_{}", ni));
        }
    }

    // 2. Place linker SBUs along each topology edge
    for (ei, &(ni, nj, offset)) in topology.edges.iter().enumerate() {
        let Some(&node_i_frac) = topology.nodes.get(ni) else {
            continue;
        };
        let Some(&node_j_frac) = topology.nodes.get(nj) else {
            continue;
        };
        let node_j_frac = [
            node_j_frac[0] + offset[0] as f64,
            node_j_frac[1] + offset[1] as f64,
            node_j_frac[2] + offset[2] as f64,
        ];

        let edge_type = topology.edge_types.get(ei).copied().unwrap_or(0) as usize;
        let Some(linker_sbu) = linkers.get(edge_type).or_else(|| linkers.last()) else {
            continue;
        };

        let node_i_cart = cell.frac_to_cart(node_i_frac);
        let node_j_cart = cell.frac_to_cart(node_j_frac);

        // Midpoint
        let mid = [
            (node_i_cart[0] + node_j_cart[0]) / 2.0,
            (node_i_cart[1] + node_j_cart[1]) / 2.0,
            (node_i_cart[2] + node_j_cart[2]) / 2.0,
        ];

        // Direction from node_i to node_j
        let dx = node_j_cart[0] - node_i_cart[0];
        let dy = node_j_cart[1] - node_i_cart[1];
        let dz = node_j_cart[2] - node_i_cart[2];
        let dist = (dx * dx + dy * dy + dz * dz).sqrt();

        if dist < 1e-12 {
            continue;
        }

        let dir = [dx / dist, dy / dist, dz / dist];

        // Rotate linker atoms: default linker is along x-axis,
        // rotate to align with the edge direction
        let rot = rotation_from_x_to(dir);

        for (ai, &elem) in linker_sbu.elements.iter().enumerate() {
            let p = linker_sbu.positions[ai];
            // Apply rotation then translate to midpoint
            let rotated = apply_rotation(&rot, p);
            let atom_cart = [
                mid[0] + rotated[0],
                mid[1] + rotated[1],
                mid[2] + rotated[2],
            ];
            let frac = cell.cart_to_frac(atom_cart);
            atoms.push(CrystalAtom {
                element: elem,
                frac_coords: frac,
            });
            labels.push(format!("linker_{}", ei));
        }
    }

    CrystalStructure {
        cell: cell.clone(),
        atoms,
        labels,
    }
}

/// Compute the rotation matrix that maps [1,0,0] to the target direction.
fn rotation_from_x_to(target: [f64; 3]) -> [[f64; 3]; 3] {
    let x = [1.0, 0.0, 0.0];
    let dot = x[0] * target[0] + x[1] * target[1] + x[2] * target[2];

    // If nearly parallel
    if dot > 1.0 - 1e-12 {
        return [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    }
    // If nearly anti-parallel, rotate 180° around z
    if dot < -1.0 + 1e-12 {
        return [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0]];
    }

    // Rodrigues' rotation formula
    let cross = [
        x[1] * target[2] - x[2] * target[1],
        x[2] * target[0] - x[0] * target[2],
        x[0] * target[1] - x[1] * target[0],
    ];
    let s = (cross[0].powi(2) + cross[1].powi(2) + cross[2].powi(2)).sqrt();
    let c = dot;

    // Skew-symmetric cross-product matrix K
    // K = [  0   -v3   v2 ]
    //     [  v3   0   -v1 ]
    //     [ -v2   v1   0  ]
    let v = cross;
    let k = [[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]];

    // K²
    let k2 = mat_mul_3x3(k, k);

    // R = I + K + K² * (1 - c) / s²
    let factor = (1.0 - c) / (s * s);
    [
        [
            1.0 + k[0][0] + k2[0][0] * factor,
            k[0][1] + k2[0][1] * factor,
            k[0][2] + k2[0][2] * factor,
        ],
        [
            k[1][0] + k2[1][0] * factor,
            1.0 + k[1][1] + k2[1][1] * factor,
            k[1][2] + k2[1][2] * factor,
        ],
        [
            k[2][0] + k2[2][0] * factor,
            k[2][1] + k2[2][1] * factor,
            1.0 + k[2][2] + k2[2][2] * factor,
        ],
    ]
}

fn mat_mul_3x3(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    r
}

fn apply_rotation(rot: &[[f64; 3]; 3], p: [f64; 3]) -> [f64; 3] {
    [
        rot[0][0] * p[0] + rot[0][1] * p[1] + rot[0][2] * p[2],
        rot[1][0] * p[0] + rot[1][1] * p[1] + rot[1][2] * p[2],
        rot[2][0] * p[0] + rot[2][1] * p[1] + rot[2][2] * p[2],
    ]
}

#[cfg(test)]
mod tests {
    use super::super::sbu::{CoordinationGeometry, Sbu};
    use super::*;

    #[test]
    fn test_assemble_simple_cubic_framework() {
        let node = Sbu::metal_node(30, 0.0, CoordinationGeometry::Octahedral); // Zn at origin
        let linker = Sbu::linear_linker(&[6, 6], 1.4, "carboxylate");
        let topo = Topology::pcu();
        let cell = UnitCell::cubic(10.0);

        let structure = assemble_framework(&node, &linker, &topo, &cell);

        // 1 node with 1 atom + 3 edges with 2 atoms each = 7
        assert_eq!(structure.num_atoms(), 7);
        assert!(structure
            .atoms
            .iter()
            .all(|a| a.element == 30 || a.element == 6));
    }

    #[test]
    fn test_assemble_diamond_topology() {
        let node = Sbu::metal_node(14, 0.0, CoordinationGeometry::Tetrahedral); // Si
        let linker = Sbu::linear_linker(&[8], 1.0, "bridge"); // O bridge
        let topo = Topology::dia();
        let cell = UnitCell::cubic(5.43); // silicon lattice constant

        let structure = assemble_framework(&node, &linker, &topo, &cell);

        // 2 nodes + 4 edges = 2 × 1 + 4 × 1 = 6 atoms
        assert_eq!(structure.num_atoms(), 6);
    }

    #[test]
    fn test_supercell_atom_count() {
        let node = Sbu::metal_node(30, 0.0, CoordinationGeometry::Octahedral);
        let linker = Sbu::linear_linker(&[6, 6], 1.4, "carboxylate");
        let topo = Topology::pcu();
        let cell = UnitCell::cubic(10.0);

        let structure = assemble_framework(&node, &linker, &topo, &cell);
        let n_base = structure.num_atoms();

        let super_struct = structure.make_supercell(2, 2, 2);
        assert_eq!(super_struct.num_atoms(), n_base * 8);
    }

    #[test]
    fn test_topology_pcu() {
        let t = Topology::pcu();
        assert_eq!(t.nodes.len(), 1);
        assert_eq!(t.edges.len(), 3);
        assert_eq!(t.name, "pcu");
    }

    #[test]
    fn test_topology_dia() {
        let t = Topology::dia();
        assert_eq!(t.nodes.len(), 2);
        assert_eq!(t.edges.len(), 4);
    }

    #[test]
    fn test_rotation_identity() {
        let rot = rotation_from_x_to([1.0, 0.0, 0.0]);
        let p = [1.0, 2.0, 3.0];
        let rp = apply_rotation(&rot, p);
        for i in 0..3 {
            assert!((rp[i] - p[i]).abs() < 1e-10);
        }
    }

    #[test]
    fn test_rotation_to_y() {
        let rot = rotation_from_x_to([0.0, 1.0, 0.0]);
        let p = [1.0, 0.0, 0.0];
        let rp = apply_rotation(&rot, p);
        assert!((rp[0]).abs() < 1e-10, "x should be ~0, got {:.6}", rp[0]);
        assert!(
            (rp[1] - 1.0).abs() < 1e-10,
            "y should be ~1, got {:.6}",
            rp[1]
        );
        assert!((rp[2]).abs() < 1e-10, "z should be ~0, got {:.6}", rp[2]);
    }

    #[test]
    fn test_crystal_cartesian_coords() {
        let cell = UnitCell::cubic(10.0);
        let structure = CrystalStructure {
            cell,
            atoms: vec![
                CrystalAtom {
                    element: 6,
                    frac_coords: [0.5, 0.0, 0.0],
                },
                CrystalAtom {
                    element: 8,
                    frac_coords: [0.0, 0.5, 0.0],
                },
            ],
            labels: vec!["a".into(), "b".into()],
        };

        let coords = structure.cartesian_coords();
        assert!((coords[0][0] - 5.0).abs() < 1e-10);
        assert!((coords[1][1] - 5.0).abs() < 1e-10);
    }

    #[test]
    fn test_topology_bcu() {
        let t = Topology::bcu();
        assert_eq!(t.nodes.len(), 2);
        // 8 edges -> 8-connected (RCSR bcu; fixed in F67, was 4).
        assert_eq!(t.edges.len(), 8);
        assert_eq!(t.name, "bcu");
    }

    #[test]
    fn test_topology_fcu() {
        let t = Topology::fcu();
        assert_eq!(t.nodes.len(), 4);
        // 24 edges -> uniform 12-connectivity (RCSR fcu; fixed in F67).
        assert_eq!(t.edges.len(), 24);
        assert_eq!(t.name, "fcu");
    }

    #[test]
    fn test_topology_nbo() {
        let t = Topology::nbo();
        assert_eq!(t.nodes.len(), 2);
        assert_eq!(t.edges.len(), 4);
        assert_eq!(t.name, "nbo");
    }

    #[test]
    fn test_topology_pts() {
        let t = Topology::pts();
        assert_eq!(t.nodes.len(), 2);
        assert_eq!(t.edges.len(), 4);
        assert_eq!(t.name, "pts");
    }

    #[test]
    fn test_topology_kgm() {
        let t = Topology::kgm();
        assert_eq!(t.nodes.len(), 3);
        assert_eq!(t.edges.len(), 6);
        assert_eq!(t.name, "kgm");
    }

    #[test]
    fn test_topology_from_name() {
        assert!(Topology::from_name("pcu").is_ok());
        assert!(Topology::from_name("dia").is_ok());
        assert!(Topology::from_name("fcu").is_ok());
        assert!(Topology::from_name("bcu").is_ok());
        assert!(Topology::from_name("nbo").is_ok());
        assert!(Topology::from_name("pts").is_ok());
        assert!(Topology::from_name("kgm").is_ok());
        assert!(Topology::from_name("hxl").is_ok());
        assert!(Topology::from_name("pillared_sql").is_ok());
        assert!(Topology::from_name("unknown").is_err());
    }

    #[test]
    fn test_assemble_fcu_framework() {
        let node = Sbu::metal_node(40, 0.0, CoordinationGeometry::Octahedral); // Zr
        let linker = Sbu::linear_linker(&[6, 6], 1.4, "bdc");
        let topo = Topology::fcu();
        let cell = UnitCell::cubic(20.0);

        let structure = assemble_framework(&node, &linker, &topo, &cell);
        // 4 nodes × 1 atom + 24 edges × 2 atoms = 52
        assert_eq!(structure.num_atoms(), 52);
    }

    #[test]
    fn test_assemble_bcu_framework() {
        let node = Sbu::metal_node(40, 0.0, CoordinationGeometry::Octahedral);
        let linker = Sbu::linear_linker(&[6], 1.0, "bridge");
        let topo = Topology::bcu();
        let cell = UnitCell::cubic(15.0);

        let structure = assemble_framework(&node, &linker, &topo, &cell);
        // 2 nodes × 1 atom + 8 edges × 1 atom = 10
        assert_eq!(structure.num_atoms(), 10);
    }

    #[test]
    fn test_topology_from_name_rcsr_nets() {
        for name in ["acs", "afw", "sod", "xah", "tfy"] {
            let topo = Topology::from_name(name).expect("RCSR net should be known");
            assert_eq!(topo.name, name);
            assert!(!topo.nodes.is_empty(), "{name}: nodes");
            assert!(!topo.edges.is_empty(), "{name}: edges");
            assert_eq!(
                topo.edge_types.len(),
                topo.edges.len(),
                "{name}: one edge type per edge"
            );
        }

        let xah = Topology::from_name("xah").unwrap();
        assert_eq!(xah.nodes.len(), 4);
        assert_eq!(xah.edges.len(), 9);
        assert!(xah.edge_types.contains(&0));
        assert!(xah.edge_types.contains(&1));
    }

    #[test]
    fn test_assemble_with_linkers_uses_edge_types() {
        let node = Sbu::metal_node(30, 0.0, CoordinationGeometry::Octahedral);
        // Type 0 edges get carbon linkers, type 1 edges get nitrogen linkers.
        let short = Sbu::linear_linker(&[6], 1.0, "short");
        let long = Sbu::linear_linker(&[7], 1.0, "long");
        let topo = Topology::from_name("xah").unwrap();
        let cell = UnitCell::cubic(12.0);

        let n_type0 = topo.edge_types.iter().filter(|&&t| t == 0).count();
        let n_type1 = topo.edge_types.iter().filter(|&&t| t == 1).count();
        assert!(n_type0 > 0 && n_type1 > 0);

        let structure = assemble_framework_with_linkers(&node, &[short, long], &topo, &cell);

        assert_eq!(structure.num_atoms(), topo.nodes.len() + n_type0 + n_type1);
        assert_eq!(
            structure.atoms.iter().filter(|a| a.element == 6).count(),
            n_type0
        );
        assert_eq!(
            structure.atoms.iter().filter(|a| a.element == 7).count(),
            n_type1
        );
        assert_eq!(
            structure.atoms.iter().filter(|a| a.element == 30).count(),
            topo.nodes.len()
        );
    }

    #[test]
    fn test_assemble_with_linkers_degenerate_inputs() {
        let node = Sbu::metal_node(30, 0.0, CoordinationGeometry::Octahedral);
        let linker = Sbu::linear_linker(&[6], 1.0, "short");
        let mut topo = Topology {
            name: "xah-test".to_string(),
            nodes: vec![[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
            edges: vec![(0, 1, [0, 0, 0])],
            edge_types: vec![0],
        };
        let cell = UnitCell::cubic(12.0);

        // No linkers: only node atoms are placed.
        let structure = assemble_framework_with_linkers(&node, &[], &topo, &cell);
        assert_eq!(structure.num_atoms(), topo.nodes.len());

        // Invalid node indices are skipped instead of panicking.
        topo.edges.push((usize::MAX, 0, [0, 0, 0]));
        let structure = assemble_framework_with_linkers(&node, &[linker], &topo, &cell);
        assert_eq!(
            structure.num_atoms(),
            topo.nodes.len() + (topo.edges.len() - 1)
        );
    }

    #[test]
    fn test_assemble_with_linkers_checked_rejects_bad_sbu_and_cell() {
        let node = Sbu::metal_node(30, 0.0, CoordinationGeometry::Octahedral);
        let linker = Sbu::linear_linker(&[6], 1.0, "short");
        let topo = Topology::pcu();
        let cell = UnitCell::cubic(10.0);
        assert!(assemble_framework_with_linkers_checked(
            &node,
            std::slice::from_ref(&linker),
            &topo,
            &cell
        )
        .is_ok());

        let mut bad = node.clone();
        bad.positions.pop();
        let error = assemble_framework_with_linkers_checked(
            &bad,
            std::slice::from_ref(&linker),
            &topo,
            &cell,
        )
        .unwrap_err();
        assert!(error.contains("elements"), "{error}");

        let mut bad_position = node.clone();
        bad_position.positions[0][0] = f64::NAN;
        let error = assemble_framework_with_linkers_checked(
            &bad_position,
            std::slice::from_ref(&linker),
            &topo,
            &cell,
        )
        .unwrap_err();
        assert!(error.contains("non-finite"), "{error}");

        let singular = UnitCell::new([[0.0; 3]; 3]);
        let error = assemble_framework_with_linkers_checked(&node, &[linker], &topo, &singular)
            .unwrap_err();
        assert!(error.contains("singular"), "{error}");
    }
}
