//! MBH Rigid block detection — E9.1
//!
//! Identifies rigid groups in a molecule and decomposes it into
//! rigid blocks (6 DOF) and flexible atoms (3 DOF).
//!
//! # Stability tier
//!
//! **Beta** — gated behind the `beta-mbh` feature flag; the validation gate
//! is `tests/beta_mbh_validation.rs` (F92).
//!
//! # Units
//!
//! Coordinates and block centres of mass in **Å**.

/// A rigid block (group of atoms treated as a rigid body).
#[derive(Debug, Clone)]
pub struct RigidBlock {
    /// Atom indices belonging to this block.
    pub atom_indices: Vec<usize>,
    /// Center of mass of the block, in **Å**.
    pub center_of_mass: [f64; 3],
    /// Whether the block is aromatic.
    pub is_aromatic: bool,
    /// Ring size (if from a ring).
    pub ring_size: usize,
}

/// Decomposition of a molecule into rigid blocks and flexible atoms.
#[derive(Debug, Clone)]
pub struct BlockDecomposition {
    /// Rigid blocks.
    pub blocks: Vec<RigidBlock>,
    /// Indices of flexible atoms (not in any rigid block).
    pub flexible_atoms: Vec<usize>,
    /// Total atoms in the molecule.
    pub n_atoms: usize,
    /// Total reduced DOF: 6 * n_blocks + 3 * n_flexible.
    pub n_dof_reduced: usize,
    /// Full Cartesian DOF: 3 * n_atoms.
    pub n_dof_full: usize,
}

/// Atomic masses for vibrational analysis.
///
/// Returns `None` for elements without an MBH mass parameter so the checked
/// frequency entry point can reject them instead of silently using carbon.
pub(crate) fn atomic_mass(z: u8) -> Option<f64> {
    Some(match z {
        1 => 1.008,
        5 => 10.81,
        6 => 12.011,
        7 => 14.007,
        8 => 15.999,
        9 => 18.998,
        14 => 28.086,
        15 => 30.974,
        16 => 32.065,
        17 => 35.453,
        35 => 79.904,
        53 => 126.904,
        _ => return None,
    })
}

/// Mass for the unchecked projection helpers.
///
/// The checked frequency path validates every element before reaching here;
/// the fallback only keeps the legacy public helpers total for unsupported
/// input.
fn atomic_mass_or_default(z: u8) -> f64 {
    atomic_mass(z).unwrap_or(12.011)
}

/// Detect rigid blocks from ring information.
///
/// Uses ring data (atom indices, aromaticity) to identify rigid groups.
/// Rings up to 8 atoms are considered rigid; overlapping rings (fused
/// systems) are merged into one block. Atoms not in any retained ring are
/// classified as flexible.
pub fn detect_rigid_blocks(
    n_atoms: usize,
    elements: &[u8],
    positions: &[[f64; 3]],
    rings: &[(Vec<usize>, bool)], // (atom_indices, is_aromatic)
) -> BlockDecomposition {
    // Union-find over rings so that fused/overlapping ring sets become a
    // single rigid block instead of silently dropping the later ring.
    fn find(parent: &mut [usize], mut index: usize) -> usize {
        while parent[index] != index {
            parent[index] = parent[parent[index]];
            index = parent[index];
        }
        index
    }
    fn union(parent: &mut [usize], left: usize, right: usize) {
        let left_root = find(parent, left);
        let right_root = find(parent, right);
        if left_root != right_root {
            parent[right_root] = left_root;
        }
    }

    let mut parent: Vec<usize> = (0..rings.len()).collect();
    let mut atom_to_ring: Vec<Option<usize>> = vec![None; n_atoms];
    let mut retained = vec![false; rings.len()];

    for (ring_index, (ring_atoms, _)) in rings.iter().enumerate() {
        if ring_atoms.is_empty() || ring_atoms.len() > 8 {
            continue;
        }
        if ring_atoms.iter().any(|&atom| atom >= n_atoms) {
            // The checked frequency entry point rejects this before we get
            // here; keep the public helper panic-free for direct callers.
            continue;
        }
        retained[ring_index] = true;
        for &atom in ring_atoms {
            if let Some(other) = atom_to_ring[atom] {
                union(&mut parent, ring_index, other);
            } else {
                atom_to_ring[atom] = Some(ring_index);
            }
        }
    }

    // Group connected rings and merge their atom sets.
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    for ring_index in 0..rings.len() {
        if !retained[ring_index] {
            continue;
        }
        let root = find(&mut parent, ring_index);
        if let Some((_, members)) = groups
            .iter_mut()
            .find(|(group_root, _)| *group_root == root)
        {
            members.push(ring_index);
        } else {
            groups.push((root, vec![ring_index]));
        }
    }

    let mut blocks = Vec::new();
    for (_, members) in groups {
        let mut atom_indices: Vec<usize> = members
            .iter()
            .flat_map(|&ring_index| rings[ring_index].0.iter().copied())
            .collect();
        atom_indices.sort_unstable();
        atom_indices.dedup();

        let mut com = [0.0; 3];
        let mut total_mass = 0.0;
        for &atom in &atom_indices {
            let mass = atomic_mass_or_default(elements.get(atom).copied().unwrap_or(6));
            let position = positions.get(atom).copied().unwrap_or([0.0; 3]);
            for d in 0..3 {
                com[d] += mass * position[d];
            }
            total_mass += mass;
        }
        if total_mass > 0.0 {
            for d in 0..3 {
                com[d] /= total_mass;
            }
        }

        blocks.push(RigidBlock {
            atom_indices,
            center_of_mass: com,
            is_aromatic: members.iter().any(|&ring_index| rings[ring_index].1),
            ring_size: members
                .iter()
                .map(|&ring_index| rings[ring_index].0.len())
                .max()
                .unwrap_or(0),
        });
    }

    let mut atom_in_block = vec![false; n_atoms];
    for block in &blocks {
        for &atom in &block.atom_indices {
            atom_in_block[atom] = true;
        }
    }
    let flexible_atoms: Vec<usize> = (0..n_atoms).filter(|&i| !atom_in_block[i]).collect();
    let n_dof_reduced = 6 * blocks.len() + 3 * flexible_atoms.len();
    let n_dof_full = 3 * n_atoms;

    BlockDecomposition {
        blocks,
        flexible_atoms,
        n_atoms,
        n_dof_reduced,
        n_dof_full,
    }
}

/// Build projection matrix L that maps reduced DOF → Cartesian DOF.
///
/// L has shape (3*n_atoms, n_dof_reduced).
/// Columns correspond to:
///   - For each rigid block: 3 translation + 3 rotation vectors
///   - For each flexible atom: 3 Cartesian displacement vectors
pub fn build_projection_matrix(
    decomposition: &BlockDecomposition,
    positions: &[[f64; 3]],
    _elements: &[u8],
) -> Vec<Vec<f64>> {
    let n_full = decomposition.n_dof_full;
    let n_reduced = decomposition.n_dof_reduced;
    let mut l_cols: Vec<Vec<f64>> = Vec::with_capacity(n_reduced);

    // For each rigid block: 6 columns (3 translations + 3 rotations)
    for block in &decomposition.blocks {
        let com = block.center_of_mass;

        // 3 translation vectors. These are geometric displacements; the
        // atomic masses enter through M_red = L^T M L, not here.
        for d in 0..3 {
            let mut col = vec![0.0; n_full];
            let mut norm_sq = 0.0f64;
            for &a in &block.atom_indices {
                col[a * 3 + d] = 1.0;
                norm_sq += 1.0;
            }
            // Normalize
            let norm = norm_sq.sqrt();
            if norm > 1e-15 {
                for v in col.iter_mut() {
                    *v /= norm;
                }
            }
            l_cols.push(col);
        }

        // 3 rotation vectors (around COM)
        // Rx: rotation around x-axis → displacement in y,z
        for rot_axis in 0..3 {
            let mut col = vec![0.0; n_full];
            let mut norm_sq = 0.0f64;

            for &a in &block.atom_indices {
                let r = [
                    positions[a][0] - com[0],
                    positions[a][1] - com[1],
                    positions[a][2] - com[2],
                ];

                // Cross product of the rotation axis unit vector with r:
                // e_x × r = (0, -rz, ry), e_y × r = (rz, 0, -rx),
                // e_z × r = (-ry, rx, 0).
                let disp = match rot_axis {
                    0 => [0.0, -r[2], r[1]],
                    1 => [r[2], 0.0, -r[0]],
                    2 => [-r[1], r[0], 0.0],
                    _ => unreachable!(),
                };

                for d in 0..3 {
                    col[a * 3 + d] = disp[d];
                    norm_sq += disp[d] * disp[d];
                }
            }

            let norm = norm_sq.sqrt();
            if norm > 1e-15 {
                for v in col.iter_mut() {
                    *v /= norm;
                }
            }
            l_cols.push(col);
        }
    }

    // For each flexible atom: 3 Cartesian displacement vectors
    for &a in &decomposition.flexible_atoms {
        for d in 0..3 {
            let mut col = vec![0.0; n_full];
            col[a * 3 + d] = 1.0;
            l_cols.push(col);
        }
    }

    l_cols
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_detect_blocks_benzene() {
        // 6 ring carbons + 6 hydrogens
        let n = 12;
        let elements: Vec<u8> = vec![6; 6].into_iter().chain(vec![1; 6]).collect();
        let positions: Vec<[f64; 3]> = (0..12)
            .map(|i| {
                if i < 6 {
                    let angle = i as f64 * std::f64::consts::PI / 3.0;
                    [1.4 * angle.cos(), 1.4 * angle.sin(), 0.0]
                } else {
                    let angle = (i - 6) as f64 * std::f64::consts::PI / 3.0;
                    [2.5 * angle.cos(), 2.5 * angle.sin(), 0.0]
                }
            })
            .collect();

        let rings = vec![(vec![0, 1, 2, 3, 4, 5], true)]; // benzene ring
        let decomp = detect_rigid_blocks(n, &elements, &positions, &rings);

        assert_eq!(decomp.blocks.len(), 1);
        assert_eq!(decomp.blocks[0].atom_indices.len(), 6);
        assert!(decomp.blocks[0].is_aromatic);
        assert_eq!(decomp.flexible_atoms.len(), 6); // 6 hydrogens
        assert_eq!(decomp.n_dof_reduced, 24); // 6 + 18 = 24
        assert_eq!(decomp.n_dof_full, 36);
    }

    #[test]
    fn test_detect_blocks_no_rings() {
        let n = 3;
        let elements = vec![6, 1, 1];
        let positions = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]];
        let rings: Vec<(Vec<usize>, bool)> = vec![];
        let decomp = detect_rigid_blocks(n, &elements, &positions, &rings);

        assert_eq!(decomp.blocks.len(), 0);
        assert_eq!(decomp.flexible_atoms.len(), 3);
        assert_eq!(decomp.n_dof_reduced, 9);
    }

    #[test]
    fn test_projection_matrix_dimensions() {
        let n = 9; // 6 ring + 3 flexible
        let elements = vec![6; 9];
        let positions: Vec<[f64; 3]> = (0..9)
            .map(|i| {
                if i < 6 {
                    let a = i as f64 * std::f64::consts::PI / 3.0;
                    [1.4 * a.cos(), 1.4 * a.sin(), 0.0]
                } else {
                    [(i as f64) * 2.0, 0.0, 0.0]
                }
            })
            .collect();

        let rings = vec![(vec![0, 1, 2, 3, 4, 5], true)];
        let decomp = detect_rigid_blocks(n, &elements, &positions, &rings);

        let l = build_projection_matrix(&decomp, &positions, &elements);
        assert_eq!(l.len(), decomp.n_dof_reduced); // number of columns
        for col in &l {
            assert_eq!(col.len(), decomp.n_dof_full); // each column has 3*n_atoms entries
        }
    }

    #[test]
    fn test_projection_translation_is_not_mass_weighted() {
        // Mass weighting belongs to M_red = L^T M L. If L also carried
        // sqrt(m), block modes would be weighted twice.
        let decomp = BlockDecomposition {
            blocks: vec![RigidBlock {
                atom_indices: vec![0, 1],
                center_of_mass: [0.5, 0.0, 0.0],
                is_aromatic: false,
                ring_size: 2,
            }],
            flexible_atoms: vec![],
            n_atoms: 2,
            n_dof_reduced: 6,
            n_dof_full: 6,
        };
        let positions = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let l = build_projection_matrix(&decomp, &positions, &[6, 1]);
        let x_translation = &l[0];
        assert!((x_translation[0] - x_translation[3]).abs() < 1e-12);
        assert!((x_translation[1]).abs() < 1e-12);
        assert!((x_translation[2]).abs() < 1e-12);
    }

    #[test]
    fn test_projection_columns_normalized() {
        let n = 6;
        let elements = vec![6; 6];
        let positions: Vec<[f64; 3]> = (0..6)
            .map(|i| {
                let a = i as f64 * std::f64::consts::PI / 3.0;
                [1.4 * a.cos(), 1.4 * a.sin(), 0.0]
            })
            .collect();

        let rings = vec![(vec![0, 1, 2, 3, 4, 5], true)];
        let decomp = detect_rigid_blocks(n, &elements, &positions, &rings);
        let l = build_projection_matrix(&decomp, &positions, &elements);

        for (i, col) in l.iter().enumerate() {
            let norm: f64 = col.iter().map(|v| v * v).sum::<f64>().sqrt();
            assert!(
                (norm - 1.0).abs() < 0.1 || norm < 1e-10,
                "Column {} norm should be ~1.0 or 0: {}",
                i,
                norm
            );
        }
    }
}
