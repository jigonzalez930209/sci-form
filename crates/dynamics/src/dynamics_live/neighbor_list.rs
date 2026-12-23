//! Verlet neighbor list for O(N) non-bonded force evaluation with PBC.

use super::pbc::SimulationBox;

/// Verlet neighbor list entry: pairs of atom indices within cutoff + skin.
#[derive(Debug, Clone)]
pub struct NeighborList {
    /// Neighbor pairs (i, j) with i < j.
    pub pairs: Vec<(usize, usize)>,
    /// Cutoff distance used (Å).
    pub cutoff: f64,
    /// Skin distance (Å).
    pub skin: f64,
    /// Positions when list was last built (flat).
    positions_at_build: Vec<f64>,
    /// Maximum displacement since last build.
    max_displacement: f64,
}

impl NeighborList {
    /// Build a neighbor list for all pairs within cutoff + skin.
    ///
    /// The box is divided along its lattice vectors into cells whose
    /// perpendicular thickness is at least `cutoff + skin`, and the 27 cells
    /// around each atom are scanned with periodic wrap-around, so the search is
    /// O(N) for a homogeneous system. The minimum-image distance decides the
    /// membership of a pair.
    ///
    /// The shortcut needs at least three cells along every axis (otherwise the
    /// same cell would be visited twice); smaller boxes and isolated systems
    /// use the exact O(N²) scan.
    pub fn build(positions_flat: &[f64], sim_box: &SimulationBox, cutoff: f64, skin: f64) -> Self {
        let n = positions_flat.len() / 3;
        let r_list = cutoff + skin;
        let r_list_sq = r_list * r_list;
        let mut pairs = Vec::new();

        // More cells than atoms per axis buys nothing and could exhaust memory
        // for a huge box with a tiny cutoff.
        let max_cells = (n as f64).cbrt().ceil().max(3.0);
        let n_cells = sim_box
            .perpendicular_heights()
            .map(|height| (height / r_list).floor().min(max_cells) as usize);

        if sim_box.periodic && n_cells.iter().all(|&count| count >= 3) {
            let position = |i: usize| {
                [
                    positions_flat[3 * i],
                    positions_flat[3 * i + 1],
                    positions_flat[3 * i + 2],
                ]
            };
            let flat_index =
                |cell: [usize; 3]| (cell[0] * n_cells[1] + cell[1]) * n_cells[2] + cell[2];

            let mut bins: Vec<Vec<usize>> = vec![Vec::new(); n_cells.iter().product()];
            let mut atom_cell = Vec::with_capacity(n);
            for i in 0..n {
                let frac = sim_box.to_fractional(&position(i));
                let cell: [usize; 3] = std::array::from_fn(|d| {
                    let wrapped = frac[d] - frac[d].floor();
                    ((wrapped * n_cells[d] as f64) as usize).min(n_cells[d] - 1)
                });
                bins[flat_index(cell)].push(i);
                atom_cell.push(cell);
            }

            for (i, cell) in atom_cell.iter().enumerate() {
                let ri = position(i);
                for offset in 0..27usize {
                    let step = [offset / 9, (offset / 3) % 3, offset % 3];
                    // `+ n - 1 + step` is the offset -1, 0 or +1 modulo n.
                    let neighbour: [usize; 3] =
                        std::array::from_fn(|d| (cell[d] + n_cells[d] - 1 + step[d]) % n_cells[d]);
                    for &j in &bins[flat_index(neighbour)] {
                        if j > i && sim_box.distance_sq(&ri, &position(j)) < r_list_sq {
                            pairs.push((i, j));
                        }
                    }
                }
            }
            pairs.sort_unstable();
        } else {
            pairs = Self::brute_force_pairs(positions_flat, sim_box, r_list_sq);
        }

        Self {
            pairs,
            cutoff,
            skin,
            positions_at_build: positions_flat.to_vec(),
            max_displacement: 0.0,
        }
    }

    /// Exact O(N^2) scan of all pairs within `r_list_sq`.
    ///
    /// This is the reference implementation the cell list is checked against.
    pub fn brute_force_pairs(
        positions_flat: &[f64],
        sim_box: &SimulationBox,
        r_list_sq: f64,
    ) -> Vec<(usize, usize)> {
        let n = positions_flat.len() / 3;
        let mut pairs = Vec::new();
        for i in 0..n {
            let ri = [
                positions_flat[3 * i],
                positions_flat[3 * i + 1],
                positions_flat[3 * i + 2],
            ];
            for j in (i + 1)..n {
                let rj = [
                    positions_flat[3 * j],
                    positions_flat[3 * j + 1],
                    positions_flat[3 * j + 2],
                ];
                let d2 = sim_box.distance_sq(&ri, &rj);
                if d2 < r_list_sq {
                    pairs.push((i, j));
                }
            }
        }
        pairs
    }

    /// Check whether the neighbor list needs rebuilding based on atomic displacements.
    ///
    /// Rebuild is needed when twice the maximum displacement exceeds the skin distance.
    pub fn needs_rebuild(&mut self, positions_flat: &[f64]) -> bool {
        let n = positions_flat.len() / 3;
        let mut max_disp_sq = 0.0f64;
        for i in 0..n {
            let dx = positions_flat[3 * i] - self.positions_at_build[3 * i];
            let dy = positions_flat[3 * i + 1] - self.positions_at_build[3 * i + 1];
            let dz = positions_flat[3 * i + 2] - self.positions_at_build[3 * i + 2];
            max_disp_sq = max_disp_sq.max(dx * dx + dy * dy + dz * dz);
        }
        self.max_displacement = max_disp_sq.sqrt();
        // Rebuild needed when any atom has moved more than skin/2
        2.0 * self.max_displacement > self.skin
    }

    /// Rebuild the list at new positions.
    pub fn rebuild(&mut self, positions_flat: &[f64], sim_box: &SimulationBox) {
        *self = Self::build(positions_flat, sim_box, self.cutoff, self.skin);
    }

    /// Number of neighbor pairs.
    pub fn len(&self) -> usize {
        self.pairs.len()
    }

    /// Whether the list is empty.
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dynamics_live::pbc::SimulationBox;

    #[test]
    fn build_includes_close_pairs() {
        // Two atoms within cutoff
        let positions = [0.0, 0.0, 0.0, 1.5, 0.0, 0.0];
        let sim_box = SimulationBox::none();
        let nl = NeighborList::build(&positions, &sim_box, 3.0, 0.5);
        assert_eq!(nl.pairs.len(), 1);
        assert_eq!(nl.pairs[0], (0, 1));
    }

    #[test]
    fn build_excludes_distant_pairs() {
        // Two atoms beyond cutoff+skin
        let positions = [0.0, 0.0, 0.0, 10.0, 0.0, 0.0];
        let sim_box = SimulationBox::none();
        let nl = NeighborList::build(&positions, &sim_box, 3.0, 0.5);
        assert!(nl.is_empty());
    }

    #[test]
    fn needs_rebuild_after_displacement() {
        let positions = [0.0, 0.0, 0.0, 1.5, 0.0, 0.0];
        let sim_box = SimulationBox::none();
        let mut nl = NeighborList::build(&positions, &sim_box, 3.0, 0.5);
        // Small displacement — no rebuild
        let pos2 = [0.1, 0.0, 0.0, 1.5, 0.0, 0.0];
        assert!(!nl.needs_rebuild(&pos2));
        // Large displacement — triggers rebuild
        let pos3 = [0.0, 0.0, 0.0, 5.0, 0.0, 0.0];
        assert!(nl.needs_rebuild(&pos3));
    }

    /// The cell-list path and the exact O(N^2) scan must produce the same
    /// pair set for the same simulation box.
    #[test]
    fn cell_list_matches_brute_force() {
        // 12 atoms on a simple cubic lattice.
        let mut positions = Vec::new();
        for i in 0..12 {
            let x = (i % 4) as f64 * 2.0;
            let y = ((i / 4) % 3) as f64 * 2.0;
            let z = (i / 12) as f64 * 2.0;
            positions.extend_from_slice(&[x, y, z]);
        }

        // A box whose shortest vector is at least 2*(cutoff+skin) long takes
        // the cell-list path.
        let sim = SimulationBox::orthorhombic(20.0, 20.0, 20.0);
        assert!(
            sim.shortest_vector() >= 2.0 * 3.5,
            "the test box must exercise the cell-list path"
        );
        let cells = NeighborList::build(&positions, &sim, 3.0, 0.5);

        // The reference is the exact scan on the very same box.
        let r_list_sq = 3.5 * 3.5;
        let brute = NeighborList::brute_force_pairs(&positions, &sim, r_list_sq);

        assert!(
            !brute.is_empty(),
            "the reference configuration should have neighbours"
        );
        assert_eq!(
            brute, cells.pairs,
            "the cell list and the exact scan must agree"
        );
    }

    /// Pairs that only touch through a box face, and skewed boxes.
    #[test]
    fn cell_list_finds_pairs_across_periodic_faces() {
        use rand::{Rng, SeedableRng};
        let mut rng = rand::rngs::StdRng::seed_from_u64(11);
        for sim_box in [
            SimulationBox::orthorhombic(20.0, 16.0, 13.0),
            SimulationBox::triclinic([18.0, 0.0, 0.0], [7.0, 17.0, 0.0], [-5.0, 4.0, 16.0]),
        ] {
            let mut positions = Vec::new();
            for _ in 0..300 {
                // Fractional range beyond [0, 1): unwrapped atoms are allowed.
                let f: [f64; 3] = std::array::from_fn(|_| rng.gen::<f64>() * 3.0 - 1.0);
                for d in 0..3 {
                    positions.push((0..3).map(|k| f[k] * sim_box.lattice[k][d]).sum::<f64>());
                }
            }
            let list = NeighborList::build(&positions, &sim_box, 3.5, 0.5);
            let brute = NeighborList::brute_force_pairs(&positions, &sim_box, 16.0);
            assert!(brute.len() > 500);
            assert_eq!(brute, list.pairs);
        }
    }

    #[test]
    fn len_and_is_empty() {
        let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 10.0, 0.0, 0.0];
        let sim_box = SimulationBox::none();
        let nl = NeighborList::build(&positions, &sim_box, 3.0, 0.5);
        assert_eq!(nl.len(), 1); // only (0,1)
        assert!(!nl.is_empty());
    }
}
