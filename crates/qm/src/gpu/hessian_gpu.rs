//! Batched numerical Hessian computation helpers.
//!
//! The numerical Hessian requires 6N single-point energy or gradient
//! evaluations (forward and backward displacement for each Cartesian DOF),
//! or 4-corner double displacements for full off-diagonal energy Hessians.
//! These evaluations are independent and map well to parallel execution.
//!
//! Currently this module provides CPU (parallel via `rayon` or sequential)
//! displacement generation, evaluation, and Hessian assembly helpers; no
//! WGSL/`wgpu` compute kernel is implemented here yet.

/// Minimum atoms to justify GPU dispatch for Hessian.
#[allow(dead_code)]
const GPU_HESSIAN_THRESHOLD: usize = 5;

/// Generate all displaced geometries for numerical Hessian.
///
/// For each of 3N Cartesian degrees of freedom, generates +h and −h displacements.
/// Returns (displaced_coords, n_displacements) where displaced_coords is
/// flat: [geom_+0, geom_-0, geom_+1, geom_-1, ...], each geometry is 3N floats.
pub fn generate_hessian_displacements(
    positions: &[[f64; 3]],
    step_size: f64,
) -> (Vec<Vec<[f64; 3]>>, usize) {
    let n_atoms = positions.len();
    let n_dof = 3 * n_atoms;
    let mut displaced = Vec::with_capacity(2 * n_dof);

    for dof in 0..n_dof {
        let atom = dof / 3;
        let coord = dof % 3;

        // +h displacement
        let mut plus = positions.to_vec();
        plus[atom][coord] += step_size;
        displaced.push(plus);

        // -h displacement
        let mut minus = positions.to_vec();
        minus[atom][coord] -= step_size;
        displaced.push(minus);
    }

    (displaced, 2 * n_dof)
}

/// Assemble the diagonal-only Hessian matrix from 1D displaced energies.
///
/// `energies`: `[E(+0), E(-0), E(+1), E(-1), ...]` — pairs for each DOF.
/// `e_ref`: energy at the reference (undisplaced) geometry.
/// `step_size`: displacement step.
///
/// Diagonal elements use `H_{ii} = [E(+i) − 2E₀ + E(−i)] / h²`.
/// Off-diagonal elements cannot be determined from 1D displacements alone and
/// are left as `0.0`; use [`assemble_hessian_from_gradients`] or
/// [`compute_hessian_from_energies`] for full Hessians.
pub fn assemble_hessian_from_energies(
    energies: &[f64],
    e_ref: f64,
    step_size: f64,
) -> Vec<Vec<f64>> {
    let n_dof = energies.len() / 2;
    let h2 = step_size * step_size;
    let mut hessian = vec![vec![0.0; n_dof]; n_dof];

    // Diagonal elements: H_{ii} = (E(+i) - 2*E0 + E(-i)) / h^2
    for i in 0..n_dof {
        let e_plus = energies[2 * i];
        let e_minus = energies[2 * i + 1];
        hessian[i][i] = (e_plus - 2.0 * e_ref + e_minus) / h2;
    }

    hessian
}

/// Assemble a full symmetric Hessian matrix from central-difference gradients.
///
/// `gradients`: slice of length `2 * n_dof` ordered `[g(+0), g(-0), g(+1), g(-1), ...]`,
/// where each gradient vector has length `n_dof`.
/// `step_size`: displacement step `h`.
///
/// Computes `raw[i][j] = (g_j(+i) - g_j(-i)) / (2h)` and symmetrizes
/// `H[i][j] = H[j][i] = 0.5 * (raw[i][j] + raw[j][i])`.
pub fn assemble_hessian_from_gradients(gradients: &[Vec<f64>], step_size: f64) -> Vec<Vec<f64>> {
    let n_dof = gradients.len() / 2;
    let two_h = 2.0 * step_size;
    let mut hessian = vec![vec![0.0; n_dof]; n_dof];

    for i in 0..n_dof {
        let g_plus = &gradients[2 * i];
        let g_minus = &gradients[2 * i + 1];
        for j in 0..n_dof {
            hessian[i][j] = (g_plus[j] - g_minus[j]) / two_h;
        }
    }

    for i in 0..n_dof {
        for j in (i + 1)..n_dof {
            let avg = 0.5 * (hessian[i][j] + hessian[j][i]);
            hessian[i][j] = avg;
            hessian[j][i] = avg;
        }
    }

    hessian
}

/// Compute the full Hessian matrix from energies using 4-corner central differences.
///
/// Diagonal elements use `H_{ii} = [E(+i) - 2 E_0 + E(-i)] / h^2`.
/// Off-diagonal elements (`i < j`) use true 4-corner central differences:
/// `H_{ij} = [E(+i,+j) - E(+i,-j) - E(-i,+j) + E(-i,-j)] / (4 h^2)`.
pub fn compute_hessian_from_energies<F>(
    positions: &[[f64; 3]],
    step_size: f64,
    energy_fn: F,
) -> Vec<Vec<f64>>
where
    F: Fn(&[[f64; 3]]) -> f64,
{
    let n_dof = 3 * positions.len();
    let h2 = step_size * step_size;
    let four_h2 = 4.0 * h2;
    let e_ref = energy_fn(positions);
    let mut hessian = vec![vec![0.0; n_dof]; n_dof];
    let mut geom = positions.to_vec();

    for i in 0..n_dof {
        let ai = i / 3;
        let ci = i % 3;
        let orig_i = geom[ai][ci];

        geom[ai][ci] = orig_i + step_size;
        let e_plus = energy_fn(&geom);

        geom[ai][ci] = orig_i - step_size;
        let e_minus = energy_fn(&geom);

        geom[ai][ci] = orig_i;
        hessian[i][i] = (e_plus - 2.0 * e_ref + e_minus) / h2;
    }

    for i in 0..n_dof {
        let ai = i / 3;
        let ci = i % 3;
        let orig_i = geom[ai][ci];

        for j in (i + 1)..n_dof {
            let aj = j / 3;
            let cj = j % 3;
            let orig_j = geom[aj][cj];

            geom[ai][ci] = orig_i + step_size;
            geom[aj][cj] = orig_j + step_size;
            let e_pp = energy_fn(&geom);

            geom[aj][cj] = orig_j - step_size;
            let e_pm = energy_fn(&geom);

            geom[ai][ci] = orig_i - step_size;
            let e_mm = energy_fn(&geom);

            geom[aj][cj] = orig_j + step_size;
            let e_mp = energy_fn(&geom);

            geom[ai][ci] = orig_i;
            geom[aj][cj] = orig_j;

            let h_ij = (e_pp - e_pm - e_mp + e_mm) / four_h2;
            hessian[i][j] = h_ij;
            hessian[j][i] = h_ij;
        }
    }

    hessian
}

/// Batch-evaluate energies for displaced geometries using parallel CPU.
///
/// `energy_fn`: closure that computes energy for a given geometry.
/// `displacements`: list of displaced geometries.
#[cfg(feature = "parallel")]
pub fn evaluate_displacements_parallel<F>(displacements: &[Vec<[f64; 3]>], energy_fn: F) -> Vec<f64>
where
    F: Fn(&[[f64; 3]]) -> f64 + Sync,
{
    use rayon::prelude::*;
    displacements
        .par_iter()
        .map(|geom| energy_fn(geom))
        .collect()
}

/// Sequential displacement evaluation fallback.
pub fn evaluate_displacements_sequential<F>(
    displacements: &[Vec<[f64; 3]>],
    energy_fn: F,
) -> Vec<f64>
where
    F: Fn(&[[f64; 3]]) -> f64,
{
    displacements.iter().map(|geom| energy_fn(geom)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_displacement_count() {
        let positions = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        let (disps, n) = generate_hessian_displacements(&positions, 0.005);
        assert_eq!(n, 12); // 2 atoms × 3 coords × 2 directions
        assert_eq!(disps.len(), 12);
    }

    #[test]
    fn test_hessian_harmonic() {
        // 1D harmonic: E = 0.5 * k * x^2, k = 1.0
        // H = k = 1.0
        let h = 0.001;
        let energies = vec![
            0.5 * (h * h), // E(+x)
            0.5 * (h * h), // E(-x)
            0.5 * (h * h), // E(+y)
            0.5 * (h * h), // E(-y)
            0.5 * (h * h), // E(+z)
            0.5 * (h * h), // E(-z)
        ];
        let hessian = assemble_hessian_from_energies(&energies, 0.0, h);
        assert!((hessian[0][0] - 1.0).abs() < 0.01);
    }

    #[test]
    fn test_hessian_diagonal_ignores_energy_offset() {
        let h = 0.005;
        let e_ref = 123.45;
        let k = [2.0, 5.0, 9.0];
        let mut energies = Vec::new();
        for &ki in &k {
            let e = e_ref + 0.5 * ki * h * h;
            energies.push(e);
            energies.push(e);
        }
        let hessian = assemble_hessian_from_energies(&energies, e_ref, h);
        for i in 0..3 {
            assert!((hessian[i][i] - k[i]).abs() < 1e-8);
            for j in 0..3 {
                if i != j {
                    assert_eq!(hessian[i][j], 0.0);
                }
            }
        }
    }

    fn coupled_quadratic_matrix() -> [[f64; 6]; 6] {
        [
            [4.0, -1.2, 0.5, -0.8, 0.3, 0.1],
            [-1.2, 5.5, -0.4, 0.2, -1.1, 0.6],
            [0.5, -0.4, 3.2, 0.7, -0.2, -0.9],
            [-0.8, 0.2, 0.7, 6.0, 0.4, -0.5],
            [0.3, -1.1, -0.2, 0.4, 4.8, 1.3],
            [0.1, 0.6, -0.9, -0.5, 1.3, 7.1],
        ]
    }

    fn coupled_quadratic_energy(k: &[[f64; 6]; 6], pos: &[[f64; 3]]) -> f64 {
        let x = [
            pos[0][0], pos[0][1], pos[0][2], pos[1][0], pos[1][1], pos[1][2],
        ];
        let mut e = 42.0;
        for i in 0..6 {
            for j in 0..6 {
                e += 0.5 * x[i] * k[i][j] * x[j];
            }
        }
        e
    }

    fn coupled_quadratic_grad(k: &[[f64; 6]; 6], pos: &[[f64; 3]]) -> Vec<f64> {
        let x = [
            pos[0][0], pos[0][1], pos[0][2], pos[1][0], pos[1][1], pos[1][2],
        ];
        (0..6)
            .map(|i| (0..6).map(|j| k[i][j] * x[j]).sum())
            .collect()
    }

    #[test]
    fn test_hessian_from_gradients_coupled_quadratic() {
        let k = coupled_quadratic_matrix();
        let positions = vec![[0.2, -0.4, 0.1], [1.1, 0.3, -0.5]];
        let h = 0.005;
        let (disps, _) = generate_hessian_displacements(&positions, h);
        let grads: Vec<Vec<f64>> = disps
            .iter()
            .map(|geom| coupled_quadratic_grad(&k, geom))
            .collect();
        let hessian = assemble_hessian_from_gradients(&grads, h);
        for i in 0..6 {
            for j in 0..6 {
                assert!(
                    (hessian[i][j] - k[i][j]).abs() < 1e-10,
                    "H[{i}][{j}] = {}, expected {}",
                    hessian[i][j],
                    k[i][j]
                );
            }
        }
    }

    #[test]
    fn test_hessian_from_energies_coupled_quadratic() {
        let k = coupled_quadratic_matrix();
        let positions = vec![[0.2, -0.4, 0.1], [1.1, 0.3, -0.5]];
        let h = 0.005;
        let hessian =
            compute_hessian_from_energies(&positions, h, |geom| coupled_quadratic_energy(&k, geom));
        for i in 0..6 {
            for j in 0..6 {
                assert!(
                    (hessian[i][j] - k[i][j]).abs() < 1e-7,
                    "H[{i}][{j}] = {}, expected {}",
                    hessian[i][j],
                    k[i][j]
                );
            }
        }
    }
}
