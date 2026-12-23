//! EHT band structure calculation for periodic systems.
//!
//! Computes electronic band structure along high-symmetry k-paths
//! in the Brillouin zone for crystalline materials with periodic
//! boundary conditions.

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// A k-point in reciprocal space.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KPoint {
    /// Fractional coordinates in reciprocal space.
    pub frac: [f64; 3],
    /// Label (e.g., "Γ", "X", "M", "K").
    pub label: Option<String>,
    /// Cumulative distance along the k-path in reciprocal-lattice units
    /// (dimensionless; the sum of the segment lengths in fractional
    /// reciprocal coordinates).
    ///
    /// This is the abscissa to use when plotting a band structure.
    pub path_distance: f64,
}

/// Result of a band structure calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BandStructure {
    /// k-points along the path.
    pub kpoints: Vec<KPoint>,
    /// Eigenvalues at each k-point: `bands[k_idx][band_idx]` in eV.
    pub bands: Vec<Vec<f64>>,
    /// Number of bands (= number of basis functions per cell).
    pub n_bands: usize,
    /// Number of k-points.
    pub n_kpoints: usize,
    /// Fermi energy estimate (eV).
    pub fermi_energy: f64,
    /// Direct band gap (eV), if any.
    pub direct_gap: Option<f64>,
    /// Indirect band gap (eV), if any.
    pub indirect_gap: Option<f64>,
    /// High-symmetry point labels and their k-indices.
    pub high_symmetry_points: Vec<(String, usize)>,
}

/// Configuration for band structure calculation.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(default)]
pub struct BandStructureConfig {
    /// Number of k-points between high-symmetry points.
    pub n_kpoints_per_segment: usize,
    /// High-symmetry path (pairs of labels).
    pub path: Vec<([f64; 3], String)>,
}

impl Default for BandStructureConfig {
    fn default() -> Self {
        // Default: Γ → X → M → Γ for cubic systems
        Self {
            n_kpoints_per_segment: 50,
            path: vec![
                ([0.0, 0.0, 0.0], "Γ".to_string()),
                ([0.5, 0.0, 0.0], "X".to_string()),
                ([0.5, 0.5, 0.0], "M".to_string()),
                ([0.0, 0.0, 0.0], "Γ".to_string()),
            ],
        }
    }
}

impl BandStructureConfig {
    /// Validate the k-path controls.
    pub fn validate(&self) -> Result<(), String> {
        if self.n_kpoints_per_segment == 0 {
            return Err("n_kpoints_per_segment must be >= 1".into());
        }
        if self.path.len() < 2 {
            return Err("path must contain at least two high-symmetry points".into());
        }
        for (index, (point, label)) in self.path.iter().enumerate() {
            if point.iter().any(|value| !value.is_finite()) {
                return Err(format!("k-point {index} must be finite"));
            }
            if label.trim().is_empty() {
                return Err(format!("k-point {index} must have a non-empty label"));
            }
        }
        Ok(())
    }
}

fn validate_lattice(lattice: &[[f64; 3]; 3]) -> Result<(), String> {
    if lattice
        .iter()
        .flat_map(|row| row.iter())
        .any(|value| !value.is_finite())
    {
        return Err("lattice vectors must be finite".into());
    }
    let cross = [
        lattice[1][1] * lattice[2][2] - lattice[1][2] * lattice[2][1],
        lattice[1][2] * lattice[2][0] - lattice[1][0] * lattice[2][2],
        lattice[1][0] * lattice[2][1] - lattice[1][1] * lattice[2][0],
    ];
    let volume =
        (lattice[0][0] * cross[0] + lattice[0][1] * cross[1] + lattice[0][2] * cross[2]).abs();
    if volume <= 1e-8 {
        return Err(format!(
            "lattice vectors must be non-collinear (cell volume {volume})"
        ));
    }
    Ok(())
}

/// Compute electronic band structure using EHT with Bloch's theorem.
///
/// For a periodic system, the EHT Hamiltonian at k-point **k** is:
///   H(k) = Σ_R H(R) exp(i k·R)
///   S(k) = Σ_R S(R) exp(i k·R)
///
/// where R are lattice translation vectors.
///
/// The band energies are in eV.
///
/// # Errors
///
/// Returns `Err` if the geometry is invalid, if no atoms are given, if an
/// element has no Extended Hückel parameters, or if the generalized
/// eigenproblem at some k-point cannot be solved (for example because the
/// overlap matrix is singular).
pub fn compute_band_structure(
    elements: &[u8],
    positions: &[[f64; 3]],
    lattice: &[[f64; 3]; 3],
    config: &BandStructureConfig,
    n_electrons: usize,
) -> Result<BandStructure, String> {
    crate::validation::validate_geometry(elements, positions)?;
    if elements.is_empty() {
        return Err("No atoms provided".to_string());
    }
    config.validate()?;
    validate_lattice(lattice)?;
    if n_electrons == 0 {
        return Err("n_electrons must be > 0".into());
    }

    // Generate k-point path
    let kpoints = generate_kpath(&config.path, config.n_kpoints_per_segment);
    let n_kpts = kpoints.len();

    // Build real-space EHT matrices for the unit cell and nearest neighbors
    let eht_result = crate::eht::solve_eht(elements, positions, None)?;
    let n_basis = eht_result.energies.len();
    if n_electrons > 2 * n_basis {
        return Err(format!(
            "n_electrons ({n_electrons}) exceeds the 2 × n_basis capacity ({} electrons)",
            2 * n_basis
        ));
    }

    // At each k-point, solve the generalized eigenvalue problem
    let mut bands = Vec::with_capacity(n_kpts);
    let mut high_sym = Vec::new();

    let cells = build_cell_blocks(elements, positions, lattice);
    for (k_idx, kpt) in kpoints.iter().enumerate() {
        // Build H(k) and S(k) using Bloch phase factors
        let (h_k, s_k) = build_bloch_matrices(&cells, &kpt.frac);

        // Solve generalized eigenvalue problem H(k) C = S(k) C ε
        let eigenvalues = solve_generalized_eigen(&h_k, &s_k)?;
        bands.push(eigenvalues);

        if let Some(ref label) = kpt.label {
            high_sym.push((label.clone(), k_idx));
        }
    }

    // Estimate Fermi energy
    let n_occupied = n_electrons / 2;
    let fermi_energy = estimate_fermi_energy(&bands, n_occupied);

    // Compute band gaps
    let (direct_gap, indirect_gap) = if n_electrons.is_multiple_of(2) {
        compute_band_gaps(&bands, n_occupied)
    } else {
        (None, None) // the highest occupied band is half filled: a metal
    };

    Ok(BandStructure {
        kpoints,
        bands,
        n_bands: n_basis,
        n_kpoints: n_kpts,
        fermi_energy,
        direct_gap,
        indirect_gap,
        high_symmetry_points: high_sym,
    })
}

/// Generate a k-point path through the Brillouin zone.
fn generate_kpath(path: &[([f64; 3], String)], n_per_segment: usize) -> Vec<KPoint> {
    let mut kpoints = Vec::new();
    let mut path_dist = 0.0;

    for i in 0..path.len() {
        let (k, label) = &path[i];

        if i == 0 {
            kpoints.push(KPoint {
                frac: *k,
                label: Some(label.clone()),
                path_distance: 0.0,
            });
            continue;
        }

        let (k_prev, _) = &path[i - 1];
        let dk = [k[0] - k_prev[0], k[1] - k_prev[1], k[2] - k_prev[2]];
        let seg_len = (dk[0] * dk[0] + dk[1] * dk[1] + dk[2] * dk[2]).sqrt();

        for j in 1..=n_per_segment {
            let t = j as f64 / n_per_segment as f64;
            let frac = [
                k_prev[0] + t * dk[0],
                k_prev[1] + t * dk[1],
                k_prev[2] + t * dk[2],
            ];
            let is_endpoint = j == n_per_segment;
            path_dist += seg_len / n_per_segment as f64;

            kpoints.push(KPoint {
                frac,
                label: if is_endpoint {
                    Some(label.clone())
                } else {
                    None
                },
                path_distance: path_dist,
            });
        }
    }

    kpoints
}

/// Distance (Å) beyond which two atoms no longer overlap in the minimal basis.
const OVERLAP_RANGE_ANGSTROM: f64 = 12.0;

/// Real-space blocks `H(R)` and `S(R)` of the home cell with the cell at `R`.
struct CellBlock {
    r: [i32; 3],
    h: DMatrix<f64>,
    s: DMatrix<f64>,
}

/// Blocks for `R = 0` (first) and one of each `±R` pair within range; the
/// other one is its transpose.
fn build_cell_blocks(
    elements: &[u8],
    positions: &[[f64; 3]],
    lattice: &[[f64; 3]; 3],
) -> Vec<CellBlock> {
    let basis = crate::eht::basis::build_basis(elements, positions);
    let s = crate::eht::overlap::build_overlap_matrix(&basis);
    let h = crate::eht::hamiltonian::build_hamiltonian(&basis, &s, None);
    let mut blocks = vec![CellBlock { r: [0; 3], h, s }];

    // |n_i| ≤ (range + extent of the cell contents) / (spacing of the planes).
    let a = nalgebra::Matrix3::from_fn(|row, col| lattice[row][col]);
    let inverse = a.try_inverse().unwrap_or_else(nalgebra::Matrix3::zeros);
    let distance = |p: &[f64; 3], q: &[f64; 3]| {
        ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
    };
    let extent = positions
        .iter()
        .flat_map(|p| positions.iter().map(move |q| distance(p, q)))
        .fold(0.0, f64::max);
    let reach: [i32; 3] = std::array::from_fn(|i| {
        ((OVERLAP_RANGE_ANGSTROM + extent) * inverse.column(i).norm()).ceil() as i32
    });

    for n0 in 0..=reach[0] {
        for n1 in -reach[1]..=reach[1] {
            for n2 in -reach[2]..=reach[2] {
                let r = [n0, n1, n2];
                if r <= [0, 0, 0] {
                    continue; // lexicographic: keeps one of ±R
                }
                let translated: Vec<[f64; 3]> = positions
                    .iter()
                    .map(|p| {
                        std::array::from_fn(|d| {
                            p[d] + (0..3).map(|i| r[i] as f64 * lattice[i][d]).sum::<f64>()
                        })
                    })
                    .collect();
                if positions.iter().all(|p| {
                    translated
                        .iter()
                        .all(|q| distance(p, q) > OVERLAP_RANGE_ANGSTROM)
                }) {
                    continue;
                }
                let basis_r = crate::eht::basis::build_basis(elements, &translated);
                let s = crate::eht::overlap::build_cross_overlap(&basis, &basis_r);
                let h = build_intercell_hamiltonian(&basis, &basis_r, &s);
                blocks.push(CellBlock { r, h, s });
            }
        }
    }
    blocks
}

/// Bloch sums `H(k)` and `S(k)`.
///
/// They are complex Hermitian, `M = A + iB`. Each is returned as the real
/// symmetric matrix `[[A, −B], [B, A]]`, which has the same eigenvalues, every
/// one of them twice.
fn build_bloch_matrices(cells: &[CellBlock], k: &[f64; 3]) -> (DMatrix<f64>, DMatrix<f64>) {
    let n = cells[0].s.nrows();
    let bloch_sum = |block: fn(&CellBlock) -> &DMatrix<f64>| {
        let mut a = block(&cells[0]).clone();
        let mut b = DMatrix::zeros(n, n);
        for cell in &cells[1..] {
            let phase =
                2.0 * std::f64::consts::PI * (0..3).map(|i| k[i] * cell.r[i] as f64).sum::<f64>();
            let m = block(cell);
            let mt = m.transpose();
            a += (m + &mt) * phase.cos();
            b += (m - &mt) * phase.sin();
        }
        let mut out = DMatrix::zeros(2 * n, 2 * n);
        out.view_mut((0, 0), (n, n)).copy_from(&a);
        out.view_mut((n, n), (n, n)).copy_from(&a);
        out.view_mut((0, n), (n, n)).copy_from(&(-&b));
        out.view_mut((n, 0), (n, n)).copy_from(&b);
        out
    };
    (bloch_sum(|cell| &cell.h), bloch_sum(|cell| &cell.s))
}

/// Build inter-cell Hamiltonian using Wolfsberg-Helmholz approximation.
fn build_intercell_hamiltonian(
    basis_0: &[crate::eht::basis::AtomicOrbital],
    basis_r: &[crate::eht::basis::AtomicOrbital],
    s_0r: &DMatrix<f64>,
) -> DMatrix<f64> {
    let n = basis_0.len().min(s_0r.nrows());
    let m = basis_r.len().min(s_0r.ncols());
    let mut h = DMatrix::zeros(n, m);
    let k_wh = 1.75; // Wolfsberg-Helmholz K parameter

    for i in 0..n {
        let hii = basis_0[i].vsip;
        for j in 0..m {
            let hjj = basis_r[j].vsip;
            h[(i, j)] = 0.5 * k_wh * (hii + hjj) * s_0r[(i, j)];
        }
    }

    h
}

/// Solve generalized eigenvalue problem H C = S C ε via Löwdin orthogonalization.
///
/// `h` and `s` are the doubled real matrices of [`build_bloch_matrices`]; each
/// eigenvalue is returned once.
fn solve_generalized_eigen(h: &DMatrix<f64>, s: &DMatrix<f64>) -> Result<Vec<f64>, String> {
    let n = h.nrows();
    if n == 0 {
        return Ok(vec![]);
    }

    // S^{-1/2} via eigendecomposition
    let s_eigen = nalgebra::SymmetricEigen::new(s.clone());
    let mut s_inv_sqrt = DMatrix::zeros(n, n);

    for (i, &eval) in s_eigen.eigenvalues.iter().enumerate() {
        if eval <= 1e-8 {
            return Err(format!(
                "the overlap matrix is singular at this k-point (eigenvalue {eval:.2e})"
            ));
        }
        let inv_sqrt = 1.0 / eval.sqrt();
        for j in 0..n {
            for k in 0..n {
                s_inv_sqrt[(j, k)] +=
                    inv_sqrt * s_eigen.eigenvectors[(j, i)] * s_eigen.eigenvectors[(k, i)];
            }
        }
    }

    // H' = S^{-1/2} H S^{-1/2}
    let h_prime = &s_inv_sqrt * h * &s_inv_sqrt;
    let eigen = nalgebra::SymmetricEigen::new(h_prime);

    let mut eigenvalues: Vec<f64> = eigen.eigenvalues.iter().copied().collect();
    eigenvalues.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    Ok(eigenvalues.into_iter().step_by(2).collect())
}

/// Estimate Fermi energy from band eigenvalues.
fn estimate_fermi_energy(bands: &[Vec<f64>], n_occupied: usize) -> f64 {
    if bands.is_empty() || n_occupied == 0 {
        return 0.0;
    }

    // Collect all occupied orbital energies
    let mut all_occupied: Vec<f64> = bands
        .iter()
        .filter_map(|eigenvals| {
            if eigenvals.len() > n_occupied {
                Some((eigenvals[n_occupied - 1] + eigenvals[n_occupied]) / 2.0)
            } else {
                eigenvals.last().copied()
            }
        })
        .collect();

    all_occupied.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    if all_occupied.is_empty() {
        return 0.0;
    }
    all_occupied[all_occupied.len() / 2]
}

/// Compute direct and indirect band gaps.
fn compute_band_gaps(bands: &[Vec<f64>], n_occupied: usize) -> (Option<f64>, Option<f64>) {
    if bands.is_empty() || n_occupied == 0 {
        return (None, None);
    }

    let mut min_direct = f64::MAX;
    let mut max_vb = f64::MIN;
    let mut min_cb = f64::MAX;

    for eigenvals in bands {
        if eigenvals.len() <= n_occupied {
            continue;
        }
        let vb_top = eigenvals[n_occupied - 1];
        let cb_bottom = eigenvals[n_occupied];

        let gap = cb_bottom - vb_top;
        if gap < min_direct && gap > 0.0 {
            min_direct = gap;
        }

        if vb_top > max_vb {
            max_vb = vb_top;
        }
        if cb_bottom < min_cb {
            min_cb = cb_bottom;
        }
    }

    let direct = if min_direct < f64::MAX {
        Some(min_direct)
    } else {
        None
    };

    let indirect = if min_cb > max_vb {
        Some(min_cb - max_vb)
    } else {
        None
    };

    (direct, indirect)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Zone folding: the Γ point of an N-fold supercell holds exactly the
    /// primitive bands at k = 0, 1/N, …, (N−1)/N. The chain has no inversion
    /// centre, so the bands at k = ±1/4 need the imaginary part of H(k).
    #[test]
    fn supercell_gamma_folds_the_primitive_bands() {
        let a = 2.4;
        let elements = [8u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.97, 0.3, 0.0]];
        let primitive = [[a, 0.0, 0.0], [0.0, 30.0, 0.0], [0.0, 0.0, 30.0]];
        let cells = build_cell_blocks(&elements, &positions, &primitive);
        let mut folded: Vec<f64> = (0..4)
            .flat_map(|i| {
                let (h, s) = build_bloch_matrices(&cells, &[i as f64 / 4.0, 0.0, 0.0]);
                solve_generalized_eigen(&h, &s).unwrap()
            })
            .collect();
        folded.sort_by(f64::total_cmp);

        let big_elements = elements.repeat(4);
        let big_positions: Vec<[f64; 3]> = (0..4)
            .flat_map(|i| positions.map(|p| [p[0] + i as f64 * a, p[1], p[2]]))
            .collect();
        let big = [[4.0 * a, 0.0, 0.0], primitive[1], primitive[2]];
        let cells = build_cell_blocks(&big_elements, &big_positions, &big);
        let (h, s) = build_bloch_matrices(&cells, &[0.0; 3]);
        let supercell = solve_generalized_eigen(&h, &s).unwrap();

        assert_eq!(folded.len(), supercell.len());
        for (x, y) in folded.iter().zip(&supercell) {
            assert!((x - y).abs() < 1e-6, "{x} vs {y}");
        }
    }

    /// Graphene is gapless at K, which needs all six neighbouring cells.
    #[test]
    fn graphene_has_a_dirac_point_at_k() {
        let a = 2.46;
        let h = a * 3f64.sqrt() / 2.0;
        let lattice = [[a, 0.0, 0.0], [-0.5 * a, h, 0.0], [0.0, 0.0, 20.0]];
        let positions = [[0.0, 0.0, 0.0], [0.0, a / 3f64.sqrt(), 0.0]];
        let config = BandStructureConfig {
            n_kpoints_per_segment: 4,
            path: vec![
                ([0.0; 3], "Γ".to_string()),
                ([1.0 / 3.0, 1.0 / 3.0, 0.0], "K".to_string()),
            ],
        };
        let result = compute_band_structure(&[6, 6], &positions, &lattice, &config, 8).unwrap();
        let at_k = result.bands.last().unwrap();
        assert!((at_k[4] - at_k[3]).abs() < 1e-6, "{at_k:?}");
        assert!(result.bands[0][4] - result.bands[0][3] > 1.0);
    }

    #[test]
    fn test_generate_kpath() {
        let config = BandStructureConfig::default();
        let kpoints = generate_kpath(&config.path, 10);
        assert!(!kpoints.is_empty());
        // First point should be Γ
        assert_eq!(kpoints[0].label.as_deref(), Some("Γ"));
    }

    #[test]
    fn test_band_structure_validation_and_graphene_path() {
        let elements = [6u8, 6];
        let positions = [[0.0, 0.0, 0.0], [1.42, 0.0, 0.0]];
        let lattice = [[2.46, 0.0, 0.0], [-1.23, 2.13, 0.0], [0.0, 0.0, 10.0]];
        let config = BandStructureConfig {
            n_kpoints_per_segment: 10,
            ..Default::default()
        };
        let result = compute_band_structure(&elements, &positions, &lattice, &config, 8).unwrap();
        assert_eq!(result.n_kpoints, 31);
        assert_eq!(result.n_bands, 8);
        assert_eq!(result.bands.len(), 31);
        assert_eq!(result.high_symmetry_points.len(), 4);
        assert!(result.fermi_energy.is_finite());
        assert!(result
            .kpoints
            .iter()
            .all(|k| k.frac.iter().all(|v| v.is_finite())));
        assert!(result.bands.iter().flatten().all(|v| v.is_finite()));

        let mut bad = config.clone();
        bad.n_kpoints_per_segment = 0;
        assert!(compute_band_structure(&elements, &positions, &lattice, &bad, 8).is_err());
        let mut bad = config.clone();
        bad.path.clear();
        assert!(compute_band_structure(&elements, &positions, &lattice, &bad, 8).is_err());
        let mut bad = config;
        bad.path[0].0[0] = f64::NAN;
        assert!(compute_band_structure(&elements, &positions, &lattice, &bad, 8).is_err());

        let collinear = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(compute_band_structure(
            &elements,
            &positions,
            &collinear,
            &BandStructureConfig::default(),
            8
        )
        .is_err());
        assert!(compute_band_structure(
            &elements,
            &positions,
            &lattice,
            &BandStructureConfig::default(),
            0
        )
        .is_err());
        assert!(compute_band_structure(
            &elements,
            &positions,
            &lattice,
            &BandStructureConfig::default(),
            999
        )
        .is_err());
    }

    #[test]
    fn test_band_gaps() {
        let bands = vec![vec![-5.0, -3.0, 1.0, 3.0], vec![-4.5, -2.5, 1.5, 3.5]];
        let (direct, indirect) = compute_band_gaps(&bands, 2);
        assert!(direct.is_some());
        assert!(indirect.is_some());
        assert!(indirect.unwrap() > 0.0);
    }
}
