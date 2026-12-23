//! Overlap matrix S construction using STO-3G Gaussian integrals.
//!
//! S_ij = ∫ φ_i(r) φ_j(r) dr
//! Computed analytically using the Gaussian product theorem.

use nalgebra::DMatrix;
use std::f64::consts::PI;

use super::basis::{orbital_cartesian_terms, AtomicOrbital};

/// Build the symmetric overlap matrix S for the given molecular basis.
///
/// The matrix is dimensionless.
pub fn build_overlap_matrix(basis: &[AtomicOrbital]) -> DMatrix<f64> {
    let n = basis.len();
    let mut s = DMatrix::zeros(n, n);

    for i in 0..n {
        s[(i, i)] = 1.0; // S_ii = 1 by definition for normalized orbitals
        for j in (i + 1)..n {
            let sij = overlap_integral(&basis[i], &basis[j]);
            s[(i, j)] = sij;
            s[(j, i)] = sij;
        }
    }

    s
}

/// Overlap block `⟨φ_i|φ_j⟩` between two different sets of orbitals.
pub(crate) fn build_cross_overlap(a: &[AtomicOrbital], b: &[AtomicOrbital]) -> DMatrix<f64> {
    DMatrix::from_fn(a.len(), b.len(), |i, j| overlap_integral(&a[i], &b[j]))
}

/// Electric dipole matrices `⟨φ_i|r_k|φ_j⟩` (bohr) for k = x, y, z, with the
/// origin at zero and the same orbitals as [`build_overlap_matrix`].
pub(crate) fn build_dipole_matrices(basis: &[AtomicOrbital]) -> [DMatrix<f64>; 3] {
    let n = basis.len();
    std::array::from_fn(|axis| {
        let mut d = DMatrix::zeros(n, n);
        for i in 0..n {
            // A normalized orbital of definite parity is centred on its atom.
            d[(i, i)] = basis[i].center[axis];
            for j in (i + 1)..n {
                let value = moment_integral(&basis[i], &basis[j], Some(axis));
                d[(i, j)] = value;
                d[(j, i)] = value;
            }
        }
        d
    })
}

/// Compute the overlap integral between two atomic orbitals using
/// their STO-3G contracted Gaussian expansions.
fn overlap_integral(a: &AtomicOrbital, b: &AtomicOrbital) -> f64 {
    moment_integral(a, b, None)
}

/// `⟨a|b⟩`, or `⟨a|r_axis|b⟩` when an axis is given.
fn moment_integral(a: &AtomicOrbital, b: &AtomicOrbital, axis: Option<usize>) -> f64 {
    let dx = a.center[0] - b.center[0];
    let dy = a.center[1] - b.center[1];
    let dz = a.center[2] - b.center[2];
    let r2_ab = dx * dx + dy * dy + dz * dz;

    let mut s = 0.0;

    let terms_a = orbital_cartesian_terms(a.l, a.m);
    let terms_b = orbital_cartesian_terms(b.l, b.m);

    for ga in &a.gaussians {
        for gb in &b.gaussians {
            let alpha = ga.alpha;
            let beta = gb.alpha;
            let gamma = alpha + beta;

            let px = (alpha * a.center[0] + beta * b.center[0]) / gamma;
            let py = (alpha * a.center[1] + beta * b.center[1]) / gamma;
            let pz = (alpha * a.center[2] + beta * b.center[2]) / gamma;

            let pa = [px - a.center[0], py - a.center[1], pz - a.center[2]];
            let pb = [px - b.center[0], py - b.center[1], pz - b.center[2]];
            let pre = (-alpha * beta / gamma * r2_ab).exp();

            let mut prim_sum = 0.0;
            for (coef_a, [lax, lay, laz]) in &terms_a {
                for (coef_b, [lbx, lby, lbz]) in &terms_b {
                    let one_dim = |k: usize, la: usize, lb: usize| {
                        let s = |la, lb| overlap_1d(la, lb, pa[k], pb[k], gamma);
                        if axis != Some(k) {
                            return s(la, lb);
                        }
                        // x = P + (x − P); the second term lowers la or lb.
                        let mut d = (pa[k] + a.center[k]) * s(la, lb);
                        if la > 0 {
                            d += la as f64 * s(la - 1, lb) / (2.0 * gamma);
                        }
                        if lb > 0 {
                            d += lb as f64 * s(la, lb - 1) / (2.0 * gamma);
                        }
                        d
                    };
                    let ix = one_dim(0, *lax as usize, *lbx as usize);
                    let iy = one_dim(1, *lay as usize, *lby as usize);
                    let iz = one_dim(2, *laz as usize, *lbz as usize);

                    let norm_a = cart_norm(alpha, *lax as i32, *lay as i32, *laz as i32);
                    let norm_b = cart_norm(beta, *lbx as i32, *lby as i32, *lbz as i32);
                    prim_sum += coef_a * coef_b * norm_a * norm_b * ix * iy * iz;
                }
            }

            s += ga.coeff * gb.coeff * pre * prim_sum;
        }
    }

    s
}

fn odd_double_factorial(n: i32) -> f64 {
    if n <= 0 {
        return 1.0;
    }
    let mut acc = 1.0;
    let mut k = n;
    while k > 0 {
        acc *= k as f64;
        k -= 2;
    }
    acc
}

fn cart_norm(alpha: f64, lx: i32, ly: i32, lz: i32) -> f64 {
    let lsum = lx + ly + lz;
    let pref = (2.0 * alpha / PI).powf(0.75);
    let ang = (4.0 * alpha).powf(lsum as f64 / 2.0);
    let denom = (odd_double_factorial(2 * lx - 1)
        * odd_double_factorial(2 * ly - 1)
        * odd_double_factorial(2 * lz - 1))
    .sqrt();
    pref * ang / denom
}

fn overlap_1d(la: usize, lb: usize, pa: f64, pb: f64, gamma: f64) -> f64 {
    let mut e = vec![vec![0.0f64; lb + 1]; la + 1];
    e[0][0] = (PI / gamma).sqrt();

    for i in 1..=la {
        let term1 = pa * e[i - 1][0];
        let term2 = if i > 1 {
            (i as f64 - 1.0) * e[i - 2][0] / (2.0 * gamma)
        } else {
            0.0
        };
        e[i][0] = term1 + term2;
    }

    for j in 1..=lb {
        let term1 = pb * e[0][j - 1];
        let term2 = if j > 1 {
            (j as f64 - 1.0) * e[0][j - 2] / (2.0 * gamma)
        } else {
            0.0
        };
        e[0][j] = term1 + term2;
    }

    for i in 1..=la {
        for j in 1..=lb {
            let t1 = pb * e[i][j - 1];
            let t2 = if j > 1 {
                (j as f64 - 1.0) * e[i][j - 2] / (2.0 * gamma)
            } else {
                0.0
            };
            let t3 = (i as f64) * e[i - 1][j - 1] / (2.0 * gamma);
            e[i][j] = t1 + t2 + t3;
        }
    }

    e[la][lb]
}

#[cfg(test)]
mod tests {
    use super::super::basis::build_basis;
    use super::*;

    #[test]
    fn dipole_matrices_shift_with_the_overlap() {
        // ⟨i|x + t|j⟩ = ⟨i|x|j⟩ + t·S_ij, and ⟨2s|z|2p_z⟩ on one atom is not 0.
        let elements = [8u8, 1];
        let at = |t: f64| {
            let basis = build_basis(&elements, &[[t, 0.1, 0.2], [t + 0.8, 0.6, 0.1]]);
            (build_dipole_matrices(&basis), build_overlap_matrix(&basis))
        };
        let ((d0, s), (d1, _)) = (at(0.0), at(3.0));
        let t = 3.0 * 1.889_726_125;
        assert!((&d1[0] - &d0[0] - s.clone() * t).amax() < 1e-5);
        assert!((&d1[1] - &d0[1]).amax() < 1e-10);
        let same_atom = (0..3)
            .flat_map(|axis| (1..4).map(move |p| (axis, p)))
            .map(|(axis, p)| d0[axis][(0, p)].abs())
            .fold(0.0, f64::max);
        assert!(same_atom > 0.5, "missing one-center s-p term: {same_atom}");
    }

    #[test]
    fn test_overlap_diagonal_is_one() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let basis = build_basis(&elements, &positions);
        let s = build_overlap_matrix(&basis);
        for i in 0..s.nrows() {
            assert!(
                (s[(i, i)] - 1.0).abs() < 1e-10,
                "S[{},{}] = {}",
                i,
                i,
                s[(i, i)]
            );
        }
    }

    #[test]
    fn test_overlap_symmetry() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let basis = build_basis(&elements, &positions);
        let s = build_overlap_matrix(&basis);
        for i in 0..s.nrows() {
            for j in 0..s.ncols() {
                assert!(
                    (s[(i, j)] - s[(j, i)]).abs() < 1e-14,
                    "S not symmetric at ({},{})",
                    i,
                    j,
                );
            }
        }
    }

    #[test]
    fn test_overlap_off_diagonal_range() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let basis = build_basis(&elements, &positions);
        let s = build_overlap_matrix(&basis);
        // All off-diagonal elements should have |S_ij| < 1
        for i in 0..s.nrows() {
            for j in 0..s.ncols() {
                if i != j {
                    assert!(
                        s[(i, j)].abs() <= 1.0 + 1e-10,
                        "S[{},{}] = {} exceeds 1.0",
                        i,
                        j,
                        s[(i, j)]
                    );
                }
            }
        }
    }

    #[test]
    fn test_overlap_h2_ss() {
        // Two H atoms at 0.74 Å: their 1s-1s overlap should be ~0.6-0.8
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let basis = build_basis(&elements, &positions);
        let s = build_overlap_matrix(&basis);
        assert_eq!(s.nrows(), 2);
        let s12 = s[(0, 1)];
        assert!(s12 > 0.3 && s12 < 0.9, "S_12 for H2 = {}", s12);
    }

    #[test]
    fn test_metal_overlap_matrix_is_finite() {
        let elements = [26u8, 17, 17];
        let positions = [[0.0, 0.0, 0.0], [2.2, 0.0, 0.0], [-2.2, 0.0, 0.0]];
        let basis = build_basis(&elements, &positions);
        let s = build_overlap_matrix(&basis);

        for i in 0..s.nrows() {
            for j in 0..s.ncols() {
                assert!(s[(i, j)].is_finite(), "S[{},{}] is not finite", i, j);
            }
        }
    }
}
