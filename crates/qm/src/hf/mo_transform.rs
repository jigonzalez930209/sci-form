//! AO → MO integral transformation for CI methods.
//!
//! Pre-computes the full 4-index MO integral tensor:
//!   (pq|rs)_MO = Σ_{μνλσ} C_{μp} C_{νq} C_{λr} C_{σs} (μν|λσ)_AO
//!
//! Uses two half-transformations, O(N⁵), instead of the naive O(N⁸).

use super::integrals::get_eri;
use super::map_indices;
use nalgebra::DMatrix;

/// Pre-computed MO-basis electron repulsion integrals.
///
/// Stores the full (pq|rs) tensor for indices in `[0, n_mo)`.
/// Uses chemist notation: (pq|rs) = ∫∫ φ_p(1)φ_q(1) r₁₂⁻¹ φ_r(2)φ_s(2) d1 d2
pub struct MoIntegrals {
    /// The MO ERI tensor stored as flat array with 4-fold symmetry.
    data: Vec<f64>,
    /// Number of MO indices.
    n_mo: usize,
}

impl MoIntegrals {
    /// Retrieve (pq|rs) in chemist notation.
    #[inline]
    pub fn get(&self, p: usize, q: usize, r: usize, s: usize) -> f64 {
        // Use 4-fold symmetry: (pq|rs) = (qp|rs) = (pq|sr) = (qp|sr)
        let pq = if p >= q {
            p * (p + 1) / 2 + q
        } else {
            q * (q + 1) / 2 + p
        };
        let rs = if r >= s {
            r * (r + 1) / 2 + s
        } else {
            s * (s + 1) / 2 + r
        };
        let (idx1, idx2) = if pq >= rs { (pq, rs) } else { (rs, pq) };
        let index = idx1 * (idx1 + 1) / 2 + idx2;
        if index < self.data.len() {
            self.data[index]
        } else {
            0.0
        }
    }

    /// Antisymmetrized MO integral: <pq||rs> = (pr|qs) - (ps|qr)
    #[inline]
    pub fn antisymmetrized(&self, p: usize, q: usize, r: usize, s: usize) -> f64 {
        self.get(p, r, q, s) - self.get(p, s, q, r)
    }

    /// Number of MO indices.
    pub fn n_mo(&self) -> usize {
        self.n_mo
    }
}

/// Perform the 4-index AO → MO integral transformation.
///
/// Two half-transformations, each a pair of matrix products per orbital pair:
///
/// ```text
///   (pq|λσ) = Σ_μν C_μp (μν|λσ) C_νq
///   (pq|rs) = Σ_λσ C_λr (pq|λσ) C_σs
/// ```
///
/// O(N⁵) time and O(N⁴/4) memory, on every core with the `parallel` feature.
///
/// `coefficients`: MO coefficient matrix (n_ao × n_mo), column p = MO p.
/// `ao_eris`: AO-basis ERIs in flat array (from HF integrals).
/// `n_ao`: number of AO basis functions.
/// `n_mo`: number of MO to transform (can be < n_ao for truncated virtual space).
pub fn ao_to_mo_transform(
    coefficients: &DMatrix<f64>,
    ao_eris: &[f64],
    n_ao: usize,
    n_mo: usize,
) -> MoIntegrals {
    let c = coefficients.columns(0, n_mo);
    // `Cᵀ M C` for a symmetric M, as its pairs p ≥ q
    let transform = |m: DMatrix<f64>| -> Vec<f64> {
        let mo = c.tr_mul(&(m * c));
        pairs(n_mo).map(|(p, q)| mo[(p, q)]).collect()
    };
    let ao_pairs: Vec<(usize, usize)> = pairs(n_ao).collect();
    let half: Vec<Vec<f64>> = map_indices(ao_pairs.len(), |k| {
        let (lam, sig) = ao_pairs[k];
        transform(DMatrix::from_fn(n_ao, n_ao, |mu, nu| {
            get_eri(ao_eris, mu, nu, lam, sig, n_ao)
        }))
    });
    let rows = map_indices(n_mo * (n_mo + 1) / 2, |pq| {
        let mut m = DMatrix::zeros(n_ao, n_ao);
        for (&(lam, sig), values) in ao_pairs.iter().zip(&half) {
            m[(lam, sig)] = values[pq];
            m[(sig, lam)] = values[pq];
        }
        let mut row = transform(m);
        row.truncate(pq + 1);
        row
    });
    MoIntegrals {
        data: rows.concat(),
        n_mo,
    }
}

/// Pairs `(p, q)` with `p ≥ q`, in the order of the packed storage.
fn pairs(n: usize) -> impl Iterator<Item = (usize, usize)> {
    (0..n).flat_map(|p| (0..=p).map(move |q| (p, q)))
}

/// The same as [`ao_to_mo_transform`], which already runs on every core.
#[cfg(feature = "parallel")]
pub fn ao_to_mo_transform_parallel(
    coefficients: &DMatrix<f64>,
    ao_eris: &[f64],
    n_ao: usize,
    n_mo: usize,
) -> MoIntegrals {
    ao_to_mo_transform(coefficients, ao_eris, n_ao, n_mo)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_mo_integrals_symmetry() {
        // Simple 2-MO system
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let c = DMatrix::from_row_slice(2, 2, &[s, s, s, -s]);
        // Simple AO ERIs (all equal for testing)
        let eris = vec![0.5; 16];
        let mo = ao_to_mo_transform(&c, &eris, 2, 2);
        // (pq|rs) should have 4-fold symmetry
        assert!((mo.get(0, 0, 1, 1) - mo.get(1, 1, 0, 0)).abs() < 1e-10);
    }

    #[test]
    fn transform_is_the_sum_over_every_index() {
        let (n, n_mo) = (5, 4);
        let n_pair = n * (n + 1) / 2;
        let eris: Vec<f64> = (0..n_pair * (n_pair + 1) / 2)
            .map(|k| (k as f64 * 0.7).sin())
            .collect();
        let c = DMatrix::from_fn(n, n_mo, |i, j| ((3 * i + 5 * j) as f64).cos());
        let mo = ao_to_mo_transform(&c, &eris, n, n_mo);
        for (p, q, r, s) in [(0, 0, 0, 0), (1, 3, 2, 0), (3, 2, 3, 2), (2, 1, 3, 3)] {
            let mut exact = 0.0;
            for index in 0..n.pow(4) {
                let [i, j, k, l] = [0, 1, 2, 3].map(|d| index / n.pow(d) % n);
                exact +=
                    c[(i, p)] * c[(j, q)] * c[(k, r)] * c[(l, s)] * get_eri(&eris, i, j, k, l, n);
            }
            assert!((mo.get(p, q, r, s) - exact).abs() < 1e-12);
        }
    }
}
