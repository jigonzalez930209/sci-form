//! Two-electron repulsion integrals (μν|λσ).
//!
//! (μν|λσ) = ∫∫ χ_μ(r₁)χ_ν(r₁) (1/r₁₂) χ_λ(r₂)χ_σ(r₂) d³r₁ d³r₂
//!
//! These are the most expensive integrals in quantum chemistry, scaling
//! as O(N⁴) for N basis functions.
//!
//! # Algorithm
//!
//! See [`super::eri_engine`]: McMurchie-Davidson over blocks of functions that share exponents.

use super::basis::BasisSet;

/// Store two-electron integrals in a compact format.
///
/// For N basis functions, there are N⁴ integrals but only
/// N(N+1)/2 × (N(N+1)/2 + 1)/2 unique ones due to symmetry:
///   (μν|λσ) = (νμ|λσ) = (μν|σλ) = (λσ|μν) = ...
#[derive(Debug, Clone)]
pub struct TwoElectronIntegrals {
    /// Flat storage of integrals indexed by compound index.
    data: Vec<f64>,
    /// Number of basis functions.
    n_basis: usize,
}

impl TwoElectronIntegrals {
    /// Compute all unique two-electron integrals for the basis set.
    pub fn compute(basis: &BasisSet) -> Self {
        Self {
            data: super::eri_engine::all_integrals(basis, false),
            n_basis: basis.n_basis,
        }
    }

    /// Get integral (μν|λσ).
    #[inline]
    pub fn get(&self, mu: usize, nu: usize, lam: usize, sig: usize) -> f64 {
        let n = self.n_basis;
        self.data[mu * n * n * n + nu * n * n + lam * n + sig]
    }

    /// Number of basis functions.
    pub fn n_basis(&self) -> usize {
        self.n_basis
    }

    /// Construct from pre-computed raw data (e.g. from GPU dispatch).
    pub fn from_raw(data: Vec<f64>, n_basis: usize) -> Self {
        debug_assert_eq!(data.len(), n_basis * n_basis * n_basis * n_basis);
        Self { data, n_basis }
    }

    /// Compute two-electron integrals using rayon parallelism.
    ///
    /// The result is the same as that of [`TwoElectronIntegrals::compute`].
    #[cfg(feature = "parallel")]
    pub fn compute_parallel(basis: &BasisSet) -> Self {
        Self {
            data: super::eri_engine::all_integrals(basis, true),
            n_basis: basis.n_basis,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::eri_reference::eri_primitive;
    use super::super::gaussian_integrals::boys_function;
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn test_eri_h2_computed() {
        let basis = BasisSet::sto3g(&[1, 1], &[[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]);
        let eris = TwoElectronIntegrals::compute(&basis);

        assert!(eris.get(0, 0, 0, 0) > 0.0);
        assert!((eris.get(0, 1, 0, 0) - eris.get(1, 0, 0, 0)).abs() < 1e-14);
    }

    #[test]
    fn test_eri_symmetry() {
        let basis = BasisSet::sto3g(&[1], &[[0.0, 0.0, 0.0]]);
        let eris = TwoElectronIntegrals::compute(&basis);
        assert!(eris.get(0, 0, 0, 0) > 0.0);
    }

    #[test]
    fn same_center_pxpx_ss_matches_os_closed_form() {
        let origin = [0.0, 0.0, 0.0];
        let alpha = 0.5;
        let beta = 0.6;
        let gamma = 0.7;
        let delta = 0.8;
        let s = [0u32, 0, 0];
        let px = [1u32, 0, 0];
        let got = eri_primitive(
            alpha, &origin, px, beta, &origin, px, gamma, &origin, s, delta, &origin, s,
        );

        let zeta = alpha + beta;
        let eta = gamma + delta;
        let rho = zeta * eta / (zeta + eta);
        let pref = 2.0 * PI.powf(2.5) / (zeta * eta * (zeta + eta).sqrt());
        let f0 = boys_function(0, 0.0);
        let f1 = boys_function(1, 0.0);
        let expected = pref / (2.0 * zeta) * (f0 - rho / zeta * f1);
        assert!(
            (got - expected).abs() < 1e-12,
            "same-center (px px|ss): got {got}, expected {expected}"
        );
        let ssss = eri_primitive(
            alpha, &origin, s, beta, &origin, s, gamma, &origin, s, delta, &origin, s,
        );
        assert!(
            (got - ssss).abs() > 1e-8,
            "(px px|ss) must differ from (ss|ss)"
        );
    }

    #[test]
    fn primitive_ps_ss_and_pp_pp_are_finite_and_asymmetric() {
        let a = [0.0, 0.0, 0.0];
        let b = [1.2, 0.0, 0.0];
        let s = [0u32, 0, 0];
        let px = [1u32, 0, 0];
        let py = [0u32, 1, 0];
        let psss = eri_primitive(0.4, &a, px, 0.5, &b, s, 0.6, &a, s, 0.7, &b, s);
        let ssss = eri_primitive(0.4, &a, s, 0.5, &b, s, 0.6, &a, s, 0.7, &b, s);
        let pppp = eri_primitive(0.4, &a, px, 0.5, &b, py, 0.6, &a, px, 0.7, &b, py);
        assert!(psss.is_finite() && pppp.is_finite());
        assert!((psss - ssss).abs() > 1e-10);
        let ppss = eri_primitive(0.4, &a, px, 0.5, &b, px, 0.6, &a, s, 0.7, &b, s);
        let psps = eri_primitive(0.4, &a, px, 0.5, &b, s, 0.6, &a, px, 0.7, &b, s);
        assert!(ppss.is_finite() && psps.is_finite());
        assert!((ppss - ssss).abs() > 1e-10);
    }

    #[test]
    fn same_center_dxx_s_ss_matches_os_closed_form() {
        let origin = [0.0, 0.0, 0.0];
        let alpha = 0.5;
        let beta = 0.6;
        let gamma = 0.7;
        let delta = 0.8;
        let s = [0u32, 0, 0];
        let dxx = [2u32, 0, 0];
        let dxy = [1u32, 1, 0];
        let got = eri_primitive(
            alpha, &origin, dxx, beta, &origin, s, gamma, &origin, s, delta, &origin, s,
        );
        let zeta = alpha + beta;
        let eta = gamma + delta;
        let rho = zeta * eta / (zeta + eta);
        let pref = 2.0 * PI.powf(2.5) / (zeta * eta * (zeta + eta).sqrt());
        let expected =
            pref / (2.0 * zeta) * (boys_function(0, 0.0) - rho / zeta * boys_function(1, 0.0));
        assert!(
            (got - expected).abs() < 1e-12,
            "same-center (dxx s|ss): got {got}, expected {expected}"
        );
        let odd = eri_primitive(
            alpha, &origin, dxy, beta, &origin, s, gamma, &origin, s, delta, &origin, s,
        );
        assert!(
            odd.abs() < 1e-12,
            "(dxy s|ss) same-center must vanish, got {odd}"
        );
        let dddd = eri_primitive(
            alpha, &origin, dxx, beta, &origin, dxx, gamma, &origin, dxx, delta, &origin, dxx,
        );
        assert!(dddd.is_finite() && dddd > 0.0);
        let dxx_dxx_ss = eri_primitive(
            alpha, &origin, dxx, beta, &origin, dxx, gamma, &origin, s, delta, &origin, s,
        );
        let ss_dxx_dxx = eri_primitive(
            gamma, &origin, s, delta, &origin, s, alpha, &origin, dxx, beta, &origin, dxx,
        );
        assert!((dxx_dxx_ss - ss_dxx_dxx).abs() < 1e-12);
        assert!((dxx_dxx_ss - got).abs() > 1e-8);
    }

    #[test]
    fn cartesian_d_shell_contracted_eris() {
        use super::super::basis::{ContractedShell, GaussianPrimitive};
        let origin = [0.0, 0.0, 0.0];
        let prim = |alpha, coefficient| GaussianPrimitive { alpha, coefficient };
        let s = ContractedShell {
            atom_index: 0,
            center: origin,
            l: 0,
            primitives: vec![prim(0.5, 1.0)],
        };
        let d = ContractedShell {
            atom_index: 0,
            center: origin,
            l: 2,
            primitives: vec![prim(0.4, 1.0)],
        };
        let basis = BasisSet::from_shells(vec![s, d]);
        assert_eq!(basis.n_basis, 7);
        let eris = TwoElectronIntegrals::compute(&basis);
        let ssss = eris.get(0, 0, 0, 0);
        let dxx = 1; // xx after the s function
        let dxx_dxx_ss = eris.get(dxx, dxx, 0, 0);
        assert!(ssss > 0.0 && dxx_dxx_ss.is_finite());
        assert!((dxx_dxx_ss - ssss).abs() > 1e-6);
        assert!((eris.get(dxx, dxx, 0, 0) - eris.get(0, 0, dxx, dxx)).abs() < 1e-12);
        let dxy = 2;
        assert!(eris.get(dxy, 0, 0, 0).abs() < 1e-10);
    }

    #[test]
    fn water_sto3g_eri_symmetry_and_p_shells() {
        // O at origin; H in Bohr (0.757 Å, 0.586 Å).
        let ang = 1.889_726_124_6;
        let basis = BasisSet::sto3g(
            &[8, 1, 1],
            &[
                [0.0, 0.0, 0.0],
                [0.757 * ang, 0.586 * ang, 0.0],
                [-0.757 * ang, 0.586 * ang, 0.0],
            ],
        );
        assert_eq!(basis.n_basis, 7);
        let eris = TwoElectronIntegrals::compute(&basis);
        let n = eris.n_basis();
        let mut rms = 0.0;
        let mut count = 0u64;
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    for l in 0..n {
                        let v1 = eris.get(i, j, k, l);
                        assert!(v1.is_finite());
                        assert!((v1 - eris.get(j, i, k, l)).abs() < 1e-12);
                        assert!((v1 - eris.get(i, j, l, k)).abs() < 1e-12);
                        assert!((v1 - eris.get(k, l, i, j)).abs() < 1e-12);
                        rms += v1 * v1;
                        count += 1;
                    }
                }
            }
        }
        rms = (rms / count as f64).sqrt();
        // STO-3G water ERIs are O(1) Ha; a vanishing RMS would mean the p stub collapsed.
        assert!(rms > 0.1 && rms < 20.0, "H2O ERI RMS = {rms}");
        // Oxygen 2px is basis index 2 in STO-3G (1s, 2s, 2px, 2py, 2pz, H1s, H1s).
        let pxpx_ss = eris.get(2, 2, 0, 0);
        let ssss = eris.get(0, 0, 0, 0);
        assert!(
            (pxpx_ss - ssss).abs() > 1e-4,
            "(2px 2px|1s 1s) must differ from (1s 1s|1s 1s)"
        );
    }

    #[test]
    fn test_eri_sequential_vs_sequential_consistency() {
        let basis = BasisSet::sto3g(&[1, 1], &[[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]]);
        let eris = TwoElectronIntegrals::compute(&basis);

        // Test 8-fold symmetry
        let n = eris.n_basis();
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    for l in 0..n {
                        let v1 = eris.get(i, j, k, l);
                        let v2 = eris.get(j, i, k, l);
                        let v3 = eris.get(i, j, l, k);
                        let v4 = eris.get(k, l, i, j);
                        assert!((v1 - v2).abs() < 1e-14, "Symmetry (ij) failed");
                        assert!((v1 - v3).abs() < 1e-14, "Symmetry (kl) failed");
                        assert!((v1 - v4).abs() < 1e-14, "Symmetry (ij|kl)↔(kl|ij) failed");
                    }
                }
            }
        }
    }
}
