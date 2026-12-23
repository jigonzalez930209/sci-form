//! Electric dipole transition moments.
//!
//! Computes transition dipole moments (TDMs) between electronic states
//! using molecular orbital coefficients and dipole integrals:
//!
//!   μ_{0→n} = Σ_{ia} X_{ia}^n · <φ_i|r|φ_a>
//!
//! The oscillator strength is:
//!   f_n = (2/3) · ΔE_n · |μ_{0→n}|²

use nalgebra::DMatrix;

use crate::scf::basis::BasisSet;

/// Dipole integral result.
#[derive(Debug, Clone)]
pub struct DipoleIntegrals {
    /// x-component dipole matrix in AO basis.
    pub x: DMatrix<f64>,
    /// y-component dipole matrix in AO basis.
    pub y: DMatrix<f64>,
    /// z-component dipole matrix in AO basis.
    pub z: DMatrix<f64>,
}

/// Compute AO-basis dipole integrals <μ|r_k|ν> (bohr) for k = x, y, z.
pub fn compute_dipole_integrals(basis: &BasisSet) -> DipoleIntegrals {
    let [x, y, z] = crate::scf::dipole_matrix::dipole_matrices(basis, [0.0; 3]);
    DipoleIntegrals { x, y, z }
}

/// Transform dipole integrals from AO to MO basis.
///
///   <i|r|a> = Σ_μν C_μi · <μ|r|ν> · C_νa
pub fn transform_to_mo(
    dipole_ao: &DipoleIntegrals,
    mo_coefficients: &DMatrix<f64>,
) -> DipoleIntegrals {
    DipoleIntegrals {
        x: mo_coefficients.transpose() * &dipole_ao.x * mo_coefficients,
        y: mo_coefficients.transpose() * &dipole_ao.y * mo_coefficients,
        z: mo_coefficients.transpose() * &dipole_ao.z * mo_coefficients,
    }
}

/// Compute oscillator strength for a transition.
///
///   f = (2/3) · ΔE · (|μ_x|² + |μ_y|² + |μ_z|²)
pub fn oscillator_strength(transition_dipole: &[f64; 3], energy_hartree: f64) -> f64 {
    let mu_sq =
        transition_dipole[0].powi(2) + transition_dipole[1].powi(2) + transition_dipole[2].powi(2);

    (2.0 / 3.0) * energy_hartree * mu_sq
}

/// Compute transition dipole moment from CI vector and MO dipole integrals.
///
///   μ_{0→n} = Σ_{ia} X_{ia}^n · <i|r|a>
pub fn transition_dipole_from_ci_vector(
    ci_vector: &[f64],
    occ_indices: &[usize],
    virt_indices: &[usize],
    dipole_mo: &DipoleIntegrals,
) -> [f64; 3] {
    let n_virt = virt_indices.len();
    let mut tdm = [0.0; 3];

    for (i_l, &i) in occ_indices.iter().enumerate() {
        for (a_l, &a) in virt_indices.iter().enumerate() {
            let idx = i_l * n_virt + a_l;
            let x = ci_vector[idx];

            if x.abs() < 1e-12 {
                continue;
            }

            tdm[0] += x * dipole_mo.x[(i, a)];
            tdm[1] += x * dipole_mo.y[(i, a)];
            tdm[2] += x * dipole_mo.z[(i, a)];
        }
    }

    tdm
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dipole_integrals_include_the_one_center_s_p_element() {
        // Oxygen at the origin: ⟨2s|r|2p⟩ ≠ 0 although both sit on the atom.
        let basis = BasisSet::sto3g(&[8], &[[0.0; 3]]);
        let dipole = compute_dipole_integrals(&basis);
        for matrix in [&dipole.x, &dipole.y, &dipole.z] {
            assert!(matrix.amax() > 0.5, "{matrix}");
            assert!(matrix.diagonal().amax() < 1e-12);
        }
    }

    #[test]
    fn test_oscillator_strength_calculation() {
        let tdm = [1.0, 0.0, 0.0];
        let energy = 0.1;
        let f = oscillator_strength(&tdm, energy);
        assert!((f - 2.0 / 30.0).abs() < 1e-10);
    }

    #[test]
    fn test_oscillator_strength_zero_tdm() {
        let tdm = [0.0, 0.0, 0.0];
        let f = oscillator_strength(&tdm, 1.0);
        assert!(f.abs() < 1e-15);
    }

    #[test]
    fn test_mo_transform_identity() {
        let n = 3;
        let d = DipoleIntegrals {
            x: DMatrix::from_element(n, n, 1.0),
            y: DMatrix::from_element(n, n, 2.0),
            z: DMatrix::from_element(n, n, 3.0),
        };

        let c = DMatrix::identity(n, n);
        let d_mo = transform_to_mo(&d, &c);

        for i in 0..n {
            for j in 0..n {
                assert!((d_mo.x[(i, j)] - d.x[(i, j)]).abs() < 1e-12);
            }
        }
    }
}
