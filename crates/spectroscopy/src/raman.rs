//! Raman intensities from a sum-over-states polarizability and normal modes.
//!
//! This is the first response-property prototype for the v2.x line. The
//! polarizability uses the uncoupled HF sum-over-states expression in the
//! existing STO-3G basis; Raman activities are finite differences of that
//! tensor along the GFN2-xTB normal modes. VCD and ROA need magnetic-dipole
//! response and are documented follow-ups.
//!
//! # Units
//!
//! Coordinates are Å, frequencies cm⁻¹, polarizabilities Å³ and Raman
//! activities arbitrary but consistent units. Relative intensities are the
//! meaningful output; absolute cross-sections are not calibrated.

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

use crate::error::SciFormError;
use crate::scf::basis::BasisSet;
use crate::scf::dipole_matrix::dipole_matrices;

const ANGSTROM_TO_BOHR: f64 = 1.889_726_031_269_39;
const BOHR3_TO_ANGSTROM3: f64 = 0.148_184_711;

/// One polarizability tensor.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Polarizability {
    /// 3×3 tensor in Å³.
    pub tensor: [[f64; 3]; 3],
    /// Isotropic polarizability in Å³.
    pub isotropic: f64,
    /// Anisotropy in Å³.
    pub anisotropy: f64,
}

/// One Raman-active normal mode.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RamanMode {
    /// Mode index in the vibrational analysis.
    pub mode_index: usize,
    /// Frequency in cm⁻¹.
    pub frequency_cm1: f64,
    /// Raman activity in the Placzek invariant form.
    pub activity: f64,
    /// Depolarization ratio, dimensionless.
    pub depolarization: f64,
}

/// Result of a Raman calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RamanSpectrum {
    /// Modes sorted by the vibrational analysis.
    pub modes: Vec<RamanMode>,
    /// Polarizability at the relaxed geometry.
    pub polarizability: Polarizability,
    /// Finite-difference step in Å.
    pub step_angstrom: f64,
    /// Notes and caveats.
    pub notes: Vec<String>,
}

/// Configuration for the Raman prototype.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RamanConfig {
    /// Cartesian displacement along each normalized normal mode, Å.
    pub step_angstrom: f64,
}

impl Default for RamanConfig {
    fn default() -> Self {
        Self {
            step_angstrom: 0.01,
        }
    }
}

/// Compute the uncoupled HF/STO-3G polarizability tensor.
///
/// The sum-over-states expression is
///
/// ```text
/// α_ij = 2 Σ_spin Σ_a^occ Σ_b^vir
///        <a|μ_i|b><b|μ_j|a> / (ε_b - ε_a)
/// ```
///
/// with the alpha and beta channels summed separately. The dipole integrals
/// are in Bohr and the result is converted to Å³. This is an uncoupled
/// approximation, not a coupled-perturbed HF response.
pub fn compute_polarizability(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
) -> Result<Polarizability, SciFormError> {
    polarizability_with_charge(elements, positions_angstrom, 0)
}

/// [`compute_polarizability`] of an ion or a radical: the lowest multiplicity that the number
/// of electrons allows.
fn polarizability_with_charge(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    charge: i32,
) -> Result<Polarizability, SciFormError> {
    crate::validation::validate_molecular_geometry(elements, positions_angstrom)?;
    let electrons = elements.iter().map(|&z| i32::from(z)).sum::<i32>() - charge;
    let multiplicity = if electrons % 2 == 0 { 1 } else { 2 };
    let scf = crate::compute_uhf(elements, positions_angstrom, charge, multiplicity)?;
    if !scf.converged {
        return Err(SciFormError::numerical(
            "UHF did not converge while computing the polarizability",
        ));
    }
    let positions_bohr: Vec<[f64; 3]> = positions_angstrom
        .iter()
        .map(|position| {
            [
                position[0] * ANGSTROM_TO_BOHR,
                position[1] * ANGSTROM_TO_BOHR,
                position[2] * ANGSTROM_TO_BOHR,
            ]
        })
        .collect();
    let basis = BasisSet::sto3g(elements, &positions_bohr);
    let dips = dipole_matrices(&basis, [0.0, 0.0, 0.0]);
    let n_basis = basis.n_basis;

    let mut tensor = [[0.0_f64; 3]; 3];
    for (coefficients, energies, n_occ) in [
        (
            &scf.alpha_coefficients,
            &scf.alpha_orbital_energies,
            scf.n_alpha,
        ),
        (
            &scf.beta_coefficients,
            &scf.beta_orbital_energies,
            scf.n_beta,
        ),
    ] {
        let c = coefficients;
        let mut d_mo = [
            DMatrix::zeros(n_basis, n_basis),
            DMatrix::zeros(n_basis, n_basis),
            DMatrix::zeros(n_basis, n_basis),
        ];
        for (component, dipole) in dips.iter().enumerate() {
            d_mo[component] = c.transpose() * dipole * c;
        }
        for a in 0..n_occ {
            for b in n_occ..n_basis {
                let delta = energies[b] - energies[a];
                if delta.abs() < 1e-12 {
                    continue;
                }
                for i in 0..3 {
                    for j in 0..3 {
                        // α = -∂²E/∂F²; the second-order energy is -Σ|F·μ_ab|²/Δ,
                        // hence the factor 2 (validated in F105 by finite differences).
                        tensor[i][j] += 2.0 * d_mo[i][(a, b)] * d_mo[j][(b, a)] / delta;
                    }
                }
            }
        }
    }
    for row in &mut tensor {
        for value in row {
            *value *= BOHR3_TO_ANGSTROM3;
        }
    }
    let isotropic = (tensor[0][0] + tensor[1][1] + tensor[2][2]) / 3.0;
    let anisotropy = (0.5
        * ((tensor[0][0] - tensor[1][1]).powi(2)
            + (tensor[1][1] - tensor[2][2]).powi(2)
            + (tensor[2][2] - tensor[0][0]).powi(2))
        + 3.0 * (tensor[0][1].powi(2) + tensor[0][2].powi(2) + tensor[1][2].powi(2)))
    .sqrt();
    Ok(Polarizability {
        tensor,
        isotropic,
        anisotropy,
    })
}

/// Compute coupled-perturbed (finite-field) HF/STO-3G polarizability tensor.
///
/// Evaluates the electric dipole response `α_ij = ∂μ_i / ∂F_j` by solving
/// self-consistent UHF with core-Hamiltonian electric-field perturbations
/// `ΔH = ±F · r_j` (`F = 1e-4 a.u.`) and central finite differences.
pub fn compute_polarizability_coupled(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
) -> Result<Polarizability, SciFormError> {
    crate::validation::validate_molecular_geometry(elements, positions_angstrom)?;
    let mol_sys =
        crate::scf::types::MolecularSystem::try_from_angstrom(elements, positions_angstrom, 0, 1)?;
    let basis = BasisSet::sto3g(&mol_sys.atomic_numbers, &mol_sys.positions_bohr);
    let dips = dipole_matrices(&basis, [0.0, 0.0, 0.0]);
    let config = crate::scf::uhf::UhfConfig {
        energy_threshold: 1e-10,
        density_threshold: 1e-9,
        ..crate::scf::uhf::UhfConfig::default()
    };
    let field = 1e-4_f64;
    let mut tensor = [[0.0_f64; 3]; 3];

    for j in 0..3 {
        let dh_plus = dips[j].scale(field);
        let dh_minus = dips[j].scale(-field);
        let scf_plus =
            crate::scf::uhf::run_uhf_with_hcore_perturbation(&mol_sys, &config, Some(&dh_plus))
                .map_err(SciFormError::from)?;
        let scf_minus =
            crate::scf::uhf::run_uhf_with_hcore_perturbation(&mol_sys, &config, Some(&dh_minus))
                .map_err(SciFormError::from)?;
        if !scf_plus.converged || !scf_minus.converged {
            return Err(SciFormError::numerical(
                "coupled finite-field UHF did not converge",
            ));
        }
        for i in 0..3 {
            let mu_plus = -(&scf_plus.total_density * &dips[i]).trace();
            let mu_minus = -(&scf_minus.total_density * &dips[i]).trace();
            tensor[i][j] = (mu_plus - mu_minus) / (2.0 * field) * BOHR3_TO_ANGSTROM3;
        }
    }

    for i in 0..3 {
        for j in (i + 1)..3 {
            let avg = 0.5 * (tensor[i][j] + tensor[j][i]);
            tensor[i][j] = avg;
            tensor[j][i] = avg;
        }
    }

    let isotropic = (tensor[0][0] + tensor[1][1] + tensor[2][2]) / 3.0;
    let anisotropy = (0.5
        * ((tensor[0][0] - tensor[1][1]).powi(2)
            + (tensor[1][1] - tensor[2][2]).powi(2)
            + (tensor[2][2] - tensor[0][0]).powi(2))
        + 3.0 * (tensor[0][1].powi(2) + tensor[0][2].powi(2) + tensor[1][2].powi(2)))
    .sqrt();
    Ok(Polarizability {
        tensor,
        isotropic,
        anisotropy,
    })
}

/// Compute Raman activities for the normal modes of a molecule.
///
/// The geometry is relaxed first. The modes are GFN2-xTB, or UFF for charged molecules and
/// for those that GFN2-xTB cannot treat; `notes` says which.
pub fn compute_raman_spectrum(
    smiles: &str,
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &RamanConfig,
) -> Result<RamanSpectrum, SciFormError> {
    if !config.step_angstrom.is_finite() || config.step_angstrom <= 0.0 {
        return Err(SciFormError::validation(
            "step_angstrom must be finite and > 0",
        ));
    }
    crate::validation::validate_molecular_geometry(elements, positions_angstrom)?;
    let (geometry, analysis) =
        crate::ir::vibrations::relaxed_normal_modes(smiles, elements, positions_angstrom)?;
    let masses: Vec<f64> = elements
        .iter()
        .map(|&z| crate::dynamics::atomic_mass_amu(z))
        .collect();
    if masses.iter().any(|mass| *mass <= 0.0) {
        return Err(SciFormError::unsupported(
            "Raman requires an atomic mass for every element",
        ));
    }
    let charge = crate::graph::Molecule::from_smiles(smiles)?
        .graph
        .node_weights()
        .map(|atom| i32::from(atom.formal_charge))
        .sum();
    let polarizability = polarizability_with_charge(elements, &geometry, charge)?;
    let n_atoms = elements.len();
    let mut modes = Vec::new();

    for (mode_index, mode) in analysis.modes.iter().enumerate() {
        if !mode.is_real || mode.frequency_cm1 <= 0.0 {
            continue;
        }
        let mut q = vec![0.0; n_atoms * 3];
        for atom in 0..n_atoms {
            let mass = masses[atom].sqrt();
            for axis in 0..3 {
                q[3 * atom + axis] = mode.displacement[3 * atom + axis] / mass;
            }
        }
        let norm = q.iter().map(|value| value * value).sum::<f64>().sqrt();
        if norm < 1e-12 {
            continue;
        }
        for value in &mut q {
            *value /= norm;
        }
        let plus = displaced(elements, &geometry, &q, config.step_angstrom)?;
        let minus = displaced(elements, &geometry, &q, -config.step_angstrom)?;
        let alpha_plus = polarizability_with_charge(elements, &plus, charge)?;
        let alpha_minus = polarizability_with_charge(elements, &minus, charge)?;
        // `q` was normalized in Cartesian space by `norm = 1/sqrt(mu_k)`, so
        // displacing by `±step_angstrom` along `q_hat` corresponds to `±dq`
        // in mass-weighted normal-mode coordinates Q_k.
        let dq = config.step_angstrom / norm;
        let two_dq = 2.0 * dq;
        let mut d_alpha = [[0.0_f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                d_alpha[i][j] = (alpha_plus.tensor[i][j] - alpha_minus.tensor[i][j]) / two_dq;
            }
        }
        let (alpha_prime, gamma_prime_sq) = placzek_invariants(&d_alpha);
        let activity = 45.0 * alpha_prime * alpha_prime + 7.0 * gamma_prime_sq;
        let denominator = 45.0 * alpha_prime * alpha_prime + 4.0 * gamma_prime_sq;
        let depolarization = if denominator > 1e-30 {
            3.0 * gamma_prime_sq / denominator
        } else {
            0.0
        };
        modes.push(RamanMode {
            mode_index,
            frequency_cm1: mode.frequency_cm1,
            activity,
            depolarization,
        });
    }

    Ok(RamanSpectrum {
        modes,
        polarizability,
        step_angstrom: config.step_angstrom,
        notes: vec![
            "Polarizability uses the uncoupled HF/STO-3G sum-over-states expression.".to_string(),
            analysis.notes[0].clone(),
            "Raman activities are finite differences along the normal modes.".to_string(),
            "VCD/ROA use separate screening models; this Raman path does not include magnetic response."
                .to_string(),
            "Relative activities are meaningful; absolute cross-sections are not calibrated."
                .to_string(),
        ],
    })
}

fn displaced(
    elements: &[u8],
    positions: &[[f64; 3]],
    q: &[f64],
    step: f64,
) -> Result<Vec<[f64; 3]>, SciFormError> {
    let mut result = positions.to_vec();
    for (atom, position) in result.iter_mut().enumerate() {
        for axis in 0..3 {
            position[axis] += step * q[3 * atom + axis];
        }
    }
    if !result
        .iter()
        .all(|position| position.iter().all(|v| v.is_finite()))
    {
        return Err(SciFormError::numerical(
            "normal-mode displacement produced a non-finite geometry",
        ));
    }
    let _ = elements;
    Ok(result)
}

/// Placzek invariants `(α', γ'²)` from the 3×3 polarizability derivative
/// tensor `∂α_ij / ∂Q_k`.
fn placzek_invariants(d: &[[f64; 3]; 3]) -> (f64, f64) {
    let alpha_prime = (d[0][0] + d[1][1] + d[2][2]) / 3.0;
    let gamma_prime_sq = 0.5
        * ((d[0][0] - d[1][1]).powi(2) + (d[1][1] - d[2][2]).powi(2) + (d[2][2] - d[0][0]).powi(2))
        + 3.0 * (d[0][1].powi(2) + d[0][2].powi(2) + d[1][2].powi(2));
    (alpha_prime, gamma_prime_sq)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_polarizability_is_symmetric_and_positive() {
        let water = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239_987, 0.927_297, 0.0],
        ];
        let result = compute_polarizability(&[8, 1, 1], &water).unwrap();
        assert!(result.isotropic > 0.0);
        for i in 0..3 {
            for j in 0..3 {
                assert!(
                    (result.tensor[i][j] - result.tensor[j][i]).abs() < 1e-10,
                    "tensor is not symmetric at ({i},{j})"
                );
            }
        }
        assert!(result.tensor[0][0] > 0.0);
    }

    #[test]
    fn water_raman_smoke() {
        let water = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239_987, 0.927_297, 0.0],
        ];
        let result =
            compute_raman_spectrum("O", &[8, 1, 1], &water, &RamanConfig::default()).unwrap();
        assert!(!result.modes.is_empty());
        assert_eq!(result.modes.len(), 3);
        for mode in &result.modes {
            assert!(mode.activity.is_finite() && mode.activity >= 0.0);
            assert!(
                mode.depolarization.is_finite()
                    && (0.0..=0.75 + 1e-12).contains(&mode.depolarization),
                "depolarization out of range: {}",
                mode.depolarization
            );
        }
    }

    #[test]
    fn placzek_invariants_capture_pure_anisotropic_mode() {
        let d = [[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
        let (alpha_prime, gamma_prime_sq) = placzek_invariants(&d);
        assert!(alpha_prime.abs() < 1e-15);
        assert!((gamma_prime_sq - 3.0).abs() < 1e-15);
        let activity = 45.0 * alpha_prime * alpha_prime + 7.0 * gamma_prime_sq;
        let depol =
            3.0 * gamma_prime_sq / (45.0 * alpha_prime * alpha_prime + 4.0 * gamma_prime_sq);
        assert!((activity - 21.0).abs() < 1e-12);
        assert!((depol - 0.75).abs() < 1e-12);
    }

    #[test]
    fn invalid_step_is_rejected() {
        let config = RamanConfig { step_angstrom: 0.0 };
        let water = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239_987, 0.927_297, 0.0],
        ];
        assert!(compute_raman_spectrum("O", &[8, 1, 1], &water, &config).is_err());
    }

    #[test]
    fn water_coupled_polarizability_is_symmetric_and_differs_from_uncoupled() {
        let water = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239_987, 0.927_297, 0.0],
        ];
        let uchf = compute_polarizability(&[8, 1, 1], &water).unwrap();
        let cphf = compute_polarizability_coupled(&[8, 1, 1], &water).unwrap();
        assert!(cphf.isotropic > 0.0);
        assert!((cphf.isotropic - uchf.isotropic).abs() > 1e-2);
        for i in 0..3 {
            for j in 0..3 {
                assert!((cphf.tensor[i][j] - cphf.tensor[j][i]).abs() < 1e-10);
            }
        }
    }
}
