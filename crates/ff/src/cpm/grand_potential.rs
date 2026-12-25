//! CPM Grand Potential Framework — E10.1
//!
//! Computes equilibrium charges under an applied electrochemical potential μ
//! by minimizing the grand potential Ω = E_elec - μ·Q.
//!
//! This is the Constant Potential Method for electrochemistry, in the spirit
//! of LAMMPS `fix electrode/conp` (constant-potential electrodes with a
//! coupled charge equilibration) and of the grand-canonical charge
//! equilibration used in classical polarisable-force-field codes.
//!
//! # Units
//!
//! The applied potential μ is the absolute electrode potential times the
//! elementary charge, in **eV**: the energy gained per unit of *positive*
//! charge. It rises with the electrode potential, and the standard hydrogen
//! electrode is at **+4.44 eV**. It is the opposite of the energy of an
//! electron against the vacuum level (−4.44 eV for the SHE). The per-element
//! electronegativity χ and hardness η are in **eV**, the partial charges are
//! in **e** (elementary charge), the Coulomb coupling is that of two Gaussian
//! charges, `14.3996 eV·Å · erf(r_ij / s_ij) / (ε · r_ij)`, and the grand potential Ω and electrostatic
//! energy E_elec are in **eV**. Positions are in **Å**.

use crate::charges_eeq::eeqbc::erf_exact as erf;
use nalgebra::{DMatrix, DVector};
use serde::{Deserialize, Serialize};

/// e²/(4πε₀) in eV·Å.
const EV_ANGSTROM: f64 = 14.3996;

/// CPM configuration.
///
/// Controls the constant-potential charge equilibration: the applied
/// electrochemical potential, the solvent screening and the convergence
/// criteria. All quantities are in the units named by the fields (potential
/// in **eV**, charges in **e**, energies in **eV**).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CpmConfig {
    /// Absolute electrode potential in eV: 4.44 is the SHE, 5.44 is +1 V vs
    /// SHE. Typical electrochemistry is in [3.5, 5.5] eV. A negative value is
    /// read as the energy of the electron: −4.44 is the same as 4.44.
    pub mu_ev: f64,
    /// Solvent dielectric constant (dimensionless; affects charge screening).
    pub dielectric: f64,
    /// Must be at least 1. The equations are linear and solved directly, so
    /// it has no other effect.
    pub max_iter: usize,
    /// Convergence threshold for charge changes, in units of elementary
    /// charge (e).
    pub charge_tol: f64,
    /// Optional per-atom applied potential in eV (multi-electrode setups:
    /// plate A at +V/2, plate B at −V/2, as in LAMMPS `fix electrode/conp`
    /// with `couple`). Overrides `mu_ev` where present (must match natoms).
    #[serde(default)]
    pub mu_per_atom: Option<Vec<f64>>,
}

impl Default for CpmConfig {
    fn default() -> Self {
        Self {
            mu_ev: 4.44,      // SHE
            dielectric: 78.5, // water
            max_iter: 100,
            charge_tol: 1e-6,
            mu_per_atom: None,
        }
    }
}

impl CpmConfig {
    /// The same configuration with `mu_ev` on the absolute scale.
    ///
    /// Up to 3.4.0 the default was −4.44, the energy of the electron. No electrode
    /// is below 0 on the absolute scale, so a negative `mu_ev` is read as that
    /// energy and changes sign. `mu_per_atom` is used as given.
    pub fn with_absolute_potential(&self) -> Self {
        let mut config = self.clone();
        if config.mu_ev < 0.0 {
            config.mu_ev = -config.mu_ev;
        }
        config
    }
}

/// Result of CPM charge calculation.
#[derive(Debug, Clone)]
pub struct CpmResult {
    /// Equilibrium partial charges under potential μ, in units of elementary
    /// charge (e).
    pub charges: Vec<f64>,
    /// Total charge Q = Σ q_i (not necessarily zero!), in units of
    /// elementary charge (e).
    pub total_charge: f64,
    /// Grand potential Ω = E_elec - μ·Q (eV).
    pub grand_potential: f64,
    /// Electrostatic energy E_elec (eV).
    pub electrostatic_energy: f64,
    /// Applied potential on the absolute scale (eV).
    pub mu_ev: f64,
    /// Always 1: the equations are solved directly.
    pub iterations: usize,
    /// Whether converged.
    pub converged: bool,
}

/// `(Z, ionization potential, electron affinity)` of the free atoms, eV
/// (experimental values).
const ATOMIC_LEVELS: [(u8, f64, f64); 13] = [
    (1, 13.598, 0.754),
    (6, 11.260, 1.262),
    (7, 14.534, -0.07),
    (8, 13.618, 1.461),
    (9, 17.423, 3.401),
    (15, 10.487, 0.746),
    (16, 10.360, 2.077),
    (17, 12.968, 3.613),
    (26, 7.902, 0.153),
    (29, 7.726, 1.236),
    (30, 9.394, -0.49),
    (35, 11.814, 3.364),
    (53, 10.451, 3.059),
];

/// Ionization potential and electron affinity (eV); carbon when unknown.
fn atomic_levels(z: u8) -> (f64, f64) {
    ATOMIC_LEVELS
        .iter()
        .find(|level| level.0 == z)
        .map_or((11.260, 1.262), |level| (level.1, level.2))
}

/// Mulliken electronegativity `(IP + EA)/2` (eV).
pub fn chi_element(z: u8) -> f64 {
    let (ip, ea) = atomic_levels(z);
    0.5 * (ip + ea)
}

/// Hardness `IP − EA` (eV): the second derivative of the atomic energy with
/// the charge, `E(q) = χ q + ½ η q²`. Pearson's tables list half of it.
pub fn eta_element(z: u8) -> f64 {
    let (ip, ea) = atomic_levels(z);
    ip - ea
}

/// Coulomb energy (eV) of two unit charges `distance` Å apart in vacuum.
///
/// Every charge is a Gaussian whose self-energy is the hardness of its atom, so
/// the interaction tends to the hardness at zero distance and the matrix stays
/// positive definite. Point charges are not consistent with a finite hardness:
/// at a C–C bond they repel as much as two charges on the same atom.
pub fn gaussian_coulomb(hardness_a: f64, hardness_b: f64, distance: f64) -> f64 {
    // Self-energy of a Gaussian of width σ: e²/(√π σ).
    let width = |hardness: f64| EV_ANGSTROM / (std::f64::consts::PI.sqrt() * hardness);
    let spread = (2.0 * (width(hardness_a).powi(2) + width(hardness_b).powi(2))).sqrt();
    if distance < 1e-6 * spread {
        return EV_ANGSTROM * std::f64::consts::FRAC_2_SQRT_PI / spread;
    }
    EV_ANGSTROM * erf(distance / spread) / distance
}

/// Whether an element has CPM electronegativity/hardness parameters.
pub fn is_cpm_supported(z: u8) -> bool {
    ATOMIC_LEVELS.iter().any(|level| level.0 == z)
}

/// Checked CPM charge calculation for external surfaces.
///
/// # Errors
///
/// Rejects empty/mismatched/non-finite geometries, elements without CPM
/// parameters, a dielectric < 1, non-finite potentials, a non-positive
/// convergence tolerance, zero iterations and a malformed `mu_per_atom`.
pub fn compute_cpm_charges_checked(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &CpmConfig,
) -> Result<CpmResult, String> {
    crate::validation::validate_molecular_geometry(elements, positions)?;
    if let Some(&element) = elements.iter().find(|&&z| !is_cpm_supported(z)) {
        return Err(format!(
            "CPM parameters are not available for Z={element}; supported: H, C, N, O, F, P, S, Cl, Fe, Cu, Zn, Br, I"
        ));
    }
    if !config.dielectric.is_finite() || config.dielectric < 1.0 {
        return Err(format!(
            "dielectric must be finite and >= 1 (1 = vacuum); got {}",
            config.dielectric
        ));
    }
    if !config.mu_ev.is_finite() {
        return Err(format!("mu_ev must be finite; got {}", config.mu_ev));
    }
    if config.max_iter == 0 {
        return Err("max_iter must be >= 1".to_string());
    }
    if !config.charge_tol.is_finite() || config.charge_tol <= 0.0 {
        return Err(format!(
            "charge_tol must be finite and > 0; got {}",
            config.charge_tol
        ));
    }
    if let Some(mu) = &config.mu_per_atom {
        if mu.len() != elements.len() {
            return Err(format!(
                "mu_per_atom length {} != natoms {}",
                mu.len(),
                elements.len()
            ));
        }
        if let Some(value) = mu.iter().find(|value| !value.is_finite()) {
            return Err(format!("mu_per_atom contains a non-finite value: {value}"));
        }
    }
    Ok(compute_cpm_charges(elements, positions, config))
}

/// Compute CPM-equilibrated charges under applied potential μ.
///
/// The grand potential is: Ω({q}, μ) = Σ χ_i·q_i + ½·Σ η_i·q_i² + Σ_{i<j} q_i·J_ij·q_j - μ·Σ q_i
/// Minimizing w.r.t. each q_i (no neutrality constraint):
///   ∂Ω/∂q_i = χ_i + η_i·q_i + Σ_{j≠i} J_ij·q_j - μ = 0
///   → q_i = (μ - χ_i - Σ_{j≠i} J_ij·q_j) / η_i
pub fn compute_cpm_charges(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &CpmConfig,
) -> CpmResult {
    charges_at(elements, positions, &config.with_absolute_potential())
}

/// [`compute_cpm_charges`] with `mu_ev` used as given, whatever its sign.
pub(super) fn charges_at(elements: &[u8], positions: &[[f64; 3]], config: &CpmConfig) -> CpmResult {
    let chi: Vec<f64> = elements.iter().map(|&z| chi_element(z)).collect();
    let eta: Vec<f64> = elements.iter().map(|&z| eta_element(z)).collect();
    compute_cpm_charges_with_parameters(&chi, &eta, positions, config)
}

/// [`compute_cpm_charges`] with an explicit electronegativity and hardness
/// (eV) for each atom, for elements outside the table or for a fitted
/// electrode model. `mu_ev` is used as given, whatever its sign.
///
/// LAMMPS `fix electrode/conp` with exponent `η_L` (Å⁻¹) is
/// `hardness = 14.3996 · η_L · √(2/π)` and a uniform `chi`.
pub fn compute_cpm_charges_with_parameters(
    chi: &[f64],
    eta: &[f64],
    positions: &[[f64; 3]],
    config: &CpmConfig,
) -> CpmResult {
    // Tolerate a short coordinate array: atoms without a coordinate are
    // left out instead of panicking.
    let n = chi.len().min(eta.len()).min(positions.len());
    let coupling = DMatrix::from_fn(n, n, |i, j| {
        if i == j {
            return 0.0;
        }
        let r2: f64 = (0..3)
            .map(|k| (positions[i][k] - positions[j][k]).powi(2))
            .sum();
        gaussian_coulomb(eta[i], eta[j], r2.sqrt()) / config.dielectric
    });
    equilibrate(&chi[..n], &eta[..n], &coupling, config)
}

/// Charges at constant potential for a given coupling matrix (eV per e², zero
/// diagonal, already screened by the dielectric).
///
/// The equations are linear, `(diag(η) + J) q = μ − χ`, and are solved
/// directly, as LAMMPS `electrode/conp` does: a fixed-point iteration diverges
/// for conducting systems of the size of an electrode.
///
/// # Panics
///
/// If `mu_per_atom` or `coupling` do not match the number of atoms.
pub fn equilibrate(
    chi: &[f64],
    eta: &[f64],
    coupling: &DMatrix<f64>,
    config: &CpmConfig,
) -> CpmResult {
    let n = chi.len();
    // (μ_i = mu_ev, or mu_per_atom[i] for multi-electrode setups).
    let mu = match &config.mu_per_atom {
        Some(v) => {
            assert!(v.len() == n, "mu_per_atom length {} != natoms {n}", v.len());
            DVector::from_column_slice(v)
        }
        None => DVector::from_element(n, config.mu_ev),
    };
    let chi = DVector::from_column_slice(chi);
    let matrix = coupling + DMatrix::from_diagonal(&DVector::from_column_slice(eta));
    let rhs = &mu - &chi;
    // Two atoms at one point make the matrix singular: zero charges, and the
    // residual reports it as not converged.
    let q = matrix
        .clone()
        .lu()
        .solve(&rhs)
        .unwrap_or_else(|| DVector::zeros(n));
    let response = &matrix * &q;
    let residual = (&response - &rhs).amax();
    let electrostatic_energy = chi.dot(&q) + 0.5 * q.dot(&response);

    CpmResult {
        total_charge: q.sum(),
        grand_potential: electrostatic_energy - mu.dot(&q),
        electrostatic_energy,
        mu_ev: config.mu_ev,
        iterations: 1,
        converged: residual < config.charge_tol * n.max(1) as f64 * 10.0,
        charges: q.iter().copied().collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water() -> (Vec<u8>, Vec<[f64; 3]>) {
        (
            vec![8, 1, 1],
            vec![[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
        )
    }

    #[test]
    fn test_cpm_converges() {
        let (el, pos) = water();
        let result = compute_cpm_charges(&el, &pos, &CpmConfig::default());
        assert!(result.converged, "CPM should converge");
    }

    #[test]
    fn test_cpm_charge_response_to_potential() {
        let (el, pos) = water();
        let r1 = compute_cpm_charges(
            &el,
            &pos,
            &CpmConfig {
                mu_ev: 5.0,
                ..Default::default()
            },
        );
        let r2 = compute_cpm_charges(
            &el,
            &pos,
            &CpmConfig {
                mu_ev: 4.0,
                ..Default::default()
            },
        );
        // A higher electrode potential takes electrons: more positive charge.
        assert!(
            r1.total_charge > r2.total_charge,
            "Q must rise with μ: Q(5)={}, Q(4)={}",
            r1.total_charge,
            r2.total_charge
        );
    }

    #[test]
    fn a_metal_is_neutral_near_its_work_function() {
        // The default was −4.44 eV up to 3.4.0: copper took −2.7 electrons.
        let she = CpmConfig::default();
        assert_eq!(she.mu_ev, 4.44);
        let q = compute_cpm_charges(&[29], &[[0.0; 3]], &she).total_charge;
        assert!(q.abs() < 0.05, "copper at the SHE potential: {q}");
    }

    #[test]
    fn atomic_parameters_follow_the_atomic_levels() {
        // Up to 3.4.0 the hardness was half of IP − EA, oxygen carried the
        // electronegativity of chlorine and nitrogen a hardness of 5.7 eV.
        for (z, chi, half_eta) in [(1, 7.18, 6.42), (8, 7.54, 6.08), (29, 4.48, 3.25)] {
            assert!((chi_element(z) - chi).abs() < 0.01);
            assert!((0.5 * eta_element(z) - half_eta).abs() < 0.01);
        }
    }

    #[test]
    fn coulomb_goes_from_the_hardness_to_the_point_charge() {
        assert!((gaussian_coulomb(10.0, 10.0, 0.0) - 10.0).abs() < 1e-9);
        assert!((gaussian_coulomb(10.0, 10.0, 1e-4) - 10.0).abs() < 1e-6);
        assert!((gaussian_coulomb(10.0, 13.0, 9.0) - 14.3996 / 9.0).abs() < 1e-9);
    }

    #[test]
    fn a_negative_potential_is_the_energy_of_the_electron() {
        let (el, pos) = water();
        let old = CpmConfig {
            mu_ev: -4.44,
            ..Default::default()
        };
        let expected = compute_cpm_charges(&el, &pos, &CpmConfig::default());
        let result = compute_cpm_charges_checked(&el, &pos, &old).unwrap();
        assert_eq!(result.charges, expected.charges);
        assert_eq!(result.grand_potential, expected.grand_potential);
        assert_eq!(result.mu_ev, 4.44);
    }

    #[test]
    fn test_cpm_grand_potential_finite() {
        let (el, pos) = water();
        let result = compute_cpm_charges(&el, &pos, &CpmConfig::default());
        assert!(result.grand_potential.is_finite());
        assert!(result.electrostatic_energy.is_finite());
    }
}
