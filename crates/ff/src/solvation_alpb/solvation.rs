//! ALPB Solvation Energy — Core
//!
//! Generalized Born electrostatic solvation with ALPB correction
//! and non-polar SASA contribution.
//!
//! ## Units
//! - Positions and Born radii: Ångström (Å)
//! - Charges: elementary charges (e)
//! - Energies (result): kcal/mol
//! - Surface tension: kcal/(mol·Å²)
//! - Coulomb constant: 332.063 kcal·Å/e² = e²·Nₐ/(4πε₀)

use super::born::{compute_born_radii_with, gb_kernel, BornRadiiSet};
use serde::{Deserialize, Serialize};

/// Configuration for ALPB solvation.
///
/// Default: water (`ε = 78.5`), standard probe radius (1.4 Å),
/// surface tension 0.005 kcal/(mol·Å²).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlpbConfig {
    /// Solvent dielectric constant (dimensionless; water is 78.5).
    pub solvent_dielectric: f64,
    /// Probe radius for SASA (Å).
    pub probe_radius: f64,
    /// Surface tension for non-polar term (kcal/(mol·Å²)).
    pub surface_tension: f64,
}

impl Default for AlpbConfig {
    fn default() -> Self {
        Self {
            solvent_dielectric: 78.5,
            probe_radius: 1.4,
            surface_tension: 0.005,
        }
    }
}

/// Result of ALPB solvation calculation.
///
/// Energies are in kcal/mol. Born radii are in Å.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlpbResult {
    /// Electrostatic solvation energy (kcal/mol).
    pub electrostatic_energy: f64,
    /// Non-polar solvation energy (kcal/mol).
    pub nonpolar_energy: f64,
    /// Total solvation energy (kcal/mol).
    pub total_energy: f64,
    /// Born radii (Å).
    pub born_radii: Vec<f64>,
    /// ALPB correction factor (dimensionless; Klamt's charge-penetration
    /// correction).
    pub alpb_factor: f64,
}

/// Compute ALPB solvation energy.
///
/// ALPB applies a Klamt correction to standard GB:
/// E_ALPB = E_GB · (ε-1)/(ε + A·x)  where A = 0.571412
///
/// # Errors
///
/// Returns `Err` when:
///
/// * the geometry is invalid (mismatched lengths, empty system, non-finite
///   coordinates),
/// * the charge vector does not have one finite charge per atom,
/// * `config.solvent_dielectric` is non-finite or below 1.0 (`ε = 0` used to
///   divide by zero and return a `NaN` energy),
/// * `config.probe_radius` is negative or non-finite,
/// * `config.surface_tension` is not finite.
pub fn compute_alpb_solvation(
    elements: &[u8],
    positions: &[[f64; 3]],
    charges: &[f64],
    config: &AlpbConfig,
) -> Result<AlpbResult, String> {
    compute_alpb_solvation_with_radii(elements, positions, charges, config, BornRadiiSet::Obc2)
}

/// [`compute_alpb_solvation`] with an explicit Born radii convention:
/// [`BornRadiiSet::Cosmo`] follows tblite/xtb, [`BornRadiiSet::Obc2`] (what
/// [`compute_alpb_solvation`] uses) follows OpenMM.
///
/// # Errors
///
/// As [`compute_alpb_solvation`].
pub fn compute_alpb_solvation_with_radii(
    elements: &[u8],
    positions: &[[f64; 3]],
    charges: &[f64],
    config: &AlpbConfig,
    radii: BornRadiiSet,
) -> Result<AlpbResult, String> {
    crate::validation::validate_molecular_geometry(elements, positions)?;
    crate::validation::validate_charges(elements.len(), charges)?;
    crate::validation::validate_dielectric("solvent_dielectric", config.solvent_dielectric)?;
    crate::validation::validate_probe_radius(config.probe_radius)?;
    if !config.surface_tension.is_finite() || config.surface_tension < 0.0 {
        return Err(format!(
            "surface_tension must be finite and >= 0 (got {})",
            config.surface_tension
        ));
    }
    let n = elements.len();
    let born = compute_born_radii_with(elements, positions, config.probe_radius, radii)?;

    let eps = config.solvent_dielectric;
    let beta = 1.0 / eps;

    let mut gb_raw = 0.0;
    for i in 0..n {
        for j in i..n {
            let dx = positions[i][0] - positions[j][0];
            let dy = positions[i][1] - positions[j][1];
            let dz = positions[i][2] - positions[j][2];
            let r_ij = (dx * dx + dy * dy + dz * dz).sqrt();

            let f = gb_kernel(r_ij, born.radii[i], born.radii[j]);
            let factor = if i == j { 1.0 } else { 2.0 };
            gb_raw += factor * charges[i] * charges[j] / f;
        }
    }

    // Sigalov–Fenley–Onufriev (2005) ALPB:
    // ΔG_el = -0.5 * (1 - β) / (1 + α·β) * (Σ_{ij} q_i q_j / f_GB + (α·β / A) * Q_tot²)
    let alpha = 0.571412;
    let alpb_factor = if (eps - 1.0).abs() < 1e-12 {
        0.0
    } else {
        1.0 / (1.0 + alpha * beta)
    };
    let q_tot: f64 = charges.iter().sum();
    let mut com = [0.0f64; 3];
    let mut total_mass = 0.0f64;
    for (i, &z) in elements.iter().enumerate() {
        let m = (z as f64).max(1.0);
        total_mass += m;
        com[0] += m * positions[i][0];
        com[1] += m * positions[i][1];
        com[2] += m * positions[i][2];
    }
    com[0] /= total_mass;
    com[1] /= total_mass;
    com[2] /= total_mass;
    let rg_sq: f64 = elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let m = (z as f64).max(1.0);
            let dx = positions[i][0] - com[0];
            let dy = positions[i][1] - com[1];
            let dz = positions[i][2] - com[2];
            m * (dx * dx + dy * dy + dz * dz)
        })
        .sum::<f64>()
        / total_mass;
    let mean_born = born.radii.iter().sum::<f64>() / n as f64;
    let a_size = ((5.0 / 3.0) * rg_sq).sqrt().max(mean_born).max(1.0);

    let e_alpb =
        -0.5 * (1.0 - beta) * alpb_factor * (gb_raw + (alpha * beta / a_size) * q_tot * q_tot);

    // Coulomb constant in kcal·Å/e²: e²·Nₐ / (4π ε₀) ≈ 332.06
    let coulomb_kcal_ang = 332.063;
    let e_electrostatic = e_alpb * coulomb_kcal_ang;

    // Non-polar SASA term — use the full Shrake-Rupley implementation
    let sasa_result =
        crate::surface::sasa::compute_sasa(elements, positions, Some(config.probe_radius), None);
    let sasa_total = sasa_result.total_sasa;

    let e_nonpolar = config.surface_tension * sasa_total;

    Ok(AlpbResult {
        electrostatic_energy: e_electrostatic,
        nonpolar_energy: e_nonpolar,
        total_energy: e_electrostatic + e_nonpolar,
        born_radii: born.radii,
        alpb_factor,
    })
}

#[cfg(test)]
mod tests {
    use super::super::born::compute_born_radii;
    use super::*;

    #[test]
    fn test_alpb_rejects_invalid_elements_and_surface_tension() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [-0.834, 0.417, 0.417];
        for z in [0u8, 119u8] {
            let mut broken = elements;
            broken[0] = z;
            assert!(
                compute_alpb_solvation(&broken, &positions, &charges, &AlpbConfig::default())
                    .is_err()
            );
        }
        for tension in [-0.005, f64::NAN] {
            let config = AlpbConfig {
                surface_tension: tension,
                ..Default::default()
            };
            assert!(compute_alpb_solvation(&elements, &positions, &charges, &config).is_err());
        }
        assert!(compute_born_radii(&[0], &[[0.0; 3]], 1.4).is_err());
    }

    #[test]
    fn test_alpb_nonpolar_term_uses_shared_sasa() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [-0.834, 0.417, 0.417];
        let config = AlpbConfig::default();
        let result =
            compute_alpb_solvation(&elements, &positions, &charges, &config).expect("valid input");
        // Same Shrake-Rupley implementation as `solvation::compute_nonpolar_solvation`.
        let shared = crate::surface::sasa::compute_sasa(
            &elements,
            &positions,
            Some(config.probe_radius),
            None,
        );
        let expected = config.surface_tension * shared.total_sasa;
        assert!((result.nonpolar_energy - expected).abs() < 1e-12);
    }

    #[test]
    fn test_alpb_water_in_water() {
        let elements = [8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [-0.834, 0.417, 0.417];
        let config = AlpbConfig::default();
        let result =
            compute_alpb_solvation(&elements, &positions, &charges, &config).expect("valid input");
        assert!(result.total_energy.is_finite());
        assert!(
            result.electrostatic_energy < 0.0 || result.electrostatic_energy.abs() < 1.0,
            "Electrostatic = {}",
            result.electrostatic_energy
        );
    }

    #[test]
    fn test_alpb_vacuum_dielectric() {
        let elements = [8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [-0.834, 0.417, 0.417];
        let config = AlpbConfig {
            solvent_dielectric: 1.0,
            ..Default::default()
        };
        let result =
            compute_alpb_solvation(&elements, &positions, &charges, &config).expect("valid input");
        assert!(
            result.electrostatic_energy.abs() < 1e-10,
            "Vacuum solvation should be 0: {}",
            result.electrostatic_energy
        );
    }

    #[test]
    fn test_alpb_nonpolar_positive() {
        let elements = [6, 1, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [0.63, 0.63, 0.63],
            [-0.63, -0.63, 0.63],
            [-0.63, 0.63, -0.63],
            [0.63, -0.63, -0.63],
        ];
        let charges = [0.0, 0.0, 0.0, 0.0, 0.0];
        let config = AlpbConfig::default();
        let result =
            compute_alpb_solvation(&elements, &positions, &charges, &config).expect("valid input");
        assert!(result.nonpolar_energy >= 0.0);
    }

    #[test]
    fn test_alpb_factor_bounded() {
        let elements = [8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [-0.834, 0.417, 0.417];
        let config = AlpbConfig::default();
        let result =
            compute_alpb_solvation(&elements, &positions, &charges, &config).expect("valid input");
        assert!(
            result.alpb_factor >= 0.0 && result.alpb_factor <= 1.0,
            "ALPB factor should be in [0,1]: {}",
            result.alpb_factor
        );
    }

    // ── C-H4 / C-M1 regression tests ────────────────────────────────────────

    #[test]
    fn c_h4_alpb_zero_dielectric_is_an_error_not_a_nan() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [-0.834, 0.417, 0.417];
        let config = AlpbConfig {
            solvent_dielectric: 0.0,
            ..Default::default()
        };
        let err = compute_alpb_solvation(&elements, &positions, &charges, &config)
            .expect_err("a dielectric constant of zero must be rejected");
        assert!(err.contains("solvent_dielectric"), "{}", err);
    }

    #[test]
    fn c_m1_alpb_short_charge_vector_is_an_error_not_a_panic() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let charges = [0.5];
        let config = AlpbConfig::default();
        let err = compute_alpb_solvation(&elements, &positions, &charges, &config)
            .expect_err("a short charge vector must be rejected");
        assert!(err.contains("charges has 1 values"), "{}", err);
    }

    #[test]
    fn alpb_monopole_ion_includes_alpha_beta_size_term() {
        let elements = [17u8];
        let positions = [[0.0, 0.0, 0.0]];
        let charges = [-1.0];
        let r_water = compute_alpb_solvation(
            &elements,
            &positions,
            &charges,
            &AlpbConfig {
                solvent_dielectric: 78.5,
                ..Default::default()
            },
        )
        .unwrap();
        let r_low = compute_alpb_solvation(
            &elements,
            &positions,
            &charges,
            &AlpbConfig {
                solvent_dielectric: 4.0,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(r_water.electrostatic_energy < r_low.electrostatic_energy);
        assert!(r_low.alpb_factor < r_water.alpb_factor);
    }
}
