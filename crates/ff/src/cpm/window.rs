//! Constant potential for a molecule with a gap.
//!
//! The CPM parabola `E(Q) = μ_n Q + ½ Q²/C` has one slope at `Q = 0`, as a
//! metal has: any potential other than `μ_n` moves charge. The energy of a
//! molecule has two, `EA` to add an electron and `IP` to remove one, and
//! between them the molecule stays neutral. [`NeutralWindow`] holds both and
//! the functions here open the parabola at `Q = 0` by that gap:
//!
//! ```text
//! E(Q) = IP·Q + ½ Q²/C   (Q > 0)        Q(μ) = C (μ − IP)   μ > IP
//! E(Q) = EA·Q + ½ Q²/C   (Q < 0)        Q(μ) = 0            EA ≤ μ ≤ IP
//!                                       Q(μ) = C (μ − EA)   μ < EA
//! ```
//!
//! The levels are on the scale of `mu_ev` (vacuum = 0, SHE = 4.44 eV). A window
//! of zero width at `μ_n` is the metallic model.

use serde::{Deserialize, Serialize};

use super::grand_potential::{charges_at, compute_cpm_charges_checked, CpmConfig, CpmResult};
use super::surface::{absolute_window, scan, validate_cpm_surface_params, CpmSurface};

/// Potentials between which a molecule exchanges no electrons (eV).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct NeutralWindow {
    /// Electron affinity: below it the molecule takes electrons. Negative for
    /// a molecule that does not bind an extra electron.
    pub affinity_ev: f64,
    /// Ionization potential: above it the molecule loses electrons.
    pub ionization_ev: f64,
}

impl NeutralWindow {
    fn validate(&self) -> Result<(), String> {
        if !self.affinity_ev.is_finite()
            || !self.ionization_ev.is_finite()
            || self.affinity_ev > self.ionization_ev
        {
            return Err(format!(
                "the neutral window needs finite affinity <= ionization; got {} and {}",
                self.affinity_ev, self.ionization_ev
            ));
        }
        Ok(())
    }
}

/// CPM charges of a molecule that is neutral inside `window`.
///
/// # Errors
///
/// As [`compute_cpm_charges_checked`], and for an invalid window or a
/// `mu_per_atom` (one molecule sees one potential).
pub fn compute_cpm_charges_in_window(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &CpmConfig,
    window: NeutralWindow,
) -> Result<CpmResult, String> {
    window.validate()?;
    if config.mu_per_atom.is_some() {
        return Err("a neutral window needs one potential, not mu_per_atom".to_string());
    }
    compute_cpm_charges_checked(elements, positions, config)?;
    let config = config.with_absolute_potential();
    Ok(charges_in_window(elements, positions, &config, window))
}

fn charges_in_window(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &CpmConfig,
    window: NeutralWindow,
) -> CpmResult {
    let at = |mu_ev: f64| {
        let config = CpmConfig {
            mu_ev,
            ..config.clone()
        };
        charges_at(elements, positions, &config)
    };
    // Q is linear in μ: two points give the potential of the neutral molecule.
    let (q0, q1) = (at(0.0).total_charge, at(1.0).total_charge);
    let neutral = -q0 / (q1 - q0);
    let edge = config.mu_ev.clamp(window.affinity_ev, window.ionization_ev);

    let mut result = at(neutral + config.mu_ev - edge);
    result.electrostatic_energy += (edge - neutral) * result.total_charge;
    result.mu_ev = config.mu_ev;
    result.grand_potential = result.electrostatic_energy - config.mu_ev * result.total_charge;
    result
}

/// Scan of [`compute_cpm_charges_in_window`] over the potential.
///
/// # Errors
///
/// As [`super::surface::compute_cpm_surface_checked`], and for an invalid
/// window.
#[allow(clippy::too_many_arguments)]
pub fn compute_cpm_surface_in_window(
    elements: &[u8],
    positions: &[[f64; 3]],
    mu_min: f64,
    mu_max: f64,
    n_points: usize,
    dielectric: f64,
    window: NeutralWindow,
) -> Result<CpmSurface, String> {
    validate_cpm_surface_params(mu_min, mu_max, n_points, dielectric)?;
    let (mu_min, mu_max) = absolute_window(mu_min, mu_max);
    let config = |mu_ev: f64| CpmConfig {
        mu_ev,
        dielectric,
        ..Default::default()
    };
    compute_cpm_charges_in_window(elements, positions, &config(mu_min), window)?;
    Ok(scan(mu_min, mu_max, n_points, |mu| {
        charges_in_window(elements, positions, &config(mu), window)
    }))
}

#[cfg(test)]
mod tests {
    use super::super::grand_potential::compute_cpm_charges;
    use super::*;

    const WATER: [[f64; 3]; 3] = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    const GAP: NeutralWindow = NeutralWindow {
        affinity_ev: -4.0,
        ionization_ev: 6.0,
    };

    fn at(mu_ev: f64, window: NeutralWindow) -> CpmResult {
        let config = CpmConfig {
            mu_ev,
            ..Default::default()
        };
        compute_cpm_charges_in_window(&[8, 1, 1], &WATER, &config, window).unwrap()
    }

    #[test]
    fn a_molecule_is_neutral_and_polar_inside_its_window() {
        for mu in [0.0, 3.5, 4.44, 5.9] {
            let r = at(mu, GAP);
            assert!(r.total_charge.abs() < 1e-9, "{mu}: {}", r.total_charge);
            assert!(r.charges[0] < 0.0 && r.charges[1] > 0.0);
        }
        assert!(at(6.5, GAP).total_charge > 0.05);
        let donor = NeutralWindow {
            affinity_ev: 5.0,
            ionization_ev: 9.0,
        };
        assert!(at(4.44, donor).total_charge < -0.05);
    }

    #[test]
    fn the_charge_is_the_derivative_of_the_grand_potential() {
        for mu in [4.0, 6.4, 8.0] {
            let slope =
                (at(mu + 1e-3, GAP).grand_potential - at(mu - 1e-3, GAP).grand_potential) / 2e-3;
            assert!((slope + at(mu, GAP).total_charge).abs() < 1e-6, "{mu}");
        }
        // Continuous where the molecule starts to lose electrons.
        let step = at(6.0 + 1e-6, GAP).grand_potential - at(6.0 - 1e-6, GAP).grand_potential;
        assert!(step.abs() < 1e-5);
    }

    #[test]
    fn a_closed_window_is_the_metallic_model() {
        let config = CpmConfig::default();
        let metal = compute_cpm_charges(&[8, 1, 1], &WATER, &config);
        let q = |mu_ev: f64| {
            let config = CpmConfig {
                mu_ev,
                ..Default::default()
            };
            compute_cpm_charges(&[8, 1, 1], &WATER, &config).total_charge
        };
        let neutral = -q(0.0) / (q(1.0) - q(0.0));
        let closed = at(
            config.mu_ev,
            NeutralWindow {
                affinity_ev: neutral,
                ionization_ev: neutral,
            },
        );
        assert!((closed.total_charge - metal.total_charge).abs() < 1e-9);
        assert!((closed.grand_potential - metal.grand_potential).abs() < 1e-9);
    }

    #[test]
    fn a_window_of_electron_energies_is_the_same_scan() {
        let scan = |min: f64, max: f64| {
            compute_cpm_surface_in_window(&[8, 1, 1], &WATER, min, max, 5, 78.5, GAP).unwrap()
        };
        let (old, new) = (scan(-8.0, -4.0), scan(4.0, 8.0));
        assert_eq!(old.mu_values, new.mu_values);
        assert_eq!(old.total_charge, new.total_charge);
        assert!(*old.total_charge.last().unwrap() > 0.0);
        let metal = |min: f64, max: f64| {
            super::super::compute_cpm_surface_checked(&[8, 1, 1], &WATER, min, max, 5, 78.5)
                .unwrap()
        };
        assert_eq!(metal(-5.5, -3.5).total_charge, metal(3.5, 5.5).total_charge);
        assert_eq!(metal(-1.0, 3.0).mu_values[0], -1.0);
    }

    #[test]
    fn invalid_windows_are_rejected() {
        for (affinity_ev, ionization_ev) in [(2.0, 1.0), (f64::NAN, 1.0), (0.0, f64::INFINITY)] {
            let window = NeutralWindow {
                affinity_ev,
                ionization_ev,
            };
            let config = CpmConfig::default();
            assert!(compute_cpm_charges_in_window(&[8, 1, 1], &WATER, &config, window).is_err());
        }
    }
}
