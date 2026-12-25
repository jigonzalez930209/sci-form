//! CPM Electrochemical Surface — E10.2
//!
//! Scans the electrochemical potential μ to compute Q(μ), Ω(μ),
//! and capacitance C(μ) = ∂Q/∂μ curves.

use super::grand_potential::{charges_at, compute_cpm_charges_checked, CpmConfig, CpmResult};

/// Electrochemical surface from a μ scan.
#[derive(Debug, Clone)]
pub struct CpmSurface {
    /// Applied potentials (eV).
    pub mu_values: Vec<f64>,
    /// Total charge at each μ, in units of elementary charge (e).
    pub total_charge: Vec<f64>,
    /// Grand potential at each μ (eV).
    pub free_energy: Vec<f64>,
    /// Quantum capacitance ∂Q/∂μ at each μ (e/eV).
    pub capacitance: Vec<f64>,
    /// All converged.
    pub all_converged: bool,
}

/// Validate a CPM surface scan before evaluating it.
///
/// The bare [`compute_cpm_surface`] keeps its historical infallible
/// signature; this checker rejects a degenerate potential window, a bad grid,
/// an invalid dielectric and unsupported/empty geometries.
pub fn validate_cpm_surface_params(
    mu_min: f64,
    mu_max: f64,
    n_points: usize,
    dielectric: f64,
) -> Result<(), String> {
    if !mu_min.is_finite() || !mu_max.is_finite() {
        return Err(format!(
            "mu window must be finite (got mu_min={mu_min}, mu_max={mu_max})"
        ));
    }
    if mu_max <= mu_min {
        return Err(format!(
            "mu_max ({mu_max}) must be greater than mu_min ({mu_min})"
        ));
    }
    if n_points < 2 {
        return Err(format!("n_points must be >= 2 (got {n_points})"));
    }
    if !dielectric.is_finite() || dielectric < 1.0 {
        return Err(format!(
            "dielectric must be finite and >= 1 (1 = vacuum); got {dielectric}"
        ));
    }
    Ok(())
}

/// Checked CPM surface scan; see [`validate_cpm_surface_params`].
pub fn compute_cpm_surface_checked(
    elements: &[u8],
    positions: &[[f64; 3]],
    mu_min: f64,
    mu_max: f64,
    n_points: usize,
    dielectric: f64,
) -> Result<CpmSurface, String> {
    validate_cpm_surface_params(mu_min, mu_max, n_points, dielectric)?;
    // Validate the geometry, element coverage and per-point configuration
    // once; every later point differs only in its finite, in-window mu.
    let first = CpmConfig {
        mu_ev: mu_min,
        dielectric,
        ..Default::default()
    };
    compute_cpm_charges_checked(elements, positions, &first)?;
    Ok(compute_cpm_surface(
        elements, positions, mu_min, mu_max, n_points, dielectric,
    ))
}

/// Potential window on the absolute scale, in rising order. A window with no
/// positive potential is in energies of the electron (−5.5 to −3.5 eV was the
/// default up to 3.4.0): see [`CpmConfig::with_absolute_potential`].
pub(super) fn absolute_window(mu_min: f64, mu_max: f64) -> (f64, f64) {
    if mu_min < 0.0 && mu_max <= 0.0 {
        (-mu_max, -mu_min)
    } else {
        (mu_min, mu_max)
    }
}

/// Compute electrochemical surface by scanning μ.
///
/// `mu_values` in the result are on the absolute scale, also when the window is
/// given as energies of the electron.
pub fn compute_cpm_surface(
    elements: &[u8],
    positions: &[[f64; 3]],
    mu_min: f64,
    mu_max: f64,
    n_points: usize,
    dielectric: f64,
) -> CpmSurface {
    let (mu_min, mu_max) = absolute_window(mu_min, mu_max);
    scan(mu_min, mu_max, n_points, |mu_ev| {
        let config = CpmConfig {
            mu_ev,
            dielectric,
            ..Default::default()
        };
        charges_at(elements, positions, &config)
    })
}

/// Tabulate Q, Ω and C = ∂Q/∂μ from the charges at each potential.
pub(super) fn scan(
    mu_min: f64,
    mu_max: f64,
    n_points: usize,
    charges_at: impl Fn(f64) -> CpmResult,
) -> CpmSurface {
    let n_points = n_points.max(2);
    let step = (mu_max - mu_min) / (n_points - 1) as f64;

    let mut mu_values = Vec::with_capacity(n_points);
    let mut total_charge = Vec::with_capacity(n_points);
    let mut free_energy = Vec::with_capacity(n_points);
    let mut all_converged = true;

    for i in 0..n_points {
        let mu = mu_min + i as f64 * step;
        let result = charges_at(mu);
        mu_values.push(mu);
        total_charge.push(result.total_charge);
        free_energy.push(result.grand_potential);
        if !result.converged {
            all_converged = false;
        }
    }

    // Compute capacitance via finite differences: C = ΔQ/Δμ
    let mut capacitance = Vec::with_capacity(n_points);
    for i in 0..n_points {
        let c = if i == 0 {
            (total_charge[1] - total_charge[0]) / (mu_values[1] - mu_values[0])
        } else if i == n_points - 1 {
            (total_charge[i] - total_charge[i - 1]) / (mu_values[i] - mu_values[i - 1])
        } else {
            (total_charge[i + 1] - total_charge[i - 1]) / (mu_values[i + 1] - mu_values[i - 1])
        };
        capacitance.push(c);
    }

    CpmSurface {
        mu_values,
        total_charge,
        free_energy,
        capacitance,
        all_converged,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_surface_params_are_validated() {
        assert!(validate_cpm_surface_params(3.5, 5.5, 10, 78.5).is_ok());
        for (min, max, points, dielectric) in [
            (f64::NAN, 5.5, 10, 78.5),
            (3.5, f64::INFINITY, 10, 78.5),
            (5.5, 3.5, 10, 78.5),
            (3.5, 3.5, 10, 78.5),
            (3.5, 5.5, 1, 78.5),
            (3.5, 5.5, 10, 0.5),
            (3.5, 5.5, 10, f64::NAN),
        ] {
            assert!(validate_cpm_surface_params(min, max, points, dielectric).is_err());
        }
    }

    #[test]
    fn test_surface_dimensions() {
        let elements = vec![6u8, 6, 1, 1, 1, 1];
        let pos = vec![
            [0.0, 0.0, 0.0],
            [1.5, 0.0, 0.0],
            [-0.5, 0.9, 0.0],
            [-0.5, -0.9, 0.0],
            [2.0, 0.9, 0.0],
            [2.0, -0.9, 0.0],
        ];

        let surface = compute_cpm_surface(&elements, &pos, 3.5, 5.5, 10, 78.5);
        assert_eq!(surface.mu_values.len(), 10);
        assert_eq!(surface.total_charge.len(), 10);
        assert_eq!(surface.capacitance.len(), 10);
    }

    #[test]
    fn test_charge_monotonic() {
        let elements = vec![6u8, 8, 1, 1];
        let pos = vec![
            [0.0, 0.0, 0.0],
            [1.2, 0.0, 0.0],
            [-0.5, 0.9, 0.0],
            [-0.5, -0.9, 0.0],
        ];

        let surface = compute_cpm_surface(&elements, &pos, 3.5, 5.5, 20, 78.5);

        // Q should generally increase with μ (a higher electrode potential takes electrons)
        let q_first = surface.total_charge.first().unwrap();
        let q_last = surface.total_charge.last().unwrap();
        assert!(
            q_last > q_first,
            "Q should increase with μ: first={}, last={}",
            q_first,
            q_last
        );
    }

    #[test]
    fn test_capacitance_positive() {
        let elements = vec![6u8, 6, 8];
        let pos = vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0], [3.0, 0.0, 0.0]];

        let surface = compute_cpm_surface(&elements, &pos, 3.5, 5.5, 15, 78.5);

        // Capacitance should be positive (∂Q/∂μ > 0)
        for &c in &surface.capacitance {
            assert!(
                c > 0.0 || c.abs() < 0.1,
                "Capacitance should be ~positive: {}",
                c
            );
        }
    }
}
