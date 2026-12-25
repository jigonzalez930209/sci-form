//! Constant potential for molecules: the neutral window of [`crate::cpm`]
//! taken from a PM3 calculation.
//!
//! By Koopmans' theorem the ionization potential is `−ε(HOMO)` and the
//! electron affinity `−ε(LUMO)`, which is what PM3 was parameterized for. They
//! are gas-phase values of the frozen molecule: the solvation of the ion, which
//! narrows the window, is not included. Use
//! [`crate::cpm::compute_cpm_charges_in_window`] with measured levels when you
//! have them.
//!
//! The window sets the total charge. How it is shared between atoms still comes
//! from the atomic parameters of CPM, which underestimate bond polarity: use
//! EEQ or a population analysis for the charges of the neutral molecule.

use crate::cpm::{
    compute_cpm_charges_in_window, compute_cpm_surface_in_window, CpmConfig, CpmResult, CpmSurface,
    NeutralWindow,
};

/// Neutral window of a molecule from its PM3 frontier levels.
///
/// # Errors
///
/// If PM3 has no parameters for an element or does not converge.
pub fn neutral_window(elements: &[u8], positions: &[[f64; 3]]) -> Result<NeutralWindow, String> {
    crate::validation::validate_molecular_geometry(elements, positions)?;
    let pm3 = crate::pm3::solve_pm3(elements, positions)?;
    if !pm3.converged {
        return Err("the PM3 levels of the neutral window did not converge".to_string());
    }
    Ok(NeutralWindow {
        affinity_ev: -pm3.lumo_energy,
        ionization_ev: -pm3.homo_energy,
    })
}

/// CPM charges of a molecule that is neutral between its PM3 frontier levels.
///
/// # Errors
///
/// As [`neutral_window`] and [`compute_cpm_charges_in_window`].
pub fn compute_cpm_charges_molecular(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &CpmConfig,
) -> Result<CpmResult, String> {
    let window = neutral_window(elements, positions)?;
    compute_cpm_charges_in_window(elements, positions, config, window)
}

/// Potential scan of [`compute_cpm_charges_molecular`].
///
/// # Errors
///
/// As [`neutral_window`] and [`compute_cpm_surface_in_window`].
pub fn compute_cpm_surface_molecular(
    elements: &[u8],
    positions: &[[f64; 3]],
    mu_min: f64,
    mu_max: f64,
    n_points: usize,
    dielectric: f64,
) -> Result<CpmSurface, String> {
    let window = neutral_window(elements, positions)?;
    compute_cpm_surface_in_window(
        elements, positions, mu_min, mu_max, n_points, dielectric, window,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn water_is_neutral_at_the_hydrogen_electrode() {
        let water = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let window = neutral_window(&[8, 1, 1], &water).unwrap();
        // Experiment: 12.6 eV, and no bound anion.
        assert!((window.ionization_ev - 12.6).abs() < 1.0, "{window:?}");
        assert!(window.affinity_ev < 0.0, "{window:?}");

        let config = CpmConfig::default();
        let r = compute_cpm_charges_molecular(&[8, 1, 1], &water, &config).unwrap();
        assert!(r.total_charge.abs() < 1e-9, "{}", r.total_charge);
        // The sign only: the Mulliken electronegativities of O and H differ by
        // 0.4 eV, so the model underestimates the polarity of the bond.
        assert!(r.charges[0] < 0.0, "{:?}", r.charges);

        let scan = compute_cpm_surface_molecular(&[8, 1, 1], &water, 3.5, 15.5, 25, 78.5).unwrap();
        assert!(scan.capacitance[0].abs() < 1e-9);
        assert!(*scan.total_charge.last().unwrap() > 0.1);
    }
}
