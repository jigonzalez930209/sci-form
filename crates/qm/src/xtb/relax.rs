//! GFN2-xTB energy minimum of a molecule or an ion.

use super::gradients::compute_xtb_gradient_charged;
use crate::materials::geometry_opt::{optimize_framework, FrameworkOptConfig};

/// Positions (Å) of the GFN2-xTB minimum next to `positions`, with every force under 1 meV/Å.
///
/// # Errors
///
/// When GFN2-xTB cannot treat the molecule or the geometry does not converge in 500 steps.
pub fn relax_gfn2(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<Vec<[f64; 3]>, String> {
    let energy_and_forces = |elements: &[u8], positions: &[[f64; 3]]| {
        let result = compute_xtb_gradient_charged(elements, positions, charge)?;
        let forces = result.gradients.iter().map(|g| g.map(|x| -x)).collect();
        Ok((result.energy, forces))
    };
    let config = FrameworkOptConfig {
        max_iter: 500,
        force_tol: 1e-3,
        energy_tol: 1e-10,
        ..FrameworkOptConfig::default()
    };
    let relaxed = optimize_framework(elements, positions, &energy_and_forces, &config)?;
    if !relaxed.converged {
        return Err("the geometry did not relax".to_string());
    }
    Ok(relaxed.positions)
}
