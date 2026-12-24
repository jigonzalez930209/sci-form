//! EHT energy gradients for geometry optimization.
//!
//! Computes the gradient of the EHT geometry surface by central finite
//! differences of the ASED-MO energy: the occupied orbital energies plus a
//! screened repulsion between neutral atoms (see [`super::surface`]).

use serde::{Deserialize, Serialize};

use super::surface::surface_energy;

/// Result of EHT gradient calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EhtGradient {
    /// Gradient vectors per atom: [∂E/∂x, ∂E/∂y, ∂E/∂z] in eV/Å.
    pub gradients: Vec<[f64; 3]>,
    /// RMS gradient magnitude (eV/Å).
    pub rms_gradient: f64,
    /// Maximum gradient component (eV/Å).
    pub max_gradient: f64,
    /// Total energy (eV).
    pub energy: f64,
}

/// Result of EHT geometry optimization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EhtOptResult {
    /// Optimized atomic positions (Å).
    pub positions: Vec<[f64; 3]>,
    /// Final total energy (eV).
    pub energy: f64,
    /// Number of optimization steps taken.
    pub n_steps: usize,
    /// Whether the optimization converged.
    pub converged: bool,
    /// Final RMS gradient (eV/Å).
    pub rms_gradient: f64,
    /// Energy trajectory.
    pub energies: Vec<f64>,
}

/// Configuration for EHT geometry optimization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EhtOptConfig {
    /// Maximum number of optimization steps.
    pub max_steps: usize,
    /// RMS gradient convergence threshold (eV/Å).
    pub grad_threshold: f64,
    /// Energy convergence threshold (eV).
    pub energy_threshold: f64,
    /// Maximum BFGS step size (Å).
    pub step_size: f64,
}

impl EhtOptConfig {
    /// Validate the optimization settings.
    ///
    /// # Errors
    ///
    /// Rejects zero iterations, non-positive/non-finite thresholds and a
    /// non-positive/non-finite step size.
    pub fn validate(&self) -> Result<(), String> {
        if self.max_steps == 0 {
            return Err("max_steps must be >= 1".to_string());
        }
        if !self.grad_threshold.is_finite() || self.grad_threshold <= 0.0 {
            return Err(format!(
                "grad_threshold must be finite and > 0 eV/Å (got {})",
                self.grad_threshold
            ));
        }
        if !self.energy_threshold.is_finite() || self.energy_threshold <= 0.0 {
            return Err(format!(
                "energy_threshold must be finite and > 0 eV (got {})",
                self.energy_threshold
            ));
        }
        if !self.step_size.is_finite() || self.step_size <= 0.0 {
            return Err(format!(
                "step_size must be finite and > 0 Å (got {})",
                self.step_size
            ));
        }
        Ok(())
    }
}

impl Default for EhtOptConfig {
    fn default() -> Self {
        Self {
            max_steps: 200,
            grad_threshold: 0.01,
            energy_threshold: 1e-6,
            step_size: 0.2,
        }
    }
}

/// Compute the EHT nuclear gradient by central finite differences.
///
/// The gradient is the derivative of the EHT geometry-surface energy
///
///   E(R) = Σ_k n_k ε_k(R) + Σ_{i<j} E_rep(R_ij)
///
/// i.e. the occupied band energy plus the screened repulsion between neutral
/// atoms of the ASED-MO method, evaluated by
/// re-solving the EHT problem at `R ± δ` along each Cartesian component
/// with `δ = 1e-5` Å. The returned components are `∂E/∂R` in eV/Å (the
/// *gradient*, not the force: the force is its negative).
///
/// # Errors
///
/// Returns `Err` if any of the displaced EHT solves fails, e.g. because an
/// element has no Extended Hückel parameter set or the overlap matrix
/// could not be diagonalised. The underlying error string is propagated
/// unchanged.
///
/// # Example
///
/// ```
/// use sci_form_qm::eht::gradients::compute_eht_gradient;
///
/// fn main() -> Result<(), String> {
///     let gradient = compute_eht_gradient(&[8, 1, 1], &[[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]])?;
///     // Gradients are dE/dR in eV/Å.
///     println!("max |dE/dR| = {} eV/A", gradient.max_gradient);
///     Ok(())
/// }
/// ```
pub fn compute_eht_gradient(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<EhtGradient, String> {
    let delta = 1e-5; // Finite difference step in Å
    let n_atoms = elements.len();

    // Reference energy (band + screened repulsion).
    let e0 = surface_energy(elements, positions)?;

    let mut gradients = vec![[0.0f64; 3]; n_atoms];

    for atom in 0..n_atoms {
        for coord in 0..3 {
            let mut pos_plus = positions.to_vec();
            let mut pos_minus = positions.to_vec();
            pos_plus[atom][coord] += delta;
            pos_minus[atom][coord] -= delta;

            let e_plus = surface_energy(elements, &pos_plus)?;
            let e_minus = surface_energy(elements, &pos_minus)?;

            gradients[atom][coord] = (e_plus - e_minus) / (2.0 * delta);
        }
    }

    let rms = (gradients
        .iter()
        .flat_map(|g| g.iter())
        .map(|x| x * x)
        .sum::<f64>()
        / (3 * n_atoms) as f64)
        .sqrt();
    let max = gradients
        .iter()
        .flat_map(|g| g.iter())
        .map(|x| x.abs())
        .fold(0.0f64, |a, b| a.max(b));

    Ok(EhtGradient {
        gradients,
        rms_gradient: rms,
        max_gradient: max,
        energy: e0,
    })
}

/// Optimize a molecular geometry on the EHT energy surface.
///
/// Uses the shared BFGS optimizer (same engine as the periodic materials
/// optimizer) over `compute_eht_gradient`. The surface is
/// qualitative. Most bonds of H, C, N and O come out within about 10 % of
/// experiment, but C–C single bonds are 13 % too long, polar single bonds are
/// too weak (C–Cl +26 %, and C–F in CH3F breaks with `converged == true`), and
/// water opens to about 154°. Prefer PM3, GFN2 or a force field for production
/// geometries.
///
/// # Errors
///
/// Returns `Err` if any gradient evaluation fails (unsupported element,
/// invalid geometry, singular overlap matrix) or if the shared BFGS
/// optimizer reports a failure.
pub fn optimize_geometry_eht(
    elements: &[u8],
    initial_positions: &[[f64; 3]],
    config: Option<EhtOptConfig>,
) -> Result<EhtOptResult, String> {
    let cfg = config.unwrap_or_default();
    cfg.validate()?;

    // Shared BFGS optimizer with line search (same engine as the periodic
    // materials optimizer); the EHT gradient provides energy and forces.
    let energy_force = |els: &[u8], pos: &[[f64; 3]]| -> Result<(f64, Vec<[f64; 3]>), String> {
        let g = compute_eht_gradient(els, pos)?;
        let forces: Vec<[f64; 3]> = g.gradients.iter().map(|v| [-v[0], -v[1], -v[2]]).collect();
        Ok((g.energy, forces))
    };
    let fw_config = crate::materials::geometry_opt::FrameworkOptConfig {
        method: crate::materials::geometry_opt::OptMethod::Bfgs,
        max_iter: cfg.max_steps,
        force_tol: cfg.grad_threshold,
        energy_tol: cfg.energy_threshold,
        max_step: cfg.step_size,
        fixed_atoms: vec![],
        lattice: None,
    };
    let result = crate::materials::geometry_opt::optimize_framework(
        elements,
        initial_positions,
        &energy_force,
        &fw_config,
    )?;

    let n = elements.len().max(1);
    let rms_gradient = (result
        .forces
        .iter()
        .map(|f| f.iter().map(|x| x * x).sum::<f64>())
        .sum::<f64>()
        / (3.0 * n as f64))
        .sqrt();

    Ok(EhtOptResult {
        positions: result.positions,
        energy: result.energy,
        n_steps: result.n_iterations,
        converged: result.converged,
        rms_gradient,
        energies: result.energy_history,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_eht_gradient_h2() {
        let elements = vec![1u8, 1];
        let positions = vec![[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let grad = compute_eht_gradient(&elements, &positions);
        assert!(grad.is_ok());
        let g = grad.unwrap();
        assert_eq!(g.gradients.len(), 2);
        // H2 at equilibrium should have small gradients
        assert!(g.rms_gradient.is_finite());
    }

    #[test]
    fn test_optimize_geometry_eht_uses_shared_bfgs() {
        // The shared BFGS engine must drive the EHT surface downhill from a
        // distorted start and stop at a bound molecule.
        let elements = [8u8, 1, 1];
        let distorted = [[0.0, 0.0, 0.0], [1.25, 0.20, 0.10], [-1.05, -0.30, -0.15]];
        let result = optimize_geometry_eht(&elements, &distorted, None).unwrap();
        assert!(result.n_steps >= 1);
        assert!(result.energy.is_finite());
        assert!(
            result.energies.len() >= 2,
            "energy trajectory should be recorded"
        );
        let first = result.energies[0];
        assert!(
            result.energy <= first,
            "BFGS should not end above the initial energy: {first} -> {}",
            result.energy
        );
        assert!(
            result.rms_gradient.is_finite() && result.rms_gradient >= 0.0,
            "rms gradient must be reported"
        );
    }

    #[test]
    fn optimized_bonds_are_close_to_experiment() {
        // 3.4.0 added the bare Z·Z/R to a valence-only energy: every one of
        // these molecules, H2 included, flew apart.
        type Case = (&'static str, &'static [u8], &'static [[f64; 3]], f64);
        let cases: [Case; 4] = [
            ("H2", &[1, 1], &[[0.0; 3], [0.9, 0.0, 0.0]], 0.741),
            ("N2", &[7, 7], &[[0.0; 3], [1.3, 0.0, 0.0]], 1.098),
            (
                "H2O",
                &[8, 1, 1],
                &[[0.0; 3], [1.1, 0.1, 0.0], [-0.3, 1.0, 0.1]],
                0.958,
            ),
            (
                "CH4",
                &[6, 1, 1, 1, 1],
                &[
                    [0.0; 3],
                    [0.7, 0.6, 0.6],
                    [0.6, -0.6, -0.7],
                    [-0.6, 0.7, -0.6],
                    [-0.6, -0.6, 0.6],
                ],
                1.087,
            ),
        ];
        for (name, elements, start, experiment) in cases {
            let result = optimize_geometry_eht(elements, start, None).unwrap();
            assert!(result.converged, "{name} did not converge");
            let p = &result.positions;
            for atom in 1..p.len() {
                let bond = (0..3)
                    .map(|k| (p[atom][k] - p[0][k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                assert!(
                    (bond / experiment - 1.0).abs() < 0.10,
                    "{name}: bond {bond:.3} Å, experiment {experiment} Å"
                );
            }
        }
    }

    #[test]
    fn test_eht_optimization_config_is_validated() {
        let config = EhtOptConfig {
            max_steps: 0,
            ..Default::default()
        };
        assert!(config.validate().is_err());
        let config = EhtOptConfig {
            grad_threshold: 0.0,
            ..Default::default()
        };
        assert!(config.validate().is_err());
        let config = EhtOptConfig {
            energy_threshold: 0.0,
            ..Default::default()
        };
        assert!(config.validate().is_err());
        let config = EhtOptConfig {
            step_size: 0.0,
            ..Default::default()
        };
        assert!(config.validate().is_err());
    }

    #[test]
    fn test_eht_optimization_step_size_changes_the_trajectory() {
        let elements = [8u8, 1, 1];
        let start = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let small = optimize_geometry_eht(
            &elements,
            &start,
            Some(EhtOptConfig {
                max_steps: 5,
                step_size: 0.01,
                ..Default::default()
            }),
        )
        .unwrap();
        let large = optimize_geometry_eht(
            &elements,
            &start,
            Some(EhtOptConfig {
                max_steps: 5,
                step_size: 0.2,
                ..Default::default()
            }),
        )
        .unwrap();
        assert!(
            (small.energy - large.energy).abs() > 1e-3,
            "step_size must affect the optimization: {} vs {}",
            small.energy,
            large.energy
        );
    }
}
