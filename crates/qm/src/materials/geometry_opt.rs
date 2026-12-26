//! Framework geometry optimization under periodic boundary conditions.
//!
//! Optimizes atomic positions within a fixed unit cell, useful for
//! MOF linker optimization, crystal surface relaxation, and post-assembly
//! refinement of framework structures.
//!
//! Supports:
//! - Cartesian and fractional coordinate optimization
//! - BFGS quasi-Newton with line search
//! - Steepest descent fallback
//! - Fixed-atom constraints
//! - Minimum image convention for periodic forces

use serde::{Deserialize, Serialize};

/// Optimization method.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum OptMethod {
    /// Steepest descent (robust, slow convergence).
    SteepestDescent,
    /// BFGS quasi-Newton (fast convergence near minimum).
    Bfgs,
}

impl OptMethod {
    /// The canonical names of the supported optimisers.
    pub const SUPPORTED: &'static [&'static str] = &["bfgs", "steepest_descent"];

    /// The accepted spellings, alias → canonical name.
    const ALIASES: &'static [(&'static str, &'static str)] = &[
        ("bfgs", "bfgs"),
        ("steepest_descent", "steepest_descent"),
        ("steepest-descent", "steepest_descent"),
        ("sd", "steepest_descent"),
    ];
}

impl std::str::FromStr for OptMethod {
    type Err = String;

    /// Parse an optimiser name.
    ///
    /// An unknown name is an error that lists every canonical optimiser.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let canonical = crate::method::match_method(s, Self::ALIASES, Self::SUPPORTED)?;
        Ok(match canonical {
            "bfgs" => Self::Bfgs,
            "steepest_descent" => Self::SteepestDescent,
            _ => return Err(crate::method::invalid_method(s, Self::SUPPORTED)),
        })
    }
}

/// One accepted steepest-descent step: positions, energy, forces, step length.
type AcceptedStep = (Vec<[f64; 3]>, f64, Vec<[f64; 3]>, f64);

/// Configuration for framework geometry optimization.
#[derive(Debug, Clone)]
pub struct FrameworkOptConfig {
    /// Optimization method.
    pub method: OptMethod,
    /// Maximum number of iterations.
    pub max_iter: usize,
    /// Force convergence threshold (eV/Å).
    pub force_tol: f64,
    /// Energy change (eV) under which a step counts as flat. Ten flat steps in
    /// a row stop the run; it converged only if the forces agree.
    pub energy_tol: f64,
    /// Maximum step size (Å).
    pub max_step: f64,
    /// Indices of atoms whose positions are fixed.
    pub fixed_atoms: Vec<usize>,
    /// Unit cell lattice vectors (3×3, row-major). If None, non-periodic.
    pub lattice: Option<[[f64; 3]; 3]>,
}

impl FrameworkOptConfig {
    /// Validate the optimizer settings and fixed-atom indices.
    ///
    /// # Errors
    ///
    /// Rejects zero iterations, non-positive/non-finite tolerances or step
    /// sizes, fixed-atom indices outside `0..n_atoms`, and a non-finite or
    /// singular lattice.
    pub fn validate(&self, n_atoms: usize) -> Result<(), String> {
        if self.max_iter == 0 {
            return Err("max_iter must be >= 1".to_string());
        }
        if !self.force_tol.is_finite() || self.force_tol <= 0.0 {
            return Err(format!(
                "force_tol must be finite and > 0 eV/Å (got {})",
                self.force_tol
            ));
        }
        if !self.energy_tol.is_finite() || self.energy_tol <= 0.0 {
            return Err(format!(
                "energy_tol must be finite and > 0 eV (got {})",
                self.energy_tol
            ));
        }
        if !self.max_step.is_finite() || self.max_step <= 0.0 {
            return Err(format!(
                "max_step must be finite and > 0 Å (got {})",
                self.max_step
            ));
        }
        if let Some(&index) = self.fixed_atoms.iter().find(|&&i| i >= n_atoms) {
            return Err(format!(
                "fixed atom index {index} is out of range for {n_atoms} atoms"
            ));
        }
        if let Some(lattice) = self.lattice {
            for row in lattice {
                if row.iter().any(|value| !value.is_finite()) {
                    return Err("lattice vectors must be finite".to_string());
                }
            }
            let det = lattice[0][0]
                * (lattice[1][1] * lattice[2][2] - lattice[1][2] * lattice[2][1])
                - lattice[0][1] * (lattice[1][0] * lattice[2][2] - lattice[1][2] * lattice[2][0])
                + lattice[0][2] * (lattice[1][0] * lattice[2][1] - lattice[1][1] * lattice[2][0]);
            if !det.is_finite() || det.abs() < 1e-12 {
                return Err(format!(
                    "lattice must have a non-zero volume (determinant {det})"
                ));
            }
        }
        Ok(())
    }
}

impl Default for FrameworkOptConfig {
    fn default() -> Self {
        Self {
            method: OptMethod::Bfgs,
            max_iter: 200,
            force_tol: 0.05,
            energy_tol: 1e-6,
            max_step: 0.2,
            fixed_atoms: vec![],
            lattice: None,
        }
    }
}

/// Result of framework geometry optimization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FrameworkOptResult {
    /// Optimized positions (Cartesian, Å).
    pub positions: Vec<[f64; 3]>,
    /// Final energy (eV).
    pub energy: f64,
    /// Final forces (eV/Å).
    pub forces: Vec<[f64; 3]>,
    /// Maximum force magnitude at convergence (eV/Å).
    pub max_force: f64,
    /// Number of iterations performed.
    pub n_iterations: usize,
    /// Whether optimization converged.
    pub converged: bool,
    /// Energy trajectory.
    pub energy_history: Vec<f64>,
}

/// Energy and force function type.
/// Takes (elements, positions) → (energy, forces).
pub type EnergyForceFn = dyn Fn(&[u8], &[[f64; 3]]) -> Result<(f64, Vec<[f64; 3]>), String>;

/// Optimize framework geometry using the specified method.
///
/// # Arguments
/// * `elements` - Atomic numbers
/// * `initial_positions` - Starting coordinates (Å)
/// * `energy_force_fn` - Function computing energy and forces
/// * `config` - Optimization configuration
///
/// # Errors
///
/// Rejects an empty geometry, a position/atom count mismatch, non-finite
/// initial coordinates, invalid optimizer settings, and any callback result
/// whose energy or force components are non-finite or whose force count does
/// not match the atom count. This prevents a non-finite surface from being
/// reported as a converged minimum.
pub fn optimize_framework<F>(
    elements: &[u8],
    initial_positions: &[[f64; 3]],
    energy_force_fn: &F,
    config: &FrameworkOptConfig,
) -> Result<FrameworkOptResult, String>
where
    F: Fn(&[u8], &[[f64; 3]]) -> Result<(f64, Vec<[f64; 3]>), String>,
{
    if elements.is_empty() {
        return Err("at least one atom is required".to_string());
    }
    if initial_positions.len() != elements.len() {
        return Err(format!(
            "initial positions length {} != atoms {}",
            initial_positions.len(),
            elements.len()
        ));
    }
    if let Some((index, position)) = initial_positions
        .iter()
        .enumerate()
        .find(|(_, position)| position.iter().any(|value| !value.is_finite()))
    {
        return Err(format!(
            "initial position {index} has non-finite coordinates ({position:?})"
        ));
    }
    config.validate(elements.len())?;
    let checked_energy_force =
        |els: &[u8], positions: &[[f64; 3]]| -> Result<(f64, Vec<[f64; 3]>), String> {
            let (energy, forces) = energy_force_fn(els, positions)?;
            if !energy.is_finite() {
                return Err(format!("energy is not finite ({energy})"));
            }
            if forces.len() != els.len() {
                return Err(format!(
                    "forces length {} != atoms {}",
                    forces.len(),
                    els.len()
                ));
            }
            if let Some((index, force)) = forces
                .iter()
                .enumerate()
                .find(|(_, force)| force.iter().any(|value| !value.is_finite()))
            {
                return Err(format!(
                    "force {index} has non-finite components ({force:?})"
                ));
            }
            Ok((energy, forces))
        };
    match config.method {
        OptMethod::SteepestDescent => {
            optimize_steepest_descent(elements, initial_positions, &checked_energy_force, config)
        }
        OptMethod::Bfgs => {
            optimize_bfgs(elements, initial_positions, &checked_energy_force, config)
        }
    }
}

/// Accepted steps in a row with a flat energy that count as a stall.
///
/// One flat step is not enough: a step that lands on the other side of a
/// valley changes the energy by nearly nothing while the forces are large.
const STALL_STEPS: usize = 10;

/// Whether each of the last [`STALL_STEPS`] steps changed the energy by less
/// than `energy_tol`.
fn stalled(energy_history: &[f64], energy_tol: f64) -> bool {
    energy_history.len() > STALL_STEPS
        && energy_history[energy_history.len() - STALL_STEPS - 1..]
            .windows(2)
            .all(|pair| (pair[0] - pair[1]).abs() < energy_tol)
}

/// Steepest descent optimizer.
fn optimize_steepest_descent<F>(
    elements: &[u8],
    initial_positions: &[[f64; 3]],
    energy_force_fn: &F,
    config: &FrameworkOptConfig,
) -> Result<FrameworkOptResult, String>
where
    F: Fn(&[u8], &[[f64; 3]]) -> Result<(f64, Vec<[f64; 3]>), String>,
{
    let n = elements.len();
    let mut positions: Vec<[f64; 3]> = initial_positions.to_vec();
    let mut energy_history = Vec::new();
    let mut step_size = config.max_step;

    let (mut energy, mut forces) = energy_force_fn(elements, &positions)?;
    energy_history.push(energy);

    let mut converged = false;
    let mut n_iter = 0;

    for iter in 0..config.max_iter {
        n_iter = iter + 1;

        // Zero forces on fixed atoms
        zero_fixed_forces(&mut forces, &config.fixed_atoms);

        let max_force = max_force_magnitude(&forces);
        if max_force < config.force_tol {
            converged = true;
            break;
        }

        // Take step along force direction
        let mut new_positions = positions.clone();
        for i in 0..n {
            if config.fixed_atoms.contains(&i) {
                continue;
            }
            let f_mag = (forces[i][0].powi(2) + forces[i][1].powi(2) + forces[i][2].powi(2)).sqrt();
            if f_mag < 1e-12 {
                continue;
            }
            let scale = step_size / f_mag;
            for d in 0..3 {
                new_positions[i][d] += forces[i][d] * scale;
            }
        }

        // Apply minimum image convention if periodic
        if let Some(ref lattice) = config.lattice {
            apply_pbc(&mut new_positions, lattice);
        }

        let (new_energy, new_forces) = energy_force_fn(elements, &new_positions)?;

        if new_energy < energy {
            positions = new_positions;
            energy = new_energy;
            forces = new_forces;
            step_size = (step_size * 1.2).min(config.max_step);

            // History tracks accepted steps only: rejected trials leave the
            // energy unchanged and must not fake a stall.
            energy_history.push(energy);

            // Stalled: stop, but only claim convergence if the forces agree (a
            // flat energy is not a minimum by itself).
            if stalled(&energy_history, config.energy_tol) {
                converged = max_force_magnitude(&forces) < config.force_tol;
                break;
            }
        } else {
            step_size *= 0.5;
            if step_size < 1e-10 {
                break;
            }
        }
    }

    zero_fixed_forces(&mut forces, &config.fixed_atoms);
    let max_force = max_force_magnitude(&forces);

    Ok(FrameworkOptResult {
        positions,
        energy,
        forces,
        max_force,
        n_iterations: n_iter,
        converged,
        energy_history,
    })
}

/// BFGS quasi-Newton optimizer with approximate inverse Hessian.
fn optimize_bfgs<F>(
    elements: &[u8],
    initial_positions: &[[f64; 3]],
    energy_force_fn: &F,
    config: &FrameworkOptConfig,
) -> Result<FrameworkOptResult, String>
where
    F: Fn(&[u8], &[[f64; 3]]) -> Result<(f64, Vec<[f64; 3]>), String>,
{
    let n = elements.len();
    let ndim = n * 3;
    let mut positions: Vec<[f64; 3]> = initial_positions.to_vec();
    let mut energy_history = Vec::new();

    // Initial evaluation
    let (mut energy, mut forces) = energy_force_fn(elements, &positions)?;
    zero_fixed_forces(&mut forces, &config.fixed_atoms);
    energy_history.push(energy);

    // Flatten gradient (negative force)
    let mut grad = flatten_neg_forces(&forces);

    // Initialize inverse Hessian as identity
    let mut h_inv = vec![vec![0.0f64; ndim]; ndim];
    for i in 0..ndim {
        h_inv[i][i] = 1.0;
    }

    // Zero columns/rows for fixed atoms
    for &fixed in &config.fixed_atoms {
        for d in 0..3 {
            let idx = fixed * 3 + d;
            if idx < ndim {
                for j in 0..ndim {
                    h_inv[idx][j] = 0.0;
                    h_inv[j][idx] = 0.0;
                }
            }
        }
    }

    // Whether `h_inv` is still the identity, which knows nothing of the stiffness of the system.
    let mut unscaled = true;
    let mut converged = false;
    let mut n_iter = 0;

    for _ in 0..config.max_iter {
        n_iter += 1;

        let max_force = max_force_magnitude(&forces);
        if max_force < config.force_tol {
            converged = true;
            break;
        }

        // Search direction: p = -H_inv * grad. If the approximate Hessian
        // got corrupted into a non-descent direction, reset it to identity
        // (steepest descent) rather than stepping uphill.
        let mut p = matvec_neg_h(&h_inv, &grad);
        let mut dd: f64 = p.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        if dd >= 0.0 {
            reset_inverse_hessian(&mut h_inv, ndim, &config.fixed_atoms);
            unscaled = true;
            p = grad.iter().map(|g| -g).collect();
            dd = p.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
        }
        limit_step(&mut p, &mut dd, config.max_step);

        // Armijo backtracking. An uphill step is NEVER accepted: if the
        // BFGS direction cannot produce a decrease, the Hessian is reset
        // and steepest descent is retried; if that fails too, the loop
        // stops with converged == false.
        let c_armijo = 1e-4;
        let mut accepted: Option<AcceptedStep> = None;
        for _ in 0..2 {
            let mut a = 1.0;
            loop {
                let trial = take_step(&positions, &p, a, n, config);
                let (e_try, f_try) = energy_force_fn(elements, &trial)?;
                if e_try <= energy + c_armijo * a * dd {
                    accepted = Some((trial, e_try, f_try, a));
                    break;
                }
                a *= 0.5;
                if a < 1e-12 {
                    break;
                }
            }
            if accepted.is_some() {
                break;
            }
            reset_inverse_hessian(&mut h_inv, ndim, &config.fixed_atoms);
            unscaled = true;
            p = grad.iter().map(|g| -g).collect();
            dd = p.iter().zip(grad.iter()).map(|(a, b)| a * b).sum();
            limit_step(&mut p, &mut dd, config.max_step);
        }
        let (new_positions, new_energy, mut new_forces, alpha) = match accepted {
            Some(t) => t,
            None => break, // no downhill step available: stop honestly
        };

        zero_fixed_forces(&mut new_forces, &config.fixed_atoms);

        let new_grad = flatten_neg_forces(&new_forces);

        // BFGS update of the inverse Hessian. s is the ACTUAL step taken
        // (alpha * p), not the unscaled direction: using p here corrupts
        // the secant equation whenever backtracking fires.
        let step: Vec<f64> = p.iter().map(|x| alpha * x).collect();
        let y: Vec<f64> = (0..ndim).map(|i| new_grad[i] - grad[i]).collect();

        let sy: f64 = step.iter().zip(y.iter()).map(|(a, b)| a * b).sum();

        if sy > 1e-12 {
            if unscaled {
                // Give the identity the size of the inverse Hessian along the step just taken
                // (Nocedal and Wright, eq. 6.20).
                let scale = sy / y.iter().map(|v| v * v).sum::<f64>();
                h_inv.iter_mut().flatten().for_each(|h| *h *= scale);
                unscaled = false;
            }
            // H_inv update: Sherman-Morrison-Woodbury
            let mut hy = vec![0.0f64; ndim];
            for i in 0..ndim {
                for j in 0..ndim {
                    hy[i] += h_inv[i][j] * y[j];
                }
            }

            let yhy: f64 = y.iter().zip(hy.iter()).map(|(a, b)| a * b).sum();
            let rho = 1.0 / sy;

            for i in 0..ndim {
                for j in 0..ndim {
                    h_inv[i][j] += rho
                        * ((1.0 + yhy * rho) * step[i] * step[j]
                            - hy[i] * step[j]
                            - step[i] * hy[j]);
                }
            }

            // Positive-definite check: if any diagonal becomes negative, reset to identity
            let has_negative_diag = (0..ndim).any(|i| h_inv[i][i] <= 0.0);
            if has_negative_diag {
                reset_inverse_hessian(&mut h_inv, ndim, &config.fixed_atoms);
                unscaled = true;
            }
        }

        positions = new_positions;
        energy = new_energy;
        forces = new_forces;
        grad = new_grad;
        energy_history.push(energy);

        // Stalled: stop, but only claim convergence if the forces agree.
        if stalled(&energy_history, config.energy_tol) {
            converged = max_force_magnitude(&forces) < config.force_tol;
            break;
        }
    }
    let max_force = max_force_magnitude(&forces);

    Ok(FrameworkOptResult {
        positions,
        energy,
        forces,
        max_force,
        n_iterations: n_iter,
        converged,
        energy_history,
    })
}
fn zero_fixed_forces(forces: &mut [[f64; 3]], fixed: &[usize]) {
    for &idx in fixed {
        if idx < forces.len() {
            forces[idx] = [0.0, 0.0, 0.0];
        }
    }
}

fn max_force_magnitude(forces: &[[f64; 3]]) -> f64 {
    forces
        .iter()
        .map(|f| (f[0] * f[0] + f[1] * f[1] + f[2] * f[2]).sqrt())
        .fold(0.0f64, f64::max)
}

/// p = -H * grad for the BFGS search direction.
fn matvec_neg_h(h_inv: &[Vec<f64>], grad: &[f64]) -> Vec<f64> {
    let ndim = grad.len();
    let mut p = vec![0.0f64; ndim];
    for i in 0..ndim {
        for j in 0..ndim {
            p[i] -= h_inv[i][j] * grad[j];
        }
    }
    p
}

/// Reset the inverse Hessian to identity, keeping fixed-atom rows/columns zero.
fn reset_inverse_hessian(h_inv: &mut [Vec<f64>], ndim: usize, fixed_atoms: &[usize]) {
    for i in 0..ndim {
        for j in 0..ndim {
            h_inv[i][j] = if i == j { 1.0 } else { 0.0 };
        }
    }
    for &fixed in fixed_atoms {
        for d in 0..3 {
            let idx = fixed * 3 + d;
            if idx < ndim {
                for j in 0..ndim {
                    h_inv[idx][j] = 0.0;
                    h_inv[j][idx] = 0.0;
                }
            }
        }
    }
}

/// Cap a step direction at `max_step`, rescaling its directional derivative too.
fn limit_step(p: &mut [f64], directional_deriv: &mut f64, max_step: f64) {
    let p_norm: f64 = p.iter().map(|x| x * x).sum::<f64>().sqrt();
    if p_norm > max_step {
        let scale = max_step / p_norm;
        for x in p.iter_mut() {
            *x *= scale;
        }
        *directional_deriv *= scale;
    }
}

/// positions + alpha * p for all free atoms, with optional PBC wrapping.
fn take_step(
    positions: &[[f64; 3]],
    p: &[f64],
    alpha: f64,
    n: usize,
    config: &FrameworkOptConfig,
) -> Vec<[f64; 3]> {
    let mut out = positions.to_vec();
    for i in 0..n {
        if config.fixed_atoms.contains(&i) {
            continue;
        }
        for d in 0..3 {
            out[i][d] += alpha * p[i * 3 + d];
        }
    }
    if let Some(ref lattice) = config.lattice {
        apply_pbc(&mut out, lattice);
    }
    out
}

fn flatten_neg_forces(forces: &[[f64; 3]]) -> Vec<f64> {
    let mut g = Vec::with_capacity(forces.len() * 3);
    for f in forces {
        g.push(-f[0]);
        g.push(-f[1]);
        g.push(-f[2]);
    }
    g
}

/// Apply periodic boundary conditions: wrap Cartesian coordinates back into the unit cell.
fn apply_pbc(positions: &mut [[f64; 3]], lattice: &[[f64; 3]; 3]) {
    for pos in positions.iter_mut() {
        let frac = cart_to_frac(pos, lattice);
        let wrapped = frac.map(|value| value - value.floor());
        *pos = frac_to_cart(&wrapped, lattice);
    }
}

fn invert_3x3_lattice(m: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);

    if det.abs() < 1e-30 {
        return [[0.0; 3]; 3];
    }

    let inv_det = 1.0 / det;
    [
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv_det,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv_det,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv_det,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv_det,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv_det,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv_det,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv_det,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv_det,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv_det,
        ],
    ]
}

/// Convert fractional coordinates to Cartesian given lattice vectors.
pub fn frac_to_cart(frac: &[f64; 3], lattice: &[[f64; 3]; 3]) -> [f64; 3] {
    [
        lattice[0][0] * frac[0] + lattice[1][0] * frac[1] + lattice[2][0] * frac[2],
        lattice[0][1] * frac[0] + lattice[1][1] * frac[1] + lattice[2][1] * frac[2],
        lattice[0][2] * frac[0] + lattice[1][2] * frac[1] + lattice[2][2] * frac[2],
    ]
}

/// Convert Cartesian coordinates to fractional given lattice vectors.
///
/// The lattice vectors are rows, so `cart = frac · L` and `frac = cart · L⁻¹`.
pub fn cart_to_frac(cart: &[f64; 3], lattice: &[[f64; 3]; 3]) -> [f64; 3] {
    let inv = invert_3x3_lattice(lattice);
    std::array::from_fn(|k| (0..3).map(|i| cart[i] * inv[i][k]).sum())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triclinic_wrap_only_adds_lattice_vectors() {
        let lattice = [[6.0, 0.0, 0.0], [2.0, 5.0, 0.0], [1.0, -1.5, 7.0]];
        let frac = [0.2, 0.7, 0.4];
        let back = cart_to_frac(&frac_to_cart(&frac, &lattice), &lattice);
        for d in 0..3 {
            assert!((back[d] - frac[d]).abs() < 1e-12, "{back:?}");
        }
        let home = frac_to_cart(&frac, &lattice);
        let mut positions = [frac_to_cart(&[1.2, -1.3, 2.4], &lattice)];
        apply_pbc(&mut positions, &lattice);
        for d in 0..3 {
            assert!((positions[0][d] - home[d]).abs() < 1e-10, "{positions:?}");
        }
    }

    fn simple_harmonic_energy(
        _elements: &[u8],
        positions: &[[f64; 3]],
    ) -> Result<(f64, Vec<[f64; 3]>), String> {
        // Simple harmonic well centered at origin for each atom
        let mut energy = 0.0;
        let mut forces = Vec::with_capacity(positions.len());
        for pos in positions {
            let r2 = pos[0] * pos[0] + pos[1] * pos[1] + pos[2] * pos[2];
            energy += 0.5 * r2;
            forces.push([-pos[0], -pos[1], -pos[2]]); // F = -grad(E)
        }
        Ok((energy, forces))
    }

    #[test]
    fn optimize_rejects_non_finite_geometry() {
        let config = FrameworkOptConfig::default();
        let elements = vec![6u8, 6];
        let mut initial = vec![[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]];
        initial[0][1] = f64::NAN;
        let error = optimize_framework(&elements, &initial, &simple_harmonic_energy, &config)
            .expect_err("NaN coordinates must be rejected");
        assert!(error.contains("non-finite"), "{error}");
        let error = optimize_framework(&elements, &initial[..1], &simple_harmonic_energy, &config)
            .expect_err("position/atom count mismatch must be rejected");
        assert!(error.contains("positions length"), "{error}");
        let error = optimize_framework(&[], &[], &simple_harmonic_energy, &config)
            .expect_err("empty geometry must be rejected");
        assert!(error.contains("at least one atom"), "{error}");
    }

    #[test]
    fn optimize_rejects_non_finite_energy_or_forces() {
        let config = FrameworkOptConfig {
            max_iter: 2,
            ..Default::default()
        };
        let elements = vec![6u8];
        let initial = vec![[1.0, 0.0, 0.0]];
        let bad_energy = |_: &[u8], _: &[[f64; 3]]| Ok((f64::NAN, vec![[0.0, 0.0, 0.0]]));
        let error = optimize_framework(&elements, &initial, &bad_energy, &config)
            .expect_err("NaN energy must be rejected");
        assert!(error.contains("energy is not finite"), "{error}");
        let bad_forces = |_: &[u8], _: &[[f64; 3]]| Ok((0.0, vec![[f64::INFINITY, 0.0, 0.0]]));
        let error = optimize_framework(&elements, &initial, &bad_forces, &config)
            .expect_err("infinite forces must be rejected");
        assert!(error.contains("non-finite components"), "{error}");
        let short_forces = |_: &[u8], _: &[[f64; 3]]| Ok((0.0, vec![]));
        let error = optimize_framework(&elements, &initial, &short_forces, &config)
            .expect_err("force/atom count mismatch must be rejected");
        assert!(error.contains("forces length"), "{error}");
    }

    #[test]
    fn test_steepest_descent() {
        let elements = vec![6u8];
        let initial = vec![[1.0, 0.5, 0.2]];
        let config = FrameworkOptConfig {
            method: OptMethod::SteepestDescent,
            max_iter: 100,
            force_tol: 0.01,
            ..Default::default()
        };

        let result =
            optimize_framework(&elements, &initial, &simple_harmonic_energy, &config).unwrap();
        assert!(result.converged);
        assert!(result.positions[0][0].abs() < 0.1);
        assert!(result.positions[0][1].abs() < 0.1);
    }

    #[test]
    fn one_flat_step_does_not_stop_the_optimizer() {
        // The first step crosses the valley floor and lands at the same height
        // on the other side: the energy is flat and the force is large.
        let valley = |_: &[u8], p: &[[f64; 3]]| -> Result<(f64, Vec<[f64; 3]>), String> {
            let (x, y) = (p[0][0], p[0][1]);
            Ok((50.0 * x * x + 0.5 * y * y, vec![[-100.0 * x, -y, 0.0]]))
        };
        for method in [OptMethod::SteepestDescent, OptMethod::Bfgs] {
            let config = FrameworkOptConfig {
                method,
                max_iter: 2000,
                force_tol: 0.01,
                ..Default::default()
            };
            let start = [[0.10000001, 0.02, 0.0]];
            let result = optimize_framework(&[6], &start, &valley, &config).unwrap();
            assert!(
                result.converged && result.max_force < 0.01,
                "{method:?}: stopped at {} eV/Å after {} steps",
                result.max_force,
                result.n_iterations
            );
        }
    }

    #[test]
    fn test_bfgs() {
        let elements = vec![6u8];
        let initial = vec![[1.0, 0.5, 0.2]];
        let config = FrameworkOptConfig {
            method: OptMethod::Bfgs,
            max_iter: 50,
            force_tol: 0.01,
            ..Default::default()
        };

        let result =
            optimize_framework(&elements, &initial, &simple_harmonic_energy, &config).unwrap();
        assert!(result.converged);
        // BFGS should converge faster
        assert!(result.n_iterations < 20);
    }

    #[test]
    fn test_fixed_atoms() {
        let elements = vec![6u8, 8u8];
        let initial = vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let config = FrameworkOptConfig {
            method: OptMethod::Bfgs,
            max_iter: 50,
            force_tol: 0.01,
            fixed_atoms: vec![0], // Fix first atom
            ..Default::default()
        };

        let result =
            optimize_framework(&elements, &initial, &simple_harmonic_energy, &config).unwrap();
        // First atom should remain at (1,0,0)
        assert!((result.positions[0][0] - 1.0).abs() < 1e-10);
        // Second atom should move toward origin
        assert!(result.positions[1][1].abs() < 0.2);
    }

    #[test]
    fn test_frac_cart_conversion() {
        let lattice = [[10.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 10.0]];
        let frac = [0.5, 0.25, 0.1];
        let cart = frac_to_cart(&frac, &lattice);
        assert!((cart[0] - 5.0).abs() < 1e-10);
        assert!((cart[1] - 2.5).abs() < 1e-10);
        assert!((cart[2] - 1.0).abs() < 1e-10);

        let back = cart_to_frac(&cart, &lattice);
        assert!((back[0] - 0.5).abs() < 1e-10);
    }
    #[test]
    fn test_framework_optimizer_config_is_validated() {
        let config = FrameworkOptConfig::default();
        assert!(config.validate(3).is_ok());
        assert!(FrameworkOptConfig {
            max_iter: 0,
            ..Default::default()
        }
        .validate(3)
        .is_err());
        assert!(FrameworkOptConfig {
            force_tol: 0.0,
            ..Default::default()
        }
        .validate(3)
        .is_err());
        assert!(FrameworkOptConfig {
            energy_tol: 0.0,
            ..Default::default()
        }
        .validate(3)
        .is_err());
        assert!(FrameworkOptConfig {
            max_step: 0.0,
            ..Default::default()
        }
        .validate(3)
        .is_err());
        assert!(FrameworkOptConfig {
            fixed_atoms: vec![3],
            ..Default::default()
        }
        .validate(3)
        .is_err());
        assert!(FrameworkOptConfig {
            lattice: Some([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]),
            ..Default::default()
        }
        .validate(3)
        .is_err());
    }
}
