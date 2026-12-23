//! BFGS quasi-Newton minimizer with backtracking Armijo line search.
//!
//! The optimizer maintains an inverse-Hessian approximation (dense, full-rank)
//! and applies gradient scaling borrowed from RDKit's embedding pipeline when
//! the initial gradient norm exceeds 1.0.
//!
//! The minimizer is unit-agnostic: the energy and gradient units are those of
//! the caller-supplied objective. In the embedding pipeline the coordinates
//! are in Å, the energies in kcal/mol and the gradients in kcal/mol/Å.
//!
//! The step length is clamped to 0.3 (the same value RDKit uses, expressed in
//! its internal bohr/energy units) so that a badly scaled initial Hessian
//! cannot produce unphysical displacements.

use nalgebra::{DMatrix, DVector};

/// BFGS minimizer with configurable iteration limit, gradient tolerance,
/// and line-search depth.
///
/// Returns `(final_energy, converged)` from [`execute_minimization`](Self::execute_minimization).
pub struct RustBfgsEngine {
    /// Maximum number of BFGS outer iterations before the minimiser gives up.
    pub iter_limit_max: usize,
    /// Convergence threshold on the L2 norm of the gradient, in the units of
    /// the objective (energy per unit length).
    pub strict_grad_tolerance: f64,
    /// Maximum number of backtracking steps per line search (the step size is
    /// halved each time).
    pub backtracking_line_search_limit: usize,
}

impl Default for RustBfgsEngine {
    fn default() -> Self {
        RustBfgsEngine {
            iter_limit_max: 200,
            strict_grad_tolerance: 3e-8,
            backtracking_line_search_limit: 15,
        }
    }
}

impl RustBfgsEngine {
    /// Minimise the objective, updating `global_coords` in place.
    ///
    /// `eval_lambda` is called with the current coordinates and a scratch
    /// gradient buffer; it must return the energy and fill the buffer with
    /// `dE/dR`. The returned tuple is `(final_energy, converged)`, where
    /// `converged` is `true` when the gradient norm fell below
    /// [`Self::strict_grad_tolerance`] (or was already below it on entry).
    ///
    /// The function does not panic and never mutates the caller's gradient
    /// buffer: the scratch gradient is local.
    pub fn execute_minimization<F>(
        &self,
        global_coords: &mut [f64],
        mut eval_lambda: F,
    ) -> (f64, bool)
    where
        F: FnMut(&[f64], &mut [f64]) -> f64,
    {
        let dims = global_coords.len();
        let mut local_gradient = vec![0.0; dims];
        let mut current_energy = eval_lambda(global_coords, &mut local_gradient);

        let g_norm = calculate_l2_norm(&local_gradient);
        if g_norm < self.strict_grad_tolerance {
            return (current_energy, true);
        }

        // First step as in RDKit: 1/sqrt(|g|) if |g| > 1. The factor belongs in
        // the initial inverse Hessian; scaling the gradient itself would mix it
        // with the unscaled gradients that follow.
        let g_scale = if g_norm > 1.0 {
            1.0 / g_norm.sqrt()
        } else {
            1.0
        };
        let initial_hessian_inv = || DMatrix::<f64>::identity(dims, dims) * g_scale;

        let mut hessian_inv_approx = initial_hessian_inv();
        // Whether the current direction is plain (scaled) steepest descent.
        let mut steepest_descent = true;

        let mut state_vector_x = DVector::from_row_slice(global_coords);
        let mut state_gradient_g = DVector::from_row_slice(&local_gradient);

        for _iter_counter in 0..self.iter_limit_max {
            let mut direction_p = -&hessian_inv_approx * &state_gradient_g;

            // Clamp step magnitude to prevent unphysical displacements.
            // Max step = 0.3 Bohr ≈ 0.16 Å per coordinate.
            let step_norm = direction_p.norm();
            const MAX_STEP: f64 = 0.3;
            if step_norm > MAX_STEP {
                direction_p *= MAX_STEP / step_norm;
            }

            let mut step_size_alpha = 1.0;
            let armijo_constant_c1 = 1e-4;
            let slope_derivative = state_gradient_g.dot(&direction_p);

            if slope_derivative > 0.0 {
                hessian_inv_approx = initial_hessian_inv();
                steepest_descent = true;
                continue;
            }

            let mut iter_x_next = state_vector_x.clone();
            let mut iter_g_next = DVector::zeros(dims);
            let mut next_hypothetical_energy = 0.0;

            let mut success = false;
            for _ in 0..self.backtracking_line_search_limit {
                iter_x_next = &state_vector_x + step_size_alpha * &direction_p;
                let mut tmp_grad = vec![0.0; dims];
                next_hypothetical_energy = eval_lambda(iter_x_next.as_slice(), &mut tmp_grad);
                iter_g_next = DVector::from_row_slice(&tmp_grad);

                if next_hypothetical_energy
                    <= current_energy + armijo_constant_c1 * step_size_alpha * slope_derivative
                {
                    success = true;
                    break;
                }
                step_size_alpha *= 0.5;
            }

            if !success {
                // Stay at the best point found. Retry once along the gradient;
                // if that direction does not go down either, give up.
                if steepest_descent {
                    break;
                }
                hessian_inv_approx = initial_hessian_inv();
                steepest_descent = true;
                continue;
            }
            steepest_descent = false;

            global_coords.copy_from_slice(iter_x_next.as_slice());

            let residual_grad_norm = iter_g_next.norm();
            if residual_grad_norm < self.strict_grad_tolerance {
                return (next_hypothetical_energy, true);
            }

            let distance_diff_s = &iter_x_next - &state_vector_x;
            let gradient_diff_y = &iter_g_next - &state_gradient_g;
            let curvature_scalar_rho_inv = gradient_diff_y.dot(&distance_diff_s);

            if curvature_scalar_rho_inv > 1e-10 {
                let rho = 1.0 / curvature_scalar_rho_inv;
                let id_mat = DMatrix::<f64>::identity(dims, dims);
                let transform_1 =
                    id_mat.clone() - rho * (&distance_diff_s * gradient_diff_y.transpose());
                let transform_2 = id_mat - rho * (&gradient_diff_y * distance_diff_s.transpose());

                hessian_inv_approx = transform_1 * &hessian_inv_approx * transform_2
                    + rho * (&distance_diff_s * distance_diff_s.transpose());
            }

            state_vector_x = iter_x_next;
            state_gradient_g = iter_g_next;
            current_energy = next_hypothetical_energy;
        }

        (current_energy, false)
    }
}

fn calculate_l2_norm(vector_space: &[f64]) -> f64 {
    vector_space
        .iter()
        .map(|scalar| scalar * scalar)
        .sum::<f64>()
        .sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn converges_on_a_stiff_quadratic_and_never_goes_uphill() {
        // Condition number 1e4, large starting gradient.
        let k = [1.0, 100.0, 10_000.0];
        let quadratic = |x: &[f64], g: &mut [f64]| {
            let mut e = 0.0;
            for i in 0..3 {
                g[i] = k[i] * (x[i] - 1.0);
                e += 0.5 * k[i] * (x[i] - 1.0).powi(2);
            }
            e
        };
        let mut x = vec![0.6, 1.3, 0.8];
        let engine = RustBfgsEngine {
            strict_grad_tolerance: 1e-6,
            ..Default::default()
        };
        let (energy, converged) = engine.execute_minimization(&mut x, quadratic);
        assert!(converged, "energy {energy}, x {x:?}");
        assert!(x.iter().all(|v| (v - 1.0).abs() < 1e-5), "{x:?}");

        // A gradient that points the wrong way: no step may be accepted.
        let mut x = vec![0.5];
        let (energy, converged) = engine.execute_minimization(&mut x, |x, g| {
            g[0] = -2.0 * x[0];
            x[0] * x[0]
        });
        assert!(!converged);
        assert_eq!((energy, x[0]), (0.25, 0.5));
    }
}
