//! EEQ Energy and Gradients — Core
//!
//! Electrostatic energy from EEQ charges and numerical gradients.

use super::charges::{
    compute_eeq_charges, effective_chi, gamma_damped, get_eeq_params, validate_eeq_input, EeqConfig,
};
use serde::{Deserialize, Serialize};

/// Result of EEQ energy calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EeqEnergyResult {
    /// Total electrostatic energy (kcal/mol).
    pub electrostatic_energy: f64,
    /// Per-atom charges, in units of elementary charge (e).
    pub charges: Vec<f64>,
    /// Fractional coordination numbers (dimensionless).
    pub coordination_numbers: Vec<f64>,
}

/// Checked EEQ electrostatic energy for external surfaces.
///
/// # Errors
///
/// Returns an error for invalid geometries, elements outside Z=1..=86, or a
/// non-finite total charge.
pub fn compute_eeq_energy_checked(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &EeqConfig,
) -> Result<EeqEnergyResult, String> {
    validate_eeq_input(elements, positions, config)?;
    Ok(compute_eeq_energy(elements, positions, config))
}

/// Compute EEQ electrostatic energy.
///
/// ```text
/// E = Σ_i [χ_i(CN) q_i + ½ η_i q_i²] + Σ_{i<j} q_i γ(r_ij) q_j
/// ```
///
/// This is the function that [`compute_eeq_charges`] minimizes at fixed total
/// charge, with the same χ, η (including the regularization) and γ.
pub fn compute_eeq_energy(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &EeqConfig,
) -> EeqEnergyResult {
    let charge_result = compute_eeq_charges(elements, positions, config);
    let q = &charge_result.charges;
    let n = elements.len();

    if q.len() != n || positions.len() != n {
        // The charge equilibration could not be run (length mismatch);
        // report a zero energy instead of indexing out of bounds.
        return EeqEnergyResult {
            electrostatic_energy: 0.0,
            charges: q.clone(),
            coordination_numbers: charge_result.coordination_numbers,
        };
    }

    let e_elec = eeq_energy_ev(
        elements,
        positions,
        config,
        &charge_result.coordination_numbers,
        q,
    );
    let ev_to_kcal = 23.060_548_867;

    EeqEnergyResult {
        electrostatic_energy: e_elec * ev_to_kcal,
        charges: charge_result.charges,
        coordination_numbers: charge_result.coordination_numbers,
    }
}

/// EEQ energy functional in eV for arbitrary charges `q`.
fn eeq_energy_ev(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &EeqConfig,
    coordination_numbers: &[f64],
    q: &[f64],
) -> f64 {
    let n = elements.len();
    let mut energy = 0.0;
    for i in 0..n {
        let pi = get_eeq_params(elements[i]);
        energy += effective_chi(&pi, coordination_numbers[i]) * q[i]
            + 0.5 * (pi.eta + config.regularization) * q[i] * q[i];
        for j in (i + 1)..n {
            let r_ij = (0..3)
                .map(|d| (positions[i][d] - positions[j][d]).powi(2))
                .sum::<f64>()
                .sqrt();
            energy += q[i] * q[j] * gamma_damped(r_ij, pi.r_eeq, get_eeq_params(elements[j]).r_eeq);
        }
    }
    energy
}

/// Compute numerical gradient of EEQ energy.
pub fn compute_eeq_gradient(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &EeqConfig,
) -> Vec<[f64; 3]> {
    let n = elements.len();
    let h = 1e-4;
    let mut gradient = vec![[0.0; 3]; n];
    if positions.len() < n {
        // A length mismatch used to index out of bounds below.
        return gradient;
    }

    for i in 0..n {
        for d in 0..3 {
            let mut pos_p = positions.to_vec();
            let mut pos_m = positions.to_vec();
            pos_p[i][d] += h;
            pos_m[i][d] -= h;

            let ep = compute_eeq_energy(elements, &pos_p, config).electrostatic_energy;
            let em = compute_eeq_energy(elements, &pos_m, config).electrostatic_energy;

            gradient[i][d] = (ep - em) / (2.0 * h);
        }
    }

    gradient
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_eeq_energy_finite() {
        let elements = [8, 1, 1];
        let pos = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let config = EeqConfig::default();
        let result = compute_eeq_energy(&elements, &pos, &config);
        assert!(result.electrostatic_energy.is_finite());
    }

    #[test]
    fn charges_minimize_the_energy() {
        let elements = [6, 8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.0],
            [1.23, 0.0, 0.0],
            [-0.6, 0.9, 0.0],
            [-0.6, -0.9, 0.0],
        ];
        for total_charge in [0.0, 1.0] {
            let config = EeqConfig {
                total_charge,
                ..Default::default()
            };
            let result = compute_eeq_charges(&elements, &pos, &config);
            let energy = |q: &[f64]| {
                eeq_energy_ev(&elements, &pos, &config, &result.coordination_numbers, q)
            };
            let e0 = energy(&result.charges);
            for i in 0..4 {
                for j in 0..4 {
                    if i != j {
                        let mut q = result.charges.clone();
                        q[i] += 1e-3;
                        q[j] -= 1e-3;
                        let step = energy(&q) - e0;
                        // Second order in the transferred charge, not first.
                        assert!(step > 0.0 && step < 1e-4, "{i}->{j}: {step}");
                    }
                }
            }
        }
    }

    #[test]
    fn test_eeq_energy_water_reference() {
        let elements = [8u8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let result = compute_eeq_energy(&elements, &pos, &EeqConfig::default());
        assert!(
            (result.electrostatic_energy - (-3.259414245503457)).abs() < 1e-9,
            "EEQ energy = {}",
            result.electrostatic_energy
        );
        assert_eq!(result.charges.len(), 3);
        assert!(result.charges.iter().sum::<f64>().abs() < 1e-12);
    }

    #[test]
    fn test_eeq_gradient_finite() {
        let elements = [6, 8, 1, 1];
        let pos = [
            [0.0, 0.0, 0.0],
            [1.23, 0.0, 0.0],
            [-0.6, 0.9, 0.0],
            [-0.6, -0.9, 0.0],
        ];
        let config = EeqConfig::default();
        let grad = compute_eeq_gradient(&elements, &pos, &config);
        for g in &grad {
            for &d in g {
                assert!(d.is_finite(), "Gradient contains NaN/Inf");
            }
        }
    }
}
