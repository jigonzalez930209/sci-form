//! Evaluation with the built-in parameters, for the language bindings.

use super::model::{compute_reaxff_energy_and_gradient, ReaxffForceField, ReaxffTerms};

/// Energy terms and gradient with the built-in parameters.
#[derive(Debug, Clone)]
pub struct BuiltinEvaluation {
    /// Energy terms (kcal/mol) and charges.
    pub terms: ReaxffTerms,
    /// Gradient (kcal/mol/Å), one triple per atom.
    pub gradient: Vec<f64>,
    /// Whether the simplified model of 3.4.0 was used. Its energies cannot be
    /// compared with those of the full model.
    pub simplified: bool,
}

impl BuiltinEvaluation {
    /// `"reaxff-cho"`, or `"simplified-chon"` for a molecule with nitrogen.
    pub fn model(&self) -> &'static str {
        if self.simplified {
            "simplified-chon"
        } else {
            "reaxff-cho"
        }
    }
}

/// Evaluate a molecule of H, C, N and O.
///
/// C/H/O molecules use the full model. The published set has no nitrogen, so a
/// molecule that contains it uses the simplified model of 3.4.0, which has no
/// published parameters behind it: take those energies as qualitative.
///
/// # Errors
///
/// Returns an error for an empty or malformed geometry, coincident atoms or an
/// element other than H, C, N and O.
pub fn evaluate_builtin(
    positions_flat: &[f64],
    elements: &[u8],
) -> Result<BuiltinEvaluation, String> {
    let simplified = elements.contains(&7);
    let (terms, gradient) = if simplified {
        super::model::energy::check_geometry(positions_flat, elements)?;
        simplified_model(positions_flat, elements)?
    } else {
        let field = ReaxffForceField::cho();
        compute_reaxff_energy_and_gradient(positions_flat, elements, &field)?
    };
    Ok(BuiltinEvaluation {
        terms,
        gradient,
        simplified,
    })
}

#[allow(deprecated)]
fn simplified_model(x: &[f64], elements: &[u8]) -> Result<(ReaxffTerms, Vec<f64>), String> {
    use super::{bond_order, eem, energy, gradients, nonbonded, params::ReaxffParams};

    let table = ReaxffParams::default_chon();
    let params = table.for_elements(elements)?;
    let (_, gradient) = gradients::compute_reaxff_gradient(x, elements, &table)?;

    let atoms: Vec<_> = elements
        .iter()
        .map(|&z| eem::default_eem_params(z))
        .collect();
    let charges = eem::solve_eem(x, &atoms, 0.0)?;
    let orders =
        bond_order::compute_bond_orders_pairs(x, &params.atom_params, &params, params.cutoff);
    let sigma: Vec<Vec<f64>> = orders
        .iter()
        .map(|row| row.iter().map(|bond| bond.sigma).collect())
        .collect();
    let bonded = energy::compute_bonded_energy(x, &orders, &params);
    let (van_der_waals, coulomb) = nonbonded::compute_nonbonded_energy_excluding(
        x,
        &charges,
        elements,
        params.cutoff,
        &sigma,
        0.3,
    );
    let terms = ReaxffTerms {
        bond: bonded.bond_energy,
        coordination: bonded.over_coord_energy + bonded.under_coord_energy,
        angle: bonded.angle_energy,
        torsion: bonded.torsion_energy,
        van_der_waals,
        coulomb,
        charges,
        ..Default::default()
    };
    Ok((terms, gradient))
}

#[cfg(test)]
mod tests {
    use super::*;

    const AMMONIA: [f64; 12] = [
        0.0, 0.0, 0.1162, 0.0, 0.9397, -0.2711, 0.8138, -0.4699, -0.2711, -0.8138, -0.4699, -0.2711,
    ];

    #[test]
    fn nitrogen_uses_the_simplified_model_consistently() {
        let elements = [7, 1, 1, 1];
        let result = evaluate_builtin(&AMMONIA, &elements).unwrap();
        assert_eq!(result.model(), "simplified-chon");
        let energy = |x: &[f64]| evaluate_builtin(x, &elements).unwrap().terms.total();
        for k in 0..12 {
            let (mut up, mut down) = (AMMONIA, AMMONIA);
            up[k] += 1e-5;
            down[k] -= 1e-5;
            let slope = (energy(&up) - energy(&down)) / 2e-5;
            assert!((slope - result.gradient[k]).abs() < 1e-4, "{k}");
        }
        assert!(result.terms.charges[0] < 0.0);
    }

    #[test]
    fn other_inputs_keep_their_meaning() {
        let water = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0];
        let result = evaluate_builtin(&water, &[8, 1, 1]).unwrap();
        assert_eq!(result.model(), "reaxff-cho");
        assert!((result.terms.total() + 237.0616).abs() < 1e-3);
        assert!(evaluate_builtin(&water, &[16, 1, 1]).is_err());
        assert!(evaluate_builtin(&water, &[16, 7, 1]).is_err());
        assert!(evaluate_builtin(&[0.0; 6], &[7, 7]).is_err());
        assert!(evaluate_builtin(&[], &[]).is_err());
    }
}
