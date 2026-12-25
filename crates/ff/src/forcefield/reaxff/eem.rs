//! Electronegativity Equalization Method (EEM) for ReaxFF charge equilibration.
//!
//! Solves for atomic charges that equalize the electrochemical potential
//! across all atoms, subject to total charge neutrality.

use nalgebra::{DMatrix, DVector, Dyn, LU};

use super::taper::{taper_derivative, taper_function};

/// Coulomb constant e²/(4πε₀) in eV·Å.
pub(super) const COULOMB_EV_ANGSTROM: f64 = 14.4;

/// EEM parameters for an atom type, with the conventions of a ReaxFF
/// `ffield` file.
#[derive(Debug, Clone)]
pub struct EemAtomParams {
    /// Electronegativity (eV).
    pub chi: f64,
    /// Atomic hardness (eV): the charge energy of an atom is `χ q + η q²`.
    pub eta: f64,
    /// Shielding parameter (Å⁻¹).
    pub gamma: f64,
}

/// Solution of the augmented EEM system.
pub struct EemSolution {
    /// Atomic partial charges (e).
    pub charges: Vec<f64>,
    /// Inverse of the `(n+1) × (n+1)` augmented system.
    pub inverse: DMatrix<f64>,
    /// Full solution vector `[q; μ]` (the last entry is the Lagrange multiplier).
    pub augmented: DVector<f64>,
}

/// Shielded Coulomb energy of two unit charges (eV) and its radial derivative
/// (eV/Å): `14.4 / (r³ + (γ_i γ_j)^(−3/2))^(1/3)`, tapered to zero at `cutoff`.
pub(super) fn shielded_coulomb(
    a: &EemAtomParams,
    b: &EemAtomParams,
    r: f64,
    cutoff: Option<f64>,
) -> (f64, f64) {
    let cube = r.powi(3) + (a.gamma * b.gamma).powf(-1.5);
    let value = COULOMB_EV_ANGSTROM / cube.cbrt();
    let slope = -value * r * r / cube;
    match cutoff {
        Some(cutoff) => {
            let tap = taper_function(r, cutoff);
            (
                tap * value,
                tap * slope + taper_derivative(r, cutoff) * value,
            )
        }
        None => (value, slope),
    }
}

/// Solve EEM equations to equilibrate charges.
///
/// Minimizes E_charge = Σ_i (χ_i q_i + η_i q_i²) + Σ_{i<j} q_i q_j J(r_ij),
/// with the shielded Coulomb term J of ReaxFF,
/// subject to Σ_i q_i = Q_total.
///
/// Uses Lagrange multiplier method → (n+1) × (n+1) linear system.
pub fn solve_eem(
    positions_flat: &[f64],
    atom_params: &[EemAtomParams],
    total_charge: f64,
) -> Result<Vec<f64>, String> {
    check_input(positions_flat, atom_params, total_charge)?;
    let system = charge_matrix(positions_flat, atom_params, None).lu();
    solve_charges(&system, atom_params, total_charge)
}

/// Solve EEM and also return the inverse of the augmented system matrix.
///
/// Differentiating `A q = b` gives `dq = -A⁻¹ (dA) q`, so the inverse gives the
/// response of the charges to every displacement.
pub fn solve_eem_with_inverse(
    positions_flat: &[f64],
    atom_params: &[EemAtomParams],
    total_charge: f64,
) -> Result<EemSolution, String> {
    check_input(positions_flat, atom_params, total_charge)?;
    let inverse = charge_matrix(positions_flat, atom_params, None)
        .try_inverse()
        .ok_or("EEM linear system is singular")?;
    let augmented = &inverse * right_hand_side(atom_params, total_charge);
    Ok(EemSolution {
        charges: augmented
            .rows(0, atom_params.len())
            .iter()
            .copied()
            .collect(),
        inverse,
        augmented,
    })
}

fn check_input(
    positions_flat: &[f64],
    atom_params: &[EemAtomParams],
    total_charge: f64,
) -> Result<(), String> {
    let n = atom_params.len();
    if n == 0 {
        return Err("EEM requires at least one atom".into());
    }
    if positions_flat.len() != 3 * n {
        return Err(format!(
            "positions length {} != 3 * atoms {n}",
            positions_flat.len()
        ));
    }
    if positions_flat.iter().any(|value| !value.is_finite()) {
        return Err("positions must be finite".into());
    }
    if !total_charge.is_finite() {
        return Err("total_charge must be finite".into());
    }
    for (i, params) in atom_params.iter().enumerate() {
        if !params.chi.is_finite() || !params.eta.is_finite() || !params.gamma.is_finite() {
            return Err(format!("EEM parameters for atom {i} must be finite"));
        }
        if params.eta <= 0.0 || params.gamma <= 0.0 {
            return Err(format!(
                "EEM hardness and shielding of atom {i} must be > 0"
            ));
        }
    }
    Ok(())
}

/// Augmented system `[J 1; 1 0]` whose solution is `[q; μ]`.
pub(super) fn charge_matrix(
    x: &[f64],
    atoms: &[EemAtomParams],
    cutoff: Option<f64>,
) -> DMatrix<f64> {
    let n = atoms.len();
    let mut a = DMatrix::zeros(n + 1, n + 1);
    for i in 0..n {
        // d²(η q²)/dq²
        a[(i, i)] = 2.0 * atoms[i].eta;
        for j in (i + 1)..n {
            let r = super::model::energy::distance(x, i, j);
            let (coulomb, _) = shielded_coulomb(&atoms[i], &atoms[j], r, cutoff);
            a[(i, j)] = coulomb;
            a[(j, i)] = coulomb;
        }
        a[(i, n)] = 1.0;
        a[(n, i)] = 1.0;
    }
    a
}

pub(super) fn solve_charges(
    system: &LU<f64, Dyn, Dyn>,
    atoms: &[EemAtomParams],
    total_charge: f64,
) -> Result<Vec<f64>, String> {
    let solution = system
        .solve(&right_hand_side(atoms, total_charge))
        .ok_or("EEM linear system is singular")?;
    Ok(solution.rows(0, atoms.len()).iter().copied().collect())
}

fn right_hand_side(atoms: &[EemAtomParams], total_charge: f64) -> DVector<f64> {
    let chi = atoms.iter().map(|atom| -atom.chi);
    DVector::from_iterator(atoms.len() + 1, chi.chain([total_charge]))
}

/// Default EEM parameters for common elements.
pub fn default_eem_params(element: u8) -> EemAtomParams {
    match element {
        1 => EemAtomParams {
            chi: 3.7248,
            eta: 9.6093,
            gamma: 0.8203,
        }, // H
        6 => EemAtomParams {
            chi: 5.9666,
            eta: 7.0000,
            gamma: 0.9000,
        }, // C
        7 => EemAtomParams {
            chi: 6.8418,
            eta: 8.0555,
            gamma: 0.7820,
        }, // N
        8 => EemAtomParams {
            chi: 8.5000,
            eta: 8.3122,
            gamma: 1.0898,
        }, // O
        _ => EemAtomParams {
            chi: 5.0,
            eta: 7.0,
            gamma: 0.9,
        }, // generic
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn eem_h2_charges_sum_to_zero() {
        let positions = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
        let params = vec![default_eem_params(1), default_eem_params(1)];
        let charges = solve_eem(&positions, &params, 0.0).unwrap();
        let sum: f64 = charges.iter().sum();
        assert!(
            sum.abs() < 1e-10,
            "charges should sum to total charge (0), got {sum}"
        );
    }

    #[test]
    fn eem_symmetric_molecule_equal_charges() {
        // H-H symmetric — charges should be equal
        let positions = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
        let params = vec![default_eem_params(1), default_eem_params(1)];
        let charges = solve_eem(&positions, &params, 0.0).unwrap();
        assert!(
            (charges[0] - charges[1]).abs() < 1e-10,
            "symmetric molecule should have equal charges"
        );
    }

    #[test]
    fn the_more_electronegative_atom_is_negative() {
        // 3.4.0 used η for 2η and γ for 1/γ: the matrix had a negative
        // eigenvalue and oxygen came out at +0.76 e in water.
        let water = [
            0.0, 0.0, 0.1173, 0.0, 0.7572, -0.4692, 0.0, -0.7572, -0.4692,
        ];
        let q = |elements: &[u8], positions: &[f64]| {
            let params: Vec<_> = elements.iter().map(|&z| default_eem_params(z)).collect();
            solve_eem(positions, &params, 0.0).unwrap()
        };
        let charges = q(&[8, 1, 1], &water);
        assert!((-0.9..-0.5).contains(&charges[0]), "water: {charges:?}");
        assert!((charges[1] - charges[2]).abs() < 1e-10);
        for (heavy, light, r) in [(8u8, 1u8, 0.97), (8, 6, 1.13), (7, 1, 1.01), (7, 6, 1.16)] {
            for r in [0.5 * r, r, 2.0 * r] {
                let charges = q(&[heavy, light], &[0.0, 0.0, 0.0, r, 0.0, 0.0]);
                assert!(charges[0] < 0.0, "Z={heavy}/{light} at {r} Å: {charges:?}");
            }
        }
    }

    #[test]
    fn the_charges_are_a_minimum_at_any_distance() {
        // Two opposite charges must cost energy: 2η + 2η − 2J > 0, down to r = 0.
        for a in [1u8, 6, 7, 8, 26] {
            for b in [1u8, 6, 7, 8, 26] {
                let (pa, pb) = (default_eem_params(a), default_eem_params(b));
                let (j, _) = shielded_coulomb(&pa, &pb, 0.0, None);
                assert!(pa.eta + pb.eta > j, "Z={a}/{b}");
            }
        }
    }

    #[test]
    fn eem_nonzero_total_charge() {
        let positions = [0.0, 0.0, 0.0, 1.5, 0.0, 0.0];
        let params = vec![default_eem_params(6), default_eem_params(8)];
        let charges = solve_eem(&positions, &params, 1.0).unwrap();
        let sum: f64 = charges.iter().sum();
        assert!(
            (sum - 1.0).abs() < 1e-8,
            "charges should sum to total charge (+1), got {sum}"
        );
    }

    #[test]
    fn eem_rejects_invalid_geometry_and_charge() {
        let params = vec![default_eem_params(1), default_eem_params(1)];
        assert!(solve_eem(&[], &[], 0.0).is_err());
        assert!(solve_eem(&[0.0, 0.0, 0.0, 0.74, 0.0], &params, 0.0).is_err());
        assert!(solve_eem(&[0.0, 0.0, 0.0, 0.74, 0.0, 0.0, 1.0], &params, 0.0).is_err());
        assert!(solve_eem(&[0.0, 0.0, 0.0, f64::NAN, 0.0, 0.0], &params, 0.0).is_err());
        assert!(solve_eem(&[0.0, 0.0, 0.0, 0.74, 0.0, 0.0], &params, f64::NAN).is_err());
    }

    #[test]
    fn default_eem_params_known_elements() {
        let h = default_eem_params(1);
        let c = default_eem_params(6);
        assert!(h.eta > 0.0);
        assert!(
            c.chi != h.chi,
            "C and H should have different electronegativities"
        );
    }
}
