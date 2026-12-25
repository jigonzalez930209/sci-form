//! Continuous bond-order calculation from interatomic distances.
//!
//! ReaxFF bond orders are smooth functions of distance with three components:
//! - σ bond (single bond backbone)
//! - π bond (double bond component)
//! - ππ bond (triple bond component)
//!
//! BO_ij = BO_σ + BO_π + BO_ππ
//! BO_σ  = exp(p_bo1 · (r_ij / r0_σ)^p_bo2)
//! BO_π  = exp(p_bo3 · (r_ij / r0_π)^p_bo4)
//! BO_ππ = exp(p_bo5 · (r_ij / r0_ππ)^p_bo6)
//!
//! Simplified model of 3.4.0, kept so that existing code compiles. It is not
//! the published force field: see [`super::model`].
#![allow(deprecated)]

use super::params::{ReaxffAtomParams, ReaxffParams};
use super::taper::taper_function;

/// Bond order between two atoms.
///
/// All four order components are dimensionless; a value of `1.0` corresponds
/// to a single bond. The components are the ReaxFF decomposition of the total
/// order into its σ, π and ππ contributions.
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `reaxff::model::compute_bond_orders`"
)]
#[derive(Debug, Clone, Copy)]
pub struct BondOrder {
    /// Total bond order (dimensionless).
    pub total: f64,
    /// σ component of the bond order (dimensionless).
    pub sigma: f64,
    /// π component of the bond order (dimensionless).
    pub pi: f64,
    /// ππ component of the bond order (dimensionless).
    pub pipi: f64,
    /// Distance (Å).
    pub distance: f64,
}

/// Over-coordination parameters `p_boc1`, `p_boc2` of the published C/H/O
/// force field (`ffield.reax.cho`, general section).
const P_BOC1: f64 = 50.0;
const P_BOC2: f64 = 9.5469;

/// Bond order subtracted before a bond enters an angle or torsion term
/// (`thb_cut` of the reference implementation), so that the term vanishes
/// continuously when the bond is no longer counted.
const VALENCE_CUTOFF: f64 = 1e-3;

/// Bond order seen by the angle and torsion terms; `0.0` means "no bond".
pub(super) fn valence_bond_order(total: f64) -> f64 {
    (total - VALENCE_CUTOFF).max(0.0)
}

/// One exponential bond-order component `exp(b1 · (r / r0)^b2)`.
#[derive(Debug, Clone, Copy)]
pub(super) struct ComponentRule {
    /// Equilibrium distance (Å); `0.0` means the component is absent.
    pub r0: f64,
    /// Exponent prefactor.
    pub b1: f64,
    /// Distance exponent.
    pub b2: f64,
}

/// σ, π and ππ rules of an atom pair, independent of the atom order.
///
/// Heteronuclear values are the mean of both atoms. A component exists only
/// when *both* atoms carry it (hydrogen has no π radius, so X–H is σ only).
/// The σ rule comes from `table` when it covers the pair.
pub(super) fn pair_rules(
    a: &ReaxffAtomParams,
    b: &ReaxffAtomParams,
    table: Option<&ReaxffParams>,
) -> [ComponentRule; 3] {
    let combine = |ra: f64, rb: f64, a1: f64, b1: f64, a2: f64, b2: f64| ComponentRule {
        r0: if ra > 0.01 && rb > 0.01 {
            (ra + rb) / 2.0
        } else {
            0.0
        },
        b1: (a1 + b1) / 2.0,
        b2: (a2 + b2) / 2.0,
    };
    let sigma = match table.and_then(|t| t.pair_params(a.element, b.element)) {
        Some(pair) => ComponentRule {
            r0: pair.r_sigma,
            b1: pair.p_bo1,
            b2: pair.p_bo2,
        },
        None => combine(a.r_sigma, b.r_sigma, a.p_bo1, b.p_bo1, a.p_bo2, b.p_bo2),
    };
    [
        sigma,
        combine(a.r_pi, b.r_pi, a.p_bo3, b.p_bo3, a.p_bo4, b.p_bo4),
        combine(a.r_pipi, b.r_pipi, a.p_bo5, b.p_bo5, a.p_bo6, b.p_bo6),
    ]
}

/// ReaxFF over-coordination factor `f1(Δi, Δj)` and its derivatives with
/// respect to `Δi` and `Δj` (van Duin et al. 2001, eqs. 4a–4c).
///
/// The factor is smooth and symmetric under exchange of the atoms.
pub(super) fn overcoordination_factor(
    val_i: f64,
    val_j: f64,
    delta_i: f64,
    delta_j: f64,
) -> (f64, f64, f64) {
    let e1_i = (-P_BOC1 * delta_i).exp();
    let e1_j = (-P_BOC1 * delta_j).exp();
    let f2 = e1_i + e1_j;
    let e2_i = (-P_BOC2 * delta_i).exp();
    let e2_j = (-P_BOC2 * delta_j).exp();
    let e2_sum = e2_i + e2_j;
    let f3 = -(0.5 * e2_sum).ln() / P_BOC2;
    // ∂f3/∂Δ is the soft-min weight of each atom.
    let (w_i, w_j) = (e2_i / e2_sum, e2_j / e2_sum);

    let mut factor = 0.0;
    let mut d_f2 = 0.0;
    let mut d_f3 = 0.0;
    for val in [val_i, val_j] {
        let a = val + f2;
        let denominator = a + f3;
        factor += 0.5 * a / denominator;
        d_f2 += 0.5 * (f3 / denominator) / denominator;
        d_f3 -= 0.5 * (a / denominator) / denominator;
    }
    (
        factor,
        -P_BOC1 * e1_i * d_f2 + w_i * d_f3,
        -P_BOC1 * e1_j * d_f2 + w_j * d_f3,
    )
}

/// Compute continuous bond orders for all atom pairs.
///
/// Returns a symmetric matrix of bond orders indexed by (i, j).
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `reaxff::model::compute_bond_orders`"
)]
pub fn compute_bond_orders(
    positions_flat: &[f64],
    atom_params: &[ReaxffAtomParams],
    cutoff: f64,
) -> Vec<Vec<BondOrder>> {
    bond_orders(positions_flat, atom_params, None, cutoff)
}

/// Compute bond orders preferring the per-pair σ table (`pair_table`) with
/// fallback to the atom-averaged rules of [`compute_bond_orders`].
///
/// Pair entries use the symmetric ffield values (`r_sigma`, `p_bo1/2`);
/// π/ππ components keep the atom rules. `params` supplies the table;
/// `atom_params[i].element` identifies each atom.
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `reaxff::model::compute_bond_orders`"
)]
pub fn compute_bond_orders_pairs(
    positions_flat: &[f64],
    atom_params: &[ReaxffAtomParams],
    params: &ReaxffParams,
    cutoff: f64,
) -> Vec<Vec<BondOrder>> {
    bond_orders(positions_flat, atom_params, Some(params), cutoff)
}

fn bond_orders(
    positions_flat: &[f64],
    atom_params: &[ReaxffAtomParams],
    table: Option<&ReaxffParams>,
    cutoff: f64,
) -> Vec<Vec<BondOrder>> {
    let n = atom_params.len();
    let zero = BondOrder {
        total: 0.0,
        sigma: 0.0,
        pi: 0.0,
        pipi: 0.0,
        distance: 0.0,
    };
    let mut bo = vec![vec![zero; n]; n];

    for i in 0..n {
        for j in (i + 1)..n {
            let r = (0..3)
                .map(|d| (positions_flat[3 * i + d] - positions_flat[3 * j + d]).powi(2))
                .sum::<f64>()
                .sqrt();
            if r > cutoff || r < 0.01 {
                continue;
            }
            let tap = taper_function(r, cutoff);
            let [sigma, pi, pipi] =
                pair_rules(&atom_params[i], &atom_params[j], table).map(|rule| {
                    if rule.r0 > 0.01 {
                        (rule.b1 * (r / rule.r0).powf(rule.b2)).exp() * tap
                    } else {
                        0.0
                    }
                });
            let entry = BondOrder {
                total: sigma + pi + pipi,
                sigma,
                pi,
                pipi,
                distance: r,
            };
            bo[i][j] = entry;
            bo[j][i] = entry;
        }
    }

    apply_overcorrection(&mut bo, atom_params);
    bo
}

/// Scale the raw bond orders by the over-coordination factor of each pair.
fn apply_overcorrection(bo: &mut [Vec<BondOrder>], atom_params: &[ReaxffAtomParams]) {
    let n = atom_params.len();
    let delta: Vec<f64> = (0..n)
        .map(|i| bo[i].iter().map(|b| b.total).sum::<f64>() - atom_params[i].valence)
        .collect();
    for i in 0..n {
        for j in (i + 1)..n {
            let (scale, _, _) = overcoordination_factor(
                atom_params[i].valence,
                atom_params[j].valence,
                delta[i],
                delta[j],
            );
            let entry = &mut bo[i][j];
            entry.total *= scale;
            entry.sigma *= scale;
            entry.pi *= scale;
            entry.pipi *= scale;
            bo[j][i] = bo[i][j];
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::forcefield::reaxff::params::ReaxffParams;

    #[test]
    fn bond_order_h2_is_near_one() {
        let params = ReaxffParams::default_chon();
        // H-H at ~0.74 Å — should have bond order ~ 1
        let positions = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
        let atom_params = vec![
            params.atom_params[params.element_index(1).unwrap()].clone(),
            params.atom_params[params.element_index(1).unwrap()].clone(),
        ];
        let bo_matrix = compute_bond_orders(&positions, &atom_params, 10.0);
        let bo = bo_matrix[0][1].total; // BO between atom 0 and atom 1
        assert!(
            bo > 0.3 && bo < 2.0,
            "H-H bond order at 0.74Å should be roughly 1, got {bo}"
        );
    }

    #[test]
    fn bond_order_decreases_with_distance() {
        let params = ReaxffParams::default_chon();
        let atom_params = vec![
            params.atom_params[params.element_index(6).unwrap()].clone(),
            params.atom_params[params.element_index(6).unwrap()].clone(),
        ];
        let pos_close = [0.0, 0.0, 0.0, 1.54, 0.0, 0.0]; // C-C single bond
        let pos_far = [0.0, 0.0, 0.0, 3.0, 0.0, 0.0]; // far apart
        let bo_close = compute_bond_orders(&pos_close, &atom_params, 10.0);
        let bo_far = compute_bond_orders(&pos_far, &atom_params, 10.0);
        assert!(
            bo_close[0][1].total > bo_far[0][1].total,
            "closer atoms should have higher bond order: close={} vs far={}",
            bo_close[0][1].total,
            bo_far[0][1].total,
        );
    }

    #[test]
    fn bond_order_sigma_pi_components() {
        let params = ReaxffParams::default_chon();
        let atom_params = vec![
            params.atom_params[params.element_index(6).unwrap()].clone(),
            params.atom_params[params.element_index(6).unwrap()].clone(),
        ];
        let positions = [0.0, 0.0, 0.0, 1.54, 0.0, 0.0];
        let bo_matrix = compute_bond_orders(&positions, &atom_params, 10.0);
        let bo = bo_matrix[0][1];
        assert!(bo.sigma >= 0.0);
        assert!(bo.pi >= 0.0);
        assert!(bo.pipi >= 0.0);
        // Total ≈ sigma + pi + pipi (after overcorrection scaling, may differ)
        assert!(bo.total >= 0.0);
    }

    fn atoms(elements: &[u8]) -> (ReaxffParams, Vec<ReaxffAtomParams>) {
        let params = ReaxffParams::default_chon();
        let list = elements
            .iter()
            .map(|&z| params.atom_params[params.element_index(z).unwrap()].clone())
            .collect();
        (params, list)
    }

    #[test]
    fn hydrogen_never_carries_pi_components() {
        for elements in [[1u8, 6], [6, 1], [1, 8], [8, 1]] {
            let (params, list) = atoms(&elements);
            let bo =
                compute_bond_orders_pairs(&[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], &list, &params, 10.0);
            assert_eq!(bo[0][1].pi, 0.0);
            assert_eq!(bo[0][1].pipi, 0.0);
        }
    }

    #[test]
    fn overcoordination_factor_is_symmetric_smooth_and_has_correct_slopes() {
        let f = |a: f64, b: f64| overcoordination_factor(4.0, 1.0, a, b).0;
        for (a, b) in [
            (0.3, -0.2),
            (0.0, 0.0),
            (0.02, 0.01),
            (1.5, 0.7),
            (-3.9, -0.9),
        ] {
            let swapped = overcoordination_factor(1.0, 4.0, b, a);
            let (value, da, db) = overcoordination_factor(4.0, 1.0, a, b);
            assert!((value - swapped.0).abs() < 1e-14);
            assert!((da - swapped.2).abs() < 1e-12);
            let h = 1e-6;
            assert!((da - (f(a + h, b) - f(a - h, b)) / (2.0 * h)).abs() < 1e-6);
            assert!((db - (f(a, b + h) - f(a, b - h)) / (2.0 * h)).abs() < 1e-6);
        }
        // No step where the coordination crosses the valence.
        assert!((f(1e-7, 0.0) - f(-1e-7, 0.0)).abs() < 1e-5);
    }
}
