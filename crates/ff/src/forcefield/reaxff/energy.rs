//! ReaxFF bonded energy terms as functions of continuous bond order.
//!
//! Includes bond stretch, angle bend, and torsion contributions.
//!
//! Simplified model of 3.4.0, kept so that existing code compiles. It is not
//! the published force field: see [`super::model`].
#![allow(deprecated)]

use super::bond_order::{valence_bond_order, BondOrder};
use super::params::ReaxffParams;

/// Total ReaxFF energy result.
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `compute_reaxff_energy` or `compute_reaxff_energy_and_gradient` with `ReaxffForceField`"
)]
#[derive(Debug, Clone, Default)]
pub struct ReaxffEnergy {
    /// Bond stretch energy (kcal/mol).
    pub bond_energy: f64,
    /// Angle bend energy (kcal/mol).
    pub angle_energy: f64,
    /// Torsion energy (kcal/mol).
    pub torsion_energy: f64,
    /// Over-coordination penalty (kcal/mol).
    pub over_coord_energy: f64,
    /// Under-coordination penalty (kcal/mol).
    pub under_coord_energy: f64,
    /// Total bonded energy (kcal/mol).
    pub total: f64,
}

/// Compute all bonded ReaxFF energy terms.
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `compute_reaxff_energy` or `compute_reaxff_energy_and_gradient` with `ReaxffForceField`"
)]
pub fn compute_bonded_energy(
    positions_flat: &[f64],
    bond_orders: &[Vec<BondOrder>],
    params: &ReaxffParams,
) -> ReaxffEnergy {
    let n = params.atom_params.len();
    let mut result = ReaxffEnergy::default();

    // Bond stretch energy
    for i in 0..n {
        for j in (i + 1)..n {
            let bo = &bond_orders[i][j];
            if bo.total <= 0.0 {
                continue;
            }

            // E_bond = -D_e * BO_σ * exp(p_be1 * (1 - BO_σ^p_be2))
            // Per-pair (De, p_be) from the ffield table when available;
            // elements read from the aligned atom_params.
            let (de, be1, be2) = if i < params.atom_params.len() && j < params.atom_params.len() {
                let zi = params.atom_params[i].element;
                let zj = params.atom_params[j].element;
                match params.pair_params(zi, zj) {
                    Some(pp) => (pp.de_sigma, pp.p_be1, pp.p_be2),
                    None => (params.get_bond_de(i, j), params.p_be1, params.p_be2),
                }
            } else {
                (params.get_bond_de(i, j), params.p_be1, params.p_be2)
            };
            let e_bond = -de * bo.sigma * (be1 * (1.0 - bo.sigma.powf(be2))).exp();
            result.bond_energy += e_bond;
        }
    }

    // Angle bend energy
    for j in 0..n {
        for i in 0..n {
            if i == j {
                continue;
            }
            let bo_ij = valence_bond_order(bond_orders[i][j].total);
            if bo_ij <= 0.0 {
                continue;
            }

            for k in (i + 1)..n {
                if k == j {
                    continue;
                }
                let bo_jk = valence_bond_order(bond_orders[j][k].total);
                if bo_jk <= 0.0 {
                    continue;
                }

                let angle = compute_angle(positions_flat, i, j, k);
                let theta0 = params.get_equilibrium_angle(i, j, k);
                let ka = params.get_angle_force_constant(i, j, k);

                // E_angle = ka * f(BO_ij) * f(BO_jk) * (1 + cos(theta - theta0))
                let f_bo = bo_ij.min(1.0) * bo_jk.min(1.0);
                let e_angle = ka * f_bo * (1.0 - (angle - theta0).cos());
                result.angle_energy += e_angle;
            }
        }
    }

    // Over-coordination penalty
    for i in 0..n {
        let val = params.atom_params[i].valence;
        let total_bo: f64 = (0..n)
            .filter(|&j| j != i)
            .map(|j| bond_orders[i][j].total)
            .sum();
        let delta = total_bo - val;
        if delta > 0.0 {
            result.over_coord_energy += params.p_ovun1 * delta / (delta + params.p_val3);
        }
    }

    // Under-coordination penalty
    for i in 0..n {
        let val = params.atom_params[i].valence;
        let total_bo: f64 = (0..n)
            .filter(|&j| j != i)
            .map(|j| bond_orders[i][j].total)
            .sum();
        let delta = val - total_bo;
        if delta > 0.0 {
            result.under_coord_energy += params.p_ovun5 * delta;
        }
    }

    result.total = result.bond_energy
        + result.angle_energy
        + result.torsion_energy
        + result.over_coord_energy
        + result.under_coord_energy;

    result
}

/// Compute continuous bond-order-weighted ReaxFF torsion energy (kcal/mol).
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `compute_reaxff_energy` or `compute_reaxff_energy_and_gradient` with `ReaxffForceField`"
)]
pub fn compute_torsion_energy(positions_flat: &[f64], bond_orders: &[Vec<BondOrder>]) -> f64 {
    let n = bond_orders.len();
    let mut e_tor_total = 0.0;
    for j in 0..n {
        for k in (j + 1)..n {
            let bo_jk = valence_bond_order(bond_orders[j][k].total);
            if bo_jk <= 0.0 {
                continue;
            }
            for i in 0..n {
                if i == j || i == k {
                    continue;
                }
                let bo_ij = valence_bond_order(bond_orders[i][j].total);
                if bo_ij <= 0.0 {
                    continue;
                }
                for l in 0..n {
                    if l == i || l == j || l == k {
                        continue;
                    }
                    let bo_kl = valence_bond_order(bond_orders[k][l].total);
                    if bo_kl <= 0.0 {
                        continue;
                    }
                    let omega = compute_dihedral(positions_flat, i, j, k, l);
                    let f_bo = (1.0 - (-5.0 * bo_ij).exp())
                        * (1.0 - (-5.0 * bo_jk).exp())
                        * (1.0 - (-5.0 * bo_kl).exp());
                    let v2 = 2.0 * bond_orders[j][k].pi;
                    let v3 = 0.15;
                    e_tor_total += f_bo
                        * (0.5 * v2 * (1.0 - (2.0 * omega).cos())
                            + 0.5 * v3 * (1.0 + (3.0 * omega).cos()));
                }
            }
        }
    }
    e_tor_total
}

/// Compute π and ππ bond-order energy contributions (kcal/mol).
#[deprecated(
    since = "3.5.0",
    note = "the simplified model of 3.4.0; use `compute_reaxff_energy` or `compute_reaxff_energy_and_gradient` with `ReaxffForceField`"
)]
pub fn compute_pi_bond_energy(bond_orders: &[Vec<BondOrder>], params: &ReaxffParams) -> f64 {
    let n = params.atom_params.len().min(bond_orders.len());
    let mut e_pi = 0.0;
    for i in 0..n {
        for j in (i + 1)..n {
            let bo = &bond_orders[i][j];
            if bo.pi <= 0.0 && bo.pipi <= 0.0 {
                continue;
            }
            let de = match params
                .pair_params(params.atom_params[i].element, params.atom_params[j].element)
            {
                Some(pp) => pp.de_sigma,
                None => params.get_bond_de(i, j),
            };
            e_pi += -0.5 * de * bo.pi - 0.3 * de * bo.pipi;
        }
    }
    e_pi
}

/// Compute angle (radians) between atoms i-j-k.
fn compute_angle(positions_flat: &[f64], i: usize, j: usize, k: usize) -> f64 {
    let rji = [
        positions_flat[3 * i] - positions_flat[3 * j],
        positions_flat[3 * i + 1] - positions_flat[3 * j + 1],
        positions_flat[3 * i + 2] - positions_flat[3 * j + 2],
    ];
    let rjk = [
        positions_flat[3 * k] - positions_flat[3 * j],
        positions_flat[3 * k + 1] - positions_flat[3 * j + 1],
        positions_flat[3 * k + 2] - positions_flat[3 * j + 2],
    ];

    let dot = rji[0] * rjk[0] + rji[1] * rjk[1] + rji[2] * rjk[2];
    let mag_ji = (rji[0] * rji[0] + rji[1] * rji[1] + rji[2] * rji[2]).sqrt();
    let mag_jk = (rjk[0] * rjk[0] + rjk[1] * rjk[1] + rjk[2] * rjk[2]).sqrt();

    let cos_theta = (dot / (mag_ji * mag_jk + 1e-30)).clamp(-1.0, 1.0);
    cos_theta.acos()
}

/// Compute dihedral angle (radians) for atoms i-j-k-l.
fn compute_dihedral(positions_flat: &[f64], i: usize, j: usize, k: usize, l: usize) -> f64 {
    let p = |idx: usize| {
        [
            positions_flat[3 * idx],
            positions_flat[3 * idx + 1],
            positions_flat[3 * idx + 2],
        ]
    };
    let (pi, pj, pk, pl) = (p(i), p(j), p(k), p(l));
    let b1 = [pj[0] - pi[0], pj[1] - pi[1], pj[2] - pi[2]];
    let b2 = [pk[0] - pj[0], pk[1] - pj[1], pk[2] - pj[2]];
    let b3 = [pl[0] - pk[0], pl[1] - pk[1], pl[2] - pk[2]];
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let n1 = cross(b1, b2);
    let n2 = cross(b2, b3);
    let b2_norm = dot(b2, b2).sqrt().max(1e-12);
    let b2_unit = [b2[0] / b2_norm, b2[1] / b2_norm, b2[2] / b2_norm];
    let m1 = cross(n1, b2_unit);
    let x = dot(n1, n2);
    let y = dot(m1, n2);
    y.atan2(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::forcefield::reaxff::bond_order::compute_bond_orders;
    use crate::forcefield::reaxff::params::{ReaxffAtomParams, ReaxffParams};

    fn h2_params() -> ReaxffParams {
        let h_param = ReaxffAtomParams {
            element: 1,
            r_sigma: 0.656,
            r_pi: 0.0,
            r_pipi: 0.0,
            p_bo1: -0.0500,
            p_bo2: 6.9136,
            p_bo3: 0.0,
            p_bo4: 6.0,
            p_bo5: 0.0,
            p_bo6: 6.0,
            valence: 1.0,
        };
        // Build params with atom_params matching exactly 2 H atoms
        ReaxffParams {
            atom_params: vec![h_param.clone(), h_param],
            bond_de: vec![vec![100.0; 2]; 2],
            p_be1: -0.2,
            p_be2: 6.25,
            p_ovun1: 50.0,
            p_val3: 3.0,
            p_ovun5: 10.0,
            equilibrium_angles: vec![109.47_f64.to_radians(); 10],
            angle_force_constants: vec![50.0; 10],
            cutoff: 10.0,
            pair_table: vec![],
        }
    }

    #[test]
    fn bonded_energy_h2_is_finite() {
        let params = h2_params();
        let positions = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
        let bo = compute_bond_orders(&positions, &params.atom_params, params.cutoff);
        let energy = compute_bonded_energy(&positions, &bo, &params);
        assert!(energy.total.is_finite(), "energy should be finite");
    }

    #[test]
    fn bonded_energy_components_sum() {
        let params = h2_params();
        let positions = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
        let bo = compute_bond_orders(&positions, &params.atom_params, params.cutoff);
        let e = compute_bonded_energy(&positions, &bo, &params);
        let sum = e.bond_energy
            + e.angle_energy
            + e.torsion_energy
            + e.over_coord_energy
            + e.under_coord_energy;
        assert!(
            (sum - e.total).abs() < 1e-10,
            "component sum should equal total"
        );
    }

    #[test]
    fn torsion_energy_prefers_staggered_over_eclipsed_and_pi_contributes() {
        let params = ReaxffParams::default_chon();
        let elems = [1u8, 6, 6, 1];
        let atom_params: Vec<_> = elems
            .iter()
            .map(|&z| params.atom_params[params.element_index(z).unwrap()].clone())
            .collect();
        let mut p_eff = params.clone();
        p_eff.atom_params = atom_params.clone();

        // Staggered (180 deg) vs eclipsed (0 deg) C-C-H-H fragment
        let staggered = [
            -0.5, 1.0, 0.0, // H1
            0.0, 0.0, 0.0, // C2
            1.54, 0.0, 0.0, // C3
            2.04, -1.0, 0.0, // H4
        ];
        let eclipsed = [
            -0.5, 1.0, 0.0, // H1
            0.0, 0.0, 0.0, // C2
            1.54, 0.0, 0.0, // C3
            2.04, 1.0, 0.0, // H4
        ];
        let bo_stag = compute_bond_orders(&staggered, &atom_params, params.cutoff);
        let bo_eclip = compute_bond_orders(&eclipsed, &atom_params, params.cutoff);
        let e_stag = compute_torsion_energy(&staggered, &bo_stag);
        let e_eclip = compute_torsion_energy(&eclipsed, &bo_eclip);
        assert!(
            e_eclip > e_stag,
            "expected eclipsed torsion ({e_eclip}) > staggered ({e_stag})"
        );

        // Short C=C bond has pi bond order contributing to pi bond energy
        let c2_pos = [0.0, 0.0, 0.0, 1.34, 0.0, 0.0];
        let c_idx = params.element_index(6).unwrap();
        let mut c2_params = params.clone();
        c2_params.atom_params = vec![
            params.atom_params[c_idx].clone(),
            params.atom_params[c_idx].clone(),
        ];
        let bo_c2 = compute_bond_orders(&c2_pos, &c2_params.atom_params, params.cutoff);
        assert!(bo_c2[0][1].pi > 0.1);
        let e_pi = compute_pi_bond_energy(&bo_c2, &c2_params);
        assert!(e_pi < 0.0);
    }
}
