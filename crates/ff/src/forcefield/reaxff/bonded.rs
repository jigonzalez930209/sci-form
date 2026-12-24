//! ReaxFF terms that depend on bond orders.
//!
//! Equations: Chenoweth, van Duin, Goddard, *J. Phys. Chem. A* **2008**, 112,
//! 1040 (supporting information), with the conventions of LAMMPS `reaxff`.
//! Each term adds its energy, its derivatives with respect to the bond orders
//! and, for angles and torsions, its Cartesian gradient.

use super::bond_order::{BondAdjoint, BondOrders};
use super::dual::Dual;
use super::energy::{add_radial, add_scaled, cross, difference, distance, dot, ReaxffEnergy};
use super::params::ReaxffParams;

/// Bond order below which a bond takes no part in angles and torsions.
const ANGLE_CUT: f64 = 1e-3;
/// Smallest product of the two bond orders of an angle.
const ANGLE_PRODUCT_CUT: f64 = 1e-5;
/// Steepness of the switch that turns the lone-pair energy on.
const LONE_PAIR_STEEPNESS: f64 = 75.0;
/// Smallest X–H bond order of a hydrogen-bond donor.
const DONOR_CUT: f64 = 0.01;
/// Longest H···Z distance of a hydrogen bond (Å).
const HYDROGEN_BOND_CUT: f64 = 7.5;

/// A molecule with its bond orders.
pub(super) struct System<'a> {
    pub x: &'a [f64],
    pub types: &'a [usize],
    pub params: &'a ReaxffParams,
    pub orders: &'a BondOrders,
}

pub(super) fn add_bonded(
    s: &System,
    energy: &mut ReaxffEnergy,
    adjoint: &mut BondAdjoint,
    gradient: &mut [f64],
) {
    bonds(s, energy, adjoint);
    atoms(s, energy, adjoint);
    angles(s, energy, adjoint, gradient);
    torsions(s, energy, adjoint, gradient);
    hydrogen_bonds(s, energy, adjoint, gradient);
}

fn bonds(s: &System, energy: &mut ReaxffEnergy, adjoint: &mut BondAdjoint) {
    let g = &s.params.general;
    for (index, bond) in s.orders.bonds.iter().enumerate() {
        let (i, j) = (bond.i, bond.j);
        let elements = [i, j].map(|a| s.params.atoms[s.types[a]].element);
        let p = s.params.pair(s.types[i], s.types[j]).bond.as_ref();
        let p = p.expect("bonded pairs have parameters");
        let [order, pi, pipi, sum_i, sum_j] = Dual::inputs([
            bond.total,
            bond.pi,
            bond.pipi,
            s.orders.total[i],
            s.orders.total[j],
        ]);
        let sigma = order - pi - pipi;
        let mut e = Dual::constant(0.0) - p.de[1] * pi - p.de[2] * pipi;
        if sigma.v > 0.0 {
            e = e - p.de[0] * sigma * (p.be1 * (1.0 - sigma.powf(p.be2))).exp();
        }
        // Extra stability of the carbon monoxide triple bond.
        if order.v >= 1.0 && matches!(elements, [6, 8] | [8, 6]) {
            let deltas = (sum_i - s.params.atoms[s.types[i]].valence)
                + (sum_j - s.params.atoms[s.types[j]].valence);
            let crowding = (-g.trip4 * (sum_i - order)).exp() + (-g.trip4 * (sum_j - order)).exp();
            e = e + g.trip_energy * (-g.trip2 * (order - 2.5).square()).exp() * crowding
                / (1.0 + 25.0 * (g.trip3 * deltas).exp());
        }
        energy.bond += e.v;
        for k in 0..3 {
            adjoint.bonds[index][k] += e.d[k];
        }
        adjoint.total[i] += e.d[3];
        adjoint.total[j] += e.d[4];
    }
}

/// Lone pairs of an atom: `(vlpex, number of lone pairs, missing lone pairs)`.
fn lone_pairs<const N: usize>(
    s: &System,
    atom: usize,
    total: Dual<N>,
) -> (Dual<N>, Dual<N>, Dual<N>) {
    let p = &s.params.atoms[s.types[atom]];
    let delta_e = total - p.valence_e;
    let whole = (0.5 * delta_e.v).trunc();
    let excess = delta_e - 2.0 * whole;
    let count = (-s.params.general.lp1 * (2.0 + excess).square()).exp() - whole;
    (excess, count, 0.5 * (p.valence_e - p.valence) - count)
}

fn atoms(s: &System, energy: &mut ReaxffEnergy, adjoint: &mut BondAdjoint) {
    let g = &s.params.general;
    for i in 0..s.types.len() {
        let p = &s.params.atoms[s.types[i]];
        let total_i = s.orders.total[i];

        // Lone pairs
        let [total] = Dual::inputs([total_i]);
        let missing = lone_pairs(s, i, total).2;
        let e = p.lp2 * missing / (1.0 + (-LONE_PAIR_STEEPNESS * missing).exp());
        energy.lone_pair += e.v;
        adjoint.total[i] += e.d[0];

        let mut weighted = 0.0;
        let mut pi_crowding = 0.0;
        for &(j, index) in &s.orders.neighbours[i] {
            let bond = &s.orders.bonds[index];
            let pair = s.params.pair(s.types[i], s.types[j]).bond.as_ref();
            let pair = pair.expect("bonded pairs have parameters");
            weighted += pair.ovun1 * pair.de[0] * bond.total;
            pi_crowding += corrected_delta(s, j).0 * (bond.pi + bond.pipi);

            // C₂ correction
            if p.element == 6 && s.params.atoms[s.types[j]].element == 6 {
                let [order, total] = Dual::inputs([bond.total, total_i]);
                let delta = total - p.valence;
                let excess = order - delta - 0.040 * delta.square().square() - 3.0;
                if excess.v > 0.0 {
                    let e = g.c2 * excess.square();
                    energy.lone_pair += e.v;
                    adjoint.bonds[index][0] += e.d[0];
                    adjoint.total[i] += e.d[1];
                }
            }
        }

        // Over- and under-coordination
        let [total, weighted, crowding] = Dual::inputs([total_i, weighted, pi_crowding]);
        let missing = lone_pairs(s, i, total).2;
        let delta = (total - p.valence) - missing / (1.0 + g.ovun3 * (g.ovun4 * crowding).exp());
        let rise = (p.ovun2 * delta).exp();
        let over = weighted * delta / ((delta + p.valence + 1e-8) * (1.0 + rise));
        let under = -p.ovun5 * (1.0 - (g.ovun6 * delta).exp())
            / ((1.0 + 1.0 / rise) * (1.0 + g.ovun7 * (g.ovun8 * crowding).exp()));
        let e = over + under;
        energy.coordination += e.v;
        adjoint.total[i] += e.d[0];
        for &(j, index) in &s.orders.neighbours[i] {
            let bond = &s.orders.bonds[index];
            let pair = s.params.pair(s.types[i], s.types[j]).bond.as_ref();
            let pair = pair.expect("bonded pairs have parameters");
            let (delta_j, slope_j) = corrected_delta(s, j);
            adjoint.bonds[index][0] += e.d[1] * pair.ovun1 * pair.de[0];
            adjoint.bonds[index][1] += e.d[2] * delta_j;
            adjoint.bonds[index][2] += e.d[2] * delta_j;
            adjoint.total[j] += e.d[2] * slope_j * (bond.pi + bond.pipi);
        }
    }
}

/// Over-coordination of an atom minus its missing lone pairs, and its slope.
fn corrected_delta(s: &System, atom: usize) -> (f64, f64) {
    let [total] = Dual::inputs([s.orders.total[atom]]);
    let value = total - s.params.atoms[s.types[atom]].valence - lone_pairs(s, atom, total).2;
    (value.v, value.d[0])
}

/// Angle i–j–k and its gradient with respect to `i` and `k`.
struct AngleGeometry {
    theta: f64,
    d_i: [f64; 3],
    d_k: [f64; 3],
}

fn angle_geometry(x: &[f64], i: usize, j: usize, k: usize) -> AngleGeometry {
    let (a, b) = (difference(x, j, i), difference(x, j, k));
    let normal = cross(a, b);
    let area = dot(normal, normal).sqrt();
    let theta = area.atan2(dot(a, b));
    // A straight angle has no preferred bending plane: its gradient is zero.
    let (aa, bb) = (dot(a, a), dot(b, b));
    if area < 1e-9 * (aa * bb).sqrt() {
        return AngleGeometry {
            theta,
            d_i: [0.0; 3],
            d_k: [0.0; 3],
        };
    }
    AngleGeometry {
        theta,
        d_i: cross(a, normal).map(|v| v / (aa * area)),
        d_k: cross(normal, b).map(|v| v / (bb * area)),
    }
}

fn add_angle(gradient: &mut [f64], [i, j, k]: [usize; 3], geometry: &AngleGeometry, slope: f64) {
    add_scaled(gradient, i, slope, geometry.d_i);
    add_scaled(gradient, k, slope, geometry.d_k);
    add_scaled(gradient, j, -slope, geometry.d_i);
    add_scaled(gradient, j, -slope, geometry.d_k);
}

fn angles(s: &System, energy: &mut ReaxffEnergy, adjoint: &mut BondAdjoint, gradient: &mut [f64]) {
    let g = &s.params.general;
    for j in 0..s.types.len() {
        let near = &s.orders.neighbours[j];
        if near.len() < 2 {
            continue;
        }
        let p = &s.params.atoms[s.types[j]];

        // π character of the central atom, which sets the equilibrium angle.
        let pi_sum: f64 = near
            .iter()
            .map(|&(_, b)| s.orders.bonds[b].pi + s.orders.bonds[b].pipi)
            .sum();
        let eighth: f64 = near
            .iter()
            .map(|&(_, b)| s.orders.bonds[b].total.powi(8))
            .sum();
        let [pi_sum, eighth, total] = Dual::inputs([pi_sum, eighth, s.orders.total[j]]);
        let (excess, count, _) = lone_pairs(s, j, total);
        let lone = if excess.v >= 0.0 {
            Dual::constant(0.0)
        } else {
            count
        };
        let sbo = pi_sum - (1.0 - (-eighth).exp()) * ((total - p.valence_boc) + g.val8 * lone);
        let sbo = if sbo.v <= 0.0 {
            Dual::constant(0.0)
        } else if sbo.v <= 1.0 {
            sbo.powf(g.val9)
        } else if sbo.v < 2.0 {
            2.0 - (2.0 - sbo).powf(g.val9)
        } else {
            Dual::constant(2.0)
        };
        let mut d_sbo = 0.0;

        for (n, &(i, bond_i)) in near.iter().enumerate() {
            for &(k, bond_k) in &near[n + 1..] {
                let (bo_i, bo_k) = (s.orders.bonds[bond_i].total, s.orders.bonds[bond_k].total);
                if bo_i <= ANGLE_CUT || bo_k <= ANGLE_CUT || bo_i * bo_k <= ANGLE_PRODUCT_CUT {
                    continue;
                }
                let records = s.params.angle(s.types[i], s.types[j], s.types[k]);
                if records.is_empty() {
                    continue;
                }
                let geometry = angle_geometry(s.x, i, j, k);
                let [a, b, sum_j, sbo, theta, sum_i, sum_k] = Dual::inputs([
                    bo_i - ANGLE_CUT,
                    bo_k - ANGLE_CUT,
                    s.orders.total[j],
                    sbo.v,
                    geometry.theta,
                    s.orders.total[i],
                    s.orders.total[k],
                ]);
                let mut sum = Dual::constant(0.0);
                for r in records.iter().filter(|r| r.val1.abs() > 0.001) {
                    let f7 = |order: Dual<7>| 1.0 - (-p.val3 * order.powf(r.val4)).exp();
                    let boc = sum_j - p.valence_boc;
                    let up = (g.val6 * boc).exp();
                    let f8 =
                        p.val5 - (p.val5 - 1.0) * (2.0 + up) / (1.0 + up + (-r.val7 * boc).exp());
                    let theta0 =
                        (180.0 - r.theta00 * (1.0 - (-g.val10 * (2.0 - sbo)).exp())) * RADIANS;
                    let well = (-r.val2 * (theta0 - theta).square()).exp();
                    let bend = if r.val1 >= 0.0 {
                        r.val1 * (1.0 - well)
                    } else {
                        -r.val1 * well
                    };
                    let angle = f7(a) * f7(b) * f8 * bend;

                    let delta = sum_j - p.valence;
                    let rise = (-g.pen3 * delta).exp();
                    let f9 = (2.0 + rise) / (1.0 + rise + (g.pen4 * delta).exp());
                    let penalty =
                        r.pen1 * f9 * (-g.pen2 * ((a - 2.0).square() + (b - 2.0).square())).exp();

                    let coalition = r.coa1
                        * (-g.coa3 * ((sum_i - a).square() + (sum_k - b).square())
                            - g.coa4 * ((a - 1.5).square() + (b - 1.5).square()))
                        .exp()
                        / (1.0 + (g.coa2 * (sum_j - p.valence_val)).exp());

                    energy.angle += angle.v;
                    energy.penalty += penalty.v;
                    energy.coalition += coalition.v;
                    sum = sum + angle + penalty + coalition;
                }
                adjoint.bonds[bond_i][0] += sum.d[0];
                adjoint.bonds[bond_k][0] += sum.d[1];
                adjoint.total[j] += sum.d[2];
                d_sbo += sum.d[3];
                add_angle(gradient, [i, j, k], &geometry, sum.d[4]);
                adjoint.total[i] += sum.d[5];
                adjoint.total[k] += sum.d[6];
            }
        }

        adjoint.total[j] += d_sbo * sbo.d[2];
        for &(_, index) in near {
            let order = s.orders.bonds[index].total;
            adjoint.bonds[index][0] += d_sbo * sbo.d[1] * 8.0 * order.powi(7);
            adjoint.bonds[index][1] += d_sbo * sbo.d[0];
            adjoint.bonds[index][2] += d_sbo * sbo.d[0];
        }
    }
}

const RADIANS: f64 = std::f64::consts::PI / 180.0;

fn torsions(
    s: &System,
    energy: &mut ReaxffEnergy,
    adjoint: &mut BondAdjoint,
    gradient: &mut [f64],
) {
    let g = &s.params.general;
    for (central, bond) in s.orders.bonds.iter().enumerate() {
        let (j, k) = (bond.i, bond.j);
        if bond.total <= ANGLE_CUT {
            continue;
        }
        let boc = [j, k].map(|a| s.params.atoms[s.types[a]].valence_boc);
        for &(i, bond_i) in &s.orders.neighbours[j] {
            let bo_i = s.orders.bonds[bond_i].total;
            if i == k || bo_i <= ANGLE_CUT {
                continue;
            }
            for &(l, bond_l) in &s.orders.neighbours[k] {
                let bo_l = s.orders.bonds[bond_l].total;
                if l == j || l == i || bo_l <= ANGLE_CUT || bo_i * bond.total * bo_l <= ANGLE_CUT {
                    continue;
                }
                let Some(p) = s
                    .params
                    .torsion(s.types[i], s.types[j], s.types[k], s.types[l])
                else {
                    continue;
                };
                let first = angle_geometry(s.x, i, j, k);
                let second = angle_geometry(s.x, j, k, l);
                let (omega, d_omega) = dihedral(s.x, [i, j, k, l]);
                let [a, b, c, pi, sum_j, sum_k, theta_j, theta_k, omega] = Dual::inputs([
                    bo_i - ANGLE_CUT,
                    bond.total - ANGLE_CUT,
                    bo_l - ANGLE_CUT,
                    bond.pi,
                    s.orders.total[j],
                    s.orders.total[k],
                    first.theta,
                    second.theta,
                    omega,
                ]);
                let present = |order: Dual<9>| 1.0 - (-g.tor2 * order).exp();
                let crowding = sum_j + sum_k - (boc[0] + boc[1]);
                let rise = (-g.tor3 * crowding).exp();
                let f11 = (2.0 + rise) / (1.0 + rise + (g.tor4 * crowding).exp());
                let double = (p.tor1 * (2.0 - pi - f11).square()).exp();
                let sines = theta_j.sin() * theta_k.sin();
                let wave = 0.5
                    * (p.v[0] * (1.0 + omega.cos())
                        + p.v[1] * double * (1.0 - (2.0 * omega).cos())
                        + p.v[2] * (1.0 + (3.0 * omega).cos()));
                let torsion = present(a) * present(b) * present(c) * sines * wave;
                let near = |order: Dual<9>| (order - 1.5).square();
                let conjugation = p.cot1
                    * (-g.cot2 * (near(a) + near(b) + near(c))).exp()
                    * (1.0 - omega.sin().square() * sines);
                energy.torsion += torsion.v;
                energy.conjugation += conjugation.v;

                let e = torsion + conjugation;
                adjoint.bonds[bond_i][0] += e.d[0];
                adjoint.bonds[central][0] += e.d[1];
                adjoint.bonds[bond_l][0] += e.d[2];
                adjoint.bonds[central][1] += e.d[3];
                adjoint.total[j] += e.d[4];
                adjoint.total[k] += e.d[5];
                add_angle(gradient, [i, j, k], &first, e.d[6]);
                add_angle(gradient, [j, k, l], &second, e.d[7]);
                for (atom, direction) in [i, j, k, l].into_iter().zip(d_omega) {
                    add_scaled(gradient, atom, e.d[8], direction);
                }
            }
        }
    }
}

/// Dihedral angle i–j–k–l and its gradient for the four atoms.
fn dihedral(x: &[f64], [i, j, k, l]: [usize; 4]) -> (f64, [[f64; 3]; 4]) {
    let (b1, b2, b3) = (
        difference(x, i, j),
        difference(x, j, k),
        difference(x, k, l),
    );
    let (m, n) = (cross(b1, b2), cross(b2, b3));
    let (mm, nn, length) = (dot(m, m), dot(n, n), dot(b2, b2).sqrt());
    // With three atoms in line the dihedral is undefined and its terms vanish.
    if mm < 1e-16 || nn < 1e-16 {
        return (0.0, [[0.0; 3]; 4]);
    }
    let omega = (length * dot(b1, n)).atan2(dot(m, n));
    let d_i = m.map(|v| -v * length / mm);
    let d_l = n.map(|v| v * length / nn);
    let (s, t) = (
        dot(b1, b2) / (length * length),
        dot(b3, b2) / (length * length),
    );
    let d_j = std::array::from_fn(|d| -d_i[d] - s * d_i[d] + t * d_l[d]);
    let d_k = std::array::from_fn(|d| -d_l[d] + s * d_i[d] - t * d_l[d]);
    (omega, [d_i, d_j, d_k, d_l])
}

fn hydrogen_bonds(
    s: &System,
    energy: &mut ReaxffEnergy,
    adjoint: &mut BondAdjoint,
    gradient: &mut [f64],
) {
    let heavy = |atom: usize| s.params.atoms[s.types[atom]].hbond_heavy;
    for h in 0..s.types.len() {
        for &(donor, index) in &s.orders.neighbours[h] {
            let order = s.orders.bonds[index].total;
            if !heavy(donor) || order < DONOR_CUT {
                continue;
            }
            for z in (0..s.types.len()).filter(|&z| z != donor && z != h && heavy(z)) {
                let Some(p) = s
                    .params
                    .hydrogen_bond(s.types[donor], s.types[h], s.types[z])
                else {
                    continue;
                };
                let r = distance(s.x, h, z);
                if r > HYDROGEN_BOND_CUT {
                    continue;
                }
                let geometry = angle_geometry(s.x, donor, h, z);
                let [order, theta, r_hz] = Dual::inputs([order, geometry.theta, r]);
                let e = p.hb1
                    * (1.0 - (-p.hb2 * order).exp())
                    * (0.5 * theta).sin().square().square()
                    * (-p.hb3 * (p.r0 / r_hz + r_hz * (1.0 / p.r0) - 2.0)).exp();
                energy.hydrogen_bond += e.v;
                adjoint.bonds[index][0] += e.d[0];
                add_angle(gradient, [donor, h, z], &geometry, e.d[1]);
                add_radial(s.x, h, z, r, e.d[2], gradient);
            }
        }
    }
}
