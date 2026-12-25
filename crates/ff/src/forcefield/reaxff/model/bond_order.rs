//! Continuous bond orders from interatomic distances.
//!
//! The uncorrected order of a pair is a sum of σ, π and ππ exponentials of
//! the distance. The corrected order also depends on how crowded both atoms
//! are (over-coordination and 1–3 corrections), so that the valence of an atom
//! is shared among its neighbours.

use super::dual::Dual;
use super::params::{Bond as BondParams, ReaxffForceField};

/// One bond of the molecule, with corrected orders.
#[derive(Debug, Clone)]
pub struct Bond {
    /// Atom indices, `i < j`.
    pub i: usize,
    /// Second atom.
    pub j: usize,
    /// Distance (Å).
    pub distance: f64,
    /// Total bond order.
    pub total: f64,
    /// π component.
    pub pi: f64,
    /// ππ component.
    pub pipi: f64,
    /// ∂(total, π, ππ)/∂(total′, π′, ππ′, Σ′ᵢ, Σ′ⱼ) of the correction.
    correction: [[f64; 5]; 3],
    /// ∂(total′, π′, ππ′)/∂r.
    slope: [f64; 3],
}

/// Bonds of a molecule and the sum of bond orders of each atom.
#[derive(Debug, Clone)]
pub struct BondOrders {
    /// Pairs with a bond order above the cutoff of the force field.
    pub bonds: Vec<Bond>,
    /// Sum of the corrected bond orders of each atom.
    pub total: Vec<f64>,
    /// For each atom, its bonds as `(neighbour, index in bonds)`.
    pub(super) neighbours: Vec<Vec<(usize, usize)>>,
}

/// ∂E/∂(bond orders) collected by the energy terms.
pub(super) struct BondAdjoint {
    /// Per bond: total, π, ππ.
    pub bonds: Vec<[f64; 3]>,
    /// Per atom: sum of bond orders.
    pub total: Vec<f64>,
}

impl BondAdjoint {
    pub fn new(orders: &BondOrders) -> Self {
        Self {
            bonds: vec![[0.0; 3]; orders.bonds.len()],
            total: vec![0.0; orders.total.len()],
        }
    }
}

/// Compute the corrected bond orders of a molecule.
///
/// # Errors
///
/// Returns an error for an element without parameters or a malformed geometry.
pub fn compute_bond_orders(
    positions_flat: &[f64],
    elements: &[u8],
    params: &ReaxffForceField,
) -> Result<BondOrders, String> {
    super::energy::check_geometry(positions_flat, elements)?;
    Ok(bond_orders(
        positions_flat,
        &params.types(elements)?,
        params,
    ))
}

pub(super) fn bond_orders(x: &[f64], types: &[usize], params: &ReaxffForceField) -> BondOrders {
    let n = types.len();
    let cut = params.general.bond_cut;
    let mut bonds = Vec::new();
    let mut raw_total = vec![0.0; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let Some(bond) = &params.pair(types[i], types[j]).bond else {
                continue;
            };
            let r = super::energy::distance(x, i, j);
            let mut order = [0.0; 3];
            let mut slope = [0.0; 3];
            for (k, component) in bond.orders.iter().enumerate() {
                if let Some((r0, p1, p2)) = component {
                    let exponent = p1 * (r / r0).powf(*p2);
                    // The σ prefactor makes the order start at zero at the cutoff.
                    let scale = if k == 0 { 1.0 + cut } else { 1.0 };
                    order[k] = scale * exponent.exp();
                    slope[k] = order[k] * exponent * p2 / r;
                }
            }
            let total = order.iter().sum::<f64>() - cut;
            if total < 0.0 {
                continue;
            }
            raw_total[i] += total;
            raw_total[j] += total;
            bonds.push(Bond {
                i,
                j,
                distance: r,
                total,
                pi: order[1],
                pipi: order[2],
                correction: [[0.0; 5]; 3],
                slope: [slope.iter().sum(), slope[1], slope[2]],
            });
        }
    }

    let mut total = vec![0.0; n];
    let mut neighbours = vec![Vec::new(); n];
    for (index, bond) in bonds.iter_mut().enumerate() {
        let (i, j) = (bond.i, bond.j);
        let input = [bond.total, bond.pi, bond.pipi, raw_total[i], raw_total[j]];
        let pair = params.pair(types[i], types[j]).bond.as_ref();
        let corrected = correct(
            Dual::inputs(input),
            [types[i], types[j]],
            pair.expect("bonded pairs have parameters"),
            params,
        );
        [bond.total, bond.pi, bond.pipi] = corrected.map(|value| value.v);
        bond.correction = corrected.map(|value| value.d);
        total[i] += bond.total;
        total[j] += bond.total;
        neighbours[i].push((j, index));
        neighbours[j].push((i, index));
    }
    BondOrders {
        bonds,
        total,
        neighbours,
    }
}

/// Corrected (total, π, ππ) from the uncorrected orders and atomic sums.
fn correct(
    [order, pi, pipi, sum_i, sum_j]: [Dual<5>; 5],
    types: [usize; 2],
    bond: &BondParams,
    params: &ReaxffForceField,
) -> [Dual<5>; 3] {
    let g = &params.general;
    let atoms = types.map(|t| &params.atoms[t]);
    let one = Dual::constant(1.0);

    let over = if bond.correct_over {
        let delta = [sum_i - atoms[0].valence, sum_j - atoms[1].valence];
        let f2 = (-g.boc1 * delta[0]).exp() + (-g.boc1 * delta[1]).exp();
        let f3 = (0.5 * ((-g.boc2 * delta[0]).exp() + (-g.boc2 * delta[1]).exp())).ln()
            * (-1.0 / g.boc2);
        let half = |valence: f64| 0.5 * (f2 + valence) / (f2 + f3 + valence);
        half(atoms[0].valence) + half(atoms[1].valence)
    } else {
        one
    };
    let angular = if bond.correct_13 {
        let factor = |sum: Dual<5>, valence: f64| {
            let exponent = -bond.boc3 * (bond.boc4 * order.square() - (sum - valence)) + bond.boc5;
            1.0 / (1.0 + exponent.exp())
        };
        factor(sum_i, atoms[0].valence_boc) * factor(sum_j, atoms[1].valence_boc)
    } else {
        one
    };
    let scale = over * angular;
    [order * scale, pi * scale * over, pipi * scale * over]
}

/// Turn ∂E/∂(bond orders) into Cartesian gradient contributions.
pub(super) fn add_bond_gradient(
    x: &[f64],
    orders: &BondOrders,
    adjoint: &BondAdjoint,
    gradient: &mut [f64],
) {
    let mut raw = vec![[0.0; 3]; orders.bonds.len()];
    let mut raw_total = vec![0.0; orders.total.len()];
    for ((bond, own), raw) in orders.bonds.iter().zip(&adjoint.bonds).zip(&mut raw) {
        let weights = [
            own[0] + adjoint.total[bond.i] + adjoint.total[bond.j],
            own[1],
            own[2],
        ];
        let column = |c: usize| -> f64 { (0..3).map(|k| weights[k] * bond.correction[k][c]).sum() };
        *raw = [column(0), column(1), column(2)];
        raw_total[bond.i] += column(3);
        raw_total[bond.j] += column(4);
    }
    for (bond, raw) in orders.bonds.iter().zip(&raw) {
        let slope = (raw[0] + raw_total[bond.i] + raw_total[bond.j]) * bond.slope[0]
            + raw[1] * bond.slope[1]
            + raw[2] * bond.slope[2];
        super::energy::add_radial(x, bond.i, bond.j, bond.distance, slope, gradient);
    }
}
