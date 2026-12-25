//! ReaxFF energy, charges and analytical gradient.

use super::bond_order::{add_bond_gradient, bond_orders, BondAdjoint};
use super::params::ReaxffForceField;
use super::{bonded, nonbonded};

/// ReaxFF energy terms (kcal/mol) and charges of one geometry.
#[derive(Debug, Clone, Default)]
pub struct ReaxffTerms {
    /// Bond energy, with the triple-bond stabilisation.
    pub bond: f64,
    /// Over- and under-coordination.
    pub coordination: f64,
    /// Lone pairs, with the C₂ correction.
    pub lone_pair: f64,
    /// Valence angles.
    pub angle: f64,
    /// Penalty of two double bonds sharing an atom.
    pub penalty: f64,
    /// Three-body conjugation.
    pub coalition: f64,
    /// Hydrogen bonds.
    pub hydrogen_bond: f64,
    /// Torsions.
    pub torsion: f64,
    /// Four-body conjugation.
    pub conjugation: f64,
    /// Shielded van der Waals.
    pub van_der_waals: f64,
    /// Shielded Coulomb interaction of the atomic charges.
    pub coulomb: f64,
    /// Energy to charge the atoms (χq + ηq²).
    pub polarization: f64,
    /// Atomic charges (e).
    pub charges: Vec<f64>,
}

impl ReaxffTerms {
    /// Sum of the terms that depend on bond orders, hydrogen bonds included.
    pub fn bonded(&self) -> f64 {
        self.bond
            + self.coordination
            + self.lone_pair
            + self.angle
            + self.penalty
            + self.coalition
            + self.hydrogen_bond
            + self.torsion
            + self.conjugation
    }

    /// Electrostatic energy: Coulomb interaction and atomic polarization.
    pub fn electrostatic(&self) -> f64 {
        self.coulomb + self.polarization
    }

    /// Every term with its name, in kcal/mol.
    pub fn by_name(&self) -> [(&'static str, f64); 12] {
        [
            ("bond", self.bond),
            ("coordination", self.coordination),
            ("lone_pair", self.lone_pair),
            ("angle", self.angle),
            ("penalty", self.penalty),
            ("coalition", self.coalition),
            ("hydrogen_bond", self.hydrogen_bond),
            ("torsion", self.torsion),
            ("conjugation", self.conjugation),
            ("van_der_waals", self.van_der_waals),
            ("coulomb", self.coulomb),
            ("polarization", self.polarization),
        ]
    }

    /// Total energy (kcal/mol). The zero is isolated neutral atoms.
    pub fn total(&self) -> f64 {
        self.bonded() + self.van_der_waals + self.electrostatic()
    }
}

/// ReaxFF energy terms of a neutral molecule (coordinates in Å).
///
/// # Errors
///
/// Returns an error for an empty or malformed geometry, coincident atoms or an
/// element without parameters.
pub fn compute_reaxff_energy(
    positions_flat: &[f64],
    elements: &[u8],
    params: &ReaxffForceField,
) -> Result<ReaxffTerms, String> {
    evaluate(positions_flat, elements, params).map(|(energy, _)| energy)
}

/// ReaxFF energy terms (kcal/mol) and the analytical gradient of their sum
/// (kcal/mol/Å).
///
/// The gradient includes the response of the charges to the geometry.
///
/// # Errors
///
/// The same as [`compute_reaxff_energy`].
pub fn compute_reaxff_energy_and_gradient(
    positions_flat: &[f64],
    elements: &[u8],
    params: &ReaxffForceField,
) -> Result<(ReaxffTerms, Vec<f64>), String> {
    evaluate(positions_flat, elements, params)
}

fn evaluate(
    x: &[f64],
    elements: &[u8],
    params: &ReaxffForceField,
) -> Result<(ReaxffTerms, Vec<f64>), String> {
    check_geometry(x, elements)?;
    let types = params.types(elements)?;
    let mut energy = ReaxffTerms::default();
    let mut gradient = vec![0.0; x.len()];

    let orders = bond_orders(x, &types, params);
    let mut adjoint = BondAdjoint::new(&orders);
    let system = bonded::System {
        x,
        types: &types,
        params,
        orders: &orders,
    };
    bonded::add_bonded(&system, &mut energy, &mut adjoint, &mut gradient);
    add_bond_gradient(x, &orders, &adjoint, &mut gradient);
    nonbonded::add_van_der_waals(x, &types, params, &mut energy, &mut gradient);
    nonbonded::add_electrostatics(x, &types, params, &mut energy, &mut gradient)?;
    Ok((energy, gradient))
}

/// Reject geometries for which the energy is not defined.
pub(in crate::forcefield::reaxff) fn check_geometry(
    x: &[f64],
    elements: &[u8],
) -> Result<(), String> {
    let n = elements.len();
    if n == 0 {
        return Err("ReaxFF requires at least one atom".into());
    }
    if x.len() != 3 * n {
        return Err(format!("positions length {} != 3 * atoms {n}", x.len()));
    }
    if x.iter().any(|value| !value.is_finite()) {
        return Err("positions must be finite".into());
    }
    for i in 0..n {
        for j in (i + 1)..n {
            if distance(x, i, j) < 1e-3 {
                return Err(format!("atoms {i} and {j} are at the same position"));
            }
        }
    }
    Ok(())
}

pub(super) fn difference(x: &[f64], i: usize, j: usize) -> [f64; 3] {
    std::array::from_fn(|d| x[3 * j + d] - x[3 * i + d])
}

pub(super) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub(in crate::forcefield::reaxff) fn distance(x: &[f64], i: usize, j: usize) -> f64 {
    let d = difference(x, i, j);
    dot(d, d).sqrt()
}

/// Add `scale · v` to the gradient of atom `i`.
pub(super) fn add_scaled(gradient: &mut [f64], i: usize, scale: f64, v: [f64; 3]) {
    for d in 0..3 {
        gradient[3 * i + d] += scale * v[d];
    }
}

/// Add the gradient of a function of the distance `r` with slope `dE/dr`.
pub(super) fn add_radial(x: &[f64], i: usize, j: usize, r: f64, slope: f64, gradient: &mut [f64]) {
    let d = difference(x, i, j);
    add_scaled(gradient, i, -slope / r, d);
    add_scaled(gradient, j, slope / r, d);
}
