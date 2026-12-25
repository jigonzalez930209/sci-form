//! ReaxFF van der Waals and electrostatic terms.
//!
//! Both act between all pairs, bonded ones included: the shielding keeps them
//! finite at bonding distances, and a taper takes them to zero at the cutoff.

use super::energy::{add_radial, distance, ReaxffTerms};
use super::params::ReaxffForceField;
use crate::forcefield::reaxff::eem::{
    charge_matrix, shielded_coulomb, solve_charges, EemAtomParams,
};
use crate::forcefield::reaxff::taper::{taper_derivative, taper_function};

/// Coulomb constant of the ReaxFF energy (kcal·Å/(mol·e²)).
const COULOMB_KCAL: f64 = 332.063_71;
/// eV to kcal/mol, as used by the reference for the charge energy.
const EV_TO_KCAL: f64 = 23.02;

pub(super) fn add_van_der_waals(
    x: &[f64],
    types: &[usize],
    params: &ReaxffForceField,
    energy: &mut ReaxffTerms,
    gradient: &mut [f64],
) {
    let g = &params.general;
    for i in 0..types.len() {
        for j in (i + 1)..types.len() {
            let r = distance(x, i, j);
            if r >= g.cutoff {
                continue;
            }
            let p = params.pair(types[i], types[j]);
            let shielded = r.powf(g.vdw1) + p.gamma_w.powf(-g.vdw1);
            let f13 = shielded.powf(1.0 / g.vdw1);
            let d_f13 = f13 / shielded * r.powf(g.vdw1 - 1.0);
            let half = (0.5 * p.alpha * (1.0 - f13 / p.r_vdw)).exp();
            let morse = p.d * (half * half - 2.0 * half);
            let d_morse = -p.d * p.alpha / p.r_vdw * (half * half - half) * d_f13;
            let tap = taper_function(r, g.cutoff);
            energy.van_der_waals += tap * morse;
            let slope = tap * d_morse + taper_derivative(r, g.cutoff) * morse;
            add_radial(x, i, j, r, slope, gradient);
        }
    }
}

pub(super) fn add_electrostatics(
    x: &[f64],
    types: &[usize],
    params: &ReaxffForceField,
    energy: &mut ReaxffTerms,
    gradient: &mut [f64],
) -> Result<(), String> {
    let n = types.len();
    let cutoff = params.general.cutoff;
    let atoms: Vec<EemAtomParams> = types
        .iter()
        .map(|&t| {
            let p = &params.atoms[t];
            EemAtomParams {
                chi: p.chi,
                eta: p.eta,
                gamma: p.gamma,
            }
        })
        .collect();
    let system = charge_matrix(x, &atoms, Some(cutoff)).lu();
    let q = solve_charges(&system, &atoms, 0.0)?;

    // The energy is not evaluated with exactly the constants that define the
    // charges, so its derivative with respect to them is not zero: `response`
    // carries it into the gradient.
    let mut potential = nalgebra::DVector::zeros(n + 1);
    for i in 0..n {
        let p = &atoms[i];
        energy.polarization += EV_TO_KCAL * (p.chi * q[i] + p.eta * q[i] * q[i]);
        potential[i] += EV_TO_KCAL * (p.chi + 2.0 * p.eta * q[i]);
    }
    let mut pairs = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            let r = distance(x, i, j);
            if r >= cutoff {
                continue;
            }
            let (value, slope) = shielded_coulomb(&atoms[i], &atoms[j], r, Some(cutoff));
            let scale = COULOMB_KCAL / crate::forcefield::reaxff::eem::COULOMB_EV_ANGSTROM;
            energy.coulomb += scale * q[i] * q[j] * value;
            potential[i] += scale * q[j] * value;
            potential[j] += scale * q[i] * value;
            pairs.push((i, j, r, slope, scale));
        }
    }
    let response = system
        .solve(&potential)
        .ok_or("EEM linear system is singular")?;
    for (i, j, r, slope, scale) in pairs {
        let weight = scale * q[i] * q[j] - response[i] * q[j] - response[j] * q[i];
        add_radial(x, i, j, r, weight * slope, gradient);
    }
    energy.charges = q;
    Ok(())
}
