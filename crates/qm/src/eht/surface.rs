//! Potential-energy surface of the Extended Hückel method (ASED-MO).
//!
//! The sum of the occupied orbital energies has no repulsion between atoms, so
//! alone it is not a geometry surface. Adding the bare `Z_i Z_j / R` is not
//! right either: the orbital energies are those of the valence electrons, which
//! already screen the nuclei, and the unscreened term makes every bond
//! dissociate. This module uses the atom superposition and electron
//! delocalization form of A. B. Anderson:
//!
//! ```text
//! E(R)  = Σ_k n_k ε_k(R) + Σ_{i<j} E_rep(i, j)
//! E_rep = Z_j · [ Z_i / R − ∫ ρ_i(r) / |R_j − r| dr ]
//! H_ab  = ½ · 2.25 · exp(−0.13 R) · S_ab · (H_aa + H_bb)      (R in Å)
//! ```
//!
//! `Z` are the core charges (the valence electron counts) and `ρ_i` is the
//! spherical valence density of the neutral atom `i`, the more electronegative
//! of the pair, built from the same Slater exponents as the orbital basis. No
//! parameter is fitted here: 2.25 and 0.13 Å⁻¹ are the constants in common use
//! for ASED-MO.
//!
//! References: A. B. Anderson and R. Hoffmann, J. Chem. Phys. 60, 4271 (1974);
//! A. B. Anderson, J. Chem. Phys. 62, 1187 (1975).

use super::basis::build_basis;
use super::hamiltonian::build_hamiltonian;
use super::overlap::build_overlap_matrix;
use super::params::{analyze_eht_support, get_params, EhtParams};
use super::solver::{atom_valence_electrons, solve_generalized_eigenproblem};

const BOHR_ANGSTROM: f64 = 0.529_177_210_9;
const HARTREE_EV: f64 = 27.211_386_245_988;

/// Wolfsberg-Helmholtz constant of the geometry surface at `R = 0`.
const K_ZERO: f64 = 2.25;
/// Decay of the Wolfsberg-Helmholtz constant with the distance (Å⁻¹).
const K_DECAY: f64 = 0.13;

/// Electrons of the neutral atom in each orbital of its EHT set: `s` first,
/// then `d`, then `p`.
fn occupations(params: &EhtParams, electrons: usize) -> Vec<f64> {
    let mut left = electrons as f64;
    let mut occupation = vec![0.0; params.orbitals.len()];
    for l in [0u8, 2, 1] {
        for (n, orbital) in occupation.iter_mut().zip(params.orbitals) {
            if orbital.l == l {
                *n = left.min(f64::from(2 * (2 * l + 1)));
                left -= *n;
            }
        }
    }
    occupation
}

/// Potential (hartree) at `r` (bohr) of one electron in the spherical density
/// of a normalized Slater orbital `r^(n−1) e^(−ζr)`.
fn slater_potential(n: u8, zeta: f64, r: f64) -> f64 {
    let m = 2 * i32::from(n);
    let x = 2.0 * zeta * r;
    // Σ_{k<m} x^k/k! and Σ_{k≤m} x^k/k!
    let (mut term, mut partial) = (1.0, 0.0);
    for k in 0..m {
        partial += term;
        term *= x / f64::from(k + 1);
    }
    let full = partial + term;
    let decay = (-x).exp();
    (1.0 - decay * full) / r + 2.0 * zeta / f64::from(m) * decay * partial
}

/// Screened repulsion (eV) between two neutral atoms `distance` Å apart.
fn pair_repulsion(a: u8, b: u8, distance: f64) -> f64 {
    let (Some(pa), Some(pb)) = (get_params(a), get_params(b)) else {
        return 0.0; // unsupported elements are rejected before this point
    };
    // The deeper valence s level marks the more electronegative atom.
    let depth = |p: &EhtParams| p.orbitals.first().map_or(0.0, |orbital| orbital.vsip);
    let (dense, density_params, probe) = if depth(pa) <= depth(pb) {
        (a, pa, b)
    } else {
        (b, pb, a)
    };
    let electrons = atom_valence_electrons(dense);
    let r = distance / BOHR_ANGSTROM;
    let screening: f64 = occupations(density_params, electrons)
        .iter()
        .zip(density_params.orbitals)
        .map(|(n, orbital)| n * slater_potential(orbital.n, orbital.zeta, r))
        .sum();
    HARTREE_EV * atom_valence_electrons(probe) as f64 * (electrons as f64 / r - screening)
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// ASED-MO energy (eV) of a geometry in Å.
pub(super) fn surface_energy(elements: &[u8], positions: &[[f64; 3]]) -> Result<f64, String> {
    crate::validation::validate_geometry(elements, positions)?;
    let support = analyze_eht_support(elements);
    if !support.unsupported_elements.is_empty() {
        return Err(support.warnings.join(" "));
    }

    let basis = build_basis(elements, positions);
    let s = build_overlap_matrix(&basis);
    let mut h = build_hamiltonian(&basis, &s, Some(1.0));
    for i in 0..basis.len() {
        for j in 0..basis.len() {
            let (a, b) = (basis[i].atom_index, basis[j].atom_index);
            if a != b {
                let r = distance(&positions[a], &positions[b]);
                h[(i, j)] *= K_ZERO * (-K_DECAY * r).exp();
            }
        }
    }
    let (energies, _) = solve_generalized_eigenproblem(&h, &s);
    let mut left: usize = elements.iter().map(|&z| atom_valence_electrons(z)).sum();
    let mut energy = 0.0;
    for level in energies.iter() {
        let occupation = left.min(2);
        energy += occupation as f64 * level;
        left -= occupation;
    }

    for i in 0..elements.len() {
        for j in (i + 1)..elements.len() {
            let r = distance(&positions[i], &positions[j]);
            if r > 1e-10 {
                energy += pair_repulsion(elements[i], elements[j], r);
            }
        }
    }
    Ok(energy)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slater_potential_has_the_right_limits() {
        // Far away: a unit point charge. At the nucleus: <1/r> = ζ/n.
        assert!((slater_potential(2, 1.625, 40.0) - 1.0 / 40.0).abs() < 1e-12);
        assert!((slater_potential(2, 1.625, 1e-4) - 1.625 / 2.0).abs() < 1e-3);
        assert!((slater_potential(1, 1.3, 1e-4) - 1.3).abs() < 1e-3);
    }

    #[test]
    fn neutral_atoms_do_not_repel_far_apart_but_do_when_close() {
        for (a, b) in [(1, 1), (8, 1), (6, 8), (26, 6)] {
            assert!(pair_repulsion(a, b, 12.0).abs() < 1e-3, "{a}-{b}");
            assert!(pair_repulsion(a, b, 0.4) > 1.0, "{a}-{b}");
            assert_eq!(pair_repulsion(a, b, 1.3), pair_repulsion(b, a, 1.3));
        }
    }

    #[test]
    fn occupations_hold_every_valence_electron() {
        for z in [1u8, 6, 8, 17, 26, 30] {
            let electrons = atom_valence_electrons(z);
            let total: f64 = occupations(get_params(z).unwrap(), electrons).iter().sum();
            assert!((total - electrons as f64).abs() < 1e-12, "Z={z}: {total}");
        }
    }
}
