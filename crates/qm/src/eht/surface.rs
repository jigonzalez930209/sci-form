//! Potential-energy surface of the Extended Hückel method.
//!
//! The sum of the occupied orbital energies has no repulsion between atoms, so
//! alone it is not a geometry surface. This module follows G. Calzaferri,
//! L. Forss and I. Kamber, J. Phys. Chem. 93, 5366 (1989), who corrected the
//! ASED form of A. B. Anderson, J. Chem. Phys. 62, 1187 (1975):
//!
//! ```text
//! E    = Σ_ij P_ij H⁰_ij + ½ Σ_AB γ_AB q_A q_B − T S + Σ_{A<B} E_rep(A, B)
//! H⁰_ij = ½ K S_ij (H_ii + H_jj),   K = 1 + κ + Δ² − Δ⁴ κ,   Δ = (H_ii − H_jj)/(H_ii + H_jj)
//! E_rep = Z_A Z_B / R − ½ [ Z_A ∫ρ_B/|R_A − r| dr + Z_B ∫ρ_A/|R_B − r| dr ]
//! ```
//!
//! `Z` are the core charges (the valence electron counts) and `ρ` the spherical
//! valence densities of the neutral atoms.
//!
//! The orbital energies must follow the atomic charges. With fixed ones,
//! pulling C⁺ and F⁻ apart costs nothing and polar bonds break. The 1989 paper
//! iterates `H_ii(q)`; here the same effect is the second-order term in the
//! Mulliken charges `q`, which keeps the energy variational, so the gradient is
//! analytic. `γ_AB` is the Klopman–Ohno function of the GFN1-xTB hardnesses. The
//! occupations are those of 300 K (`T S` is zero for a molecule with a gap).
//!
//! Hoffmann's orbital parameters give no usable angles (water comes out
//! linear), so H, B, C, N, O, F, Si, P, S, Cl, Br and I have their own set,
//! [`GEOMETRY_PARAMS`], fitted to experimental geometries. It is used for this
//! surface only: orbitals, gaps and populations keep the standard parameters.
//! Metals use their standard parameters here too, and are not validated.

use nalgebra::{DMatrix, DVector, SymmetricEigen};

use super::basis::{build_basis, sto3g_expansion, AtomicOrbital};
use super::overlap::{build_cross_overlap, build_overlap_matrix};
use super::params::{analyze_eht_support, get_params, EhtParams};
use super::solver::atom_valence_electrons;

const BOHR_ANGSTROM: f64 = 0.529_177_210_9;
const HARTREE_EV: f64 = 27.211_386_245_988;
/// e²/(4πε₀) in eV·Å.
const COULOMB_EV_ANGSTROM: f64 = HARTREE_EV * BOHR_ANGSTROM;

/// κ of the weighted Wolfsberg-Helmholtz formula (fitted with
/// [`GEOMETRY_PARAMS`]; the usual value for orbital energies is 0.75).
const KAPPA: f64 = 0.658;
/// Electronic temperature (eV), 300 K.
const KT: f64 = 0.025_852;
/// Convergence of the atomic charges (e).
const CHARGE_TOL: f64 = 1e-10;
const MAX_CYCLES: usize = 300;

/// `(Z, H_ss, ζ_s, H_pp, ζ_p)` in eV and bohr⁻¹ for the geometry surface.
///
/// Fitted by least squares to the bond lengths, angles and force constants of
/// 40 small molecules, with a penalty that keeps them near the standard
/// values. The 12 molecules of `held_out_molecules_match_experiment` were not
/// used in the fit.
const GEOMETRY_PARAMS: [(u8, f64, f64, f64, f64); 12] = [
    (1, -13.600, 1.571, 0.0, 0.0),
    (5, -15.100, 1.768, -8.560, 1.650),
    (6, -18.757, 1.816, -10.399, 2.106),
    (7, -23.482, 2.514, -13.834, 2.192),
    (8, -31.346, 3.061, -18.381, 2.307),
    (9, -33.786, 2.250, -22.247, 2.632),
    (14, -17.623, 1.689, -8.529, 1.606),
    (15, -18.422, 2.133, -11.826, 1.983),
    (16, -18.239, 2.315, -10.656, 2.006),
    (17, -23.158, 2.079, -15.093, 2.223),
    (35, -22.578, 2.673, -12.522, 2.375),
    (53, -19.577, 2.666, -10.672, 2.439),
];

/// `(H_ii, ζ)` of an orbital on the geometry surface.
fn geometry_orbital(z: u8, l: u8, standard: (f64, f64)) -> (f64, f64) {
    match (GEOMETRY_PARAMS.iter().find(|p| p.0 == z), l) {
        (Some(p), 0) => (p.1, p.2),
        (Some(p), 1) => (p.3, p.4),
        _ => standard,
    }
}

/// Atomic hardness (eV): the GFN1-xTB Hubbard parameter. Its table ends at
/// Z = 86; heavier elements take the value of the element above them.
fn hardness(z: u8) -> f64 {
    let z = if z > 86 { z - 32 } else { z };
    let hubbard = crate::xtb::gfn1_params::get_gfn1_params(z).map_or(0.4, |p| p.hubbard);
    hubbard * HARTREE_EV
}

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
/// of a normalized Slater orbital `r^(n−1) e^(−ζr)`, and its derivative.
fn slater_potential(n: u8, zeta: f64, r: f64) -> (f64, f64) {
    let m = 2 * i32::from(n);
    let x = 2.0 * zeta * r;
    // Σ_{k<m} x^k/k! and Σ_{k≤m} x^k/k!
    let (mut term, mut partial) = (1.0, 0.0);
    for k in 0..m {
        partial += term;
        term *= x / f64::from(k + 1);
    }
    let decay = (-x).exp();
    let enclosed = 1.0 - decay * (partial + term);
    let potential = enclosed / r + 2.0 * zeta / f64::from(m) * decay * partial;
    (potential, -enclosed / (r * r))
}

/// Screened repulsion (eV) between two neutral atoms `distance` Å apart, and
/// its derivative (eV/Å).
fn pair_repulsion(a: u8, b: u8, distance: f64) -> (f64, f64) {
    let (Some(pa), Some(pb)) = (get_params(a), get_params(b)) else {
        return (0.0, 0.0); // unsupported elements are rejected before this point
    };
    let r = distance / BOHR_ANGSTROM;
    // Core `probe` in the field of the neutral atom `z`.
    let one_way = |z: u8, params: &EhtParams, probe: u8| {
        let electrons = atom_valence_electrons(z);
        let mut field = (electrons as f64 / r, -(electrons as f64) / (r * r));
        for (n, orbital) in occupations(params, electrons).iter().zip(params.orbitals) {
            let (_, zeta) = geometry_orbital(z, orbital.l, (orbital.vsip, orbital.zeta));
            let (v, dv) = slater_potential(orbital.n, zeta, r);
            field.0 -= n * v;
            field.1 -= n * dv;
        }
        let charge = atom_valence_electrons(probe) as f64;
        (charge * field.0, charge * field.1)
    };
    let (ab, ba) = (one_way(a, pa, b), one_way(b, pb, a));
    (
        0.5 * HARTREE_EV * (ab.0 + ba.0),
        0.5 * HARTREE_EV / BOHR_ANGSTROM * (ab.1 + ba.1),
    )
}

/// Klopman–Ohno interaction (eV) of two unit charges, and its derivative.
fn ohno(ua: f64, ub: f64, distance: f64) -> (f64, f64) {
    let rho = COULOMB_EV_ANGSTROM * 0.5 * (1.0 / ua + 1.0 / ub);
    let d2 = distance * distance + rho * rho;
    let gamma = COULOMB_EV_ANGSTROM / d2.sqrt();
    (gamma, -gamma * distance / d2)
}

fn distance(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Occupations (0–2) of the levels at temperature `KT`, and the entropy term
/// `−T S` (eV).
fn fermi_occupations(levels: &DVector<f64>, electrons: f64) -> (Vec<f64>, f64) {
    let fraction = |e: f64, mu: f64| 1.0 / (((e - mu) / KT).min(500.0).exp() + 1.0);
    let (mut low, mut high) = (levels.min() - 1.0, levels.max() + 1.0);
    for _ in 0..80 {
        let mu = 0.5 * (low + high);
        let count: f64 = levels.iter().map(|&e| 2.0 * fraction(e, mu)).sum();
        if count < electrons {
            low = mu;
        } else {
            high = mu;
        }
    }
    let mu = 0.5 * (low + high);
    let term = |x: f64| if x > 0.0 { x * x.ln() } else { 0.0 };
    let f: Vec<f64> = levels.iter().map(|&e| fraction(e, mu)).collect();
    let entropy = 2.0 * KT * f.iter().map(|&x| term(x) + term(1.0 - x)).sum::<f64>();
    (f.iter().map(|x| 2.0 * x).collect(), entropy)
}

/// Input charges of a cycle and the change they produced.
type Step = (DVector<f64>, DVector<f64>);

/// Next input charges from the last (input, residual) pairs (Anderson mixing).
fn mix(history: &[Step]) -> DVector<f64> {
    const DAMPING: f64 = 0.4;
    let (last, older) = history.split_last().expect("at least one cycle");
    let plain = &last.0 + DAMPING * &last.1;
    if older.is_empty() {
        return plain;
    }
    let columns = |f: &dyn Fn(&Step) -> DVector<f64>| {
        DMatrix::from_columns(&older.iter().map(f).collect::<Vec<_>>())
    };
    let d_residual = columns(&|h| &last.1 - &h.1);
    let d_input = columns(&|h| &last.0 - &h.0);
    let scale = d_residual.norm();
    match d_residual
        .clone()
        .svd(true, true)
        .solve(&last.1, 1e-10 * scale)
    {
        Ok(weights) => plain - (d_input + DAMPING * d_residual) * weights,
        Err(_) => plain,
    }
}

/// Energy (eV) and, on request, its gradient (eV/Å) at a geometry in Å.
///
/// # Errors
///
/// Invalid geometry, an element without parameters, or atomic charges that do
/// not converge.
pub(super) fn surface(
    elements: &[u8],
    positions: &[[f64; 3]],
    with_gradient: bool,
) -> Result<(f64, Vec<[f64; 3]>), String> {
    crate::validation::validate_geometry(elements, positions)?;
    let support = analyze_eht_support(elements);
    if !support.unsupported_elements.is_empty() {
        return Err(support.warnings.join(" "));
    }

    let mut basis = build_basis(elements, positions);
    for orbital in &mut basis {
        let z = elements[orbital.atom_index];
        let (energy, zeta) = geometry_orbital(z, orbital.l, (orbital.vsip, orbital.zeta));
        if zeta != orbital.zeta {
            orbital.gaussians = sto3g_expansion(orbital.n, orbital.l, zeta);
        }
        (orbital.vsip, orbital.zeta) = (energy, zeta);
    }
    let (n, n_atoms) = (basis.len(), elements.len());
    let atom: Vec<usize> = basis.iter().map(|orbital| orbital.atom_index).collect();
    let s = build_overlap_matrix(&basis);
    // H⁰ = S ∘ bare: `bare` does not depend on the geometry.
    let bare = DMatrix::from_fn(n, n, |i, j| {
        let (hi, hj) = (basis[i].vsip, basis[j].vsip);
        if atom[i] == atom[j] {
            return 0.5 * (hi + hj);
        }
        let delta2 = ((hi - hj) / (hi + hj)).powi(2);
        0.5 * (1.0 + KAPPA + delta2 - delta2 * delta2 * KAPPA) * (hi + hj)
    });
    let hard: Vec<f64> = elements.iter().map(|&z| hardness(z)).collect();
    let gamma = DMatrix::from_fn(n_atoms, n_atoms, |a, b| {
        if a == b {
            hard[a]
        } else {
            ohno(hard[a], hard[b], distance(&positions[a], &positions[b])).0
        }
    });

    let s_eigen = SymmetricEigen::new(s.clone());
    let inverse_root = DVector::from_iterator(
        n,
        s_eigen
            .eigenvalues
            .iter()
            .map(|&v| if v > 1e-10 { 1.0 / v.sqrt() } else { 0.0 }),
    );
    let x = &s_eigen.eigenvectors
        * DMatrix::from_diagonal(&inverse_root)
        * s_eigen.eigenvectors.transpose();

    let cores: Vec<f64> = elements
        .iter()
        .map(|&z| atom_valence_electrons(z) as f64)
        .collect();
    let electrons: f64 = cores.iter().sum();

    // `extra` holds the electrons each atom has above its neutral count.
    let mut extra = DVector::<f64>::zeros(n_atoms);
    let mut history: Vec<Step> = Vec::new();
    let mut state = None;
    for _ in 0..MAX_CYCLES {
        let v = &gamma * &extra;
        let h = DMatrix::from_fn(n, n, |i, j| {
            s[(i, j)] * (bare[(i, j)] + 0.5 * (v[atom[i]] + v[atom[j]]))
        });
        let eigen = SymmetricEigen::new(&x * h * &x);
        let c = &x * eigen.eigenvectors;
        let (occupation, entropy) = fermi_occupations(&eigen.eigenvalues, electrons);
        let weighted = |weight: &dyn Fn(usize) -> f64| {
            let mut scaled = c.clone();
            for (k, mut column) in scaled.column_iter_mut().enumerate() {
                column *= weight(k);
            }
            scaled * c.transpose()
        };
        let p = weighted(&|k| occupation[k]);
        let mut found = DVector::<f64>::from_iterator(n_atoms, cores.iter().map(|z| -z));
        for i in 0..n {
            found[atom[i]] += p.row(i).dot(&s.row(i));
        }
        let residual = &found - &extra;
        if residual.amax() < CHARGE_TOL {
            let w = weighted(&|k| occupation[k] * eigen.eigenvalues[k]);
            state = Some((p, w, v, entropy));
            break;
        }
        history.push((extra, residual));
        if history.len() > 6 {
            history.remove(0);
        }
        extra = mix(&history);
    }
    let Some((p, w, v, entropy)) = state else {
        return Err(format!(
            "EHT surface: the atomic charges did not converge in {MAX_CYCLES} cycles"
        ));
    };

    let mut energy = p.component_mul(&s).dot(&bare) + 0.5 * extra.dot(&v) + entropy;
    let mut gradient = vec![[0.0; 3]; if with_gradient { n_atoms } else { 0 }];
    let blocks: Vec<Vec<usize>> = (0..n_atoms)
        .map(|a| (0..n).filter(|&i| atom[i] == a).collect())
        .collect();
    for a in 0..n_atoms {
        for b in (a + 1)..n_atoms {
            let r = distance(&positions[a], &positions[b]);
            if r <= 1e-10 {
                continue;
            }
            let (repulsion, d_repulsion) = pair_repulsion(elements[a], elements[b], r);
            energy += repulsion;
            if !with_gradient {
                continue;
            }
            let radial = d_repulsion + extra[a] * extra[b] * ohno(hard[a], hard[b], r).1;
            let ds = overlap_derivative(&basis, &blocks[a], &blocks[b]);
            for k in 0..3 {
                let mut g = radial * (positions[a][k] - positions[b][k]) / r;
                for (row, &i) in blocks[a].iter().enumerate() {
                    for (column, &j) in blocks[b].iter().enumerate() {
                        let h = bare[(i, j)] + 0.5 * (v[a] + v[b]);
                        g += 2.0 * ds[k][(row, column)] * (p[(i, j)] * h - w[(i, j)]);
                    }
                }
                gradient[a][k] += g;
                gradient[b][k] -= g;
            }
        }
    }
    Ok((energy, gradient))
}

/// Derivative (Å⁻¹) of the overlap block of two atoms with the position of the
/// first one: central differences of the integrals, exact to about 1e-9.
fn overlap_derivative(basis: &[AtomicOrbital], a: &[usize], b: &[usize]) -> [DMatrix<f64>; 3] {
    const STEP: f64 = 1e-4; // bohr
    let pick = |block: &[usize]| block.iter().map(|&i| basis[i].clone()).collect::<Vec<_>>();
    let (moving, fixed) = (pick(a), pick(b));
    std::array::from_fn(|k| {
        let shifted = |step: f64| {
            let mut orbitals = moving.clone();
            for orbital in &mut orbitals {
                orbital.center[k] += step;
            }
            build_cross_overlap(&orbitals, &fixed)
        };
        (shifted(STEP) - shifted(-STEP)) / (2.0 * STEP * BOHR_ANGSTROM)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slater_potential_has_the_right_limits() {
        // Far away: a unit point charge. At the nucleus: <1/r> = ζ/n.
        assert!((slater_potential(2, 1.625, 40.0).0 - 1.0 / 40.0).abs() < 1e-12);
        assert!((slater_potential(2, 1.625, 1e-4).0 - 1.625 / 2.0).abs() < 1e-3);
        assert!((slater_potential(1, 1.3, 1e-4).0 - 1.3).abs() < 1e-3);
    }

    #[test]
    fn neutral_atoms_do_not_repel_far_apart_but_do_when_close() {
        for (a, b) in [(1, 1), (8, 1), (6, 8), (26, 6)] {
            assert!(pair_repulsion(a, b, 12.0).0.abs() < 1e-3, "{a}-{b}");
            assert!(pair_repulsion(a, b, 0.4).0 > 1.0, "{a}-{b}");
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
