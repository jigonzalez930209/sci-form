//! Configuration Interaction Singles (CIS) for UV-Vis excitation energies.
//!
//! Promotes one electron from an occupied MO to a virtual MO, forming
//! singly-excited determinants. The CIS Hamiltonian eigenvalues give
//! vertical excitation energies, and eigenvectors yield oscillator strengths.
//!
//! $$H^{CIS}_{ia,jb} = \delta_{ij}\delta_{ab}(\varepsilon_a - \varepsilon_i)
//!   + (ia|jb) - (ij|ab)$$

use super::davidson::{davidson, sorted_eigen, DENSE_SIZE};
use super::mo_transform::ao_to_mo_transform;
use nalgebra::{DMatrix, DVectorView};
use serde::{Deserialize, Serialize};

/// A single electronic excitation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Excitation {
    /// Excitation energy (Hartree).
    pub energy: f64,
    /// Excitation energy (eV).
    pub energy_ev: f64,
    /// Excitation wavelength (nm).
    pub wavelength_nm: f64,
    /// Oscillator strength (dimensionless).
    pub oscillator_strength: f64,
    /// Dominant occupied→virtual transition (orbital indices).
    pub dominant_transition: (usize, usize),
}

/// CIS calculation result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CisResult {
    /// Electronic excitations, sorted by energy.
    pub excitations: Vec<Excitation>,
    /// Error message when the calculation could not be run at all
    /// (invalid geometry). `None` for a completed calculation.
    pub error: Option<String>,
}

/// Hartree to eV conversion.
const HARTREE_TO_EV: f64 = 27.21138602;

/// Compute CIS excitation energies from converged SCF data.
///
/// When `positions_bohr` and `basis_to_atom` are provided, computes real
/// oscillator strengths using the monopole approximation for transition
/// dipole moments. Otherwise the oscillator strengths are reported as zero;
/// use [`compute_cis_with_ao_dipoles`] for exact transition dipoles.
pub fn compute_cis(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
) -> CisResult {
    compute_cis_with_dipole(
        orbital_energies,
        coefficients,
        eris,
        n_basis,
        n_occupied,
        n_states,
        None,
        None,
    )
}

/// CIS with optional dipole integral data for proper oscillator strengths.
pub fn compute_cis_with_dipole(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
    positions_bohr: Option<&[[f64; 3]]>,
    basis_to_atom: Option<&[usize]>,
) -> CisResult {
    compute_cis_inner(
        orbital_energies,
        coefficients,
        eris,
        n_basis,
        n_occupied,
        n_states,
        positions_bohr,
        basis_to_atom,
        None,
    )
}

/// CIS with AO dipole integrals: exact transition dipoles (no monopole
/// approximation) for the oscillator strengths.
///
/// `ao_dipoles` are the `[D^x, D^y, D^z]` matrices in the AO basis (Bohr),
/// e.g. from [`crate::scf::dipole_matrix::dipole_matrices`].
pub fn compute_cis_with_ao_dipoles(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
    ao_dipoles: &[DMatrix<f64>; 3],
) -> CisResult {
    compute_cis_inner(
        orbital_energies,
        coefficients,
        eris,
        n_basis,
        n_occupied,
        n_states,
        None,
        None,
        Some(ao_dipoles),
    )
}

#[allow(clippy::too_many_arguments)]
fn compute_cis_inner(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
    positions_bohr: Option<&[[f64; 3]]>,
    basis_to_atom: Option<&[usize]>,
    ao_dipoles: Option<&[DMatrix<f64>; 3]>,
) -> CisResult {
    // The optional positions feed the monopole transition-dipole model: a
    // non-finite coordinate there would silently poison the oscillator
    // strengths.
    if let Some(pos) = positions_bohr {
        if let Err(error) = crate::validation::validate_coords_finite(pos) {
            return CisResult {
                excitations: Vec::new(),
                error: Some(error),
            };
        }
    }
    let n_virtual = n_basis - n_occupied;
    let n_singles = n_occupied * n_virtual;

    if n_singles == 0 {
        return CisResult {
            excitations: Vec::new(),
            error: None,
        };
    }

    let mo = ao_to_mo_transform(coefficients, eris, n_basis, n_basis);

    // Build CIS Hamiltonian
    let mut h_cis = DMatrix::zeros(n_singles, n_singles);

    for ia in 0..n_singles {
        let i = ia / n_virtual;
        let a = ia % n_virtual + n_occupied;

        for jb in 0..=ia {
            let j = jb / n_virtual;
            let b = jb % n_virtual + n_occupied;

            let mut val = 0.0;

            // Diagonal: orbital energy difference
            if ia == jb {
                val += orbital_energies[a] - orbital_energies[i];
            }

            // Two-electron integrals in MO basis (using AO ERIs + MO coeffs).
            // Spin-adapted singlet CIS: H_ia,jb = δ(εa-εi) + 2(ia|jb) - (ij|ab)
            let coulomb = mo.get(i, a, j, b);
            let exchange = mo.get(i, j, a, b);

            val += 2.0 * coulomb - exchange;

            h_cis[(ia, jb)] = val;
            h_cis[(jb, ia)] = val;
        }
    }

    // Only the requested states, unless they are many or the matrix is small.
    let n_out = n_states.min(n_singles);
    let iterative = (n_singles > DENSE_SIZE && n_out <= n_singles / 20)
        .then(|| {
            davidson(
                h_cis.diagonal().as_slice(),
                |some| h_cis.select_rows(some).select_columns(some),
                |x| &h_cis * DVectorView::from_slice(x, x.len()),
                n_out,
            )
        })
        .flatten();
    let (eigenvalues, eigenvectors) = iterative.unwrap_or_else(|| sorted_eigen(h_cis));

    // C^T S C = 1 gives S C = C^-T, so the overlap needs no extra argument.
    let sc = positions_bohr
        .and(basis_to_atom)
        .and_then(|_| coefficients.clone().try_inverse())
        .map(|inverse| inverse.transpose());

    let mut excitations = Vec::with_capacity(n_out);

    for (idx, &energy) in eigenvalues.iter().take(n_out).enumerate() {
        if energy <= 0.0 {
            continue;
        }

        let energy_ev = energy * HARTREE_TO_EV;
        let wavelength_nm = 1239.84193 / energy_ev;

        // Find dominant transition
        let col = eigenvectors.column(idx);
        let (dom_idx, _) = col
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                a.abs()
                    .partial_cmp(&b.abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .unwrap();
        let dom_i = dom_idx / n_virtual;
        let dom_a = dom_idx % n_virtual + n_occupied;

        // Oscillator strength via transition dipole moment
        let f_osc = if let Some(dips) = ao_dipoles {
            // Exact AO transition dipole: μ_0k = -√2 Σ_ia X_ia Σ_μν c_μi c_νa D_μν
            // (electronic sign convention; the oscillator strength uses |μ|²).
            let mut tdm = [0.0f64; 3];
            for single in 0..n_singles {
                let i_s = single / n_virtual;
                let a_s = single % n_virtual + n_occupied;
                let x_ia = col[single];
                if x_ia.abs() < 1e-12 {
                    continue;
                }
                for mu in 0..n_basis {
                    let c_mu = coefficients[(mu, i_s)];
                    if c_mu.abs() < 1e-12 {
                        continue;
                    }
                    for nu in 0..n_basis {
                        let c_nu = coefficients[(nu, a_s)];
                        if c_nu.abs() < 1e-12 {
                            continue;
                        }
                        let weight = x_ia * c_mu * c_nu;
                        tdm[0] += weight * dips[0][(mu, nu)];
                        tdm[1] += weight * dips[1][(mu, nu)];
                        tdm[2] += weight * dips[2][(mu, nu)];
                    }
                }
            }
            let sqrt2 = std::f64::consts::SQRT_2;
            let tdm_sq = tdm.iter().map(|v| (sqrt2 * v).powi(2)).sum::<f64>();
            2.0 / 3.0 * energy * tdm_sq
        } else {
            match (positions_bohr, basis_to_atom, &sc) {
                (Some(pos), Some(b2a), Some(sc)) => {
                    // Monopole approximation: μ_0k = √2 Σ_ia X_ia Σ_A q_ia(A) R_A
                    let mut tdm = [0.0f64; 3];
                    for single in 0..n_singles {
                        let i_s = single / n_virtual;
                        let a_s = single % n_virtual + n_occupied;
                        let x_ia = col[single];
                        if x_ia.abs() < 1e-12 {
                            continue;
                        }
                        // Mulliken transition charge on each atom. Without the
                        // overlap the charges would not sum to zero and the
                        // dipole would depend on the origin.
                        let n_atoms = pos.len();
                        let mut q_atom = vec![0.0f64; n_atoms];
                        for mu in 0..n_basis {
                            q_atom[b2a[mu]] += 0.5
                                * (coefficients[(mu, i_s)] * sc[(mu, a_s)]
                                    + coefficients[(mu, a_s)] * sc[(mu, i_s)]);
                        }
                        for atom in 0..n_atoms {
                            tdm[0] += x_ia * q_atom[atom] * pos[atom][0];
                            tdm[1] += x_ia * q_atom[atom] * pos[atom][1];
                            tdm[2] += x_ia * q_atom[atom] * pos[atom][2];
                        }
                    }
                    let sqrt2 = std::f64::consts::SQRT_2;
                    tdm[0] *= sqrt2;
                    tdm[1] *= sqrt2;
                    tdm[2] *= sqrt2;
                    let tdm_sq = tdm[0] * tdm[0] + tdm[1] * tdm[1] + tdm[2] * tdm[2];
                    2.0 / 3.0 * energy * tdm_sq
                }
                // No dipole information: the strength is unknown, not 2E/3.
                _ => 0.0,
            }
        };

        excitations.push(Excitation {
            energy,
            energy_ev,
            wavelength_nm,
            oscillator_strength: f_osc,
            dominant_transition: (dom_i, dom_a),
        });
    }

    CisResult {
        excitations,
        error: None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_cis_dimensions() {
        let n_occ = 2;
        let n_virt = 3;
        let n_basis = n_occ + n_virt;
        let n_singles = n_occ * n_virt;

        // With dummy data, CIS should produce excitations
        let energies = vec![-2.0, -1.0, 0.5, 1.0, 1.5];
        let coeffs = DMatrix::identity(n_basis, n_basis);
        let eris = vec![0.0; n_basis * (n_basis + 1) / 2 * (n_basis * (n_basis + 1) / 2 + 1) / 2];

        let result = compute_cis(&energies, &coeffs, &eris, n_basis, n_occ, 3);
        assert!(
            result.excitations.len() <= n_singles,
            "CIS states ≤ n_singles"
        );
    }
}
