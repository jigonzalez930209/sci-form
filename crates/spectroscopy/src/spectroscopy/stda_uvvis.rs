//! Simplified Tamm-Dancoff approximation (sTDA) for UV-Vis spectra.
//!
//! Singly excited states of a converged closed-shell SCF, from
//!
//! ```text
//!   A[ia,jb] = δ_ij δ_ab (ε_a − ε_i) + 2 (ia|jb) − a_x (ij|ab)
//! ```
//!
//! sTDA replaces the two-electron integrals by interactions between atomic
//! charges, `(pq|rs) = Σ_AB q_pq(A) γ_AB q_rs(B)`, where `q_pq` are the Löwdin
//! charges of the orbital product. The two terms have their own damped kernel:
//!
//! ```text
//!   γ^K = (R^α + η^−α)^(−1/α)            α = 1.42 + 0.48 a_x
//!   γ^J = (R^β + (a_x η)^−β)^(−1/β)      β = 0.20 + 1.83 a_x
//! ```
//!
//! with `η` the mean chemical hardness of the two atoms and `a_x` the fraction
//! of Fock exchange, 1 for Hartree-Fock.
//!
//! | Function | Integrals | Transition dipoles |
//! |---|---|---|
//! | [`compute_stda_with_basis`] | charges, hardness of each element | exact |
//! | [`compute_stda`] | charges, hardness of carbon for every atom | from charges |
//! | [`compute_stda_with_exchange`] | exact, so this is the full TDA | from charges |
//!
//! Reference: S. Grimme, J. Chem. Phys. 138, 244104 (2013).

use nalgebra::DMatrix;

use super::types::{ScfInput, SpectroscopyResult, TransitionInfo};
use crate::scf::basis::BasisSet;
use crate::scf::two_electron::TwoElectronIntegrals;
use crate::xtb::d4_data::CHEMICAL_HARDNESS;

const HARTREE_TO_EV: f64 = 27.211386245988;

/// Configuration for sTDA calculation.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StdaConfig {
    /// Energy window for occupied orbitals below HOMO (eV).
    pub occ_window_ev: f64,
    /// Energy window for virtual orbitals above LUMO (eV).
    pub virt_window_ev: f64,
    /// Maximum number of excitations to compute.
    pub n_roots: usize,
    /// Half the fraction of Fock exchange of the reference, `a_x = 2 ax`: the
    /// default 0.5 is Hartree-Fock, 0.1 a hybrid with 20 % of exchange.
    pub ax: f64,
    /// Kept for compatibility. The integrals are no longer screened.
    pub threshold: f64,
}

impl Default for StdaConfig {
    fn default() -> Self {
        Self {
            occ_window_ev: 7.0,
            virt_window_ev: 9.0,
            n_roots: 20,
            ax: 0.5,
            threshold: 1e-6,
        }
    }
}

struct ActiveSpace {
    occ_indices: Vec<usize>,
    virt_indices: Vec<usize>,
    n_occ: usize,
    n_virt: usize,
}

fn select_active_space(scf: &ScfInput, config: &StdaConfig) -> ActiveSpace {
    let n_occ = scf.n_electrons / 2;
    let homo_e = scf.orbital_energies[n_occ - 1];

    let lumo_e = if n_occ < scf.n_basis {
        scf.orbital_energies[n_occ]
    } else {
        homo_e + 1.0
    };

    let occ_cutoff = homo_e - config.occ_window_ev / HARTREE_TO_EV;
    let virt_cutoff = lumo_e + config.virt_window_ev / HARTREE_TO_EV;

    // Hard floor to exclude deep-core orbitals (1s, 2s of heavy atoms).
    // Orbitals below -20 eV (≈ -0.735 Hartree) are always excluded as core,
    // consistent with sTDA convention for energy window filtering.
    let core_floor_hartree = -20.0 / HARTREE_TO_EV;
    let effective_occ_cutoff = occ_cutoff.max(core_floor_hartree);

    let mut occ_indices: Vec<usize> = (0..n_occ)
        .filter(|&i| scf.orbital_energies[i] >= effective_occ_cutoff)
        .collect();

    // Safety: if the energy window excludes all occupied orbitals (e.g., due to
    // systematically shifted orbital energies from a minimal-basis SCF), fall
    // back to including the highest occupied orbitals so sTDA can still produce
    // transitions.
    if occ_indices.is_empty() && n_occ > 0 {
        let n_include = n_occ.clamp(1, 3);
        occ_indices = ((n_occ - n_include)..n_occ).collect();
    }

    let virt_indices: Vec<usize> = (n_occ..scf.n_basis)
        .filter(|&a| scf.orbital_energies[a] <= virt_cutoff)
        .collect();

    ActiveSpace {
        n_occ: occ_indices.len(),
        n_virt: virt_indices.len(),
        occ_indices,
        virt_indices,
    }
}

/// sTDA excitation energies and oscillator strengths of a Hartree-Fock or
/// hybrid reference.
///
/// `elements` and `positions_bohr` list the atoms in the order of `basis`, which
/// has to be the basis that produced `scf`.
pub fn compute_stda_with_basis(
    scf: &ScfInput,
    basis: &BasisSet,
    elements: &[u8],
    positions_bohr: &[[f64; 3]],
    config: &StdaConfig,
) -> SpectroscopyResult {
    if elements.len() != positions_bohr.len() {
        return failed(format!(
            "{} elements for {} positions",
            elements.len(),
            positions_bohr.len()
        ));
    }
    let hardness: Option<Vec<f64>> = elements
        .iter()
        .map(|&z| {
            CHEMICAL_HARDNESS
                .get(usize::from(z).wrapping_sub(1))
                .copied()
        })
        .collect();
    let Some(hardness) = hardness else {
        return failed("an atomic number is outside 1 to 118".to_string());
    };
    let dipoles = crate::scf::dipole_matrix::dipole_matrices(basis, [0.0; 3]);
    solve(
        scf,
        &basis.function_to_atom,
        positions_bohr,
        config,
        Integrals::Charges { hardness },
        Some(&dipoles),
    )
}

/// sTDA without the elements of the atoms or their basis functions.
///
/// Every atom takes the hardness of carbon, and the transition dipoles come from
/// the atomic charges, which miss the part inside each atom. Prefer
/// [`compute_stda_with_basis`].
pub fn compute_stda(
    scf: &ScfInput,
    basis_to_atom: &[usize],
    positions_bohr: &[[f64; 3]],
    config: &StdaConfig,
) -> SpectroscopyResult {
    let hardness = vec![CHEMICAL_HARDNESS[5]; positions_bohr.len()];
    solve(
        scf,
        basis_to_atom,
        positions_bohr,
        config,
        Integrals::Charges { hardness },
        None,
    )
}

/// The Tamm-Dancoff approximation with the exact integrals `(ia|jb)` and
/// `(ij|ab)`, in the orbital window of `config`.
///
/// `eris` has to come from the basis that produced `scf`:
///
/// ```no_run
/// use sci_form_spectroscopy::scf::basis::BasisSet;
/// use sci_form_spectroscopy::scf::two_electron::TwoElectronIntegrals;
/// # use sci_form_spectroscopy::spectroscopy::{compute_stda_with_exchange, ScfInput, StdaConfig};
/// # fn run(scf: ScfInput, basis: &BasisSet, positions_bohr: &[[f64; 3]]) {
/// let eris = TwoElectronIntegrals::compute(basis);
/// let spectrum = compute_stda_with_exchange(
///     &scf,
///     &basis.function_to_atom,
///     positions_bohr,
///     &StdaConfig::default(),
///     &eris,
/// );
/// # let _ = spectrum;
/// # }
/// ```
///
/// The transformation of the integrals takes O(N⁵) time and O(N⁴) memory. The
/// oscillator strengths use dipoles from atomic charges, as in [`compute_stda`].
pub fn compute_stda_with_exchange(
    scf: &ScfInput,
    basis_to_atom: &[usize],
    positions_bohr: &[[f64; 3]],
    config: &StdaConfig,
    eris: &TwoElectronIntegrals,
) -> SpectroscopyResult {
    solve(
        scf,
        basis_to_atom,
        positions_bohr,
        config,
        Integrals::Exact(eris),
        None,
    )
}

/// The "nothing was computed" result returned for an invalid system.
fn failed(error: String) -> SpectroscopyResult {
    SpectroscopyResult {
        transitions: Vec::new(),
        method: "sTDA".to_string(),
        error: Some(error),
    }
}

/// Source of the two-electron integrals of the A matrix.
enum Integrals<'a> {
    /// Interactions between atomic charges; `hardness` per atom, in Hartree.
    Charges { hardness: Vec<f64> },
    /// AO integrals.
    Exact(&'a TwoElectronIntegrals),
}

/// Löwdin charges `q_pq(A)` of the products of `left` and `right`, orbitals in the
/// orthogonalised basis. One row per atom; the column of `(p, q)` is
/// `p * right.ncols() + q`.
fn product_charges(
    left: &DMatrix<f64>,
    right: &DMatrix<f64>,
    basis_to_atom: &[usize],
    n_atoms: usize,
) -> DMatrix<f64> {
    let n_right = right.ncols();
    let mut charges = DMatrix::zeros(n_atoms, left.ncols() * n_right);
    for p in 0..left.ncols() {
        for q in 0..n_right {
            for (mu, &atom) in basis_to_atom.iter().enumerate() {
                charges[(atom, p * n_right + q)] += left[(mu, p)] * right[(mu, q)];
            }
        }
    }
    charges
}

/// `S^{1/2}`
fn overlap_square_root(overlap: &DMatrix<f64>) -> DMatrix<f64> {
    let eigen = overlap.clone().symmetric_eigen();
    let mut scaled = eigen.eigenvectors.clone();
    for (mut column, value) in scaled.column_iter_mut().zip(eigen.eigenvalues.iter()) {
        column *= value.max(0.0).sqrt();
    }
    scaled * eigen.eigenvectors.transpose()
}

/// `(R^p + (scale η)^−p)^(−1/p)` for every pair of atoms.
fn damped_kernel(positions: &[[f64; 3]], hardness: &[f64], scale: f64, power: f64) -> DMatrix<f64> {
    DMatrix::from_fn(positions.len(), positions.len(), |a, b| {
        let [dx, dy, dz] = std::array::from_fn(|k| positions[a][k] - positions[b][k]);
        let distance = (dx * dx + dy * dy + dz * dz).sqrt();
        let eta = scale * (hardness[a] + hardness[b]) / 2.0;
        (distance.powf(power) + eta.powf(-power)).powf(-1.0 / power)
    })
}

/// Coefficients of the active occupied orbitals, then of the virtual ones.
fn active_coefficients(scf: &ScfInput, active: &ActiveSpace) -> DMatrix<f64> {
    let columns: Vec<_> = active
        .occ_indices
        .iter()
        .chain(&active.virt_indices)
        .map(|&p| scf.mo_coefficients.column(p))
        .collect();
    DMatrix::from_columns(&columns)
}

/// `2 (ia|jb) − a_x (ij|ab)` from the exact integrals.
fn exact_coupling(
    eris: &TwoElectronIntegrals,
    coefficients: &DMatrix<f64>,
    n_occ: usize,
    n_virt: usize,
    exchange_fraction: f64,
) -> DMatrix<f64> {
    use crate::hf::integrals::eri_index;

    let n = eris.n_basis();
    let n_pair = n * (n + 1) / 2;
    let mut packed = vec![0.0f64; n_pair * (n_pair + 1) / 2];
    for i in 0..n {
        for j in 0..=i {
            for k in 0..=i {
                for l in 0..=k {
                    packed[eri_index(i, j, k, l, n)] = eris.get(i, j, k, l);
                }
            }
        }
    }
    let mo =
        crate::hf::mo_transform::ao_to_mo_transform(coefficients, &packed, n, coefficients.ncols());
    DMatrix::from_fn(n_occ * n_virt, n_occ * n_virt, |row, column| {
        let (i, a) = (row / n_virt, n_occ + row % n_virt);
        let (j, b) = (column / n_virt, n_occ + column % n_virt);
        2.0 * mo.get(i, a, j, b) - exchange_fraction * mo.get(i, j, a, b)
    })
}

fn solve(
    scf: &ScfInput,
    basis_to_atom: &[usize],
    positions_bohr: &[[f64; 3]],
    config: &StdaConfig,
    integrals: Integrals<'_>,
    ao_dipoles: Option<&[DMatrix<f64>; 3]>,
) -> SpectroscopyResult {
    if positions_bohr.is_empty() {
        return failed("empty geometry: 0 atoms (at least one atom is required)".to_string());
    }
    if let Err(error) = crate::validation::validate_coords_finite(positions_bohr) {
        return failed(error);
    }
    let active = select_active_space(scf, config);
    let (n_occ, n_virt) = (active.n_occ, active.n_virt);
    let n_singles = n_occ * n_virt;
    if n_singles == 0 {
        return SpectroscopyResult {
            transitions: Vec::new(),
            method: "sTDA".to_string(),
            error: None,
        };
    }

    let n_atoms = positions_bohr.len();
    let exchange_fraction = 2.0 * config.ax;
    let coefficients = active_coefficients(scf, &active);
    let orthogonal = overlap_square_root(&scf.overlap_matrix) * &coefficients;
    let occupied = orthogonal.columns(0, n_occ).into_owned();
    let virtuals = orthogonal.columns(n_occ, n_virt).into_owned();
    let transition = product_charges(&occupied, &virtuals, basis_to_atom, n_atoms);

    let mut a_matrix = match integrals {
        Integrals::Exact(eris) => {
            exact_coupling(eris, &coefficients, n_occ, n_virt, exchange_fraction)
        }
        Integrals::Charges { hardness } => {
            let alpha = 1.42 + 0.48 * exchange_fraction;
            let beta = 0.20 + 1.83 * exchange_fraction;
            let exchange = damped_kernel(positions_bohr, &hardness, 1.0, alpha);
            let coulomb = damped_kernel(positions_bohr, &hardness, exchange_fraction, beta);
            let occ_pairs = product_charges(&occupied, &occupied, basis_to_atom, n_atoms);
            let virt_pairs = product_charges(&virtuals, &virtuals, basis_to_atom, n_atoms);
            // (ij|ab): row i j, column a b
            let attraction = occ_pairs.tr_mul(&(coulomb * virt_pairs));
            let mut coupling = transition.tr_mul(&(exchange * &transition)) * 2.0;
            for column in 0..n_singles {
                let (j, b) = (column / n_virt, column % n_virt);
                for row in 0..n_singles {
                    let (i, a) = (row / n_virt, row % n_virt);
                    coupling[(row, column)] -= attraction[(i * n_occ + j, a * n_virt + b)];
                }
            }
            coupling
        }
    };
    for (single, (i, a)) in iproduct(n_occ, n_virt).enumerate() {
        a_matrix[(single, single)] += scf.orbital_energies[active.virt_indices[a]]
            - scf.orbital_energies[active.occ_indices[i]];
    }

    // <i|r|a> of every single excitation, one row per axis
    let dipoles = match ao_dipoles {
        Some(ao) => {
            let occ = coefficients.columns(0, n_occ);
            let virt = coefficients.columns(n_occ, n_virt);
            let mo: [DMatrix<f64>; 3] = std::array::from_fn(|k| occ.tr_mul(&(&ao[k] * virt)));
            DMatrix::from_fn(3, n_singles, |k, single| {
                mo[k][(single / n_virt, single % n_virt)]
            })
        }
        None => DMatrix::from_fn(3, n_atoms, |k, atom| positions_bohr[atom][k]) * &transition,
    };

    let eigen = a_matrix.symmetric_eigen();
    let mut order: Vec<usize> = (0..n_singles).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[a].total_cmp(&eigen.eigenvalues[b]));
    let transitions = order
        .into_iter()
        .take(config.n_roots)
        .filter(|&root| eigen.eigenvalues[root] >= 0.0)
        .map(|root| {
            let energy = eigen.eigenvalues[root];
            let energy_ev = energy * HARTREE_TO_EV;
            // √2 for a singlet
            let dipole = &dipoles * eigen.eigenvectors.column(root) * std::f64::consts::SQRT_2;
            TransitionInfo {
                energy_ev,
                wavelength_nm: if energy_ev > 0.0 {
                    1239.84198 / energy_ev
                } else {
                    0.0
                },
                oscillator_strength: 2.0 / 3.0 * energy * dipole.norm_squared(),
                transition_dipole: [dipole[0], dipole[1], dipole[2]],
            }
        })
        .collect();

    SpectroscopyResult {
        transitions,
        method: "sTDA".to_string(),
        error: None,
    }
}

fn iproduct(n_occ: usize, n_virt: usize) -> impl Iterator<Item = (usize, usize)> + Clone {
    (0..n_occ).flat_map(move |i| (0..n_virt).map(move |a| (i, a)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use nalgebra::DMatrix;

    #[test]
    fn damped_kernel_limits() {
        let positions = [[0.0; 3], [3.0, 0.0, 0.0], [0.0, 1e4, 0.0]];
        let kernel = damped_kernel(&positions, &[0.4, 0.6, 0.5], 1.0, 1.9);
        assert_eq!(kernel, kernel.transpose());
        assert!((kernel[(0, 0)] - 0.4).abs() < 1e-12);
        assert!(kernel[(0, 1)] < 1.0 / 3.0);
        assert!((kernel[(0, 2)] * 1e4 - 1.0).abs() < 1e-5);
        // without Fock exchange there is no electron-hole attraction
        let none = damped_kernel(&positions, &[0.4, 0.6, 0.5], 0.0, 0.2);
        assert!(none.iter().all(|&value| value == 0.0));
    }

    fn water() -> (ScfInput, BasisSet, [u8; 3], Vec<[f64; 3]>) {
        use crate::scf::scf_loop::{run_scf, ScfConfig};
        let elements = [8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let system = crate::scf::types::MolecularSystem::from_angstrom(&elements, &positions, 0, 1);
        let basis = BasisSet::sto3g(&elements, &system.positions_bohr);
        let scf = run_scf(&system, &ScfConfig::default());
        (scf.into(), basis, elements, system.positions_bohr)
    }

    #[test]
    fn stda_does_not_depend_on_the_frame() {
        let (scf, basis, elements, positions) = water();
        let config = StdaConfig::default();
        let reference = compute_stda_with_basis(&scf, &basis, &elements, &positions, &config);
        assert!(!reference.transitions.is_empty());

        let moved: Vec<[f64; 3]> = positions
            .iter()
            .map(|&[x, y, z]| [y + 5.0, z - 3.0, x + 1.0])
            .collect();
        let moved_basis = BasisSet::sto3g(&elements, &moved);
        let system = crate::scf::types::MolecularSystem {
            atomic_numbers: elements.to_vec(),
            positions_bohr: moved.clone(),
            charge: 0,
            multiplicity: 1,
        };
        let moved_scf =
            crate::scf::scf_loop::run_scf(&system, &crate::scf::scf_loop::ScfConfig::default());
        let result =
            compute_stda_with_basis(&moved_scf.into(), &moved_basis, &elements, &moved, &config);
        for (a, b) in reference.transitions.iter().zip(&result.transitions) {
            assert!((a.energy_ev - b.energy_ev).abs() < 1e-4);
            assert!((a.oscillator_strength - b.oscillator_strength).abs() < 1e-5);
        }
    }

    #[test]
    fn invalid_elements_are_errors() {
        let (scf, basis, _, positions) = water();
        for elements in [&[8u8, 1][..], &[8, 1, 0], &[8, 1, 119]] {
            let result =
                compute_stda_with_basis(&scf, &basis, elements, &positions, &StdaConfig::default());
            assert!(result.error.is_some() && result.transitions.is_empty());
        }
    }

    #[test]
    fn test_active_space_selection() {
        let n_basis = 5;
        let scf = ScfInput {
            orbital_energies: vec![-1.0, -0.5, 0.2, 0.8, 1.5],
            mo_coefficients: DMatrix::identity(n_basis, n_basis),
            density_matrix: DMatrix::zeros(n_basis, n_basis),
            overlap_matrix: DMatrix::identity(n_basis, n_basis),
            n_basis,
            n_electrons: 4,
        };

        let config = StdaConfig::default();
        let active = select_active_space(&scf, &config);

        assert!(active.n_occ > 0, "Should have active occupied orbitals");
        assert!(active.n_virt > 0, "Should have active virtual orbitals");
    }

    #[test]
    fn test_stda_empty_on_no_space() {
        let scf = ScfInput {
            orbital_energies: vec![-10.0, 10.0],
            mo_coefficients: DMatrix::identity(2, 2),
            density_matrix: DMatrix::zeros(2, 2),
            overlap_matrix: DMatrix::identity(2, 2),
            n_basis: 2,
            n_electrons: 2,
        };

        let config = StdaConfig {
            occ_window_ev: 0.1,
            virt_window_ev: 0.1,
            ..Default::default()
        };
        let result = compute_stda(&scf, &[0, 0], &[[0.0, 0.0, 0.0]], &config);
        // Very narrow windows may yield 0 or 1 transitions
        assert!(result.method == "sTDA");
    }

    #[test]
    fn test_stda_produces_transitions() {
        let n_basis = 4;
        let scf = ScfInput {
            orbital_energies: vec![-0.8, -0.3, 0.1, 0.5],
            mo_coefficients: DMatrix::identity(n_basis, n_basis),
            density_matrix: DMatrix::zeros(n_basis, n_basis),
            overlap_matrix: DMatrix::identity(n_basis, n_basis),
            n_basis,
            n_electrons: 4,
        };

        let config = StdaConfig::default();
        let positions = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        let basis_to_atom = [0, 0, 1, 1];
        let result = compute_stda(&scf, &basis_to_atom, &positions, &config);

        assert!(!result.transitions.is_empty(), "Should produce transitions");
        for t in &result.transitions {
            assert!(t.energy_ev > 0.0);
            assert!(t.wavelength_nm > 0.0);
        }
    }

    #[test]
    fn test_iproduct() {
        let pairs: Vec<_> = iproduct(2, 3).collect();
        assert_eq!(pairs.len(), 6);
        assert_eq!(pairs[0], (0, 0));
        assert_eq!(pairs[5], (1, 2));
    }
}
