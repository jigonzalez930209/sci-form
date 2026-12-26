//! Configuration Interaction Singles and Doubles (CISD).
//!
//! Determinant-based (spin-orbital) CISD over the RHF reference: the CI space
//! contains the reference determinant, all singly excited determinants and all
//! doubly excited determinants, including the *same-orbital* doubles
//! (`(iα iβ) → (aα aβ)`, the dominant correlation determinant of minimal
//! basis sets such as H₂/STO-3G) and mixed-spin doubles.
//!
//! Matrix elements use the standard Slater–Condon rules in the canonical
//! determinant basis:
//!
//! ```text
//!   <D|H|D>          = Σ_i h_ii + ½ Σ_ij [(ii|jj) − (ij|ji)]
//!   <D|H|D_i^a>      = σ · [h_ia + Σ_j ((ia|jj) − (ij|ja))]
//!   <D|H|D_{ij}^{ab}> = σ · [(ia|jb) − (ib|ja)]
//! ```
//!
//! with `σ` the Slater–Condon phase: the excitation operator is taken in the
//! standard form `a†_a a†_b a_j a_i` (removals ascending, creations
//! *descending* — the ordering for which the value formula above pairs the
//! ascending removed list with the ascending added list). Getting this
//! ordering wrong is invisible for the H₂O ground state but corrupts the
//! larger spaces (CH₂O/C₂H₄ off by ~1e-2 Ha), see `tests/cisd_brute.rs`.
//! One-electron integrals are recovered from the canonical
//! Fock condition `h_pq = ε_p δ_pq − Σ_j (2(pq|jj) − (pj|jq))`, so the API
//! stays identical to the previous (spatial-orbital) implementation.
//!
//! The ground-state correlation energy is `λ_min − E_ref` (with `E_ref` the
//! reference determinant energy = the converged RHF energy), not the lowest
//! CIS eigenvalue of the previous version. Validated against PySCF
//! `ci.cisd.CISD` (gate F41, `pyscf_tda.json::cisd_correlation_hartree`).

use super::mo_transform::ao_to_mo_transform;
use nalgebra::{DMatrix, DVector, SymmetricEigen};
use serde::{Deserialize, Serialize};

/// CISD excitation.
///
/// Energies are the CI eigenvalues relative to the CI ground state; CISD is
/// not size-consistent for excited states (use the CIS path, F41, when that
/// matters).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CisdExcitation {
    /// Excitation energy (Hartree, relative to the CI ground state).
    pub energy: f64,
    /// Excitation energy (eV).
    pub energy_ev: f64,
    /// Wavelength (nm).
    pub wavelength_nm: f64,
    /// Oscillator strength (dimensionless).
    pub oscillator_strength: f64,
    /// Dominant transition: (occ_indices, virt_indices).
    pub dominant_transition: Vec<(usize, usize)>,
    /// Character: "singles" or "doubles".
    pub character: String,
    /// Singles weight (fraction of singles contribution, 0–1).
    pub singles_weight: f64,
}

/// CISD result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CisdResult {
    /// Excitations sorted by energy (relative to the CI ground state).
    pub excitations: Vec<CisdExcitation>,
    /// Ground-state correlation energy (Hartree): λ_min − E_ref.
    pub correlation_energy: f64,
    /// Total number of determinants in the CI space.
    pub n_csfs: usize,
    /// Approximation used: "full" for exact CISD, "perturbative" for CIS+MP2.
    pub approximation: String,
}

const HARTREE_TO_EV: f64 = 27.21138602;

/// Largest determinant space built explicitly; above this the perturbative
/// (CIS + MP2) path is used.
const MAX_DETERMINANTS: usize = 5000;

/// Spaces up to this size are diagonalised completely.
const DENSE_DETERMINANTS: usize = 300;

/// Occupation of one determinant: alpha and beta spin-orbital bitmasks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Determinant {
    alpha: u64,
    beta: u64,
}

impl Determinant {
    #[cfg(test)]
    fn popcount(&self) -> usize {
        self.alpha.count_ones() as usize + self.beta.count_ones() as usize
    }
}

/// Parity of the excitation operator mapping the canonical determinant `from`
/// onto the canonical determinant `to` (allocation-free, mask-based).
fn phase_between(from: &Determinant, to: &Determinant) -> f64 {
    let mut alpha = from.alpha;
    let mut beta = from.beta;
    let mut parity = 0u32;
    // Removals in ascending global order (alpha block first).
    let mut rem = from.alpha & !to.alpha;
    while rem != 0 {
        let bit = rem.trailing_zeros();
        parity += (alpha & ((1u64 << bit) - 1)).count_ones();
        alpha &= !(1u64 << bit);
        rem &= rem - 1;
    }
    let mut rem = from.beta & !to.beta;
    while rem != 0 {
        let bit = rem.trailing_zeros();
        parity += (beta & ((1u64 << bit) - 1)).count_ones();
        beta &= !(1u64 << bit);
        rem &= rem - 1;
    }
    // Additions in *descending* global order, matching the standard
    // Slater-Condon operator a†_a a†_b a_j a_i (i<j, a<b) whose value formula
    // (ia|jb) - (ib|ja) pairs the ascending removed list with the ascending
    // added list. Each creation anticommutes past the occupied orbitals
    // *below* its index (canonical ordering). Verified element-by-element
    // against the explicit second-quantized reference (tests/cisd_brute.rs).
    let mut add = to.alpha & !from.alpha;
    while add != 0 {
        let bit = 63 - add.leading_zeros();
        parity += (alpha & ((1u64 << bit) - 1)).count_ones();
        alpha |= 1u64 << bit;
        add &= !(1u64 << bit);
    }
    let mut add = to.beta & !from.beta;
    while add != 0 {
        let bit = 63 - add.leading_zeros();
        parity += (beta & ((1u64 << bit) - 1)).count_ones();
        beta |= 1u64 << bit;
        add &= !(1u64 << bit);
    }
    if parity.is_multiple_of(2) {
        1.0
    } else {
        -1.0
    }
}

/// Enumerate the CISD determinant space of a closed-shell reference.
fn build_space(n_basis: usize, n_occupied: usize) -> Vec<Determinant> {
    let n_virtual = n_basis - n_occupied;
    let ref_alpha: u64 = if n_occupied >= 64 {
        u64::MAX
    } else {
        (1u64 << n_occupied) - 1
    };
    let reference = Determinant {
        alpha: ref_alpha,
        beta: ref_alpha,
    };
    let mut space = vec![reference];

    let mut occ: Vec<usize> = (0..n_occupied).collect();
    occ.extend((0..n_occupied).map(|k| n_basis + k));
    let virt: Vec<usize> = (0..2 * n_virtual)
        .map(|k| {
            let spin = k / n_virtual;
            let spatial = k % n_virtual + n_occupied;
            spin * n_basis + spatial
        })
        .collect();
    let spin_of = |idx: usize| idx / n_basis;

    let set = |det: &mut Determinant, idx: usize, value: bool| {
        let mask = 1u64 << (idx % n_basis);
        if idx / n_basis == 0 {
            if value {
                det.alpha |= mask;
            } else {
                det.alpha &= !mask;
            }
        } else if value {
            det.beta |= mask;
        } else {
            det.beta &= !mask;
        }
    };

    // Singles (spin-conserving).
    for &i in &occ {
        for &a in &virt {
            if spin_of(i) != spin_of(a) {
                continue;
            }
            let mut det = reference;
            set(&mut det, i, false);
            set(&mut det, a, true);
            space.push(det);
        }
    }

    // Doubles (spin-conserving: the spin pattern of the occupied pair must
    // match the spin pattern of the virtual pair).
    for (ii, &i) in occ.iter().enumerate() {
        for &j in occ.iter().skip(ii + 1) {
            let n_alpha_occ = (spin_of(i) == 0) as usize + (spin_of(j) == 0) as usize;
            for (aa, &a) in virt.iter().enumerate() {
                for &b in virt.iter().skip(aa + 1) {
                    let n_alpha_virt = (spin_of(a) == 0) as usize + (spin_of(b) == 0) as usize;
                    if n_alpha_occ != n_alpha_virt {
                        continue;
                    }
                    let mut det = reference;
                    set(&mut det, i, false);
                    set(&mut det, j, false);
                    set(&mut det, a, true);
                    set(&mut det, b, true);
                    space.push(det);
                }
            }
        }
    }
    space
}

/// Symmetric matrix that keeps only its non-zero elements.
#[derive(Default)]
struct SparseSymmetric {
    diagonal: Vec<f64>,
    /// Column and value of the elements below the diagonal, row after row.
    lower: Vec<(u32, f64)>,
    /// End of each row in `lower`.
    row_ends: Vec<usize>,
}

impl SparseSymmetric {
    fn len(&self) -> usize {
        self.diagonal.len()
    }

    fn row(&self, row: usize) -> &[(u32, f64)] {
        let start = if row == 0 { 0 } else { self.row_ends[row - 1] };
        &self.lower[start..self.row_ends[row]]
    }

    fn to_dense(&self) -> DMatrix<f64> {
        let mut dense = DMatrix::from_diagonal(&DVector::from_column_slice(&self.diagonal));
        for row in 0..self.len() {
            for &(col, value) in self.row(row) {
                dense[(row, col as usize)] = value;
                dense[(col as usize, row)] = value;
            }
        }
        dense
    }

    fn multiply(&self, x: &DVector<f64>) -> DVector<f64> {
        let mut out = DVector::from_fn(self.len(), |i, _| self.diagonal[i] * x[i]);
        for row in 0..self.len() {
            let mut sum = 0.0;
            for &(col, value) in self.row(row) {
                sum += value * x[col as usize];
                out[col as usize] += value * x[row];
            }
            out[row] += sum;
        }
        out
    }

    /// The `count` lowest eigenvalues in ascending order, with their eigenvectors as columns.
    fn lowest_eigenpairs(&self, count: usize) -> (Vec<f64>, DMatrix<f64>) {
        if self.len() > DENSE_DETERMINANTS && count <= self.len() / 20 {
            if let Some(pairs) = self.davidson(count) {
                return pairs;
            }
        }
        let (values, vectors) = sorted_eigen(self.to_dense());
        (values[..count].to_vec(), vectors.columns(0, count).into())
    }

    /// Block Davidson iteration; `None` if it does not converge.
    ///
    /// It starts from the exact eigenvectors in the space of the determinants of lowest
    /// energy, so that every symmetry and spin with a low state is present, and follows
    /// some more states than asked so that none is skipped.
    fn davidson(&self, count: usize) -> Option<(Vec<f64>, DMatrix<f64>)> {
        const TOLERANCE: f64 = 1e-9;
        const MAX_ITERATIONS: usize = 100;
        let n = self.len();
        let followed = count + 5;

        let mut lowest: Vec<usize> = (0..n).collect();
        lowest.sort_by(|&a, &b| self.diagonal[a].total_cmp(&self.diagonal[b]));
        let model_size = DENSE_DETERMINANTS.max(2 * followed).min(n);
        lowest.truncate(model_size);
        let mut place = vec![usize::MAX; n];
        for (k, &det) in lowest.iter().enumerate() {
            place[det] = k;
        }
        let mut model = DMatrix::zeros(model_size, model_size);
        for (k, &det) in lowest.iter().enumerate() {
            model[(k, k)] = self.diagonal[det];
            for &(col, value) in self.row(det) {
                let other = place[col as usize];
                if other != usize::MAX {
                    model[(k, other)] = value;
                    model[(other, k)] = value;
                }
            }
        }
        let (_, start) = sorted_eigen(model);
        let mut basis: Vec<DVector<f64>> = (0..followed)
            .map(|state| {
                let mut vector = DVector::zeros(n);
                for (k, &det) in lowest.iter().enumerate() {
                    vector[det] = start[(k, state)];
                }
                vector
            })
            .collect();
        let mut images: Vec<DVector<f64>> = basis.iter().map(|v| self.multiply(v)).collect();

        for _ in 0..MAX_ITERATIONS {
            let size = basis.len();
            let projected = DMatrix::from_fn(size, size, |i, j| {
                (basis[i].dot(&images[j]) + basis[j].dot(&images[i])) / 2.0
            });
            let (values, rotation) = sorted_eigen(projected);
            let combine = |vectors: &[DVector<f64>], state: usize| {
                let mut sum = DVector::zeros(n);
                for (k, vector) in vectors.iter().enumerate() {
                    sum.axpy(rotation[(k, state)], vector, 1.0);
                }
                sum
            };
            let states: Vec<_> = (0..followed).map(|k| combine(&basis, k)).collect();
            let state_images: Vec<_> = (0..followed).map(|k| combine(&images, k)).collect();
            let residuals: Vec<_> = (0..followed)
                .map(|k| &state_images[k] - &states[k] * values[k])
                .collect();
            if residuals.iter().all(|r| r.norm() < TOLERANCE) {
                let vectors = DMatrix::from_columns(&states[..count]);
                return Some((values[..count].to_vec(), vectors));
            }
            if size + followed > 12 * followed {
                basis = states;
                images = state_images;
            }
            for (residual, value) in residuals.iter().zip(&values) {
                if residual.norm() < TOLERANCE {
                    continue;
                }
                let mut new = DVector::from_fn(n, |i, _| {
                    let gap = value - self.diagonal[i];
                    residual[i]
                        / if gap.abs() < 1e-3 {
                            1e-3_f64.copysign(gap)
                        } else {
                            gap
                        }
                });
                new.normalize_mut();
                for _ in 0..2 {
                    for vector in &basis {
                        new.axpy(-vector.dot(&new), vector, 1.0);
                    }
                }
                let norm = new.norm();
                if norm > 1e-8 {
                    new /= norm;
                    images.push(self.multiply(&new));
                    basis.push(new);
                }
            }
        }
        None
    }
}

/// All eigenvalues in ascending order, with their eigenvectors as columns.
fn sorted_eigen(matrix: DMatrix<f64>) -> (Vec<f64>, DMatrix<f64>) {
    let eigen = SymmetricEigen::new(matrix);
    let mut order: Vec<usize> = (0..eigen.eigenvalues.len()).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[a].total_cmp(&eigen.eigenvalues[b]));
    let values = order.iter().map(|&k| eigen.eigenvalues[k]).collect();
    (values, eigen.eigenvectors.select_columns(&order))
}

/// Compute CISD energies from converged SCF data.
///
/// `orbital_energies`: canonical RHF orbital energies (Hartree, spatial MOs).
/// `coefficients`: MO coefficient matrix (n_ao × n_mo).
/// `eris`: AO ERIs in the packed layout of [`super::integrals::get_eri`].
/// `n_occupied`: number of occupied *spatial* orbitals.
/// `n_states`: number of excited states to report.
///
/// Without dipole integrals the oscillator strengths are reported as zero; use
/// [`compute_cisd_with_ao_dipoles`] to obtain them.
pub fn compute_cisd(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
) -> CisdResult {
    compute_cisd_inner(
        orbital_energies,
        coefficients,
        eris,
        n_basis,
        n_occupied,
        n_states,
        None,
    )
}

/// [`compute_cisd`] with oscillator strengths from the CI transition dipoles.
///
/// `ao_dipoles` are the `[D^x, D^y, D^z]` matrices in the AO basis (Bohr),
/// e.g. from [`crate::scf::dipole_matrix::dipole_matrices`].
pub fn compute_cisd_with_ao_dipoles(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
    ao_dipoles: &[DMatrix<f64>; 3],
) -> CisdResult {
    compute_cisd_inner(
        orbital_energies,
        coefficients,
        eris,
        n_basis,
        n_occupied,
        n_states,
        Some(ao_dipoles),
    )
}

/// `Σ_J ⟨I|r|J⟩ c_J` for every determinant `I`, per Cartesian component.
///
/// The one-electron operator connects a determinant to itself and to the ones
/// that differ by a single spin orbital.
fn apply_dipole(
    space: &[Determinant],
    mo_dipoles: &[DMatrix<f64>; 3],
    vector: &[f64],
) -> [Vec<f64>; 3] {
    let mut out = [
        vec![0.0; space.len()],
        vec![0.0; space.len()],
        vec![0.0; space.len()],
    ];
    for (row, d1) in space.iter().enumerate() {
        for (col, d2) in space.iter().enumerate() {
            let c = vector[col];
            if c == 0.0 {
                continue;
            }
            let diff_alpha = d1.alpha ^ d2.alpha;
            let diff_beta = d1.beta ^ d2.beta;
            match diff_alpha.count_ones() + diff_beta.count_ones() {
                0 => {
                    for mask in [d1.alpha, d1.beta] {
                        let mut bits = mask;
                        while bits != 0 {
                            let p = bits.trailing_zeros() as usize;
                            for axis in 0..3 {
                                out[axis][row] += c * mo_dipoles[axis][(p, p)];
                            }
                            bits &= bits - 1;
                        }
                    }
                }
                2 => {
                    // Both flips are in one spin: Ms is conserved in `space`.
                    let (diff, to_mask) = if diff_alpha != 0 {
                        (diff_alpha, d1.alpha)
                    } else {
                        (diff_beta, d1.beta)
                    };
                    let to = (diff & to_mask).trailing_zeros() as usize;
                    let from = (diff & !to_mask).trailing_zeros() as usize;
                    let phase = phase_between(d2, d1);
                    for axis in 0..3 {
                        out[axis][row] += c * phase * mo_dipoles[axis][(to, from)];
                    }
                }
                _ => {}
            }
        }
    }
    out
}

fn compute_cisd_inner(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
    ao_dipoles: Option<&[DMatrix<f64>; 3]>,
) -> CisdResult {
    let n_virtual = n_basis - n_occupied;
    if n_occupied == 0 || n_virtual == 0 || n_basis > 64 {
        return compute_cisd_perturbative(
            orbital_energies,
            coefficients,
            eris,
            n_basis,
            n_occupied,
            n_states,
            ao_dipoles,
        );
    }

    let space = build_space(n_basis, n_occupied);
    if space.len() > MAX_DETERMINANTS {
        return compute_cisd_perturbative(
            orbital_energies,
            coefficients,
            eris,
            n_basis,
            n_occupied,
            n_states,
            ao_dipoles,
        );
    }

    // Determinant space + Hamiltonian (shared builder).
    let (space, h) = build_hamiltonian(orbital_energies, coefficients, eris, n_basis, n_occupied);
    let n_dets = space.len();
    let e_ref = h.diagonal[0];

    let (energies, vectors) = h.lowest_eigenpairs(n_states.saturating_add(1).min(n_dets));

    let e_ground = energies[0];
    let correlation_energy = e_ground - e_ref;

    let ground_dipole = ao_dipoles.map(|dipoles| {
        let mo = [0, 1, 2].map(|axis| coefficients.transpose() * &dipoles[axis] * coefficients);
        apply_dipole(&space, &mo, vectors.column(0).as_slice())
    });

    // Excited states relative to the CI ground state.
    let n_out = n_states.min(n_dets.saturating_sub(1));
    let mut excitations = Vec::with_capacity(n_out);
    for (idx, &eigenvalue) in energies.iter().enumerate().skip(1).take(n_out) {
        let energy = eigenvalue - e_ground;
        if energy <= 0.0 {
            continue;
        }
        let energy_ev = energy * HARTREE_TO_EV;
        let wavelength_nm = 1239.84193 / energy_ev;

        let col = vectors.column(idx);
        // Determinant 0 is the reference, 1..=n_singles the singles.
        let n_singles = 2 * n_occupied * n_virtual;
        let singles_end = (1 + n_singles).min(n_dets);
        let singles_weight: f64 = col.rows(1, singles_end - 1).iter().map(|c| c * c).sum();

        let mut max_coeff = 0.0f64;
        let mut dom_idx = 0;
        for (k, &c) in col.iter().enumerate() {
            if c.abs() > max_coeff {
                max_coeff = c.abs();
                dom_idx = k;
            }
        }

        let mut transitions = Vec::new();
        if dom_idx > 0 {
            let det = space[dom_idx];
            let reference = space[0];
            for spin in 0..2 {
                let (det_mask, ref_mask) = if spin == 0 {
                    (det.alpha, reference.alpha)
                } else {
                    (det.beta, reference.beta)
                };
                // `hole` is occupied in the reference and empty in the
                // determinant; `particle` is the virtual orbital occupied in
                // the determinant. The public pair is (occupied, virtual).
                let mut hole = ref_mask & !det_mask;
                let mut particle = det_mask & !ref_mask;
                while hole != 0 && particle != 0 {
                    transitions.push((
                        hole.trailing_zeros() as usize,
                        particle.trailing_zeros() as usize,
                    ));
                    hole &= hole - 1;
                    particle &= particle - 1;
                }
            }
        }

        let character = if singles_weight > 0.5 {
            "singles"
        } else {
            "doubles"
        };

        let f_osc = ground_dipole.as_ref().map_or(0.0, |ground| {
            let dipole_sq: f64 = ground
                .iter()
                .map(|axis| {
                    axis.iter()
                        .zip(col.iter())
                        .map(|(g, c)| g * c)
                        .sum::<f64>()
                        .powi(2)
                })
                .sum();
            2.0 / 3.0 * energy * dipole_sq
        });

        excitations.push(CisdExcitation {
            energy,
            energy_ev,
            wavelength_nm,
            oscillator_strength: f_osc,
            dominant_transition: transitions,
            character: character.to_string(),
            singles_weight,
        });
    }

    CisdResult {
        excitations,
        correlation_energy,
        n_csfs: n_dets,
        approximation: "full".to_string(),
    }
}

/// Perturbative CISD approximation for large CI spaces.
///
/// Uses CIS for excitations + the MP2 correlation energy for the doubles
/// contribution.
fn compute_cisd_perturbative(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
    n_states: usize,
    ao_dipoles: Option<&[DMatrix<f64>; 3]>,
) -> CisdResult {
    let n_virtual = n_basis - n_occupied;
    if n_virtual == 0 {
        return CisdResult {
            excitations: Vec::new(),
            correlation_energy: 0.0,
            n_csfs: 0,
            approximation: "perturbative".to_string(),
        };
    }

    let mo = ao_to_mo_transform(coefficients, eris, n_basis, n_basis);

    // Closed-shell MP2 correlation energy (spin-summed form, spatial MOs):
    //   E = Σ_ijab (ia|jb)[2(ia|jb) − (ib|ja)] / (ε_i+ε_j−ε_a−ε_b)
    // with the sum over all occupied/virtual spatial orbitals (the spin
    // summation is already contained in the 2(ia|jb) − (ib|ja) factor).
    // Verified against PySCF `mp.MP2`: H2O/STO-3G −0.0355456516 Ha.
    let mut e_corr = 0.0;
    for i in 0..n_occupied {
        for j in 0..n_occupied {
            for a in n_occupied..n_basis {
                for b in n_occupied..n_basis {
                    let ijab = mo.get(i, a, j, b);
                    let ijba = mo.get(i, b, j, a);
                    let denom = orbital_energies[i] + orbital_energies[j]
                        - orbital_energies[a]
                        - orbital_energies[b];
                    if denom >= -1e-12 {
                        continue;
                    }
                    e_corr += ijab * (2.0 * ijab - ijba) / denom;
                }
            }
        }
    }

    let cis = match ao_dipoles {
        Some(dipoles) => super::cis::compute_cis_with_ao_dipoles(
            orbital_energies,
            coefficients,
            eris,
            n_basis,
            n_occupied,
            n_states,
            dipoles,
        ),
        None => super::cis::compute_cis(
            orbital_energies,
            coefficients,
            eris,
            n_basis,
            n_occupied,
            n_states,
        ),
    };

    let excitations = cis
        .excitations
        .into_iter()
        .map(|e| CisdExcitation {
            energy: e.energy,
            energy_ev: e.energy_ev,
            wavelength_nm: e.wavelength_nm,
            oscillator_strength: e.oscillator_strength,
            dominant_transition: vec![e.dominant_transition],
            character: "singles".to_string(),
            singles_weight: 1.0,
        })
        .collect();

    // Determinant count of the CISD space (same convention as the full path):
    // reference + singles + (αα→αα) + (αβ→αβ) + (ββ→ββ) doubles.
    let n_pairs_occ = n_occupied * (n_occupied - 1) / 2;
    let n_pairs_virt = n_virtual * (n_virtual - 1) / 2;
    let n_dets = 1
        + 2 * n_occupied * n_virtual
        + n_occupied * n_occupied * n_virtual * n_virtual
        + 2 * n_pairs_occ * n_pairs_virt;

    CisdResult {
        excitations,
        correlation_energy: e_corr,
        n_csfs: n_dets,
        approximation: "perturbative".to_string(),
    }
}

/// Debug helper: determinant space as (alpha_mask, beta_mask) pairs.
#[doc(hidden)]
pub fn debug_space(n_basis: usize, n_occupied: usize) -> Vec<(u64, u64)> {
    build_space(n_basis, n_occupied)
        .into_iter()
        .map(|d| (d.alpha, d.beta))
        .collect()
}

/// Build the CISD determinant space and Hamiltonian matrix.
///
/// Shared by [`compute_cisd`] and the cross-check test that compares the
/// matrix against an explicit second-quantized reference
/// (`tests/cisd_brute.rs`, exposed through [`debug_matrix`]).
fn build_hamiltonian(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
) -> (Vec<Determinant>, SparseSymmetric) {
    let space = build_space(n_basis, n_occupied);
    let mo = ao_to_mo_transform(coefficients, eris, n_basis, n_basis);
    let spin_of = |idx: usize| idx / n_basis;
    let spatial_of = |idx: usize| idx % n_basis;
    let mut h_mo = DMatrix::zeros(n_basis, n_basis);
    for p in 0..n_basis {
        for q in 0..n_basis {
            let mut fock = 0.0;
            for j in 0..n_occupied {
                fock += 2.0 * mo.get(p, q, j, j) - mo.get(p, j, j, q);
            }
            h_mo[(p, q)] = if p == q {
                orbital_energies[p] - fock
            } else {
                -fock
            };
        }
    }
    let so_h = |p: usize, q: usize| -> f64 {
        if spin_of(p) == spin_of(q) {
            h_mo[(spatial_of(p), spatial_of(q))]
        } else {
            0.0
        }
    };
    let so_eri = |p: usize, q: usize, r: usize, s: usize| -> f64 {
        if spin_of(p) == spin_of(q) && spin_of(r) == spin_of(s) {
            mo.get(spatial_of(p), spatial_of(q), spatial_of(r), spatial_of(s))
        } else {
            0.0
        }
    };
    let n_dets = space.len();
    let mut occ_lists: Vec<u32> = Vec::with_capacity(n_dets * 2 * n_occupied);
    let mut occ_offsets: Vec<usize> = Vec::with_capacity(n_dets + 1);
    for det in &space {
        occ_offsets.push(occ_lists.len());
        let mut a = det.alpha;
        while a != 0 {
            occ_lists.push(a.trailing_zeros());
            a &= a - 1;
        }
        let mut b = det.beta;
        while b != 0 {
            occ_lists.push(n_basis as u32 + b.trailing_zeros());
            b &= b - 1;
        }
    }
    occ_offsets.push(occ_lists.len());
    let mut h = SparseSymmetric::default();
    for row in 0..n_dets {
        for col in 0..=row {
            let mut val = 0.0;
            if row == col {
                let occ = &occ_lists[occ_offsets[row]..occ_offsets[row + 1]];
                for &p in occ {
                    let p = p as usize;
                    val += so_h(p, p);
                    for &q in occ {
                        let q = q as usize;
                        val += 0.5 * (so_eri(p, p, q, q) - so_eri(p, q, q, p));
                    }
                }
            } else {
                let d1 = space[row];
                let d2 = space[col];
                let diff_alpha = (d1.alpha ^ d2.alpha).count_ones() as usize;
                let diff_beta = (d1.beta ^ d2.beta).count_ones() as usize;
                match diff_alpha + diff_beta {
                    2 => {
                        let (from, to) = if diff_alpha == 2 {
                            (
                                (d2.alpha & !d1.alpha).trailing_zeros() as usize,
                                (d1.alpha & !d2.alpha).trailing_zeros() as usize,
                            )
                        } else {
                            (
                                (d2.beta & !d1.beta).trailing_zeros() as usize + n_basis,
                                (d1.beta & !d2.beta).trailing_zeros() as usize + n_basis,
                            )
                        };
                        let phase = phase_between(&d2, &d1);
                        let mut one = so_h(from, to);
                        for &j in &occ_lists[occ_offsets[col]..occ_offsets[col + 1]] {
                            let j = j as usize;
                            one += so_eri(from, to, j, j) - so_eri(from, j, j, to);
                        }
                        val = phase * one;
                    }
                    4 => {
                        let mut removed = [0usize; 2];
                        let mut added = [0usize; 2];
                        let mut n_rem = 0;
                        let mut n_add = 0;
                        for spin in 0..2 {
                            let (mask2, mask1) = if spin == 0 {
                                (d2.alpha, d1.alpha)
                            } else {
                                (d2.beta, d1.beta)
                            };
                            let mut gone = mask2 & !mask1;
                            while gone != 0 {
                                removed[n_rem] = gone.trailing_zeros() as usize + spin * n_basis;
                                n_rem += 1;
                                gone &= gone - 1;
                            }
                            let mut new = mask1 & !mask2;
                            while new != 0 {
                                added[n_add] = new.trailing_zeros() as usize + spin * n_basis;
                                n_add += 1;
                                new &= new - 1;
                            }
                        }
                        let phase = phase_between(&d2, &d1);
                        val = phase
                            * (so_eri(removed[0], added[0], removed[1], added[1])
                                - so_eri(removed[0], added[1], removed[1], added[0]));
                    }
                    _ => {}
                }
            }
            if row == col {
                h.diagonal.push(val);
            } else if val != 0.0 {
                h.lower.push((col as u32, val));
            }
        }
        h.row_ends.push(h.lower.len());
    }
    (space, h)
}

/// Debug helper: CISD Hamiltonian matrix (same builder as `compute_cisd`).
#[doc(hidden)]
pub fn debug_matrix(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
) -> DMatrix<f64> {
    build_hamiltonian(orbital_energies, coefficients, eris, n_basis, n_occupied)
        .1
        .to_dense()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_build_space_h2() {
        // H2/STO-3G: 1 occupied + 1 virtual spatial → 2 singles (α, β) and
        // one same-orbital double (0α0β → 1α1β).
        let space = build_space(2, 1);
        assert_eq!(space.len(), 4);
        let double = space.last().unwrap();
        assert_eq!(double.popcount(), 2);
        assert_eq!(double.alpha, 0b10);
        assert_eq!(double.beta, 0b10);
    }

    #[test]
    fn test_build_space_counts() {
        // 2 occupied + 2 virtual spatial (4 + 4 spin orbitals):
        //   singles: 2 (spin) · 2 · 2 = 8
        //   doubles: (αα→αα) 1 + (αβ→αβ) 4·4 + (ββ→ββ) 1 = 18
        let space = build_space(4, 2);
        assert_eq!(space.len(), 1 + 8 + 18);
        // Every determinant keeps N_alpha = N_beta = 2.
        for det in &space {
            assert_eq!(det.alpha.count_ones(), 2);
            assert_eq!(det.beta.count_ones(), 2);
        }
    }

    #[test]
    fn test_cisd_h2_two_determinants() {
        // H2/STO-3G-like model with the same-orbital double present.
        let orbital_energies = vec![-0.5783, 0.6704];
        // Identity coefficients so the "AO" ERIs below are the MO integrals.
        let c = DMatrix::identity(2, 2);
        let n = 2;
        // Minimal ERIs (values in the ballpark of STO-3G H2), packed layout.
        let n_pair = n * (n + 1) / 2;
        let mut eris = vec![0.0; n_pair * (n_pair + 1) / 2];
        let mut set = |i: usize, j: usize, k: usize, l: usize, v: f64| {
            eris[super::super::integrals::eri_index(i, j, k, l, n)] = v;
        };
        set(0, 0, 0, 0, 0.6746);
        set(0, 0, 1, 1, 0.6636);
        set(1, 1, 1, 1, 0.6975);
        set(0, 1, 0, 1, 0.1813);

        let result = compute_cisd(&orbital_energies, &c, &eris, n, 1, 3);
        assert_eq!(result.approximation, "full");
        assert_eq!(result.n_csfs, 4);
        // The same-orbital double must lower the energy below the reference.
        assert!(
            result.correlation_energy < -0.01,
            "correlation = {}",
            result.correlation_energy
        );
    }

    #[test]
    fn test_cisd_perturbative_fallback() {
        // 20 basis / 4 occupied spatial → 5632 determinants > MAX_DETERMINANTS.
        let n = 20;
        let orbital_energies: Vec<f64> = (0..n).map(|i| -0.5 + 0.05 * i as f64).collect();
        let c = DMatrix::identity(n, n);
        let n_pair = n * (n + 1) / 2;
        let eris = vec![0.0; n_pair * (n_pair + 1) / 2];
        let result = compute_cisd(&orbital_energies, &c, &eris, n, 4, 3);
        assert_eq!(result.approximation, "perturbative");
    }

    #[test]
    fn davidson_finds_the_states_of_the_full_diagonalisation() {
        // Ammonia (degenerate states) and hydrogen cyanide (linear).
        let ammonia: (&[u8], &[[f64; 3]]) = (
            &[7, 1, 1, 1],
            &[
                [0.0, 0.0, 0.0],
                [0.9377, 0.0, 0.3816],
                [-0.46885, 0.81207, 0.3816],
                [-0.46885, -0.81207, 0.3816],
            ],
        );
        let hydrogen_cyanide: (&[u8], &[[f64; 3]]) = (
            &[1, 6, 7],
            &[[0.0, 0.0, -1.064], [0.0, 0.0, 0.0], [0.0, 0.0, 1.156]],
        );
        for (elements, positions) in [ammonia, hydrogen_cyanide] {
            let system =
                crate::scf::types::MolecularSystem::from_angstrom(elements, positions, 0, 1);
            let scf = crate::scf::scf_loop::run_scf(&system, &Default::default());
            let basis = crate::hf::basis::build_sto3g_basis(elements, positions);
            let n = basis.n_basis();
            let occupied = elements.iter().map(|&z| z as usize).sum::<usize>() / 2;
            let (_, h) = build_hamiltonian(
                &scf.orbital_energies,
                &scf.mo_coefficients,
                &crate::hf::integrals::compute_eris(&basis),
                n,
                occupied,
            );
            assert!(h.len() > DENSE_DETERMINANTS);
            let (values, vectors) = h.davidson(12).expect("converges");
            let (expected, _) = sorted_eigen(h.to_dense());
            for (value, exact) in values.iter().zip(&expected) {
                assert!((value - exact).abs() < 1e-10, "{value} {exact}");
            }
            let overlap = vectors.transpose() * &vectors;
            assert!((overlap - DMatrix::identity(12, 12)).norm() < 1e-9);
        }
    }
}
