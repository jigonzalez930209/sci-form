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

use super::mo_transform::{ao_to_mo_transform, MoIntegrals};
use nalgebra::{DMatrix, DMatrixView, DVector, SymmetricEigen};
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

/// Largest determinant space; above this the perturbative (CIS + MP2) path is used.
const MAX_DETERMINANTS: usize = 200_000;

/// Largest product of determinants and states of the iterative diagonalisation, whose
/// vectors then take about 1 GB.
const MAX_ITERATIVE_SIZE: usize = 5_000_000;

/// Largest space for which a complete diagonalisation is affordable, when too
/// many states are requested for the iterative one.
const MAX_DENSE_DETERMINANTS: usize = 5000;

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

/// Number of determinants of [`build_space`]: the reference, the singles, and the
/// αα, ββ and αβ doubles.
fn space_size(n_occupied: usize, n_virtual: usize) -> usize {
    let pairs = |n: usize| n * n.saturating_sub(1) / 2;
    1 + 2 * n_occupied * n_virtual
        + (n_occupied * n_virtual).pow(2)
        + 2 * pairs(n_occupied) * pairs(n_virtual)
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

/// `f(0), f(1), …, f(n - 1)`, on every core when the `parallel` feature is on.
#[cfg(feature = "parallel")]
fn map_indices<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    use rayon::prelude::*;
    (0..n).into_par_iter().map(f).collect()
}

#[cfg(not(feature = "parallel"))]
fn map_indices<T>(n: usize, f: impl Fn(usize) -> T) -> Vec<T> {
    (0..n).map(f).collect()
}

/// Rows of each part of a product of tall matrices, on every core when possible.
const PART: usize = 4096;

/// `aᵀ b` for matrices with many rows.
fn tall_tr_mul(a: DMatrixView<f64>, b: DMatrixView<f64>) -> DMatrix<f64> {
    map_indices(a.nrows().div_ceil(PART), |part| {
        let start = part * PART;
        let rows = PART.min(a.nrows() - start);
        a.rows(start, rows).tr_mul(&b.rows(start, rows))
    })
    .into_iter()
    .sum()
}

/// `a b` for `a` with many rows.
fn tall_mul(a: DMatrixView<f64>, b: &DMatrix<f64>) -> DMatrix<f64> {
    let parts = map_indices(a.nrows().div_ceil(PART), |part| {
        let start = part * PART;
        a.rows(start, PART.min(a.nrows() - start)) * b
    });
    let mut out = DMatrix::zeros(a.nrows(), b.ncols());
    for (part, block) in parts.iter().enumerate() {
        out.rows_mut(part * PART, block.nrows()).copy_from(block);
    }
    out
}

/// CI coefficients by excitation: `ia` stands for `i * n_virtual + a`.
///
/// The doubles of equal spin are antisymmetric in `i, j` and in `a, b`, and are kept for
/// every index, so that sums over them are matrix products.
struct Amplitudes {
    reference: f64,
    /// Singles of alpha and beta spin.
    singles: [DVector<f64>; 2],
    /// αα and ββ doubles, `[ia, jb]`.
    same: [DMatrix<f64>; 2],
    /// αβ doubles, alpha `ia` in rows and beta `jb` in columns.
    mixed: DMatrix<f64>,
}

/// Place of a determinant in [`Amplitudes`].
#[derive(Clone, Copy)]
enum Slot {
    Reference,
    Single { spin: usize, ia: usize },
    Same { spin: usize, ia: usize, jb: usize },
    Mixed { ia: usize, jb: usize },
}

/// The Hamiltonian relative to the energy of the reference, as contractions of the
/// coefficients with blocks of the MO integrals. No matrix element is stored.
struct Hamiltonian {
    n_occupied: usize,
    n_virtual: usize,
    space: Vec<Determinant>,
    /// Place of every determinant, and its sign relative to `a†_a a†_b a_j a_i |0⟩`.
    slots: Vec<(Slot, f64)>,
    diagonal: Vec<f64>,
    elements: SlaterCondon,
    /// `ε_a − ε_i`
    gaps: DVector<f64>,
    /// `(ia|jb)`
    ovov: DMatrix<f64>,
    /// `(ij|ab)` as `[ia, jb]`
    oovv: DMatrix<f64>,
    /// `(ac|bd)` as `[cd, ab]`
    ladder_virtual: DMatrix<f64>,
    /// `(ki|lj)` as `[kl, ij]`
    ladder_occupied: DMatrix<f64>,
    /// For every `c`, `(ca|jb)` as `[a, jb]`
    vvov: Vec<DMatrix<f64>>,
    /// For every `k`, `(ki|jb)` as `[i, jb]`
    ooov: Vec<DMatrix<f64>>,
}

/// `m[ia, jb]` as `[ib, ja]`; its own inverse.
fn swap_virtuals(m: &DMatrix<f64>, v: usize) -> DMatrix<f64> {
    DMatrix::from_fn(m.nrows(), m.ncols(), |ia, jb| {
        m[(ia / v * v + jb % v, jb / v * v + ia % v)]
    })
}

/// `m[ia, jb] − m[ib, ja] − m[ja, ib] + m[jb, ia]`
fn antisymmetrised(m: &DMatrix<f64>, v: usize) -> DMatrix<f64> {
    let direct = m + m.transpose();
    let exchanged = swap_virtuals(&direct, v);
    direct - exchanged
}

impl Hamiltonian {
    fn new(
        orbital_energies: &[f64],
        coefficients: &DMatrix<f64>,
        eris: &[f64],
        n_basis: usize,
        n_occupied: usize,
    ) -> Self {
        let (o, v) = (n_occupied, n_basis - n_occupied);
        let n = o * v;
        let space = build_space(n_basis, n_occupied);
        let elements = SlaterCondon::new(orbital_energies, coefficients, eris, n_basis, n_occupied);
        let mo = &elements.mo;
        let (occ, virt) = (|ia: usize| ia / v, |ia: usize| o + ia % v);

        let reference = space[0];
        let slots: Vec<(Slot, f64)> = space
            .iter()
            .map(|det| {
                // The excitations of one spin, `ia` paired in ascending order.
                let excitations = |det: u64, reference: u64| {
                    let (mut holes, mut particles) = (reference & !det, det & !reference);
                    std::iter::from_fn(move || {
                        (holes != 0).then(|| {
                            let i = holes.trailing_zeros() as usize;
                            let a = particles.trailing_zeros() as usize - o;
                            holes &= holes - 1;
                            particles &= particles - 1;
                            i * v + a
                        })
                    })
                };
                let mut alpha = excitations(det.alpha, reference.alpha);
                let mut beta = excitations(det.beta, reference.beta);
                let slot = match (alpha.next(), alpha.next(), beta.next(), beta.next()) {
                    (Some(ia), Some(jb), ..) => Slot::Same { spin: 0, ia, jb },
                    (_, _, Some(ia), Some(jb)) => Slot::Same { spin: 1, ia, jb },
                    (Some(ia), _, Some(jb), _) => Slot::Mixed { ia, jb },
                    (Some(ia), ..) => Slot::Single { spin: 0, ia },
                    (_, _, Some(ia), _) => Slot::Single { spin: 1, ia },
                    _ => Slot::Reference,
                };
                (slot, phase_between(&reference, det))
            })
            .collect();

        let gaps = DVector::from_fn(n, |ia, _| {
            orbital_energies[virt(ia)] - orbital_energies[occ(ia)]
        });
        let ovov = DMatrix::from_fn(n, n, |x, y| mo.get(occ(x), virt(x), occ(y), virt(y)));
        let oovv = DMatrix::from_fn(n, n, |x, y| mo.get(occ(x), occ(y), virt(x), virt(y)));

        // Energy of every determinant from its orbital energies and pair interactions.
        let coulomb = |p: usize, q: usize| mo.get(p, p, q, q);
        let exchange = |p: usize, q: usize| mo.get(p, q, q, p);
        let single =
            |ia: usize| gaps[ia] - coulomb(occ(ia), virt(ia)) + exchange(occ(ia), virt(ia));
        let double = |ia: usize, jb: usize, same_spin: bool| {
            let pair =
                |p: usize, q: usize| coulomb(p, q) - if same_spin { exchange(p, q) } else { 0.0 };
            let (i, a, j, b) = (occ(ia), virt(ia), occ(jb), virt(jb));
            single(ia) + single(jb) + pair(i, j) + pair(a, b) - pair(i, b) - pair(j, a)
        };
        let diagonal = slots
            .iter()
            .map(|&(slot, _)| match slot {
                Slot::Reference => 0.0,
                Slot::Single { ia, .. } => single(ia),
                Slot::Same { ia, jb, .. } => double(ia, jb, true),
                Slot::Mixed { ia, jb } => double(ia, jb, false),
            })
            .collect();

        let ladder_virtual = DMatrix::from_fn(v * v, v * v, |cd, ab| {
            mo.get(o + ab / v, o + cd / v, o + ab % v, o + cd % v)
        });
        let ladder_occupied = DMatrix::from_fn(o * o, o * o, |kl, ij| {
            mo.get(kl / o, ij / o, kl % o, ij % o)
        });
        let vvov = (0..v)
            .map(|c| DMatrix::from_fn(v, n, |a, y| mo.get(o + c, o + a, occ(y), virt(y))))
            .collect();
        let ooov = (0..o)
            .map(|k| DMatrix::from_fn(o, n, |i, y| mo.get(k, i, occ(y), virt(y))))
            .collect();
        Self {
            n_occupied: o,
            n_virtual: v,
            space,
            slots,
            diagonal,
            elements,
            gaps,
            ovov,
            oovv,
            ladder_virtual,
            ladder_occupied,
            vvov,
            ooov,
        }
    }

    fn len(&self) -> usize {
        self.space.len()
    }

    fn amplitudes(&self, x: &[f64]) -> Amplitudes {
        let (n, v) = (self.gaps.len(), self.n_virtual);
        let mut out = Amplitudes {
            reference: 0.0,
            singles: [DVector::zeros(n), DVector::zeros(n)],
            same: [DMatrix::zeros(n, n), DMatrix::zeros(n, n)],
            mixed: DMatrix::zeros(n, n),
        };
        for (&(slot, sign), x) in self.slots.iter().zip(x) {
            let value = sign * x;
            match slot {
                Slot::Reference => out.reference = value,
                Slot::Single { spin, ia } => out.singles[spin][ia] = value,
                Slot::Mixed { ia, jb } => out.mixed[(ia, jb)] = value,
                Slot::Same { spin, ia, jb } => {
                    let (ib, ja) = (ia / v * v + jb % v, jb / v * v + ia % v);
                    let block = &mut out.same[spin];
                    block[(ia, jb)] = value;
                    block[(jb, ia)] = value;
                    block[(ib, ja)] = -value;
                    block[(ja, ib)] = -value;
                }
            }
        }
        out
    }

    fn vector(&self, amplitudes: &Amplitudes) -> DVector<f64> {
        DVector::from_iterator(
            self.len(),
            self.slots.iter().map(|&(slot, sign)| {
                sign * match slot {
                    Slot::Reference => amplitudes.reference,
                    Slot::Single { spin, ia } => amplitudes.singles[spin][ia],
                    Slot::Same { spin, ia, jb } => amplitudes.same[spin][(ia, jb)],
                    Slot::Mixed { ia, jb } => amplitudes.mixed[(ia, jb)],
                }
            }),
        )
    }

    /// `Σ_c s_ic (ca|jb) − Σ_k (ki|jb) s_ka` as `[ia, jb]`: a single that excites a second
    /// electron.
    fn doubles_from_singles(&self, singles: &DVector<f64>) -> DMatrix<f64> {
        let (o, v) = (self.n_occupied, self.n_virtual);
        let mut out = DMatrix::zeros(o * v, o * v);
        for ic in 0..o * v {
            let (i, c) = (ic / v, ic % v);
            let mut rows = out.rows_mut(i * v, v);
            rows.zip_apply(&self.vvov[c], |x, y| *x += singles[ic] * y);
            for l in 0..o {
                let mut row = out.row_mut(l * v + c);
                row.zip_apply(&self.ooov[i].row(l), |x, y| *x -= singles[ic] * y);
            }
        }
        out
    }

    /// The transpose of [`Self::doubles_from_singles`].
    fn singles_from_doubles(&self, doubles: &DMatrix<f64>) -> DVector<f64> {
        let v = self.n_virtual;
        DVector::from_fn(doubles.nrows(), |ic, _| {
            let (i, c) = (ic / v, ic % v);
            let particle = doubles.rows(i * v, v).dot(&self.vvov[c]);
            let hole = doubles
                .rows_with_step(c, self.n_occupied, v - 1)
                .dot(&self.ooov[i]);
            particle - hole
        })
    }

    /// `Σ_cd (ac|bd) t[ic, jd] + Σ_kl (ki|lj) t[ka, lb]`
    fn ladders(&self, t: &DMatrix<f64>) -> DMatrix<f64> {
        let (o, v) = (self.n_occupied, self.n_virtual);
        // [ij, ab]
        let pairs = DMatrix::from_fn(o * o, v * v, |ij, ab| {
            t[(ij / o * v + ab / v, ij % o * v + ab % v)]
        });
        let sum = &pairs * &self.ladder_virtual + self.ladder_occupied.tr_mul(&pairs);
        DMatrix::from_fn(o * v, o * v, |ia, jb| {
            sum[(ia / v * o + jb / v, ia % v * v + jb % v)]
        })
    }

    /// Product of the Hamiltonian and a vector.
    fn multiply(&self, x: &[f64]) -> DVector<f64> {
        let v = self.n_virtual;
        let x = self.amplitudes(x);
        let direct = &self.ovov - &self.oovv;

        let reference =
            x.mixed.dot(&self.ovov) + 0.5 * (x.same[0].dot(&self.ovov) + x.same[1].dot(&self.ovov));

        let mixed_t = x.mixed.transpose();
        let singles = [0, 1].map(|spin| {
            let mixed = if spin == 0 { &x.mixed } else { &mixed_t };
            self.gaps.component_mul(&x.singles[spin])
                + &direct * &x.singles[spin]
                + &self.ovov * &x.singles[1 - spin]
                + self.singles_from_doubles(&(&x.same[spin] + mixed))
        });

        let from_singles = [0, 1].map(|spin| self.doubles_from_singles(&x.singles[spin]));
        let diagonal = |t: &DMatrix<f64>, out: &mut DMatrix<f64>| {
            for (column, gap) in self.gaps.iter().enumerate() {
                for (row, other) in self.gaps.iter().enumerate() {
                    out[(row, column)] += (gap + other) * t[(row, column)];
                }
            }
        };
        let same = [0, 1].map(|spin| {
            let mixed = if spin == 0 { &x.mixed } else { &mixed_t };
            let mut ring = &x.same[spin] * &direct + mixed * &self.ovov + &from_singles[spin];
            ring.zip_apply(&self.ovov, |r, k| *r += 0.5 * x.reference * k);
            let mut out = antisymmetrised(&ring, v) + self.ladders(&x.same[spin]);
            diagonal(&x.same[spin], &mut out);
            out
        });

        // The particle of one spin with the hole of the other.
        let crossed = swap_virtuals(&x.mixed, v);
        let crossed = &crossed * &self.oovv + &self.oovv * &crossed;
        let mut mixed = &x.mixed * &direct
            + &direct * &x.mixed
            + &x.same[0] * &self.ovov
            + &self.ovov * &x.same[1]
            + &from_singles[0]
            + from_singles[1].transpose()
            + self.ladders(&x.mixed)
            - swap_virtuals(&crossed, v);
        mixed.zip_apply(&self.ovov, |m, k| *m += x.reference * k);
        diagonal(&x.mixed, &mut mixed);

        self.vector(&Amplitudes {
            reference,
            singles,
            same,
            mixed,
        })
    }

    /// Product of a one-electron operator, given in the MO basis, and a vector.
    fn apply_one_electron(&self, operator: &DMatrix<f64>, x: &[f64]) -> DVector<f64> {
        let (o, v) = (self.n_occupied, self.n_virtual);
        let n = o * v;
        let x = self.amplitudes(x);
        let expected: f64 = 2.0 * (0..o).map(|i| operator[(i, i)]).sum::<f64>();
        let excite = DVector::from_fn(n, |ia, _| operator[(ia / v, o + ia % v)]);
        // Moves the particle or the hole of one excitation.
        let shift = DMatrix::from_fn(n, n, |ia, jb| {
            let (i, a, j, b) = (ia / v, ia % v, jb / v, jb % v);
            let particle = if i == j {
                operator[(o + a, o + b)]
            } else {
                0.0
            };
            let hole = if a == b { operator[(i, j)] } else { 0.0 };
            particle - hole
        });
        let singles = [0, 1].map(|spin| {
            let from_mixed = if spin == 0 {
                &x.mixed * &excite
            } else {
                x.mixed.tr_mul(&excite)
            };
            &x.singles[spin] * expected
                + &excite * x.reference
                + &shift * &x.singles[spin]
                + &x.same[spin] * &excite
                + from_mixed
        });
        let same = [0, 1].map(|spin| {
            let t = &x.same[spin];
            t * expected
                + &shift * t
                + t * &shift
                + antisymmetrised(&(&x.singles[spin] * excite.transpose()), v)
        });
        let mixed = &x.mixed * expected
            + &shift * &x.mixed
            + &x.mixed * &shift
            + &x.singles[0] * excite.transpose()
            + &excite * x.singles[1].transpose();
        self.vector(&Amplitudes {
            reference: expected * x.reference
                + excite.dot(&x.singles[0])
                + excite.dot(&x.singles[1]),
            singles,
            same,
            mixed,
        })
    }

    /// Matrix among some determinants, relative to the energy of the reference.
    fn submatrix(&self, determinants: &[usize]) -> DMatrix<f64> {
        let n = determinants.len();
        let columns = map_indices(n, |column| {
            let from = &self.space[determinants[column]];
            (0..=column)
                .map(|row| {
                    if row == column {
                        self.diagonal[determinants[row]]
                    } else {
                        self.elements.between(from, &self.space[determinants[row]])
                    }
                })
                .collect::<Vec<_>>()
        });
        DMatrix::from_fn(n, n, |row, column| {
            columns[row.max(column)][row.min(column)]
        })
    }

    /// The `count` lowest eigenvalues in ascending order, with their eigenvectors as columns.
    /// `None` if they need the complete diagonalisation of a matrix too large for it.
    fn lowest_eigenpairs(&self, count: usize) -> Option<(Vec<f64>, DMatrix<f64>)> {
        if self.len() > DENSE_DETERMINANTS
            && count <= self.len() / 20
            && self.len() * (count + 5) <= MAX_ITERATIVE_SIZE
        {
            if let Some(pairs) = self.davidson(count) {
                return Some(pairs);
            }
        }
        if self.len() > MAX_DENSE_DETERMINANTS {
            return None;
        }
        let everything: Vec<usize> = (0..self.len()).collect();
        let (values, vectors) = sorted_eigen(self.submatrix(&everything));
        Some((values[..count].to_vec(), vectors.columns(0, count).into()))
    }

    /// Block Davidson iteration; `None` if it does not converge.
    ///
    /// It starts from the exact eigenvectors in the space of the determinants of lowest
    /// energy, so that every symmetry and spin with a low state is present, and follows
    /// some more states than asked so that none is skipped.
    fn davidson(&self, count: usize) -> Option<(Vec<f64>, DMatrix<f64>)> {
        // The error of an eigenvalue is about the square of its residual.
        const TOLERANCE: f64 = 1e-7;
        const TOLERANCE_OF_THE_REST: f64 = 1e-4;
        const MAX_ITERATIONS: usize = 100;
        let n = self.len();
        let followed = count + 5;

        let mut lowest: Vec<usize> = (0..n).collect();
        lowest.sort_by(|&a, &b| self.diagonal[a].total_cmp(&self.diagonal[b]));
        let model_size = DENSE_DETERMINANTS.max(2 * followed).min(n);
        lowest.truncate(model_size);
        let (_, start) = sorted_eigen(self.submatrix(&lowest));
        // The trial vectors and their products with the matrix are the first `size` columns.
        let capacity = 13 * followed;
        let mut basis = DMatrix::zeros(n, capacity);
        let mut images = DMatrix::zeros(n, capacity);
        let mut projected = DMatrix::zeros(capacity, capacity);
        for state in 0..followed {
            for (k, &det) in lowest.iter().enumerate() {
                basis[(det, state)] = start[(k, state)];
            }
        }
        let mut done = 0;
        let mut size = followed;

        for _ in 0..MAX_ITERATIONS {
            let new = map_indices(size - done, |k| {
                self.multiply(basis.column(done + k).as_slice())
            });
            for (k, image) in new.iter().enumerate() {
                images.set_column(done + k, image);
            }
            let block = tall_tr_mul(basis.columns(0, size), images.columns(done, size - done));
            for row in 0..size {
                for column in done..size {
                    projected[(row, column)] = block[(row, column - done)];
                    projected[(column, row)] = block[(row, column - done)];
                }
            }

            let (values, rotation) = sorted_eigen(projected.view((0, 0), (size, size)).into());
            let rotation = rotation.columns(0, followed).into_owned();
            let states = tall_mul(basis.columns(0, size), &rotation);
            let state_images = tall_mul(images.columns(0, size), &rotation);
            let mut residuals = state_images.clone();
            for (k, mut residual) in residuals.column_iter_mut().enumerate() {
                residual.axpy(-values[k], &states.column(k), 1.0);
            }
            let open: Vec<usize> = (0..followed)
                .filter(|&k| {
                    let tolerance = if k < count {
                        TOLERANCE
                    } else {
                        TOLERANCE_OF_THE_REST
                    };
                    residuals.column(k).norm() >= tolerance
                })
                .collect();
            if open.is_empty() {
                return Some((
                    values[..count].to_vec(),
                    states.columns(0, count).into_owned(),
                ));
            }
            if size + followed > 12 * followed {
                basis.columns_mut(0, followed).copy_from(&states);
                images.columns_mut(0, followed).copy_from(&state_images);
                projected.fill(0.0);
                for k in 0..followed {
                    projected[(k, k)] = values[k];
                }
                size = followed;
            }
            done = size;

            let mut corrections = residuals.select_columns(&open);
            for (mut correction, &k) in corrections.column_iter_mut().zip(&open) {
                for (element, &diagonal) in correction.iter_mut().zip(&self.diagonal) {
                    let gap = values[k] - diagonal;
                    *element /= if gap.abs() < 1e-3 {
                        1e-3_f64.copysign(gap)
                    } else {
                        gap
                    };
                }
                correction.normalize_mut();
            }
            for _ in 0..2 {
                let known = basis.columns(0, size);
                let overlap = tall_tr_mul(known, corrections.columns(0, open.len()));
                corrections -= tall_mul(known, &overlap);
            }
            for correction in corrections.column_iter() {
                let mut new = correction.into_owned();
                for _ in 0..2 {
                    // Only the vectors added in this iteration are not orthogonal yet.
                    let added = basis.columns(done, size - done);
                    new -= added * added.tr_mul(&new);
                }
                let norm = new.norm();
                if norm > 1e-8 {
                    basis.set_column(size, &(new / norm));
                    size += 1;
                }
            }
            if size == done {
                return None;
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
    let perturbative = || {
        compute_cisd_perturbative(
            orbital_energies,
            coefficients,
            eris,
            n_basis,
            n_occupied,
            n_states,
            ao_dipoles,
        )
    };
    if n_occupied == 0
        || n_virtual == 0
        || n_basis > 64
        || space_size(n_occupied, n_virtual) > MAX_DETERMINANTS
    {
        return perturbative();
    }

    let h = Hamiltonian::new(orbital_energies, coefficients, eris, n_basis, n_occupied);
    let space = &h.space;
    let n_dets = h.len();

    let Some((energies, vectors)) = h.lowest_eigenpairs(n_states.saturating_add(1).min(n_dets))
    else {
        return perturbative();
    };

    let e_ground = energies[0];
    let correlation_energy = e_ground;

    let ground_dipole = ao_dipoles.map(|dipoles| {
        [0, 1, 2].map(|axis| {
            let mo = coefficients.transpose() * &dipoles[axis] * coefficients;
            h.apply_one_electron(&mo, vectors.column(0).as_slice())
        })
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

    CisdResult {
        excitations,
        correlation_energy: e_corr,
        n_csfs: space_size(n_occupied, n_virtual),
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

/// Matrix elements between determinants that differ in one or two spin orbitals.
struct SlaterCondon {
    mo: MoIntegrals,
    /// One-electron integrals in the MO basis.
    core: DMatrix<f64>,
}

impl SlaterCondon {
    fn new(
        orbital_energies: &[f64],
        coefficients: &DMatrix<f64>,
        eris: &[f64],
        n_basis: usize,
        n_occupied: usize,
    ) -> Self {
        let mo = ao_to_mo_transform(coefficients, eris, n_basis, n_basis);
        let core = DMatrix::from_fn(n_basis, n_basis, |p, q| {
            let repulsion: f64 = (0..n_occupied)
                .map(|j| 2.0 * mo.get(p, q, j, j) - mo.get(p, j, j, q))
                .sum();
            if p == q {
                orbital_energies[p] - repulsion
            } else {
                -repulsion
            }
        });
        Self { mo, core }
    }

    /// `⟨to|H|from⟩` for two different determinants.
    fn between(&self, from: &Determinant, to: &Determinant) -> f64 {
        let masks = [(from.alpha, to.alpha), (from.beta, to.beta)];
        let moved = |(f, t): (u64, u64)| (f & !t).count_ones();
        let n_moved = moved(masks[0]) + moved(masks[1]);
        if n_moved > 2 {
            return 0.0;
        }
        // Spin, orbital left and orbital entered of each electron that moves.
        let mut moves = [(0, 0, 0); 2];
        let mut count = 0;
        for (spin, (f, t)) in masks.into_iter().enumerate() {
            let (mut left, mut entered) = (f & !t, t & !f);
            while left != 0 {
                moves[count] = (
                    spin,
                    left.trailing_zeros() as usize,
                    entered.trailing_zeros() as usize,
                );
                count += 1;
                left &= left - 1;
                entered &= entered - 1;
            }
        }
        let value = if n_moved == 1 {
            let (spin, p, q) = moves[0];
            let mut value = self.core[(p, q)];
            for (other, (mut occupied, _)) in masks.into_iter().enumerate() {
                while occupied != 0 {
                    let j = occupied.trailing_zeros() as usize;
                    value += self.mo.get(p, q, j, j);
                    if other == spin {
                        value -= self.mo.get(p, j, j, q);
                    }
                    occupied &= occupied - 1;
                }
            }
            value
        } else {
            let [(spin_1, p, q), (spin_2, r, s)] = moves;
            let direct = self.mo.get(p, q, r, s);
            if spin_1 == spin_2 {
                direct - self.mo.get(p, s, r, q)
            } else {
                direct
            }
        };
        phase_between(from, to) * value
    }
}

/// Debug helper: CISD Hamiltonian matrix, from products with the unit vectors as in
/// `compute_cisd`, with the electronic energy of the reference on the diagonal.
#[doc(hidden)]
pub fn debug_matrix(
    orbital_energies: &[f64],
    coefficients: &DMatrix<f64>,
    eris: &[f64],
    n_basis: usize,
    n_occupied: usize,
) -> DMatrix<f64> {
    let h = Hamiltonian::new(orbital_energies, coefficients, eris, n_basis, n_occupied);
    let e_ref: f64 = (0..n_occupied)
        .map(|i| orbital_energies[i] + h.elements.core[(i, i)])
        .sum();
    let columns = map_indices(h.len(), |k| {
        let mut unit = vec![0.0; h.len()];
        unit[k] = 1.0;
        let mut column = h.multiply(&unit);
        column[k] += e_ref;
        column
    });
    DMatrix::from_columns(&columns)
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
        assert_eq!(space.len(), space_size(2, 2));
        assert_eq!(build_space(9, 5).len(), space_size(5, 4));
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
        let n = 40;
        assert!(space_size(15, 25) > MAX_DETERMINANTS);
        let orbital_energies: Vec<f64> = (0..n).map(|i| -0.5 + 0.05 * i as f64).collect();
        let c = DMatrix::identity(n, n);
        let n_pair = n * (n + 1) / 2;
        let eris = vec![0.0; n_pair * (n_pair + 1) / 2];
        let result = compute_cisd(&orbital_energies, &c, &eris, n, 15, 3);
        assert_eq!(result.approximation, "perturbative");
    }

    #[test]
    fn many_states_of_a_large_space_are_perturbative() {
        // Too many states for the iteration, too many determinants for the rest.
        let (n, occupied) = (20, 5);
        let energies: Vec<f64> = (0..n).map(|p| (p * p) as f64).collect();
        let n_pair = n * (n + 1) / 2;
        let eris = vec![0.0; n_pair * (n_pair + 1) / 2];
        let h = Hamiltonian::new(&energies, &DMatrix::identity(n, n), &eris, n, occupied);
        assert!(h.len() > MAX_DENSE_DETERMINANTS);
        assert!(h.lowest_eigenpairs(h.len() / 10).is_none());
        // Independent electrons: the reference and both spins of the smallest gap.
        let (values, _) = h.lowest_eigenpairs(3).unwrap();
        for (value, exact) in values.iter().zip([0.0, 9.0, 9.0]) {
            assert!((value - exact).abs() < 1e-9, "{value}");
        }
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
            let h = Hamiltonian::new(
                &scf.orbital_energies,
                &scf.mo_coefficients,
                &crate::hf::integrals::compute_eris(&basis),
                n,
                occupied,
            );
            assert!(h.len() > DENSE_DETERMINANTS);
            let (values, vectors) = h.davidson(12).expect("converges");
            // The Slater-Condon elements and the contractions are the same matrix.
            let everything: Vec<usize> = (0..h.len()).collect();
            let matrix = h.submatrix(&everything);
            for k in (0..h.len()).step_by(7) {
                let mut unit = vec![0.0; h.len()];
                unit[k] = 1.0;
                assert!((h.multiply(&unit) - matrix.column(k)).amax() < 1e-11, "{k}");
            }
            let (expected, _) = sorted_eigen(matrix);
            for (value, exact) in values.iter().zip(&expected) {
                assert!((value - exact).abs() < 1e-10, "{value} {exact}");
            }
            let overlap = vectors.transpose() * &vectors;
            assert!((overlap - DMatrix::identity(12, 12)).norm() < 1e-9);
        }
    }
}
