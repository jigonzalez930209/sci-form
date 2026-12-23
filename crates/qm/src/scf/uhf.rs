//! Unrestricted Hartree-Fock (UHF) and Restricted Open-shell HF (ROHF).
//!
//! UHF uses separate alpha and beta Fock matrices and density matrices,
//! allowing different spatial orbitals for different spins.
//!
//! **UHF equations:**
//!   F^α = H⁰ + Σ_{λσ} [P^T_{λσ}(μν|λσ) - P^α_{λσ}(μλ|νσ)]
//!   F^β = H⁰ + Σ_{λσ} [P^T_{λσ}(μν|λσ) - P^β_{λσ}(μλ|νσ)]
//!
//! where P^T = P^α + P^β is the total density.

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

use super::basis::BasisSet;
use super::constants::{
    DIIS_SUBSPACE_SIZE, HARTREE_TO_EV, SCF_DENSITY_THRESHOLD, SCF_ENERGY_THRESHOLD, SCF_MAX_ITER,
};
use super::core_matrices::{nuclear_repulsion_energy, CoreMatrices};
use super::density_matrix::{apply_level_shift, orbital_expectation_energies};
use super::diis::DiisAccelerator;
use super::orthogonalization::{back_transform, lowdin_orthogonalization, transform_to_orthogonal};
use super::two_electron::TwoElectronIntegrals;
use super::types::MolecularSystem;

/// Result of an Unrestricted Hartree-Fock (UHF) calculation.
#[derive(Debug, Clone)]
pub struct UhfResult {
    /// Alpha orbital energies (Hartree, ascending).
    pub alpha_orbital_energies: Vec<f64>,
    /// Beta orbital energies (Hartree, ascending).
    pub beta_orbital_energies: Vec<f64>,
    /// Alpha MO coefficients (n_basis × n_basis), dimensionless.
    pub alpha_coefficients: DMatrix<f64>,
    /// Beta MO coefficients (n_basis × n_basis), dimensionless.
    pub beta_coefficients: DMatrix<f64>,
    /// Alpha density matrix (n_basis × n_basis), dimensionless.
    pub alpha_density: DMatrix<f64>,
    /// Beta density matrix (n_basis × n_basis), dimensionless.
    pub beta_density: DMatrix<f64>,
    /// Total density matrix (P^α + P^β), dimensionless.
    pub total_density: DMatrix<f64>,
    /// Electronic energy (Hartree).
    pub electronic_energy: f64,
    /// Nuclear repulsion energy (Hartree).
    pub nuclear_repulsion: f64,
    /// Total energy (Hartree).
    pub total_energy: f64,
    /// HOMO energy (Hartree) — highest among alpha/beta.
    pub homo_energy: f64,
    /// LUMO energy (Hartree) — lowest among alpha/beta.
    pub lumo_energy: Option<f64>,
    /// HOMO-LUMO gap (eV).
    pub gap_ev: f64,
    /// Mulliken charges per atom, in units of `e`.
    pub mulliken_charges: Vec<f64>,
    /// Number of SCF iterations.
    pub scf_iterations: usize,
    /// Whether SCF converged.
    pub converged: bool,
    /// Number of basis functions.
    pub n_basis: usize,
    /// Number of alpha electrons.
    pub n_alpha: usize,
    /// Number of beta electrons.
    pub n_beta: usize,
    /// Expectation value <S²> (ideally S(S+1) for clean spin state),
    /// in units of ħ².
    pub s2_expectation: f64,
    /// Spin contamination: <S²> - S(S+1), in units of ħ².
    pub spin_contamination: f64,
    /// Overlap matrix (n_basis × n_basis), dimensionless.
    pub overlap_matrix: DMatrix<f64>,
    /// Alpha Fock matrix at convergence, in Hartree.
    pub alpha_fock: DMatrix<f64>,
    /// Beta Fock matrix at convergence, in Hartree.
    pub beta_fock: DMatrix<f64>,
}

/// The scalar results of an open-shell SCF calculation.
///
/// The dense matrices of [`UhfResult`] are not part of it: they are
/// `n_basis × n_basis` and would dominate any serialised payload. The
/// bindings that return JSON use this summary.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UhfSummary {
    /// Alpha orbital energies (Hartree, ascending).
    pub alpha_orbital_energies: Vec<f64>,
    /// Beta orbital energies (Hartree, ascending).
    pub beta_orbital_energies: Vec<f64>,
    /// Electronic energy (Hartree).
    pub electronic_energy: f64,
    /// Nuclear repulsion energy (Hartree).
    pub nuclear_repulsion: f64,
    /// Total energy (Hartree).
    pub total_energy: f64,
    /// HOMO energy (Hartree).
    pub homo_energy: f64,
    /// LUMO energy (Hartree), if the basis has an empty virtual space.
    pub lumo_energy: Option<f64>,
    /// HOMO-LUMO gap (eV).
    pub gap_ev: f64,
    /// Mulliken charges per atom, in units of `e`.
    pub mulliken_charges: Vec<f64>,
    /// Number of SCF iterations.
    pub scf_iterations: usize,
    /// Whether the SCF converged.
    pub converged: bool,
    /// Number of basis functions.
    pub n_basis: usize,
    /// Number of alpha electrons.
    pub n_alpha: usize,
    /// Number of beta electrons.
    pub n_beta: usize,
    /// Expectation value <S²>, in units of ħ².
    pub s2_expectation: f64,
    /// Spin contamination <S²> - S(S+1), in units of ħ².
    pub spin_contamination: f64,
    /// Unit of the energies in this summary.
    pub unit: String,
}

impl UhfResult {
    /// The scalar summary of the calculation.
    ///
    /// See [`UhfSummary`]: the dense matrices are deliberately left out.
    pub fn summary(&self) -> UhfSummary {
        UhfSummary {
            alpha_orbital_energies: self.alpha_orbital_energies.clone(),
            beta_orbital_energies: self.beta_orbital_energies.clone(),
            electronic_energy: self.electronic_energy,
            nuclear_repulsion: self.nuclear_repulsion,
            total_energy: self.total_energy,
            homo_energy: self.homo_energy,
            lumo_energy: self.lumo_energy,
            gap_ev: self.gap_ev,
            mulliken_charges: self.mulliken_charges.clone(),
            scf_iterations: self.scf_iterations,
            converged: self.converged,
            n_basis: self.n_basis,
            n_alpha: self.n_alpha,
            n_beta: self.n_beta,
            s2_expectation: self.s2_expectation,
            spin_contamination: self.spin_contamination,
            unit: "Hartree".to_string(),
        }
    }
}

/// Configuration for UHF/ROHF calculations.
#[derive(Debug, Clone)]
pub struct UhfConfig {
    /// Maximum number of SCF iterations.
    pub max_iterations: usize,
    /// Energy convergence threshold in Hartree.
    ///
    /// The SCF stops when the total energy changes by less than this value
    /// between two iterations.
    pub energy_threshold: f64,
    /// Density convergence threshold.
    ///
    /// The RMS change of the density matrix elements between two iterations
    /// must fall below this value.
    pub density_threshold: f64,
    /// Number of Fock/error pairs kept in the DIIS subspace.
    pub diis_size: usize,
    /// Level shift applied to the virtual orbitals, in Hartree (0.0 = off).
    pub level_shift: f64,
    /// Fraction of the previous density kept at each iteration, in `[0, 1[`
    /// (0.0 = undamped).
    pub damping: f64,
    /// Whether the electron-repulsion integrals are evaluated in parallel.
    pub use_parallel_eri: bool,
    /// If true, solve the ROHF equations, starting from the UHF solution.
    pub rohf: bool,
}

impl Default for UhfConfig {
    fn default() -> Self {
        Self {
            max_iterations: SCF_MAX_ITER,
            energy_threshold: SCF_ENERGY_THRESHOLD,
            density_threshold: SCF_DENSITY_THRESHOLD,
            diis_size: DIIS_SUBSPACE_SIZE,
            level_shift: 0.0,
            damping: 0.0,
            use_parallel_eri: false,
            rohf: false,
        }
    }
}

impl UhfConfig {
    /// Validate the SCF controls before any matrix or integral is built.
    ///
    /// # Errors
    ///
    /// Returns a message for a zero iteration budget, non-positive or
    /// non-finite convergence thresholds, a non-finite level shift, or a
    /// damping factor outside `[0, 1]`.
    pub fn validate(&self) -> Result<(), String> {
        if self.max_iterations == 0 {
            return Err("max_iterations must be >= 1".to_string());
        }
        if !self.energy_threshold.is_finite() || self.energy_threshold <= 0.0 {
            let detail = if self.energy_threshold.is_finite() {
                format!(" (got {})", self.energy_threshold)
            } else {
                String::new()
            };
            return Err(format!("energy_threshold must be finite and > 0{detail}"));
        }
        if !self.density_threshold.is_finite() || self.density_threshold <= 0.0 {
            let detail = if self.density_threshold.is_finite() {
                format!(" (got {})", self.density_threshold)
            } else {
                String::new()
            };
            return Err(format!("density_threshold must be finite and > 0{detail}"));
        }
        if !self.level_shift.is_finite() {
            return Err("level_shift must be finite".to_string());
        }
        if !self.damping.is_finite() || !(0.0..=1.0).contains(&self.damping) {
            let detail = if self.damping.is_finite() {
                format!(" (got {})", self.damping)
            } else {
                String::new()
            };
            return Err(format!("damping must be finite and in [0, 1]{detail}"));
        }
        Ok(())
    }
}

/// Build single-spin density matrix: P^σ_μν = Σ_{k ∈ occ_σ} C^σ_μk · C^σ_νk
fn build_spin_density(coefficients: &DMatrix<f64>, n_occ: usize) -> DMatrix<f64> {
    let n = coefficients.nrows();
    let mut p = DMatrix::zeros(n, n);
    for i in 0..n {
        for j in 0..=i {
            let mut val = 0.0;
            for k in 0..n_occ {
                val += coefficients[(i, k)] * coefficients[(j, k)];
            }
            p[(i, j)] = val;
            p[(j, i)] = val;
        }
    }
    p
}

/// Build UHF Fock matrix for one spin channel.
///
/// F^σ_μν = H⁰_μν + Σ_{λσ} [P^T_{λσ}(μν|λσ) − P^σ_{λσ}(μλ|νσ)]
fn build_uhf_fock(
    h_core: &DMatrix<f64>,
    p_total: &DMatrix<f64>,
    p_spin: &DMatrix<f64>,
    eris: &TwoElectronIntegrals,
) -> DMatrix<f64> {
    let n = h_core.nrows();
    let mut fock = h_core.clone();

    for mu in 0..n {
        for nu in 0..=mu {
            let mut g = 0.0;
            for lam in 0..n {
                for sig in 0..n {
                    // Coulomb from total density
                    let j = p_total[(lam, sig)] * eris.get(mu, nu, lam, sig);
                    // Exchange from same-spin density only
                    let k = p_spin[(lam, sig)] * eris.get(mu, lam, nu, sig);
                    g += j - k;
                }
            }
            fock[(mu, nu)] += g;
            if mu != nu {
                fock[(nu, mu)] += g;
            }
        }
    }
    fock
}

/// Compute UHF electronic energy.
///
/// E_elec = 0.5 · Tr[P^T · H⁰ + P^α · F^α + P^β · F^β]
fn uhf_electronic_energy(
    p_alpha: &DMatrix<f64>,
    p_beta: &DMatrix<f64>,
    h_core: &DMatrix<f64>,
    f_alpha: &DMatrix<f64>,
    f_beta: &DMatrix<f64>,
) -> f64 {
    let n = h_core.nrows();
    let mut e = 0.0;
    for i in 0..n {
        for j in 0..n {
            let p_t = p_alpha[(i, j)] + p_beta[(i, j)];
            e += p_t * h_core[(i, j)]
                + p_alpha[(i, j)] * f_alpha[(i, j)]
                + p_beta[(i, j)] * f_beta[(i, j)];
        }
    }
    0.5 * e
}

/// Compute <S²> expectation value for a UHF wavefunction.
///
/// <S²> = S_z(S_z+1) + n_β − Σ_{i∈α,j∈β} |⟨ψ^α_i|ψ^β_j⟩|²
fn compute_s2(
    c_alpha: &DMatrix<f64>,
    c_beta: &DMatrix<f64>,
    overlap: &DMatrix<f64>,
    n_alpha: usize,
    n_beta: usize,
) -> f64 {
    let sz = 0.5 * (n_alpha as f64 - n_beta as f64);
    let mut overlap_sum = 0.0;

    // Compute S^α_β = C^α^T · S · C^β for occupied orbitals
    for i in 0..n_alpha {
        for j in 0..n_beta {
            let mut s_ij = 0.0;
            let n = overlap.nrows();
            for mu in 0..n {
                for nu in 0..n {
                    s_ij += c_alpha[(mu, i)] * overlap[(mu, nu)] * c_beta[(nu, j)];
                }
            }
            overlap_sum += s_ij * s_ij;
        }
    }

    sz * (sz + 1.0) + n_beta as f64 - overlap_sum
}

/// Frobenius norm of the SCF gradient (Pulay commutator) ||F P S − S P F||.
///
/// Evaluated with the Fock matrix built from `p`, this is zero exactly at a
/// self-consistent density. It protects the convergence test against DIIS
/// limit cycles where successive densities change little but are not fixed
/// points.
fn scf_gradient_norm(f: &DMatrix<f64>, p: &DMatrix<f64>, s: &DMatrix<f64>) -> f64 {
    let fps = f * p * s;
    let spf = s * p * f;
    (&fps - &spf).norm()
}

/// RMS change between two density matrices.
fn density_rms(a: &DMatrix<f64>, b: &DMatrix<f64>) -> f64 {
    let n = a.nrows();
    let mut sum = 0.0;
    for i in 0..n {
        for j in 0..n {
            let d = a[(i, j)] - b[(i, j)];
            sum += d * d;
        }
    }
    (sum / (n * n) as f64).sqrt()
}

/// Diagonalize a Fock matrix in orthogonal basis, return sorted
/// (coefficients_AO, orbital_energies).
fn diag_fock(fock: &DMatrix<f64>, x: &DMatrix<f64>, n_basis: usize) -> (DMatrix<f64>, Vec<f64>) {
    let f_ortho = transform_to_orthogonal(fock, x);
    let eigen = f_ortho.symmetric_eigen();

    let mut indices: Vec<usize> = (0..n_basis).collect();
    indices.sort_by(|&a, &b| {
        eigen.eigenvalues[a]
            .partial_cmp(&eigen.eigenvalues[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut c_ortho = DMatrix::zeros(n_basis, n_basis);
    let mut energies = vec![0.0; n_basis];
    for (new_idx, &old_idx) in indices.iter().enumerate() {
        energies[new_idx] = eigen.eigenvalues[old_idx];
        for i in 0..n_basis {
            c_ortho[(i, new_idx)] = eigen.eigenvectors[(i, old_idx)];
        }
    }

    let c = back_transform(&c_ortho, x);
    (c, energies)
}

/// Outcome of the UHF SCF iterations.
struct UhfLoopState {
    c_alpha: DMatrix<f64>,
    c_beta: DMatrix<f64>,
    e_alpha: Vec<f64>,
    e_beta: Vec<f64>,
    p_alpha: DMatrix<f64>,
    p_beta: DMatrix<f64>,
    p_total: DMatrix<f64>,
    f_alpha: DMatrix<f64>,
    f_beta: DMatrix<f64>,
    e_total: f64,
    converged: bool,
    iterations: usize,
}

/// Iterate the UHF SCF equations starting from the total guess density
/// `p_guess`, split evenly between the spins.
///
/// The level shift is applied only to the matrix that is diagonalized: it
/// must never enter the energy expression or the returned effective Fock
/// matrix.
#[allow(clippy::too_many_arguments)]
fn run_uhf_loop(
    h_core: &DMatrix<f64>,
    s: &DMatrix<f64>,
    x: &DMatrix<f64>,
    eris: &TwoElectronIntegrals,
    n_basis: usize,
    n_alpha: usize,
    n_beta: usize,
    e_nuc: f64,
    p_guess: &DMatrix<f64>,
    config: &UhfConfig,
) -> UhfLoopState {
    // Orbitals are only placeholders until the first diagonalisation; the
    // first Fock matrices are built from the guess density.
    let (mut c_alpha, mut e_alpha) = diag_fock(h_core, x, n_basis);
    let (mut c_beta, mut e_beta) = (c_alpha.clone(), e_alpha.clone());

    let mut p_alpha = p_guess * 0.5;
    let mut p_beta = p_guess * 0.5;
    let mut p_total = p_guess.clone();

    let mut p_alpha_old = p_alpha.clone();
    let mut p_beta_old = p_beta.clone();

    let mut diis_alpha = DiisAccelerator::new(config.diis_size);
    let mut diis_beta = DiisAccelerator::new(config.diis_size);
    let mut e_total = 0.0;
    let mut converged = false;
    let mut scf_iter = 0;
    for iteration in 0..config.max_iterations {
        scf_iter = iteration + 1;

        // Build Fock matrices
        let f_alpha = build_uhf_fock(h_core, &p_total, &p_alpha, eris);
        let f_beta = build_uhf_fock(h_core, &p_total, &p_beta, eris);

        // Pulay SCF gradient from the freshly built Fock matrices. It must be
        // measured before DIIS extrapolation: an extrapolated Fock matrix need
        // not commute with the density even in a limit cycle.
        let grad =
            scf_gradient_norm(&f_alpha, &p_alpha, s).max(scf_gradient_norm(&f_beta, &p_beta, s));

        // Energy of the densities that built F; DIIS and the level shift only
        // change the matrices that are diagonalised.
        let e_new = uhf_electronic_energy(&p_alpha, &p_beta, h_core, &f_alpha, &f_beta) + e_nuc;

        let (mut f_alpha_diag, mut f_beta_diag) = (f_alpha.clone(), f_beta.clone());
        if config.diis_size > 0 {
            diis_alpha.add_iteration(&f_alpha, &p_alpha, s);
            diis_beta.add_iteration(&f_beta, &p_beta, s);
            if let Some(fa) = diis_alpha.extrapolate() {
                f_alpha_diag = fa;
            }
            if let Some(fb) = diis_beta.extrapolate() {
                f_beta_diag = fb;
            }
        }
        let unshifted =
            (config.level_shift > 0.0).then(|| (f_alpha_diag.clone(), f_beta_diag.clone()));
        if config.level_shift > 0.0 {
            f_alpha_diag = apply_level_shift(&f_alpha_diag, s, &p_alpha, 1.0, config.level_shift);
            f_beta_diag = apply_level_shift(&f_beta_diag, s, &p_beta, 1.0, config.level_shift);
        }

        // Diagonalize
        let (ca_new, ea_new) = diag_fock(&f_alpha_diag, x, n_basis);
        let (cb_new, eb_new) = diag_fock(&f_beta_diag, x, n_basis);
        c_alpha = ca_new;
        c_beta = cb_new;
        (e_alpha, e_beta) = match &unshifted {
            Some((fa, fb)) => (
                orbital_expectation_energies(&c_alpha, fa),
                orbital_expectation_energies(&c_beta, fb),
            ),
            None => (ea_new, eb_new),
        };

        let pa_new = build_spin_density(&c_alpha, n_alpha);
        let pb_new = build_spin_density(&c_beta, n_beta);

        if config.damping > 0.0 {
            p_alpha = &pa_new * (1.0 - config.damping) + &p_alpha_old * config.damping;
            p_beta = &pb_new * (1.0 - config.damping) + &p_beta_old * config.damping;
        } else {
            p_alpha = pa_new;
            p_beta = pb_new;
        }
        p_total = &p_alpha + &p_beta;

        let delta_e = (e_new - e_total).abs();
        let delta_pa = density_rms(&p_alpha, &p_alpha_old);
        let delta_pb = density_rms(&p_beta, &p_beta_old);
        let delta_p = delta_pa.max(delta_pb);

        // Tight acceptance: the energy change alone can look converged while
        // the density is still several 1e-6 Hartree away when convergence is
        // slow (rho close to 1). The Pulay gradient and a 1e-10 energy change
        // remove that ambiguity.
        if delta_e < config.energy_threshold.min(1e-10)
            && delta_p < config.density_threshold
            && grad < 1e-7
            && iteration > 0
        {
            converged = true;
            break;
        }

        e_total = e_new;
        p_alpha_old = p_alpha.clone();
        p_beta_old = p_beta.clone();
    }

    // Report the energy and Fock matrices of the returned densities.
    let f_alpha = build_uhf_fock(h_core, &p_total, &p_alpha, eris);
    let f_beta = build_uhf_fock(h_core, &p_total, &p_beta, eris);
    e_total = uhf_electronic_energy(&p_alpha, &p_beta, h_core, &f_alpha, &f_beta) + e_nuc;

    UhfLoopState {
        c_alpha,
        c_beta,
        e_alpha,
        e_beta,
        p_alpha,
        p_beta,
        p_total,
        f_alpha,
        f_beta,
        e_total,
        converged,
        iterations: scf_iter,
    }
}

/// Outcome of the ROHF SCF iterations.
struct RohfLoopState {
    coefficients: DMatrix<f64>,
    orbital_energies: Vec<f64>,
    p_alpha: DMatrix<f64>,
    p_beta: DMatrix<f64>,
    converged: bool,
    iterations: usize,
}

/// Roothaan's effective ROHF Fock matrix in the AO basis.
///
/// With `Fc = (Fα + Fβ)/2`, the closed–open block is `Fβ`, the open–virtual
/// block is `Fα` and every other block is `Fc`. Its off-diagonal blocks vanish
/// exactly when the energy is stationary under rotations between the closed,
/// open and virtual spaces.
fn rohf_effective_fock(
    f_alpha: &DMatrix<f64>,
    f_beta: &DMatrix<f64>,
    p_alpha: &DMatrix<f64>,
    p_beta: &DMatrix<f64>,
    s: &DMatrix<f64>,
) -> DMatrix<f64> {
    let n = s.nrows();
    let f_c = (f_alpha + f_beta) * 0.5;
    let closed = p_beta * s;
    let open = (p_alpha - p_beta) * s;
    let virt = DMatrix::identity(n, n) - p_alpha * s;
    let half = (closed.transpose() * &f_c * &closed
        + open.transpose() * &f_c * &open
        + virt.transpose() * &f_c * &virt)
        * 0.5
        + open.transpose() * f_beta * &closed
        + open.transpose() * f_alpha * &virt
        + virt.transpose() * &f_c * &closed;
    &half + half.transpose()
}

/// Solve the ROHF equations, starting from the orbitals of the mean UHF Fock.
#[allow(clippy::too_many_arguments)]
fn run_rohf_loop(
    h_core: &DMatrix<f64>,
    s: &DMatrix<f64>,
    x: &DMatrix<f64>,
    eris: &TwoElectronIntegrals,
    n_alpha: usize,
    n_beta: usize,
    p_alpha_uhf: &DMatrix<f64>,
    p_beta_uhf: &DMatrix<f64>,
    config: &UhfConfig,
) -> RohfLoopState {
    let n_basis = s.nrows();
    let spin_focks = |pa: &DMatrix<f64>, pb: &DMatrix<f64>| {
        let total = pa + pb;
        (
            build_uhf_fock(h_core, &total, pa, eris),
            build_uhf_fock(h_core, &total, pb, eris),
        )
    };

    let (fa, fb) = spin_focks(p_alpha_uhf, p_beta_uhf);
    let (mut coefficients, mut orbital_energies) = diag_fock(&((fa + fb) * 0.5), x, n_basis);
    let mut p_alpha = build_spin_density(&coefficients, n_alpha);
    let mut p_beta = build_spin_density(&coefficients, n_beta);
    let mut diis = DiisAccelerator::new(config.diis_size);
    let mut e_old = f64::INFINITY;
    let mut converged = false;
    let mut iterations = 0;

    // At least as many iterations as the UHF fallback schedules use.
    for iteration in 0..config.max_iterations.max(1024) {
        iterations = iteration + 1;
        let (fa, fb) = spin_focks(&p_alpha, &p_beta);
        let energy = uhf_electronic_energy(&p_alpha, &p_beta, h_core, &fa, &fb);
        let f_eff = rohf_effective_fock(&fa, &fb, &p_alpha, &p_beta, s);
        let p_total = &p_alpha + &p_beta;
        let gradient = scf_gradient_norm(&f_eff, &p_total, s);

        if gradient < 1e-7 && (energy - e_old).abs() < config.energy_threshold.min(1e-10) {
            // Canonical orbitals of the converged effective Fock matrix.
            (coefficients, orbital_energies) = diag_fock(&f_eff, x, n_basis);
            p_alpha = build_spin_density(&coefficients, n_alpha);
            p_beta = build_spin_density(&coefficients, n_beta);
            converged = true;
            break;
        }
        e_old = energy;

        let mut f_diag = f_eff.clone();
        if config.diis_size > 0 {
            diis.add_iteration(&f_eff, &p_total, s);
            if let Some(f) = diis.extrapolate() {
                f_diag = f;
            }
        }
        (coefficients, orbital_energies) = diag_fock(&f_diag, x, n_basis);
        p_alpha = build_spin_density(&coefficients, n_alpha);
        p_beta = build_spin_density(&coefficients, n_beta);
    }

    RohfLoopState {
        coefficients,
        orbital_energies,
        p_alpha,
        p_beta,
        converged,
        iterations,
    }
}

/// Run an Unrestricted Hartree-Fock (UHF) calculation.
///
/// Supports open-shell systems with arbitrary spin multiplicity.
/// Set `multiplicity = 1` for closed-shell (equivalent to RHF),
/// `multiplicity = 2` for doublet (radical), `multiplicity = 3` for
/// triplet, etc.
///
/// The energies in the returned [`UhfResult`] are in Hartree and the gap in
/// eV.
///
/// # Errors
///
/// Returns `Err` if the configuration controls are invalid (see
/// [`UhfConfig::validate`]) or if the molecular system fails validation — a
/// non-finite coordinate, or a charge/multiplicity combination that is
/// inconsistent with the real electron count.
pub fn run_uhf(system: &MolecularSystem, config: &UhfConfig) -> Result<UhfResult, String> {
    run_uhf_with_hcore_perturbation(system, config, None)
}

/// Run Unrestricted Hartree-Fock with an optional one-electron core-Hamiltonian
/// perturbation `delta_h_core` (in Hartree, shape `n_basis × n_basis`).
pub fn run_uhf_with_hcore_perturbation(
    system: &MolecularSystem,
    config: &UhfConfig,
    delta_h_core: Option<&DMatrix<f64>>,
) -> Result<UhfResult, String> {
    config.validate()?;
    // Reject a geometry with non-finite coordinates and a charge/multiplicity
    // combination that does not match the real electron count *before* any
    // matrix is built (an inconsistent `charge` used to underflow the
    // electron count and index out of bounds).
    system.validate()?;
    let n_electrons = system.n_electrons();
    let n_unpaired = (system.multiplicity as usize).saturating_sub(1);
    let n_alpha = (n_electrons + n_unpaired) / 2;
    let n_beta = n_electrons - n_alpha;

    // Build basis
    let basis = BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let n_basis = basis.n_basis;
    if n_alpha > n_basis || n_beta > n_basis {
        return Err(format!(
            "multiplicity={} requires {} alpha and {} beta electrons but the STO-3G basis has only {} spatial orbitals",
            system.multiplicity, n_alpha, n_beta, n_basis
        ));
    }

    // One-electron matrices
    let core = CoreMatrices::build(&basis, &system.atomic_numbers, &system.positions_bohr);
    let s = &core.overlap;
    let perturbed_h_core;
    let h_core = if let Some(dh) = delta_h_core {
        if dh.nrows() != n_basis || dh.ncols() != n_basis {
            return Err(format!(
                "delta_h_core shape ({}, {}) does not match n_basis={n_basis}",
                dh.nrows(),
                dh.ncols()
            ));
        }
        perturbed_h_core = &core.core_hamiltonian + dh;
        &perturbed_h_core
    } else {
        &core.core_hamiltonian
    };
    let e_nuc = nuclear_repulsion_energy(&system.atomic_numbers, &system.positions_bohr);

    // Two-electron integrals
    let eris = {
        #[cfg(feature = "parallel")]
        {
            if config.use_parallel_eri {
                TwoElectronIntegrals::compute_parallel(&basis)
            } else {
                TwoElectronIntegrals::compute(&basis)
            }
        }
        #[cfg(not(feature = "parallel"))]
        {
            TwoElectronIntegrals::compute(&basis)
        }
    };

    // Löwdin orthogonalization
    let (x, _) = lowdin_orthogonalization(s, 1e-8);

    // The open-shell SCF can fail to converge for a given iteration schedule
    // (DIIS limit cycles, slow fixed point). Escalate through progressively
    // more robust schedules, always restarting from the SAD guess.
    let p_guess =
        super::density_matrix::superposition_of_atomic_densities(&basis, &system.atomic_numbers);
    let mut schedules: Vec<UhfConfig> = vec![config.clone()];
    if config.diis_size > 0 {
        schedules.push(UhfConfig {
            diis_size: 0,
            damping: 0.0,
            max_iterations: config.max_iterations.max(1024),
            ..config.clone()
        });
        schedules.push(UhfConfig {
            diis_size: 8,
            damping: 0.0,
            max_iterations: config.max_iterations.max(4096),
            ..config.clone()
        });
    }
    let mut state = run_uhf_loop(
        h_core,
        s,
        &x,
        &eris,
        n_basis,
        n_alpha,
        n_beta,
        e_nuc,
        &p_guess,
        &schedules[0],
    );
    for schedule in schedules.iter().skip(1) {
        if state.converged {
            break;
        }
        state = run_uhf_loop(
            h_core, s, &x, &eris, n_basis, n_alpha, n_beta, e_nuc, &p_guess, schedule,
        );
    }
    let mut c_alpha = state.c_alpha;
    let mut c_beta = state.c_beta;
    let mut e_alpha = state.e_alpha;
    let mut e_beta = state.e_beta;
    let mut p_alpha = state.p_alpha;
    let mut p_beta = state.p_beta;
    let mut p_total = state.p_total;
    let mut f_alpha = state.f_alpha;
    let mut f_beta = state.f_beta;
    let _e_total_uhf = state.e_total;
    let mut converged = state.converged;
    let mut scf_iter = state.iterations;

    if config.rohf {
        let rohf = run_rohf_loop(
            h_core, s, &x, &eris, n_alpha, n_beta, &p_alpha, &p_beta, config,
        );
        converged = rohf.converged;
        scf_iter += rohf.iterations;
        // One spatial orbital set shared by both spins.
        c_alpha = rohf.coefficients.clone();
        c_beta = rohf.coefficients;
        e_alpha = rohf.orbital_energies.clone();
        e_beta = rohf.orbital_energies;
        p_alpha = rohf.p_alpha;
        p_beta = rohf.p_beta;
        p_total = &p_alpha + &p_beta;
        f_alpha = build_uhf_fock(h_core, &p_total, &p_alpha, &eris);
        f_beta = build_uhf_fock(h_core, &p_total, &p_beta, &eris);
    }

    let e_elec = uhf_electronic_energy(&p_alpha, &p_beta, h_core, &f_alpha, &f_beta);
    let e_total = e_elec + e_nuc;

    // HOMO/LUMO
    let (homo, lumo) = if config.rohf {
        // Alpha and beta share one spatial orbital set. The SOMO is the highest occupied spatial orbital; the
        // LUMO is the next spatial orbital, not the beta "LUMO" (which is the
        // same SOMO and used to make the reported gap collapse to zero).
        let homo = if n_alpha > 0 {
            e_alpha[n_alpha - 1]
        } else {
            f64::NEG_INFINITY
        };
        let lumo = if n_alpha < n_basis {
            Some(e_alpha[n_alpha])
        } else {
            None
        };
        (homo, lumo)
    } else {
        let homo_a = if n_alpha > 0 {
            e_alpha[n_alpha - 1]
        } else {
            f64::NEG_INFINITY
        };
        let homo_b = if n_beta > 0 {
            e_beta[n_beta - 1]
        } else {
            f64::NEG_INFINITY
        };
        let homo = homo_a.max(homo_b);

        let lumo_a = if n_alpha < n_basis {
            Some(e_alpha[n_alpha])
        } else {
            None
        };
        let lumo_b = if n_beta < n_basis {
            Some(e_beta[n_beta])
        } else {
            None
        };
        let lumo = match (lumo_a, lumo_b) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (Some(a), None) => Some(a),
            (None, Some(b)) => Some(b),
            _ => None,
        };
        (homo, lumo)
    };
    let gap = lumo.map(|l| (l - homo) * HARTREE_TO_EV).unwrap_or(0.0);

    // <S²>
    let s2 = compute_s2(&c_alpha, &c_beta, s, n_alpha, n_beta);
    let s_exact = 0.5 * n_unpaired as f64;
    let s2_exact = s_exact * (s_exact + 1.0);
    let contamination = s2 - s2_exact;

    // Mulliken from total density
    let mulliken = super::mulliken::mulliken_analysis(
        &p_total,
        s,
        &basis.function_to_atom,
        &system.atomic_numbers,
    );

    Ok(UhfResult {
        alpha_orbital_energies: e_alpha,
        beta_orbital_energies: e_beta,
        alpha_coefficients: c_alpha,
        beta_coefficients: c_beta,
        alpha_density: p_alpha,
        beta_density: p_beta,
        total_density: p_total,
        electronic_energy: e_elec,
        nuclear_repulsion: e_nuc,
        total_energy: e_total,
        homo_energy: homo,
        lumo_energy: lumo,
        gap_ev: gap,
        mulliken_charges: mulliken.charges,
        scf_iterations: scf_iter,
        converged,
        n_basis,
        n_alpha,
        n_beta,
        s2_expectation: s2,
        spin_contamination: contamination,
        overlap_matrix: s.clone(),
        alpha_fock: f_alpha,
        beta_fock: f_beta,
    })
}

/// Convenience: run UHF with parallel ERI.
///
/// # Errors
///
/// Propagates the errors of [`run_uhf`].
pub fn run_uhf_parallel(system: &MolecularSystem) -> Result<UhfResult, String> {
    run_uhf(
        system,
        &UhfConfig {
            use_parallel_eri: true,
            ..UhfConfig::default()
        },
    )
}

/// Convenience: run ROHF (restricted open-shell).
///
/// # Errors
///
/// Propagates the errors of [`run_uhf`].
pub fn run_rohf(system: &MolecularSystem) -> Result<UhfResult, String> {
    run_uhf(
        system,
        &UhfConfig {
            rohf: true,
            use_parallel_eri: true,
            ..UhfConfig::default()
        },
    )
}

#[cfg(test)]
mod tests {
    use super::UhfConfig;

    #[test]
    fn level_shift_does_not_move_the_scf_solution() {
        use super::super::scf_loop::{run_scf, ScfConfig};
        use super::super::types::MolecularSystem;
        let water = MolecularSystem::from_angstrom(
            &[8, 1, 1],
            &[
                [0.0, 0.0, 0.117],
                [0.0, 0.757, -0.469],
                [0.0, -0.757, -0.469],
            ],
            0,
            1,
        );
        let plain = run_scf(&water, &ScfConfig::default());
        let shifted = run_scf(
            &water,
            &ScfConfig {
                level_shift: 0.3,
                damping: 0.3,
                max_iterations: 500,
                ..ScfConfig::default()
            },
        );
        assert!(plain.converged && shifted.converged);
        assert!((plain.total_energy - shifted.total_energy).abs() < 1e-7);
        assert!((plain.gap_ev - shifted.gap_ev).abs() < 1e-3);

        let hydroxyl = MolecularSystem::from_angstrom(&[8, 1], &[[0.0; 3], [0.0, 0.0, 0.97]], 0, 2);
        let plain = super::run_uhf(&hydroxyl, &UhfConfig::default()).unwrap();
        let shifted = super::run_uhf(
            &hydroxyl,
            &UhfConfig {
                level_shift: 0.3,
                ..UhfConfig::default()
            },
        )
        .unwrap();
        assert!(plain.converged && shifted.converged);
        assert!((plain.total_energy - shifted.total_energy).abs() < 1e-7);

        // An odd electron count must not lose its unpaired electron.
        let error = run_scf(&hydroxyl, &ScfConfig::default()).error.unwrap();
        assert!(error.contains("closed-shell"), "{error}");
    }

    #[test]
    fn reported_energy_is_the_energy_of_the_reported_densities() {
        // H2+ doublet: the DIIS-extrapolated Fock matrices must not enter E.
        use super::super::basis::BasisSet;
        use super::super::core_matrices::{nuclear_repulsion_energy, CoreMatrices};
        use super::super::two_electron::TwoElectronIntegrals;
        use super::{build_uhf_fock, uhf_electronic_energy};

        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [1.06, 0.0, 0.0]];
        let result = crate::compute_uhf(&elements, &positions, 1, 2).unwrap();
        assert!(result.converged);
        let bohr: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| p.map(|v| v * super::super::constants::ANGSTROM_TO_BOHR))
            .collect();
        let basis = BasisSet::sto3g(&elements, &bohr);
        let core = CoreMatrices::build(&basis, &elements, &bohr);
        let eris = TwoElectronIntegrals::compute(&basis);
        let h = &core.core_hamiltonian;
        let (pa, pb) = (&result.alpha_density, &result.beta_density);
        let pt = pa + pb;
        let fa = build_uhf_fock(h, &pt, pa, &eris);
        let fb = build_uhf_fock(h, &pt, pb, &eris);
        let expected =
            uhf_electronic_energy(pa, pb, h, &fa, &fb) + nuclear_repulsion_energy(&elements, &bohr);
        assert!(
            (result.total_energy - expected).abs() < 1e-8,
            "reported {} vs E[P] {}",
            result.total_energy,
            expected
        );
    }

    #[test]
    fn uhf_config_validation_rejects_invalid_controls() {
        let elements = [6u8, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [1.09, 0.0, 0.0],
            [-0.36, 1.03, 0.0],
            [-0.36, -0.52, 0.89],
        ];
        let base = UhfConfig::default();
        let invalid = [
            UhfConfig {
                max_iterations: 0,
                ..base.clone()
            },
            UhfConfig {
                energy_threshold: 0.0,
                ..base.clone()
            },
            UhfConfig {
                energy_threshold: f64::NAN,
                ..base.clone()
            },
            UhfConfig {
                density_threshold: -1.0,
                ..base.clone()
            },
            UhfConfig {
                level_shift: f64::INFINITY,
                ..base.clone()
            },
            UhfConfig {
                damping: -0.1,
                ..base.clone()
            },
            UhfConfig {
                damping: 1.1,
                ..base.clone()
            },
        ];
        for config in invalid {
            let error =
                crate::compute_uhf_configured(&elements, &positions, 0, 2, &config).unwrap_err();
            assert!(error.is_validation(), "{error}");
        }

        let configured = crate::compute_uhf_configured(&elements, &positions, 0, 2, &base).unwrap();
        let reference = crate::compute_uhf(&elements, &positions, 0, 2).unwrap();
        assert!(configured.converged);
        assert!((configured.total_energy - reference.total_energy).abs() < 1e-10);
    }

    #[test]
    fn nh2_radical_reaches_the_2b1_ground_state() {
        // NH2, r = 1.024 Å, ∠HNH = 103.4° (NIST CCCBDB). PySCF 2.15.1
        // UHF/STO-3G (cartesian) gives -54.83692440 Ha for the 2B1 ground
        // state from its minao guess; the H_core guess lands on 2A1 at
        // -54.73957851 Ha.
        let positions = [
            [0.0, 0.0, 0.0],
            [0.803_611_003_425_876_9, 0.0, 0.634_653_728_558_223_6],
            [-0.803_611_003_425_876_9, 0.0, 0.634_653_728_558_223_6],
        ];
        let result = crate::compute_uhf(&[7, 1, 1], &positions, 0, 2).unwrap();
        assert!(result.converged);
        assert!(
            (result.total_energy - (-54.836_924_40)).abs() < 1e-6,
            "E = {}",
            result.total_energy
        );
    }
}
