//! Main SCF iteration driver.
//!
//! Orchestrates the complete Roothaan-Hall SCF procedure:
//!
//! 1. Build one-electron matrices
//! 2. Compute orthogonalization matrix
//! 3. Initial guess (superposition of atomic densities)
//! 4. SCF loop with DIIS acceleration (the energy always uses F[P], never
//!    the extrapolated or level-shifted Fock matrix)
//! 5. Return the energy and Fock matrix of the final density

use nalgebra::DMatrix;

use super::basis::BasisSet;
use super::constants::{
    DIIS_SUBSPACE_SIZE, HARTREE_TO_EV, SCF_DENSITY_THRESHOLD, SCF_ENERGY_THRESHOLD, SCF_MAX_ITER,
};
use super::core_matrices::{nuclear_repulsion_energy, CoreMatrices};
use super::density_matrix::{
    apply_level_shift, build_density_matrix, density_rms_change, orbital_expectation_energies,
};
use super::diis::DiisAccelerator;
use super::energy;
use super::fock_matrix::build_fock_matrix;
use super::mulliken::mulliken_analysis;
use super::orthogonalization::{back_transform, lowdin_orthogonalization, transform_to_orthogonal};
use super::two_electron::TwoElectronIntegrals;
use super::types::{MolecularSystem, ScfResult};

/// Configuration for the SCF calculation.
#[derive(Debug, Clone)]
pub struct ScfConfig {
    /// Maximum number of SCF iterations.
    pub max_iterations: usize,
    /// Energy convergence threshold (Hartree).
    pub energy_threshold: f64,
    /// Density matrix RMS convergence threshold.
    pub density_threshold: f64,
    /// DIIS subspace size (0 = no DIIS).
    pub diis_size: usize,
    /// Level shift for virtual orbitals (Hartree).
    pub level_shift: f64,
    /// Damping factor for density mixing (0 = no damping, 0.5 = 50% old).
    pub damping: f64,
    /// Use rayon-parallelized two-electron integral computation.
    pub use_parallel_eri: bool,
    /// Basis set size threshold for parallel ERI.
    pub parallel_threshold: usize,
}

impl Default for ScfConfig {
    fn default() -> Self {
        Self {
            max_iterations: SCF_MAX_ITER,
            energy_threshold: SCF_ENERGY_THRESHOLD,
            density_threshold: SCF_DENSITY_THRESHOLD,
            diis_size: DIIS_SUBSPACE_SIZE,
            level_shift: 0.0,
            damping: 0.0,
            use_parallel_eri: false,
            parallel_threshold: 20,
        }
    }
}

impl ScfConfig {
    /// Return a config with rayon-parallel ERI enabled.
    pub fn parallel() -> Self {
        Self {
            use_parallel_eri: true,
            parallel_threshold: 0,
            ..Self::default()
        }
    }
}

/// Run a complete Hartree-Fock SCF calculation.
///
/// The geometry is validated first: a system with a mismatched atom count or
/// a non-finite coordinate produces a non-converged result carrying the
/// reason in [`ScfResult::error`] instead of a panic or a `NaN` energy.
/// Use [`try_run_scf`] to get the error as a `Result`.
pub fn run_scf(system: &MolecularSystem, config: &ScfConfig) -> ScfResult {
    match try_run_scf(system, config) {
        Ok(result) => result,
        Err(msg) => failed_scf_result(msg),
    }
}

/// Run a complete Hartree-Fock SCF calculation, reporting invalid input.
///
/// # Errors
///
/// Returns `Err` if the molecular system fails validation (mismatched atom
/// count or a non-finite coordinate) or has an odd electron count. A non-convergent SCF is *not* an
/// error: it is reported through [`ScfResult::converged`].
pub fn try_run_scf(system: &MolecularSystem, config: &ScfConfig) -> Result<ScfResult, String> {
    system.validate_geometry()?;
    // Doubly occupying n/2 orbitals would silently drop the unpaired electron.
    let n_electrons = system.n_electrons();
    if !n_electrons.is_multiple_of(2) {
        return Err(format!(
            "the restricted SCF is closed-shell but the system has {n_electrons} electrons; use run_uhf or run_rohf"
        ));
    }
    Ok(run_scf_impl(system, config))
}

/// Build the "nothing was computed" result returned for an invalid system.
fn failed_scf_result(error: String) -> ScfResult {
    ScfResult {
        orbital_energies: Vec::new(),
        mo_coefficients: DMatrix::zeros(0, 0),
        density_matrix: DMatrix::zeros(0, 0),
        electronic_energy: f64::NAN,
        nuclear_repulsion: f64::NAN,
        total_energy: f64::NAN,
        homo_energy: f64::NAN,
        lumo_energy: None,
        gap_ev: f64::NAN,
        mulliken_charges: Vec::new(),
        scf_iterations: 0,
        converged: false,
        n_basis: 0,
        n_electrons: 0,
        overlap_matrix: DMatrix::zeros(0, 0),
        fock_matrix: DMatrix::zeros(0, 0),
        error: Some(error),
    }
}

fn run_scf_impl(system: &MolecularSystem, config: &ScfConfig) -> ScfResult {
    let n_electrons = system.n_electrons();
    let n_occupied = n_electrons / 2;

    // Build basis set
    let basis = BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let n_basis = basis.n_basis;

    // Build one-electron matrices
    let core_matrices = CoreMatrices::build(&basis, &system.atomic_numbers, &system.positions_bohr);
    let s = &core_matrices.overlap;
    let h_core = &core_matrices.core_hamiltonian;

    // Two-electron integrals
    let use_parallel = config.use_parallel_eri && basis.n_basis >= config.parallel_threshold;
    let eris = if use_parallel {
        #[cfg(feature = "parallel")]
        {
            TwoElectronIntegrals::compute_parallel(&basis)
        }
        #[cfg(not(feature = "parallel"))]
        {
            TwoElectronIntegrals::compute(&basis)
        }
    } else {
        TwoElectronIntegrals::compute(&basis)
    };

    // Nuclear repulsion
    let e_nuc = nuclear_repulsion_energy(&system.atomic_numbers, &system.positions_bohr);

    // Löwdin orthogonalization
    let (x, _n_independent) = lowdin_orthogonalization(s, 1e-8);

    // Placeholder orbitals from H_core (the density guess is SAD, below)
    let h_ortho = transform_to_orthogonal(h_core, &x);
    let eigen = h_ortho.symmetric_eigen();

    let mut indices: Vec<usize> = (0..n_basis).collect();
    indices.sort_by(|&a, &b| {
        eigen.eigenvalues[a]
            .partial_cmp(&eigen.eigenvalues[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut c_ortho = DMatrix::zeros(n_basis, n_basis);
    let mut orbital_energies = vec![0.0; n_basis];
    for (new_idx, &old_idx) in indices.iter().enumerate() {
        orbital_energies[new_idx] = eigen.eigenvalues[old_idx];
        for i in 0..n_basis {
            c_ortho[(i, new_idx)] = eigen.eigenvectors[(i, old_idx)];
        }
    }

    let mut c = back_transform(&c_ortho, &x);
    // The H_core orbitals are placeholders; the first Fock matrix is built
    // from the superposition of atomic densities.
    let mut p =
        super::density_matrix::superposition_of_atomic_densities(&basis, &system.atomic_numbers);
    let mut p_old = p.clone();

    // SCF loop
    let mut diis = DiisAccelerator::new(config.diis_size);
    let mut e_total = 0.0;
    let mut converged = false;
    let mut scf_iter = 0;

    for iteration in 0..config.max_iterations {
        scf_iter = iteration + 1;

        // F[P] is kept for the energy; DIIS and the level shift only change
        // the matrix that is diagonalised.
        let fock = build_fock_matrix(h_core, &p, &eris);
        let e_new = energy::total_energy(&p, h_core, &fock, e_nuc);

        let mut f_diag = fock.clone();
        if config.diis_size > 0 {
            diis.add_iteration(&fock, &p, s);
            if let Some(f_diis) = diis.extrapolate() {
                f_diag = f_diis;
            }
        }
        let f_unshifted = (config.level_shift > 0.0).then(|| f_diag.clone());
        if config.level_shift > 0.0 {
            f_diag = apply_level_shift(&f_diag, s, &p, 2.0, config.level_shift);
        }

        // Diagonalize in orthogonal basis
        let f_ortho = transform_to_orthogonal(&f_diag, &x);
        let eigen = f_ortho.symmetric_eigen();

        let mut indices: Vec<usize> = (0..n_basis).collect();
        indices.sort_by(|&a, &b| {
            eigen.eigenvalues[a]
                .partial_cmp(&eigen.eigenvalues[b])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        for (new_idx, &old_idx) in indices.iter().enumerate() {
            orbital_energies[new_idx] = eigen.eigenvalues[old_idx];
            for i in 0..n_basis {
                c_ortho[(i, new_idx)] = eigen.eigenvectors[(i, old_idx)];
            }
        }

        c = back_transform(&c_ortho, &x);
        if let Some(f) = &f_unshifted {
            orbital_energies = orbital_expectation_energies(&c, f);
        }
        let p_new = build_density_matrix(&c, n_occupied);

        if config.damping > 0.0 {
            p = &p_new * (1.0 - config.damping) + &p_old * config.damping;
        } else {
            p = p_new;
        }

        let delta_e = (e_new - e_total).abs();
        let delta_p = density_rms_change(&p, &p_old);

        if delta_e < config.energy_threshold && delta_p < config.density_threshold && iteration > 0
        {
            converged = true;
            break;
        }

        e_total = e_new;
        p_old = p.clone();
    }

    // Report the energy and Fock matrix of the returned density.
    let fock = build_fock_matrix(h_core, &p, &eris);
    let e_elec = energy::electronic_energy(&p, h_core, &fock);
    e_total = e_elec + e_nuc;

    let homo_energy = if n_occupied > 0 {
        orbital_energies[n_occupied - 1]
    } else {
        0.0
    };
    let lumo_energy = if n_occupied < n_basis {
        Some(orbital_energies[n_occupied])
    } else {
        None
    };
    let gap_ev = lumo_energy
        .map(|lumo| (lumo - homo_energy) * HARTREE_TO_EV)
        .unwrap_or(0.0);

    let mulliken = mulliken_analysis(&p, s, &basis.function_to_atom, &system.atomic_numbers);

    ScfResult {
        orbital_energies,
        mo_coefficients: c,
        density_matrix: p,
        electronic_energy: e_elec,
        nuclear_repulsion: e_nuc,
        total_energy: e_total,
        homo_energy,
        lumo_energy,
        gap_ev,
        mulliken_charges: mulliken.charges,
        scf_iterations: scf_iter,
        converged,
        n_basis,
        n_electrons,
        overlap_matrix: s.clone(),
        fock_matrix: fock,
        error: None,
    }
}

/// **ALPHA** — Hardened SCF with stagnation detection and auto-recovery.
///
/// If the standard DIIS-based SCF stagnates (energy oscillation detected
/// over a window), the driver automatically enables level shifting and
/// Fermi smearing (FON) to break the oscillation and re-converge.
pub fn run_scf_hardened(system: &MolecularSystem, config: &ScfConfig) -> ScfResult {
    // An invalid geometry must not reach the FON fallback either.
    if let Err(error) = system.validate_geometry() {
        return failed_scf_result(error);
    }

    // First, try normal SCF
    let result = run_scf(system, config);
    if result.converged {
        return result;
    }

    // Phase 2: retry with level shift + damping
    let config_ls = ScfConfig {
        level_shift: 0.3,
        damping: 0.3,
        ..config.clone()
    };
    let result_ls = run_scf(system, &config_ls);
    if result_ls.converged {
        return result_ls;
    }

    // Phase 3: retry with FON (Fermi smearing) + heavy damping + level shift
    run_scf_with_fon(system, config)
}

/// SCF loop with fractional occupation numbers via Fermi smearing.
fn run_scf_with_fon(system: &MolecularSystem, config: &ScfConfig) -> ScfResult {
    let n_electrons = system.n_electrons();
    let n_occupied = n_electrons / 2;
    let temperature_au = 0.01; // ~3000K Fermi smearing in atomic units

    let basis = BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let n_basis = basis.n_basis;

    let core_matrices = CoreMatrices::build(&basis, &system.atomic_numbers, &system.positions_bohr);
    let s = &core_matrices.overlap;
    let h_core = &core_matrices.core_hamiltonian;

    let eris = TwoElectronIntegrals::compute(&basis);
    let e_nuc = nuclear_repulsion_energy(&system.atomic_numbers, &system.positions_bohr);

    let (x, _n_independent) = lowdin_orthogonalization(s, 1e-8);

    // Placeholder orbitals from H_core (the density guess is SAD, below)
    let h_ortho = transform_to_orthogonal(h_core, &x);
    let eigen = h_ortho.symmetric_eigen();

    let mut indices: Vec<usize> = (0..n_basis).collect();
    indices.sort_by(|&a, &b| {
        eigen.eigenvalues[a]
            .partial_cmp(&eigen.eigenvalues[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut c_ortho = DMatrix::zeros(n_basis, n_basis);
    let mut orbital_energies = vec![0.0; n_basis];
    for (new_idx, &old_idx) in indices.iter().enumerate() {
        orbital_energies[new_idx] = eigen.eigenvalues[old_idx];
        for i in 0..n_basis {
            c_ortho[(i, new_idx)] = eigen.eigenvectors[(i, old_idx)];
        }
    }

    let mut c = back_transform(&c_ortho, &x);
    let mut p =
        super::density_matrix::superposition_of_atomic_densities(&basis, &system.atomic_numbers);
    let mut p_old = p.clone();

    let mut diis = DiisAccelerator::new(config.diis_size);
    let mut e_total = 0.0;
    let mut converged = false;
    let mut scf_iter = 0;

    let level_shift = 0.5; // strong level shift for FON path
    let damping = 0.4;

    for iteration in 0..config.max_iterations {
        scf_iter = iteration + 1;

        // F[P] is kept for the energy; DIIS and the level shift only change
        // the matrix that is diagonalised.
        let fock = build_fock_matrix(h_core, &p, &eris);
        let e_new = energy::total_energy(&p, h_core, &fock, e_nuc);

        let mut f_diag = fock.clone();
        if config.diis_size > 0 {
            diis.add_iteration(&fock, &p, s);
            if let Some(f_diis) = diis.extrapolate() {
                f_diag = f_diis;
            }
        }
        let f_unshifted = f_diag.clone();
        f_diag = apply_level_shift(&f_diag, s, &p, 2.0, level_shift);

        let f_ortho = transform_to_orthogonal(&f_diag, &x);
        let eigen = f_ortho.symmetric_eigen();

        let mut indices: Vec<usize> = (0..n_basis).collect();
        indices.sort_by(|&a, &b| {
            eigen.eigenvalues[a]
                .partial_cmp(&eigen.eigenvalues[b])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        for (new_idx, &old_idx) in indices.iter().enumerate() {
            orbital_energies[new_idx] = eigen.eigenvalues[old_idx];
            for i in 0..n_basis {
                c_ortho[(i, new_idx)] = eigen.eigenvectors[(i, old_idx)];
            }
        }

        c = back_transform(&c_ortho, &x);
        orbital_energies = orbital_expectation_energies(&c, &f_unshifted);

        // FON density matrix
        let p_new = super::density_matrix::build_density_matrix_fon(
            &c,
            &orbital_energies,
            n_electrons,
            temperature_au,
        );

        p = &p_new * (1.0 - damping) + &p_old * damping;

        let delta_e = (e_new - e_total).abs();
        let delta_p = super::density_matrix::density_rms_change(&p, &p_old);

        if delta_e < config.energy_threshold && delta_p < config.density_threshold && iteration > 0
        {
            converged = true;
            break;
        }

        e_total = e_new;
        p_old = p.clone();
    }

    // Report the energy and Fock matrix of the returned density.
    let fock = build_fock_matrix(h_core, &p, &eris);
    let e_elec = energy::electronic_energy(&p, h_core, &fock);
    e_total = e_elec + e_nuc;
    let homo_energy = if n_occupied > 0 {
        orbital_energies[n_occupied - 1]
    } else {
        0.0
    };
    let lumo_energy = if n_occupied < n_basis {
        Some(orbital_energies[n_occupied])
    } else {
        None
    };
    let gap_ev = lumo_energy
        .map(|lumo| (lumo - homo_energy) * super::constants::HARTREE_TO_EV)
        .unwrap_or(0.0);

    let mulliken = mulliken_analysis(&p, s, &basis.function_to_atom, &system.atomic_numbers);

    ScfResult {
        orbital_energies,
        mo_coefficients: c,
        density_matrix: p,
        electronic_energy: e_elec,
        nuclear_repulsion: e_nuc,
        total_energy: e_total,
        homo_energy,
        lumo_energy,
        gap_ev,
        mulliken_charges: mulliken.charges,
        scf_iterations: scf_iter,
        converged,
        n_basis,
        n_electrons,
        overlap_matrix: s.clone(),
        fock_matrix: fock,
        error: None,
    }
}

#[cfg(test)]
mod tests {
    use super::super::constants::ANGSTROM_TO_BOHR;
    use super::*;

    #[test]
    fn reported_energy_is_the_energy_of_the_reported_density() {
        // E = ½ Tr P (H + F[P]) + E_nuc must hold for the returned density;
        // the DIIS-extrapolated Fock matrix must not enter the energy.
        let system = MolecularSystem {
            atomic_numbers: vec![1, 1],
            positions_bohr: vec![[0.0, 0.0, 0.0], [0.74 * ANGSTROM_TO_BOHR, 0.0, 0.0]],
            charge: 0,
            multiplicity: 1,
        };
        let result = run_scf(&system, &ScfConfig::default());
        assert!(result.converged);
        let basis = BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
        let core = CoreMatrices::build(&basis, &system.atomic_numbers, &system.positions_bohr);
        let eris = TwoElectronIntegrals::compute(&basis);
        let fock = build_fock_matrix(&core.core_hamiltonian, &result.density_matrix, &eris);
        let e_nuc = nuclear_repulsion_energy(&system.atomic_numbers, &system.positions_bohr);
        let expected =
            energy::total_energy(&result.density_matrix, &core.core_hamiltonian, &fock, e_nuc);
        assert!(
            (result.total_energy - expected).abs() < 1e-8,
            "reported {} vs E[P] {}",
            result.total_energy,
            expected
        );
    }

    #[test]
    fn test_scf_h2() {
        let system = MolecularSystem {
            atomic_numbers: vec![1, 1],
            positions_bohr: vec![[0.0, 0.0, 0.0], [0.74 * ANGSTROM_TO_BOHR, 0.0, 0.0]],
            charge: 0,
            multiplicity: 1,
        };

        let config = ScfConfig::default();
        let result = run_scf(&system, &config);

        assert!(result.total_energy < 0.0, "Total energy should be negative");
        assert_eq!(result.n_basis, 2);
        assert_eq!(result.n_electrons, 2);
    }

    #[test]
    fn test_scf_converges() {
        let system = MolecularSystem {
            atomic_numbers: vec![1, 1],
            positions_bohr: vec![[0.0, 0.0, 0.0], [1.4, 0.0, 0.0]],
            charge: 0,
            multiplicity: 1,
        };

        let result = run_scf(&system, &ScfConfig::default());
        assert!(result.converged, "SCF should converge for H2");
        assert!(result.scf_iterations < 50);
    }
}
