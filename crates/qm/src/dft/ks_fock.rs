//! Kohn-Sham DFT Fock matrix builder and SCF driver.
//!
//! Builds the KS-DFT Fock matrix: F^KS = H_core + J + V_XC
//! (no exact exchange for pure DFT).
//!
//! Reuses the existing SCF infrastructure (DIIS, density matrix, convergence).

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

use super::grid::{GridQuality, MolecularGrid};
use super::valence_basis::DftBasisKind;
use super::vxc_matrix::{build_vxc_matrix, build_vxc_uks};
use crate::scf::constants::{HARTREE_TO_EV, SCF_MAX_ITER};
use crate::scf::core_matrices::{nuclear_repulsion_energy_charges, CoreMatrices};
use crate::scf::density_matrix::{
    build_density_matrix, build_spin_density, density_rms_change, electron_count,
    superposition_of_atomic_densities,
};
use crate::scf::diis::DiisAccelerator;
use crate::scf::mulliken::mulliken_analysis;
use crate::scf::orthogonalization::{
    back_transform, lowdin_orthogonalization, transform_to_orthogonal,
};
use crate::scf::two_electron::TwoElectronIntegrals;
use crate::scf::types::MolecularSystem;

/// DFT functional method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum DftMethod {
    /// SVWN (LDA): Slater exchange + VWN-5 correlation.
    Svwn,
    /// PBE (GGA): Perdew-Burke-Ernzerhof.
    Pbe,
    /// PBE0: PBE exchange-correlation plus 25 % exact exchange.
    ///
    /// Gated by `alpha-dft-hybrid` until the PySCF parity gate passes.
    #[cfg(feature = "alpha-dft-hybrid")]
    Pbe0,
}

impl DftMethod {
    /// The canonical names of the supported functionals.
    #[cfg(feature = "alpha-dft-hybrid")]
    pub const SUPPORTED: &'static [&'static str] = &["svwn", "pbe", "pbe0"];
    /// The canonical names of the supported functionals.
    #[cfg(not(feature = "alpha-dft-hybrid"))]
    pub const SUPPORTED: &'static [&'static str] = &["svwn", "pbe"];

    /// The accepted spellings, alias → canonical name.
    const ALIASES: &'static [(&'static str, &'static str)] = &[
        ("svwn", "svwn"),
        ("lda", "svwn"),
        ("pbe", "pbe"),
        ("gga", "pbe"),
        #[cfg(feature = "alpha-dft-hybrid")]
        ("pbe0", "pbe0"),
        #[cfg(feature = "alpha-dft-hybrid")]
        ("pbe-0", "pbe0"),
        #[cfg(feature = "alpha-dft-hybrid")]
        ("hybrid", "pbe0"),
    ];
}

impl std::str::FromStr for DftMethod {
    type Err = String;

    /// Parse a functional name.
    ///
    /// An unknown name is an error that lists every canonical functional.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let canonical = crate::method::match_method(s, Self::ALIASES, Self::SUPPORTED)?;
        Ok(match canonical {
            "svwn" => Self::Svwn,
            "pbe" => Self::Pbe,
            #[cfg(feature = "alpha-dft-hybrid")]
            "pbe0" => Self::Pbe0,
            _ => return Err(crate::method::invalid_method(s, Self::SUPPORTED)),
        })
    }
}

impl DftMethod {
    /// Exact-exchange fraction used in the Fock matrix.
    pub fn exact_exchange_fraction(self) -> f64 {
        match self {
            Self::Svwn | Self::Pbe => 0.0,
            #[cfg(feature = "alpha-dft-hybrid")]
            Self::Pbe0 => 0.25,
        }
    }
}

/// Configuration for KS-DFT calculation.
#[derive(Debug, Clone)]
pub struct DftConfig {
    /// DFT functional.
    pub method: DftMethod,
    /// Grid quality.
    pub grid_quality: GridQuality,
    /// Maximum SCF iterations.
    pub max_iterations: usize,
    /// Energy convergence threshold (Hartree).
    pub energy_threshold: f64,
    /// Density RMS convergence threshold.
    pub density_threshold: f64,
    /// DIIS subspace size.
    pub diis_size: usize,
    /// Net molecular charge in units of `e` (positive = cation).
    pub charge: i32,
    /// Spin multiplicity `2S + 1` (1 = singlet, 2 = doublet, 3 = triplet).
    pub multiplicity: u32,
    /// Force UKS even for singlets.
    ///
    /// When `true` the spin channels are always solved separately, even when
    /// the molecule is closed-shell. A multiplicity greater than 1 or an odd
    /// electron count already forces the unrestricted path regardless of this
    /// flag.
    pub unrestricted: bool,
    /// Basis set used for the valence orbitals.
    pub basis: DftBasisKind,
}

impl Default for DftConfig {
    fn default() -> Self {
        Self {
            method: DftMethod::Svwn,
            grid_quality: GridQuality::Medium,
            max_iterations: SCF_MAX_ITER,
            energy_threshold: 1e-7,
            density_threshold: 1e-6,
            diis_size: 6,
            charge: 0,
            multiplicity: 1,
            unrestricted: false,
            basis: DftBasisKind::Minimal,
        }
    }
}

/// Result of a KS-DFT calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DftResult {
    /// Orbital energies (Hartree).
    pub orbital_energies: Vec<f64>,
    /// Orbital energies in eV.
    pub orbital_energies_ev: Vec<f64>,
    /// Total electronic energy (Hartree).
    pub electronic_energy: f64,
    /// Nuclear repulsion energy (Hartree).
    pub nuclear_repulsion: f64,
    /// Exchange-correlation energy (Hartree).
    pub xc_energy: f64,
    /// Coulomb (J) energy (Hartree).
    pub coulomb_energy: f64,
    /// Total energy (Hartree).
    pub total_energy: f64,
    /// Total energy in eV.
    pub total_energy_ev: f64,
    /// HOMO energy (eV).
    pub homo_energy: f64,
    /// LUMO energy (eV).
    pub lumo_energy: f64,
    /// HOMO-LUMO gap (eV).
    pub gap: f64,
    /// Mulliken atomic charges.
    pub mulliken_charges: Vec<f64>,
    /// DFT functional used.
    pub method: String,
    /// Number of SCF iterations.
    pub scf_iterations: usize,
    /// Whether SCF converged.
    pub converged: bool,
    /// Number of basis functions.
    pub n_basis: usize,
    /// Number of electrons.
    pub n_electrons: usize,
    /// Number of grid points.
    pub n_grid_points: usize,
    /// Number of occupied alpha-spin orbitals.
    pub n_alpha: usize,
    /// Number of occupied beta-spin orbitals.
    pub n_beta: usize,
    /// Whether the unrestricted (spin-polarised) Kohn-Sham solution was used.
    pub unrestricted: bool,
    /// AO density, row-major n_basis² (total density).
    pub density: Vec<f64>,
    /// MO coefficients, row-major n_basis² (alpha / RKS).
    pub coefficients: Vec<f64>,
    /// Beta-spin orbital energies (Hartree). Empty for a restricted solution.
    #[serde(default)]
    pub orbital_energies_beta: Vec<f64>,
    /// Beta-spin MO coefficients, row-major n_basis². Empty for a restricted
    /// solution.
    #[serde(default)]
    pub coefficients_beta: Vec<f64>,
}

/// Run a Kohn-Sham DFT calculation.
///
/// The geometry is given in Ångström and converted internally to Bohr. The
/// Kohn-Sham Fock matrix is `F = H_core + J + V_XC` (pure DFT: no exact
/// exchange), and the SCF is accelerated with DIIS.
///
/// A restricted (closed-shell) solution is used unless the molecule is
/// open-shell — an odd electron count or a multiplicity above 1 forces the
/// unrestricted (UKS) path — or unless
/// [`DftConfig::unrestricted`] is set explicitly.
///
/// # Errors
///
/// Returns `Err` if:
/// * the geometry is invalid (see `crate::validation::validate_geometry`);
/// * the molecule has no valence electron left after the ECP core removal;
/// * a closed-shell calculation was requested with an odd electron count;
/// * the requested basis set is not available for one of the elements;
/// * an unrestricted calculation would leave zero alpha electrons.
///
/// # Example
///
/// ```no_run
/// use sci_form_qm::dft::ks_fock::{solve_ks_dft, DftConfig, DftMethod};
///
/// fn main() -> Result<(), String> {
///     let elements = [8u8, 1, 1];
///     let positions = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
///     let config = DftConfig { method: DftMethod::Svwn, ..DftConfig::default() };
///     let result = solve_ks_dft(&elements, &positions, &config)?;
///
///     // Energies are reported in Hartree; `total_energy_ev` gives eV.
///     println!("E = {} Hartree", result.total_energy);
///     println!("HOMO-LUMO gap = {} eV", result.gap);
///     Ok(())
/// }
/// ```
/// Run KS-DFT with the standard SCF update (`density_mixing = 1.0`).
///
/// A system whose frontier orbitals are nearly degenerate can make the full
/// update oscillate between occupations; the run is then repeated with the
/// density damped to one half and one quarter before giving up.
pub fn solve_ks_dft(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &DftConfig,
) -> Result<DftResult, String> {
    let mut result = solve_ks_dft_inner(elements, positions, config, 1.0)?;
    for mixing in [0.5, 0.25] {
        if result.converged {
            break;
        }
        result = solve_ks_dft_inner(elements, positions, config, mixing)?;
    }
    Ok(result)
}

/// Run KS-DFT with a fixed linear density mixing factor in `(0, 1]`.
///
/// Values below one damp the first SCF iterations of difficult anions without
/// changing the converged density.
pub fn solve_ks_dft_with_mixing(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &DftConfig,
    density_mixing: f64,
) -> Result<DftResult, String> {
    solve_ks_dft_inner(elements, positions, config, density_mixing)
}

fn solve_ks_dft_inner(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &DftConfig,
    density_mixing: f64,
) -> Result<DftResult, String> {
    crate::validation::validate_molecular_geometry(elements, positions)?;
    if let Some(&element) = elements.iter().find(|&&z| z == 0 || z > 118) {
        return Err(format!(
            "invalid atomic number Z={element}; expected 1..=118"
        ));
    }
    if config.max_iterations == 0 {
        return Err("max_iterations must be >= 1".to_string());
    }
    if config.multiplicity == 0 {
        return Err("multiplicity must be >= 1".to_string());
    }
    if !config.energy_threshold.is_finite() || config.energy_threshold <= 0.0 {
        return Err("energy_threshold must be finite and > 0".to_string());
    }
    if !config.density_threshold.is_finite() || config.density_threshold <= 0.0 {
        return Err("density_threshold must be finite and > 0".to_string());
    }
    let system = MolecularSystem::from_angstrom(
        elements,
        positions,
        config.charge,
        config.multiplicity.max(1),
    );
    let n_core: usize = system
        .atomic_numbers
        .iter()
        .map(|&z| super::ecp::n_core(z) as usize)
        .sum();
    let n_electrons = system.n_electrons().saturating_sub(n_core);
    // An odd electron count with the default multiplicity is a doublet.
    let n_unpaired = match config.multiplicity as usize - 1 {
        0 => n_electrons % 2,
        unpaired => unpaired,
    };
    if n_unpaired > n_electrons || (n_electrons - n_unpaired) % 2 == 1 {
        return Err(format!(
            "multiplicity {} is impossible with {n_electrons} electrons",
            config.multiplicity
        ));
    }
    let uks = config.unrestricted || n_unpaired > 0;
    if n_electrons == 0 {
        return Err("KS-DFT requires at least 1 valence electron".to_string());
    }
    if uks {
        return solve_uks(&system, config, n_electrons, n_unpaired, density_mixing);
    }
    let n_occupied = n_electrons / 2;
    if n_occupied == 0 {
        return Err("closed-shell KS-DFT needs an even electron count".to_string());
    }

    let basis = super::valence_basis::ks_basis_kind(
        &system.atomic_numbers,
        &system.positions_bohr,
        config.basis,
    )?;
    let n_basis = basis.functions.len();
    let z_eff = super::ecp::effective_charges(&system.atomic_numbers);

    // Build molecular integration grid
    let grid = MolecularGrid::build(
        &system.atomic_numbers,
        &system.positions_bohr,
        config.grid_quality,
    );

    // Build one-electron matrices
    let mut core = CoreMatrices::build_with_charges(&basis, &z_eff, &system.positions_bohr);
    super::ecp::add_local_ecp(&mut core.nuclear, &basis, &system.atomic_numbers);
    core.core_hamiltonian = &core.kinetic + &core.nuclear;
    let s = &core.overlap;
    let h_core = &core.core_hamiltonian;
    let v_nuc = nuclear_repulsion_energy_charges(&z_eff, &system.positions_bohr);

    // Orthogonalization matrix
    let (x, _n_independent) = lowdin_orthogonalization(s, 1e-8);

    // Two-electron integrals (for Coulomb J matrix)
    let eri = TwoElectronIntegrals::compute(&basis);

    // DIIS accelerator
    let mut diis = DiisAccelerator::new(config.diis_size);

    // Initial guess from core Hamiltonian
    let (mut final_orbital_energies, mut c) = diagonalize_fock(h_core, &x);
    // Start from the superposition of atomic densities when the all-electron
    // basis is in use. The neutral-atom density is rescaled to the requested
    // electron count so anions and cations start from the right particle
    // number instead of the H_core guess.
    let mut density = atomic_guess(&basis, &system, &z_eff, s, n_electrons)
        .unwrap_or_else(|| build_density_matrix(&c, n_occupied));

    let mut total_energy = 0.0;
    // Coulomb (Hartree) energy of the converged density, in Hartree.
    let mut j_energy = 0.0;
    let mut converged = false;
    let mut xc_energy = 0.0;
    let mut iterations = 0;
    let mut density_change = f64::INFINITY;

    for iter in 0..config.max_iterations {
        iterations = iter + 1;

        // Build Coulomb matrix J and, for hybrids, the exact-exchange matrix K.
        let mut j_matrix = DMatrix::zeros(n_basis, n_basis);
        for mu in 0..n_basis {
            for nu in 0..n_basis {
                let mut j_val = 0.0;
                for lam in 0..n_basis {
                    for sig in 0..n_basis {
                        j_val += density[(lam, sig)] * eri.get(mu, nu, lam, sig);
                    }
                }
                j_matrix[(mu, nu)] = j_val;
            }
        }

        // Build V_XC matrix
        let (vxc, exc) = build_vxc_matrix(&basis, &density, &grid, config.method);
        xc_energy = exc;

        let exchange_fraction = config.method.exact_exchange_fraction();
        let (k_matrix, exact_exchange_energy) = if exchange_fraction > 0.0 {
            let k = exchange_matrix(&density, &eri, n_basis);
            let energy = -0.25 * exchange_fraction * (&density * &k).trace();
            (k, energy)
        } else {
            (DMatrix::zeros(n_basis, n_basis), 0.0)
        };

        // KS Fock matrix: F = H_core + J + V_XC - 0.5 a K
        let fock = h_core + &j_matrix + &vxc - (0.5 * exchange_fraction) * &k_matrix;

        // Compute Coulomb (Hartree) energy
        j_energy = 0.5 * (&density * &j_matrix).trace();

        // Total electronic energy
        let one_electron_energy = (&density * h_core).trace();
        let e_elec = one_electron_energy + j_energy + xc_energy + exact_exchange_energy;
        let new_total = e_elec + v_nuc;

        // Convergence check
        if iter > 0
            && (new_total - total_energy).abs() < config.energy_threshold
            && density_change < config.density_threshold
        {
            // The last diagonalisation used a DIIS-extrapolated matrix, whose
            // eigenvalues are not those of the converged Fock matrix.
            (final_orbital_energies, c) = diagonalize_fock(&fock, &x);
            if aufbau_defect(&density, &fock, &final_orbital_energies, n_occupied, 2.0)
                < EXCITED_STATE_MARGIN
            {
                total_energy = new_total;
                converged = true;
                break;
            }
            diis.reset();
            density = build_density_matrix(&c, n_occupied);
            density_change = f64::INFINITY;
            total_energy = new_total;
            continue;
        }
        total_energy = new_total;

        // DIIS extrapolation
        diis.add_iteration(&fock, &density, s);
        let fock_diis = diis.extrapolate().unwrap_or(fock);

        (final_orbital_energies, c) = diagonalize_fock(&fock_diis, &x);

        let new_density = build_density_matrix(&c, n_occupied);
        let mixing = density_mixing.clamp(1e-6, 1.0);
        let next = &density * (1.0 - mixing) + new_density * mixing;
        density_change = density_rms_change(&next, &density);
        density = next;
    }

    // Extract HOMO/LUMO
    let homo_ev = if n_occupied > 0 {
        final_orbital_energies[n_occupied - 1] * HARTREE_TO_EV
    } else {
        0.0
    };
    let lumo_ev = if n_occupied < n_basis {
        final_orbital_energies[n_occupied] * HARTREE_TO_EV
    } else {
        0.0
    };

    // Mulliken charges
    let mulliken = mulliken_analysis(
        &density,
        &core.overlap,
        &basis.function_to_atom,
        &system.atomic_numbers,
    );

    let orbital_energies_ev: Vec<f64> = final_orbital_energies
        .iter()
        .map(|e| e * HARTREE_TO_EV)
        .collect();

    Ok(DftResult {
        orbital_energies: final_orbital_energies,
        orbital_energies_ev,
        electronic_energy: total_energy - v_nuc,
        nuclear_repulsion: v_nuc,
        xc_energy,
        coulomb_energy: j_energy,
        total_energy,
        total_energy_ev: total_energy * HARTREE_TO_EV,
        homo_energy: homo_ev,
        lumo_energy: lumo_ev,
        gap: lumo_ev - homo_ev,
        mulliken_charges: mulliken.charges,
        method: format!("{:?}", config.method),
        scf_iterations: iterations,
        converged,
        n_basis,
        n_electrons,
        n_grid_points: grid.n_points,
        n_alpha: n_occupied,
        n_beta: n_occupied,
        unrestricted: false,
        density: flatten_matrix(&density),
        coefficients: flatten_matrix(&c),
        orbital_energies_beta: Vec::new(),
        coefficients_beta: Vec::new(),
    })
}

/// Orbital energy (Hartree) a converged density may lie above the aufbau
/// density of its own Fock matrix before it counts as an excited state.
///
/// Any occupation of self-consistent orbitals has a zero DIIS error, and the
/// extrapolated Fock matrix can order the orbitals differently from the real
/// one; the SCF is then restarted from the aufbau density. The margin admits
/// ground states such as OH ²Π, where the self-repulsion of the occupied π
/// orbital leaves it a few mHa above its empty partner.
const EXCITED_STATE_MARGIN: f64 = 0.02;

/// `tr(PF) − Σ ε` over the occupied orbitals of `F`, for a density with
/// `occupation` electrons per orbital.
fn aufbau_defect(
    density: &DMatrix<f64>,
    fock: &DMatrix<f64>,
    energies: &[f64],
    n_occupied: usize,
    occupation: f64,
) -> f64 {
    density.dot(fock) - occupation * energies[..n_occupied].iter().sum::<f64>()
}

/// Ascending orbital energies and AO coefficients of `F C = S C ε`, with
/// `x = S^{-1/2}`.
fn diagonalize_fock(fock: &DMatrix<f64>, x: &DMatrix<f64>) -> (Vec<f64>, DMatrix<f64>) {
    let eigen = transform_to_orthogonal(fock, x).symmetric_eigen();
    let mut order: Vec<usize> = (0..fock.nrows()).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[a].total_cmp(&eigen.eigenvalues[b]));
    let energies = order.iter().map(|&k| eigen.eigenvalues[k]).collect();
    let sorted = eigen.eigenvectors.select_columns(&order);
    (energies, back_transform(&sorted, x))
}

/// Block-diagonal `2n × 2n` matrix of an alpha and a beta matrix.
fn spin_blocks(alpha: &DMatrix<f64>, beta: &DMatrix<f64>) -> DMatrix<f64> {
    let n = alpha.nrows();
    let mut blocks = DMatrix::zeros(2 * n, 2 * n);
    blocks.view_mut((0, 0), (n, n)).copy_from(alpha);
    blocks.view_mut((n, n), (n, n)).copy_from(beta);
    blocks
}

/// Superposition of atomic densities scaled to `n_electrons`.
///
/// `None` when an ECP removes core electrons: the atomic densities are
/// all-electron.
fn atomic_guess(
    basis: &crate::scf::basis::BasisSet,
    system: &MolecularSystem,
    z_eff: &[f64],
    overlap: &DMatrix<f64>,
    n_electrons: usize,
) -> Option<DMatrix<f64>> {
    let all_electron = z_eff
        .iter()
        .zip(&system.atomic_numbers)
        .all(|(effective, atomic)| *effective == *atomic as f64);
    if !all_electron {
        return None;
    }
    let sad = superposition_of_atomic_densities(basis, &system.atomic_numbers);
    let electrons = electron_count(&sad, overlap);
    (electrons > 1e-12).then(|| sad * (n_electrons as f64 / electrons))
}

fn flatten_matrix(m: &DMatrix<f64>) -> Vec<f64> {
    let n = m.nrows();
    let mut out = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            out.push(m[(i, j)]);
        }
    }
    out
}

pub(super) fn exchange_matrix(
    density: &DMatrix<f64>,
    eri: &TwoElectronIntegrals,
    n: usize,
) -> DMatrix<f64> {
    let mut k = DMatrix::zeros(n, n);
    for mu in 0..n {
        for nu in 0..n {
            let mut value = 0.0;
            for lam in 0..n {
                for sig in 0..n {
                    value += density[(lam, sig)] * eri.get(mu, lam, nu, sig);
                }
            }
            k[(mu, nu)] = value;
        }
    }
    k
}

fn coulomb_matrix(density: &DMatrix<f64>, eri: &TwoElectronIntegrals, n: usize) -> DMatrix<f64> {
    let mut j_matrix = DMatrix::zeros(n, n);
    for mu in 0..n {
        for nu in 0..n {
            let mut j_val = 0.0;
            for lam in 0..n {
                for sig in 0..n {
                    j_val += density[(lam, sig)] * eri.get(mu, nu, lam, sig);
                }
            }
            j_matrix[(mu, nu)] = j_val;
        }
    }
    j_matrix
}

fn solve_uks(
    system: &MolecularSystem,
    config: &DftConfig,
    n_electrons: usize,
    n_unpaired: usize,
    density_mixing: f64,
) -> Result<DftResult, String> {
    if config.method.exact_exchange_fraction() > 0.0 {
        return Err(
            "PBE0 exact exchange is currently implemented for restricted closed-shell systems only"
                .to_string(),
        );
    }
    let n_alpha = (n_electrons + n_unpaired) / 2;
    let n_beta = n_electrons - n_alpha;
    if n_alpha == 0 {
        return Err("UKS needs at least one alpha electron".to_string());
    }
    let basis = super::valence_basis::ks_basis_kind(
        &system.atomic_numbers,
        &system.positions_bohr,
        config.basis,
    )?;
    let n_basis = basis.functions.len();
    let z_eff = super::ecp::effective_charges(&system.atomic_numbers);
    let grid = MolecularGrid::build(
        &system.atomic_numbers,
        &system.positions_bohr,
        config.grid_quality,
    );
    let mut core = CoreMatrices::build_with_charges(&basis, &z_eff, &system.positions_bohr);
    super::ecp::add_local_ecp(&mut core.nuclear, &basis, &system.atomic_numbers);
    core.core_hamiltonian = &core.kinetic + &core.nuclear;
    let v_nuc = nuclear_repulsion_energy_charges(&z_eff, &system.positions_bohr);
    let (x, _) = lowdin_orthogonalization(&core.overlap, 1e-8);
    let eri = TwoElectronIntegrals::compute(&basis);
    // One DIIS for both spins: separate coefficients would combine alpha and
    // beta Fock matrices of different iterations.
    let mut diis = DiisAccelerator::new(config.diis_size);
    let overlap_blocks = spin_blocks(&core.overlap, &core.overlap);

    let (mut e_a, mut c_a) = diagonalize_fock(&core.core_hamiltonian, &x);
    let mut e_b = e_a.clone();
    let mut c_b = c_a.clone();
    // Same guess as the restricted path: the H_core orbitals lead open shells
    // such as NH2 and O2 to excited states.
    let (mut p_a, mut p_b) = match atomic_guess(&basis, system, &z_eff, &core.overlap, n_electrons)
    {
        Some(guess) => {
            let share = |n: usize| &guess * (n as f64 / n_electrons as f64);
            (share(n_alpha), share(n_beta))
        }
        None => (
            build_spin_density(&c_a, n_alpha),
            build_spin_density(&c_b, n_beta),
        ),
    };
    let mixing = density_mixing.clamp(1e-6, 1.0);
    let mut total_energy = 0.0;
    let mut xc_energy = 0.0;
    // Coulomb (Hartree) energy of the converged total density, in Hartree.
    let mut j_energy = 0.0;
    let mut converged = false;
    let mut iterations = 0;
    let mut density_change = f64::INFINITY;

    for iter in 0..config.max_iterations {
        iterations = iter + 1;
        let p_tot = &p_a + &p_b;
        let j_matrix = coulomb_matrix(&p_tot, &eri, n_basis);
        let (vxa, vxb, exc) = build_vxc_uks(&basis, &p_a, &p_b, &grid, config.method);
        xc_energy = exc;
        let fa = &core.core_hamiltonian + &j_matrix + &vxa;
        let fb = &core.core_hamiltonian + &j_matrix + &vxb;
        j_energy = 0.5 * (&p_tot * &j_matrix).trace();
        let e1 = (&p_tot * &core.core_hamiltonian).trace();
        let new_total = e1 + j_energy + xc_energy + v_nuc;
        // Degenerate open shells (the hole of OH) are stationary in any orientation, so
        // the density can jump between them for ever: a density that commutes with its
        // own Fock matrix is converged, whichever orientation comes next.
        diis.add_iteration(
            &spin_blocks(&fa, &fb),
            &spin_blocks(&p_a, &p_b),
            &overlap_blocks,
        );
        let stationary = diis.max_error() < config.density_threshold;
        if iter > 0
            && (new_total - total_energy).abs() < config.energy_threshold
            && (density_change < config.density_threshold || stationary)
        {
            // As in the restricted path: not the DIIS-extrapolated spectrum.
            (e_a, c_a) = diagonalize_fock(&fa, &x);
            (e_b, c_b) = diagonalize_fock(&fb, &x);
            total_energy = new_total;
            if aufbau_defect(&p_a, &fa, &e_a, n_alpha, 1.0)
                + aufbau_defect(&p_b, &fb, &e_b, n_beta, 1.0)
                < EXCITED_STATE_MARGIN
            {
                converged = true;
                break;
            }
            diis.reset();
            p_a = build_spin_density(&c_a, n_alpha);
            p_b = build_spin_density(&c_b, n_beta);
            density_change = f64::INFINITY;
            continue;
        }
        total_energy = new_total;
        let (fa, fb) = match diis.extrapolate() {
            Some(f) => (
                f.view((0, 0), (n_basis, n_basis)).into_owned(),
                f.view((n_basis, n_basis), (n_basis, n_basis)).into_owned(),
            ),
            None => (fa, fb),
        };
        (e_a, c_a) = diagonalize_fock(&fa, &x);
        (e_b, c_b) = diagonalize_fock(&fb, &x);
        let next_a = &p_a * (1.0 - mixing) + build_spin_density(&c_a, n_alpha) * mixing;
        let next_b = &p_b * (1.0 - mixing) + build_spin_density(&c_b, n_beta) * mixing;
        density_change = density_rms_change(&next_a, &p_a).max(density_rms_change(&next_b, &p_b));
        p_a = next_a;
        p_b = next_b;
    }

    let homo = if n_beta > 0 {
        e_a[n_alpha - 1].max(e_b[n_beta - 1])
    } else {
        e_a[n_alpha - 1]
    };
    let lumo_candidates = [
        if n_alpha < n_basis {
            Some(e_a[n_alpha])
        } else {
            None
        },
        if n_beta < n_basis {
            Some(e_b[n_beta])
        } else {
            None
        },
    ];
    let lumo = lumo_candidates
        .into_iter()
        .flatten()
        .fold(f64::INFINITY, f64::min);
    let lumo = if lumo.is_finite() { lumo } else { 0.0 };
    let p_tot = &p_a + &p_b;
    let mulliken = mulliken_analysis(
        &p_tot,
        &core.overlap,
        &basis.function_to_atom,
        &system.atomic_numbers,
    );
    let homo_ev = homo * HARTREE_TO_EV;
    let lumo_ev = lumo * HARTREE_TO_EV;
    Ok(DftResult {
        orbital_energies: e_a.clone(),
        orbital_energies_ev: e_a.iter().map(|e| e * HARTREE_TO_EV).collect(),
        electronic_energy: total_energy - v_nuc,
        nuclear_repulsion: v_nuc,
        xc_energy,
        coulomb_energy: j_energy,
        total_energy,
        total_energy_ev: total_energy * HARTREE_TO_EV,
        homo_energy: homo_ev,
        lumo_energy: lumo_ev,
        gap: lumo_ev - homo_ev,
        mulliken_charges: mulliken.charges,
        method: format!("{:?} UKS", config.method),
        scf_iterations: iterations,
        converged,
        n_basis,
        n_electrons,
        n_grid_points: grid.n_points,
        n_alpha,
        n_beta,
        unrestricted: true,
        density: flatten_matrix(&p_tot),
        coefficients: flatten_matrix(&c_a),
        orbital_energies_beta: e_b.clone(),
        coefficients_beta: flatten_matrix(&c_b),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Coulomb (Hartree) energy must be a real quantity, not the 0.0
    /// placeholder it used to be (audit P2-41).
    #[test]
    fn uks_matches_pyscf_for_open_shells() {
        // PySCF UKS/STO-3G, grid level 6.
        let oh = (vec![8u8, 1], [[0.0; 3], [0.0, 0.0, 0.97]], 2);
        let o2 = (vec![8u8, 8], [[0.0; 3], [0.0, 0.0, 1.21]], 3);
        for ((elements, positions, multiplicity), method, expected) in [
            (&oh, DftMethod::Svwn, -74.073_957_09),
            (&oh, DftMethod::Pbe, -74.572_247_84),
            (&o2, DftMethod::Svwn, -147.194_562_92),
            (&o2, DftMethod::Pbe, -148.138_392_36),
        ] {
            let config = DftConfig {
                method,
                grid_quality: GridQuality::VeryFine,
                multiplicity: *multiplicity,
                ..DftConfig::default()
            };
            let result = solve_ks_dft(elements, positions, &config).unwrap();
            assert!(
                result.converged,
                "{method:?} {elements:?}: {}",
                result.total_energy
            );
            assert!(
                (result.total_energy - expected).abs() < 2e-4,
                "{method:?} {elements:?}: {} vs {expected}",
                result.total_energy
            );
        }
    }

    /// The hole of the OH ²Π state can point anywhere around the bond, and
    /// the molecule anywhere in space, at the same energy.
    #[test]
    fn open_shell_energy_does_not_depend_on_the_orientation() {
        for grid_quality in [GridQuality::Medium, GridQuality::Fine] {
            let config = DftConfig {
                multiplicity: 2,
                grid_quality,
                ..DftConfig::default()
            };
            for degrees in [0.0f64, 30.0, 45.0] {
                let (sin, cos) = degrees.to_radians().sin_cos();
                let hydrogen = [0.98 * cos, 0.98 * sin, 0.0];
                let result = solve_ks_dft(&[8, 1], &[[0.0; 3], hydrogen], &config).unwrap();
                assert!(result.converged);
                assert!(
                    (result.total_energy + 74.075_575).abs() < 1e-4,
                    "{grid_quality:?} {degrees}: {}",
                    result.total_energy
                );
            }
        }
    }

    #[test]
    fn impossible_multiplicities_are_rejected() {
        let run = |multiplicity| {
            let config = DftConfig {
                multiplicity,
                ..DftConfig::default()
            };
            solve_ks_dft(&[1, 1], &[[0.0; 3], [0.0, 0.0, 0.74]], &config)
        };
        assert!(run(2).unwrap_err().contains("impossible"));
        assert!(run(5).unwrap_err().contains("impossible"));
        assert_eq!(run(3).unwrap().n_alpha, 2);
    }

    #[test]
    fn test_coulomb_energy_is_reported() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]];
        let config = DftConfig::default();
        let r = solve_ks_dft(&elements, &positions, &config).expect("KS-DFT");
        assert!(
            r.coulomb_energy.is_finite(),
            "coulomb energy is not finite: {}",
            r.coulomb_energy
        );
        assert!(
            r.coulomb_energy > 0.0,
            "coulomb energy should be positive for a bound system: {}",
            r.coulomb_energy
        );
    }

    #[test]
    fn dft_config_default_is_svwn() {
        let config = DftConfig::default();
        assert_eq!(config.method, DftMethod::Svwn);
    }

    #[test]
    fn dft_h2_svwn_converges() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let config = DftConfig {
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 100,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&elements, &positions, &config).unwrap();
        assert!(result.converged, "H2 SVWN should converge");
        assert!(result.total_energy < 0.0, "total energy should be negative");
        assert!(result.n_electrons == 2);
        assert!(result.n_basis >= 2);
    }

    #[test]
    fn dft_lih_uses_a_valence_basis() {
        let elements = [3u8, 1];
        let positions = [[0.0, 0.0, 0.0], [1.60, 0.0, 0.0]];
        let config = DftConfig {
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 40,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&elements, &positions, &config).unwrap();
        assert!(result.n_basis > 2, "Li must not collapse to a single 1s");
        assert!(result.total_energy.is_finite());
        assert_eq!(result.n_electrons, 4);
    }

    #[test]
    fn dft_h2_has_homo_lumo_gap() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let config = DftConfig {
            grid_quality: super::super::grid::GridQuality::Coarse,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&elements, &positions, &config).unwrap();
        assert!(result.gap > 0.0, "HOMO-LUMO gap should be positive");
        assert!(result.homo_energy < result.lumo_energy);
    }

    #[test]
    fn dft_result_mulliken_charges_sum_to_zero() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let config = DftConfig {
            grid_quality: super::super::grid::GridQuality::Coarse,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&elements, &positions, &config).unwrap();
        let charge_sum: f64 = result.mulliken_charges.iter().sum();
        assert!(
            charge_sum.abs() < 0.1,
            "Mulliken charges should approximately sum to 0 for neutral H2, got {charge_sum}"
        );
    }

    #[test]
    fn dft_zn_atom_uses_d_shell_coulomb() {
        let elements = [30u8];
        let positions = [[0.0, 0.0, 0.0]];
        let config = DftConfig {
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 40,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&elements, &positions, &config).unwrap();
        assert!(
            result.n_basis >= 19,
            "Zn all-electron minimal basis includes 3d (got {})",
            result.n_basis
        );
        assert_eq!(result.n_electrons, 30);
        assert!(result.total_energy.is_finite() && result.total_energy < 0.0);
        assert!(result.nuclear_repulsion.abs() < 1e-12);
    }

    #[test]
    fn uks_hydrogen_atom_doublet() {
        let config = DftConfig {
            multiplicity: 2,
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 30,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&[1u8], &[[0.0, 0.0, 0.0]], &config).unwrap();
        assert!(result.unrestricted);
        assert_eq!(result.n_alpha, 1);
        assert_eq!(result.n_beta, 0);
        assert_eq!(result.n_electrons, 1);
        assert!(result.total_energy.is_finite() && result.total_energy < 0.0);
    }

    #[test]
    fn ecp_hbr_does_not_reject_bromine() {
        let config = DftConfig {
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 20,
            ..DftConfig::default()
        };
        let result =
            solve_ks_dft(&[35u8, 1], &[[0.0, 0.0, 0.0], [1.41, 0.0, 0.0]], &config).unwrap();
        assert!(result.n_electrons < 36, "Br core electrons must be removed");
        assert!(result.n_basis > 2);
        assert!(result.total_energy.is_finite());
    }

    #[cfg(feature = "alpha-dft-hybrid")]
    #[test]
    fn pbe0_restricted_closed_shell_converges() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
        let config = DftConfig {
            method: DftMethod::Pbe0,
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 50,
            ..DftConfig::default()
        };
        let result = solve_ks_dft(&elements, &positions, &config).unwrap();
        assert!(result.converged);
        assert!(result.total_energy.is_finite() && result.total_energy < 0.0);
        assert_eq!(result.n_electrons, 10);
    }

    #[test]
    fn invalid_atomic_numbers_are_rejected_before_the_scf() {
        let positions = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0], [-0.24, 0.93, 0.0]];
        for elements in [[0u8, 1, 1], [119u8, 1, 1]] {
            let error = solve_ks_dft(&elements, &positions, &DftConfig::default()).unwrap_err();
            assert!(error.contains("invalid atomic number"), "{error}");
        }
    }

    #[test]
    fn split_valence_h2_has_more_aos_than_sto3g() {
        let config = DftConfig {
            basis: super::super::valence_basis::DftBasisKind::SplitValence,
            grid_quality: super::super::grid::GridQuality::Coarse,
            max_iterations: 30,
            ..DftConfig::default()
        };
        let result =
            solve_ks_dft(&[1u8, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]], &config).unwrap();
        assert_eq!(result.n_basis, 4);
        assert!(result.total_energy.is_finite() && result.total_energy < 0.0);
    }
}
