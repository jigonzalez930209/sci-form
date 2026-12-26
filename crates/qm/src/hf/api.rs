//! Public API for HF-3c composite method.
//!
//! Ties together: SCF (Hartree-Fock) + D3 + gCP + SRB corrections,
//! plus optional CIS excited-state calculation for UV-Vis spectroscopy.

use super::basis::{build_basis, Hf3cBasis, ANG_TO_BOHR};
use super::cis::{compute_cis_with_ao_dipoles, CisResult};
use super::d3::compute_d3_energy;
use super::fock::nuclear_repulsion;
use super::gcp::compute_gcp;
use super::integrals::compute_eris;
use super::nuclear::compute_nuclear_matrix;
use super::overlap_kin::{compute_kinetic_matrix, compute_overlap_matrix};
use super::scf::{solve_scf, ScfConfig};
use super::srb::compute_srb;
use crate::error::SciFormError;
use serde::{Deserialize, Serialize};

/// Configuration for HF-3c calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HfConfig {
    /// Maximum SCF iterations.
    pub max_scf_iter: usize,
    /// DIIS subspace size.
    pub diis_size: usize,
    /// Number of CIS excited states to compute (0 = skip CIS).
    pub n_cis_states: usize,
    /// Include empirical corrections (D3, gCP, SRB).
    pub corrections: bool,
}

impl Default for HfConfig {
    fn default() -> Self {
        HfConfig {
            max_scf_iter: 300,
            diis_size: 6,
            n_cis_states: 5,
            corrections: true,
        }
    }
}

impl HfConfig {
    /// Validate the SCF/CIS configuration before integral work starts.
    ///
    /// `max_scf_iter = 0` skipped the SCF loop entirely and returned the
    /// superposition energy with `converged = false`; that is not a useful
    /// HF-3c result, so it is rejected.
    pub fn validate(&self) -> Result<(), SciFormError> {
        if self.max_scf_iter == 0 {
            return Err(SciFormError::validation("max_scf_iter must be >= 1"));
        }
        Ok(())
    }
}

/// Result of an HF-3c calculation.
///
/// Energy breakdown: `energy = hf_energy + d3_energy + gcp_energy + srb_energy`
/// where `hf_energy = electronic + nuclear_repulsion`.
///
/// **All energies in this struct are in Hartree.** The orbital energies are
/// the eigenvalues of the Hartree-based Fock matrix and are therefore *not*
/// converted to eV; multiply by 27.211386 to obtain eV. The CIS block
/// carries both units itself (`Excitation::energy` in Hartree and
/// `Excitation::energy_ev` in eV).
fn default_energy_unit_hartree() -> String {
    "Hartree".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Hf3cResult {
    /// Energy unit for all orbital and total energy fields (`"Hartree"`).
    #[serde(default = "default_energy_unit_hartree")]
    pub energy_unit: String,
    /// Total HF-3c energy (Hartree).
    pub energy: f64,
    /// Pure HF energy (Hartree): electronic energy plus nuclear repulsion.
    pub hf_energy: f64,
    /// Nuclear repulsion energy (Hartree).
    pub nuclear_repulsion: f64,
    /// D3 dispersion correction energy (Hartree, negative).
    pub d3_energy: f64,
    /// gCP BSSE correction energy (Hartree).
    pub gcp_energy: f64,
    /// SRB short-range correction energy (Hartree).
    pub srb_energy: f64,
    /// Orbital energies (sorted ascending, Hartree).
    pub orbital_energies: Vec<f64>,
    /// Number of SCF iterations.
    pub scf_iterations: usize,
    /// Whether SCF converged.
    pub converged: bool,
    /// CIS excitation results (if requested).
    pub cis: Option<CisResult>,
    /// Number of basis functions.
    pub n_basis: usize,
    /// Number of electrons.
    pub n_electrons: usize,
    /// HOMO energy (Hartree).
    pub homo_energy: f64,
    /// LUMO energy (Hartree), if available.
    pub lumo_energy: Option<f64>,
    /// HOMO–LUMO gap (Hartree).
    pub gap: f64,
    /// Mulliken charges per atom, in units of `e`.
    pub mulliken_charges: Vec<f64>,
}

impl Hf3cResult {
    /// Return total HF-3c energy as a typed [`crate::units::Energy`] (converted from Hartree).
    pub fn energy(&self) -> crate::units::Energy {
        crate::units::Energy::from_hartree(self.energy)
    }
}

/// Atomic numbers for which this HF-3c backend has an STO-3G basis.
///
/// The list is the single source of truth for both the HF-3c and CISD entry
/// points; elements outside it are rejected before any integral work starts.
pub fn hf3c_supports_element(z: u8) -> bool {
    matches!(z, 1 | 6 | 7 | 8 | 9 | 15 | 16 | 17)
}

/// Run a complete HF-3c calculation.
///
/// `positions` are Cartesian coordinates in Ångström and `elements` the
/// atomic numbers. All energies in the returned [`Hf3cResult`] are in
/// Hartree.
///
/// # Errors
///
/// Returns `Err` for an invalid geometry, `max_scf_iter = 0`, an element
/// without an STO-3G basis in this backend, an odd electron count (the SCF is
/// closed-shell) or a non-finite SCF/CIS result. Use `compute_rohf` or
/// `compute_uhf` for open-shell systems.
pub fn solve_hf3c(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &HfConfig,
) -> Result<Hf3cResult, String> {
    solve_hf3c_with_basis(elements, positions, config, Hf3cBasis::Sto3g)
}

/// [`solve_hf3c`] with an explicit basis: [`Hf3cBasis::Sto3g`] (what
/// [`solve_hf3c`] uses) or [`Hf3cBasis::Minix`], the basis of the published
/// HF-3c method (Sure and Grimme 2013).
///
/// The D3 and SRB corrections are parameterised for MINIX and the gCP
/// parameters are the HF/MINIX set; the MINIX energies are therefore the
/// ones closest to the published method. d functions of P, S and Cl are
/// Cartesian (6 per shell).
///
/// # Errors
///
/// As [`solve_hf3c`].
pub fn solve_hf3c_with_basis(
    elements: &[u8],
    positions: &[[f64; 3]],
    config: &HfConfig,
    basis_kind: Hf3cBasis,
) -> Result<Hf3cResult, String> {
    config.validate().map_err(|error| error.to_string())?;
    crate::validation::validate_molecular_geometry(elements, positions)?;
    for &element in elements {
        if !hf3c_supports_element(element) {
            return Err(format!(
                "HF-3c supports H, C, N, O, F, P, S and Cl; element Z={element} has no STO-3G basis in this backend"
            ));
        }
    }

    // Count electrons before any integral work: the backend is closed-shell.
    let n_electrons: usize = elements.iter().map(|&z| z as usize).sum();
    if !n_electrons.is_multiple_of(2) {
        return Err(format!(
            "unsupported open-shell electron count {n_electrons}: the HF-3c backend is closed-shell; use compute_rohf or compute_uhf for radicals"
        ));
    }

    // Convert positions to Bohr
    let pos_bohr: Vec<[f64; 3]> = positions
        .iter()
        .map(|p| [p[0] * ANG_TO_BOHR, p[1] * ANG_TO_BOHR, p[2] * ANG_TO_BOHR])
        .collect();

    // Build basis set
    let basis = build_basis(basis_kind, elements, positions);
    let n_basis = basis.n_basis();

    // One-electron integrals
    let s_mat = compute_overlap_matrix(&basis);
    let t_mat = compute_kinetic_matrix(&basis);
    let v_mat = compute_nuclear_matrix(&basis, elements, &pos_bohr);
    let h_core = &t_mat + &v_mat;

    // Two-electron integrals: attempt GPU only for sufficiently large s-only
    // bases so we never duplicate CPU work or pay adapter overhead on small
    // or p-containing molecules.
    #[cfg(feature = "experimental-gpu")]
    let (eris, gpu_eris_full) = {
        let all_s_shells = basis
            .shells
            .iter()
            .all(|s| matches!(s.shell_type, super::basis::ShellType::S));
        let n4 = (n_basis as u64)
            .saturating_mul(n_basis as u64)
            .saturating_mul(n_basis as u64)
            .saturating_mul(n_basis as u64);
        let mem_bytes_f64 = n4.saturating_mul(8);
        let max_mem: u64 = 512 * 1024 * 1024; // 512 MB

        let gpu_res = if n_basis >= 16 && all_s_shells && mem_bytes_f64 <= max_mem {
            let ctx = crate::gpu::context::GpuContext::shared();
            if ctx.is_gpu_available() {
                let scf_basis = super::basis::to_scf_basis(&basis);
                crate::gpu::two_electron_gpu::compute_eris_gpu(ctx, &scf_basis).ok()
            } else {
                None
            }
        } else {
            None
        };

        if let Some(gpu_eris) = gpu_res {
            let nn = n_basis * (n_basis + 1) / 2;
            let mut packed = vec![0.0f64; nn * (nn + 1) / 2];
            let mut full = Vec::with_capacity(n_basis * n_basis * n_basis * n_basis);
            let pair = |a: usize, b: usize| -> usize {
                let (hi, lo) = if a >= b { (a, b) } else { (b, a) };
                hi * (hi + 1) / 2 + lo
            };
            for mu in 0..n_basis {
                for nu in 0..n_basis {
                    let p = pair(mu, nu);
                    for lam in 0..n_basis {
                        for sig in 0..n_basis {
                            let val = gpu_eris.get(mu, nu, lam, sig);
                            full.push(val);
                            let q = pair(lam, sig);
                            let idx = if p >= q {
                                p * (p + 1) / 2 + q
                            } else {
                                q * (q + 1) / 2 + p
                            };
                            packed[idx] = val;
                        }
                    }
                }
            }
            (packed, Some(full))
        } else {
            (compute_eris(&basis), None)
        }
    };

    #[cfg(not(feature = "experimental-gpu"))]
    let (eris, gpu_eris_full): (Vec<f64>, Option<Vec<f64>>) = (compute_eris(&basis), None);

    // SCF
    let scf_config = ScfConfig {
        max_iter: config.max_scf_iter,
        diis_size: config.diis_size,
        ..ScfConfig::default()
    };
    let scf_result = solve_scf(
        &h_core,
        &s_mat,
        &eris,
        gpu_eris_full.as_deref(),
        n_electrons,
        &scf_config,
    );

    // Nuclear repulsion
    let e_nuc = nuclear_repulsion(elements, &pos_bohr);

    // Empirical corrections
    let (d3_e, gcp_e, srb_e) = if config.corrections {
        (
            compute_d3_energy(elements, &pos_bohr).energy,
            compute_gcp(elements, &pos_bohr),
            compute_srb(elements, &pos_bohr),
        )
    } else {
        (0.0, 0.0, 0.0)
    };

    let total = scf_result.energy + e_nuc + d3_e + gcp_e + srb_e;

    // CIS excited states
    let cis = if config.n_cis_states > 0 && scf_result.converged {
        let n_occ = n_electrons / 2;
        let dipoles = crate::scf::dipole_matrix::dipole_matrices(
            &super::basis::to_scf_basis(&basis),
            [0.0; 3],
        );
        Some(compute_cis_with_ao_dipoles(
            &scf_result.orbital_energies,
            &scf_result.coefficients,
            &eris,
            n_basis,
            n_occ,
            config.n_cis_states,
            &dipoles,
        ))
    } else {
        None
    };

    // Extract HOMO/LUMO from orbital energies
    let n_occ = n_electrons / 2;
    let homo_energy = if n_occ > 0 && n_occ <= scf_result.orbital_energies.len() {
        scf_result.orbital_energies[n_occ - 1]
    } else {
        0.0
    };
    let lumo_energy = if n_occ < scf_result.orbital_energies.len() {
        Some(scf_result.orbital_energies[n_occ])
    } else {
        None
    };
    let gap = lumo_energy.map_or(0.0, |l| l - homo_energy);

    // Mulliken charges from converged density
    let mulliken_charges = if scf_result.converged {
        let ps = &scf_result.density * &s_mat;
        let ao_to_atom = super::basis::ao_to_atom_map(&basis);
        let mut charges = vec![0.0_f64; elements.len()];
        for mu in 0..n_basis {
            charges[ao_to_atom[mu]] += ps[(mu, mu)];
        }
        charges
            .iter()
            .enumerate()
            .map(|(i, &pop)| elements[i] as f64 - pop)
            .collect()
    } else {
        vec![0.0; elements.len()]
    };

    let result = Hf3cResult {
        energy_unit: default_energy_unit_hartree(),
        energy: total,
        hf_energy: scf_result.energy + e_nuc,
        nuclear_repulsion: e_nuc,
        d3_energy: d3_e,
        gcp_energy: gcp_e,
        srb_energy: srb_e,
        orbital_energies: scf_result.orbital_energies,
        scf_iterations: scf_result.iterations,
        converged: scf_result.converged,
        cis,
        n_basis,
        n_electrons,
        homo_energy,
        lumo_energy,
        gap,
        mulliken_charges,
    };
    if !hf3c_result_is_finite(&result) {
        return Err("HF-3c produced a non-finite result".to_string());
    }
    Ok(result)
}

fn hf3c_result_is_finite(result: &Hf3cResult) -> bool {
    let finite_optional = |value: Option<f64>| value.is_none_or(f64::is_finite);
    let cis_finite = result.cis.as_ref().is_none_or(|cis| {
        cis.error.is_some()
            || cis.excitations.iter().all(|excitation| {
                excitation.energy.is_finite()
                    && excitation.energy_ev.is_finite()
                    && excitation.wavelength_nm.is_finite()
                    && excitation.oscillator_strength.is_finite()
            })
    });
    result.energy.is_finite()
        && result.hf_energy.is_finite()
        && result.nuclear_repulsion.is_finite()
        && result.d3_energy.is_finite()
        && result.gcp_energy.is_finite()
        && result.srb_energy.is_finite()
        && result
            .orbital_energies
            .iter()
            .all(|value| value.is_finite())
        && result.homo_energy.is_finite()
        && finite_optional(result.lumo_energy)
        && result.gap.is_finite()
        && result
            .mulliken_charges
            .iter()
            .all(|value| value.is_finite())
        && cis_finite
}

/// Batch-process multiple HF-3c calculations in parallel.
#[cfg(feature = "parallel")]
pub fn solve_hf3c_batch(
    molecules: &[(&[u8], &[[f64; 3]])],
    config: &HfConfig,
) -> Vec<Result<Hf3cResult, String>> {
    use rayon::prelude::*;
    molecules
        .par_iter()
        .map(|(els, pos)| solve_hf3c(els, pos, config))
        .collect()
}

/// Batch-process multiple HF-3c calculations sequentially.
#[cfg(not(feature = "parallel"))]
pub fn solve_hf3c_batch(
    molecules: &[(&[u8], &[[f64; 3]])],
    config: &HfConfig,
) -> Vec<Result<Hf3cResult, String>> {
    molecules
        .iter()
        .map(|(els, pos)| solve_hf3c(els, pos, config))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::super::basis::build_sto3g_basis;
    use super::*;

    #[test]
    fn test_default_hf3c_iteration_budget() {
        assert_eq!(HfConfig::default().max_scf_iter, 300);
    }

    #[test]
    fn test_h2_hf3c() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]];
        let config = HfConfig {
            n_cis_states: 0,
            ..Default::default()
        };
        let result = solve_hf3c(&elements, &positions, &config).unwrap();
        assert!(result.energy.is_finite(), "Energy should be finite");
        assert!(result.energy < 0.0, "H2 total energy should be negative");
    }

    #[test]
    fn test_water_hf3c() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.117],
            [0.0, 0.757, -0.469],
            [0.0, -0.757, -0.469],
        ];
        let result = solve_hf3c(&elements, &positions, &HfConfig::default()).unwrap();
        assert!(result.energy.is_finite());
        assert!(result.orbital_energies.len() == 7); // 7 basis functions
    }
    #[test]
    fn hf3c_validates_config_and_open_shell_electrons() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.117],
            [0.0, 0.757, -0.469],
            [0.0, -0.757, -0.469],
        ];
        let error = solve_hf3c(
            &elements,
            &positions,
            &HfConfig {
                max_scf_iter: 0,
                ..HfConfig::default()
            },
        )
        .unwrap_err();
        assert!(error.contains("max_scf_iter"), "{error}");

        let radical = [6u8, 1, 1, 1];
        let radical_positions = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [-0.5, 0.8, 0.0],
            [-0.5, -0.8, 0.0],
        ];
        let error = solve_hf3c(&radical, &radical_positions, &HfConfig::default()).unwrap_err();
        assert!(error.contains("open-shell"), "{error}");
        assert!(error.contains("compute_rohf"), "{error}");

        let error = solve_hf3c(&[2], &[[0.0, 0.0, 0.0]], &HfConfig::default()).unwrap_err();
        assert!(error.contains("no STO-3G basis"), "{error}");
    }

    #[test]
    fn water_hf3c_decomposes_into_measured_terms() {
        let elements = [8u8, 1, 1];
        let positions = [
            [-0.005_703_079_979_866_743, 0.385_158_717_632_293_7, 0.0],
            [-0.796_077_966_690_063_5, -0.194_674_998_521_804_8, 0.0],
            [0.801_780_998_706_817_6, -0.190_483_704_209_327_7, 0.0],
        ];
        let result = solve_hf3c(&elements, &positions, &HfConfig::default()).unwrap();
        assert!(result.converged);
        assert_eq!(result.scf_iterations, 10);
        assert_eq!(result.n_basis, 7);
        assert_eq!(result.n_electrons, 10);
        assert!(
            (result.energy + 74.969_691_390_7).abs() < 1e-8,
            "{}",
            result.energy
        );
        assert!((result.hf_energy + 74.962_932_244_494_88).abs() < 1e-10);
        assert!((result.d3_energy + 0.002_631_775_965_585_121_7).abs() < 1e-12);
        assert!((result.gcp_energy - 0.027_330_522_7).abs() < 1e-9);
        assert!((result.srb_energy + 0.031_457_893_1).abs() < 1e-9);
        let decomposition =
            result.hf_energy + result.d3_energy + result.gcp_energy + result.srb_energy;
        assert!((result.energy - decomposition).abs() < 1e-12);
        assert!(result
            .cis
            .as_ref()
            .is_some_and(|cis| !cis.excitations.is_empty()));
    }

    #[test]
    fn oscillator_strengths_match_pyscf_and_ignore_the_origin() {
        let elements = [8u8, 1, 1];
        // PySCF TDA/STO-3G on this geometry.
        let expected = [
            0.003_548_210,
            0.0,
            0.077_169_319,
            0.060_090_517,
            1.167_015_31,
        ];
        for shift in [0.0, 25.0] {
            let positions = [
                [0.0, 0.0, 0.117],
                [0.0, 0.757, -0.469],
                [0.0, -0.757, -0.469],
            ]
            .map(|p: [f64; 3]| p.map(|x| x + shift));
            let result = solve_hf3c(&elements, &positions, &HfConfig::default()).unwrap();
            let states = result.cis.unwrap().excitations;
            for (state, f) in states.iter().zip(expected) {
                assert!(
                    (state.oscillator_strength - f).abs() < 1e-5,
                    "{} vs {f}",
                    state.oscillator_strength
                );
            }
        }
    }

    #[test]
    fn monopole_oscillator_strengths_ignore_the_origin() {
        let strengths = |shift: f64| -> Vec<f64> {
            let elements = [8u8, 1, 1];
            let positions = [
                [0.0, 0.0, 0.117],
                [0.0, 0.757, -0.469],
                [0.0, -0.757, -0.469],
            ]
            .map(|p: [f64; 3]| p.map(|x| x + shift));
            let basis = build_sto3g_basis(&elements, &positions);
            let bohr = positions.map(|p| p.map(|x| x * ANG_TO_BOHR));
            let h =
                compute_kinetic_matrix(&basis) + compute_nuclear_matrix(&basis, &elements, &bohr);
            let s = compute_overlap_matrix(&basis);
            let eris = compute_eris(&basis);
            let scf = solve_scf(&h, &s, &eris, None, 10, &ScfConfig::default());
            super::super::cis::compute_cis_with_dipole(
                &scf.orbital_energies,
                &scf.coefficients,
                &eris,
                7,
                5,
                5,
                Some(&bohr),
                Some(&super::super::basis::ao_to_atom_map(&basis)),
            )
            .excitations
            .iter()
            .map(|e| e.oscillator_strength)
            .collect()
        };
        for (a, b) in strengths(0.0).iter().zip(strengths(25.0)) {
            assert!((a - b).abs() < 1e-6, "{a} vs {b}");
        }
    }

    #[test]
    fn cisd_h2_strengths_match_full_ci() {
        // PySCF FCI/STO-3G: triplet (dark), singlet (bright), double (dark).
        let result = compute_cisd_from_geometry(&[1, 1], &[[0.0; 3], [0.0, 0.0, 0.74]], 3).unwrap();
        let expected = [
            (0.606_510_48, 0.0),
            (0.968_931_4, 0.868_501_02),
            (1.620_426_51, 0.0),
        ];
        for (state, (energy, f)) in result.cisd.excitations.iter().zip(expected) {
            assert!((state.energy - energy).abs() < 1e-5, "{}", state.energy);
            assert!(
                (state.oscillator_strength - f).abs() < 1e-5,
                "{}",
                state.oscillator_strength
            );
        }
    }

    #[test]
    fn level_shift_does_not_move_the_scf_solution() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.117],
            [0.0, 0.757, -0.469],
            [0.0, -0.757, -0.469],
        ];
        let basis = build_sto3g_basis(&elements, &positions);
        let bohr = positions.map(|p| p.map(|x| x * ANG_TO_BOHR));
        let h = compute_kinetic_matrix(&basis) + compute_nuclear_matrix(&basis, &elements, &bohr);
        let s = compute_overlap_matrix(&basis);
        let eris = compute_eris(&basis);
        let run = |level_shift| {
            let config = ScfConfig {
                level_shift,
                ..ScfConfig::default()
            };
            solve_scf(&h, &s, &eris, None, 10, &config)
        };
        let (plain, shifted) = (run(0.0), run(0.3));
        assert!(shifted.converged);
        assert!((plain.energy - shifted.energy).abs() < 1e-8);
        for (a, b) in plain.orbital_energies.iter().zip(&shifted.orbital_energies) {
            assert!((a - b).abs() < 1e-5, "{a} vs {b}");
        }
    }

    #[test]
    fn hf3c_rejects_elements_without_a_basis() {
        let error = solve_hf3c(&[26], &[[0.0, 0.0, 0.0]], &HfConfig::default()).unwrap_err();
        assert!(error.contains("no STO-3G basis"), "{error}");
        let error = solve_hf3c(&[119], &[[0.0, 0.0, 0.0]], &HfConfig::default()).unwrap_err();
        assert!(error.contains("Z=119"), "{error}");
    }

    #[test]
    fn cisd_from_water_geometry_reports_a_reference_and_states() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let result = compute_cisd_from_geometry(&elements, &positions, 2).unwrap();
        assert!(result.scf_converged);
        assert!(
            (result.scf_energy + 74.963).abs() < 0.01,
            "{}",
            result.scf_energy
        );
        assert_eq!(result.n_basis, 7);
        assert_eq!(result.n_occupied, 5);
        assert_eq!(result.cisd.excitations.len(), 2);
        assert!(result.cisd.correlation_energy < 0.0);
        assert!(result.cisd.excitations[0].energy > 0.0);
        // HOMO (spatial 4) -> LUMO (spatial 5), in (occupied, virtual) order.
        assert_eq!(result.cisd.excitations[0].dominant_transition, vec![(4, 5)]);
    }

    #[test]
    fn cisd_of_formamide_matches_pyscf() {
        // 7309 determinants; PySCF 2.15.1 ci.cisd.CISD, STO-3G
        let result = compute_cisd_from_geometry(
            &[6, 8, 7, 1, 1, 1],
            &[
                [0.0, 0.0, 0.0],
                [1.219, 0.0, 0.0],
                [-0.771, 1.112, 0.0],
                [-0.493, -0.989, 0.0],
                [-0.342, 2.017, 0.0],
                [-1.770, 1.036, 0.0],
            ],
            2,
        )
        .unwrap()
        .cisd;
        assert_eq!(
            (result.n_csfs, result.approximation.as_str()),
            (7309, "full")
        );
        assert!((result.correlation_energy + 0.1754864574).abs() < 1e-7);
    }

    #[test]
    fn cisd_rejects_zero_states_open_shells_and_missing_bases() {
        let water = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let zero = compute_cisd_from_geometry(&[8, 1, 1], &water, 0).unwrap_err();
        assert!(zero.contains("n_states"), "{zero}");

        let radical = compute_cisd_from_geometry(
            &[6, 1, 1, 1],
            &[
                [0.0, 0.0, 0.0],
                [1.09, 0.0, 0.0],
                [-0.36, 1.03, 0.0],
                [-0.36, -0.52, 0.89],
            ],
            1,
        )
        .unwrap_err();
        assert!(radical.contains("closed-shell"), "{radical}");

        let unsupported = compute_cisd_from_geometry(&[12], &[[0.0, 0.0, 0.0]], 1).unwrap_err();
        assert!(unsupported.contains("STO-3G basis"), "{unsupported}");
        let helium = compute_cisd_from_geometry(&[2], &[[0.0, 0.0, 0.0]], 1).unwrap_err();
        assert!(helium.contains("no STO-3G basis"), "{helium}");
    }
}

/// CISD result together with the RHF/STO-3G reference it was built from.
#[derive(Debug)]
pub struct CisdGeometryResult {
    /// CISD result relative to the CI ground state.
    pub cisd: super::CisdResult,
    /// Total RHF/STO-3G reference energy in Hartree.
    pub scf_energy: f64,
    /// Whether the reference SCF converged.
    pub scf_converged: bool,
    /// Number of basis functions in the reference.
    pub n_basis: usize,
    /// Number of doubly occupied reference orbitals.
    pub n_occupied: usize,
}

/// Run STO-3G RHF and then CISD from a geometry.
///
/// This is the shared entry point behind the CLI, Python and WASM `cisd`
/// surfaces. It validates the closed-shell reference, the basis availability
/// and the requested number of states before running the SCF, so unsupported
/// elements or open-shell radicals return an error instead of panicking or
/// silently dropping an electron.
pub fn compute_cisd_from_geometry(
    elements: &[u8],
    positions: &[[f64; 3]],
    n_states: usize,
) -> Result<CisdGeometryResult, String> {
    crate::validation::validate_molecular_geometry(elements, positions)?;
    for &element in elements {
        if !hf3c_supports_element(element) {
            return Err(format!(
                "CISD supports H, C, N, O, F, P, S and Cl; element Z={element} has no STO-3G basis in this backend"
            ));
        }
    }
    if n_states == 0 {
        return Err("n_states must be >= 1".to_string());
    }
    let system = crate::scf::types::MolecularSystem::from_angstrom(elements, positions, 0, 1);
    let basis = crate::scf::basis::BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
    let n_basis = basis.n_basis;
    let n_electrons: usize = elements.iter().map(|&element| element as usize).sum();
    if n_basis == 0 || n_basis < n_electrons / 2 {
        return Err(format!(
            "STO-3G basis is not available for this composition (n_basis={n_basis}, electrons={n_electrons})"
        ));
    }
    if !n_electrons.is_multiple_of(2) {
        return Err(format!(
            "CISD requires a closed-shell even electron count (got {n_electrons}); odd-electron radicals need ROHF/UHF"
        ));
    }
    let scf_config = crate::scf::scf_loop::ScfConfig::default();
    let scf = crate::scf::scf_loop::run_scf(&system, &scf_config);
    if !scf.converged {
        return Err(
            "RHF/STO-3G SCF did not converge; CISD requires a converged reference".to_string(),
        );
    }
    let engine = crate::scf::two_electron::TwoElectronIntegrals::compute(&basis);
    let n_pair = n_basis * (n_basis + 1) / 2;
    let mut eris = vec![0.0f64; n_pair * (n_pair + 1) / 2];
    for i in 0..n_basis {
        for j in 0..n_basis {
            for k in 0..n_basis {
                for l in 0..n_basis {
                    eris[super::integrals::eri_index(i, j, k, l, n_basis)] = engine.get(i, j, k, l);
                }
            }
        }
    }
    let n_occupied = n_electrons / 2;
    Ok(CisdGeometryResult {
        cisd: super::cisd::compute_cisd_with_ao_dipoles(
            &scf.orbital_energies,
            &scf.mo_coefficients,
            &eris,
            n_basis,
            n_occupied,
            n_states,
            &crate::scf::dipole_matrix::dipole_matrices(&basis, [0.0; 3]),
        ),
        scf_energy: scf.total_energy,
        scf_converged: scf.converged,
        n_basis,
        n_occupied,
    })
}
