//! PM3 NDDO solver: builds Fock matrix, runs SCF, returns energies.
//!
//! Implements the core PM3/NDDO workflow:
//! 1. Build minimal basis (s for H, s+p for heavy atoms)
//! 2. Compute analytic Slater overlap integrals
//! 3. Build core Hamiltonian from one-center and resonance integrals
//! 4. Run restricted Hartree-Fock SCF with NDDO two-electron integrals
//! 5. Return orbital energies, total energy, heat of formation

use super::params::{count_pm3_electrons, get_pm3_params, num_pm3_basis_functions};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// PM3 calculation result.
fn default_energy_unit_ev() -> String {
    "eV".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Pm3Result {
    /// Energy unit for orbital and total energy fields (`"eV"`). `heat_of_formation` is in kcal/mol.
    #[serde(default = "default_energy_unit_ev")]
    pub energy_unit: String,
    /// Orbital energies (eV), sorted ascending.
    pub orbital_energies: Vec<f64>,
    /// Electronic energy (eV).
    pub electronic_energy: f64,
    /// Nuclear repulsion energy (eV).
    pub nuclear_repulsion: f64,
    /// Total energy (eV) = electronic + nuclear.
    pub total_energy: f64,
    /// Heat of formation estimate (kcal/mol).
    pub heat_of_formation: f64,
    /// Number of basis functions.
    pub n_basis: usize,
    /// Number of electrons.
    pub n_electrons: usize,
    /// HOMO energy (eV).
    pub homo_energy: f64,
    /// LUMO energy (eV).
    pub lumo_energy: f64,
    /// HOMO-LUMO gap (eV).
    pub gap: f64,
    /// Mulliken charges from PM3 density.
    pub mulliken_charges: Vec<f64>,
    /// Number of SCF iterations to convergence.
    pub scf_iterations: usize,
    /// Whether SCF converged.
    pub converged: bool,
    /// Provenance notes: which solver produced this result and why a
    /// fallback was taken.
    ///
    /// Before v1.0 the failure of the faithful (MOPAC-parity) solver was
    /// swallowed and the legacy NDDO path was used silently, so the caller
    /// could not tell which method produced the number (blocker A-H2).
    #[serde(default)]
    pub notes: Vec<String>,
}

impl Pm3Result {
    /// Return total energy as a typed [`crate::units::Energy`] (eV).
    pub fn energy(&self) -> crate::units::Energy {
        crate::units::Energy::from_ev(self.total_energy)
    }
}

pub(crate) const EV_TO_KCAL: f64 = 23.0605;
pub(crate) const EV_PER_HARTREE: f64 = 27.2114;
pub(crate) const BOHR_TO_ANGSTROM: f64 = 0.529177;
pub(crate) const ANGSTROM_TO_BOHR: f64 = 1.0 / BOHR_TO_ANGSTROM;
pub(crate) const PM3_GAMMA_FLOOR_BOHR: f64 = 0.5;

/// Tabulated PM3 isolated atom SCF energies (eV).
///
/// These are computed from the one-center integrals following the PM3 convention:
/// E_atom = Σ_μ n_μ × U_μμ + ½ Σ_μν n_μ n_ν × (μμ|νν) - ½ Σ_μν n_μ n_ν × (μν|μν)
/// where n_μ is the orbital occupation.
fn pm3_isolated_atom_energy(z: u8, p: &super::params::Pm3Params) -> f64 {
    if !p.tm && p.eisol.is_finite() && p.eisol != 0.0 {
        return p.eisol;
    }
    match z {
        // H: 1s¹ → E = U_ss + 0 (only one electron, no two-electron terms)
        1 => p.uss,
        // Elements with s²p^n configuration:
        // E = 2*U_ss + n_p*U_pp + g_ss + n_p*g_sp - 0.5*n_p*h_sp
        //   + ½*n_p*(n_p-1)*gpp_avg
        _ => {
            let n_val = p.core_charge;
            let n_p = (n_val - 2.0).max(0.0);
            let e_one = 2.0 * p.uss + n_p * p.upp;
            // Two-electron: s-s repulsion
            let e_two_ss = p.gss;
            // s-p Coulomb and exchange
            let e_two_sp = n_p * (p.gsp - 0.5 * p.hsp);
            // p-p repulsion (averaged over p orbitals)
            let gpp_avg = (p.gpp + 2.0 * p.gp2) / 3.0;
            let e_two_pp = if n_p > 1.0 {
                0.5 * n_p * (n_p - 1.0) * gpp_avg
            } else {
                0.0
            };
            e_one + e_two_ss + e_two_sp + e_two_pp
        }
    }
}

/// Compute the distance between two atoms in bohr.
pub(crate) fn distance_bohr(pos_a: &[f64; 3], pos_b: &[f64; 3]) -> f64 {
    let dx = (pos_a[0] - pos_b[0]) * ANGSTROM_TO_BOHR;
    let dy = (pos_a[1] - pos_b[1]) * ANGSTROM_TO_BOHR;
    let dz = (pos_a[2] - pos_b[2]) * ANGSTROM_TO_BOHR;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Dewar-Ohno-Klopman two-center Coulomb integral (eV).
///
/// gamma_AB = e^2 / sqrt(R_AB^2 + (rho_A + rho_B)^2) with the screening
/// length rho_X = e^2 / (2 * Gss_X) fixed by the one-center limit
/// gamma_AA(0) = Gss_A. This is the standard MNDO/AM1/PM3 two-electron
/// gamma (Dewar-Thiel); the electron-core attraction, the two-center
/// Coulomb terms of the Fock matrix and the core-core repulsion all use it.
pub(crate) fn dewar_gamma_ev(r_bohr: f64, gss_a_ev: f64, gss_b_ev: f64) -> f64 {
    let rho_a = EV_PER_HARTREE / (2.0 * gss_a_ev.max(1e-12));
    let rho_b = EV_PER_HARTREE / (2.0 * gss_b_ev.max(1e-12));
    let rho = rho_a + rho_b;
    EV_PER_HARTREE
        / (r_bohr * r_bohr + rho * rho)
            .sqrt()
            .max(PM3_GAMMA_FLOOR_BOHR)
}

fn build_density_matrix(coefficients: &DMatrix<f64>, n_occ: usize) -> DMatrix<f64> {
    let n_basis = coefficients.nrows();
    let mut density = DMatrix::zeros(n_basis, n_basis);
    for i in 0..n_basis {
        for j in 0..n_basis {
            let mut val = 0.0;
            for k in 0..n_occ.min(n_basis) {
                val += coefficients[(i, k)] * coefficients[(j, k)];
            }
            density[(i, j)] = 2.0 * val;
        }
    }
    density
}

/// Build the basis function mapping: for each basis function, which atom and which orbital type.
pub(crate) fn build_basis_map(elements: &[u8]) -> Vec<(usize, u8, u8)> {
    // Returns (atom_index, l, m_offset)
    let mut basis = Vec::new();
    for (i, &z) in elements.iter().enumerate() {
        let n_bf = num_pm3_basis_functions(z);
        if n_bf >= 1 {
            basis.push((i, 0, 0)); // s orbital
        }
        if n_bf >= 4 {
            basis.push((i, 1, 0)); // px
            basis.push((i, 1, 1)); // py
            basis.push((i, 1, 2)); // pz
        }
    }
    basis
}

fn compute_pm3_two_center_diag_cpu(
    density_diag: &[f64],
    basis_map: &[(usize, u8, u8)],
    gamma_ab_mat: &[Vec<f64>],
    n_atoms: usize,
) -> Vec<f64> {
    let mut atom_pop = vec![0.0; n_atoms];
    for (basis_idx, value) in density_diag.iter().enumerate() {
        atom_pop[basis_map[basis_idx].0] += *value;
    }

    basis_map
        .iter()
        .map(|(atom_a, _, _)| {
            let mut diag = 0.0;
            for (atom_b, pop_b) in atom_pop.iter().enumerate() {
                if atom_b != *atom_a {
                    diag += pop_b * gamma_ab_mat[*atom_a][atom_b];
                }
            }
            diag
        })
        .collect()
}

/// Run PM3 calculation on a molecule.
///
/// `elements`: atomic numbers.
/// `positions`: Cartesian coordinates in Å (one [x,y,z] per atom).
///
/// Returns `Pm3Result` with orbital energies, total energy, and heat of formation.
/// SCF state needed for gradient computation.
// The gradient is now a finite difference of the energy (see
// `pm3::gradients`), so the state is only kept for a future analytic gradient.
#[allow(dead_code)]
pub(crate) struct Pm3ScfState {
    pub density: DMatrix<f64>,
    pub coefficients: DMatrix<f64>,
    pub orbital_energies: Vec<f64>,
    pub basis_map: Vec<(usize, u8, u8)>,
    pub n_occ: usize,
}

/// Run PM3 SCF returning both the result and the internal state.
pub(crate) fn solve_pm3_with_state(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<(Pm3Result, Pm3ScfState), String> {
    if elements.len() != positions.len() {
        return Err(format!(
            "elements ({}) and positions ({}) length mismatch",
            elements.len(),
            positions.len()
        ));
    }

    // Check all elements are supported
    for &z in elements {
        if get_pm3_params(z).is_none() {
            return Err(format!("PM3 parameters not available for Z={}", z));
        }
    }

    let n_atoms = elements.len();
    let basis_map = build_basis_map(elements);
    let n_basis = basis_map.len();
    let n_electrons = count_pm3_electrons(elements);
    if !n_electrons.is_multiple_of(2) {
        return Err(format!(
            "PM3 is closed-shell only and cannot treat {n_electrons} electrons (even electron count required)"
        ));
    }
    let n_occ = n_electrons / 2;

    if n_basis == 0 {
        return Err("No basis functions".to_string());
    }

    // Slater overlaps for the resonance integrals. NDDO neglects the overlap
    // everywhere else, the secular equation included.
    let s_mat = super::faithful::overlap_matrix(elements, positions);

    // Build core Hamiltonian
    let mut h_core = DMatrix::zeros(n_basis, n_basis);

    // Diagonal: one-center integrals plus the electron-core attraction
    //   H_μμ = U_μμ - Σ_{B≠A} Z_B * gamma_AB
    // (Dewar-Thiel NDDO form; without this term the electrons are unbound).
    for i in 0..n_basis {
        let (atom_a, la, _) = basis_map[i];
        let pa = get_pm3_params(elements[atom_a]).unwrap();
        let mut h_ii = if la == 0 { pa.uss } else { pa.upp };
        for (atom_b, &zb) in elements.iter().enumerate() {
            if atom_b == atom_a {
                continue;
            }
            let pb = get_pm3_params(zb).unwrap();
            let r_bohr = distance_bohr(&positions[atom_a], &positions[atom_b]);
            if r_bohr < 1e-10 {
                continue;
            }
            h_ii -= pb.core_charge * dewar_gamma_ev(r_bohr, pa.gss, pb.gss);
        }
        h_core[(i, i)] = h_ii;
    }

    // Off-diagonal: resonance integrals with shell-specific scaling.
    // PM3 uses β_μν = ½(β_μ + β_ν) × S_μν with distance-dependent
    // correction factor for improved accuracy at non-equilibrium geometries.
    for i in 0..n_basis {
        let (atom_a, la, _) = basis_map[i];
        for j in (i + 1)..n_basis {
            let (atom_b, lb, _) = basis_map[j];
            if atom_a == atom_b {
                continue;
            }
            let pa = get_pm3_params(elements[atom_a]).unwrap();
            let pb = get_pm3_params(elements[atom_b]).unwrap();
            let beta_a = if la == 0 { pa.beta_s } else { pa.beta_p };
            let beta_b = if lb == 0 { pb.beta_s } else { pb.beta_p };

            let hij = 0.5 * (beta_a + beta_b) * s_mat[(i, j)];
            h_core[(i, j)] = hij;
            h_core[(j, i)] = hij;
        }
    }

    // Nuclear repulsion energy (core-core)
    // Standard PM3/MNDO form: E_nuc = Z_A × Z_B × γ_AB × (1 + exp(-α_A×R) + exp(-α_B×R))
    let mut e_nuc = 0.0;
    for a in 0..n_atoms {
        let pa = get_pm3_params(elements[a]).unwrap();
        for b in (a + 1)..n_atoms {
            let pb = get_pm3_params(elements[b]).unwrap();
            let r_bohr = distance_bohr(&positions[a], &positions[b]);
            let r_angstrom = r_bohr * BOHR_TO_ANGSTROM;
            if r_angstrom < 0.1 {
                continue;
            }

            let gamma = dewar_gamma_ev(r_bohr, pa.gss, pb.gss);

            // Simple exponential decay: exp(-α × R) — standard PM3/MNDO form
            let exp_a = (-pa.alpha * r_angstrom).exp();
            let exp_b = (-pb.alpha * r_angstrom).exp();
            let za = pa.core_charge;
            let zb = pb.core_charge;
            e_nuc += za * zb * gamma * (1.0 + exp_a + exp_b);

            // PM3 Gaussian core-core correction terms (Stewart 1989):
            //   ΔE_nuc += Z_A × Z_B × Σ_k a_k × exp(−b_k × (R − c_k)²)
            // Applied per-atom: sum corrections from both atom A and atom B
            for &(a_k, b_k, c_k) in pa.gaussians.iter().chain(pb.gaussians.iter()) {
                e_nuc += za * zb * a_k * (-b_k * (r_angstrom - c_k).powi(2)).exp();
            }
        }
    }

    // SCF procedure
    let max_iter = 500;
    let convergence_threshold = 1e-8;

    // Initial density matrix from core Hamiltonian eigenvectors
    let mut density = DMatrix::zeros(n_basis, n_basis);
    let mut fock = h_core.clone();
    // Pre-compute two-center gamma matrix (GPU-accelerated when available)
    let gamma_ab_mat = {
        let mut gm = vec![vec![0.0f64; n_atoms]; n_atoms];

        for a in 0..n_atoms {
            for b in 0..n_atoms {
                if a != b {
                    let r_bohr = distance_bohr(&positions[a], &positions[b]);
                    let pa = get_pm3_params(elements[a]).unwrap();
                    let pb = get_pm3_params(elements[b]).unwrap();
                    gm[a][b] = dewar_gamma_ev(r_bohr, pa.gss, pb.gss);
                }
            }
        }
        gm
    };

    // The GPU context is created once per process and shared (blocker D-M2).
    #[cfg(feature = "experimental-gpu")]
    let gpu_ctx = if n_basis >= 16 {
        let ctx = crate::gpu::context::GpuContext::shared();
        if ctx.is_gpu_available() {
            Some(ctx)
        } else {
            None
        }
    } else {
        None
    };

    #[cfg(feature = "experimental-gpu")]
    let atom_of_basis_u32: Vec<u32> = basis_map.iter().map(|(a, _, _)| *a as u32).collect();

    #[cfg(feature = "experimental-gpu")]
    let gamma_ab_flat: Vec<f64> = gamma_ab_mat
        .iter()
        .flat_map(|row| row.iter().copied())
        .collect();

    let mut converged = false;
    let mut scf_iter = 0;
    let mut prev_energy = 0.0;

    for iter in 0..max_iter {
        scf_iter = iter + 1;

        let (_, new_coefficients) = super::faithful::diagonalize(&fock);

        // Build density matrix: P_ij = 2 * Σ_occ C_ia * C_ja
        let new_density = build_density_matrix(&new_coefficients, n_occ);
        let damp = if iter < 5 { 0.5 } else { 0.3 };
        let mixed_density = &density * damp + &new_density * (1.0 - damp);

        // Electronic energy
        let mut e_elec = 0.0;
        for i in 0..n_basis {
            for j in 0..n_basis {
                e_elec += 0.5 * mixed_density[(i, j)] * (h_core[(i, j)] + fock[(i, j)]);
            }
        }

        let energy_change = (e_elec - prev_energy).abs();
        let reached_convergence = energy_change < convergence_threshold && iter > 0;
        prev_energy = e_elec;

        // Build new Fock matrix: F = H_core + G(P)
        // G_ij = Σ_kl P_kl * [(ij|kl) - 0.5*(ik|jl)]
        // In NDDO approximation, many integrals vanish
        let density_diag: Vec<f64> = (0..n_basis).map(|idx| mixed_density[(idx, idx)]).collect();

        #[cfg(feature = "experimental-gpu")]
        let two_center_diag = if let Some(ctx) = gpu_ctx.as_ref() {
            super::gpu::build_pm3_g_matrix_gpu(
                ctx,
                &density_diag,
                &atom_of_basis_u32,
                &gamma_ab_flat,
                n_basis,
                n_atoms,
            )
            .unwrap_or_else(|_| {
                compute_pm3_two_center_diag_cpu(&density_diag, &basis_map, &gamma_ab_mat, n_atoms)
            })
        } else {
            compute_pm3_two_center_diag_cpu(&density_diag, &basis_map, &gamma_ab_mat, n_atoms)
        };

        #[cfg(not(feature = "experimental-gpu"))]
        let two_center_diag =
            compute_pm3_two_center_diag_cpu(&density_diag, &basis_map, &gamma_ab_mat, n_atoms);

        let mut g_mat = DMatrix::zeros(n_basis, n_basis);
        for i in 0..n_basis {
            let (atom_a, la, ma) = basis_map[i];
            let pa = get_pm3_params(elements[atom_a]).unwrap();
            g_mat[(i, i)] += two_center_diag[i];
            for j in 0..n_basis {
                let (atom_b, lb, mb) = basis_map[j];
                let p_ij = mixed_density[(i, j)];
                if atom_a != atom_b {
                    // Two-center exchange: G_μν −= ½ P_μν γ_AB.
                    g_mat[(i, j)] -= 0.5 * p_ij * gamma_ab_mat[atom_a][atom_b];
                    continue;
                }
                // Coulomb (μμ|νν) and exchange (μν|μν) one-center integrals.
                let (coulomb, exchange) = match (la, lb) {
                    (0, 0) => (pa.gss, pa.gss),
                    (1, 1) if ma == mb => (pa.gpp, pa.gpp),
                    (1, 1) => (pa.gp2, 0.5 * (pa.gpp - pa.gp2)),
                    _ => (pa.gsp, pa.hsp),
                };
                // G_μμ += P_νν [(μμ|νν) − ½(μν|μν)]
                g_mat[(i, i)] += mixed_density[(j, j)] * (coulomb - 0.5 * exchange);
                if i != j {
                    // G_μν += P_μν [3/2 (μν|μν) − ½(μμ|νν)]
                    g_mat[(i, j)] += p_ij * (1.5 * exchange - 0.5 * coulomb);
                }
            }
        }

        let next_fock = &h_core + &g_mat;
        if reached_convergence {
            converged = true;
            break;
        }

        // Simple density mixing for SCF stability (standard for NDDO methods).
        // NOTE: DIIS acceleration was tried here and removed: with the NDDO
        // Fock still under revalidation (F42) it drives the iteration to
        // unphysical fixed points. Revisit after MOPAC arbitration.
        density = mixed_density;

        fock = next_fock;
    }

    let (orbital_energies, coefficients) = super::faithful::diagonalize(&fock);
    density = build_density_matrix(&coefficients, n_occ);

    // NOTE: `converged` reports the actual SCF outcome. The PM3 SCF can
    // reach `max_iter` on some systems (see validation F42); callers must
    // check this flag instead of assuming convergence.

    // Final electronic energy
    let mut e_elec = 0.0;
    for i in 0..n_basis {
        for j in 0..n_basis {
            e_elec += 0.5 * density[(i, j)] * (h_core[(i, j)] + fock[(i, j)]);
        }
    }

    let total_energy = e_elec + e_nuc;

    // Heat of formation: ΔHf = total_energy - Σ E_atom_scf + Σ ΔHf_atom
    // Uses tabulated SCF atomic energies rather than ad-hoc approximations.
    let mut e_atom_sum = 0.0;
    let mut dhf_atom_sum = 0.0;
    for &z in elements {
        let p = get_pm3_params(z).unwrap();
        e_atom_sum += pm3_isolated_atom_energy(z, p);
        dhf_atom_sum += p.heat_of_atomization;
    }
    let heat_of_formation = (total_energy - e_atom_sum) * EV_TO_KCAL + dhf_atom_sum;

    // Net charges: the NDDO density is in an orthogonal basis.
    let mut mulliken_charges = Vec::with_capacity(n_atoms);
    for a in 0..n_atoms {
        let pa = get_pm3_params(elements[a]).unwrap();
        let mut pop = 0.0;
        for i in 0..n_basis {
            if basis_map[i].0 == a {
                pop += density[(i, i)];
            }
        }
        mulliken_charges.push(pa.core_charge - pop);
    }

    let homo_idx = if n_occ > 0 { n_occ - 1 } else { 0 };
    let lumo_idx = n_occ.min(n_basis - 1);
    let homo_energy = orbital_energies[homo_idx];
    let lumo_energy = if n_occ < n_basis {
        orbital_energies[lumo_idx]
    } else {
        homo_energy
    };
    let gap = if n_occ < n_basis {
        lumo_energy - homo_energy
    } else {
        0.0
    };

    let state = Pm3ScfState {
        density,
        coefficients,
        orbital_energies: orbital_energies.clone(),
        basis_map,
        n_occ,
    };

    Ok((
        Pm3Result {
            energy_unit: default_energy_unit_ev(),
            orbital_energies,
            electronic_energy: e_elec,
            nuclear_repulsion: e_nuc,
            total_energy,
            heat_of_formation,
            n_basis,
            n_electrons,
            homo_energy,
            lumo_energy,
            gap,
            mulliken_charges,
            scf_iterations: scf_iter,
            converged,
            notes: vec!["Produced by the legacy NDDO PM3 path.".to_string()],
        },
        state,
    ))
}

/// Run PM3 calculation on a molecule.
///
/// `positions` are Cartesian coordinates in Ångström. The returned
/// [`Pm3Result`] carries energies in eV and the heat of formation in
/// kcal/mol.
///
/// Closed-shell main-group molecules (all 40 `PM3_MAIN_GROUP` elements,
/// including Br and I) are handled by the faithful MOPAC 23.2.5 port
/// ([`crate::pm3::faithful`]); transition metals (`PM3(tm)`) use the legacy
/// NDDO path, which keeps only the monopole two-center integrals.
/// The `notes` field of the result records which path produced the numbers.
///
/// # Accuracy note for the `PM3(tm)` path
///
/// The legacy fallback is **not** validated against MOPAC and lacks d-orbitals
/// for transition metals. Treat legacy-path results as qualitative; the
/// `notes` field identifies when the legacy path was used.
///
/// # Errors
///
/// Returns `Err` if the geometry is invalid, if an element has no PM3
/// parameters, or if the underlying solver fails (for example an odd
/// electron count, which the closed-shell NDDO SCF cannot represent).
pub fn solve_pm3(elements: &[u8], positions: &[[f64; 3]]) -> Result<Pm3Result, String> {
    solve_pm3_with_charge(elements, positions, 0)
}

/// [`solve_pm3`] for a molecule with net charge `charge` (units of `e`,
/// positive = cation). Only main-group sp elements are supported when
/// `charge != 0`.
///
/// # Errors
///
/// As [`solve_pm3`], plus `Err` when `charge != 0` and the molecule contains a
/// transition metal.
pub fn solve_pm3_with_charge(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<Pm3Result, String> {
    // Faithful MOPAC port for all main-group sp elements (!p.tm), validated
    // against MOPAC 23.2.5 (validation F42).
    if elements
        .iter()
        .all(|&z| get_pm3_params(z).is_some_and(|p| !p.tm))
    {
        let r = crate::pm3::faithful::solve_with_charge(elements, positions, charge)?;
        return Ok(Pm3Result {
            energy_unit: default_energy_unit_ev(),
            orbital_energies: r.orbital_energies,
            electronic_energy: r.electronic_energy,
            nuclear_repulsion: r.nuclear_repulsion,
            total_energy: r.total_energy,
            heat_of_formation: r.heat_of_formation,
            n_basis: r.n_basis,
            n_electrons: r.n_electrons,
            homo_energy: r.homo_energy,
            lumo_energy: r.lumo_energy,
            gap: r.gap,
            mulliken_charges: r.mulliken_charges,
            scf_iterations: r.scf_iterations,
            converged: r.converged,
            notes: vec!["Produced by the faithful MOPAC-parity PM3 solver.".to_string()],
        });
    }
    if charge != 0 {
        return Err("a net charge is supported only for main-group PM3 elements".to_string());
    }
    solve_pm3_legacy(elements, positions)
}

/// Legacy NDDO path (molecules with transition metals).
fn solve_pm3_legacy(elements: &[u8], positions: &[[f64; 3]]) -> Result<Pm3Result, String> {
    solve_pm3_with_state(elements, positions).map(|(r, _)| r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_pm3_h2() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_pm3(&elements, &positions).unwrap();
        assert_eq!(result.n_basis, 2);
        assert_eq!(result.n_electrons, 2);
        assert!(result.total_energy.is_finite());
        assert!(result.gap >= 0.0);
        // H2 charges should be zero by symmetry
        assert!((result.mulliken_charges[0] - result.mulliken_charges[1]).abs() < 0.01);
    }

    #[test]
    fn test_pm3_water() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = solve_pm3(&elements, &positions).unwrap();
        assert_eq!(result.n_basis, 6); // O: s+3p, 2H: s each
        assert_eq!(result.n_electrons, 8);
        assert!(result.total_energy.is_finite());
        assert!(result.converged, "PM3 water SCF should converge");
        assert!(
            result.gap > 0.0,
            "Water should have a positive HOMO-LUMO gap"
        );
        // Check charge separation exists (O more negative than H, or at least different)
        assert!(
            (result.mulliken_charges[0] - result.mulliken_charges[1]).abs() > 0.001,
            "O and H charges should differ"
        );
    }

    #[test]
    fn test_pm3_methane() {
        let elements = [6u8, 1, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [0.629, 0.629, 0.629],
            [-0.629, -0.629, 0.629],
            [0.629, -0.629, -0.629],
            [-0.629, 0.629, -0.629],
        ];
        let result = solve_pm3(&elements, &positions).unwrap();
        assert_eq!(result.n_basis, 8); // C: s+3p, 4H: s each
        assert_eq!(result.n_electrons, 8);
        assert!(result.total_energy.is_finite());
        assert!(result.converged, "PM3 methane SCF should converge");
    }

    #[test]
    fn test_pm3_unsupported_element() {
        let elements = [92u8, 17]; // U-Cl (uranium not supported)
        let positions = [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
        assert!(solve_pm3(&elements, &positions).is_err());
    }

    /// A-H2 regression test: the result must say which solver produced it.
    ///
    /// Before v1.0 the `Err` of the faithful (MOPAC-parity) solver was
    /// swallowed and the legacy NDDO path was used silently.
    #[test]
    fn test_pm3_result_reports_the_solver_used() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = solve_pm3(&elements, &positions).unwrap();
        assert!(
            !result.notes.is_empty(),
            "PM3 result must carry provenance notes"
        );
        assert!(
            result
                .notes
                .iter()
                .any(|note| note.contains("faithful MOPAC-parity")),
            "closed-shell water must be produced by the faithful solver, got {:?}",
            result.notes
        );
    }

    /// The solver is closed-shell: an odd electron used to be dropped
    /// silently, which returned the energy of the cation.
    #[test]
    fn odd_electron_counts_are_rejected() {
        let no = solve_pm3(&[7, 8], &[[0.0; 3], [1.2, 0.0, 0.0]]);
        assert!(no.unwrap_err().contains("even electron"));
        let ticl3 = solve_pm3(
            &[22, 17, 17, 17],
            &[
                [0.0; 3],
                [2.2, 0.0, 0.0],
                [-1.1, 1.9, 0.0],
                [-1.1, -1.9, 0.0],
            ],
        );
        assert!(ticl3.unwrap_err().contains("even electron"));
    }

    /// The simplified path must give the same energy in every orientation.
    #[test]
    fn legacy_path_is_rotation_invariant_and_neutral() {
        let elements = [22u8, 17, 17, 17, 17];
        let d = 2.17 / 3.0f64.sqrt();
        let tetrahedron = [[0.0; 3], [d, d, d], [d, -d, -d], [-d, d, -d], [-d, -d, d]];
        let (s, c) = 0.7f64.sin_cos();
        let rotated = tetrahedron.map(|p| {
            let q = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
            [q[0], c * q[1] - s * q[2], s * q[1] + c * q[2]]
        });
        let a = solve_pm3(&elements, &tetrahedron).unwrap();
        let b = solve_pm3(&elements, &rotated).unwrap();
        assert!(a.converged && b.converged);
        assert!((a.total_energy - b.total_energy).abs() < 1e-5);
        assert!(a.mulliken_charges.iter().sum::<f64>().abs() < 1e-8);
        for k in 2..5 {
            assert!((a.mulliken_charges[k] - a.mulliken_charges[1]).abs() < 1e-5);
        }
    }
}
