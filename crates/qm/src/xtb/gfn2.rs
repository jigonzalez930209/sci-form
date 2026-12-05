//! GFN2-xTB solver with the official parametrization.
//!
//! Implements the GFN2-xTB tight-binding method using the exact parameters
//! from the original publication (Bannwarth, Ehlert, Grimme, JCTC 2019, 15, 1652).
//!
//! All internal calculations use Hartree/bohr units; final results are in eV.

use super::gfn2_params::{self, EV_TO_HARTREE, GAM3_SHELL};
use super::solver::{distance_bohr, ANGSTROM_TO_BOHR, EV_PER_HARTREE};
use super::sto_overlap::sto_multipole_with_ng;
use nalgebra::DMatrix;
use num_dual::{DualDVec64, DualNum};
use serde::{Deserialize, Serialize};

/// Euclidean distance between two points already in bohr.
fn dist_raw(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Default electronic temperature in Hartree (≈300 K).
/// kB = 3.166808578545117e-6 Ha/K, T = 300 K → kT ≈ 9.500e-4 Ha.
const ELECTRONIC_KT: f64 = 9.500e-4;

/// Compute Fermi occupation numbers for a restricted (spin-paired) system.
///
/// Given orbital energies `emo` (sorted ascending) and total number of
/// electrons `nel`, finds the Fermi level and returns fractional occupations
/// in [0, 1] (per spin-channel; multiply by 2 for total). Also returns the
/// electronic entropy `ts` in Hartree.
pub(crate) fn get_fermi_filling(emo: &[f64], nel: f64, kt: f64) -> (Vec<f64>, f64) {
    let nao = emo.len();
    let mut focc = vec![0.0f64; nao];

    // Aufbau filling to find HOMO
    let homo_float = nel; // nel is already per-spin-channel for restricted
    let homo = homo_float.floor() as usize;
    for i in 0..homo.min(nao) {
        focc[i] = 1.0;
    }
    if homo < nao {
        let frac = nel - homo as f64;
        if frac > 0.0 {
            focc[homo] = frac;
        }
    }

    if kt < 1e-15 || nao == 0 {
        // Zero temperature: just return Aufbau filling + zero entropy
        return (focc, 0.0);
    }

    // Find initial Fermi energy as midpoint of HOMO/LUMO
    let homo_idx = if homo > 0 { homo - 1 } else { 0 };
    let lumo_idx = homo.min(nao - 1);
    let mut e_fermi = 0.5 * (emo[homo_idx] + emo[lumo_idx]);

    // Newton iteration to find Fermi level
    let max_cycle = 200;
    let thr = f64::EPSILON.sqrt();
    let sqrttiny = f64::MIN_POSITIVE.sqrt();

    for _ in 0..max_cycle {
        let mut total_number = 0.0;
        let mut total_dfermi = 0.0;
        for i in 0..nao {
            let x = (emo[i] - e_fermi) / kt;
            if x < 50.0 {
                let ex = x.exp();
                let fermifunct = 1.0 / (ex + 1.0);
                let dfermifunct = ex / (kt * (ex + 1.0).powi(2));
                focc[i] = fermifunct;
                total_number += fermifunct;
                total_dfermi += dfermifunct;
            } else {
                focc[i] = 0.0;
            }
        }
        let change = if total_dfermi > sqrttiny {
            ((nel - total_number) / total_dfermi).clamp(-1.0, 1.0)
        } else {
            0.0
        };
        e_fermi += change;
        if (nel - total_number).abs() <= thr {
            break;
        }
    }

    // Electronic entropy: ts = Σ log(f^f * (1-f)^(1-f)) * kt
    let mut ts = 0.0;
    for i in 0..nao {
        let f = focc[i];
        if f > 1e-15 && (1.0 - f) > 1e-15 {
            ts += f * f.ln() + (1.0 - f) * (1.0 - f).ln();
        }
    }
    ts *= kt;
    // For restricted calculation, entropy from both spin channels
    ts *= 2.0;

    (focc, ts)
}

/// SCC state used to warm-start a nearby GFN2-xTB geometry.
#[derive(Debug, Clone)]
pub struct Gfn2WarmStart {
    /// Shell-level charge differences.
    pub shell_charges: Vec<f64>,
    /// Atomic dipole moments (internal units).
    pub atomic_dipoles: Vec<[f64; 3]>,
    /// Atomic traceless quadrupoles (internal units).
    pub atomic_quadrupoles: Vec<[f64; 6]>,
}

fn default_energy_unit_ev() -> String {
    "eV".to_string()
}

/// GFN2-xTB calculation result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Gfn2Result {
    /// Energy unit for all energy fields (`"eV"`).
    #[serde(default = "default_energy_unit_ev")]
    pub energy_unit: String,
    /// Orbital energies (eV).
    pub orbital_energies: Vec<f64>,
    /// Electronic energy (eV).
    pub electronic_energy: f64,
    /// Repulsive energy (eV).
    pub repulsive_energy: f64,
    /// Three-body (ATM) D4 dispersion energy (eV).
    pub dispersion_energy: f64,
    /// Self-consistent two-body D4 dispersion energy (eV); already included
    /// in `electronic_energy`.
    pub dispersion_2_body_energy: f64,
    /// Halogen bond correction energy (eV).
    pub halogen_bond_energy: f64,
    /// Total energy (eV).
    pub total_energy: f64,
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
    /// Mulliken charges per atom.
    pub mulliken_charges: Vec<f64>,
    /// Atomic dipole moments (Debye, per atom).
    pub atomic_dipoles: Vec<[f64; 3]>,
    /// Atomic quadrupole moment traces.
    pub atomic_quadrupoles: Vec<f64>,
    /// Shell-level SCC charges (internal state, not serialised).
    #[serde(skip)]
    pub shell_charges: Vec<f64>,
    /// Atomic dipole moments in internal units (not serialised).
    #[serde(skip)]
    pub atomic_dipoles_raw: Vec<[f64; 3]>,
    /// Atomic traceless quadrupoles in internal units (not serialised).
    #[serde(skip)]
    pub atomic_quadrupoles_raw: Vec<[f64; 6]>,
    /// SCC iterations.
    pub scc_iterations: usize,
    /// Whether the SCC converged.
    pub converged: bool,
}

impl Gfn2Result {
    /// Return total energy as a typed [`crate::units::Energy`] (eV).
    pub fn energy(&self) -> crate::units::Energy {
        crate::units::Energy::from_ev(self.total_energy)
    }
}

impl Gfn2Result {
    /// Extract the SCC state for a warm start at a nearby geometry.
    pub fn warm_start(&self) -> Gfn2WarmStart {
        Gfn2WarmStart {
            shell_charges: self.shell_charges.clone(),
            atomic_dipoles: self.atomic_dipoles_raw.clone(),
            atomic_quadrupoles: self.atomic_quadrupoles_raw.clone(),
        }
    }
}

/// Build basis map using GFN2 shell structure: (atom_idx, shell_idx, l, m).
pub(crate) fn build_gfn2_basis_map(elements: &[u8]) -> Vec<(usize, usize, u8, u8)> {
    let mut basis = Vec::new();
    for (i, &z) in elements.iter().enumerate() {
        if let Some(p) = gfn2_params::get_gfn2_params(z) {
            for sh in 0..p.nshell {
                let l = p.ang_shell[sh];
                let n_m = 2 * l as usize + 1; // s=1, p=3, d=5
                for m in 0..n_m {
                    basis.push((i, sh, l, m as u8));
                }
            }
        }
    }
    basis
}

/// Solve GFN2-xTB for a molecular system.
///
/// Uses the official GFN2-xTB parametrization with consistent Hartree/bohr
/// internal units. Returns all energies in eV.
///
/// `positions` are Cartesian coordinates in Ångström.
///
/// # Errors
///
/// Returns `Err` if the geometry is invalid, if an element has no GFN2
/// parameters, or if the basis set ends up empty.
///
/// # Panics
///
/// Panics if an element has no GFN2 parameters. This cannot happen for the
/// molecules this function accepts, because the parameter lookup is
/// validated before the calculation starts.
pub fn solve_gfn2(elements: &[u8], positions: &[[f64; 3]]) -> Result<Gfn2Result, String> {
    solve_gfn2_charged(elements, positions, 0)
}

/// GFN2-xTB single point with an explicit total molecular charge.
pub fn solve_gfn2_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<Gfn2Result, String> {
    solve_gfn2_inner(
        elements,
        positions,
        charge,
        None,
        250,
        None,
        None,
        (1e-12, 1e-10),
        None,
    )
}

/// GFN2-xTB with an initial SCC state (warm start).
///
/// The converged energy is the same as [`solve_gfn2`]; starting from the
/// state of a nearby geometry reduces the number of SCC iterations, which is
/// what the displaced-gradient loop needs.
pub fn solve_gfn2_warm(
    elements: &[u8],
    positions: &[[f64; 3]],
    initial: &Gfn2WarmStart,
) -> Result<Gfn2Result, String> {
    solve_gfn2_inner(
        elements,
        positions,
        0,
        Some(initial),
        250,
        None,
        None,
        (1e-6, 2e-5),
        None,
    )
}

/// Converged density and multipoles retained for the closed-form gradient.
pub struct Gfn2State {
    pub density: DMatrix<f64>,
    pub energy_weighted_density: DMatrix<f64>,
    pub shell_charges: Vec<f64>,
    pub atom_charges: Vec<f64>,
    pub dipoles: Vec<[f64; 3]>,
    pub quadrupoles: Vec<[f64; 6]>,
    pub ref_occ: Vec<f64>,
    pub orbital_energies: Vec<f64>,
    pub total_energy: f64,
}

/// Fixed density state used by the GFN2 gradient energy evaluator.
pub struct Gfn2FixedState {
    pub density: DMatrix<f64>,
    pub energy_weighted_density: DMatrix<f64>,
    pub ref_occ: Vec<f64>,
}

pub(crate) fn solve_gfn2_with_state_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<(Gfn2Result, Gfn2State), String> {
    let mut state = Gfn2State {
        density: DMatrix::zeros(0, 0),
        energy_weighted_density: DMatrix::zeros(0, 0),
        shell_charges: Vec::new(),
        atom_charges: Vec::new(),
        dipoles: Vec::new(),
        quadrupoles: Vec::new(),
        ref_occ: Vec::new(),
        orbital_energies: Vec::new(),
        total_energy: 0.0,
    };
    let result = solve_gfn2_inner(
        elements,
        positions,
        charge,
        None,
        250,
        None,
        Some(&mut state),
        (1e-12, 1e-10),
        None,
    )?;
    Ok((result, state))
}

/// Evaluate all fixed-density terms and retain the matrices needed by the
/// direct gradient contraction.
pub(crate) fn solve_gfn2_fixed_terms(
    elements: &[u8],
    positions: &[[f64; 3]],
    fixed: &Gfn2FixedState,
) -> Result<Gfn2FixedTerms, String> {
    let mut terms = Gfn2FixedTerms::empty();
    solve_gfn2_inner(
        elements,
        positions,
        0,
        None,
        1,
        Some(fixed),
        None,
        (1e-12, 1e-10),
        Some(&mut terms),
    )?;
    Ok(terms)
}

/// Geometry-resolved terms of the fixed-density GFN2 functional.
pub(crate) struct Gfn2FixedTerms {
    pub(crate) s_mat: DMatrix<f64>,
    #[allow(dead_code)]
    pub(crate) h_mat: DMatrix<f64>,
    pub(crate) gamma: Vec<Vec<f64>>,
    pub(crate) qsh: Vec<f64>,
    pub(crate) qat: Vec<f64>,
    pub(crate) dpat: Vec<[f64; 3]>,
    pub(crate) qpat: Vec<[f64; 6]>,
    pub(crate) amat_sd: Vec<Vec<[f64; 3]>>,
    pub(crate) amat_dd: Vec<Vec<[[f64; 3]; 3]>>,
    pub(crate) amat_sq: Vec<Vec<[f64; 6]>>,
}

impl Gfn2FixedTerms {
    fn empty() -> Self {
        Self {
            s_mat: DMatrix::zeros(0, 0),
            h_mat: DMatrix::zeros(0, 0),
            gamma: Vec::new(),
            qsh: Vec::new(),
            qat: Vec::new(),
            dpat: Vec::new(),
            qpat: Vec::new(),
            amat_sd: Vec::new(),
            amat_dd: Vec::new(),
            amat_sq: Vec::new(),
        }
    }
}

fn solve_gfn2_inner(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
    initial: Option<&Gfn2WarmStart>,
    iteration_limit: usize,
    fixed: Option<&Gfn2FixedState>,
    capture: Option<&mut Gfn2State>,
    convergence: (f64, f64),
    terms_out: Option<&mut Gfn2FixedTerms>,
) -> Result<Gfn2Result, String> {
    crate::validation::validate_geometry(elements, positions)?;
    for &z in elements {
        if gfn2_params::get_gfn2_params(z).is_none() {
            return Err(format!("Element Z={} not supported by GFN2-xTB", z));
        }
    }

    let n_atoms = elements.len();
    let basis_map = build_gfn2_basis_map(elements);
    let n_basis = basis_map.len();
    let neutral_electrons = gfn2_params::gfn2_electron_count(elements) as i32;
    let n_electrons_i = neutral_electrons - charge;
    if n_electrons_i <= 0 || n_electrons_i as usize > 2 * n_basis {
        return Err(format!(
            "GFN2-xTB charge {charge} gives invalid electron count {n_electrons_i}"
        ));
    }
    let n_electrons = n_electrons_i as usize;
    let n_occ = n_electrons / 2;
    let debug_diag = std::env::var("GFN2_DEBUG").is_ok();

    if n_basis == 0 {
        return Err("No basis functions for GFN2-xTB".to_string());
    }

    // ── Overlap matrix (STO-nG with GFN2 Slater exponents) ──
    // Positions in bohr for the overlap integral computation
    let pos_bohr: Vec<[f64; 3]> = positions
        .iter()
        .map(|p| {
            [
                p[0] * ANGSTROM_TO_BOHR,
                p[1] * ANGSTROM_TO_BOHR,
                p[2] * ANGSTROM_TO_BOHR,
            ]
        })
        .collect();

    let mut s_mat = DMatrix::zeros(n_basis, n_basis);
    // Dipole integrals: dpint[alpha][(i,j)] for alpha=0,1,2 (x,y,z)
    let mut dpint = [
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
    ];
    // Quadrupole integrals: qpint[c][(i,j)] for c=0..5 (xx,xy,yy,xz,yz,zz)
    let mut qpint = [
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
        DMatrix::zeros(n_basis, n_basis),
    ];
    for i in 0..n_basis {
        s_mat[(i, i)] = 1.0;
        let (atom_a, sh_a, l_a, m_a) = basis_map[i];
        let pa = gfn2_params::get_gfn2_params(elements[atom_a]).unwrap();
        // Compute diagonal quadrupole integrals <μ|Θ|μ> (nonzero for p-orbitals).
        // Dipole diagonal is zero by parity; overlap diagonal is 1 (already set).
        {
            let za = pa.slater[sh_a];
            if za > 1e-10 {
                let (_, _, qij) = sto_multipole_with_ng(
                    pa.pqn[sh_a],
                    l_a,
                    m_a,
                    za,
                    &pos_bohr[atom_a],
                    pa.ngauss[sh_a],
                    pa.pqn[sh_a],
                    l_a,
                    m_a,
                    za,
                    &pos_bohr[atom_a],
                    pa.ngauss[sh_a],
                );
                for c in 0..6 {
                    qpint[c][(i, i)] = qij[c];
                }
            }
        }
        for j in (i + 1)..n_basis {
            let (atom_b, sh_b, l_b, m_b) = basis_map[j];
            let pb = gfn2_params::get_gfn2_params(elements[atom_b]).unwrap();
            let za = pa.slater[sh_a];
            let zb = pb.slater[sh_b];
            if za < 1e-10 || zb < 1e-10 {
                continue;
            }
            if atom_a == atom_b {
                // Same-atom: overlap is identity (already set), but dipole/quadrupole
                // integrals <s|(r-R_A)|p> etc. can be nonzero. Compute them.
                let (_, dij, qij) = sto_multipole_with_ng(
                    pa.pqn[sh_a],
                    l_a,
                    m_a,
                    za,
                    &pos_bohr[atom_a],
                    pa.ngauss[sh_a],
                    pb.pqn[sh_b],
                    l_b,
                    m_b,
                    zb,
                    &pos_bohr[atom_b],
                    pb.ngauss[sh_b],
                );
                // Same atom: both about atom_a = atom_b, no shift needed
                for alpha in 0..3 {
                    dpint[alpha][(i, j)] = dij[alpha];
                    dpint[alpha][(j, i)] = dij[alpha]; // symmetric since same center
                }
                for c in 0..6 {
                    qpint[c][(i, j)] = qij[c];
                    qpint[c][(j, i)] = qij[c]; // symmetric since same center
                }
                continue;
            }
            let za = pa.slater[sh_a];
            let zb = pb.slater[sh_b];
            if za < 1e-10 || zb < 1e-10 {
                continue;
            }
            // Use multipole routine to get overlap + dipole + quadrupole in one call
            let (sij, dij, qij) = sto_multipole_with_ng(
                pa.pqn[sh_a],
                l_a,
                m_a,
                za,
                &pos_bohr[atom_a],
                pa.ngauss[sh_a],
                pb.pqn[sh_b],
                l_b,
                m_b,
                zb,
                &pos_bohr[atom_b],
                pb.ngauss[sh_b],
            );
            s_mat[(i, j)] = sij;
            s_mat[(j, i)] = sij;
            // Dipole integrals: dpint[k][(i,j)] about center of atom_a (atom of i)
            //                   dpint[k][(j,i)] about center of atom_b (atom of j)
            // Shift: d_B = d_A + (R_A - R_B) * S
            let rab = [
                pos_bohr[atom_a][0] - pos_bohr[atom_b][0],
                pos_bohr[atom_a][1] - pos_bohr[atom_b][1],
                pos_bohr[atom_a][2] - pos_bohr[atom_b][2],
            ];
            for alpha in 0..3 {
                dpint[alpha][(i, j)] = dij[alpha];
                dpint[alpha][(j, i)] = dij[alpha] + rab[alpha] * sij;
            }
            // Quadrupole integrals: qpint[c][(i,j)] about atom_a, qpint[c][(j,i)] about atom_b
            // Shift: q_B(a,b) = q_A(a,b) + d_A(a)*ΔR(b) + d_A(b)*ΔR(a) + S*ΔR(a)*ΔR(b)
            // Then apply traceless correction to get the shifted version
            // Indices: 0=xx, 1=xy, 2=yy, 3=xz, 4=yz, 5=zz
            for c in 0..6 {
                qpint[c][(i, j)] = qij[c];
            }
            // Compute shifted traceless quadrupole about B
            // q_B = q_A + shift_terms, where shift terms come from origin change
            let shift_raw = [
                2.0 * dij[0] * rab[0] + sij * rab[0] * rab[0], // xx
                dij[0] * rab[1] + dij[1] * rab[0] + sij * rab[0] * rab[1], // xy
                2.0 * dij[1] * rab[1] + sij * rab[1] * rab[1], // yy
                dij[0] * rab[2] + dij[2] * rab[0] + sij * rab[0] * rab[2], // xz
                dij[1] * rab[2] + dij[2] * rab[1] + sij * rab[1] * rab[2], // yz
                2.0 * dij[2] * rab[2] + sij * rab[2] * rab[2], // zz
            ];
            // Apply traceless projection to the shift
            let tr_s = 0.5 * (shift_raw[0] + shift_raw[2] + shift_raw[5]);
            qpint[0][(j, i)] = qij[0] + 1.5 * shift_raw[0] - tr_s; // xx
            qpint[1][(j, i)] = qij[1] + 1.5 * shift_raw[1]; // xy
            qpint[2][(j, i)] = qij[2] + 1.5 * shift_raw[2] - tr_s; // yy
            qpint[3][(j, i)] = qij[3] + 1.5 * shift_raw[3]; // xz
            qpint[4][(j, i)] = qij[4] + 1.5 * shift_raw[4]; // yz
            qpint[5][(j, i)] = qij[5] + 1.5 * shift_raw[5] - tr_s; // zz
        }
    }

    if debug_diag {
        eprintln!("=== Dipole integral matrix dpint[2] (z-component) ===");
        for i in 0..n_basis {
            let mut row = String::new();
            for j in 0..n_basis {
                row.push_str(&format!("{:10.6} ", dpint[2][(i, j)]));
            }
            eprintln!("dpint_z[{}] = [{}]", i, row.trim());
        }
        eprintln!("=== Quadrupole qpint[5] (zz-component) ===");
        for i in 0..n_basis {
            let mut row = String::new();
            for j in 0..n_basis {
                row.push_str(&format!("{:10.6} ", qpint[5][(i, j)]));
            }
            eprintln!("qpint_zz[{}] = [{}]", i, row.trim());
        }
    }

    // ── Coordination numbers (D3-type, for CN-dependent self-energies) ──
    let cn = compute_coordination_numbers(elements, &pos_bohr);

    // ── Hamiltonian H0 (Hartree) — full tblite formula ──
    let mut h_mat = DMatrix::zeros(n_basis, n_basis);
    // Diagonal: GFN2 self-energies with CN shift (eV → Hartree)
    // SE_eff(sh) = SE(sh) - kCN(sh) * CN(atom)
    for i in 0..n_basis {
        let (atom_a, sh_a, _, _) = basis_map[i];
        let pa = gfn2_params::get_gfn2_params(elements[atom_a]).unwrap();
        let se_eff = (pa.selfenergy[sh_a] - pa.kcn[sh_a] * cn[atom_a]) * EV_TO_HARTREE;
        h_mat[(i, i)] = se_eff;
    }
    // Off-diagonal: full tblite H0 with Slater ratio, EN scaling, shell polynomial
    //   hij = 0.5 * (SE_eff_a + SE_eff_b) * S_μν * zij * kpair * kshell * enp * shpoly
    for i in 0..n_basis {
        let (atom_a, sh_a, l_a, _) = basis_map[i];
        let pa = gfn2_params::get_gfn2_params(elements[atom_a]).unwrap();
        for j in (i + 1)..n_basis {
            let (atom_b, sh_b, l_b, _) = basis_map[j];
            if atom_a == atom_b {
                continue;
            }
            let pb = gfn2_params::get_gfn2_params(elements[atom_b]).unwrap();
            if s_mat[(i, j)].abs() < 1e-15 {
                continue;
            }

            // Slater ratio: zij = (2*sqrt(zi*zj)/(zi+zj))^wexp, wexp=0.5
            let zi = pa.slater[sh_a];
            let zj = pb.slater[sh_b];
            let zij = if zi > 1e-10 && zj > 1e-10 {
                let sum = zi + zj;
                (2.0 * (zi * zj).sqrt() / sum).sqrt()
            } else {
                1.0
            };

            // Electronegativity scaling: enp = 1 + 0.02*(EN_A - EN_B)²
            let den = pa.pauling_en - pb.pauling_en;
            let enp = 1.0 + 0.02 * den * den;

            // kshell factor
            let k = gfn2_params::kshell_factor(l_a, l_b);

            // Shell polynomial: rr = sqrt(R / (radA + radB)) where R is in bohr
            let r_bohr = dist_raw(&pos_bohr[atom_a], &pos_bohr[atom_b]);
            let rad_sum = pa.atomic_rad + pb.atomic_rad;
            let rr = if rad_sum > 1e-10 {
                (r_bohr / rad_sum).sqrt()
            } else {
                0.0
            };
            let shpoly = (1.0 + pa.shpoly[sh_a] * rr) * (1.0 + pb.shpoly[sh_b] * rr);

            // H0 off-diagonal
            let se_a = h_mat[(i, i)]; // already in Hartree with CN shift
            let se_b = h_mat[(j, j)];
            let hij = 0.5 * (se_a + se_b) * s_mat[(i, j)] * zij * k * enp * shpoly;
            h_mat[(i, j)] = hij;
            h_mat[(j, i)] = hij;
        }
    }

    // ── DEBUG: dump intermediate values ──
    if debug_diag {
        eprintln!("=== GFN2 DEBUG ===");
        eprintln!(
            "n_atoms={}, n_basis={}, n_electrons={}, n_occ={}",
            n_atoms, n_basis, n_electrons, n_occ
        );
        eprintln!("CN: {:?}", cn);
        eprintln!("--- Overlap matrix ---");
        for i in 0..n_basis {
            let row: Vec<f64> = (0..n_basis).map(|j| s_mat[(i, j)]).collect();
            eprintln!("S[{}]: {:?}", i, row);
        }
        eprintln!("--- H0 diagonal (Hartree) ---");
        for i in 0..n_basis {
            let (atom, sh, l, m) = basis_map[i];
            eprintln!(
                "H0[{},{}] = {:.10} (atom={}, sh={}, l={}, m={})",
                i,
                i,
                h_mat[(i, i)],
                atom,
                sh,
                l,
                m
            );
        }
        eprintln!("--- H0 off-diagonal (Hartree, nonzero) ---");
        for i in 0..n_basis {
            for j in (i + 1)..n_basis {
                if h_mat[(i, j)].abs() > 1e-15 {
                    eprintln!("H0[{},{}] = {:.10}", i, j, h_mat[(i, j)]);
                }
            }
        }
        // H0-only eigenvalues
        let s_eig_dbg = s_mat.clone().symmetric_eigen();
        let mut s_half_inv_dbg = DMatrix::zeros(n_basis, n_basis);
        for k in 0..n_basis {
            let val = s_eig_dbg.eigenvalues[k];
            if val > 1e-8 {
                let inv_sqrt = 1.0 / val.sqrt();
                let col = s_eig_dbg.eigenvectors.column(k);
                for ii in 0..n_basis {
                    for jj in 0..n_basis {
                        s_half_inv_dbg[(ii, jj)] += inv_sqrt * col[ii] * col[jj];
                    }
                }
            }
        }
        let f_dbg = &s_half_inv_dbg * &h_mat * &s_half_inv_dbg;
        let eig_dbg = f_dbg.symmetric_eigen();
        let mut h0_evals: Vec<f64> = eig_dbg.eigenvalues.iter().cloned().collect();
        h0_evals.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        eprintln!("--- H0 eigenvalues (Hartree) ---");
        for (i, e) in h0_evals.iter().enumerate() {
            eprintln!("  ε_H0[{}] = {:.10} ({:.6} eV)", i, e, e * EV_PER_HARTREE);
        }
        eprintln!("=== END GFN2 DEBUG ===");
    }

    let e_rep = compute_gfn2_repulsion(elements, positions);

    // ── Self-consistent D4 dispersion model (precompute before SCC) ──
    let d4_model = super::d4::D4Model::new(elements, &pos_bohr);

    // ── Shell-resolved SCC setup ──
    struct ShellInfo {
        atom: usize,
        eta: f64,     // shell Hubbard = hubbard * shell_hubbard[sh] (Hartree)
        ref_occ: f64, // reference occupation
        gam3_sh: f64, // third-order shell Hubbard derivative (Hartree)
    }
    let mut shells: Vec<ShellInfo> = Vec::new();
    let mut basis_to_shell: Vec<usize> = Vec::with_capacity(n_basis);
    for (i, &z) in elements.iter().enumerate() {
        let p = gfn2_params::get_gfn2_params(z).unwrap();
        for sh in 0..p.nshell {
            let sh_idx = shells.len();
            let l = p.ang_shell[sh];
            // Third-order: gam3_shell = gam3_atom * GAM3_SHELL_FACTOR[kind-1][l]
            let kind_idx = (p.kind as usize).saturating_sub(1);
            let l_idx = (l as usize).min(3);
            let gam3 = p.gam3 * GAM3_SHELL[l_idx][kind_idx];
            shells.push(ShellInfo {
                atom: i,
                eta: p.hubbard * p.shell_hubbard[sh],
                ref_occ: p.ref_occ[sh],
                gam3_sh: gam3,
            });
            let n_m = 2 * l as usize + 1;
            for _ in 0..n_m {
                basis_to_shell.push(sh_idx);
            }
        }
    }
    let n_shells = shells.len();

    // Shell-pair gamma matrix (n_shells × n_shells)
    // GFN2 uses the arithmetic-average gamma kernel with gexp=2.0:
    //   γ(A,B) = 1/√(R² + η_avg^{-gexp})^{1/gexp}
    // which for gexp=2 simplifies to the standard Klopman-Ohno form.
    #[cfg(feature = "experimental-gpu")]
    let gpu_gamma = if n_shells >= crate::xtb::gpu::GPU_DISPATCH_THRESHOLD {
        let ctx = crate::gpu::context::GpuContext::shared();
        if ctx.is_gpu_available() {
            let sh_eta: Vec<f64> = shells.iter().map(|s| s.eta).collect();
            let sh_pos: Vec<[f64; 3]> = shells.iter().map(|s| pos_bohr[s.atom]).collect();
            crate::xtb::gpu::build_gfn2_gamma_gpu(ctx, &sh_eta, &sh_pos).ok()
        } else {
            None
        }
    } else {
        None
    };

    let shell_atom: Vec<usize> = shells.iter().map(|s| s.atom).collect();
    let shell_hardness: Vec<f64> = shells.iter().map(|s| s.eta).collect();
    #[cfg(feature = "experimental-gpu")]
    let gamma_sh = if let Some(g_gpu) = gpu_gamma {
        let mut gamma = vec![vec![0.0f64; n_shells]; n_shells];
        for i in 0..n_shells {
            for j in 0..n_shells {
                gamma[i][j] = g_gpu[(i, j)];
            }
        }
        gamma
    } else {
        build_gamma_matrix(&shell_atom, &shell_hardness, &pos_bohr)
    };
    #[cfg(not(feature = "experimental-gpu"))]
    let gamma_sh = build_gamma_matrix(&shell_atom, &shell_hardness, &pos_bohr);

    // ── Löwdin S^{-1/2} ──
    let s_eigen = s_mat.clone().symmetric_eigen();
    let mut s_half_inv = DMatrix::zeros(n_basis, n_basis);
    for k in 0..n_basis {
        let val = s_eigen.eigenvalues[k];
        if val > 1e-8 {
            let inv_sqrt = 1.0 / val.sqrt();
            let col = s_eigen.eigenvectors.column(k);
            for i in 0..n_basis {
                for j in 0..n_basis {
                    s_half_inv[(i, j)] += inv_sqrt * col[i] * col[j];
                }
            }
        }
    }

    // ── SCC loop (all in Hartree, shell-resolved) ──
    let (amat_sd, amat_dd, amat_sq) = build_aes_matrices(elements, &pos_bohr, &cn);

    let max_iter = iteration_limit;
    if let Some(state) = fixed {
        let ps = &state.density * &s_mat;
        let mut qsh = state.ref_occ.clone();
        for mu in 0..n_basis {
            qsh[basis_to_shell[mu]] -= ps[(mu, mu)];
        }
        let mut qat = vec![0.0f64; n_atoms];
        for sh in 0..n_shells {
            qat[shells[sh].atom] += qsh[sh];
        }
        let mut dpat = vec![[0.0f64; 3]; n_atoms];
        let mut qpat = vec![[0.0f64; 6]; n_atoms];
        for mu in 0..n_basis {
            let iat = basis_map[mu].0;
            for nu in 0..n_basis {
                let p_nu_mu = state.density[(nu, mu)];
                if p_nu_mu.abs() < 1e-15 {
                    continue;
                }
                for k in 0..3 {
                    dpat[iat][k] -= p_nu_mu * dpint[k][(mu, nu)];
                }
                for c in 0..6 {
                    qpat[iat][c] -= p_nu_mu * qpint[c][(mu, nu)];
                }
            }
        }
        let mut e_band = 0.0;
        let mut e_pulay = 0.0;
        for i in 0..n_basis {
            for j in 0..n_basis {
                e_band += state.density[(i, j)] * h_mat[(i, j)];
                e_pulay -= state.energy_weighted_density[(i, j)] * s_mat[(i, j)];
            }
        }
        let mut e_elec = e_band + e_pulay;
        let mut e_scc = 0.0;
        for si in 0..n_shells {
            for sj in 0..n_shells {
                e_scc += gamma_sh[si][sj] * qsh[si] * qsh[sj];
            }
        }
        e_elec += 0.5 * e_scc;
        let mut e_3rd = 0.0;
        for sh in 0..n_shells {
            e_3rd += shells[sh].gam3_sh * qsh[sh].powi(3);
        }
        e_elec += e_3rd / 3.0;
        for iat in 0..n_atoms {
            let mut vd = [0.0f64; 3];
            let mut vq = [0.0f64; 6];
            for jat in 0..n_atoms {
                if iat == jat {
                    continue;
                }
                for k in 0..3 {
                    vd[k] += amat_sd[jat][iat][k] * qat[jat];
                    for l in 0..3 {
                        vd[k] += 0.5 * amat_dd[iat][jat][k][l] * dpat[jat][l];
                    }
                }
                for c in 0..6 {
                    vq[c] += amat_sq[iat][jat][c] * qat[jat];
                }
            }
            for k in 0..3 {
                e_elec += dpat[iat][k] * vd[k];
            }
            for c in 0..6 {
                e_elec += qpat[iat][c] * vq[c];
            }
            let p = gfn2_params::get_gfn2_params(elements[iat]).unwrap();
            let mut dk = 0.0;
            for k in 0..3 {
                dk += dpat[iat][k] * dpat[iat][k];
            }
            e_elec += p.dkernel * dk;
            let qp_scale: [f64; 6] = [1.0, 2.0, 1.0, 2.0, 2.0, 1.0];
            let mut qk = 0.0;
            for c in 0..6 {
                qk += qpat[iat][c] * qpat[iat][c] * qp_scale[c];
            }
            e_elec += p.qkernel * qk;
        }
        let weights = d4_model.weight_references(&qat);
        let e_d4 = d4_model.get_energy(&weights);
        e_elec += e_d4;
        let disp = d4_model.get_atm_energy(&pos_bohr);
        let xb = compute_halogen_bond_correction(elements, positions);
        let total = (e_elec + e_rep + disp + xb) * EV_PER_HARTREE;
        if let Some(out) = terms_out {
            *out = Gfn2FixedTerms {
                s_mat: s_mat.clone(),
                h_mat: h_mat.clone(),
                gamma: gamma_sh.clone(),
                qsh: qsh.clone(),
                qat: qat.clone(),
                dpat: dpat.clone(),
                qpat: qpat.clone(),
                amat_sd: amat_sd.clone(),
                amat_dd: amat_dd.clone(),
                amat_sq: amat_sq.clone(),
            };
        }
        return Ok(Gfn2Result {
            energy_unit: default_energy_unit_ev(),
            orbital_energies: Vec::new(),
            electronic_energy: e_elec * EV_PER_HARTREE,
            repulsive_energy: e_rep * EV_PER_HARTREE,
            dispersion_energy: disp * EV_PER_HARTREE,
            dispersion_2_body_energy: d4_model.get_energy(&weights) * EV_PER_HARTREE,
            halogen_bond_energy: xb * EV_PER_HARTREE,
            total_energy: total,
            n_basis,
            n_electrons,
            homo_energy: 0.0,
            lumo_energy: 0.0,
            gap: 0.0,
            mulliken_charges: qat,
            atomic_dipoles: Vec::new(),
            atomic_quadrupoles: Vec::new(),
            shell_charges: qsh,
            atomic_dipoles_raw: dpat,
            atomic_quadrupoles_raw: qpat,
            scc_iterations: 0,
            converged: true,
        });
    }

    let mut sh_charges = initial
        .map(|state| state.shell_charges.clone())
        .unwrap_or_else(|| vec![0.0f64; n_shells]); // shell-level Δq
    let mut final_density = DMatrix::zeros(n_basis, n_basis);
    let mut final_w = DMatrix::zeros(n_basis, n_basis);
    let mut atom_charges = vec![0.0f64; n_atoms]; // atom-level (for output)
    let mut orbital_energies = vec![0.0f64; n_basis];
    let mut coefficients = DMatrix::zeros(n_basis, n_basis);
    let mut converged = false;
    let mut scc_iter = 0;
    let mut prev_e_elec = 0.0f64;
    // Converged two-body SC-D4 energy (part of `electronic_energy`).
    let mut e_d4_2body_ha = 0.0f64;
    let mut sh_shifts = vec![0.0f64; n_shells];
    // AES multipole moments (per atom)
    let mut dpat = initial
        .map(|state| state.atomic_dipoles.clone())
        .unwrap_or_else(|| vec![[0.0f64; 3]; n_atoms]); // atomic dipole moments
    let mut qpat = initial
        .map(|state| state.atomic_quadrupoles.clone())
        .unwrap_or_else(|| vec![[0.0f64; 6]; n_atoms]); // atomic traceless quadrupoles
                                                        // AES multipole potentials (per atom)
    let mut vdp = vec![[0.0f64; 3]; n_atoms]; // dipole potential
    let mut vqp = vec![[0.0f64; 6]; n_atoms]; // quadrupole potential
    let mut vat_mp = vec![0.0f64; n_atoms]; // charge potential from multipoles

    // Broyden mixer (matching tblite exactly)
    // Mix all variables: [sh_charges, dpat_flat, qpat_flat]
    let mix_len = n_shells + n_atoms * 3 + n_atoms * 6;
    let mut mixer = super::broyden::BroydenMixer::new(mix_len, max_iter, 0.4);

    // Helper: flatten dpat/qpat into a contiguous Vec for mixer
    let flatten_multipoles = |sh: &[f64], dp: &[[f64; 3]], qp: &[[f64; 6]]| -> Vec<f64> {
        let mut v = Vec::with_capacity(mix_len);
        v.extend_from_slice(sh);
        for d in dp {
            v.extend_from_slice(d);
        }
        for q in qp {
            v.extend_from_slice(q);
        }
        v
    };

    for iter in 0..max_iter {
        scc_iter = iter + 1;

        // Broyden mixing: apply mixing step and retrieve mixed charges (for iter > 0)
        if iter > 0 {
            mixer.step().unwrap_or(());
            // Retrieve mixed values back into sh_charges, dpat, qpat
            let mut mixed = vec![0.0f64; mix_len];
            mixer.get(&mut mixed);
            sh_charges.copy_from_slice(&mixed[..n_shells]);
            for iat in 0..n_atoms {
                for k in 0..3 {
                    dpat[iat][k] = mixed[n_shells + iat * 3 + k];
                }
                for c in 0..6 {
                    qpat[iat][c] = mixed[n_shells + n_atoms * 3 + iat * 6 + c];
                }
            }
        }

        // Compute per-shell SCC potential: V_sh = Σ_{sh'} γ(sh,sh') * Δq_{sh'} + Γ_sh * Δq_sh²
        // (second-order + third-order derivative contribution to the Fock matrix)
        for i in 0..n_shells {
            sh_shifts[i] = 0.0;
            for j in 0..n_shells {
                sh_shifts[i] += gamma_sh[i][j] * sh_charges[j];
            }
            // Third-order contribution to the potential: d/dq(1/3 * Γ * Δq³) = Γ * Δq²
            sh_shifts[i] += shells[i].gam3_sh * sh_charges[i] * sh_charges[i];
        }

        // ── AES: Compute multipole potentials from current multipole moments ──
        // Aggregate atom charges from shell charges for AES
        let mut qat = vec![0.0f64; n_atoms];
        for sh in 0..n_shells {
            qat[shells[sh].atom] += sh_charges[sh];
        }
        // vdp = amat_sd @ qat + amat_dd @ dpat  (dipole potential)
        // vqp = amat_sq @ qat                    (quadrupole potential)
        // vat_mp = amat_sd^T @ dpat + amat_sq^T @ qpat  (charge potential from multipoles)
        for iat in 0..n_atoms {
            vdp[iat] = [0.0; 3];
            vqp[iat] = [0.0; 6];
            vat_mp[iat] = 0.0;
        }
        // My convention: amat_sd[iat][jat] = tblite amat_sd(:, jat, iat)
        // tblite: vdp(:, iat) = Σ_jat amat_sd(:, jat, iat) * qat(jat)
        //       = Σ_jat amat_sd[iat][jat][:] * qat[jat]
        // tblite: vat(iat) += Σ_jat amat_sd(:, jat, iat)^T . dpat(:, jat) [trans='T']
        //       = Σ_jat Σ_k amat_sd[iat][jat][k] * dpat[jat][k]
        for iat in 0..n_atoms {
            for jat in 0..n_atoms {
                if iat == jat {
                    continue;
                }
                for k in 0..3 {
                    // vdp[iat] += amat_sd[jat][iat] * qat[jat]  (no-transpose gemv contracts 3rd index)
                    vdp[iat][k] += amat_sd[jat][iat][k] * qat[jat];
                    // vdp[iat] += amat_dd[iat][jat] @ dpat[jat]
                    for l in 0..3 {
                        vdp[iat][k] += amat_dd[iat][jat][k][l] * dpat[jat][l];
                    }
                }
                for c in 0..6 {
                    // vqp[iat] += amat_sq[iat][jat] * qat[jat]
                    vqp[iat][c] += amat_sq[iat][jat][c] * qat[jat];
                }
                // vat_mp: gemv with trans='T' on amat_sd
                // vat(iat) += Σ_jat Σ_k amat_sd[iat][jat][k] * dpat[jat][k]
                for k in 0..3 {
                    vat_mp[iat] += amat_sd[iat][jat][k] * dpat[jat][k];
                }
                // vat(iat) += Σ_jat Σ_c amat_sq[iat][jat][c] * qpat[jat][c]
                for c in 0..6 {
                    vat_mp[iat] += amat_sq[iat][jat][c] * qpat[jat][c];
                }
            }
        }

        // Add kernel potentials: vdp += 2*dkernel*dpat, vqp += 2*qkernel*qpat*mpscale
        let qp_scale: [f64; 6] = [1.0, 2.0, 1.0, 2.0, 2.0, 1.0];
        for iat in 0..n_atoms {
            let p = gfn2_params::get_gfn2_params(elements[iat]).unwrap();
            for k in 0..3 {
                vdp[iat][k] += 2.0 * p.dkernel * dpat[iat][k];
            }
            for c in 0..6 {
                vqp[iat][c] += 2.0 * p.qkernel * qpat[iat][c] * qp_scale[c];
            }
        }

        // ── SC-D4 potential: add dispersion potential to atom-level charge potential ──
        let d4_weights = d4_model.weight_references(&qat);
        let d4_vat = d4_model.get_potential(&d4_weights);
        for iat in 0..n_atoms {
            vat_mp[iat] += d4_vat[iat];
        }

        // Build SCC Fock matrix with AES contribution:
        //   F(i,j) = H0(i,j) - 0.5*S(i,j)*(Vsh(i)+Vsh(j))
        //          - 0.5*S(i,j)*(vat_mp(ai)+vat_mp(aj))
        //          - 0.5*(Σ_k dpint_aboutA(k,i,j)*vdp(k,ai) + dpint_aboutB(k,i,j)*vdp(k,aj))
        //          - 0.5*(Σ_c qpint_aboutA(c,i,j)*vqp(c,ai) + qpint_aboutB(c,i,j)*vqp(c,aj))
        // where dpint[k][(i,j)] = about atom_of_i, dpint[k][(j,i)] = about atom_of_j
        let mut h_scc = DMatrix::zeros(n_basis, n_basis);
        for i in 0..n_basis {
            let shi = basis_to_shell[i];
            let ai = basis_map[i].0;
            // Diagonal: S_μμ = 1, both centers are the same atom
            let mut fii = h_mat[(i, i)] - sh_shifts[shi] - vat_mp[ai];
            for k in 0..3 {
                fii -= dpint[k][(i, i)] * vdp[ai][k];
            }
            for c in 0..6 {
                fii -= qpint[c][(i, i)] * vqp[ai][c];
            }
            h_scc[(i, i)] = fii;
            for j in (i + 1)..n_basis {
                let shj = basis_to_shell[j];
                let aj = basis_map[j].0;
                let mut fij =
                    h_mat[(i, j)] - 0.5 * s_mat[(i, j)] * (sh_shifts[shi] + sh_shifts[shj]);
                // AES charge potential from multipoles
                fij -= 0.5 * s_mat[(i, j)] * (vat_mp[ai] + vat_mp[aj]);
                // AES dipole integral contribution (non-symmetric integrals!)
                // dpint[k][(i,j)] = about ai, dpint[k][(j,i)] = about aj
                for k in 0..3 {
                    fij -= 0.5 * (dpint[k][(i, j)] * vdp[ai][k] + dpint[k][(j, i)] * vdp[aj][k]);
                }
                // AES quadrupole integral contribution (non-symmetric!)
                for c in 0..6 {
                    fij -= 0.5 * (qpint[c][(i, j)] * vqp[ai][c] + qpint[c][(j, i)] * vqp[aj][c]);
                }
                h_scc[(i, j)] = fij;
                h_scc[(j, i)] = fij;
            }
        }

        // Solve HC = SCε via Löwdin orthogonalization
        let f_prime = &s_half_inv * &h_scc * &s_half_inv;
        let eigen = f_prime.symmetric_eigen();

        let mut indices: Vec<usize> = (0..n_basis).collect();
        indices.sort_by(|&a, &b| {
            eigen.eigenvalues[a]
                .partial_cmp(&eigen.eigenvalues[b])
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        for (new_idx, &old_idx) in indices.iter().enumerate() {
            orbital_energies[new_idx] = eigen.eigenvalues[old_idx];
        }

        let c_prime = &eigen.eigenvectors;
        let c_full = &s_half_inv * c_prime;
        for new_idx in 0..n_basis {
            let old_idx = indices[new_idx];
            for i in 0..n_basis {
                coefficients[(i, new_idx)] = c_full[(i, old_idx)];
            }
        }

        // Build density matrix using Fermi occupation numbers
        // nel_per_spin = n_electrons / 2 (restricted case)
        let nel_per_spin = n_electrons as f64 / 2.0;
        let (focc, ts) = get_fermi_filling(&orbital_energies, nel_per_spin, ELECTRONIC_KT);
        let mut density = DMatrix::zeros(n_basis, n_basis);
        for i in 0..n_basis {
            for j in 0..n_basis {
                let mut val = 0.0;
                for k in 0..n_basis {
                    val += focc[k] * coefficients[(i, k)] * coefficients[(j, k)];
                }
                density[(i, j)] = 2.0 * val; // factor 2 for spin
            }
        }
        let mut w_mat = DMatrix::zeros(n_basis, n_basis);
        for k in 0..n_basis {
            let weight = 2.0 * focc[k] * orbital_energies[k];
            if weight.abs() < 1e-18 {
                continue;
            }
            for i in 0..n_basis {
                let ci = coefficients[(i, k)];
                for j in 0..n_basis {
                    w_mat[(i, j)] += weight * ci * coefficients[(j, k)];
                }
            }
        }
        final_density = density.clone();
        final_w = w_mat;

        // Shell-resolved Mulliken charges
        let ps = &density * &s_mat;
        let mut new_sh_charges = vec![0.0f64; n_shells];
        for mu in 0..n_basis {
            let sh = basis_to_shell[mu];
            new_sh_charges[sh] -= ps[(mu, mu)]; // subtract population
        }
        for sh in 0..n_shells {
            new_sh_charges[sh] += shells[sh].ref_occ; // Δq = ref_occ - pop
        }

        // ── AES: Compute Mulliken atomic multipoles from density ──
        // dpat(α, iat) = -Σ_{μ on iat} Σ_ν P(ν,μ) * dpint(α, μ, ν)
        //   where dpint(α, μ, ν) is about atom of μ (= iat)
        // qpat(c, iat) = -Σ_{μ on iat} Σ_ν P(ν,μ) * qpint(c, μ, ν)
        let mut new_dpat = vec![[0.0f64; 3]; n_atoms];
        let mut new_qpat = vec![[0.0f64; 6]; n_atoms];
        for mu in 0..n_basis {
            let iat = basis_map[mu].0;
            for nu in 0..n_basis {
                let p_nu_mu = density[(nu, mu)];
                if p_nu_mu.abs() < 1e-15 {
                    continue;
                }
                for k in 0..3 {
                    new_dpat[iat][k] -= p_nu_mu * dpint[k][(mu, nu)];
                }
                for c in 0..6 {
                    new_qpat[iat][c] -= p_nu_mu * qpint[c][(mu, nu)];
                }
            }
        }

        // Electronic energy (Hartree):
        //   E_elec = Tr(P * H0) + E_SCC_shell + E_3rd + E_AES
        let mut e_band = 0.0; // Tr(P * H0)
        for i in 0..n_basis {
            for j in 0..n_basis {
                e_band += density[(i, j)] * h_mat[(i, j)];
            }
        }
        let mut e_scc = 0.0;
        for si in 0..n_shells {
            for sj in 0..n_shells {
                e_scc += gamma_sh[si][sj] * new_sh_charges[si] * new_sh_charges[sj];
            }
        }
        e_scc *= 0.5;
        // Third-order energy: E_3rd = (1/3) * Σ_sh Γ_sh * Δq_sh³
        let mut e_3rd = 0.0;
        for sh in 0..n_shells {
            e_3rd += shells[sh].gam3_sh * new_sh_charges[sh].powi(3);
        }
        e_3rd /= 3.0;

        // AES energy: E_AES = Σ_iat (dpat · vd + qpat · vq) + E_kernel
        // where vd = amat_sd @ qat + 0.5 * amat_dd @ dpat
        // and vq = amat_sq @ qat
        let mut new_qat = vec![0.0f64; n_atoms];
        for sh in 0..n_shells {
            new_qat[shells[sh].atom] += new_sh_charges[sh];
        }
        let mut e_aes = 0.0;
        // Compute vd and vq for energy (without kernel)
        for iat in 0..n_atoms {
            let mut vd_iat = [0.0f64; 3];
            let mut vq_iat = [0.0f64; 6];
            for jat in 0..n_atoms {
                if iat == jat {
                    continue;
                }
                for k in 0..3 {
                    vd_iat[k] += amat_sd[jat][iat][k] * new_qat[jat];
                    for l in 0..3 {
                        vd_iat[k] += 0.5 * amat_dd[iat][jat][k][l] * new_dpat[jat][l];
                    }
                }
                for c in 0..6 {
                    vq_iat[c] += amat_sq[iat][jat][c] * new_qat[jat];
                }
            }
            for k in 0..3 {
                e_aes += new_dpat[iat][k] * vd_iat[k];
            }
            for c in 0..6 {
                e_aes += new_qpat[iat][c] * vq_iat[c];
            }
        }
        // Kernel energy: E_kernel_d = Σ dkernel * (dpat · dpat*mpscale)
        //                E_kernel_q = Σ qkernel * (qpat · qpat*mpscale)
        for iat in 0..n_atoms {
            let p = gfn2_params::get_gfn2_params(elements[iat]).unwrap();
            let mut dk_e = 0.0;
            for k in 0..3 {
                dk_e += new_dpat[iat][k] * new_dpat[iat][k];
            }
            e_aes += p.dkernel * dk_e;
            let mut qk_e = 0.0;
            for c in 0..6 {
                qk_e += new_qpat[iat][c] * new_qpat[iat][c] * qp_scale[c];
            }
            e_aes += p.qkernel * qk_e;
        }

        // Split AES energy into components for debugging
        let mut e_aes_dd = 0.0;
        let mut e_aes_sd = 0.0;
        let mut e_aes_sq = 0.0;
        let mut e_aes_dk = 0.0;
        let mut e_aes_qk = 0.0;
        if debug_diag {
            for iat in 0..n_atoms {
                let mut vd_sd = [0.0f64; 3];
                let mut vd_dd = [0.0f64; 3];
                let mut vq_sq = [0.0f64; 6];
                for jat in 0..n_atoms {
                    if iat == jat {
                        continue;
                    }
                    for k in 0..3 {
                        vd_sd[k] += amat_sd[jat][iat][k] * new_qat[jat];
                        for l in 0..3 {
                            vd_dd[k] += 0.5 * amat_dd[iat][jat][k][l] * new_dpat[jat][l];
                        }
                    }
                    for c in 0..6 {
                        vq_sq[c] += amat_sq[iat][jat][c] * new_qat[jat];
                    }
                }
                for k in 0..3 {
                    e_aes_sd += new_dpat[iat][k] * vd_sd[k];
                    e_aes_dd += new_dpat[iat][k] * vd_dd[k];
                }
                for c in 0..6 {
                    e_aes_sq += new_qpat[iat][c] * vq_sq[c];
                }
                let p = gfn2_params::get_gfn2_params(elements[iat]).unwrap();
                let mut dk_e = 0.0;
                for k in 0..3 {
                    dk_e += new_dpat[iat][k] * new_dpat[iat][k];
                }
                e_aes_dk += p.dkernel * dk_e;
                let mut qk_e = 0.0;
                for c in 0..6 {
                    qk_e += new_qpat[iat][c] * new_qpat[iat][c] * qp_scale[c];
                }
                e_aes_qk += p.qkernel * qk_e;
            }
        }

        let e_elec = e_band + e_scc + e_3rd + e_aes + ts;

        // ── SC-D4 energy: add self-consistent pairwise dispersion to electronic energy ──
        let d4_w_energy = d4_model.weight_references(&new_qat);
        let e_d4_sc = d4_model.get_energy(&d4_w_energy);
        let e_elec = e_elec + e_d4_sc;
        e_d4_2body_ha = e_d4_sc;

        if debug_diag {
            let e_total_iter = e_elec + e_rep;
            eprintln!("SCC iter {}: e_total={:.12} e_band={:.12} e_scc={:.10} e_3rd={:.10} e_aes={:.10} e_d4_sc={:.10} ts={:.10}", 
                      scc_iter, e_total_iter, e_band, e_scc, e_3rd, e_aes, e_d4_sc, ts);
            eprintln!(
                "  AES breakdown: e_sd={:.10} e_dd={:.10} e_sq={:.10} e_dk={:.10} e_qk={:.10}",
                e_aes_sd, e_aes_dd, e_aes_sq, e_aes_dk, e_aes_qk
            );
            for iat in 0..n_atoms {
                eprintln!("  atom {}: dpat=[{:.8},{:.8},{:.8}] qpat=[{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}] q={:.12}",
                    iat, new_dpat[iat][0], new_dpat[iat][1], new_dpat[iat][2],
                    new_qpat[iat][0], new_qpat[iat][1], new_qpat[iat][2],
                    new_qpat[iat][3], new_qpat[iat][4], new_qpat[iat][5],
                    new_qat[iat]);
            }
        }

        // Convergence check (matching tblite: econv=1e-6, pconv=2e-5)
        let econv = convergence.0;
        let pconv = convergence.1;
        // Compute RMS residual for density convergence (same metric as tblite's mixer%get_error)
        let x_in_tmp = flatten_multipoles(&sh_charges, &dpat, &qpat);
        let x_out_tmp = flatten_multipoles(&new_sh_charges, &new_dpat, &new_qpat);
        let rms_dq: f64 = {
            let sum_sq: f64 = x_in_tmp
                .iter()
                .zip(x_out_tmp.iter())
                .map(|(i, o)| (o - i).powi(2))
                .sum();
            (sum_sq / mix_len as f64).sqrt()
        };
        let energy_conv = (e_elec - prev_e_elec).abs() < econv && iter > 0;
        let charge_conv = rms_dq < pconv;

        if energy_conv && charge_conv {
            converged = true;
            prev_e_elec = e_elec;
            sh_charges = new_sh_charges;
            dpat = new_dpat;
            qpat = new_qpat;
            break;
        }
        prev_e_elec = e_elec;

        // Broyden mixer: set current input, then diff with new output
        // tblite flow: set_mixer(q_in) BEFORE diag, diff_mixer(q_out) AFTER Mulliken
        // Here we do it at end of loop since q_in = sh_charges/dpat/qpat and q_out = new_*
        let x_in = flatten_multipoles(&sh_charges, &dpat, &qpat);
        mixer.set(&x_in);
        let x_out = flatten_multipoles(&new_sh_charges, &new_dpat, &new_qpat);
        mixer.diff(&x_out);
    }

    // Aggregate atom charges from shell charges
    for sh in 0..n_shells {
        atom_charges[shells[sh].atom] += sh_charges[sh];
    }

    let e_elec_ha = prev_e_elec;

    // ── D4 ATM three-body dispersion (non-SC, post-SCF, Hartree) ──
    let disp_ha = d4_model.get_atm_energy(&pos_bohr);

    // ── Halogen bond (Hartree) ──
    let xb_ha = compute_halogen_bond_correction(elements, positions);

    // ── Total energy (Hartree → eV) ──
    let total_ha = e_elec_ha + e_rep + disp_ha + xb_ha;

    // DEBUG: energy decomposition
    let orb_ev: Vec<f64> = orbital_energies
        .iter()
        .map(|e| e * EV_PER_HARTREE)
        .collect();
    let homo_idx = if n_occ > 0 { n_occ - 1 } else { 0 };
    let lumo_idx = n_occ.min(n_basis - 1);
    let homo_energy = orb_ev[homo_idx];
    let lumo_energy = if n_occ < n_basis {
        orb_ev[lumo_idx]
    } else {
        homo_energy
    };
    let gap = if n_occ < n_basis {
        lumo_energy - homo_energy
    } else {
        0.0
    };

    const AU_TO_DEBYE: f64 = 2.541746473;
    let atomic_dipoles_debye: Vec<[f64; 3]> = dpat
        .iter()
        .map(|d| [d[0] * AU_TO_DEBYE, d[1] * AU_TO_DEBYE, d[2] * AU_TO_DEBYE])
        .collect();

    if let Some(slot) = capture {
        *slot = Gfn2State {
            density: final_density,
            energy_weighted_density: final_w,
            shell_charges: sh_charges.clone(),
            atom_charges: atom_charges.clone(),
            dipoles: dpat.clone(),
            quadrupoles: qpat.clone(),
            ref_occ: shells.iter().map(|shell| shell.ref_occ).collect(),
            orbital_energies: orb_ev.clone(),
            total_energy: total_ha * EV_PER_HARTREE,
        };
    }

    Ok(Gfn2Result {
        energy_unit: default_energy_unit_ev(),
        orbital_energies: orb_ev,
        electronic_energy: e_elec_ha * EV_PER_HARTREE,
        repulsive_energy: e_rep * EV_PER_HARTREE,
        dispersion_energy: disp_ha * EV_PER_HARTREE,
        dispersion_2_body_energy: e_d4_2body_ha * EV_PER_HARTREE,
        halogen_bond_energy: xb_ha * EV_PER_HARTREE,
        total_energy: total_ha * EV_PER_HARTREE,
        n_basis,
        n_electrons,
        homo_energy,
        lumo_energy,
        gap,
        mulliken_charges: atom_charges,
        atomic_dipoles: atomic_dipoles_debye,
        atomic_quadrupoles: qpat.iter().map(|q| q[0] + q[2] + q[5]).collect(),
        shell_charges: sh_charges,
        atomic_dipoles_raw: dpat,
        atomic_quadrupoles_raw: qpat,
        scc_iterations: scc_iter,
        converged,
    })
}

/// Compute coordination numbers using the double-exponential counting function
/// as used in GFN2-xTB (mctc-lib `dexp` CN type).
///
///   count(R) = exp_count(ka, R, rc) * exp_count(kb, R, rc + r_shift)
///   exp_count(k, R, r0) = 1 / (1 + exp(-k * (r0/R - 1)))
///
/// with ka=10, kb=20, r_shift=2.0 bohr, cutoff=25.0 bohr.
/// Covalent radii: Pyykko & Atsumi 2009 scaled by 4/3 and converted to bohr
/// (same as mctc-lib `covalent_rad_d3`).
pub(crate) fn compute_coordination_numbers(elements: &[u8], pos_bohr: &[[f64; 3]]) -> Vec<f64> {
    let n = elements.len();
    const KA: f64 = 10.0; // steepness of first counting function
    const KB: f64 = 20.0; // steepness of second counting function
    const R_SHIFT: f64 = 2.0; // offset of second counting function (bohr)
    const CUTOFF: f64 = 25.0; // real-space cutoff (bohr)

    #[inline]
    fn exp_count(k: f64, r: f64, r0: f64) -> f64 {
        1.0 / (1.0 + (-k * (r0 / r - 1.0)).exp())
    }

    let mut cn = vec![0.0f64; n];
    for i in 0..n {
        let ri_cov = covalent_radius_d3_bohr(elements[i]);
        for j in (i + 1)..n {
            let rj_cov = covalent_radius_d3_bohr(elements[j]);
            let r_ij = dist_raw(&pos_bohr[i], &pos_bohr[j]);
            if !(0.1..=CUTOFF).contains(&r_ij) {
                continue;
            }
            let rc = ri_cov + rj_cov;
            let count = exp_count(KA, r_ij, rc) * exp_count(KB, r_ij, rc + R_SHIFT);
            cn[i] += count;
            cn[j] += count;
        }
    }
    cn
}

/// Shell atom and hardness metadata in GFN2 shell order.
pub(crate) fn gfn2_shell_meta(elements: &[u8]) -> (Vec<usize>, Vec<f64>) {
    let mut atoms = Vec::new();
    let mut hardness = Vec::new();
    for (iat, &z) in elements.iter().enumerate() {
        let p = gfn2_params::get_gfn2_params(z).unwrap();
        for sh in 0..p.nshell {
            atoms.push(iat);
            hardness.push(p.hubbard * p.shell_hubbard[sh]);
        }
    }
    (atoms, hardness)
}

/// Build the GFN2 isotropic Klopman-Ohno gamma matrix.
pub(crate) fn build_gamma_matrix(
    shell_atom: &[usize],
    shell_hardness: &[f64],
    positions: &[[f64; 3]],
) -> Vec<Vec<f64>> {
    let n = shell_atom.len();
    let mut gamma = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        gamma[i][i] = shell_hardness[i];
        for j in (i + 1)..n {
            let eta_avg = 0.5 * (shell_hardness[i] + shell_hardness[j]);
            let val = if shell_atom[i] == shell_atom[j] {
                eta_avg
            } else {
                let a = shell_atom[i];
                let b = shell_atom[j];
                let dx = positions[a][0] - positions[b][0];
                let dy = positions[a][1] - positions[b][1];
                let dz = positions[a][2] - positions[b][2];
                let r = (dx * dx + dy * dy + dz * dz).sqrt();
                1.0 / (r * r + eta_avg.powi(-2)).sqrt()
            };
            gamma[i][j] = val;
            gamma[j][i] = val;
        }
    }
    gamma
}

/// Analytic derivative of the GFN2 gamma matrix with respect to one atom
/// coordinate.  `out[i][j] = ∂γ_ij/∂R_{target,axis}`.
pub(crate) fn gamma_derivative(
    shell_atom: &[usize],
    shell_hardness: &[f64],
    positions: &[[f64; 3]],
    target: usize,
    axis: usize,
) -> Vec<Vec<f64>> {
    let n = shell_atom.len();
    let mut out = vec![vec![0.0f64; n]; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let a = shell_atom[i];
            let b = shell_atom[j];
            if a == b || (a != target && b != target) {
                continue;
            }
            let gam = 0.5 * (shell_hardness[i] + shell_hardness[j]);
            let dx = positions[a][0] - positions[b][0];
            let dy = positions[a][1] - positions[b][1];
            let dz = positions[a][2] - positions[b][2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            let u = [dx / r, dy / r, dz / r];
            let d = -(r * (r * r + gam.powi(-2)).powf(-1.5)) * u[axis];
            let d = if a == target { d } else { -d };
            out[i][j] = d;
            out[j][i] = d;
        }
    }
    out
}

/// Analytic derivative of the GFN2 dexp coordination numbers.
pub(crate) fn gfn2_cn_gradient(elements: &[u8], pos_bohr: &[[f64; 3]]) -> Vec<Vec<[f64; 3]>> {
    let n = elements.len();
    let mut out = vec![vec![[0.0f64; 3]; n]; n];
    const KA: f64 = 10.0;
    const KB: f64 = 20.0;
    const R_SHIFT: f64 = 2.0;
    for i in 0..n {
        let ri = covalent_radius_d3_bohr(elements[i]);
        for j in (i + 1)..n {
            let rj = covalent_radius_d3_bohr(elements[j]);
            let dx = pos_bohr[i][0] - pos_bohr[j][0];
            let dy = pos_bohr[i][1] - pos_bohr[j][1];
            let dz = pos_bohr[i][2] - pos_bohr[j][2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            if !(0.1..=25.0).contains(&r) {
                continue;
            }
            let rc = ri + rj;
            let rc2 = rc + R_SHIFT;
            let e1 = (-KA * (rc / r - 1.0)).exp();
            let f1 = 1.0 / (1.0 + e1);
            let e2 = (-KB * (rc2 / r - 1.0)).exp();
            let f2 = 1.0 / (1.0 + e2);
            let df1 = -KA * rc * e1 * f1 * f1 / (r * r);
            let df2 = -KB * rc2 * e2 * f2 * f2 / (r * r);
            let dcount = df1 * f2 + f1 * df2;
            let u = [dx / r, dy / r, dz / r];
            for k in 0..3 {
                let d = dcount * u[k];
                out[i][i][k] += d;
                out[i][j][k] -= d;
                out[j][i][k] += d;
                out[j][j][k] -= d;
            }
        }
    }
    out
}

/// Derivative of `mrad(CN)`.
pub(crate) fn mrad_cn_derivative(elements: &[u8], cn: &[f64]) -> Vec<f64> {
    elements
        .iter()
        .enumerate()
        .map(|(i, &z)| {
            let p = gfn2_params::get_gfn2_params(z).unwrap();
            let arg = cn[i] - p.mp_vcn - gfn2_params::MP_SHIFT;
            let e = (-gfn2_params::MP_KEXP_MULTI * arg).exp();
            (gfn2_params::MP_RMAX - p.mp_rad) * gfn2_params::MP_KEXP_MULTI * e / (1.0 + e).powi(2)
        })
        .collect()
}

/// Derivatives of the GFN2 overlap, dipole and quadrupole integral matrices.
pub(crate) struct Gfn2IntegralDerivatives {
    pub(crate) ds: Vec<DMatrix<f64>>,
    pub(crate) d_dp: [Vec<DMatrix<f64>>; 3],
    pub(crate) d_qp: [Vec<DMatrix<f64>>; 6],
}

/// Analytic `dS`, `d⟨r⟩` and `d⟨rr⟩` for the GFN2 basis, indexed by
/// `3 * atom + axis`.
pub(crate) fn gfn2_integral_derivatives(
    elements: &[u8],
    pos_bohr: &[[f64; 3]],
) -> Gfn2IntegralDerivatives {
    let basis_map = build_gfn2_basis_map(elements);
    let n = basis_map.len();
    let n_atoms = elements.len();
    let mut ds = vec![DMatrix::zeros(n, n); 3 * n_atoms];
    let mut d_dp = std::array::from_fn(|_| vec![DMatrix::zeros(n, n); 3 * n_atoms]);
    let mut d_qp = std::array::from_fn(|_| vec![DMatrix::zeros(n, n); 3 * n_atoms]);
    for i in 0..n {
        let (a, sha, la, ma) = basis_map[i];
        let pa = gfn2_params::get_gfn2_params(elements[a]).unwrap();
        for j in (i + 1)..n {
            let (b, shb, lb, mb) = basis_map[j];
            if a == b {
                continue;
            }
            let pb = gfn2_params::get_gfn2_params(elements[b]).unwrap();
            let za = pa.slater[sha];
            let zb = pb.slater[shb];
            if za < 1e-10 || zb < 1e-10 {
                continue;
            }
            let g = super::sto_overlap::sto_multipole_gradient(
                pa.pqn[sha],
                la,
                ma,
                za,
                &pos_bohr[a],
                pa.ngauss[sha],
                pb.pqn[shb],
                lb,
                mb,
                zb,
                &pos_bohr[b],
                pb.ngauss[shb],
            );
            let sij = g.overlap_value;
            let dij = g.dipole_value;
            let rab = [
                pos_bohr[a][0] - pos_bohr[b][0],
                pos_bohr[a][1] - pos_bohr[b][1],
                pos_bohr[a][2] - pos_bohr[b][2],
            ];
            for axis in 0..3 {
                ds[3 * a + axis][(i, j)] = g.overlap[axis];
                ds[3 * a + axis][(j, i)] = g.overlap[axis];
                ds[3 * b + axis][(i, j)] = g.overlap[3 + axis];
                ds[3 * b + axis][(j, i)] = g.overlap[3 + axis];
            }
            for k in 0..3 {
                for axis in 0..3 {
                    let da = g.dipole[k][axis];
                    let db = g.dipole[k][3 + axis];
                    d_dp[k][3 * a + axis][(i, j)] = da;
                    d_dp[k][3 * b + axis][(i, j)] = db;
                    let drab_a = if axis == k { 1.0 } else { 0.0 };
                    let drab_b = if axis == k { -1.0 } else { 0.0 };
                    d_dp[k][3 * a + axis][(j, i)] = da + drab_a * sij + rab[k] * g.overlap[axis];
                    d_dp[k][3 * b + axis][(j, i)] =
                        db + drab_b * sij + rab[k] * g.overlap[3 + axis];
                }
            }
            let shift_grad = |axis: usize, a_side: bool| -> [f64; 6] {
                let d_rab = |k: usize| -> f64 {
                    if a_side {
                        if axis == k {
                            1.0
                        } else {
                            0.0
                        }
                    } else if axis == k {
                        -1.0
                    } else {
                        0.0
                    }
                };
                let dd = |k: usize| -> f64 {
                    if a_side {
                        g.dipole[k][axis]
                    } else {
                        g.dipole[k][3 + axis]
                    }
                };
                let ds_axis = if a_side {
                    g.overlap[axis]
                } else {
                    g.overlap[3 + axis]
                };
                let mut out = [0.0f64; 6];
                out[0] = 2.0 * (dd(0) * rab[0] + dij[0] * d_rab(0))
                    + ds_axis * rab[0] * rab[0]
                    + sij * 2.0 * rab[0] * d_rab(0);
                out[1] = dd(0) * rab[1]
                    + dij[0] * d_rab(1)
                    + dd(1) * rab[0]
                    + dij[1] * d_rab(0)
                    + ds_axis * rab[0] * rab[1]
                    + sij * (d_rab(0) * rab[1] + rab[0] * d_rab(1));
                out[2] = 2.0 * (dd(1) * rab[1] + dij[1] * d_rab(1))
                    + ds_axis * rab[1] * rab[1]
                    + sij * 2.0 * rab[1] * d_rab(1);
                out[3] = dd(0) * rab[2]
                    + dij[0] * d_rab(2)
                    + dd(2) * rab[0]
                    + dij[2] * d_rab(0)
                    + ds_axis * rab[0] * rab[2]
                    + sij * (d_rab(0) * rab[2] + rab[0] * d_rab(2));
                out[4] = dd(1) * rab[2]
                    + dij[1] * d_rab(2)
                    + dd(2) * rab[1]
                    + dij[2] * d_rab(1)
                    + ds_axis * rab[1] * rab[2]
                    + sij * (d_rab(1) * rab[2] + rab[1] * d_rab(2));
                out[5] = 2.0 * (dd(2) * rab[2] + dij[2] * d_rab(2))
                    + ds_axis * rab[2] * rab[2]
                    + sij * 2.0 * rab[2] * d_rab(2);
                out
            };
            for axis in 0..3 {
                let sa = shift_grad(axis, true);
                let sb = shift_grad(axis, false);
                let tra = 0.5 * (sa[0] + sa[2] + sa[5]);
                let trb = 0.5 * (sb[0] + sb[2] + sb[5]);
                for c in 0..6 {
                    let ta = if c == 0 || c == 2 || c == 5 { tra } else { 0.0 };
                    let tb = if c == 0 || c == 2 || c == 5 { trb } else { 0.0 };
                    d_qp[c][3 * a + axis][(j, i)] = g.quadrupole[c][axis] + 1.5 * sa[c] - ta;
                    d_qp[c][3 * b + axis][(j, i)] = g.quadrupole[c][3 + axis] + 1.5 * sb[c] - tb;
                }
            }
            for c in 0..6 {
                for axis in 0..3 {
                    d_qp[c][3 * a + axis][(i, j)] = g.quadrupole[c][axis];
                    d_qp[c][3 * b + axis][(i, j)] = g.quadrupole[c][3 + axis];
                }
            }
        }
    }
    Gfn2IntegralDerivatives { ds, d_dp, d_qp }
}

/// Density-dependent fixed-term derivatives: shell/atom charges and atomic
/// multipoles.
pub(crate) struct Gfn2DensityDerivatives {
    pub(crate) dqsh: Vec<Vec<f64>>,
    pub(crate) dqat: Vec<Vec<f64>>,
    pub(crate) ddpat: Vec<Vec<[f64; 3]>>,
    pub(crate) dqpat: Vec<Vec<[f64; 6]>>,
}

/// Contract `dS`, `d⟨r⟩` and `d⟨rr⟩` with the fixed density.
pub(crate) fn gfn2_density_derivatives(
    elements: &[u8],
    density: &DMatrix<f64>,
    integ: &Gfn2IntegralDerivatives,
) -> Gfn2DensityDerivatives {
    let basis_map = build_gfn2_basis_map(elements);
    let n_basis = basis_map.len();
    let n_atoms = elements.len();
    let mut basis_to_shell = vec![0usize; n_basis];
    let mut shell_atom = Vec::new();
    let mut shell = 0usize;
    for (iat, &z) in elements.iter().enumerate() {
        let p = gfn2_params::get_gfn2_params(z).unwrap();
        for sh in 0..p.nshell {
            let l = p.ang_shell[sh];
            for mu in 0..n_basis {
                if basis_map[mu].0 == iat && basis_map[mu].1 == sh {
                    basis_to_shell[mu] = shell;
                }
            }
            let _ = l;
            shell_atom.push(iat);
            shell += 1;
        }
    }
    let n_shells = shell;
    let n_targets = 3 * n_atoms;
    let mut dqsh = vec![vec![0.0f64; n_shells]; n_targets];
    let mut dqat = vec![vec![0.0f64; n_atoms]; n_targets];
    let mut ddpat = vec![vec![[0.0f64; 3]; n_atoms]; n_targets];
    let mut dqpat = vec![vec![[0.0f64; 6]; n_atoms]; n_targets];
    for t in 0..n_targets {
        for mu in 0..n_basis {
            let sh_mu = basis_to_shell[mu];
            for nu in 0..n_basis {
                let dsv = integ.ds[t][(mu, nu)];
                if dsv != 0.0 {
                    dqsh[t][sh_mu] -= density[(mu, nu)] * dsv;
                }
                let p_mu_nu = density[(nu, mu)];
                if p_mu_nu.abs() < 1e-18 {
                    continue;
                }
                let iat = basis_map[mu].0;
                for k in 0..3 {
                    ddpat[t][iat][k] -= p_mu_nu * integ.d_dp[k][t][(mu, nu)];
                }
                for c in 0..6 {
                    dqpat[t][iat][c] -= p_mu_nu * integ.d_qp[c][t][(mu, nu)];
                }
            }
        }
        for sh in 0..n_shells {
            dqat[t][shell_atom[sh]] += dqsh[t][sh];
        }
    }
    Gfn2DensityDerivatives {
        dqsh,
        dqat,
        ddpat,
        dqpat,
    }
}

/// Derivatives of the three AES interaction matrices with respect to every
/// Cartesian coordinate.
pub(crate) struct AesDerivatives {
    pub(crate) d_sd: Vec<Vec<Vec<[f64; 3]>>>,
    pub(crate) d_dd: Vec<Vec<Vec<[[f64; 3]; 3]>>>,
    pub(crate) d_sq: Vec<Vec<Vec<[f64; 6]>>>,
}

/// Analytic derivatives of `amat_sd`, `amat_dd` and `amat_sq`, including the
/// CN response of the pairwise damping radii.
pub(crate) fn aes_matrix_derivatives(
    elements: &[u8],
    positions: &[[f64; 3]],
    cn: &[f64],
) -> AesDerivatives {
    let n = elements.len();
    let dcn = gfn2_cn_gradient(elements, positions);
    let dmrad = mrad_cn_derivative(elements, cn);
    let mut mrad = vec![0.0f64; n];
    for i in 0..n {
        let p = gfn2_params::get_gfn2_params(elements[i]).unwrap();
        let arg = cn[i] - p.mp_vcn - gfn2_params::MP_SHIFT;
        let e = (-gfn2_params::MP_KEXP_MULTI * arg).exp();
        mrad[i] = p.mp_rad + (gfn2_params::MP_RMAX - p.mp_rad) / (1.0 + e);
    }
    let zero_sd = [0.0f64; 3];
    let zero_dd = [[0.0f64; 3]; 3];
    let zero_sq = [0.0f64; 6];
    let mut d_sd = vec![vec![vec![zero_sd; n]; n]; 3 * n];
    let mut d_dd = vec![vec![vec![zero_dd; n]; n]; 3 * n];
    let mut d_sq = vec![vec![vec![zero_sq; n]; n]; 3 * n];
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            let v = [
                positions[i][0] - positions[j][0],
                positions[i][1] - positions[j][1],
                positions[i][2] - positions[j][2],
            ];
            let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            let u = [v[0] / r, v[1] / r, v[2] / r];
            let g3 = r.powi(-3);
            let g5 = r.powi(-5);
            let rr = 0.5 * (mrad[j] + mrad[i]) / r;
            let fdmp3 = 1.0 / (1.0 + 6.0 * rr.powf(gfn2_params::MP_DMP3));
            let fdmp5 = 1.0 / (1.0 + 6.0 * rr.powf(gfn2_params::MP_DMP5));
            for t in 0..n {
                for axis in 0..3 {
                    let dv = if t == i {
                        [
                            if axis == 0 { 1.0 } else { 0.0 },
                            if axis == 1 { 1.0 } else { 0.0 },
                            if axis == 2 { 1.0 } else { 0.0 },
                        ]
                    } else if t == j {
                        [
                            if axis == 0 { -1.0 } else { 0.0 },
                            if axis == 1 { -1.0 } else { 0.0 },
                            if axis == 2 { -1.0 } else { 0.0 },
                        ]
                    } else {
                        [0.0; 3]
                    };
                    let dr = if t == i {
                        u[axis]
                    } else if t == j {
                        -u[axis]
                    } else {
                        0.0
                    };
                    let dmi = dmrad[i] * dcn[i][t][axis];
                    let dmj = dmrad[j] * dcn[j][t][axis];
                    let drr = 0.5 * (dmi + dmj) / r - 0.5 * (mrad[i] + mrad[j]) * dr / (r * r);
                    let dg3 = -3.0 * r.powi(-4) * dr;
                    let dg5 = -5.0 * r.powi(-6) * dr;
                    let dfdmp3 = -6.0
                        * gfn2_params::MP_DMP3
                        * rr.powf(gfn2_params::MP_DMP3 - 1.0)
                        * fdmp3
                        * fdmp3
                        * drr;
                    let dfdmp5 = -6.0
                        * gfn2_params::MP_DMP5
                        * rr.powf(gfn2_params::MP_DMP5 - 1.0)
                        * fdmp5
                        * fdmp5
                        * drr;
                    let da3 = dg3 * fdmp3 + g3 * dfdmp3;
                    let da5 = dg5 * fdmp5 + g5 * dfdmp5;
                    let idx = 3 * t + axis;
                    for k in 0..3 {
                        d_sd[idx][i][j][k] = dv[k] * g3 * fdmp3 + v[k] * da3;
                    }
                    for a in 0..3 {
                        for b in 0..3 {
                            let bval = if a == b { g3 } else { 0.0 } - 3.0 * v[a] * v[b] * g5;
                            let db = if a == b { dg3 } else { 0.0 }
                                - 3.0 * (dv[a] * v[b] + v[a] * dv[b]) * g5
                                - 3.0 * v[a] * v[b] * dg5;
                            d_dd[idx][i][j][a][b] = db * fdmp5 + bval * dfdmp5;
                        }
                    }
                    let mut dq = [0.0f64; 6];
                    dq[0] = 2.0 * v[0] * dv[0] * g5 * fdmp5 + v[0] * v[0] * da5;
                    dq[1] =
                        2.0 * (dv[0] * v[1] + v[0] * dv[1]) * g5 * fdmp5 + 2.0 * v[0] * v[1] * da5;
                    dq[2] = 2.0 * v[1] * dv[1] * g5 * fdmp5 + v[1] * v[1] * da5;
                    dq[3] =
                        2.0 * (dv[0] * v[2] + v[0] * dv[2]) * g5 * fdmp5 + 2.0 * v[0] * v[2] * da5;
                    dq[4] =
                        2.0 * (dv[1] * v[2] + v[1] * dv[2]) * g5 * fdmp5 + 2.0 * v[1] * v[2] * da5;
                    dq[5] = 2.0 * v[2] * dv[2] * g5 * fdmp5 + v[2] * v[2] * da5;
                    d_sq[idx][i][j] = dq;
                }
            }
        }
    }
    AesDerivatives { d_sd, d_dd, d_sq }
}

/// Analytic derivative of the GFN2 H0 matrix.
pub(crate) fn gfn2_h0_derivatives(
    elements: &[u8],
    pos_bohr: &[[f64; 3]],
    cn: &[f64],
    dcn: &[Vec<[f64; 3]>],
    s_mat: &DMatrix<f64>,
    ds: &[DMatrix<f64>],
) -> Vec<DMatrix<f64>> {
    let basis_map = build_gfn2_basis_map(elements);
    let n = basis_map.len();
    let n_atoms = elements.len();
    let mut dh = vec![DMatrix::zeros(n, n); 3 * n_atoms];
    let se: Vec<f64> = (0..n)
        .map(|i| {
            let (atom, sh, _, _) = basis_map[i];
            let p = gfn2_params::get_gfn2_params(elements[atom]).unwrap();
            (p.selfenergy[sh] - p.kcn[sh] * cn[atom]) * EV_TO_HARTREE
        })
        .collect();
    for i in 0..n {
        let (a, sha, la, _) = basis_map[i];
        let pa = gfn2_params::get_gfn2_params(elements[a]).unwrap();
        for t in 0..n_atoms {
            for axis in 0..3 {
                dh[3 * t + axis][(i, i)] = -pa.kcn[sha] * EV_TO_HARTREE * dcn[a][t][axis];
            }
        }
        for j in (i + 1)..n {
            let (b, shb, lb, _) = basis_map[j];
            if a == b {
                continue;
            }
            let pb = gfn2_params::get_gfn2_params(elements[b]).unwrap();
            let zi = pa.slater[sha];
            let zj = pb.slater[shb];
            let zij = (2.0 * (zi * zj).sqrt() / (zi + zj)).sqrt();
            let den = pa.pauling_en - pb.pauling_en;
            let enp = 1.0 + 0.02 * den * den;
            let k = gfn2_params::kshell_factor(la, lb);
            let dx = pos_bohr[a][0] - pos_bohr[b][0];
            let dy = pos_bohr[a][1] - pos_bohr[b][1];
            let dz = pos_bohr[a][2] - pos_bohr[b][2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            let u = [dx / r, dy / r, dz / r];
            let rad_sum = pa.atomic_rad + pb.atomic_rad;
            let rr = (r / rad_sum).sqrt();
            let shpoly = (1.0 + pa.shpoly[sha] * rr) * (1.0 + pb.shpoly[shb] * rr);
            let s = s_mat[(i, j)];
            for t in 0..n_atoms {
                let drr_axis = |axis: usize| -> f64 {
                    if t == a {
                        u[axis] / (2.0 * rr * rad_sum)
                    } else if t == b {
                        -u[axis] / (2.0 * rr * rad_sum)
                    } else {
                        0.0
                    }
                };
                for axis in 0..3 {
                    let idx = 3 * t + axis;
                    let drr = drr_axis(axis);
                    let dshpoly = pa.shpoly[sha] * drr * (1.0 + pb.shpoly[shb] * rr)
                        + (1.0 + pa.shpoly[sha] * rr) * pb.shpoly[shb] * drr;
                    let dse_a = -pa.kcn[sha] * EV_TO_HARTREE * dcn[a][t][axis];
                    let dse_b = -pb.kcn[shb] * EV_TO_HARTREE * dcn[b][t][axis];
                    let dh_ij = 0.5 * (dse_a + dse_b) * s * zij * k * enp * shpoly
                        + 0.5
                            * (se[i] + se[j])
                            * (ds[idx][(i, j)] * zij * k * enp * shpoly
                                + s * zij * k * enp * dshpoly);
                    dh[idx][(i, j)] = dh_ij;
                    dh[idx][(j, i)] = dh_ij;
                }
            }
        }
    }
    dh
}

/// Build the GFN2 AES interaction matrices from positions and CNs.
#[allow(clippy::type_complexity)]
pub(crate) fn build_aes_matrices(
    elements: &[u8],
    positions: &[[f64; 3]],
    cn: &[f64],
) -> (
    Vec<Vec<[f64; 3]>>,
    Vec<Vec<[[f64; 3]; 3]>>,
    Vec<Vec<[f64; 6]>>,
) {
    let n = elements.len();
    let mut mrad = vec![0.0f64; n];
    for iat in 0..n {
        let p = gfn2_params::get_gfn2_params(elements[iat]).unwrap();
        let arg = cn[iat] - p.mp_vcn - gfn2_params::MP_SHIFT;
        let t1 = (-gfn2_params::MP_KEXP_MULTI * arg).exp();
        mrad[iat] = p.mp_rad + (gfn2_params::MP_RMAX - p.mp_rad) / (1.0 + t1);
    }
    let mut amat_sd = vec![vec![[0.0f64; 3]; n]; n];
    let mut amat_dd = vec![vec![[[0.0f64; 3]; 3]; n]; n];
    let mut amat_sq = vec![vec![[0.0f64; 6]; n]; n];
    for iat in 0..n {
        for jat in 0..n {
            if iat == jat {
                continue;
            }
            let vec3 = [
                positions[iat][0] - positions[jat][0],
                positions[iat][1] - positions[jat][1],
                positions[iat][2] - positions[jat][2],
            ];
            let r1 = (vec3[0] * vec3[0] + vec3[1] * vec3[1] + vec3[2] * vec3[2]).sqrt();
            let g1 = 1.0 / r1;
            let g3 = g1 * g1 * g1;
            let g5 = g3 * g1 * g1;
            let rr = 0.5 * (mrad[jat] + mrad[iat]) * g1;
            let fdmp3 = 1.0 / (1.0 + 6.0 * rr.powf(gfn2_params::MP_DMP3));
            let fdmp5 = 1.0 / (1.0 + 6.0 * rr.powf(gfn2_params::MP_DMP5));
            for k in 0..3 {
                amat_sd[iat][jat][k] = vec3[k] * g3 * fdmp3;
            }
            for a in 0..3 {
                for b in 0..3 {
                    let mut val = -3.0 * vec3[a] * vec3[b] * g5 * fdmp5;
                    if a == b {
                        val += g3 * fdmp5;
                    }
                    amat_dd[iat][jat][a][b] = val;
                }
            }
            amat_sq[iat][jat] = [
                vec3[0] * vec3[0] * g5 * fdmp5,
                2.0 * vec3[0] * vec3[1] * g5 * fdmp5,
                vec3[1] * vec3[1] * g5 * fdmp5,
                2.0 * vec3[0] * vec3[2] * g5 * fdmp5,
                2.0 * vec3[1] * vec3[2] * g5 * fdmp5,
                vec3[2] * vec3[2] * g5 * fdmp5,
            ];
        }
    }
    (amat_sd, amat_dd, amat_sq)
}

/// D3 covalent radii in bohr for CN computation.
/// Pyykko & Atsumi 2009 (metals decreased 10%) scaled by 4/3
/// (matching mctc-lib `covalent_rad_d3` from `covrad.f90`).
fn covalent_radius_d3_bohr(z: u8) -> f64 {
    // Values from mctc-lib covrad.f90 (covalent_rad_2009), NOT atomicrad.f90
    let r_angstrom = match z {
        1 => 0.32,  // H
        2 => 0.46,  // He
        3 => 1.20,  // Li
        4 => 0.94,  // Be
        5 => 0.77,  // B
        6 => 0.75,  // C
        7 => 0.71,  // N
        8 => 0.63,  // O
        9 => 0.64,  // F
        10 => 0.67, // Ne
        11 => 1.40, // Na
        12 => 1.25, // Mg
        13 => 1.13, // Al
        14 => 1.04, // Si
        15 => 1.10, // P
        16 => 1.02, // S
        17 => 0.99, // Cl
        18 => 0.96, // Ar
        22 => 1.22, // Ti
        24 => 1.10, // Cr
        25 => 1.07, // Mn
        26 => 1.04, // Fe
        27 => 1.00, // Co
        28 => 0.99, // Ni
        29 => 1.01, // Cu
        30 => 1.09, // Zn
        35 => 1.14, // Br
        44 => 1.13, // Ru
        46 => 1.08, // Pd
        47 => 1.15, // Ag
        53 => 1.32, // I
        78 => 1.12, // Pt
        79 => 1.13, // Au
        _ => 1.20,
    };
    (4.0 / 3.0) * r_angstrom * ANGSTROM_TO_BOHR
}

/// GFN2-xTB gamma matrix (atom-level, kept for reference).
#[allow(dead_code)]
fn build_gfn2_gamma(elements: &[u8], positions: &[[f64; 3]]) -> Vec<Vec<f64>> {
    let n = elements.len();
    let mut gm = vec![vec![0.0f64; n]; n];
    for a in 0..n {
        let pa = gfn2_params::get_gfn2_params(elements[a]).unwrap();
        // Self-interaction: γ_AA = η_A (Hartree)
        gm[a][a] = pa.hubbard;
        for b in (a + 1)..n {
            let pb = gfn2_params::get_gfn2_params(elements[b]).unwrap();
            let r_bohr = distance_bohr(&positions[a], &positions[b]);
            // γ_AB = 1/√(R² + (1/η_avg)²), η_avg = (η_A + η_B)/2
            let eta_avg = 0.5 * (pa.hubbard + pb.hubbard);
            let gamma = 1.0 / (r_bohr.powi(2) + (1.0 / eta_avg).powi(2)).sqrt();
            gm[a][b] = gamma;
            gm[b][a] = gamma;
        }
    }
    gm
}

/// GFN2-xTB repulsion energy (Hartree).
///
/// V = Σ_{A>B} Z_eff_A × Z_eff_B / R × exp(−(α_A·α_B·R)^(kexp/2))
pub(crate) fn compute_gfn2_repulsion(elements: &[u8], positions: &[[f64; 3]]) -> f64 {
    let n = elements.len();
    let mut e_rep = 0.0;
    for i in 0..n {
        let pi = gfn2_params::get_gfn2_params(elements[i]).unwrap();
        for j in (i + 1)..n {
            let pj = gfn2_params::get_gfn2_params(elements[j]).unwrap();
            let r_bohr = distance_bohr(&positions[i], &positions[j]);
            if r_bohr < 0.2 {
                continue;
            }
            // kexp_light only when BOTH atoms are light (H/He, Z ≤ 2)
            // tblite: merge(kexp, kexp_light, izp > 2 .or. jzp > 2)
            let either_heavy = elements[i] > 2 || elements[j] > 2;
            let kexp = if either_heavy {
                gfn2_params::REP_KEXP
            } else {
                gfn2_params::REP_KEXP_LIGHT
            };
            let rexp = gfn2_params::REP_REXP;
            // Geometric mean of alpha, product of zeff (tblite convention)
            let alpha_pair = (pi.rep_alpha * pj.rep_alpha).sqrt();
            let zeff_pair = pi.rep_zeff * pj.rep_zeff;
            // E = zeff * exp(-alpha * R^kexp) / R^rexp
            let r1k = r_bohr.powf(kexp);
            let exa = (-alpha_pair * r1k).exp();
            let r1r = r_bohr.powf(rexp);
            let e_pair = zeff_pair * exa / r1r;
            e_rep += e_pair;
        }
    }
    e_rep
}

/// D4 dispersion: charge-dependent C6 coefficients (returns Hartree).
#[allow(dead_code)]
fn compute_d4_dispersion(elements: &[u8], positions: &[[f64; 3]], charges: &[f64]) -> f64 {
    let n = elements.len();
    let mut e_disp = 0.0;

    let s6 = gfn2_params::D4_S6;
    let s8 = gfn2_params::D4_S8;
    let a1 = gfn2_params::D4_A1;
    let a2_bohr = gfn2_params::D4_A2 * ANGSTROM_TO_BOHR;

    for i in 0..n {
        for j in (i + 1)..n {
            let r_bohr = distance_bohr(&positions[i], &positions[j]);
            if !(0.2..=95.0).contains(&r_bohr) {
                continue;
            }

            let q_scale_i = (-0.08 * charges[i].powi(2)).exp();
            let q_scale_j = (-0.08 * charges[j].powi(2)).exp();

            let c6_base = get_c6_d4(elements[i], elements[j]);
            let c6 = c6_base * q_scale_i * q_scale_j;
            let q_ij = get_r2r4_d4(elements[i]) * get_r2r4_d4(elements[j]);
            let c8 = 3.0 * c6 * q_ij * q_ij;

            let r0 = (c8 / (c6 + 1e-30)).sqrt();
            let f6 = 1.0 / (r_bohr.powi(6) + (a1 * r0 + a2_bohr).powi(6));
            let f8 = 1.0 / (r_bohr.powi(8) + (a1 * r0 + a2_bohr).powi(8));

            e_disp -= s6 * c6 * f6 + s8 * c8 * f8;
        }
    }

    e_disp // Hartree
}

/// Halogen bond correction (returns Hartree).
pub(crate) fn compute_halogen_bond_correction(elements: &[u8], positions: &[[f64; 3]]) -> f64 {
    let n = elements.len();
    let mut e_xb = 0.0;

    let halogens = [17u8, 35, 53];
    let bases = [7u8, 8, 16];

    for i in 0..n {
        if !halogens.contains(&elements[i]) {
            continue;
        }
        let bonded_atom = (0..n).filter(|&k| k != i).min_by(|&a, &b| {
            let da = dist(&positions[i], &positions[a]);
            let db = dist(&positions[i], &positions[b]);
            da.partial_cmp(&db).unwrap_or(std::cmp::Ordering::Equal)
        });

        for j in 0..n {
            if i == j || !bases.contains(&elements[j]) {
                continue;
            }
            let dx = positions[i][0] - positions[j][0];
            let dy = positions[i][1] - positions[j][1];
            let dz = positions[i][2] - positions[j][2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            if r > 4.0 {
                continue;
            }
            let r0 = get_xb_r0(elements[i], elements[j]);
            let strength = get_xb_strength(elements[i]);

            let cos2_theta = if let Some(r_atom) = bonded_atom {
                let rx = positions[i][0] - positions[r_atom][0];
                let ry = positions[i][1] - positions[r_atom][1];
                let rz = positions[i][2] - positions[r_atom][2];
                let r_ri = (rx * rx + ry * ry + rz * rz).sqrt();
                if r_ri > 0.01 && r > 0.01 {
                    let cos_theta = -(rx * dx + ry * dy + rz * dz) / (r_ri * r);
                    cos_theta.powi(2)
                } else {
                    1.0
                }
            } else {
                1.0
            };

            let x = r / r0;
            let damp = 1.0 / (1.0 + (-20.0 * (x - 1.0)).exp());
            e_xb -= strength * damp * cos2_theta * (-2.0 * (r - r0).powi(2)).exp();
        }
    }

    e_xb // Hartree
}

fn dist(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

fn get_xb_r0(z_hal: u8, z_base: u8) -> f64 {
    let r_hal = match z_hal {
        17 => 1.75,
        35 => 1.85,
        53 => 1.98,
        _ => 1.80,
    };
    let r_base = match z_base {
        7 => 1.55,
        8 => 1.52,
        16 => 1.80,
        _ => 1.60,
    };
    r_hal + r_base
}

fn get_xb_strength(z_hal: u8) -> f64 {
    match z_hal {
        17 => 0.005,
        35 => 0.010,
        53 => 0.015,
        _ => 0.005,
    }
}

#[allow(dead_code)]
fn get_c6_d4(z1: u8, z2: u8) -> f64 {
    let c6_1 = atomic_c6_d4(z1);
    let c6_2 = atomic_c6_d4(z2);
    (2.0 * c6_1 * c6_2) / (c6_1 + c6_2 + 1e-30)
}

#[allow(dead_code)]
fn atomic_c6_d4(z: u8) -> f64 {
    match z {
        1 => 6.5,
        6 => 46.6,
        7 => 24.2,
        8 => 15.6,
        9 => 9.52,
        14 => 305.0,
        15 => 185.0,
        16 => 134.0,
        17 => 94.6,
        35 => 162.0,
        53 => 408.0,
        22 => 1044.0,
        24 => 602.0,
        25 => 552.0,
        26 => 482.0,
        27 => 408.0,
        28 => 373.0,
        29 => 253.0,
        30 => 284.0,
        _ => 50.0,
    }
}

fn get_r2r4_d4(z: u8) -> f64 {
    match z {
        1 => 2.00,
        6 => 3.09,
        7 => 2.71,
        8 => 2.44,
        9 => 1.91,
        14 => 4.17,
        15 => 3.63,
        16 => 3.49,
        17 => 3.01,
        35 => 3.47,
        53 => 4.38,
        _ => 3.0,
    }
}

pub fn compute_gfn2_gradient_fixed_density(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<super::gradients::XtbGradientResult, String> {
    compute_gfn2_gradient_fixed_density_charged(elements, positions, 0)
}

/// GFN2-xTB fixed-density gradient with an explicit total molecular charge.
pub fn compute_gfn2_gradient_fixed_density_charged(
    elements: &[u8],
    positions: &[[f64; 3]],
    charge: i32,
) -> Result<super::gradients::XtbGradientResult, String> {
    let (_reference, state) = solve_gfn2_with_state_charged(elements, positions, charge)?;
    let fixed = Gfn2FixedState {
        density: state.density.clone(),
        energy_weighted_density: state.energy_weighted_density.clone(),
        ref_occ: state.ref_occ.clone(),
    };
    // Shell gam3 values in basis order (for the third-order term).
    let mut shell_gam3 = Vec::new();
    for &z in elements {
        let p = gfn2_params::get_gfn2_params(z).unwrap();
        for sh in 0..p.nshell {
            let l = p.ang_shell[sh];
            let kind_idx = (p.kind as usize).saturating_sub(1);
            shell_gam3.push(p.gam3 * GAM3_SHELL[(l as usize).min(3)][kind_idx]);
        }
    }
    let ref_terms = solve_gfn2_fixed_terms(elements, positions, &fixed)?;
    let n_shells = ref_terms.qsh.len();
    let mut vsh0 = vec![0.0; n_shells];
    for i in 0..n_shells {
        for j in 0..n_shells {
            vsh0[i] += ref_terms.gamma[i][j] * ref_terms.qsh[j];
        }
    }
    let bohr_per_angstrom = ANGSTROM_TO_BOHR;
    let rep_grad0 = compute_gfn2_repulsion_gradient(elements, positions);
    let (_, xb_gradient_ref) = compute_halogen_bond_gradient_dual(elements, positions);
    let pos_bohr_ref: Vec<[f64; 3]> = positions
        .iter()
        .map(|p| {
            [
                p[0] * bohr_per_angstrom,
                p[1] * bohr_per_angstrom,
                p[2] * bohr_per_angstrom,
            ]
        })
        .collect();
    let d4_model_ref = super::d4::D4Model::new(elements, &pos_bohr_ref);
    let (_, d4_two_ref, d4_qgrad_ref) =
        d4_model_ref.get_energy_gradient(&pos_bohr_ref, &ref_terms.qat);
    let (_, d4_atm_ref) = d4_model_ref.get_atm_energy_gradient(&pos_bohr_ref);
    let n_atoms = elements.len();
    let n_basis = ref_terms.s_mat.nrows();
    let cn_ref = compute_coordination_numbers(elements, &pos_bohr_ref);
    let dcn_ref = gfn2_cn_gradient(elements, &pos_bohr_ref);
    let integ = gfn2_integral_derivatives(elements, &pos_bohr_ref);
    let dh_ref = gfn2_h0_derivatives(
        elements,
        &pos_bohr_ref,
        &cn_ref,
        &dcn_ref,
        &ref_terms.s_mat,
        &integ.ds,
    );
    let dens_deriv = gfn2_density_derivatives(elements, &state.density, &integ);
    let aes_deriv = aes_matrix_derivatives(elements, &pos_bohr_ref, &cn_ref);
    let (shell_atom, shell_hardness) = gfn2_shell_meta(elements);
    let ga = aes_gradient(
        elements,
        &ref_terms.qat,
        &ref_terms.dpat,
        &ref_terms.qpat,
        &ref_terms.amat_sd,
        &ref_terms.amat_dd,
        &ref_terms.amat_sq,
    );
    let compute_row = |atom: usize| -> Result<[f64; 3], String> {
        let mut row = [0.0f64; 3];
        for axis in 0..3 {
            let idx = 3 * atom + axis;
            let mut d_band = 0.0;
            let mut d_pulay = 0.0;
            for i in 0..n_basis {
                for j in 0..n_basis {
                    d_band += state.density[(i, j)] * dh_ref[idx][(i, j)];
                    d_pulay -= state.energy_weighted_density[(i, j)] * integ.ds[idx][(i, j)];
                }
            }
            let dgam = gamma_derivative(&shell_atom, &shell_hardness, &pos_bohr_ref, atom, axis);
            let mut d_gamma = 0.0;
            let mut d_qterm = 0.0;
            let mut d_e3 = 0.0;
            for i in 0..n_shells {
                d_qterm += vsh0[i] * dens_deriv.dqsh[idx][i];
                d_e3 += shell_gam3[i] * ref_terms.qsh[i].powi(2) * dens_deriv.dqsh[idx][i];
                for j in 0..n_shells {
                    d_gamma += 0.5 * ref_terms.qsh[i] * dgam[i][j] * ref_terms.qsh[j];
                }
            }
            let mut d_aes = 0.0;
            for j in 0..n_atoms {
                d_aes += ga.dq[j] * dens_deriv.dqat[idx][j];
                for k in 0..3 {
                    d_aes += ga.dd[j][k] * dens_deriv.ddpat[idx][j][k];
                }
                for c in 0..6 {
                    d_aes += ga.dq4[j][c] * dens_deriv.dqpat[idx][j][c];
                }
            }
            for i in 0..n_atoms {
                for j in 0..n_atoms {
                    if i == j {
                        continue;
                    }
                    for k in 0..3 {
                        d_aes += ga.d_sd[i][j][k] * aes_deriv.d_sd[idx][i][j][k];
                    }
                    for k in 0..3 {
                        for l in 0..3 {
                            d_aes += ga.d_dd[i][j][k][l] * aes_deriv.d_dd[idx][i][j][k][l];
                        }
                    }
                    for c in 0..6 {
                        d_aes += ga.d_sq[i][j][c] * aes_deriv.d_sq[idx][i][j][c];
                    }
                }
            }
            let direct_ha_bohr = d_band + d_pulay + d_gamma + d_qterm + d_e3 + d_aes;
            let mut d4_q = 0.0;
            for j in 0..n_atoms {
                d4_q += d4_qgrad_ref[j] * dens_deriv.dqat[idx][j];
            }
            let d4_ha_bohr = d4_two_ref[atom][axis] + d4_atm_ref[atom][axis] + d4_q;
            let d_rep = rep_grad0[atom][axis] * EV_PER_HARTREE;
            let d_xb = xb_gradient_ref[atom][axis];
            row[axis] = direct_ha_bohr * EV_PER_HARTREE * bohr_per_angstrom
                + d4_ha_bohr * EV_PER_HARTREE * bohr_per_angstrom
                + d_rep
                + d_xb;
        }
        Ok(row)
    };
    #[cfg(feature = "parallel")]
    let mut gradients: Vec<[f64; 3]> = {
        use rayon::prelude::*;
        (0..n_atoms)
            .into_par_iter()
            .map(compute_row)
            .collect::<Result<Vec<_>, _>>()?
    };
    #[cfg(not(feature = "parallel"))]
    let mut gradients: Vec<[f64; 3]> = {
        let mut rows = Vec::with_capacity(n_atoms);
        for atom in 0..n_atoms {
            rows.push(compute_row(atom)?);
        }
        rows
    };
    super::solver::remove_rigid_body_modes(&mut gradients, positions);
    let energy = solve_gfn2_charged(elements, positions, charge)?.total_energy;
    Ok(super::gradients::XtbGradientResult { gradients, energy })
}

/// Pure AES energy from fixed multipoles and interaction matrices.
#[cfg(test)]
pub(crate) fn aes_energy(
    elements: &[u8],
    qat: &[f64],
    dpat: &[[f64; 3]],
    qpat: &[[f64; 6]],
    amat_sd: &[Vec<[f64; 3]>],
    amat_dd: &[Vec<[[f64; 3]; 3]>],
    amat_sq: &[Vec<[f64; 6]>],
) -> f64 {
    let n = elements.len();
    let qp_scale = [1.0, 2.0, 1.0, 2.0, 2.0, 1.0];
    let mut e = 0.0;
    for i in 0..n {
        let mut vd = [0.0; 3];
        let mut vq = [0.0; 6];
        for j in 0..n {
            if i == j {
                continue;
            }
            for k in 0..3 {
                vd[k] += amat_sd[j][i][k] * qat[j];
                for l in 0..3 {
                    vd[k] += 0.5 * amat_dd[i][j][k][l] * dpat[j][l];
                }
            }
            for c in 0..6 {
                vq[c] += amat_sq[i][j][c] * qat[j];
            }
        }
        for k in 0..3 {
            e += dpat[i][k] * vd[k];
        }
        for c in 0..6 {
            e += qpat[i][c] * vq[c];
        }
        let p = gfn2_params::get_gfn2_params(elements[i]).unwrap();
        for k in 0..3 {
            e += p.dkernel * dpat[i][k] * dpat[i][k];
        }
        for c in 0..6 {
            e += p.qkernel * qpat[i][c] * qpat[i][c] * qp_scale[c];
        }
    }
    e
}

/// Derivatives of `aes_energy` with respect to q, d, Q and the amat tensors.
pub(crate) struct AesGradient {
    pub(crate) dq: Vec<f64>,
    pub(crate) dd: Vec<[f64; 3]>,
    pub(crate) dq4: Vec<[f64; 6]>,
    pub(crate) d_sd: Vec<Vec<[f64; 3]>>,
    pub(crate) d_dd: Vec<Vec<[[f64; 3]; 3]>>,
    pub(crate) d_sq: Vec<Vec<[f64; 6]>>,
}

pub(crate) fn aes_gradient(
    elements: &[u8],
    qat: &[f64],
    dpat: &[[f64; 3]],
    qpat: &[[f64; 6]],
    amat_sd: &[Vec<[f64; 3]>],
    amat_dd: &[Vec<[[f64; 3]; 3]>],
    amat_sq: &[Vec<[f64; 6]>],
) -> AesGradient {
    let n = elements.len();
    let qp_scale = [1.0, 2.0, 1.0, 2.0, 2.0, 1.0];
    let mut dq = vec![0.0; n];
    let mut dd = vec![[0.0; 3]; n];
    let mut dq4 = vec![[0.0; 6]; n];
    let mut d_sd = vec![vec![[0.0; 3]; n]; n];
    let mut d_dd = vec![vec![[[0.0; 3]; 3]; n]; n];
    let mut d_sq = vec![vec![[0.0; 6]; n]; n];
    for j in 0..n {
        // gq
        for i in 0..n {
            if i == j {
                continue;
            }
            for k in 0..3 {
                dq[j] += dpat[i][k] * amat_sd[j][i][k];
            }
            for c in 0..6 {
                dq[j] += qpat[i][c] * amat_sq[i][j][c];
            }
        }
        // gd = vd_j + 0.5 Σ_{i≠j} d_i·A_dd[i][j] + kernel
        for i in 0..n {
            if i == j {
                continue;
            }
            for k in 0..3 {
                dd[j][k] += amat_sd[i][j][k] * qat[i];
                for l in 0..3 {
                    dd[j][k] += 0.5 * amat_dd[j][i][k][l] * dpat[i][l];
                }
            }
            for k in 0..3 {
                for l in 0..3 {
                    dd[j][l] += 0.5 * dpat[i][k] * amat_dd[i][j][k][l];
                }
            }
        }
        let p = gfn2_params::get_gfn2_params(elements[j]).unwrap();
        for k in 0..3 {
            dd[j][k] += 2.0 * p.dkernel * dpat[j][k];
        }
        // gQ
        for i in 0..n {
            if i == j {
                continue;
            }
            for c in 0..6 {
                dq4[j][c] += amat_sq[j][i][c] * qat[i];
            }
        }
        for c in 0..6 {
            dq4[j][c] += 2.0 * p.qkernel * qpat[j][c] * qp_scale[c];
        }
    }
    for i in 0..n {
        for j in 0..n {
            if i == j {
                continue;
            }
            for k in 0..3 {
                d_sd[j][i][k] = dpat[i][k] * qat[j];
            }
            for k in 0..3 {
                for l in 0..3 {
                    d_dd[i][j][k][l] = 0.5 * dpat[i][k] * dpat[j][l];
                }
            }
            for c in 0..6 {
                d_sq[i][j][c] = qpat[i][c] * qat[j];
            }
        }
    }
    AesGradient {
        dq,
        dd,
        dq4,
        d_sd,
        d_dd,
        d_sq,
    }
}

/// Analytic gradient of the GFN2 effective repulsion, in Hartree/Å.
pub(crate) fn compute_gfn2_repulsion_gradient(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let n = elements.len();
    let mut gradient = vec![[0.0f64; 3]; n];
    for i in 0..n {
        let pi = gfn2_params::get_gfn2_params(elements[i]).unwrap();
        for j in (i + 1)..n {
            let pj = gfn2_params::get_gfn2_params(elements[j]).unwrap();
            let dx = positions_angstrom[i][0] - positions_angstrom[j][0];
            let dy = positions_angstrom[i][1] - positions_angstrom[j][1];
            let dz = positions_angstrom[i][2] - positions_angstrom[j][2];
            let r_ang = (dx * dx + dy * dy + dz * dz).sqrt();
            if r_ang < 1e-12 {
                continue;
            }
            let r_bohr = r_ang * ANGSTROM_TO_BOHR;
            if r_bohr < 0.2 {
                continue;
            }
            let either_heavy = elements[i] > 2 || elements[j] > 2;
            let kexp = if either_heavy {
                gfn2_params::REP_KEXP
            } else {
                gfn2_params::REP_KEXP_LIGHT
            };
            let rexp = gfn2_params::REP_REXP;
            let alpha = (pi.rep_alpha * pj.rep_alpha).sqrt();
            let zeff = pi.rep_zeff * pj.rep_zeff;
            let exa = (-alpha * r_bohr.powf(kexp)).exp();
            let de_dr_bohr = zeff
                * exa
                * (-alpha * kexp * r_bohr.powf(kexp - 1.0) / r_bohr.powf(rexp)
                    - rexp / r_bohr.powf(rexp + 1.0));
            let scale = de_dr_bohr * ANGSTROM_TO_BOHR / r_ang;
            gradient[i][0] += scale * dx;
            gradient[i][1] += scale * dy;
            gradient[i][2] += scale * dz;
            gradient[j][0] -= scale * dx;
            gradient[j][1] -= scale * dy;
            gradient[j][2] -= scale * dz;
        }
    }
    gradient
}

/// Analytic gradient of the GFN2 halogen-bond correction using forward-mode
/// dual numbers over all coordinates.
pub(crate) fn compute_halogen_bond_gradient_dual(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> (f64, Vec<[f64; 3]>) {
    type D = DualDVec64;
    let n = elements.len();
    let dim = 3 * n;
    let pos: Vec<[D; 3]> = positions
        .iter()
        .enumerate()
        .map(|(i, p)| {
            [
                D::from_re(p[0]).derivative(dim, 3 * i),
                D::from_re(p[1]).derivative(dim, 3 * i + 1),
                D::from_re(p[2]).derivative(dim, 3 * i + 2),
            ]
        })
        .collect();
    let halogens = [17u8, 35, 53];
    let bases = [7u8, 8, 16];
    let mut energy = D::from_re(0.0);
    for i in 0..n {
        if !halogens.contains(&elements[i]) {
            continue;
        }
        // nearest neighbour index (real distances)
        let mut bonded: Option<usize> = None;
        let mut best = f64::INFINITY;
        for k in 0..n {
            if k == i {
                continue;
            }
            let dx = positions[i][0] - positions[k][0];
            let dy = positions[i][1] - positions[k][1];
            let dz = positions[i][2] - positions[k][2];
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            if d < best {
                best = d;
                bonded = Some(k);
            }
        }
        for j in 0..n {
            if i == j || !bases.contains(&elements[j]) {
                continue;
            }
            let dx = &pos[i][0] - &pos[j][0];
            let dy = &pos[i][1] - &pos[j][1];
            let dz = &pos[i][2] - &pos[j][2];
            let r = (&dx * &dx + &dy * &dy + &dz * &dz).sqrt();
            if r.re > 4.0 {
                continue;
            }
            let r0 = get_xb_r0(elements[i], elements[j]);
            let strength = get_xb_strength(elements[i]);
            let cos2 = if let Some(k) = bonded {
                let rx = &pos[i][0] - &pos[k][0];
                let ry = &pos[i][1] - &pos[k][1];
                let rz = &pos[i][2] - &pos[k][2];
                let r_ri = (rx.re * rx.re + ry.re * ry.re + rz.re * rz.re).sqrt();
                if r_ri > 0.01 && r.re > 0.01 {
                    let dot = -(rx * dx + ry * dy + rz * dz);
                    let cos = dot / (D::from_re(r_ri) * &r);
                    &cos * &cos
                } else {
                    D::from_re(1.0)
                }
            } else {
                D::from_re(1.0)
            };
            let x = &r / D::from_re(r0);
            let damp = D::from_re(1.0)
                / (D::from_re(1.0) + (D::from_re(-20.0) * (&x - D::from_re(1.0))).exp());
            let dr = &r - D::from_re(r0);
            let gauss = (D::from_re(-2.0) * &dr * &dr).exp();
            energy -= D::from_re(strength) * damp * cos2 * gauss;
        }
    }
    let eps = energy.eps.unwrap_generic(nalgebra::Dyn(dim), nalgebra::U1);
    let mut gradient = vec![[0.0f64; 3]; n];
    for i in 0..n {
        for k in 0..3 {
            gradient[i][k] = eps[(3 * i + k, 0)];
        }
    }
    (energy.re, gradient)
}

#[cfg(test)]
mod halogen_gradient_tests {
    use super::*;

    #[test]
    fn halogen_gradient_matches_finite_difference() {
        let elements = [6u8, 17, 8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [1.8, 0.0, 0.0],
            [2.9, 1.4, 0.0],
            [-0.6, 0.9, 0.0],
            [-0.6, -0.9, 0.0],
        ];
        let (_, grad) = compute_halogen_bond_gradient_dual(&elements, &positions);
        let h = 1.0e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut plus = positions.to_vec();
                let mut minus = positions.to_vec();
                plus[atom][axis] += h;
                minus[atom][axis] -= h;
                let fd = (compute_halogen_bond_correction(&elements, &plus)
                    - compute_halogen_bond_correction(&elements, &minus))
                    / (2.0 * h);
                assert!(
                    (grad[atom][axis] - fd).abs() < 1e-8,
                    "xb {atom},{axis}: {} vs {fd}",
                    grad[atom][axis]
                );
            }
        }
    }
}

#[cfg(test)]
mod aes_gradient_tests {
    use super::*;

    #[allow(clippy::type_complexity)]
    fn setup() -> (
        Vec<u8>,
        Vec<f64>,
        Vec<[f64; 3]>,
        Vec<[f64; 6]>,
        Vec<Vec<[f64; 3]>>,
        Vec<Vec<[[f64; 3]; 3]>>,
        Vec<Vec<[f64; 6]>>,
    ) {
        let elements = vec![1u8, 6, 7, 8];
        let n = elements.len();
        let qat = vec![0.3, -0.2, 0.1, -0.4];
        let mut dpat = vec![[0.0; 3]; n];
        let mut qpat = vec![[0.0; 6]; n];
        let mut asd = vec![vec![[0.0; 3]; n]; n];
        let mut add = vec![vec![[[0.0; 3]; 3]; n]; n];
        let mut asq = vec![vec![[0.0; 6]; n]; n];
        for i in 0..n {
            for k in 0..3 {
                dpat[i][k] = 0.05 * ((i + 1) as f64) * ((k + 1) as f64);
            }
            for c in 0..6 {
                qpat[i][c] = 0.02 * ((i + 1) as f64) * ((c + 1) as f64);
            }
            for j in 0..n {
                if i == j {
                    continue;
                }
                for k in 0..3 {
                    asd[i][j][k] = 0.01 * ((i + j + k + 1) as f64);
                }
                for k in 0..3 {
                    for l in 0..3 {
                        add[i][j][k][l] = 0.002 * ((i + j + k + l + 1) as f64);
                    }
                }
                for c in 0..6 {
                    asq[i][j][c] = 0.003 * ((i + j + c + 1) as f64);
                }
            }
        }
        (elements, qat, dpat, qpat, asd, add, asq)
    }

    #[test]
    fn aes_gradient_matches_finite_difference_of_aes_energy() {
        let (elements, qat, dpat, qpat, asd, add, asq) = setup();
        let grad = aes_gradient(&elements, &qat, &dpat, &qpat, &asd, &add, &asq);
        let h = 1.0e-6;
        let e0 = aes_energy(&elements, &qat, &dpat, &qpat, &asd, &add, &asq);
        for j in 0..qat.len() {
            let mut qp = qat.clone();
            let mut qm = qat.clone();
            qp[j] += h;
            qm[j] -= h;
            let fd = (aes_energy(&elements, &qp, &dpat, &qpat, &asd, &add, &asq)
                - aes_energy(&elements, &qm, &dpat, &qpat, &asd, &add, &asq))
                / (2.0 * h);
            assert!(
                (grad.dq[j] - fd).abs() < 1e-8,
                "q {j}: {} vs {}",
                grad.dq[j],
                fd
            );
        }
        for j in 0..dpat.len() {
            for k in 0..3 {
                let mut dp = dpat.clone();
                let mut dm = dpat.clone();
                dp[j][k] += h;
                dm[j][k] -= h;
                let fd = (aes_energy(&elements, &qat, &dp, &qpat, &asd, &add, &asq)
                    - aes_energy(&elements, &qat, &dm, &qpat, &asd, &add, &asq))
                    / (2.0 * h);
                assert!(
                    (grad.dd[j][k] - fd).abs() < 1e-8,
                    "d {j},{k}: {} vs {}",
                    grad.dd[j][k],
                    fd
                );
            }
        }
        for j in 0..qpat.len() {
            for c in 0..6 {
                let mut qp = qpat.clone();
                let mut qm = qpat.clone();
                qp[j][c] += h;
                qm[j][c] -= h;
                let fd = (aes_energy(&elements, &qat, &dpat, &qp, &asd, &add, &asq)
                    - aes_energy(&elements, &qat, &dpat, &qm, &asd, &add, &asq))
                    / (2.0 * h);
                assert!(
                    (grad.dq4[j][c] - fd).abs() < 1e-8,
                    "Q {j},{c}: {} vs {}",
                    grad.dq4[j][c],
                    fd
                );
            }
        }
        for i in 0..asd.len() {
            for j in 0..asd.len() {
                if i == j {
                    continue;
                }
                for k in 0..3 {
                    let mut ap = asd.clone();
                    let mut am = asd.clone();
                    ap[i][j][k] += h;
                    am[i][j][k] -= h;
                    let fd = (aes_energy(&elements, &qat, &dpat, &qpat, &ap, &add, &asq)
                        - aes_energy(&elements, &qat, &dpat, &qpat, &am, &add, &asq))
                        / (2.0 * h);
                    assert!(
                        (grad.d_sd[i][j][k] - fd).abs() < 1e-8,
                        "sd {i},{j},{k}: {} vs {}",
                        grad.d_sd[i][j][k],
                        fd
                    );
                }
            }
        }
        let _ = e0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gfn2_water() {
        let elements = vec![8u8, 1, 1];
        let positions = vec![
            [0.0, 0.0, 0.117],
            [0.0, 0.757, -0.469],
            [0.0, -0.757, -0.469],
        ];
        let result = solve_gfn2(&elements, &positions);
        assert!(result.is_ok());
        let r = result.unwrap();
        assert!(r.total_energy.is_finite());
        assert!(r.dispersion_energy.is_finite());
        assert!(r.gap > 0.0);
    }

    #[test]
    fn test_gfn2_energy_decomposition() {
        let elements = vec![8u8, 1, 1];
        let positions = vec![
            [0.0, 0.0, 0.117],
            [0.0, 0.757, -0.469],
            [0.0, -0.757, -0.469],
        ];
        let r = solve_gfn2(&elements, &positions).unwrap();
        eprintln!("=== H2O GFN2 Decomposition ===");
        eprintln!("  E_elec:  {:.6} Ha", r.electronic_energy / 27.2114);
        eprintln!("  E_rep:   {:.6} Ha", r.repulsive_energy / 27.2114);
        eprintln!("  E_disp:  {:.6} Ha", r.dispersion_energy / 27.2114);
        eprintln!("  E_xb:    {:.6} Ha", r.halogen_bond_energy / 27.2114);
        eprintln!(
            "  E_total: {:.6} Ha  (tblite: -5.070370 Ha)",
            r.total_energy / 27.2114
        );
        eprintln!(
            "  n_basis={}, n_elec={}, SCC={}, conv={}",
            r.n_basis, r.n_electrons, r.scc_iterations, r.converged
        );
        eprintln!("  charges: {:?}", r.mulliken_charges);

        // H2 test
        let h2_r = solve_gfn2(&[1u8, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]]).unwrap();
        eprintln!("=== H2 GFN2 Decomposition ===");
        eprintln!("  E_elec:  {:.6} Ha", h2_r.electronic_energy / 27.2114);
        eprintln!("  E_rep:   {:.6} Ha", h2_r.repulsive_energy / 27.2114);
        eprintln!("  E_disp:  {:.6} Ha", h2_r.dispersion_energy / 27.2114);
        eprintln!(
            "  E_total: {:.6} Ha  (tblite: -0.981984 Ha)",
            h2_r.total_energy / 27.2114
        );
    }

    #[test]
    fn test_gfn2_dispersion() {
        // Test D4 charge-dependent dispersion
        let elements = vec![6u8, 6];
        let positions = vec![[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
        let charges = vec![0.0, 0.0];
        let e_neutral = compute_d4_dispersion(&elements, &positions, &charges);

        let charges_polar = vec![0.5, -0.5];
        let e_polar = compute_d4_dispersion(&elements, &positions, &charges_polar);

        // Charged atoms should have reduced dispersion
        assert!(e_polar.abs() < e_neutral.abs());
    }

    #[test]
    fn test_gfn2_h2_detailed_debug() {
        let elements = vec![1u8, 1];
        let positions = vec![[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let r = solve_gfn2(&elements, &positions).unwrap();
        let e_ha = r.total_energy / EV_PER_HARTREE;
        eprintln!("=== H2 Detailed ===");
        eprintln!("  E_elec:  {:.10} Ha", r.electronic_energy / EV_PER_HARTREE);
        eprintln!("  E_rep:   {:.10} Ha", r.repulsive_energy / EV_PER_HARTREE);
        eprintln!("  E_disp:  {:.10} Ha", r.dispersion_energy / EV_PER_HARTREE);
        eprintln!("  E_total: {:.10} Ha  (tblite: -0.9819836925 Ha)", e_ha);
        eprintln!(
            "  error:   {:.6}%",
            (e_ha - (-0.9819836925)).abs() / 0.9819836925 * 100.0
        );

        // Now manually compute overlap and H0 for H2 to check
        use crate::xtb::solver::ANGSTROM_TO_BOHR;
        let pos_bohr: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| {
                [
                    p[0] * ANGSTROM_TO_BOHR,
                    p[1] * ANGSTROM_TO_BOHR,
                    p[2] * ANGSTROM_TO_BOHR,
                ]
            })
            .collect();
        let r_bohr = dist_raw(&pos_bohr[0], &pos_bohr[1]);
        eprintln!("  R(H-H): {:.10} bohr ({:.6} Å)", r_bohr, 0.74);

        let p = gfn2_params::get_gfn2_params(1).unwrap();
        eprintln!(
            "  H slater: {:.6}, pqn: {}, ngauss: {}",
            p.slater[0], p.pqn[0], p.ngauss[0]
        );
        eprintln!(
            "  H selfenergy: {:.6} eV = {:.10} Ha",
            p.selfenergy[0],
            p.selfenergy[0] * EV_TO_HARTREE
        );
        eprintln!("  H kcn: {:.6} eV", p.kcn[0]);
        eprintln!("  H pauling_en: {:.4}", p.pauling_en);
        eprintln!("  H shpoly[0]: {:.10}", p.shpoly[0]);
        eprintln!("  H atomic_rad: {:.10} bohr", p.atomic_rad);
        eprintln!("  H hubbard: {:.10} Ha", p.hubbard);
        eprintln!("  H shell_hubbard[0]: {:.10}", p.shell_hubbard[0]);

        // Overlap S12
        let s12 = crate::xtb::sto_overlap::sto_overlap_with_ng(
            p.pqn[0],
            0,
            0,
            p.slater[0],
            &pos_bohr[0],
            p.ngauss[0],
            p.pqn[0],
            0,
            0,
            p.slater[0],
            &pos_bohr[1],
            p.ngauss[0],
        );
        eprintln!("  S12 overlap: {:.10}", s12);

        // zij factor
        let zij =
            (2.0_f64 * (p.slater[0] * p.slater[0]).sqrt() / (p.slater[0] + p.slater[0])).sqrt();
        eprintln!("  zij: {:.10} (should be 1.0 for same element)", zij);

        // enp factor
        let den = p.pauling_en - p.pauling_en;
        let enp = 1.0 + 0.02 * den * den;
        eprintln!("  enp: {:.10} (should be 1.0 for same element)", enp);

        // kshell
        let k = gfn2_params::kshell_factor(0, 0);
        eprintln!("  kshell(s,s): {:.10}", k);

        // Compute CN
        let cn = compute_coordination_numbers(&elements, &pos_bohr);
        eprintln!("  CN: [{:.10}, {:.10}]", cn[0], cn[1]);

        // SE_eff with CN shift
        let se_eff = (p.selfenergy[0] - p.kcn[0] * cn[0]) * EV_TO_HARTREE;
        eprintln!(
            "  SE_eff: {:.10} Ha = {:.6} eV",
            se_eff,
            se_eff / EV_TO_HARTREE
        );

        // shpoly
        let rad_sum = p.atomic_rad + p.atomic_rad;
        let rr = (r_bohr / rad_sum).sqrt();
        let shpoly = (1.0 + p.shpoly[0] * rr) * (1.0 + p.shpoly[0] * rr);
        eprintln!("  rr: {:.10}", rr);
        eprintln!("  shpoly: {:.10}", shpoly);

        // H0_12 = 0.5 * (SE_eff_1 + SE_eff_2) * S12 * zij * k * enp * shpoly
        let h12 = 0.5 * (se_eff + se_eff) * s12 * zij * k * enp * shpoly;
        eprintln!("  H0_12: {:.10} Ha", h12);
        eprintln!("  H0_11 = SE_eff = {:.10} Ha", se_eff);

        // Exact eigenvalues of 2x2 system
        let h11 = se_eff;
        let s_diag = 1.0;
        eprintln!("  --- 2x2 generalized eigenvalue ---");
        eprintln!("  H = [[{:.8}, {:.8}], [{:.8}, {:.8}]]", h11, h12, h12, h11);
        eprintln!(
            "  S = [[{:.8}, {:.8}], [{:.8}, {:.8}]]",
            s_diag, s12, s12, s_diag
        );

        // Eigenvalues of H*c = e*S*c for 2x2 symmetric:
        // e_bond = (H11 + H12) / (1 + S12)
        // e_anti = (H11 - H12) / (1 - S12)
        let e_bond = (h11 + h12) / (1.0 + s12);
        let e_anti = (h11 - h12) / (1.0 - s12);
        eprintln!("  E_bond = {:.10} Ha, E_anti = {:.10} Ha", e_bond, e_anti);
        eprintln!("  E_elec(H0) = 2 * E_bond = {:.10} Ha", 2.0 * e_bond);
    }

    #[test]
    fn test_gfn2_acetylene_debug() {
        // C2H2 (acetylene): H-C≡C-H along z-axis
        // C≡C = 1.203 Å, C-H = 1.060 Å
        let elements = vec![6u8, 6, 1, 1];
        let positions = vec![
            [0.0, 0.0, -1.203 / 2.0],
            [0.0, 0.0, 1.203 / 2.0],
            [0.0, 0.0, -(1.203 / 2.0 + 1.060)],
            [0.0, 0.0, 1.203 / 2.0 + 1.060],
        ];
        let r = solve_gfn2(&elements, &positions).unwrap();
        let e_ha = r.total_energy / EV_PER_HARTREE;
        eprintln!("=== C2H2 (Acetylene) GFN2 ===");
        eprintln!("  E_elec:  {:.10} Ha", r.electronic_energy / EV_PER_HARTREE);
        eprintln!("  E_rep:   {:.10} Ha", r.repulsive_energy / EV_PER_HARTREE);
        eprintln!("  E_disp:  {:.10} Ha", r.dispersion_energy / EV_PER_HARTREE);
        eprintln!("  E_total: {:.10} Ha  (tblite: -5.2064375858 Ha)", e_ha);
        eprintln!(
            "  error:   {:.6}%",
            (e_ha - (-5.2064375858)).abs() / 5.2064375858 * 100.0
        );
        eprintln!(
            "  n_basis={}, n_elec={}, SCC={}, conv={}",
            r.n_basis, r.n_electrons, r.scc_iterations, r.converged
        );
        eprintln!("  charges: {:?}", r.mulliken_charges);
        eprintln!(
            "  HOMO: {:.6} eV, LUMO: {:.6} eV, gap: {:.6} eV",
            r.homo_energy, r.lumo_energy, r.gap
        );
    }

    #[test]
    fn dispersion_decomposition_is_reported() {
        let conf = crate::embed("Cc1ccccc1", 42);
        let pos: Vec<[f64; 3]> = conf.coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let r = solve_gfn2(&conf.elements, &pos).unwrap();
        assert!(r.dispersion_2_body_energy.is_finite());
        assert!(
            r.dispersion_2_body_energy <= 0.0,
            "{}",
            r.dispersion_2_body_energy
        );
        assert!(r.dispersion_energy.is_finite());
    }

    #[test]
    fn atomic_dipoles_are_in_debye() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let r = solve_gfn2(&elements, &positions).unwrap();
        const AU_TO_DEBYE: f64 = 2.541746473;
        for (deb, raw) in r.atomic_dipoles.iter().zip(r.atomic_dipoles_raw.iter()) {
            for k in 0..3 {
                assert!((deb[k] - raw[k] * AU_TO_DEBYE).abs() < 1e-12);
            }
        }
    }
}

#[cfg(test)]
mod analytic_deriv_tests {
    use super::*;

    fn water() -> (Vec<u8>, Vec<[f64; 3]>) {
        (
            vec![8, 1, 1],
            vec![[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
        )
    }

    #[test]
    fn gamma_derivative_matches_fd() {
        let (elements, positions) = water();
        let pos: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| {
                [
                    p[0] * ANGSTROM_TO_BOHR,
                    p[1] * ANGSTROM_TO_BOHR,
                    p[2] * ANGSTROM_TO_BOHR,
                ]
            })
            .collect();
        let (atoms, hardness) = gfn2_shell_meta(&elements);
        let gamma = build_gamma_matrix(&atoms, &hardness, &pos);
        let h = 1.0e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut pp = pos.clone();
                let mut pm = pos.clone();
                pp[atom][axis] += h;
                pm[atom][axis] -= h;
                let gp = build_gamma_matrix(&atoms, &hardness, &pp);
                let gm = build_gamma_matrix(&atoms, &hardness, &pm);
                let d = gamma_derivative(&atoms, &hardness, &pos, atom, axis);
                for i in 0..gamma.len() {
                    for j in 0..gamma.len() {
                        let fd = (gp[i][j] - gm[i][j]) / (2.0 * h);
                        assert!(
                            (d[i][j] - fd).abs() < 1e-8,
                            "gamma {atom},{axis} {i},{j}: {} vs {fd}",
                            d[i][j]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn integral_derivatives_match_sh_fd() {
        let (elements, positions) = water();
        let (_res, state) = solve_gfn2_with_state_charged(&elements, &positions, 0).unwrap();
        let fixed = Gfn2FixedState {
            density: state.density.clone(),
            energy_weighted_density: state.energy_weighted_density.clone(),
            ref_occ: state.ref_occ.clone(),
        };
        let base = solve_gfn2_fixed_terms(&elements, &positions, &fixed).unwrap();
        let pos_bohr: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| {
                [
                    p[0] * ANGSTROM_TO_BOHR,
                    p[1] * ANGSTROM_TO_BOHR,
                    p[2] * ANGSTROM_TO_BOHR,
                ]
            })
            .collect();
        let integ = gfn2_integral_derivatives(&elements, &pos_bohr);
        let h_ang = 1.0e-5;
        let hb = h_ang * ANGSTROM_TO_BOHR;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut pp = positions.clone();
                let mut pm = positions.clone();
                pp[atom][axis] += h_ang;
                pm[atom][axis] -= h_ang;
                let tp = solve_gfn2_fixed_terms(&elements, &pp, &fixed).unwrap();
                let tm = solve_gfn2_fixed_terms(&elements, &pm, &fixed).unwrap();
                for i in 0..base.s_mat.nrows() {
                    for j in 0..base.s_mat.ncols() {
                        let fd = (tp.s_mat[(i, j)] - tm.s_mat[(i, j)]) / (2.0 * hb);
                        let d = integ.ds[3 * atom + axis][(i, j)];
                        assert!(
                            (d - fd).abs() < 1e-8,
                            "dS {atom},{axis} {i},{j}: {d} vs {fd}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn density_derivatives_match_fd() {
        let (elements, positions) = water();
        let (_res, state) = solve_gfn2_with_state_charged(&elements, &positions, 0).unwrap();
        let fixed = Gfn2FixedState {
            density: state.density.clone(),
            energy_weighted_density: state.energy_weighted_density.clone(),
            ref_occ: state.ref_occ.clone(),
        };
        let base = solve_gfn2_fixed_terms(&elements, &positions, &fixed).unwrap();
        let pos_bohr: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| {
                [
                    p[0] * ANGSTROM_TO_BOHR,
                    p[1] * ANGSTROM_TO_BOHR,
                    p[2] * ANGSTROM_TO_BOHR,
                ]
            })
            .collect();
        let integ = gfn2_integral_derivatives(&elements, &pos_bohr);
        let d = gfn2_density_derivatives(&elements, &state.density, &integ);
        let h_ang = 1e-5;
        let hb = h_ang * ANGSTROM_TO_BOHR;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut pp = positions.clone();
                let mut pm = positions.clone();
                pp[atom][axis] += h_ang;
                pm[atom][axis] -= h_ang;
                let tp = solve_gfn2_fixed_terms(&elements, &pp, &fixed).unwrap();
                let tm = solve_gfn2_fixed_terms(&elements, &pm, &fixed).unwrap();
                let idx = 3 * atom + axis;
                for i in 0..base.qsh.len() {
                    let fd = (tp.qsh[i] - tm.qsh[i]) / (2.0 * hb);
                    assert!(
                        (d.dqsh[idx][i] - fd).abs() < 1e-8,
                        "dqsh {atom},{axis} {i}: {} vs {fd}",
                        d.dqsh[idx][i]
                    );
                }
                for i in 0..elements.len() {
                    let fd = (tp.qat[i] - tm.qat[i]) / (2.0 * hb);
                    assert!(
                        (d.dqat[idx][i] - fd).abs() < 1e-8,
                        "dqat {atom},{axis} {i}: {} vs {fd}",
                        d.dqat[idx][i]
                    );
                    for k in 0..3 {
                        let fd = (tp.dpat[i][k] - tm.dpat[i][k]) / (2.0 * hb);
                        assert!(
                            (d.ddpat[idx][i][k] - fd).abs() < 1e-8,
                            "ddpat {atom},{axis} {i},{k}: {} vs {fd}",
                            d.ddpat[idx][i][k]
                        );
                    }
                    for c in 0..6 {
                        let fd = (tp.qpat[i][c] - tm.qpat[i][c]) / (2.0 * hb);
                        assert!(
                            (d.dqpat[idx][i][c] - fd).abs() < 1e-8,
                            "dqpat {atom},{axis} {i},{c}: {} vs {fd}",
                            d.dqpat[idx][i][c]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn h0_derivatives_match_fd() {
        let (elements, positions) = water();
        let (_res, state) = solve_gfn2_with_state_charged(&elements, &positions, 0).unwrap();
        let fixed = Gfn2FixedState {
            density: state.density.clone(),
            energy_weighted_density: state.energy_weighted_density.clone(),
            ref_occ: state.ref_occ.clone(),
        };
        let base = solve_gfn2_fixed_terms(&elements, &positions, &fixed).unwrap();
        let pos_bohr: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| {
                [
                    p[0] * ANGSTROM_TO_BOHR,
                    p[1] * ANGSTROM_TO_BOHR,
                    p[2] * ANGSTROM_TO_BOHR,
                ]
            })
            .collect();
        let cn = compute_coordination_numbers(&elements, &pos_bohr);
        let dcn = gfn2_cn_gradient(&elements, &pos_bohr);
        let integ = gfn2_integral_derivatives(&elements, &pos_bohr);
        let dh = gfn2_h0_derivatives(&elements, &pos_bohr, &cn, &dcn, &base.s_mat, &integ.ds);
        let h_ang = 1e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut pp = positions.clone();
                let mut pm = positions.clone();
                pp[atom][axis] += h_ang;
                pm[atom][axis] -= h_ang;
                let tp = solve_gfn2_fixed_terms(&elements, &pp, &fixed).unwrap();
                let tm = solve_gfn2_fixed_terms(&elements, &pm, &fixed).unwrap();
                let hb = h_ang * ANGSTROM_TO_BOHR;
                for i in 0..base.h_mat.nrows() {
                    for j in 0..base.h_mat.ncols() {
                        let fd = (tp.h_mat[(i, j)] - tm.h_mat[(i, j)]) / (2.0 * hb);
                        assert!(
                            (dh[3 * atom + axis][(i, j)] - fd).abs() < 2e-8,
                            "H0 d {atom},{axis} {i},{j}: {} vs {fd}",
                            dh[3 * atom + axis][(i, j)]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn aes_derivatives_match_fd() {
        let (elements, positions) = water();
        let pos: Vec<[f64; 3]> = positions
            .iter()
            .map(|p| {
                [
                    p[0] * ANGSTROM_TO_BOHR,
                    p[1] * ANGSTROM_TO_BOHR,
                    p[2] * ANGSTROM_TO_BOHR,
                ]
            })
            .collect();
        let cn = compute_coordination_numbers(&elements, &pos);
        let base = build_aes_matrices(&elements, &pos, &cn);
        let deriv = aes_matrix_derivatives(&elements, &pos, &cn);
        let h = 1.0e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut pp = pos.clone();
                let mut pm = pos.clone();
                pp[atom][axis] += h;
                pm[atom][axis] -= h;
                let cp = compute_coordination_numbers(&elements, &pp);
                let cm = compute_coordination_numbers(&elements, &pm);
                let mp = build_aes_matrices(&elements, &pp, &cp);
                let mm = build_aes_matrices(&elements, &pm, &cm);
                let idx = 3 * atom + axis;
                for i in 0..elements.len() {
                    for j in 0..elements.len() {
                        for k in 0..3 {
                            let fd = (mp.0[i][j][k] - mm.0[i][j][k]) / (2.0 * h);
                            assert!((deriv.d_sd[idx][i][j][k] - fd).abs() < 1e-7);
                        }
                        for a in 0..3 {
                            for b in 0..3 {
                                let fd = (mp.1[i][j][a][b] - mm.1[i][j][a][b]) / (2.0 * h);
                                assert!((deriv.d_dd[idx][i][j][a][b] - fd).abs() < 1e-6);
                            }
                        }
                        for c in 0..6 {
                            let fd = (mp.2[i][j][c] - mm.2[i][j][c]) / (2.0 * h);
                            assert!((deriv.d_sq[idx][i][j][c] - fd).abs() < 1e-6);
                        }
                    }
                }
                let _ = base;
            }
        }
    }
}
