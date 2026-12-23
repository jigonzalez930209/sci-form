//! Molecular dynamics, thermostats and nudged-elastic-band path search.
//!
//! Core module (no feature flag required) that provides:
//!
//! - **Integrators** — Velocity Verlet (NVE and Berendsen-NVT) and a
//!   Nosé–Hoover chain thermostat for canonical sampling.
//! - **Force backends** — UFF and the xTB family (`xtb`/GFN1/GFN2) with
//!   analytic gradients, PM3 with the stationary-density gradient, and HF-3c
//!   with numerical central differences.
//! - **Reaction paths** — a simplified, spring-coupled NEB for low-cost
//!   pathway exploration, plus the shared energy/gradient helpers that the
//!   `alpha::reaction_dynamics` module (behind the `alpha-reaction-dynamics`
//!   feature) builds its climbing-image NEB on.
//! - **Utilities** — atomic masses, centre-of-mass handling and XYZ export.
//!
//! # Units
//!
//! Coordinates are flat `3N` arrays in **Å**; masses are in **amu**;
//! velocities are in **Å/fs**; forces and gradients in **kcal/(mol·Å)**;
//! energies in **kcal/mol**; time steps in **fs**; temperatures in **K**;
//! pressures in **bar**.
//!
//! # Stability
//!
//! Core (promoted). The CPU implementations are always available; there is
//! no GPU path in this module.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use serde::{Deserialize, Serialize};

const AMU_ANGFS2_TO_KCAL_MOL: f64 = 2_390.057_361_533_49;
const R_GAS_KCAL_MOLK: f64 = 0.001_987_204_258_640_83;
const EV_TO_KCAL_MOL: f64 = 23.060_5;
const HARTREE_TO_KCAL_MOL: f64 = 627.509_474_063_1;

/// Force backend for molecular dynamics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum MdBackend {
    /// UFF force field (fast, approximate).
    Uff,
    /// PM3 semi-empirical (slower, more accurate).
    Pm3,
    /// GFN2-xTB tight-binding (`"xtb"` is its public name, as in `compute_xtb`);
    /// analytic fixed-density gradient of the GFN2 energy.
    Xtb,
}

impl MdBackend {
    /// The canonical names of the supported backends.
    pub const SUPPORTED: &'static [&'static str] = &["uff", "pm3", "xtb"];

    /// The accepted spellings, alias → canonical name.
    const ALIASES: &'static [(&'static str, &'static str)] = &[
        ("uff", "uff"),
        ("pm3", "pm3"),
        ("xtb", "xtb"),
        ("gfn0", "xtb"),
        ("gfn-xtb", "xtb"),
    ];
}

impl std::str::FromStr for MdBackend {
    type Err = String;

    /// Parse a backend name.
    ///
    /// An unknown name is an error that lists every canonical backend.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let canonical = crate::method::match_method(s, Self::ALIASES, Self::SUPPORTED)?;
        Ok(match canonical {
            "uff" => Self::Uff,
            "pm3" => Self::Pm3,
            "xtb" => Self::Xtb,
            _ => return Err(crate::method::invalid_method(s, Self::SUPPORTED)),
        })
    }
}

/// Energy backend for NEB path calculations.
///
/// Supports all methods that can provide energy and gradients (analytical
/// or numerical) for NEB image relaxation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum NebBackend {
    /// UFF force field — fast exploratory paths.
    Uff,
    /// MMFF94 force field — better organic coverage than UFF.
    Mmff94,
    /// PM3 semi-empirical — stationary-density (Pulay-free) gradient.
    Pm3,
    /// GFN1-xTB — analytic fixed-density gradient.
    Gfn1,
    /// GFN2-xTB — analytic fixed-density gradient.
    /// `"xtb"` (and the legacy `"gfn0"` spellings) select this backend.
    #[serde(alias = "xtb")]
    Gfn2,
    /// HF-3c minimal-basis Hartree-Fock — numerical gradients (expensive).
    Hf3c,
}

impl NebBackend {
    /// Parse a method string into a `NebBackend`.
    ///
    /// # Errors
    ///
    /// Returns `"Unknown NEB backend '{s}'. Expected one of: uff, mmff94, pm3,
    /// xtb, gfn1, gfn2, hf3c"` for any other string.
    pub fn from_method(s: &str) -> Result<Self, String> {
        match s.trim().to_ascii_lowercase().as_str() {
            "uff" => Ok(Self::Uff),
            "mmff94" | "mmff" => Ok(Self::Mmff94),
            "pm3" => Ok(Self::Pm3),
            "gfn1" | "gfn1-xtb" | "gfn1_xtb" => Ok(Self::Gfn1),
            // `xtb` is the public name of GFN2 (`compute_xtb`). The `gfn0*`
            // spellings are legacy aliases of the same model.
            "xtb" | "gfn2" | "gfn2-xtb" | "gfn2_xtb" | "gfn0" | "gfn0-xtb" | "gfn0_xtb" => {
                Ok(Self::Gfn2)
            }
            "hf3c" | "hf-3c" => Ok(Self::Hf3c),
            other => Err(format!(
                "Unknown NEB backend '{}'. Expected: uff, mmff94, pm3, xtb, gfn1, gfn2, hf3c",
                other
            )),
        }
    }

    /// method label for human display.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Uff => "uff",
            Self::Mmff94 => "mmff94",
            Self::Pm3 => "pm3",
            Self::Gfn1 => "gfn1",
            Self::Gfn2 => "gfn2",
            Self::Hf3c => "hf3c",
        }
    }
}

/// One trajectory frame for molecular-dynamics sampling.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MdFrame {
    /// Integration step index.
    pub step: usize,
    /// Elapsed simulation time in femtoseconds.
    pub time_fs: f64,
    /// Flat xyz coordinates in angstroms.
    pub coords: Vec<f64>,
    /// Potential energy from UFF in kcal/mol.
    pub potential_energy_kcal_mol: f64,
    /// Kinetic energy in kcal/mol.
    pub kinetic_energy_kcal_mol: f64,
    /// Instantaneous temperature estimate in K.
    pub temperature_k: f64,
}

/// Full trajectory output for exploratory molecular dynamics.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MdTrajectory {
    /// Stored MD frames.
    pub frames: Vec<MdFrame>,
    /// Timestep in femtoseconds.
    pub dt_fs: f64,
    /// Notes and caveats for interpretation.
    pub notes: Vec<String>,
    /// Energy conservation drift: (E_total_final - E_total_initial) / |E_total_initial| * 100%.
    /// Only meaningful for NVE (no thermostat) simulations.
    pub energy_drift_percent: Option<f64>,
}

/// One image (node) on a simplified NEB path.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NebImage {
    /// Image index from reactant (0) to product (n-1).
    pub index: usize,
    /// Flat xyz coordinates in angstroms.
    pub coords: Vec<f64>,
    /// UFF potential energy in kcal/mol.
    pub potential_energy_kcal_mol: f64,
}

/// Simplified NEB output for low-cost pathway exploration.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NebPathResult {
    /// Ordered path images from reactant to product.
    pub images: Vec<NebImage>,
    /// Notes and caveats.
    pub notes: Vec<String>,
}

/// Standard atomic weights in unified atomic mass units (IUPAC 2021
/// conventional values).
///
/// The table covers Z = 1..=118. Unknown atomic numbers return 0.0 so
/// callers can detect them instead of silently simulating a carbon mass.
pub fn atomic_mass_amu(z: u8) -> f64 {
    const MASSES: [f64; 119] = [
        0.0, 1.008, 4.0026, 6.94, 9.0122, 10.81, 12.011, 14.007, 15.999, 18.998, 20.180, 22.990,
        24.305, 26.982, 28.085, 30.974, 32.06, 35.45, 39.948, 39.098, 40.078, 44.956, 47.867,
        50.942, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.38, 69.723, 72.630, 74.922,
        78.971, 79.904, 83.798, 85.468, 87.62, 88.906, 91.224, 92.906, 95.95, 97.0, 101.07,
        102.906, 106.42, 107.868, 112.414, 114.818, 118.710, 121.760, 127.60, 126.904, 131.293,
        132.905, 137.327, 138.905, 140.116, 140.908, 144.242, 145.0, 150.36, 151.964, 157.25,
        158.925, 162.500, 164.930, 167.259, 168.934, 173.054, 174.967, 178.49, 180.948, 183.84,
        186.207, 190.23, 192.217, 195.084, 196.967, 200.592, 204.38, 207.2, 208.980, 209.0, 210.0,
        222.0, 223.0, 226.0, 227.0, 232.038, 231.036, 238.029, 237.0, 244.0, 243.0, 247.0, 247.0,
        251.0, 252.0, 257.0, 258.0, 259.0, 262.0, 267.0, 268.0, 271.0, 272.0, 270.0, 276.0, 281.0,
        280.0, 285.0, 284.0, 289.0, 288.0, 293.0, 294.0, 294.0,
    ];
    MASSES.get(z as usize).copied().unwrap_or(0.0)
}

fn sample_standard_normal(rng: &mut StdRng) -> f64 {
    let u1 = (1.0 - rng.gen::<f64>()).max(1e-12);
    let u2 = rng.gen::<f64>();
    (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
}

/// Remove the centre-of-mass translation and the rigid rotation from a flat
/// velocity array and return the number of degrees of freedom left.
///
/// Internal forces conserve the total linear and angular momentum, so an
/// isolated molecule keeps whatever rigid motion the random initial velocities
/// contain. Counting `3N − 6` (`3N − 5` when linear) degrees of freedom is only
/// right once that motion is gone. A single atom keeps its three translations.
pub(crate) fn remove_rigid_body_motion(v: &mut [f64], x: &[f64], masses_amu: &[f64]) -> usize {
    use nalgebra::{Matrix3, SymmetricEigen, Vector3};
    let n = masses_amu.len();
    if n < 2 {
        return 3 * n;
    }
    let total: f64 = masses_amu.iter().sum();
    let get = |a: &[f64], i: usize| Vector3::new(a[3 * i], a[3 * i + 1], a[3 * i + 2]);
    let (mut com, mut v_com) = (Vector3::zeros(), Vector3::zeros());
    for (i, &m) in masses_amu.iter().enumerate() {
        com += get(x, i) * (m / total);
        v_com += get(v, i) * (m / total);
    }
    let mut angular = Vector3::zeros();
    let mut inertia = Matrix3::zeros();
    for (i, &m) in masses_amu.iter().enumerate() {
        let r = get(x, i) - com;
        angular += r.cross(&(get(v, i) - v_com)) * m;
        inertia += (Matrix3::identity() * r.norm_squared() - r * r.transpose()) * m;
    }
    // Pseudo-inverse: a linear molecule has no rotation about its own axis.
    let eigen = SymmetricEigen::new(inertia);
    let largest = eigen.eigenvalues.max();
    let mut omega = Vector3::zeros();
    let mut rotations = 0;
    for k in 0..3 {
        if eigen.eigenvalues[k] > 1e-6 * largest {
            let axis: Vector3<f64> = eigen.eigenvectors.column(k).into();
            omega += axis * (axis.dot(&angular) / eigen.eigenvalues[k]);
            rotations += 1;
        }
    }
    for i in 0..n {
        let rigid = v_com + omega.cross(&(get(x, i) - com));
        for d in 0..3 {
            v[3 * i + d] -= rigid[d];
        }
    }
    3 * n - 3 - rotations
}

/// Draw Maxwell-Boltzmann velocities (Å/fs) without rigid-body motion.
///
/// Returns the velocities and the number of degrees of freedom they carry.
fn thermal_velocities(
    rng: &mut StdRng,
    x: &[f64],
    masses_amu: &[f64],
    temperature_k: f64,
) -> (Vec<f64>, usize) {
    let mut v = Vec::with_capacity(3 * masses_amu.len());
    for &m in masses_amu {
        let sigma = ((R_GAS_KCAL_MOLK * temperature_k) / (m * AMU_ANGFS2_TO_KCAL_MOL)).sqrt();
        for _ in 0..3 {
            v.push(sigma * sample_standard_normal(rng));
        }
    }
    let dof = remove_rigid_body_motion(&mut v, x, masses_amu);
    (v, dof)
}

fn kinetic_energy_and_temperature(
    velocities: &[f64],
    masses_amu: &[f64],
    dof: usize,
) -> (f64, f64) {
    let ke = masses_amu
        .iter()
        .zip(velocities.chunks_exact(3))
        .map(|(m, v)| 0.5 * m * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]) * AMU_ANGFS2_TO_KCAL_MOL)
        .sum::<f64>();
    let t = 2.0 * ke / (dof.max(1) as f64 * R_GAS_KCAL_MOLK);
    (ke, t)
}

/// One Nosé–Hoover-chain half step (Martyna–Tuckerman–Klein).
///
/// Propagates the thermostat velocities `v_xi` (1/fs) by `dt/2`, using the
/// kinetic energy `ke` (kcal/mol), and returns the factor by which the particle
/// velocities must be scaled. `q` holds the thermostat masses in
/// kcal/mol·fs², `kt` is in kcal/mol. Any chain length ≥ 1 is valid.
fn nose_hoover_half_step(
    ke: f64,
    dof: f64,
    kt: f64,
    q: &[f64],
    v_xi: &mut [f64],
    dt_fs: f64,
) -> f64 {
    let m = v_xi.len();
    let (dt2, dt4, dt8) = (0.5 * dt_fs, 0.25 * dt_fs, 0.125 * dt_fs);
    let force = |j: usize, v_xi: &[f64], ke: f64| {
        if j == 0 {
            (2.0 * ke - dof * kt) / q[0]
        } else {
            (q[j - 1] * v_xi[j - 1] * v_xi[j - 1] - kt) / q[j]
        }
    };
    let update = |j: usize, v_xi: &mut [f64], ke: f64| {
        let damping = if j + 1 < m {
            (-v_xi[j + 1] * dt8).exp()
        } else {
            1.0
        };
        let g = force(j, v_xi, ke);
        v_xi[j] = (v_xi[j] * damping + g * dt4) * damping;
    };
    for j in (0..m).rev() {
        update(j, v_xi, ke);
    }
    let scale = (-v_xi[0] * dt2).exp();
    let ke_scaled = ke * scale * scale;
    for j in 0..m {
        update(j, v_xi, ke_scaled);
    }
    scale
}

/// Run short exploratory molecular dynamics using Velocity Verlet and optional Berendsen NVT.
///
/// `coords` is a flat `3N` array in **Å**, `dt_fs` the time step in **fs**
/// and `target_temp_and_tau` an optional `(temperature_k, tau_fs)` pair that
/// switches on the Berendsen thermostat. The returned frames carry the
/// potential and kinetic energies in **kcal/mol** and the temperature in **K**.
///
/// # Errors
///
/// - `"n_steps must be > 0"` when no integration step is requested.
/// - `"dt_fs must be > 0"` when the time step is not positive.
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"coords length {n} != 3 * atoms {m}"` when the coordinate array does not
///   hold exactly three coordinates per atom.
/// - `"MD diverged at step {n} (non-finite coordinates/energy)"` when the
///   integration produced non-finite values.
pub fn simulate_velocity_verlet_uff(
    smiles: &str,
    coords: &[f64],
    n_steps: usize,
    dt_fs: f64,
    seed: u64,
    target_temp_and_tau: Option<(f64, f64)>,
) -> Result<MdTrajectory, String> {
    if n_steps == 0 {
        return Err("n_steps must be > 0".to_string());
    }
    if !dt_fs.is_finite() || dt_fs <= 0.0 {
        return Err(format!("dt_fs must be finite and > 0 (got {dt_fs})"));
    }
    if let Some((target_temp_k, tau_fs)) = target_temp_and_tau {
        if !target_temp_k.is_finite() || target_temp_k <= 0.0 {
            return Err(format!(
                "target_temp_k must be finite and > 0 (got {target_temp_k})"
            ));
        }
        if !tau_fs.is_finite() || tau_fs <= 0.0 {
            return Err(format!(
                "thermostat_tau_fs must be finite and > 0 (got {tau_fs})"
            ));
        }
    }

    let mol = crate::graph::Molecule::from_smiles(smiles)?;
    let n_atoms = mol.graph.node_count();
    if coords.len() != n_atoms * 3 {
        return Err(format!(
            "coords length {} != 3 * atoms {}",
            coords.len(),
            n_atoms
        ));
    }
    if let Some((index, value)) = coords
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "coordinate {index} is not finite ({value}); NaN and Inf are not valid MD coordinates"
        ));
    }

    let masses_amu: Vec<f64> = (0..n_atoms)
        .map(petgraph::graph::NodeIndex::new)
        .map(|idx| atomic_mass_amu(mol.graph[idx].element))
        .collect();

    let ff = crate::forcefield::builder::build_uff_force_field(&mol);
    let mut x = coords.to_vec();
    let mut grad = vec![0.0f64; n_atoms * 3];
    let mut potential = ff.compute_system_energy_and_gradients(&x, &mut grad);

    let mut rng = StdRng::seed_from_u64(seed);
    let mut v = vec![0.0f64; n_atoms * 3];
    let mut dof = (3 * n_atoms).saturating_sub(6).max(1);

    if let Some((target_temp_k, _tau_fs)) = target_temp_and_tau {
        (v, dof) = thermal_velocities(&mut rng, &x, &masses_amu, target_temp_k);
    }

    let (ke0, t0) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
    let mut frames = vec![MdFrame {
        step: 0,
        time_fs: 0.0,
        coords: x.clone(),
        potential_energy_kcal_mol: potential,
        kinetic_energy_kcal_mol: ke0,
        temperature_k: t0,
    }];

    for step in 1..=n_steps {
        let mut a = vec![0.0f64; n_atoms * 3];
        for i in 0..n_atoms {
            let m = masses_amu[i];
            a[3 * i] = -grad[3 * i] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            a[3 * i + 1] = -grad[3 * i + 1] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            a[3 * i + 2] = -grad[3 * i + 2] / (m * AMU_ANGFS2_TO_KCAL_MOL);
        }

        for i in 0..(n_atoms * 3) {
            x[i] += v[i] * dt_fs + 0.5 * a[i] * dt_fs * dt_fs;
        }

        potential = ff.compute_system_energy_and_gradients(&x, &mut grad);

        let mut a_new = vec![0.0f64; n_atoms * 3];
        for i in 0..n_atoms {
            let m = masses_amu[i];
            a_new[3 * i] = -grad[3 * i] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            a_new[3 * i + 1] = -grad[3 * i + 1] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            a_new[3 * i + 2] = -grad[3 * i + 2] / (m * AMU_ANGFS2_TO_KCAL_MOL);
        }

        for i in 0..(n_atoms * 3) {
            v[i] += 0.5 * (a[i] + a_new[i]) * dt_fs;
        }

        let (mut ke, mut temp_k) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
        if let Some((target_temp_k, tau_fs)) = target_temp_and_tau {
            let tau = tau_fs.max(1e-6);
            let lambda = (1.0 + (dt_fs / tau) * (target_temp_k / temp_k.max(1e-6) - 1.0)).sqrt();
            let lambda = lambda.clamp(0.5, 2.0);
            for vi in &mut v {
                *vi *= lambda;
            }
            let kt = kinetic_energy_and_temperature(&v, &masses_amu, dof);
            ke = kt.0;
            temp_k = kt.1;
        }

        if !x.iter().all(|v| v.is_finite()) || !potential.is_finite() || !ke.is_finite() {
            return Err(format!(
                "MD diverged at step {} (non-finite coordinates/energy)",
                step
            ));
        }

        frames.push(MdFrame {
            step,
            time_fs: step as f64 * dt_fs,
            coords: x.clone(),
            potential_energy_kcal_mol: potential,
            kinetic_energy_kcal_mol: ke,
            temperature_k: temp_k,
        });
    }

    let mut notes = vec![
        "Velocity Verlet integration over UFF force-field gradients for short exploratory trajectories."
            .to_string(),
    ];
    if target_temp_and_tau.is_some() {
        notes.push(
            "Berendsen thermostat rescaling applied for approximate constant-temperature sampling."
                .to_string(),
        );
    } else {
        notes.push(
            "No thermostat applied (NVE-like propagation with current numerical approximations)."
                .to_string(),
        );
    }

    Ok(MdTrajectory {
        energy_drift_percent: if target_temp_and_tau.is_none() {
            let e0 = frames[0].potential_energy_kcal_mol + frames[0].kinetic_energy_kcal_mol;
            let ef = frames
                .last()
                .map(|f| f.potential_energy_kcal_mol + f.kinetic_energy_kcal_mol)
                .unwrap_or(e0);
            if e0.abs() > 1e-10 {
                Some((ef - e0) / e0.abs() * 100.0)
            } else {
                None
            }
        } else {
            None
        },
        frames,
        dt_fs,
        notes,
    })
}

/// Maximum number of NEB images accepted by the simplified path drivers.
const MAX_NEB_IMAGES: usize = 1000;

fn validate_simplified_neb_request(
    smiles: &str,
    n_images: usize,
    n_iter: usize,
    spring_k: f64,
    step_size: f64,
) -> Result<(), String> {
    if smiles.trim().is_empty() {
        return Err("empty SMILES: at least one atom is required".to_string());
    }
    if n_images < 2 {
        return Err("n_images must be >= 2".to_string());
    }
    if n_images > MAX_NEB_IMAGES {
        return Err(format!(
            "n_images must be <= {MAX_NEB_IMAGES} (got {n_images})"
        ));
    }
    if n_iter == 0 {
        return Err("n_iter must be > 0".to_string());
    }
    if !step_size.is_finite() || step_size <= 0.0 {
        return Err(format!(
            "step_size must be finite and > 0 (got {step_size})"
        ));
    }
    if !spring_k.is_finite() || spring_k < 0.0 {
        return Err(format!("spring_k must be finite and >= 0 (got {spring_k})"));
    }
    Ok(())
}

/// Build a simplified NEB-like path using linear interpolation and spring-coupled relaxation.
///
/// `spring_k` is in **kcal/(mol·Å²)**, `step_size` in **Å** and the returned
/// image energies in **kcal/mol**.
///
/// # Errors
///
/// - `"n_images must be >= 2"` when fewer than two images are requested.
/// - `"n_iter must be > 0"` when no relaxation iteration is requested.
/// - `"step_size must be > 0"` when the step size is not positive.
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"start/end coords must each have length {n} (3 * n_atoms)"` when a
///   coordinate array does not hold exactly three coordinates per atom.
/// - Any error raised by the UFF energy backend.
pub fn compute_simplified_neb_path(
    smiles: &str,
    start_coords: &[f64],
    end_coords: &[f64],
    n_images: usize,
    n_iter: usize,
    spring_k: f64,
    step_size: f64,
) -> Result<NebPathResult, String> {
    validate_simplified_neb_request(smiles, n_images, n_iter, spring_k, step_size)?;

    let mol = crate::graph::Molecule::from_smiles_all(smiles)?;
    let n_atoms = mol.graph.node_count();
    let n_xyz = n_atoms * 3;
    if start_coords.len() != n_xyz || end_coords.len() != n_xyz {
        return Err(format!(
            "start/end coords must each have length {} (3 * n_atoms)",
            n_xyz
        ));
    }
    if let Some((index, value)) = start_coords
        .iter()
        .chain(end_coords.iter())
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "start/end coordinate {index} is not finite ({value}); NaN and Inf are not valid coordinates"
        ));
    }

    let ff = crate::forcefield::builder::build_uff_force_field(&mol);

    let mut images = vec![vec![0.0f64; n_xyz]; n_images];
    for (img_idx, img) in images.iter_mut().enumerate() {
        let t = img_idx as f64 / (n_images - 1) as f64;
        for k in 0..n_xyz {
            img[k] = (1.0 - t) * start_coords[k] + t * end_coords[k];
        }
    }

    for _ in 0..n_iter {
        let prev = images.clone();

        #[cfg(feature = "parallel")]
        {
            use rayon::prelude::*;
            let updated: Vec<(usize, Vec<f64>)> = (1..(n_images - 1))
                .into_par_iter()
                .map(|i| {
                    let ff_local = crate::forcefield::builder::build_uff_force_field(&mol);
                    let mut grad = vec![0.0f64; n_xyz];
                    let _ = ff_local.compute_system_energy_and_gradients(&prev[i], &mut grad);
                    let mut new_img = prev[i].clone();
                    let mut dx = vec![0.0f64; n_xyz];
                    for k in 0..n_xyz {
                        let spring_force =
                            spring_k * (prev[i + 1][k] - 2.0 * prev[i][k] + prev[i - 1][k]);
                        dx[k] = step_size * (-grad[k] + spring_force);
                    }
                    clamp_neb_displacement(&mut dx);
                    for k in 0..n_xyz {
                        new_img[k] = prev[i][k] + dx[k];
                    }
                    (i, new_img)
                })
                .collect();
            for (i, img) in updated {
                images[i] = img;
            }
        }

        #[cfg(not(feature = "parallel"))]
        {
            for i in 1..(n_images - 1) {
                let mut grad = vec![0.0f64; n_xyz];
                let _ = ff.compute_system_energy_and_gradients(&prev[i], &mut grad);
                let mut dx = vec![0.0f64; n_xyz];
                for k in 0..n_xyz {
                    let spring_force =
                        spring_k * (prev[i + 1][k] - 2.0 * prev[i][k] + prev[i - 1][k]);
                    dx[k] = step_size * (-grad[k] + spring_force);
                }
                clamp_neb_displacement(&mut dx);
                for k in 0..n_xyz {
                    images[i][k] = prev[i][k] + dx[k];
                }
            }
        }
    }

    let mut out_images = Vec::with_capacity(n_images);
    for (i, coords) in images.into_iter().enumerate() {
        let mut grad = vec![0.0f64; n_xyz];
        let e = ff.compute_system_energy_and_gradients(&coords, &mut grad);
        out_images.push(NebImage {
            index: i,
            coords,
            potential_energy_kcal_mol: e,
        });
    }

    Ok(NebPathResult {
        images: out_images,
        notes: vec![
            "Simplified NEB: linear interpolation + spring-coupled UFF gradient relaxation on internal images."
                .to_string(),
            "This is a low-cost exploratory path tool and not a full climbing-image / tangent-projected NEB implementation."
                .to_string(),
        ],
    })
}

// ─── Configurable NEB backend dispatch ──────────────────────────────────────

/// Compute energy (kcal/mol) for a single point using a backend that only
/// exposes energy (no analytical gradients). Used by the numerical gradient
/// fallback for GFN1, GFN2, and HF-3c.
fn neb_point_energy_kcal(
    backend: NebBackend,
    elements: &[u8],
    coords: &[f64],
) -> Result<f64, String> {
    let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
    match backend {
        NebBackend::Gfn1 => {
            let r = crate::xtb::gfn1::solve_gfn1(elements, &positions)?;
            Ok(r.total_energy * EV_TO_KCAL_MOL)
        }
        NebBackend::Gfn2 => {
            let r = crate::xtb::gfn2::solve_gfn2(elements, &positions)?;
            Ok(r.total_energy * EV_TO_KCAL_MOL)
        }
        NebBackend::Hf3c => {
            let r = crate::hf::solve_hf3c(elements, &positions, &crate::hf::HfConfig::default())?;
            Ok(r.energy * HARTREE_TO_KCAL_MOL)
        }
        _ => unreachable!("neb_point_energy_kcal only for energy-only backends"),
    }
}

/// Compute energy and numerical gradient (central finite differences) for
/// HF-3c, the only NEB backend without an analytic gradient.
///
/// When the `parallel` feature is enabled, displacement evaluations are
/// distributed across the rayon thread pool for ~Nx speedup.
fn neb_numerical_gradient(
    backend: NebBackend,
    elements: &[u8],
    coords: &[f64],
    grad: &mut [f64],
) -> Result<f64, String> {
    let delta = 1e-5; // Å
    let e0 = neb_point_energy_kcal(backend, elements, coords)?;

    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        let n = coords.len();
        let results: Vec<Result<f64, String>> = (0..n)
            .into_par_iter()
            .map(|i| {
                let mut displaced = coords.to_vec();
                displaced[i] = coords[i] + delta;
                let e_plus = neb_point_energy_kcal(backend, elements, &displaced)?;
                displaced[i] = coords[i] - delta;
                let e_minus = neb_point_energy_kcal(backend, elements, &displaced)?;
                Ok((e_plus - e_minus) / (2.0 * delta))
            })
            .collect();
        for (i, r) in results.into_iter().enumerate() {
            grad[i] = r?;
        }
    }

    #[cfg(not(feature = "parallel"))]
    {
        let mut displaced = coords.to_vec();
        for i in 0..coords.len() {
            displaced[i] = coords[i] + delta;
            let e_plus = neb_point_energy_kcal(backend, elements, &displaced)?;
            displaced[i] = coords[i] - delta;
            let e_minus = neb_point_energy_kcal(backend, elements, &displaced)?;
            displaced[i] = coords[i]; // restore
            grad[i] = (e_plus - e_minus) / (2.0 * delta);
        }
    }

    Ok(e0)
}

/// Net formal charge of a parsed molecule, in units of `e`.
fn net_formal_charge(mol: &crate::graph::Molecule) -> i32 {
    mol.graph
        .node_weights()
        .map(|atom| i32::from(atom.formal_charge))
        .sum()
}

/// Energy (kcal/mol) of one geometry with any NEB backend, **without** a gradient.
///
/// HF-3c gradients are central differences (`6·N` extra SCF runs). PM3, GFN1
/// and GFN2 expose analytic gradients, but callers that only need the energy
/// still avoid the gradient work by using this function.
pub fn neb_energy_kcal(
    backend: NebBackend,
    smiles: &str,
    elements: &[u8],
    mol: &crate::graph::Molecule,
    coords: &[f64],
) -> Result<f64, String> {
    let positions = || -> Vec<[f64; 3]> { coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect() };
    match backend {
        NebBackend::Pm3 => {
            let charge = net_formal_charge(mol);
            Ok(
                crate::pm3::solve_pm3_with_charge(elements, &positions(), charge)?.total_energy
                    * EV_TO_KCAL_MOL,
            )
        }
        NebBackend::Gfn1 | NebBackend::Gfn2 | NebBackend::Hf3c => {
            neb_point_energy_kcal(backend, elements, coords)
        }
        // Force fields: the analytic gradient comes for free with the energy.
        NebBackend::Uff | NebBackend::Mmff94 => {
            let mut grad = vec![0.0f64; coords.len()];
            neb_energy_and_gradient(backend, smiles, elements, mol, coords, &mut grad)
        }
    }
}

/// Compute energy (kcal/mol) and gradients (kcal/mol/Å) for a NEB image
/// using the specified backend.
///
/// The gradient is written into `grad`, which must have one entry per
/// Cartesian coordinate.
///
/// # Errors
///
/// Propagates the error of the selected backend, e.g. a non-converged SCF for
/// PM3/xTB or an unsupported element.
pub fn neb_energy_and_gradient(
    backend: NebBackend,
    _smiles: &str,
    elements: &[u8],
    mol: &crate::graph::Molecule,
    coords: &[f64],
    grad: &mut [f64],
) -> Result<f64, String> {
    match backend {
        NebBackend::Uff => {
            let ff = crate::forcefield::builder::build_uff_force_field(mol);
            Ok(ff.compute_system_energy_and_gradients(coords, grad))
        }
        NebBackend::Mmff94 => {
            let terms = crate::forcefield::mmff94::Mmff94Builder::build_typed(
                mol,
                crate::forcefield::mmff94::Mmff94Variant::Mmff94,
            );
            let (energy, g) =
                crate::forcefield::mmff94::Mmff94Builder::total_energy(&terms, coords);
            grad[..g.len()].copy_from_slice(&g);
            Ok(energy)
        }
        NebBackend::Pm3 => {
            let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            let r = crate::pm3::gradients::compute_pm3_gradient_with_charge(
                elements,
                &positions,
                net_formal_charge(mol),
            )?;
            let energy_kcal = r.energy * EV_TO_KCAL_MOL;
            for (a, g) in r.gradients.iter().enumerate() {
                for d in 0..3 {
                    grad[a * 3 + d] = g[d] * EV_TO_KCAL_MOL;
                }
            }
            Ok(energy_kcal)
        }
        NebBackend::Gfn1 => {
            let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            let r = crate::xtb::gfn1::compute_gfn1_gradient(elements, &positions)?;
            let energy_kcal = r.energy * EV_TO_KCAL_MOL;
            for (a, g) in r.gradients.iter().enumerate() {
                for d in 0..3 {
                    grad[a * 3 + d] = g[d] * EV_TO_KCAL_MOL;
                }
            }
            Ok(energy_kcal)
        }
        NebBackend::Gfn2 => {
            let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            let r = crate::xtb::gradients::compute_xtb_gradient(elements, &positions)?;
            let energy_kcal = r.energy * EV_TO_KCAL_MOL;
            for (a, g) in r.gradients.iter().enumerate() {
                for d in 0..3 {
                    grad[a * 3 + d] = g[d] * EV_TO_KCAL_MOL;
                }
            }
            Ok(energy_kcal)
        }
        NebBackend::Hf3c => neb_numerical_gradient(backend, elements, coords, grad),
    }
}

/// Safety cap on the per-image displacement of one relaxation iteration (Å).
///
/// The simplified NEB uses a fixed-step explicit Euler update; without a cap,
/// stiff force fields (UFF/PM3 gradients of hundreds of kcal/mol/Å) diverge.
const NEB_MAX_STEP_ANGSTROM: f64 = 0.05;

/// Clamp an NEB displacement vector so no component exceeds the safety cap.
fn clamp_neb_displacement(dx: &mut [f64]) {
    let dmax = dx.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    if dmax > NEB_MAX_STEP_ANGSTROM {
        let scale = NEB_MAX_STEP_ANGSTROM / dmax;
        for v in dx.iter_mut() {
            *v *= scale;
        }
    }
}

/// Build a simplified NEB path with a configurable energy backend.
///
/// This is the multi-method version of [`compute_simplified_neb_path`].
/// Supply `method` as one of: `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`,
/// `"gfn1"`, `"gfn2"`, `"hf3c"`.
///
/// The returned image energies are in **kcal/mol**.
///
/// # Errors
///
/// - The error of [`NebBackend::from_method`] when `method` names an unknown
///   energy backend.
/// - `"n_images must be >= 2"` when fewer than two images are requested.
/// - `"n_iter must be > 0"` when no relaxation iteration is requested.
/// - `"step_size must be > 0"` when the step size is not positive.
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"start/end coords must each have length {n} (3 * n_atoms)"` when a
///   coordinate array does not hold exactly three coordinates per atom.
/// - Any error raised by the selected energy backend.
pub fn compute_simplified_neb_path_configurable(
    smiles: &str,
    start_coords: &[f64],
    end_coords: &[f64],
    n_images: usize,
    n_iter: usize,
    spring_k: f64,
    step_size: f64,
    method: &str,
) -> Result<NebPathResult, String> {
    let backend = NebBackend::from_method(method)?;
    validate_simplified_neb_request(smiles, n_images, n_iter, spring_k, step_size)?;

    let mol = crate::graph::Molecule::from_smiles_all(smiles)?;
    let n_atoms = mol.graph.node_count();
    let n_xyz = n_atoms * 3;
    if start_coords.len() != n_xyz || end_coords.len() != n_xyz {
        return Err(format!(
            "start/end coords must each have length {} (3 * n_atoms)",
            n_xyz
        ));
    }
    if let Some((index, value)) = start_coords
        .iter()
        .chain(end_coords.iter())
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "start/end coordinate {index} is not finite ({value}); NaN and Inf are not valid coordinates"
        ));
    }

    let elements: Vec<u8> = (0..n_atoms)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();

    // Linear interpolation
    let mut images = vec![vec![0.0f64; n_xyz]; n_images];
    for (img_idx, img) in images.iter_mut().enumerate() {
        let t = img_idx as f64 / (n_images - 1) as f64;
        for k in 0..n_xyz {
            img[k] = (1.0 - t) * start_coords[k] + t * end_coords[k];
        }
    }

    // Spring-coupled NEB relaxation. The fixed-step Euler update is clamped to
    // `NEB_MAX_STEP_ANGSTROM` per image and iteration: strained interpolation
    // endpoints can carry forces of hundreds of kcal/mol/Å, and an unclamped
    // step of `step_size * force` would push atoms into overlap (energies
    // diverge to ~1e48 kcal/mol for UFF, non-finite for PM3).
    for _ in 0..n_iter {
        let prev = images.clone();
        for i in 1..(n_images - 1) {
            let mut grad = vec![0.0f64; n_xyz];
            let e = neb_energy_and_gradient(backend, smiles, &elements, &mol, &prev[i], &mut grad)?;
            if !e.is_finite() {
                // Keep the previous geometry rather than propagating a NaN.
                continue;
            }
            let mut dx = vec![0.0f64; n_xyz];
            for k in 0..n_xyz {
                let spring_force = spring_k * (prev[i + 1][k] - 2.0 * prev[i][k] + prev[i - 1][k]);
                dx[k] = step_size * (-grad[k] + spring_force);
            }
            clamp_neb_displacement(&mut dx);
            for k in 0..n_xyz {
                images[i][k] = prev[i][k] + dx[k];
            }
        }
    }

    // Evaluate final energies
    let mut out_images = Vec::with_capacity(n_images);
    for (i, coords) in images.into_iter().enumerate() {
        let e = neb_energy_kcal(backend, smiles, &elements, &mol, &coords)?;
        out_images.push(NebImage {
            index: i,
            coords,
            potential_energy_kcal_mol: e,
        });
    }

    Ok(NebPathResult {
        images: out_images,
        notes: vec![
            format!(
                "Simplified NEB ({}) with spring-coupled gradient relaxation on {} internal images.",
                backend.as_str(),
                n_images.saturating_sub(2),
            ),
            "Low-cost exploratory path; not a full climbing-image / tangent-projected NEB."
                .to_string(),
        ],
    })
}

/// Compute energy-only for any NEB backend (used for single-point comparisons).
///
/// Returns energy in kcal/mol.
///
/// # Errors
///
/// - `"empty SMILES: at least one atom is required"` for blank input.
/// - The error of [`NebBackend::from_method`] when `method` names an unknown
///   energy backend.
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"coords length {n} != 3 * atoms {m}"` when the coordinate array does not
///   hold exactly three coordinates per atom.
/// - `"coordinate {i} is not finite"` when any coordinate is NaN or infinite.
/// - `"NEB backend '{method}' returned a non-finite energy"` when the backend
///   itself produces NaN/infinity.
/// - Any error raised by the selected energy backend.
fn validate_neb_coords(coords: &[f64], n_xyz: usize) -> Result<(), String> {
    if coords.len() != n_xyz {
        return Err(format!(
            "coords length {} != 3 * atoms {}",
            coords.len(),
            n_xyz / 3
        ));
    }
    if let Some((index, value)) = coords
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "coordinate {index} is not finite ({value}); NaN and Inf are not valid coordinates"
        ));
    }
    Ok(())
}

pub fn neb_backend_energy_kcal(method: &str, smiles: &str, coords: &[f64]) -> Result<f64, String> {
    if smiles.trim().is_empty() {
        return Err("empty SMILES: at least one atom is required".to_string());
    }
    let backend = NebBackend::from_method(method)?;
    let mol = crate::graph::Molecule::from_smiles_all(smiles)?;
    let n_atoms = mol.graph.node_count();
    let n_xyz = n_atoms * 3;
    validate_neb_coords(coords, n_xyz)?;
    let elements: Vec<u8> = (0..n_atoms)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();
    let energy = neb_energy_kcal(backend, smiles, &elements, &mol, coords)?;
    if !energy.is_finite() {
        return Err(format!(
            "NEB backend '{method}' returned a non-finite energy"
        ));
    }
    Ok(energy)
}

/// Compute energy and return both energy (kcal/mol) and flat gradient (kcal/mol/Å).
///
/// # Errors
///
/// - `"empty SMILES: at least one atom is required"` for blank input.
/// - The error of [`NebBackend::from_method`] when `method` names an unknown
///   energy backend.
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"coords length {n} != 3 * atoms {m}"` when the coordinate array does not
///   hold exactly three coordinates per atom.
/// - `"coordinate {i} is not finite"` when any coordinate is NaN or infinite.
/// - A non-finite energy or gradient, or a gradient whose length differs from
///   `3 * n_atoms`, is reported as a backend error instead of being returned.
/// - Any error raised by the selected energy backend.
pub fn neb_backend_energy_and_gradient(
    method: &str,
    smiles: &str,
    coords: &[f64],
) -> Result<(f64, Vec<f64>), String> {
    if smiles.trim().is_empty() {
        return Err("empty SMILES: at least one atom is required".to_string());
    }
    let backend = NebBackend::from_method(method)?;
    let mol = crate::graph::Molecule::from_smiles_all(smiles)?;
    let n_atoms = mol.graph.node_count();
    let n_xyz = n_atoms * 3;
    validate_neb_coords(coords, n_xyz)?;
    let elements: Vec<u8> = (0..n_atoms)
        .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
        .collect();
    let mut grad = vec![0.0f64; n_xyz];
    let energy = neb_energy_and_gradient(backend, smiles, &elements, &mol, coords, &mut grad)?;
    if !energy.is_finite() {
        return Err(format!(
            "NEB backend '{method}' returned a non-finite energy"
        ));
    }
    if grad.len() != n_xyz {
        return Err(format!(
            "NEB backend '{method}' returned {} gradient values; expected {n_xyz}",
            grad.len()
        ));
    }
    if let Some((index, value)) = grad
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "NEB backend '{method}' returned a non-finite gradient at {index} ({value})"
        ));
    }
    Ok((energy, grad))
}

/// Compute energy and gradients using the specified backend.
///
/// Returns (energy_kcal_mol, gradients) or an error. The energy is in
/// **kcal/mol** and the flat gradient in **kcal/(mol·Å)**.
///
/// # Errors
///
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"coords length {n} != 3 * atoms {m}"` when the coordinate array does not
///   hold exactly three coordinates per atom.
/// - Any error raised by the selected backend, e.g. a non-converged SCF.
pub fn compute_backend_energy_and_gradients(
    backend: MdBackend,
    smiles: &str,
    elements: &[u8],
    coords: &[f64],
    grad: &mut [f64],
) -> Result<f64, String> {
    match backend {
        MdBackend::Uff => {
            let mol = crate::graph::Molecule::from_smiles(smiles)?;
            let ff = crate::forcefield::builder::build_uff_force_field(&mol);
            let e = ff.compute_system_energy_and_gradients(coords, grad);
            Ok(e)
        }
        MdBackend::Pm3 => {
            let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            let charge = net_formal_charge(&crate::graph::Molecule::from_smiles(smiles)?);
            let grad_result = crate::pm3::gradients::compute_pm3_gradient_with_charge(
                elements, &positions, charge,
            )?;
            // PM3 gradient returns eV/Å; convert to kcal/mol/Å
            let energy_kcal = grad_result.energy * 23.0605;
            for (a, g) in grad_result.gradients.iter().enumerate() {
                for d in 0..3 {
                    grad[a * 3 + d] = g[d] * 23.0605;
                }
            }
            Ok(energy_kcal)
        }
        MdBackend::Xtb => {
            let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            let grad_result = crate::xtb::gradients::compute_xtb_gradient(elements, &positions)?;
            let energy_kcal = grad_result.energy * 23.0605;
            for (a, g) in grad_result.gradients.iter().enumerate() {
                for d in 0..3 {
                    grad[a * 3 + d] = g[d] * 23.0605;
                }
            }
            Ok(energy_kcal)
        }
    }
}

/// Run molecular dynamics using Velocity Verlet with a configurable force backend.
///
/// Supports UFF, PM3, and xTB backends. PM3 and xTB use analytic gradients but
/// remain slower than UFF.
///
/// `dt_fs` is the time step in **fs**; the returned frames carry the energies
/// in **kcal/mol** and the temperature in **K**.
///
/// # Errors
///
/// - `"n_steps must be > 0"` when no integration step is requested.
/// - `"coords length {n} != 3 * atoms {m}"` when the coordinate array does not
///   hold exactly three coordinates per atom.
/// - `"MD diverged at step {n} (non-finite coordinates/energy)"` when the
///   integration produced non-finite values.
/// - Any error raised by the selected force backend.
pub fn simulate_velocity_verlet(
    smiles: &str,
    coords: &[f64],
    elements: &[u8],
    n_steps: usize,
    dt_fs: f64,
    seed: u64,
    target_temp_and_tau: Option<(f64, f64)>,
    backend: MdBackend,
) -> Result<MdTrajectory, String> {
    if n_steps == 0 {
        return Err("n_steps must be > 0".to_string());
    }
    if !dt_fs.is_finite() || dt_fs <= 0.0 {
        return Err(format!("dt_fs must be finite and > 0 (got {dt_fs})"));
    }
    if let Some((target_temp_k, tau_fs)) = target_temp_and_tau {
        if !target_temp_k.is_finite() || target_temp_k <= 0.0 {
            return Err(format!(
                "target_temp_k must be finite and > 0 (got {target_temp_k})"
            ));
        }
        if !tau_fs.is_finite() || tau_fs <= 0.0 {
            return Err(format!(
                "thermostat_tau_fs must be finite and > 0 (got {tau_fs})"
            ));
        }
    }
    let mol = crate::graph::Molecule::from_smiles(smiles)?;
    let n_atoms = elements.len();
    if mol.graph.node_count() != n_atoms {
        return Err(format!(
            "elements has {n_atoms} atoms but the SMILES has {}",
            mol.graph.node_count()
        ));
    }
    for (index, &element) in elements.iter().enumerate() {
        let smiles_element = mol.graph[petgraph::graph::NodeIndex::new(index)].element;
        if element != smiles_element {
            return Err(format!(
                "element {element} at atom {index} does not match the SMILES element {smiles_element}"
            ));
        }
    }
    if coords.len() != n_atoms * 3 {
        return Err(format!(
            "coords length {} != 3*atoms {}",
            coords.len(),
            n_atoms
        ));
    }
    if let Some((index, value)) = coords
        .iter()
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "coordinate {index} is not finite ({value}); NaN and Inf are not valid MD coordinates"
        ));
    }
    let masses_amu: Vec<f64> = elements.iter().map(|&z| atomic_mass_amu(z)).collect();
    if masses_amu.iter().any(|mass| *mass <= 0.0) {
        return Err("every MD element must have a positive atomic mass".to_string());
    }

    let mut x = coords.to_vec();
    let mut grad = vec![0.0f64; n_atoms * 3];
    let mut potential =
        compute_backend_energy_and_gradients(backend, smiles, elements, &x, &mut grad)?;
    if !potential.is_finite() {
        return Err("initial MD energy is not finite".to_string());
    }

    let mut rng = StdRng::seed_from_u64(seed);
    let mut v = vec![0.0f64; n_atoms * 3];
    let mut dof = (3 * n_atoms).saturating_sub(6).max(1);

    if let Some((target_temp_k, _)) = target_temp_and_tau {
        (v, dof) = thermal_velocities(&mut rng, &x, &masses_amu, target_temp_k);
    }

    let (ke0, t0) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
    let mut frames = vec![MdFrame {
        step: 0,
        time_fs: 0.0,
        coords: x.clone(),
        potential_energy_kcal_mol: potential,
        kinetic_energy_kcal_mol: ke0,
        temperature_k: t0,
    }];

    for step in 1..=n_steps {
        let mut a = vec![0.0f64; n_atoms * 3];
        for i in 0..n_atoms {
            let m = masses_amu[i];
            for k in 0..3 {
                a[3 * i + k] = -grad[3 * i + k] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            }
        }

        for i in 0..(n_atoms * 3) {
            x[i] += v[i] * dt_fs + 0.5 * a[i] * dt_fs * dt_fs;
        }

        potential = compute_backend_energy_and_gradients(backend, smiles, elements, &x, &mut grad)?;

        let mut a_new = vec![0.0f64; n_atoms * 3];
        for i in 0..n_atoms {
            let m = masses_amu[i];
            for k in 0..3 {
                a_new[3 * i + k] = -grad[3 * i + k] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            }
        }

        for i in 0..(n_atoms * 3) {
            v[i] += 0.5 * (a[i] + a_new[i]) * dt_fs;
        }

        let (mut ke, mut temp_k) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
        if let Some((target_temp_k, tau_fs)) = target_temp_and_tau {
            let tau = tau_fs.max(1e-6);
            let lambda = (1.0 + (dt_fs / tau) * (target_temp_k / temp_k.max(1e-6) - 1.0)).sqrt();
            let lambda = lambda.clamp(0.5, 2.0);
            for vi in &mut v {
                *vi *= lambda;
            }
            let kt = kinetic_energy_and_temperature(&v, &masses_amu, dof);
            ke = kt.0;
            temp_k = kt.1;
        }

        if !x.iter().all(|v| v.is_finite()) || !potential.is_finite() {
            return Err(format!("MD diverged at step {}", step));
        }

        frames.push(MdFrame {
            step,
            time_fs: step as f64 * dt_fs,
            coords: x.clone(),
            potential_energy_kcal_mol: potential,
            kinetic_energy_kcal_mol: ke,
            temperature_k: temp_k,
        });
    }

    let energy_drift_percent = if target_temp_and_tau.is_none() {
        let e0 = frames[0].potential_energy_kcal_mol + frames[0].kinetic_energy_kcal_mol;
        let ef = frames
            .last()
            .map(|f| f.potential_energy_kcal_mol + f.kinetic_energy_kcal_mol)
            .unwrap_or(e0);
        if e0.abs() > 1e-10 {
            Some((ef - e0) / e0.abs() * 100.0)
        } else {
            None
        }
    } else {
        None
    };

    Ok(MdTrajectory {
        frames,
        dt_fs,
        notes: vec![format!("Velocity Verlet with {:?} backend.", backend)],
        energy_drift_percent,
    })
}

/// Nosé-Hoover chain thermostat for rigorous NVT sampling.
///
/// Implements a chain of `chain_length` thermostats coupled to velocities.
/// Produces canonical (NVT) ensemble with correct fluctuations.
///
/// `dt_fs` is the time step in **fs** and `target_temp_k` the target
/// temperature in **K**; the returned frames carry the energies in
/// **kcal/mol**.
///
/// # Errors
///
/// - `"n_steps must be > 0"` when no integration step is requested.
/// - `"coords length mismatch"` when the coordinate array does not hold
///   exactly three coordinates per atom.
/// - `"NH-MD diverged at step {n}"` when the integration produced non-finite
///   values.
/// - Any error raised by the selected force backend.
pub fn simulate_nose_hoover(
    smiles: &str,
    coords: &[f64],
    elements: &[u8],
    n_steps: usize,
    dt_fs: f64,
    target_temp_k: f64,
    thermostat_mass: f64,
    chain_length: usize,
    seed: u64,
    backend: MdBackend,
) -> Result<MdTrajectory, String> {
    if n_steps == 0 {
        return Err("n_steps must be > 0".to_string());
    }
    let n_atoms = elements.len();
    if coords.len() != n_atoms * 3 {
        return Err("coords length mismatch".to_string());
    }
    if !thermostat_mass.is_finite() || thermostat_mass <= 0.0 {
        return Err(format!(
            "thermostat_mass must be finite and > 0 (got {thermostat_mass})"
        ));
    }

    let masses_amu: Vec<f64> = elements.iter().map(|&z| atomic_mass_amu(z)).collect();
    let mut x = coords.to_vec();
    let mut grad = vec![0.0f64; n_atoms * 3];
    let mut potential =
        compute_backend_energy_and_gradients(backend, smiles, elements, &x, &mut grad)?;
    if !potential.is_finite() {
        return Err("initial MD energy is not finite".to_string());
    }

    let mut rng = StdRng::seed_from_u64(seed);
    let (mut v, dof) = thermal_velocities(&mut rng, &x, &masses_amu, target_temp_k);

    // Thermostat velocities (1/fs) and masses (kcal/mol·fs²) of the chain.
    let chain_len = chain_length.max(1);
    let kt = R_GAS_KCAL_MOLK * target_temp_k;
    let q = vec![thermostat_mass; chain_len];
    let mut v_xi = vec![0.0f64; chain_len];

    let (ke0, t0) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
    let mut frames = vec![MdFrame {
        step: 0,
        time_fs: 0.0,
        coords: x.clone(),
        potential_energy_kcal_mol: potential,
        kinetic_energy_kcal_mol: ke0,
        temperature_k: t0,
    }];

    for step in 1..=n_steps {
        let (ke, _) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
        let scale = nose_hoover_half_step(ke, dof as f64, kt, &q, &mut v_xi, dt_fs);
        v.iter_mut().for_each(|value| *value *= scale);

        // Velocity Verlet: half-step velocity
        for i in 0..n_atoms {
            let m = masses_amu[i];
            for k in 0..3 {
                v[3 * i + k] -= 0.5 * dt_fs * grad[3 * i + k] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            }
        }

        // Position update
        for i in 0..(n_atoms * 3) {
            x[i] += v[i] * dt_fs;
        }

        // New forces
        potential = compute_backend_energy_and_gradients(backend, smiles, elements, &x, &mut grad)?;

        // Velocity Verlet: second half-step velocity
        for i in 0..n_atoms {
            let m = masses_amu[i];
            for k in 0..3 {
                v[3 * i + k] -= 0.5 * dt_fs * grad[3 * i + k] / (m * AMU_ANGFS2_TO_KCAL_MOL);
            }
        }

        let (ke, _) = kinetic_energy_and_temperature(&v, &masses_amu, dof);
        let scale = nose_hoover_half_step(ke, dof as f64, kt, &q, &mut v_xi, dt_fs);
        v.iter_mut().for_each(|value| *value *= scale);

        let (ke_final, temp_k) = kinetic_energy_and_temperature(&v, &masses_amu, dof);

        if !x.iter().all(|v| v.is_finite()) || !potential.is_finite() {
            return Err(format!("NH-MD diverged at step {}", step));
        }

        frames.push(MdFrame {
            step,
            time_fs: step as f64 * dt_fs,
            coords: x.clone(),
            potential_energy_kcal_mol: potential,
            kinetic_energy_kcal_mol: ke_final,
            temperature_k: temp_k,
        });
    }

    // Temperature analysis
    let temps: Vec<f64> = frames
        .iter()
        .skip(frames.len() / 5)
        .map(|f| f.temperature_k)
        .collect();
    let avg_temp = temps.iter().sum::<f64>() / temps.len() as f64;
    let temp_variance =
        temps.iter().map(|t| (t - avg_temp).powi(2)).sum::<f64>() / temps.len() as f64;

    Ok(MdTrajectory {
        frames,
        dt_fs,
        notes: vec![
            format!(
                "Nosé-Hoover chain thermostat (chain={}) with {:?} backend.",
                chain_len, backend
            ),
            format!(
                "Target T = {:.1} K, avg T = {:.1} K, σ(T) = {:.1} K",
                target_temp_k,
                avg_temp,
                temp_variance.sqrt()
            ),
        ],
        energy_drift_percent: None,
    })
}

/// Export an MD trajectory to XYZ format string.
///
/// Each frame becomes a block with atom count, comment line (step/energy/temp),
/// and atom coordinates.
pub fn trajectory_to_xyz(trajectory: &MdTrajectory, elements: &[u8]) -> String {
    let n_atoms = elements.len();
    let mut output = String::new();

    for frame in &trajectory.frames {
        output.push_str(&format!("{}\n", n_atoms));
        output.push_str(&format!(
            "step={} t={:.1}fs E_pot={:.4} E_kin={:.4} T={:.1}K\n",
            frame.step,
            frame.time_fs,
            frame.potential_energy_kcal_mol,
            frame.kinetic_energy_kcal_mol,
            frame.temperature_k,
        ));
        for i in 0..n_atoms {
            let sym = element_symbol(elements[i]);
            output.push_str(&format!(
                "{} {:.6} {:.6} {:.6}\n",
                sym,
                frame.coords[3 * i],
                frame.coords[3 * i + 1],
                frame.coords[3 * i + 2],
            ));
        }
    }
    output
}

fn element_symbol(z: u8) -> &'static str {
    match z {
        1 => "H",
        2 => "He",
        3 => "Li",
        4 => "Be",
        5 => "B",
        6 => "C",
        7 => "N",
        8 => "O",
        9 => "F",
        10 => "Ne",
        11 => "Na",
        12 => "Mg",
        13 => "Al",
        14 => "Si",
        15 => "P",
        16 => "S",
        17 => "Cl",
        18 => "Ar",
        19 => "K",
        20 => "Ca",
        22 => "Ti",
        24 => "Cr",
        25 => "Mn",
        26 => "Fe",
        27 => "Co",
        28 => "Ni",
        29 => "Cu",
        30 => "Zn",
        35 => "Br",
        44 => "Ru",
        46 => "Pd",
        47 => "Ag",
        53 => "I",
        78 => "Pt",
        79 => "Au",
        _ => "X",
    }
}

// ═══════════════════════════════════════════════════════════════════════════
//  Reaction dynamics: SMILES → embed → complex → NEB → full frame path
// ═══════════════════════════════════════════════════════════════════════════

/// Configuration for a full reaction dynamics computation.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct ReactionDynamicsConfig {
    /// Number of NEB images for the reactive region.
    pub n_neb_images: usize,
    /// NEB spring-coupled relaxation iterations.
    pub neb_iterations: usize,
    /// NEB spring constant (kcal/mol/Å²).
    pub spring_k: f64,
    /// NEB optimisation step size (Å).
    pub step_size: f64,
    /// Number of approach frames (molecules approaching).
    pub n_approach_frames: usize,
    /// Number of departure frames (products separating).
    pub n_departure_frames: usize,
    /// Far distance (Å) at start/end of approach/departure.
    pub far_distance: f64,
    /// Target distance between reactive atoms in the complexes (Å).
    pub reactive_distance: f64,
    /// Random seed for conformer generation.
    pub seed: u64,
}

impl Default for ReactionDynamicsConfig {
    fn default() -> Self {
        Self {
            n_neb_images: 30,
            neb_iterations: 100,
            spring_k: 0.1,
            step_size: 0.01,
            n_approach_frames: 15,
            n_departure_frames: 15,
            far_distance: 8.0,
            reactive_distance: 2.0,
            seed: 42,
        }
    }
}

/// A single frame along the reaction coordinate.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionDynamicsFrame {
    /// Frame index (0-based).
    pub index: usize,
    /// Flat xyz coordinates `[x0,y0,z0, x1,y1,z1, ...]` in Å.
    pub coords: Vec<f64>,
    /// Energy at this frame (kcal/mol).
    pub energy_kcal_mol: f64,
    /// Phase label: `"approach"`, `"reaction"`, or `"departure"`.
    pub phase: String,
}

/// Full result of a reaction dynamics computation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionDynamicsResult {
    /// All frames ordered along the reaction coordinate.
    pub frames: Vec<ReactionDynamicsFrame>,
    /// Atomic numbers for every atom in each frame (same for all frames).
    pub elements: Vec<u8>,
    /// Frame index of the transition state (highest energy).
    pub ts_frame_index: usize,
    /// Activation energy (kcal/mol) = E(TS) − E(first frame).
    pub activation_energy_kcal_mol: f64,
    /// Reaction energy (kcal/mol) = E(last frame) − E(first frame).
    pub reaction_energy_kcal_mol: f64,
    /// Method used for energy/gradient evaluation.
    pub method: String,
    /// Number of atoms per frame.
    pub n_atoms: usize,
    /// Informational notes.
    pub notes: Vec<String>,
}

/// Centre-of-mass of a flat coordinate array.
pub fn com_flat(coords: &[f64]) -> [f64; 3] {
    let n = coords.len() / 3;
    if n == 0 {
        return [0.0; 3];
    }
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut cz = 0.0;
    for i in 0..n {
        cx += coords[i * 3];
        cy += coords[i * 3 + 1];
        cz += coords[i * 3 + 2];
    }
    let nf = n as f64;
    [cx / nf, cy / nf, cz / nf]
}

/// Translate coords so COM is at origin.
pub fn centre_at_origin(coords: &mut [f64]) {
    let [cx, cy, cz] = com_flat(coords);
    for i in (0..coords.len()).step_by(3) {
        coords[i] -= cx;
        coords[i + 1] -= cy;
        coords[i + 2] -= cz;
    }
}

/// Rodrigues rotation: rotate flat coords so direction `from` aligns with `to`.
fn rotate_to_align(coords: &mut [f64], from: [f64; 3], to: [f64; 3]) {
    let fl = (from[0] * from[0] + from[1] * from[1] + from[2] * from[2]).sqrt();
    let tl = (to[0] * to[0] + to[1] * to[1] + to[2] * to[2]).sqrt();
    if fl < 1e-10 || tl < 1e-10 {
        return;
    }
    let fx = from[0] / fl;
    let fy = from[1] / fl;
    let fz = from[2] / fl;
    let tx = to[0] / tl;
    let ty = to[1] / tl;
    let tz = to[2] / tl;

    let kx = fy * tz - fz * ty;
    let ky = fz * tx - fx * tz;
    let kz = fx * ty - fy * tx;
    let sin_a = (kx * kx + ky * ky + kz * kz).sqrt();
    let cos_a = fx * tx + fy * ty + fz * tz;

    if sin_a < 1e-10 {
        if cos_a > 0.0 {
            return; // already aligned
        }
        // Anti-aligned: half turn about any axis u perpendicular to `from`,
        // x → 2(u·x)u − x. Negating one component would mirror the molecule.
        let u = if fx.abs() < 0.9 {
            [0.0, fz, -fy] // from × x̂
        } else {
            [-fz, 0.0, fx] // from × ŷ
        };
        let norm = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let u = u.map(|value| value / norm);
        for atom in coords.chunks_exact_mut(3) {
            let dot = u[0] * atom[0] + u[1] * atom[1] + u[2] * atom[2];
            for d in 0..3 {
                atom[d] = 2.0 * dot * u[d] - atom[d];
            }
        }
        return;
    }

    let nkx = kx / sin_a;
    let nky = ky / sin_a;
    let nkz = kz / sin_a;
    let c = cos_a;
    let s = sin_a;
    let t1 = 1.0 - c;

    for i in (0..coords.len()).step_by(3) {
        let x = coords[i];
        let y = coords[i + 1];
        let z = coords[i + 2];
        let dot = nkx * x + nky * y + nkz * z;
        coords[i] = x * c + (nky * z - nkz * y) * s + nkx * dot * t1;
        coords[i + 1] = y * c + (nkz * x - nkx * z) * s + nky * dot * t1;
        coords[i + 2] = z * c + (nkx * y - nky * x) * s + nkz * dot * t1;
    }
}

/// Build a reactive complex from separately-embedded molecule conformers.
///
/// Each molecule is centred at its own COM, then the first two are oriented so
/// their closest-pair atoms face each other at `reactive_dist` Å apart.
/// Returns `(flat_coords, elements)` with the overall COM at origin.
fn build_reaction_complex(
    conformers: &[crate::ConformerResult],
    reactive_dist: f64,
) -> (Vec<f64>, Vec<u8>) {
    if conformers.is_empty() {
        return (vec![], vec![]);
    }

    // Centre each molecule at its own COM
    let mut mols: Vec<(Vec<f64>, Vec<u8>)> = conformers
        .iter()
        .map(|c| {
            let mut coords = c.coords.clone();
            centre_at_origin(&mut coords);
            (coords, c.elements.clone())
        })
        .collect();

    if mols.len() == 1 {
        let (mut coords, elems) = mols.remove(0);
        centre_at_origin(&mut coords);
        return (coords.to_vec(), elems);
    }

    // Find closest inter-molecular pair between mol 0 and mol 1
    let n0 = mols[0].1.len();
    let n1 = mols[1].1.len();
    let mut best_i = 0usize;
    let mut best_j = 0usize;
    let mut best_d2 = f64::INFINITY;
    // Use a reference offset so we rank "face-to-face" proximity
    let ref_off = 4.0;
    for i in 0..n0 {
        let xi = mols[0].0[i * 3];
        let yi = mols[0].0[i * 3 + 1];
        let zi = mols[0].0[i * 3 + 2];
        for j in 0..n1 {
            let dx = mols[1].0[j * 3] + ref_off - xi;
            let dy = mols[1].0[j * 3 + 1] - yi;
            let dz = mols[1].0[j * 3 + 2] - zi;
            let d2 = dx * dx + dy * dy + dz * dz;
            if d2 < best_d2 {
                best_d2 = d2;
                best_i = i;
                best_j = j;
            }
        }
    }

    // Orient mol 0 reactive atom → +X
    {
        let rx = mols[0].0[best_i * 3];
        let ry = mols[0].0[best_i * 3 + 1];
        let rz = mols[0].0[best_i * 3 + 2];
        let rl = (rx * rx + ry * ry + rz * rz).sqrt();
        if rl > 0.05 {
            rotate_to_align(&mut mols[0].0, [rx / rl, ry / rl, rz / rl], [1.0, 0.0, 0.0]);
        }
    }

    // Orient mol 1 reactive atom → −X
    {
        let rx = mols[1].0[best_j * 3];
        let ry = mols[1].0[best_j * 3 + 1];
        let rz = mols[1].0[best_j * 3 + 2];
        let rl = (rx * rx + ry * ry + rz * rz).sqrt();
        if rl > 0.05 {
            rotate_to_align(
                &mut mols[1].0,
                [rx / rl, ry / rl, rz / rl],
                [-1.0, 0.0, 0.0],
            );
        }
    }

    // Place mol 1 so reactive atoms are `reactive_dist` apart along X
    let ra_x = mols[0].0[best_i * 3];
    let rb_x = mols[1].0[best_j * 3];
    let offset_x = ra_x - rb_x + reactive_dist;

    // Assemble combined coords
    let total_atoms: usize = mols.iter().map(|(_, e)| e.len()).sum();
    let mut all_coords = Vec::with_capacity(total_atoms * 3);
    let mut all_elements = Vec::with_capacity(total_atoms);

    // Mol 0 — no offset
    all_coords.extend_from_slice(&mols[0].0);
    all_elements.extend_from_slice(&mols[0].1);

    // Mol 1 — shifted along X
    for k in 0..n1 {
        all_coords.push(mols[1].0[k * 3] + offset_x);
        all_coords.push(mols[1].0[k * 3 + 1]);
        all_coords.push(mols[1].0[k * 3 + 2]);
    }
    all_elements.extend_from_slice(&mols[1].1);

    // Spectator molecules (m ≥ 2) — stacked further along +X
    let mut extra = offset_x + 4.0;
    for mol in mols.iter().skip(2) {
        for k in 0..mol.1.len() {
            all_coords.push(mol.0[k * 3] + extra);
            all_coords.push(mol.0[k * 3 + 1]);
            all_coords.push(mol.0[k * 3 + 2]);
        }
        all_elements.extend_from_slice(&mol.1);
        extra += 4.0;
    }

    centre_at_origin(&mut all_coords);
    (all_coords, all_elements)
}

/// Greedy atom mapping between two complexes by element and distance.
///
/// Returns `mapping[i]` = index in the product complex that corresponds
/// to reactant atom `i`. Matches atoms of the same element, choosing the
/// closest unmatched pair greedily.
///
/// # Errors
///
/// - `"Atom count mismatch: {n} reactant atoms vs {m} product atoms"` when the
///   two complexes have different numbers of atoms.
/// - `"Element Z={z} present in reactants but not products"` when an element
///   occurs on one side only.
/// - `"Element Z={z}: {n} in reactants vs {m} in products"` when an element
///   occurs a different number of times on the two sides.
/// - Any error raised while matching the atom pairs.
///
/// Map product atoms to reactant atom indices when a labelled graph
/// isomorphism is unavailable (a connectivity- or bond-order-changing
/// reaction).
///
/// If the two element sequences match, the identity mapping is returned; this
/// is the normal way a product SMILES is written and avoids permuting
/// chemically equivalent hydrogens. Otherwise the product is Kabsch-aligned to
/// the reactant on its heavy atoms, heavy atoms are matched by element and
/// distance, and hydrogens are kept on the same parent heavy atom when
/// possible. The mapping is a heuristic fallback, not a substitute for
/// explicit endpoints or a SMIRKS atom map.
///
/// # Errors
///
/// Returns `Err` for an atom-count/element-count mismatch, a coordinate array
/// that is not exactly `3N`, non-finite coordinates, or an incomplete mapping.
pub fn map_atoms_greedy(
    r_elements: &[u8],
    r_coords: &[f64],
    p_elements: &[u8],
    p_coords: &[f64],
) -> Result<Vec<usize>, String> {
    let n = r_elements.len();
    if n != p_elements.len() {
        return Err(format!(
            "Atom count mismatch: {} reactant atoms vs {} product atoms",
            n,
            p_elements.len(),
        ));
    }
    if r_coords.len() != n * 3 || p_coords.len() != n * 3 {
        return Err(format!(
            "coordinate length mismatch: reactant {} / product {} values for {n} atoms",
            r_coords.len(),
            p_coords.len()
        ));
    }
    if r_coords
        .iter()
        .chain(p_coords.iter())
        .any(|value| !value.is_finite())
    {
        return Err("coordinates must be finite for atom mapping".to_string());
    }

    // When both SMILES use the same element sequence, treat the product atom
    // order as the intended correspondence. This is the normal way a
    // connectivity-changing reaction is written (e.g. `CC=O -> C=C-O`), and it
    // avoids an arbitrary distance permutation of chemically equivalent
    // hydrogens. Reactions whose product SMILES uses a different order should
    // supply explicit `fixed_end_coords` (or a same-topology graph mapping).
    if r_elements == p_elements {
        return Ok((0..n).collect());
    }

    // Otherwise align the product's heavy-atom frame to the reactant before
    // matching by distance; an arbitrary embedding orientation would map the
    // transferring H to a different atom and create a high-barrier path.
    let aligned_product =
        align_product_for_distance_mapping(r_elements, p_elements, r_coords, p_coords);

    let mut mapping = vec![usize::MAX; n];
    let mut used_p = vec![false; n];

    let r_heavy: Vec<usize> = (0..n).filter(|&index| r_elements[index] != 1).collect();
    let p_heavy: Vec<usize> = (0..n).filter(|&index| p_elements[index] != 1).collect();
    if r_heavy.len() != p_heavy.len() {
        return Err("hydrogen/heavy-atom counts differ between reactants and products".to_string());
    }

    // Heavy atoms: element-preserving greedy matching after alignment.
    let mut heavy_elements: Vec<u8> = r_heavy.iter().map(|&index| r_elements[index]).collect();
    heavy_elements.sort_unstable();
    heavy_elements.dedup();
    for element in heavy_elements {
        let rs: Vec<usize> = r_heavy
            .iter()
            .copied()
            .filter(|&index| r_elements[index] == element)
            .collect();
        let ps: Vec<usize> = p_heavy
            .iter()
            .copied()
            .filter(|&index| p_elements[index] == element)
            .collect();
        if rs.len() != ps.len() {
            return Err(format!(
                "Element Z={element}: {} in reactants vs {} in products",
                rs.len(),
                ps.len()
            ));
        }
        for (ri, pi, _) in sorted_atom_pairs(&rs, &ps, r_coords, &aligned_product) {
            if mapping[ri] == usize::MAX && !used_p[pi] {
                mapping[ri] = pi;
                used_p[pi] = true;
            }
        }
    }

    let r_hydrogens: Vec<usize> = (0..n).filter(|&index| r_elements[index] == 1).collect();
    let p_hydrogens: Vec<usize> = (0..n).filter(|&index| p_elements[index] == 1).collect();
    if r_hydrogens.len() != p_hydrogens.len() {
        return Err(format!(
            "Element Z=1: {} in reactants vs {} in products",
            r_hydrogens.len(),
            p_hydrogens.len()
        ));
    }

    // Hydrogens: keep them on the same heavy atom whenever possible. Only the
    // hydrogens whose parent changes (the reactive ones) are matched globally.
    if !r_hydrogens.is_empty() {
        if !r_heavy.is_empty() {
            let r_parent: std::collections::HashMap<usize, usize> = r_hydrogens
                .iter()
                .filter_map(|&h| nearest_heavy_parent(r_coords, h, &r_heavy).map(|p| (h, p)))
                .collect();
            let p_parent: std::collections::HashMap<usize, usize> = p_hydrogens
                .iter()
                .filter_map(|&h| nearest_heavy_parent(p_coords, h, &p_heavy).map(|p| (h, p)))
                .collect();

            for &ri in &r_heavy {
                let pj = mapping[ri];
                if pj == usize::MAX || !used_p[pj] {
                    continue;
                }
                let rs: Vec<usize> = r_hydrogens
                    .iter()
                    .copied()
                    .filter(|h| r_parent.get(h) == Some(&ri) && mapping[*h] == usize::MAX)
                    .collect();
                let ps: Vec<usize> = p_hydrogens
                    .iter()
                    .copied()
                    .filter(|h| p_parent.get(h) == Some(&pj) && !used_p[*h])
                    .collect();
                for (rh, ph, _) in sorted_atom_pairs(&rs, &ps, r_coords, &aligned_product) {
                    if mapping[rh] == usize::MAX && !used_p[ph] {
                        mapping[rh] = ph;
                        used_p[ph] = true;
                    }
                }
            }
        }

        let rs: Vec<usize> = r_hydrogens
            .iter()
            .copied()
            .filter(|&h| mapping[h] == usize::MAX)
            .collect();
        let ps: Vec<usize> = p_hydrogens
            .iter()
            .copied()
            .filter(|&h| !used_p[h])
            .collect();
        for (rh, ph, _) in sorted_atom_pairs(&rs, &ps, r_coords, &aligned_product) {
            if mapping[rh] == usize::MAX && !used_p[ph] {
                mapping[rh] = ph;
                used_p[ph] = true;
            }
        }
    }

    if mapping.contains(&usize::MAX) {
        return Err("atom mapping is incomplete".to_string());
    }
    Ok(mapping)
}

fn atom_distance_sq(a: &[f64], ai: usize, b: &[f64], bi: usize) -> f64 {
    let dx = a[ai * 3] - b[bi * 3];
    let dy = a[ai * 3 + 1] - b[bi * 3 + 1];
    let dz = a[ai * 3 + 2] - b[bi * 3 + 2];
    dx * dx + dy * dy + dz * dz
}

fn sorted_atom_pairs(
    rs: &[usize],
    ps: &[usize],
    r_coords: &[f64],
    p_coords: &[f64],
) -> Vec<(usize, usize, f64)> {
    let mut pairs = Vec::with_capacity(rs.len() * ps.len());
    for &ri in rs {
        for &pi in ps {
            pairs.push((ri, pi, atom_distance_sq(r_coords, ri, p_coords, pi)));
        }
    }
    pairs.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap_or(std::cmp::Ordering::Equal));
    pairs
}

fn nearest_heavy_parent(coords: &[f64], hydrogen: usize, heavy: &[usize]) -> Option<usize> {
    heavy.iter().copied().min_by(|&a, &b| {
        atom_distance_sq(coords, hydrogen, coords, a)
            .partial_cmp(&atom_distance_sq(coords, hydrogen, coords, b))
            .unwrap_or(std::cmp::Ordering::Equal)
    })
}

fn bond_order_code(order: &crate::graph::BondOrder) -> u8 {
    match order {
        crate::graph::BondOrder::Single => 1,
        crate::graph::BondOrder::Double => 2,
        crate::graph::BondOrder::Triple => 3,
        crate::graph::BondOrder::Aromatic => 4,
        crate::graph::BondOrder::Unknown => 0,
        _ => 0,
    }
}

/// Extract element labels and a bond-order-labelled adjacency list.
fn molecule_elements_and_adjacency(
    mol: &crate::graph::Molecule,
) -> (Vec<u8>, Vec<Vec<(usize, u8)>>) {
    let n = mol.graph.node_count();
    let mut elements = vec![0u8; n];
    for i in 0..n {
        elements[i] = mol.graph[petgraph::graph::NodeIndex::new(i)].element;
    }
    let mut adjacency = vec![Vec::new(); n];
    for edge in mol.graph.edge_indices() {
        let Some((a, b)) = mol.graph.edge_endpoints(edge) else {
            continue;
        };
        let order = bond_order_code(&mol.graph[edge].order);
        adjacency[a.index()].push((b.index(), order));
        adjacency[b.index()].push((a.index(), order));
    }
    for neighbours in &mut adjacency {
        neighbours.sort_unstable_by_key(|&(index, _)| index);
    }
    (elements, adjacency)
}

fn bond_between(adjacency: &[Vec<(usize, u8)>], a: usize, b: usize) -> Option<u8> {
    adjacency[a]
        .binary_search_by_key(&b, |&(index, _)| index)
        .ok()
        .map(|position| adjacency[a][position].1)
}

struct AtomMapSearch<'a> {
    r_elements: &'a [u8],
    p_elements: &'a [u8],
    r_adjacency: &'a [Vec<(usize, u8)>],
    p_adjacency: &'a [Vec<(usize, u8)>],
    order: &'a [usize],
    mapping: Vec<usize>,
    used: Vec<bool>,
    r_coords: &'a [f64],
    p_coords: &'a [f64],
    best: Option<(f64, Vec<usize>)>,
    leaves: usize,
    truncated: bool,
}

impl AtomMapSearch<'_> {
    fn signature(
        adjacency: &[Vec<(usize, u8)>],
        elements: &[u8],
        atom: usize,
        unavailable: impl Fn(usize) -> bool,
    ) -> Vec<(u8, u8, usize)> {
        let mut signature: Vec<(u8, u8, usize)> = adjacency[atom]
            .iter()
            .filter(|&&(neighbour, _)| !unavailable(neighbour))
            .map(|&(neighbour, order)| (elements[neighbour], order, adjacency[neighbour].len()))
            .collect();
        signature.sort_unstable();
        signature
    }

    fn candidate_is_consistent(&self, reactant_atom: usize, product_atom: usize) -> bool {
        if self.p_elements[product_atom] != self.r_elements[reactant_atom]
            || self.p_adjacency[product_atom].len() != self.r_adjacency[reactant_atom].len()
        {
            return false;
        }
        for (mapped_reactant, &mapped_product) in self.mapping.iter().enumerate() {
            if mapped_product == usize::MAX {
                continue;
            }
            let reactant_bond = bond_between(self.r_adjacency, reactant_atom, mapped_reactant);
            let product_bond = bond_between(self.p_adjacency, product_atom, mapped_product);
            if reactant_bond != product_bond {
                return false;
            }
        }
        let reactant_signature = Self::signature(
            self.r_adjacency,
            self.r_elements,
            reactant_atom,
            |neighbour| self.mapping[neighbour] != usize::MAX,
        );
        let product_signature = Self::signature(
            self.p_adjacency,
            self.p_elements,
            product_atom,
            |neighbour| self.used[neighbour],
        );
        reactant_signature == product_signature
    }

    fn evaluate_leaf(&mut self) {
        let reordered = reorder_coords(self.p_coords, &self.mapping);
        let Ok(alignment) =
            crate::alignment::kabsch::try_align_coordinates(self.r_coords, &reordered)
        else {
            return;
        };
        if !alignment.rmsd.is_finite() {
            return;
        }
        let better = match &self.best {
            None => true,
            Some((best_cost, best_mapping)) => {
                alignment.rmsd < *best_cost - 1e-12
                    || ((alignment.rmsd - *best_cost).abs() <= 1e-12
                        && self.mapping < *best_mapping)
            }
        };
        if better {
            self.best = Some((alignment.rmsd, self.mapping.clone()));
        }
    }

    fn recurse(&mut self, depth: usize) {
        if self.truncated {
            return;
        }
        if depth == self.order.len() {
            if self.leaves >= 4096 {
                self.truncated = true;
                return;
            }
            self.leaves += 1;
            self.evaluate_leaf();
            return;
        }
        let reactant_atom = self.order[depth];
        for product_atom in 0..self.p_elements.len() {
            if self.used[product_atom] || !self.candidate_is_consistent(reactant_atom, product_atom)
            {
                continue;
            }
            self.mapping[reactant_atom] = product_atom;
            self.used[product_atom] = true;
            self.recurse(depth + 1);
            self.used[product_atom] = false;
            self.mapping[reactant_atom] = usize::MAX;
            if self.truncated {
                return;
            }
        }
    }
}

/// Map reactant atoms onto product atoms by element- and bond-order-labelled
/// graph isomorphism.
///
/// The search enumerates every labelled-graph isomorphism (element, degree,
/// adjacency and bond order) and scores each complete mapping by the Kabsch
/// RMSD of the corresponding coordinates. The best-scoring mapping is chosen,
/// so symmetry-equivalent atoms follow the geometry instead of the SMILES
/// atom order. The search is capped at 4096 complete mappings; the cap keeps
/// highly symmetric systems deterministic and bounded.
///
/// Reactions that change connectivity or bond orders (including hydrogen
/// migration) have no labelled-graph isomorphism and are rejected. Use the 3D
/// reaction-dynamics path for those, which keeps a distance-based fallback.
///
/// Returns `mapping[i] = product atom index` for every reactant atom `i`.
///
/// # Errors
///
/// - `"Atom count mismatch..."` when the two molecules have different atom
///   counts.
/// - `"Element Z=... present in reactants but not products"` or a count
///   mismatch for an element.
/// - `"coordinate length mismatch..."` or non-finite coordinates.
/// - `"reactant and product graphs are not isomorphic..."` when no mapping
///   preserves element, connectivity and bond order.
pub fn map_atoms_isomorphic(
    r_mol: &crate::graph::Molecule,
    p_mol: &crate::graph::Molecule,
    r_coords: &[f64],
    p_coords: &[f64],
) -> Result<Vec<usize>, String> {
    let (r_elements, r_adjacency) = molecule_elements_and_adjacency(r_mol);
    let (p_elements, p_adjacency) = molecule_elements_and_adjacency(p_mol);
    let n = r_elements.len();
    if n != p_elements.len() {
        return Err(format!(
            "Atom count mismatch: {n} reactant atoms vs {} product atoms",
            p_elements.len()
        ));
    }
    if r_coords.len() != n * 3 || p_coords.len() != n * 3 {
        return Err(format!(
            "coordinate length mismatch: reactant {} / product {} values for {n} atoms",
            r_coords.len(),
            p_coords.len()
        ));
    }
    if r_coords
        .iter()
        .chain(p_coords)
        .any(|value| !value.is_finite())
    {
        return Err("coordinates must be finite for atom mapping".to_string());
    }

    let mut r_counts = [0usize; 256];
    let mut p_counts = [0usize; 256];
    for &element in &r_elements {
        r_counts[element as usize] += 1;
    }
    for &element in &p_elements {
        p_counts[element as usize] += 1;
    }
    for element in 0..256usize {
        if r_counts[element] != p_counts[element] {
            if p_counts[element] == 0 {
                return Err(format!(
                    "Element Z={element} present in reactants but not products"
                ));
            }
            return Err(format!(
                "Element Z={element}: {} in reactants vs {} in products",
                r_counts[element], p_counts[element]
            ));
        }
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        r_adjacency[b]
            .len()
            .cmp(&r_adjacency[a].len())
            .then_with(|| r_elements[a].cmp(&r_elements[b]))
            .then_with(|| a.cmp(&b))
    });

    let mut search = AtomMapSearch {
        r_elements: &r_elements,
        p_elements: &p_elements,
        r_adjacency: &r_adjacency,
        p_adjacency: &p_adjacency,
        order: &order,
        mapping: vec![usize::MAX; n],
        used: vec![false; n],
        r_coords,
        p_coords,
        best: None,
        leaves: 0,
        truncated: false,
    };
    search.recurse(0);

    search.best.map(|(_, mapping)| mapping).ok_or_else(|| {
        "reactant and product graphs are not isomorphic under element/connectivity/bond-order \
         labels; the 1D path requires the same bonding topology"
            .to_string()
    })
}

/// Superpose the product onto the reactant using heavy atoms in input order.
///
/// Returns a copy of `p_coords` rotated and translated so that its non-hydrogen
/// frame matches `r_coords`. If there are fewer than three heavy atoms or the
/// alignment fails, the original product coordinates are returned unchanged.
pub fn align_product_for_distance_mapping(
    r_elements: &[u8],
    p_elements: &[u8],
    r_coords: &[f64],
    p_coords: &[f64],
) -> Vec<f64> {
    if r_coords.len() != p_coords.len() || !r_coords.len().is_multiple_of(3) {
        return p_coords.to_vec();
    }
    let mut heavy: Vec<usize> = r_elements
        .iter()
        .enumerate()
        .filter_map(|(index, &element)| (element != 1).then_some(index))
        .collect();
    if heavy.len() < 3 {
        heavy = (0..r_elements.len()).collect();
    }
    let r_heavy_elements: Vec<u8> = heavy.iter().map(|&index| r_elements[index]).collect();
    let p_heavy_elements: Vec<u8> = heavy
        .iter()
        .filter_map(|&index| p_elements.get(index).copied())
        .collect();
    if r_heavy_elements != p_heavy_elements {
        return p_coords.to_vec();
    }
    if heavy.len() < 3 {
        return p_coords.to_vec();
    }
    let r_heavy: Vec<f64> = heavy
        .iter()
        .flat_map(|&index| r_coords[index * 3..index * 3 + 3].iter().copied())
        .collect();
    let p_heavy: Vec<f64> = heavy
        .iter()
        .flat_map(|&index| p_coords[index * 3..index * 3 + 3].iter().copied())
        .collect();
    let alignment = crate::alignment::align_coordinates(&p_heavy, &r_heavy);
    if !alignment.is_valid() {
        return p_coords.to_vec();
    }
    let centroid = |coords: &[f64]| {
        let n = (coords.len() / 3).max(1) as f64;
        [
            coords.iter().step_by(3).sum::<f64>() / n,
            coords.iter().skip(1).step_by(3).sum::<f64>() / n,
            coords.iter().skip(2).step_by(3).sum::<f64>() / n,
        ]
    };
    let p_center = centroid(&p_heavy);
    let r_center = centroid(&r_heavy);
    let rotation = alignment.rotation;
    let mut aligned = vec![0.0; p_coords.len()];
    for atom in 0..(p_coords.len() / 3) {
        let x = p_coords[atom * 3] - p_center[0];
        let y = p_coords[atom * 3 + 1] - p_center[1];
        let z = p_coords[atom * 3 + 2] - p_center[2];
        aligned[atom * 3] =
            rotation[0][0] * x + rotation[0][1] * y + rotation[0][2] * z + r_center[0];
        aligned[atom * 3 + 1] =
            rotation[1][0] * x + rotation[1][1] * y + rotation[1][2] * z + r_center[1];
        aligned[atom * 3 + 2] =
            rotation[2][0] * x + rotation[2][1] * y + rotation[2][2] * z + r_center[2];
    }
    aligned
}

/// Reorder product coords into reactant atom order using `mapping`.
pub fn reorder_coords(coords: &[f64], mapping: &[usize]) -> Vec<f64> {
    let mut out = vec![0.0; coords.len()];
    for (i, &j) in mapping.iter().enumerate() {
        out[i * 3] = coords[j * 3];
        out[i * 3 + 1] = coords[j * 3 + 1];
        out[i * 3 + 2] = coords[j * 3 + 2];
    }
    out
}

/// Rigid-body slide: move each molecule's atoms toward/away from the global COM.
///
/// `mol_ranges[m] = (start_atom, end_atom)` (exclusive end) per molecule.
/// `alpha` = 0 → atoms at `far_dist` from global COM; `alpha` = 1 → at complex position.
pub fn slide_molecules(
    complex_coords: &[f64],
    mol_ranges: &[(usize, usize)],
    alpha: f64,
    far_dist: f64,
) -> Vec<f64> {
    let mut out = complex_coords.to_vec();
    let [gcx, gcy, gcz] = com_flat(complex_coords);

    let n_mols = mol_ranges.len().max(1) as f64;
    for (mol_index, &(start, end)) in mol_ranges.iter().enumerate() {
        let n = end - start;
        if n == 0 {
            continue;
        }
        let mut mx = 0.0;
        let mut my = 0.0;
        let mut mz = 0.0;
        for a in start..end {
            mx += complex_coords[a * 3];
            my += complex_coords[a * 3 + 1];
            mz += complex_coords[a * 3 + 2];
        }
        let nf = n as f64;
        mx /= nf;
        my /= nf;
        mz /= nf;

        let dx = mx - gcx;
        let dy = my - gcy;
        let dz = mz - gcz;
        let d = (dx * dx + dy * dy + dz * dz).sqrt();
        // Two fragments can share the same COM after product-guided placement.
        // Do not silently skip them: assign deterministic radial directions so
        // the approach/departure still separates the fragments.
        let (nx, ny, nz) = if d < 0.01 {
            let angle = std::f64::consts::TAU * mol_index as f64 / n_mols;
            (angle.cos(), angle.sin(), 0.0)
        } else {
            (dx / d, dy / d, dz / d)
        };
        let target = d + (far_dist - d) * (1.0 - alpha);
        let shift = target - d;
        for a in start..end {
            out[a * 3] += nx * shift;
            out[a * 3 + 1] += ny * shift;
            out[a * 3 + 2] += nz * shift;
        }
    }
    out
}

/// Build a reactant complex guided by the product geometry.
///
/// For each reactant fragment, positions its embedded 3D geometry at the
/// centre-of-mass of the corresponding atoms in the **reordered product**
/// (product coords in reactant atom order).  Each fragment is Kabsch-aligned
/// to its product target positions and then translated to the product-derived
/// COM.  This ensures that the approach direction is chemically meaningful:
/// e.g. for H₂ + C₂H₂ → C₂H₄, H₂ approaches from beside the C≡C bond
/// (where the H atoms end up in ethylene), not end-on.
fn build_product_guided_reactant_complex(
    r_confs: &[crate::ConformerResult],
    p_reordered_coords: &[f64],
) -> Vec<f64> {
    let n_total: usize = r_confs.iter().map(|c| c.num_atoms).sum();
    let mut all_coords = vec![0.0f64; n_total * 3];
    let mut atom_off = 0usize;

    for conf in r_confs {
        let n = conf.num_atoms;
        // Product-side positions for this fragment's atoms
        let p_frag: Vec<f64> = (atom_off..atom_off + n)
            .flat_map(|a| {
                [
                    p_reordered_coords[a * 3],
                    p_reordered_coords[a * 3 + 1],
                    p_reordered_coords[a * 3 + 2],
                ]
            })
            .collect();
        let p_com = com_flat(&p_frag);

        // Reactant fragment's own geometry, centred at origin
        let mut r_frag = conf.coords.clone();
        centre_at_origin(&mut r_frag);

        // Kabsch-align reactant fragment onto the product fragment positions
        // (both centred at their own COMs) to get the best rotation.
        if n >= 2 {
            let aligned = crate::alignment::kabsch::align_coordinates(&r_frag, &p_frag);
            // The aligned_coords are translated onto reference centroid,
            // so we must re-centre them and use the product COM.
            let ac = com_flat(&aligned.aligned_coords);
            for a in 0..n {
                all_coords[(atom_off + a) * 3] = aligned.aligned_coords[a * 3] - ac[0] + p_com[0];
                all_coords[(atom_off + a) * 3 + 1] =
                    aligned.aligned_coords[a * 3 + 1] - ac[1] + p_com[1];
                all_coords[(atom_off + a) * 3 + 2] =
                    aligned.aligned_coords[a * 3 + 2] - ac[2] + p_com[2];
            }
        } else {
            // Single atom — just place at product position
            for a in 0..n {
                all_coords[(atom_off + a) * 3] = r_frag[a * 3] + p_com[0];
                all_coords[(atom_off + a) * 3 + 1] = r_frag[a * 3 + 1] + p_com[1];
                all_coords[(atom_off + a) * 3 + 2] = r_frag[a * 3 + 2] + p_com[2];
            }
        }

        atom_off += n;
    }

    centre_at_origin(&mut all_coords);
    all_coords
}

/// Compute a full reaction dynamics path: embed reactants + products,
/// build oriented complexes, run NEB for the reactive region, and generate
/// approach/departure frames — all energies computed in Rust with the
/// chosen quantum-chemistry method.
///
/// The reactant complex orientation is **derived from the product geometry**:
/// each reactant fragment is positioned where its atoms end up in the product,
/// ensuring a chemically meaningful approach direction.  For example, in
/// H₂ + C₂H₂ → C₂H₄ the H₂ approaches side-on to the π system rather than
/// end-on along the C≡C axis.
///
/// # Arguments
///
/// * `reactant_smiles` — SMILES of each reactant fragment (e.g. `["CC(=O)O", "N"]`).
/// * `product_smiles`  — SMILES of each product fragment (e.g. `["CC(=O)N", "O"]`).
/// * `method`          — NEB backend: `"uff"`, `"mmff94"`, `"pm3"`, `"xtb"`, `"gfn1"`, `"gfn2"`, `"hf3c"`.
/// * `config`          — [`ReactionDynamicsConfig`] with NEB/path parameters.
///
/// Returns [`ReactionDynamicsResult`] with all frames, energies, and TS info.
///
/// # Errors
///
/// - `"At least one reactant SMILES is required"` when `reactant_smiles` is
///   empty.
/// - `"At least one product SMILES is required"` when `product_smiles` is
///   empty.
/// - The error of [`NebBackend::from_method`] when `method` names an unknown
///   energy backend.
/// - `"Failed to embed reactant '{smiles}': {err}"` / `"Failed to embed
///   product '{smiles}': {err}"` when a fragment could not be embedded.
/// - Any error raised by the complex assembly, NEB or atom-mapping stages.
pub fn compute_reaction_dynamics(
    reactant_smiles: &[&str],
    product_smiles: &[&str],
    method: &str,
    config: &ReactionDynamicsConfig,
) -> Result<ReactionDynamicsResult, String> {
    if reactant_smiles.is_empty() {
        return Err("At least one reactant SMILES is required".into());
    }
    if product_smiles.is_empty() {
        return Err("At least one product SMILES is required".into());
    }
    if reactant_smiles.len() != 1 || product_smiles.len() != 1 {
        return Err(
            "the 1D reaction-dynamics path supports one molecule per side; use \
             compute_reaction_dynamics_3d (Rust) for multi-fragment reactions"
                .into(),
        );
    }
    if !config.far_distance.is_finite() || config.far_distance <= 0.0 {
        return Err(format!(
            "far_distance must be finite and > 0 (got {})",
            config.far_distance
        ));
    }
    if !config.reactive_distance.is_finite() || config.reactive_distance <= 0.0 {
        return Err(format!(
            "reactive_distance must be finite and > 0 (got {})",
            config.reactive_distance
        ));
    }

    let backend = NebBackend::from_method(method)?;

    // ── 1. Embed all fragments ─────────────────────────────────────────
    let r_confs: Vec<crate::ConformerResult> = reactant_smiles
        .iter()
        .map(|s| crate::embed(s, config.seed))
        .collect();
    for (i, c) in r_confs.iter().enumerate() {
        if let Some(ref e) = c.error {
            return Err(format!(
                "Failed to embed reactant '{}': {}",
                reactant_smiles[i], e
            ));
        }
    }

    let p_confs: Vec<crate::ConformerResult> = product_smiles
        .iter()
        .map(|s| crate::embed(s, config.seed))
        .collect();
    for (i, c) in p_confs.iter().enumerate() {
        if let Some(ref e) = c.error {
            return Err(format!(
                "Failed to embed product '{}': {}",
                product_smiles[i], e
            ));
        }
    }

    // Validate atom conservation
    let r_total: usize = r_confs.iter().map(|c| c.num_atoms).sum();
    let p_total: usize = p_confs.iter().map(|c| c.num_atoms).sum();
    if r_total != p_total {
        return Err(format!(
            "Atom count mismatch: {} atoms in reactants vs {} in products — \
             atoms must be conserved",
            r_total, p_total,
        ));
    }

    // ── 2. Build product complex and collect elements ──────────────────
    let (p_coords, _p_elements) = build_reaction_complex(&p_confs, config.reactive_distance);

    // Reactant elements in concatenation order
    let r_elements: Vec<u8> = r_confs
        .iter()
        .flat_map(|c| c.elements.iter().copied())
        .collect();

    // ── 3. Atom mapping: element/bond-order graph isomorphism ─────────
    //  We need a temporary reactant complex just for the geometric scoring.
    let (r_coords_tmp, _) = build_reaction_complex(&r_confs, config.reactive_distance);
    let combined_smiles = reactant_smiles.join(".");
    let product_smiles_combined = product_smiles.join(".");
    let r_mol = crate::graph::Molecule::from_smiles_all(&combined_smiles)?;
    let p_mol = crate::graph::Molecule::from_smiles_all(&product_smiles_combined)?;
    let mapping = map_atoms_isomorphic(&r_mol, &p_mol, &r_coords_tmp, &p_coords)?;

    // ── 4. Build reactant complex guided by product geometry ───────────
    let p_reordered = reorder_coords(&p_coords, &mapping);
    let r_coords = build_product_guided_reactant_complex(&r_confs, &p_reordered);

    // ── 6. NEB between product-guided reactant complex and product ─────
    let neb = compute_simplified_neb_path_configurable(
        &combined_smiles,
        &r_coords,
        &p_reordered,
        config.n_neb_images,
        config.neb_iterations,
        config.spring_k,
        config.step_size,
        method,
    )?;

    // ── 7. Compute molecule ranges for approach sliding ────────────────
    let r_mol_ranges: Vec<(usize, usize)> = {
        let mut ranges = Vec::new();
        let mut off = 0usize;
        for c in &r_confs {
            ranges.push((off, off + c.num_atoms));
            off += c.num_atoms;
        }
        ranges
    };

    // ── 8. Build approach frames with energies ─────────────────────────
    let mut frames = Vec::new();
    let mol = crate::graph::Molecule::from_smiles_all(&combined_smiles)?;
    let n_xyz = r_total * 3;

    let na = config.n_approach_frames;
    for i in 0..na {
        let alpha = if na > 1 {
            i as f64 / (na - 1) as f64
        } else {
            1.0
        };
        let coords = slide_molecules(&r_coords, &r_mol_ranges, alpha, config.far_distance);
        let mut grad = vec![0.0; n_xyz];
        let energy = neb_energy_and_gradient(
            backend,
            &combined_smiles,
            &r_elements,
            &mol,
            &coords,
            &mut grad,
        )
        .map_err(|error| format!("approach frame {i} energy failed: {error}"))?;
        frames.push(ReactionDynamicsFrame {
            index: frames.len(),
            coords,
            energy_kcal_mol: energy,
            phase: "approach".into(),
        });
    }

    // ── 9. Reaction frames from NEB ────────────────────────────────────
    for img in &neb.images {
        frames.push(ReactionDynamicsFrame {
            index: frames.len(),
            coords: img.coords.clone(),
            energy_kcal_mol: img.potential_energy_kcal_mol,
            phase: "reaction".into(),
        });
    }

    // ── 10. Departure frames with energies ─────────────────────────────
    //   If all products form a single molecule (e.g. C2H2 + H2 → C2H4),
    //   the departure phase holds the product geometry steady — no sliding.
    //   When there are multiple product molecules, slide them apart.
    let nd = config.n_departure_frames;
    let single_product = p_confs.len() == 1;

    // Product molecule ranges (after reordering into reactant atom order)
    let p_mol_ranges: Vec<(usize, usize)> = if single_product {
        vec![(0, r_total)]
    } else {
        let p_mol_assign: Vec<usize> = {
            let mut assign = vec![0usize; p_total];
            let mut off = 0usize;
            for (m, c) in p_confs.iter().enumerate() {
                for a in off..off + c.num_atoms {
                    assign[a] = m;
                }
                off += c.num_atoms;
            }
            mapping.iter().map(|&pi| assign[pi]).collect()
        };
        let n_mols = p_confs.len();
        let mut ranges = Vec::with_capacity(n_mols);
        for m in 0..n_mols {
            let atoms: Vec<usize> = p_mol_assign
                .iter()
                .enumerate()
                .filter(|(_, &a)| a == m)
                .map(|(i, _)| i)
                .collect();
            if let (Some(&lo), Some(&hi)) = (atoms.first(), atoms.last()) {
                ranges.push((lo, hi + 1));
            }
        }
        ranges
    };

    for i in 0..nd {
        let alpha = if nd > 1 {
            1.0 - i as f64 / (nd - 1) as f64
        } else {
            0.0
        };
        let coords = if single_product {
            // Single product — no separation; hold the product geometry
            p_reordered.clone()
        } else {
            slide_molecules(&p_reordered, &p_mol_ranges, alpha, config.far_distance)
        };
        let mut grad = vec![0.0; n_xyz];
        let energy = neb_energy_and_gradient(
            backend,
            &combined_smiles,
            &r_elements,
            &mol,
            &coords,
            &mut grad,
        )
        .map_err(|error| format!("departure frame {i} energy failed: {error}"))?;
        frames.push(ReactionDynamicsFrame {
            index: frames.len(),
            coords,
            energy_kcal_mol: energy,
            phase: "departure".into(),
        });
    }

    // ── 11. Find TS and compute energetics ─────────────────────────────
    let ts_idx = frames
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| {
            a.energy_kcal_mol
                .partial_cmp(&b.energy_kcal_mol)
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .map(|(i, _)| i)
        .unwrap_or(0);

    let e_first = frames.first().map(|f| f.energy_kcal_mol).unwrap_or(0.0);
    let e_last = frames.last().map(|f| f.energy_kcal_mol).unwrap_or(0.0);
    let e_ts = frames[ts_idx].energy_kcal_mol;

    let mut notes = neb.notes;
    notes.push(format!(
        "Full reaction path: {} approach + {} NEB + {} departure = {} total frames.",
        na,
        neb.images.len(),
        nd,
        frames.len(),
    ));
    notes.push(
        "Reactant complex oriented using product geometry for chemically meaningful approach."
            .to_string(),
    );
    notes.push(
        "Atom mapping: element/connectivity/bond-order graph isomorphism scored by Kabsch RMSD."
            .to_string(),
    );

    Ok(ReactionDynamicsResult {
        frames,
        elements: r_elements,
        ts_frame_index: ts_idx,
        activation_energy_kcal_mol: e_ts - e_first,
        reaction_energy_kcal_mol: e_last - e_first,
        method: method.to_string(),
        n_atoms: r_total,
        notes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rigid_body_motion_is_removed_and_counted() {
        let water = [0.0, 0.0, 0.0, 0.96, 0.0, 0.0, -0.24, 0.93, 0.1];
        let co2 = [0.0, 0.0, 0.0, 1.16, 0.0, 0.0, -1.16, 0.0, 0.0];
        for (x, masses, dof) in [
            (&water[..], &[16.0, 1.0, 1.0][..], 3),
            (&co2[..], &[12.0, 16.0, 16.0][..], 4),
            (&co2[..6], &[12.0, 16.0][..], 1),
            (&co2[..3], &[12.0][..], 3),
        ] {
            let mut rng = StdRng::seed_from_u64(3);
            let (v, left) = thermal_velocities(&mut rng, x, masses, 300.0);
            assert_eq!(left, dof);
            if masses.len() < 2 {
                continue;
            }
            let (mut p, mut l) = ([0.0f64; 3], [0.0f64; 3]);
            for (i, m) in masses.iter().enumerate() {
                let (r, w) = (&x[3 * i..], &v[3 * i..]);
                for d in 0..3 {
                    let (a, b) = ((d + 1) % 3, (d + 2) % 3);
                    p[d] += m * w[d];
                    l[d] += m * (r[a] * w[b] - r[b] * w[a]);
                }
            }
            assert!(p.iter().chain(&l).all(|q| q.abs() < 1e-12), "{p:?} {l:?}");
        }
    }

    /// The chain has the conserved quantity
    /// H' = H + Σ ½Q_j v_j² + dof·kT·ξ₁ + kT·Σ_{j>1} ξ_j.
    #[test]
    fn nose_hoover_conserves_its_extended_energy() {
        let (kt, k, m, dt) = (0.6, 100.0, 12.0 * AMU_ANGFS2_TO_KCAL_MOL, 0.5);
        for chain in [1usize, 2, 4] {
            let q = vec![kt * 50.0f64.powi(2); chain];
            let mut xi = vec![0.0; chain];
            let mut v_xi = vec![0.0; chain];
            let (mut x, mut v) = (0.05, (2.0 * kt / m).sqrt());
            let extended = |x: f64, v: f64, xi: &[f64], v_xi: &[f64]| {
                0.5 * m * v * v
                    + 0.5 * k * x * x
                    + q.iter()
                        .zip(v_xi)
                        .map(|(q, w)| 0.5 * q * w * w)
                        .sum::<f64>()
                    + kt * xi.iter().sum::<f64>()
            };
            let start = extended(x, v, &xi, &v_xi);
            let (mut drift, mut moved) = (0.0f64, 0.0f64);
            for _ in 0..20_000 {
                // ξ advances with the mid-point velocity: trapezoid over a step.
                let before = v_xi.clone();
                v *= nose_hoover_half_step(0.5 * m * v * v, 1.0, kt, &q, &mut v_xi, dt);
                v -= 0.5 * dt * k * x / m;
                x += dt * v;
                v -= 0.5 * dt * k * x / m;
                v *= nose_hoover_half_step(0.5 * m * v * v, 1.0, kt, &q, &mut v_xi, dt);
                for j in 0..chain {
                    xi[j] += 0.5 * dt * (before[j] + v_xi[j]);
                }
                drift = drift.max((extended(x, v, &xi, &v_xi) - start).abs());
                moved = moved.max((0.5 * m * v * v + 0.5 * k * x * x - start).abs());
            }
            assert!(moved > 0.1, "chain {chain}: the thermostat did nothing");
            assert!(drift < 0.02 * kt, "chain {chain}: drift {drift}");
        }
    }

    #[test]
    fn antiparallel_alignment_is_a_proper_rotation() {
        for from in [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.6, -0.8]] {
            let to = from.map(|value: f64| -value);
            let mut coords = from.to_vec();
            coords.extend([1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]);
            rotate_to_align(&mut coords, from, to);
            for d in 0..3 {
                assert!((coords[d] - to[d]).abs() < 1e-12, "{coords:?}");
            }
            let det = nalgebra::Matrix3::from_row_slice(&coords[3..]).determinant();
            assert!((det - 1.0).abs() < 1e-12, "mirrored: det = {det}");
        }
    }

    #[test]
    fn test_atomic_mass_table_covers_all_elements() {
        // Every element up to oganesson must have a real mass, and unknown
        // atomic numbers must not silently fall back to a carbon mass.
        for z in 1u8..=118 {
            let m = atomic_mass_amu(z);
            assert!(m > 0.0, "Z={z} has no mass");
            assert!(m < 300.0, "Z={z} mass {m} out of range");
        }
        assert_eq!(atomic_mass_amu(0), 0.0);
        assert_eq!(atomic_mass_amu(255), 0.0);
    }

    #[test]
    fn test_atomic_mass_spot_values() {
        for (z, expected) in [
            (1u8, 1.008),
            (2, 4.0026),
            (6, 12.011),
            (8, 15.999),
            (26, 55.845),
            (53, 126.904),
            (78, 195.084),
            (92, 238.029),
        ] {
            assert!(
                (atomic_mass_amu(z) - expected).abs() < 1e-9,
                "Z={z}: {} != {expected}",
                atomic_mass_amu(z)
            );
        }
    }

    #[test]
    fn test_neb_backend_single_point_validation() {
        let coords = vec![0.0; 27];
        assert!(super::neb_backend_energy_kcal("uff", "", &[]).is_err());
        assert!(super::neb_backend_energy_kcal("uff", "   ", &[]).is_err());
        assert!(super::neb_backend_energy_kcal("nope", "CCO", &coords).is_err());
        assert!(super::neb_backend_energy_kcal("uff", "CCO", &[]).is_err());
        let mut nan_coords = coords.clone();
        nan_coords[4] = f64::NAN;
        assert!(super::neb_backend_energy_kcal("uff", "CCO", &nan_coords)
            .unwrap_err()
            .contains("not finite"));
        assert!(super::neb_backend_energy_and_gradient("", "CCO", &coords).is_err());
        assert!(super::neb_backend_energy_and_gradient("uff", "", &[])
            .unwrap_err()
            .contains("empty SMILES"));
        assert!(super::neb_backend_energy_and_gradient("uff", "CCO", &coords).is_ok());
    }

    #[test]
    fn test_neb_backend_gfn_gradients_are_analytic() {
        let water = crate::embed("O", 42);
        let mol = crate::graph::Molecule::from_smiles("O").unwrap();
        let positions: Vec<[f64; 3]> = water.coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let elements: Vec<u8> = (0..mol.graph.node_count())
            .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
            .collect();
        let ev_to_kcal = super::EV_TO_KCAL_MOL;

        let gfn2 = crate::xtb::gradients::compute_xtb_gradient(&elements, &positions).unwrap();
        let (e2, g2) = super::neb_backend_energy_and_gradient("gfn2", "O", &water.coords).unwrap();
        assert!((e2 - gfn2.energy * ev_to_kcal).abs() < 1e-9);
        for (atom, gradient) in gfn2.gradients.iter().enumerate() {
            for axis in 0..3 {
                assert!(
                    (g2[3 * atom + axis] - gradient[axis] * ev_to_kcal).abs() < 1e-9,
                    "GFN2 NEB gradient differs from the analytic engine at atom {atom}, axis {axis}"
                );
            }
        }

        let gfn1 = crate::xtb::gfn1::compute_gfn1_gradient(&elements, &positions).unwrap();
        let (e1, g1) = super::neb_backend_energy_and_gradient("gfn1", "O", &water.coords).unwrap();
        assert!((e1 - gfn1.energy * ev_to_kcal).abs() < 1e-9);
        for (atom, gradient) in gfn1.gradients.iter().enumerate() {
            for axis in 0..3 {
                assert!(
                    (g1[3 * atom + axis] - gradient[axis] * ev_to_kcal).abs() < 1e-9,
                    "GFN1 NEB gradient differs from the analytic engine at atom {atom}, axis {axis}"
                );
            }
        }
    }

    #[test]
    fn test_map_atoms_greedy_connectivity_change_uses_element_order() {
        let reactant = crate::embed("CC=O", 42);
        let product = crate::embed("C=C-O", 42);
        let mapping = super::map_atoms_greedy(
            &reactant.elements,
            &reactant.coords,
            &product.elements,
            &product.coords,
        )
        .unwrap();
        assert_eq!(mapping, (0..reactant.elements.len()).collect::<Vec<_>>());
        assert_eq!(mapping[6], 6, "the aldehyde H must map to the O-H");
        assert!(super::map_atoms_greedy(
            &reactant.elements,
            &reactant.coords[..3],
            &product.elements,
            &product.coords
        )
        .unwrap_err()
        .contains("coordinate length"));
    }

    #[test]
    fn test_map_atoms_greedy_reordered_product_preserves_elements() {
        let reactant = crate::embed("CC=O", 42);
        let product = crate::embed("O=CC", 42);
        let mapping = super::map_atoms_greedy(
            &reactant.elements,
            &reactant.coords,
            &product.elements,
            &product.coords,
        )
        .unwrap();
        assert_eq!(mapping.len(), reactant.elements.len());
        for (ri, pi) in mapping.iter().enumerate() {
            assert_eq!(
                reactant.elements[ri], product.elements[*pi],
                "atom {ri} mapped to a different element"
            );
        }
    }

    #[test]
    fn test_neb_backend_multi_fragment_single_point() {
        let anion = crate::embed("[Cl-]", 42);
        let substrate = crate::embed("CBr", 42);
        let mut coords = anion.coords.clone();
        for atom in substrate.coords.chunks(3) {
            coords.extend_from_slice(&[atom[0] + 5.0, atom[1], atom[2]]);
        }
        let energy = super::neb_backend_energy_kcal("uff", "[Cl-].CBr", &coords).unwrap();
        assert!(energy.is_finite(), "multi-fragment UFF energy {energy}");
        assert!(energy.abs() < 100.0, "multi-fragment UFF energy {energy}");
        let (gradient_energy, gradient) =
            super::neb_backend_energy_and_gradient("uff", "[Cl-].CBr", &coords).unwrap();
        assert_eq!(gradient.len(), coords.len());
        assert!((gradient_energy - energy).abs() < 1e-9);
        assert!(gradient.iter().all(|value| value.is_finite()));
        // The old single-fragment parser silently kept only `CBr` (5 atoms) and
        // rejected the 18 coordinates; the full parser must accept the complex.
        assert!(super::neb_backend_energy_kcal("uff", "CBr", &coords).is_err());
    }

    #[test]
    fn test_simplified_neb_request_validation() {
        let coords = vec![0.0; 6];
        let validate = |smiles: &str, images: usize, iter: usize, spring: f64, step: f64| {
            super::compute_simplified_neb_path_configurable(
                smiles, &coords, &coords, images, iter, spring, step, "uff",
            )
            .is_err()
        };
        assert!(validate("", 2, 1, 0.0, 0.1));
        assert!(validate("C", 1, 1, 0.0, 0.1));
        assert!(validate("C", 1001, 1, 0.0, 0.1));
        assert!(validate("C", 2, 0, 0.0, 0.1));
        assert!(validate("C", 2, 1, -1.0, 0.1));
        assert!(validate("C", 2, 1, 0.0, 0.0));
    }
}
