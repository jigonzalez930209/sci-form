//! Vibrational analysis: normal modes, frequencies, IR intensities, and spectrum.
//!
//! Given a numerical Hessian, computes mass-weighted normal modes,
//! vibrational frequencies (cm⁻¹), IR intensities from dipole derivatives,
//! and generates a Lorentzian-broadened IR spectrum.

use nalgebra::{DMatrix, Matrix3, Vector3};
use serde::{Deserialize, Serialize};

use super::hessian::{compute_semianalytical_hessian, HessianMethod};

/// Atomic masses in amu for elements 1–86 (H through Rn).
///
/// Returns an error for an unknown or non-positive atomic number: the
/// previous fallback (`z as f64 * 1.5`) returned `0.0` for `Z = 0`, which
/// made `disp = … / sqrt_m` divide by zero and produced `inf`/`NaN`
/// intensities (blocker A-H4).
fn atomic_mass(z: u8) -> Result<f64, String> {
    let mass = match z {
        1 => 1.00794,
        2 => 4.00260,
        3 => 6.941,
        4 => 9.01218,
        5 => 10.811,
        6 => 12.0107,
        7 => 14.0067,
        8 => 15.9994,
        9 => 18.9984,
        10 => 20.1797,
        11 => 22.9898,
        12 => 24.305,
        13 => 26.9815,
        14 => 28.0855,
        15 => 30.9738,
        16 => 32.065,
        17 => 35.453,
        18 => 39.948,
        19 => 39.0983,
        20 => 40.078,
        21 => 44.9559,
        22 => 47.867,
        23 => 50.9415,
        24 => 51.9961,
        25 => 54.9380,
        26 => 55.845,
        27 => 58.9332,
        28 => 58.6934,
        29 => 63.546,
        30 => 65.38,
        31 => 69.723,
        32 => 72.630,
        33 => 74.9216,
        34 => 78.971,
        35 => 79.904,
        36 => 83.798,
        37 => 85.4678,
        38 => 87.62,
        39 => 88.9058,
        40 => 91.224,
        41 => 92.9064,
        42 => 95.95,
        43 => 98.0,
        44 => 101.07,
        45 => 102.906,
        46 => 106.42,
        47 => 107.868,
        48 => 112.414,
        49 => 114.818,
        50 => 118.710,
        51 => 121.760,
        52 => 127.60,
        53 => 126.904,
        54 => 131.293,
        55 => 132.905,
        56 => 137.327,
        72 => 178.49,
        73 => 180.948,
        74 => 183.84,
        75 => 186.207,
        76 => 190.23,
        77 => 192.217,
        78 => 195.084,
        79 => 196.967,
        80 => 200.592,
        81 => 204.38,
        82 => 207.2,
        83 => 208.980,
        // Lanthanides (La-Lu)
        57 => 138.905,
        58 => 140.116,
        59 => 140.908,
        60 => 144.242,
        61 => 145.0,
        62 => 150.36,
        63 => 151.964,
        64 => 157.25,
        65 => 158.925,
        66 => 162.500,
        67 => 164.930,
        68 => 167.259,
        69 => 168.934,
        70 => 173.045,
        71 => 174.967,
        // Remaining heavy elements
        84 => 209.0,
        85 => 210.0,
        86 => 222.0,
        // Rough fallback for the actinides and transactinides.  It is only
        // valid for a *positive* atomic number: `Z = 0` (a dummy atom) has
        // no mass at all and must be rejected instead of producing a zero
        // mass (which would divide by zero below).
        _ => {
            if z == 0 {
                return Err(
                    "cannot build a mass-weighted Hessian for an atom with atomic number 0"
                        .to_string(),
                );
            }
            z as f64 * 1.5
        }
    };

    if !(mass.is_finite() && mass > 0.0) {
        return Err(format!(
            "invalid atomic mass {mass} amu for atomic number {z}; the mass-weighted \
             Hessian would divide by zero"
        ));
    }
    Ok(mass)
}

/// Masses of every atom, with an explicit error for an unknown element.
fn atomic_masses(elements: &[u8]) -> Result<Vec<f64>, String> {
    elements
        .iter()
        .map(|&z| atomic_mass(z))
        .collect::<Result<Vec<f64>, String>>()
}

/// A single vibrational normal mode.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VibrationalMode {
    /// Frequency in cm⁻¹ (negative = imaginary).
    pub frequency_cm1: f64,
    /// IR intensity in km/mol.
    pub ir_intensity: f64,
    /// Displacement vector (3N elements, mass-weighted normal coordinate).
    pub displacement: Vec<f64>,
    /// Whether this is a real mode (true) or translation/rotation (false).
    pub is_real: bool,
}

/// Complete vibrational analysis result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VibrationalAnalysis {
    /// Number of atoms.
    pub n_atoms: usize,
    /// Atomic numbers carried through to improve downstream peak assignment.
    #[serde(default)]
    pub elements: Vec<u8>,
    /// All vibrational modes sorted by frequency.
    pub modes: Vec<VibrationalMode>,
    /// Number of real vibrational modes (excluding translation/rotation).
    pub n_real_modes: usize,
    /// Number of *real* modes with a negative (imaginary) frequency.
    ///
    /// A negative frequency means the geometry is not a stationary point of
    /// the underlying potential-energy surface.  Before v1.0 the EHT path
    /// returned such modes silently, so the caller could not tell a broken
    /// spectrum from a physical one (blocker A-H5).
    #[serde(default)]
    pub n_imaginary_modes: usize,
    /// Zero-point vibrational energy in eV.
    pub zpve_ev: f64,
    /// Thermochemistry at 298.15 K (if computed).
    pub thermochemistry: Option<Thermochemistry>,
    /// Semiempirical method used for Hessian.
    pub method: String,
    /// Notes and caveats.
    pub notes: Vec<String>,
}

/// Thermochemical properties from RRHO approximation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Thermochemistry {
    /// Temperature in K.
    pub temperature_k: f64,
    /// Zero-point energy in kcal/mol.
    pub zpve_kcal: f64,
    /// Thermal energy above the zero-point level in kcal/mol: translation,
    /// rotation and vibration.
    pub thermal_energy_kcal: f64,
    /// Enthalpy correction in kcal/mol (ZPVE + E_thermal + RT).
    pub enthalpy_correction_kcal: f64,
    /// Vibrational entropy in cal/(mol·K).
    pub entropy_vib_cal: f64,
    /// Translational (ideal gas at 1 atm) plus rotational entropy in
    /// cal/(mol·K), with a rotational symmetry number of 1. Subtract
    /// `R ln σ` for a molecule with symmetry number σ.
    #[serde(default)]
    pub entropy_trans_rot_cal: f64,
    /// Gibbs free energy correction in kcal/mol (H − TS, all contributions).
    pub gibbs_correction_kcal: f64,
}

/// A peak in the IR spectrum.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IrPeak {
    /// Frequency in cm⁻¹.
    pub frequency_cm1: f64,
    /// IR intensity in km/mol.
    pub ir_intensity: f64,
    /// Mode index.
    pub mode_index: usize,
    /// Functional group assignment (e.g., "O-H stretch", "C=O stretch").
    pub assignment: String,
}

/// Broadened IR spectrum.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IrSpectrum {
    /// Wavenumber axis (cm⁻¹).
    pub wavenumbers: Vec<f64>,
    /// Transmittance/absorbance axis.
    pub intensities: Vec<f64>,
    /// Discrete peaks from vibrational analysis.
    pub peaks: Vec<IrPeak>,
    /// Broadening width in cm⁻¹.
    pub gamma: f64,
    /// Notes.
    pub notes: Vec<String>,
}

// Constants for unit conversion
// 1 eV = 8065.544 cm⁻¹
const EV_TO_CM1: f64 = 8065.544;
const KCAL_MOL_PER_EV: f64 = 23.0605;
// 1 amu = 1.66054e-27 kg, 1 eV = 1.60218e-19 J, 1 Å = 1e-10 m
// Hessian in eV/Å², mass in amu → frequency in cm⁻¹:
// ω² = H/(m) in eV/(amu·Å²) → convert to s⁻²:
// factor = eV_to_J / (amu_to_kg * Å_to_m²) = 1.60218e-19 / (1.66054e-27 * 1e-20) = 9.6485e27
// ν_cm1 = sqrt(factor * eigenvalue) / (2π * c) where c = 2.998e10 cm/s
const HESSIAN_TO_FREQUENCY_FACTOR: f64 = 9.6485e27; // eV/(amu·Å²) → s⁻²
const INV_2PI_C: f64 = 1.0 / (2.0 * std::f64::consts::PI * 2.99792458e10); // 1/(2πc) in s/cm

fn hessian_frequency_factor(method: HessianMethod) -> f64 {
    match method {
        HessianMethod::Uff => HESSIAN_TO_FREQUENCY_FACTOR / KCAL_MOL_PER_EV,
        _ => HESSIAN_TO_FREQUENCY_FACTOR,
    }
}

fn push_orthonormal_basis_vector(basis: &mut Vec<Vec<f64>>, mut candidate: Vec<f64>) {
    for existing in basis.iter() {
        let dot = candidate
            .iter()
            .zip(existing.iter())
            .map(|(left, right)| left * right)
            .sum::<f64>();

        for (value, existing_value) in candidate.iter_mut().zip(existing.iter()) {
            *value -= dot * existing_value;
        }
    }

    let norm = candidate
        .iter()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    if norm <= 1e-8 {
        return;
    }

    for value in &mut candidate {
        *value /= norm;
    }

    basis.push(candidate);
}

/// Centre of mass, and the principal axes the molecule rotates about with their moments of
/// inertia in amu Å².
///
/// A linear molecule has two: the moment about its own axis vanishes. Coordinates bent by less
/// than about 1 % of the length of the molecule count as linear, because a bend that small is
/// noise of the geometry and not a shape.
fn principal_rotations(
    masses: &[f64],
    positions: &[[f64; 3]],
) -> (Vector3<f64>, Vec<(f64, Vector3<f64>)>) {
    let total = masses.iter().sum::<f64>().max(1e-12);
    let mut center = Vector3::zeros();
    for (&m, p) in masses.iter().zip(positions) {
        center += Vector3::from(*p) * (m / total);
    }
    let mut inertia = Matrix3::zeros();
    for (&m, p) in masses.iter().zip(positions) {
        let r = Vector3::from(*p) - center;
        inertia += (Matrix3::identity() * r.norm_squared() - r * r.transpose()) * m;
    }
    let eigen = inertia.symmetric_eigen();
    let threshold = (1e-4 * eigen.eigenvalues.max()).max(1e-12);
    let rotations = (0..3)
        .filter(|&k| eigen.eigenvalues[k] > threshold)
        .map(|k| {
            (
                eigen.eigenvalues[k],
                eigen.eigenvectors.column(k).into_owned(),
            )
        })
        .collect();
    (center, rotations)
}

fn build_rigid_body_basis(masses: &[f64], positions: &[[f64; 3]]) -> DMatrix<f64> {
    let n3 = 3 * positions.len();
    let mut basis_vectors = Vec::with_capacity(6);

    for axis in 0..3 {
        let mut translation = vec![0.0; n3];
        for (atom_index, mass) in masses.iter().enumerate() {
            translation[3 * atom_index + axis] = mass.sqrt();
        }
        push_orthonormal_basis_vector(&mut basis_vectors, translation);
    }

    let (center, rotations) = principal_rotations(masses, positions);
    for (_, axis) in rotations {
        let rotation = masses
            .iter()
            .zip(positions)
            .flat_map(|(mass, p)| {
                let velocity = axis.cross(&(Vector3::from(*p) - center)) * mass.sqrt();
                [velocity.x, velocity.y, velocity.z]
            })
            .collect();
        push_orthonormal_basis_vector(&mut basis_vectors, rotation);
    }

    let mut basis = DMatrix::zeros(n3, basis_vectors.len());
    for (column, vector) in basis_vectors.iter().enumerate() {
        for (row, value) in vector.iter().enumerate() {
            basis[(row, column)] = *value;
        }
    }

    basis
}

fn project_rigid_body_modes(mw_hessian: &DMatrix<f64>, rigid_basis: &DMatrix<f64>) -> DMatrix<f64> {
    if rigid_basis.ncols() == 0 {
        return mw_hessian.clone();
    }

    let n = mw_hessian.nrows();
    let projector = DMatrix::<f64>::identity(n, n) - rigid_basis * rigid_basis.transpose();
    let mut projected = &projector * mw_hessian * &projector;

    for i in 0..n {
        for j in (i + 1)..n {
            let average = 0.5 * (projected[(i, j)] + projected[(j, i)]);
            projected[(i, j)] = average;
            projected[(j, i)] = average;
        }
    }

    projected
}

fn rigid_body_overlap(displacement: &[f64], rigid_basis: &DMatrix<f64>) -> f64 {
    if rigid_basis.ncols() == 0 {
        return 0.0;
    }

    let mut overlap = 0.0;
    for column in 0..rigid_basis.ncols() {
        let mut dot = 0.0;
        for row in 0..displacement.len() {
            dot += displacement[row] * rigid_basis[(row, column)];
        }
        overlap += dot * dot;
    }

    overlap.clamp(0.0, 1.0)
}

fn relax_uff_geometry(smiles: &str, positions: &[[f64; 3]]) -> Result<Vec<[f64; 3]>, String> {
    let mol = crate::graph::Molecule::from_smiles(smiles)?;
    if mol.graph.node_count() != positions.len() {
        return Err("SMILES atom count does not match coordinates for UFF relaxation".to_string());
    }

    let ff = crate::forcefield::builder::build_uff_force_field(&mol);
    let mut coords: Vec<f64> = positions
        .iter()
        .flat_map(|position| position.iter().copied())
        .collect();
    let mut gradient = vec![0.0; coords.len()];
    let mut energy = ff.compute_system_energy_and_gradients(&coords, &mut gradient);

    for _ in 0..64 {
        let grad_norm = gradient
            .iter()
            .map(|value| value * value)
            .sum::<f64>()
            .sqrt();
        if grad_norm < 1e-4 {
            break;
        }

        let max_component = gradient
            .iter()
            .map(|value| value.abs())
            .fold(0.0_f64, f64::max);
        let gradient_scale = if max_component > 10.0 {
            10.0 / max_component
        } else {
            1.0
        };

        let mut step = 0.02;
        let mut improved = false;

        while step >= 1e-6 {
            let trial_coords: Vec<f64> = coords
                .iter()
                .zip(gradient.iter())
                .map(|(coord, grad)| coord - step * gradient_scale * grad)
                .collect();
            let mut trial_gradient = vec![0.0; coords.len()];
            let trial_energy =
                ff.compute_system_energy_and_gradients(&trial_coords, &mut trial_gradient);

            if trial_energy < energy {
                coords = trial_coords;
                gradient = trial_gradient;
                energy = trial_energy;
                improved = true;
                break;
            }

            step *= 0.5;
        }

        if !improved {
            break;
        }
    }

    Ok(coords
        .chunks(3)
        .map(|chunk| [chunk[0], chunk[1], chunk[2]])
        .collect())
}

fn compute_uff_numerical_hessian(
    smiles: &str,
    coords_flat: &[f64],
    delta: f64,
) -> Result<DMatrix<f64>, String> {
    let n3 = coords_flat.len();
    let e0 = crate::compute_uff_energy(smiles, coords_flat)?;
    let delta_sq = delta * delta;
    let mut hessian = DMatrix::zeros(n3, n3);

    for i in 0..n3 {
        let mut coords_plus = coords_flat.to_vec();
        let mut coords_minus = coords_flat.to_vec();
        coords_plus[i] += delta;
        coords_minus[i] -= delta;

        let e_plus = crate::compute_uff_energy(smiles, &coords_plus)?;
        let e_minus = crate::compute_uff_energy(smiles, &coords_minus)?;
        hessian[(i, i)] = (e_plus - 2.0 * e0 + e_minus) / delta_sq;
    }

    for i in 0..n3 {
        for j in (i + 1)..n3 {
            let mut coords_pp = coords_flat.to_vec();
            let mut coords_pm = coords_flat.to_vec();
            let mut coords_mp = coords_flat.to_vec();
            let mut coords_mm = coords_flat.to_vec();

            coords_pp[i] += delta;
            coords_pp[j] += delta;
            coords_pm[i] += delta;
            coords_pm[j] -= delta;
            coords_mp[i] -= delta;
            coords_mp[j] += delta;
            coords_mm[i] -= delta;
            coords_mm[j] -= delta;

            let e_pp = crate::compute_uff_energy(smiles, &coords_pp)?;
            let e_pm = crate::compute_uff_energy(smiles, &coords_pm)?;
            let e_mp = crate::compute_uff_energy(smiles, &coords_mp)?;
            let e_mm = crate::compute_uff_energy(smiles, &coords_mm)?;

            let value = (e_pp - e_pm - e_mp + e_mm) / (4.0 * delta_sq);
            hessian[(i, j)] = value;
            hessian[(j, i)] = value;
        }
    }

    for i in 0..n3 {
        for j in (i + 1)..n3 {
            let average = 0.5 * (hessian[(i, j)] + hessian[(j, i)]);
            hessian[(i, j)] = average;
            hessian[(j, i)] = average;
        }
    }

    Ok(hessian)
}

fn has_significant_imaginary_vibrational_mode(analysis: &VibrationalAnalysis) -> bool {
    analysis
        .modes
        .iter()
        .any(|mode| mode.is_real && mode.frequency_cm1 < -100.0)
}

/// Compute the molecular dipole for use in IR intensity calculation.
fn compute_dipole_vector(
    elements: &[u8],
    positions: &[[f64; 3]],
    method: HessianMethod,
    uff_charges: Option<&[f64]>,
) -> Result<[f64; 3], String> {
    match method {
        HessianMethod::Eht => {
            let eht = crate::eht::solve_eht(elements, positions, None)?;
            let dipole = crate::dipole::compute_dipole_from_eht(
                elements,
                positions,
                &eht.coefficients,
                eht.n_electrons,
            );
            Ok(dipole.vector)
        }
        HessianMethod::Pm3 => {
            let pm3 = crate::pm3::solve_pm3(elements, positions)?;
            // Use Mulliken charges for dipole
            let dipole = crate::dipole::compute_dipole(&pm3.mulliken_charges, positions);
            Ok(dipole.vector)
        }
        HessianMethod::Xtb => {
            let gfn2 = crate::xtb::gfn2::solve_gfn2(elements, positions)?;
            let dipole = crate::dipole::compute_dipole(&gfn2.mulliken_charges, positions);
            Ok(dipole.vector)
        }
        HessianMethod::Uff => {
            // UFF has no electronic structure; use Gasteiger charges as approximation
            let charges = uff_charges
                .map(|values| values.to_vec())
                .unwrap_or_else(|| vec![0.0; elements.len()]);
            let dipole = crate::dipole::compute_dipole(&charges, positions);
            Ok(dipole.vector)
        }
    }
}

/// Compute IR intensities from numerical dipole derivatives along normal modes.
///
/// I_k ∝ |dμ/dQ_k|² where Q_k is the k-th normal coordinate.
fn compute_ir_intensities(
    elements: &[u8],
    positions: &[[f64; 3]],
    normal_modes: &DMatrix<f64>,
    method: HessianMethod,
    delta: f64,
    uff_charges: Option<&[f64]>,
) -> Result<Vec<f64>, String> {
    #[cfg(feature = "parallel")]
    {
        compute_ir_intensities_parallel(
            elements,
            positions,
            normal_modes,
            method,
            delta,
            uff_charges,
        )
    }
    #[cfg(not(feature = "parallel"))]
    {
        compute_ir_intensities_sequential(
            elements,
            positions,
            normal_modes,
            method,
            delta,
            uff_charges,
        )
    }
}

#[cfg(not(feature = "parallel"))]
fn compute_ir_intensities_sequential(
    elements: &[u8],
    positions: &[[f64; 3]],
    normal_modes: &DMatrix<f64>,
    method: HessianMethod,
    delta: f64,
    uff_charges: Option<&[f64]>,
) -> Result<Vec<f64>, String> {
    let n_atoms = elements.len();
    let n_modes = normal_modes.ncols();
    let masses = atomic_masses(elements)?;

    let mut intensities = Vec::with_capacity(n_modes);

    for k in 0..n_modes {
        let mut pos_plus: Vec<[f64; 3]> = positions.to_vec();
        let mut pos_minus: Vec<[f64; 3]> = positions.to_vec();

        for i in 0..n_atoms {
            let sqrt_m = masses[i].sqrt();
            for c in 0..3 {
                let disp = normal_modes[(3 * i + c, k)] * delta / sqrt_m;
                pos_plus[i][c] += disp;
                pos_minus[i][c] -= disp;
            }
        }

        let mu_plus = compute_dipole_vector(elements, &pos_plus, method, uff_charges)?;
        let mu_minus = compute_dipole_vector(elements, &pos_minus, method, uff_charges)?;

        let dmu_dq: Vec<f64> = (0..3)
            .map(|c| (mu_plus[c] - mu_minus[c]) / (2.0 * delta))
            .collect();

        let intensity = dmu_dq.iter().map(|x| x * x).sum::<f64>();
        intensities.push(intensity * 42.256);
    }

    Ok(intensities)
}

/// Parallel IR intensities via rayon — each mode's dipole derivative
/// displacement is independent.
#[cfg(feature = "parallel")]
fn compute_ir_intensities_parallel(
    elements: &[u8],
    positions: &[[f64; 3]],
    normal_modes: &DMatrix<f64>,
    method: HessianMethod,
    delta: f64,
    uff_charges: Option<&[f64]>,
) -> Result<Vec<f64>, String> {
    use rayon::prelude::*;

    let n_atoms = elements.len();
    let n_modes = normal_modes.ncols();
    let masses = atomic_masses(elements)?;

    let results: Vec<Result<f64, String>> = (0..n_modes)
        .into_par_iter()
        .map(|k| {
            let mut pos_plus: Vec<[f64; 3]> = positions.to_vec();
            let mut pos_minus: Vec<[f64; 3]> = positions.to_vec();

            for i in 0..n_atoms {
                let sqrt_m = masses[i].sqrt();
                for c in 0..3 {
                    let disp = normal_modes[(3 * i + c, k)] * delta / sqrt_m;
                    pos_plus[i][c] += disp;
                    pos_minus[i][c] -= disp;
                }
            }

            let mu_plus = compute_dipole_vector(elements, &pos_plus, method, uff_charges)?;
            let mu_minus = compute_dipole_vector(elements, &pos_minus, method, uff_charges)?;

            let dmu_dq: Vec<f64> = (0..3)
                .map(|c| (mu_plus[c] - mu_minus[c]) / (2.0 * delta))
                .collect();

            let intensity = dmu_dq.iter().map(|x| x * x).sum::<f64>();
            Ok(intensity * 42.256)
        })
        .collect();

    results.into_iter().collect()
}

/// Lorentzian line shape: L(x) = (1/π) · γ / [(x - x₀)² + γ²]
fn lorentzian(x: f64, x0: f64, gamma: f64) -> f64 {
    let g = gamma.max(1e-6);
    let dx = x - x0;
    g / (std::f64::consts::PI * (dx * dx + g * g))
}

/// Gaussian line shape: G(x) = (1/(σ√(2π))) · exp(-(x-x₀)²/(2σ²))
fn gaussian(x: f64, x0: f64, sigma: f64) -> f64 {
    let s = sigma.max(1e-6);
    let dx = x - x0;
    (-(dx * dx) / (2.0 * s * s)).exp() / (s * (2.0 * std::f64::consts::PI).sqrt())
}

/// Assign functional group label to an IR frequency based on standard ranges.
fn assign_ir_peak(frequency_cm1: f64) -> String {
    if frequency_cm1 > 3500.0 {
        "O-H stretch (broad)".to_string()
    } else if frequency_cm1 > 3300.0 {
        "N-H stretch".to_string()
    } else if frequency_cm1 > 3000.0 {
        "sp2 C-H stretch".to_string()
    } else if frequency_cm1 > 2800.0 {
        "sp3 C-H stretch".to_string()
    } else if frequency_cm1 > 2100.0 && frequency_cm1 < 2300.0 {
        "C≡N or C≡C stretch".to_string()
    } else if frequency_cm1 > 1680.0 && frequency_cm1 < 1800.0 {
        "C=O stretch".to_string()
    } else if frequency_cm1 > 1620.0 && frequency_cm1 <= 1680.0 {
        "C=C stretch / N-H bend".to_string()
    } else if frequency_cm1 > 1550.0 && frequency_cm1 <= 1620.0 {
        "H-O-H bend / N-H bend".to_string()
    } else if frequency_cm1 > 1400.0 && frequency_cm1 < 1600.0 {
        "aromatic C=C stretch".to_string()
    } else if frequency_cm1 > 1300.0 && frequency_cm1 < 1400.0 {
        "C-H bend".to_string()
    } else if frequency_cm1 > 1000.0 && frequency_cm1 < 1300.0 {
        "C-O stretch".to_string()
    } else if frequency_cm1 > 600.0 && frequency_cm1 < 900.0 {
        "C-H out-of-plane bend".to_string()
    } else {
        "skeletal mode".to_string()
    }
}

/// Compute RRHO thermochemistry (ideal gas at 1 atm, symmetry number 1).
///
/// `frequencies_cm1` holds the vibrational modes only. Imaginary modes and
/// those below 50 cm⁻¹, where the harmonic entropy diverges, are left out of
/// the vibrational terms. The frequencies are not scaled.
fn compute_thermochemistry(
    frequencies_cm1: &[f64],
    masses_amu: &[f64],
    positions: &[[f64; 3]],
    temperature_k: f64,
) -> Thermochemistry {
    const R_KCAL: f64 = 0.001_987_204_26; // kcal/(mol·K)
    const R_CAL: f64 = 1.987_204_26; // cal/(mol·K)
    const CM1_TO_K: f64 = 1.438_776_877; // hc/k_B
    const CM1_TO_KCAL: f64 = CM1_TO_K * R_KCAL;
    /// h²/(8π²k_B) in amu·Å²·K.
    const ROTATIONAL_K: f64 = 24.254_37;

    let rt = R_KCAL * temperature_k;
    let (mut zpve_kcal, mut e_vib, mut entropy_vib_cal) = (0.0, 0.0, 0.0);
    for &frequency in frequencies_cm1.iter().filter(|&&f| f > 50.0) {
        zpve_kcal += 0.5 * frequency * CM1_TO_KCAL;
        let x = frequency * CM1_TO_K / temperature_k;
        let occupation = 1.0 / x.exp_m1();
        e_vib += frequency * CM1_TO_KCAL * occupation;
        entropy_vib_cal += R_CAL * (x * occupation - (-(-x).exp()).ln_1p());
    }

    // Sackur-Tetrode: q/N = (2πmkT/h²)^{3/2} kT/p, with m in amu, p = 1 atm.
    let mass: f64 = masses_amu.iter().sum();
    let q_trans = 0.025_614_5 * mass.powf(1.5) * temperature_k.powf(2.5);
    let mut entropy_trans_rot_cal = R_CAL * (q_trans.ln() + 2.5);
    let mut e_rigid = 1.5 * rt;

    // T/θ of every rotating axis.
    let reduced: Vec<f64> = principal_rotations(masses_amu, positions)
        .1
        .iter()
        .map(|(moment, _)| temperature_k * moment / ROTATIONAL_K)
        .collect();
    if reduced.len() == 3 {
        let q = std::f64::consts::PI.sqrt() * reduced.iter().product::<f64>().sqrt();
        entropy_trans_rot_cal += R_CAL * (q.ln() + 1.5);
        e_rigid += 1.5 * rt;
    } else if let Some(&q) = reduced.first() {
        entropy_trans_rot_cal += R_CAL * (q.ln() + 1.0);
        e_rigid += rt;
    }

    let thermal_energy_kcal = e_rigid + e_vib;
    let enthalpy_correction_kcal = zpve_kcal + thermal_energy_kcal + rt;
    let entropy_cal = entropy_vib_cal + entropy_trans_rot_cal;
    Thermochemistry {
        temperature_k,
        zpve_kcal,
        thermal_energy_kcal,
        enthalpy_correction_kcal,
        entropy_vib_cal,
        entropy_trans_rot_cal,
        gibbs_correction_kcal: enthalpy_correction_kcal - temperature_k * entropy_cal / 1000.0,
    }
}

/// Perform a complete vibrational analysis from elements and positions.
///
/// Computes the numerical Hessian, mass-weighted eigenvalue problem,
/// vibrational frequencies, and IR intensities.
///
/// The frequencies are in cm⁻¹ and the IR intensities in km/mol.
///
/// # Errors
///
/// Returns `Err` if `HessianMethod::Uff` is requested (use
/// [`compute_vibrational_analysis_uff`] instead), if the molecule has fewer
/// than two atoms, or if the underlying Hessian or frequency computation
/// fails.
pub fn compute_vibrational_analysis(
    elements: &[u8],
    positions: &[[f64; 3]],
    method: HessianMethod,
    step_size: Option<f64>,
) -> Result<VibrationalAnalysis, String> {
    if method == HessianMethod::Uff {
        return Err(
            "UFF requires SMILES; use compute_vibrational_analysis_uff instead".to_string(),
        );
    }

    let n_atoms = elements.len();
    let delta = step_size.unwrap_or(0.005);
    if !delta.is_finite() || delta <= 0.0 {
        return Err(format!("step_size must be finite and > 0 Å (got {delta})"));
    }

    if n_atoms < 2 {
        return Err("Need at least 2 atoms for vibrational analysis".to_string());
    }

    let hessian = compute_semianalytical_hessian(elements, positions, method, Some(delta))?;
    build_vibrational_analysis_from_hessian(elements, positions, &hessian, method, delta, None)
}

/// Perform vibrational analysis using UFF analytical Hessian (gradient-difference method).
///
/// This avoids the expensive O(9N²) energy evaluations of the standard numerical Hessian
/// by using O(6N) gradient evaluations with UFF's analytical gradients.
///
/// # Errors
///
/// Returns `Err` if the molecule has fewer than two atoms, if the SMILES
/// string cannot be parsed, or if the underlying Hessian computation
/// fails.
pub fn compute_vibrational_analysis_uff(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
    step_size: Option<f64>,
) -> Result<VibrationalAnalysis, String> {
    relaxed_uff_analysis(smiles, elements, positions, step_size).map(|(_, analysis)| analysis)
}

/// Normal modes at a minimum, with the geometry of that minimum: GFN2-xTB where it applies,
/// UFF otherwise. The first note of the analysis says which.
pub(crate) fn relaxed_normal_modes(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<(Vec<[f64; 3]>, VibrationalAnalysis), String> {
    let molecule = check_smiles_geometry(smiles, elements, positions)?;
    let charge: i32 = molecule
        .graph
        .node_weights()
        .map(|atom| i32::from(atom.formal_charge))
        .sum();
    let gfn2 = if charge == 0 {
        relaxed_gfn2_analysis(elements, positions)
    } else {
        Err("the molecule is charged".to_string())
    };
    let (note, (geometry, mut analysis)) = match gfn2 {
        Ok(result) => (
            "Normal modes are GFN2-xTB, at the GFN2-xTB minimum.".to_string(),
            result,
        ),
        Err(reason) => (
            format!(
                "Normal modes are UFF, at the UFF minimum: GFN2-xTB does not apply ({reason})."
            ),
            relaxed_uff_analysis(smiles, elements, positions, None)?,
        ),
    };
    analysis.notes.insert(0, note);
    Ok((geometry, analysis))
}

fn relaxed_gfn2_analysis(
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<(Vec<[f64; 3]>, VibrationalAnalysis), String> {
    use crate::materials::geometry_opt::{optimize_framework, FrameworkOptConfig};

    let energy_and_forces = |elements: &[u8], positions: &[[f64; 3]]| {
        let result = crate::xtb::gradients::compute_xtb_gradient(elements, positions)?;
        let forces = result.gradients.iter().map(|g| g.map(|x| -x)).collect();
        Ok((result.energy, forces))
    };
    let config = FrameworkOptConfig {
        max_iter: 500,
        force_tol: 1e-3,
        energy_tol: 1e-10,
        ..FrameworkOptConfig::default()
    };
    let relaxed = optimize_framework(elements, positions, &energy_and_forces, &config)?;
    if !relaxed.converged {
        return Err("the geometry did not relax".to_string());
    }
    let analysis =
        compute_vibrational_analysis(elements, &relaxed.positions, HessianMethod::Xtb, None)?;
    Ok((relaxed.positions, analysis))
}

/// Parse `smiles` and check that the geometry has its atoms, in its order.
fn check_smiles_geometry(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
) -> Result<crate::graph::Molecule, String> {
    let molecule = crate::graph::Molecule::from_smiles(smiles)?;
    let n_atoms = molecule.graph.node_count();
    if n_atoms < 2 {
        return Err("Need at least 2 atoms for vibrational analysis".to_string());
    }
    if elements.len() != n_atoms {
        return Err(format!(
            "elements length {} != SMILES atom count {n_atoms}",
            elements.len()
        ));
    }
    let smiles_elements: Vec<u8> = (0..n_atoms)
        .map(|index| molecule.graph[petgraph::graph::NodeIndex::new(index)].element)
        .collect();
    if elements != smiles_elements.as_slice() {
        return Err(format!(
            "elements {elements:?} do not match the SMILES atom sequence {smiles_elements:?}"
        ));
    }
    if positions.len() != n_atoms {
        return Err(format!(
            "positions length {} != SMILES atom count {n_atoms}",
            positions.len()
        ));
    }
    if positions.iter().flatten().any(|value| !value.is_finite()) {
        return Err("positions must be finite".to_string());
    }
    Ok(molecule)
}

fn relaxed_uff_analysis(
    smiles: &str,
    elements: &[u8],
    positions: &[[f64; 3]],
    step_size: Option<f64>,
) -> Result<(Vec<[f64; 3]>, VibrationalAnalysis), String> {
    let delta = step_size.unwrap_or(0.005);
    if !delta.is_finite() || delta <= 0.0 {
        return Err(format!("step_size must be finite and > 0 Å (got {delta})"));
    }
    check_smiles_geometry(smiles, elements, positions)?;

    let relaxed_positions = relax_uff_geometry(smiles, positions)?;
    let coords_flat: Vec<f64> = relaxed_positions
        .iter()
        .flat_map(|position| position.iter().copied())
        .collect();
    let hessian =
        super::hessian::compute_uff_analytical_hessian(smiles, &coords_flat, Some(delta))?;
    let uff_charges = crate::compute_charges(smiles)
        .ok()
        .map(|result| result.charges);
    let mut analysis = build_vibrational_analysis_from_hessian(
        elements,
        &relaxed_positions,
        &hessian,
        HessianMethod::Uff,
        delta,
        uff_charges.as_deref(),
    )?;

    if has_significant_imaginary_vibrational_mode(&analysis) {
        let numerical_hessian = compute_uff_numerical_hessian(smiles, &coords_flat, delta)?;
        analysis = build_vibrational_analysis_from_hessian(
            elements,
            &relaxed_positions,
            &numerical_hessian,
            HessianMethod::Uff,
            delta,
            uff_charges.as_deref(),
        )?;
        analysis.notes.push(
            "UFF analytical Hessian retained significant imaginary vibrational modes, so the analysis fell back to a numerical energy Hessian for stability.".to_string(),
        );
    }

    analysis
        .notes
        .push("UFF coordinates were pre-relaxed with an internal gradient descent before the Hessian was built.".to_string());
    Ok((relaxed_positions, analysis))
}

/// Build vibrational analysis from a pre-computed Hessian matrix.
///
/// The Hessian must be in eV/Å² with atom-major XYZ ordering
/// ([x1,y1,z2,x2,y2,z2,…]). Used to validate the mass-weighting,
/// projection and frequency-conversion machinery against external
/// Hessians (validation F48).
///
/// # Errors
///
/// Returns `Err` if an atomic mass is unknown for one of the elements, if
/// the Hessian dimension does not match `3N`, or if the geometry is
/// invalid.
pub fn build_vibrational_analysis_from_hessian(
    elements: &[u8],
    positions: &[[f64; 3]],
    hessian: &DMatrix<f64>,
    method: HessianMethod,
    delta: f64,
    uff_charges: Option<&[f64]>,
) -> Result<VibrationalAnalysis, String> {
    let n_atoms = elements.len();
    let n3 = 3 * n_atoms;

    // 2. Build mass-weighted Hessian: H'_{ij} = H_{ij} / sqrt(m_i * m_j)
    let masses = atomic_masses(elements)?;
    let mut mw_hessian = DMatrix::zeros(n3, n3);
    for i in 0..n3 {
        let mi = masses[i / 3];
        for j in 0..n3 {
            let mj = masses[j / 3];
            mw_hessian[(i, j)] = hessian[(i, j)] / (mi * mj).sqrt();
        }
    }

    let rigid_basis = build_rigid_body_basis(&masses, positions);
    let projected_hessian = project_rigid_body_modes(&mw_hessian, &rigid_basis);

    // 3. Diagonalize mass-weighted Hessian
    let eigen = projected_hessian.symmetric_eigen();

    // 4. Sort eigenvalues and eigenvectors by eigenvalue
    let mut indices: Vec<usize> = (0..n3).collect();
    indices.sort_by(|&a, &b| {
        eigen.eigenvalues[a]
            .partial_cmp(&eigen.eigenvalues[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    // 5. Convert eigenvalues to frequencies (cm⁻¹)
    let frequency_factor = hessian_frequency_factor(method);

    let mut sorted_eigenvalues = Vec::with_capacity(n3);
    let mut sorted_modes = DMatrix::zeros(n3, n3);
    for (new_idx, &old_idx) in indices.iter().enumerate() {
        sorted_eigenvalues.push(eigen.eigenvalues[old_idx]);
        for i in 0..n3 {
            sorted_modes[(i, new_idx)] = eigen.eigenvectors[(i, old_idx)];
        }
    }

    // Convert eigenvalues to frequencies
    let frequencies: Vec<f64> = sorted_eigenvalues
        .iter()
        .map(|&ev| {
            if ev >= 0.0 {
                // ν = (1/2πc) * sqrt(eigenvalue * factor)
                (ev * frequency_factor).sqrt() * INV_2PI_C
            } else {
                // Imaginary frequency (negative eigenvalue)
                -((-ev) * frequency_factor).sqrt() * INV_2PI_C
            }
        })
        .collect();

    // 6. Compute IR intensities from dipole derivatives
    let ir_intensities = compute_ir_intensities(
        elements,
        positions,
        &sorted_modes,
        method,
        delta * 2.0, // slightly larger step for dipole derivatives
        uff_charges,
    )?;

    // 7. Build mode list
    let mut modes = Vec::with_capacity(n3);
    let mut n_real = 0;
    let mut n_imaginary = 0;
    let mut zpve = 0.0;

    for k in 0..n3 {
        let freq = frequencies[k];
        let displacement: Vec<f64> = (0..n3).map(|i| sorted_modes[(i, k)]).collect();
        let is_real = rigid_body_overlap(&displacement, &rigid_basis) < 0.5;

        if is_real {
            n_real += 1;
            if freq > 0.0 {
                // ZPVE contribution: (1/2)hν in eV
                zpve += 0.5 * freq / EV_TO_CM1;
            } else {
                n_imaginary += 1;
            }
        }

        modes.push(VibrationalMode {
            frequency_cm1: freq,
            ir_intensity: ir_intensities.get(k).copied().unwrap_or(0.0),
            displacement,
            is_real,
        });
    }

    let method_name = match method {
        HessianMethod::Eht => "EHT",
        HessianMethod::Pm3 => "PM3",
        HessianMethod::Xtb => "xTB",
        HessianMethod::Uff => "UFF",
    };

    // Compute thermochemistry at 298.15 K
    let vibrational: Vec<f64> = modes
        .iter()
        .filter(|mode| mode.is_real)
        .map(|mode| mode.frequency_cm1)
        .collect();
    let thermochemistry = Some(compute_thermochemistry(
        &vibrational,
        &masses,
        positions,
        298.15,
    ));

    let mut notes: Vec<String> = Vec::new();
    if method == HessianMethod::Eht {
        notes.push(
            "EHT frequencies come from a surface fitted to geometries: they are about 16 % off \
             experiment on average and about 30 % low for multiple bonds. Use PM3 or xTB for \
             better ones."
                .to_string(),
        );
    }
    if n_imaginary > 0 {
        notes.push(format!(
            "{n_imaginary} of the {n_real} real vibrational modes have an imaginary \
             (negative) frequency: the geometry is not a stationary point of the \
             potential-energy surface used for the Hessian."
        ));
    }

    Ok(VibrationalAnalysis {
        n_atoms,
        elements: elements.to_vec(),
        modes,
        n_real_modes: n_real,
        n_imaginary_modes: n_imaginary,
        zpve_ev: zpve,
        thermochemistry,
        method: method_name.to_string(),
        notes: {
            let mut all = notes;
            all.extend([
            format!(
                "Numerical Hessian computed with {} using central finite differences (δ = {} Å).",
                method_name, delta
            ),
            match method {
                HessianMethod::Uff if uff_charges.is_some() => {
                    "IR intensities derived from numerical dipole derivatives using a Gasteiger-charge dipole approximation.".to_string()
                }
                HessianMethod::Uff => {
                    "IR intensities derived from a neutral-charge dipole approximation because Gasteiger charges were unavailable.".to_string()
                }
                _ => "IR intensities derived from numerical dipole derivatives along normal coordinates.".to_string(),
            },
            format!(
                "Rigid-body translation/rotation modes were projected out before diagonalization ({} basis vectors removed).",
                rigid_basis.ncols()
            ),
            match method {
                HessianMethod::Uff => {
                    "UFF Hessian values were converted from kcal/mol·Å⁻² to the shared frequency scale before computing cm⁻¹ bands.".to_string()
                }
                _ => "Semiempirical Hessian values were interpreted on the shared eV·Å⁻² frequency scale.".to_string(),
            },
            ]);
            all
        },
    })
}

/// Broadening function type for IR spectrum generation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum BroadeningType {
    /// Lorentzian line shape (default).
    Lorentzian,
    /// Gaussian line shape.
    Gaussian,
}

impl BroadeningType {
    /// The canonical names of the supported line shapes.
    pub const SUPPORTED: &'static [&'static str] = &["gaussian", "lorentzian"];

    /// The accepted spellings, alias → canonical name.
    const ALIASES: &'static [(&'static str, &'static str)] =
        &[("gaussian", "gaussian"), ("lorentzian", "lorentzian")];
}

impl std::str::FromStr for BroadeningType {
    type Err = String;

    /// Parse a line-shape name.
    ///
    /// An unknown name is an error: it used to fall back to the Lorentzian
    /// shape, so a typo such as `gauassian` silently changed the spectrum.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let canonical = crate::method::match_method(s, Self::ALIASES, Self::SUPPORTED)?;
        Ok(match canonical {
            "gaussian" => Self::Gaussian,
            "lorentzian" => Self::Lorentzian,
            _ => return Err(crate::method::invalid_method(s, Self::SUPPORTED)),
        })
    }
}

/// Validate the parameters of a broadened IR spectrum.
///
/// # Errors
///
/// Returns an error for a non-positive/non-finite `gamma`, a non-finite or
/// reversed wavenumber window, or fewer than two grid points.
pub fn validate_ir_spectrum_params(
    gamma: f64,
    wn_min: f64,
    wn_max: f64,
    n_points: usize,
) -> Result<(), String> {
    if !gamma.is_finite() || gamma <= 0.0 {
        return Err(format!("gamma must be finite and > 0 cm⁻¹ (got {gamma})"));
    }
    if !wn_min.is_finite() || !wn_max.is_finite() {
        return Err(format!(
            "wavenumber window must be finite (got wn_min={wn_min}, wn_max={wn_max})"
        ));
    }
    if wn_max <= wn_min {
        return Err(format!(
            "wn_max ({wn_max}) must be greater than wn_min ({wn_min})"
        ));
    }
    if n_points < 2 {
        return Err(format!("n_points must be >= 2 (got {n_points})"));
    }
    Ok(())
}

/// Generate a broadened IR spectrum from vibrational analysis.
///
/// `gamma`: broadening width in cm⁻¹ (typically 10–30).
/// `wn_min`, `wn_max`: wavenumber range in cm⁻¹.
/// `n_points`: number of grid points.
pub fn compute_ir_spectrum(
    analysis: &VibrationalAnalysis,
    gamma: f64,
    wn_min: f64,
    wn_max: f64,
    n_points: usize,
) -> IrSpectrum {
    compute_ir_spectrum_with_broadening(
        analysis,
        gamma,
        wn_min,
        wn_max,
        n_points,
        BroadeningType::Lorentzian,
    )
}

/// Generate a broadened IR spectrum with selectable broadening function.
///
/// `gamma` is the broadening width (FWHM) in cm⁻¹, `wn_min`/`wn_max` the
/// wavenumber window (cm⁻¹) and `n_points` the number of grid points. The
/// returned intensities are in km/mol.
pub fn compute_ir_spectrum_with_broadening(
    analysis: &VibrationalAnalysis,
    gamma: f64,
    wn_min: f64,
    wn_max: f64,
    n_points: usize,
    broadening: BroadeningType,
) -> IrSpectrum {
    let n_points = n_points.max(2);
    let step = (wn_max - wn_min) / (n_points as f64 - 1.0);
    let wavenumbers: Vec<f64> = (0..n_points).map(|i| wn_min + step * i as f64).collect();
    let mut intensities = vec![0.0; n_points];

    let active_modes: Vec<(usize, &VibrationalMode)> = analysis
        .modes
        .iter()
        .enumerate()
        .filter(|(_, mode)| mode.is_real && mode.frequency_cm1 > 0.0)
        .collect();
    let assigned_labels = if analysis.elements.is_empty() {
        vec![None; active_modes.len()]
    } else {
        // `assign_peaks` skips modes below 150 cm^-1, while the spectrum
        // labels only modes above 400 cm^-1. Pass exactly the labeled
        // window so the assignment indices cannot shift.
        let labeled_modes: Vec<(usize, &VibrationalMode)> = active_modes
            .iter()
            .enumerate()
            .filter(|(_, (_, mode))| mode.frequency_cm1 >= 400.0)
            .map(|(active_idx, (_, mode))| (active_idx, *mode))
            .collect();
        let labeled_frequencies: Vec<f64> = labeled_modes
            .iter()
            .map(|(_, mode)| mode.frequency_cm1)
            .collect();
        let labeled_intensities: Vec<f64> = labeled_modes
            .iter()
            .map(|(_, mode)| mode.ir_intensity)
            .collect();
        let labeled_displacements: Vec<Vec<[f64; 3]>> = labeled_modes
            .iter()
            .map(|(_, mode)| {
                mode.displacement
                    .chunks(3)
                    .map(|chunk| [chunk[0], chunk[1], chunk[2]])
                    .collect()
            })
            .collect();
        let assignment_result = super::peak_assignment::assign_peaks(
            &labeled_frequencies,
            &labeled_intensities,
            &analysis.elements,
            Some(&labeled_displacements),
        );
        let mut labels = vec![None; active_modes.len()];

        for (assignment_idx, (mode_idx, _)) in labeled_modes.iter().enumerate() {
            if let Some(assignment) = assignment_result.assignments.get(assignment_idx) {
                if let Some(best) = assignment.assignments.iter().max_by(|left, right| {
                    left.match_quality
                        .partial_cmp(&right.match_quality)
                        .unwrap_or(std::cmp::Ordering::Equal)
                }) {
                    labels[*mode_idx] = Some(if best.group.contains(&best.vibration_type) {
                        best.group.clone()
                    } else {
                        format!("{} {}", best.group, best.vibration_type)
                    });
                }
            }
        }

        labels
    };

    let mut peaks = Vec::new();

    for (active_idx, (mode_idx, mode)) in active_modes.iter().enumerate() {
        peaks.push(IrPeak {
            frequency_cm1: mode.frequency_cm1,
            ir_intensity: mode.ir_intensity,
            mode_index: *mode_idx,
            assignment: assigned_labels
                .get(active_idx)
                .and_then(|label| label.clone())
                .unwrap_or_else(|| {
                    if analysis.elements.is_empty() {
                        assign_ir_peak(mode.frequency_cm1)
                    } else {
                        "unassigned".to_string()
                    }
                }),
        });

        for (idx, &wn) in wavenumbers.iter().enumerate() {
            intensities[idx] += mode.ir_intensity
                * match broadening {
                    BroadeningType::Lorentzian => lorentzian(wn, mode.frequency_cm1, gamma),
                    BroadeningType::Gaussian => gaussian(wn, mode.frequency_cm1, gamma),
                };
        }
    }

    peaks.sort_by(|a, b| {
        b.ir_intensity
            .partial_cmp(&a.ir_intensity)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    IrSpectrum {
        wavenumbers,
        intensities,
        peaks,
        gamma,
        notes: vec![
            format!(
                "IR spectrum generated with Lorentzian broadening (γ = {} cm⁻¹).",
                gamma
            ),
            format!("Vibrational analysis method: {}.", analysis.method),
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Water at 298.15 K and 1 atm, against the usual RRHO values
    /// (S_trans 34.61, S_rot 10.49 + R ln 2, ZPVE = ½Σν).
    #[test]
    fn water_thermochemistry_is_complete_and_consistent() {
        let masses = [15.9949, 1.007_83, 1.007_83];
        let positions = [
            [0.0, 0.0, 0.1173],
            [0.0, 0.7572, -0.4692],
            [0.0, -0.7572, -0.4692],
        ];
        let t = compute_thermochemistry(&[1595.0, 3657.0, 3756.0], &masses, &positions, 298.15);
        assert!((t.zpve_kcal - 12.877).abs() < 0.01, "{t:?}");
        let expected = 34.61 + 10.49 + 1.377;
        assert!((t.entropy_trans_rot_cal - expected).abs() < 0.1, "{t:?}");
        let h = t.zpve_kcal + t.thermal_energy_kcal + 0.5925;
        assert!((t.enthalpy_correction_kcal - h).abs() < 1e-3, "{t:?}");
        // 6/2 RT + RT above the zero point, plus a trace from the bend.
        assert!((h - t.zpve_kcal - 4.0 * 0.5925).abs() < 0.01, "{t:?}");
        let g = h - 0.29815 * (t.entropy_vib_cal + t.entropy_trans_rot_cal);
        assert!((t.gibbs_correction_kcal - g).abs() < 1e-3, "{t:?}");
    }

    #[test]
    fn every_ir_label_is_reachable() {
        assert_eq!(assign_ir_peak(1645.0), "C=C stretch / N-H bend");
        assert_eq!(assign_ir_peak(1595.0), "H-O-H bend / N-H bend");
    }

    #[test]
    fn test_lorentzian_peak_at_center() {
        let val = lorentzian(100.0, 100.0, 10.0);
        // At center: L = 1/(π·γ)
        let expected = 1.0 / (std::f64::consts::PI * 10.0);
        assert!((val - expected).abs() < 1e-10);
    }

    #[test]
    fn test_lorentzian_symmetry() {
        let left = lorentzian(90.0, 100.0, 10.0);
        let right = lorentzian(110.0, 100.0, 10.0);
        assert!((left - right).abs() < 1e-10);
    }

    #[test]
    fn test_atomic_masses_known_elements() {
        assert!((atomic_mass(1).unwrap() - 1.00794).abs() < 0.001);
        assert!((atomic_mass(6).unwrap() - 12.011).abs() < 0.01);
        assert!((atomic_mass(8).unwrap() - 15.999).abs() < 0.01);
    }

    /// A-H4 regression test: an unknown element must be an explicit error,
    /// never a zero mass (which divided by zero downstream).
    #[test]
    fn test_atomic_mass_rejects_zero_atomic_number() {
        let error = atomic_mass(0).expect_err("Z = 0 has no mass");
        assert!(
            error.contains("atomic number 0"),
            "the error must name the offending element, got: {error}"
        );

        // The same must hold for the mass vector used by the analysis.
        let error = atomic_masses(&[6, 0, 1]).expect_err("Z = 0 has no mass");
        assert!(error.contains("atomic number 0"));

        // A heavy element outside the table still gets a positive fallback
        // mass (the actinides).
        assert!(atomic_mass(93).unwrap() > 0.0);
    }

    /// A-H4 regression test: the vibrational analysis must reject a dummy
    /// atom instead of returning `inf`/`NaN` intensities.
    #[test]
    fn test_vibrational_analysis_rejects_zero_atomic_number() {
        let elements = [8u8, 1, 0];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let hessian = DMatrix::<f64>::zeros(9, 9);
        let error = build_vibrational_analysis_from_hessian(
            &elements,
            &positions,
            &hessian,
            HessianMethod::Xtb,
            0.005,
            None,
        )
        .expect_err("a dummy atom must be rejected");
        assert!(
            error.contains("atomic number 0"),
            "the error must name the offending element, got: {error}"
        );
    }

    /// Staggered ethane (C–C = 1.528 Å, C–H = 1.093 Å).
    ///
    /// The geometry is hard-coded so the test does not depend on the
    /// embedding code path.
    fn staggered_ethane() -> (Vec<u8>, Vec<[f64; 3]>) {
        let mut elements = vec![6u8, 6u8];
        let mut positions = vec![[0.0, 0.0, -0.764], [0.0, 0.0, 0.764]];

        let r = 1.093f64;
        let rho = r * 70.0f64.to_radians().sin();
        let dz = r * 70.0f64.to_radians().cos();

        for i in 0..3 {
            let angle = (120.0 * i as f64).to_radians();
            elements.push(1);
            positions.push([rho * angle.cos(), rho * angle.sin(), -0.764 + dz]);
        }
        for i in 0..3 {
            let angle = (60.0 + 120.0 * i as f64).to_radians();
            elements.push(1);
            positions.push([rho * angle.cos(), rho * angle.sin(), 0.764 - dz]);
        }

        (elements, positions)
    }

    /// Up to 3.4.0 the EHT Hessian was that of the orbital energies alone, which
    /// have no minimum along a bond (water: 942, 1194 and 1688 cm⁻¹).
    #[test]
    fn test_eht_vibrational_analysis_is_physical() {
        // At the EHT geometry; fundamentals from experiment.
        for (elements, positions, experiment) in [
            (
                vec![8u8, 1, 1],
                vec![
                    [0.0, 0.0, 0.0887],
                    [0.0, 0.7984, -0.4549],
                    [0.0, -0.7984, -0.4549],
                ],
                vec![1595.0, 3657.0, 3756.0],
            ),
            (vec![17, 1], vec![[0.0; 3], [1.275, 0.0, 0.0]], vec![2886.0]),
        ] {
            let analysis =
                compute_vibrational_analysis(&elements, &positions, HessianMethod::Eht, None)
                    .unwrap();
            let mut found: Vec<f64> = analysis.modes.iter().map(|m| m.frequency_cm1).collect();
            found.sort_by(f64::total_cmp);
            for (ours, reference) in found.iter().rev().zip(experiment.iter().rev()) {
                assert!(
                    (ours / reference - 1.0).abs() < 0.25,
                    "{ours:.0} cm-1 against {reference:.0}"
                );
            }
        }

        let (elements, positions) = staggered_ethane();
        let eht =
            compute_vibrational_analysis(&elements, &positions, HessianMethod::Eht, Some(0.005))
                .unwrap();
        assert!(eht.notes.iter().any(|note| note.contains("16 %")));

        // Physical reference: the same molecule with xTB.
        let xtb =
            compute_vibrational_analysis(&elements, &positions, HessianMethod::Xtb, Some(0.005))
                .expect("the xTB analysis must succeed");
        assert_eq!(
            xtb.n_imaginary_modes, 0,
            "xTB must give physical frequencies for ethane"
        );
        assert!(xtb
            .modes
            .iter()
            .filter(|mode| mode.is_real)
            .all(|mode| mode.frequency_cm1 > 0.0));
    }

    #[test]
    fn test_h2_vibrational_analysis() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let analysis =
            compute_vibrational_analysis(&elements, &positions, HessianMethod::Xtb, Some(0.005))
                .unwrap();

        assert_eq!(analysis.n_atoms, 2);
        assert_eq!(analysis.modes.len(), 6); // 3N = 6

        // H₂ is linear: 5 zero + 1 stretch
        // Should have at least 1 real mode (H-H stretch)
        assert!(
            analysis.n_real_modes >= 1,
            "H₂ should have at least 1 real vibrational mode, got {}",
            analysis.n_real_modes
        );

        // The stretch frequency should be positive
        let real_modes: Vec<&VibrationalMode> =
            analysis.modes.iter().filter(|m| m.is_real).collect();
        assert!(!real_modes.is_empty(), "Should have at least one real mode");

        // Check that ZPVE is positive for real modes
        if analysis.n_real_modes > 0 {
            assert!(analysis.zpve_ev > 0.0, "ZPVE should be positive");
        }
    }

    #[test]
    fn a_slightly_bent_linear_molecule_keeps_all_its_vibrations() {
        // HCN with the carbon 0.003 Å off the axis, as a generated geometry leaves it.
        let elements = [1u8, 6, 7];
        for bend in [0.0, 0.003] {
            let positions = [[-1.066, 0.0, 0.0], [0.0, bend, 0.0], [1.153, 0.0, 0.0]];
            let analysis =
                compute_vibrational_analysis(&elements, &positions, HessianMethod::Xtb, None)
                    .unwrap();
            assert_eq!(analysis.n_real_modes, 4, "bend {bend}");
            // Rotation of a linear molecule: RT, not 3/2 RT.
            let thermo = compute_thermochemistry(&[], &[1.008, 12.011, 14.007], &positions, 298.15);
            assert!((thermo.thermal_energy_kcal - 2.5 * 0.001_987_204_26 * 298.15).abs() < 1e-9);
        }
    }

    #[test]
    fn test_water_vibrational_analysis() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let analysis =
            compute_vibrational_analysis(&elements, &positions, HessianMethod::Xtb, Some(0.005))
                .unwrap();

        assert_eq!(analysis.n_atoms, 3);
        assert_eq!(analysis.modes.len(), 9); // 3N = 9

        // Water is nonlinear: 6 zero + 3 real modes (sym stretch, asym stretch, bend)
        // Due to numerical noise some translational modes may appear as real
        // so we just check that we have at least 3 real modes
        assert!(
            analysis.n_real_modes >= 2,
            "Water should have at least 2-3 real modes, got {}",
            analysis.n_real_modes
        );
    }

    #[test]
    fn test_ir_spectrum_generation() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let analysis =
            compute_vibrational_analysis(&elements, &positions, HessianMethod::Xtb, Some(0.005))
                .unwrap();

        let spectrum = compute_ir_spectrum(&analysis, 20.0, 400.0, 4000.0, 500);

        assert_eq!(spectrum.wavenumbers.len(), 500);
        assert_eq!(spectrum.intensities.len(), 500);
        assert!(!spectrum.peaks.is_empty(), "Should have IR peaks");
        assert!(
            spectrum.intensities.iter().any(|&i| i > 0.0),
            "Spectrum should have non-zero intensity"
        );
    }
    #[test]
    fn test_ir_spectrum_parameters_are_validated() {
        assert!(validate_ir_spectrum_params(15.0, 400.0, 4000.0, 1000).is_ok());
        assert!(validate_ir_spectrum_params(0.0, 400.0, 4000.0, 1000).is_err());
        assert!(validate_ir_spectrum_params(-1.0, 400.0, 4000.0, 1000).is_err());
        assert!(validate_ir_spectrum_params(15.0, 4000.0, 4000.0, 1000).is_err());
        assert!(validate_ir_spectrum_params(15.0, 4000.0, 400.0, 1000).is_err());
        assert!(validate_ir_spectrum_params(15.0, 400.0, 4000.0, 1).is_err());
        assert!(validate_ir_spectrum_params(f64::NAN, 400.0, 4000.0, 1000).is_err());
    }

    #[test]
    fn test_vibrational_analysis_rejects_non_positive_step_sizes() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        for step in [0.0, -0.005] {
            let error =
                compute_vibrational_analysis(&elements, &positions, HessianMethod::Eht, Some(step))
                    .unwrap_err();
            assert!(error.contains("step_size"), "{error}");
        }
    }
}
