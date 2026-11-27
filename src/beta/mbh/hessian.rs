//! MBH Hessian construction and frequency computation — E9.2
//!
//! Projects the full Hessian onto the reduced MBH basis and
//! solves the generalized eigenvalue problem for frequencies.
//!
//! # Stability tier
//!
//! **Beta** — gated behind the `beta-mbh` feature flag; the validation gate
//! is `tests/beta_mbh_validation.rs` (F92).
//!
//! # Units
//!
//! Coordinates in **Å**, the finite-difference Hessian step in **Å**,
//! force constants in **kcal/(mol·Å²)** and the reported vibrational
//! frequencies in **cm⁻¹**.

use super::blocks::{atomic_mass, build_projection_matrix, detect_rigid_blocks};

/// MBH configuration.
#[derive(Debug, Clone)]
pub struct MbhConfig {
    /// Finite difference step for numerical Hessian (Å).
    pub fd_step: f64,
}

impl Default for MbhConfig {
    fn default() -> Self {
        Self { fd_step: 0.005 }
    }
}

/// Result of MBH vibrational analysis.
#[derive(Debug, Clone)]
pub struct MbhResult {
    /// Frequencies in cm⁻¹ (sorted ascending, may include negatives for imaginary).
    pub frequencies: Vec<f64>,
    /// Number of rigid blocks.
    pub n_blocks: usize,
    /// Number of flexible atoms.
    pub n_flexible: usize,
    /// Reduced DOF count.
    pub n_dof_reduced: usize,
    /// Full Cartesian DOF count.
    pub n_dof_full: usize,
    /// Speedup factor (n_dof_full / n_dof_reduced).
    pub speedup: f64,
}

/// Atomic masses.
/// 1 kcal/mol expressed in joules per particle.
const KCAL_MOL_TO_J_PER_PARTICLE: f64 = 4184.0 / 6.022_140_76e23;
/// 1 unified atomic mass unit in kilograms.
const AMU_TO_KG: f64 = 1.660_539_066_60e-27;
/// 1 square ångström in square metres.
const ANGSTROM2_TO_M2: f64 = 1e-20;
/// 1 cm⁻¹ in hertz.
const CM1_TO_HZ: f64 = 2.997_924_58e10;

/// Compute MBH frequencies given an energy function.
///
/// `energy_fn` takes positions (flat coords) and returns energy in kcal/mol.
/// `rings` contains (atom_indices, is_aromatic) tuples from SSSR.
///
/// This legacy entry point returns an empty [`MbhResult`] when the inputs are
/// invalid or the energy function returns a non-finite value. Use
/// [`compute_mbh_frequencies_checked`] when the caller can handle a detailed
/// error.
pub fn compute_mbh_frequencies(
    elements: &[u8],
    positions: &[[f64; 3]],
    rings: &[(Vec<usize>, bool)],
    energy_fn: &dyn Fn(&[f64]) -> f64,
    config: &MbhConfig,
) -> MbhResult {
    let fallible = |coords: &[f64]| -> Result<f64, String> {
        let energy = energy_fn(coords);
        if energy.is_finite() {
            Ok(energy)
        } else {
            Err(format!(
                "energy function returned a non-finite value ({energy})"
            ))
        }
    };
    match compute_mbh_frequencies_inner(elements, positions, rings, &fallible, config) {
        Ok(result) => result,
        Err(_) => MbhResult {
            frequencies: vec![],
            n_blocks: 0,
            n_flexible: elements.len(),
            n_dof_reduced: 0,
            n_dof_full: 3 * elements.len(),
            speedup: 1.0,
        },
    }
}

/// Checked MBH frequency calculation for external surfaces.
///
/// `energy_fn` returns the energy in kcal/mol or an error. Every evaluation
/// must be finite. The checked path validates the geometry, element coverage,
/// finite-difference step, ring indices and energy evaluations before
/// returning frequencies.
///
/// # Errors
///
/// Returns an error for empty/mismatched elements and positions, non-finite
/// coordinates, an unsupported element, a non-finite or non-positive
/// `fd_step`, an empty ring, an out-of-range or repeated ring atom, or an
/// energy function that fails or returns a non-finite value.
pub fn compute_mbh_frequencies_checked(
    elements: &[u8],
    positions: &[[f64; 3]],
    rings: &[(Vec<usize>, bool)],
    energy_fn: &dyn Fn(&[f64]) -> Result<f64, String>,
    config: &MbhConfig,
) -> Result<MbhResult, String> {
    compute_mbh_frequencies_inner(elements, positions, rings, energy_fn, config)
}

fn validate_mbh_inputs(
    elements: &[u8],
    positions: &[[f64; 3]],
    rings: &[(Vec<usize>, bool)],
    config: &MbhConfig,
) -> Result<(), String> {
    if elements.is_empty() {
        return Err("MBH requires at least one atom".into());
    }
    if positions.len() != elements.len() {
        return Err(format!(
            "positions length {} != elements length {}",
            positions.len(),
            elements.len()
        ));
    }
    if !config.fd_step.is_finite() || config.fd_step <= 0.0 {
        return Err(format!(
            "fd_step must be finite and > 0 (got {})",
            config.fd_step
        ));
    }
    for (atom, (&z, position)) in elements.iter().zip(positions).enumerate() {
        if atomic_mass(z).is_none() {
            return Err(format!(
                "unsupported element Z={z} at atom {atom}; MBH supports H, B, C, N, O, F, Si, P, S, Cl, Br and I"
            ));
        }
        if position.iter().any(|value| !value.is_finite()) {
            return Err(format!("atom {atom} has a non-finite coordinate"));
        }
    }
    for (ring_index, (atoms, _)) in rings.iter().enumerate() {
        if atoms.is_empty() {
            return Err(format!("ring {ring_index} is empty"));
        }
        let mut seen = vec![false; elements.len()];
        for &atom in atoms {
            if atom >= elements.len() {
                return Err(format!(
                    "ring {ring_index} atom index {atom} is out of range for {} atoms",
                    elements.len()
                ));
            }
            if seen[atom] {
                return Err(format!("ring {ring_index} repeats atom {atom}"));
            }
            seen[atom] = true;
        }
    }
    Ok(())
}

fn evaluate_energy(
    energy_fn: &dyn Fn(&[f64]) -> Result<f64, String>,
    coords: &[f64],
) -> Result<f64, String> {
    let energy = energy_fn(coords)?;
    if energy.is_finite() {
        Ok(energy)
    } else {
        Err(format!(
            "energy function returned a non-finite value ({energy})"
        ))
    }
}

fn compute_mbh_frequencies_inner(
    elements: &[u8],
    positions: &[[f64; 3]],
    rings: &[(Vec<usize>, bool)],
    energy_fn: &dyn Fn(&[f64]) -> Result<f64, String>,
    config: &MbhConfig,
) -> Result<MbhResult, String> {
    validate_mbh_inputs(elements, positions, rings, config)?;

    let n_atoms = elements.len();

    // 1. Detect rigid blocks
    let decomp = detect_rigid_blocks(n_atoms, elements, positions, rings);

    // 2. Build projection matrix L
    let l_cols = build_projection_matrix(&decomp, positions, elements);
    let n_reduced = l_cols.len();

    if n_reduced == 0 {
        return Ok(MbhResult {
            frequencies: vec![],
            n_blocks: 0,
            n_flexible: 0,
            n_dof_reduced: 0,
            n_dof_full: 3 * n_atoms,
            speedup: 1.0,
        });
    }

    // 3. Build reduced Hessian by finite differences in reduced coordinates
    let n_full = 3 * n_atoms;
    let h = config.fd_step;

    // Reference coordinates (flat)
    let ref_coords: Vec<f64> = positions.iter().flat_map(|p| p.iter().cloned()).collect();
    let e_0 = evaluate_energy(energy_fn, &ref_coords)?;

    // Build H_MBH[i][j] = d²E / dq_i dq_j via central differences
    let mut h_mbh = vec![vec![0.0; n_reduced]; n_reduced];

    for i in 0..n_reduced {
        // Forward displacement in direction i
        let mut coords_p: Vec<f64> = ref_coords.clone();
        let mut coords_m: Vec<f64> = ref_coords.clone();
        for k in 0..n_full {
            coords_p[k] += h * l_cols[i][k];
            coords_m[k] -= h * l_cols[i][k];
        }

        let e_p = evaluate_energy(energy_fn, &coords_p)?;
        let e_m = evaluate_energy(energy_fn, &coords_m)?;

        // Diagonal: (E+ - 2E0 + E-) / h²
        h_mbh[i][i] = (e_p - 2.0 * e_0 + e_m) / (h * h);

        // Off-diagonal via (E++ - E+- - E-+ + E--) / (4h²)
        for j in (i + 1)..n_reduced {
            let mut cpp = ref_coords.clone();
            let mut cpm = ref_coords.clone();
            let mut cmp = ref_coords.clone();
            let mut cmm = ref_coords.clone();

            for k in 0..n_full {
                cpp[k] += h * l_cols[i][k] + h * l_cols[j][k];
                cpm[k] += h * l_cols[i][k] - h * l_cols[j][k];
                cmp[k] -= h * l_cols[i][k] - h * l_cols[j][k];
                cmm[k] -= h * l_cols[i][k] + h * l_cols[j][k];
            }

            let epp = evaluate_energy(energy_fn, &cpp)?;
            let epm = evaluate_energy(energy_fn, &cpm)?;
            let emp = evaluate_energy(energy_fn, &cmp)?;
            let emm = evaluate_energy(energy_fn, &cmm)?;

            h_mbh[i][j] = (epp - epm - emp + emm) / (4.0 * h * h);
            h_mbh[j][i] = h_mbh[i][j];
        }
    }

    // 4. Build mass-weighted Hessian
    // Build mass vector
    let mut mass_diag = vec![0.0; n_full];
    for i in 0..n_atoms {
        let m = atomic_mass(elements[i]).unwrap_or(12.011);
        mass_diag[i * 3] = m;
        mass_diag[i * 3 + 1] = m;
        mass_diag[i * 3 + 2] = m;
    }

    // M_red[i][j] = sum_k L[k][i] * mass[k] * L[k][j]
    let mut m_red = vec![vec![0.0; n_reduced]; n_reduced];
    for i in 0..n_reduced {
        for j in i..n_reduced {
            let mut val = 0.0;
            for k in 0..n_full {
                val += l_cols[i][k] * mass_diag[k] * l_cols[j][k];
            }
            m_red[i][j] = val;
            m_red[j][i] = val;
        }
    }

    // 5. Solve generalized eigenvalue problem H*c = λ*M*c
    // Use M^{-1/2} * H * M^{-1/2} standard form
    // First compute M^{-1/2} via eigendecomposition of M
    let m_mat = nalgebra::DMatrix::from_fn(n_reduced, n_reduced, |i, j| m_red[i][j]);
    let h_mat = nalgebra::DMatrix::from_fn(n_reduced, n_reduced, |i, j| h_mbh[i][j]);

    let m_eigen = m_mat.symmetric_eigen();
    let mut m_inv_sqrt = nalgebra::DMatrix::zeros(n_reduced, n_reduced);
    for i in 0..n_reduced {
        if m_eigen.eigenvalues[i] > 1e-10 {
            let val = 1.0 / m_eigen.eigenvalues[i].sqrt();
            for r in 0..n_reduced {
                for c in 0..n_reduced {
                    m_inv_sqrt[(r, c)] +=
                        val * m_eigen.eigenvectors[(r, i)] * m_eigen.eigenvectors[(c, i)];
                }
            }
        }
    }

    let h_standard = &m_inv_sqrt * &h_mat * &m_inv_sqrt;
    let eigen = h_standard.symmetric_eigen();

    // 6. Convert eigenvalues to cm⁻¹
    //
    // λ is in kcal/(mol·amu·Å²). The conversion is derived rather than
    // hard-coded (the audit, P2-45, flagged the magic 108.59):
    //
    //   1 kcal/mol  = 4184 J/mol = 4184/N_A J per particle
    //   1 amu       = 1.66053906660e-27 kg
    //   1 Å²        = 1e-20 m²
    //   1 cm⁻¹      = 2.99792458e10 Hz
    //
    //   ω = sqrt(λ · k)  with k = (4184/N_A) / (amu · Å²)   [s⁻²]
    //   ν̃ = ω / (2π c)
    let conversion = (KCAL_MOL_TO_J_PER_PARTICLE / (AMU_TO_KG * ANGSTROM2_TO_M2)).sqrt()
        / (2.0 * std::f64::consts::PI * CM1_TO_HZ);

    let mut frequencies: Vec<f64> = eigen
        .eigenvalues
        .iter()
        .map(|&e| {
            if e >= 0.0 {
                conversion * e.sqrt()
            } else {
                -conversion * (-e).sqrt() // imaginary → negative
            }
        })
        .collect();

    frequencies.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    if frequencies.iter().any(|frequency| !frequency.is_finite()) {
        return Err("MBH produced a non-finite frequency".into());
    }

    let speedup = if decomp.n_dof_reduced > 0 {
        decomp.n_dof_full as f64 / decomp.n_dof_reduced as f64
    } else {
        1.0
    };

    Ok(MbhResult {
        frequencies,
        n_blocks: decomp.blocks.len(),
        n_flexible: decomp.flexible_atoms.len(),
        n_dof_reduced: decomp.n_dof_reduced,
        n_dof_full: decomp.n_dof_full,
        speedup,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn harmonic_energy(coords: &[f64]) -> f64 {
        // Simple harmonic potential: sum of 0.5 * k * (r - r0)^2 for bonded pairs
        let k = 100.0; // kcal/(mol·Å²)
        let r0 = 1.4;
        let n = coords.len() / 3;
        let mut e = 0.0;
        for i in 0..n {
            for j in (i + 1)..n {
                let dx = coords[i * 3] - coords[j * 3];
                let dy = coords[i * 3 + 1] - coords[j * 3 + 1];
                let dz = coords[i * 3 + 2] - coords[j * 3 + 2];
                let r = (dx * dx + dy * dy + dz * dz).sqrt();
                if r < 3.0 {
                    // only nearby atoms "bonded"
                    e += 0.5 * k * (r - r0).powi(2);
                }
            }
        }
        e
    }

    #[test]
    fn test_mbh_no_blocks() {
        let elements = vec![6, 1, 1];
        let positions = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]];
        let rings: Vec<(Vec<usize>, bool)> = vec![];
        let config = MbhConfig::default();

        let result =
            compute_mbh_frequencies(&elements, &positions, &rings, &harmonic_energy, &config);
        assert_eq!(result.n_blocks, 0);
        assert_eq!(result.n_flexible, 3);
        assert_eq!(result.n_dof_reduced, 9);
        assert_eq!(result.frequencies.len(), 9);
    }

    #[test]
    fn test_mbh_with_ring() {
        let _n = 9; // 6 ring + 3 external
        let elements = vec![6u8; 9];
        let positions: Vec<[f64; 3]> = (0..9)
            .map(|i| {
                if i < 6 {
                    let a = i as f64 * std::f64::consts::PI / 3.0;
                    [1.4 * a.cos(), 1.4 * a.sin(), 0.0]
                } else {
                    [4.0 + (i - 6) as f64 * 1.5, 0.0, 0.0]
                }
            })
            .collect();

        let rings = vec![(vec![0, 1, 2, 3, 4, 5], true)];
        let result = compute_mbh_frequencies(
            &elements,
            &positions,
            &rings,
            &harmonic_energy,
            &MbhConfig::default(),
        );

        assert_eq!(result.n_blocks, 1);
        assert_eq!(result.n_flexible, 3);
        // 6 DOF for ring + 9 DOF for 3 flexible atoms = 15
        assert_eq!(result.n_dof_reduced, 15);
        // Full would be 27
        assert_eq!(result.n_dof_full, 27);
        assert!(
            result.speedup > 1.0,
            "Should show speedup: {}",
            result.speedup
        );
    }

    #[test]
    fn test_mbh_frequencies_finite() {
        let elements = vec![6u8; 6];
        let positions: Vec<[f64; 3]> = (0..6)
            .map(|i| {
                let a = i as f64 * std::f64::consts::PI / 3.0;
                [1.4 * a.cos(), 1.4 * a.sin(), 0.0]
            })
            .collect();

        let rings = vec![(vec![0, 1, 2, 3, 4, 5], true)];
        let result = compute_mbh_frequencies(
            &elements,
            &positions,
            &rings,
            &harmonic_energy,
            &MbhConfig::default(),
        );

        for &f in &result.frequencies {
            assert!(f.is_finite(), "Frequency should be finite: {}", f);
        }
    }
}
