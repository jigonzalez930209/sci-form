//! Intrinsic Reaction Coordinate (IRC).
//!
//! Follows the minimum energy path from a transition state toward
//! reactants and products using mass-weighted steepest descent.

/// IRC result for one direction (forward or reverse).
#[derive(Debug, Clone)]
pub struct IrcPathSegment {
    /// Sequence of coordinate frames along the IRC (each a flat `3N` array in
    /// **Å**).
    pub frames: Vec<Vec<f64>>,
    /// Energies at each frame, always in **kcal/mol** (every NEB backend of
    /// this crate normalises its energy to kcal/mol).
    pub energies: Vec<f64>,
    /// Arc-length along the path (mass-weighted, in **amu^(1/2)·Å**).
    pub arc_lengths: Vec<f64>,
    /// Whether the path converged to a minimum.
    pub converged: bool,
}

/// Full IRC result (forward + reverse).
#[derive(Debug, Clone)]
pub struct IrcResult {
    /// Forward path (TS → products).
    pub forward: IrcPathSegment,
    /// Reverse path (TS → reactants).
    pub reverse: IrcPathSegment,
}

/// IRC configuration.
pub struct IrcConfig {
    /// Step size in mass-weighted coordinates (amu^(1/2) Å).
    pub step_size: f64,
    /// Maximum number of steps per direction.
    pub max_steps: usize,
    /// Convergence threshold on gradient norm, in **kcal/(mol·Å)**.
    pub grad_threshold: f64,
    /// NEB backend for energy/gradient evaluation.
    pub method: String,
}

impl Default for IrcConfig {
    fn default() -> Self {
        Self {
            step_size: 0.05,
            max_steps: 100,
            grad_threshold: 0.005,
            method: "uff".into(),
        }
    }
}

/// Compute IRC from a transition state in both directions.
///
/// Uses the numerical Hessian at the TS to determine the imaginary-frequency
/// mode, then follows steepest descent in mass-weighted coordinates.
///
/// # Errors
///
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - The error of [`crate::dynamics::NebBackend::from_method`] when
///   `config.method` names an unknown energy backend.
/// - Any error raised by the energy/gradient backend while the Hessian or the
///   descent steps are evaluated.
pub fn compute_irc(
    smiles: &str,
    elements: &[u8],
    ts_coords: &[f64],
    config: &IrcConfig,
) -> Result<IrcResult, String> {
    let _n_xyz = ts_coords.len();
    let mol = crate::graph::Molecule::from_smiles_all(smiles)?;
    let backend = crate::dynamics::NebBackend::from_method(&config.method)?;

    // 1. Compute numerical Hessian at the TS
    let ts_mode = compute_ts_mode(backend, smiles, elements, &mol, ts_coords)?;

    // 2. Follow IRC in the forward direction (+ mode displacement)
    let forward = follow_irc_direction(
        backend, smiles, elements, &mol, ts_coords, &ts_mode, 1.0, config,
    )?;

    // 3. Follow IRC in the reverse direction (– mode displacement)
    let reverse = follow_irc_direction(
        backend, smiles, elements, &mol, ts_coords, &ts_mode, -1.0, config,
    )?;

    Ok(IrcResult { forward, reverse })
}

/// Compute the transition-state mode (imaginary frequency eigenvector).
///
/// Uses a numerical Hessian (central finite differences) and finds the
/// eigenvector corresponding to the lowest (most negative) eigenvalue.
fn compute_ts_mode(
    backend: crate::dynamics::NebBackend,
    smiles: &str,
    elements: &[u8],
    mol: &crate::graph::Molecule,
    coords: &[f64],
) -> Result<Vec<f64>, String> {
    let n = coords.len();
    let h = 0.005; // finite difference step (Å)

    // Compute Hessian rows using central differences — each displacement is independent
    let eval_row = |i: usize| -> Result<Vec<f64>, String> {
        let mut x_plus = coords.to_vec();
        x_plus[i] += h;
        let mut g_plus = vec![0.0f64; n];
        crate::dynamics::neb_energy_and_gradient(
            backend,
            smiles,
            elements,
            mol,
            &x_plus,
            &mut g_plus,
        )?;

        let mut x_minus = coords.to_vec();
        x_minus[i] -= h;
        let mut g_minus = vec![0.0f64; n];
        crate::dynamics::neb_energy_and_gradient(
            backend,
            smiles,
            elements,
            mol,
            &x_minus,
            &mut g_minus,
        )?;

        Ok((0..n)
            .map(|j| (g_plus[j] - g_minus[j]) / (2.0 * h))
            .collect())
    };

    #[cfg(feature = "parallel")]
    let hessian_rows: Vec<Result<Vec<f64>, String>> = {
        use rayon::prelude::*;
        (0..n).into_par_iter().map(eval_row).collect()
    };
    #[cfg(not(feature = "parallel"))]
    let hessian_rows: Vec<Result<Vec<f64>, String>> = (0..n).map(eval_row).collect();

    let mut hessian = vec![0.0f64; n * n];
    for (i, row_result) in hessian_rows.into_iter().enumerate() {
        let row = row_result?;
        for j in 0..n {
            hessian[i * n + j] = row[j];
        }
    }

    let masses = atomic_masses(elements);
    lowest_mass_weighted_eigenvector(&hessian, &masses)
}

/// Symmetrize, mass-weight, and find the eigenvector corresponding to the
/// lowest (most negative) eigenvalue of `hessian` (`n × n` row-major).
fn lowest_mass_weighted_eigenvector(hessian: &[f64], masses: &[f64]) -> Result<Vec<f64>, String> {
    let n = 3 * masses.len();
    if hessian.len() != n * n || n == 0 {
        return Err(format!(
            "Hessian size {} does not match 3 * {} masses",
            hessian.len(),
            masses.len()
        ));
    }

    let mut h_mw = vec![0.0f64; n * n];
    for i in 0..n {
        let mi = masses[i / 3].sqrt();
        for j in i..n {
            let mj = masses[j / 3].sqrt();
            let avg = 0.5 * (hessian[i * n + j] + hessian[j * n + i]) / (mi * mj);
            h_mw[i * n + j] = avg;
            h_mw[j * n + i] = avg;
        }
    }

    let mat = nalgebra::DMatrix::from_row_slice(n, n, &h_mw);
    let eigen = nalgebra::SymmetricEigen::new(mat);

    let (min_idx, _) = eigen
        .eigenvalues
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| a.total_cmp(b))
        .ok_or_else(|| "empty Hessian eigensystem".to_string())?;

    let mut v: Vec<f64> = (0..n)
        .map(|i| eigen.eigenvectors[(i, min_idx)] / masses[i / 3].sqrt())
        .collect();
    normalise(&mut v);
    Ok(v)
}

/// Follow IRC in one direction using mass-weighted steepest descent.
fn follow_irc_direction(
    backend: crate::dynamics::NebBackend,
    smiles: &str,
    elements: &[u8],
    mol: &crate::graph::Molecule,
    ts_coords: &[f64],
    mode: &[f64],
    sign: f64,
    config: &IrcConfig,
) -> Result<IrcPathSegment, String> {
    let n = ts_coords.len();
    let masses = atomic_masses(elements);

    // Initial displacement along the TS mode
    let mut x: Vec<f64> = ts_coords
        .iter()
        .enumerate()
        .map(|(i, &c)| c + sign * config.step_size * mode[i])
        .collect();

    let mut frames = vec![ts_coords.to_vec(), x.clone()];
    let mut energies = Vec::new();
    let mut arc_lengths = vec![0.0];
    let mut total_arc = 0.0f64;

    // Get TS energy
    let e_ts = crate::dynamics::neb_energy_kcal(backend, smiles, elements, mol, ts_coords)?;
    energies.push(e_ts);

    // Get first displaced frame energy
    let mut grad = vec![0.0f64; n];
    let e0 =
        crate::dynamics::neb_energy_and_gradient(backend, smiles, elements, mol, &x, &mut grad)?;
    energies.push(e0);

    // Compute initial arc length
    let ds: f64 = (0..n)
        .map(|i| {
            let dx = x[i] - ts_coords[i];
            masses[i / 3] * dx * dx
        })
        .sum::<f64>()
        .sqrt();
    total_arc += ds;
    arc_lengths.push(total_arc);

    let mut converged = false;

    // `grad` always belongs to the current `x`, and every stored energy to the
    // frame stored with it.
    for _ in 0..config.max_steps {
        // Mass-weighted gradient norm
        let mw_gnorm: f64 = grad
            .iter()
            .enumerate()
            .map(|(i, &g)| g * g / masses[i / 3])
            .sum::<f64>()
            .sqrt();

        if mw_gnorm < config.grad_threshold {
            converged = true;
            break;
        }

        // Steepest descent step in mass-weighted coordinates
        let mut x_new = vec![0.0f64; n];
        for i in 0..n {
            x_new[i] = x[i] - config.step_size * grad[i] / (masses[i / 3] * mw_gnorm);
        }

        // Check for NaN
        if !x_new.iter().all(|v| v.is_finite()) {
            break;
        }

        let ds: f64 = (0..n)
            .map(|i| {
                let dx = x_new[i] - x[i];
                masses[i / 3] * dx * dx
            })
            .sum::<f64>()
            .sqrt();
        total_arc += ds;

        x = x_new;
        let energy = crate::dynamics::neb_energy_and_gradient(
            backend, smiles, elements, mol, &x, &mut grad,
        )?;
        frames.push(x.clone());
        energies.push(energy);
        arc_lengths.push(total_arc);

        // Check if energy is rising (we passed through the minimum)
        if energies.len() >= 3 {
            let last = energies.len() - 1;
            if energies[last] > energies[last - 1] && energies[last - 1] > energies[last - 2] {
                converged = true;
                break;
            }
        }
    }

    Ok(IrcPathSegment {
        frames,
        energies,
        arc_lengths,
        converged,
    })
}

fn normalise(v: &mut [f64]) {
    let len: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
    if len > 1e-14 {
        for x in v.iter_mut() {
            *x /= len;
        }
    }
}

fn atomic_masses(elements: &[u8]) -> Vec<f64> {
    elements
        .iter()
        .map(|&z| match z {
            1 => 1.008,
            6 => 12.011,
            7 => 14.007,
            8 => 15.999,
            9 => 18.998,
            15 => 30.974,
            16 => 32.06,
            17 => 35.45,
            35 => 79.904,
            53 => 126.904,
            _ => z as f64 * 2.0, // rough estimate
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn orthonormal_basis_6x6() -> nalgebra::DMatrix<f64> {
        let mut raw = nalgebra::DMatrix::<f64>::zeros(6, 6);
        for i in 0..6 {
            for j in 0..6 {
                raw[(i, j)] = ((i as f64 + 1.0) * (j as f64 + 1.37)).sin();
            }
        }
        let qr = raw.qr();
        qr.q()
    }

    #[test]
    fn lowest_ts_mode_recovers_negative_eigenvalue_not_largest_positive() {
        let q = orthonormal_basis_6x6();
        let eigenvalues = [-2.0, 10.0, 50.0, 200.0, 500.0, 1000.0];

        // Uniform masses: H_mw == H, so the TS mode is column 0 of Q.
        let mut h_uniform = vec![0.0; 36];
        for i in 0..6 {
            for j in 0..6 {
                let mut val = 0.0;
                for k in 0..6 {
                    val += q[(i, k)] * eigenvalues[k] * q[(j, k)];
                }
                h_uniform[i * 6 + j] = val;
            }
        }
        let mode_u = lowest_mass_weighted_eigenvector(&h_uniform, &[1.0, 1.0]).unwrap();
        let dot_u: f64 = (0..6).map(|i| mode_u[i] * q[(i, 0)]).sum::<f64>().abs();
        assert!(dot_u > 1.0 - 1e-10, "expected -2.0 mode, got dot={dot_u}");

        // Non-uniform masses: H_ij = sqrt(m_i) * H_mw_ij * sqrt(m_j), so
        // un-mass-weighted mode is proportional to M^(-1/2) * q_0.
        let masses: [f64; 2] = [1.008, 15.999];
        let mut h_nonunif = vec![0.0; 36];
        for i in 0..6 {
            let mi = masses[i / 3].sqrt();
            for j in 0..6 {
                let mj = masses[j / 3].sqrt();
                h_nonunif[i * 6 + j] = mi * h_uniform[i * 6 + j] * mj;
            }
        }
        let mode_nu = lowest_mass_weighted_eigenvector(&h_nonunif, &masses).unwrap();
        let mut expected: Vec<f64> = (0..6).map(|i| q[(i, 0)] / masses[i / 3].sqrt()).collect();
        normalise(&mut expected);
        let dot_nu: f64 = (0..6).map(|i| mode_nu[i] * expected[i]).sum::<f64>().abs();
        assert!(
            dot_nu > 1.0 - 1e-10,
            "expected mass-weighted -2.0 mode, got dot={dot_nu}"
        );
    }
}
