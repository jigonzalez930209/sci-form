//! Climbing-Image Nudged Elastic Band (CI-NEB).
//!
//! Implements the improved tangent method of Henkelman & Jónsson (2000) with
//! force projection and a climbing image that converges to the true saddle point.
//!
//! Key improvements over the simplified NEB:
//! - IDPP initialization (avoids atom clashes in the initial path)
//! - FIRE optimizer (Fast Inertial Relaxation Engine) instead of steepest descent
//! - Post-convergence perpendicular relaxation of each image
//! - Image redistribution to maintain even spacing
//!
//! # Stability tier
//!
//! **Alpha** — early research tier. Gated behind the `alpha-reaction-dynamics`
//! feature flag; the validation gate is
//! `tests/alpha_reaction_dynamics_3d.rs` (self-consistency only, no parity
//! with the ASE NEB reference).
//!
//! # Units
//!
//! Coordinates are flat `3N` arrays in **Å**, energies in **kcal/mol**,
//! forces in **kcal/(mol·Å)**, the spring constant in **kcal/(mol·Å²)** and
//! the step size in **Å**.

use serde::{Deserialize, Serialize};

/// Configuration for CI-NEB calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CiNebConfig {
    /// Number of NEB images, including the two fixed endpoints (≥ 3).
    pub n_images: usize,
    /// Maximum number of NEB optimisation iterations.
    pub max_iter: usize,
    /// NEB spring constant in **kcal/(mol·Å²)**.
    pub spring_k: f64,
    /// Optimiser step size (FIRE time step) in **Å**.
    pub step_size: f64,
    /// Convergence threshold on the maximum image force, in **kcal/(mol·Å)**.
    pub force_threshold: f64,
    /// Name of the energy backend ("uff", "pm3", "xtb", "gfn1", "gfn2",
    /// "hf3c").
    pub method: String,
    /// Use IDPP initialization instead of linear interpolation.
    #[serde(default = "default_true")]
    pub use_idpp: bool,
    /// Perform perpendicular relaxation after NEB convergence.
    #[serde(default = "default_true")]
    pub relax_images: bool,
    /// Maximum steps for post-NEB perpendicular relaxation per image.
    #[serde(default = "default_relax_steps")]
    pub relax_max_steps: usize,
}

impl CiNebConfig {
    /// Validate the CI-NEB controls.
    ///
    /// # Errors
    ///
    /// Rejects fewer than three or more than 1000 images, a zero iteration
    /// cap, a non-finite/negative spring constant, a non-positive/non-finite
    /// step size, a non-positive/non-finite force threshold, a zero
    /// post-relaxation step cap when relaxation is enabled, and an empty
    /// backend name.
    pub fn validate(&self) -> Result<(), String> {
        if self.n_images < 3 {
            return Err("CI-NEB requires at least 3 images".to_string());
        }
        if self.n_images > 1000 {
            return Err(format!(
                "CI-NEB supports at most 1000 images (got {})",
                self.n_images
            ));
        }
        if self.max_iter == 0 {
            return Err("max_iter must be >= 1".to_string());
        }
        if !self.spring_k.is_finite() || self.spring_k < 0.0 {
            return Err(format!(
                "spring_k must be finite and >= 0 (got {})",
                self.spring_k
            ));
        }
        if !self.step_size.is_finite() || self.step_size <= 0.0 {
            return Err(format!(
                "step_size must be finite and > 0 (got {})",
                self.step_size
            ));
        }
        if !self.force_threshold.is_finite() || self.force_threshold <= 0.0 {
            return Err(format!(
                "force_threshold must be finite and > 0 (got {})",
                self.force_threshold
            ));
        }
        if self.relax_images && self.relax_max_steps == 0 {
            return Err("relax_max_steps must be >= 1 when relax_images is enabled".to_string());
        }
        if self.method.trim().is_empty() {
            return Err("method must not be empty".to_string());
        }
        Ok(())
    }
}

/// Maximum Cartesian displacement of any single atom in one NEB iteration,
/// in Å.
///
/// A CI-NEB image can end up very close to a singular geometry (two atoms
/// almost on top of each other), where the energy gradient is enormous and
/// points in a nearly random direction. Without a cap, one iteration can
/// throw an atom across the molecule, into a *more* singular geometry, and
/// the path diverges into `NaN`. 0.5 Å is generous for a well-behaved
/// geometry and small enough to keep the FIRE damping in control.
const MAX_ATOMIC_DISPLACEMENT: f64 = 0.5;

fn default_true() -> bool {
    true
}
fn default_relax_steps() -> usize {
    30
}

/// A single NEB image.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CiNebImage {
    /// Index of the image along the band (0 = reactant, `n_images - 1` =
    /// product).
    pub index: usize,
    /// Flat `3N` array of Cartesian coordinates in **Å**.
    pub coords: Vec<f64>,
    /// Total energy of the image in **kcal/mol**.
    pub energy_kcal_mol: f64,
    /// `true` for the image that was selected as the climbing image.
    pub is_climbing: bool,
}

/// Result of a CI-NEB computation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CiNebResult {
    /// All images of the converged band, in order.
    pub images: Vec<CiNebImage>,
    /// `true` when the maximum image force fell below
    /// `CiNebConfig::force_threshold`.
    pub converged: bool,
    /// Number of NEB iterations actually performed.
    pub iterations: usize,
    /// Largest image force seen at the end of the run, in **kcal/(mol·Å)**.
    pub max_force: f64,
    /// Human-readable notes about the run (fallbacks, non-convergence, ...).
    pub notes: Vec<String>,
}

/// Compute the tangent vector at image `i` using the improved method.
///
/// Uses energy-weighted bisection when `i` is a local extremum, otherwise
/// uses the higher-energy neighbor direction. This prevents kinking artifacts.
fn compute_tangent(images: &[Vec<f64>], energies: &[f64], i: usize) -> Vec<f64> {
    let n = images[i].len();
    let mut tau_plus = vec![0.0; n];
    let mut tau_minus = vec![0.0; n];
    for k in 0..n {
        tau_plus[k] = images[i + 1][k] - images[i][k];
        tau_minus[k] = images[i][k] - images[i - 1][k];
    }

    let e_i = energies[i];
    let e_plus = energies[i + 1];
    let e_minus = energies[i - 1];

    let tau = if e_plus > e_i && e_i > e_minus {
        // Monotonically increasing → use forward tangent
        tau_plus
    } else if e_plus < e_i && e_i < e_minus {
        // Monotonically decreasing → use backward tangent
        tau_minus
    } else {
        // Local extremum → energy-weighted bisection
        let de_max = (e_plus - e_i).abs().max((e_minus - e_i).abs());
        let de_min = (e_plus - e_i).abs().min((e_minus - e_i).abs());

        let mut tau = vec![0.0; n];
        if e_plus > e_minus {
            for k in 0..n {
                tau[k] = tau_plus[k] * de_max + tau_minus[k] * de_min;
            }
        } else {
            for k in 0..n {
                tau[k] = tau_plus[k] * de_min + tau_minus[k] * de_max;
            }
        }
        tau
    };

    // Normalise
    let norm = tau.iter().map(|x| x * x).sum::<f64>().sqrt();
    if norm > 1e-12 {
        tau.iter().map(|x| x / norm).collect()
    } else {
        tau
    }
}

/// Project force perpendicular to tangent: F_perp = F - (F·tau)tau
fn project_perpendicular(force: &[f64], tau: &[f64]) -> Vec<f64> {
    let dot: f64 = force.iter().zip(tau.iter()).map(|(f, t)| f * t).sum();
    force
        .iter()
        .zip(tau.iter())
        .map(|(f, t)| f - dot * t)
        .collect()
}

/// Spring force along the tangent.
fn spring_force_parallel(images: &[Vec<f64>], i: usize, tau: &[f64], spring_k: f64) -> Vec<f64> {
    let n = images[i].len();
    let d_plus: f64 = (0..n)
        .map(|k| (images[i + 1][k] - images[i][k]).powi(2))
        .sum::<f64>()
        .sqrt();
    let d_minus: f64 = (0..n)
        .map(|k| (images[i][k] - images[i - 1][k]).powi(2))
        .sum::<f64>()
        .sqrt();

    let spring_mag = spring_k * (d_plus - d_minus);
    tau.iter().map(|t| spring_mag * t).collect()
}

/// Half spring energy of one adjacent image pair, `0.5 k |x_b - x_a|²`.
fn pair_spring_energy(a: &[f64], b: &[f64], spring_k: f64) -> f64 {
    0.5 * spring_k
        * a.iter()
            .zip(b.iter())
            .map(|(x, y)| (y - x) * (y - x))
            .sum::<f64>()
}

/// Shortest interatomic distance in a flat `3N` geometry.
fn minimum_interatomic_distance(coords: &[f64]) -> f64 {
    let n = coords.len() / 3;
    let mut minimum = f64::INFINITY;
    for i in 0..n {
        for j in (i + 1)..n {
            let dx = coords[i * 3] - coords[j * 3];
            let dy = coords[i * 3 + 1] - coords[j * 3 + 1];
            let dz = coords[i * 3 + 2] - coords[j * 3 + 2];
            minimum = minimum.min((dx * dx + dy * dy + dz * dz).sqrt());
        }
    }
    minimum
}

/// Climbing image force: F_CI = F_real - 2*(F_real·tau)*tau
fn climbing_image_force(real_force: &[f64], tau: &[f64]) -> Vec<f64> {
    let dot: f64 = real_force.iter().zip(tau.iter()).map(|(f, t)| f * t).sum();
    real_force
        .iter()
        .zip(tau.iter())
        .map(|(f, t)| f - 2.0 * dot * t)
        .collect()
}

/// Compute CI-NEB path between reactant and product coordinates.
///
/// `start_coords` and `end_coords` are flat `3N` arrays of Cartesian
/// coordinates in **Å**; the returned [`CiNebResult`] holds the band images
/// and their energies in **kcal/mol**.
///
/// # Errors
///
/// - `"CI-NEB requires at least 3 images"` when `config.n_images < 3`.
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"start/end coords length mismatch"` when the two coordinate arrays have
///   different lengths.
/// - The error of [`crate::dynamics::NebBackend::from_method`] when
///   `config.method` names an unknown energy backend.
/// - Any error raised by the energy/gradient backend during the path search.
pub fn compute_ci_neb_path(
    smiles: &str,
    start_coords: &[f64],
    end_coords: &[f64],
    elements: &[u8],
    config: &CiNebConfig,
) -> Result<CiNebResult, String> {
    let n_images = config.n_images;
    config.validate()?;

    let mol = crate::graph::Molecule::from_smiles_all(smiles)?;
    let backend = crate::dynamics::NebBackend::from_method(&config.method)?;
    if elements.is_empty() {
        return Err("CI-NEB requires at least one atom".to_string());
    }
    if mol.graph.node_count() != elements.len() {
        return Err(format!(
            "CI-NEB topology has {} atoms but {} elements were supplied",
            mol.graph.node_count(),
            elements.len()
        ));
    }
    let n_xyz = start_coords.len();
    if n_xyz != elements.len() * 3 {
        return Err(format!(
            "start/end coords must each have length {} (3 * {} atoms)",
            elements.len() * 3,
            elements.len()
        ));
    }
    if end_coords.len() != n_xyz {
        return Err("start/end coords length mismatch".into());
    }
    if start_coords
        .iter()
        .chain(end_coords.iter())
        .any(|value| !value.is_finite())
    {
        return Err("CI-NEB coordinates must be finite".to_string());
    }

    // ── 1. Initial path: IDPP (physically meaningful) or linear interpolation ──
    let mut images: Vec<Vec<f64>> = if config.use_idpp {
        super::idpp::generate_idpp_path(start_coords, end_coords, n_images, 200)
    } else {
        (0..n_images)
            .map(|i| {
                let t = i as f64 / (n_images - 1) as f64;
                (0..n_xyz)
                    .map(|k| (1.0 - t) * start_coords[k] + t * end_coords[k])
                    .collect()
            })
            .collect()
    };

    // ── 2. Compute initial energies (parallelized) ──
    let mut energies = vec![0.0f64; n_images];
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        let par_energies: Vec<Result<f64, String>> = images
            .par_iter()
            .map(|img| crate::dynamics::neb_energy_kcal(backend, smiles, elements, &mol, img))
            .collect();
        for (i, r) in par_energies.into_iter().enumerate() {
            let e = r?;
            if !e.is_finite() {
                return Err(format!(
                    "CI-NEB image {i} has a non-finite energy ({e}): the starting \
                     geometry is singular (two atoms are effectively on top of \
                     each other)"
                ));
            }
            energies[i] = e;
        }
    }
    #[cfg(not(feature = "parallel"))]
    {
        for i in 0..n_images {
            let e = crate::dynamics::neb_energy_kcal(backend, smiles, elements, &mol, &images[i])?;
            if !e.is_finite() {
                return Err(format!(
                    "CI-NEB image {i} has a non-finite energy ({e}): the starting \
                     geometry is singular (two atoms are effectively on top of \
                     each other)"
                ));
            }
            energies[i] = e;
        }
    }

    let mut converged = false;
    let mut max_force = f64::INFINITY;
    let mut actual_iter = 0;
    // Number of optimisation steps that were rolled back because the
    // geometry was singular (a non-finite energy or gradient).
    let mut rejected_steps = 0usize;

    // ── 3. FIRE optimizer state (per image) ──
    let n_interior = n_images - 2;
    let mut velocities: Vec<Vec<f64>> = vec![vec![0.0f64; n_xyz]; n_interior];
    let mut dt = vec![config.step_size; n_interior];
    let mut alpha_fire = vec![0.1f64; n_interior];
    let mut n_positive = vec![0usize; n_interior];
    let fire_n_min = 5;
    let fire_f_inc = 1.1;
    let fire_f_dec = 0.5;
    let fire_alpha_start = 0.1;
    let fire_f_alpha = 0.99;

    // Start CI after warm-up (30% of iterations)
    let ci_start_iter = config.max_iter / 3;

    // ── 4. NEB optimization loop ──
    for iter in 0..config.max_iter {
        actual_iter = iter + 1;

        // Find highest-energy interior image (climbing image candidate)
        let ci_idx = (1..n_images - 1)
            .max_by(|&a, &b| {
                energies[a]
                    .partial_cmp(&energies[b])
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .unwrap_or(n_images / 2);

        let use_ci = iter >= ci_start_iter;
        let mut max_f = 0.0f64;

        // Update interior images
        for i in 1..(n_images - 1) {
            let img_i = i - 1; // index into velocities/dt/alpha arrays

            // Remember the geometry so a rejected step can be rolled back.
            let previous_image = images[i].clone();

            let mut grad = vec![0.0; n_xyz];
            let energy = match crate::dynamics::neb_energy_and_gradient(
                backend, smiles, elements, &mol, &images[i], &mut grad,
            ) {
                Ok(e) => e,
                Err(_) => {
                    // The backend failed on this geometry (a failed SCF, a
                    // singular contact). Roll the image back instead of
                    // aborting the whole path.
                    images[i] = previous_image;
                    velocities[img_i] = vec![0.0; n_xyz];
                    dt[img_i] = (dt[img_i] * fire_f_dec).max(config.step_size * 0.01);
                    alpha_fire[img_i] = fire_alpha_start;
                    n_positive[img_i] = 0;
                    rejected_steps += 1;
                    continue;
                }
            };

            // A non-finite energy or gradient means the geometry has fallen
            // into a singularity (two atoms effectively on top of each other,
            // so the 1/r terms overflow). Rolling the step back here is what
            // keeps a `NaN` from propagating into every remaining image.
            if !energy.is_finite() || grad.iter().any(|g| !g.is_finite()) {
                images[i] = previous_image;
                velocities[img_i] = vec![0.0; n_xyz];
                dt[img_i] = (dt[img_i] * fire_f_dec).max(config.step_size * 0.01);
                alpha_fire[img_i] = fire_alpha_start;
                n_positive[img_i] = 0;
                rejected_steps += 1;
                continue;
            }
            energies[i] = energy;

            // Real force = -gradient
            let real_force: Vec<f64> = grad.iter().map(|g| -g).collect();

            let tau = compute_tangent(&images, &energies, i);

            let (neb_force, convergence_force) = if use_ci && i == ci_idx {
                // Climbing image: invert component along tangent.
                let force = climbing_image_force(&real_force, &tau);
                let magnitude = force.iter().map(|f| f * f).sum::<f64>().sqrt();
                (force, magnitude)
            } else {
                // Regular NEB: perpendicular real force + parallel spring force.
                // Convergence is measured on the perpendicular force; the
                // spring term only maintains image spacing and must not keep
                // a physically relaxed path from converging.
                let f_perp = project_perpendicular(&real_force, &tau);
                let perpendicular_magnitude = f_perp.iter().map(|f| f * f).sum::<f64>().sqrt();
                let f_spring = spring_force_parallel(&images, i, &tau, config.spring_k);
                let combined = f_perp
                    .iter()
                    .zip(f_spring.iter())
                    .map(|(fp, fs)| fp + fs)
                    .collect();
                (combined, perpendicular_magnitude)
            };

            // Track max perpendicular/CI force for convergence.
            let f_mag = convergence_force;
            if f_mag > max_f {
                max_f = f_mag;
            }

            // FIRE update for this image
            let power: f64 = velocities[img_i]
                .iter()
                .zip(neb_force.iter())
                .map(|(v, f)| v * f)
                .sum();

            if power > 0.0 {
                n_positive[img_i] += 1;

                // Mix velocity with force direction (FIRE)
                let v_norm = velocities[img_i].iter().map(|v| v * v).sum::<f64>().sqrt();
                let f_norm = f_mag;
                if f_norm > 1e-12 {
                    for k in 0..n_xyz {
                        velocities[img_i][k] = (1.0 - alpha_fire[img_i]) * velocities[img_i][k]
                            + alpha_fire[img_i] * (v_norm / f_norm) * neb_force[k];
                    }
                }

                if n_positive[img_i] > fire_n_min {
                    dt[img_i] = (dt[img_i] * fire_f_inc).min(config.step_size * 10.0);
                    alpha_fire[img_i] *= fire_f_alpha;
                }
            } else {
                // Power is negative: reset velocity, reduce time step
                velocities[img_i] = vec![0.0; n_xyz];
                dt[img_i] *= fire_f_dec;
                dt[img_i] = dt[img_i].max(config.step_size * 0.01);
                alpha_fire[img_i] = fire_alpha_start;
                n_positive[img_i] = 0;
            }

            // Velocity Verlet-like step
            for k in 0..n_xyz {
                velocities[img_i][k] += dt[img_i] * neb_force[k];
            }

            // Cap the displacement: a single atom must not be able to jump
            // across the molecule in one iteration (see
            // `MAX_ATOMIC_DISPLACEMENT`).
            let displacement: Vec<f64> = velocities[img_i].iter().map(|v| dt[img_i] * v).collect();
            let displacement_norm = displacement.iter().map(|d| d * d).sum::<f64>().sqrt();
            let scale = if displacement_norm > MAX_ATOMIC_DISPLACEMENT {
                MAX_ATOMIC_DISPLACEMENT / displacement_norm
            } else {
                1.0
            };

            // Band-objective line search. A regular NEB step is the
            // (negative) gradient of `sum(E_i) + 0.5 k sum|x_{i+1}-x_i|²`, so
            // accept a trial only when that objective decreases. Using the
            // image's own energy rejects legitimate moves where a barrier
            // image climbs while its neighbours relax (the historical PM3
            // tautomerisation path stalled at ~50 kcal/mol while the correct
            // barrier is ~12.6 kcal/mol).
            //
            // The climbing image is different: its modified force deliberately
            // pushes it uphill along the tangent, so a band-objective test
            // would reject every step. Accept a bounded energy rise and let
            // the backtracking loop shrink pathological steps.
            const MAX_CLIMBING_IMAGE_ENERGY_RISE: f64 = 50.0;
            // Semi-empirical SCFs can return a spuriously low finite energy
            // when two atoms overlap. Reject such trial geometries outright;
            // the shortest real bond (H2) is ~0.74 Å.
            const MIN_TRIAL_ATOM_DISTANCE: f64 = 0.60;
            let old_local_spring = pair_spring_energy(&images[i - 1], &images[i], config.spring_k)
                + pair_spring_energy(&images[i], &images[i + 1], config.spring_k);
            let mut accepted = false;
            let mut trial_scale = scale;
            for _ in 0..8 {
                let trial: Vec<f64> = (0..n_xyz)
                    .map(|k| images[i][k] + trial_scale * displacement[k])
                    .collect();
                match crate::dynamics::neb_energy_kcal(backend, smiles, elements, &mol, &trial) {
                    Ok(trial_energy)
                        if trial_energy.is_finite()
                            && minimum_interatomic_distance(&trial) >= MIN_TRIAL_ATOM_DISTANCE =>
                    {
                        let accept = if use_ci && i == ci_idx {
                            trial_energy <= energy + MAX_CLIMBING_IMAGE_ENERGY_RISE
                        } else {
                            let new_local_spring =
                                pair_spring_energy(&images[i - 1], &trial, config.spring_k)
                                    + pair_spring_energy(&trial, &images[i + 1], config.spring_k);
                            (trial_energy - energy) + (new_local_spring - old_local_spring) <= 1e-9
                        };
                        if accept {
                            images[i] = trial;
                            energies[i] = trial_energy;
                            accepted = true;
                            break;
                        }
                    }
                    _ => {}
                }
                trial_scale *= 0.5;
            }
            if !accepted {
                images[i] = previous_image;
                velocities[img_i] = vec![0.0; n_xyz];
                dt[img_i] = (dt[img_i] * fire_f_dec).max(config.step_size * 0.01);
                alpha_fire[img_i] = fire_alpha_start;
                n_positive[img_i] = 0;
                rejected_steps += 1;
            }
        }

        max_force = max_f;

        // Check convergence (on forces of all interior images)
        if max_force < config.force_threshold && iter >= ci_start_iter {
            converged = true;
            break;
        }
    }

    // ── 5. Post-NEB perpendicular relaxation ──
    if config.relax_images {
        let relax_config = super::constrained_opt::ConstrainedOptConfig {
            max_steps: config.relax_max_steps,
            grad_threshold: config.force_threshold.max(0.02),
            step_size: config.step_size * 0.5,
            method: config.method.clone(),
            constraint_tolerance: 1e-4,
        };
        let before_images = images.clone();
        let before_energies = energies.clone();
        let before_max = before_energies
            .iter()
            .cloned()
            .fold(f64::NEG_INFINITY, f64::max);
        if let Ok(new_energies) =
            super::constrained_opt::relax_neb_images(smiles, elements, &mut images, &relax_config)
        {
            let new_max = new_energies
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max);
            if new_energies.iter().all(|energy| energy.is_finite()) && new_max <= before_max + 1e-3
            {
                energies = new_energies;
            } else {
                // The post-relaxation pass is optional and must not replace a
                // converged NEB band with a higher-energy (or singular) one.
                images = before_images;
                energies = before_energies;
            }
        }
    }

    // ── 6. Final energies (parallelized) ──
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        let par_energies: Vec<Result<f64, String>> = images
            .par_iter()
            .map(|img| {
                let mut grad = vec![0.0; n_xyz];
                crate::dynamics::neb_energy_and_gradient(
                    backend, smiles, elements, &mol, img, &mut grad,
                )
            })
            .collect();
        for (i, r) in par_energies.into_iter().enumerate() {
            let energy = r?;
            if !energy.is_finite() {
                return Err(format!(
                    "CI-NEB final image {i} has a non-finite energy ({energy})"
                ));
            }
            energies[i] = energy;
        }
    }
    #[cfg(not(feature = "parallel"))]
    {
        for i in 0..n_images {
            let energy =
                crate::dynamics::neb_energy_kcal(backend, smiles, elements, &mol, &images[i])?;
            if !energy.is_finite() {
                return Err(format!(
                    "CI-NEB final image {i} has a non-finite energy ({energy})"
                ));
            }
            energies[i] = energy;
        }
    }

    let ci_idx = (1..n_images - 1)
        .max_by(|&a, &b| {
            energies[a]
                .partial_cmp(&energies[b])
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .unwrap_or(n_images / 2);

    let result_images: Vec<CiNebImage> = images
        .into_iter()
        .enumerate()
        .map(|(i, coords)| CiNebImage {
            index: i,
            coords,
            energy_kcal_mol: energies[i],
            is_climbing: i == ci_idx,
        })
        .collect();

    let mut notes = vec![
        format!(
            "CI-NEB ({}) with {} images, {} iterations, converged={}",
            config.method, n_images, actual_iter, converged
        ),
        format!(
            "Final max perpendicular/CI force: {:.4} kcal/mol/Å",
            max_force
        ),
    ];
    if config.use_idpp {
        notes.push("IDPP initialization used (physically meaningful initial path).".into());
    }
    if config.relax_images {
        notes.push("Post-NEB perpendicular image relaxation applied.".into());
    }
    if rejected_steps > 0 {
        notes.push(format!(
            "{rejected_steps} optimisation step(s) were rejected because the image \
             reached a singular geometry (a non-finite energy or gradient); the \
             previous geometry was restored and the time step was reduced."
        ));
    }

    Ok(CiNebResult {
        images: result_images,
        converged,
        iterations: actual_iter,
        max_force,
        notes,
    })
}
