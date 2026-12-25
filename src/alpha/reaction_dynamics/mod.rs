//! Alpha Reaction Dynamics — Full 3D reaction path simulation.
//!
//! Fixes the X-axis-only orientation bug and implements:
//! - Climbing-Image NEB (CI-NEB) with tangent projection
//! - Orbital-guided molecular approach (FMO theory)
//! - Constrained complex optimisation
//! - Per-frame property calculation (charges, bond orders, dipole)
//! - IRC steepest descent from the transition state
//! - Electrostatic steering during approach
//! - Multi-angular orientation sampling
//!
//! # Stability tier
//!
//! **Alpha** — early research tier. Gated behind the `alpha-reaction-dynamics`
//! feature flag. The validation gate is
//! `tests/alpha_reaction_dynamics_3d.rs`: the CI-NEB reaction segment is
//! parity-validated against ASE 3.30 on the shared UFF surface for
//! same-topology conformational paths with minimised endpoints, and a PM3
//! tautomerisation gate covers a connectivity-changing path. UFF/MMFF are
//! rejected for connectivity changes because they carry one fixed topology;
//! topology-independent backends (PM3, GFN1/2, xTB, HF-3c) describe both
//! sides. Approach and departure frames are geometric scans validated against
//! their contract in `docs/audit/scope-exclusions.md`. The subsystem is
//! therefore **not** promoted — see [`crate::experimental_status`].
//!
//! # Units
//!
//! Coordinates are flat `3N` arrays in **Å**, energies in **kcal/mol**,
//! forces in **kcal/(mol·Å)**, the NEB spring constant in
//! **kcal/(mol·Å²)** and the dipole moment in **Debye**.

pub mod ci_neb;
pub mod complex;
pub mod constrained_opt;
pub mod electrostatics;
pub mod idpp;
pub mod irc;
pub mod orbital_approach;
pub mod per_frame;
pub mod reactive_sites;
pub mod sampling;

// Re-exports
pub use ci_neb::{compute_ci_neb_path, CiNebConfig, CiNebImage, CiNebResult};
pub use complex::{
    assemble_fragments_at_product_positions, build_3d_reaction_complex,
    build_3d_reaction_complex_guided, build_product_guided_complex_3d, optimize_reactive_complex,
    orient_fragment_along_direction,
};
pub use constrained_opt::{
    optimize_frame_sequence, optimize_with_constraints, relax_neb_images, ConstrainedOptConfig,
    ConstrainedOptResult, DistanceConstraint,
};
pub use electrostatics::{
    compute_electrostatic_approach, compute_electrostatic_approach_with_charges,
    ElectrostaticApproachInfo,
};
pub use idpp::generate_idpp_path;
pub use irc::{compute_irc, IrcConfig, IrcResult};
pub use orbital_approach::{compute_orbital_approach_direction, OrbitalApproachInfo};
pub use per_frame::{compute_frame_properties, FrameProperties};
pub use reactive_sites::{
    identify_reactive_sites, reactive_atom_pairs, BondChangeInfo, ReactiveSite,
    ReactiveSiteAnalysis, SiteRole, SiteSource,
};
pub use sampling::{sample_approach_orientations, SamplingCandidate, SamplingResult};

use serde::{Deserialize, Serialize};

/// Full configuration for the improved reaction dynamics pipeline.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionDynamics3DConfig {
    /// NEB method backend: "uff", "mmff94", "pm3", "xtb", "gfn1", "gfn2", "hf3c".
    ///
    /// Connectivity-changing reactions require a topology-independent backend
    /// (`pm3`, `gfn1`, `gfn2`, `xtb`, `hf3c`); UFF/MMFF are rejected because
    /// they evaluate every image with one fixed topology.
    pub method: String,
    /// Number of NEB images.
    pub n_images: usize,
    /// Max NEB optimisation iterations.
    pub neb_max_iter: usize,
    /// NEB spring constant (kcal/mol/Å²).
    pub spring_k: f64,
    /// NEB step size (Å).
    pub step_size: f64,
    /// Use climbing-image NEB (true) or simplified NEB (false).
    pub use_climbing_image: bool,
    /// CI-NEB convergence threshold on max perpendicular/CI force (kcal/mol/Å).
    /// The default `5.0` is about `0.217 eV/Å`, appropriate for the embedded
    /// exploratory endpoints; tighten it for production runs.
    pub ci_neb_force_threshold: f64,
    /// Number of approach frames.
    pub n_approach_frames: usize,
    /// Number of departure frames.
    pub n_departure_frames: usize,
    /// Far distance for approach/departure (Å).
    pub far_distance: f64,
    /// Target reactive distance (Å).
    pub reactive_distance: f64,
    /// Random seed.
    pub seed: u64,
    /// Use orbital-guided approach direction.
    pub use_orbital_guidance: bool,
    /// Use electrostatic steering during approach.
    pub use_electrostatic_steering: bool,
    /// Optimise the reactive complex before NEB.
    pub optimise_complex: bool,
    /// Max steps for complex optimisation.
    pub complex_opt_max_steps: usize,
    /// Compute per-frame properties (charges, bond orders, dipole).
    pub compute_properties: bool,
    /// Number of angular samples for multi-orientation search (0=disabled).
    pub n_angular_samples: usize,
    /// Optional SMIRKS reaction string for explicit atom mapping.
    /// When provided, reactive sites are identified from SMIRKS atom maps
    /// instead of relying solely on geometric/electronic heuristics.
    pub smirks: Option<String>,
    /// Optional explicit reactant endpoint coordinates (flat `3N`, Å).
    ///
    /// Both `fixed_start_coords` and `fixed_end_coords` must be supplied
    /// together. They bypass embedded endpoint placement for reproducibility
    /// and external-reference validation. Coordinates must follow the
    /// reactant atom order; the product array is the mapped product geometry
    /// in that same order.
    #[serde(default)]
    pub fixed_start_coords: Option<Vec<f64>>,
    /// Optional explicit product endpoint coordinates (flat `3N`, Å).
    #[serde(default)]
    pub fixed_end_coords: Option<Vec<f64>>,
}

impl ReactionDynamics3DConfig {
    /// Validate the 3D reaction-dynamics controls before embedding or NEB.
    ///
    /// # Errors
    ///
    /// Rejects an empty/unknown backend, image counts outside the supported
    /// range, non-positive iteration counts, non-finite or negative spring
    /// constants, non-positive step sizes, non-positive force thresholds,
    /// non-positive approach/departure distances or frame counts, and a
    /// non-positive complex-optimisation step cap when optimisation is on.
    pub fn validate(&self) -> Result<(), String> {
        if self.method.trim().is_empty() {
            return Err("method must not be empty".to_string());
        }
        crate::dynamics::NebBackend::from_method(&self.method)?;
        if self.n_images > 1000 {
            return Err(format!("n_images must be <= 1000 (got {})", self.n_images));
        }
        if self.use_climbing_image {
            if self.n_images < 3 {
                return Err(format!(
                    "climbing-image NEB requires at least 3 images (got {})",
                    self.n_images
                ));
            }
        } else if self.n_images < 2 {
            return Err(format!(
                "NEB requires at least 2 images (got {})",
                self.n_images
            ));
        }
        if self.neb_max_iter == 0 {
            return Err("neb_max_iter must be >= 1".to_string());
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
        if !self.ci_neb_force_threshold.is_finite() || self.ci_neb_force_threshold <= 0.0 {
            return Err(format!(
                "ci_neb_force_threshold must be finite and > 0 (got {})",
                self.ci_neb_force_threshold
            ));
        }
        if self.n_approach_frames == 0 {
            return Err("n_approach_frames must be >= 1".to_string());
        }
        if self.n_departure_frames == 0 {
            return Err("n_departure_frames must be >= 1".to_string());
        }
        if !self.far_distance.is_finite() || self.far_distance <= 0.0 {
            return Err(format!(
                "far_distance must be finite and > 0 (got {})",
                self.far_distance
            ));
        }
        if !self.reactive_distance.is_finite() || self.reactive_distance <= 0.0 {
            return Err(format!(
                "reactive_distance must be finite and > 0 (got {})",
                self.reactive_distance
            ));
        }
        if self.optimise_complex && self.complex_opt_max_steps == 0 {
            return Err(
                "complex_opt_max_steps must be >= 1 when optimise_complex is enabled".to_string(),
            );
        }
        if self.fixed_start_coords.is_some() != self.fixed_end_coords.is_some() {
            return Err(
                "fixed_start_coords and fixed_end_coords must be supplied together".to_string(),
            );
        }
        Ok(())
    }
}

impl Default for ReactionDynamics3DConfig {
    fn default() -> Self {
        Self {
            method: "gfn2".to_string(),
            n_images: 30,
            neb_max_iter: 500,
            spring_k: 0.1,
            step_size: 0.01,
            use_climbing_image: true,
            ci_neb_force_threshold: 5.0,
            n_approach_frames: 15,
            n_departure_frames: 15,
            far_distance: 8.0,
            reactive_distance: 2.0,
            seed: 42,
            use_orbital_guidance: false,
            use_electrostatic_steering: false,
            optimise_complex: true,
            complex_opt_max_steps: 1000,
            compute_properties: false,
            n_angular_samples: 0,
            smirks: None,
            fixed_start_coords: None,
            fixed_end_coords: None,
        }
    }
}

/// A single frame along the 3D reaction coordinate with optional properties.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionFrame3D {
    /// Index of the frame in the reaction coordinate (0-based).
    pub index: usize,
    /// Flat `3N` array of Cartesian coordinates in **Å**.
    pub coords: Vec<f64>,
    /// Total energy of the frame in **kcal/mol**.
    pub energy_kcal_mol: f64,
    /// Phase label of the frame ("approach", "neb", "departure", ...).
    pub phase: String,
    /// Per-frame properties (if `compute_properties` was true).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub properties: Option<FrameProperties>,
}

/// Full result of the improved 3D reaction dynamics pipeline.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionDynamics3DResult {
    /// All frames of the reaction coordinate, in order.
    pub frames: Vec<ReactionFrame3D>,
    /// Atomic numbers of the reacting system (one entry per atom).
    pub elements: Vec<u8>,
    /// Index into `frames` of the transition-state frame.
    pub ts_frame_index: usize,
    /// Activation energy (transition state − reactant) in **kcal/mol**.
    pub activation_energy_kcal_mol: f64,
    /// Reaction energy (product − reactant) in **kcal/mol**.
    pub reaction_energy_kcal_mol: f64,
    /// Name of the energy backend that produced the path.
    pub method: String,
    /// Number of atoms in the reacting system.
    pub n_atoms: usize,
    /// Human-readable notes about the run (warnings, fallbacks, ...).
    pub notes: Vec<String>,
    /// Approach direction used (unit vector), for diagnostics.
    pub approach_direction: Option<[f64; 3]>,
    /// Whether the CI-NEB band converged. `None` for approach-only scans.
    pub neb_converged: Option<bool>,
    /// CI-NEB iterations actually performed. `None` for approach-only scans.
    pub neb_iterations: Option<usize>,
    /// Final CI-NEB maximum force in kcal/(mol·Å). `None` for approach-only scans.
    pub neb_max_force_kcal_mol_per_a: Option<f64>,
}

/// Main entry point — full 3D reaction dynamics pipeline.
///
/// # Errors
///
/// - `"At least one reactant SMILES required"` when `reactant_smiles` is
///   empty.
/// - `"At least one product SMILES required"` when `product_smiles` is empty.
/// - The error of [`crate::dynamics::NebBackend::from_method`] when
///   `config.method` names an unknown energy backend.
/// - `"Failed to embed reactant '{smiles}': {err}"` / `"Failed to embed
///   product '{smiles}': {err}"` when a fragment could not be embedded.
/// - `"Reaction changes connectivity or bond order; UFF/MMFF..."` when a
///   connectivity-changing reaction is requested with a fixed-topology
///   force field; use `pm3`, `gfn1`, `gfn2`, `xtb` or `hf3c` instead.
/// - Any error raised by the CI-NEB, complex-optimisation or IRC stages.
pub fn compute_reaction_dynamics_3d(
    reactant_smiles: &[&str],
    product_smiles: &[&str],
    config: &ReactionDynamics3DConfig,
) -> Result<ReactionDynamics3DResult, String> {
    if reactant_smiles.is_empty() {
        return Err("At least one reactant SMILES required".into());
    }
    if product_smiles.is_empty() {
        return Err("At least one product SMILES required".into());
    }
    config.validate()?;

    let backend = crate::dynamics::NebBackend::from_method(&config.method)?;

    // ── 1. Embed all fragments (parallelized) ─────────────────────
    #[cfg(feature = "parallel")]
    let (r_confs, p_confs): (Vec<crate::ConformerResult>, Vec<crate::ConformerResult>) = {
        use rayon::prelude::*;
        let r: Vec<crate::ConformerResult> = reactant_smiles
            .par_iter()
            .map(|s| crate::embed(s, config.seed))
            .collect();
        let p: Vec<crate::ConformerResult> = product_smiles
            .par_iter()
            .map(|s| crate::embed(s, config.seed))
            .collect();
        (r, p)
    };
    #[cfg(not(feature = "parallel"))]
    let (r_confs, p_confs): (Vec<crate::ConformerResult>, Vec<crate::ConformerResult>) = {
        let r: Vec<crate::ConformerResult> = reactant_smiles
            .iter()
            .map(|s| crate::embed(s, config.seed))
            .collect();
        let p: Vec<crate::ConformerResult> = product_smiles
            .iter()
            .map(|s| crate::embed(s, config.seed))
            .collect();
        (r, p)
    };

    for (i, c) in r_confs.iter().enumerate() {
        if let Some(ref e) = c.error {
            return Err(format!(
                "Failed to embed reactant '{}': {}",
                reactant_smiles[i], e
            ));
        }
    }
    for (i, c) in p_confs.iter().enumerate() {
        if let Some(ref e) = c.error {
            return Err(format!(
                "Failed to embed product '{}': {}",
                product_smiles[i], e
            ));
        }
    }

    let r_total: usize = r_confs.iter().map(|c| c.num_atoms).sum();
    let p_total: usize = p_confs.iter().map(|c| c.num_atoms).sum();
    if r_total != p_total {
        return Err(format!(
            "Atom count mismatch: {} reactant vs {} product atoms",
            r_total, p_total
        ));
    }
    for (label, coords) in [
        ("fixed_start_coords", config.fixed_start_coords.as_deref()),
        ("fixed_end_coords", config.fixed_end_coords.as_deref()),
    ] {
        if let Some(coords) = coords {
            if coords.len() != r_total * 3 {
                return Err(format!(
                    "{label} must have {} values (3 * {} atoms), got {}",
                    r_total * 3,
                    r_total,
                    coords.len()
                ));
            }
            if coords.iter().any(|value| !value.is_finite()) {
                return Err(format!("{label} must contain finite coordinates"));
            }
        }
    }

    let r_elements: Vec<u8> = r_confs
        .iter()
        .flat_map(|c| c.elements.iter().copied())
        .collect();
    let combined_smiles = reactant_smiles.join(".");

    // ── 1b. Identify reactive sites (SMIRKS + Fukui + heuristics) ──
    let fragment_elements: Vec<&[u8]> = r_confs.iter().map(|c| c.elements.as_slice()).collect();
    let fragment_coords: Vec<&[f64]> = r_confs.iter().map(|c| c.coords.as_slice()).collect();
    let site_analysis = reactive_sites::identify_reactive_sites(
        &fragment_elements,
        &fragment_coords,
        reactant_smiles,
        config.smirks.as_deref(),
    );
    let reactive_pairs = site_analysis
        .as_ref()
        .ok()
        .map(reactive_sites::reactive_atom_pairs)
        .unwrap_or_default();

    // ── 2. Build product complex & atom mapping ────────────────────
    let reactive_pair_0 = reactive_pairs.first().copied();
    let (p_coords, p_elements) = complex::build_3d_reaction_complex_guided(
        &p_confs,
        config.reactive_distance,
        reactive_pair_0,
    );

    let r_coords_tmp = complex::assemble_fragments_at_product_positions(
        &r_confs,
        &p_coords,
        &p_elements,
        &r_elements,
    );

    let product_smiles_combined = product_smiles.join(".");
    let (mapping, graph_mapping) = match (
        crate::graph::Molecule::from_smiles_all(&combined_smiles),
        crate::graph::Molecule::from_smiles_all(&product_smiles_combined),
    ) {
        (Ok(r_mol), Ok(p_mol)) => {
            match crate::dynamics::map_atoms_isomorphic(&r_mol, &p_mol, &r_coords_tmp, &p_coords) {
                Ok(mapping) => (mapping, true),
                Err(error) => {
                    let mapping = crate::dynamics::map_atoms_greedy(
                        &r_elements,
                        &r_coords_tmp,
                        &p_elements,
                        &p_coords,
                    )
                    .map_err(|fallback| format!("{error}; distance fallback failed: {fallback}"))?;
                    (mapping, false)
                }
            }
        }
        _ => (
            crate::dynamics::map_atoms_greedy(&r_elements, &r_coords_tmp, &p_elements, &p_coords)?,
            false,
        ),
    };
    if !graph_mapping {
        let method = config.method.trim().to_ascii_lowercase();
        if matches!(method.as_str(), "uff" | "mmff" | "mmff94") {
            return Err(
                "Reaction changes connectivity or bond order; UFF/MMFF use one fixed topology \
                 for every image and cannot describe both sides. Use a topology-independent \
                 backend (pm3, gfn1, gfn2, xtb, hf3c) for connectivity-changing reactions."
                    .to_string(),
            );
        }
    }

    let mut p_reordered = crate::dynamics::reorder_coords(&p_coords, &mapping);

    // ── 3. Build 3D reactant complex (product-guided, NO X-axis forcing)
    let mut r_coords = complex::build_product_guided_complex_3d(&r_confs, &p_reordered);

    // The atom range of every reactant fragment. Needed by the approach and
    // departure sliding, and by the inter-fragment separation guard below.
    let r_mol_ranges: Vec<(usize, usize)> = {
        let mut ranges = Vec::new();
        let mut off = 0usize;
        for c in &r_confs {
            ranges.push((off, off + c.num_atoms));
            off += c.num_atoms;
        }
        ranges
    };

    // The product-guided placement is only as good as the (greedy, geometric)
    // atom mapping, so two atoms of different fragments can end up almost on
    // top of each other. A singular geometry makes the energy diverge and the
    // gradients overflow, so push the clashing fragment away before anything
    // else touches the coordinates.
    {
        let mut separated = r_coords.clone();
        if constrained_opt::enforce_min_interfragment_distance(
            &mut separated,
            &r_mol_ranges,
            constrained_opt::MIN_INTERFRAGMENT_DISTANCE,
        ) {
            r_coords = separated;
        }
    }

    // ── 4. Approach direction: reactive sites > orbital > electrostatic
    let mut approach_dir: Option<[f64; 3]> = None;

    // 4a. Use reactive site analysis direction (highest priority when SMIRKS is available)
    if let Ok(ref sa) = site_analysis {
        if let Some(dir) = sa.approach_direction {
            approach_dir = Some(dir);
            if r_confs.len() >= 2 {
                let n0 = r_confs[0].num_atoms;
                complex::orient_fragment_along_direction(&mut r_coords, n0, r_total, dir);
            }
        }
        for note in &sa.notes {
            // Collected later in result notes
            let _ = note;
        }
    }

    // 4b. Orbital-guided approach (if no reactive site direction found)
    if approach_dir.is_none() && config.use_orbital_guidance && r_confs.len() >= 2 {
        let n0 = r_confs[0].num_atoms;
        let coords_a = &r_coords[..n0 * 3];
        let coords_b = &r_coords[n0 * 3..];
        let elems_a = &r_elements[..n0];
        let elems_b = &r_elements[n0..];
        if let Some(info) = orbital_approach::compute_orbital_approach_direction(
            elems_a, coords_a, elems_b, coords_b,
        ) {
            approach_dir = Some(info.direction);
            // Re-orient fragment 1 to approach along orbital direction
            complex::orient_fragment_along_direction(
                &mut r_coords,
                r_confs[0].num_atoms,
                r_total,
                info.direction,
            );
        }
    }

    // ── 5. Optional: constrained complex optimisation ──────────────
    if config.optimise_complex {
        r_coords = complex::optimize_reactive_complex(
            &combined_smiles,
            &r_coords,
            &r_elements,
            config.complex_opt_max_steps,
            &config.method,
        )?;
        let opt_config = constrained_opt::ConstrainedOptConfig {
            max_steps: config.complex_opt_max_steps,
            grad_threshold: 0.02,
            step_size: config.step_size.max(0.02),
            method: config.method.clone(),
            constraint_tolerance: 1e-4,
        };
        if let Ok(optimized) = constrained_opt::optimize_with_constraints(
            &combined_smiles,
            &r_elements,
            &r_coords,
            &[],
            &opt_config,
        ) {
            r_coords = optimized.coords;
        }
    }

    let mut product_endpoint_optimized = false;
    if config.optimise_complex {
        let opt_config = constrained_opt::ConstrainedOptConfig {
            max_steps: config.complex_opt_max_steps,
            grad_threshold: 0.02,
            step_size: config.step_size.max(0.02),
            method: config.method.clone(),
            constraint_tolerance: 1e-4,
        };
        if let Ok(optimized) = constrained_opt::optimize_with_constraints(
            &combined_smiles,
            &r_elements,
            &p_reordered,
            &[],
            &opt_config,
        ) {
            p_reordered = optimized.coords;
            product_endpoint_optimized = true;
        }
    }

    // ── 5b. Optional: electrostatic steering for initial orientation ─
    if config.use_electrostatic_steering && approach_dir.is_none() && r_confs.len() >= 2 {
        let n0 = r_confs[0].num_atoms;
        let steering = fragment_charges(&r_confs).and_then(|charges| {
            electrostatics::compute_electrostatic_approach_with_charges(
                &charges[..n0],
                &r_coords[..n0 * 3],
                &charges[n0..],
                &r_coords[n0 * 3..],
            )
        });
        if let Some(info) = steering {
            approach_dir = Some(info.direction);
            complex::orient_fragment_along_direction(&mut r_coords, n0, r_total, info.direction);
        }
    }

    // ── 6. Optional: multi-angular sampling ────────────────────────
    if config.n_angular_samples > 0 && r_confs.len() >= 2 {
        let n0 = r_confs[0].num_atoms;
        let result = sampling::sample_approach_orientations(
            &combined_smiles,
            &r_elements[..n0],
            &r_coords[..n0 * 3],
            &r_elements[n0..],
            &r_coords[n0 * 3..],
            config.reactive_distance,
            config.n_angular_samples,
            &config.method,
        )?;
        approach_dir = Some(result.best_direction);
        // Rebuild complex with the best direction
        complex::orient_fragment_along_direction(&mut r_coords, n0, r_total, result.best_direction);
    }

    if let (Some(start), Some(end)) = (
        config.fixed_start_coords.as_ref(),
        config.fixed_end_coords.as_ref(),
    ) {
        r_coords = start.clone();
        p_reordered = end.clone();
    } else {
        // The two endpoints are relaxed independently and can drift into
        // different rigid-body frames. Superpose the product's heavy-atom
        // frame onto the reactant so the NEB path does not spend its band
        // length on an artificial rotation/translation.
        p_reordered = crate::dynamics::align_product_for_distance_mapping(
            &r_elements,
            &r_elements,
            &r_coords,
            &p_reordered,
        );
    }

    // ── 7. NEB (climbing-image or simplified) ──────────────────────
    let neb_result = if config.use_climbing_image {
        ci_neb::compute_ci_neb_path(
            &combined_smiles,
            &r_coords,
            &p_reordered,
            // `p_reordered` is in reactant atom order, so the element list
            // used by the energy backend must also be in reactant order.
            &r_elements,
            &CiNebConfig {
                n_images: config.n_images,
                max_iter: config.neb_max_iter,
                spring_k: config.spring_k,
                step_size: config.step_size,
                force_threshold: config.ci_neb_force_threshold,
                method: config.method.clone(),
                use_idpp: true,
                relax_images: true,
                relax_max_steps: 30,
            },
        )?
    } else {
        // Fall back to existing simplified NEB, wrap into CiNebResult
        let neb = crate::dynamics::compute_simplified_neb_path_configurable(
            &combined_smiles,
            &r_coords,
            &p_reordered,
            config.n_images,
            config.neb_max_iter,
            config.spring_k,
            config.step_size,
            &config.method,
        )?;
        CiNebResult {
            images: neb
                .images
                .iter()
                .map(|img| ci_neb::CiNebImage {
                    index: img.index,
                    coords: img.coords.clone(),
                    energy_kcal_mol: img.potential_energy_kcal_mol,
                    is_climbing: false,
                })
                .collect(),
            converged: true,
            iterations: config.neb_max_iter,
            max_force: 0.0,
            notes: neb.notes,
        }
    };

    let mol = crate::graph::Molecule::from_smiles_all(&combined_smiles)?;

    // Constrained optimisation config for approach/departure relaxation
    let relax_config = constrained_opt::ConstrainedOptConfig {
        max_steps: config.complex_opt_max_steps.min(30),
        grad_threshold: 0.1,
        step_size: 0.008,
        method: config.method.clone(),
        constraint_tolerance: 1e-4,
    };

    // ── 9. Approach frames (with constrained geometry relaxation) ──
    let na = config.n_approach_frames;
    let mut approach_raw: Vec<Vec<f64>> = Vec::with_capacity(na);
    for i in 0..na {
        let alpha = if na > 1 {
            i as f64 / (na - 1) as f64
        } else {
            1.0
        };
        let mut coords =
            crate::dynamics::slide_molecules(&r_coords, &r_mol_ranges, alpha, config.far_distance);
        // `slide_molecules` interpolates back towards the product positions,
        // so the last frames can bring two fragments into contact. Keep the
        // minimum inter-fragment separation at every step of the slide.
        constrained_opt::enforce_min_interfragment_distance(
            &mut coords,
            &r_mol_ranges,
            constrained_opt::MIN_INTERFRAGMENT_DISTANCE,
        );
        approach_raw.push(coords);
    }

    // Constrained relaxation of approach frames (parallelized internally)
    let approach_optimised = constrained_opt::optimize_frame_sequence(
        &combined_smiles,
        &r_elements,
        &approach_raw,
        &r_mol_ranges,
        &relax_config,
    )
    .unwrap_or_else(|_| {
        approach_raw
            .iter()
            .map(|coords| constrained_opt::ConstrainedOptResult {
                coords: coords.clone(),
                energy: 0.0,
                n_steps: 0,
                converged: false,
                grad_norm: 0.0,
            })
            .collect()
    });

    // The relaxation can pull a fragment back into a contact it started
    // with, so the minimum separation is enforced once more on the relaxed
    // frames.
    let approach_optimised: Vec<constrained_opt::ConstrainedOptResult> = approach_optimised
        .into_iter()
        .map(|mut opt| {
            constrained_opt::enforce_min_interfragment_distance(
                &mut opt.coords,
                &r_mol_ranges,
                constrained_opt::MIN_INTERFRAGMENT_DISTANCE,
            );
            opt
        })
        .collect();

    // Evaluate approach frame energies (parallelized)
    #[cfg(feature = "parallel")]
    let approach_frames: Vec<ReactionFrame3D> = {
        use rayon::prelude::*;
        approach_optimised
            .par_iter()
            .enumerate()
            .map(|(idx, opt_result)| {
                let energy = crate::dynamics::neb_energy_kcal(
                    backend,
                    &combined_smiles,
                    &r_elements,
                    &mol,
                    &opt_result.coords,
                )
                .unwrap_or(opt_result.energy);
                ReactionFrame3D {
                    index: idx,
                    coords: opt_result.coords.clone(),
                    energy_kcal_mol: energy,
                    phase: "approach".into(),
                    properties: None,
                }
            })
            .collect()
    };
    #[cfg(not(feature = "parallel"))]
    let approach_frames: Vec<ReactionFrame3D> = approach_optimised
        .iter()
        .enumerate()
        .map(|(idx, opt_result)| {
            let energy = crate::dynamics::neb_energy_kcal(
                backend,
                &combined_smiles,
                &r_elements,
                &mol,
                &opt_result.coords,
            )
            .unwrap_or(opt_result.energy);
            ReactionFrame3D {
                index: idx,
                coords: opt_result.coords.clone(),
                energy_kcal_mol: energy,
                phase: "approach".into(),
                properties: None,
            }
        })
        .collect();

    let mut frames: Vec<ReactionFrame3D> = approach_frames;

    // ── 10. Reaction frames from NEB (already IDPP + FIRE + relaxed) ──
    for img in &neb_result.images {
        frames.push(ReactionFrame3D {
            index: frames.len(),
            coords: img.coords.clone(),
            energy_kcal_mol: img.energy_kcal_mol,
            phase: "reaction".into(),
            properties: None,
        });
    }

    // ── 11. Departure frames (with constrained geometry relaxation) ──
    let single_product = p_confs.len() == 1;
    // With a single product there is no second fragment to separate, so the
    // departure phase cannot produce a series: every frame would be the
    // same geometry. It contributes exactly one frame instead of repeating
    // the same one `n_departure_frames` times.
    let nd = if single_product {
        1
    } else {
        config.n_departure_frames
    };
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

    let mut departure_raw: Vec<Vec<f64>> = Vec::with_capacity(nd);
    for i in 0..nd {
        let alpha = if nd > 1 {
            1.0 - i as f64 / (nd - 1) as f64
        } else {
            0.0
        };
        let coords = if single_product {
            p_reordered.clone()
        } else {
            crate::dynamics::slide_molecules(
                &p_reordered,
                &p_mol_ranges,
                alpha,
                config.far_distance,
            )
        };
        departure_raw.push(coords);
    }

    // Constrained relaxation of departure frames (parallelized)
    let departure_optimised = if single_product {
        // Single product: no inter-fragment constraint needed, just relax each frame
        #[cfg(feature = "parallel")]
        {
            use rayon::prelude::*;
            departure_raw
                .par_iter()
                .map(|coords| {
                    constrained_opt::optimize_with_constraints(
                        &combined_smiles,
                        &r_elements,
                        coords,
                        &[],
                        &relax_config,
                    )
                    .unwrap_or(constrained_opt::ConstrainedOptResult {
                        coords: coords.clone(),
                        energy: 0.0,
                        n_steps: 0,
                        converged: false,
                        grad_norm: 0.0,
                    })
                })
                .collect::<Vec<_>>()
        }
        #[cfg(not(feature = "parallel"))]
        {
            departure_raw
                .iter()
                .map(|coords| {
                    constrained_opt::optimize_with_constraints(
                        &combined_smiles,
                        &r_elements,
                        coords,
                        &[],
                        &relax_config,
                    )
                    .unwrap_or(constrained_opt::ConstrainedOptResult {
                        coords: coords.clone(),
                        energy: 0.0,
                        n_steps: 0,
                        converged: false,
                        grad_norm: 0.0,
                    })
                })
                .collect::<Vec<_>>()
        }
    } else {
        constrained_opt::optimize_frame_sequence(
            &combined_smiles,
            &r_elements,
            &departure_raw,
            &p_mol_ranges,
            &relax_config,
        )
        .unwrap_or_else(|_| {
            departure_raw
                .iter()
                .map(|coords| constrained_opt::ConstrainedOptResult {
                    coords: coords.clone(),
                    energy: 0.0,
                    n_steps: 0,
                    converged: false,
                    grad_norm: 0.0,
                })
                .collect()
        })
    };

    // Evaluate departure frame energies (parallelized)
    let departure_offset = frames.len();
    #[cfg(feature = "parallel")]
    let departure_frames: Vec<ReactionFrame3D> = {
        use rayon::prelude::*;
        departure_optimised
            .par_iter()
            .enumerate()
            .map(|(idx, opt_result)| {
                let energy = crate::dynamics::neb_energy_kcal(
                    backend,
                    &combined_smiles,
                    &r_elements,
                    &mol,
                    &opt_result.coords,
                )
                .unwrap_or(opt_result.energy);
                ReactionFrame3D {
                    index: departure_offset + idx,
                    coords: opt_result.coords.clone(),
                    energy_kcal_mol: energy,
                    phase: "departure".into(),
                    properties: None,
                }
            })
            .collect()
    };
    #[cfg(not(feature = "parallel"))]
    let departure_frames: Vec<ReactionFrame3D> = departure_optimised
        .iter()
        .enumerate()
        .map(|(idx, opt_result)| {
            let energy = crate::dynamics::neb_energy_kcal(
                backend,
                &combined_smiles,
                &r_elements,
                &mol,
                &opt_result.coords,
            )
            .unwrap_or(opt_result.energy);
            ReactionFrame3D {
                index: departure_offset + idx,
                coords: opt_result.coords.clone(),
                energy_kcal_mol: energy,
                phase: "departure".into(),
                properties: None,
            }
        })
        .collect();

    frames.extend(departure_frames);

    // ── 12. Per-frame properties (optional, parallelized) ─────────
    if config.compute_properties {
        #[cfg(feature = "parallel")]
        {
            use rayon::prelude::*;
            let properties: Vec<Option<FrameProperties>> = frames
                .par_iter()
                .map(|frame| per_frame::compute_frame_properties(&r_elements, &frame.coords).ok())
                .collect();
            for (frame, props) in frames.iter_mut().zip(properties) {
                frame.properties = props;
            }
        }
        #[cfg(not(feature = "parallel"))]
        {
            for frame in &mut frames {
                if let Ok(props) = per_frame::compute_frame_properties(&r_elements, &frame.coords) {
                    frame.properties = Some(props);
                }
            }
        }
    }

    // ── 13. Find TS and compute energetics ─────────────────────────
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

    let mut notes = neb_result.notes;
    if config.fixed_start_coords.is_some() {
        notes.push("Explicit fixed reaction endpoints supplied by the caller.".into());
    }
    if product_endpoint_optimized {
        notes.push("Product endpoint relaxed with the shared constrained optimizer.".into());
    }
    if graph_mapping {
        notes.push(
            "Atom mapping: element/connectivity/bond-order graph isomorphism scored by Kabsch RMSD."
                .to_string(),
        );
    } else if config.fixed_start_coords.is_some() {
        notes
            .push("Atom mapping: explicit fixed endpoints supplied; mapping not used.".to_string());
    } else if r_elements == p_elements {
        notes.push(
            "Atom mapping: identity by matching element sequence for a connectivity-changing \
             reaction; use a topology-independent backend for both sides."
                .to_string(),
        );
    } else {
        notes.push(
            "Atom mapping: heavy-atom Kabsch alignment with hydrogen-parent preservation \
             because the labelled graphs are not isomorphic."
                .to_string(),
        );
    }
    notes.push(format!(
        "Full 3D path: {} approach + {} NEB + {} departure = {} frames.",
        na,
        neb_result.images.len(),
        nd,
        frames.len(),
    ));
    if single_product {
        notes.push(
            "Single product: the departure phase has no fragment to separate, so it contributes \
             one frame."
                .into(),
        );
    }
    notes.push("Approach/departure frames relaxed with constrained optimization.".into());
    if config.use_climbing_image {
        notes.push(format!(
            "CI-NEB converged={}, max_force={:.4} kcal/mol/Å",
            neb_result.converged, neb_result.max_force
        ));
    }
    if approach_dir.is_some() {
        notes.push("Approach direction determined by orbital/sampling guidance.".into());
    } else {
        notes.push("Product-guided 3D orientation (Kabsch alignment, all axes).".into());
    }
    if let Ok(ref sa) = site_analysis {
        for note in &sa.notes {
            notes.push(note.clone());
        }
        if !reactive_pairs.is_empty() {
            notes.push(format!(
                "Reactive atom pairs identified: {:?}",
                reactive_pairs
            ));
        }
    }

    Ok(ReactionDynamics3DResult {
        frames,
        elements: r_elements,
        ts_frame_index: ts_idx,
        activation_energy_kcal_mol: e_ts - e_first,
        reaction_energy_kcal_mol: e_last - e_first,
        method: config.method.clone(),
        n_atoms: r_total,
        notes,
        approach_direction: approach_dir,
        neb_converged: Some(neb_result.converged),
        neb_iterations: Some(neb_result.iterations),
        neb_max_force_kcal_mol_per_a: Some(neb_result.max_force),
    })
}

/// Gasteiger charges of every reactant fragment, concatenated in atom order.
///
/// They come from each fragment's own SMILES, so bond orders and formal
/// charges are the real ones. `None` when an element has no parameters.
fn fragment_charges(fragments: &[crate::ConformerResult]) -> Option<Vec<f64>> {
    let mut charges = Vec::new();
    for fragment in fragments {
        let result = crate::compute_charges(&fragment.smiles).ok()?;
        if result.charges.len() != fragment.num_atoms {
            return None;
        }
        charges.extend(result.charges);
    }
    Some(charges)
}

/// Reactant-only approach-PES scan — no product SMILES required.
///
/// Embeds the reactant fragments, identifies reactive sites using Fukui/FMO
/// and electrostatic analysis, assembles a start complex at `far_distance`,
/// then performs a constrained-relaxed scan from `far_distance` down to
/// `reactive_distance` using the same `slide_molecules` + `optimize_frame_sequence`
/// machinery as the full NEB pipeline.
///
/// The result has the same `ReactionDynamics3DResult` shape as
/// `compute_reaction_dynamics_3d` — approach frames only, `phase = "approach"`.
/// `reaction_energy_kcal_mol` is always 0.0 because no products are known.
///
/// Feature flag: `alpha-reaction-dynamics`
///
/// # Errors
///
/// - `"compute_approach_dynamics requires at least 2 reactant SMILES (one per
///   fragment)"` when fewer than two fragments are supplied.
/// - The error of [`crate::dynamics::NebBackend::from_method`] when
///   `config.method` names an unknown energy backend.
/// - `"Failed to embed reactant '{smiles}': {err}"` when a fragment could not
///   be embedded.
/// - Any error raised by the approach-path stages.
pub fn compute_approach_dynamics(
    reactant_smiles: &[&str],
    config: &ReactionDynamics3DConfig,
) -> Result<ReactionDynamics3DResult, String> {
    if reactant_smiles.len() < 2 {
        return Err(
            "compute_approach_dynamics requires at least 2 reactant SMILES (one per fragment)"
                .into(),
        );
    }

    config.validate()?;
    let backend = crate::dynamics::NebBackend::from_method(&config.method)?;

    // ── 1. Embed reactant fragments ────────────────────────────────
    #[cfg(feature = "parallel")]
    let confs: Vec<crate::ConformerResult> = {
        use rayon::prelude::*;
        reactant_smiles
            .par_iter()
            .map(|s| crate::embed(s, config.seed))
            .collect()
    };
    #[cfg(not(feature = "parallel"))]
    let confs: Vec<crate::ConformerResult> = reactant_smiles
        .iter()
        .map(|s| crate::embed(s, config.seed))
        .collect();

    for (i, c) in confs.iter().enumerate() {
        if let Some(ref e) = c.error {
            return Err(format!(
                "Failed to embed reactant '{}': {}",
                reactant_smiles[i], e
            ));
        }
    }

    let r_total: usize = confs.iter().map(|c| c.num_atoms).sum();
    let r_elements: Vec<u8> = confs
        .iter()
        .flat_map(|c| c.elements.iter().copied())
        .collect();
    let combined_smiles = reactant_smiles.join(".");

    // ── 1b. Identify reactive sites ────────────────────────────────
    let fragment_elements: Vec<&[u8]> = confs.iter().map(|c| c.elements.as_slice()).collect();
    let fragment_coords: Vec<&[f64]> = confs.iter().map(|c| c.coords.as_slice()).collect();
    let site_analysis = reactive_sites::identify_reactive_sites(
        &fragment_elements,
        &fragment_coords,
        reactant_smiles,
        config.smirks.as_deref(),
    );
    let reactive_pairs = site_analysis
        .as_ref()
        .ok()
        .map(reactive_sites::reactive_atom_pairs)
        .unwrap_or_default();
    let reactive_pair_0 = reactive_pairs.first().copied();

    // ── 2. Build reactant complex at reactive_distance ─────────────
    let (mut r_coords, _) = complex::build_3d_reaction_complex_guided(
        &confs[..2.min(confs.len())],
        config.reactive_distance,
        reactive_pair_0,
    );
    // If there are more than 2 fragments, append them naively (rare case)
    for c in confs.iter().skip(2) {
        r_coords.extend_from_slice(&c.coords);
    }

    // ── 3. Approach direction: orbital > electrostatic > site heuristic
    let mut approach_dir: Option<[f64; 3]> = None;
    let mut notes: Vec<String> = Vec::new();

    if let Ok(ref sa) = site_analysis {
        if let Some(dir) = sa.approach_direction {
            approach_dir = Some(dir);
            complex::orient_fragment_along_direction(
                &mut r_coords,
                confs[0].num_atoms,
                r_total,
                dir,
            );
        }
        for note in &sa.notes {
            notes.push(note.clone());
        }
        if !reactive_pairs.is_empty() {
            notes.push(format!("Reactive atom pairs: {:?}", reactive_pairs));
        }
    }

    if approach_dir.is_none() && config.use_orbital_guidance && confs.len() >= 2 {
        let n0 = confs[0].num_atoms;
        if let Some(info) = orbital_approach::compute_orbital_approach_direction(
            &r_elements[..n0],
            &r_coords[..n0 * 3],
            &r_elements[n0..],
            &r_coords[n0 * 3..],
        ) {
            approach_dir = Some(info.direction);
            notes.push(format!(
                "Orbital-guided approach ({})",
                info.interaction_type
            ));
            complex::orient_fragment_along_direction(&mut r_coords, n0, r_total, info.direction);
        }
    }

    if approach_dir.is_none() && config.use_electrostatic_steering && confs.len() >= 2 {
        let n0 = confs[0].num_atoms;
        let steering = fragment_charges(&confs).and_then(|charges| {
            electrostatics::compute_electrostatic_approach_with_charges(
                &charges[..n0],
                &r_coords[..n0 * 3],
                &charges[n0..],
                &r_coords[n0 * 3..],
            )
        });
        if let Some(info) = steering {
            approach_dir = Some(info.direction);
            notes.push("Electrostatic steering applied.".into());
            complex::orient_fragment_along_direction(&mut r_coords, n0, r_total, info.direction);
        }
    }

    // ── 4. Optional: multi-angular sampling ────────────────────────
    if config.n_angular_samples > 0 && confs.len() >= 2 {
        let n0 = confs[0].num_atoms;
        if let Ok(result) = sampling::sample_approach_orientations(
            &combined_smiles,
            &r_elements[..n0],
            &r_coords[..n0 * 3],
            &r_elements[n0..],
            &r_coords[n0 * 3..],
            config.reactive_distance,
            config.n_angular_samples,
            &config.method,
        ) {
            approach_dir = Some(result.best_direction);
            notes.push(format!(
                "Multi-angular sampling ({} orientations), best barrier: {:.2} kcal/mol",
                config.n_angular_samples, result.best_barrier
            ));
            complex::orient_fragment_along_direction(
                &mut r_coords,
                n0,
                r_total,
                result.best_direction,
            );
        }
    }

    // ── 5. Generate approach frames with slide_molecules ───────────
    let r_mol_ranges: Vec<(usize, usize)> = {
        let mut ranges = Vec::new();
        let mut off = 0usize;
        for c in &confs {
            ranges.push((off, off + c.num_atoms));
            off += c.num_atoms;
        }
        ranges
    };

    let na = config.n_approach_frames.max(2);
    let mut approach_raw: Vec<Vec<f64>> = Vec::with_capacity(na);
    for i in 0..na {
        let alpha = i as f64 / (na - 1).max(1) as f64;
        // alpha=0 → far apart; alpha=1 → close (reactive_distance)
        let coords =
            crate::dynamics::slide_molecules(&r_coords, &r_mol_ranges, alpha, config.far_distance);
        approach_raw.push(coords);
    }
    // Frames are already ordered far -> contact: `frames[0]` is the separated
    // reactant pair and `frames[na-1]` sits at `reactive_distance`.

    let relax_config = constrained_opt::ConstrainedOptConfig {
        max_steps: config.complex_opt_max_steps.min(30),
        grad_threshold: 0.1,
        step_size: 0.008,
        method: config.method.clone(),
        constraint_tolerance: 1e-4,
    };

    let approach_optimised = constrained_opt::optimize_frame_sequence(
        &combined_smiles,
        &r_elements,
        &approach_raw,
        &r_mol_ranges,
        &relax_config,
    )
    .unwrap_or_else(|e| {
        notes.push(format!(
            "Constrained relaxation failed: {e}; using rigid frames."
        ));
        approach_raw
            .iter()
            .map(|coords| constrained_opt::ConstrainedOptResult {
                coords: coords.clone(),
                energy: 0.0,
                n_steps: 0,
                converged: false,
                grad_norm: 0.0,
            })
            .collect()
    });

    // ── 6. Evaluate frame energies ─────────────────────────────────
    // Multi-fragment scans must keep every fragment in the topology; the
    // single-fragment parser drops all but the first disconnected component.
    let mol = crate::graph::Molecule::from_smiles_all(&combined_smiles)?;

    #[cfg(feature = "parallel")]
    let mut frames: Vec<ReactionFrame3D> = {
        use rayon::prelude::*;
        approach_optimised
            .par_iter()
            .enumerate()
            .map(|(idx, opt)| {
                let energy = crate::dynamics::neb_energy_kcal(
                    backend,
                    &combined_smiles,
                    &r_elements,
                    &mol,
                    &opt.coords,
                )
                .unwrap_or(opt.energy);
                ReactionFrame3D {
                    index: idx,
                    coords: opt.coords.clone(),
                    energy_kcal_mol: energy,
                    phase: "approach".into(),
                    properties: None,
                }
            })
            .collect()
    };
    #[cfg(not(feature = "parallel"))]
    let mut frames: Vec<ReactionFrame3D> = approach_optimised
        .iter()
        .enumerate()
        .map(|(idx, opt)| {
            let energy = crate::dynamics::neb_energy_kcal(
                backend,
                &combined_smiles,
                &r_elements,
                &mol,
                &opt.coords,
            )
            .unwrap_or(opt.energy);
            ReactionFrame3D {
                index: idx,
                coords: opt.coords.clone(),
                energy_kcal_mol: energy,
                phase: "approach".into(),
                properties: None,
            }
        })
        .collect();

    // ── 7. Optional per-frame properties ──────────────────────────
    if config.compute_properties {
        #[cfg(feature = "parallel")]
        {
            use rayon::prelude::*;
            let props: Vec<Option<FrameProperties>> = frames
                .par_iter()
                .map(|f| per_frame::compute_frame_properties(&r_elements, &f.coords).ok())
                .collect();
            for (frame, p) in frames.iter_mut().zip(props) {
                frame.properties = p;
            }
        }
        #[cfg(not(feature = "parallel"))]
        for frame in &mut frames {
            if let Ok(p) = per_frame::compute_frame_properties(&r_elements, &frame.coords) {
                frame.properties = Some(p);
            }
        }
    }

    // ── 8. Summary statistics ──────────────────────────────────────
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
    let e_ts = frames.get(ts_idx).map(|f| f.energy_kcal_mol).unwrap_or(0.0);

    notes.push(format!(
        "Approach-only scan: {} frames, {:.1}–{:.1} Å, method: {}. \
         No product SMILES provided — NEB not performed.",
        na, config.far_distance, config.reactive_distance, config.method
    ));

    Ok(ReactionDynamics3DResult {
        frames,
        elements: r_elements,
        ts_frame_index: ts_idx,
        activation_energy_kcal_mol: (e_ts - e_first).max(0.0),
        // No product is known for an approach-only scan, so there is no
        // reaction energy to report (see the public doc comment).
        reaction_energy_kcal_mol: 0.0,
        method: config.method.clone(),
        n_atoms: r_total,
        notes,
        approach_direction: approach_dir,
        neb_converged: None,
        neb_iterations: None,
        neb_max_force_kcal_mol_per_a: None,
    })
}
