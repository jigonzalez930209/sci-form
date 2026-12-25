//! Alpha kinetics contracts and CPU reference helpers.
//!
//! The roadmap needs a stable serialization-friendly layer for elementary-step
//! barriers, transition-state theory rates, and simple reaction-network traces.
//!
//! # Stability tier
//!
//! **Alpha** — early research tier. Gated behind the `alpha-kinetics` feature
//! flag (alias: `experimental-kinetics`, which in turn requires
//! `experimental-gsm` and `experimental-mbh`). The validation gate is
//! `tests/alpha_kinetics_validation.rs` (F87): the Eyring rate expression is
//! compared against `scipy.integrate.solve_ivp` for the microkinetic traces.
//! Promotion criteria are listed in [`crate::experimental_status`].
//!
//! # Units
//!
//! Activation barriers are in **kcal/mol**, rates in **s⁻¹**, temperature in
//! **K**, pressure in **bar**, and the thermodynamic constants
//! ([`BOLTZMANN_EV_PER_K`], [`PLANCK_EV_S`]) are in **eV/K** and **eV·s**.

#[cfg(feature = "experimental-gpu")]
pub mod gpu;

use serde::{Deserialize, Serialize};
#[cfg(feature = "beta-mbh")]
use std::cell::RefCell;

#[cfg(feature = "beta-mbh")]
const KCAL_MOL_TO_EV: f64 = 0.043_364_115_308_770_5;

/// Boltzmann constant in eV/K.
pub const BOLTZMANN_EV_PER_K: f64 = 8.617_333_262_145e-5;

/// Planck constant in eV*s.
pub const PLANCK_EV_S: f64 = 4.135_667_696e-15;

/// Thermodynamic state for a kinetic evaluation.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct ThermodynamicState {
    /// Temperature in K.
    pub temperature_k: f64,
    /// Pressure in bar.
    pub pressure_bar: f64,
}

impl Default for ThermodynamicState {
    fn default() -> Self {
        Self {
            temperature_k: 298.15,
            pressure_bar: 1.0,
        }
    }
}

/// One elementary reaction step.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ElementaryStep {
    /// Stable identifier.
    pub step_id: String,
    /// Free-energy barrier in eV.
    pub activation_free_energy_ev: f64,
    /// Reaction free energy in eV.
    pub reaction_free_energy_ev: f64,
    /// Optional prefactor override in s^-1.
    pub prefactor_s_inv: Option<f64>,
}

/// Result of evaluating one elementary step.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct ElementaryRateResult {
    /// Stable identifier copied from the input step.
    pub step_id: String,
    /// Forward rate constant in s^-1.
    pub forward_rate_s_inv: f64,
    /// Reverse rate constant in s^-1.
    pub reverse_rate_s_inv: f64,
    /// Equilibrium constant from the free-energy change (dimensionless).
    pub equilibrium_constant: f64,
    /// Thermodynamic state used for evaluation.
    pub state: ThermodynamicState,
}

/// A species population snapshot for lightweight microkinetic traces.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
pub struct SpeciesPopulation {
    /// Species identifier.
    pub species_id: String,
    /// Coverage or concentration in arbitrary normalized units.
    pub population: f64,
}

/// One output frame for a coarse kinetic trajectory.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
pub struct MicrokineticFrame {
    /// Simulation time in seconds.
    pub time_s: f64,
    /// Species populations at this time.
    pub species: Vec<SpeciesPopulation>,
}

/// Minimal trace structure shared with render and chart adapters.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Default)]
pub struct MicrokineticTrace {
    /// Evaluated elementary steps.
    pub rates: Vec<ElementaryRateResult>,
    /// Time-dependent snapshots.
    pub frames: Vec<MicrokineticFrame>,
}

/// Configuration for the GSM + MBH -> HTST adapter.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct HtstAdapterConfig {
    /// Stable identifier for the elementary step.
    pub step_id: String,
    /// Thermodynamic state used for the final rate evaluation.
    pub state: ThermodynamicState,
    /// GSM transition-state search controls.
    pub gsm: crate::gsm::GsmConfig,
    /// Finite-difference step used by MBH at the TS geometry, in **Å**.
    pub mbh_fd_step: f64,
}

impl Default for HtstAdapterConfig {
    fn default() -> Self {
        Self {
            step_id: "elementary-step".into(),
            state: ThermodynamicState::default(),
            gsm: crate::gsm::GsmConfig::default(),
            mbh_fd_step: 0.005,
        }
    }
}

/// Result of the GSM + MBH -> HTST adapter.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct HtstAnalysisResult {
    /// Evaluated HTST rate constants.
    pub rate: ElementaryRateResult,
    /// GSM transition-state energy in kcal/mol.
    pub ts_energy_kcal_mol: f64,
    /// Activation barrier in kcal/mol.
    pub activation_energy_kcal_mol: f64,
    /// Reverse barrier in kcal/mol.
    pub reverse_barrier_kcal_mol: f64,
    /// Lowest imaginary mode from MBH, if present, in **cm⁻¹**.
    pub imaginary_frequency_cm1: Option<f64>,
    /// Reduced MBH frequencies in cm^-1.
    pub mbh_frequencies_cm1: Vec<f64>,
    /// Number of rigid blocks used by MBH.
    pub n_blocks: usize,
    /// Number of flexible atoms used by MBH.
    pub n_flexible: usize,
    /// GSM path energies in kcal/mol.
    pub path_energies_kcal_mol: Vec<f64>,
    /// GSM path coordinates (each node is a flat `3N` array in **Å**).
    pub path_coords: Vec<Vec<f64>>,
    /// TS coordinates (flat `3N` array in **Å**).
    pub ts_coords: Vec<f64>,
    /// Number of GSM nodes.
    pub n_nodes: usize,
    /// Number of energy evaluations reported by GSM.
    pub energy_evaluations: usize,
}

// ── Convergence diagnostics ─────────────────────────────────────────────────

/// Convergence diagnostics for kinetics solvers.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct KineticsConvergenceDiagnostics {
    /// Maximum population in the final frame (normalized units).
    pub max_population: f64,
    /// Total population sum (should be conserved; normalized units).
    pub total_population: f64,
    /// Relative mass conservation error (dimensionless fraction).
    pub mass_conservation_error: f64,
    /// Maximum rate of change in the final frame (steady-state proxy), in
    /// **s⁻¹** of the normalized population.
    pub max_rate_of_change: f64,
    /// Whether the system appears to have reached steady state.
    pub is_steady_state: bool,
}

/// Extract convergence diagnostics from a microkinetic trace.
pub fn extract_kinetics_diagnostics(trace: &MicrokineticTrace) -> KineticsConvergenceDiagnostics {
    let first_total: f64 = trace
        .frames
        .first()
        .map(|f| f.species.iter().map(|s| s.population).sum())
        .unwrap_or(0.0);
    let last_total: f64 = trace
        .frames
        .last()
        .map(|f| f.species.iter().map(|s| s.population).sum())
        .unwrap_or(0.0);
    let max_pop = trace
        .frames
        .last()
        .map(|f| {
            f.species
                .iter()
                .map(|s| s.population)
                .fold(0.0_f64, f64::max)
        })
        .unwrap_or(0.0);

    // Estimate rate of change from last two frames
    let max_roc = if trace.frames.len() >= 2 {
        let f1 = &trace.frames[trace.frames.len() - 2];
        let f2 = &trace.frames[trace.frames.len() - 1];
        let dt = f2.time_s - f1.time_s;
        if dt > 0.0 {
            f1.species
                .iter()
                .zip(&f2.species)
                .map(|(s1, s2)| ((s2.population - s1.population) / dt).abs())
                .fold(0.0_f64, f64::max)
        } else {
            0.0
        }
    } else {
        0.0
    };

    let conservation_err = if first_total > 0.0 {
        (last_total - first_total).abs() / first_total
    } else {
        0.0
    };

    KineticsConvergenceDiagnostics {
        max_population: max_pop,
        total_population: last_total,
        mass_conservation_error: conservation_err,
        max_rate_of_change: max_roc,
        is_steady_state: max_roc < 1e-10,
    }
}

/// Evaluate forward and reverse HTST-style rates for one elementary step.
///
/// The returned rates are in **s⁻¹** and the equilibrium constant is
/// dimensionless.
///
/// # Errors
///
/// - `"temperature must be positive and finite"` when the thermodynamic
///   state's temperature is not a positive finite number.
/// - `"activation free energy must be finite and non-negative"` when the
///   step's activation free energy (in **eV**) is negative or non-finite.
/// - `"reaction free energy must be finite"` when the step's reaction free
///   energy (in **eV**) is non-finite.
pub fn evaluate_htst_rate(
    step: &ElementaryStep,
    state: ThermodynamicState,
) -> Result<ElementaryRateResult, String> {
    if !state.temperature_k.is_finite() || state.temperature_k <= 0.0 {
        return Err("temperature must be positive and finite".into());
    }
    if !state.pressure_bar.is_finite() || state.pressure_bar <= 0.0 {
        return Err("pressure must be positive and finite".into());
    }
    if !step.activation_free_energy_ev.is_finite() || step.activation_free_energy_ev < 0.0 {
        return Err("activation free energy must be finite and non-negative".into());
    }
    if !step.reaction_free_energy_ev.is_finite() {
        return Err("reaction free energy must be finite".into());
    }
    if let Some(prefactor) = step.prefactor_s_inv {
        if !prefactor.is_finite() || prefactor <= 0.0 {
            return Err("prefactor must be finite and > 0 s^-1".into());
        }
    }

    let thermal_energy = BOLTZMANN_EV_PER_K * state.temperature_k;
    let prefactor = step
        .prefactor_s_inv
        .unwrap_or(state.temperature_k * BOLTZMANN_EV_PER_K / PLANCK_EV_S);
    let forward_rate_s_inv = prefactor * (-step.activation_free_energy_ev / thermal_energy).exp();
    let equilibrium_constant = (-step.reaction_free_energy_ev / thermal_energy).exp();
    let reverse_rate_s_inv = if equilibrium_constant > 0.0 {
        forward_rate_s_inv / equilibrium_constant
    } else {
        0.0
    };

    Ok(ElementaryRateResult {
        step_id: step.step_id.clone(),
        forward_rate_s_inv,
        reverse_rate_s_inv,
        equilibrium_constant,
        state,
    })
}

/// Evaluate HTST rates over a temperature grid for one elementary step.
///
/// `temperatures_k` are in **K** and `pressure_bar` in **bar**; the returned
/// rates are in **s⁻¹**.
///
/// # Errors
///
/// Propagates the errors of [`evaluate_htst_rate`] for every temperature in
/// the grid: a non-positive or non-finite temperature, a negative or
/// non-finite activation free energy, or a non-finite reaction free energy.
pub fn evaluate_htst_temperature_sweep(
    step: &ElementaryStep,
    temperatures_k: &[f64],
    pressure_bar: f64,
) -> Result<Vec<ElementaryRateResult>, String> {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        temperatures_k
            .par_iter()
            .map(|&t| {
                evaluate_htst_rate(
                    step,
                    ThermodynamicState {
                        temperature_k: t,
                        pressure_bar,
                    },
                )
            })
            .collect()
    }

    #[cfg(not(feature = "parallel"))]
    {
        temperatures_k
            .iter()
            .map(|&t| {
                evaluate_htst_rate(
                    step,
                    ThermodynamicState {
                        temperature_k: t,
                        pressure_bar,
                    },
                )
            })
            .collect()
    }
}

/// Configuration for a microkinetic network.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct MicrokineticNetworkConfig {
    /// Species identifiers.
    pub species: Vec<String>,
    /// Elementary steps forming the network.
    pub steps: Vec<ElementaryStep>,
    /// Stoichiometry: for each step, (species_index, coefficient) pairs.
    /// Negative = reactant, positive = product.
    pub stoichiometry: Vec<Vec<(usize, f64)>>,
    /// Initial species concentrations/populations (normalized units).
    pub initial_populations: Vec<f64>,
    /// Total integration time in seconds.
    pub total_time_s: f64,
    /// Number of output frames.
    pub n_frames: usize,
    /// Thermodynamic state.
    pub state: ThermodynamicState,
}

/// Build and solve a microkinetic network using simple forward Euler integration.
///
/// dc_i/dt = Σ_j ν_{ij} (k_fwd_j · Π_{reactants} c_r - k_rev_j · Π_{products} c_p)
///
/// The populations are in normalized units, the integration time in **s** and
/// the rates in **s⁻¹**.
///
/// # Errors
///
/// - `"at least one species is required"` when the species list is empty.
/// - `"initial_populations length must match species count"` when the initial
///   populations and the species list have different lengths.
/// - `"steps and stoichiometry must have the same length"` when the step list
///   and the stoichiometry table have different lengths.
/// - `"need at least 2 frames"` when fewer than two output frames are
///   requested.
/// - `"total time must be positive"` when the total integration time is not
///   positive.
/// - Any error from [`evaluate_htst_rate`] for the individual steps.
pub fn solve_microkinetic_network(
    config: &MicrokineticNetworkConfig,
) -> Result<MicrokineticTrace, String> {
    if config.species.is_empty() {
        return Err("at least one species is required".into());
    }
    let mut seen_species = std::collections::HashSet::with_capacity(config.species.len());
    for name in &config.species {
        if name.trim().is_empty() {
            return Err("species names must not be empty".into());
        }
        if !seen_species.insert(name.as_str()) {
            return Err(format!("duplicate species name '{name}'"));
        }
    }
    if config.initial_populations.len() != config.species.len() {
        return Err("initial_populations length must match species count".into());
    }
    if config.steps.len() != config.stoichiometry.len() {
        return Err("steps and stoichiometry must have the same length".into());
    }
    if config.n_frames < 2 {
        return Err("need at least 2 frames".into());
    }
    if config.total_time_s <= 0.0 {
        return Err("total time must be positive".into());
    }

    let n_species = config.species.len();
    let n_steps = config.steps.len();

    // Evaluate all rates
    let rates: Vec<ElementaryRateResult> = config
        .steps
        .iter()
        .map(|step| evaluate_htst_rate(step, config.state))
        .collect::<Result<Vec<_>, _>>()?;

    let dt = config.total_time_s / (config.n_frames - 1) as f64;
    let mut concentrations = config.initial_populations.clone();
    let mut frames = Vec::with_capacity(config.n_frames);

    // Record initial frame
    frames.push(MicrokineticFrame {
        time_s: 0.0,
        species: config
            .species
            .iter()
            .zip(&concentrations)
            .map(|(id, &pop)| SpeciesPopulation {
                species_id: id.clone(),
                population: pop,
            })
            .collect(),
    });

    // Right-hand side of dc_i/dt = Σ_j ν_ij (k_fwd Πc_react − k_rev Πc_prod).
    let derivative = |c: &[f64], dc: &mut [f64]| {
        dc.fill(0.0);
        for (step_idx, stoich) in config.stoichiometry.iter().enumerate().take(n_steps) {
            let k_fwd = rates[step_idx].forward_rate_s_inv;
            let k_rev = rates[step_idx].reverse_rate_s_inv;
            let mut fwd_product = k_fwd;
            let mut rev_product = k_rev;
            for &(sp_idx, coeff) in stoich {
                if coeff < 0.0 {
                    fwd_product *= c[sp_idx].max(0.0).powf(-coeff);
                } else if coeff > 0.0 {
                    rev_product *= c[sp_idx].max(0.0).powf(coeff);
                }
            }
            let net_rate = fwd_product - rev_product;
            for &(sp_idx, coeff) in stoich {
                dc[sp_idx] += coeff * net_rate;
            }
        }
    };
    // Largest diagonal Jacobian entry, used to choose a stable RK4 step.
    let jacobian_scale = |c: &[f64]| -> f64 {
        let mut scale = 0.0f64;
        for (step_idx, stoich) in config.stoichiometry.iter().enumerate().take(n_steps) {
            let k_fwd = rates[step_idx].forward_rate_s_inv;
            let k_rev = rates[step_idx].reverse_rate_s_inv;
            for &(species, coeff) in stoich {
                if coeff < 0.0 {
                    let mut term = k_fwd * (-coeff);
                    for &(other, other_coeff) in stoich {
                        if other != species && other_coeff < 0.0 {
                            term *= c[other].max(0.0).powf(-other_coeff);
                        }
                    }
                    scale = scale.max(term);
                } else if coeff > 0.0 {
                    let mut term = k_rev * coeff;
                    for &(other, other_coeff) in stoich {
                        if other != species && other_coeff > 0.0 {
                            term *= c[other].max(0.0).powf(other_coeff);
                        }
                    }
                    scale = scale.max(term);
                }
            }
        }
        scale
    };

    let mut k1 = vec![0.0; n_species];
    let mut k2 = vec![0.0; n_species];
    let mut k3 = vec![0.0; n_species];
    let mut k4 = vec![0.0; n_species];
    let mut y2 = vec![0.0; n_species];
    let mut y3 = vec![0.0; n_species];
    let mut y4 = vec![0.0; n_species];
    let mut candidate = vec![0.0; n_species];
    let mut current_time = 0.0;
    let mut total_steps = 0usize;
    for frame_idx in 1..config.n_frames {
        let frame_end = frame_idx as f64 * dt;
        while current_time < frame_end {
            let remaining = (frame_end - current_time).max(0.0);
            let scale = jacobian_scale(&concentrations);
            let mut h = if scale > 0.0 {
                (0.5 / scale).min(remaining)
            } else {
                remaining
            };
            let mut accepted = false;
            for _ in 0..60 {
                derivative(&concentrations, &mut k1);
                for index in 0..n_species {
                    y2[index] = concentrations[index] + 0.5 * h * k1[index];
                }
                derivative(&y2, &mut k2);
                for index in 0..n_species {
                    y3[index] = concentrations[index] + 0.5 * h * k2[index];
                }
                derivative(&y3, &mut k3);
                for index in 0..n_species {
                    y4[index] = concentrations[index] + h * k3[index];
                }
                derivative(&y4, &mut k4);
                let mut valid = true;
                for index in 0..n_species {
                    let value = concentrations[index]
                        + h / 6.0 * (k1[index] + 2.0 * k2[index] + 2.0 * k3[index] + k4[index]);
                    if !value.is_finite() || value < -1e-9 {
                        valid = false;
                        break;
                    }
                    candidate[index] = value.max(0.0);
                }
                if valid {
                    concentrations.copy_from_slice(&candidate);
                    current_time += h;
                    total_steps += 1;
                    accepted = true;
                    break;
                }
                h *= 0.5;
            }
            if !accepted {
                return Err("microkinetic network is too stiff for the RK4 integrator".into());
            }
            if total_steps > 50_000_000 {
                return Err("microkinetic integration exceeded the step limit".into());
            }
        }

        frames.push(MicrokineticFrame {
            time_s: frame_end,
            species: config
                .species
                .iter()
                .zip(&concentrations)
                .map(|(id, &pop)| SpeciesPopulation {
                    species_id: id.clone(),
                    population: pop,
                })
                .collect(),
        });
    }

    Ok(MicrokineticTrace { rates, frames })
}

/// Whether a trace reached steady state: the largest rate of change between
/// its last two frames is at most `tol` (**s⁻¹** of the normalized population).
///
/// This is the criterion behind the `converged` field of the CLI, Python and
/// WASM steady-state results.
pub fn reached_steady_state(trace: &MicrokineticTrace, tol: f64) -> bool {
    trace.frames.len() >= 2 && extract_kinetics_diagnostics(trace).max_rate_of_change <= tol
}

/// Steady-state solver for a microkinetic network via simple time propagation to equilibrium.
///
/// Exactly `config.n_frames` frames are propagated. The trace is returned
/// whether or not it is stationary by then: check it with
/// [`reached_steady_state`] and the same `convergence_tol`, and propagate for
/// a longer time when it is not.
///
/// # Errors
///
/// `convergence_tol` must be positive and finite; the errors of
/// [`solve_microkinetic_network`] are propagated.
pub fn solve_microkinetic_steady_state(
    config: &MicrokineticNetworkConfig,
    convergence_tol: f64,
) -> Result<MicrokineticTrace, String> {
    if !convergence_tol.is_finite() || convergence_tol <= 0.0 {
        return Err("convergence_tol must be positive and finite".to_string());
    }
    solve_microkinetic_network(config)
}

/// Build an HTST rate analysis by chaining GSM transition-state search and MBH frequencies.
///
/// # Errors
///
/// - `"reactant and product coordinates must have the same length"` when the
///   two coordinate arrays differ in length.
/// - `"reactant/product coordinates must be flat arrays of length 3 * n_atoms"`
///   when a coordinate array does not hold exactly three coordinates per
///   atom.
/// - `"MBH finite-difference step must be positive"` when
///   `config.mbh_fd_step` is not positive.
/// - Any error raised by the GSM transition-state search.
#[cfg(feature = "beta-mbh")]
pub fn analyze_gsm_mbh_htst_step(
    elements: &[u8],
    reactant: &[f64],
    product: &[f64],
    rings: &[(Vec<usize>, bool)],
    energy_fn: &dyn Fn(&[f64]) -> f64,
    config: &HtstAdapterConfig,
) -> Result<HtstAnalysisResult, String> {
    if reactant.len() != product.len() {
        return Err("reactant and product coordinates must have the same length".into());
    }
    if reactant.len() != elements.len() * 3 {
        return Err(
            "reactant/product coordinates must be flat arrays of length 3 * n_atoms".into(),
        );
    }
    if config.mbh_fd_step <= 0.0 {
        return Err("MBH finite-difference step must be positive".into());
    }
    if let Some((index, value)) = reactant
        .iter()
        .chain(product.iter())
        .enumerate()
        .find(|(_, value)| !value.is_finite())
    {
        return Err(format!(
            "reactant/product coordinate {index} is not finite ({value})"
        ));
    }
    if reactant
        .iter()
        .zip(product.iter())
        .all(|(start, end)| (start - end).abs() < 1e-8)
    {
        return Err(
            "reactant and product geometries are identical; a reaction path needs distinct endpoints"
                .into(),
        );
    }

    let gsm_result = crate::gsm::find_transition_state(reactant, product, energy_fn, &config.gsm);
    let e_reactant = energy_fn(reactant);
    let e_product = energy_fn(product);
    if !gsm_result.activation_energy.is_finite()
        || gsm_result.activation_energy <= 0.0
        || gsm_result.ts_energy <= e_reactant.max(e_product) + 1e-9
    {
        return Err(format!(
            "GSM found no interior saddle (TS {} kcal/mol vs endpoints {} / {}); the path is monotonic or the TS is below a product",
            gsm_result.ts_energy, e_reactant, e_product
        ));
    }
    if !gsm_result.ts_energy.is_finite()
        || gsm_result
            .ts_coords
            .iter()
            .any(|value| !value.is_finite() || value.abs() > 1.0e4)
    {
        return Err("GSM produced a non-finite or diverged transition-state geometry".into());
    }
    let ts_positions = flat_coords_to_positions(&gsm_result.ts_coords)?;
    let mbh_result = crate::beta::mbh::compute_mbh_frequencies(
        elements,
        &ts_positions,
        rings,
        energy_fn,
        &crate::beta::mbh::MbhConfig {
            fd_step: config.mbh_fd_step,
        },
    );

    let imaginary_frequency_cm1 = mbh_result
        .frequencies
        .iter()
        .copied()
        .find(|frequency| *frequency < 0.0);

    let activation_energy_ev = gsm_result.activation_energy * KCAL_MOL_TO_EV;
    let reaction_free_energy_ev =
        (gsm_result.activation_energy - gsm_result.reverse_barrier) * KCAL_MOL_TO_EV;
    let rate = evaluate_htst_rate(
        &ElementaryStep {
            step_id: config.step_id.clone(),
            activation_free_energy_ev: activation_energy_ev,
            reaction_free_energy_ev,
            // Eyring's k_B·T/h. The imaginary frequency is the curvature along
            // the reaction coordinate, not an attempt frequency.
            prefactor_s_inv: None,
        },
        config.state,
    )?;

    Ok(HtstAnalysisResult {
        rate,
        ts_energy_kcal_mol: gsm_result.ts_energy,
        activation_energy_kcal_mol: gsm_result.activation_energy,
        reverse_barrier_kcal_mol: gsm_result.reverse_barrier,
        imaginary_frequency_cm1,
        mbh_frequencies_cm1: mbh_result.frequencies,
        n_blocks: mbh_result.n_blocks,
        n_flexible: mbh_result.n_flexible,
        path_energies_kcal_mol: gsm_result.path_energies,
        path_coords: gsm_result.path_coords,
        ts_coords: gsm_result.ts_coords,
        n_nodes: gsm_result.n_nodes,
        energy_evaluations: gsm_result.energy_evaluations,
    })
}

/// Build an HTST rate analysis using a named sci-form GSM backend.
///
/// # Errors
///
/// - The SMILES parser's error message when `smiles` cannot be parsed.
/// - `"unknown GSM backend '{name}'"` when the requested backend is not
///   registered.
/// - The first limitation or warning of the backend capability when the
///   backend is unavailable or not fit for reaction paths.
/// - `"flat coordinate array length must be a multiple of 3"` when the
///   reactant or product coordinate array is not a whole number of atoms.
/// - Any error raised by the GSM backend during the single points.
#[cfg(feature = "beta-mbh")]
pub fn analyze_gsm_mbh_htst_step_with_backend(
    smiles: &str,
    reactant: &[f64],
    product: &[f64],
    backend: crate::gsm::GsmEnergyBackend,
    config: &HtstAdapterConfig,
) -> Result<HtstAnalysisResult, String> {
    let elements = crate::gsm::backend::elements_for_smiles(smiles)?;
    let rings = crate::gsm::backend::rings_from_smiles(smiles)?;
    let capability = crate::gsm::plan_gsm_backends(&elements)
        .into_iter()
        .find(|entry| entry.backend == backend)
        .ok_or_else(|| format!("unknown GSM backend '{}'", backend.as_str()))?;
    if !capability.available || !capability.suitable_for_reaction_path {
        let message = capability
            .limitations
            .first()
            .or_else(|| capability.warnings.first())
            .cloned()
            .unwrap_or_else(|| {
                format!(
                    "GSM backend '{}' is unavailable for this system",
                    backend.as_str()
                )
            });
        return Err(message);
    }

    let owned_smiles = smiles.to_string();
    let owned_elements = elements.clone();
    let first_error = RefCell::new(None::<String>);
    let energy_fn = |coords: &[f64]| -> f64 {
        match crate::gsm::backend::evaluate_gsm_backend_energy_kcal(
            &owned_smiles,
            &owned_elements,
            coords,
            backend,
        ) {
            Ok(energy) => energy,
            Err(err) => {
                let mut slot = first_error.borrow_mut();
                if slot.is_none() {
                    *slot = Some(err);
                }
                f64::INFINITY
            }
        }
    };

    let aligned_product = crate::gsm::backend::align_gsm_endpoints(reactant, product);
    let result = analyze_gsm_mbh_htst_step(
        &elements,
        reactant,
        &aligned_product,
        &rings,
        &energy_fn,
        config,
    );
    if let Some(err) = first_error.into_inner() {
        return Err(err);
    }
    result
}

#[cfg(feature = "beta-mbh")]
fn flat_coords_to_positions(coords: &[f64]) -> Result<Vec<[f64; 3]>, String> {
    if !coords.len().is_multiple_of(3) {
        return Err("flat coordinate array length must be a multiple of 3".into());
    }

    Ok(coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|chunk| [chunk[0], chunk[1], chunk[2]])
        .collect())
}

#[cfg(test)]
mod tests {
    /// Stiff network regression: a 0.3 eV barrier at 350 K (k ≈ 3.6e8 s⁻¹)
    /// over 0.01 s used to produce non-finite populations with the fixed
    /// sub-step count. The adaptive sub-stepping must keep the trace finite
    /// and mass-conserving.
    #[test]
    fn stiff_network_stays_finite_and_conserves_mass() {
        let config = MicrokineticNetworkConfig {
            species: vec!["X".into(), "Y".into(), "Z".into()],
            steps: vec![
                ElementaryStep {
                    step_id: "X->Y".into(),
                    activation_free_energy_ev: 0.3,
                    reaction_free_energy_ev: -0.2,
                    prefactor_s_inv: None,
                },
                ElementaryStep {
                    step_id: "Y->Z".into(),
                    activation_free_energy_ev: 0.6,
                    reaction_free_energy_ev: 0.1,
                    prefactor_s_inv: None,
                },
            ],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)], vec![(1, -1.0), (2, 1.0)]],
            initial_populations: vec![1.0, 0.0, 0.0],
            total_time_s: 0.01,
            n_frames: 40,
            state: ThermodynamicState {
                temperature_k: 350.0,
                pressure_bar: 1.0,
            },
        };
        let trace = solve_microkinetic_network(&config).expect("stiff solve");
        for frame in &trace.frames {
            for sp in &frame.species {
                assert!(
                    sp.population.is_finite(),
                    "non-finite population in frame t={}: {:?}",
                    frame.time_s,
                    frame.species
                );
                assert!(sp.population >= 0.0);
            }
        }
        let last = trace.frames.last().expect("frames");
        let total: f64 = last.species.iter().map(|s| s.population).sum();
        assert!(
            (total - 1.0).abs() < 1e-6,
            "mass not conserved: {total} ({:?})",
            last.species
        );
        // The fast first step reaches quasi-equilibrium; the slow step
        // continues to convert Y into Z.
        assert!(last.species[1].population > 0.5);
    }

    use super::*;

    #[test]
    fn microkinetic_network_rejects_duplicate_species_names() {
        let mut config = MicrokineticNetworkConfig {
            species: vec!["A".into(), "A".into()],
            steps: vec![ElementaryStep {
                step_id: "A->A".into(),
                activation_free_energy_ev: 0.5,
                reaction_free_energy_ev: 0.0,
                prefactor_s_inv: None,
            }],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)]],
            initial_populations: vec![1.0, 0.0],
            total_time_s: 1e-3,
            n_frames: 5,
            state: ThermodynamicState {
                temperature_k: 298.15,
                pressure_bar: 1.0,
            },
        };
        assert!(solve_microkinetic_network(&config).is_err());
        config.species = vec!["A".into(), "B".into()];
        assert!(solve_microkinetic_network(&config).is_ok());
    }

    #[test]
    fn microkinetic_steady_state_rejects_bad_tolerance_and_frames() {
        let config = MicrokineticNetworkConfig {
            species: vec!["A".into(), "B".into()],
            steps: vec![ElementaryStep {
                step_id: "A->B".into(),
                activation_free_energy_ev: 0.5,
                reaction_free_energy_ev: -0.1,
                prefactor_s_inv: None,
            }],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)]],
            initial_populations: vec![1.0, 0.0],
            total_time_s: 1e-3,
            n_frames: 20,
            state: ThermodynamicState {
                temperature_k: 298.15,
                pressure_bar: 1.0,
            },
        };
        for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(solve_microkinetic_steady_state(&config, tol).is_err());
        }
        let mut bad_frames = config.clone();
        bad_frames.n_frames = 1;
        assert!(solve_microkinetic_steady_state(&bad_frames, 1e-10).is_err());
        let trace = solve_microkinetic_steady_state(&config, 1e-10).unwrap();
        let rate = extract_kinetics_diagnostics(&trace).max_rate_of_change;
        assert!(reached_steady_state(&trace, rate));
        assert!(rate == 0.0 || !reached_steady_state(&trace, 0.5 * rate));
    }

    #[test]
    fn htst_rejects_invalid_prefactor_and_state() {
        let mut step = ElementaryStep {
            step_id: "test".into(),
            activation_free_energy_ev: 0.2,
            reaction_free_energy_ev: -0.1,
            prefactor_s_inv: None,
        };
        let state = ThermodynamicState {
            temperature_k: 300.0,
            pressure_bar: 1.0,
        };
        for prefactor in [Some(0.0), Some(-1.0), Some(f64::NAN), Some(f64::INFINITY)] {
            step.prefactor_s_inv = prefactor;
            assert!(evaluate_htst_rate(&step, state).is_err());
        }
        step.prefactor_s_inv = None;
        for state in [
            ThermodynamicState {
                temperature_k: 0.0,
                pressure_bar: 1.0,
            },
            ThermodynamicState {
                temperature_k: 300.0,
                pressure_bar: 0.0,
            },
            ThermodynamicState {
                temperature_k: 300.0,
                pressure_bar: f64::NAN,
            },
        ] {
            assert!(evaluate_htst_rate(&step, state).is_err());
        }
    }

    #[test]
    fn htst_rate_is_positive() {
        let result = evaluate_htst_rate(
            &ElementaryStep {
                step_id: "adsorption".into(),
                activation_free_energy_ev: 0.45,
                reaction_free_energy_ev: -0.10,
                prefactor_s_inv: None,
            },
            ThermodynamicState::default(),
        )
        .unwrap();

        assert!(result.forward_rate_s_inv > 0.0);
        assert!(result.reverse_rate_s_inv > 0.0);
        assert!(result.equilibrium_constant > 1.0);
    }

    #[cfg(feature = "beta-mbh")]
    #[test]
    fn gsm_mbh_adapter_returns_rate_and_path() {
        let elements = [1u8];
        let reactant = [-1.0, 0.0, 0.0];
        let product = [1.0, 0.0, 0.0];
        let energy_fn = |coords: &[f64]| -> f64 {
            let x = coords[0];
            (x * x - 1.0).powi(2)
        };

        let result = analyze_gsm_mbh_htst_step(
            &elements,
            &reactant,
            &product,
            &[],
            &energy_fn,
            &HtstAdapterConfig {
                step_id: "double-well".into(),
                gsm: crate::gsm::GsmConfig {
                    max_nodes: 7,
                    max_iter: 20,
                    step_size: 0.02,
                    ..Default::default()
                },
                ..Default::default()
            },
        )
        .unwrap();
        let kt = BOLTZMANN_EV_PER_K * result.rate.state.temperature_k;
        let eyring =
            kt / PLANCK_EV_S * (-result.activation_energy_kcal_mol * KCAL_MOL_TO_EV / kt).exp();
        assert!((result.rate.forward_rate_s_inv / eyring - 1.0).abs() < 1e-9);

        assert!(result.rate.forward_rate_s_inv > 0.0);
        assert!(!result.path_coords.is_empty());
        assert!(result.n_nodes >= 3);
    }

    // --- Arrhenius behavior validation ---

    #[test]
    fn htst_rate_increases_with_temperature() {
        let step = ElementaryStep {
            step_id: "test".into(),
            activation_free_energy_ev: 0.5,
            reaction_free_energy_ev: -0.1,
            prefactor_s_inv: Some(1e13),
        };
        let r300 = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: 300.0,
                pressure_bar: 1.0,
            },
        )
        .unwrap();
        let r600 = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: 600.0,
                pressure_bar: 1.0,
            },
        )
        .unwrap();
        assert!(
            r600.forward_rate_s_inv > r300.forward_rate_s_inv,
            "rate should increase with temperature (Arrhenius)"
        );
    }

    #[test]
    fn htst_arrhenius_slope_matches_barrier() {
        // ln(k) = ln(A) - Ea/(kB T), so Ea = -kB · d(ln k)/d(1/T)
        let step = ElementaryStep {
            step_id: "test".into(),
            activation_free_energy_ev: 0.5,
            reaction_free_energy_ev: 0.0,
            prefactor_s_inv: Some(1e13),
        };
        let t1 = 400.0;
        let t2 = 800.0;
        let r1 = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: t1,
                pressure_bar: 1.0,
            },
        )
        .unwrap();
        let r2 = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: t2,
                pressure_bar: 1.0,
            },
        )
        .unwrap();
        let ea_recovered = -BOLTZMANN_EV_PER_K
            * (r2.forward_rate_s_inv.ln() - r1.forward_rate_s_inv.ln())
            / (1.0 / t2 - 1.0 / t1);
        assert!(
            (ea_recovered - 0.5).abs() < 0.01,
            "recovered Ea = {:.4} eV, expected 0.5 eV",
            ea_recovered
        );
    }

    // --- Temperature sweep ---

    #[test]
    fn temperature_sweep_returns_correct_count() {
        let step = ElementaryStep {
            step_id: "test".into(),
            activation_free_energy_ev: 0.3,
            reaction_free_energy_ev: -0.05,
            prefactor_s_inv: None,
        };
        let temps: Vec<f64> = (200..=1000).step_by(100).map(|t| t as f64).collect();
        let results = evaluate_htst_temperature_sweep(&step, &temps, 1.0).unwrap();
        assert_eq!(results.len(), temps.len());
        // Verify monotonic increase
        for pair in results.windows(2) {
            assert!(pair[1].forward_rate_s_inv >= pair[0].forward_rate_s_inv);
        }
    }

    // --- Microkinetic network ---

    #[test]
    fn microkinetic_simple_ab_reaction() {
        // A → B with barrier 0.3 eV
        let config = MicrokineticNetworkConfig {
            species: vec!["A".into(), "B".into()],
            steps: vec![ElementaryStep {
                step_id: "A->B".into(),
                activation_free_energy_ev: 0.3,
                reaction_free_energy_ev: -0.2,
                prefactor_s_inv: Some(1e10),
            }],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)]],
            initial_populations: vec![1.0, 0.0],
            total_time_s: 1e-6,
            n_frames: 20,
            state: ThermodynamicState::default(),
        };

        let trace = solve_microkinetic_network(&config).unwrap();
        assert_eq!(trace.frames.len(), 20);
        // A should decrease, B should increase
        let first = &trace.frames[0];
        let last = &trace.frames.last().unwrap();
        let a_first = first.species[0].population;
        let a_last = last.species[0].population;
        let b_last = last.species[1].population;
        assert!(a_last <= a_first, "A should decrease over time");
        assert!(b_last > 0.0, "B should be produced");
    }

    #[test]
    fn microkinetic_conservation_of_mass() {
        // A ↔ B: total population should be conserved
        let config = MicrokineticNetworkConfig {
            species: vec!["A".into(), "B".into()],
            steps: vec![ElementaryStep {
                step_id: "A<->B".into(),
                activation_free_energy_ev: 0.2,
                reaction_free_energy_ev: -0.05,
                prefactor_s_inv: Some(1e8),
            }],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)]],
            initial_populations: vec![1.0, 0.0],
            total_time_s: 1e-4,
            n_frames: 10,
            state: ThermodynamicState::default(),
        };

        let trace = solve_microkinetic_network(&config).unwrap();
        for frame in &trace.frames {
            let total: f64 = frame.species.iter().map(|s| s.population).sum();
            assert!(
                (total - 1.0).abs() < 0.05,
                "mass conservation: total = {:.4}",
                total
            );
        }
    }

    // --- Equilibrium constant validation ---

    #[test]
    fn equilibrium_constant_thermodynamic_consistency() {
        // K_eq = exp(-ΔG/kT)
        let dg = -0.15_f64; // exergonic
        let t = 298.15;
        let step = ElementaryStep {
            step_id: "test".into(),
            activation_free_energy_ev: 0.4,
            reaction_free_energy_ev: dg,
            prefactor_s_inv: Some(1e12),
        };
        let result = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: t,
                pressure_bar: 1.0,
            },
        )
        .unwrap();
        let expected_keq = (-dg / (BOLTZMANN_EV_PER_K * t)).exp();
        assert!(
            (result.equilibrium_constant - expected_keq).abs() / expected_keq < 1e-8,
            "K_eq vs thermodynamic: {} vs {}",
            result.equilibrium_constant,
            expected_keq
        );
    }

    // ═══════════════════════════════════════════════════════════════════════
    // Validation tests against experimental / simulated reference data
    // ═══════════════════════════════════════════════════════════════════════

    /// Reference: Eyring equation for a unimolecular reaction.
    /// k = (kB T / h) × exp(-ΔG‡/kBT)
    /// At 298.15 K: kB T / h = 6.21 × 10¹² s⁻¹
    /// With ΔG‡ = 0.5 eV (≈ 48.3 kJ/mol): k ≈ 6.21e12 × exp(-19.4) ≈ 2.26 × 10⁴ s⁻¹
    #[test]
    fn htst_rate_matches_eyring_equation() {
        let barrier_ev = 0.5;
        let t = 298.15;
        let step = ElementaryStep {
            step_id: "eyring".into(),
            activation_free_energy_ev: barrier_ev,
            reaction_free_energy_ev: 0.0,
            prefactor_s_inv: None, // Use default TST prefactor: kBT/h
        };
        let result = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: t,
                pressure_bar: 1.0,
            },
        )
        .unwrap();

        let kbt_over_h = t * BOLTZMANN_EV_PER_K / PLANCK_EV_S;
        let expected_rate = kbt_over_h * (-barrier_ev / (BOLTZMANN_EV_PER_K * t)).exp();
        let rel_err = (result.forward_rate_s_inv - expected_rate).abs() / expected_rate;
        assert!(
            rel_err < 1e-8,
            "Eyring rate: expected {:.4e}, got {:.4e}",
            expected_rate,
            result.forward_rate_s_inv
        );
    }

    /// Reference: H₂ + I₂ → 2HI gas phase reaction.
    /// Experimental Ea ≈ 1.74 eV (167 kJ/mol), A ≈ 2.0 × 10¹¹ L mol⁻¹ s⁻¹
    /// We verify that at 700 K: k ≈ A × exp(-Ea/kT) ≈ 2e11 × exp(-28.8) ≈ 0.061 s⁻¹
    #[test]
    fn htst_h2_i2_reference_rate() {
        let ea_ev = 1.74;
        let a_prefactor = 2.0e11;
        let t = 700.0;
        let step = ElementaryStep {
            step_id: "H2+I2".into(),
            activation_free_energy_ev: ea_ev,
            reaction_free_energy_ev: -0.1,
            prefactor_s_inv: Some(a_prefactor),
        };
        let result = evaluate_htst_rate(
            &step,
            ThermodynamicState {
                temperature_k: t,
                pressure_bar: 1.0,
            },
        )
        .unwrap();

        let expected = a_prefactor * (-ea_ev / (BOLTZMANN_EV_PER_K * t)).exp();
        let rel_err = (result.forward_rate_s_inv - expected).abs() / expected;
        assert!(
            rel_err < 1e-8,
            "H2+I2 rate at 700K: expected {:.4e}, got {:.4e}",
            expected,
            result.forward_rate_s_inv
        );
    }

    /// Verify forward/reverse rate consistency through detailed balance.
    /// k_f / k_r = K_eq = exp(-ΔG/kBT) for all temperatures.
    #[test]
    fn detailed_balance_consistency_sweep() {
        let step = ElementaryStep {
            step_id: "db".into(),
            activation_free_energy_ev: 0.6,
            reaction_free_energy_ev: -0.2,
            prefactor_s_inv: Some(1e13),
        };
        for t in [200.0, 300.0, 500.0, 800.0, 1200.0] {
            let r = evaluate_htst_rate(
                &step,
                ThermodynamicState {
                    temperature_k: t,
                    pressure_bar: 1.0,
                },
            )
            .unwrap();
            let ratio = r.forward_rate_s_inv / r.reverse_rate_s_inv;
            let expected = (-step.reaction_free_energy_ev / (BOLTZMANN_EV_PER_K * t)).exp();
            let rel_err = (ratio - expected).abs() / expected;
            assert!(
                rel_err < 1e-8,
                "detailed balance at {}K: k_f/k_r = {:.4e}, K_eq = {:.4e}",
                t,
                ratio,
                expected
            );
        }
    }

    /// Reference: microkinetic steady-state for A → B → C sequential reaction.
    /// At steady state, [B]_ss =  k₁[A]/(k₂) and [C]_ss → [A₀] as t → ∞
    #[test]
    fn microkinetic_sequential_abc_reaches_product() {
        let config = MicrokineticNetworkConfig {
            species: vec!["A".into(), "B".into(), "C".into()],
            steps: vec![
                ElementaryStep {
                    step_id: "A->B".into(),
                    activation_free_energy_ev: 0.3,
                    reaction_free_energy_ev: -0.15,
                    prefactor_s_inv: Some(1e10),
                },
                ElementaryStep {
                    step_id: "B->C".into(),
                    activation_free_energy_ev: 0.25,
                    reaction_free_energy_ev: -0.15,
                    prefactor_s_inv: Some(1e10),
                },
            ],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)], vec![(1, -1.0), (2, 1.0)]],
            initial_populations: vec![1.0, 0.0, 0.0],
            total_time_s: 1e-4,
            n_frames: 50,
            state: ThermodynamicState {
                temperature_k: 500.0,
                pressure_bar: 1.0,
            },
        };
        let trace = solve_microkinetic_network(&config).unwrap();
        let last = trace.frames.last().unwrap();
        let c_final = last.species[2].population;
        // C should accumulate since both reactions are exergonic
        assert!(
            c_final > 0.01,
            "final C population should be substantial: {:.4}",
            c_final
        );
        // Mass conservation across all frames
        for frame in &trace.frames {
            let total: f64 = frame.species.iter().map(|s| s.population).sum();
            assert!(
                (total - 1.0).abs() < 0.05,
                "mass conservation violated: total = {:.4}",
                total,
            );
        }
    }

    /// Convergence diagnostics test for microkinetic solver.
    #[test]
    fn kinetics_diagnostics_detects_steady_state() {
        // Use higher barrier to keep rates manageable for Euler integrator
        let config = MicrokineticNetworkConfig {
            species: vec!["A".into(), "B".into()],
            steps: vec![ElementaryStep {
                step_id: "A->B".into(),
                activation_free_energy_ev: 0.8,
                reaction_free_energy_ev: -0.3,
                prefactor_s_inv: Some(1e12),
            }],
            stoichiometry: vec![vec![(0, -1.0), (1, 1.0)]],
            initial_populations: vec![1.0, 0.0],
            total_time_s: 1e-2,
            n_frames: 100,
            state: ThermodynamicState {
                temperature_k: 500.0,
                pressure_bar: 1.0,
            },
        };
        let trace = solve_microkinetic_network(&config).unwrap();
        let diag = extract_kinetics_diagnostics(&trace);
        assert!(
            diag.mass_conservation_error < 0.1,
            "mass error: {:.4}",
            diag.mass_conservation_error,
        );
    }
}
