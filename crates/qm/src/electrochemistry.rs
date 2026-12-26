//! Thermodynamic-cycle electrochemistry: solution pKa and redox potentials.
//!
//! The workflow is explicit: the caller supplies the two molecular states
//! (acid/conjugate base or oxidised/reduced form). Each state is embedded into
//! conformers, evaluated with a closed-shell SCF, and solvated with ALPB. The
//! resulting electronic-plus-solvation energies enter a thermodynamic cycle.
//!
//! # Relative versus absolute values
//!
//! Absolute pKa and redox potentials require a solvation free energy for the
//! proton or electron and inherit the systematic error of the electronic
//! structure method. The recommended workflow is therefore a **relative**
//! cycle against a reference couple with a known experimental value: the part
//! of the error common to both couples cancels. Absolute values are still available, but
//! the result carries the convention and a warning in [`PkaResult::notes`] or
//! [`RedoxResult::notes`].
//!
//! # Units and conventions
//!
//! * energies are in **kcal/mol**;
//! * temperature is in **kelvin**;
//! * pKa is dimensionless;
//! * potentials are in **volt**;
//! * the default proton solvation free energy is **-265.9 kcal/mol**, for the
//!   transfer from a 1 mol/L gas to a 1 mol/L solution;
//! * the gas-phase free energy of the proton (**-6.28 kcal/mol** at 298.15 K and
//!   1 atm, **-4.39 kcal/mol** at 1 mol/L) is added to the deprotonation energy;
//! * the default absolute potential of the standard hydrogen electrode is
//!   **4.44 V**.
//!
//! # Accuracy
//!
//! The default electronic method is HF/STO-3G because it supports charged
//! closed-shell states at a low cost. This is
//! a fast first-principles screening model, not a claim of chemical accuracy.
//! On seven acids relative to acetic acid the mean pKa error is about 3 units
//! (formic acid: 1.2 against 3.75). It comes from the gas-phase energy of the
//! minimal basis: relaxing the geometries with GFN2-xTB leaves it unchanged.
//! The result reports the conformer spread, the method and the exact
//! conventions used.
//!
//! The error of a continuum solvent on an ion depends on its class, not on its
//! substituents, and a better basis does not remove it (PBE0/6-31+G* with SMD keeps
//! 1.3 units on four carboxylic acids). [`compute_calibrated_pka`] corrects it with one line
//! per class, fitted to measured acids.

use serde::{Deserialize, Serialize};

use crate::error::SciFormError;
use crate::solvation_alpb::AlpbConfig;

/// Conversion factor: one electron-volt in kcal/mol.
pub const EV_TO_KCAL_MOL: f64 = 23.060_548_867;

/// Conversion factor: one Hartree in kcal/mol.
pub const HARTREE_TO_KCAL_MOL: f64 = 627.509_474_063_1;

/// Molar gas constant in kcal/(mol·K).
pub const R_KCAL_PER_MOL_K: f64 = 0.001_987_204_258;

/// Faraday constant in kcal/(mol·V).
pub const FARADAY_KCAL_PER_MOL_V: f64 = 23.060_548_867;

/// Default solvation free energy of a proton in water, in kcal/mol.
pub const DEFAULT_PROTON_SOLVATION_KCAL_MOL: f64 = -265.9;

/// Default absolute potential of the standard hydrogen electrode, in volt.
pub const DEFAULT_SHE_ABSOLUTE_POTENTIAL_V: f64 = 4.44;

/// Electronic-structure backend for the electrochemistry workflow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ElectrochemistryMethod {
    /// Closed-shell UHF/STO-3G. Supports charged states; the default.
    Uhf,
    /// GFN2-xTB at the geometry relaxed with the same method. Closed-shell molecules and ions.
    Xtb,
    /// PBE0/3-21G KS-DFT with a medium Becke grid and density damping.
    ///
    /// Split-valence is the accuracy-oriented choice for the pKa cycle. This
    /// path is slower than UHF and is intended for the validation benchmark,
    /// not as a default.
    #[cfg(feature = "alpha-dft-hybrid")]
    Pbe0,
}

/// How the conformer energies are condensed into one state energy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConformerStatistic {
    /// Use the lowest-energy conformer.
    Minimum,
    /// Use the Boltzmann average at the configured temperature.
    Boltzmann,
}

/// Configuration for the pKa and redox workflows.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ElectrochemistryConfig {
    /// Electronic-structure backend.
    pub method: ElectrochemistryMethod,
    /// Solvent dielectric constant (water is 78.5).
    pub solvent_dielectric: f64,
    /// SASA probe radius in Å.
    pub probe_radius: f64,
    /// Non-polar surface tension in kcal/(mol·Å²).
    pub surface_tension: f64,
    /// Temperature in K.
    pub temperature_k: f64,
    /// Number of embedding attempts per state.
    pub n_conformers: usize,
    /// Base seed for conformer generation.
    pub seed: u64,
    /// Solvation free energy of a proton in the chosen solvent, kcal/mol.
    pub proton_solvation_kcal_mol: f64,
    /// Absolute potential of the reference hydrogen electrode, volt.
    pub she_absolute_potential_v: f64,
    /// Conformer condensation rule.
    pub conformer_statistic: ConformerStatistic,
}

impl Default for ElectrochemistryConfig {
    fn default() -> Self {
        Self {
            method: ElectrochemistryMethod::Uhf,
            solvent_dielectric: 78.5,
            probe_radius: 1.4,
            surface_tension: 0.005,
            temperature_k: 298.15,
            n_conformers: 1,
            seed: 42,
            proton_solvation_kcal_mol: DEFAULT_PROTON_SOLVATION_KCAL_MOL,
            she_absolute_potential_v: DEFAULT_SHE_ABSOLUTE_POTENTIAL_V,
            conformer_statistic: ConformerStatistic::Minimum,
        }
    }
}

impl ElectrochemistryConfig {
    fn alpb(&self) -> AlpbConfig {
        AlpbConfig {
            solvent_dielectric: self.solvent_dielectric,
            probe_radius: self.probe_radius,
            surface_tension: self.surface_tension,
        }
    }

    fn validate(&self) -> Result<(), SciFormError> {
        if !self.solvent_dielectric.is_finite() || self.solvent_dielectric < 1.0 {
            return Err(SciFormError::validation(
                "solvent_dielectric must be finite and >= 1.0",
            ));
        }
        if !self.probe_radius.is_finite() || self.probe_radius < 0.0 {
            return Err(SciFormError::validation(
                "probe_radius must be finite and >= 0",
            ));
        }
        if !self.surface_tension.is_finite() || self.surface_tension < 0.0 {
            return Err(SciFormError::validation(
                "surface_tension must be finite and >= 0",
            ));
        }
        if !self.temperature_k.is_finite() || self.temperature_k <= 0.0 {
            return Err(SciFormError::validation(
                "temperature_k must be finite and > 0",
            ));
        }
        if !self.proton_solvation_kcal_mol.is_finite() {
            return Err(SciFormError::validation(
                "proton_solvation_kcal_mol must be finite",
            ));
        }
        if !self.she_absolute_potential_v.is_finite() {
            return Err(SciFormError::validation(
                "she_absolute_potential_v must be finite",
            ));
        }
        if self.n_conformers == 0 {
            return Err(SciFormError::validation("n_conformers must be >= 1"));
        }
        Ok(())
    }
}

/// A reference acid with a known experimental pKa.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PkaReference {
    /// Reference acid SMILES.
    pub acid_smiles: String,
    /// Reference conjugate-base SMILES.
    pub base_smiles: String,
    /// Experimental pKa of the reference acid.
    pub pka: f64,
}

impl PkaReference {
    /// Acetic acid in water, pKa 4.76 at 298.15 K.
    pub fn acetic_acid() -> Self {
        Self {
            acid_smiles: "CC(=O)O".to_string(),
            base_smiles: "CC(=O)[O-]".to_string(),
            pka: 4.76,
        }
    }
}

/// A reference redox couple with a known experimental potential.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RedoxReference {
    /// Oxidised SMILES.
    pub oxidized_smiles: String,
    /// Reduced SMILES.
    pub reduced_smiles: String,
    /// Number of electrons in the reference couple.
    pub n_electrons: u32,
    /// Experimental potential versus the configured reference electrode, volt.
    pub potential_v: f64,
}

/// One conformer of a molecular state with its energy decomposition.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ConformerEnergy {
    /// Electronic energy in kcal/mol.
    pub electronic_kcal_mol: f64,
    /// ALPB total solvation energy in kcal/mol.
    pub solvation_kcal_mol: f64,
    /// Sum of the two terms in kcal/mol.
    pub total_kcal_mol: f64,
    /// Mulliken charges of the conformer, in elementary charge.
    pub mulliken_charges: Vec<f64>,
    /// Flat xyz coordinates in Å.
    pub coords: Vec<f64>,
}

/// Energy summary for one molecular state.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StateEnergy {
    /// Input SMILES.
    pub smiles: String,
    /// Total formal charge parsed from the SMILES.
    pub charge: i32,
    /// Element atomic numbers.
    pub elements: Vec<u8>,
    /// Number of successful conformers.
    pub n_conformers: usize,
    /// All successful conformer energies, in kcal/mol.
    pub conformers: Vec<ConformerEnergy>,
    /// Lowest conformer energy in kcal/mol.
    pub minimum_kcal_mol: f64,
    /// Boltzmann-average conformer energy in kcal/mol.
    pub boltzmann_kcal_mol: f64,
    /// Energy selected by [`ConformerStatistic`], in kcal/mol.
    pub selected_kcal_mol: f64,
    /// Spread between the lowest and highest successful conformer, kcal/mol.
    pub spread_kcal_mol: f64,
    /// Mulliken charges of the selected conformer.
    pub selected_charges: Vec<f64>,
}

/// Summary of the reference acid used by a relative pKa.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PkaReferenceResult {
    /// Reference acid SMILES.
    pub acid_smiles: String,
    /// Reference base SMILES.
    pub base_smiles: String,
    /// Reference pKa supplied by the caller.
    pub pka: f64,
    /// Reference acid state energy.
    pub acid: StateEnergy,
    /// Reference base state energy.
    pub base: StateEnergy,
    /// Reference deprotonation free energy in kcal/mol.
    pub delta_g_kcal_mol: f64,
}

/// Result of a pKa thermodynamic cycle.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PkaResult {
    /// Acid SMILES (HA).
    pub acid_smiles: String,
    /// Conjugate-base SMILES (A-).
    pub base_smiles: String,
    /// Acid state energy.
    pub acid: StateEnergy,
    /// Base state energy.
    pub base: StateEnergy,
    /// Target deprotonation free energy in kcal/mol.
    pub delta_g_kcal_mol: f64,
    /// Predicted pKa.
    pub pka: f64,
    /// True when the pKa is relative to a reference acid.
    pub relative: bool,
    /// Reference acid, when the relative workflow was used.
    pub reference: Option<PkaReferenceResult>,
    /// Temperature in K.
    pub temperature_k: f64,
    /// Proton solvation free energy used in the absolute cycle, kcal/mol.
    pub proton_solvation_kcal_mol: f64,
    /// Human-readable notes and caveats.
    pub notes: Vec<String>,
}

/// Summary of the reference couple used by a relative redox potential.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RedoxReferenceResult {
    /// Oxidised SMILES.
    pub oxidized_smiles: String,
    /// Reduced SMILES.
    pub reduced_smiles: String,
    /// Reference potential supplied by the caller, volt.
    pub potential_v: f64,
    /// Reference oxidised state.
    pub oxidized: StateEnergy,
    /// Reference reduced state.
    pub reduced: StateEnergy,
    /// Reference reaction free energy in kcal/mol.
    pub delta_g_kcal_mol: f64,
}

/// Result of a redox thermodynamic cycle.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RedoxResult {
    /// Oxidised SMILES.
    pub oxidized_smiles: String,
    /// Reduced SMILES.
    pub reduced_smiles: String,
    /// Oxidised state energy.
    pub oxidized: StateEnergy,
    /// Reduced state energy.
    pub reduced: StateEnergy,
    /// Number of electrons transferred.
    pub n_electrons: u32,
    /// Reaction free energy in kcal/mol.
    pub delta_g_kcal_mol: f64,
    /// Absolute electrode potential in volt.
    pub absolute_potential_v: f64,
    /// Potential versus the configured reference electrode in volt.
    pub potential_vs_reference_v: f64,
    /// True when the potential is relative to a reference couple.
    pub relative: bool,
    /// Reference couple, when the relative workflow was used.
    pub reference: Option<RedoxReferenceResult>,
    /// Absolute potential of the reference electrode used, volt.
    pub reference_absolute_potential_v: f64,
    /// Human-readable notes and caveats.
    pub notes: Vec<String>,
}

fn total_formal_charge(smiles: &str) -> Result<i32, SciFormError> {
    let molecule = crate::parse(smiles)?;
    Ok(molecule
        .graph
        .node_weights()
        .map(|atom| atom.formal_charge as i32)
        .sum())
}

fn electron_count(elements: &[u8], charge: i32) -> Result<usize, SciFormError> {
    let neutral: i32 = elements
        .iter()
        .map(|&z| crate::scf::basis::valence_electrons(z) as i32)
        .sum();
    let count = neutral - charge;
    if count <= 0 {
        return Err(SciFormError::validation(
            "charge leaves a non-positive electron count",
        ));
    }
    Ok(count as usize)
}

/// Evaluate one molecular state with the configured electronic method and ALPB.
///
/// `smiles` is parsed and embedded with the existing ETKDG pipeline. The total
/// formal charge comes from the parsed SMILES, so `[O-]` and `[NH4+]` are
/// handled without a separate charge argument.
pub fn evaluate_state(
    smiles: &str,
    config: &ElectrochemistryConfig,
) -> Result<StateEnergy, SciFormError> {
    if smiles.trim().is_empty() {
        return Err(SciFormError::validation("SMILES must not be empty"));
    }
    config.validate()?;
    let charge = total_formal_charge(smiles)?;

    let conformers = crate::embed_diverse(smiles, config.n_conformers, 1.0, config.seed);
    let first = conformers
        .iter()
        .find(|conformer| conformer.error.is_none() && !conformer.coords.is_empty())
        .ok_or_else(|| {
            SciFormError::numerical(format!(
                "conformer generation failed for {smiles}: {}",
                conformers
                    .first()
                    .and_then(|conformer| conformer.error.clone())
                    .unwrap_or_else(|| "no successful conformer".to_string())
            ))
        })?;
    let elements = first.elements.clone();

    let evaluate = |conformer: &crate::ConformerResult| -> Result<ConformerEnergy, SciFormError> {
        let mut positions = flat_to_positions(&conformer.coords);
        let (electronic_kcal, mulliken) = match config.method {
            ElectrochemistryMethod::Uhf => {
                let n_electrons = electron_count(&conformer.elements, charge)?;
                if n_electrons % 2 != 0 {
                    return Err(SciFormError::unsupported(
                        "the electrochemistry workflow currently requires a closed-shell state with an even electron count",
                    ));
                }
                let scf = crate::compute_uhf(&conformer.elements, &positions, charge, 1)?;
                if !scf.converged {
                    return Err(SciFormError::numerical(format!(
                        "UHF did not converge for {smiles}"
                    )));
                }
                (scf.total_energy * HARTREE_TO_KCAL_MOL, scf.mulliken_charges)
            }
            ElectrochemistryMethod::Xtb => {
                if electron_count(&conformer.elements, charge)? % 2 != 0 {
                    return Err(SciFormError::unsupported(
                        "the electrochemistry workflow currently requires a closed-shell state with an even electron count",
                    ));
                }
                positions = crate::xtb::relax::relax_gfn2(&elements, &positions, charge)?;
                let xtb = crate::xtb::gfn2::solve_gfn2_charged(&elements, &positions, charge)?;
                (xtb.total_energy * EV_TO_KCAL_MOL, xtb.mulliken_charges)
            }
            #[cfg(feature = "alpha-dft-hybrid")]
            ElectrochemistryMethod::Pbe0 => {
                use crate::dft::grid::GridQuality;
                use crate::dft::ks_fock::{solve_ks_dft_with_mixing, DftConfig, DftMethod};
                use crate::dft::DftBasisKind;
                let dft = solve_ks_dft_with_mixing(
                    &conformer.elements,
                    &positions,
                    &DftConfig {
                        method: DftMethod::Pbe0,
                        grid_quality: GridQuality::Medium,
                        max_iterations: 500,
                        charge,
                        multiplicity: 1,
                        basis: DftBasisKind::SplitValence,
                        ..DftConfig::default()
                    },
                    0.2,
                )?;
                if !dft.converged {
                    return Err(SciFormError::numerical(format!(
                        "PBE0 did not converge for {smiles}"
                    )));
                }
                (dft.total_energy * HARTREE_TO_KCAL_MOL, dft.mulliken_charges)
            }
        };
        let alpb = crate::solvation_alpb::compute_alpb_solvation(
            &conformer.elements,
            &positions,
            &mulliken,
            &config.alpb(),
        )
        .map_err(SciFormError::from)?;
        Ok(ConformerEnergy {
            electronic_kcal_mol: electronic_kcal,
            solvation_kcal_mol: alpb.total_energy,
            total_kcal_mol: electronic_kcal + alpb.total_energy,
            mulliken_charges: mulliken,
            coords: positions.into_iter().flatten().collect(),
        })
    };
    let embedded: Vec<&crate::ConformerResult> = conformers
        .iter()
        .filter(|c| c.error.is_none() && c.coords.len() == elements.len() * 3)
        .collect();
    #[cfg(feature = "parallel")]
    let evaluated = {
        use rayon::prelude::*;
        embedded
            .into_par_iter()
            .map(evaluate)
            .collect::<Result<Vec<_>, _>>()?
    };
    #[cfg(not(feature = "parallel"))]
    let evaluated = embedded
        .into_iter()
        .map(evaluate)
        .collect::<Result<Vec<_>, _>>()?;

    if evaluated.is_empty() {
        return Err(SciFormError::numerical(format!(
            "no conformer of {smiles} could be evaluated"
        )));
    }
    if evaluated.iter().any(|conformer| {
        !conformer.electronic_kcal_mol.is_finite()
            || !conformer.solvation_kcal_mol.is_finite()
            || !conformer.total_kcal_mol.is_finite()
            || conformer
                .mulliken_charges
                .iter()
                .any(|value| !value.is_finite())
            || conformer.coords.iter().any(|value| !value.is_finite())
    }) {
        return Err(SciFormError::numerical(format!(
            "state {smiles} produced a non-finite energy or geometry"
        )));
    }

    let minimum = evaluated
        .iter()
        .map(|conformer| conformer.total_kcal_mol)
        .fold(f64::INFINITY, f64::min);
    let maximum = evaluated
        .iter()
        .map(|conformer| conformer.total_kcal_mol)
        .fold(f64::NEG_INFINITY, f64::max);
    let boltzmann = boltzmann_average(&evaluated, config.temperature_k);
    let selected = match config.conformer_statistic {
        ConformerStatistic::Minimum => minimum,
        ConformerStatistic::Boltzmann => boltzmann,
    };
    let selected_index = evaluated
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            a.total_kcal_mol
                .partial_cmp(&b.total_kcal_mol)
                .unwrap_or(std::cmp::Ordering::Equal)
        })
        .map(|(index, _)| index)
        .expect("evaluated is non-empty");
    let selected_charges = evaluated[selected_index].mulliken_charges.clone();
    if !minimum.is_finite()
        || !boltzmann.is_finite()
        || !selected.is_finite()
        || !(maximum - minimum).is_finite()
    {
        return Err(SciFormError::numerical(format!(
            "state {smiles} produced a non-finite conformer summary"
        )));
    }

    Ok(StateEnergy {
        smiles: smiles.to_string(),
        charge,
        elements,
        n_conformers: evaluated.len(),
        conformers: evaluated,
        minimum_kcal_mol: minimum,
        boltzmann_kcal_mol: boltzmann,
        selected_kcal_mol: selected,
        spread_kcal_mol: maximum - minimum,
        selected_charges,
    })
}

/// Free energy of a gas-phase proton at 1 mol/L, in kcal/mol.
///
/// A proton has no electronic energy: `G° = 5/2 RT − TS°` with the
/// Sackur-Tetrode entropy (26.01 cal/(mol·K) at 298.15 K and 1 atm), plus
/// `RT ln(V_m)` to go from 1 atm to the 1 mol/L state of the solvation value.
fn gas_phase_proton_free_energy(temperature_k: f64) -> f64 {
    let rt = R_KCAL_PER_MOL_K * temperature_k;
    let reduced = temperature_k / 298.15;
    let entropy = 0.026_014 + 2.5 * R_KCAL_PER_MOL_K * reduced.ln();
    let molar_volume_l = 24.465 * reduced;
    2.5 * rt - temperature_k * entropy + rt * molar_volume_l.ln()
}

/// Free energy of `HA(aq) → A⁻(aq) + H⁺(aq)`.
fn deprotonation_energy(
    acid: &StateEnergy,
    base: &StateEnergy,
    config: &ElectrochemistryConfig,
) -> f64 {
    base.selected_kcal_mol
        + gas_phase_proton_free_energy(config.temperature_k)
        + config.proton_solvation_kcal_mol
        - acid.selected_kcal_mol
}

/// Compute a solution pKa from an explicit acid/conjugate-base pair.
///
/// With `reference = Some(...)`, the result is a relative pKa:
///
/// ```text
/// pKa(target) = pKa(ref) + (ΔG(target) - ΔG(ref)) / (RT ln 10)
/// ```
///
/// The reference cancels the proton-solvation convention and the error common
/// to both acids. With `reference = None`, the absolute cycle uses
/// the configured proton solvation free energy; that value is reported and
/// flagged in the notes.
///
/// The caller supplies both SMILES because automatic protonation-site
/// enumeration is a separate problem. `base_smiles` must be the conjugate base.
pub fn compute_pka(
    acid_smiles: &str,
    base_smiles: &str,
    reference: Option<&PkaReference>,
    config: &ElectrochemistryConfig,
) -> Result<PkaResult, SciFormError> {
    config.validate()?;
    if let Some(reference) = reference {
        if reference.acid_smiles.trim().is_empty() || reference.base_smiles.trim().is_empty() {
            return Err(SciFormError::validation(
                "reference acid and base SMILES must not be empty",
            ));
        }
        if !reference.pka.is_finite() {
            return Err(SciFormError::validation("reference pKa must be finite"));
        }
    }
    let acid = evaluate_state(acid_smiles, config)?;
    let base = evaluate_state(base_smiles, config)?;
    let delta_g = deprotonation_energy(&acid, &base, config);
    if !delta_g.is_finite() {
        return Err(SciFormError::numerical(
            "deprotonation free energy is not finite",
        ));
    }

    let (pka, relative, reference_result) = if let Some(reference) = reference {
        let ref_acid = evaluate_state(&reference.acid_smiles, config)?;
        let ref_base = evaluate_state(&reference.base_smiles, config)?;
        let ref_delta_g = deprotonation_energy(&ref_acid, &ref_base, config);
        let pka = reference.pka
            + (delta_g - ref_delta_g)
                / (R_KCAL_PER_MOL_K * config.temperature_k * std::f64::consts::LN_10);
        (
            pka,
            true,
            Some(PkaReferenceResult {
                acid_smiles: reference.acid_smiles.clone(),
                base_smiles: reference.base_smiles.clone(),
                pka: reference.pka,
                acid: ref_acid,
                base: ref_base,
                delta_g_kcal_mol: ref_delta_g,
            }),
        )
    } else {
        (
            delta_g / (R_KCAL_PER_MOL_K * config.temperature_k * std::f64::consts::LN_10),
            false,
            None,
        )
    };
    if !pka.is_finite() {
        return Err(SciFormError::numerical("pKa is not finite"));
    }

    let mut notes = vec![
        "pKa uses an explicit acid/conjugate-base pair supplied by the caller.".to_string(),
        "Electronic energy plus ALPB solvation; thermal and vibrational corrections are not included."
            .to_string(),
        format!("Electronic method: {:?}.", config.method),
    ];
    if relative {
        notes.push(
            "Relative pKa: the reference cancels the proton-solvation convention, not the error of the electronic method. With UHF/STO-3G the mean error on seven acids is about 3 pKa units: do not rank acids closer than that."
                .to_string(),
        );
    } else {
        notes.push(format!(
            "Absolute pKa: proton solvation fixed at {:.3} kcal/mol, gas-phase proton at {:.3} kcal/mol (1 mol/L); treat the absolute value as a screening estimate.",
            config.proton_solvation_kcal_mol,
            gas_phase_proton_free_energy(config.temperature_k)
        ));
    }
    if acid.spread_kcal_mol > 2.0 || base.spread_kcal_mol > 2.0 {
        notes.push(
            "The conformer spread exceeds 2 kcal/mol; inspect the ensemble before using the absolute pKa."
                .to_string(),
        );
    }

    Ok(PkaResult {
        acid_smiles: acid_smiles.to_string(),
        base_smiles: base_smiles.to_string(),
        acid,
        base,
        delta_g_kcal_mol: delta_g,
        pka,
        relative,
        reference: reference_result,
        temperature_k: config.temperature_k,
        proton_solvation_kcal_mol: config.proton_solvation_kcal_mol,
        notes,
    })
}

/// Class of ionisable group with its own line `pKa = a ΔG + b`.
struct PkaClass {
    name: &'static str,
    /// Environment of the site in [`crate::reactivity::estimate_empirical_pka`].
    environment: &'static str,
    slope: f64,
    intercept: f64,
    training_size: usize,
    leave_one_out_error: f64,
}

/// Lines fitted by least squares to measured pKa values in water at 25 °C, with the ΔG of this
/// module (GFN2-xTB geometries and energies, ALPB water, lowest of four conformers).
///
/// The fit of the carboxylic acids leaves out formic, propionic, chloroacetic and benzoic acid,
/// which validate it.
const PKA_CLASSES: [PkaClass; 5] = [
    PkaClass {
        name: "carboxylic_acid",
        environment: "carboxylic_acid_oxygen",
        slope: 0.1466,
        intercept: 27.0991,
        training_size: 21,
        leave_one_out_error: 0.45,
    },
    PkaClass {
        name: "phenol",
        environment: "phenol_oxygen",
        slope: 0.1634,
        intercept: 32.5136,
        training_size: 18,
        leave_one_out_error: 0.25,
    },
    PkaClass {
        name: "aliphatic_ammonium",
        environment: "aliphatic_amine",
        slope: 0.3110,
        intercept: 56.3209,
        training_size: 27,
        leave_one_out_error: 0.78,
    },
    PkaClass {
        name: "pyridinium",
        environment: "aromatic_nitrogen",
        slope: 0.3754,
        intercept: 62.0850,
        training_size: 14,
        leave_one_out_error: 0.38,
    },
    PkaClass {
        name: "anilinium",
        environment: "aniline_like",
        slope: 0.2674,
        intercept: 47.4859,
        training_size: 13,
        leave_one_out_error: 0.48,
    },
];

/// pKa in water at 25 °C from the GFN2-xTB cycle and the line of the group that loses the proton.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CalibratedPkaResult {
    /// Predicted pKa.
    pub pka: f64,
    /// Class of the group: `carboxylic_acid`, `phenol`, `aliphatic_ammonium`, `pyridinium` or
    /// `anilinium`.
    pub acid_class: String,
    /// Mean absolute error of the class in leave-one-out cross-validation, in pKa units.
    pub expected_error: f64,
    /// Number of measured acids behind the line of the class.
    pub training_size: usize,
    /// The absolute cycle that gives ΔG. Its own `pka` carries no calibration.
    pub cycle: PkaResult,
}

/// The class of the only group that differs between an acid and its conjugate base.
fn ionised_class(acid_smiles: &str, base_smiles: &str) -> Result<&'static PkaClass, SciFormError> {
    let sites = |smiles: &str| -> Result<_, SciFormError> {
        let molecule = crate::parse(smiles)?;
        let formula = |hydrogen: bool| {
            let mut elements: Vec<u8> = molecule
                .graph
                .node_weights()
                .map(|atom| atom.element)
                .filter(|&z| (z == 1) == hydrogen)
                .collect();
            elements.sort_unstable();
            elements
        };
        let charges = vec![0.0; molecule.graph.node_count()];
        let found = crate::reactivity::estimate_empirical_pka(&molecule, &charges);
        Ok((formula(false), formula(true).len(), found))
    };
    let (acid_atoms, acid_hydrogens, acid) = sites(acid_smiles)?;
    let (base_atoms, base_hydrogens, base) = sites(base_smiles)?;
    let charge_change = total_formal_charge(acid_smiles)? - total_formal_charge(base_smiles)?;
    if acid_atoms != base_atoms || acid_hydrogens != base_hydrogens + 1 || charge_change != 1 {
        return Err(SciFormError::validation(format!(
            "{base_smiles} is not {acid_smiles} without one proton"
        )));
    }
    let count = |sites: &[crate::reactivity::EmpiricalPkaSite], environment: &str| {
        sites
            .iter()
            .filter(|s| s.environment == environment)
            .count()
    };
    // An O-H acid disappears from the acid; an N-H⁺ acid leaves a basic nitrogen behind. Ammonia
    // and hydrazines are basic too, but no line was fitted without a carbon on the nitrogen.
    let carbon = acid_atoms.contains(&6);
    PKA_CLASSES
        .iter()
        .find(|class| {
            carbon
                && (count(&acid.acidic_sites, class.environment)
                    > count(&base.acidic_sites, class.environment)
                    || count(&base.basic_sites, class.environment)
                        > count(&acid.basic_sites, class.environment))
        })
        .ok_or_else(|| {
            SciFormError::unsupported(format!(
                "no pKa calibration for the group that ionises in {acid_smiles}; the classes are carboxylic acids, phenols, aliphatic amines, pyridines and anilines"
            ))
        })
}

/// pKa in water at 25 °C of an acid, with the systematic error of its class removed.
///
/// `ΔG` of `HA → A⁻ + H⁺` comes from [`compute_pka`] with GFN2-xTB, ALPB and four conformers.
/// The pKa is `a ΔG + b`, with `a` and `b` fitted once per class of acid to measured values.
/// The slope is far below the ideal `1/(RT ln 10) = 0.73`: a continuum exaggerates how much the
/// charge of an ion changes its solvation. See [`CalibratedPkaResult::expected_error`].
///
/// # Errors
///
/// When `base_smiles` is not `acid_smiles` without one proton, when the group that ionises is of
/// a class without a calibration, or when a state cannot be evaluated.
pub fn compute_calibrated_pka(
    acid_smiles: &str,
    base_smiles: &str,
) -> Result<CalibratedPkaResult, SciFormError> {
    let class = ionised_class(acid_smiles, base_smiles)?;
    let config = ElectrochemistryConfig {
        method: ElectrochemistryMethod::Xtb,
        n_conformers: 4,
        ..ElectrochemistryConfig::default()
    };
    let cycle = compute_pka(acid_smiles, base_smiles, None, &config)?;
    Ok(CalibratedPkaResult {
        pka: class.slope * cycle.delta_g_kcal_mol + class.intercept,
        acid_class: class.name.to_string(),
        expected_error: class.leave_one_out_error,
        training_size: class.training_size,
        cycle,
    })
}

/// Convert a reaction free energy into absolute and reference-relative potentials.
///
/// `delta_g_kcal_mol` is the free energy of `Ox + n e- -> Red`. The electron
/// free energy is zero by convention; `reference_absolute_potential_v` is the
/// absolute potential of the reference electrode (4.44 V for SHE).
pub fn redox_potentials_from_delta_g(
    delta_g_kcal_mol: f64,
    n_electrons: u32,
    reference_absolute_potential_v: f64,
) -> Result<(f64, f64), SciFormError> {
    if !delta_g_kcal_mol.is_finite() {
        return Err(SciFormError::validation("delta_g_kcal_mol must be finite"));
    }
    if n_electrons == 0 || n_electrons > 4 {
        return Err(SciFormError::validation(
            "n_electrons must be between 1 and 4",
        ));
    }
    if !reference_absolute_potential_v.is_finite() {
        return Err(SciFormError::validation(
            "reference_absolute_potential_v must be finite",
        ));
    }
    let absolute = -delta_g_kcal_mol / (n_electrons as f64 * FARADAY_KCAL_PER_MOL_V);
    Ok((absolute, absolute - reference_absolute_potential_v))
}

/// Compute a redox potential from an explicit oxidised/reduced pair.
///
/// With `reference = Some(...)`, the potential is relative to a known couple:
///
/// ```text
/// E(target) = E(ref) - (ΔG(target) - ΔG(ref)) / (n F)
/// ```
///
/// Without a reference, the absolute cycle subtracts the configured reference
/// electrode potential (SHE at 4.44 V by default).
pub fn compute_redox_potential(
    oxidized_smiles: &str,
    reduced_smiles: &str,
    n_electrons: u32,
    reference: Option<&RedoxReference>,
    config: &ElectrochemistryConfig,
) -> Result<RedoxResult, SciFormError> {
    config.validate()?;
    if n_electrons == 0 || n_electrons > 4 {
        return Err(SciFormError::validation(
            "n_electrons must be between 1 and 4",
        ));
    }
    if let Some(reference) = reference {
        if reference.oxidized_smiles.trim().is_empty() || reference.reduced_smiles.trim().is_empty()
        {
            return Err(SciFormError::validation(
                "reference oxidised and reduced SMILES must not be empty",
            ));
        }
        if !reference.potential_v.is_finite() {
            return Err(SciFormError::validation(
                "reference potential must be finite",
            ));
        }
        if reference.n_electrons != n_electrons {
            return Err(SciFormError::validation(
                "the reference couple must transfer the same number of electrons",
            ));
        }
    }

    let oxidized = evaluate_state(oxidized_smiles, config)?;
    let reduced = evaluate_state(reduced_smiles, config)?;
    let delta_g = reduced.selected_kcal_mol - oxidized.selected_kcal_mol;
    if !delta_g.is_finite() {
        return Err(SciFormError::numerical("redox free energy is not finite"));
    }
    let (absolute, absolute_vs_reference) =
        redox_potentials_from_delta_g(delta_g, n_electrons, config.she_absolute_potential_v)?;

    let (potential, relative, reference_result) = if let Some(reference) = reference {
        let ref_oxidized = evaluate_state(&reference.oxidized_smiles, config)?;
        let ref_reduced = evaluate_state(&reference.reduced_smiles, config)?;
        let ref_delta_g = ref_reduced.selected_kcal_mol - ref_oxidized.selected_kcal_mol;
        let potential = reference.potential_v
            - (delta_g - ref_delta_g) / (n_electrons as f64 * FARADAY_KCAL_PER_MOL_V);
        (
            potential,
            true,
            Some(RedoxReferenceResult {
                oxidized_smiles: reference.oxidized_smiles.clone(),
                reduced_smiles: reference.reduced_smiles.clone(),
                potential_v: reference.potential_v,
                oxidized: ref_oxidized,
                reduced: ref_reduced,
                delta_g_kcal_mol: ref_delta_g,
            }),
        )
    } else {
        (absolute_vs_reference, false, None)
    };
    if !potential.is_finite() {
        return Err(SciFormError::numerical("redox potential is not finite"));
    }

    let mut notes = vec![
        "Redox potential uses an explicit oxidised/reduced pair supplied by the caller."
            .to_string(),
        "Electron free energy is zero by convention.".to_string(),
        "Electronic energy plus ALPB solvation; thermal and vibrational corrections are not included."
            .to_string(),
        format!("Electronic method: {:?}.", config.method),
    ];
    if relative {
        notes.push(
            "Relative redox potential: the reference cancels the electron convention and most systematic error."
                .to_string(),
        );
    } else {
        notes.push(format!(
            "Absolute redox potential: reference electrode fixed at {:.3} V; treat it as a screening estimate.",
            config.she_absolute_potential_v
        ));
    }
    if oxidized.spread_kcal_mol > 2.0 || reduced.spread_kcal_mol > 2.0 {
        notes.push(
            "The conformer spread exceeds 2 kcal/mol; inspect the ensemble before using the absolute potential."
                .to_string(),
        );
    }

    Ok(RedoxResult {
        oxidized_smiles: oxidized_smiles.to_string(),
        reduced_smiles: reduced_smiles.to_string(),
        oxidized,
        reduced,
        n_electrons,
        delta_g_kcal_mol: delta_g,
        absolute_potential_v: absolute,
        potential_vs_reference_v: potential,
        relative,
        reference: reference_result,
        reference_absolute_potential_v: config.she_absolute_potential_v,
        notes,
    })
}

fn flat_to_positions(coords: &[f64]) -> Vec<[f64; 3]> {
    let (chunks, _) = coords.as_chunks::<3>();
    chunks
        .iter()
        .map(|chunk| [chunk[0], chunk[1], chunk[2]])
        .collect()
}

fn boltzmann_average(conformers: &[ConformerEnergy], temperature_k: f64) -> f64 {
    let minimum = conformers
        .iter()
        .map(|conformer| conformer.total_kcal_mol)
        .fold(f64::INFINITY, f64::min);
    let beta = 1.0 / (R_KCAL_PER_MOL_K * temperature_k);
    let mut weights = Vec::with_capacity(conformers.len());
    let mut partition = 0.0;
    for conformer in conformers {
        let weight = (-(conformer.total_kcal_mol - minimum) * beta).exp();
        partition += weight;
        weights.push(weight);
    }
    if partition <= 0.0 || !partition.is_finite() {
        return minimum;
    }
    conformers
        .iter()
        .zip(weights)
        .map(|(conformer, weight)| conformer.total_kcal_mol * weight)
        .sum::<f64>()
        / partition
}

/// Convenience helper for the pKa formula, exposed for tests and downstream
/// workflows that already have the deprotonation free energy.
pub fn pka_from_delta_g(delta_g_kcal_mol: f64, temperature_k: f64) -> Result<f64, SciFormError> {
    if !delta_g_kcal_mol.is_finite() {
        return Err(SciFormError::validation("delta_g_kcal_mol must be finite"));
    }
    if !temperature_k.is_finite() || temperature_k <= 0.0 {
        return Err(SciFormError::validation("temperature_k must be > 0"));
    }
    Ok(delta_g_kcal_mol / (R_KCAL_PER_MOL_K * temperature_k * std::f64::consts::LN_10))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gas_phase_proton_matches_the_reference_value() {
        // G°(H⁺, 298.15 K, 1 atm) = −6.28 and +1.89 for 1 atm → 1 mol/L.
        #[allow(clippy::approx_constant)]
        let reference = 6.28;
        assert!((gas_phase_proton_free_energy(298.15) + reference - 1.89).abs() < 0.01);
        // dG/dT = −S at constant concentration-independent terms: it must fall.
        assert!(gas_phase_proton_free_energy(350.0) < gas_phase_proton_free_energy(298.15));
    }

    fn fast_config() -> ElectrochemistryConfig {
        ElectrochemistryConfig {
            n_conformers: 1,
            ..ElectrochemistryConfig::default()
        }
    }

    #[test]
    fn pka_formula_matches_acetic_acid_scale() {
        let pka = pka_from_delta_g(6.49, 298.15).unwrap();
        assert!((pka - 4.76).abs() < 0.05, "pka = {pka}");
    }

    #[test]
    fn boltzmann_average_is_between_minimum_and_maximum() {
        let conformers = vec![
            ConformerEnergy {
                electronic_kcal_mol: 0.0,
                solvation_kcal_mol: 0.0,
                total_kcal_mol: 0.0,
                mulliken_charges: vec![],
                coords: vec![],
            },
            ConformerEnergy {
                electronic_kcal_mol: 1.0,
                solvation_kcal_mol: 0.0,
                total_kcal_mol: 1.0,
                mulliken_charges: vec![],
                coords: vec![],
            },
        ];
        let average = boltzmann_average(&conformers, 298.15);
        assert!(average > 0.0 && average < 1.0);
    }

    #[test]
    fn config_rejects_bad_temperature() {
        let config = ElectrochemistryConfig {
            temperature_k: 0.0,
            ..Default::default()
        };
        assert!(config.validate().is_err());
    }

    #[test]
    fn config_and_references_reject_non_finite_values_before_solving() {
        for tension in [-0.005, f64::NAN, f64::INFINITY] {
            let config = ElectrochemistryConfig {
                surface_tension: tension,
                ..Default::default()
            };
            assert!(config.validate().is_err());
        }

        let bad_pka = PkaReference {
            acid_smiles: "CC(=O)O".to_string(),
            base_smiles: "CC(=O)[O-]".to_string(),
            pka: f64::NAN,
        };
        let error = compute_pka(
            "CC(=O)O",
            "CC(=O)[O-]",
            Some(&bad_pka),
            &ElectrochemistryConfig::default(),
        )
        .unwrap_err();
        assert!(error.is_validation());

        let bad_potential = RedoxReference {
            oxidized_smiles: "CC(=O)O".to_string(),
            reduced_smiles: "CC(=O)[O-]".to_string(),
            n_electrons: 1,
            potential_v: f64::NAN,
        };
        let error = compute_redox_potential(
            "CC(=O)O",
            "CC(=O)[O-]",
            1,
            Some(&bad_potential),
            &ElectrochemistryConfig::default(),
        )
        .unwrap_err();
        assert!(error.is_validation());
    }

    #[test]
    fn pka_rejects_non_finite_energy() {
        assert!(pka_from_delta_g(f64::NAN, 298.15).is_err());
    }

    #[test]
    fn formal_charge_is_read_from_smiles() {
        assert_eq!(total_formal_charge("CC(=O)[O-]").unwrap(), -1);
        assert_eq!(total_formal_charge("[NH4+]").unwrap(), 1);
        assert_eq!(total_formal_charge("CCO").unwrap(), 0);
    }

    #[test]
    fn reference_acid_reproduces_its_known_pka() {
        let reference = PkaReference::acetic_acid();
        let result = compute_pka(
            &reference.acid_smiles,
            &reference.base_smiles,
            Some(&reference),
            &fast_config(),
        )
        .unwrap();
        assert!(result.relative);
        assert!((result.pka - reference.pka).abs() < 1e-9);
    }

    #[test]
    fn relative_pka_shift_is_invariant_and_inputs_are_validated() {
        let reference = PkaReference::acetic_acid();
        let base_result = compute_pka(
            &reference.acid_smiles,
            &reference.base_smiles,
            Some(&reference),
            &fast_config(),
        )
        .unwrap();
        assert!((base_result.pka - 4.76).abs() < 1e-9);
        let reference_result = base_result.reference.as_ref().expect("reference summary");
        assert_eq!(reference_result.pka, 4.76);
        assert!(reference_result.delta_g_kcal_mol.is_finite());

        let shifted = PkaReference {
            pka: reference.pka + 5.0,
            ..reference.clone()
        };
        let shifted_result = compute_pka(
            &reference.acid_smiles,
            &reference.base_smiles,
            Some(&shifted),
            &fast_config(),
        )
        .unwrap();
        assert!((shifted_result.pka - (base_result.pka + 5.0)).abs() < 1e-9);

        for (acid, base) in [
            ("", reference.base_smiles.as_str()),
            (reference.acid_smiles.as_str(), "   "),
        ] {
            let error = compute_pka(acid, base, Some(&reference), &fast_config()).unwrap_err();
            assert!(error.is_validation(), "{error}");
            assert!(error.message().contains("must not be empty"), "{error}");
        }
        let empty_reference = PkaReference {
            acid_smiles: String::new(),
            base_smiles: reference.base_smiles.clone(),
            pka: 4.76,
        };
        let error = compute_pka(
            &reference.acid_smiles,
            &reference.base_smiles,
            Some(&empty_reference),
            &fast_config(),
        )
        .unwrap_err();
        assert!(error.is_validation(), "{error}");
        assert!(error.message().contains("reference"), "{error}");
    }

    #[test]
    fn relative_redox_self_reference_and_validation() {
        let reference = RedoxReference {
            oxidized_smiles: "CC(=O)O".to_string(),
            reduced_smiles: "CC(=O)[O-]".to_string(),
            n_electrons: 1,
            potential_v: 0.5,
        };
        let result = compute_redox_potential(
            &reference.oxidized_smiles,
            &reference.reduced_smiles,
            1,
            Some(&reference),
            &fast_config(),
        )
        .unwrap();
        assert!(result.relative);
        assert!((result.potential_vs_reference_v - 0.5).abs() < 1e-12);
        assert_eq!(
            result
                .reference
                .as_ref()
                .expect("reference summary")
                .potential_v,
            0.5
        );
        assert!(result
            .reference
            .as_ref()
            .unwrap()
            .delta_g_kcal_mol
            .is_finite());

        let mut mismatched = reference.clone();
        mismatched.n_electrons = 2;
        let error = compute_redox_potential(
            &reference.oxidized_smiles,
            &reference.reduced_smiles,
            1,
            Some(&mismatched),
            &fast_config(),
        )
        .unwrap_err();
        assert!(error.is_validation(), "{error}");
        assert!(
            error.message().contains("same number of electrons"),
            "{error}"
        );

        let empty = RedoxReference {
            oxidized_smiles: String::new(),
            reduced_smiles: reference.reduced_smiles.clone(),
            n_electrons: 1,
            potential_v: 0.0,
        };
        let error = compute_redox_potential(
            &reference.oxidized_smiles,
            &reference.reduced_smiles,
            1,
            Some(&empty),
            &fast_config(),
        )
        .unwrap_err();
        assert!(error.is_validation(), "{error}");
        assert!(error.message().contains("must not be empty"), "{error}");

        for n_electrons in [0, 5] {
            let error = compute_redox_potential(
                &reference.oxidized_smiles,
                &reference.reduced_smiles,
                n_electrons,
                None,
                &fast_config(),
            )
            .unwrap_err();
            assert!(error.is_validation(), "{error}");
        }
    }

    #[test]
    fn redox_potential_conversion_is_consistent() {
        // A one-electron reduction with ΔG = -23.06 kcal/mol is 1 V absolute.
        let (absolute, vs_she) =
            redox_potentials_from_delta_g(-FARADAY_KCAL_PER_MOL_V, 1, 4.44).unwrap();
        assert!((absolute - 1.0).abs() < 1e-12);
        assert!((vs_she + 3.44).abs() < 1e-12);
    }

    #[test]
    #[ignore = "heavy: UHF/STO-3G on six states"]
    fn trifluoroacetic_acid_is_more_acidic_than_acetic_acid() {
        let reference = PkaReference::acetic_acid();
        let result = compute_pka(
            "FC(F)(F)C(=O)O",
            "FC(F)(F)C(=O)[O-]",
            Some(&reference),
            &fast_config(),
        )
        .unwrap();
        eprintln!("TFA relative pKa = {:.3}", result.pka);
        assert!(result.pka.is_finite());
        assert!(result.pka < reference.pka);
    }

    #[test]
    fn xtb_relaxes_an_ion_and_rejects_a_radical() {
        let config = ElectrochemistryConfig {
            method: ElectrochemistryMethod::Xtb,
            ..fast_config()
        };
        let acetate = evaluate_state("CC(=O)[O-]", &config).unwrap();
        assert_eq!(acetate.charge, -1);
        assert!((acetate.selected_charges.iter().sum::<f64>() + 1.0).abs() < 1e-6);
        assert!(evaluate_state("[CH3]", &config)
            .unwrap_err()
            .is_unsupported());
    }

    #[test]
    fn the_class_is_that_of_the_group_that_ionises() {
        for (acid, base, class) in [
            ("CC(=O)O", "CC(=O)[O-]", "carboxylic_acid"),
            ("Oc1ccccc1", "[O-]c1ccccc1", "phenol"),
            ("CC[NH3+]", "CCN", "aliphatic_ammonium"),
            ("c1cc[nH+]cc1", "c1ccncc1", "pyridinium"),
            ("[NH3+]c1ccccc1", "Nc1ccccc1", "anilinium"),
            // Two groups in one molecule: the one that changes decides.
            (
                "OC(=O)c1ccc(O)cc1",
                "[O-]C(=O)c1ccc(O)cc1",
                "carboxylic_acid",
            ),
            ("[O-]C(=O)c1ccc(O)cc1", "[O-]C(=O)c1ccc([O-])cc1", "phenol"),
            ("[NH3+]CC(=O)[O-]", "NCC(=O)[O-]", "aliphatic_ammonium"),
        ] {
            assert_eq!(ionised_class(acid, base).unwrap().name, class, "{acid}");
        }
        assert!(ionised_class("CCO", "CC[O-]")
            .err()
            .unwrap()
            .is_unsupported());
        assert!(ionised_class("[NH4+]", "N").err().unwrap().is_unsupported());
        for (acid, base) in [("CC(=O)O", "CC(=O)O"), ("CC(=O)O", "C(=O)[O-]")] {
            assert!(!ionised_class(acid, base).err().unwrap().is_unsupported());
        }
    }

    #[test]
    fn calibrated_pka_of_acids_outside_the_fit() {
        let mut total = 0.0;
        let acids = [
            ("OC=O", "[O-]C=O", 3.75),
            ("CCC(=O)O", "CCC(=O)[O-]", 4.87),
            ("OC(=O)CCl", "[O-]C(=O)CCl", 2.87),
        ];
        for (acid, base, measured) in acids {
            let result = compute_calibrated_pka(acid, base).unwrap();
            assert_eq!(result.acid_class, "carboxylic_acid");
            total += (result.pka - measured).abs() / acids.len() as f64;
        }
        assert!(total < 0.8, "mean error {total:.2}");
    }
}
