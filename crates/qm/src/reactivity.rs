//! Frontier-orbital reactivity descriptors derived from EHT molecular orbitals.
//!
//! ## Condensed Fukui partitioning: evaluation (2026-10-12)
//!
//! The descriptors use the EHT frontier-orbital atom contributions (Mulliken
//! partitioning), which are basis-set dependent. Alternatives evaluated:
//!
//! * **Hirshfeld/CM5**: need promolecular atomic densities and CM5 reference
//!   charges, neither available in the crate; not adopted.
//! * **NPA-condensed Fukui** (`population::npa`): would remove most of the
//!   basis-set dependence, but requires charged EHT runs (N±1 electrons) and
//!   `eht::solve_eht` only accepts the Wolfsberg-Helmholtz `k` (no charge
//!   parameter); would need an occupation-aware EHT entry point first.
//!
//! Current decision: keep the Mulliken-based frontier descriptors, documented
//! as basis-set dependent (validation F47 gates the site ranking, not the
//! absolute values). Revisit when a charged-EHT path lands.

use serde::{Deserialize, Serialize};

/// One empirical pKa estimate for a specific atom-centered acid/base site.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EmpiricalPkaSite {
    /// Atom index in the input graph.
    pub atom_index: usize,
    /// Site classification: `acidic` or `basic`.
    pub site_type: String,
    /// Textual environment label used by the heuristic rule.
    pub environment: String,
    /// Estimated pKa value from simple charge/environment heuristics.
    pub estimated_pka: f64,
    /// Rule confidence, between 0 and 1.
    pub confidence: f64,
}

/// Empirical pKa summary for acidic and basic candidate sites.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EmpiricalPkaResult {
    /// Ranked acidic sites (lowest pKa first).
    pub acidic_sites: Vec<EmpiricalPkaSite>,
    /// Ranked basic sites (highest pKa first).
    pub basic_sites: Vec<EmpiricalPkaSite>,
    /// Human-readable caveats and guidance.
    pub notes: Vec<String>,
}

/// UFF energy enriched with aromaticity-aware correction metadata.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UffHeuristicEnergy {
    /// Raw UFF energy in kcal/mol.
    pub raw_energy_kcal_mol: f64,
    /// Aromatic stabilization correction in kcal/mol (negative lowers energy).
    pub aromatic_stabilization_kcal_mol: f64,
    /// Corrected heuristic energy in kcal/mol.
    pub corrected_energy_kcal_mol: f64,
    /// Number of aromatic bonds found in the parsed molecular graph.
    pub aromatic_bond_count: usize,
    /// Interpretation notes for downstream consumers.
    pub notes: Vec<String>,
}

/// Atom-resolved frontier-orbital descriptor summary.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FrontierDescriptors {
    /// Number of atoms in the system.
    pub num_atoms: usize,
    /// HOMO atom contributions, normalized to sum to ~1.
    pub homo_atom_contributions: Vec<f64>,
    /// LUMO atom contributions, normalized to sum to ~1.
    pub lumo_atom_contributions: Vec<f64>,
    /// Simple dual-descriptor proxy: LUMO contribution minus HOMO contribution.
    pub dual_descriptor: Vec<f64>,
    /// HOMO energy in eV.
    pub homo_energy: f64,
    /// LUMO energy in eV.
    pub lumo_energy: f64,
    /// HOMO-LUMO gap in eV.
    pub gap: f64,
}

/// One condensed Fukui descriptor row for an atom.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CondensedFukuiAtom {
    /// Atom index in the input order.
    pub atom_index: usize,
    /// Nucleophilic-attack susceptibility proxy (f+).
    pub f_plus: f64,
    /// Electrophilic-attack susceptibility proxy (f-).
    pub f_minus: f64,
    /// Radical-attack susceptibility proxy (f0).
    pub f_radical: f64,
    /// Dual descriptor (f+ - f-).
    pub dual_descriptor: f64,
}

/// Fukui workflow output, including atom-wise condensed descriptors.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FukuiDescriptors {
    /// Number of atoms in the system.
    pub num_atoms: usize,
    /// Nucleophilic-attack susceptibility proxy per atom.
    pub f_plus: Vec<f64>,
    /// Electrophilic-attack susceptibility proxy per atom.
    pub f_minus: Vec<f64>,
    /// Radical-attack susceptibility proxy per atom.
    pub f_radical: Vec<f64>,
    /// Dual descriptor (f+ - f-) per atom.
    pub dual_descriptor: Vec<f64>,
    /// Condensed atom-wise summary.
    pub condensed: Vec<CondensedFukuiAtom>,
    /// HOMO energy in eV.
    pub homo_energy: f64,
    /// LUMO energy in eV.
    pub lumo_energy: f64,
    /// HOMO-LUMO gap in eV.
    pub gap: f64,
    /// Domain and confidence caveats for interpretation.
    pub validity_notes: Vec<String>,
}

/// One ranked site entry for empirical local-reactivity helpers.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactivitySiteScore {
    /// Atom index in the input order.
    pub atom_index: usize,
    /// Composite empirical score.
    pub score: f64,
}

/// Empirical local-reactivity ranking summary.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactivityRanking {
    /// Ranked candidate sites for nucleophilic attack on the molecule.
    pub nucleophilic_attack_sites: Vec<ReactivitySiteScore>,
    /// Ranked candidate sites for electrophilic attack on the molecule.
    pub electrophilic_attack_sites: Vec<ReactivitySiteScore>,
    /// Ranked candidate sites for radical attack on the molecule.
    pub radical_attack_sites: Vec<ReactivitySiteScore>,
    /// Notes about how scores are constructed.
    pub notes: Vec<String>,
}

/// A single broad-band transition peak in an exploratory UV-Vis-like spectrum.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UvVisPeak {
    /// Transition energy in eV.
    pub energy_ev: f64,
    /// Wavelength in nm.
    pub wavelength_nm: f64,
    /// Relative intensity (arbitrary units).
    pub intensity: f64,
    /// Occupied MO index.
    pub from_mo: usize,
    /// Virtual MO index.
    pub to_mo: usize,
}

/// Exploratory UV-Vis-like spectrum built from low-cost EHT transitions.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct UvVisSpectrum {
    /// Energy axis in eV.
    pub energies_ev: Vec<f64>,
    /// Intensity axis in arbitrary units.
    pub intensities: Vec<f64>,
    /// Dominant transitions used for interpretation.
    pub peaks: Vec<UvVisPeak>,
    /// Broadening sigma in eV.
    pub sigma: f64,
    /// Method caveats for use in UI/API consumers.
    pub notes: Vec<String>,
}

fn orbital_atom_contributions(
    basis: &[crate::eht::basis::AtomicOrbital],
    overlap: &nalgebra::DMatrix<f64>,
    coefficients: &[Vec<f64>],
    mo_index: usize,
    n_atoms: usize,
) -> Vec<f64> {
    // Löwdin populations: Mulliken gross populations of a single antibonding
    // orbital can be negative, which is meaningless for a frontier density.
    let ao_to_atom = crate::population::population::ao_to_atom_map(basis);
    let mut contributions = vec![0.0; n_atoms];
    let eigen = overlap.clone().symmetric_eigen();
    let sqrt_values = eigen.eigenvalues.map(|value| value.max(0.0).sqrt());
    let orbital = nalgebra::DVector::from_fn(basis.len(), |mu, _| coefficients[mu][mo_index]);
    let projected = (eigen.eigenvectors.transpose() * orbital).component_mul(&sqrt_values);
    let orthogonal = &eigen.eigenvectors * projected;
    for (mu, value) in orthogonal.iter().enumerate() {
        contributions[ao_to_atom[mu]] += value * value;
    }

    let total: f64 = contributions.iter().sum();
    if total.abs() > 1e-12 {
        for value in &mut contributions {
            *value /= total;
        }
    }

    contributions
}

/// Compute atom-resolved HOMO/LUMO descriptors from an EHT result.
pub fn compute_frontier_descriptors(
    elements: &[u8],
    positions: &[[f64; 3]],
    eht_result: &crate::eht::EhtResult,
) -> FrontierDescriptors {
    let basis = crate::eht::basis::build_basis(elements, positions);
    let overlap = crate::eht::build_overlap_matrix(&basis);

    let homo_atom_contributions = orbital_atom_contributions(
        &basis,
        &overlap,
        &eht_result.coefficients,
        eht_result.homo_index,
        elements.len(),
    );
    let lumo_atom_contributions = orbital_atom_contributions(
        &basis,
        &overlap,
        &eht_result.coefficients,
        eht_result.lumo_index,
        elements.len(),
    );
    let dual_descriptor = lumo_atom_contributions
        .iter()
        .zip(homo_atom_contributions.iter())
        .map(|(lumo, homo)| lumo - homo)
        .collect();

    FrontierDescriptors {
        num_atoms: elements.len(),
        homo_atom_contributions,
        lumo_atom_contributions,
        dual_descriptor,
        homo_energy: eht_result.homo_energy,
        lumo_energy: eht_result.lumo_energy,
        gap: eht_result.gap,
    }
}

fn validity_notes(elements: &[u8]) -> Vec<String> {
    let support = crate::eht::analyze_eht_support(elements);
    let mut notes = vec![
        "Fukui descriptors are computed from frontier-orbital atom contributions (EHT proxy), not from full finite-difference electron-addition/removal calculations.".to_string(),
        "Interpret values comparatively within related structures; absolute values are semi-quantitative.".to_string(),
    ];

    match support.level {
        crate::eht::SupportLevel::Supported => {
            notes.push(
                "Element set is in supported EHT domain; qualitative organic trend interpretation is usually reliable."
                    .to_string(),
            );
        }
        crate::eht::SupportLevel::Experimental => {
            notes.push(
                "Element set is in experimental EHT domain (typically transition metals); use rankings as exploratory guidance only."
                    .to_string(),
            );
        }
        crate::eht::SupportLevel::Unsupported => {
            notes.push(
                "Element set is outside supported EHT parameterization; descriptor reliability is low or undefined."
                    .to_string(),
            );
        }
    }

    notes.extend(support.warnings);
    notes
}

/// Compute Fukui-style local reactivity descriptors from EHT frontier orbitals.
pub fn compute_fukui_descriptors(
    elements: &[u8],
    positions: &[[f64; 3]],
    eht_result: &crate::eht::EhtResult,
) -> FukuiDescriptors {
    let frontier = compute_frontier_descriptors(elements, positions, eht_result);
    let f_plus = frontier.lumo_atom_contributions.clone();
    let f_minus = frontier.homo_atom_contributions.clone();
    let f_radical: Vec<f64> = f_plus
        .iter()
        .zip(f_minus.iter())
        .map(|(fp, fm)| 0.5 * (fp + fm))
        .collect();
    let dual_descriptor: Vec<f64> = f_plus
        .iter()
        .zip(f_minus.iter())
        .map(|(fp, fm)| fp - fm)
        .collect();

    let condensed: Vec<CondensedFukuiAtom> = (0..elements.len())
        .map(|idx| CondensedFukuiAtom {
            atom_index: idx,
            f_plus: f_plus[idx],
            f_minus: f_minus[idx],
            f_radical: f_radical[idx],
            dual_descriptor: dual_descriptor[idx],
        })
        .collect();

    FukuiDescriptors {
        num_atoms: elements.len(),
        f_plus,
        f_minus,
        f_radical,
        dual_descriptor,
        condensed,
        homo_energy: frontier.homo_energy,
        lumo_energy: frontier.lumo_energy,
        gap: frontier.gap,
        validity_notes: validity_notes(elements),
    }
}

fn sorted_scores(mut scores: Vec<ReactivitySiteScore>) -> Vec<ReactivitySiteScore> {
    scores.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    scores
}

/// Build empirical local-reactivity rankings from Fukui descriptors and Mulliken charges.
pub fn rank_reactivity_sites(
    fukui: &FukuiDescriptors,
    mulliken_charges: &[f64],
) -> ReactivityRanking {
    let n = fukui.num_atoms.min(mulliken_charges.len());

    let mut nucleophilic_attack_sites = Vec::with_capacity(n);
    let mut electrophilic_attack_sites = Vec::with_capacity(n);
    let mut radical_attack_sites = Vec::with_capacity(n);

    for i in 0..n {
        let q = mulliken_charges[i];
        let fp = fukui.f_plus[i];
        let fm = fukui.f_minus[i];
        let f0 = fukui.f_radical[i];

        // Positive charge reinforces nucleophilic attack susceptibility.
        let nuc_score = fp + 0.25 * q.max(0.0);
        // Negative charge reinforces electrophilic attack susceptibility.
        let elec_score = fm + 0.25 * (-q).max(0.0);
        let rad_score = f0 + 0.1 * q.abs();

        nucleophilic_attack_sites.push(ReactivitySiteScore {
            atom_index: i,
            score: nuc_score,
        });
        electrophilic_attack_sites.push(ReactivitySiteScore {
            atom_index: i,
            score: elec_score,
        });
        radical_attack_sites.push(ReactivitySiteScore {
            atom_index: i,
            score: rad_score,
        });
    }

    ReactivityRanking {
        nucleophilic_attack_sites: sorted_scores(nucleophilic_attack_sites),
        electrophilic_attack_sites: sorted_scores(electrophilic_attack_sites),
        radical_attack_sites: sorted_scores(radical_attack_sites),
        notes: vec![
            "Scores are empirical composites of condensed Fukui terms and Mulliken charge bias.".to_string(),
            "Use ranking order for exploratory prioritization; values are not calibrated kinetic barriers.".to_string(),
        ],
    }
}

fn gaussian(x: f64, mu: f64, sigma: f64) -> f64 {
    let s = sigma.max(1e-6);
    let norm = 1.0 / (s * (2.0 * std::f64::consts::PI).sqrt());
    let dx = x - mu;
    norm * (-0.5 * dx * dx / (s * s)).exp()
}

/// Lorentzian line shape: L(x) = (1/π) · γ / [(x - x₀)² + γ²]
fn lorentzian(x: f64, x0: f64, gamma: f64) -> f64 {
    let g = gamma.max(1e-6);
    let dx = x - x0;
    g / (std::f64::consts::PI * (dx * dx + g * g))
}

/// Broadening line shape type for UV-Vis spectra.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum BroadeningType {
    /// Gaussian broadening (default, original behavior)
    Gaussian,
    /// Lorentzian broadening (natural NMR line shape)
    Lorentzian,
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

/// An excitation from sTDA-xTB with proper oscillator strength.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StdaExcitation {
    /// Excitation energy in eV.
    pub energy_ev: f64,
    /// Wavelength in nm.
    pub wavelength_nm: f64,
    /// Oscillator strength (dimensionless).
    pub oscillator_strength: f64,
    /// Occupied MO index.
    pub from_mo: usize,
    /// Virtual MO index.
    pub to_mo: usize,
    /// Transition dipole moment magnitude (Debye).
    pub transition_dipole: f64,
}

/// sTDA-xTB UV-Vis spectrum with proper excitations and oscillator strengths.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StdaUvVisSpectrum {
    /// Energy axis in eV.
    pub energies_ev: Vec<f64>,
    /// Wavelength axis in nm.
    pub wavelengths_nm: Vec<f64>,
    /// Molar absorptivity (ε) axis (L/(mol·cm)).
    pub absorptivity: Vec<f64>,
    /// Excitations used for the spectrum.
    pub excitations: Vec<StdaExcitation>,
    /// Broadening width in eV.
    pub sigma: f64,
    /// Broadening type used.
    pub broadening: BroadeningType,
    /// Notes.
    pub notes: Vec<String>,
}

const EV_TO_NM: f64 = 1239.841984;

/// Single excitations from the same EHT orbitals used for the absorption spectrum.
///
/// Dark transitions (`f ≈ 0`) are kept so emission selection can apply Kasha's rule.
pub fn collect_stda_excitations(
    elements: &[u8],
    positions: &[[f64; 3]],
    e_window: f64,
) -> Result<Vec<StdaExcitation>, String> {
    let eht = crate::eht::solve_eht(elements, positions, None)?;
    let basis = crate::eht::basis::build_basis(elements, positions);
    let orbital_energies = eht.energies;
    let coefficients = eht.coefficients;
    let n_basis = orbital_energies.len();
    let n_occ = eht.n_electrons.div_ceil(2);
    let n_virt = n_basis.saturating_sub(n_occ);
    if n_occ == 0 || n_virt == 0 {
        return Err("No occupied or virtual orbitals for sTDA".to_string());
    }

    let n_ao = coefficients.len();
    // ⟨i|r|a⟩ over the real EHT orbitals. Replacing it by atom centers would
    // drop the one-center s-p terms and make f depend on the origin.
    let dipole = crate::eht::overlap::build_dipole_matrices(&basis);
    let c = nalgebra::DMatrix::from_fn(n_ao, n_basis, |mu, mo| coefficients[mu][mo]);
    let dipole_mo = dipole.map(|d| c.tr_mul(&(d * &c)));
    let mut excitations = Vec::new();
    for occ in 0..n_occ.min(n_basis) {
        for virt in n_occ..n_basis {
            let delta_e = orbital_energies[virt] - orbital_energies[occ];
            if delta_e <= 0.01 || delta_e > e_window {
                continue;
            }

            // A singlet excitation carries √2 ⟨i|r|a⟩ (both spins contribute).
            let tdm_sq = 2.0
                * dipole_mo
                    .iter()
                    .map(|d| d[(occ, virt)].powi(2))
                    .sum::<f64>();
            let delta_e_ha = delta_e / 27.211386;
            let f_osc = (2.0 / 3.0) * delta_e_ha * tdm_sq;
            excitations.push(StdaExcitation {
                energy_ev: delta_e,
                wavelength_nm: EV_TO_NM / delta_e,
                oscillator_strength: f_osc,
                from_mo: occ,
                to_mo: virt,
                transition_dipole: tdm_sq.sqrt() * 2.541_746_473, // e·bohr → Debye
            });
        }
    }
    Ok(excitations)
}

/// Build an sTDA UV-Vis spectrum from EHT molecular orbitals.
///
/// The simplified Tamm-Dancoff approximation (sTDA) selects single excitations
/// from occupied→virtual MO pairs, computes transition dipole moments from
/// the MO coefficients, and derives oscillator strengths.
///
/// `elements`: atomic numbers
/// `positions`: Cartesian coordinates in Å
/// `sigma`: broadening width in eV (typically 0.2–0.5)
/// `e_min`, `e_max`: energy window in eV
/// `n_points`: grid resolution
/// `broadening`: Gaussian or Lorentzian line shape
pub fn compute_stda_uvvis_spectrum(
    elements: &[u8],
    positions: &[[f64; 3]],
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
    broadening: BroadeningType,
) -> Result<StdaUvVisSpectrum, String> {
    if !sigma.is_finite() || sigma <= 0.0 {
        return Err(format!("sigma must be finite and > 0 (got {sigma})"));
    }
    if !e_min.is_finite() || !e_max.is_finite() {
        return Err(format!("e_min/e_max must be finite (got {e_min}, {e_max})"));
    }
    if e_max <= e_min {
        return Err(format!(
            "e_max must be greater than e_min (got {e_min}..{e_max})"
        ));
    }
    if n_points < 2 {
        return Err("n_points must be >= 2".to_string());
    }
    // Keep energies and coefficients on the same electronic-structure model.
    // Mixing xTB orbital energies with EHT MO coefficients produces inconsistent transition energies.
    let n_points = n_points.max(2);
    let span = (e_max - e_min).max(1e-6);
    let step = span / (n_points as f64 - 1.0);
    let energies_ev: Vec<f64> = (0..n_points).map(|i| e_min + step * i as f64).collect();
    let wavelengths_nm: Vec<f64> = energies_ev
        .iter()
        .map(|&e| if e > 0.01 { EV_TO_NM / e } else { 0.0 })
        .collect();
    let mut absorptivity = vec![0.0; n_points];

    let e_window = e_max + 2.0 * sigma;
    let mut excitations = collect_stda_excitations(elements, positions, e_window)?;
    excitations.retain(|ex| ex.oscillator_strength >= 1e-8);
    for ex in &excitations {
        let scale = ex.oscillator_strength * 28700.0;
        for (idx, &e) in energies_ev.iter().enumerate() {
            absorptivity[idx] += scale
                * match broadening {
                    BroadeningType::Gaussian => gaussian(e, ex.energy_ev, sigma),
                    BroadeningType::Lorentzian => lorentzian(e, ex.energy_ev, sigma),
                };
        }
    }

    // Sort excitations by oscillator strength (descending)
    excitations.sort_by(|a, b| {
        b.oscillator_strength
            .partial_cmp(&a.oscillator_strength)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    excitations.truncate(50); // Keep top 50

    let broadening_name = match broadening {
        BroadeningType::Gaussian => "Gaussian",
        BroadeningType::Lorentzian => "Lorentzian",
    };

    Ok(StdaUvVisSpectrum {
        energies_ev,
        wavelengths_nm,
        absorptivity,
        excitations,
        sigma,
        broadening,
        notes: vec![
            format!("sTDA UV-Vis spectrum using internally consistent EHT MO transitions with {} broadening (σ = {} eV).", broadening_name, sigma),
            "Oscillator strengths use the full dipole integrals between EHT orbitals; there is no configuration interaction, so intensities are approximate.".to_string(),
            "Molar absorptivity (ε) values are semi-quantitative; use for trend analysis and peak identification.".to_string(),
        ],
    })
}

/// Build an exploratory UV-Vis-like spectrum from low-cost EHT occupied→virtual transitions.
///
/// The intensities are products of orbital coefficients, which change when the
/// molecule is rotated. [`compute_eht_uv_vis_spectrum`] uses oscillator strengths.
pub fn compute_uv_vis_like_spectrum(
    eht_result: &crate::eht::EhtResult,
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
) -> UvVisSpectrum {
    let mut peaks = Vec::new();
    for occ in 0..=eht_result.homo_index {
        for virt in eht_result.lumo_index..eht_result.energies.len() {
            let delta_e = eht_result.energies[virt] - eht_result.energies[occ];
            if delta_e <= 1e-6 {
                continue;
            }
            let overlap_strength: f64 = eht_result
                .coefficients
                .iter()
                .map(|row| (row[occ] * row[virt]).abs())
                .sum();
            peaks.push(UvVisPeak {
                energy_ev: delta_e,
                wavelength_nm: EV_TO_NM / delta_e,
                intensity: overlap_strength * overlap_strength,
                from_mo: occ,
                to_mo: virt,
            });
        }
    }
    uv_vis_from_peaks(
        peaks,
        [sigma, e_min, e_max],
        n_points,
        "Exploratory UV-Vis-like spectrum from EHT MO energy differences and coefficient-overlap intensity proxy.",
    )
}

/// Exploratory UV-Vis spectrum: every occupied→virtual EHT transition, with its
/// oscillator strength as intensity.
///
/// `positions` are in Å; `sigma`, `e_min` and `e_max` in eV.
///
/// # Errors
///
/// As [`collect_stda_excitations`].
pub fn compute_eht_uv_vis_spectrum(
    elements: &[u8],
    positions: &[[f64; 3]],
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
) -> Result<UvVisSpectrum, String> {
    let peaks = collect_stda_excitations(elements, positions, f64::INFINITY)?
        .into_iter()
        .map(|excitation| UvVisPeak {
            energy_ev: excitation.energy_ev,
            wavelength_nm: excitation.wavelength_nm,
            intensity: excitation.oscillator_strength,
            from_mo: excitation.from_mo,
            to_mo: excitation.to_mo,
        })
        .collect();
    Ok(uv_vis_from_peaks(
        peaks,
        [sigma, e_min, e_max],
        n_points,
        "Exploratory UV-Vis spectrum from EHT MO energy differences and oscillator strengths.",
    ))
}

/// Broaden the peaks on a grid and keep the strongest ones.
fn uv_vis_from_peaks(
    mut peaks: Vec<UvVisPeak>,
    [sigma, e_min, e_max]: [f64; 3],
    n_points: usize,
    note: &str,
) -> UvVisSpectrum {
    let n_points = n_points.max(2);
    let step = (e_max - e_min).max(1e-6) / (n_points as f64 - 1.0);
    let energies_ev: Vec<f64> = (0..n_points).map(|i| e_min + step * i as f64).collect();
    peaks.retain(|peak| peak.intensity > 1e-12);
    let intensities = energies_ev
        .iter()
        .map(|&e| {
            peaks
                .iter()
                .map(|peak| peak.intensity * gaussian(e, peak.energy_ev, sigma))
                .sum()
        })
        .collect();
    peaks.sort_by(|a, b| b.intensity.total_cmp(&a.intensity));
    peaks.truncate(24); // the strongest ones

    UvVisSpectrum {
        energies_ev,
        intensities,
        peaks,
        sigma,
        notes: vec![
            note.to_string(),
            "This is a qualitative visualization aid, not a calibrated excited-state method (no CI/TDDFT).".to_string(),
        ],
    }
}

fn has_bond_order(
    mol: &crate::graph::Molecule,
    a: usize,
    b: usize,
    order: crate::graph::BondOrder,
) -> bool {
    let ia = petgraph::graph::NodeIndex::new(a);
    let ib = petgraph::graph::NodeIndex::new(b);
    if let Some(edge_idx) = mol.graph.find_edge(ia, ib) {
        return mol.graph[edge_idx].order == order;
    }
    false
}

fn is_carboxylic_acid_oxygen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    if atom.element != 8 {
        return false;
    }

    let neighbors: Vec<_> = mol.graph.neighbors(idx).collect();
    let has_h = neighbors.iter().any(|n| mol.graph[*n].element == 1);
    if !has_h {
        return false;
    }

    let carbon_neighbor = neighbors.iter().find(|n| mol.graph[**n].element == 6);
    if let Some(c_idx) = carbon_neighbor {
        let c_neighbors: Vec<_> = mol.graph.neighbors(*c_idx).collect();
        let carbonyl_o_count = c_neighbors
            .iter()
            .filter(|n| mol.graph[**n].element == 8)
            .filter(|n| {
                has_bond_order(
                    mol,
                    c_idx.index(),
                    n.index(),
                    crate::graph::BondOrder::Double,
                )
            })
            .count();
        return carbonyl_o_count >= 1;
    }

    false
}

fn is_phenol_oxygen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    if atom.element != 8 {
        return false;
    }
    let neighbors: Vec<_> = mol.graph.neighbors(idx).collect();
    let has_h = neighbors.iter().any(|n| mol.graph[*n].element == 1);
    if !has_h {
        return false;
    }
    neighbors.iter().any(|n| {
        if mol.graph[*n].element != 6 {
            return false;
        }
        mol.graph
            .edges(*n)
            .any(|e| matches!(e.weight().order, crate::graph::BondOrder::Aromatic))
    })
}

fn is_thiol_sulfur(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    if atom.element != 16 {
        return false;
    }
    mol.graph.neighbors(idx).any(|n| mol.graph[n].element == 1)
}

fn is_neutral_amine_nitrogen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    if atom.element != 7 || atom.formal_charge != 0 {
        return false;
    }
    if !matches!(atom.hybridization, crate::graph::Hybridization::SP3) {
        return false;
    }
    !has_aromatic_bond(mol, atom_idx)
}

fn hydrogen_neighbor_count(mol: &crate::graph::Molecule, atom_idx: usize) -> usize {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    mol.graph
        .neighbors(idx)
        .filter(|n| mol.graph[*n].element == 1)
        .count()
}

fn has_aromatic_bond(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    mol.graph
        .edges(idx)
        .any(|e| matches!(e.weight().order, crate::graph::BondOrder::Aromatic))
}

/// A protonated nitrogen (`[NH4+]`, `[NH3+]R`, pyridinium) is an acid.
/// Quaternary ammonium and nitro nitrogens have no N-H and are not acids.
fn is_ammonium_like_nitrogen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    atom.element == 7 && atom.formal_charge > 0 && hydrogen_neighbor_count(mol, atom_idx) > 0
}

/// Pyrrole/indole N-H: neutral aromatic nitrogen that still carries a proton.
fn is_pyrrole_like_nitrogen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    atom.element == 7
        && atom.formal_charge == 0
        && hydrogen_neighbor_count(mol, atom_idx) > 0
        && has_aromatic_bond(mol, atom_idx)
}

/// Pyridine/imidazole N: aromatic nitrogen with no N-H, so the lone pair is
/// available for protonation.
fn is_pyridine_like_nitrogen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    atom.element == 7
        && atom.formal_charge <= 0
        && hydrogen_neighbor_count(mol, atom_idx) == 0
        && has_aromatic_bond(mol, atom_idx)
}

/// Primary/secondary aniline nitrogen: neutral N attached to an aromatic
/// carbon but not part of the ring and not an amide.
fn is_aniline_like_nitrogen(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    let atom = &mol.graph[idx];
    if atom.element != 7 || atom.formal_charge != 0 || has_aromatic_bond(mol, atom_idx) {
        return false;
    }
    let h_count = hydrogen_neighbor_count(mol, atom_idx);
    if !(1..=2).contains(&h_count) {
        return false;
    }
    if mol
        .graph
        .neighbors(idx)
        .any(|n| is_carbonyl_carbon(mol, n.index()))
    {
        return false;
    }
    mol.graph
        .neighbors(idx)
        .any(|n| mol.graph[n].element == 6 && has_aromatic_bond(mol, n.index()))
}

fn is_carbonyl_carbon(mol: &crate::graph::Molecule, atom_idx: usize) -> bool {
    let idx = petgraph::graph::NodeIndex::new(atom_idx);
    if mol.graph[idx].element != 6 {
        return false;
    }
    mol.graph.neighbors(idx).any(|o| {
        mol.graph[o].element == 8
            && has_bond_order(mol, atom_idx, o.index(), crate::graph::BondOrder::Double)
    })
}

/// Estimate acidic/basic pKa sites from graph environment and Gasteiger charges.
pub fn estimate_empirical_pka(mol: &crate::graph::Molecule, charges: &[f64]) -> EmpiricalPkaResult {
    let n = mol.graph.node_count().min(charges.len());
    let mut acidic_sites = Vec::new();
    let mut basic_sites = Vec::new();

    for atom_idx in 0..n {
        let q = charges[atom_idx];

        if is_carboxylic_acid_oxygen(mol, atom_idx) {
            acidic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "acidic".to_string(),
                environment: "carboxylic_acid_oxygen".to_string(),
                estimated_pka: (4.5 - 2.0 * q).clamp(-1.0, 14.0),
                confidence: 0.82,
            });
        } else if is_phenol_oxygen(mol, atom_idx) {
            acidic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "acidic".to_string(),
                environment: "phenol_oxygen".to_string(),
                estimated_pka: (10.0 - 1.5 * q).clamp(2.0, 16.0),
                confidence: 0.68,
            });
        } else if is_thiol_sulfur(mol, atom_idx) {
            acidic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "acidic".to_string(),
                environment: "thiol_sulfur".to_string(),
                estimated_pka: (10.5 - 1.2 * q).clamp(2.0, 16.0),
                confidence: 0.64,
            });
        } else if is_ammonium_like_nitrogen(mol, atom_idx) {
            let (environment, base_pka, confidence) = if has_aromatic_bond(mol, atom_idx) {
                ("pyridinium_like", 5.2, 0.60)
            } else {
                ("ammonium_like", 9.7, 0.62)
            };
            acidic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "acidic".to_string(),
                environment: environment.to_string(),
                estimated_pka: (base_pka - 1.0 * q).clamp(4.0, 14.0),
                confidence,
            });
        } else if is_pyrrole_like_nitrogen(mol, atom_idx) {
            acidic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "acidic".to_string(),
                environment: "pyrrole_like_nitrogen".to_string(),
                estimated_pka: (16.0 - 1.2 * q).clamp(8.0, 16.5),
                confidence: 0.55,
            });
        }

        if is_neutral_amine_nitrogen(mol, atom_idx) {
            let h_count = hydrogen_neighbor_count(mol, atom_idx);
            let base_pka = if h_count >= 2 {
                10.8
            } else if h_count == 1 {
                10.4
            } else {
                9.8
            };
            basic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "basic".to_string(),
                environment: "aliphatic_amine".to_string(),
                estimated_pka: (base_pka - 2.5 * q).clamp(2.0, 14.5),
                confidence: 0.75,
            });
        } else if is_pyridine_like_nitrogen(mol, atom_idx) {
            basic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "basic".to_string(),
                environment: "aromatic_nitrogen".to_string(),
                estimated_pka: (5.2 - 1.8 * q).clamp(-1.0, 10.0),
                confidence: 0.6,
            });
        } else if is_aniline_like_nitrogen(mol, atom_idx) {
            basic_sites.push(EmpiricalPkaSite {
                atom_index: atom_idx,
                site_type: "basic".to_string(),
                environment: "aniline_like".to_string(),
                estimated_pka: (4.6 - 2.0 * q).clamp(0.0, 8.0),
                confidence: 0.55,
            });
        }
    }

    acidic_sites.sort_by(|a, b| {
        a.estimated_pka
            .partial_cmp(&b.estimated_pka)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    basic_sites.sort_by(|a, b| {
        b.estimated_pka
            .partial_cmp(&a.estimated_pka)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    EmpiricalPkaResult {
        acidic_sites,
        basic_sites,
        notes: vec![
            "Empirical pKa estimates use simple graph environments plus Gasteiger-charge adjustments; values are coarse screening hints, not publication-grade predictions.".to_string(),
            "Best use is relative ranking within related congeneric series under similar conditions.".to_string(),
        ],
    }
}

/// Apply a lightweight aromatic stabilization correction on top of raw UFF energy.
pub fn apply_aromatic_uff_correction(
    mol: &crate::graph::Molecule,
    raw_energy_kcal_mol: f64,
) -> UffHeuristicEnergy {
    let aromatic_bond_count = mol
        .graph
        .edge_references()
        .filter(|e| matches!(e.weight().order, crate::graph::BondOrder::Aromatic))
        .count();
    let aromatic_stabilization_kcal_mol = -0.08 * aromatic_bond_count as f64;

    UffHeuristicEnergy {
        raw_energy_kcal_mol,
        aromatic_stabilization_kcal_mol,
        corrected_energy_kcal_mol: raw_energy_kcal_mol + aromatic_stabilization_kcal_mol,
        aromatic_bond_count,
        notes: vec![
            "Aromatic correction is an empirical post-UFF heuristic tied to aromatic bond count and should be used for ranking guidance only.".to_string(),
            "Raw UFF and corrected values are both reported so downstream workflows can choose their own policy.".to_string(),
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn excitations_do_not_depend_on_the_origin() {
        let elements = [6u8, 8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [1.22, 0.0, 0.0],
            [-0.55, 0.94, 0.0],
            [-0.55, -0.94, 0.0],
        ];
        let moved = positions.map(|p| [p[0] + 7.0, p[1] - 4.0, p[2] + 11.0]);
        let here = collect_stda_excitations(&elements, &positions, 30.0).unwrap();
        let there = collect_stda_excitations(&elements, &moved, 30.0).unwrap();
        assert_eq!(here.len(), there.len());
        for (a, b) in here.iter().zip(&there) {
            assert!(
                (a.oscillator_strength - b.oscillator_strength).abs() < 1e-8,
                "{a:?} vs {b:?}"
            );
        }
    }

    #[test]
    fn uv_vis_keeps_the_strongest_peaks() {
        let conformer = crate::embed("CCO", 42);
        let positions: Vec<[f64; 3]> = conformer
            .coords
            .chunks_exact(3)
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let eht = crate::eht::solve_eht(&conformer.elements, &positions, None).unwrap();
        let spectrum = compute_uv_vis_like_spectrum(&eht, 0.3, 0.0, 40.0, 50);
        assert_eq!(spectrum.peaks.len(), 24);
        let strength = |occ: usize, virt: usize| {
            eht.coefficients
                .iter()
                .map(|row| (row[occ] * row[virt]).abs())
                .sum::<f64>()
                .powi(2)
        };
        let mut all: Vec<f64> = (0..=eht.homo_index)
            .flat_map(|o| (eht.lumo_index..eht.energies.len()).map(move |v| (o, v)))
            .map(|(o, v)| strength(o, v))
            .collect();
        all.sort_by(|a, b| b.total_cmp(a));
        assert!((spectrum.peaks[23].intensity - all[23]).abs() < 1e-12);
    }

    #[test]
    fn uv_vis_does_not_depend_on_the_orientation() {
        let conformer = crate::embed("NC=O", 42);
        let positions: Vec<[f64; 3]> = conformer
            .coords
            .chunks_exact(3)
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let rotation = nalgebra::Rotation3::from_euler_angles(0.4, -1.1, 2.3);
        let turned: Vec<[f64; 3]> = positions
            .iter()
            .map(|&p| (rotation * nalgebra::Vector3::from(p)).into())
            .collect();
        let [a, b] = [&positions, &turned].map(|p| {
            compute_eht_uv_vis_spectrum(&conformer.elements, p, 0.3, 0.0, 40.0, 80).unwrap()
        });
        assert!(a.intensities.iter().any(|&i| i > 0.1));
        for (x, y) in a.intensities.iter().zip(&b.intensities) {
            assert!((x - y).abs() < 1e-8, "{x} vs {y}");
        }
    }

    #[test]
    fn test_h2_frontier_contributions_are_symmetric() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let eht = crate::eht::solve_eht(&elements, &positions, None).unwrap();
        let descriptors = compute_frontier_descriptors(&elements, &positions, &eht);

        assert!(
            (descriptors.homo_atom_contributions[0] - descriptors.homo_atom_contributions[1]).abs()
                < 1e-6
        );
        assert!(
            (descriptors.lumo_atom_contributions[0] - descriptors.lumo_atom_contributions[1]).abs()
                < 1e-6
        );
    }

    #[test]
    fn test_frontier_contributions_are_normalized() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let eht = crate::eht::solve_eht(&elements, &positions, None).unwrap();
        let descriptors = compute_frontier_descriptors(&elements, &positions, &eht);

        let homo_sum: f64 = descriptors.homo_atom_contributions.iter().sum();
        let lumo_sum: f64 = descriptors.lumo_atom_contributions.iter().sum();
        assert!((homo_sum - 1.0).abs() < 1e-6);
        assert!((lumo_sum - 1.0).abs() < 1e-6);
    }

    #[test]
    fn test_fukui_descriptors_are_consistent_and_normalized() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let eht = crate::eht::solve_eht(&elements, &positions, None).unwrap();
        let fukui = compute_fukui_descriptors(&elements, &positions, &eht);

        let f_plus_sum: f64 = fukui.f_plus.iter().sum();
        let f_minus_sum: f64 = fukui.f_minus.iter().sum();
        let f0_sum: f64 = fukui.f_radical.iter().sum();
        assert!((f_plus_sum - 1.0).abs() < 1e-6);
        assert!((f_minus_sum - 1.0).abs() < 1e-6);
        assert!((f0_sum - 1.0).abs() < 1e-6);
        assert_eq!(fukui.condensed.len(), elements.len());
    }

    #[test]
    fn test_uv_vis_like_spectrum_has_requested_grid() {
        let elements = [6u8, 6, 1, 1, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [1.34, 0.0, 0.0],
            [-0.6, 0.92, 0.0],
            [-0.6, -0.92, 0.0],
            [1.94, 0.92, 0.0],
            [1.94, -0.92, 0.0],
        ];
        let eht = crate::eht::solve_eht(&elements, &positions, None).unwrap();
        let spec = compute_uv_vis_like_spectrum(&eht, 0.2, 0.5, 8.0, 300);
        assert_eq!(spec.energies_ev.len(), 300);
        assert_eq!(spec.intensities.len(), 300);
    }

    #[test]
    fn test_stda_uvvis_validates_parameters_and_returns_spectrum() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239987, 0.927297, 0.0],
        ];
        let spectrum = compute_stda_uvvis_spectrum(
            &elements,
            &positions,
            0.3,
            1.0,
            40.0,
            4000,
            BroadeningType::Gaussian,
        )
        .unwrap();
        assert_eq!(spectrum.energies_ev.len(), 4000);
        assert_eq!(spectrum.wavelengths_nm.len(), 4000);
        assert_eq!(spectrum.absorptivity.len(), 4000);
        // 4 occupied × 2 virtual orbitals; one of them (b1 → b2) is forbidden.
        assert_eq!(spectrum.excitations.len(), 7, "{:?}", spectrum.excitations);
        assert!(spectrum
            .energies_ev
            .iter()
            .chain(spectrum.wavelengths_nm.iter())
            .chain(spectrum.absorptivity.iter())
            .all(|value| value.is_finite()));
        // The area under ε(E) is 28700 L/(mol·cm)·eV per unit of f.
        let area = spectrum.absorptivity.iter().sum::<f64>() * 39.0 / 3999.0;
        let f: f64 = spectrum
            .excitations
            .iter()
            .map(|ex| ex.oscillator_strength)
            .sum();
        assert!((area / (28700.0 * f) - 1.0).abs() < 1e-3, "{area} vs {f}");

        let lorentz = compute_stda_uvvis_spectrum(
            &elements,
            &positions,
            0.3,
            1.0,
            40.0,
            4000,
            BroadeningType::Lorentzian,
        )
        .unwrap();
        assert_ne!(spectrum.absorptivity, lorentz.absorptivity);

        for (sigma, e_min, e_max, n_points) in [
            (0.0, 1.0, 8.0, 500),
            (-0.3, 1.0, 8.0, 500),
            (f64::NAN, 1.0, 8.0, 500),
            (0.3, 2.0, 1.0, 500),
            (0.3, f64::NAN, 8.0, 500),
            (0.3, 1.0, f64::NAN, 500),
            (0.3, 1.0, 8.0, 1),
        ] {
            assert!(
                compute_stda_uvvis_spectrum(
                    &elements,
                    &positions,
                    sigma,
                    e_min,
                    e_max,
                    n_points,
                    BroadeningType::Gaussian,
                )
                .is_err(),
                "sigma={sigma}, window={e_min}..{e_max}, n_points={n_points}"
            );
        }
    }

    #[test]
    fn test_empirical_pka_detects_carboxylic_acid_site() {
        let mol = crate::graph::Molecule::from_smiles("CC(=O)O").unwrap();
        let charges = crate::compute_charges("CC(=O)O").unwrap().charges;
        let result = estimate_empirical_pka(&mol, &charges);

        assert!(!result.acidic_sites.is_empty());
        assert!(result
            .acidic_sites
            .iter()
            .any(|site| site.environment == "carboxylic_acid_oxygen"));
    }

    #[test]
    fn test_empirical_pka_rejects_false_sites_and_covers_aromatic_nitrogen() {
        fn result_for(smiles: &str) -> EmpiricalPkaResult {
            let mol = crate::graph::Molecule::from_smiles(smiles).unwrap();
            let charges = crate::compute_charges(smiles).unwrap().charges;
            estimate_empirical_pka(&mol, &charges)
        }

        for smiles in ["C[N+](C)(C)C", "O=[N+]([O-])c1ccccc1"] {
            let result = result_for(smiles);
            assert!(
                result.acidic_sites.is_empty(),
                "{smiles}: false acidic site"
            );
            assert!(result.basic_sites.is_empty(), "{smiles}: false basic site");
        }

        let pyrrole = result_for("c1cc[nH]c1");
        assert!(pyrrole.basic_sites.is_empty(), "pyrrole N-H is not basic");
        assert_eq!(pyrrole.acidic_sites.len(), 1);
        assert_eq!(pyrrole.acidic_sites[0].environment, "pyrrole_like_nitrogen");
        assert!((14.0..=16.5).contains(&pyrrole.acidic_sites[0].estimated_pka));

        let imidazole = result_for("c1cnc[nH]1");
        assert_eq!(imidazole.acidic_sites.len(), 1);
        assert_eq!(imidazole.basic_sites.len(), 1);
        assert_eq!(imidazole.basic_sites[0].environment, "aromatic_nitrogen");

        let aniline = result_for("Nc1ccccc1");
        assert!(aniline.acidic_sites.is_empty());
        assert_eq!(aniline.basic_sites.len(), 1);
        assert_eq!(aniline.basic_sites[0].environment, "aniline_like");
        assert!((3.0..=7.0).contains(&aniline.basic_sites[0].estimated_pka));

        let pyridinium = result_for("c1cc[nH+]cc1");
        assert_eq!(pyridinium.acidic_sites.len(), 1);
        assert_eq!(pyridinium.acidic_sites[0].environment, "pyridinium_like");
        assert!((4.0..=7.0).contains(&pyridinium.acidic_sites[0].estimated_pka));

        let ammonium = result_for("[NH4+]");
        assert_eq!(ammonium.acidic_sites.len(), 1);
        assert_eq!(ammonium.acidic_sites[0].environment, "ammonium_like");

        let acetamide = result_for("CC(=O)N");
        assert!(acetamide.basic_sites.is_empty(), "amide N is not basic");
        let acetanilide = result_for("CC(=O)Nc1ccccc1");
        assert!(
            acetanilide.basic_sites.is_empty(),
            "aryl amide N is not basic"
        );
    }

    #[test]
    fn test_aromatic_uff_correction_is_negative_for_benzene() {
        let mol = crate::graph::Molecule::from_smiles("c1ccccc1").unwrap();
        let result = apply_aromatic_uff_correction(&mol, 10.0);
        assert!(result.aromatic_bond_count >= 6);
        assert!(result.aromatic_stabilization_kcal_mol < 0.0);
        assert!(result.corrected_energy_kcal_mol < result.raw_energy_kcal_mol);
    }
}
