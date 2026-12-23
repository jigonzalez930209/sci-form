//! Ensemble ML models with non-linear predictions and uncertainty estimates.
//!
//! The pKa and BBB predictors are crude rule-based heuristics, not validated
//! models: use them for coarse screening only.
//!
//! Extends the base linear models with:
//! - Decision-tree-like cascading rules for LogP, solubility, pKa
//! - TPSA (Topological Polar Surface Area) descriptor
//! - Veber rule analysis for oral bioavailability
//! - BBB permeability prediction
//! - Consensus scoring with prediction confidence

use super::descriptors::MolecularDescriptors;
use crate::error::SciFormError;
use serde::{Deserialize, Serialize};

/// Extended ML property predictions with uncertainty and additional properties.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnsembleResult {
    /// Predicted LogP (consensus of 3 models).
    pub logp: f64,
    /// Standard deviation across LogP models (uncertainty).
    pub logp_std: f64,
    /// Predicted aqueous solubility (log S, mol/L).
    pub log_solubility: f64,
    /// Predicted TPSA (Å²).
    pub tpsa: f64,
    /// Predicted pKa for the most acidic group.
    pub pka_acidic: Option<f64>,
    /// Predicted pKa for the most basic group.
    pub pka_basic: Option<f64>,
    /// Veber oral bioavailability rules.
    pub veber: VeberResult,
    /// BBB permeability prediction.
    pub bbb_permeable: bool,
    /// BBB permeability score (0–1).
    pub bbb_score: f64,
    /// Overall prediction confidence (0–1).
    pub confidence: f64,
}

/// Veber's rules for oral bioavailability.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VeberResult {
    /// TPSA ≤ 140 Å².
    pub tpsa_ok: bool,
    /// Number of rotatable bonds ≤ 10.
    pub rotb_ok: bool,
    /// Passes Veber rules (both criteria met).
    pub passes: bool,
}

/// Topological environment of a polar atom, used to look up its Ertl TPSA
/// fragment contribution.
///
/// * `n_heavy` — number of non-hydrogen neighbours
/// * `n_h` — number of hydrogen neighbours
/// * `orders` — sorted bond orders towards the heavy neighbours, using the
///   encoding 1 = single, 2 = double, 3 = triple, 4 = aromatic (order 1.5)
/// * `in_three_ring` — the atom sits in a three-membered ring
#[derive(Debug, Clone, PartialEq, Eq)]
struct TpsaEnvironment {
    n_heavy: usize,
    n_h: usize,
    orders: Vec<u8>,
    in_three_ring: bool,
}

/// Contribution of each atom type to TPSA (Å²).
///
/// Ertl, P., Rohde, B., Selzer, P. (2000), *J. Med. Chem.* **43**, 100 —
/// "Fast Calculation of Molecular Polar Surface Area as a Sum of
/// Fragment-Based Contributions …".
///
/// The fragment values below are the ones implemented by RDKit's
/// `rdMolDescriptors.CalcTPSA` (TPSA fragment table v2.0.0); they are
/// reproduced here so that sci-form and RDKit agree on the same molecules.
fn tpsa_contribution(z: u8, env: &TpsaEnvironment) -> f64 {
    let TpsaEnvironment {
        n_heavy,
        n_h,
        orders,
        in_three_ring,
    } = env;
    match z {
        // ---------------- nitrogen ----------------
        7 => match (n_heavy, n_h, orders.as_slice()) {
            (0, 3, []) => 35.00,  // NH3
            (0, 4, []) => 36.50,  // NH4+
            (1, 0, [2]) => 22.30, // =N-
            (1, 0, [3]) => 23.79, // #N
            (1, 1, [2]) => 23.85, // =NH
            (1, 2, [1]) => 26.02, // -NH2
            (1, 3, [1]) => 27.64, // -NH3+
            (2, 0, [1, 2]) => 12.36,
            (2, 0, [1, 3]) => 4.36,
            (2, 0, [4, 4]) => 12.89, // aromatic, pyridine type
            (2, 0, [2, 2]) => 14.10,
            (2, 1, [1, 1]) => 12.03,   // >NH-
            (2, 1, [4, 4]) => 15.79,   // aromatic, pyrrole type
            (3, 0, [1, 1, 1]) => 3.24, // >N-
            (3, 0, [1, 1, 2]) => 3.01,
            (3, 0, [1, 4, 4]) => 4.93,
            (3, 0, [4, 4, 4]) => 4.41,
            (4, 0, [1, 1, 1, 1]) => 0.00,
            _ => 12.00,
        },
        // ---------------- oxygen ----------------
        8 => match (n_heavy, n_h, orders.as_slice()) {
            (0, 2, []) => 31.50,  // H2O
            (0, 3, []) => 33.00,  // H3O+
            (1, 0, [1]) => 23.06, // -O-
            (1, 0, [2]) => 17.07, // =O
            (1, 1, [1]) => 20.23, // -OH
            (2, 0, [1, 1]) => {
                if *in_three_ring {
                    12.53 // epoxide-like (three-membered ring)
                } else {
                    9.23 // -O-
                }
            }
            (2, 0, [4, 4]) => 13.14, // aromatic (furan)
            _ => 15.00,
        },
        // ---------------- sulfur ----------------
        16 => match (n_heavy, n_h, orders.as_slice()) {
            (0, 1, []) => 0.00,
            (0, 2, []) => 0.00,
            (1, 0, [2]) => 32.09,    // =S
            (1, 1, [1]) => 38.80,    // -SH
            (2, 0, [1, 1]) => 25.30, // -S-
            (2, 0, [4, 4]) => 28.24, // aromatic (thiophene)
            (3, 0, [1, 1, 1]) => 0.00,
            (3, 0, [1, 1, 2]) => 19.21, // -S(=O)-
            (3, 1, [1, 1, 1]) => 0.00,
            (4, 0, [1, 1, 2, 2]) => 8.38, // -S(=O)2-
            (4, 1, [1, 1, 1, 1]) => 0.00,
            _ => 0.00,
        },
        // ---------------- phosphorus ----------------
        15 => match (n_heavy, n_h, orders.as_slice()) {
            (0, 3, []) => 0.00,
            (3, 0, [1, 1, 1]) => 13.59,
            (4, 0, [1, 1, 1, 1]) => 0.00,
            (4, 0, [1, 1, 1, 2]) => 9.81,
            (4, 1, [1, 1, 1, 1]) => 0.00,
            _ => 0.00,
        },
        _ => 0.0,
    }
}

/// Compute TPSA from elements and bond connectivity, validating the graph.
///
/// # Errors
///
/// Returns a message for an empty element list, an atomic number outside
/// `1..=118`, a bond index outside the element list, a self-bond, or a bond
/// order outside `1..=4`.
pub fn try_compute_tpsa(elements: &[u8], bonds: &[(usize, usize, u8)]) -> Result<f64, String> {
    if elements.is_empty() {
        return Err("elements must not be empty".to_string());
    }
    if let Some((index, &z)) = elements
        .iter()
        .enumerate()
        .find(|(_, &z)| z == 0 || z > 118)
    {
        return Err(format!(
            "element {index} has atomic number {z} outside 1..=118"
        ));
    }
    let n = elements.len();
    for (index, &(i, j, order)) in bonds.iter().enumerate() {
        if i >= n || j >= n {
            return Err(format!(
                "bond {index} references atom {} or {} but only {n} atoms exist",
                i, j
            ));
        }
        if i == j {
            return Err(format!("bond {index} is a self-bond on atom {i}"));
        }
        if !(1..=4).contains(&order) {
            return Err(format!(
                "bond {index} has order {order}; expected 1, 2, 3 or 4"
            ));
        }
    }
    Ok(compute_tpsa(elements, bonds))
}

/// Compute TPSA from elements and bond connectivity.
///
/// Uses the Ertl fragment-based TPSA calculation.  The bond-order encoding
/// of the `bonds` argument is 1 = single, 2 = double, 3 = triple,
/// 4 = aromatic. This raw entry point ignores out-of-range bonds/elements for
/// compatibility; use [`try_compute_tpsa`] for validated input.
pub fn compute_tpsa(elements: &[u8], bonds: &[(usize, usize, u8)]) -> f64 {
    let n = elements.len();
    let mut adj: Vec<Vec<usize>> = vec![vec![]; n];
    let mut adj_order: Vec<Vec<u8>> = vec![vec![]; n];
    for &(i, j, order) in bonds {
        if i < n && j < n && i != j {
            adj[i].push(j);
            adj_order[i].push(order);
            adj[j].push(i);
            adj_order[j].push(order);
        }
    }

    // Three-membered ring detection (small rings get their own fragment
    // contribution for oxygen).
    let mut in_three_ring = vec![false; n];
    for i in 0..n {
        let neigh = &adj[i];
        for a in 0..neigh.len() {
            for b in (a + 1)..neigh.len() {
                let (u, v) = (neigh[a], neigh[b]);
                if adj[u].contains(&v) {
                    in_three_ring[i] = true;
                    in_three_ring[u] = true;
                    in_three_ring[v] = true;
                }
            }
        }
    }

    let mut tpsa = 0.0;
    for i in 0..n {
        if !matches!(elements[i], 7 | 8 | 15 | 16) {
            continue;
        }
        let mut n_heavy = 0usize;
        let mut n_h = 0usize;
        let mut orders: Vec<u8> = Vec::new();
        for (k, &nb) in adj[i].iter().enumerate() {
            if elements[nb] == 1 {
                n_h += 1;
            } else {
                n_heavy += 1;
                orders.push(adj_order[i][k]);
            }
        }
        orders.sort_unstable();
        tpsa += tpsa_contribution(
            elements[i],
            &TpsaEnvironment {
                n_heavy,
                n_h,
                orders,
                in_three_ring: in_three_ring[i],
            },
        );
    }
    tpsa
}

// ─── Ensemble LogP models ────────────────────────────────────────────────────

/// Model 1: additive heuristic (same as the base model).
fn logp_model_1(desc: &MolecularDescriptors) -> f64 {
    let base = 0.120 * desc.n_heavy_atoms as f64;
    let h_corr = -0.230 * desc.n_hbd as f64;
    let ring_corr = 0.150 * desc.n_rings as f64;
    let arom_corr = 0.080 * desc.n_aromatic as f64;
    let polar_corr = -0.310 * desc.n_hba as f64;
    let sp3_corr = -0.180 * desc.fsp3;
    let mw_term = 0.005 * (desc.molecular_weight - 100.0);
    base + h_corr + ring_corr + arom_corr + polar_corr + sp3_corr + mw_term
}

/// Model 2: ALOGP-like fragment-based with non-linear corrections.
fn logp_model_2(desc: &MolecularDescriptors, tpsa: f64) -> f64 {
    // Use TPSA as a proxy for overall polarity
    let polarity_term = -0.015 * tpsa;
    let size_term = 0.008 * desc.molecular_weight;
    let hbond_term = -0.45 * (desc.n_hbd as f64 + 0.5 * desc.n_hba as f64);
    let lipophilic = 0.22 * (desc.n_heavy_atoms as f64 - desc.n_hba as f64);

    // Non-linear correction: penalty for very high polarity
    let nl_correction = if tpsa > 80.0 {
        -0.003 * (tpsa - 80.0).powi(2) / 100.0
    } else {
        0.0
    };

    size_term + polarity_term + hbond_term + lipophilic + nl_correction - 1.5
}

/// Model 3: Topological descriptor based.
fn logp_model_3(desc: &MolecularDescriptors) -> f64 {
    let chi_approx = if desc.n_bonds > 0 {
        (desc.n_bonds as f64).sqrt() / (desc.n_heavy_atoms as f64).max(1.0)
    } else {
        0.0
    };

    let wiener_term = if desc.wiener_index > 0.0 {
        0.25 * desc.wiener_index.ln()
    } else {
        0.0
    };

    let polar_penalty = -0.35 * (desc.n_hbd + desc.n_hba) as f64;
    let arom_bonus = 0.12 * desc.n_aromatic as f64;

    chi_approx + wiener_term + polar_penalty + arom_bonus - 0.8
}

// ─── pKa prediction ──────────────────────────────────────────────────────────

/// Predict acidic pKa based on functional groups.
/// Returns None if no acidic group detected.
fn predict_pka_acidic(desc: &MolecularDescriptors, tpsa: f64) -> Option<f64> {
    if desc.n_hbd == 0 {
        return None;
    }

    // Base pKa value depends on donor type
    // Approximate: carboxylic acid ~4.5, phenol ~10, aliphatic OH ~16, NH ~35
    let base_pka = if desc.n_hba >= 2 && desc.n_hbd >= 1 {
        // Likely has carboxylic acid (O-H + C=O pattern)
        4.5
    } else {
        // Generic O-H or N-H
        14.0
    };

    // Corrections
    let ew_correction =
        -0.3 * (desc.sum_electronegativity / desc.n_heavy_atoms.max(1) as f64 - 2.5);
    let arom_correction = if desc.n_aromatic > 0 { -1.5 } else { 0.0 };
    let tpsa_correction = -0.02 * (tpsa - 60.0);

    Some((base_pka + ew_correction + arom_correction + tpsa_correction).clamp(0.0, 25.0))
}

/// Predict basic pKa. Returns None if no basic group detected.
fn predict_pka_basic(desc: &MolecularDescriptors, elements: &[u8]) -> Option<f64> {
    // A basic centre must be a nitrogen atom. Hydrogen-bond acceptors alone
    // (for example the oxygen of ethanol) do not make a molecule basic.
    let has_nitrogen = elements
        .iter()
        .any(|&element| element == 7 && desc.n_hba > 0);
    if !has_nitrogen {
        return None;
    }

    // Amine base pKa: primary ~10.6, aromatic ~5
    let base_pka = if desc.n_aromatic > 0 {
        5.2 // pyridine-like
    } else {
        10.6 // aliphatic amine
    };

    let sp3_correction = 0.5 * desc.fsp3;
    Some((base_pka + sp3_correction).clamp(0.0, 14.0))
}

// ─── BBB permeability ────────────────────────────────────────────────────────

/// Predict blood-brain barrier permeability.
///
/// Lipinski-like heuristic: MW < 450, TPSA < 90, LogP ∈ (1, 5), HBD ≤ 3.
fn predict_bbb(desc: &MolecularDescriptors, logp: f64, tpsa: f64) -> (bool, f64) {
    let mut score = 1.0;

    if desc.molecular_weight > 450.0 {
        score -= 0.3 * ((desc.molecular_weight - 450.0) / 100.0).min(1.0);
    }
    if tpsa > 90.0 {
        score -= 0.35 * ((tpsa - 90.0) / 50.0).min(1.0);
    }
    if logp < 1.0 {
        score -= 0.2 * (1.0 - logp).min(1.0);
    }
    if logp > 5.0 {
        score -= 0.2 * ((logp - 5.0) / 2.0).min(1.0);
    }
    if desc.n_hbd > 3 {
        score -= 0.15 * (desc.n_hbd as f64 - 3.0).min(2.0) / 2.0;
    }

    let score = score.clamp(0.0, 1.0);
    (score > 0.5, score)
}

/// Predict molecular properties using an ensemble of models.
///
/// Combines three LogP models via consensus, adds TPSA, pKa estimates,
/// BBB permeability, and Veber bioavailability rules.
pub fn predict_ensemble(
    desc: &MolecularDescriptors,
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
) -> EnsembleResult {
    let tpsa = compute_tpsa(elements, bonds);

    // Ensemble LogP: average of 3 models
    let lp1 = logp_model_1(desc);
    let lp2 = logp_model_2(desc, tpsa);
    let lp3 = logp_model_3(desc);
    let logp = (lp1 + lp2 + lp3) / 3.0;

    // Standard deviation as uncertainty proxy
    let logp_std = {
        let mean = logp;
        let var = ((lp1 - mean).powi(2) + (lp2 - mean).powi(2) + (lp3 - mean).powi(2)) / 3.0;
        var.sqrt()
    };

    // Solubility (ESOL-like, using consensus LogP)
    let frac_aromatic = if desc.n_heavy_atoms > 0 {
        desc.n_aromatic as f64 / desc.n_heavy_atoms as f64
    } else {
        0.0
    };
    let log_solubility = 0.16 - 0.63 * logp - 0.0062 * desc.molecular_weight
        + 0.066 * desc.n_rotatable_bonds as f64
        - 0.74 * frac_aromatic;

    // pKa predictions
    let pka_acidic = predict_pka_acidic(desc, tpsa);
    let pka_basic = predict_pka_basic(desc, elements);

    // Veber rules
    let tpsa_ok = tpsa <= 140.0;
    let rotb_ok = desc.n_rotatable_bonds <= 10;
    let veber = VeberResult {
        tpsa_ok,
        rotb_ok,
        passes: tpsa_ok && rotb_ok,
    };

    // BBB
    let (bbb_permeable, bbb_score) = predict_bbb(desc, logp, tpsa);

    // Confidence: based on model agreement and descriptor coverage
    let model_agreement = 1.0 - (logp_std / 2.0).min(1.0);
    let size_confidence = if desc.n_heavy_atoms >= 3 && desc.n_heavy_atoms <= 50 {
        1.0
    } else {
        0.5
    };
    let confidence = (model_agreement * 0.7 + size_confidence * 0.3).clamp(0.0, 1.0);

    EnsembleResult {
        logp,
        logp_std,
        log_solubility,
        tpsa,
        pka_acidic,
        pka_basic,
        veber,
        bbb_permeable,
        bbb_score,
        confidence,
    }
}

/// Validate an ensemble input and reject non-finite predictions.
///
/// The unchecked [`predict_ensemble`] keeps its historical infallible
/// signature; this entry point is for untrusted element/bond/charge arrays.
pub fn predict_ensemble_checked(
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
    charges: &[f64],
    aromatic_atoms: &[bool],
) -> Result<EnsembleResult, SciFormError> {
    if elements.is_empty() {
        return Err(SciFormError::validation(
            "ensemble prediction requires at least one atom",
        ));
    }
    if let Some(&element) = elements.iter().find(|&&z| !(1..=118).contains(&z)) {
        return Err(SciFormError::validation(format!(
            "atomic number {element} is outside 1..=118"
        )));
    }
    for &(i, j, order) in bonds {
        if i >= elements.len() || j >= elements.len() || i == j {
            return Err(SciFormError::validation(format!(
                "bond ({i}, {j}) is outside the {}-atom molecule or is a self-bond",
                elements.len()
            )));
        }
        if !(1..=4).contains(&order) {
            return Err(SciFormError::validation(format!(
                "bond ({i}, {j}) has unsupported order {order}; expected 1..=4"
            )));
        }
    }
    if !charges.is_empty() && charges.len() != elements.len() {
        return Err(SciFormError::validation(format!(
            "charges length {} does not match {} atoms",
            charges.len(),
            elements.len()
        )));
    }
    if charges.iter().any(|value| !value.is_finite()) {
        return Err(SciFormError::validation("charges must be finite"));
    }
    if !aromatic_atoms.is_empty() && aromatic_atoms.len() != elements.len() {
        return Err(SciFormError::validation(format!(
            "aromatic_atoms length {} does not match {} atoms",
            aromatic_atoms.len(),
            elements.len()
        )));
    }

    let result = predict_ensemble(
        &super::descriptors::compute_descriptors(elements, bonds, charges, aromatic_atoms),
        elements,
        bonds,
    );
    let finite_optional = |value: Option<f64>| value.is_none_or(f64::is_finite);
    if !result.logp.is_finite()
        || !result.logp_std.is_finite()
        || !result.log_solubility.is_finite()
        || !result.tpsa.is_finite()
        || !finite_optional(result.pka_acidic)
        || !finite_optional(result.pka_basic)
        || !result.bbb_score.is_finite()
        || !result.confidence.is_finite()
    {
        return Err(SciFormError::numerical(
            "ensemble prediction produced a non-finite value",
        ));
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ml::descriptors::compute_descriptors;

    #[test]
    fn checked_ensemble_rejects_invalid_arrays_and_non_finite_output() {
        assert!(predict_ensemble_checked(&[], &[], &[], &[]).is_err());
        assert!(predict_ensemble_checked(&[0], &[], &[], &[]).is_err());
        assert!(predict_ensemble_checked(&[119], &[], &[], &[]).is_err());
        assert!(predict_ensemble_checked(&[6, 6], &[(0, 2, 1)], &[], &[]).is_err());
        assert!(predict_ensemble_checked(&[6, 6], &[(0, 0, 1)], &[], &[]).is_err());
        assert!(predict_ensemble_checked(&[6, 6], &[(0, 1, 0)], &[], &[]).is_err());
        assert!(predict_ensemble_checked(&[6, 6], &[(0, 1, 1)], &[0.0], &[]).is_err());
        assert!(predict_ensemble_checked(&[6, 6], &[(0, 1, 1)], &[], &[true]).is_err());
        assert!(predict_ensemble_checked(&[6, 6], &[(0, 1, 1)], &[f64::NAN, 0.0], &[]).is_err());
        let result = predict_ensemble_checked(&[6, 6], &[(0, 1, 1)], &[], &[]).unwrap();
        assert!(result.logp.is_finite() && result.confidence.is_finite());
    }

    #[test]
    fn test_tpsa_water() {
        // Water: O with 2 H neighbours.  The value follows the Ertl fragment
        // table as implemented by RDKit's `rdMolDescriptors.CalcTPSA`
        // (31.50 A^2 for H2O).
        let elements = [8u8, 1, 1];
        let bonds = [(0usize, 1usize, 1u8), (0, 2, 1)];
        let tpsa = compute_tpsa(&elements, &bonds);
        assert!((tpsa - 31.50).abs() < 1e-9, "Water TPSA: {tpsa}");
    }

    #[test]
    fn test_tpsa_benzene() {
        // Benzene: no polar atoms → TPSA = 0
        let elements = [6u8, 6, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1];
        let bonds: Vec<(usize, usize, u8)> = vec![
            (0, 1, 2),
            (1, 2, 1),
            (2, 3, 2),
            (3, 4, 1),
            (4, 5, 2),
            (5, 0, 1),
            (0, 6, 1),
            (1, 7, 1),
            (2, 8, 1),
            (3, 9, 1),
            (4, 10, 1),
            (5, 11, 1),
        ];
        let tpsa = compute_tpsa(&elements, &bonds);
        assert!(
            (tpsa - 0.0).abs() < 1e-6,
            "Benzene TPSA should be 0: {tpsa}"
        );
    }

    #[test]
    fn test_ensemble_ethanol() {
        let elements = [6u8, 6, 8, 1, 1, 1, 1, 1, 1];
        let bonds: Vec<(usize, usize, u8)> = vec![
            (0, 1, 1),
            (1, 2, 1),
            (0, 3, 1),
            (0, 4, 1),
            (0, 5, 1),
            (1, 6, 1),
            (1, 7, 1),
            (2, 8, 1),
        ];
        let desc = compute_descriptors(&elements, &bonds, &[], &[]);
        let result = predict_ensemble(&desc, &elements, &bonds);

        assert!(result.tpsa > 15.0, "Ethanol has polar O-H: {}", result.tpsa);
        assert!(result.logp < 2.0, "Ethanol is hydrophilic: {}", result.logp);
        assert!(result.logp_std >= 0.0, "Uncertainty must be non-negative");
        assert!(result.confidence > 0.0 && result.confidence <= 1.0);
        assert!(result.veber.passes);
    }

    #[test]
    fn test_ensemble_logp_consistency() {
        // All three models should give broadly similar results for simple molecules
        let elements = [6u8, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1];
        let bonds: Vec<(usize, usize, u8)> = vec![
            (0, 1, 1),
            (1, 2, 1),
            (0, 3, 1),
            (0, 4, 1),
            (0, 5, 1),
            (1, 6, 1),
            (1, 7, 1),
            (2, 8, 1),
            (2, 9, 1),
            (2, 10, 1),
        ];
        let desc = compute_descriptors(&elements, &bonds, &[], &[]);
        let result = predict_ensemble(&desc, &elements, &bonds);

        // Models should agree within ~2 units for small alkanes
        assert!(
            result.logp_std < 2.0,
            "Models should broadly agree: std={}",
            result.logp_std
        );
    }

    #[test]
    fn test_veber_large_molecule() {
        let desc = MolecularDescriptors {
            molecular_weight: 600.0,
            n_heavy_atoms: 45,
            n_hydrogens: 20,
            n_bonds: 60,
            n_rotatable_bonds: 15,
            n_hbd: 5,
            n_hba: 10,
            fsp3: 0.3,
            total_abs_charge: 3.0,
            max_charge: 0.4,
            min_charge: -0.4,
            wiener_index: 3000.0,
            n_rings: 4,
            n_aromatic: 8,
            balaban_j: 1.8,
            sum_electronegativity: 120.0,
            sum_polarizability: 65.0,
        };
        let elements = [6u8; 45];
        let bonds: Vec<(usize, usize, u8)> = (0..44).map(|i| (i, i + 1, 1u8)).collect();
        let result = predict_ensemble(&desc, &elements, &bonds);

        assert!(
            !result.veber.rotb_ok,
            "Too many rotatable bonds: {}",
            desc.n_rotatable_bonds
        );
    }

    #[test]
    fn test_bbb_small_lipophilic() {
        // Small, lipophilic molecule — should be BBB permeable
        let elements = [6u8, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1];
        let bonds: Vec<(usize, usize, u8)> = vec![
            (0, 1, 1),
            (1, 2, 1),
            (0, 3, 1),
            (0, 4, 1),
            (0, 5, 1),
            (1, 6, 1),
            (1, 7, 1),
            (2, 8, 1),
            (2, 9, 1),
            (2, 10, 1),
        ];
        let desc = compute_descriptors(&elements, &bonds, &[], &[]);
        let result = predict_ensemble(&desc, &elements, &bonds);
        assert!(
            result.bbb_score > 0.0,
            "Small lipophilic molecule should have positive BBB score"
        );
    }

    #[test]
    fn test_pka_with_acid() {
        // Molecule with O-H and C=O (carboxylic acid pattern)
        let desc = MolecularDescriptors {
            molecular_weight: 60.0,
            n_heavy_atoms: 3,
            n_hydrogens: 4,
            n_bonds: 6,
            n_rotatable_bonds: 0,
            n_hbd: 1,
            n_hba: 2,
            fsp3: 0.0,
            total_abs_charge: 0.5,
            max_charge: 0.2,
            min_charge: -0.3,
            wiener_index: 4.0,
            n_rings: 0,
            n_aromatic: 0,
            balaban_j: 1.0,
            sum_electronegativity: 8.0,
            sum_polarizability: 3.0,
        };
        let elements = [6u8, 8, 8, 1, 1, 1, 1];
        let bonds: Vec<(usize, usize, u8)> = vec![
            (0, 1, 2),
            (0, 2, 1),
            (2, 3, 1),
            (0, 4, 1),
            (0, 5, 1),
            (0, 6, 1),
        ];
        let result = predict_ensemble(&desc, &elements, &bonds);
        assert!(
            result.pka_acidic.is_some(),
            "Carboxylic acid should have pKa"
        );
    }
    #[test]
    fn tpsa_checked_validates_elements_and_bonds() {
        assert!(try_compute_tpsa(&[], &[]).is_err());
        assert!(try_compute_tpsa(&[0], &[]).is_err());
        assert!(try_compute_tpsa(&[119], &[]).is_err());
        assert!(try_compute_tpsa(&[8, 1], &[(0, 2, 1)]).is_err());
        assert!(try_compute_tpsa(&[8, 1], &[(0, 0, 1)]).is_err());
        assert!(try_compute_tpsa(&[8, 1], &[(0, 1, 0)]).is_err());
        let oh = try_compute_tpsa(&[6, 8, 1], &[(0, 1, 1), (1, 2, 1)]).unwrap();
        assert!((oh - 20.23).abs() < 1e-9);
        assert!((crate::compute_tpsa_from_smiles("CCO").unwrap() - 20.23).abs() < 1e-9);
        assert!(crate::compute_tpsa_from_smiles("").is_err());
        assert!(crate::compute_tpsa_checked(&[6], &[(0, 1, 1)]).is_err());
    }

    #[test]
    fn ethanol_has_no_basic_centre() {
        let result = crate::predict_ensemble_from_smiles("CCO").unwrap();
        assert!(result.pka_acidic.is_some());
        assert!(
            result.pka_basic.is_none(),
            "ethanol has no nitrogen, pKa_basic must be None"
        );
    }

    #[test]
    fn methylamine_and_pyridine_have_basic_centres() {
        let methylamine = crate::predict_ensemble_from_smiles("CN").unwrap();
        assert!(methylamine.pka_basic.is_some());
        assert!(methylamine.pka_basic.unwrap() > 8.0);
        let pyridine = crate::predict_ensemble_from_smiles("n1ccccc1").unwrap();
        eprintln!(
            "pyridine pka_basic={:?} tpsa={} confidence={}",
            pyridine.pka_basic, pyridine.tpsa, pyridine.confidence
        );
        assert!(pyridine.pka_basic.is_some());
        assert!(pyridine.pka_basic.unwrap() < 8.0);
    }
}
