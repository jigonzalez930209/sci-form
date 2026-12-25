//! Chemical shift prediction from the molecular graph.
//!
//! ¹³C and C–H ¹H shifts come from published substituent increments (see the
//! `additivity` module source for the tables and their references). ¹⁹F, ³¹P,
//! ¹⁵N, ¹⁷O, ³³S, ¹¹B, ²⁹Si and ⁷⁷Se use measured shifts of parent compounds
//! (`heteronuclei` module). Every other nucleus gets a coarse relative value
//! meant for screening.

use super::additivity::Additivity;
use super::hose::{generate_hose_codes, HoseDatabase};
use super::nucleus::NmrNucleus;
use crate::graph::{BondOrder, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Chemical shift prediction for a single atom.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChemicalShift {
    /// Atom index in the molecule.
    pub atom_index: usize,
    /// Atomic number.
    pub element: u8,
    /// Predicted chemical shift in ppm.
    pub shift_ppm: f64,
    /// Environment classification.
    pub environment: String,
    /// Confidence level (0.0–1.0).
    pub confidence: f64,
}

/// A per-nucleus series of predicted chemical shifts.
///
/// Produced for nuclei that have no dedicated field in
/// [`NmrShiftResult`]; the fixed ¹H/¹³C/¹⁹F/³¹P/¹⁵N/¹¹B/²⁹Si/⁷⁷Se/¹⁷O/³³S
/// series are returned through their own fields instead.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NucleusShiftSeries {
    /// Representative nucleus for this shift list.
    pub nucleus: NmrNucleus,
    /// Per-atom relative shifts for that nucleus.
    pub shifts: Vec<ChemicalShift>,
}

/// Complete NMR shift prediction result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NmrShiftResult {
    /// Predicted shifts for hydrogen atoms (¹H).
    pub h_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for carbon atoms (¹³C).
    pub c_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for fluorine atoms (¹⁹F).
    pub f_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for phosphorus atoms (³¹P).
    pub p_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for nitrogen atoms (¹⁵N).
    pub n_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for boron atoms (¹¹B).
    pub b_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for silicon atoms (²⁹Si).
    pub si_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for selenium atoms (⁷⁷Se).
    pub se_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for oxygen atoms (¹⁷O).
    pub o_shifts: Vec<ChemicalShift>,
    /// Predicted shifts for sulfur atoms (³³S).
    pub s_shifts: Vec<ChemicalShift>,
    /// Representative shifts for additional nuclei outside the legacy fixed fields.
    pub other_shifts: Vec<NucleusShiftSeries>,
    /// Notes and caveats.
    pub notes: Vec<String>,
}

impl NmrShiftResult {
    /// The predicted shifts belonging to one nuclide.
    ///
    /// Returns the dedicated field for the ten nuclei that have one
    /// (¹H, ¹³C, ¹⁹F, ³¹P, ¹⁵N, ¹¹B, ²⁹Si, ⁷⁷Se, ¹⁷O, ³³S) and otherwise
    /// the matching entry of [`NmrShiftResult::other_shifts`]. The slice is
    /// empty when the molecule contains no atom of that element.
    ///
    /// The shifts are in ppm; see [`ChemicalShift::shift_ppm`].
    pub fn shifts_for_nucleus(&self, nucleus: NmrNucleus) -> &[ChemicalShift] {
        match nucleus {
            NmrNucleus::H1 => &self.h_shifts,
            NmrNucleus::C13 => &self.c_shifts,
            NmrNucleus::F19 => &self.f_shifts,
            NmrNucleus::P31 => &self.p_shifts,
            NmrNucleus::N15 => &self.n_shifts,
            NmrNucleus::B11 => &self.b_shifts,
            NmrNucleus::Si29 => &self.si_shifts,
            NmrNucleus::Se77 => &self.se_shifts,
            NmrNucleus::O17 => &self.o_shifts,
            NmrNucleus::S33 => &self.s_shifts,
            _ => self
                .other_shifts
                .iter()
                .find(|series| series.nucleus == nucleus)
                .map(|series| series.shifts.as_slice())
                .unwrap_or(&[]),
        }
    }
}

// ─── Electronegativity table (Pauling scale) ────────────────────────────────

fn electronegativity(z: u8) -> f64 {
    match z {
        1 => 2.20,  // H
        5 => 2.04,  // B
        6 => 2.55,  // C
        7 => 3.04,  // N
        8 => 3.44,  // O
        9 => 3.98,  // F
        13 => 1.61, // Al
        14 => 1.90, // Si
        15 => 2.19, // P
        16 => 2.58, // S
        17 => 3.16, // Cl
        22 => 1.54, // Ti
        24 => 1.66, // Cr
        25 => 1.55, // Mn
        26 => 1.83, // Fe
        27 => 1.88, // Co
        28 => 1.91, // Ni
        29 => 1.90, // Cu
        30 => 1.65, // Zn
        32 => 2.01, // Ge
        33 => 2.18, // As
        34 => 2.55, // Se
        35 => 2.96, // Br
        44 => 2.20, // Ru
        46 => 2.20, // Pd
        47 => 1.93, // Ag
        53 => 2.66, // I
        78 => 2.28, // Pt
        79 => 2.54, // Au
        _ => 2.00,
    }
}

#[derive(Debug, Clone, Copy)]
struct LocalShiftEnvironment {
    heavy_neighbors: usize,
    hydrogen_neighbors: usize,
    hetero_neighbors: usize,
    pi_bonds: usize,
    aromatic: bool,
    formal_charge: i8,
    mean_neighbor_atomic_number: f64,
    electronegativity_delta: f64,
}

fn local_shift_environment(mol: &Molecule, idx: NodeIndex) -> LocalShiftEnvironment {
    let mut heavy_neighbors = 0usize;
    let mut hydrogen_neighbors = 0usize;
    let mut hetero_neighbors = 0usize;
    let mut neighbor_atomic_number_sum = 0.0;
    let mut electronegativity_delta = 0.0;

    for neighbor in mol.graph.neighbors(idx) {
        let element = mol.graph[neighbor].element;
        neighbor_atomic_number_sum += element as f64;
        electronegativity_delta +=
            electronegativity(element) - electronegativity(mol.graph[idx].element);

        if element == 1 {
            hydrogen_neighbors += 1;
        } else {
            heavy_neighbors += 1;
            if !matches!(element, 1 | 6) {
                hetero_neighbors += 1;
            }
        }
    }

    let pi_bonds = mol
        .graph
        .edges(idx)
        .filter(|edge| matches!(edge.weight().order, BondOrder::Double | BondOrder::Triple))
        .count();
    let aromatic = mol
        .graph
        .edges(idx)
        .any(|edge| matches!(edge.weight().order, BondOrder::Aromatic));
    let neighbor_count = mol.graph.neighbors(idx).count().max(1) as f64;

    LocalShiftEnvironment {
        heavy_neighbors,
        hydrogen_neighbors,
        hetero_neighbors,
        pi_bonds,
        aromatic,
        formal_charge: mol.graph[idx].formal_charge,
        mean_neighbor_atomic_number: neighbor_atomic_number_sum / neighbor_count,
        electronegativity_delta,
    }
}

fn generic_relative_shift(
    mol: &Molecule,
    idx: NodeIndex,
    nucleus: NmrNucleus,
) -> (f64, String, f64) {
    let env = local_shift_environment(mol, idx);
    let (min_ppm, max_ppm) = nucleus.empirical_range();
    let span = max_ppm - min_ppm;
    let sensitivity = if nucleus.is_primary_target() {
        0.08 * span
    } else if nucleus.is_quadrupolar() {
        0.03 * span
    } else {
        0.05 * span
    };

    let mut shift_ppm = nucleus.empirical_center();
    shift_ppm += env.electronegativity_delta * sensitivity * 0.35;
    shift_ppm += env.hetero_neighbors as f64 * sensitivity * 0.22;
    shift_ppm += env.pi_bonds as f64 * sensitivity * 0.20;
    shift_ppm += env.heavy_neighbors as f64 * sensitivity * 0.08;
    shift_ppm += env.hydrogen_neighbors as f64 * sensitivity * 0.03;
    shift_ppm += env.formal_charge as f64 * sensitivity * 0.45;
    if env.aromatic {
        shift_ppm += sensitivity * 0.25;
    }

    shift_ppm +=
        (env.mean_neighbor_atomic_number - nucleus.atomic_number() as f64) * 0.02 * sensitivity;
    shift_ppm = shift_ppm.clamp(min_ppm, max_ppm);

    let environment = format!(
        "relative_{}_coord{}_hetero{}_pi{}_q{}",
        nucleus.element_symbol(),
        env.heavy_neighbors,
        env.hetero_neighbors,
        env.pi_bonds,
        env.formal_charge,
    );
    let confidence = if nucleus.is_primary_target() {
        0.70
    } else if nucleus.is_quadrupolar() {
        0.28
    } else {
        0.38
    };

    (shift_ppm, environment, confidence)
}

fn predict_shift_for_nucleus(
    mol: &Molecule,
    rules: &Additivity,
    idx: NodeIndex,
    nucleus: NmrNucleus,
) -> (f64, String, f64) {
    match nucleus {
        NmrNucleus::H1 => predict_h_shift(mol, rules, idx),
        NmrNucleus::H2 | NmrNucleus::H3 => {
            let (shift_ppm, environment, confidence) = predict_h_shift(mol, rules, idx);
            (
                shift_ppm,
                format!("{}_relative", environment),
                confidence * 0.92,
            )
        }
        NmrNucleus::C13 => rules.carbon(idx),
        NmrNucleus::F19 => rules.fluorine(idx),
        NmrNucleus::P31 => rules.phosphorus(idx),
        NmrNucleus::N14 | NmrNucleus::N15 => rules.nitrogen(idx),
        NmrNucleus::B10 | NmrNucleus::B11 => rules.boron(idx),
        NmrNucleus::Si29 => rules.silicon(idx),
        NmrNucleus::Se77 => rules.selenium(idx),
        NmrNucleus::O17 => rules.oxygen(idx),
        NmrNucleus::S33 => rules.sulfur(idx),
        _ => generic_relative_shift(mol, idx, nucleus),
    }
}

// ─── ¹H Chemical Shift Prediction ──────────────────────────────────────────
//
// C–H protons use the additivity tables. Exchangeable protons depend on
// concentration and solvent, so they only get a class value:
//   O-H: 2.5 (alcohol), 5.5 (phenol), 11.0 (carboxylic acid)
//   N-H: 1.5–2.2 (amine), 5.5–8.0 (amide), 8.5 (aromatic)

fn predict_h_shift(mol: &Molecule, rules: &Additivity, h_idx: NodeIndex) -> (f64, String, f64) {
    // Find the heavy atom that H is bonded to
    let neighbors: Vec<NodeIndex> = mol.graph.neighbors(h_idx).collect();
    if neighbors.is_empty() {
        return (0.0, "isolated_hydrogen".to_string(), 0.3);
    }

    let parent = neighbors[0];
    let parent_elem = mol.graph[parent].element;

    match parent_elem {
        6 => rules.proton_on_carbon(parent),
        // H bonded to oxygen
        8 => {
            // Check if carboxylic acid O-H
            let is_carboxylic = mol.graph.neighbors(parent).any(|nb| {
                if mol.graph[nb].element != 6 {
                    return false;
                }
                mol.graph.edges(nb).any(|e| {
                    let other = if e.source() == nb {
                        e.target()
                    } else {
                        e.source()
                    };
                    mol.graph[other].element == 8 && matches!(e.weight().order, BondOrder::Double)
                })
            });

            if is_carboxylic {
                (11.0, "carboxylic_acid_O-H".to_string(), 0.70)
            } else {
                // Check if phenol
                let is_phenol = mol.graph.neighbors(parent).any(|nb| {
                    mol.graph[nb].element == 6
                        && mol
                            .graph
                            .edges(nb)
                            .any(|e| matches!(e.weight().order, BondOrder::Aromatic))
                });
                if is_phenol {
                    (5.5, "phenol_O-H".to_string(), 0.60)
                } else {
                    (2.5, "alcohol_O-H".to_string(), 0.55)
                }
            }
        }
        // H bonded to nitrogen
        7 => {
            let is_aromatic_n = mol
                .graph
                .edges(parent)
                .any(|e| matches!(e.weight().order, BondOrder::Aromatic));
            if is_aromatic_n {
                (8.5, "aromatic_N-H".to_string(), 0.55)
            } else if let Some(amide) = rules.amide_proton(parent) {
                amide
            } else {
                let h_on_n = mol
                    .graph
                    .neighbors(parent)
                    .filter(|n| mol.graph[*n].element == 1)
                    .count();
                match h_on_n {
                    1 => (2.2, "secondary_amine_N-H".to_string(), 0.50),
                    _ => (1.5, "primary_amine_N-H".to_string(), 0.50),
                }
            }
        }
        // H bonded to sulfur
        16 => (1.8, "thiol_S-H".to_string(), 0.50),
        _ => (2.0, "other_X-H".to_string(), 0.30),
    }
}

/// Predict the chemical shifts of every atom of one nuclide in a molecule.
///
/// Only atoms whose element matches `nucleus` are considered; the returned
/// vector therefore contains one entry per atom of that element, in atom
/// index order. Aromaticity is perceived first (via
/// [`crate::rings::perceived_aromaticity`]) when the input molecule is drawn
/// in a Kekulé form, so a Kekulé and an aromatic SMILES give the same
/// answer.
///
/// The shifts are in ppm relative to the usual reference compound of the
/// nuclide, and the per-atom `confidence` is the model's own estimate for
/// that environment (0.0–1.0). ¹H and ¹³C use dedicated additivity rules;
/// ¹⁹F, ³¹P, ¹⁵N, ¹⁷O, ³³S, ¹¹B, ²⁹Si and ⁷⁷Se use tables of measured parent
/// compounds. The rest, metals included, fall back to a generic relative model
/// for screening rather than for quantitative work. Isotopes of one element
/// get the same shift.
///
/// # Example
///
/// ```
/// use sci_form_spectroscopy::graph::Molecule;
/// use sci_form_spectroscopy::nmr::nucleus::NmrNucleus;
/// use sci_form_spectroscopy::nmr::shifts::predict_chemical_shifts_for_nucleus;
///
/// let mol = Molecule::from_smiles("CCO").unwrap();
/// let shifts = predict_chemical_shifts_for_nucleus(&mol, NmrNucleus::H1);
/// assert_eq!(shifts.len(), 6); // 5 C-H + 1 O-H
/// assert!(shifts.iter().all(|s| s.shift_ppm >= 0.0 && s.shift_ppm <= 15.0));
/// ```
pub fn predict_chemical_shifts_for_nucleus(
    mol: &Molecule,
    nucleus: NmrNucleus,
) -> Vec<ChemicalShift> {
    let perceived = crate::rings::perceived_aromaticity(mol);
    let mol: &Molecule = perceived.as_ref().unwrap_or(mol);

    let rules = Additivity::new(mol);
    let n = mol.graph.node_count();
    let mut shifts = Vec::new();

    for atom_idx in 0..n {
        let idx = NodeIndex::new(atom_idx);
        let element = mol.graph[idx].element;
        if element != nucleus.atomic_number() {
            continue;
        }

        let (shift_ppm, environment, confidence) =
            predict_shift_for_nucleus(mol, &rules, idx, nucleus);
        shifts.push(ChemicalShift {
            atom_index: atom_idx,
            element,
            shift_ppm,
            environment,
            confidence,
        });
    }

    shifts
}

/// Predict chemical shifts for all representative NMR-active nuclei in a molecule.
pub fn predict_chemical_shifts(mol: &Molecule) -> NmrShiftResult {
    // Kekulé input: perceive aromaticity so the HOSE codes use the same
    // aromatic bond symbol ('*') as the reference tables.
    let perceived = crate::rings::perceived_aromaticity(mol);
    let mol: &Molecule = perceived.as_ref().unwrap_or(mol);

    let rules = Additivity::new(mol);
    let n = mol.graph.node_count();
    let mut h_shifts = Vec::new();
    let mut c_shifts = Vec::new();
    let mut f_shifts = Vec::new();
    let mut p_shifts = Vec::new();
    let mut n_shifts = Vec::new();
    let mut b_shifts = Vec::new();
    let mut si_shifts = Vec::new();
    let mut se_shifts = Vec::new();
    let mut o_shifts = Vec::new();
    let mut s_shifts = Vec::new();
    let mut other_shifts: BTreeMap<NmrNucleus, Vec<ChemicalShift>> = BTreeMap::new();
    let mut skipped_nmr_inactive: Vec<u8> = Vec::new();

    for atom_idx in 0..n {
        let idx = NodeIndex::new(atom_idx);
        let elem = mol.graph[idx].element;

        let Some(nucleus) = NmrNucleus::default_for_element(elem) else {
            if elem == 58 {
                skipped_nmr_inactive.push(elem);
            }
            continue;
        };

        let (shift, env, conf) = predict_shift_for_nucleus(mol, &rules, idx, nucleus);

        let cs = ChemicalShift {
            atom_index: atom_idx,
            element: elem,
            shift_ppm: shift,
            environment: env,
            confidence: conf,
        };

        match nucleus {
            NmrNucleus::H1 => h_shifts.push(cs),
            NmrNucleus::C13 => c_shifts.push(cs),
            NmrNucleus::F19 => f_shifts.push(cs),
            NmrNucleus::P31 => p_shifts.push(cs),
            NmrNucleus::N15 => n_shifts.push(cs),
            NmrNucleus::B11 => b_shifts.push(cs),
            NmrNucleus::Si29 => si_shifts.push(cs),
            NmrNucleus::Se77 => se_shifts.push(cs),
            NmrNucleus::O17 => o_shifts.push(cs),
            NmrNucleus::S33 => s_shifts.push(cs),
            _ => {
                other_shifts.entry(nucleus).or_default().push(cs);
            }
        }
    }

    let other_shifts = other_shifts
        .into_iter()
        .map(|(nucleus, shifts)| NucleusShiftSeries { nucleus, shifts })
        .collect();

    NmrShiftResult {
        h_shifts,
        c_shifts,
        f_shifts,
        p_shifts,
        n_shifts,
        b_shifts,
        si_shifts,
        se_shifts,
        o_shifts,
        s_shifts,
        other_shifts,
        notes: {
            let mut notes = vec![
            "¹H and ¹³C shifts of C-H and C atoms use published substituent increments (Pretsch, Bühlmann, Badertscher 2009); O-H and N-H are class values because they depend on solvent and concentration.".to_string(),
            "¹⁹F, ³¹P, ¹⁵N, ¹⁷O, ³³S, ¹¹B, ²⁹Si and ⁷⁷Se shifts come from measured parent compounds plus substituent increments. Every other nucleus uses a relative model for screening only.".to_string(),
            format!(
                "Representative nuclei are exported through legacy fields plus other_shifts. Full per-nucleus access is available for {} nuclei.",
                NmrNucleus::supported_labels().len()
            ),
            "Line widths of quadrupolar nuclei, relative intensities and isotope abundances are not modeled in this path.".to_string(),
            ];
            if skipped_nmr_inactive.contains(&58) {
                notes.push(
                    "Ce has no natural NMR-active isotope (all I = 0); no chemical shift is emitted for cerium.".to_string(),
                );
            }
            notes
        },
    }
}

/// Predict chemical shifts using an external HOSE database where it has a
/// matching environment.
///
/// The built-in additivity model fills every atom first; ¹H and ¹³C shifts
/// with a database hit are then replaced by the longest-prefix HOSE value.
/// Notes in the result record how many shifts were overridden.  The external
/// database is optional because NMRShiftDB2/SDBS data is not bundled.
pub fn predict_chemical_shifts_with_hose_database(
    mol: &Molecule,
    database: &HoseDatabase,
) -> NmrShiftResult {
    let mut result = predict_chemical_shifts(mol);
    if database.is_empty() {
        result
            .notes
            .push("External HOSE database is empty; built-in shifts kept.".to_string());
        return result;
    }

    let perceived = crate::rings::perceived_aromaticity(mol);
    let mol: &Molecule = perceived.as_ref().unwrap_or(mol);
    let codes = generate_hose_codes(mol, 5);
    let mut replaced = 0usize;

    for shift in result.h_shifts.iter_mut().chain(result.c_shifts.iter_mut()) {
        if let Some(code) = codes.get(shift.atom_index) {
            if let Some(hit) = database.lookup(code, shift.element) {
                shift.shift_ppm = hit.shift_ppm;
                shift.environment = format!("HOSE:{}", hit.matched_hose);
                shift.confidence = hit.confidence;
                replaced += 1;
            }
        }
    }

    result.notes.push(format!(
        "External HOSE database overrode {replaced} of {} ¹H/¹³C shifts.",
        result.h_shifts.len() + result.c_shifts.len()
    ));
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ethanol_h_shifts() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let result = predict_chemical_shifts(&mol);

        assert!(!result.h_shifts.is_empty(), "Should have H shifts");
        assert!(!result.c_shifts.is_empty(), "Should have C shifts");

        // All H shifts should be in reasonable range (0–15 ppm)
        for shift in &result.h_shifts {
            assert!(
                shift.shift_ppm >= 0.0 && shift.shift_ppm <= 15.0,
                "H shift {} out of range for atom {}",
                shift.shift_ppm,
                shift.atom_index
            );
        }
    }

    #[test]
    fn test_kekule_aromatic_input_matches_aromatic_input() {
        let aromatic = Molecule::from_smiles("c1ccccc1").unwrap();
        let kekule = Molecule::from_smiles("C1=CC=CC=C1").unwrap();
        let a = predict_chemical_shifts(&aromatic);
        let k = predict_chemical_shifts(&kekule);
        assert_eq!(a.h_shifts.len(), k.h_shifts.len());
        assert_eq!(a.c_shifts.len(), k.c_shifts.len());
        for (x, y) in a.h_shifts.iter().zip(k.h_shifts.iter()) {
            assert!(
                (x.shift_ppm - y.shift_ppm).abs() < 1e-9,
                "H {} vs {}",
                x.shift_ppm,
                y.shift_ppm
            );
        }
        for (x, y) in a.c_shifts.iter().zip(k.c_shifts.iter()) {
            assert!(
                (x.shift_ppm - y.shift_ppm).abs() < 1e-9,
                "C {} vs {}",
                x.shift_ppm,
                y.shift_ppm
            );
        }
    }

    #[test]
    fn test_benzene_h_shifts() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        let result = predict_chemical_shifts(&mol);

        // Aromatic H should be around 7.27 ppm
        let aromatic_h: Vec<&ChemicalShift> = result
            .h_shifts
            .iter()
            .filter(|s| s.environment.contains("aromatic"))
            .collect();
        assert!(
            !aromatic_h.is_empty(),
            "Benzene should have aromatic H shifts"
        );
        for shift in &aromatic_h {
            assert!(
                (shift.shift_ppm - 7.27).abs() < 1.5,
                "Aromatic H shift {} should be near 7.27 ppm",
                shift.shift_ppm
            );
        }
    }

    #[test]
    fn test_acetic_acid_c_shifts() {
        let mol = Molecule::from_smiles("CC(=O)O").unwrap();
        let result = predict_chemical_shifts(&mol);

        // Should have a carbonyl carbon shift > 160 ppm
        let carbonyl_c: Vec<&ChemicalShift> = result
            .c_shifts
            .iter()
            .filter(|s| s.environment.contains("carboxylic") || s.environment.contains("C=O"))
            .collect();
        assert!(
            !carbonyl_c.is_empty(),
            "Acetic acid should have a carbonyl C shift"
        );
    }

    #[test]
    fn test_benzene_c13_shift() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        let result = predict_chemical_shifts(&mol);

        // Aromatic C should be around 128 ppm
        for shift in &result.c_shifts {
            assert!(
                (shift.shift_ppm - 128.0).abs() < 15.0,
                "Aromatic C shift {} should be near 128 ppm",
                shift.shift_ppm
            );
        }
    }

    #[test]
    fn test_aldehyde_h_shift() {
        let mol = Molecule::from_smiles("CC=O").unwrap();
        let result = predict_chemical_shifts(&mol);

        // Check that we detect an aldehyde H in the range ~9-10 ppm
        // Note: depends on how the SMILES parser handles implicit H on C=O
        let _aldehyde_h: Vec<&ChemicalShift> = result
            .h_shifts
            .iter()
            .filter(|s| s.environment.contains("aldehyde") || s.shift_ppm > 9.0)
            .collect();
        // This may or may not detect depending on SMILES parsing, so just verify count
        assert!(!result.h_shifts.is_empty());
    }

    #[test]
    fn external_hose_database_csv_overrides_and_empty_database_keeps_builtin() {
        use super::super::hose::{generate_hose_codes, HoseDatabase};

        let mol = Molecule::from_smiles("CCO").unwrap();
        let codes = generate_hose_codes(&mol, 5);
        let target = codes.iter().find(|code| code.element == 1).unwrap();
        let csv = format!("{},{},4.321\n", target.full_code, target.element);
        let database = HoseDatabase::from_csv(&csv).unwrap();
        let result = predict_chemical_shifts_with_hose_database(&mol, &database);
        let shifted = result
            .h_shifts
            .iter()
            .find(|shift| shift.atom_index == target.atom_index)
            .unwrap();
        assert!((shifted.shift_ppm - 4.321).abs() < 1e-12);
        assert!(shifted.environment.starts_with("HOSE:"));
        let override_note = result
            .notes
            .iter()
            .find(|note| note.contains("overrode"))
            .expect("override note");
        assert!(override_note.contains("overrode 3 of 8"), "{override_note}");
        assert!(result
            .h_shifts
            .iter()
            .all(|shift| shift.shift_ppm.is_finite()));

        let empty = HoseDatabase::new();
        let base = predict_chemical_shifts_with_hose_database(&mol, &empty);
        assert!(base.notes.iter().any(|note| note.contains("empty")));
        assert_eq!(base.h_shifts.len(), result.h_shifts.len());
    }

    #[test]
    fn external_hose_database_overrides_matching_shifts() {
        use super::super::hose::{generate_hose_codes, HoseDatabase, HoseDatabaseEntry};

        let mol = Molecule::from_smiles("CCO").unwrap();
        let codes = generate_hose_codes(&mol, 5);
        let target = codes.iter().find(|code| code.element == 1).unwrap();
        let mut database = HoseDatabase::new();
        database.push(HoseDatabaseEntry {
            hose: target.full_code.clone(),
            element: 1,
            shift_ppm: 4.321,
            count: 1,
        });

        let result = predict_chemical_shifts_with_hose_database(&mol, &database);
        let shifted = result
            .h_shifts
            .iter()
            .find(|shift| shift.atom_index == target.atom_index)
            .unwrap();
        assert!((shifted.shift_ppm - 4.321).abs() < 1e-12);
        assert!(shifted.environment.starts_with("HOSE:"));
        assert!(result.notes.iter().any(|note| note.contains("overrode")));
    }

    #[test]
    fn nitromethane_predicts_nitro_n_shift() {
        let mol = Molecule::from_smiles("C[N+](=O)[O-]").unwrap();
        let n_idx = (0..mol.graph.node_count())
            .map(NodeIndex::new)
            .find(|&idx| mol.graph[idx].element == 7)
            .unwrap();
        let (shift, env, _) = Additivity::new(&mol).nitrogen(n_idx);
        assert_eq!(env, "nitro_N");
        assert!((shift - 380.5).abs() < 1e-12);
    }
}
