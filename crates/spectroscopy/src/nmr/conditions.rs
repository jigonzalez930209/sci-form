//! Shift prediction under stated conditions: solvent, pH and geometry.
//!
//! The graph rules know the molecule, not the sample. This module adds the
//! three conditions that move shifts most:
//!
//! - **Solvent**: O–H, N–H and S–H protons move by up to 4 ppm between CDCl₃
//!   and DMSO; hydrogens on carbon and ¹³C hardly do, and are left alone.
//! - **pH**: each acidic or basic site is weighted between its two forms by
//!   the Henderson–Hasselbalch equation, with fast exchange between them.
//! - **Geometry**: ring currents through space and the axial–equatorial split
//!   of six-membered rings, for the conformer given. On rigid molecules this
//!   lowers the error of the protons it moves (`examples/nmr_geometry.rs`). For
//!   a flexible one, average the shifts over its populated conformers: one or a
//!   few embedded geometries that fold over a ring raise the error instead.

use super::additivity::Additivity;
use super::shifts::{predict_with, NmrShiftResult};
use crate::graph::{Atom, Bond, BondOrder, BondStereo, Molecule};
use crate::SciFormError;
use petgraph::graph::NodeIndex;
use serde::{Deserialize, Serialize};

/// Solvent families that place exchangeable protons differently.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase", try_from = "String")]
pub enum NmrSolvent {
    /// Solvents that accept no hydrogen bond: CDCl₃, CD₂Cl₂, C₆D₆, CCl₄.
    #[default]
    Chloroform,
    /// Strong acceptors without exchange: DMSO, and roughly DMF and acetone.
    Dmso,
    /// Water. N–H and O–H take their hydrogen-bonded positions; in D₂O, and
    /// for most O–H and amine N–H also in H₂O, they merge with the solvent.
    Water,
}

impl NmrSolvent {
    /// Read a solvent name such as `cdcl3`, `DMSO-d6` or `D2O`.
    pub fn parse(name: &str) -> Result<Self, SciFormError> {
        let key: String = name
            .chars()
            .filter(char::is_ascii_alphanumeric)
            .collect::<String>()
            .to_ascii_lowercase();
        match key.as_str() {
            "cdcl3" | "chcl3" | "chloroform" | "cd2cl2" | "dichloromethane" | "c6d6"
            | "benzene" | "ccl4" => Ok(Self::Chloroform),
            "dmso" | "dmsod6" | "dimethylsulfoxide" | "dmf" | "dmfd7" | "acetone" | "acetoned6" => {
                Ok(Self::Dmso)
            }
            "water" | "d2o" | "h2o" => Ok(Self::Water),
            _ => Err(SciFormError::Validation(format!(
                "unknown NMR solvent '{name}'; use chloroform, dmso or water"
            ))),
        }
    }
}

impl TryFrom<String> for NmrSolvent {
    type Error = SciFormError;

    fn try_from(name: String) -> Result<Self, Self::Error> {
        Self::parse(&name)
    }
}

/// Conditions of an NMR prediction. The default is a dilute CDCl₃ solution of
/// the molecule exactly as drawn.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct ShiftConditions {
    /// Solvent of the sample.
    pub solvent: NmrSolvent,
    /// pH of an aqueous sample. `None` keeps the protonation state as drawn.
    pub ph: Option<f64>,
    /// pKa values that replace the class values, by index of the atom that
    /// loses or gains the proton. Ignored without `ph`.
    pub pka: Vec<(usize, f64)>,
    /// Coordinates in Å of every atom, hydrogens included, in atom order.
    pub positions: Option<Vec<[f64; 3]>>,
}

/// An atom that gains or loses one proton, with the pKa of the acid form.
struct Site {
    atom: NodeIndex,
    pka: f64,
    /// Whether the molecule as drawn holds the proton.
    protonated: bool,
}

/// Predict every shift of `mol` under the given conditions.
///
/// Atom indices are those of `mol`. Class pKa values (carboxylic acid 4.8,
/// alkylamine 10.6, pyridine 5.2, …) are good to about one unit; give the
/// measured ones in [`ShiftConditions::pka`] when the pH is close to them.
///
/// # Example
///
/// ```
/// use sci_form_spectroscopy::graph::Molecule;
/// use sci_form_spectroscopy::nmr::{predict_chemical_shifts_with_conditions, ShiftConditions};
///
/// let acid = Molecule::from_smiles("CC(=O)O").unwrap();
/// let at = |ph| {
///     let conditions = ShiftConditions { ph: Some(ph), ..Default::default() };
///     predict_chemical_shifts_with_conditions(&acid, &conditions).unwrap()
/// };
/// // The carboxyl carbon moves downfield as the acid ionises.
/// assert!(at(9.0).c_shifts[1].shift_ppm > at(2.0).c_shifts[1].shift_ppm + 3.0);
/// ```
pub fn predict_chemical_shifts_with_conditions(
    mol: &Molecule,
    conditions: &ShiftConditions,
) -> Result<NmrShiftResult, SciFormError> {
    let atoms = mol.graph.node_count();
    if let Some(positions) = &conditions.positions {
        if positions.len() != atoms || positions.iter().flatten().any(|x| !x.is_finite()) {
            return Err(SciFormError::Validation(format!(
                "NMR geometry needs {atoms} finite positions, hydrogens included; got {}",
                positions.len()
            )));
        }
    }
    if conditions.ph.is_some_and(|ph| !ph.is_finite()) {
        return Err(SciFormError::Validation("pH must be finite".into()));
    }
    if let Some((atom, _)) = conditions
        .pka
        .iter()
        .find(|(atom, pka)| *atom >= atoms || !pka.is_finite())
    {
        return Err(SciFormError::Validation(format!(
            "pKa given for atom {atom}: it needs a finite value and an index below {atoms}"
        )));
    }

    let solvent = if conditions.ph.is_some() {
        NmrSolvent::Water
    } else {
        conditions.solvent
    };
    let accepting = solvent != NmrSolvent::Chloroform;
    let mut result = predict_with(mol, accepting);
    if solvent == NmrSolvent::Water {
        result.notes.push(
            "In water O-H, S-H and amine N-H protons exchange with the solvent and are usually not seen apart from it (4.8 ppm); in D2O no N-H or O-H is.".into(),
        );
    }
    if let Some(ph) = conditions.ph {
        average_over_forms(mol, ph, &conditions.pka, accepting, &mut result);
    }
    if let Some(positions) = &conditions.positions {
        add_geometry(mol, positions, &mut result);
    }
    Ok(result)
}

/// Acidic and basic sites with their class pKa.
fn ionisable_sites(mol: &Molecule) -> Vec<Site> {
    let perceived = crate::rings::perceived_aromaticity(mol);
    let rules = Additivity::new(perceived.as_ref().unwrap_or(mol));
    let mut sites = Vec::new();
    for atom in mol.graph.node_indices() {
        let charge = mol.graph[atom].formal_charge;
        let hydrogens = rules.hydrogens(atom);
        let heavy: Vec<NodeIndex> = rules.heavy_neighbors(atom).collect();
        let pka = match rules.element(atom) {
            8 | 16 if heavy.len() == 1 && charge <= 0 && hydrogens as i8 - charge == 1 => {
                let carrier = heavy[0];
                let sulfur = rules.element(atom) == 16;
                match rules.element(carrier) {
                    6 if rules.is_carbonyl(carrier) => {
                        let mut around = rules.heavy_neighbors(carrier).filter(|&n| n != atom);
                        let amino = around.any(|n| rules.count(n, 7) > 0 && !rules.is_aromatic(n));
                        Some(if amino { 2.3 } else { 4.8 })
                    }
                    6 if rules.is_aromatic(carrier) => Some(if sulfur { 6.6 } else { 10.0 }),
                    6 if sulfur => Some(10.4),
                    16 => Some(-2.0),
                    15 => Some(2.0),
                    _ => None,
                }
            }
            7 => basic_nitrogen(&rules, atom, &heavy, charge, hydrogens),
            _ => None,
        };
        if let Some(pka) = pka {
            let protonated = match rules.element(atom) {
                7 => charge > 0,
                _ => charge == 0,
            };
            sites.push(Site {
                atom,
                pka,
                protonated,
            });
        }
    }
    sites
}

fn basic_nitrogen(
    rules: &Additivity,
    n: NodeIndex,
    heavy: &[NodeIndex],
    charge: i8,
    hydrogens: usize,
) -> Option<f64> {
    // Quaternary nitrogens, nitro groups and N-oxides hold no proton to lose.
    if !(0..=1).contains(&charge) || (charge == 1 && hydrogens == 0) {
        return None;
    }
    if rules.is_aromatic(n) {
        // Pyrrole-type nitrogens keep their proton; count without the extra one.
        if charge == 0 && (hydrogens > 0 || heavy.len() > 2) {
            return None;
        }
        let ring = rules.aromatic_ring(n)?;
        let nitrogens = ring
            .iter()
            .filter(|&&a| rules.element(NodeIndex::new(a)) == 7)
            .count();
        return match (ring.len(), nitrogens) {
            (6, 1) => Some(5.2),
            (6, _) => Some(1.5),
            (_, 2) => {
                let adjacent = heavy.iter().any(|&a| rules.element(a) == 7);
                Some(if adjacent { 2.5 } else { 7.0 })
            }
            (_, 1) => Some(2.5),
            _ => None,
        };
    }
    let plain = heavy.iter().all(|&a| {
        rules.element(a) == 6
            && !rules.is_carbonyl(a)
            && (rules.is_aromatic(a)
                || (rules.bonded(a, BondOrder::Double).is_empty()
                    && rules.bonded(a, BondOrder::Triple).is_empty()))
    });
    if !plain || !rules.bonded(n, BondOrder::Double).is_empty() {
        return None;
    }
    match heavy.iter().filter(|&&a| rules.is_aromatic(a)).count() {
        0 => {
            // α-Amino acids and esters lose about one unit.
            let amino_acid = heavy.iter().any(|&a| {
                let mut beyond = rules.heavy_neighbors(a).filter(|&b| b != n);
                beyond.any(|b| rules.is_carbonyl(b))
            });
            Some(if amino_acid { 9.6 } else { 10.6 })
        }
        1 => Some(4.8),
        _ => Some(1.0),
    }
}

/// The molecule with the proton of `site` moved on or off. Atom indices stay:
/// a lost hydrogen is left unbonded and a new one goes to the end.
fn other_form(mol: &Molecule, site: &Site) -> Molecule {
    let mut form = mol.clone();
    if site.protonated {
        let hydrogen = form
            .graph
            .neighbors(site.atom)
            .find(|&n| form.graph[n].element == 1);
        if let Some(edge) = hydrogen.and_then(|h| form.graph.find_edge(site.atom, h)) {
            form.graph.remove_edge(edge);
        }
        form.graph[site.atom].formal_charge -= 1;
    } else {
        let hydrogen = form.graph.add_node(Atom::new(1, 0.0, 0.0, 0.0));
        let bond = Bond {
            order: BondOrder::Single,
            stereo: BondStereo::None,
        };
        form.graph.add_edge(site.atom, hydrogen, bond);
        form.graph[site.atom].formal_charge += 1;
    }
    form
}

/// Move each shift by the share of every site that is in its other form.
fn average_over_forms(
    mol: &Molecule,
    ph: f64,
    given: &[(usize, f64)],
    accepting: bool,
    result: &mut NmrShiftResult,
) {
    let drawn: Vec<(usize, f64)> = all_shifts(result).collect();
    let mut described = Vec::new();
    for mut site in ionisable_sites(mol) {
        let index = site.atom.index();
        if let Some((_, pka)) = given.iter().find(|(atom, _)| *atom == index) {
            site.pka = *pka;
        }
        let protonated = 1.0 / (1.0 + 10f64.powf(ph - site.pka));
        described.push(format!(
            "atom {index} pKa {:.1}, {:.0}% protonated",
            site.pka,
            100.0 * protonated
        ));
        let share = if site.protonated {
            1.0 - protonated
        } else {
            protonated
        };
        if share < 1e-6 {
            continue;
        }
        let form = other_form(mol, &site);
        let mut other = predict_with(&form, accepting);
        let mut shifted = vec![None; form.graph.node_count()];
        for (atom, shift) in all_shifts(&mut other) {
            shifted[atom] = Some(shift);
        }
        // The proton that leaves has no shift in the other form.
        let lost = |atom: usize| form.graph.neighbors(NodeIndex::new(atom)).next().is_none();
        for (&(atom, before), shift) in drawn.iter().zip(result.shifts_mut()) {
            if let Some(after) = shifted[atom].filter(|_| !lost(atom)) {
                shift.shift_ppm += share * (after - before);
            }
        }
    }
    result.notes.push(if described.is_empty() {
        format!("pH {ph}: no acidic or basic site with a known class pKa.")
    } else {
        format!(
            "pH {ph}: shifts averaged over the protonation of {}.",
            described.join("; ")
        )
    });
}

fn all_shifts(result: &mut NmrShiftResult) -> impl Iterator<Item = (usize, f64)> + '_ {
    result.shifts_mut().map(|s| (s.atom_index, s.shift_ppm))
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|k| a[k] - b[k])
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Centre and unit normal of a ring (Newell's method).
fn ring_plane(ring: &[usize], positions: &[[f64; 3]]) -> Option<([f64; 3], [f64; 3])> {
    let mut center = [0.0; 3];
    let mut normal = [0.0; 3];
    for (k, &atom) in ring.iter().enumerate() {
        let (p, q) = (positions[atom], positions[ring[(k + 1) % ring.len()]]);
        for axis in 0..3 {
            center[axis] += p[axis] / ring.len() as f64;
            let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
            normal[axis] += (p[u] - q[u]) * (p[v] + q[v]);
        }
    }
    let length = dot(normal, normal).sqrt();
    (length > 1e-6).then(|| (center, normal.map(|x| x / length)))
}

/// Ring currents and axial–equatorial positions of the C–H protons.
fn add_geometry(mol: &Molecule, positions: &[[f64; 3]], result: &mut NmrShiftResult) {
    /// Point-dipole ring current of benzene, in ppm·Å³ (Pople).
    const RING_CURRENT: f64 = 27.6;
    /// Half the axial–equatorial difference of cyclohexane at −100 °C.
    const HALF_SPLIT: f64 = 0.24;

    let perceived = crate::rings::perceived_aromaticity(mol);
    let rules = Additivity::new(perceived.as_ref().unwrap_or(mol));
    let (aromatic, saturated): (Vec<_>, Vec<_>) = rules
        .rings
        .iter()
        .filter_map(|ring| Some((ring, ring_plane(ring, positions)?)))
        .partition(|(ring, _)| ring.iter().all(|&a| rules.is_aromatic(NodeIndex::new(a))));

    for shift in &mut result.h_shifts {
        let h = NodeIndex::new(shift.atom_index);
        let Some(carrier) = mol.graph.neighbors(h).next() else {
            continue;
        };
        if rules.element(carrier) != 6 {
            continue;
        }
        let at = positions[h.index()];
        for (ring, (center, normal)) in &aromatic {
            // The increments already hold the current of a ring this close.
            let near = |a: NodeIndex| ring.contains(&a.index());
            let bonded = near(carrier)
                || mol
                    .graph
                    .neighbors(carrier)
                    .any(|a| near(a) || mol.graph.neighbors(a).any(near));
            if bonded {
                continue;
            }
            let away = sub(at, *center);
            // Inside the ring's own electron cloud the dipole form diverges.
            let distance = dot(away, away).sqrt().max(2.5);
            let cosine = dot(away, *normal) / dot(away, away).sqrt().max(1e-9);
            shift.shift_ppm += RING_CURRENT * (1.0 - 3.0 * cosine * cosine) / distance.powi(3);
        }
        let chair = saturated.iter().find(|(ring, _)| {
            ring.len() == 6
                && ring.contains(&carrier.index())
                && ring.iter().all(|&a| {
                    let a = NodeIndex::new(a);
                    !rules.is_aromatic(a) && rules.bonded(a, BondOrder::Double).is_empty()
                })
        });
        if let Some((_, (_, normal))) = chair {
            let bond = sub(at, positions[carrier.index()]);
            let along = (dot(bond, *normal) / dot(bond, bond).sqrt().max(1e-9)).abs();
            // Axial bonds run along the ring axis, equatorial ones ~70° off it.
            if along > 0.8 {
                shift.shift_ppm -= HALF_SPLIT;
            } else if along < 0.5 {
                shift.shift_ppm += HALF_SPLIT;
            }
        }
    }
    result.notes.push(
        "C-H protons include through-space ring currents and axial/equatorial positions of the given conformer; flexible molecules need an average over conformers.".into(),
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn shifts(smiles: &str, conditions: ShiftConditions) -> NmrShiftResult {
        let mol = Molecule::from_smiles(smiles).unwrap();
        predict_chemical_shifts_with_conditions(&mol, &conditions).unwrap()
    }

    fn at_ph(smiles: &str, ph: f64) -> NmrShiftResult {
        shifts(
            smiles,
            ShiftConditions {
                ph: Some(ph),
                ..Default::default()
            },
        )
    }

    /// Mean shift of the hydrogens on `atom`.
    fn proton(smiles: &str, result: &NmrShiftResult, atom: usize) -> f64 {
        let mol = Molecule::from_smiles(smiles).unwrap();
        let on = |s: &&super::super::ChemicalShift| {
            mol.graph
                .find_edge(NodeIndex::new(atom), NodeIndex::new(s.atom_index))
                .is_some()
        };
        let list: Vec<f64> = result
            .h_shifts
            .iter()
            .filter(on)
            .map(|s| s.shift_ppm)
            .collect();
        list.iter().sum::<f64>() / list.len() as f64
    }

    #[test]
    fn default_conditions_change_nothing() {
        for smiles in ["CCO", "CC(=O)Nc1ccccc1", "NCC(=O)O"] {
            let mol = Molecule::from_smiles(smiles).unwrap();
            let plain = super::super::predict_chemical_shifts(&mol);
            let same = shifts(smiles, ShiftConditions::default());
            assert_eq!(
                serde_json::to_string(&plain).unwrap(),
                serde_json::to_string(&same).unwrap()
            );
        }
    }

    #[test]
    fn dmso_moves_only_exchangeable_protons() {
        let dmso = || ShiftConditions {
            solvent: NmrSolvent::Dmso,
            ..Default::default()
        };
        let (dry, wet) = (shifts("CCO", Default::default()), shifts("CCO", dmso()));
        assert!(proton("CCO", &wet, 2) > proton("CCO", &dry, 2) + 1.0);
        assert_eq!(proton("CCO", &wet, 1), proton("CCO", &dry, 1));
        assert_eq!(wet.c_shifts[1].shift_ppm, dry.c_shifts[1].shift_ppm);
    }

    #[test]
    fn ph_titrates_between_the_two_forms() {
        // At the pKa a shift lies halfway between its limits.
        let acid = |ph| at_ph("CC(=O)O", ph).c_shifts[1].shift_ppm;
        let halfway = (acid(-5.0) + acid(20.0)) / 2.0;
        assert!((acid(4.8) - halfway).abs() < 1e-6);
        assert!(acid(20.0) > acid(-5.0));
        // CH₂N of an amine moves downfield on protonation.
        let amine = |ph| proton("CCCN", &at_ph("CCCN", ph), 2);
        assert!(amine(2.0) > amine(13.0) + 0.2);
        // The drawn form does not matter once the pH is given.
        let drawn = |smiles| at_ph(smiles, 7.0).c_shifts[1].shift_ppm;
        assert!((drawn("CC(=O)O") - drawn("CC(=O)[O-]")).abs() < 1e-6);
    }

    #[test]
    fn a_given_pka_replaces_the_class_value() {
        let shift = |pka: Vec<(usize, f64)>| {
            let conditions = ShiftConditions {
                ph: Some(4.8),
                pka,
                ..Default::default()
            };
            shifts("CC(=O)O", conditions).c_shifts[1].shift_ppm
        };
        assert!(shift(vec![(3, 1.0)]) > shift(vec![]) + 1.0);
        assert!(shift(vec![(3, 9.0)]) < shift(vec![]) - 1.0);
    }

    #[test]
    fn a_proton_above_a_ring_is_shielded_and_beside_it_deshielded() {
        // Methane and benzene as separate parts of one graph.
        let mol = Molecule::from_smiles_all("c1ccccc1.C").unwrap();
        let place = |shift: [f64; 3]| -> f64 {
            let mut positions = vec![[0.0; 3]; mol.graph.node_count()];
            for k in 0..6 {
                let angle = k as f64 * std::f64::consts::FRAC_PI_3;
                positions[k] = [1.39 * angle.cos(), 1.39 * angle.sin(), 0.0];
            }
            let carbon = NodeIndex::new(6);
            for h in mol.graph.neighbors(carbon) {
                positions[h.index()] = shift;
            }
            let h = mol.graph.neighbors(carbon).next().unwrap().index();
            let conditions = ShiftConditions {
                positions: Some(positions),
                ..Default::default()
            };
            let result = predict_chemical_shifts_with_conditions(&mol, &conditions).unwrap();
            let base = super::super::predict_chemical_shifts(&mol);
            let of = |r: &NmrShiftResult| {
                let found = r.h_shifts.iter().find(|s| s.atom_index == h);
                found.unwrap().shift_ppm
            };
            of(&result) - of(&base)
        };
        assert!((place([0.0, 0.0, 3.0]) + 2.0 * 27.6 / 27.0).abs() < 1e-9);
        assert!((place([5.0, 0.0, 0.0]) - 27.6 / 125.0).abs() < 1e-9);
    }

    #[test]
    fn rejects_bad_conditions_and_reads_json() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let bad = [
            ShiftConditions {
                ph: Some(f64::NAN),
                ..Default::default()
            },
            ShiftConditions {
                pka: vec![(99, 5.0)],
                ..Default::default()
            },
            ShiftConditions {
                positions: Some(vec![[0.0; 3]; 2]),
                ..Default::default()
            },
        ];
        for conditions in &bad {
            assert!(predict_chemical_shifts_with_conditions(&mol, conditions).is_err());
        }
        let read = |text: &str| serde_json::from_str::<ShiftConditions>(text);
        assert_eq!(
            read(r#"{"solvent":"DMSO-d6"}"#).unwrap().solvent,
            NmrSolvent::Dmso
        );
        assert_eq!(read(r#"{"ph":7}"#).unwrap().ph, Some(7.0));
        assert!(read(r#"{"solvent":"mercury"}"#).is_err());
        assert!(read(r#"{"pH":7}"#).is_err());
    }
}
