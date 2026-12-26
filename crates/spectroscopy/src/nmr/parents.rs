//! Shifts of metals and of the p-block elements without substituent tables,
//! from measured parent complexes.
//!
//! The first coordination shell is written as a list of ligand classes. A
//! shell with a measured parent takes its shift. A mixed shell takes the mean
//! of its homoleptic parents, the pairwise-additive rule that holds within
//! some hundred ppm for ¹⁹⁵Pt; that is small next to the window of a metal
//! but not a quantitative prediction. Anything else has no value here.
//!
//! Sources, in ppm on the scale of the usual reference compound:
//!
//! - Transition metals, Zn, Cd and Hg: Z.-L. Xue, T. M. Cook, *Solution NMR of
//!   Transition Metal Complexes*, Comprehensive Inorganic Chemistry III,
//!   <https://par.nsf.gov/servlets/purl/10339832>. Mercury is on the Me₂Hg
//!   scale, cadmium on that of aqueous Cd(ClO₄)₂.
//! - ¹⁹⁵Pt: <https://en.wikipedia.org/wiki/Platinum-195_nuclear_magnetic_resonance>.
//! - Trimethyltin compounds: the ¹¹⁹Sn table of LA-UR-15-23489,
//!   <https://www.osti.gov/pages/biblio/1329685>.
//! - Organic chlorides: ranges of solid-state ³⁵Cl NMR, PMC3430411.
//!
//! Entries marked † are standard textbook values that were not traced to an
//! open source.

use super::additivity::{prediction, Additivity, Prediction};
use crate::graph::BondOrder;
use petgraph::graph::NodeIndex;

/// Shift of the central atom `z` with this shell of ligand classes (sorted).
fn measured(z: u8, shell: &str) -> Option<f64> {
    Some(match (z, shell) {
        (13, "OH2 OH2 OH2 OH2 OH2 OH2") => 0.0,
        (13, "Cl Cl Cl Cl") => 103.0, // †
        (13, "OH OH OH OH") => 80.0,  // †
        (17, "O O O O") => 1003.0,    // †
        (22, "Cl Cl Cl Cl") => 0.0,
        (22, "Br Br Br Br") => 471.3,
        (22, "F F F F F F") => -1160.9,
        (22, "Cl Cl Cl Cl Cl Cl") => -237.0,
        (22, "NR2 NR2 NR2 NR2") => -223.0,
        (22, "OR OR OR OR") => -858.0,
        (22, "Cl OR OR OR") => -749.0,
        (22, "Cl Cl OR OR") => -598.0,
        (22, "Cl Cl Cl OR") => -358.0,
        (22, "R R R R") => 1375.0,
        (22, "CO CO CO CO CO CO") => -1389.0,
        (23, "Cl Cl Cl O") => 0.0,
        (23, "O O O O") => -541.0, // †
        (23, "O OR OR OR") => -723.0,
        (23, "O R R R") => 1205.0,
        (24, "O O O O") => 0.0,
        (24, "CO CO CO CO CO CO") => -1795.0,
        (25, "O O O O") => 0.0,
        (25, "CO CO CO CO CO M") => -2353.0,
        (26, "CO CO CO CO CO") => 0.0,
        (26, "CN CN CN CN CN CN") => 2455.0,
        (27, "CN CN CN CN CN CN") => 0.0,
        (27, "NR3 NR3 NR3 NR3 NR3 NR3") => 8150.0, // †
        (28, "CO CO CO CO") => 0.0,
        (28, "CO CO CO PR3") => 25.0,
        (28, "CO CO PR3 PR3") => 104.0,
        (28, "PR3 PR3 PR3 PR3") => 35.0,
        (30, "OH OH OH OH") => 220.0,
        (30, "Cl Cl Cl Cl") => 257.0,
        (30, "Br Br Br Br") => 169.0,
        (30, "I I I I") => -35.0,
        (30, "NR3 NR3 NR3 NR3") => 288.0,
        (30, "SR SR SR SR") => 362.0,
        (30, "SeR SeR SeR SeR") => 224.0,
        (32, "R R R R") => 0.0,
        (40, "NR2 NR2 NR2 NR2") => 893.0,
        (41, "Cl Cl Cl Cl Cl") => 2.6,
        (41, "Cl Cl Cl Cl Cl Cl") => 0.0,
        (41, "F F F F F F") => -1553.0,
        (41, "Cl Cl Cl Cl OR") => -497.0,
        (41, "Cl Cl OR OR OR") => -810.0,
        (41, "Cl OR OR OR OR") => -1010.0,
        (41, "OR OR OR OR OR") => -1160.0,
        (42 | 43 | 74 | 75, "O O O O") => 0.0,
        (42, "O O O S") => 497.0,
        (42, "O O S S") => 1066.0,
        (42, "O S S S") => 1654.0,
        (42, "S S S S") => 2258.0,
        (42, "CO CO CO CO CO CO") => -1856.0,
        (44, "CN CN CN CN CN CN") => 0.0,
        (44, "NR3 NR3 NR3 NR3 NR3 NR3") => 7821.0,
        (44, "Npy Npy Npy Npy Npy Npy") => 4534.0,
        (45, "OR OR OR OR OR OR") => 0.0,
        (45, "F F F F F F") => -529.0,
        (46, "Cl Cl Cl Cl Cl Cl") => 0.0,
        (46, "Cl Cl Cl Cl") => 28.0,
        (48, "OH2 OH2 OH2 OH2 OH2 OH2") => 0.0,
        (50, "R R R R") => 0.0,
        (50, "Ar Ar Ar Ar") => -128.0, // †
        (50, "Cl Cl Cl Cl") => -150.0, // †
        (50, "Cl R R R") => 164.2,
        (50, "Br R R R") => 128.0,
        (50, "I R R R") => 38.6,
        (50, "NR2 R R R") => 60.0,
        (50, "OR R R R") => 134.0,
        (50, "M R R R") => -109.0,
        (52, "R R") => 0.0,
        (52, "Ar Ar") => 688.0, // †
        (52, "Ar Te") => 422.0,
        (74, "CO CO CO CO CO CO") => -3483.0,
        (75, "CO CO CO CO CO CO") => -3400.0,
        (76, "O O O O") => 0.0,
        (78, "Cl Cl Cl Cl Cl Cl") => 0.0,
        (78, "Br Br Br Br Br Br") => -1882.0,
        (78, "OH OH OH OH OH OH") => 3275.0,
        (78, "CN CN CN CN CN CN") => -3870.0,
        (78, "OH2 OH2 OH2 OH2") => 30.0,
        (78, "Cl Cl Cl Cl") => -1620.0,
        (78, "Br Br Br Br") => -2690.0,
        (78, "CN CN CN CN") => -4750.0,
        (78, "Cl Cl NR3 NR3") => -2100.0,
        // Share of one ligand, from cisplatin, carboplatin (−1710)† and
        // cis-[Pt(NH₃)₂I₂] (−3260)†.
        (78, "NR3 NR3 NR3 NR3" | "Npy Npy Npy Npy") => -2580.0,
        (78, "OR OR OR OR") => -840.0,
        (78, "I I I I") => -3940.0,
        (80, "R R") => 0.0,
        (80, "Cl Cl") => -1550.0,
        (80, "NR3 NR3 NR3 NR3") => -1114.0,
        (80, "I I NR3 NR3") => -1902.0,
        (80, "SR SR SR SR") => -421.0,
        (80, "SR SR SR") => -354.0,
        (82, "R R R R") => 0.0,
        _ => return None,
    })
}

/// Elements whose bare aqueous ion is the zero of the scale.
fn ion_is_reference(z: u8) -> bool {
    matches!(
        z,
        3 | 11 | 12 | 13 | 17 | 19 | 20 | 21 | 35 | 37 | 38 | 39 | 47 | 48 | 53 | 55 | 56 | 57
    )
}

impl Additivity<'_> {
    /// Shift from the parent complexes, or `None` when none applies.
    pub(super) fn parent_shift(&self, atom: NodeIndex) -> Option<Prediction> {
        let z = self.element(atom);
        let neighbors: Vec<NodeIndex> = self.mol.graph.neighbors(atom).collect();
        if neighbors.is_empty() {
            return (ion_is_reference(z) && self.mol.graph[atom].formal_charge != 0)
                .then(|| prediction(0.0, "aqueous_ion", 0.60));
        }
        if z == 17 && neighbors.len() == 1 && self.element(neighbors[0]) == 6 {
            // Middles of the ranges 300–350 (aryl) and 150–200 (CH₂Cl).
            let carbon = neighbors[0];
            return if self.is_aromatic(carbon) {
                Some(prediction(325.0, "aryl_C-Cl", 0.45))
            } else if self.bonded(carbon, BondOrder::Double).is_empty() {
                Some(prediction(175.0, "alkyl_C-Cl", 0.45))
            } else {
                None
            };
        }
        if z == 26 && neighbors.len() == 10 && neighbors.iter().all(|&n| self.element(n) == 6) {
            return Some(prediction(1540.0, "ferrocene_Fe", 0.60));
        }

        let mut shell: Vec<&str> = neighbors
            .iter()
            .map(|&n| self.ligand(atom, n))
            .collect::<Option<_>>()?;
        shell.sort_unstable();
        if let Some(shift) = measured(z, &shell.join(" ")) {
            return Some(prediction(shift, "measured_parent", 0.60));
        }
        // An aryl group on germanium and lead stays near the alkyl value.
        if matches!(z, 32 | 82) {
            shell
                .iter_mut()
                .filter(|l| **l == "Ar")
                .for_each(|l| *l = "R");
        }
        let sum: f64 = shell
            .iter()
            .map(|ligand| measured(z, &vec![*ligand; shell.len()].join(" ")))
            .sum::<Option<f64>>()?;
        Some(prediction(
            sum / shell.len() as f64,
            "mean_of_parents",
            0.40,
        ))
    }

    /// Class of the ligand that binds `center` through `donor`.
    fn ligand(&self, center: NodeIndex, donor: NodeIndex) -> Option<&'static str> {
        let others = self.heavy_degree(donor) - 1;
        let hydrogens = self.hydrogens(donor);
        let terminal = others == 0 && hydrogens == 0;
        let triple = self.bonded(donor, BondOrder::Triple);
        Some(match self.element(donor) {
            6 => {
                let oxo = self.bonded(donor, BondOrder::Double);
                let to_oxygen =
                    |ends: &[NodeIndex]| ends.iter().any(|&n| n != center && self.element(n) == 8);
                if to_oxygen(&triple) || (others == 1 && to_oxygen(&oxo)) {
                    "CO"
                } else if triple.iter().any(|&n| self.element(n) == 7) {
                    "CN"
                } else if self.is_aromatic(donor) {
                    "Ar"
                } else if triple.is_empty() && oxo.is_empty() {
                    "R"
                } else {
                    return None;
                }
            }
            7 if self.is_aromatic(donor) => "Npy",
            7 if others + hydrogens >= 3 => "NR3",
            // `N[Pt]` in a drawing without charges is a neutral amine too.
            7 if self.element(center) > 20
                && !matches!(self.element(center), 22 | 40 | 41 | 50)
                && self.bonded(donor, BondOrder::Double).is_empty() =>
            {
                "NR3"
            }
            7 if self.bonded(donor, BondOrder::Double).is_empty() => "NR2",
            8 if terminal => "O",
            8 if hydrogens == 2 => "OH2",
            8 if hydrogens == 1 && others == 0 => "OH",
            8 => "OR",
            9 => "F",
            15 => "PR3",
            16 if terminal => "S",
            16 => "SR",
            17 => "Cl",
            34 => "SeR",
            35 => "Br",
            52 => "Te",
            53 => "I",
            z if z > 20 => "M",
            _ => return None,
        })
    }
}

#[cfg(test)]
mod tests {
    use crate::graph::Molecule;
    use crate::nmr::{predict_chemical_shifts_for_nucleus, NmrNucleus};

    fn shift(smiles: &str, nucleus: &str) -> (f64, String) {
        let mol = Molecule::from_smiles(smiles).unwrap();
        let nucleus = NmrNucleus::parse(nucleus).unwrap();
        let shifts = predict_chemical_shifts_for_nucleus(&mol, nucleus);
        (shifts[0].shift_ppm, shifts[0].environment.clone())
    }

    #[test]
    fn parents_have_their_measured_shift() {
        for (smiles, nucleus, measured) in [
            ("N[Pt](N)(Cl)Cl", "195Pt", -2100.0),
            ("[NH3][Pt]([NH3])(Cl)Cl", "195Pt", -2100.0),
            ("Cl[Pt-2](Cl)(Cl)(Cl)(Cl)Cl", "195Pt", 0.0),
            ("Cl[Ti](Cl)(Cl)Cl", "47Ti", 0.0),
            ("CC(C)O[Ti](OC(C)C)(OC(C)C)Cl", "47Ti", -749.0),
            ("Cl[V](Cl)(Cl)=O", "51V", 0.0),
            ("[O-][Mo](=O)(=O)[O-]", "95Mo", 0.0),
            ("[O-][Mo](=S)(=S)[O-]", "95Mo", 1066.0),
            ("C[Sn](C)(C)Cl", "119Sn", 164.2),
            ("C[Hg]C", "199Hg", 0.0),
            ("Cl[Hg]Cl", "199Hg", -1550.0),
            ("[Na+]", "23Na", 0.0),
            ("Clc1ccccc1", "35Cl", 325.0),
        ] {
            let (value, environment) = shift(smiles, nucleus);
            assert_eq!(value, measured, "{smiles} {environment}");
        }
    }

    #[test]
    fn mixed_shells_take_the_mean_and_unknown_ones_stay_relative() {
        // (−2580·2 − 840·2)/4: carboplatin is at −1710.
        let (value, environment) = shift("NC1CC1.N[Pt]1(N)OC(=O)CC(=O)O1", "195Pt");
        assert_eq!(environment, "mean_of_parents");
        assert_eq!(value, -1710.0);
        let (_, environment) = shift("CBr", "79Br");
        assert!(environment.starts_with("relative_"), "{environment}");
    }
}
