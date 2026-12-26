//! ¹⁹F, ³¹P, ¹⁵N, ¹⁷O, ³³S, ¹¹B, ²⁹Si and ⁷⁷Se chemical shifts from the
//! substituents of the atom.
//!
//! Values are measured shifts of parent compounds, in ppm, plus increments:
//!
//! - ¹⁹F (CFCl₃) and ³¹P (85 % H₃PO₄): Pretsch, Bühlmann, Badertscher,
//!   *Structure Determination of Organic Compounds*, 4th ed. (2009), chapter 6.
//! - ¹⁵N (liquid NH₃): azoles and azines from de Oliveira et al., Arkivoc 2020,
//!   part ii, figure 1; other classes inside the ranges of the Bruker Almanac
//!   after Levy and Lichter (1979). Nitromethane is 380.5 ppm on this scale.
//! - ¹⁷O (water): Bernhardt, Kelm, Patureau, ChemCatChem 2018, 10, 1547,
//!   lowered by the 3.1 ppm that H₂O has on their D₂O scale.
//! - ³³S ((NH₄)₂SO₄): Gerothanassis, Krivdin, Molecules 2024, 29, 3301.
//! - ¹¹B (BF₃·OEt₂): the SDSU table of T. Cole,
//!   <https://chem-archives.sdsu.edu/research/BNMR/>.
//! - ²⁹Si (TMS): Uhlig, Marsmann, *29Si NMR: Some Practical Aspects* (Gelest).
//! - ⁷⁷Se (Me₂Se): few open values; the least certain of the set.
//!
//! A class without a measured value in these sources is an interpolation and
//! gets a confidence below 0.5.

use super::additivity::{prediction, Additivity, Prediction, Sub};
use crate::graph::BondOrder;
use petgraph::graph::NodeIndex;

/// Substituent classes that the fluorine tables tell apart.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Group {
    H,
    Methyl,
    Alkyl,
    OxyMethyl,
    AminoMethyl,
    Trifluoromethyl,
    Perfluoroalkyl,
    /// CHF₂, CHF and CH₂F groups.
    Fluoroalkyl,
    Trichloromethyl,
    Vinyl,
    Alkynyl,
    Aryl,
    Cyano,
    Acyl,
    Carboxyl,
    Fluorocarbonyl,
    F,
    Cl,
    Br,
    I,
    Oxy,
    Amino,
    Thio,
    Sulfonyl,
    Phosphorus,
}

/// ¹⁹F of CF₃–R, CHF₂–R and CH₂F–R.
fn fluoromethyl(group: Group) -> [Option<f64>; 3] {
    let row = |a: f64, b: f64, c: f64| [a, b, c].map(|v| (!v.is_nan()).then_some(v));
    const NONE: f64 = f64::NAN;
    match group {
        Group::H => row(-78.0, -144.0, -268.0),
        Group::Methyl => row(-62.0, -110.0, -212.0),
        Group::Alkyl => row(-70.0, -120.0, -216.0),
        Group::OxyMethyl => row(-78.0, NONE, -226.0),
        Group::AminoMethyl => row(-72.0, NONE, NONE),
        Group::Trifluoromethyl => row(-89.0, -141.0, -241.0),
        Group::Perfluoroalkyl => row(-83.0, -138.0, -243.0),
        Group::Fluoroalkyl => row(-78.0, -138.0, -230.0),
        Group::Trichloromethyl => row(-82.0, -122.0, -198.0),
        Group::Vinyl => row(-67.0, NONE, -216.0),
        Group::Alkynyl => row(-56.0, NONE, -218.0),
        Group::Aryl => row(-64.0, -111.0, -206.0),
        Group::Cyano => row(-53.0, -120.0, -251.0),
        Group::Acyl => row(-75.0, NONE, -226.0),
        Group::Carboxyl => row(-75.5, -127.0, -229.0),
        Group::Fluorocarbonyl => row(-76.0, NONE, NONE),
        Group::F => row(-63.0, NONE, NONE),
        Group::Cl => row(-29.0, NONE, NONE),
        Group::Br => row(-18.0, NONE, NONE),
        Group::I => row(-5.0, NONE, NONE),
        Group::Oxy => row(-58.0, -88.0, NONE),
        Group::Amino => row(-55.0, -96.0, NONE),
        Group::Thio => row(-39.0, -121.0, NONE),
        Group::Sulfonyl => row(-79.0, NONE, NONE),
        Group::Phosphorus => row(-73.0, -126.0, NONE),
    }
}

/// Share of one substituent in the ¹⁹F shift of CF₂R₂, CHFR₂ and CFR₃, from the
/// compounds with equal substituents. Others are placed relative to methyl
/// with the closest column of [`fluoromethyl`].
fn fluoroalkyl_share(group: Group, column: usize) -> f64 {
    const METHYL: [f64; 3] = [-42.5, -82.5, -43.7];
    let known = match (group, column) {
        (Group::Methyl, _) => Some(METHYL[column]),
        (Group::Alkyl, _) => Some([-46.0, -91.5, -52.0][column]),
        (Group::Aryl, _) => Some([-44.5, -83.5, -42.3][column]),
        (Group::Cl, _) => Some([-3.5, -40.5, 0.0][column]),
        (Group::Br, 0) => Some(3.5),
        (Group::Br, 2) => Some(2.5),
        (Group::Trifluoromethyl, 0) => Some(-66.0),
        (Group::Trifluoromethyl | Group::Perfluoroalkyl, 2) => Some(-63.0),
        (Group::Perfluoroalkyl, 0) => Some(-62.0),
        (Group::Fluoroalkyl, _) => Some([-62.0, -106.0, -63.0][column]),
        _ => None,
    };
    known.unwrap_or_else(|| {
        let order = if column == 0 { [1, 0, 2] } else { [2, 1, 0] };
        let row = fluoromethyl(group);
        let methyl = fluoromethyl(Group::Methyl);
        let offset = order
            .into_iter()
            .find_map(|k| Some(row[k]? - methyl[k]?))
            .unwrap_or(0.0);
        METHYL[column] + offset
    })
}

/// ¹⁹F increments of a fluoroalkene: substituent cis, trans and geminal to F.
///
/// The book prints this table and its interaction terms with the opposite
/// sign: as printed, vinyl fluoride would be at −146 ppm (measured −114) and
/// the =CF– of hexafluoropropene at −80 (measured −191).
fn fluoroalkene(group: Group) -> [f64; 3] {
    match group {
        Group::H => [7.4, 31.3, -49.9],
        Group::Trifluoromethyl => [25.3, 40.7, -54.3],
        Group::Perfluoroalkyl | Group::Fluoroalkyl => [25.3, 40.7, -54.3],
        Group::Vinyl => [23.8, 38.9, -46.2],
        Group::Aryl => [15.7, 35.1, -38.7],
        Group::F => [0.0, 0.0, 0.0],
        Group::Cl => [16.5, 29.4, -9.5],
        Group::Br => [17.7, 40.0, -9.5],
        Group::I => [21.3, 46.3, -17.4],
        Group::Oxy => [77.5, 77.5, -84.2],
        Group::Acyl | Group::Carboxyl | Group::Fluorocarbonyl => [46.5, 56.8, -54.1],
        Group::Thio => [25.1, 43.7, -16.6],
        _ => [6.0, 43.0, -9.5],
    }
}

/// Interaction terms of [`fluoroalkene`]: (cis, trans), (cis, gem), (trans, gem).
fn fluoroalkene_interaction(cis: Group, trans: Group, gem: Group) -> f64 {
    use Group::{Aryl, Methyl, Oxy, Trifluoromethyl as Cf3, H};
    let cis_trans = match (cis, trans) {
        (H, H) => 26.6,
        (H, Cf3) => 21.3,
        (H, Oxy) => 47.0,
        (H, Aryl) => 4.8,
        (Cf3, H) => 7.5,
        (Cf3, Cf3) => 5.9,
        (Cf3, Methyl) => -17.0,
        (Cf3, Aryl) => 15.6,
        (Oxy, H) => 5.1,
        (Aryl, Cf3) => 23.2,
        _ => 0.0,
    };
    let cis_gem = match (cis, gem) {
        (H, Methyl) => -11.4,
        (Cf3, H) => 10.6,
        (Cf3, Cf3) => 5.3,
        (Methyl, H) => 12.2,
        (Methyl, Cf3) => 13.8,
        (Methyl, Aryl) => 19.5,
        _ => 0.0,
    };
    let trans_gem = match (trans, gem) {
        (H, H) => -2.8,
        (H, Aryl) => -5.2,
        (Cf3, H) => -12.5,
        (Cf3, Cf3) => 4.7,
        (Cf3, Aryl) => 23.4,
        (Methyl, Cf3) => 8.9,
        (Methyl, Aryl) => 19.5,
        (Aryl, H) => -20.1,
        _ => 0.0,
    };
    cis_trans + cis_gem + trans_gem
}

/// ¹⁹F increments of a substituent ortho, meta and para to an aryl fluorine.
fn fluoroarene(sub: Sub, group: Group) -> [f64; 3] {
    match (sub, group) {
        (_, Group::Trifluoromethyl | Group::Perfluoroalkyl) => [0.4, 3.1, 5.8],
        (Sub::Alkyl, _) => [-3.9, -0.4, -3.6],
        (Sub::Vinyl | Sub::Aryl, _) => [-4.4, 0.7, -0.6],
        (Sub::Alkynyl, _) => [0.0, 0.7, 3.3],
        (Sub::F, _) => [-23.2, 2.0, -6.6],
        (Sub::Cl, _) => [-0.3, 3.5, -0.7],
        (Sub::Br, _) => [7.6, 3.5, 0.1],
        (Sub::I, _) => [19.9, 3.6, 1.4],
        (Sub::Hydroxyl, _) => [-23.5, 0.0, -13.3],
        (Sub::Alkoxy | Sub::Aryloxy, _) => [-18.9, -0.8, -9.0],
        (Sub::Acyloxy, _) => [-18.9, 0.0, -3.7],
        (Sub::Amino, _) => [-22.9, -1.3, -17.4],
        (Sub::Amido, _) => [-11.4, 0.5, -7.6],
        (Sub::Nitro, _) => [-5.6, 3.8, 9.6],
        (Sub::Cyano, _) => [6.9, 4.1, 10.1],
        (Sub::Thio | Sub::Acylthio, _) => [6.5, 1.2, -4.5],
        (Sub::Sulfonyl | Sub::Sulfinyl, _) => [7.5, 5.0, 11.5],
        (Sub::Formyl, _) => [-7.4, 2.1, 10.3],
        (Sub::Acyl, _) => [2.5, 1.8, 7.6],
        (Sub::Carboxyl, _) => [2.3, 1.1, 6.5],
        (Sub::Ester, _) => [3.3, 3.8, 7.1],
        (Sub::Carbamoyl, _) => [0.5, -0.8, 3.4],
        (Sub::ChloroCarbonyl, _) => [3.4, 3.5, 12.9],
        (Sub::Silyl, _) => [13.8, 0.3, 1.6],
        _ => [0.0; 3],
    }
}

/// Shift of a mixed compound `ERₐXᵦYᵧ` as the mean, weighted by the counts, of
/// the entries for that number of heteroatoms. `rows` maps an element to its
/// shifts with 1, 2, … such atoms.
fn weighted_row(atoms: &[u8], rows: impl Fn(u8) -> [f64; 4]) -> f64 {
    let count = atoms.len();
    atoms.iter().map(|&z| rows(z)[count - 1]).sum::<f64>() / count as f64
}

impl Additivity<'_> {
    /// Heavy atoms bonded to `at`, other than `from`.
    fn branches(&self, from: NodeIndex, at: NodeIndex) -> usize {
        self.heavy_neighbors(at).filter(|&n| n != from).count()
    }

    /// Carbons β to `atom` through sp³ α carbons.
    fn beta_carbons(&self, atom: NodeIndex) -> usize {
        self.heavy_neighbors(atom)
            .filter(|&n| self.sub(atom, n) == Sub::Alkyl)
            .map(|n| self.branches(atom, n))
            .sum()
    }

    fn count_element(&self, atom: NodeIndex, element: u8) -> usize {
        self.mol
            .graph
            .neighbors(atom)
            .filter(|&n| self.element(n) == element)
            .count()
    }

    /// Terminal oxygen of a P=O, S=O or N→O group, in either drawing.
    fn is_oxo(&self, center: NodeIndex, at: NodeIndex) -> bool {
        let double = self
            .mol
            .graph
            .find_edge(center, at)
            .is_some_and(|e| self.mol.graph[e].order == BondOrder::Double);
        self.element(at) == 8
            && self.heavy_degree(at) == 1
            && self.hydrogens(at) == 0
            && (double
                || (self.mol.graph[at].formal_charge < 0
                    && self.mol.graph[center].formal_charge > 0))
    }

    fn group(&self, from: NodeIndex, at: NodeIndex) -> Group {
        match self.element(at) {
            1 => return Group::H,
            7 => return Group::Amino,
            15 => return Group::Phosphorus,
            _ => {}
        }
        match self.sub(from, at) {
            Sub::Alkyl => {
                let hetero = |z| self.count_element(at, z);
                if hetero(9) >= 3 {
                    Group::Trifluoromethyl
                } else if hetero(9) >= 1 && self.hydrogens(at) == 0 {
                    Group::Perfluoroalkyl
                } else if hetero(9) >= 1 {
                    Group::Fluoroalkyl
                } else if hetero(17) >= 3 {
                    Group::Trichloromethyl
                } else if hetero(8) >= 1 {
                    Group::OxyMethyl
                } else if hetero(7) >= 1 {
                    Group::AminoMethyl
                } else if self.branches(from, at) == 0 {
                    Group::Methyl
                } else {
                    Group::Alkyl
                }
            }
            Sub::Vinyl => Group::Vinyl,
            Sub::Alkynyl => Group::Alkynyl,
            Sub::Aryl => Group::Aryl,
            Sub::Cyano => Group::Cyano,
            Sub::Formyl | Sub::Acyl => Group::Acyl,
            Sub::Carboxyl | Sub::Ester | Sub::Carbamoyl => Group::Carboxyl,
            Sub::ChloroCarbonyl => Group::Fluorocarbonyl,
            Sub::F => Group::F,
            Sub::Cl => Group::Cl,
            Sub::Br => Group::Br,
            Sub::I => Group::I,
            Sub::Hydroxyl | Sub::Alkoxy | Sub::Aryloxy | Sub::Acyloxy => Group::Oxy,
            Sub::Sulfonyl | Sub::Sulfinyl => Group::Sulfonyl,
            // CF₃–SF₅ is at −62, far from the −39 of CF₃–S–R; this row is the closest.
            Sub::Thio if self.count_element(at, 9) >= 4 => Group::OxyMethyl,
            Sub::Thio | Sub::Acylthio => Group::Thio,
            _ => Group::Alkyl,
        }
    }

    // ─── ¹⁹F ────────────────────────────────────────────────────────────────

    /// ¹⁹F shift relative to CFCl₃.
    pub(super) fn fluorine(&self, f: NodeIndex) -> Prediction {
        let Some(parent) = self.mol.graph.neighbors(f).next() else {
            return prediction(-125.3, "isolated_F", 0.30);
        };
        let fluorines = self.count_element(parent, 9);
        match self.element(parent) {
            1 => prediction(-204.0, "hydrogen_fluoride", 0.60),
            5 if self.mol.graph.neighbors(parent).count() == 4 => {
                prediction(-151.0, "fluoroborate", 0.65)
            }
            5 => prediction(-131.0, "fluoroborane", 0.50),
            6 if self.is_aromatic(parent) => {
                prediction(self.aryl_fluoride(f, parent), "aryl_C-F", 0.80)
            }
            6 if self.is_carbonyl(parent) => {
                let other = self
                    .mol
                    .graph
                    .neighbors(parent)
                    .find(|&n| n != f && self.bonded(parent, BondOrder::Double) != [n]);
                let shift = match other.map(|n| (self.group(parent, n), self.branches(parent, n))) {
                    Some((Group::H, _)) => 41.0,
                    Some((Group::Aryl, _)) => 17.0,
                    Some((Group::F, _)) => -23.0,
                    Some((Group::Vinyl, _)) => 24.0,
                    Some((Group::Trifluoromethyl, _)) => 15.0,
                    Some((Group::Perfluoroalkyl, _)) => 26.0,
                    Some((Group::Amino, _)) => -16.0,
                    Some((Group::Oxy, _)) => -12.0,
                    Some((Group::Thio, _)) => 47.0,
                    // Acetyl +49, pivaloyl +22.
                    Some((_, branches)) => 49.0 - 9.0 * branches.min(3) as f64,
                    None => 41.0,
                };
                prediction(shift, "acyl_fluoride", 0.70)
            }
            6 if !self.bonded(parent, BondOrder::Triple).is_empty() => {
                // Alkyl–C≡C–F is close to −200, F–C≡C–F and H–C≡C–F near −260.
                let far = self.bonded(parent, BondOrder::Triple)[0];
                let carbon = self
                    .heavy_neighbors(far)
                    .any(|n| n != parent && self.element(n) == 6);
                prediction(if carbon { -200.0 } else { -262.0 }, "alkynyl_C-F", 0.45)
            }
            6 if !self.bonded(parent, BondOrder::Double).is_empty() => {
                prediction(self.vinyl_fluoride(f, parent), "vinyl_C-F", 0.60)
            }
            6 => {
                let shift = self.alkyl_fluoride(parent, fluorines);
                let label = match fluorines {
                    3 | 4 => "sp3_CF3",
                    2 => "sp3_CF2",
                    _ => "sp3_CHF",
                };
                prediction(shift, label, 0.75)
            }
            7 => {
                let imino = !self.bonded(parent, BondOrder::Double).is_empty();
                let near_fluorine = self
                    .heavy_neighbors(parent)
                    .any(|n| self.count_element(n, 9) > 0);
                let shift = match fluorines {
                    3 => 147.0,
                    _ if imino => 114.0,
                    2 => 18.0,
                    _ if self.mol.graph[parent].formal_charge > 0 => 48.0,
                    _ if near_fluorine => -112.0,
                    _ => -40.0,
                };
                prediction(shift, "nitrogen_fluoride", 0.45)
            }
            9 => prediction(422.9, "difluorine", 0.60),
            14 => prediction(-160.0, "fluorosilane", 0.55),
            15 => {
                let oxo = self.heavy_neighbors(parent).any(|n| self.is_oxo(parent, n));
                let carbons = self.count_element(parent, 6);
                let shift = match self.mol.graph.neighbors(parent).count() {
                    3 if carbons > 0 => -219.0,
                    3 => -34.0,
                    4 if oxo && carbons == 0 => -87.0,
                    4 => -65.0,
                    _ => -71.0,
                };
                prediction(shift, "phosphorus_fluoride", 0.55)
            }
            16 => {
                let oxo = self.bonded(parent, BondOrder::Double).len();
                let shift = match (oxo, fluorines) {
                    (2, 2) => 33.0,
                    (2, _) => 65.0,
                    (1, _) => 75.0,
                    (_, 5 | 6) => 57.0,
                    // SF₄ itself, against the trans-SF₄ of R–SF₄–R.
                    (_, 4) if self.heavy_degree(parent) == 4 => 63.0,
                    (_, 4) => 25.0,
                    // Sulfenyl fluorides R–S–F.
                    (_, 1) if self.heavy_degree(parent) == 2 => -350.0,
                    (_, 2) => -167.0,
                    _ => 50.0,
                };
                prediction(shift, "sulfur_fluoride", 0.50)
            }
            17 | 35 | 53 | 54 => {
                let shift = match (self.element(parent), fluorines) {
                    (17, 1) => -448.0,
                    (17, 3) => 36.0,
                    (17, _) => 280.0,
                    (35, 3) => -23.0,
                    (35, _) => 162.0,
                    (53, 7) => 170.0,
                    (53, 5) => 20.0,
                    (54, 2) => -184.0,
                    (54, 4) => -16.0,
                    (54, _) => 118.0,
                    _ => -160.0,
                };
                prediction(shift, "halogen_fluoride", 0.50)
            }
            _ => prediction(-100.0, "other_X-F", 0.25),
        }
    }

    fn alkyl_fluoride(&self, carbon: NodeIndex, fluorines: usize) -> f64 {
        let hydrogens = self.hydrogens(carbon);
        let groups: Vec<Group> = self
            .heavy_neighbors(carbon)
            .filter(|&n| self.element(n) != 9)
            .map(|n| self.group(carbon, n))
            .collect();
        let shared = |column| {
            groups
                .iter()
                .map(|&g| fluoroalkyl_share(g, column))
                .sum::<f64>()
        };
        // One substituent: the table, or methyl plus the offset in CF₃–R.
        let single = |column: usize| {
            let row = fluoromethyl(groups.first().copied().unwrap_or(Group::H));
            let methyl = fluoromethyl(Group::Methyl);
            row[column]
                .or_else(|| Some(methyl[column]? + row[0]? - methyl[0]?))
                .unwrap_or(-120.0)
        };
        match (fluorines, hydrogens) {
            (4, _) => -62.5,
            (3, _) => single(0),
            (2, 0) => shared(0),
            (2, _) => single(1),
            (_, 0) => shared(2),
            (_, 1) => shared(1),
            _ => single(2),
        }
    }

    fn vinyl_fluoride(&self, f: NodeIndex, carbon: NodeIndex) -> f64 {
        let far = self.bonded(carbon, BondOrder::Double)[0];
        let own = self
            .mol
            .graph
            .neighbors(carbon)
            .find(|&n| n != f && n != far);
        let gem = own.map_or(Group::H, |n| self.group(carbon, n));
        let ends: Vec<NodeIndex> = self
            .mol
            .graph
            .neighbors(far)
            .filter(|&n| n != carbon)
            .collect();
        let [a, b] = ends[..] else {
            return -100.0;
        };
        let groups = (self.group(far, a), self.group(far, b));
        // Perfluorovinyl ethers: −116, −123 (=CF₂) and −134 (=CF–O). The
        // oxygen increments below come from fluoroalkenes without it.
        match (gem, groups) {
            (Group::Oxy, (Group::F, Group::F)) => return -134.0,
            (Group::F, (Group::Oxy, _) | (_, Group::Oxy)) => return -120.0,
            _ => {}
        }
        let one = |cis: Group, trans: Group| {
            -133.9
                + fluoroalkene(cis)[0]
                + fluoroalkene(trans)[1]
                + fluoroalkene(gem)[2]
                + fluoroalkene_interaction(cis, trans, gem)
        };
        match self.cis(f, carbon, far, a) {
            Some(true) => one(groups.0, groups.1),
            Some(false) => one(groups.1, groups.0),
            None => 0.5 * (one(groups.0, groups.1) + one(groups.1, groups.0)),
        }
    }

    fn aryl_fluoride(&self, f: NodeIndex, carbon: NodeIndex) -> f64 {
        let Some(ring) = self.aromatic_ring(carbon) else {
            return -113.9;
        };
        let positions = Self::ring_positions(ring, carbon);
        if ring.len() == 5 {
            // 2- and 3-fluorothiophene: −134 and −131.
            return -133.0;
        }
        let mut nitrogens: Vec<usize> = positions
            .iter()
            .filter(|(a, _)| self.element(*a) == 7)
            .map(|&(_, d)| d)
            .collect();
        nitrogens.sort_unstable();
        // Parent azines. The book prints these with the opposite sign and
        // without saying that they add to the fluorobenzene value.
        let azine = match nitrogens[..] {
            [] => 0.0,
            [1] => 47.8,
            [2] => 3.0,
            [3] => 18.3,
            [1, 2] => 45.7,
            [2, 3] => 3.5,
            [1, 1] => 67.7,
            [1, 3] => 52.1,
            [2, 2] => 18.7,
            [1, 1, 3] => 74.6,
            _ => 41.8,
        };
        let substituents: f64 = positions
            .iter()
            .filter(|&&(_, d)| d > 0)
            .flat_map(|&(at, d)| {
                self.heavy_neighbors(at)
                    .filter(|n| *n != f && !ring.contains(&n.index()))
                    .map(move |n| fluoroarene(self.sub(at, n), self.group(at, n))[d - 1])
            })
            .sum();
        -113.9 + azine + substituents
    }

    // ─── ³¹P ────────────────────────────────────────────────────────────────

    /// ³¹P shift relative to 85 % H₃PO₄.
    pub(super) fn phosphorus(&self, p: NodeIndex) -> Prediction {
        let neighbors: Vec<NodeIndex> = self.mol.graph.neighbors(p).collect();
        let hydrogens = self.hydrogens(p);
        let oxo = self.heavy_neighbors(p).find(|&n| self.is_oxo(p, n));
        let thioxo = self
            .bonded(p, BondOrder::Double)
            .into_iter()
            .find(|&n| matches!(self.element(n), 16 | 34));
        let terminal = oxo.or(thioxo);
        let single: Vec<NodeIndex> = neighbors
            .iter()
            .copied()
            .filter(|&n| Some(n) != terminal && self.element(n) != 1)
            .collect();
        let hetero: Vec<u8> = single
            .iter()
            .map(|&n| self.element(n))
            .filter(|&z| z != 6)
            .collect();
        let kind = |kind: Sub| single.iter().filter(|&&n| self.sub(p, n) == kind).count() as f64;
        let aryls = kind(Sub::Aryl);
        let beta = self.beta_carbons(p) as f64;
        let ylidic = self
            .bonded(p, BondOrder::Double)
            .into_iter()
            .find(|&n| matches!(self.element(n), 6 | 7));

        match (neighbors.len(), terminal) {
            (0, _) => prediction(0.0, "other_P", 0.20),
            (1, None) => {
                // Phosphaalkynes: tBuC≡P −69, aryl ones close to 0.
                let aryl = self
                    .bonded(p, BondOrder::Triple)
                    .into_iter()
                    .any(|c| self.heavy_neighbors(c).any(|n| self.is_aromatic(n)));
                prediction(if aryl { 0.0 } else { -65.0 }, "phosphaalkyne_P", 0.40)
            }
            (2, None) if self.is_aromatic(p) => {
                // Phosphinine 211; a nitrogen neighbour adds, as in the azaphospholes.
                let nitrogens = self.count_element(p, 7) as f64;
                let five = self.aromatic_ring(p).is_some_and(|r| r.len() == 5);
                let base = if five { 110.0 } else { 205.0 };
                prediction(base + 80.0 * nitrogens, "aromatic_P", 0.40)
            }
            (2, None) if !self.bonded(p, BondOrder::Double).is_empty() => {
                let partner = self.bonded(p, BondOrder::Double)[0];
                let shift = match self.element(partner) {
                    15 => 500.0,
                    7 => 280.0,
                    6 if self.bonded(partner, BondOrder::Double).len() == 2 => -200.0,
                    // Amino and alkoxy groups on carbon invert the polarity.
                    6 if self
                        .heavy_neighbors(partner)
                        .any(|n| n != p && matches!(self.element(n), 7 | 8)) =>
                    {
                        100.0
                    }
                    _ => 240.0,
                };
                prediction(shift, "phosphaalkene_P", 0.35)
            }
            (3, None)
                if self
                    .bonded(p, BondOrder::Double)
                    .iter()
                    .filter(|&&n| matches!(self.element(n), 6 | 7))
                    .count()
                    == 2 =>
            {
                prediction(130.0, "metaphosphonate_P", 0.30)
            }
            (3, None) if self.is_aromatic(p) => {
                // 1-Methyl- and 1-phenylphosphole: −9 and +8.
                prediction(-9.0 + 17.0 * aryls.min(1.0), "phosphole_P", 0.45)
            }
            (3, None) if self.mol.graph[p].formal_charge == 0 && ylidic.is_none() => {
                let trivalent = |z| match z {
                    9 => [185.0, 244.0, 97.0, 97.0],
                    17 => [92.0, 192.0, 220.0, 220.0],
                    35 => [88.0, 184.0, 227.0, 227.0],
                    53 => [60.0, 131.0, 178.0, 178.0],
                    8 => [91.0, 183.0, 140.0, 140.0],
                    7 => [39.0, 86.0, 123.0, 123.0],
                    16 => [40.0, 85.0, 125.0, 125.0],
                    14 => [-110.0, -170.0, -250.0, -250.0],
                    _ => [-30.0, -30.0, -30.0, -30.0],
                };
                if hetero.is_empty() {
                    // Branching at Cα deshields by ~14 ppm, a γ carbon shields
                    // by ~4; both effects grow with the P–H bonds.
                    let gamma: usize = single
                        .iter()
                        .flat_map(|&a| self.heavy_neighbors(a).filter(move |&b| b != p))
                        .filter(|&b| !self.is_aromatic(b))
                        .map(|b| self.heavy_degree(b) - 1)
                        .sum();
                    let base = [-63.0, -99.0, -164.0, -235.0][hydrogens.min(3)];
                    let scale = 1.0 + 0.8 * hydrogens as f64;
                    let ortho = single
                        .iter()
                        .filter(|&&a| self.is_aromatic(a))
                        .flat_map(|&a| self.heavy_neighbors(a))
                        .filter(|&b| b != p && self.heavy_degree(b) > 2)
                        .count() as f64;
                    // Trivinylphosphine −21, triethynyl- −91, tricyano- −136 and
                    // acyldiphenylphosphines near +13. An ortho group shields
                    // by ~8 and a phosphirane ring by ~180.
                    let shift = base + scale * (14.0 * beta + 18.0 * aryls) - 4.3 * gamma as f64
                        + 14.0 * kind(Sub::Vinyl)
                        - 9.0 * kind(Sub::Alkynyl)
                        - 24.0 * kind(Sub::Cyano)
                        + 40.0 * kind(Sub::Acyl)
                        - 8.0 * ortho
                        - if self.smallest_ring(p) == Some(3) {
                            180.0
                        } else {
                            0.0
                        };
                    let label = match (hydrogens, aryls as usize) {
                        (0, 0) => "trialkylphosphine",
                        (0, _) => "arylphosphine",
                        _ => "phosphine_P-H",
                    };
                    return prediction(shift, label, 0.70);
                }
                // Phenyl for methyl: Ph₂POMe, Ph₂PNMe₂ and PhP(NMe₂)₂ move down
                // field; PhPCl₂ (160), PhPF₂ (207) and PhP(OMe)₂ (159) up.
                let electronegative = hetero.iter().all(|z| matches!(z, 8 | 9 | 17 | 35 | 53));
                let (per_beta, per_aryl) = match (electronegative, hetero.len()) {
                    (true, 1) if hetero[0] != 8 => (9.0, -6.0),
                    (true, 1) => (9.0, 12.0),
                    (true, _) => (3.0, -28.0),
                    (false, _) => (4.0, 13.0),
                };
                // Silyl phosphines with P–H: H₂P–SiH₃ −270 region.
                let per_hydrogen = if hetero.contains(&14) { 55.0 } else { 12.0 };
                let shift = weighted_row(&hetero, trivalent) + per_beta * beta + per_aryl * aryls
                    - per_hydrogen * hydrogens as f64;
                let label = match (hetero.contains(&8), hetero.contains(&7)) {
                    (true, _) => "phosphite",
                    (false, true) => "phosphoramide",
                    _ => "halophosphine",
                };
                prediction(shift, label, 0.65)
            }
            (4, Some(terminal)) => {
                let sulfide = self.element(terminal) != 8;
                let selenide = self.element(terminal) == 34;
                let row = |z| match (sulfide, z) {
                    (false, 9) => [66.0, 27.0, -36.0, -36.0],
                    (false, 17) => [65.0, 44.0, 2.0, 2.0],
                    (false, 35) => [51.0, 9.0, -103.0, -103.0],
                    (false, 7) => [38.0, 31.0, 24.0, 24.0],
                    (false, 16) => [47.0, 55.0, 62.0, 62.0],
                    (false, _) => [52.0, 32.0, 0.0, 0.0],
                    (true, 9) => [105.0, 111.0, 32.0, 32.0],
                    (true, 17) => [87.0, 81.0, 29.0, 29.0],
                    (true, 35) => [63.0, -10.0, -112.0, -112.0],
                    (true, 53) => [0.0, -150.0, -400.0, -400.0],
                    (true, 7) => [65.0, 72.0, 78.0, 78.0],
                    (true, 16) => [70.0, 78.0, 93.0, 93.0],
                    (true, _) => [95.0, 100.0, 68.0, 68.0],
                };
                let base = if hetero.is_empty() {
                    if sulfide {
                        59.0
                    } else {
                        41.0
                    }
                } else {
                    weighted_row(&hetero, row)
                };
                let few = hetero.len().min(2);
                let halide = hetero.iter().any(|z| matches!(z, 9 | 17 | 35 | 53));
                // Ethyl, isopropyl and tert-butyl phosphonates sit 3, 6 and 9
                // above methyl; the phosphonic dichlorides move three times more.
                let per_beta = [2.4, 6.0, if halide { 11.0 } else { 3.0 }][few];
                let alkyl: f64 = single
                    .iter()
                    .filter(|&&a| self.sub(p, a) == Sub::Alkyl)
                    .map(|&a| {
                        let (mut carbons, mut polar) = (0usize, 0.0);
                        for b in self.heavy_neighbors(a).filter(|&b| b != p) {
                            match (self.element(b), self.sub(a, b)) {
                                (6, Sub::Alkyl) => carbons += 1,
                                (6, Sub::Aryl | Sub::Vinyl) => polar -= 4.0,
                                (6, _) => polar -= 9.0,
                                (9, _) => polar -= 11.0,
                                (17 | 35 | 53, _) => polar -= 9.0,
                                (15, _) => polar -= 10.0,
                                (7 | 8 | 16, _) => polar -= 6.0,
                                _ => {}
                            }
                        }
                        per_beta * carbons.min(3) as f64 + polar
                    })
                    .sum();
                // Against methyl: vinyl 17, acyl −3, alkynyl −7 and cyano −23
                // in the dialkyl phosphonates (methyl 31).
                let unsaturated = -13.0 * kind(Sub::Vinyl)
                    - 33.0 * (kind(Sub::Acyl) + kind(Sub::Ester) + kind(Sub::Carbamoyl))
                    - 37.0 * kind(Sub::Alkynyl)
                    - 54.0 * kind(Sub::Cyano);
                let aryl = [-5.0, -10.0, -11.0][few] * aryls + unsaturated
                    - if selenide && hetero.is_empty() {
                        12.0
                    } else {
                        0.0
                    };
                // P–OH on carbon-bound phosphorus, P–O–C branching, P–O–aryl
                // and P–O–P.
                let ester: f64 = single
                    .iter()
                    .filter(|&&n| self.element(n) == 8)
                    .map(|&o| match self.heavy_neighbors(o).find(|&n| n != p) {
                        None if hetero.len() == 1 => -21.0,
                        None => 0.0,
                        Some(n) if self.element(n) == 15 => -10.0,
                        Some(n) if self.element(n) != 6 => 0.0,
                        Some(n) if self.is_aromatic(n) => -6.0,
                        Some(n) => [0.0, -0.4, -4.3, -4.4][self.branches(o, n).min(3)],
                    })
                    .sum();
                let shift = base + alkyl + aryl + ester - 21.0 * hydrogens as f64;
                let label = match (sulfide, hetero.len()) {
                    (true, _) => "thiophosphoryl_P=S",
                    (false, 3) if hetero.iter().all(|&z| z == 8) => "phosphate_P=O",
                    (false, _) => "phosphonate_P=O",
                };
                prediction(shift, label, 0.70)
            }
            (4, None) => match ylidic.map(|n| self.element(n)) {
                // Means of the substituents: Ph₃P=CR₂ 20, (RO)₃P=C 50, (R₂N)₃P=C 70.
                Some(6) => {
                    let share = |z: u8| match z {
                        6 => 20.0,
                        7 => 68.0,
                        8 => 50.0,
                        17 => 110.0,
                        _ => 30.0,
                    };
                    let sum: f64 = single
                        .iter()
                        .filter(|&&a| Some(a) != ylidic)
                        .map(|&a| share(self.element(a)))
                        .sum();
                    prediction(sum / 3.0, "phosphorus_ylide", 0.50)
                }
                Some(_) => {
                    // Cyclotriphosphazenes: Cl₂ 20, (OPh)₂ 9, F₂ 14, Ph₂ 15,
                    // (NMe₂)₂ 25. Open-chain Ph₃P=NR 3–20, R₃P=NR ~30.
                    let substituents: Vec<f64> = single
                        .iter()
                        .filter(|&&a| Some(a) != ylidic)
                        .map(|&a| match self.element(a) {
                            6 if self.is_aromatic(a) => 10.0,
                            6 => 30.0,
                            7 => 22.0,
                            8 => 0.0,
                            17 => 8.0,
                            _ => 10.0,
                        })
                        .collect();
                    let mean = substituents.iter().sum::<f64>() / substituents.len().max(1) as f64;
                    prediction(mean, "iminophosphorane", 0.45)
                }
                None => {
                    let chlorines = self.count_element(p, 17);
                    let shift = match (hydrogens, chlorines, hetero.len()) {
                        (4, _, _) => -105.0,
                        (_, 4, _) => 86.0,
                        (_, _, 0) => 25.0 + 4.0 * beta - 0.5 * aryls,
                        (_, _, 4) => 5.0,
                        _ if hetero.contains(&8) => 62.0,
                        _ => 42.0,
                    };
                    prediction(shift, "phosphonium", 0.60)
                }
            },
            (5, _) => {
                // PF₅ and PCl₅ −80, P(OMe)₅ −70, Ph₃P(OR)₂ −55, Ph₅P −89. Each
                // five-membered ring at phosphorus deshields by ~18.
                let shift = if hetero.is_empty() && hydrogens == 0 {
                    -89.0
                } else {
                    let share = |z: u8| match z {
                        6 => -8.0,
                        7 => -12.0,
                        8 => -14.0,
                        9 | 17 => -16.0,
                        16 => -4.0,
                        _ => -12.0,
                    };
                    let rings = self
                        .rings
                        .iter()
                        .filter(|ring| ring.len() == 5 && ring.contains(&p.index()))
                        .count() as f64;
                    neighbors
                        .iter()
                        .map(|&a| share(self.element(a)))
                        .sum::<f64>()
                        + 18.0 * rings
                };
                prediction(shift, "phosphorane_P5", 0.45)
            }
            (6, _) if self.count_element(p, 17) == 6 => {
                prediction(-299.0, "hexacoordinate_P", 0.60)
            }
            (6, _) => {
                // PF₆⁻ −145, tris(catecholato)phosphate −82.
                let mean = neighbors
                    .iter()
                    .map(|&a| match self.element(a) {
                        9 => -145.0,
                        17 => -299.0,
                        8 => -84.0,
                        _ => -100.0,
                    })
                    .sum::<f64>()
                    / 6.0;
                prediction(mean, "hexacoordinate_P", 0.50)
            }
            _ => prediction(0.0, "other_P", 0.20),
        }
    }

    // ─── ¹⁵N ────────────────────────────────────────────────────────────────

    /// ¹⁵N shift relative to liquid NH₃.
    pub(super) fn nitrogen(&self, n: NodeIndex) -> Prediction {
        if self.is_aromatic(n) {
            return self.aromatic_nitrogen(n);
        }
        let heavy: Vec<NodeIndex> = self.heavy_neighbors(n).collect();
        let hydrogens = self.hydrogens(n);
        let charge = self.mol.graph[n].formal_charge;
        let oxygens = heavy.iter().filter(|&&a| self.is_oxo(n, a)).count();
        let double = self.bonded(n, BondOrder::Double);
        let has = |z: u8| heavy.iter().any(|&a| self.element(a) == z);
        let aryl = heavy.iter().any(|&a| self.is_aromatic(a));

        if oxygens >= 2 || (oxygens == 1 && charge > 0 && double.len() == 1 && heavy.len() == 3) {
            if oxygens < 2 {
                // N-oxide of an imine or azo group.
                return if double.iter().any(|&a| self.element(a) == 7) {
                    prediction(347.0, "azoxy_N", 0.50)
                } else {
                    prediction(290.0, "nitrone_N", 0.35)
                };
            }
            let shift = if has(7) {
                350.0
            } else if aryl {
                371.0
            } else {
                380.5
            };
            return prediction(shift, "nitro_N", 0.75);
        }
        if let Some(&partner) = self.bonded(n, BondOrder::Triple).first() {
            return if self.element(partner) == 7 {
                // Diazonium: the terminal nitrogen is the deshielded one.
                prediction(
                    if heavy.len() == 1 { 332.0 } else { 225.0 },
                    "diazonium_N",
                    0.50,
                )
            } else if heavy.len() > 1 || charge < 0 && self.element(partner) != 6 {
                prediction(190.0, "isonitrile_N", 0.55)
            } else {
                prediction(232.0, "nitrile_N", 0.65)
            };
        }
        if double.len() == 2 {
            // Central atom of azides and diazo compounds.
            let azide = double.iter().all(|&a| self.element(a) == 7);
            return prediction(
                if azide { 250.0 } else { 270.0 },
                "cumulated_N",
                if azide { 0.40 } else { 0.50 },
            );
        }
        if let Some(&partner) = double.first() {
            return self.doubly_bonded_nitrogen(n, partner, &heavy, aryl);
        }

        // Single bonds only.
        let beta = self.beta_carbons(n) as f64;
        let carbonyls: Vec<NodeIndex> = heavy
            .iter()
            .copied()
            .filter(|&a| self.is_carbonyl(a))
            .collect();
        if carbonyls.len() >= 2 {
            return prediction(175.0, "imide_N", 0.65);
        }
        if let Some(&acyl) = carbonyls.first() {
            let thio = self
                .doubly_bonded_chalcogen(acyl)
                .is_some_and(|x| self.element(x) == 16);
            let urea = self
                .heavy_neighbors(acyl)
                .any(|a| a != n && matches!(self.element(a), 7 | 8) && !self.is_oxo(acyl, a));
            let substituted = (heavy.len() - 1) as f64;
            let (base, label) = match (thio, urea) {
                (true, true) => (105.0, "thiourea_N"),
                (true, false) => (143.0, "thioamide_N"),
                (false, true) => (78.0, "urea_N"),
                (false, false) if heavy.len() >= 3 => (92.0, "amide_N"),
                (false, false) => (113.0, "amide_N"),
            };
            let aryls = heavy.iter().filter(|&&a| self.is_aromatic(a)).count() as f64;
            return prediction(
                base + 5.0 * substituted + 5.0 * beta + 15.0 * aryls,
                label,
                0.60,
            );
        }
        if heavy.iter().any(|&a| {
            self.element(a) == 7
                && self
                    .bonded(a, BondOrder::Double)
                    .iter()
                    .any(|&b| self.element(b) == 8)
        }) {
            let nitro = heavy.iter().any(|&a| {
                self.element(a) == 7
                    && self
                        .heavy_neighbors(a)
                        .filter(|&b| self.is_oxo(a, b))
                        .count()
                        == 2
            });
            return prediction(if nitro { 177.0 } else { 239.0 }, "nitramine_N", 0.55);
        }
        if heavy.iter().any(|&a| {
            self.element(a) == 7
                && self
                    .bonded(a, BondOrder::Double)
                    .iter()
                    .any(|&b| self.element(b) == 6)
        }) {
            return prediction(170.0, "hydrazone_N-N", 0.55);
        }
        if heavy.iter().any(|&a| self.sub(n, a) == Sub::Sulfonyl) {
            return prediction(100.0, "sulfonamide_N", 0.40);
        }
        // Amidine and guanidine NR₂.
        if heavy.iter().any(|&a| {
            self.element(a) == 6
                && self
                    .bonded(a, BondOrder::Double)
                    .iter()
                    .any(|&b| self.element(b) == 7)
        }) {
            return prediction(60.0 + 5.0 * beta, "guanidine_N", 0.45);
        }
        if aryl {
            return prediction(60.0 + 5.0 * beta, "aryl_amine_N", 0.50);
        }
        // Ammonium and amine classes: the published ranges open at the methyl
        // compounds and close at the tert-butyl ones.
        if charge > 0 {
            let (base, step) = match heavy.len() {
                0 | 1 => (20.0, 13.0),
                2 => (25.0, 9.0),
                _ => (30.0, 6.0),
            };
            return prediction(base + step * beta, "ammonium_N", 0.50);
        }
        let neighbors_hetero = heavy.iter().any(|&a| self.element(a) != 6);
        let extra = if neighbors_hetero { 45.0 } else { 0.0 };
        let (base, step, limit, label) = match (hydrogens, heavy.len()) {
            (_, 0) => (0.0, 0.0, 3.0, "ammonia"),
            (_, 1) => (2.0, 19.0, 3.0, "primary_amine_N"),
            (_, 2) => (8.0, 18.0, 4.0, "secondary_amine_N"),
            _ => (15.0, 10.0, 6.0, "tertiary_amine_N"),
        };
        prediction(
            base + step * beta.min(limit) + extra,
            label,
            if neighbors_hetero { 0.35 } else { 0.60 },
        )
    }

    fn doubly_bonded_nitrogen(
        &self,
        n: NodeIndex,
        partner: NodeIndex,
        heavy: &[NodeIndex],
        aryl: bool,
    ) -> Prediction {
        let single = heavy.iter().copied().find(|&a| a != partner);
        let single_element = single.map_or(1, |a| self.element(a));
        match self.element(partner) {
            8 => match single_element {
                7 | 8 => prediction(550.0, "nitrosamine_N=O", 0.55),
                16 => prediction(800.0, "nitroso_N=O", 0.40),
                _ => prediction(925.0, "nitroso_N=O", 0.55),
            },
            7 => {
                // End nitrogens of an azide or diazo-like cumulated chain.
                if self.bonded(partner, BondOrder::Double).len() == 2 {
                    return if heavy.len() == 1 {
                        prediction(209.0, "azide_N", 0.40)
                    } else {
                        prediction(if aryl { 90.0 } else { 65.0 }, "azide_N", 0.40)
                    };
                }
                if self.mol.graph[partner].formal_charge > 0 {
                    return prediction(347.0, "azoxy_N", 0.50);
                }
                prediction(530.0, "azo_N", 0.60)
            }
            6 if self.bonded(partner, BondOrder::Double).len() == 2 => {
                prediction(45.0, "isocyanate_N", 0.40)
            }
            6 => {
                let amino_carbon = self
                    .heavy_neighbors(partner)
                    .filter(|&a| a != n && self.element(a) == 7)
                    .count();
                match (single_element, amino_carbon) {
                    (8, _) => prediction(385.0, "oxime_N", 0.65),
                    (7, _) => prediction(335.0, "hydrazone_N=C", 0.60),
                    (_, 2..) => prediction(190.0, "guanidine_N=C", 0.55),
                    (_, 1) => prediction(240.0, "amidine_N=C", 0.35),
                    _ if self.mol.graph[n].formal_charge > 0 => {
                        prediction(200.0, "iminium_N", 0.35)
                    }
                    _ => prediction(if aryl { 325.0 } else { 340.0 }, "imine_N=C", 0.60),
                }
            }
            16 => prediction(330.0, "sulfinylamine_N", 0.30),
            _ => prediction(100.0, "other_N", 0.25),
        }
    }

    fn aromatic_nitrogen(&self, n: NodeIndex) -> Prediction {
        // A neutral nitrogen with three bonds gives its pair to a five-membered
        // ring, also where a six-membered one is fused at it (indolizine).
        let rings: Vec<&[usize]> = self
            .rings
            .iter()
            .filter(|ring| {
                ring.contains(&n.index())
                    && ring.iter().all(|&a| self.is_aromatic(NodeIndex::new(a)))
            })
            .map(Vec::as_slice)
            .collect();
        let gives_pair =
            self.mol.graph[n].formal_charge == 0 && self.mol.graph.neighbors(n).count() == 3;
        let five = rings.iter().copied().find(|ring| ring.len() == 5);
        let Some(ring) = five.filter(|_| gives_pair).or(self.aromatic_ring(n)) else {
            return prediction(250.0, "aromatic_N", 0.30);
        };
        let positions = Self::ring_positions(ring, n);
        let donor = if ring.len() == 5 {
            self.donor(ring)
        } else {
            None
        };
        let acceptors = |distance: usize| {
            positions
                .iter()
                .filter(|&&(a, d)| d == distance && Some(a) != donor && self.element(a) == 7)
                .count() as f64
        };
        if ring.len() == 6 {
            if self.heavy_neighbors(n).any(|a| self.is_oxo(n, a)) {
                return prediction(296.5, "azine_N-oxide", 0.65);
            }
            if self.mol.graph[n].formal_charge > 0 {
                return prediction(205.0, "azinium_N", 0.40);
            }
            // Pyridine with the increments of the diazines and triazines.
            let shift = 311.8 + 89.0 * acceptors(1) - 15.0 * acceptors(2) + 14.0 * acceptors(3);
            return prediction(shift, "aromatic_N", 0.70);
        }
        if donor == Some(n) {
            // Pyrrole 148; an aza neighbour adds 52, one further away 11, and
            // a ring fused at this nitrogen 42.
            let bridge = if rings.len() > 1 { 42.0 } else { 0.0 };
            let shift = 148.0 + 52.0 * acceptors(1) + 11.0 * acceptors(2) + bridge;
            return prediction(shift, "pyrrole_N", 0.65);
        }
        let distance = positions
            .iter()
            .find(|&&(a, _)| Some(a) == donor)
            .map_or(1, |&(_, d)| d);
        let element = donor.map_or(7, |a| self.element(a));
        // Pyrazole/imidazole, isoxazole/oxazole and isothiazole/thiazole.
        let base = match (element, distance) {
            (8, 1) => 384.8,
            (8, _) => 256.8,
            (16 | 34, 1) => 299.0,
            (16 | 34, _) => 325.5,
            (_, 1) => 304.0,
            _ => 255.0,
        };
        prediction(base + 75.0 * acceptors(1), "azole_N", 0.65)
    }

    // ─── ¹⁷O ────────────────────────────────────────────────────────────────

    /// ¹⁷O shift relative to liquid water.
    pub(super) fn oxygen(&self, o: NodeIndex) -> Prediction {
        let heavy: Vec<NodeIndex> = self.heavy_neighbors(o).collect();
        if self.is_aromatic(o) {
            let azole = heavy.iter().any(|&a| self.element(a) == 7);
            // Furan 237, benzofuran ~200, dibenzofuran ~160.
            let fused = self
                .rings
                .iter()
                .filter(|r| r.len() == 6)
                .filter(|r| heavy.iter().any(|a| r.contains(&a.index())))
                .count() as f64;
            return prediction(
                if azole { 350.0 } else { 237.0 - 39.0 * fused },
                "aromatic_O",
                0.60,
            );
        }
        let Some(&parent) = heavy.first() else {
            return prediction(0.0, "water", 0.70);
        };
        if heavy.len() == 1 && self.hydrogens(o) == 0 {
            return self.terminal_oxygen(o, parent);
        }
        // Exchange between C=O and C–OH averages an acid to one line.
        if let Some(&acyl) = heavy.iter().find(|&&a| self.is_carbonyl(a)) {
            if heavy.len() == 1 {
                return prediction(253.0, "carboxylic_acid_O", 0.75);
            }
            let other = if heavy[0] == acyl { heavy[1] } else { heavy[0] };
            if self.is_carbonyl(other) {
                return prediction(270.0, "anhydride_O", 0.55);
            }
            let side = match self.sub(o, other) {
                Sub::Aryl | Sub::Vinyl => 199.0,
                _ => [138.0, 166.0, 194.0, 202.0][self.branches(o, other).min(3)],
            };
            let carbonate = self.count_element(acyl, 8) == 3;
            return prediction(side - if carbonate { 47.0 } else { 0.0 }, "ester_O", 0.70);
        }
        if let Some(&hetero) = heavy.iter().find(|&&a| self.element(a) != 6) {
            let hydroxyl = heavy.len() == 1;
            let (shift, confidence) = match self.element(hetero) {
                8 if hydroxyl => (209.0, 0.55),
                8 => (267.0, 0.55),
                15 => {
                    if self.heavy_neighbors(hetero).any(|a| self.is_oxo(hetero, a)) {
                        (20.0, 0.60)
                    } else {
                        (43.0, 0.60)
                    }
                }
                16 => (144.0, 0.45),
                7 => (150.0, 0.25),
                _ => (30.0, 0.25),
            };
            return prediction(shift, "heteroatom_O", confidence);
        }
        if heavy.len() == 1 {
            return match self.sub(o, parent) {
                Sub::Aryl | Sub::Vinyl => prediction(76.0, "phenol_O-H", 0.65),
                _ => {
                    let branches = self.branches(o, parent);
                    let fluorinated = self
                        .heavy_neighbors(parent)
                        .any(|a| self.group(parent, a) == Group::Trifluoromethyl);
                    let shift = [-36.0, 3.0, 40.0, 64.5][branches.min(3)]
                        - if fluorinated { 26.0 } else { 0.0 };
                    prediction(shift, "alcohol_O-H", 0.70)
                }
            };
        }
        let sides: f64 = heavy
            .iter()
            .map(|&a| match self.sub(o, a) {
                Sub::Aryl | Sub::Vinyl => 73.5,
                _ if self.count_element(a, 9) >= 2 => 37.0,
                _ => {
                    // OCH₂–C(F₃) and OCH₂–O are shielded by ~21 ppm.
                    let fluorinated = self
                        .heavy_neighbors(a)
                        .any(|b| self.group(a, b) == Group::Trifluoromethyl);
                    [-26.0, 7.0, 30.0, 43.0][self.branches(o, a).min(3)]
                        - if fluorinated { 21.0 } else { 0.0 }
                }
            })
            .sum();
        prediction(sides, "ether_R-O-R", 0.65)
    }

    fn terminal_oxygen(&self, o: NodeIndex, parent: NodeIndex) -> Prediction {
        let others: Vec<NodeIndex> = self.heavy_neighbors(parent).filter(|&a| a != o).collect();
        match self.element(parent) {
            7 => {
                let oxo = self
                    .heavy_neighbors(parent)
                    .filter(|&a| self.is_oxo(parent, a))
                    .count();
                let aryl = others.iter().any(|&a| self.is_aromatic(a));
                if self.is_aromatic(parent) {
                    prediction(349.0, "N-oxide_O", 0.55)
                } else if oxo >= 2 {
                    prediction(if aryl { 571.0 } else { 607.0 }, "nitro_O", 0.75)
                } else if others.iter().any(|&a| self.element(a) == 7) {
                    prediction(660.0, "nitrosamine_O", 0.50)
                } else if oxo == 1 && self.mol.graph[parent].formal_charge == 0 {
                    prediction(1500.0, "nitroso_O", 0.35)
                } else {
                    prediction(350.0, "N-oxide_O", 0.35)
                }
            }
            15 => prediction(72.5, "phosphoryl_O=P", 0.60),
            16 => {
                let double = self.bonded(parent, BondOrder::Double);
                if double.iter().any(|&a| self.element(a) == 7) && self.heavy_degree(parent) == 2 {
                    prediction(415.0, "sulfinylamine_O=S", 0.50)
                } else if double.iter().any(|&a| self.element(a) == 6) {
                    prediction(207.0, "sulfine_O=S", 0.40)
                } else if self.heavy_degree(parent) == 2 && double.len() == 2 {
                    prediction(513.0, "sulfur_dioxide_O", 0.60)
                } else if double.len() >= 2 {
                    prediction(150.0, "sulfonyl_O=S", 0.55)
                } else {
                    prediction(15.0, "sulfinyl_O=S", 0.65)
                }
            }
            6 => {
                if self.bonded(parent, BondOrder::Double).len() == 2 {
                    let isocyanate = others.iter().any(|&a| self.element(a) == 7);
                    return if isocyanate {
                        prediction(100.0, "isocyanate_O", 0.60)
                    } else {
                        prediction(65.0, "cumulated_O", 0.40)
                    };
                }
                let conjugated = others
                    .iter()
                    .any(|&a| matches!(self.sub(parent, a), Sub::Aryl | Sub::Vinyl));
                let relief = if conjugated { 1.0 } else { 0.0 };
                let count = |z| others.iter().filter(|&&a| self.element(a) == z).count();
                let acid = others
                    .iter()
                    .any(|&a| self.element(a) == 8 && self.heavy_degree(a) == 1);
                let anhydride = others.iter().any(|&a| {
                    self.element(a) == 8
                        && self
                            .heavy_neighbors(a)
                            .any(|b| b != parent && self.is_carbonyl(b))
                });
                match (count(8), count(7), count(17) + count(35) + count(53)) {
                    (_, 0, 1..) if count(8) == 0 => {
                        prediction(502.0 - 18.0 * relief, "acyl_halide_O=C", 0.65)
                    }
                    (0, 1, _) => {
                        let imide = others.iter().any(|&a| {
                            self.element(a) == 7
                                && self
                                    .heavy_neighbors(a)
                                    .filter(|&b| self.is_carbonyl(b))
                                    .count()
                                    > 1
                        });
                        prediction(if imide { 374.0 } else { 323.0 }, "amide_O=C", 0.65)
                    }
                    (0, 2.., _) => prediction(218.0, "urea_O=C", 0.55),
                    (1, 1.., _) => prediction(235.0, "carbamate_O=C", 0.35),
                    (1, 0, 0) if acid => prediction(253.0, "carboxylic_acid_O", 0.75),
                    (1, 0, 0) if anhydride => prediction(376.0, "anhydride_O=C", 0.55),
                    (1, 0, 0) => prediction(361.0, "ester_O=C", 0.70),
                    (1, 0, _) => prediction(348.0, "chloroformate_O=C", 0.60),
                    (2.., _, _) => prediction(238.0, "carbonate_O=C", 0.60),
                    _ if self.hydrogens(parent) > 0 => {
                        prediction(582.0 - 21.0 * relief, "aldehyde_O=C", 0.70)
                    }
                    _ => prediction(563.0 - 13.0 * relief, "carbonyl_O=C", 0.70),
                }
            }
            _ => prediction(100.0, "other_O", 0.20),
        }
    }

    // ─── ³³S ────────────────────────────────────────────────────────────────

    /// ³³S shift relative to aqueous (NH₄)₂SO₄.
    pub(super) fn sulfur(&self, s: NodeIndex) -> Prediction {
        let heavy: Vec<NodeIndex> = self.heavy_neighbors(s).collect();
        if self.is_aromatic(s) {
            return prediction(-119.0, "thiophene_S", 0.60);
        }
        let hydrogens = self.hydrogens(s);
        let oxo = heavy.iter().filter(|&&a| self.is_oxo(s, a)).count();
        let single: Vec<NodeIndex> = heavy
            .iter()
            .copied()
            .filter(|&a| !self.is_oxo(s, a))
            .collect();
        let count = |z| single.iter().filter(|&&a| self.element(a) == z).count();
        let conjugated = single
            .iter()
            .filter(|&&a| matches!(self.sub(s, a), Sub::Aryl | Sub::Vinyl))
            .count();
        let double = self.bonded(s, BondOrder::Double);
        match (oxo, single.len()) {
            (_, 6) => prediction(-177.0, "hexafluoride_S", 0.55),
            (0, 0) if hydrogens >= 2 => prediction(-503.0, "hydrogen_sulfide", 0.65),
            (2, 0) => prediction(375.0, "sulfur_dioxide", 0.60),
            (3, 0) => prediction(0.0, "sulfate_like_S", 0.25),
            (2, _) if count(6) == 2 => {
                let ring = if self.smallest_ring(s) == Some(5) {
                    38.0
                } else {
                    0.0
                };
                let beta = self.beta_carbons(s).min(2) as f64;
                prediction(
                    -11.0 + 10.0 * beta - 8.0 * conjugated as f64 + ring,
                    "sulfone_SO2",
                    0.65,
                )
            }
            (2, _) if count(8) == 2 => prediction(0.0, "sulfate_SO4", 0.65),
            (2, _) if count(17) > 0 => prediction(
                if count(17) == 2 { -46.0 } else { -30.0 },
                "sulfonyl_chloride",
                0.45,
            ),
            (2, _) if count(8) == 1 => {
                prediction(-5.0 - 4.0 * conjugated as f64, "sulfonate_SO3", 0.65)
            }
            (2, _) => prediction(-9.0 - 6.0 * conjugated as f64, "sulfonamide_SO2", 0.55),
            (3, _) => prediction(-5.0 - 4.0 * conjugated as f64, "sulfonate_SO3", 0.60),
            (1, _) if count(17) == 2 => prediction(224.0, "thionyl_S", 0.60),
            (1, _) if double.iter().any(|&a| self.element(a) == 7) => {
                prediction(261.0, "sulfinylamine_S", 0.50)
            }
            (1, _) => prediction(-101.0, "sulfoxide_SO", 0.40),
            (0, 1) if !double.is_empty() => {
                let partner = double[0];
                let cumulated = self.bonded(partner, BondOrder::Double).len() == 2;
                let near = self
                    .heavy_neighbors(partner)
                    .find(|&a| a != s)
                    .map_or(6, |a| self.element(a));
                match (self.element(partner), cumulated, near) {
                    (6, true, 8) => prediction(-594.0, "carbonyl_sulfide", 0.60),
                    (6, true, 7) => prediction(-340.0, "isothiocyanate_S", 0.55),
                    (6, true, _) => prediction(-332.0, "carbon_disulfide", 0.60),
                    (15, _, _) => prediction(-536.0, "phosphine_sulfide_S", 0.50),
                    _ => prediction(-250.0, "thioketone_C=S", 0.20),
                }
            }
            (0, _) if hydrogens == 1 => {
                let methyl = single
                    .first()
                    .is_some_and(|&a| self.group(s, a) == Group::Methyl);
                prediction(
                    if methyl { -458.0 } else { -395.0 },
                    "thiol_SH",
                    if methyl { 0.60 } else { 0.40 },
                )
            }
            (0, 2) if count(16) > 0 => prediction(-501.0, "disulfide_S-S", 0.50),
            (0, 2) => {
                let methyls = single
                    .iter()
                    .filter(|&&a| self.group(s, a) == Group::Methyl)
                    .count() as f64;
                prediction(-365.0 - 31.5 * methyls, "dialkyl_sulfide", 0.45)
            }
            (0, 0) => prediction(-503.0, "other_S", 0.20),
            _ => prediction(-100.0, "other_S", 0.20),
        }
    }

    // ─── ¹¹B ────────────────────────────────────────────────────────────────

    /// ¹¹B shift relative to BF₃·OEt₂.
    pub(super) fn boron(&self, b: NodeIndex) -> Prediction {
        let neighbors: Vec<NodeIndex> = self.mol.graph.neighbors(b).collect();
        let hydrogens = self.hydrogens(b);
        let count = |z| self.count_element(b, z);
        let halogens: Vec<u8> = neighbors
            .iter()
            .map(|&a| self.element(a))
            .filter(|z| matches!(z, 9 | 17 | 35 | 53))
            .collect();
        let halogen_mean = |values: [f64; 4]| {
            halogens
                .iter()
                .map(|z| match z {
                    9 => values[0],
                    17 => values[1],
                    35 => values[2],
                    _ => values[3],
                })
                .sum::<f64>()
                / halogens.len().max(1) as f64
        };
        let carbons = count(6);
        let aryls = neighbors.iter().filter(|&&a| self.is_aromatic(a)).count() as f64;
        let carbon = |kind: Sub| {
            neighbors
                .iter()
                .filter(|&&a| self.sub(b, a) == kind)
                .count() as f64
        };
        let (vinyls, alkynyls) = (carbon(Sub::Vinyl), carbon(Sub::Alkynyl));
        match neighbors.len() {
            4 => {
                let (shift, label) = match (hydrogens, carbons, halogens.len()) {
                    (4, _, _) => (-40.0, "borohydride_BH"),
                    (3, 1, _) => (-27.0, "borohydride_BH"),
                    (2, 2, _) => (-16.0, "borohydride_BH"),
                    (1, 3, _) => (-10.0, "borohydride_BH"),
                    (3.., _, _) => (-15.0, "borane_adduct"),
                    (_, 4, _) => (-18.0 + 2.9 * aryls, "tetraorganoborate"),
                    (_, _, 1..) => (halogen_mean([0.0, 9.0, -6.0, -59.0]), "haloborane_adduct"),
                    _ => (3.0, "alkoxyborate"),
                };
                prediction(shift, label, 0.60)
            }
            3 => {
                let (oxygens, nitrogens) = (count(8), count(7));
                let (shift, label, confidence) = match (carbons, oxygens, nitrogens, halogens.len())
                {
                    // Trivinylborane 55; an alkynyl group moves R₂B– to ~72.
                    (3, _, _, _) => (
                        87.0 - 6.0 * aryls - 10.7 * vinyls - 15.0 * alkynyls,
                        "triorganoborane_BR3",
                        0.65,
                    ),
                    (_, _, _, 3) if count(9) == 3 => (9.4, "BF3", 0.70),
                    (_, _, _, 3) => (halogen_mean([9.4, 41.9, 38.5, -7.1]), "trihaloborane", 0.70),
                    (2, _, _, 1) => (halogen_mean([59.6, 77.0, 80.0, 82.0]), "haloborane", 0.55),
                    (1, _, _, 2) => (halogen_mean([28.5, 64.0, 65.0, 54.0]), "haloborane", 0.55),
                    (2, 1, _, _) => (53.6, "borinic_ester_B-O", 0.65),
                    (2, _, 1, _) => (45.0, "aminoborane_B-N", 0.60),
                    (2, _, _, _) if hydrogens == 1 => (28.5, "dialkylborane_BH", 0.55),
                    (1, 2, _, _) => (31.0 - 2.0 * aryls, "boronic_acid_B(OH)2", 0.70),
                    // B(NMe₂)₃ 27, B(SMe)₃ 61, B₂(OR)₄ ~31 and the halides of
                    // these: (MeO)₂BCl 23, (Me₂N)₂BCl 28, (RS)₂BCl 63.
                    (_, _, 3, _) => (27.0, "triaminoborane", 0.60),
                    (_, _, 2, _) => (30.0, "diaminoborane", 0.50),
                    (_, _, _, _) if count(16) == 3 => (61.0, "thioborate_B(SR)3", 0.60),
                    (_, _, _, _) if count(16) == 2 => (63.0, "thioborane_B-S", 0.45),
                    (_, _, 1, 2) => (halogen_mean([17.0, 30.0, 26.0, 5.0]), "haloborane", 0.45),
                    (_, 2, _, 1) => (halogen_mean([15.0, 23.0, 21.0, 10.0]), "haloborane", 0.45),
                    (_, 2, _, _) if hydrogens == 1 => (28.0, "dialkoxyborane_BH", 0.60),
                    (_, 3, _, _) => (18.5, "borate_B(OR)3", 0.45),
                    _ => (30.0, "other_B", 0.30),
                };
                prediction(shift, label, confidence)
            }
            _ => prediction(0.0, "other_B", 0.20),
        }
    }

    // ─── ²⁹Si ───────────────────────────────────────────────────────────────

    /// ²⁹Si shift relative to tetramethylsilane.
    pub(super) fn silicon(&self, si: NodeIndex) -> Prediction {
        let heavy: Vec<NodeIndex> = self.heavy_neighbors(si).collect();
        let hydrogens = self.hydrogens(si);
        if heavy.len() + hydrogens == 3 && self.mol.graph[si].formal_charge > 0 {
            // Free trimesitylsilylium cation.
            return prediction(225.0, "silylium_Si", 0.40);
        }
        if heavy.len() + hydrogens != 4 {
            return prediction(0.0, "other_Si", 0.20);
        }
        // Siloxane oxygens are told apart from alkoxy ones with the code 108.
        let hetero: Vec<u8> = heavy
            .iter()
            .filter(|&&a| self.element(a) != 6)
            .map(|&a| {
                let siloxane = self
                    .heavy_neighbors(a)
                    .any(|b| b != si && !matches!(self.element(b), 1 | 6));
                match self.element(a) {
                    8 if siloxane => 108,
                    z => z,
                }
            })
            .collect();
        let carbon = |sub: Sub| heavy.iter().filter(|&&a| self.sub(si, a) == sub).count() as f64;
        let aryls = carbon(Sub::Aryl);
        let vinyls = carbon(Sub::Vinyl);
        let ethyls = heavy
            .iter()
            .filter(|&&a| self.sub(si, a) == Sub::Alkyl && self.branches(si, a) > 0)
            .count() as f64;
        let alkynyls = carbon(Sub::Alkynyl);
        if hetero.is_empty() {
            let base = [0.0, -17.0, -42.0, -65.0, -93.0][hydrogens.min(4)];
            let per_aryl = if hydrogens == 0 { -3.5 } else { 1.0 };
            let shift = base + per_aryl * aryls + 1.8 * ethyls * (1 + hydrogens) as f64
                - 7.0 * vinyls
                - 18.0 * alkynyls;
            return prediction(
                shift,
                if hydrogens == 0 {
                    "tetraalkylsilane_SiR4"
                } else {
                    "hydrosilane"
                },
                0.70,
            );
        }
        let base = weighted_row(&hetero, |z| match z {
            9 => [31.0, 4.0, -55.0, -112.0],
            17 => [30.0, 32.0, 12.0, -18.0],
            35 => [26.0, 20.0, -18.0, -92.0],
            53 => [8.7, -34.0, -144.0, -350.0],
            8 => [18.0, -2.0, -40.0, -80.0],
            108 => [6.6, -21.0, -65.0, -105.0],
            7 => [-2.0, -2.0, -17.0, -28.1],
            16 => [13.0, 20.0, 30.0, 38.0],
            14 => [-19.5, -41.6, -88.0, -135.5],
            _ => [0.0; 4],
        });
        let polar = hetero.iter().all(|&z| z != 14);
        let per_aryl = if polar { -11.0 } else { -2.3 };
        let siloxanes = hetero.iter().filter(|&&z| z == 108).count();
        // The six-membered cyclotrisiloxane ring is strained by +11 ppm.
        let ring = if siloxanes == 2 && self.smallest_ring(si) == Some(6) {
            11.0
        } else {
            0.0
        };
        let phenoxy = heavy
            .iter()
            .filter(|&&a| self.element(a) == 8 && self.sub(si, a) == Sub::Aryloxy)
            .count() as f64;
        let shift = base + per_aryl * aryls + ring + 1.5 * ethyls
            - 14.0 * vinyls
            - 18.0 * alkynyls
            - 18.0 * hydrogens as f64
            - 5.3 * phenoxy;
        let label = match hetero[0] {
            108 if siloxanes == 4 => "silicate_SiO4",
            108 => "organosiloxane",
            8 => "alkoxysilane",
            9 | 17 | 35 | 53 => "halosilane",
            7 => "aminosilane",
            14 => "disilane",
            _ => "other_Si",
        };
        prediction(shift, label, 0.60)
    }

    // ─── ⁷⁷Se ───────────────────────────────────────────────────────────────

    /// ⁷⁷Se shift relative to Me₂Se.
    pub(super) fn selenium(&self, se: NodeIndex) -> Prediction {
        let heavy: Vec<NodeIndex> = self.heavy_neighbors(se).collect();
        if self.is_aromatic(se) {
            return prediction(605.0, "selenophene_Se", 0.35);
        }
        let hydrogens = self.hydrogens(se);
        let aryls = heavy.iter().filter(|&&a| self.is_aromatic(a)).count() as f64;
        let double = self.bonded(se, BondOrder::Double);
        let oxo = heavy.iter().any(|&a| self.is_oxo(se, a));
        if oxo {
            // Solids: H₂SeO₃ 1288, PhSeO₂H 1127. Selenoxides lie near 850.
            let acid = heavy
                .iter()
                .any(|&a| self.element(a) == 8 && !self.is_oxo(se, a));
            let carbon = heavy.iter().any(|&a| self.element(a) == 6);
            return match (acid, carbon) {
                (true, false) => prediction(1288.0, "selenite_Se", 0.45),
                (true, true) => prediction(1127.0, "seleninic_acid_Se", 0.45),
                _ => prediction(850.0, "oxidised_Se", 0.25),
            };
        }
        if let Some(&partner) = double.first() {
            let others: Vec<u8> = self
                .bonded(partner, BondOrder::Double)
                .into_iter()
                .filter(|&a| a != se)
                .map(|a| self.element(a))
                .collect();
            return match others[..] {
                [8] => prediction(-468.0, "carbonyl_selenide", 0.40),
                [34] => prediction(281.0, "carbon_diselenide", 0.40),
                // Imidazole-2-selenones: −5 to 92 with the solvent and ring
                // substituents.
                _ if self.count(partner, 7) == 2 => prediction(45.0, "selenourea_Se", 0.40),
                _ => prediction(300.0, "selenocarbonyl_Se", 0.20),
            };
        }
        if heavy.iter().any(|&a| self.element(a) == 34) {
            return prediction(295.0 + 168.0 * aryls, "diselenide_Se-Se", 0.45);
        }
        match (hydrogens, heavy.len()) {
            // Alkyl selenolates −240 to −270 (Can. J. Chem. 1988, 66, 54).
            (0, 1) if self.mol.graph[se].formal_charge < 0 => {
                prediction(-255.0 + 200.0 * aryls, "selenolate_Se", 0.45)
            }
            (2, _) => prediction(-335.0, "hydrogen_selenide", 0.40),
            (1, _) => prediction(-80.0 + 200.0 * aryls, "selenol_SeH", 0.40),
            (_, 2) => {
                let beta = self.beta_carbons(se).min(4) as f64;
                prediction(208.0 * aryls + 65.0 * beta, "dialkyl_selenide", 0.45)
            }
            _ => prediction(200.0, "other_Se", 0.20),
        }
    }
}
