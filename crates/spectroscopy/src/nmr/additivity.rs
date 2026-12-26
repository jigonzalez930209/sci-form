//! Substituent additivity rules for ¹³C and C–H ¹H chemical shifts.
//!
//! The increments are the published ones, in ppm, from E. Pretsch,
//! P. Bühlmann, M. Badertscher, *Structure Determination of Organic
//! Compounds*, 4th ed. (Springer 2009), doi:10.1007/978-3-540-93810-1,
//! chapters 4 and 5. Two aromatic rows that disagree with measured shifts there
//! (biaryl ipso and dialkylamino) use the values of Levy, Lichter and Nelson
//! as tabulated at <https://wiredchemist.com/additivity-parameters-benzenes>.
//!
//! Constants marked *derived* are differences between a measured parent
//! compound of the same book and the plain additive sum.
//!
//! Known limits of any additive scheme: strongly polarised push–pull double
//! bonds, crowded quaternary centres and conformation-dependent effects. Cis
//! and trans alkene protons get their own value when the SMILES or a ring
//! fixes the double bond, and their mean otherwise.

use crate::graph::{BondOrder, Hybridization, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use std::collections::VecDeque;

/// A substituent as seen from the atom it is attached to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Sub {
    Alkyl,
    Vinyl,
    Alkynyl,
    Aryl,
    F,
    Cl,
    Br,
    I,
    Hydroxyl,
    /// Phenolates, enolates and alkoxides.
    Oxide,
    Alkoxy,
    Aryloxy,
    Acyloxy,
    Amino,
    Ammonium,
    Amido,
    Nitro,
    Cyano,
    Thio,
    Acylthio,
    Sulfinyl,
    Sulfonyl,
    Formyl,
    Acyl,
    Carboxyl,
    Carboxylate,
    Ester,
    Carbamoyl,
    ChloroCarbonyl,
    Silyl,
    Other,
}

/// ¹³C increments of a substituent α, β, γ and δ to an sp³ carbon.
fn alkane_c13(sub: Sub) -> [f64; 4] {
    match sub {
        Sub::Alkyl => [9.1, 9.4, -2.5, 0.3],
        Sub::Vinyl => [19.5, 6.9, -2.1, 0.4],
        Sub::Alkynyl => [4.4, 5.6, -3.4, -0.6],
        Sub::Aryl => [22.1, 9.3, -2.6, 0.3],
        Sub::F => [70.1, 7.8, -6.8, 0.0],
        Sub::Cl => [31.0, 10.0, -5.1, -0.5],
        Sub::Br => [18.9, 11.0, -3.8, -0.7],
        Sub::I => [-7.2, 10.9, -1.5, -0.9],
        Sub::Hydroxyl | Sub::Oxide | Sub::Alkoxy | Sub::Aryloxy => [49.0, 10.1, -6.2, 0.3],
        Sub::Acyloxy => [56.5, 6.5, -6.0, 0.0],
        // The carbonyl of an amide is a substituent of its own, one bond on.
        Sub::Amino | Sub::Amido => [28.3, 11.3, -5.1, 0.0],
        Sub::Ammonium => [30.7, 5.4, -7.2, -1.4],
        Sub::Nitro => [61.6, 3.1, -4.6, -1.0],
        Sub::Cyano => [3.1, 2.4, -3.3, -0.5],
        Sub::Thio => [10.6, 11.4, -3.6, -0.4],
        Sub::Acylthio => [17.0, 6.5, -3.1, 0.0],
        Sub::Sulfinyl => [31.1, 7.0, -3.5, 0.5],
        Sub::Sulfonyl => [30.3, 7.0, -3.7, 0.3],
        Sub::Formyl => [29.9, -0.6, -2.7, 0.0],
        Sub::Acyl => [22.5, 3.0, -3.0, 0.0],
        Sub::Carboxyl => [20.1, 2.0, -2.8, 0.0],
        Sub::Carboxylate => [24.5, 3.5, -2.5, 0.0],
        Sub::Ester => [22.6, 2.0, -2.8, 0.0],
        Sub::Carbamoyl => [22.0, 2.6, -3.2, -0.4],
        Sub::ChloroCarbonyl => [33.1, 2.3, -3.6, 0.0],
        // Derived: tetramethylsilane is the zero of the scale.
        Sub::Silyl => [2.3, 0.0, 0.0, 0.0],
        Sub::Other => [0.0; 4],
    }
}

/// Steric correction by observed centre (primary … quaternary) and number of
/// non-hydrogen substituents on the α atom (1 … 4).
const STERIC: [[f64; 4]; 4] = [
    [0.0, 0.0, -1.1, -3.4],
    [0.0, 0.0, -2.5, -6.0],
    [0.0, -3.7, -8.5, -10.0],
    [-1.5, -8.0, -10.0, -12.5],
];

/// Non-additivity of two geminal electronegative substituents on an sp³
/// carbon. Derived from the CH₂X₂, CHX₃ and CX₄ series; oxygen from acetals.
fn geminal_constant(sub: Sub) -> Option<f64> {
    match sub {
        Sub::F => Some(-29.0),
        Sub::Cl => Some(-4.6),
        Sub::Br => Some(-14.5),
        Sub::I => Some(-40.0),
        Sub::Hydroxyl | Sub::Alkoxy | Sub::Aryloxy | Sub::Acyloxy => Some(-12.0),
        // With oxygen −9: the anomeric carbons of nucleosides and oxazolidines.
        Sub::Amino | Sub::Amido => Some(-6.0),
        _ => None,
    }
}

/// ¹³C shift of a cycloalkane minus its acyclic additive estimate (derived).
///
/// The steric terms above come from open chains, and a ring holds its own
/// branches apart: methylcyclopentane (34.8), methylcyclohexane (33.1) and
/// their 1,1-dimethyl analogues (39.1, 30.1) set the values for the branched
/// ring carbons.
fn ring_correction_c13(size: usize, center: usize) -> f64 {
    match (size, center) {
        (5, 2) => return -1.6,
        (5, 3) => return 5.2,
        (6, 2) => return -0.8,
        (6, 3) => return 3.8,
        _ => {}
    }
    match size {
        3 => -18.7,
        4 => -2.4,
        5 => -8.7,
        6 => -5.1,
        7 => -0.9,
        8 => -3.2,
        _ => 0.0,
    }
}

/// ¹H shift of a cycloalkane minus its additive estimate (derived).
fn ring_correction_h1(size: usize) -> f64 {
    match size {
        3 => -1.05,
        4 => 0.69,
        5 => 0.26,
        6 => 0.19,
        _ => 0.0,
    }
}

/// ¹H increments: `[[α, β]; 3]` for CH₃, CH₂ and CH. Gaps of the CH column
/// are filled from the CH₂ one.
fn alkane_h1(sub: Sub) -> [[f64; 2]; 3] {
    match sub {
        Sub::Alkyl => [[0.0, 0.05], [0.0, -0.06], [0.17, -0.01]],
        Sub::Vinyl => [[0.85, 0.20], [0.63, 0.0], [0.68, 0.03]],
        Sub::Alkynyl => [[0.94, 0.32], [0.70, 0.13], [1.04, 0.13]],
        Sub::Aryl => [[1.51, 0.38], [1.22, 0.29], [1.28, 0.38]],
        Sub::F => [[3.41, 0.41], [2.76, 0.16], [1.83, 0.27]],
        Sub::Cl => [[2.20, 0.63], [2.05, 0.24], [1.98, 0.31]],
        Sub::Br => [[1.83, 0.83], [1.97, 0.46], [2.44, 0.41]],
        Sub::I => [[1.30, 1.02], [1.80, 0.53], [2.46, 0.15]],
        Sub::Hydroxyl | Sub::Oxide => [[2.53, 0.25], [2.20, 0.15], [1.73, 0.08]],
        Sub::Alkoxy => [[2.38, 0.25], [2.04, 0.13], [1.85, 0.32]],
        Sub::Aryloxy => [[2.87, 0.47], [2.61, 0.38], [2.20, 0.50]],
        Sub::Acyloxy => [[2.81, 0.44], [2.83, 0.24], [2.47, 0.59]],
        Sub::Amino => [[1.61, 0.14], [1.32, 0.22], [1.13, 0.23]],
        Sub::Ammonium => [[2.44, 0.39], [1.91, 0.40], [1.78, 0.56]],
        Sub::Amido => [[1.88, 0.34], [1.63, 0.22], [2.10, 0.62]],
        Sub::Nitro => [[3.43, 0.65], [3.08, 0.58], [2.31, 0.58]],
        Sub::Cyano => [[1.12, 0.45], [1.08, 0.33], [1.00, 0.33]],
        Sub::Thio => [[1.14, 0.45], [1.23, 0.26], [1.06, 0.31]],
        Sub::Acylthio => [[1.41, 0.37], [1.54, 0.63], [1.31, 0.19]],
        Sub::Sulfinyl => [[1.64, 0.36], [1.24, 0.30], [1.25, 0.30]],
        Sub::Sulfonyl => [[1.98, 0.42], [2.08, 0.52], [1.50, 0.40]],
        Sub::Formyl => [[1.34, 0.21], [1.07, 0.29], [0.86, 0.22]],
        Sub::Acyl => [[1.23, 0.20], [1.12, 0.24], [1.12, 0.24]],
        Sub::Carboxyl => [[1.22, 0.23], [0.90, 0.23], [0.87, 0.32]],
        // Derived: acetate, propionate and isobutyrate against their acids in D₂O.
        Sub::Carboxylate => [[1.05, 0.14], [0.71, 0.16], [0.68, 0.23]],
        Sub::Ester => [[1.15, 0.28], [0.92, 0.35], [0.83, 0.63]],
        Sub::Carbamoyl => [[1.16, 0.28], [0.85, 0.24], [0.94, 0.30]],
        Sub::ChloroCarbonyl => [[1.94, 0.22], [1.51, 0.25], [1.51, 0.25]],
        // Derived: tetramethylsilane is the zero of the scale.
        Sub::Silyl => [[-0.86, 0.0]; 3],
        Sub::Other => [[0.0; 2]; 3],
    }
}

/// ¹³C increments on a benzene ring: ipso, ortho, meta, para.
/// `heavy` is the number of non-hydrogen neighbours of the attached atom.
fn benzene_c13(sub: Sub, heavy: usize) -> [f64; 4] {
    match sub {
        Sub::Alkyl => match heavy {
            0 | 1 => [9.2, 0.7, -0.1, -3.0],
            2 => [11.7, -0.6, -0.1, -2.8],
            3 => [20.2, -2.2, -0.3, -2.8],
            _ => [18.6, -3.3, -0.4, -3.1],
        },
        Sub::Vinyl => [8.9, -2.3, -0.1, -0.8],
        Sub::Alkynyl => [-6.2, 3.6, -0.4, -0.3],
        Sub::Aryl => [13.1, -1.1, 0.5, -1.1],
        Sub::F => [33.6, -13.0, 1.6, -4.4],
        Sub::Cl => [5.3, 0.4, 1.4, -1.9],
        Sub::Br => [-5.4, 3.3, 2.2, -1.0],
        Sub::I => [-31.2, 8.9, 1.6, -1.1],
        Sub::Hydroxyl => [28.8, -12.8, 1.4, -7.4],
        Sub::Oxide => [39.6, -8.2, 1.9, -13.6],
        Sub::Alkoxy => [33.5, -14.4, 1.0, -7.7],
        Sub::Aryloxy => [27.6, -11.2, -0.3, -6.9],
        Sub::Acyloxy => [22.4, -7.1, 0.4, -3.2],
        Sub::Amino if heavy <= 1 => [18.2, -13.4, 0.8, -10.0],
        Sub::Amino => [22.6, -15.6, 1.0, -11.5],
        Sub::Ammonium => [0.1, -5.8, 2.2, 2.2],
        Sub::Amido => [9.7, -8.1, 0.2, -4.4],
        Sub::Nitro => [19.9, -4.9, 0.9, 6.1],
        Sub::Cyano => [-16.0, 3.5, 0.7, 4.3],
        Sub::Thio | Sub::Acylthio => [10.0, -1.9, 0.2, -3.6],
        Sub::Sulfinyl => [17.6, -5.0, 1.1, 2.4],
        Sub::Sulfonyl => [12.3, -1.4, 0.8, 5.1],
        Sub::Formyl => [8.2, 1.2, 0.5, 5.8],
        Sub::Acyl => [8.9, 0.1, -0.1, 4.4],
        Sub::Carboxyl => [2.1, 1.6, -0.1, 5.2],
        Sub::Carboxylate => [9.7, 4.6, 2.2, 4.6],
        Sub::Ester => [2.0, 1.2, -0.1, 4.3],
        Sub::Carbamoyl => [5.0, -1.2, 0.1, 3.4],
        Sub::ChloroCarbonyl => [4.7, 2.7, 0.3, 6.6],
        Sub::Silyl => [11.6, 4.9, -0.7, 0.4],
        Sub::Other => [0.0; 4],
    }
}

/// ¹³C increments of a carbon shared by two fused aromatic rings, which
/// reproduce naphthalene (*Pretsch*'s phenyl row).
const FUSED_C13: [f64; 4] = [8.1, -1.1, 0.5, -1.1];
/// The same for ¹H: ortho, meta, para (derived from naphthalene).
const FUSED_H1: [f64; 3] = [0.42, 0.08, 0.06];

/// ¹H increments on a benzene ring: ortho, meta, para.
fn benzene_h1(sub: Sub) -> [f64; 3] {
    match sub {
        Sub::Alkyl => [-0.17, -0.09, -0.17],
        Sub::Vinyl => [0.08, -0.02, -0.09],
        Sub::Alkynyl => [0.16, -0.01, -0.01],
        Sub::Aryl => [0.22, 0.06, -0.04],
        Sub::F => [-0.31, -0.03, -0.21],
        Sub::Cl => [-0.01, -0.06, -0.12],
        Sub::Br => [0.15, -0.12, -0.06],
        Sub::I => [0.36, -0.24, -0.02],
        Sub::Hydroxyl => [-0.51, -0.10, -0.41],
        Sub::Oxide => [-0.75, -0.17, -0.75],
        Sub::Alkoxy => [-0.44, -0.05, -0.40],
        Sub::Aryloxy => [-0.33, -0.02, -0.25],
        Sub::Acyloxy => [-0.26, 0.03, -0.12],
        Sub::Amino => [-0.67, -0.20, -0.59],
        Sub::Ammonium => [0.72, 0.40, 0.34],
        Sub::Amido => [0.15, -0.02, -0.23],
        Sub::Nitro => [0.93, 0.26, 0.39],
        Sub::Cyano => [0.32, 0.14, 0.28],
        Sub::Thio | Sub::Acylthio => [-0.08, -0.10, -0.24],
        Sub::Sulfinyl => [0.29, 0.09, 0.13],
        Sub::Sulfonyl => [0.70, 0.37, 0.41],
        Sub::Formyl => [0.54, 0.19, 0.29],
        Sub::Acyl => [0.62, 0.12, 0.22],
        Sub::Carboxyl => [0.79, 0.14, 0.28],
        Sub::Carboxylate => [0.52, 0.12, 0.18],
        Sub::Ester => [0.70, 0.09, 0.21],
        Sub::Carbamoyl => [0.48, 0.11, 0.19],
        Sub::ChloroCarbonyl => [0.77, 0.15, 0.35],
        Sub::Silyl => [0.19, 0.0, 0.0],
        Sub::Other => [0.0; 3],
    }
}

/// ¹³C increments on ethylene: substituted carbon, neighbouring carbon.
fn vinyl_c13(sub: Sub, heavy: usize) -> [f64; 2] {
    match sub {
        Sub::Alkyl => match heavy {
            0 | 1 => [12.9, -7.4],
            2 => [17.2, -9.8],
            3 => [22.7, -12.0],
            _ => [26.0, -14.8],
        },
        Sub::Vinyl => [13.6, -7.0],
        Sub::Alkynyl => [-6.0, 5.9],
        Sub::Aryl => [12.5, -11.0],
        Sub::F => [24.9, -34.3],
        Sub::Cl => [2.8, -6.1],
        Sub::Br => [-8.6, -0.9],
        Sub::I => [-38.1, 7.0],
        Sub::Hydroxyl | Sub::Oxide => [25.7, -35.3],
        Sub::Alkoxy | Sub::Aryloxy => [29.4, -38.9],
        Sub::Acyloxy => [18.4, -26.7],
        Sub::Amino => [28.0, -32.0],
        Sub::Ammonium => [19.8, -10.6],
        Sub::Amido => [6.5, -29.2],
        Sub::Nitro => [22.3, -0.9],
        Sub::Cyano => [-15.1, 14.2],
        Sub::Thio | Sub::Acylthio => [9.0, -12.8],
        Sub::Sulfinyl | Sub::Sulfonyl => [14.3, 7.9],
        Sub::Formyl => [15.3, 14.5],
        Sub::Acyl => [13.8, 4.7],
        Sub::Carboxyl | Sub::Carboxylate => [5.0, 9.8],
        Sub::Ester | Sub::Carbamoyl => [6.3, 7.0],
        Sub::ChloroCarbonyl => [8.1, 14.0],
        Sub::Silyl => [16.9, 6.7],
        Sub::Other => [0.0; 2],
    }
}

/// ¹H increments on ethylene: geminal, cis, trans.
fn vinyl_h1(sub: Sub) -> [f64; 3] {
    match sub {
        Sub::Alkyl => [0.45, -0.22, -0.28],
        Sub::Vinyl => [1.00, -0.09, -0.23],
        Sub::Alkynyl => [0.47, 0.38, 0.12],
        Sub::Aryl => [1.38, 0.36, -0.07],
        Sub::F => [1.54, -0.40, -1.02],
        Sub::Cl => [1.08, 0.18, 0.13],
        Sub::Br => [1.07, 0.45, 0.55],
        Sub::I => [1.14, 0.81, 0.88],
        Sub::Hydroxyl | Sub::Oxide | Sub::Alkoxy => [1.22, -1.07, -1.21],
        Sub::Aryloxy => [1.21, -0.60, -1.00],
        Sub::Acyloxy => [2.11, -0.35, -0.64],
        Sub::Amino | Sub::Ammonium => [0.80, -1.26, -1.21],
        Sub::Amido => [2.08, -0.57, -0.72],
        Sub::Nitro => [1.87, 1.30, 0.62],
        Sub::Cyano => [0.27, 0.75, 0.55],
        Sub::Thio => [1.11, -0.29, -0.13],
        Sub::Acylthio => [1.41, 0.06, 0.02],
        Sub::Sulfinyl => [1.27, 0.67, 0.41],
        Sub::Sulfonyl => [1.55, 1.16, 0.93],
        Sub::Formyl => [1.02, 0.95, 1.17],
        Sub::Acyl => [1.10, 1.12, 0.87],
        Sub::Carboxyl | Sub::Carboxylate => [0.97, 1.41, 0.71],
        Sub::Ester => [0.80, 1.18, 0.55],
        Sub::Carbamoyl => [1.37, 0.98, 0.46],
        Sub::ChloroCarbonyl => [1.11, 1.46, 1.01],
        Sub::Silyl | Sub::Other => [0.0; 3],
    }
}

/// ¹³C increments on acetylene: substituted carbon, neighbouring carbon.
fn alkynyl_c13(sub: Sub, heavy: usize) -> [f64; 2] {
    match sub {
        Sub::Alkyl => match heavy {
            0 | 1 => [8.5, -3.6],
            2 => [13.6, -4.8],
            3 => [17.3, -4.3],
            _ => [20.7, -5.1],
        },
        Sub::Vinyl => [10.9, 8.1],
        Sub::Alkynyl => [-3.1, -7.2],
        Sub::Aryl => [12.7, 6.4],
        Sub::Alkoxy | Sub::Aryloxy | Sub::Hydroxyl => [19.0, -45.4],
        Sub::Thio | Sub::Acylthio => [0.7, 9.5],
        Sub::Formyl => [9.9, 11.2],
        Sub::Acyl => [10.0, 6.2],
        Sub::Carboxyl | Sub::Carboxylate => [2.1, 6.7],
        Sub::Ester | Sub::Carbamoyl => [2.9, 3.7],
        // Derived from 1-chloro-, 1-bromo-, 1-iodohexyne, trimethylsilyl-
        // acetylene and N,N-dialkylynamines.
        Sub::Cl => [-3.0, -11.5],
        Sub::Br => [-22.7, -1.0],
        Sub::I => [-68.0, 14.0],
        Sub::Silyl => [17.7, 21.7],
        Sub::Amino | Sub::Amido => [12.0, -14.0],
        _ => [0.0; 2],
    }
}

/// ¹³C shift of a CF₃ carbon by the group that carries it, from measured
/// parents (1,1,1-trifluoroethane, benzotrifluoride, hexafluoroethane,
/// trifluoroacetic acid, trifluoromethyl ethers, sulfides and sulfones).
fn trifluoromethyl_c13(sub: Sub) -> f64 {
    match sub {
        Sub::Alkyl => 125.5,
        Sub::Aryl => 124.0,
        Sub::Vinyl => 122.5,
        Sub::Alkynyl | Sub::Cyano => 114.0,
        Sub::Formyl
        | Sub::Acyl
        | Sub::Carboxyl
        | Sub::Carboxylate
        | Sub::Ester
        | Sub::Carbamoyl
        | Sub::ChloroCarbonyl => 116.0,
        Sub::Thio | Sub::Acylthio | Sub::Sulfinyl => 129.0,
        Sub::Cl => 125.5,
        Sub::Br => 113.0,
        Sub::I => 78.0,
        _ => 120.5,
    }
}

/// Extra deshielding of a branched sp³ carbon by a heavy α atom, for methine
/// and quaternary centres. Derived from the isopropyl and tert-butyl
/// compounds; methyl and methylene follow the plain increments.
fn branched_alpha(sub: Sub, quaternary: bool) -> f64 {
    let pair = match sub {
        Sub::Cl => [7.0, 11.0],
        Sub::Br => [10.5, 18.0],
        Sub::I => [12.5, 25.0],
        Sub::Thio => [6.0, 9.0],
        _ => [0.0, 0.0],
    };
    pair[usize::from(quaternary)]
}

/// A predicted shift with its environment label and confidence.
pub(super) type Prediction = (f64, String, f64);

pub(super) fn prediction(shift: f64, label: &str, confidence: f64) -> Prediction {
    (shift, label.to_string(), confidence)
}

/// Additivity model bound to one molecule with perceived aromaticity.
pub(super) struct Additivity<'a> {
    pub(super) mol: &'a Molecule,
    ranks: Vec<u64>,
    /// Smallest rings, as atom indices in cyclic order.
    pub(super) rings: Vec<Vec<usize>>,
    /// Whether the solvent accepts hydrogen bonds.
    accepting: bool,
}

impl<'a> Additivity<'a> {
    pub(super) fn new(mol: &'a Molecule) -> Self {
        let mut rings: Vec<Vec<usize>> = crate::rings::sssr::compute_sssr(mol)
            .rings
            .into_iter()
            .map(|ring| ring.atoms)
            .collect();
        // Where a rule takes the first of several atoms or rings, the choice must
        // not depend on the order in which the SMILES lists them.
        let ranks = sci_form_core::canonical_smiles::canonical_ranks(mol);
        rings.sort_by_cached_key(|ring| {
            let mut members: Vec<u64> = ring.iter().map(|&a| ranks[a]).collect();
            members.sort_unstable();
            (ring.len(), members)
        });
        Self {
            mol,
            ranks,
            rings,
            accepting: false,
        }
    }

    pub(super) fn in_acceptor(self, accepting: bool) -> Self {
        Self { accepting, ..self }
    }

    pub(super) fn element(&self, atom: NodeIndex) -> u8 {
        self.mol.graph[atom].element
    }

    pub(super) fn heavy_neighbors(&self, atom: NodeIndex) -> impl Iterator<Item = NodeIndex> + '_ {
        let mut found: Vec<NodeIndex> = self
            .mol
            .graph
            .neighbors(atom)
            .filter(|&n| self.element(n) != 1)
            .collect();
        found.sort_by_key(|n| self.ranks[n.index()]);
        found.into_iter()
    }

    pub(super) fn heavy_degree(&self, atom: NodeIndex) -> usize {
        self.heavy_neighbors(atom).count()
    }

    pub(super) fn hydrogens(&self, atom: NodeIndex) -> usize {
        self.mol.graph.neighbors(atom).count() - self.heavy_degree(atom)
    }

    pub(super) fn is_aromatic(&self, atom: NodeIndex) -> bool {
        self.mol
            .graph
            .edges(atom)
            .any(|e| e.weight().order == BondOrder::Aromatic)
    }

    /// Neighbours reached through a bond of the given order.
    pub(super) fn bonded(&self, atom: NodeIndex, order: BondOrder) -> Vec<NodeIndex> {
        let mut found: Vec<NodeIndex> = self
            .mol
            .graph
            .edges(atom)
            .filter(|e| e.weight().order == order)
            .map(|e| {
                if e.source() == atom {
                    e.target()
                } else {
                    e.source()
                }
            })
            .collect();
        found.sort_by_key(|n| self.ranks[n.index()]);
        found
    }

    pub(super) fn doubly_bonded_chalcogen(&self, atom: NodeIndex) -> Option<NodeIndex> {
        self.bonded(atom, BondOrder::Double)
            .into_iter()
            .find(|&n| matches!(self.element(n), 8 | 16))
    }

    pub(super) fn is_carbonyl(&self, atom: NodeIndex) -> bool {
        self.element(atom) == 6 && self.doubly_bonded_chalcogen(atom).is_some()
    }

    pub(super) fn smallest_ring(&self, atom: NodeIndex) -> Option<usize> {
        self.rings
            .iter()
            .find(|ring| ring.contains(&atom.index()))
            .map(Vec::len)
    }

    /// Classify the group starting at `at` as seen from `from`. `members`
    /// receives the further atoms the group already accounts for.
    fn classify(&self, from: NodeIndex, at: NodeIndex, members: &mut Vec<NodeIndex>) -> Sub {
        let others: Vec<NodeIndex> = self.heavy_neighbors(at).filter(|&n| n != from).collect();
        let is_acyl = |n: &NodeIndex| self.is_carbonyl(*n);
        match self.element(at) {
            6 if self.is_aromatic(at) => Sub::Aryl,
            6 => {
                if let Some(oxo) = self.doubly_bonded_chalcogen(at) {
                    members.push(oxo);
                    let hetero = others
                        .iter()
                        .copied()
                        .filter(|&n| n != oxo && !matches!(self.element(n), 1 | 6))
                        .min_by_key(|&n| self.element(n));
                    let Some(hetero) = hetero else {
                        return if self.hydrogens(at) > 0 {
                            Sub::Formyl
                        } else {
                            Sub::Acyl
                        };
                    };
                    members.push(hetero);
                    match self.element(hetero) {
                        7 => Sub::Carbamoyl,
                        8 if others.iter().any(|&n| self.mol.graph[n].formal_charge < 0) => {
                            Sub::Carboxylate
                        }
                        8 if self.heavy_degree(hetero) == 1 => Sub::Carboxyl,
                        8 | 16 => Sub::Ester,
                        9 | 17 | 35 | 53 => Sub::ChloroCarbonyl,
                        _ => Sub::Acyl,
                    }
                } else if let Some(&partner) = self.bonded(at, BondOrder::Triple).first() {
                    members.push(partner);
                    if self.element(partner) == 7 {
                        Sub::Cyano
                    } else {
                        Sub::Alkynyl
                    }
                } else if let Some(&partner) = self.bonded(at, BondOrder::Double).first() {
                    members.push(partner);
                    Sub::Vinyl
                } else {
                    Sub::Alkyl
                }
            }
            7 => {
                let oxygens: Vec<NodeIndex> = others
                    .iter()
                    .copied()
                    .filter(|&n| self.element(n) == 8 && self.heavy_degree(n) == 1)
                    .collect();
                if oxygens.len() == 2 {
                    members.extend(oxygens);
                    Sub::Nitro
                } else if self.mol.graph[at].formal_charge > 0 {
                    Sub::Ammonium
                } else if others.iter().any(is_acyl) {
                    Sub::Amido
                } else {
                    Sub::Amino
                }
            }
            8 => {
                if let Some(&acyl) = others.iter().find(|n| is_acyl(n)) {
                    members.push(acyl);
                    members.extend(self.doubly_bonded_chalcogen(acyl));
                    Sub::Acyloxy
                } else if others.is_empty() && self.mol.graph[at].formal_charge < 0 {
                    Sub::Oxide
                } else if others.is_empty() {
                    Sub::Hydroxyl
                } else if others
                    .iter()
                    .any(|&n| self.is_aromatic(n) || !self.bonded(n, BondOrder::Double).is_empty())
                {
                    Sub::Aryloxy
                } else {
                    Sub::Alkoxy
                }
            }
            9 => Sub::F,
            14 => Sub::Silyl,
            16 => {
                let oxo = self.bonded(at, BondOrder::Double);
                members.extend(&oxo);
                if let Some(&acyl) = others.iter().find(|n| is_acyl(n)) {
                    members.push(acyl);
                    members.extend(self.doubly_bonded_chalcogen(acyl));
                    return Sub::Acylthio;
                }
                match oxo.len() {
                    0 => Sub::Thio,
                    1 => Sub::Sulfinyl,
                    _ => Sub::Sulfonyl,
                }
            }
            17 => Sub::Cl,
            35 => Sub::Br,
            53 => Sub::I,
            _ => Sub::Other,
        }
    }

    pub(super) fn sub(&self, from: NodeIndex, at: NodeIndex) -> Sub {
        self.classify(from, at, &mut Vec::new())
    }

    /// Whether `near` and `far` are cis on the double bond `a`–`b`; `None`
    /// when neither the SMILES nor a ring fixes it.
    pub(super) fn cis(
        &self,
        near: NodeIndex,
        a: NodeIndex,
        b: NodeIndex,
        far: NodeIndex,
    ) -> Option<bool> {
        let marked =
            crate::stereo::on_same_side(self.mol, near.index(), a.index(), b.index(), far.index());
        marked.or_else(|| {
            // In a ring of up to seven atoms the ring bonds are cis.
            let ring = self
                .rings
                .iter()
                .find(|r| r.len() <= 7 && r.contains(&a.index()) && r.contains(&b.index()))?;
            Some(ring.contains(&near.index()) == ring.contains(&far.index()))
        })
    }

    /// Substituents of `atom`, leaving out the atom `except`.
    fn subs(&self, atom: NodeIndex, except: NodeIndex) -> Vec<(Sub, usize)> {
        self.heavy_neighbors(atom)
            .filter(|&n| n != except)
            .map(|n| (self.sub(atom, n), self.heavy_degree(n)))
            .collect()
    }

    // ─── ¹³C ────────────────────────────────────────────────────────────────

    /// ¹³C shift of a carbon atom.
    pub(super) fn carbon(&self, c: NodeIndex) -> Prediction {
        let double = self.bonded(c, BondOrder::Double);
        if double.len() == 2 {
            return self.cumulated_carbon(&double);
        }
        if let Some(oxo) = self.doubly_bonded_chalcogen(c) {
            return self.carbonyl_carbon(c, oxo);
        }
        if self.is_aromatic(c) {
            return prediction(self.aromatic_carbon(c), "aromatic_C", 0.78);
        }
        if let Some(&partner) = self.bonded(c, BondOrder::Triple).first() {
            if self.element(partner) == 7 {
                // Alkyl and aryl nitriles span 116–122 ppm.
                return prediction(118.0, "nitrile_C", 0.75);
            }
            let own = self.subs(c, partner);
            let far = self.subs(partner, c);
            let shift = 71.9
                + own.iter().map(|&(s, h)| alkynyl_c13(s, h)[0]).sum::<f64>()
                + far.iter().map(|&(s, h)| alkynyl_c13(s, h)[1]).sum::<f64>();
            return prediction(shift, "alkyne_C", 0.70);
        }
        if let Some(&partner) = double.first() {
            if self.element(partner) == 7 {
                // Oximes and hydrazones resonate ~10 ppm upfield of imines.
                let hetero = self
                    .heavy_neighbors(partner)
                    .any(|n| matches!(self.element(n), 7 | 8));
                let shift = if hetero { 150.0 } else { 160.0 };
                return prediction(shift, "imine_C", 0.60);
            }
            let own = self.subs(c, partner);
            let far = self.subs(partner, c);
            // Corrections for two substituents on one end: −4.8 on that carbon
            // and +2.5 on the other for carbon groups. Two donors (ketene
            // acetals and aminals) saturate; derived from their parents.
            let donor = |&(s, _): &(Sub, usize)| {
                matches!(
                    s,
                    Sub::Hydroxyl
                        | Sub::Alkoxy
                        | Sub::Aryloxy
                        | Sub::Acyloxy
                        | Sub::Amino
                        | Sub::Amido
                )
            };
            let pair = |end: &[(Sub, usize)], carbon: f64, donors: f64| match end.len() {
                2 if end.iter().all(donor) => donors,
                2 => carbon,
                _ => 0.0,
            };
            let shift = 123.3
                + own.iter().map(|&(s, h)| vinyl_c13(s, h)[0]).sum::<f64>()
                + far.iter().map(|&(s, h)| vinyl_c13(s, h)[1]).sum::<f64>()
                + pair(&own, -4.8, -17.0)
                + pair(&far, 2.5, 15.0);
            return prediction(shift, "alkene_C", 0.65);
        }
        if self.mol.graph[c].hybridization == Hybridization::SP3 {
            let label = match self.heavy_degree(c) {
                0 | 1 => "methyl_C",
                2 => "methylene_C",
                3 => "methine_C",
                _ => "quaternary_C",
            };
            return prediction(self.alkane_carbon(c), label, 0.70);
        }
        prediction(30.0, "unknown_C", 0.40)
    }

    /// Central carbon of X=C=Y.
    fn cumulated_carbon(&self, ends: &[NodeIndex]) -> Prediction {
        let mut z = [self.element(ends[0]), self.element(ends[1])];
        z.sort_unstable();
        match z {
            [6, 6] => prediction(210.0, "allene_C", 0.60),
            [8, 8] => prediction(125.0, "carbon_dioxide_C", 0.75),
            [7, 8] => prediction(123.0, "isocyanate_C", 0.65),
            [7, 7] => prediction(140.0, "carbodiimide_C", 0.60),
            [7, 16] => prediction(129.0, "isothiocyanate_C", 0.60),
            [16, 16] => prediction(192.8, "carbon_disulfide_C", 0.70),
            _ => prediction(200.0, "cumulene_C", 0.40),
        }
    }

    fn carbonyl_carbon(&self, c: NodeIndex, oxo: NodeIndex) -> Prediction {
        if self.element(oxo) == 16 {
            // Parents: thiourea 182, thiocarbamate 189, dithiocarbamate 198,
            // xanthate 214, trithiocarbonate 224, thioamide 201, thionoester
            // 213, dithioester 227, thiobenzophenone 238.
            let mut z: Vec<u8> = self
                .heavy_neighbors(c)
                .filter(|&n| n != oxo)
                .map(|n| self.element(n))
                .filter(|&z| z != 6)
                .collect();
            z.sort_unstable();
            let ring = self.is_aromatic(c);
            let shift = match z[..] {
                [7, 7] if ring => 175.0,
                [7, 7] => 182.0,
                [7, 8] => 189.0,
                [7, 16] if ring => 190.0,
                [7, 16] => 198.0,
                [8, 8] => 194.0,
                [8, 16] => 214.0,
                [16, 16] => 224.0,
                [7] if ring => 180.0,
                [7] => 201.0,
                [8] => 213.0,
                [16] => 227.0,
                _ => 238.0,
            };
            return prediction(shift, "thiocarbonyl_C", 0.55);
        }
        let rest: Vec<NodeIndex> = self.heavy_neighbors(c).filter(|&n| n != oxo).collect();
        let (carbons, hetero): (Vec<NodeIndex>, Vec<NodeIndex>) =
            rest.into_iter().partition(|&n| self.element(n) == 6);

        // Alkyl carbons two bonds away from the carbonyl through `alpha`.
        let beta = |alpha: NodeIndex| {
            self.heavy_neighbors(alpha)
                .filter(|&n| n != c && self.element(n) == 6)
                .count() as f64
        };
        // Σ over the carbon side with the alkyl α, alkyl β, vinyl α and phenyl
        // α increments of the carbonyl class.
        let carbon_side = |alkyl: f64, per_beta: f64, vinyl: f64, phenyl: f64| -> f64 {
            carbons
                .iter()
                .map(|&n| match self.sub(c, n) {
                    Sub::Aryl => phenyl,
                    Sub::Vinyl => vinyl,
                    Sub::Alkyl => alkyl + per_beta * beta(n),
                    _ => 0.0,
                })
                .sum()
        };

        let elements: Vec<u8> = hetero.iter().map(|&n| self.element(n)).collect();
        if elements.len() == 2 {
            let nitrogens = elements.iter().filter(|&&z| z == 7).count();
            return match nitrogens {
                0 => prediction(156.0, "carbonate_C=O", 0.70),
                1 => prediction(157.5, "carbamate_C=O", 0.70),
                // Uracil 151.5; urea 161, phenylurea 156, hydantoin C2 157.
                _ if self.is_aromatic(c) => prediction(151.0, "urea_C=O", 0.75),
                _ => {
                    let withdrawing = hetero
                        .iter()
                        .flat_map(|&n| self.heavy_neighbors(n).filter(|&a| a != c))
                        .filter(|&a| self.is_aromatic(a) || self.is_carbonyl(a))
                        .count() as f64;
                    prediction(160.0 - 3.7 * withdrawing, "urea_C=O", 0.65)
                }
            };
        }
        let Some(&x) = hetero.first() else {
            let mut shift = 193.0 + carbon_side(6.5, 2.6, -0.8, -1.2);
            if self.is_aromatic(c) {
                // 4-Pyridone 176, chromone 178, acridone 177, xanthone 177.
                return prediction(177.0, "ketone_C=O", 0.75);
            }
            for &n in &carbons {
                // Acetyl cyanide, trifluoroacetone, 2-acetylfuran and -pyrrole.
                shift += match self.sub(c, n) {
                    Sub::Cyano => -26.0,
                    Sub::Alkyl if self.count(n, 9) == 3 => -21.0,
                    Sub::Aryl if self.count(n, 8) > 0 => -11.0,
                    Sub::Aryl
                        if self.count(n, 7) > 0
                            && self.aromatic_ring(n).is_some_and(|r| r.len() == 5) =>
                    {
                        -9.0
                    }
                    _ => 0.0,
                };
            }
            let conjugated = carbons
                .iter()
                .filter(|&&n| matches!(self.sub(c, n), Sub::Aryl | Sub::Vinyl))
                .count();
            if let Some(ring) = self
                .rings
                .iter()
                .find(|r| r.len() == 6 && r.contains(&c.index()))
            {
                // p-Benzoquinone 187, anthraquinone 183, o-quinones 180.
                let partner = Self::ring_positions(ring, c)
                    .into_iter()
                    .find(|&(a, d)| d > 0 && self.is_carbonyl(a))
                    .map(|(_, d)| d);
                match (partner, conjugated) {
                    (Some(3), 2) => shift -= 6.0,
                    (Some(1), 1) => shift -= 12.0,
                    _ => {}
                }
            }
            return if self.hydrogens(c) > 0 {
                prediction(shift, "aldehyde_C=O", 0.75)
            } else {
                prediction(shift, "ketone_C=O", 0.73)
            };
        };
        match self.element(x) {
            7 => {
                if self.is_aromatic(c) {
                    // 2-Pyridone 165, quinazolin-4-one 161, guanosine C6 157.
                    return prediction(161.0, "amide_C=O", 0.72);
                }
                let n_side: f64 = self
                    .heavy_neighbors(x)
                    .filter(|&n| n != c)
                    .map(|n| if self.is_aromatic(n) { -4.5 } else { -1.5 })
                    .sum();
                let shift = 166.0 + carbon_side(7.7, 4.5, 3.3, 4.7) + n_side;
                prediction(shift, "amide_C=O", 0.72)
            }
            8 => {
                let acid = 166.0 + carbon_side(12.0, 3.0, 5.0, 6.0);
                match self.heavy_neighbors(x).find(|&n| n != c) {
                    // Acetate 182.0 against acetic acid 177.2 in D₂O.
                    None if self.mol.graph[x].formal_charge < 0 => {
                        prediction(acid + 4.8, "carboxylate_C", 0.75)
                    }
                    None => prediction(acid, "carboxylic_acid_C", 0.75),
                    // Derived from acetic anhydride.
                    Some(r) if self.is_carbonyl(r) => {
                        prediction(acid - 11.4, "anhydride_C=O", 0.70)
                    }
                    Some(r) if self.is_aromatic(r) => prediction(acid - 8.0, "ester_C=O", 0.73),
                    Some(r) if !self.bonded(r, BondOrder::Double).is_empty() => {
                        prediction(acid - 9.0, "ester_C=O", 0.73)
                    }
                    Some(_) => prediction(acid - 5.0, "ester_C=O", 0.73),
                }
            }
            // Acetyl halides, with the acid's carbon-side trend.
            z @ (9 | 17 | 35 | 53) => {
                let acetyl = match z {
                    9 => 161.0,
                    17 => 170.4,
                    35 => 165.7,
                    _ => 156.0,
                };
                let shift = acetyl + carbon_side(0.0, 3.0, -5.0, -2.0);
                prediction(shift, "acyl_halide_C=O", 0.70)
            }
            // Thioesters resonate close to ketones.
            _ => prediction(194.0, "thioester_C=O", 0.55),
        }
    }

    /// Number of neighbours of `atom` that are element `z`.
    pub(super) fn count(&self, atom: NodeIndex, z: u8) -> usize {
        self.heavy_neighbors(atom)
            .filter(|&n| self.element(n) == z)
            .count()
    }

    /// sp³ carbon: −2.3 + Σ α, β, γ, δ increments + steric corrections.
    fn alkane_carbon(&self, c: NodeIndex) -> f64 {
        if self.count(c, 9) == 3 {
            if let Some(carrier) = self.heavy_neighbors(c).find(|&n| self.element(n) != 9) {
                return trifluoromethyl_c13(self.sub(c, carrier));
            }
        }
        if self.count(c, 9) == 2 && self.smallest_ring(c) != Some(3) {
            // 2,2-Difluoropropane 124, 1,1-difluoroethane 117, difluorotoluene
            // 115, difluoroacetic acid 107, inner CF₂ of perfluoroalkanes 111.
            let base = if self.hydrogens(c) > 0 { 117.0 } else { 123.0 };
            return base
                + self
                    .heavy_neighbors(c)
                    .filter(|&n| self.element(n) != 9)
                    .map(|n| match self.sub(c, n) {
                        Sub::Alkyl if self.count(n, 9) >= 2 => -6.0,
                        Sub::Alkyl => 0.0,
                        Sub::Aryl | Sub::Vinyl => -2.0,
                        Sub::Carboxyl | Sub::Carboxylate | Sub::Ester | Sub::Carbamoyl => -10.0,
                        Sub::Formyl | Sub::Acyl | Sub::Alkynyl | Sub::Cyano => -8.0,
                        _ => 0.0,
                    })
                    .sum::<f64>();
        }
        let n = self.mol.graph.node_count();
        let mut seen = vec![false; n];
        let mut consumed = vec![false; n];
        seen[c.index()] = true;
        let mut shift = -2.3;
        let mut geminal: Vec<f64> = Vec::new();
        let center = self.heavy_degree(c).clamp(1, 4) - 1;
        // Several halogens on one carbon follow the geminal constants instead.
        let single_heavy = [16, 17, 35, 53]
            .iter()
            .map(|&z| self.count(c, z))
            .sum::<usize>()
            == 1;

        let mut queue: VecDeque<(NodeIndex, NodeIndex, usize)> =
            self.heavy_neighbors(c).map(|a| (c, a, 0)).collect();
        while let Some((from, at, sphere)) = queue.pop_front() {
            if std::mem::replace(&mut seen[at.index()], true) {
                continue;
            }
            let mut terminal = false;
            if !consumed[at.index()] {
                let mut members = Vec::new();
                let sub = self.classify(from, at, &mut members);
                for member in members {
                    consumed[member.index()] = true;
                }
                shift += alkane_c13(sub)[sphere];
                terminal = matches!(sub, Sub::Aryl | Sub::Silyl | Sub::Other);
                if sphere == 0 {
                    if center >= 2 && single_heavy {
                        shift += branched_alpha(sub, center == 3);
                    }
                    geminal.extend(geminal_constant(sub));
                    let branched = matches!(
                        sub,
                        Sub::Alkyl
                            | Sub::Vinyl
                            | Sub::Hydroxyl
                            | Sub::Alkoxy
                            | Sub::Aryloxy
                            | Sub::Amino
                            | Sub::Amido
                            | Sub::Ammonium
                            | Sub::Thio
                            | Sub::Sulfinyl
                            | Sub::Sulfonyl
                    );
                    if branched {
                        shift += STERIC[center][self.heavy_degree(at).clamp(1, 4) - 1];
                    }
                }
            }
            // An aromatic ring counts as one substituent, whole. No increments
            // are tabulated across silicon and the elements in `Other`.
            if sphere < 3 && !terminal {
                queue.extend(self.heavy_neighbors(at).map(|next| (at, next, sphere + 1)));
            }
        }
        for (i, a) in geminal.iter().enumerate() {
            shift += geminal[i + 1..].iter().map(|b| 0.5 * (a + b)).sum::<f64>();
        }
        shift
            + self
                .smallest_ring(c)
                .map_or(0.0, |size| ring_correction_c13(size, center))
    }

    /// The aromatic ring used for an atom: six-membered when it has one.
    pub(super) fn aromatic_ring(&self, atom: NodeIndex) -> Option<&[usize]> {
        let aromatic = |ring: &&Vec<usize>| {
            ring.contains(&atom.index())
                && (5..=6).contains(&ring.len())
                && ring.iter().all(|&a| self.is_aromatic(NodeIndex::new(a)))
        };
        self.rings
            .iter()
            .filter(aromatic)
            .max_by_key(|ring| ring.len())
            .map(Vec::as_slice)
    }

    /// Visit each ring atom with its distance from `atom` along the ring.
    pub(super) fn ring_positions(ring: &[usize], atom: NodeIndex) -> Vec<(NodeIndex, usize)> {
        let size = ring.len();
        let start = ring.iter().position(|&a| a == atom.index()).unwrap_or(0);
        (0..size)
            .map(|k| (NodeIndex::new(ring[(start + k) % size]), k.min(size - k)))
            .collect()
    }

    /// The heteroatom that gives two electrons to a five-membered ring.
    pub(super) fn donor(&self, ring: &[usize]) -> Option<NodeIndex> {
        ring.iter()
            .map(|&a| NodeIndex::new(a))
            .filter(|&a| {
                matches!(self.element(a), 8 | 16 | 34)
                    || (self.element(a) == 7 && self.mol.graph.neighbors(a).count() == 3)
            })
            .min_by_key(|a| self.ranks[a.index()])
    }

    /// Substituents on a ring atom, with a flag for ring fusion.
    fn ring_substituents(&self, ring: &[usize], at: NodeIndex) -> Vec<(Sub, usize, bool)> {
        self.mol
            .graph
            .edges(at)
            .filter_map(|e| {
                let n = if e.source() == at {
                    e.target()
                } else {
                    e.source()
                };
                if self.element(n) == 1 || ring.contains(&n.index()) {
                    return None;
                }
                let fused = e.weight().order == BondOrder::Aromatic && self.element(n) == 6;
                Some((self.sub(at, n), self.heavy_degree(n), fused))
            })
            .collect()
    }

    /// Parent ring value plus the effect of pyridine-type nitrogens, with the
    /// `(α, β)` pairs of pyrrole, furan and thiophene and the azole and azine
    /// nitrogen increments given by the caller.
    fn heteroaromatic_base(
        &self,
        ring: &[usize],
        atom: NodeIndex,
        benzene: f64,
        parents: [[f64; 2]; 3],
        azole: [f64; 3],
        azine: [f64; 3],
        protonated: [f64; 3],
    ) -> f64 {
        let positions = Self::ring_positions(ring, atom);
        let donor = if ring.len() == 5 {
            self.donor(ring)
        } else {
            None
        };
        let mut value = benzene;
        let mut beta = false;
        if let Some(donor) = donor {
            let distance = positions
                .iter()
                .find(|(a, _)| *a == donor)
                .map_or(1, |&(_, d)| d.max(1));
            beta = distance == 2;
            let parent = match self.element(donor) {
                7 => 0,
                8 => 1,
                _ => 2,
            };
            value = parents[parent][distance - 1];
        }
        for (a, distance) in positions {
            if distance == 0 || Some(a) == donor || self.element(a) != 7 {
                continue;
            }
            value += if donor.is_some() {
                match (distance, beta) {
                    (1, false) => azole[0],
                    (1, true) => azole[1],
                    _ => azole[2],
                }
            } else {
                azine[distance - 1]
            };
            // Pyridinium against pyridine, imidazolium against imidazole.
            if self.mol.graph[a].formal_charge > 0 && self.count(a, 8) == 0 {
                value += protonated[distance - 1] * if donor.is_some() { 0.6 } else { 1.0 };
            }
        }
        value
    }

    fn aromatic_carbon(&self, c: NodeIndex) -> f64 {
        let Some(ring) = self.aromatic_ring(c) else {
            return 128.5;
        };
        // Parents: pyrrole, furan, thiophene. Azole increments are means over
        // imidazole, oxazole and thiazole; azine ones are pyridine.
        let base = self.heteroaromatic_base(
            ring,
            c,
            128.5,
            [[118.0, 107.7], [143.0, 109.9], [124.9, 126.4]],
            [18.0, 16.0, -2.0],
            [21.3, -4.8, 7.4],
            [-7.8, 5.0, 12.4],
        );
        base + Self::ring_positions(ring, c)
            .into_iter()
            .flat_map(|(at, d)| {
                self.ring_substituents(ring, at)
                    .into_iter()
                    .map(move |(sub, heavy, fused)| {
                        if fused {
                            FUSED_C13[d]
                        } else {
                            benzene_c13(sub, heavy)[d]
                        }
                    })
            })
            .sum::<f64>()
    }

    // ─── ¹H ─────────────────────────────────────────────────────────────────

    /// ¹H shift of the hydrogen `h` on carbon `c`.
    pub(super) fn proton_on_carbon(&self, h: NodeIndex, c: NodeIndex) -> Prediction {
        if self.is_aromatic(c) {
            return prediction(self.aromatic_proton(c), "aromatic_C-H", 0.80);
        }
        if self.is_carbonyl(c) {
            // Formyl H: 9.8 on carbon, ~8.05 in formates and formamides.
            let hetero = self.heavy_neighbors(c).count() > 1
                && !self.heavy_neighbors(c).any(|n| self.element(n) == 6);
            let shift = if hetero { 8.05 } else { 9.8 };
            return prediction(shift, "aldehyde_C-H", 0.82);
        }
        if !self.bonded(c, BondOrder::Triple).is_empty() {
            return prediction(2.50, "alkyne_C-H", 0.75);
        }
        if let Some(&partner) = self.bonded(c, BondOrder::Double).first() {
            if self.element(partner) == 7 {
                // Imines 8.4; aldoximes and aldehyde hydrazones 7.4–8.1.
                let hetero = self
                    .heavy_neighbors(partner)
                    .any(|n| matches!(self.element(n), 7 | 8));
                return prediction(if hetero { 7.7 } else { 8.40 }, "imine_C-H", 0.60);
            }
            let gem: f64 = self
                .subs(c, partner)
                .iter()
                .map(|&(s, _)| vinyl_h1(s)[0])
                .sum();
            let vicinal: f64 = self
                .heavy_neighbors(partner)
                .filter(|&n| n != c)
                .map(|n| {
                    let [_, cis, trans] = vinyl_h1(self.sub(partner, n));
                    match self.cis(h, c, partner, n) {
                        Some(true) => cis,
                        Some(false) => trans,
                        None => 0.5 * (cis + trans),
                    }
                })
                .sum();
            return prediction(5.25 + gem + vicinal, "alkene_C-H", 0.70);
        }
        if self.mol.graph[c].hybridization != Hybridization::SP3 {
            return prediction(1.5, "unknown_C-H", 0.40);
        }
        let (column, base, label) = match self.hydrogens(c) {
            4.. => return prediction(0.23, "sp3_methyl", 0.75),
            3 => (0, 0.86, "sp3_methyl"),
            2 => (1, 1.37, "sp3_methylene"),
            _ => (2, 1.50, "sp3_methine"),
        };
        let mut shift = base;
        for a in self.heavy_neighbors(c) {
            let sub = self.sub(c, a);
            shift += alkane_h1(sub)[column][0];
            if sub == Sub::Alkyl {
                shift += self
                    .subs(a, c)
                    .iter()
                    .map(|&(s, _)| alkane_h1(s)[column][1])
                    .sum::<f64>();
            }
        }
        shift += self.smallest_ring(c).map_or(0.0, ring_correction_h1);
        prediction(shift, label, 0.75)
    }

    fn aromatic_proton(&self, c: NodeIndex) -> f64 {
        let Some(ring) = self.aromatic_ring(c) else {
            return 7.34;
        };
        let base = self.heteroaromatic_base(
            ring,
            c,
            7.34,
            [[6.71, 6.23], [7.42, 6.38], [7.31, 7.09]],
            [1.0, 0.85, 0.25],
            [1.25, -0.09, 0.28],
            [0.35, 0.95, 1.05],
        );
        base + Self::ring_positions(ring, c)
            .into_iter()
            .filter(|&(_, d)| d > 0)
            .flat_map(|(at, d)| {
                self.ring_substituents(ring, at)
                    .into_iter()
                    .map(move |(sub, _, fused)| {
                        if fused {
                            FUSED_H1[d - 1]
                        } else {
                            benzene_h1(sub)[d - 1]
                        }
                    })
            })
            .sum::<f64>()
    }

    /// ¹H shift of a hydrogen on O, N, S or another heteroatom.
    ///
    /// Each class has a value for a dilute solution in a solvent that accepts
    /// no hydrogen bond (CDCl₃) and one for DMSO, where the proton is bound to
    /// the solvent. Both are the usual textbook positions of the class.
    pub(super) fn exchangeable_proton(&self, x: NodeIndex) -> Prediction {
        let pick = |[free, bound]: [f64; 2], label: &str, confidence: f64| {
            prediction(if self.accepting { bound } else { free }, label, confidence)
        };
        match self.element(x) {
            8 => self.hydroxyl_proton(x, pick),
            7 => self.nitrogen_proton(x, pick),
            16 => {
                let aryl = self.heavy_neighbors(x).any(|a| self.is_aromatic(a));
                pick(
                    if aryl { [3.4, 5.3] } else { [1.6, 2.4] },
                    "thiol_S-H",
                    0.50,
                )
            }
            // Hydrides: B–H and Si–H near 3.6, P–H near 4 (phosphite 6.8),
            // Ge–H 3.7, Sn–H 4.7.
            5 => prediction(3.0, "other_X-H", 0.30),
            14 | 32 => prediction(3.9, "other_X-H", 0.40),
            15 => {
                let oxide = !self.bonded(x, BondOrder::Double).is_empty();
                prediction(if oxide { 6.8 } else { 3.6 }, "other_X-H", 0.40)
            }
            50 => prediction(4.8, "other_X-H", 0.40),
            _ => prediction(2.0, "other_X-H", 0.30),
        }
    }

    /// Whether a neighbour of the unsaturated carbon `c` other than `from`
    /// carries a C=O that can close a six-membered hydrogen-bond ring.
    fn chelated(&self, c: NodeIndex, from: NodeIndex) -> bool {
        let unsaturated =
            |a: NodeIndex| self.is_aromatic(a) || !self.bonded(a, BondOrder::Double).is_empty();
        self.heavy_neighbors(c)
            .filter(|&a| a != from && self.element(a) == 6 && unsaturated(a))
            .flat_map(|a| self.heavy_neighbors(a).filter(move |&b| b != c))
            .any(|b| {
                self.element(b) == 6
                    && self
                        .bonded(b, BondOrder::Double)
                        .iter()
                        .any(|&o| self.element(o) == 8)
            })
    }

    fn hydroxyl_proton(
        &self,
        o: NodeIndex,
        pick: impl Fn([f64; 2], &str, f64) -> Prediction,
    ) -> Prediction {
        let Some(carrier) = self.heavy_neighbors(o).next() else {
            return pick([1.6, 3.3], "water_O-H", 0.70);
        };
        match self.element(carrier) {
            6 if self.is_carbonyl(carrier) => pick([11.0, 12.5], "carboxylic_acid_O-H", 0.70),
            6 if self.is_aromatic(carrier) => {
                if self.chelated(carrier, o) {
                    pick([11.8, 12.0], "phenol_O-H", 0.65)
                } else {
                    pick([5.5, 9.4], "phenol_O-H", 0.60)
                }
            }
            6 if !self.bonded(carrier, BondOrder::Double).is_empty() => {
                if self.chelated(carrier, o) {
                    pick([14.0, 14.0], "enol_O-H", 0.45)
                } else {
                    pick([6.0, 9.0], "enol_O-H", 0.40)
                }
            }
            7 => pick([8.5, 11.0], "hydroxylamine_O-H", 0.50),
            8 => pick([8.0, 11.3], "hydroperoxide_O-H", 0.50),
            5 => pick([5.5, 8.0], "boronic_acid_O-H", 0.50),
            14 => pick([2.0, 6.0], "silanol_O-H", 0.45),
            15 | 16 => pick([11.0, 11.5], "oxoacid_O-H", 0.45),
            _ => pick([2.5, 4.6], "alcohol_O-H", 0.55),
        }
    }

    fn nitrogen_proton(
        &self,
        n: NodeIndex,
        pick: impl Fn([f64; 2], &str, f64) -> Prediction,
    ) -> Prediction {
        let neighbors: Vec<NodeIndex> = self.heavy_neighbors(n).collect();
        let primary = self.hydrogens(n) > 1;
        let count =
            |test: &dyn Fn(NodeIndex) -> bool| neighbors.iter().filter(|&&a| test(a)).count();
        let carbonyls = count(&|a| self.is_carbonyl(a));
        let aryls = count(&|a| self.is_aromatic(a));
        if self.is_aromatic(n) {
            // Pyrrole and indole 8.1; azoles and lactam N–H 11–12.
            let lactam = carbonyls > 0;
            let azole = self.aromatic_ring(n).is_some_and(|r| {
                r.iter()
                    .filter(|&&a| self.element(NodeIndex::new(a)) == 7)
                    .count()
                    > 1
            });
            return if lactam {
                pick([10.5, 11.5], "aromatic_N-H", 0.55)
            } else if azole {
                pick([10.5, 12.5], "aromatic_N-H", 0.55)
            } else {
                pick([8.2, 11.1], "aromatic_N-H", 0.60)
            };
        }
        if carbonyls > 0 {
            let hydrazide = neighbors.iter().any(|&a| self.element(a) == 7);
            let carbamate = neighbors
                .iter()
                .any(|&a| self.is_carbonyl(a) && self.count(a, 8) == 2);
            let values = if carbonyls > 1 {
                [8.8, 11.0]
            } else if hydrazide {
                [8.5, 10.3]
            } else if aryls > 0 {
                [if carbamate { 6.7 } else { 7.8 }, 9.9]
            } else if carbamate {
                [4.9, 7.0]
            } else if primary {
                [5.8, 7.2]
            } else {
                [6.2, 8.1]
            };
            return pick(values, "amide_N-H", 0.50);
        }
        if self.mol.graph[n].formal_charge > 0 {
            return pick([8.0, 8.2], "ammonium_N-H", 0.45);
        }
        if neighbors
            .iter()
            .any(|&a| self.element(a) == 16 && !self.bonded(a, BondOrder::Double).is_empty())
        {
            let values = match (primary, aryls > 0) {
                (true, _) => [4.9, 7.3],
                (_, true) => [6.9, 10.2],
                _ => [5.0, 7.7],
            };
            return pick(values, "sulfonamide_N-H", 0.50);
        }
        if !self.bonded(n, BondOrder::Double).is_empty() {
            return pick([9.0, 10.0], "imine_N-H", 0.35);
        }
        // N–H conjugated through C=C or C=N: enaminones, amidines, hydrazones.
        let chelated = neighbors
            .iter()
            .any(|&a| self.element(a) == 6 && self.chelated(a, n));
        let imidoyl = neighbors.iter().any(|&a| {
            matches!(self.element(a), 6 | 7)
                && !self.is_aromatic(a)
                && self
                    .bonded(a, BondOrder::Double)
                    .iter()
                    .any(|&b| matches!(self.element(b), 6 | 7))
        });
        let label = if primary {
            "primary_amine_N-H"
        } else {
            "secondary_amine_N-H"
        };
        let values = match (primary, aryls) {
            (true, _) if chelated => [6.2, 7.0],
            (false, _) if chelated => [9.3, 9.5],
            (true, _) if imidoyl => [4.8, 6.3],
            (false, 0) if imidoyl => [5.5, 7.5],
            (false, _) if imidoyl => [7.8, 9.9],
            (true, 1..) => [3.7, 5.3],
            (false, 2..) => [5.8, 8.3],
            (false, 1) => [4.0, 5.8],
            (true, _) => [1.5, 1.8],
            _ => [2.0, 2.2],
        };
        pick(values, label, 0.45)
    }
}
