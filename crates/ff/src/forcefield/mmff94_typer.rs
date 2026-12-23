//! MMFF94 aromaticity perception and atom typing.
//!
//! The rules are those of Halgren's `MMFFSYMB.PAR`, `MMFFAROM.PAR` and
//! `MMFFHDEF.PAR`, with the same order of precedence as RDKit's
//! `MMFFMolProperties`, the reference of the regression fixtures.

use crate::graph::{BondOrder, Hybridization, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use Mmff94AtomType as T;

/// MMFF94 atom types. The discriminant is the official type number, so
/// `t as u8` indexes the published parameter tables.
///
/// Several symbolic MMFF types share one number; each variant documents the
/// environments it covers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Mmff94AtomType {
    /// No MMFF94 type exists for the atom.
    Unknown = 0,
    /// Alkyl carbon.
    CR = 1,
    /// Vinylic or generic sp² carbon.
    CSp2 = 2,
    /// Carbon doubly bonded to N, O, P or S.
    CO = 3,
    /// Acetylenic or allenic carbon.
    CSp = 4,
    /// Hydrogen on carbon or silicon.
    HC = 5,
    /// Divalent oxygen: alcohol, ether, ester or acid –O–.
    OR = 6,
    /// Oxygen doubly bonded to C, N or S.
    O2 = 7,
    /// Amine nitrogen.
    NR = 8,
    /// Imine or azo nitrogen.
    N2 = 9,
    /// Amide or thioamide nitrogen, or N–N=C and N–N=N.
    NAm = 10,
    /// Fluorine.
    F = 11,
    /// Chlorine.
    Cl = 12,
    /// Bromine.
    Br = 13,
    /// Iodine.
    I = 14,
    /// Thiol, sulfide or disulfide sulfur.
    S = 15,
    /// Sulfur doubly bonded to carbon.
    SC = 16,
    /// Sulfoxide sulfur.
    SO = 17,
    /// Sulfone, sulfonamide or sulfate sulfur.
    SO2 = 18,
    /// Silicon.
    SI = 19,
    /// sp³ carbon in a four-membered ring.
    CR4R = 20,
    /// Hydroxyl hydrogen of an alcohol; also the default for O–H.
    HO = 21,
    /// sp³ carbon in a three-membered ring.
    CR3R = 22,
    /// Hydrogen on amine, pyrrole or N-oxide nitrogen.
    HN = 23,
    /// Hydroxyl hydrogen of a carboxylic or phosphorus acid.
    HOCO = 24,
    /// Four-coordinate phosphorus.
    PO = 25,
    /// Three-coordinate phosphorus.
    P = 26,
    /// Hydrogen on imine or azo nitrogen.
    HNC = 27,
    /// Hydrogen on amide, enamine, sulfonamide or other sp² nitrogen.
    HNAm = 28,
    /// Hydroxyl hydrogen of an enol or phenol.
    HOCC = 29,
    /// Olefinic carbon in a four-membered ring.
    CE4R = 30,
    /// Water hydrogen.
    HOH = 31,
    /// Terminal oxygen of carboxylate, nitro, N-oxide, sulfonyl, phosphoryl
    /// or perchlorate groups.
    OX = 32,
    /// Hydroxyl hydrogen on an oxygen bonded to sulfur.
    HOS = 33,
    /// Quaternary ammonium nitrogen.
    NR4 = 34,
    /// Alkoxide, enolate or hydroxide oxygen.
    OM = 35,
    /// Hydrogen on a positively charged nitrogen.
    HNP = 36,
    /// Aromatic carbon in a six-membered ring.
    CB = 37,
    /// Pyridine nitrogen.
    NPYD = 38,
    /// Pyrrole nitrogen.
    NPYL = 39,
    /// Nitrogen conjugated with C=C, C=N, C=P or C≡C: enamine or aniline.
    NC = 40,
    /// Carboxylate or thiocarboxylate carbon.
    CO2M = 41,
    /// Triply bonded nitrogen.
    NSP = 42,
    /// Sulfonamide, sulfonimide, phosphonamide or cyanamide nitrogen.
    NSO = 43,
    /// Thiophene sulfur.
    STHI = 44,
    /// Nitro or nitrate nitrogen.
    NO2 = 45,
    /// Nitroso nitrogen.
    NO = 46,
    /// Terminal azide or diazo nitrogen.
    NAZT = 47,
    /// Divalent nitrogen bonded to a sulfur with one terminal oxygen.
    NSOd = 48,
    /// Oxonium oxygen with three neighbours.
    OP = 49,
    /// Hydrogen on oxonium oxygen.
    HOP = 50,
    /// Oxenium oxygen with a double bond.
    ODP = 51,
    /// Hydrogen on oxenium oxygen.
    HODP = 52,
    /// Central nitrogen of a cumulated system.
    NDN = 53,
    /// Iminium or diazenium nitrogen.
    NPC = 54,
    /// Amidinium nitrogen.
    NCNP = 55,
    /// Guanidinium nitrogen.
    NGDP = 56,
    /// Amidinium or guanidinium carbon.
    CNNP = 57,
    /// Pyridinium nitrogen.
    NPDP = 58,
    /// Furan oxygen.
    OFUR = 59,
    /// Isonitrile carbon.
    CIso = 60,
    /// Isonitrile or diazonium nitrogen.
    NIso = 61,
    /// Deprotonated sulfonamide or other anionic divalent nitrogen.
    NM = 62,
    /// Carbon α to N, O or S in a five-membered heteroaromatic ring.
    C5A = 63,
    /// Carbon β to N, O or S in a five-membered heteroaromatic ring.
    C5B = 64,
    /// Nitrogen α to N, O or S in a five-membered heteroaromatic ring.
    N5A = 65,
    /// Nitrogen β to N, O or S in a five-membered heteroaromatic ring.
    N5B = 66,
    /// sp² N-oxide nitrogen.
    N2OX = 67,
    /// sp³ N-oxide nitrogen.
    N3OX = 68,
    /// Pyridine N-oxide nitrogen.
    NPOX = 69,
    /// Water oxygen.
    OH2 = 70,
    /// Hydrogen on sulfur or phosphorus.
    HS = 71,
    /// Terminal thiolate or thiophosphoryl sulfur.
    SM = 72,
    /// Sulfinate sulfur.
    SMO2 = 73,
    /// Sulfinyl sulfur of a cumulated system (C=S=O).
    SCO = 74,
    /// Two-coordinate phosphorus.
    PC = 75,
    /// Nitrogen of a five-membered heteroaromatic anion.
    N5M = 76,
    /// Perchlorate chlorine.
    ClO4 = 77,
    /// Other carbon of a five-membered heteroaromatic ring.
    C5 = 78,
    /// Other nitrogen of a five-membered heteroaromatic ring.
    N5 = 79,
    /// Carbon between the nitrogens of an imidazolium cation.
    CIMP = 80,
    /// Nitrogen of a cationic five-membered heteroaromatic ring.
    N5P = 81,
    /// N-oxide nitrogen in a five-membered heteroaromatic ring.
    N5OX = 82,
    /// Iron(II) cation.
    Fe2 = 87,
    /// Iron(III) cation.
    Fe3 = 88,
    /// Fluoride anion.
    FM = 89,
    /// Chloride anion.
    ClM = 90,
    /// Bromide anion.
    BrM = 91,
    /// Lithium cation.
    Li = 92,
    /// Sodium cation.
    Na = 93,
    /// Potassium cation.
    K = 94,
    /// Zinc(II) cation.
    Zn = 95,
    /// Calcium cation.
    Ca = 96,
    /// Copper(I) cation.
    Cu1 = 97,
    /// Copper(II) cation.
    Cu2 = 98,
    /// Magnesium cation.
    Mg = 99,
}

/// Names that earlier releases exposed as enum variants. They keep compiling
/// and resolve to the official type each one documented; the numeric value of
/// the old variant is not preserved because it never matched the MMFF94 table.
#[allow(non_upper_case_globals)]
impl Mmff94AtomType {
    /// Hydrogen on an imidazole nitrogen (official type 23).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::HN`")]
    pub const HIM: Self = Self::HN;
    /// Hydrogen on a ring NH (official type 23).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::HN`")]
    pub const HNR: Self = Self::HN;
    /// Hydrogen on phosphorus (official type 5).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::HC`")]
    pub const HP: Self = Self::HC;
    /// Hydrogen on a four-coordinate phosphorus (official type 5).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::HC`")]
    pub const HaP: Self = Self::HC;
    /// Generic uncharged sp² nitrogen (official type 9).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::N2`")]
    pub const NPl: Self = Self::N2;
    /// Delocalised trigonal nitrogen (official type 39).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::NPYL`")]
    pub const NPl3: Self = Self::NPYL;
    /// Pyridine-like nitrogen (official type 38).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::NPYD`")]
    pub const NR2: Self = Self::NPYD;
    /// Nitrogen of an N-oxide (official type 67).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::N2OX`")]
    pub const NdOx: Self = Self::N2OX;
    /// Furan or oxazole oxygen (official type 59).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::OFUR`")]
    pub const O5: Self = Self::OFUR;
    /// Nitro oxygen (official type 32).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::OX`")]
    pub const ON2: Self = Self::OX;
    /// Sulfur bonded to a single oxygen (official type 17).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::SO`")]
    pub const SdO: Self = Self::SO;
    /// Thiol or disulfide sulfur (official type 44).
    #[deprecated(since = "3.2.0", note = "use `Mmff94AtomType::STHI`")]
    pub const Sthi: Self = Self::STHI;
}

/// A molecule with the bond orders MMFF94 works on: a Kekulé structure in
/// which only the bonds of MMFF-aromatic rings are [`BondOrder::Aromatic`].
///
/// MMFF aromaticity is narrower than the one of the parser: only five- and
/// six-membered rings have aromatic types, and tropone, for instance, is not
/// aromatic.
pub(super) struct MmffMolecule {
    /// Molecule with MMFF94 bond orders.
    pub(super) mol: Molecule,
    rings: Vec<Vec<usize>>,
    /// Whether each ring is aromatic.
    aromatic_ring: Vec<bool>,
    aromatic_atom: Vec<bool>,
    /// Neighbours and bond orders of each atom, in the order of the bonds.
    neighbors: Vec<Vec<(usize, BondOrder)>>,
    /// Sum of the Kekulé bond orders of each atom.
    valence: Vec<usize>,
}

impl MmffMolecule {
    pub(super) fn new(mol: &Molecule) -> Self {
        let mol = crate::rings::kekulized(mol).unwrap_or_else(|| mol.clone());
        let rings: Vec<Vec<usize>> = crate::rings::sssr::compute_sssr(&mol)
            .rings
            .into_iter()
            .map(|r| r.atoms)
            .collect();
        let neighbors = neighbor_lists(&mol);
        let valence = neighbors
            .iter()
            .map(|bonds| {
                bonds
                    .iter()
                    .map(|(_, order)| match order {
                        BondOrder::Double => 2,
                        BondOrder::Triple => 3,
                        _ => 1,
                    })
                    .sum()
            })
            .collect();
        let mut out = Self {
            aromatic_ring: vec![false; rings.len()],
            aromatic_atom: vec![false; mol.graph.node_count()],
            neighbors,
            valence,
            mol,
            rings,
        };
        out.perceive_aromaticity();
        out
    }

    fn z(&self, atom: usize) -> u8 {
        self.mol.graph[NodeIndex::new(atom)].element
    }

    fn charge(&self, atom: usize) -> i8 {
        self.mol.graph[NodeIndex::new(atom)].formal_charge
    }

    fn degree(&self, atom: usize) -> usize {
        self.neighbors[atom].len()
    }

    fn ids(&self, atom: usize) -> impl Iterator<Item = usize> + '_ {
        self.neighbors[atom].iter().map(|&(n, _)| n)
    }

    /// Whether `atom` has element `z` and `degree` neighbours.
    fn is(&self, atom: usize, z: u8, degree: usize) -> bool {
        self.z(atom) == z && self.degree(atom) == degree
    }

    /// Number of neighbours with element `z` and `degree` neighbours.
    fn count(&self, atom: usize, z: u8, degree: usize) -> usize {
        self.ids(atom).filter(|&n| self.is(n, z, degree)).count()
    }

    /// Whether `atom` has a double bond to an atom of one of `elements`.
    fn double_to(&self, atom: usize, elements: &[u8]) -> bool {
        self.neighbors[atom]
            .iter()
            .any(|&(n, ref order)| *order == BondOrder::Double && elements.contains(&self.z(n)))
    }

    fn in_ring(&self, atom: usize, size: usize) -> bool {
        self.rings
            .iter()
            .any(|r| r.len() == size && r.contains(&atom))
    }

    fn in_aromatic_ring(&self, atom: usize, size: usize) -> bool {
        self.rings
            .iter()
            .zip(&self.aromatic_ring)
            .any(|(r, &aromatic)| aromatic && r.len() == size && r.contains(&atom))
    }

    fn share_five_ring(&self, a: usize, b: usize) -> bool {
        self.rings
            .iter()
            .any(|r| r.len() == 5 && r.contains(&a) && r.contains(&b))
    }

    fn is_n_oxide(&self, atom: usize) -> bool {
        self.z(atom) == 7 && self.degree(atom) >= 3 && self.count(atom, 8, 1) > 0
    }

    /// Apply Hückel's rule to one ring at a time, repeating until no ring
    /// changes.
    ///
    /// RDKit stops as soon as every ring atom has been visited, so there the
    /// central ring of triphenylene is aromatic for some atom orders only; here
    /// it always is.
    fn perceive_aromaticity(&mut self) {
        let mut decided = vec![false; self.mol.graph.node_count()];
        let in_any_ring: Vec<bool> = (0..decided.len())
            .map(|a| self.rings.iter().any(|r| r.contains(&a)))
            .collect();
        loop {
            let before = (decided.clone(), self.aromatic_ring.clone());
            for ring in 0..self.rings.len() {
                let Some(electrons) = self.pi_electrons(ring, &decided, &in_any_ring) else {
                    continue;
                };
                let atoms = self.rings[ring].clone();
                for &atom in &atoms {
                    decided[atom] = true;
                }
                let planar = atoms.iter().all(|&a| {
                    !matches!(self.z(a), 6 | 7)
                        || self.mol.graph[NodeIndex::new(a)].hybridization == Hybridization::SP2
                });
                if planar && electrons > 2 && (electrons - 2) % 4 == 0 {
                    self.aromatic_ring[ring] = true;
                    for atom in atoms {
                        self.aromatic_atom[atom] = true;
                    }
                }
            }
            if (&decided, &self.aromatic_ring) == (&before.0, &before.1) {
                break;
            }
        }
        for (ring, _) in self
            .rings
            .iter()
            .zip(&self.aromatic_ring)
            .filter(|(_, &aromatic)| aromatic)
        {
            for i in 0..ring.len() {
                let (a, b) = (ring[i], ring[(i + 1) % ring.len()]);
                if let Some(edge) = self
                    .mol
                    .graph
                    .find_edge(NodeIndex::new(a), NodeIndex::new(b))
                {
                    self.mol.graph[edge].order = BondOrder::Aromatic;
                }
            }
        }
        self.neighbors = neighbor_lists(&self.mol);
    }

    /// π electrons of a ring, `None` while they depend on a ring that has not
    /// been examined yet.
    fn pi_electrons(&self, ring: usize, decided: &[bool], in_any_ring: &[bool]) -> Option<usize> {
        let ring = &self.rings[ring];
        let mut electrons = 0;
        let mut lone_pair_donor = false;
        let mut exocyclic_double_bond = false;
        for (i, &atom) in ring.iter().enumerate() {
            let next = ring[(i + 1) % ring.len()];
            lone_pair_donor |= matches!(self.z(atom), 7 | 8) || self.is(atom, 16, 2);
            if self.neighbors[atom].contains(&(next, BondOrder::Double)) {
                electrons += 2;
                continue;
            }
            if self.z(atom) != 6 && !(self.z(atom) == 7 && self.valence[atom] == 4) {
                continue;
            }
            for (nb, order) in &self.neighbors[atom] {
                if ring.contains(nb) || *order == BondOrder::Single {
                    continue;
                }
                if in_any_ring[*nb] && !decided[*nb] {
                    return None;
                }
                if *order == BondOrder::Double {
                    if self.aromatic_atom[*nb] {
                        electrons += 1;
                    } else {
                        exocyclic_double_bond = true;
                    }
                }
            }
        }
        // Pyrrole, furan, thiophene: the heteroatom gives its lone pair.
        if lone_pair_donor && !exocyclic_double_bond && ring.len() % 2 == 1 {
            electrons += 2;
        }
        Some(electrons)
    }

    /// Atom type of every atom.
    pub(super) fn atom_types(&self) -> Vec<Mmff94AtomType> {
        let n = self.mol.graph.node_count();
        let mut types: Vec<_> = (0..n)
            .map(|a| {
                if self.z(a) == 1 {
                    T::Unknown
                } else {
                    self.heavy_type(a)
                }
            })
            .collect();
        for atom in (0..n).filter(|&a| self.z(a) == 1) {
            types[atom] = self.hydrogen_type(atom, &types);
        }
        types
    }

    fn heavy_type(&self, atom: usize) -> Mmff94AtomType {
        let mut found = None;
        if self.in_aromatic_ring(atom, 5) {
            found = self.five_ring_type(atom);
        }
        if found.is_none() && self.in_aromatic_ring(atom, 6) {
            found = match self.z(atom) {
                6 => Some(T::CB),
                7 if self.is_n_oxide(atom) => Some(T::NPOX),
                7 if self.degree(atom) == 3 => Some(T::NPDP),
                7 => Some(T::NPYD),
                _ => None,
            };
        }
        found.unwrap_or_else(|| self.non_aromatic_type(atom))
    }

    fn five_ring_type(&self, atom: usize) -> Option<Mmff94AtomType> {
        match self.z(atom) {
            8 => return Some(T::OFUR),
            16 => return Some(T::STHI),
            6 | 7 => {}
            _ => return None,
        }
        // Lone-pair donors next to the atom (α) and one bond further (β).
        let is_donor = |a: usize| {
            self.share_five_ring(atom, a)
                && (matches!(self.z(a), 8 | 16) || (self.is(a, 7, 3) && !self.is_n_oxide(a)))
        };
        let (mut alpha, mut beta) = (Vec::new(), Vec::new());
        for nb in self.ids(atom).filter(|&a| self.in_aromatic_ring(a, 5)) {
            if is_donor(nb) {
                alpha.push(nb);
            }
            beta.extend(
                self.ids(nb)
                    .filter(|&a| a != atom && self.in_aromatic_ring(a, 5) && is_donor(a)),
            );
        }
        let has_chalcogen = |v: &[usize]| v.iter().any(|&a| self.z(a) != 7);
        let is_alpha = !alpha.is_empty() && (beta.is_empty() || has_chalcogen(&alpha));
        let is_beta = !beta.is_empty() && (alpha.is_empty() || has_chalcogen(&beta));

        if self.z(atom) == 7 {
            return Some(if self.is_n_oxide(atom) {
                T::N5OX
            } else if alpha.is_empty() && beta.is_empty() {
                if self.degree(atom) == 3 {
                    T::NPYL
                } else {
                    T::N5M
                }
            } else if self.degree(atom) == 3 && alpha.len() != beta.len() {
                T::N5P
            } else if is_alpha {
                T::N5A
            } else if is_beta {
                T::N5B
            } else {
                T::N5
            });
        }

        if beta.is_empty() {
            let nitrogens: Vec<usize> = self.ids(atom).filter(|&a| self.is(a, 7, 3)).collect();
            let in_five = nitrogens
                .iter()
                .filter(|&&a| self.in_aromatic_ring(a, 5))
                .count();
            let cationic = nitrogens
                .iter()
                .any(|&a| self.charge(a) > 0 && !self.is_n_oxide(a));
            let in_six = nitrogens.iter().any(|&a| self.in_aromatic_ring(a, 6));
            if cationic && !in_six && matches!((nitrogens.len(), in_five), (2, 1..) | (3, 2)) {
                return Some(T::CIMP);
            }
        }
        if alpha.len() == beta.len() {
            let general = if alpha.is_empty() {
                let in_benzene = self.ids(atom).all(|a| self.z(a) == 6 && self.in_ring(a, 6));
                let ring_is_aromatic = self
                    .ids(atom)
                    .all(|a| !self.share_five_ring(atom, a) || self.aromatic_atom[a]);
                !in_benzene && ring_is_aromatic
            } else {
                let same_ring = alpha
                    .iter()
                    .any(|&a| beta.iter().any(|&b| self.share_five_ring(a, b)));
                !same_ring || !(has_chalcogen(&alpha) || has_chalcogen(&beta))
            };
            if general {
                return Some(T::C5);
            }
        }
        if is_alpha {
            Some(T::C5A)
        } else if is_beta {
            Some(T::C5B)
        } else {
            None
        }
    }

    fn non_aromatic_type(&self, atom: usize) -> Mmff94AtomType {
        let degree = self.degree(atom);
        match (self.z(atom), degree) {
            (6, _) => self.carbon_type(atom),
            (7, _) => self.nitrogen_type(atom),
            (8, _) => self.oxygen_type(atom),
            (14, _) => T::SI,
            (15, 4) => T::PO,
            (15, 3) => T::P,
            (15, 2) => T::PC,
            (16, _) => self.sulfur_type(atom),
            (9, 1) => T::F,
            (17, 1) => T::Cl,
            (17, 4) if self.ids(atom).all(|a| self.z(a) == 8) => T::ClO4,
            (35, 1) => T::Br,
            (53, 1) => T::I,
            (9, 0) => T::FM,
            (17, 0) => T::ClM,
            (35, 0) => T::BrM,
            (3, 0) => T::Li,
            (11, 0) => T::Na,
            (12, 0) => T::Mg,
            (19, 0) => T::K,
            (20, 0) => T::Ca,
            (26, 0) if self.charge(atom) == 2 => T::Fe2,
            (26, 0) if self.charge(atom) == 3 => T::Fe3,
            (29, 0) if self.charge(atom) == 1 => T::Cu1,
            (29, 0) if self.charge(atom) == 2 => T::Cu2,
            (30, 0) => T::Zn,
            _ => T::Unknown,
        }
    }

    fn carbon_type(&self, atom: usize) -> Mmff94AtomType {
        match self.degree(atom) {
            4 if self.in_ring(atom, 3) => T::CR3R,
            4 if self.in_ring(atom, 4) => T::CR4R,
            4 => T::CR,
            3 => {
                let imine = self.neighbors[atom]
                    .iter()
                    .any(|&(a, ref order)| *order == BondOrder::Double && self.is(a, 7, 2));
                if self.count(atom, 7, 3) >= 2 && !imine && self.double_to(atom, &[7]) {
                    T::CNNP
                } else if self.count(atom, 8, 1) == 2 || self.count(atom, 16, 1) == 2 {
                    T::CO2M
                } else if self.in_ring(atom, 4) && self.double_to(atom, &[6]) {
                    T::CE4R
                } else if self.double_to(atom, &[7, 8, 15, 16]) {
                    T::CO
                } else {
                    T::CSp2
                }
            }
            2 => T::CSp,
            1 => T::CIso,
            _ => T::Unknown,
        }
    }

    fn nitrogen_type(&self, atom: usize) -> Mmff94AtomType {
        let terminal_oxygens = self.count(atom, 8, 1);
        let valence = self.valence[atom];
        let mut sulfonamide = valence >= 3
            && self
                .ids(atom)
                .any(|a| matches!(self.z(a), 15 | 16) && self.count(a, 8, 1) >= 2);
        match self.degree(atom) {
            4 if terminal_oxygens > 0 => return T::N3OX,
            4 => return T::NR4,
            3 => {
                if valence >= 4 {
                    if terminal_oxygens == 1 {
                        return T::N2OX;
                    }
                    if terminal_oxygens >= 2 {
                        return T::NO2;
                    }
                    let iminium = self.neighbors[atom].iter().any(|&(a, ref order)| {
                        *order == BondOrder::Double
                            && (self.z(a) == 7
                                || (self.z(a) == 6
                                    && !self.ids(a).any(|b| b != atom && self.is(b, 7, 3))))
                    });
                    if iminium {
                        return T::NPC;
                    }
                }
                if valence >= 3 {
                    if let Some(found) = self.conjugated_nitrogen_type(atom, &mut sulfonamide) {
                        return found;
                    }
                }
            }
            2 => {
                if valence == 4 {
                    let triple = self.neighbors[atom]
                        .iter()
                        .any(|(_, order)| *order == BondOrder::Triple);
                    return if triple { T::NIso } else { T::NDN };
                }
                if valence == 3 {
                    if self.double_to(atom, &[6, 7]) {
                        return T::N2;
                    }
                    if self.double_to(atom, &[8]) && terminal_oxygens == 1 {
                        return T::NO;
                    }
                }
                if self
                    .ids(atom)
                    .any(|a| self.z(a) == 16 && self.count(a, 8, 1) == 1)
                {
                    return T::NSOd;
                }
                if !sulfonamide {
                    return T::NM;
                }
            }
            1 => {
                let (nb, order) = &self.neighbors[atom][0];
                if *order == BondOrder::Triple {
                    return T::NSP;
                }
                if self.is(*nb, 7, 2) && self.ids(*nb).any(|a| self.is(a, 7, 2) || self.is(a, 6, 3))
                {
                    return T::NAZT;
                }
            }
            _ => {}
        }
        if sulfonamide {
            T::NSO
        } else {
            T::NR
        }
    }

    /// Types of a three-coordinate nitrogen next to a π system. Sets
    /// `sulfonamide` for cyanamides, which share that type.
    fn conjugated_nitrogen_type(
        &self,
        atom: usize,
        sulfonamide: &mut bool,
    ) -> Option<Mmff94AtomType> {
        let on_benzene = self
            .ids(atom)
            .any(|a| self.z(a) == 6 && self.aromatic_atom[a] && self.in_ring(a, 6));
        let mut amide = false;
        let mut hydrazone = false;
        let mut amidinium = false;
        let mut guanidinium = false;
        // Elements bonded to a neighbouring carbon by a double or triple bond.
        let mut double_element = 0;
        let mut triple_element = 0;
        let mut heteroaromatic = false;
        for nb in self.ids(atom) {
            if self.z(nb) == 6 {
                amide |= self.double_to(nb, &[8, 16]);
                for (a, order) in &self.neighbors[nb] {
                    let conjugated = match order {
                        BondOrder::Double => true,
                        BondOrder::Aromatic => {
                            self.z(*a) == 6
                                || (self.z(*a) == 7
                                    && self.rings.iter().filter(|r| r.contains(a)).count() == 1)
                        }
                        _ => false,
                    };
                    if conjugated {
                        double_element = self.z(*a);
                    }
                    if *order == BondOrder::Triple {
                        triple_element = self.z(*a);
                    }
                }
                heteroaromatic = self
                    .ids(nb)
                    .any(|a| self.aromatic_atom[a] && matches!(self.z(a), 8 | 16));
                if double_element == 7 {
                    let amines: Vec<usize> = self.ids(nb).filter(|&a| self.is(a, 7, 3)).collect();
                    let amine_count = amines
                        .iter()
                        .filter(|&&a| self.ids(a).filter(|&o| self.z(o) == 8).count() < 2)
                        .count();
                    let imine = self.neighbors[nb].iter().any(|&(a, ref order)| {
                        self.is(a, 7, 2) && matches!(order, BondOrder::Double | BondOrder::Aromatic)
                    });
                    let in_aromatic_six = !amines.is_empty() && self.in_aromatic_ring(nb, 6);
                    amidinium |= amine_count == 2
                        && !imine
                        && !in_aromatic_six
                        && amines.iter().any(|&a| self.charge(a) == 1);
                    guanidinium |= amine_count == 3;
                }
            } else if self.z(nb) == 7 && !on_benzene {
                for (a, order) in &self.neighbors[nb] {
                    if *order != BondOrder::Double {
                        continue;
                    }
                    hydrazone |= match self.z(*a) {
                        6 => !self
                            .ids(*a)
                            .any(|b| b != nb && matches!(self.z(b), 7 | 8 | 16)),
                        7 => true,
                        _ => false,
                    };
                }
            }
        }
        *sulfonamide |= triple_element == 7;
        if amidinium {
            return Some(T::NCNP);
        }
        if guanidinium {
            return Some(T::NGDP);
        }
        if *sulfonamide {
            return None;
        }
        if !amide
            && ((!heteroaromatic && on_benzene)
                || matches!(double_element, 6 | 7 | 15)
                || triple_element == 6)
        {
            return Some(T::NC);
        }
        (amide || hydrazone).then_some(T::NAm)
    }

    fn oxygen_type(&self, atom: usize) -> Mmff94AtomType {
        match self.degree(atom) {
            3 => return T::OP,
            2 if self.valence[atom] == 3 => return T::ODP,
            2 if self.ids(atom).all(|a| self.z(a) == 1) => return T::OH2,
            2 => return T::OR,
            1 => {}
            _ => return T::Unknown,
        }
        let (nb, order) = &self.neighbors[atom][0];
        let nb = *nb;
        let double = *order == BondOrder::Double;
        let single = *order == BondOrder::Single;
        let terminal_oxygens = self.count(nb, 8, 1);
        match self.z(nb) {
            1 => T::OM,
            6 if single && terminal_oxygens == 1 => T::OM,
            6 if terminal_oxygens == 2 => T::OX,
            6 if double => T::O2,
            7 if single
                && terminal_oxygens == 1
                && (self.degree(nb) == 2 || self.valence[nb] == 3) =>
            {
                T::OM
            }
            7 if terminal_oxygens >= 2 || self.valence[nb] == 4 => T::OX,
            7 if double => T::O2,
            16 => {
                let equivalent = terminal_oxygens + self.count(nb, 7, 2);
                if double && equivalent == 1 && self.count(nb, 16, 1) != 1 {
                    T::O2
                } else {
                    T::OX
                }
            }
            15 | 17 => T::OX,
            _ => T::Unknown,
        }
    }

    fn sulfur_type(&self, atom: usize) -> Mmff94AtomType {
        match self.degree(atom) {
            degree @ (3 | 4) => {
                let double_carbon = self.double_to(atom, &[6]);
                let oxygens = self.count(atom, 8, 1) + self.count(atom, 7, 2);
                let sulfurs = self.count(atom, 16, 1);
                if degree == 4 || (oxygens == 2 && double_carbon) {
                    T::SO2
                } else if (oxygens >= 1 && sulfurs >= 1) || (oxygens == 2 && !double_carbon) {
                    T::SMO2
                } else {
                    T::SO
                }
            }
            2 if self.double_to(atom, &[8]) => T::SCO,
            2 => T::S,
            1 => {
                let nb = self.neighbors[atom][0].0;
                if self.double_to(atom, &[6]) && self.count(nb, 16, 1) != 2 {
                    T::SC
                } else {
                    T::SM
                }
            }
            _ => T::Unknown,
        }
    }

    fn hydrogen_type(&self, atom: usize, types: &[Mmff94AtomType]) -> Mmff94AtomType {
        let Some(parent) = self.ids(atom).next() else {
            return T::Unknown;
        };
        match (self.z(parent), types[parent]) {
            (6 | 14, _) => T::HC,
            (7, T::NR | T::NPYL | T::NM | T::N2OX | T::N3OX) => T::HN,
            (7, T::NR4 | T::NPC | T::NCNP | T::NGDP | T::NPDP | T::N5P) => T::HNP,
            (7, T::N2) => T::HNC,
            (7, _) => T::HNAm,
            (8, T::OP) => T::HOP,
            (8, T::ODP) => T::HODP,
            (8, T::OH2) => T::HOH,
            (8, T::OR) => {
                let (mut acid, mut enol, mut sulfur) = (false, false, false);
                for nb in self.ids(parent) {
                    match self.z(nb) {
                        15 => acid = true,
                        16 => sulfur = true,
                        6 => {
                            acid |= self.double_to(nb, &[8]);
                            enol |= self.neighbors[nb].iter().any(|&(a, ref order)| {
                                matches!(self.z(a), 6 | 7)
                                    && matches!(order, BondOrder::Double | BondOrder::Aromatic)
                            });
                        }
                        _ => {}
                    }
                }
                if acid {
                    T::HOCO
                } else if enol {
                    T::HOCC
                } else if sulfur {
                    T::HOS
                } else {
                    T::HO
                }
            }
            (8, _) => T::HO,
            (15 | 16, _) => T::HS,
            _ => T::Unknown,
        }
    }
}

fn neighbor_lists(mol: &Molecule) -> Vec<Vec<(usize, BondOrder)>> {
    let mut lists = vec![Vec::new(); mol.graph.node_count()];
    for edge in mol.graph.edge_references() {
        let (a, b) = (edge.source().index(), edge.target().index());
        lists[a].push((b, edge.weight().order));
        lists[b].push((a, edge.weight().order));
    }
    lists
}

/// MMFF94 types of all atoms, parallel to the atom indices.
///
/// Atoms without an MMFF94 type are [`Mmff94AtomType::Unknown`].
pub fn assign_all_mmff94_types(mol: &Molecule) -> Vec<Mmff94AtomType> {
    MmffMolecule::new(mol).atom_types()
}

/// MMFF94 type of one atom. To type a whole molecule, use
/// [`assign_all_mmff94_types`]: both perceive the full molecule.
pub fn assign_mmff94_type_smarts(mol: &Molecule, atom_idx: usize) -> Mmff94AtomType {
    assign_all_mmff94_types(mol)[atom_idx]
}

/// Official MMFF94 type number, as used by the published parameter tables.
pub fn mmff94_official_type(t: Mmff94AtomType) -> u8 {
    t as u8
}

/// Whether the MMFF94 atom typer has a type for some form of element `z`:
/// H, C, N, O, F, Si, P, S, Cl, Br and I in molecules, and Li, Na, Mg, K, Ca,
/// Fe, Cu and Zn as free cations.
pub fn is_mmff94_supported(z: u8) -> bool {
    matches!(z, 1 | 3 | 6..=9 | 11 | 12 | 14..=17 | 19 | 20 | 26 | 29 | 30 | 35 | 53)
}

#[cfg(test)]
mod legacy_names {
    use super::Mmff94AtomType as T;

    #[test]
    #[allow(deprecated)]
    fn names_from_earlier_releases_still_resolve() {
        for (old, official) in [
            (T::HIM, 23),
            (T::HNR, 23),
            (T::HP, 5),
            (T::HaP, 5),
            (T::NPl, 9),
            (T::NPl3, 39),
            (T::NR2, 38),
            (T::NdOx, 67),
            (T::O5, 59),
            (T::ON2, 32),
            (T::SdO, 17),
            (T::Sthi, 44),
        ] {
            assert_eq!(old as u8, official);
        }
        // Usable in patterns, like a variant.
        assert!(matches!(T::HN, T::HNR));
    }
}
