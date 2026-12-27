//! pKa of acidic and basic sites from linear free-energy relationships.
//!
//! Every class of site has a published equation `pKa = pKa₀ − ρ Σσ`: the Taft equations for
//! groups on saturated carbon (inductive constants σ*) and the Hammett equations for groups on
//! an aromatic ring (σ of the ortho, meta and para positions). The constants are those of
//! D. D. Perrin, B. Dempsey and E. P. Serjeant, *pKa Prediction for Organic Acids and Bases*
//! (1981), and C. Hansch, A. Leo and R. W. Taft, *Chem. Rev.* 91, 165 (1991).

use super::{EmpiricalPkaResult, EmpiricalPkaSite};
use crate::graph::{BondOrder, Hybridization, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;

mod other_sites;
mod ring_bases;
mod weak_acids;

/// How far an inductive effect is followed, in bonds; each saturated carbon keeps 40 % of it.
const INDUCTIVE_RANGE: usize = 6;
const INDUCTIVE_TRANSMISSION: f64 = 0.4;
/// The same for the pKa of amines, whose losses each carbon halves.
const AMINE_TRANSMISSION: f64 = 0.5;
/// σ of a nitrogen in a ring fused to that of the site: 1,5-naphthyridine 2.9, quinoline 4.9.
const FUSED_AZA_SIGMA: f64 = 0.3;
/// σ* of hydrogen on the Taft scale, where methyl is zero.
const SIGMA_STAR_HYDROGEN: f64 = 0.49;

/// The site a ring substituent acts on. The ortho effect, and the direct conjugation of a para
/// acceptor with the lone pair, depend on it.
#[derive(Clone, Copy, PartialEq)]
enum RingSite {
    Acid,
    Phenol,
    Aniline,
    Pyridine,
}

/// Hammett constants of a substituent.
struct Hammett {
    meta: f64,
    para: f64,
    /// Para constant in conjugation with an oxygen or nitrogen lone pair (σp⁻).
    para_minus: f64,
    /// Apparent ortho constants for benzoic acids, phenols, anilines and pyridines.
    ortho: [f64; 4],
}

struct Graph<'a>(&'a Molecule);

impl Graph<'_> {
    fn element(&self, atom: usize) -> u8 {
        self.0.graph[NodeIndex::new(atom)].element
    }

    fn charge(&self, atom: usize) -> i32 {
        i32::from(self.0.graph[NodeIndex::new(atom)].formal_charge)
    }

    fn bonds(&self, atom: usize) -> impl Iterator<Item = (usize, BondOrder)> + '_ {
        let atom = NodeIndex::new(atom);
        self.0.graph.edges(atom).map(move |edge| {
            let other = if edge.source() == atom {
                edge.target()
            } else {
                edge.source()
            };
            (other.index(), edge.weight().order)
        })
    }

    fn neighbors(&self, atom: usize) -> impl Iterator<Item = usize> + '_ {
        self.bonds(atom).map(|(other, _)| other)
    }

    fn hydrogens(&self, atom: usize) -> usize {
        self.neighbors(atom)
            .filter(|&n| self.element(n) == 1)
            .count()
    }

    fn is_aromatic(&self, atom: usize) -> bool {
        self.bonds(atom)
            .any(|(_, order)| order == BondOrder::Aromatic)
    }

    fn doubly_bonded(&self, atom: usize, element: u8) -> usize {
        self.bonds(atom)
            .filter(|&(n, order)| order == BondOrder::Double && self.element(n) == element)
            .count()
    }

    /// Oxygens of a nitro, sulfonyl or phosphoryl group, however its charges are drawn.
    fn terminal_oxygens(&self, atom: usize) -> usize {
        self.neighbors(atom)
            .filter(|&n| self.element(n) == 8 && self.neighbors(n).count() == 1)
            .count()
    }

    fn has_bond(&self, atom: usize, order: BondOrder) -> bool {
        self.bonds(atom).any(|(_, o)| o == order)
    }

    /// Taft constant of the group that starts at `atom`, seen from `path.last()`.
    fn sigma_star(&self, atom: usize, path: &mut Vec<usize>) -> f64 {
        let from = path[path.len() - 1];
        let carbonyl = |atom: usize| self.element(atom) == 6 && self.doubly_bonded(atom, 8) > 0;
        let others = |element: u8| {
            self.neighbors(atom)
                .filter(|&n| n != from && self.element(n) == element)
                .count()
        };
        match self.element(atom) {
            1 => SIGMA_STAR_HYDROGEN,
            9 => 3.21,
            17 => 2.96,
            35 => 2.84,
            53 => 2.46,
            8 if self.charge(atom) < 0 => 0.0,
            8 if self.hydrogens(atom) > 0 => 1.34,
            8 if self.neighbors(atom).any(|n| n != from && carbonyl(n)) => 2.56,
            8 if self
                .neighbors(atom)
                .any(|n| n != from && self.is_aromatic(n)) =>
            {
                2.43
            }
            8 => 1.81,
            34 => 1.5,
            // Diethyl aminomethylphosphonate loses 3.5 against methylamine.
            15 if self.terminal_oxygens(atom) > 0
                && self.neighbors(atom).all(|n| self.charge(n) >= 0) =>
            {
                2.4
            }
            16 => match self.terminal_oxygens(atom) {
                0 => 1.6,
                1 => 2.88,
                _ => 3.68,
            },
            7 if self.terminal_oxygens(atom) >= 2 => 4.25,
            7 if self.charge(atom) > 0 && !self.is_aromatic(atom) => 3.76,
            7 if self.neighbors(atom).any(|n| n != from && carbonyl(n)) => 1.40,
            7 => 0.62,
            6 if self.has_bond(atom, BondOrder::Triple) => {
                if others(7) > 0 {
                    3.30
                } else if self
                    .bonds(atom)
                    .any(|(n, order)| order == BondOrder::Triple && self.hydrogens(n) == 0)
                {
                    1.35 // C≡C with a group at the other end
                } else {
                    2.18
                }
            }
            6 if carbonyl(atom) => {
                let ionised = self
                    .neighbors(atom)
                    .any(|n| self.element(n) == 8 && self.charge(n) < 0);
                if ionised {
                    -0.15 // from CH2CO2⁻, −0.06
                } else if others(8) > 1 {
                    2.04
                } else {
                    1.65
                }
            }
            6 if self.is_aromatic(atom) => 0.60,
            // An amidine or a thioamide attracts as the amide.
            6 if self.doubly_bonded(atom, 16) > 0
                || self.doubly_bonded(atom, 7) > 0 && others(7) > 1 =>
            {
                1.65
            }
            6 if self.has_bond(atom, BondOrder::Double) => 0.40,
            6 => self.sigma_star_saturated(atom, path),
            _ => 0.0,
        }
    }

    fn sigma_star_saturated(&self, atom: usize, path: &mut Vec<usize>) -> f64 {
        if path.len() >= INDUCTIVE_RANGE {
            return 0.0;
        }
        path.push(atom);
        let mut alkyl = 0.0;
        let mut polar = 0.0;
        for next in self.neighbors(atom) {
            if self.element(next) == 1 || path.contains(&next) {
                continue;
            }
            let saturated = self.element(next) == 6
                && !self
                    .bonds(next)
                    .any(|(_, order)| order != BondOrder::Single);
            if saturated {
                alkyl -= 0.1;
            }
            polar += INDUCTIVE_TRANSMISSION * self.sigma_star(next, path);
        }
        path.pop();
        // Several acceptors on one carbon are worth less than their sum: 1.1, 2.0 and 2.6 for
        // CH2F, CHF2 and CF3.
        let polar = if polar > 0.0 {
            polar * (1.0 - 0.08 * polar.min(5.0))
        } else {
            polar
        };
        // The alkyl term is that of the first carbon only; further ones add nothing measurable.
        if path.len() == 1 {
            alkyl + polar
        } else {
            polar
        }
    }

    /// Σσ* of the groups on `atom` except those in `skip`.
    fn sum_sigma_star(&self, atom: usize, skip: &[usize]) -> f64 {
        self.neighbors(atom)
            .filter(|n| !skip.contains(n))
            .map(|n| self.sigma_star(n, &mut vec![atom]))
            .sum()
    }

    /// Hammett constants of the substituent that starts at `atom` on the ring atom `ring`.
    fn hammett(&self, atom: usize, ring: usize) -> Hammett {
        let same = |meta, para, ortho| Hammett {
            meta,
            para,
            para_minus: para,
            ortho,
        };
        let with = |meta, para, para_minus, ortho| Hammett {
            meta,
            para,
            para_minus,
            ortho,
        };
        let acyl =
            |n: usize| self.element(n) == 6 && (self.doubly_bonded(n, 8) > 0 || self.is_lactim(n));
        let count_fluorines = |atom: usize| {
            self.neighbors(atom)
                .filter(|&n| self.element(n) == 9)
                .count()
        };
        let fluorines = count_fluorines(atom);
        let fluoroalkyl = self
            .neighbors(atom)
            .any(|n| n != ring && self.element(n) == 6 && count_fluorines(n) >= 2);
        match self.element(atom) {
            9 => same(0.34, 0.06, [0.93, 0.54, 0.47, 0.79]),
            17 => same(0.37, 0.23, [1.26, 0.68, 0.67, 0.79]),
            35 => same(0.39, 0.23, [1.35, 0.70, 0.71, 0.74]),
            53 => same(0.35, 0.18, [1.34, 0.63, 0.70, 0.58]),
            // 3-Methyl-4-pyrimidone 1.8 needs the larger para constant.
            8 if self.has_bond(atom, BondOrder::Double) => {
                with(0.35, 0.60, 0.35, [0.7, 0.55, 0.6, 0.47])
            }
            8 if fluoroalkyl => same(0.38, 0.35, [0.9, 0.6, 0.75, 0.7]),
            16 if self.has_bond(atom, BondOrder::Double) => same(0.6, 0.6, [0.9, 0.7, 0.8, 0.7]),
            16 if fluoroalkyl => same(0.40, 0.50, [1.0, 0.7, 0.8, 0.8]),
            16 if fluorines >= 5 => same(0.61, 0.68, [1.5, 1.1, 1.3, 1.2]),
            8 if self.charge(atom) < 0 => same(-0.47, -0.81, [-0.5, -0.9, -0.9, -0.9]),
            8 if self.hydrogens(atom) > 0 => same(0.12, -0.37, [1.22, 0.23, -0.04, 0.3]),
            8 => same(0.12, -0.27, [0.12, 0.0, 0.02, 0.33]),
            7 if self.terminal_oxygens(atom) >= 2 => {
                with(0.71, 0.78, 1.25, [2.03, 1.24, 1.68, 1.3])
            }
            // Nitroso and azo groups are acceptors in spite of their lone pair.
            7 if self.doubly_bonded(atom, 8) > 0 => with(0.62, 0.91, 1.60, [1.5, 1.2, 1.7, 1.2]),
            7 if self.doubly_bonded(atom, 7) > 0 => with(0.32, 0.39, 0.69, [0.8, 0.6, 0.8, 0.6]),
            7 if self.charge(atom) > 0 => same(0.86, 0.70, [2.1, 1.1, 1.3, 1.3]),
            7 if self.neighbors(atom).any(acyl) => same(0.21, 0.0, [0.6, 0.3, 0.3, 0.2]),
            7 if self.hydrogens(atom) == 2 => same(-0.16, -0.66, [-0.6, -0.1, 0.0, -0.27]),
            7 => same(-0.18, -0.80, [-0.6, -0.1, 0.0, -0.3]),
            16 => match self.terminal_oxygens(atom) {
                0 => same(0.17, 0.05, [0.5, 0.3, 0.3, 0.3]),
                1 => with(0.52, 0.49, 0.73, [1.0, 0.8, 0.8, 0.8]),
                _ => with(0.60, 0.72, 1.05, [1.5, 1.2, 1.4, 1.3]),
            },
            6 if self.has_bond(atom, BondOrder::Triple) => {
                if self.neighbors(atom).any(|n| self.element(n) == 7) {
                    with(0.56, 0.66, 0.95, [1.06, 1.32, 1.27, 0.93])
                } else {
                    with(0.21, 0.23, 0.4, [0.8, 0.5, 0.6, 0.6])
                }
            }
            6 if acyl(atom) => {
                let oxygens: Vec<usize> = self
                    .neighbors(atom)
                    .filter(|&n| self.element(n) == 8)
                    .collect();
                let nitrogen = self.neighbors(atom).any(|n| self.element(n) == 7);
                if oxygens.iter().any(|&n| self.charge(n) < 0) {
                    with(-0.10, 0.0, 0.3, [0.1, -1.5, -0.2, 0.0])
                } else if oxygens.len() > 1 {
                    with(0.37, 0.45, 0.72, [1.25, 0.1, 0.85, 0.5])
                } else if nitrogen {
                    with(0.28, 0.36, 0.61, [0.6, 0.5, 0.6, 0.5])
                } else {
                    with(0.37, 0.47, 0.86, [0.1, 0.3, 0.9, 0.4])
                }
            }
            6 if self.is_aromatic(atom) => same(0.06, -0.01, [0.74, 0.0, 0.27, 0.13]),
            6 if self.has_bond(atom, BondOrder::Double) => same(0.06, -0.04, [0.4, 0.0, 0.1, 0.1]),
            6 => {
                // An alkyl group carries the inductive effect of its own substituents.
                let taft = self.sigma_star(atom, &mut vec![ring]).max(0.0);
                let conjugated = -0.17 + 0.27 * taft;
                with(
                    -0.07 + 0.19 * taft,
                    conjugated,
                    conjugated + 0.04 * taft,
                    [
                        0.29 + 0.25 * taft,
                        -0.13 + 0.3 * taft,
                        0.05 + 0.35 * taft,
                        -0.13 + 0.35 * taft,
                    ],
                )
            }
            _ => same(0.0, 0.0, [0.0; 4]),
        }
    }

    /// Aromatic rings of five or six atoms through `atom`, each in order and starting there.
    fn aromatic_rings(&self, atom: usize) -> Vec<Vec<usize>> {
        self.rings(atom, true)
    }

    /// Rings of five or six atoms through `atom`, each in order and starting there.
    fn rings(&self, atom: usize, aromatic: bool) -> Vec<Vec<usize>> {
        fn walk(graph: &Graph, aromatic: bool, path: &mut Vec<usize>, rings: &mut Vec<Vec<usize>>) {
            for (next, order) in graph.bonds(path[path.len() - 1]) {
                if aromatic && order != BondOrder::Aromatic {
                    continue;
                }
                // Each ring is found in both directions; keep one.
                if next == path[0] && path.len() >= 5 && path[1] < path[path.len() - 1] {
                    rings.push(path.clone());
                } else if path.len() < 6 && !path.contains(&next) {
                    path.push(next);
                    walk(graph, aromatic, path, rings);
                    path.pop();
                }
            }
        }
        let mut rings = Vec::new();
        walk(self, aromatic, &mut vec![atom], &mut rings);
        rings
    }

    /// Nitrogens with a free lone pair in the six-membered aromatic rings fused to `ring`.
    fn fused_nitrogens(&self, ring: &[usize]) -> usize {
        self.fused_six_rings(ring)
            .into_iter()
            .filter(|&n| self.is_aza(n))
            .count()
    }

    /// Atoms of the six-membered aromatic rings fused to `ring` that are not in it.
    fn fused_six_rings(&self, ring: &[usize]) -> Vec<usize> {
        let mut found: Vec<usize> = ring
            .iter()
            .flat_map(|&member| self.aromatic_rings(member))
            .filter(|other| other.len() == 6)
            .flatten()
            .filter(|n| !ring.contains(n))
            .collect();
        found.sort_unstable();
        found.dedup();
        found
    }

    /// Σσ over the six-membered aromatic rings of `atom`, where the site is or is attached.
    fn sum_sigma(&self, atom: usize, site: RingSite) -> f64 {
        let mut sum = 0.0;
        let rings = self.aromatic_rings(atom);
        for ring in rings.iter().filter(|r| r.len() == 6) {
            // One nitrogen in a fused ring counts, unless this ring already has another one:
            // their effects do not add up, as pteridine (4.1) shows.
            let alone = !ring[1..].iter().any(|&n| self.element(n) == 7);
            if alone && self.fused_nitrogens(ring) > 0 {
                sum += FUSED_AZA_SIGMA;
            }
        }
        for ring in rings.iter().filter(|r| r.len() == 6) {
            for (place, &member) in ring.iter().enumerate().skip(1) {
                let distance = place.min(6 - place);
                if self.element(member) == 7 {
                    if site == RingSite::Pyridine && self.neighbors(member).count() > 2 {
                        continue; // its lone pair belongs to the ring, as in N-methylpyrimidone
                    }
                    // A ring nitrogen acts as a strong acceptor.
                    let aza = match site {
                        RingSite::Pyridine => [0.50, 0.70, 0.78],
                        RingSite::Acid => [0.7, 0.55, 0.60],
                        _ => [0.8, 0.55, 0.9],
                    };
                    sum += aza[distance - 1];
                    continue;
                }
                for (group, order) in self.bonds(member) {
                    if order == BondOrder::Aromatic || self.element(group) == 1 {
                        continue;
                    }
                    let sigma = self.hammett(group, member);
                    let lone_pair = matches!(site, RingSite::Phenol | RingSite::Aniline);
                    sum += match distance {
                        1 => sigma.ortho[site as usize],
                        2 => sigma.meta,
                        _ if lone_pair => sigma.para_minus,
                        _ => sigma.para,
                    };
                }
            }
        }
        sum
    }

    fn phenol(&self, carbon: usize) -> f64 {
        if self.aryl_pyrazolone(carbon).is_some() {
            return weak_acids::ARYL_PYRAZOLONE;
        }
        let rings = self.aromatic_rings(carbon);
        if rings.is_empty() && self.neighbors(carbon).any(|n| self.is_ring_carbonyl(n)) {
            return 6.9; // tropolone
        }
        // Meta to the C=O of a pyranone the group is a vinylogous acid: 4-hydroxycoumarin 4.1,
        // 4-hydroxy-6-methyl-2-pyranone 4.9.
        let pyranone = rings.iter().any(|ring| {
            ring.len() == 6
                && ring.iter().any(|&n| self.element(n) == 8)
                && (self.is_ring_carbonyl(ring[2]) || self.is_ring_carbonyl(ring[4]))
        });
        if pyranone {
            return 4.6;
        }
        let coumarin = rings.iter().any(|ring| {
            let fused = self.fused_six_rings(ring);
            fused.iter().any(|&n| self.element(n) == 8)
                && fused.iter().any(|&n| self.is_ring_carbonyl(n))
        });
        9.99 - 2.23 * self.sum_sigma(carbon, RingSite::Phenol) - if coumarin { 2.2 } else { 0.0 }
        // 7-hydroxycoumarin 7.8
    }

    fn carboxylic_acid(&self, carbon: usize, oxygens: &[usize]) -> f64 {
        let ring = self
            .neighbors(carbon)
            .find(|n| !oxygens.contains(n) && self.is_aromatic(*n));
        match ring {
            Some(ring) => 4.20 - self.sum_sigma(ring, RingSite::Acid),
            None => 4.66 - 1.62 * self.sum_sigma_star(carbon, oxygens),
        }
    }

    /// Conjugate acid of a nitrogen without aromatic bonds, whose protonated form has one
    /// hydrogen more than `hydrogens`.
    ///
    /// The parent of the class minus the losses of [`Self::amine_loss`].
    #[allow(clippy::approx_constant)] // ρ = 3.14 is not π
    fn amine(&self, nitrogen: usize, hydrogens: usize) -> f64 {
        let carbons: Vec<usize> = self
            .neighbors(nitrogen)
            .filter(|&n| self.element(n) != 1)
            .collect();
        if carbons.is_empty() {
            return 9.25; // ammonia
        }
        let rings: Vec<usize> = carbons
            .iter()
            .copied()
            .filter(|&n| self.is_aromatic(n))
            .collect();
        if let Some(&ring) = rings.first() {
            let parent = [5.12, 4.85, 4.60][hydrogens.min(2)];
            let more_rings = 4.0 * (rings.len() - 1) as f64;
            let chains: f64 = carbons
                .iter()
                .filter(|&&n| self.element(n) == 6 && !self.is_aromatic(n))
                .map(|&n| self.amine_loss(n, &mut vec![nitrogen]))
                .sum();
            // An azole with two nitrogens or more takes the lone pair, as 2-pyridyl does.
            let azole = self
                .aromatic_rings(ring)
                .iter()
                .filter(|members| members.len() == 5)
                .flatten()
                .filter(|&&n| self.element(n) == 7 && self.neighbors(n).count() == 2)
                .count();
            return parent
                - 2.88 * self.sum_sigma(ring, RingSite::Aniline)
                - 2.3 * azole as f64
                - more_rings
                - chains
                + self.aniline_crowding(nitrogen, ring, hydrogens);
        }
        if let Some(&next) = carbons.iter().find(|&&n| self.element(n) == 7) {
            // The free end of phenylhydrazine (5.2) and of acetohydrazide (3.2).
            if let Some(ring) = self.neighbors(next).find(|&n| self.is_aromatic(n)) {
                return 5.2 - 1.2 * self.sum_sigma(ring, RingSite::Aniline);
            }
            if self.lone_pair_is_delocalised(next) {
                return 3.2;
            }
            // Hydrazine 8.07 and methylhydrazine 7.87; the acceptors on the other nitrogen
            // act through one more bond.
            let loss = |from: usize, on: usize| -> f64 {
                self.neighbors(on)
                    .filter(|&n| n != from && self.element(n) == 6)
                    .map(|n| self.amine_loss(n, &mut vec![from, on]))
                    .sum()
            };
            return 8.0 - loss(next, nitrogen) - AMINE_TRANSMISSION * loss(nitrogen, next);
        }
        if carbons.iter().any(|&n| self.element(n) != 6) {
            // Hydroxylamines and other heteroatoms: the Taft equations.
            let groups: f64 = carbons
                .iter()
                .map(|&n| self.sigma_star(n, &mut vec![nitrogen]))
                .sum();
            let sigma = groups + SIGMA_STAR_HYDROGEN * hydrogens as f64;
            let (parent, rho) = match hydrogens {
                0 => (9.61, 3.30),
                1 => (12.13, 3.23),
                _ => (13.23, 3.14),
            };
            return parent - rho * sigma;
        }
        let methyls = carbons.iter().filter(|&&n| self.hydrogens(n) == 3).count();
        let parent = match hydrogens {
            0 => 10.75 - 0.32 * methyls as f64,
            1 => 11.0,
            _ => 10.64,
        };
        let loss: f64 = carbons
            .iter()
            .map(|&n| self.amine_loss(n, &mut vec![nitrogen]))
            .sum();
        // Aziridine, 8.0
        let strained = carbons.iter().any(|&n| {
            self.neighbors(n)
                .any(|m| m != nitrogen && carbons.contains(&m))
        });
        parent - loss - if strained { 3.0 } else { 0.0 }
    }

    /// Gain of an N-alkylaniline whose groups turn the lone pair out of the ring: N,N-diethyl 6.6,
    /// N-isopropyl 5.8, N-tert-butyl 7.0, N,N-dimethyl-o-toluidine 6.1.
    fn aniline_crowding(&self, nitrogen: usize, ring: usize, hydrogens: usize) -> f64 {
        let in_ring = self.rings(nitrogen, false);
        let bulk: f64 = self
            .neighbors(nitrogen)
            .filter(|&n| {
                self.element(n) == 6
                    && !self.is_aromatic(n)
                    && !in_ring.iter().any(|ring| ring.contains(&n))
            })
            .map(|n| match (self.hydrogens(n), hydrogens) {
                (3, _) => 0.0,
                (2, 0) => 0.75,
                (2, _) => 0.3,
                (1, 0) => 1.3,
                (1, _) => 0.9,
                _ => 2.2,
            })
            .sum();
        let ortho = hydrogens == 0
            && self
                .bonds(ring)
                .filter(|&(_, order)| order == BondOrder::Aromatic)
                .any(|(n, _)| {
                    self.bonds(n).any(|(group, order)| {
                        order != BondOrder::Aromatic
                            && self.element(group) != 1
                            && !in_ring.iter().any(|ring| ring.contains(&group))
                    })
                });
        bulk + if ortho { 1.0 } else { 0.0 }
    }

    /// How much the group that starts at the carbon `atom` lowers the pKa of an amine.
    ///
    /// The losses of all the acceptors add up, without the saturation of the σ* constants.
    fn amine_loss(&self, atom: usize, path: &mut Vec<usize>) -> f64 {
        if path.len() >= INDUCTIVE_RANGE {
            return 0.0;
        }
        path.push(atom);
        let mut loss = 0.0;
        for next in self.neighbors(atom) {
            if self.element(next) == 1 || path.contains(&next) {
                continue;
            }
            let saturated = self.element(next) == 6
                && self
                    .bonds(next)
                    .all(|(_, order)| order == BondOrder::Single);
            loss += if saturated {
                AMINE_TRANSMISSION * self.amine_loss(next, path)
            } else {
                self.amine_acceptor(next, atom)
            };
        }
        path.pop();
        loss
    }

    /// Loss of pKa from an acceptor on the carbon next to the nitrogen of an amine.
    fn amine_acceptor(&self, atom: usize, from: usize) -> f64 {
        let bonded_to = |element: u8| {
            self.neighbors(atom)
                .any(|n| n != from && self.element(n) == element)
        };
        match self.element(atom) {
            9 => 3.3,
            17 | 35 | 53 => 3.7,
            8 if self.charge(atom) == 0 && self.hydrogens(atom) > 0 => 2.3,
            8 if self.charge(atom) == 0 => 2.5,
            7 if self.charge(atom) > 0 && self.terminal_oxygens(atom) == 0 => 7.5,
            7 if self.terminal_oxygens(atom) == 0 && !self.lone_pair_is_delocalised(atom) => 1.5,
            // N-Acetylpiperazine 7.9, N-(methylsulfonyl)piperazine 7.3
            7 if self.charge(atom) == 0 && self.terminal_oxygens(atom) == 0 => {
                if self.neighbors(atom).any(|n| self.element(n) == 16) {
                    3.6
                } else {
                    3.0
                }
            }
            6 if self.has_bond(atom, BondOrder::Triple) && bonded_to(7) => 5.3,
            6 if self.has_bond(atom, BondOrder::Triple) => 2.5,
            6 if self.doubly_bonded(atom, 8) > 0 || self.is_lactim(atom) => {
                let ionised = self
                    .neighbors(atom)
                    .any(|n| self.element(n) == 8 && self.charge(n) < 0);
                if ionised {
                    0.9
                } else if bonded_to(7) {
                    2.6
                } else {
                    2.9
                }
            }
            6 if self.is_aromatic(atom) => 1.3,
            6 => 1.15,
            // No measured amine to take it from: the usual ratio to σ*.
            _ => 1.5 * self.sigma_star(atom, &mut vec![from]),
        }
    }

    /// Whether the lone pair of a neutral nitrogen is delocalised into an adjacent C=O, C=S,
    /// C=N, C≡N, S=O, P=O or N=O group, so the nitrogen is not a base.
    fn lone_pair_is_delocalised(&self, nitrogen: usize) -> bool {
        self.neighbors(nitrogen).any(|n| {
            self.terminal_oxygens(n) > 0
                || self.bonds(n).any(|(other, order)| {
                    other != nitrogen
                        && matches!(order, BondOrder::Double | BondOrder::Triple)
                        && matches!(self.element(other), 7 | 8 | 16)
                })
        })
    }

    fn acidic(&self, atom: usize) -> Option<(&'static str, f64, f64)> {
        if self.hydrogens(atom) == 0 {
            return None;
        }
        match self.element(atom) {
            8 if self.charge(atom) == 0 => {
                let centre = self.neighbors(atom).find(|&n| self.element(n) != 1)?;
                match self.element(centre) {
                    6 if self.doubly_bonded(centre, 8) > 0 => {
                        let oxygens: Vec<usize> = self
                            .bonds(centre)
                            .filter(|&(n, order)| {
                                n == atom || (order == BondOrder::Double && self.element(n) == 8)
                            })
                            .map(|(n, _)| n)
                            .collect();
                        Some((
                            "carboxylic_acid_oxygen",
                            self.carboxylic_acid(centre, &oxygens),
                            0.82,
                        ))
                    }
                    6 if self.is_aromatic(centre) => {
                        Some(("phenol_oxygen", self.phenol(centre), 0.68))
                    }
                    15 if self.terminal_oxygens(centre) > 0 => {
                        Some(("phosphorus_acid_oxygen", self.phosphorus_acid(centre), 0.6))
                    }
                    // O,O-Diethyl thiophosphate 1.5, as the phosphate
                    15 if self.doubly_bonded(centre, 16) > 0 => {
                        let pka = self.phosphorus_acid(centre);
                        Some(("phosphorus_acid_oxygen", pka, 0.5))
                    }
                    16 if self.terminal_oxygens(centre) >= 2 => {
                        Some(("sulfonic_acid_oxygen", -2.0, 0.5))
                    }
                    33 if self.terminal_oxygens(centre) > 0 => {
                        // Arsonic acids, and cacodylic acid 6.27
                        let carbons = self
                            .neighbors(centre)
                            .filter(|&n| self.element(n) == 6)
                            .count();
                        let pka = if carbons > 1 { 6.2 } else { 3.5 };
                        Some(("arsenic_acid_oxygen", pka, 0.5))
                    }
                    5 => Some(("boron_acid_oxygen", self.boron_acid(centre), 0.6)),
                    // Benzenesulfinic acid 1.8, methanesulfinic acid 2.3
                    16 if self.terminal_oxygens(centre) == 1 => {
                        let aryl = self.neighbors(centre).any(|n| self.is_aromatic(n));
                        Some(("sulfinic_acid_oxygen", if aryl { 1.8 } else { 2.3 }, 0.5))
                    }
                    7 => self.n_hydroxy(atom, centre),
                    6 => self.carbon_hydroxyl(atom, centre),
                    _ => None,
                }
            }
            16 => {
                let centre = self.neighbors(atom).find(|&n| self.element(n) != 1);
                let pka = match centre {
                    None => 7.0, // hydrogen sulfide
                    Some(ring) if self.is_aromatic(ring) => {
                        6.62 - 1.8 * self.sum_sigma(ring, RingSite::Phenol)
                    }
                    Some(centre) => 10.22 - 3.50 * self.sigma_star(centre, &mut vec![atom]),
                };
                Some(("thiol_sulfur", pka, 0.64))
            }
            7 if self.charge(atom) > 0 => {
                if self.is_aromatic(atom) {
                    Some(("pyridinium_like", self.ring_nitrogen(atom), 0.60))
                } else {
                    let pka = self
                        .amidine(atom)
                        .unwrap_or_else(|| self.amine(atom, self.hydrogens(atom) - 1));
                    Some(("ammonium_like", pka, 0.62))
                }
            }
            7 if self.charge(atom) == 0 && self.is_aromatic(atom) => Some(self.ring_nh(atom)),
            7 if self.charge(atom) == 0 => self
                .sulfonamide(atom)
                .map(|pka| ("sulfonamide_nitrogen", pka, 0.6))
                .or_else(|| self.imide(atom).map(|pka| ("imide_nitrogen", pka, 0.6)))
                .or_else(|| self.thioamide_or_hydrazide(atom)),
            34 => Some(("selenol_selenium", self.selenol(atom), 0.5)),
            6 if self.charge(atom) == 0 => {
                self.carbon_acid(atom).map(|pka| ("carbon_acid", pka, 0.5))
            }
            _ => None,
        }
    }

    /// Whether `atom` is an aromatic nitrogen whose lone pair is free, as in pyridine.
    fn is_aza(&self, atom: usize) -> bool {
        self.element(atom) == 7 && self.neighbors(atom).count() == 2
    }

    /// Whether `atom` carries an exocyclic C=O or C=S, as in a pyridone.
    fn is_ring_carbonyl(&self, atom: usize) -> bool {
        self.doubly_bonded(atom, 8) + self.doubly_bonded(atom, 16) > 0
    }

    /// N-H of an aromatic ring: a lactam if its ring has a C=O or C=S, else an azole.
    fn ring_nh(&self, nitrogen: usize) -> (&'static str, f64, f64) {
        let rings = self.aromatic_rings(nitrogen);
        let lactam = |ring: &&Vec<usize>| ring.iter().any(|&n| self.is_ring_carbonyl(n));
        if let Some(ring) = rings.iter().find(lactam) {
            return ("lactam_nitrogen", self.lactam(ring), 0.5);
        }
        let pka = rings
            .iter()
            .find(|ring| ring.len() == 5)
            .map_or(17.0, |ring| self.azole(ring));
        ("pyrrole_like_nitrogen", pka, 0.55)
    }

    /// N-H acidity of a five-membered ring: pyrrole 17.0, imidazole and pyrazole 14.2, triazoles
    /// near 10, tetrazole 4.9.
    fn azole(&self, five: &[usize]) -> f64 {
        let nitrogens = five.iter().filter(|&&n| self.element(n) == 7).count();
        let mut pka = [17.0, 14.2, 9.8, 4.9][(nitrogens.max(1) - 1).min(3)];
        // 4-Nitroimidazole 9.3, 5-aminotetrazole 6.0.
        for &member in five.iter().filter(|&&n| self.element(n) == 6) {
            for (group, order) in self.bonds(member) {
                if order != BondOrder::Aromatic && self.element(group) != 1 {
                    let sigma = self.hammett(group, member);
                    // In a pyrrole an acceptor on any carbon conjugates with the anion:
                    // indole-3-carbaldehyde 12.4, 3-acetylindole 13.0.
                    let conjugated = (sigma.meta + sigma.para_minus) / 2.0;
                    pka -= 6.9
                        * if nitrogens == 1 {
                            sigma.meta.max(conjugated)
                        } else {
                            sigma.meta
                        };
                }
            }
        }
        let fused = self.fused_six_rings(five);
        if !fused.is_empty() && nitrogens > 1 {
            pka -= 1.4; // benzimidazole 12.8, benzotriazole 8.3; but indole is as pyrrole
        }
        for member in fused {
            if self.is_aza(member) {
                pka -= 1.95; // purine 8.9
            } else if self.is_ring_carbonyl(member) {
                pka -= 2.0; // theophylline 8.7
            } else if self.element(member) == 6 {
                // The group is meta to one end of the azole and para to the other: 6-chloropurine
                // 7.8, adenine 9.8, 5-nitrobenzimidazole 10.7.
                for (group, order) in self.bonds(member) {
                    if order != BondOrder::Aromatic && self.element(group) != 1 {
                        let sigma = self.hammett(group, member);
                        pka -= 2.9 * (sigma.meta + sigma.para) / 2.0;
                    }
                }
            }
        }
        pka
    }

    /// N-H acidity of a lactam ring drawn as aromatic (pyridones, uracils, oxopurines), given from
    /// its nitrogen.
    fn lactam(&self, ring: &[usize]) -> f64 {
        let nitrogen = ring[0];
        if ring.iter().any(|&n| self.aryl_pyrazolone(n).is_some()) {
            return weak_acids::ARYL_PYRAZOLONE;
        }
        // 2-Pyridone 11.7 and benzimidazolone 11.9.
        let mut pka = if ring.len() == 6 { 11.7 } else { 11.9 };
        let six = ring.len() == 6;
        let carbonyls = ring.iter().filter(|&&n| self.is_ring_carbonyl(n)).count();
        let mut thiones = 0;
        for (place, &member) in ring.iter().enumerate().skip(1) {
            if self.is_ring_carbonyl(member) {
                if self.doubly_bonded(member, 16) > 0 {
                    // 2-Thiopyridone 10.0, 2-thiouracil 7.75; a second one adds little.
                    thiones += 1;
                    pka -= if thiones == 1 { 1.7 } else { 0.4 };
                }
            } else if self.is_aza(member) {
                // 4-Pyrimidone 8.6 and 6-azauracil 7.0, but 3-pyridazinone 10.5.
                let bonded = place == 1 || place == ring.len() - 1;
                pka -= match (bonded && six, carbonyls) {
                    (false, _) => 2.8,
                    (true, 1) => 1.2,
                    (true, _) => 0.2, // 3-methyl-6-azauracil 9.5
                };
            } else if matches!(self.element(member), 8 | 16) {
                pka -= 2.4; // benzoxazolone 8.9
            } else if self.element(member) == 6 {
                for (group, order) in self.bonds(member) {
                    if order == BondOrder::Aromatic || self.element(group) == 1 {
                        continue;
                    }
                    // 5-Fluorouracil 8.0. A donor conjugates from the para position: cytosine 12.2.
                    let sigma = self.hammett(group, member);
                    // Next to the N-H an acceptor counts as in the pyridines.
                    pka -= 4.0
                        * if six && place == 3 && sigma.para < 0.0 {
                            sigma.para
                        } else if six && (place == 1 || place == 5) {
                            sigma.ortho[RingSite::Pyridine as usize].max(sigma.meta)
                        } else {
                            sigma.meta
                        };
                }
            }
        }
        // Each further C=O: uracil 9.5, cyanuric acid 6.9.
        pka -= 2.2 * (carbonyls - 1) as f64;
        // Cyclic hydrazides: maleic hydrazide 5.7, urazole 5.8
        let hydrazide = [ring[1], ring[ring.len() - 1]]
            .iter()
            .any(|&n| self.element(n) == 7 && !self.is_aza(n));
        if hydrazide && carbonyls > 1 {
            pka -= 3.8;
        }
        let fused = self.fused_six_rings(ring);
        let fused_carbonyls = fused.iter().filter(|&&n| self.is_ring_carbonyl(n)).count();
        pka -= 2.0 * fused_carbonyls as f64; // as in theophylline
                                             // Lumazine 7.95, 8-hydroxypurine 8.2
        pka -= if six { 0.75 } else { 1.8 } * self.fused_nitrogens(ring) as f64;
        if six && carbonyls > 1 {
            pka -= self.xanthine(nitrogen, ring);
            if fused_carbonyls > 0 && self.faces_a_substituted_nitrogen(nitrogen, ring) {
                pka -= 1.7; // 8-alkyl-7-oxolumazines, as xanthosine against xanthine
            }
        }
        pka
    }

    /// Whether the carbon shared with a fused six-membered ring next to `nitrogen` holds an
    /// N-alkyl or N-aryl nitrogen of that ring.
    fn faces_a_substituted_nitrogen(&self, nitrogen: usize, ring: &[usize]) -> bool {
        let fused = self.fused_six_rings(ring);
        self.neighbors(nitrogen)
            .filter(|n| ring.contains(n))
            .flat_map(|shared| self.neighbors(shared))
            .any(|n| {
                fused.contains(&n)
                    && self.element(n) == 7
                    && self.neighbors(n).count() == 3
                    && self.hydrogens(n) == 0
            })
    }

    /// How much the imidazole ring of a xanthine lowers the pKa of the N-H next to it (N3):
    /// xanthine 7.5; xanthosine 5.7 and uric acid 5.5, whose N9 has no free lone pair.
    fn xanthine(&self, nitrogen: usize, ring: &[usize]) -> f64 {
        for shared in self.neighbors(nitrogen).filter(|n| ring.contains(n)) {
            for five in self.aromatic_rings(shared) {
                if five.len() != 5 {
                    continue;
                }
                let beside = |n: &usize| self.element(*n) == 7 && !ring.contains(n);
                let Some(nine) = self.neighbors(shared).find(beside) else {
                    continue;
                };
                let substituted = self
                    .neighbors(nine)
                    .any(|n| !five.contains(&n) && self.element(n) != 1);
                let urate = five.iter().any(|&n| self.is_ring_carbonyl(n));
                return if substituted || urate { 3.5 } else { 1.8 };
            }
        }
        0.0
    }

    /// N-H acidity next to a sulfonyl group: that of the primary sulfonamide, less the effect of
    /// the other group on the nitrogen.
    fn sulfonamide(&self, nitrogen: usize) -> Option<f64> {
        let sulfur = self
            .neighbors(nitrogen)
            .find(|&n| self.element(n) == 16 && self.terminal_oxygens(n) >= 2)?;
        let rest = self
            .neighbors(sulfur)
            .find(|&n| n != nitrogen && self.neighbors(n).count() > 1);
        let parent = match rest {
            // Benzenesulfonamide 10.0
            Some(ring) if self.is_aromatic(ring) => {
                10.0 - 1.1 * self.sum_sigma(ring, RingSite::Acid)
            }
            // Methanesulfonamide 10.8, trifluoromethanesulfonamide 6.3
            Some(carbon) if self.element(carbon) == 6 => {
                10.8 - 1.9 * self.sigma_star(carbon, &mut vec![sulfur])
            }
            Some(oxygen) if self.element(oxygen) == 8 => 8.7, // sulfamates
            _ => 10.4,                                        // sulfamides
        };
        let group = self
            .neighbors(nitrogen)
            .find(|&n| n != sulfur && self.element(n) != 1);
        let Some(group) = group else {
            return Some(parent);
        };
        let loss = match self.element(group) {
            6 if self.is_aromatic(group) => self.sulfonamide_aryl(group),
            // Sulfacetamide 5.4, tolbutamide 5.3; in a ring, saccharin 1.8.
            6 if self.doubly_bonded(group, 8) > 0 => {
                if self
                    .rings(nitrogen, false)
                    .iter()
                    .any(|ring| ring.contains(&group) && ring.contains(&sulfur))
                {
                    8.0
                } else {
                    5.1
                }
            }
            6 if self.doubly_bonded(group, 7) > 0 => 3.0,
            6 => -1.2 + 1.5 * self.sigma_star(group, &mut vec![nitrogen]), // N-methyl 11.4
            16 if self.terminal_oxygens(group) >= 2 => 8.5, // dibenzenesulfonimide 1.45
            8 => 0.7,
            9 | 17 | 35 | 53 => 5.2, // N-chlorobenzenesulfonamide 4.5
            _ => 0.0,
        };
        Some(parent - loss)
    }

    /// How much an aromatic ring on the nitrogen lowers the pKa of a sulfonamide.
    fn sulfonamide_aryl(&self, ring_atom: usize) -> f64 {
        let rings = self.aromatic_rings(ring_atom);
        let Some(ring) = rings.first() else {
            return 1.7;
        };
        let aza = ring.iter().filter(|&&n| self.is_aza(n)).count();
        if ring.len() == 6 && aza == 0 {
            // Benzenesulfonanilide 8.3
            return 1.7 + 1.74 * self.sum_sigma(ring_atom, RingSite::Aniline);
        }
        // Sulfa drugs: sulfapyridine 8.4, sulfadiazine 6.5, sulfathiazole 7.1, sulfamethoxazole 5.7.
        let mut loss = 2.2 * aza as f64;
        for &member in &ring[1..] {
            match self.element(member) {
                8 => loss += 2.7,
                16 => loss += 1.4,
                6 => {
                    for (group, order) in self.bonds(member) {
                        if order != BondOrder::Aromatic && self.element(group) != 1 {
                            loss += 4.0 * self.hammett(group, member).meta;
                        }
                    }
                }
                _ => {}
            }
        }
        loss
    }

    /// First dissociation of a P(=O)OH group.
    fn phosphorus_acid(&self, phosphorus: usize) -> f64 {
        let carbons: Vec<usize> = self
            .neighbors(phosphorus)
            .filter(|&n| self.element(n) == 6)
            .collect();
        match carbons[..] {
            [] => {
                let esters = self
                    .neighbors(phosphorus)
                    .filter(|&n| {
                        self.element(n) == 8
                            && self
                                .neighbors(n)
                                .any(|m| m != phosphorus && self.element(m) != 1)
                    })
                    .count();
                [2.15, 1.54, 1.29][esters.min(2)]
            }
            [carbon] => 2.43 - 1.12 * self.sigma_star(carbon, &mut vec![phosphorus]),
            _ => 3.1,
        }
    }

    fn boron_acid(&self, boron: usize) -> f64 {
        match self.neighbors(boron).find(|&n| self.element(n) == 6) {
            None => 9.24,
            Some(ring) if self.is_aromatic(ring) => {
                8.83 - 2.1 * self.sum_sigma(ring, RingSite::Acid)
            }
            Some(_) => 10.4,
        }
    }

    /// Conjugate acid of an amidine or guanidine, from its doubly bonded nitrogen.
    fn amidine(&self, nitrogen: usize) -> Option<f64> {
        let carbon = self
            .bonds(nitrogen)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 6)?
            .0;
        if self.is_aromatic(carbon) {
            return self.ring_imine(carbon);
        }
        if self.is_lactim(carbon) {
            return None; // an amide or a urea
        }
        let donors = self
            .bonds(carbon)
            .filter(|&(n, order)| order == BondOrder::Single && self.element(n) == 7)
            .count();
        let parent = match donors {
            0 => return None,
            1 => 12.4,
            _ => 13.6,
        };
        let nitrogens: Vec<usize> = self
            .neighbors(carbon)
            .filter(|&n| self.element(n) == 7)
            .collect();
        if nitrogens
            .iter()
            .any(|&n| self.neighbors(n).any(|o| self.element(o) == 8))
        {
            return Some(4.9); // amidoximes, in either tautomer
        }
        // Groups on the nitrogens: acetylguanidine 8.3, phenylguanidine 10.8.
        let mut pka = parent;
        for &n in &nitrogens {
            for group in self.neighbors(n).filter(|&g| g != carbon) {
                let acyl = self.element(group) == 6
                    && (self.doubly_bonded(group, 8) > 0
                        || self.is_lactim(group)
                        || self.has_bond(group, BondOrder::Triple));
                if acyl {
                    // Creatinine 4.8, with the loss of its CH2-C=O
                    let cyclic = self
                        .rings(carbon, false)
                        .iter()
                        .any(|ring| ring.len() == 5 && ring.contains(&group));
                    pka -= if cyclic { 7.5 } else { 5.3 };
                } else if self.is_aromatic(group) {
                    let azole = self
                        .aromatic_rings(group)
                        .iter()
                        .filter(|ring| ring.len() == 5)
                        .flatten()
                        .filter(|&&n| self.is_aza(n))
                        .count();
                    // Less if it closes a ring: 3,4-dihydroquinazoline 9.2.
                    let closed = self
                        .rings(carbon, false)
                        .iter()
                        .any(|ring| ring.contains(&group));
                    pka -= if closed { 2.0 } else { 2.8 }
                        + 2.0 * self.sum_sigma(group, RingSite::Aniline)
                        + 1.5 * azole as f64;
                } else if self.element(group) == 6 {
                    // The charge is shared by two nitrogens, so half the loss of an amine.
                    // An aryl group that closes a ring with the amidine is already on the other
                    // nitrogen.
                    let ring = self
                        .rings(carbon, false)
                        .into_iter()
                        .find(|ring| ring.contains(&group));
                    let closing = self
                        .neighbors(group)
                        .filter(|&g| self.is_aromatic(g))
                        .filter(|g| ring.as_ref().is_some_and(|ring| ring.contains(g)))
                        .count();
                    pka -= 0.5 * (self.amine_loss(group, &mut vec![n]) - 1.3 * closing as f64);
                }
            }
        }
        // On the carbon: S-methylisothiourea 9.8, benzamidine 11.6.
        for group in self.neighbors(carbon) {
            match self.element(group) {
                1 => pka -= 0.9, // formamidine 11.5
                8 | 16 => pka -= 2.6,
                // Benzamidine 11.6; a nitrogen of the ring counts as in the acids.
                6 if self.is_aromatic(group) => {
                    pka -= 0.8 + 1.4 * self.sum_sigma(group, RingSite::Acid);
                }
                // Phenylacetamidine 11.6
                6 => pka -= 0.5 * self.amine_loss(group, &mut vec![carbon]),
                _ => {}
            }
        }
        Some(pka)
    }

    /// Conjugate acid of a C=N without nitrogen on its carbon.
    fn imine(&self, nitrogen: usize) -> Option<f64> {
        let (carbon, _) = self
            .bonds(nitrogen)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 6)?;
        let acyl = |n: usize| self.is_ring_carbonyl(n);
        if self.neighbors(carbon).any(acyl) || acyl(carbon) || self.is_lactim(carbon) {
            return None;
        }
        // 2-Methyl-1-pyrroline 7.1; 2-methylthiazoline 5.2 and 2-methyloxazoline 5.5
        let mut pka = 7.1;
        if self
            .neighbors(carbon)
            .any(|n| matches!(self.element(n), 8 | 16))
        {
            pka = 5.3;
        }
        if self.neighbors(carbon).any(|n| self.is_aromatic(n)) {
            pka -= 1.0;
        }
        for group in self.neighbors(nitrogen).filter(|&n| n != carbon) {
            match self.element(group) {
                1 => {}
                7 if !self.lone_pair_is_delocalised(group) => pka -= 1.8, // 3-methyl-2-pyrazoline 5.5
                6 if acyl(group) || self.has_bond(group, BondOrder::Triple) => return None,
                6 if self.is_aromatic(group) => pka -= 3.0,
                6 => {}
                _ => return None, // oximes
            }
        }
        Some(pka)
    }

    fn basic(&self, atom: usize) -> Option<(&'static str, f64, f64)> {
        if self.element(atom) != 7 {
            return self.other_base(atom);
        }
        if self.charge(atom) != 0 {
            return None;
        }
        if self.is_aromatic(atom) {
            // Three neighbours: the lone pair belongs to the aromatic sextet.
            return (self.neighbors(atom).count() == 2)
                .then(|| ("aromatic_nitrogen", self.ring_nitrogen(atom), 0.6));
        }
        if let Some(pka) = self.amidine(atom) {
            return Some(("amidine_nitrogen", pka, 0.6));
        }
        if let Some(pka) = self.imine(atom) {
            return Some(("imine_nitrogen", pka, 0.5));
        }
        if self
            .bonds(atom)
            .any(|(_, order)| order != BondOrder::Single)
            || self.lone_pair_is_delocalised(atom)
        {
            return None;
        }
        let pka = self.amine(atom, self.hydrogens(atom));
        if self.neighbors(atom).any(|n| self.is_aromatic(n)) {
            return Some(("aniline_like", pka, 0.55));
        }
        let hybridization = self.0.graph[NodeIndex::new(atom)].hybridization;
        matches!(hybridization, Hybridization::SP3).then_some(("aliphatic_amine", pka, 0.75))
    }
}

/// Estimate the pKa of the acidic and basic sites of a molecule from its graph.
///
/// Every site belongs to a class with a published equation `pKa = pKa₀ − ρ Σσ` over the
/// constants of its substituents. The partial `charges` only bound the atoms considered: the
/// estimate does not depend on their values.
pub fn estimate_empirical_pka(mol: &Molecule, charges: &[f64]) -> EmpiricalPkaResult {
    let graph = Graph(mol);
    let mut acidic_sites = Vec::new();
    let mut basic_sites = Vec::new();
    for atom_index in 0..mol.graph.node_count().min(charges.len()) {
        let site =
            |site_type: &str, (environment, pka, confidence): (&str, f64, f64)| EmpiricalPkaSite {
                atom_index,
                site_type: site_type.to_string(),
                environment: environment.to_string(),
                estimated_pka: pka.clamp(-12.0, 18.0),
                confidence,
            };
        acidic_sites.extend(graph.acidic(atom_index).map(|s| site("acidic", s)));
        basic_sites.extend(graph.basic(atom_index).map(|s| site("basic", s)));
    }
    acidic_sites.sort_by(|a, b| a.estimated_pka.total_cmp(&b.estimated_pka));
    basic_sites.sort_by(|a, b| b.estimated_pka.total_cmp(&a.estimated_pka));
    EmpiricalPkaResult {
        acidic_sites,
        basic_sites,
        notes: vec![
            "Hammett and Taft equations over tabulated substituent constants, for water at 25 °C; each site is estimated with the others in the state drawn.".to_string(),
            "Best use is screening and ranking; intramolecular hydrogen bonds, steric effects and tautomers are not described.".to_string(),
        ],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sites(smiles: &str) -> EmpiricalPkaResult {
        let molecule = Molecule::from_smiles(smiles).unwrap();
        let charges = vec![0.0; molecule.graph.node_count()];
        estimate_empirical_pka(&molecule, &charges)
    }

    /// Measured values in water at 25 °C, with the largest error allowed.
    #[test]
    fn substituents_move_the_pka_as_measured() {
        for (smiles, measured, tolerance) in [
            ("CC(=O)O", 4.76, 0.3),
            ("OC(=O)C(F)(F)F", 0.52, 0.3),
            ("OC(=O)CCl", 2.87, 0.3),
            ("OC(=O)C(=O)O", 1.25, 0.3),
            ("OC(=O)c1ccc([N+](=O)[O-])cc1", 3.44, 0.3),
            ("OC(=O)c1ccccc1O", 2.97, 0.3),
            ("Oc1ccccc1", 9.99, 0.3),
            ("Oc1ccc([N+](=O)[O-])cc1", 7.15, 0.3),
            ("Oc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]", 4.09, 0.5),
            ("CCS", 10.61, 0.3),
            ("Sc1ccccc1", 6.62, 0.3),
            ("CP(=O)(O)O", 2.38, 0.3),
            ("OP(=O)(O)c1ccccc1", 1.83, 0.3),
            ("OB(O)c1ccccc1", 8.83, 0.3),
            ("CC[NH3+]", 10.65, 0.5),
            ("[NH4+]", 9.25, 0.1),
            ("O=[As](O)(O)c1ccccc1", 3.47, 0.3),
            ("CC#CC(=O)O", 2.62, 0.3),
        ] {
            let pka = sites(smiles).acidic_sites[0].estimated_pka;
            assert!(
                (pka - measured).abs() < tolerance,
                "{smiles}: {pka:.2} {measured}"
            );
        }
        let mut wrong = Vec::new();
        for (smiles, measured, tolerance) in [
            ("CCN", 10.65, 0.5),
            ("CN(C)C", 9.80, 0.5),
            // The constants of these acceptors come from the primary amines only.
            ("NCC(F)(F)F", 5.70, 0.3),
            ("N#CCN", 5.34, 0.3),
            ("C1COCCN1", 8.50, 0.3),
            ("CN1CCOCC1", 7.38, 0.6),
            ("OCCNCCO", 8.96, 0.3),
            ("NN", 8.07, 0.5),
            ("Nc1ccccc1", 4.60, 0.2),
            ("CN(C)c1ccccc1", 5.07, 0.2),
            ("Nc1ccc([N+](=O)[O-])cc1", 1.02, 0.3),
            ("c1ccncc1", 5.23, 0.2),
            ("CN(C)c1ccncc1", 9.70, 0.5),
            ("c1cncnc1", 1.1, 0.3),
            ("c1cnc[nH]1", 6.95, 0.3),
            ("NC(=N)N", 13.6, 0.3),
            ("NC=N", 11.5, 0.2),
            ("NC(=N)c1ccccc1", 11.6, 0.2),
            ("NC(=N)Cc1ccccc1", 11.6, 0.3),
            ("C1=Nc2ccccc2CN1", 9.2, 0.6),
            ("CC(=N)N", 12.4, 0.2),
            ("CC(=O)NC(=N)N", 8.3, 0.3),
            ("NC(=NO)c1ccccc1", 4.99, 0.3),
            ("NNc1ccccc1", 5.2, 0.3),
            ("CC(=O)NN", 3.24, 0.3),
            ("C1CN1", 8.04, 0.4),
            ("Nc1ccc(N=Nc2ccccc2)cc1", 2.8, 0.5),
            ("c1ccc2[nH]cnc2c1", 5.5, 0.3),
            ("c1ncc2[nH]cnc2n1", 2.4, 0.3),
            ("Cn1c(=O)c2[nH]cnc2n(C)c1=O", 1.7, 0.3),
            ("Brc1c[nH]cn1", 3.6, 0.3),
            ("Cc1ncc[nH]1", 7.86, 0.3),
            ("c1cnc2cccnc2c1", 2.9, 0.7),
            ("CN=c1ncccn1C", 11.7, 1.0),
            ("Cn1ccc(N)nc1=O", 4.55, 0.5),
            ("Cn1ccccc1=N", 12.2, 0.3),
            ("CN=c1ncccn1C", 11.7, 0.2),
            ("c1ccc2ncncc2c1", 3.5, 0.4),
            ("c1cnc2ncncc2n1", 4.05, 0.9),
            ("Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O", 3.5, 0.6),
            ("Nc1ccc2cc3ccccc3nc2c1", 8.0, 0.7),
            ("Nc1ccc2cccnc2c1", 6.65, 0.3),
            ("Nc1cccc2cccnc12", 3.95, 0.3),
            ("O=[N+]([O-])c1ccc2ncccc2c1", 2.7, 0.4),
            ("Nc1ncccn1", 3.45, 0.3),
            ("Nc1cccnc1N", 6.9, 0.3),
            ("Nc1ccncc1N", 9.1, 0.3),
            ("Nc1cc(N)nc(N)n1", 6.84, 0.5),
            ("Nc1ccncn1", 5.7, 0.3),
            ("Nc1nc(N)nc(N)n1", 5.0, 0.4),
            ("Brc1cn[nH]c1", 0.6, 0.2),
            ("c1cc2[nH]ccc2cn1", 8.3, 0.3),
            ("c1cnc2[nH]ccc2c1", 4.6, 0.3),
            ("Cn1cnccc1=O", 1.8, 0.3),
            ("c1ccc(Cn2ccnc2)cc1", 6.7, 0.3),
            ("O=[N+]([O-])c1ccc2[nH]cnc2c1", 3.5, 0.3),
            ("CC1=NCCC1", 7.1, 0.2),
            ("CC1=NCCS1", 5.2, 0.3),
            ("CC1=NNCC1", 5.5, 0.4),
            ("CN1CC(=O)NC1=N", 4.84, 0.4),
            ("CC(=O)N1CCNCC1", 7.9, 0.3),
            ("CCN(CC)c1ccccc1", 6.6, 0.2),
            ("CC(C)(C)Nc1ccccc1", 7.0, 0.2),
            ("CN(C)c1ccccc1C", 6.1, 0.3),
        ] {
            let pka = sites(smiles).basic_sites[0].estimated_pka;
            if (pka - measured).abs() >= tolerance {
                wrong.push(format!("{smiles}: {pka:.2} {measured}"));
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    /// N-H acids: measured values in water at 25 °C, with the largest error allowed.
    #[test]
    fn nh_acids_have_the_measured_pka() {
        for (smiles, environment, measured, tolerance) in [
            ("NS(=O)(=O)c1ccccc1", "sulfonamide_nitrogen", 10.0, 0.2),
            (
                "NS(=O)(=O)c1ccc([N+](=O)[O-])cc1",
                "sulfonamide_nitrogen",
                9.14,
                0.2,
            ),
            ("CS(=O)(=O)N", "sulfonamide_nitrogen", 10.8, 0.2),
            ("NS(=O)(=O)C(F)(F)F", "sulfonamide_nitrogen", 6.3, 0.7),
            ("CNS(=O)(=O)c1ccccc1", "sulfonamide_nitrogen", 11.4, 0.3),
            ("CS(=O)(=O)Nc1ccccc1", "sulfonamide_nitrogen", 8.9, 0.3),
            ("O=C1NS(=O)(=O)c2ccccc21", "sulfonamide_nitrogen", 1.8, 0.5),
            (
                "CC(=O)NS(=O)(=O)c1ccc(N)cc1",
                "sulfonamide_nitrogen",
                5.4,
                0.5,
            ),
            (
                "CCCCNC(=O)NS(=O)(=O)c1ccc(C)cc1",
                "sulfonamide_nitrogen",
                5.3,
                0.4,
            ),
            (
                "Nc1ccc(S(=O)(=O)Nc2ncccn2)cc1",
                "sulfonamide_nitrogen",
                6.5,
                0.4,
            ),
            (
                "Nc1ccc(S(=O)(=O)Nc2nccs2)cc1",
                "sulfonamide_nitrogen",
                7.1,
                0.4,
            ),
            (
                "Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1",
                "sulfonamide_nitrogen",
                5.7,
                0.6,
            ),
            ("c1c[nH]cn1", "pyrrole_like_nitrogen", 14.2, 0.2),
            ("O=[N+]([O-])c1c[nH]cn1", "pyrrole_like_nitrogen", 9.3, 0.3),
            ("c1ccc2[nH]cnc2c1", "pyrrole_like_nitrogen", 12.8, 0.2),
            ("c1ccc2[nH]ccc2c1", "pyrrole_like_nitrogen", 17.0, 0.2),
            ("O=Cc1c[nH]c2ccccc12", "pyrrole_like_nitrogen", 12.4, 0.5),
            ("CC(=O)c1c[nH]c2ccccc12", "pyrrole_like_nitrogen", 13.0, 0.4),
            (
                "O=[N+]([O-])c1ccc2[nH]ccc2c1",
                "pyrrole_like_nitrogen",
                14.75,
                0.2,
            ),
            ("c1ccc2[nH]nnc2c1", "pyrrole_like_nitrogen", 8.3, 0.3),
            ("Nc1nnn[nH]1", "pyrrole_like_nitrogen", 6.0, 0.3),
            ("c1ncc2[nH]cnc2n1", "pyrrole_like_nitrogen", 8.9, 0.2),
            ("N1C=NC2=CN=CN=C12", "pyrrole_like_nitrogen", 8.9, 0.2),
            ("Nc1ncnc2nc[nH]c12", "pyrrole_like_nitrogen", 9.8, 0.4),
            ("Clc1ncnc2nc[nH]c12", "pyrrole_like_nitrogen", 7.8, 0.4),
            (
                "Cn1c(=O)c2[nH]cnc2n(C)c1=O",
                "pyrrole_like_nitrogen",
                8.7,
                0.3,
            ),
            ("O=c1cccc[nH]1", "lactam_nitrogen", 11.7, 0.2),
            ("O=c1ccc[nH]n1", "lactam_nitrogen", 10.5, 0.2),
            ("O=c1ccc(=O)[nH][nH]1", "lactam_nitrogen", 5.7, 0.2),
            ("O=c1[nH][nH]c(=O)[nH]1", "lactam_nitrogen", 5.8, 0.2),
            ("Cn1c(=O)cn[nH]c1=O", "lactam_nitrogen", 9.5, 0.3),
            ("O=c1[nH]c2cncnc2[nH]1", "lactam_nitrogen", 8.2, 0.3),
            ("O=c1cc[nH]c(=O)[nH]1", "lactam_nitrogen", 9.45, 0.2),
            ("Cc1c[nH]c(=O)[nH]c1=O", "lactam_nitrogen", 9.9, 0.2),
            ("O=c1[nH]cc(F)c(=O)[nH]1", "lactam_nitrogen", 8.0, 0.3),
            ("O=c1[nH]cnc2nc[nH]c12", "pyrrole_like_nitrogen", 8.9, 0.3),
            ("Nc1nc2nc[nH]c2c(=O)[nH]1", "lactam_nitrogen", 9.3, 0.4),
            ("O=c1[nH]c(=O)c2[nH]cnc2[nH]1", "lactam_nitrogen", 7.5, 0.4),
            ("Cn1cnc2c1c(=O)[nH]c(=O)n2C", "lactam_nitrogen", 10.0, 0.6),
            (
                "O=c1[nH]c(=O)c2[nH]c(=O)[nH]c2[nH]1",
                "lactam_nitrogen",
                5.5,
                0.6,
            ),
            ("O=c1[nH]c(=O)c2nccnc2[nH]1", "lactam_nitrogen", 7.95, 0.3),
        ] {
            let found = sites(smiles);
            // In hypoxanthine both N-H have nearly the same pKa.
            let site = &found.acidic_sites[0];
            assert_eq!(site.environment, environment, "{smiles}");
            let pka = site.estimated_pka;
            assert!(
                (pka - measured).abs() < tolerance,
                "{smiles}: {pka:.2} {measured}"
            );
        }
    }

    /// The other weak acids: measured values in water at 25 °C, with the largest error allowed.
    #[test]
    fn weak_acids_have_the_measured_pka() {
        for (smiles, environment, measured, tolerance) in [
            ("CC(C)=NO", "oxime_oxygen", 12.4, 0.2),
            ("ON=Cc1ccccc1", "oxime_oxygen", 10.7, 0.2),
            ("CC(=O)C(C)=NO", "oxime_oxygen", 9.3, 0.2),
            ("CC(=NO)C(C)=NO", "oxime_oxygen", 10.6, 0.2),
            ("C[n+]1ccccc1C=NO", "oxime_oxygen", 8.0, 0.4),
            ("CC(=O)NO", "hydroxamic_acid_oxygen", 9.4, 0.2),
            ("O=C(NO)c1ccccc1", "hydroxamic_acid_oxygen", 8.8, 0.2),
            ("NC(=O)NO", "hydroxamic_acid_oxygen", 10.6, 0.2),
            ("ON1C(=O)CCC1=O", "hydroxamic_acid_oxygen", 6.0, 0.3),
            ("On1nnc2ccccc21", "n_hydroxy_azole_oxygen", 4.6, 0.2),
            ("O=C1CCC(=O)N1", "imide_nitrogen", 9.6, 0.2),
            ("O=C1NC(=O)c2ccccc21", "imide_nitrogen", 8.3, 0.2),
            ("O=C1CNC(=O)N1", "imide_nitrogen", 9.1, 0.2),
            (
                "O=C1NC(=O)C(c2ccccc2)(c2ccccc2)N1",
                "imide_nitrogen",
                8.3,
                0.3,
            ),
            ("CCC1(CC)C(=O)NC(=O)NC1=O", "imide_nitrogen", 8.0, 0.2),
            ("CCC1(CC)C(=O)N=C(O)NC1=O", "imide_oxygen", 8.0, 0.2),
            ("CCC1(c2ccccc2)C(=O)NC(=O)NC1=O", "imide_nitrogen", 7.4, 0.2),
            ("O=C1CSC(=O)N1", "imide_nitrogen", 6.7, 0.2),
            ("CC(=O)CC(C)=O", "carbon_acid", 9.0, 0.2),
            ("O=C1CCCC(=O)C1", "carbon_acid", 5.3, 0.2),
            ("CCOC(=O)CC(C)=O", "carbon_acid", 10.7, 0.5),
            ("CCOC(=O)CC(=O)OCC", "carbon_acid", 13.3, 0.2),
            ("N#CCC#N", "carbon_acid", 11.2, 0.2),
            ("C[N+](=O)[O-]", "carbon_acid", 10.2, 0.2),
            ("O=C1C=C(O)CO1", "enol_oxygen", 3.8, 0.8),
            ("CCO", "alcohol_oxygen", 15.9, 0.2),
            ("OCC(F)(F)F", "alcohol_oxygen", 12.4, 0.3),
            ("OC(O)C(Cl)(Cl)Cl", "alcohol_oxygen", 10.0, 0.4),
            // The three tautomers of edaravone
            ("CC1=NN(c2ccccc2)C(=O)C1", "carbon_acid", 7.0, 0.1),
            ("Cc1cc(=O)n(-c2ccccc2)[nH]1", "lactam_nitrogen", 7.0, 0.1),
            ("Cc1cc(O)n(-c2ccccc2)n1", "phenol_oxygen", 7.0, 0.1),
            ("O=S(O)c1ccccc1", "sulfinic_acid_oxygen", 1.8, 0.2),
            ("O=c1cccccc1O", "phenol_oxygen", 6.9, 0.2),
            ("O=c1ccc2ccc(O)cc2o1", "phenol_oxygen", 7.8, 0.3),
            ("O=C1C(O)=C(Cl)C(=O)C(O)=C1Cl", "enol_oxygen", 0.9, 0.5),
            ("O=c1cc(O)c2ccccc2o1", "phenol_oxygen", 4.1, 0.6),
        ] {
            let found = sites(smiles);
            let site = &found.acidic_sites[0];
            assert_eq!(site.environment, environment, "{smiles}");
            let pka = site.estimated_pka;
            assert!(
                (pka - measured).abs() < tolerance,
                "{smiles}: {pka:.2} {measured}"
            );
        }
        // One acceptor is not enough for a C-H acid, and an acid keeps its own site.
        for smiles in ["CC(C)=O", "CC#N", "CC(=O)OCC", "CC(=O)N"] {
            assert!(sites(smiles).acidic_sites.is_empty(), "{smiles}");
        }
        assert_eq!(sites("OC(=O)CC(=O)O").acidic_sites.len(), 2);
    }

    #[test]
    fn a_lactim_is_the_amide_it_stands_for() {
        // An amidine attracts as the amide too.
        let acidic = |smiles| sites(smiles).acidic_sites[0].estimated_pka;
        assert_eq!(acidic("NC(=N)CO"), acidic("NC(=O)CO"));
        for (lactim, amide) in [
            ("CC(O)=Nc1ccncc1", "CC(=O)Nc1ccncc1"),
            ("OC1=Nc2cnccc2CC1", "O=C1Nc2cnccc2CC1"),
        ] {
            let basic = |smiles| sites(smiles).basic_sites[0].estimated_pka;
            assert!((basic(lactim) - basic(amide)).abs() < 0.3, "{lactim}");
        }
    }

    #[test]
    fn the_sites_without_a_nitrogen_lone_pair_have_the_measured_pka() {
        let mut wrong = Vec::new();
        for (smiles, environment, measured, tolerance) in [
            ("CC1=CCCN1C", "enamine_carbon", 11.9, 0.2),
            ("CC1=CCCCN1C", "enamine_carbon", 11.4, 0.2),
            ("c1ccn2cccc2c1", "indolizine_carbon", 3.94, 0.2),
            ("Cn1ccc(=O)cc1", "pyridone_oxygen", 3.3, 0.2),
            ("Cn1ccc(=O)c2ccccc21", "pyridone_oxygen", 2.4, 0.2),
            ("CP(C)C", "phosphine_phosphorus", 8.65, 0.2),
            ("CP(C)c1ccccc1", "phosphine_phosphorus", 6.5, 0.3),
            (
                "c1ccc(P(c2ccccc2)c2ccccc2)cc1",
                "phosphine_phosphorus",
                2.73,
                0.3,
            ),
            ("C[As](C)(C)=O", "arsine_oxide_oxygen", 3.75, 0.1),
            (
                "O=[As](c1ccccc1)(c1ccccc1)c1ccccc1",
                "arsine_oxide_oxygen",
                0.99,
                0.1,
            ),
            ("CPC", "phosphine_phosphorus", 3.9, 0.2),
        ] {
            let site = &sites(smiles).basic_sites[0];
            if site.environment != environment || (site.estimated_pka - measured).abs() > tolerance
            {
                wrong.push(format!("{smiles}: {site:?} {measured}"));
            }
        }
        for (smiles, environment, measured, tolerance) in [
            ("[NH3+]CC[SeH]", "selenol_selenium", 5.0, 0.6),
            ("[SeH]c1ccccc1", "selenol_selenium", 5.9, 0.2),
            ("CCOP(O)(=S)OCC", "phosphorus_acid_oxygen", 1.5, 0.3),
            ("CC(N)=S", "thioamide_nitrogen", 13.4, 0.2),
            ("NNC(=O)c1ccccc1", "hydrazide_nitrogen", 12.5, 0.2),
            ("NNC(=O)c1ccncc1", "hydrazide_nitrogen", 10.8, 0.5),
            (
                "Nc1ncnc2c1ncn2C1OC(CO)C(O)C1O",
                "alcohol_oxygen",
                12.35,
                0.4,
            ),
        ] {
            let site = &sites(smiles).acidic_sites[0];
            if site.environment != environment || (site.estimated_pka - measured).abs() > tolerance
            {
                wrong.push(format!("{smiles}: {site:?} {measured}"));
            }
        }
        assert!(wrong.is_empty(), "{wrong:#?}");
    }

    #[test]
    fn delocalised_lone_pairs_are_not_bases() {
        for smiles in [
            "CC(=O)N",
            "CC(=O)Nc1ccccc1",
            "NC(=O)N",
            "CS(=O)(=O)N",
            "CC(N)=S",
            "c1cc[nH]c1",
            "Cn1cccc1",
            "CN(C)C=O",
            "C[N+](C)(C)C",
            "O=[N+]([O-])c1ccccc1",
            "CC#N",
            "CC(O)=N",
            "CN=C(C)O",
        ] {
            assert!(sites(smiles).basic_sites.is_empty(), "{smiles}");
        }
    }

    #[test]
    fn a_base_and_its_conjugate_acid_have_the_same_pka() {
        for (acid, base) in [
            ("OCC[NH3+]", "OCCN"),
            ("Clc1ccc[nH+]c1", "Clc1cccnc1"),
            ("[NH3+]c1ccccc1Cl", "Nc1ccccc1Cl"),
        ] {
            let acid = sites(acid).acidic_sites[0].estimated_pka;
            let base = sites(base).basic_sites[0].estimated_pka;
            assert!((acid - base).abs() < 1e-9, "{acid} {base}");
        }
    }
}
