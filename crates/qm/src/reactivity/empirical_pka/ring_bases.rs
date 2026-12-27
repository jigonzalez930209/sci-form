//! Conjugate acids of the nitrogens of aromatic rings, and of the imines on them.

use super::{Graph, RingSite};
use crate::graph::BondOrder;

impl Graph<'_> {
    /// Conjugate acid of a nitrogen of an aromatic ring.
    pub(super) fn ring_nitrogen(&self, nitrogen: usize) -> f64 {
        // Next to an exocyclic C=N the site is an amidine: 1-methyl-2-iminopyrimidine, 10.8.
        let imine = self
            .neighbors(nitrogen)
            .find(|&n| self.doubly_bonded(n, 7) > 0);
        if let Some(pka) = imine.and_then(|carbon| self.ring_imine(carbon)) {
            return pka;
        }
        let rings = self.aromatic_rings(nitrogen);
        if let Some(five) = rings.iter().find(|ring| ring.len() == 5) {
            return self.azole_nitrogen(five);
        }
        let pka = 5.25 - 5.90 * self.sum_sigma(nitrogen, RingSite::Pyridine);
        match rings.first() {
            Some(six) => {
                pka + self.diazine_shift(six) + self.azaindole_shift(six)
                    - self.fused_substituents(six)
                    - self.further_amino_groups(six)
            }
            None => pka,
        }
    }

    /// Whether `atom` is shared by two aromatic rings.
    fn is_shared(&self, atom: usize) -> bool {
        self.bonds(atom)
            .filter(|&(_, order)| order == BondOrder::Aromatic)
            .count()
            > 2
    }

    /// Aromatic rings fused to `ring`.
    fn fused_rings(&self, ring: &[usize]) -> Vec<Vec<usize>> {
        let mut found: Vec<Vec<usize>> = Vec::new();
        for &member in ring.iter().filter(|&&n| self.is_shared(n)) {
            for other in self.aromatic_rings(member) {
                let new = other.iter().any(|n| !ring.contains(n))
                    && !found.iter().any(|f| other.iter().all(|n| f.contains(n)));
                if new {
                    found.push(other);
                }
            }
        }
        found
    }

    /// Gain that the plain sum of σ gives in excess for a second amino group. Once one is
    /// conjugated with the nitrogen, another on the other side or a meta one adds nothing:
    /// 2,3-diaminopyridine 6.9 and 2-aminopyridine 6.9; 3,4-diaminopyridine and
    /// 4-aminopyridine 9.1; 2,4,6-triaminopyrimidine 6.8.
    fn further_amino_groups(&self, ring: &[usize]) -> f64 {
        let amino = |place: usize| {
            self.bonds(ring[place])
                .filter(|&(group, order)| order == BondOrder::Single && self.element(group) == 7)
                .map(|(group, _)| self.hammett(group, ring[place]))
                .find(|sigma| sigma.meta < 0.0)
        };
        let beside = [amino(1), amino(5)];
        // A triazine is too poor in electrons for that: melamine 5.0.
        let triazine = ring[1..].iter().filter(|&&n| self.is_aza(n)).count() > 1;
        if triazine || beside.iter().all(Option::is_none) && amino(3).is_none() {
            return 0.0;
        }
        let mut excess: f64 = [amino(2), amino(4)].iter().flatten().map(|s| -s.meta).sum();
        if let [Some(one), Some(other)] = &beside {
            let place = RingSite::Pyridine as usize;
            excess -= one.ortho[place].max(other.ortho[place]);
        }
        5.90 * excess
    }

    /// Corrections of a ring with a second free nitrogen, given from the site.
    fn diazine_shift(&self, ring: &[usize]) -> f64 {
        if !ring[1..].iter().any(|&n| self.is_aza(n)) {
            return 0.0;
        }
        let fused = self.fused_rings(ring);
        // The heteroatoms of a fused ring: adenosine 3.5, 4-aminopteridine 3.6.
        let withdrawal: f64 = fused
            .iter()
            .flatten()
            .filter(|n| !ring.contains(n))
            .map(|&n| match self.element(n) {
                7 | 8 => 0.75,
                16 => 1.5,
                _ => 0.0,
            })
            .sum();
        // An amino group counts for more than in pyridine: 2-aminopyrimidine 3.45,
        // 4-aminopyrimidine 5.7, melamine 5.0.
        let amino = ring[1..].iter().any(|&member| {
            self.bonds(member).any(|(group, order)| {
                order == BondOrder::Single
                    && self.element(group) == 7
                    && self.hammett(group, member).meta < 0.0
            })
        });
        let mut shift = -withdrawal;
        if amino && withdrawal == 0.0 {
            shift += 0.65;
        }
        // The cation of a fused pyrimidine adds water at C4 if there is only a hydrogen there:
        // quinazoline 3.5, pteridine 4.05.
        let pyrimidine = self.is_aza(ring[2]) || self.is_aza(ring[4]);
        let open = ring.iter().any(|&n| {
            self.element(n) == 6
                && self.hydrogens(n) > 0
                && self.neighbors(n).any(|m| self.is_aza(m))
                && self
                    .neighbors(n)
                    .any(|m| self.element(m) == 6 && self.is_shared(m))
        });
        // An 8-azapurine does it too, but a purine does not.
        let electron_poor = |other: &Vec<usize>| {
            other.len() == 6 || other.iter().filter(|&&n| self.element(n) == 7).count() == 3
        };
        if pyrimidine && open && fused.iter().all(electron_poor) {
            shift += 2.1 + withdrawal;
        }
        shift
    }

    /// Gain of a pyridine or pyrimidine nitrogen from the nitrogen of a fused pyrrole:
    /// 5-azaindole 8.3, 6-azaindole 8.0, 4-azaindole 6.9 and 7-azaindole 4.6.
    fn azaindole_shift(&self, ring: &[usize]) -> f64 {
        for five in self.fused_rings(ring).iter().filter(|r| r.len() == 5) {
            let hetero: Vec<usize> = five
                .iter()
                .copied()
                .filter(|&n| self.element(n) != 6)
                .collect();
            let [donor] = hetero[..] else { continue };
            if self.element(donor) != 7 {
                continue;
            }
            let Some(place) = ring
                .iter()
                .position(|&n| self.neighbors(n).any(|m| m == donor))
            else {
                continue;
            };
            let next_to_other = [ring[1], ring[5]]
                .iter()
                .any(|&n| self.is_shared(n) && n != ring[place]);
            return match place.min(6 - place) {
                1 => -0.6,
                2 if next_to_other => 1.7,
                _ => 3.0,
            };
        }
        0.0
    }

    /// Loss from the groups on a benzene ring fused next to the nitrogen, as in quinoline.
    fn fused_substituents(&self, ring: &[usize]) -> f64 {
        let sides = [ring[1], ring[5]]
            .iter()
            .filter(|&&n| self.is_shared(n))
            .count();
        // A benzo ring on one side: quinoline 4.9, but acridine 5.6
        let benzo = |other: &[usize]| other.iter().all(|&n| self.element(n) == 6);
        let mut loss = 0.0;
        for bridge in [ring[1], ring[5]] {
            for other in self.aromatic_rings(bridge) {
                let same = other.iter().all(|n| ring.contains(n));
                if same || other.len() != 6 {
                    continue;
                }
                if sides == 1 && benzo(&other) {
                    loss += 0.35;
                }
                // The other shared atom is beside `bridge`; the position para to it, C7 of
                // quinoline, conjugates with the nitrogen.
                let shared_first = ring.contains(&other[1]);
                for (place, &member) in other.iter().enumerate().skip(1) {
                    let place = if shared_first { place } else { 6 - place };
                    for (group, order) in self.bonds(member) {
                        if order != BondOrder::Single || self.element(group) == 1 {
                            continue;
                        }
                        let sigma = self.hammett(group, member);
                        let lone_pair = matches!(self.element(group), 7 | 16)
                            && self.terminal_oxygens(group) == 0;
                        loss += match place {
                            // 7-Aminoquinoline 6.65, 3-aminoacridine 8.0
                            4 if sides == 2 => 3.4 * sigma.para,
                            4 => 2.8 * sigma.para,
                            // 8-Aminoquinoline 3.95 bonds to the nitrogen by its hydrogen
                            5 if lone_pair => 1.1,
                            // 6-Nitroquinoline 2.7
                            _ => 2.8 * sigma.meta,
                        };
                    }
                }
            }
        }
        loss
    }

    /// Conjugate acid of a five-membered ring, given from its free nitrogen.
    fn azole_nitrogen(&self, five: &[usize]) -> f64 {
        // The parent depends on the other heteroatoms of the ring.
        let mut pka = 7.0;
        let mut pyrazole = false;
        for (place, &member) in five.iter().enumerate().skip(1) {
            let adjacent = place == 1 || place == 4;
            pka -= match (self.element(member), adjacent) {
                (8, false) => 6.2,
                (16, false) => 4.5,
                (8, true) => 9.0,
                (16, true) => 7.0,
                (7, true) => {
                    pyrazole = true;
                    4.5
                }
                (7, false) if self.is_aza(member) => 4.5,
                _ => 0.0,
            };
            // The chain on the other nitrogen: 1-benzylimidazole 6.7, benzimidazole ribosides 4.3
            if self.element(member) == 7 {
                for group in self.neighbors(member).filter(|n| !five.contains(n)) {
                    if self.element(group) == 6 && !self.is_aromatic(group) {
                        pka -= 0.35 * self.amine_loss(group, &mut vec![member]);
                    }
                }
            }
        }
        if five.iter().any(|&member| self.is_shared(member)) {
            // Benzimidazole 5.5, and 1.6 less for each nitrogen of the other ring (purine 2.4).
            // Its C=O groups count too: theophylline 1.7, hypoxanthine 2.0.
            let others = self.fused_six_rings(five);
            let carbonyls = others.iter().filter(|&&n| self.is_ring_carbonyl(n)).count();
            pka -= 1.5 + 1.6 * self.fused_nitrogens(five) as f64 + 1.9 * carbonyls as f64;
            // 5-Nitrobenzimidazole 3.5: meta to one end of the azole and para to the other
            for &member in others.iter().filter(|&&n| self.element(n) == 6) {
                for (group, order) in self.bonds(member) {
                    if order == BondOrder::Single && self.element(group) != 1 {
                        let sigma = self.hammett(group, member);
                        pka -= 2.8 * (sigma.meta + sigma.para) / 2.0;
                    }
                }
            }
        }
        // 4-Bromoimidazole 3.6 and 4-methylimidazole 7.5: about 9 times σ(meta). Acceptors count
        // for less in pyrazoles: 4-bromopyrazole 0.6.
        for &member in five.iter().filter(|&&n| self.element(n) == 6) {
            for (group, order) in self.bonds(member) {
                if order != BondOrder::Aromatic && self.element(group) != 1 {
                    let sigma = self.hammett(group, member).meta;
                    pka -= if pyrazole && sigma > 0.0 { 4.8 } else { 9.0 } * sigma;
                }
            }
        }
        pka
    }

    /// Conjugate acid of an imine on the aromatic ring atom `carbon`: 1-methyl-2-pyridonimine
    /// 12.2, 1-methyl-2-iminopyrimidine 10.8, 3-methyl-2-thiazolonimine 9.6.
    pub(super) fn ring_imine(&self, carbon: usize) -> Option<f64> {
        let rings = self.aromatic_rings(carbon);
        let ring = rings
            .iter()
            .find(|ring| ring.iter().any(|&n| self.element(n) == 7))?;
        let last = ring.len() - 1;
        let between = self.element(ring[1]) == 7 && self.element(ring[last]) == 7;
        let mut pka = 12.2;
        for (place, &member) in ring.iter().enumerate().skip(1) {
            if self.is_aza(member) {
                // 1-Methyl-4-iminopyrimidine 12.2
                pka -= if between { 1.4 } else { 0.0 };
            } else if matches!(self.element(member), 8 | 16) {
                pka -= 2.6;
            } else if self.element(member) == 6 {
                for (group, order) in self.bonds(member) {
                    if order == BondOrder::Single && self.element(group) != 1 {
                        let sigma = self.hammett(group, member);
                        let donor = ring.len() == 6 && place != 3 && sigma.para < 0.0;
                        pka -= 3.0 * if donor { sigma.para } else { sigma.meta };
                    }
                }
            }
        }
        // 1-Methyl-2-(methylimino)pyrimidine 11.7
        let alkyl = self
            .neighbors(carbon)
            .filter(|n| !ring.contains(n))
            .flat_map(|n| self.neighbors(n))
            .any(|n| n != carbon && self.element(n) == 6 && !self.is_aromatic(n));
        Some(pka + if alkyl { 0.8 } else { 0.0 })
    }
}
