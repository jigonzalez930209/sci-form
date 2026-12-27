//! Oximes, hydroxamic acids, imides, enols, activated C-H and alcohols.
//!
//! Each class starts from a simple compound, named beside its value, and adds the shifts of the
//! groups around it.

use super::{Graph, RingSite};
use crate::graph::BondOrder;

/// Environment label, pKa and confidence of a site.
pub(super) type Site = (&'static str, f64, f64);

/// Edaravone, 3-methyl-1-phenyl-2-pyrazolin-5-one.
pub(super) const ARYL_PYRAZOLONE: f64 = 7.0;

impl Graph<'_> {
    /// The ring of a 1-aryl-5-pyrazolone, in any of its three tautomers, given its C5 (the carbon
    /// with the oxygen).
    pub(super) fn aryl_pyrazolone(&self, carbon: usize) -> Option<Vec<usize>> {
        let hydroxyl = self
            .neighbors(carbon)
            .any(|n| self.element(n) == 8 && self.hydrogens(n) > 0);
        if self.element(carbon) != 6 || !hydroxyl && self.doubly_bonded(carbon, 8) == 0 {
            return None;
        }
        self.rings(carbon, false).into_iter().find(|ring| {
            let aryl = |n: usize| {
                self.neighbors(n)
                    .any(|group| !ring.contains(&group) && self.is_aromatic(group))
            };
            ring.len() == 5
                && ring.iter().filter(|&&n| self.element(n) == 6).count() == 3
                && [(1, 2), (4, 3)].iter().any(|&(first, second)| {
                    self.element(ring[first]) == 7
                        && self.element(ring[second]) == 7
                        && aryl(ring[first])
                })
        })
    }

    /// Whether `atom` is a carbon of a C=O or C=S group, or of the lactim form N=C-OH of one.
    fn is_acyl(&self, atom: usize) -> bool {
        self.element(atom) == 6 && (self.is_ring_carbonyl(atom) || self.is_lactim(atom))
    }

    /// Whether `carbon` is drawn as N=C-OH, the lactim form of an amide.
    pub(super) fn is_lactim(&self, carbon: usize) -> bool {
        self.doubly_bonded(carbon, 7) > 0
            && self
                .neighbors(carbon)
                .any(|n| self.element(n) == 8 && self.hydrogens(n) > 0)
    }

    /// Non-hydrogen neighbours of `atom` other than `from`.
    pub(super) fn groups(&self, atom: usize, from: usize) -> impl Iterator<Item = usize> + '_ {
        self.neighbors(atom)
            .filter(move |&n| n != from && self.element(n) != 1)
    }

    /// O-H on nitrogen: oximes, hydroxamic acids and N-hydroxy heterocycles.
    pub(super) fn n_hydroxy(&self, oxygen: usize, nitrogen: usize) -> Option<Site> {
        if self.charge(nitrogen) != 0 {
            return None;
        }
        if self.is_aromatic(nitrogen) {
            // 1-Hydroxy-2-pyridone 6.0 and 1-hydroxybenzotriazole 4.6
            if self.neighbors(nitrogen).any(|n| self.is_ring_carbonyl(n)) {
                return Some(("hydroxamic_acid_oxygen", 6.0, 0.5));
            }
            let triazole = self.aromatic_rings(nitrogen).iter().any(|ring| {
                ring.len() == 5 && ring.iter().filter(|&&n| self.element(n) == 7).count() > 2
            });
            return triazole.then_some(("n_hydroxy_azole_oxygen", 4.6, 0.5));
        }
        let double = self
            .bonds(nitrogen)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 6);
        if let Some((carbon, _)) = double {
            return Some(("oxime_oxygen", self.oxime(carbon, nitrogen), 0.6));
        }
        let acyl = self.groups(nitrogen, oxygen).find(|&n| self.is_acyl(n))?;
        Some((
            "hydroxamic_acid_oxygen",
            self.hydroxamic_acid(oxygen, nitrogen, acyl),
            0.6,
        ))
    }

    fn oxime(&self, carbon: usize, nitrogen: usize) -> f64 {
        // Acetone oxime 12.4
        let mut pka = 12.4;
        let mut acyls = 0;
        for group in self.neighbors(carbon).filter(|&n| n != nitrogen) {
            pka -= match self.element(group) {
                1 => 0.9,
                // Diacetyl monoxime 9.3, isonitrosoacetylacetone 7.4
                6 if self.is_ring_carbonyl(group) => {
                    acyls += 1;
                    if acyls == 1 {
                        3.1
                    } else {
                        2.0
                    }
                }
                // Benzaldoxime 10.7, pyridine-4-aldoxime 10.0, pralidoxime 8.0
                6 if self.is_aromatic(group) => {
                    let cation = self
                        .aromatic_rings(group)
                        .iter()
                        .flatten()
                        .any(|&n| self.charge(n) > 0);
                    0.9 + 0.9 * self.sum_sigma(group, RingSite::Acid)
                        + if cation { 2.0 } else { 0.0 }
                }
                6 if self.doubly_bonded(group, 7) > 0 => 1.8, // dimethylglyoxime 10.6
                7 => 0.0,
                _ => self.sigma_star(group, &mut vec![carbon]).max(0.0),
            };
        }
        pka
    }

    fn hydroxamic_acid(&self, oxygen: usize, nitrogen: usize, acyl: usize) -> f64 {
        let group = self
            .groups(acyl, nitrogen)
            .find(|&n| !matches!(self.element(n), 8 | 16));
        let mut pka = match group {
            Some(ring) if self.is_aromatic(ring) => 8.8 - self.sum_sigma(ring, RingSite::Acid),
            Some(n) if self.element(n) == 7 => 10.6, // hydroxyurea
            Some(carbon) => 9.4 - self.sigma_star(carbon, &mut vec![acyl]),
            None => 9.4,
        };
        for other in self.groups(nitrogen, oxygen).filter(|&n| n != acyl) {
            pka -= if self.is_acyl(other) {
                3.4 // N-hydroxysuccinimide 6.0
            } else if self.is_aromatic(other) {
                0.6 + 0.6 * self.sum_sigma(other, RingSite::Acid) // N-phenylbenzohydroxamic 8.2
            } else {
                0.5
            };
        }
        pka
    }

    /// N-H between two C=O groups, given from its nitrogen; also for the lactim form of one.
    pub(super) fn imide(&self, nitrogen: usize) -> Option<f64> {
        let acyls: Vec<usize> = self
            .neighbors(nitrogen)
            .filter(|&n| self.is_acyl(n))
            .collect();
        if acyls.len() < 2 || self.is_aromatic(nitrogen) {
            return None;
        }
        let rings = self.rings(nitrogen, false);
        let Some(ring) = rings.iter().find(|r| acyls.iter().all(|n| r.contains(n))) else {
            return Some(11.4);
        };
        // Succinimide 9.6 and glutarimide 11.4
        let five = ring.len() == 5;
        let mut pka = if five { 9.6 } else { 11.4 };
        let mut carbonyls = 0;
        for &member in &ring[1..] {
            match self.element(member) {
                6 if self.is_acyl(member) => {
                    carbonyls += 1;
                    if self.doubly_bonded(member, 16) > 0 {
                        pka -= 0.7; // thiopental 7.5
                    }
                }
                6 if self.is_aromatic(member) => pka -= 0.65, // phthalimide 8.3
                // Phenobarbital 7.4, phenytoin 8.3
                6 => {
                    let aryls = self
                        .neighbors(member)
                        .filter(|n| !ring.contains(n) && self.is_aromatic(*n));
                    pka -= 0.5 * aryls.count() as f64;
                }
                7 if five => pka -= 0.5, // hydantoin 9.1
                8 => pka -= 3.5,         // dimethadione 6.1
                16 => pka -= 2.9,        // thiazolidinedione 6.7
                _ => {}
            }
        }
        // Barbital 8.0, parabanic acid 6.1
        Some(pka - 3.4 * f64::from((carbonyls - 2).max(0)))
    }

    /// O-H on a carbon that is neither aromatic nor part of an acid.
    pub(super) fn carbon_hydroxyl(&self, oxygen: usize, carbon: usize) -> Option<Site> {
        if let Some((nitrogen, _)) = self
            .bonds(carbon)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 7)
        {
            // A barbiturate drawn as its lactim
            return self.imide(nitrogen).map(|pka| ("imide_oxygen", pka, 0.5));
        }
        if let Some((other, _)) = self
            .bonds(carbon)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 6)
        {
            return self
                .enol(carbon, other)
                .map(|pka| ("enol_oxygen", pka, 0.5));
        }
        if self
            .bonds(carbon)
            .any(|(_, order)| order != BondOrder::Single)
        {
            return None;
        }
        // Ethanol 15.9, trifluoroethanol 12.4, chloral hydrate 10.0
        let sigma: f64 = self
            .groups(carbon, oxygen)
            .map(|n| self.sigma_star(n, &mut vec![carbon]))
            .sum();
        // The 2',3'-diol of a riboside: the neighbour O-H holds the anion, adenosine 12.35.
        let riboside = self.rings(carbon, false).iter().any(|ring| {
            let hydroxyl = |n: usize| {
                self.neighbors(n)
                    .any(|o| self.element(o) == 8 && self.hydrogens(o) > 0)
            };
            ring.len() == 5
                && ring.iter().any(|&n| self.element(n) == 8)
                && (hydroxyl(ring[1]) || hydroxyl(ring[4]))
        });
        let diol = if riboside { 1.2 } else { 0.0 };
        Some(("alcohol_oxygen", 15.9 - 1.42 * sigma - diol, 0.5))
    }

    /// Enol of a dicarbonyl compound, HO-C=C with a C=O on either carbon.
    fn enol(&self, carbon: usize, other: usize) -> Option<f64> {
        let acyl = |n: &usize| self.element(*n) == 6 && self.doubly_bonded(*n, 8) > 0;
        if let Some(carbonyl) = self.groups(other, carbon).find(acyl) {
            // A vinylogous acid: tetronic acid 3.8, ascorbic acid 4.1, dimedone 5.2; open chain,
            // acetylacetone enol 8.2.
            let cyclic = self
                .rings(carbon, false)
                .iter()
                .any(|ring| ring.contains(&carbonyl));
            let halogens: f64 = self
                .groups(other, carbon)
                .filter(|&n| matches!(self.element(n), 9 | 17 | 35 | 53))
                .map(|n| 9.0 * self.hammett(n, other).meta) // chloranilic acid 0.9
                .sum();
            return Some(if cyclic { 4.5 } else { 8.2 } - halogens);
        }
        // Enols of 1,2-diketones: 3-methylcyclopentane-1,2-dione 9.2, cyclohexane-1,2-dione 10.7
        let six = self.rings(carbon, false).iter().any(|r| r.len() == 6);
        self.groups(carbon, other)
            .any(|n| acyl(&n))
            .then_some(if six { 10.7 } else { 9.5 })
    }

    /// C-H next to a nitro group or to two acceptors.
    pub(super) fn carbon_acid(&self, carbon: usize) -> Option<f64> {
        if self
            .bonds(carbon)
            .any(|(_, order)| order != BondOrder::Single)
        {
            return None;
        }
        if let Some(ring) = self
            .neighbors(carbon)
            .filter_map(|n| self.aryl_pyrazolone(n))
            .find(|ring| ring.contains(&carbon))
        {
            // An acyl group on C4 counts as the third one of triacetylmethane.
            let acyl = self
                .neighbors(carbon)
                .any(|n| !ring.contains(&n) && self.doubly_bonded(n, 8) > 0);
            return Some(ARYL_PYRAZOLONE - if acyl { 3.1 } else { 0.0 });
        }
        let mut acceptors = Vec::new();
        let mut carbonyls = Vec::new();
        let (mut nitro, mut alkyls, mut aryls) = (0, 0, 0);
        for group in self.neighbors(carbon) {
            let bonded_to = |element: u8| {
                self.groups(group, carbon)
                    .any(|n| self.element(n) == element)
            };
            match self.element(group) {
                7 if self.terminal_oxygens(group) >= 2 => nitro += 1,
                16 if self.terminal_oxygens(group) >= 2 => acceptors.push(7.2),
                6 if self.doubly_bonded(group, 8) > 0 => {
                    let oxygens: Vec<usize> = self
                        .groups(group, carbon)
                        .filter(|&n| self.element(n) == 8)
                        .collect();
                    let acid = oxygens
                        .iter()
                        .any(|&n| self.hydrogens(n) > 0 || self.charge(n) < 0);
                    if acid {
                        return None; // its own O-H is the acid
                    }
                    carbonyls.push(group);
                    acceptors.push(if self.hydrogens(group) > 0 {
                        11.0
                    } else if oxygens.len() > 1 || bonded_to(7) {
                        6.85
                    } else {
                        9.0
                    });
                }
                6 if self.has_bond(group, BondOrder::Triple) && bonded_to(7) => acceptors.push(7.9),
                6 if self.is_aromatic(group) => aryls += 1,
                6 => alkyls += 1,
                _ => {}
            }
        }
        if nitro > 0 {
            // Nitromethane 10.2, nitroethane 8.6, 2-nitropropane 7.7; nitroacetone 5.1
            return Some(match nitro + acceptors.len() {
                1 => 10.2 - 1.3 * f64::from(alkyls.min(2)),
                _ => 5.1,
            });
        }
        if acceptors.len() < 2 {
            return None;
        }
        let ring = self
            .rings(carbon, false)
            .into_iter()
            .find(|ring| carbonyls.len() > 1 && carbonyls.iter().all(|n| ring.contains(n)));
        if let Some(ring) = &ring {
            if ring.iter().filter(|&&n| self.is_acyl(n)).count() > 2 {
                return Some(4.0); // barbituric acid
            }
        }
        // Acetylacetone 9.0, ethyl acetoacetate 10.7, diethyl malonate 13.3, malononitrile 11.2;
        // triacetylmethane 5.9.
        acceptors.sort_by(|a: &f64, b| b.total_cmp(a));
        let mut pka = 27.0 - acceptors[0] - acceptors[1] - 3.0 * (acceptors.len() - 2) as f64;
        // 1,3-Cyclohexanedione 5.3, 1,3-cyclopentanedione 4.5
        pka -= match ring.map(|ring| ring.len()) {
            Some(5) => 4.3,
            Some(_) => 3.7,
            None => 0.0,
        };
        // 3-Methylacetylacetone 11.0, 3-phenylacetylacetone 9.4
        Some(pka + 2.0 * f64::from(alkyls) + 0.4 * f64::from(aryls))
    }
}
