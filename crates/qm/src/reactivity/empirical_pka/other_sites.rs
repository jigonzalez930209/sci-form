//! Bases that are not nitrogens with a free lone pair, and acids of the heavier chalcogens
//! and of thioamides and hydrazides.

use super::weak_acids::Site;
use super::{Graph, RingSite};
use crate::graph::BondOrder;

impl Graph<'_> {
    /// Conjugate acids of the sites that are not nitrogens.
    pub(super) fn other_base(&self, atom: usize) -> Option<Site> {
        if self.charge(atom) != 0 {
            return None;
        }
        match self.element(atom) {
            6 if self.is_aromatic(atom) => self
                .indolizine(atom)
                .map(|pka| ("indolizine_carbon", pka, 0.5)),
            6 => self.enamine(atom).map(|pka| ("enamine_carbon", pka, 0.5)),
            8 => self
                .pyridone(atom)
                .map(|pka| ("pyridone_oxygen", pka, 0.5))
                .or_else(|| {
                    self.arsine_oxide(atom)
                        .map(|pka| ("arsine_oxide_oxygen", pka, 0.5))
                }),
            15 => self
                .phosphine(atom)
                .map(|pka| ("phosphine_phosphorus", pka, 0.5)),
            _ => None,
        }
    }

    /// Whether every bond of `atom` is single.
    fn is_saturated(&self, atom: usize) -> bool {
        self.bonds(atom)
            .all(|(_, order)| order == BondOrder::Single)
    }

    /// Carbon beta to the nitrogen of a cyclic enamine, which takes the proton: 1,2-dimethyl-
    /// 2-pyrroline 11.9 and 1,2-dimethyl-2-piperideine 11.4 (Adams and Mahan, 1942). With N-H the
    /// acid is that of the imine tautomer, 7.1.
    fn enamine(&self, carbon: usize) -> Option<f64> {
        let (alpha, _) = self
            .bonds(carbon)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 6)?;
        let plain = |n: usize| {
            self.element(n) == 1
                || self.element(n) == 6 && (self.is_saturated(n) || self.is_aromatic(n))
        };
        let nitrogen = self
            .neighbors(alpha)
            .find(|&n| self.element(n) == 7 && self.charge(n) == 0)?;
        // An acceptor on the double bond or on the nitrogen takes the lone pair away.
        let free = self.neighbors(carbon).all(|n| n == alpha || plain(n))
            && self
                .neighbors(alpha)
                .all(|n| n == carbon || n == nitrogen || plain(n))
            && self
                .neighbors(nitrogen)
                .all(|n| n == alpha || self.element(n) == 1 || self.is_saturated(n) && plain(n));
        if !free {
            return None;
        }
        let ring = self
            .rings(nitrogen, false)
            .into_iter()
            .find(|ring| ring.contains(&carbon) && ring.contains(&alpha))?;
        match (ring.len(), self.hydrogens(nitrogen)) {
            (5, 0) => Some(11.9),
            (6, 0) => Some(11.4),
            (5 | 6, _) => Some(7.1),
            _ => None,
        }
    }

    /// C3 of an indolizine, which takes the proton: 3.9. Alkyl groups count as in pyridine, but one
    /// on C3 hinders the protonation.
    fn indolizine(&self, carbon: usize) -> Option<f64> {
        let nitrogen = self
            .neighbors(carbon)
            .find(|&n| self.element(n) == 7 && self.neighbors(n).count() == 3)?;
        let rings = self.aromatic_rings(nitrogen);
        let five = rings.iter().find(|ring| ring.len() == 5)?;
        let six = rings.iter().find(|ring| ring.len() == 6)?;
        let only_carbon = |ring: &[usize]| ring[1..].iter().all(|&n| self.element(n) == 6);
        if !five.contains(&carbon)
            || six.contains(&carbon)
            || !only_carbon(five)
            || !only_carbon(six)
        {
            return None;
        }
        let mut pka = 3.9;
        for &member in five[1..].iter().chain(&six[1..]) {
            for (group, order) in self.bonds(member) {
                if order == BondOrder::Aromatic || self.element(group) == 1 {
                    continue;
                }
                // The effect of other groups is not known.
                let taft = self.sigma_star(group, &mut vec![member]);
                if self.element(group) != 6 || !self.is_saturated(group) || taft > 0.0 {
                    return None;
                }
                if member != carbon {
                    pka -= 5.90 * self.hammett(group, member).para;
                }
            }
        }
        Some(pka)
    }

    /// Oxygen of an N-alkylated 4-pyridone, 3.3, or 4-quinolone, 2.4. Amides, ureas and
    /// 2-pyridones are left out: they are not protonated in water above pH 1.
    fn pyridone(&self, oxygen: usize) -> Option<f64> {
        let (carbon, _) = self
            .bonds(oxygen)
            .find(|&(n, order)| order == BondOrder::Double && self.element(n) == 6)?;
        let rings = self.aromatic_rings(carbon);
        let [ring] = &rings[..] else { return None };
        if ring.len() != 6 || self.element(ring[3]) != 7 || self.hydrogens(ring[3]) > 0 {
            return None;
        }
        let others = ring.iter().filter(|&&n| self.element(n) != 6).count();
        if others > 1 || self.fused_nitrogens(ring) > 0 {
            return None;
        }
        let mut pka = 3.3;
        for &member in &ring[1..] {
            let aromatic = |&(_, order): &(usize, BondOrder)| order == BondOrder::Aromatic;
            if self.bonds(member).filter(aromatic).count() > 2 {
                pka -= 0.45; // each shared atom of a benzo ring
            } else if self.element(member) == 6 {
                for (group, order) in self.bonds(member) {
                    if order == BondOrder::Double {
                        return None;
                    }
                    if order == BondOrder::Single && self.element(group) != 1 {
                        pka -= 5.9 * self.hammett(group, member).meta;
                    }
                }
            }
        }
        Some(pka)
    }

    /// Oxygen of a tertiary arsine oxide: trimethyl 3.75, triphenyl 1.0. Cacodylic acid 1.6.
    fn arsine_oxide(&self, oxygen: usize) -> Option<f64> {
        let arsenic = self.neighbors(oxygen).next()?;
        if self.element(arsenic) != 33 || self.neighbors(oxygen).count() != 1 {
            return None;
        }
        let groups: Vec<usize> = self.groups(arsenic, oxygen).collect();
        let carbons = groups.iter().filter(|&&n| self.element(n) == 6).count();
        let aryls = groups.iter().filter(|&&n| self.is_aromatic(n)).count();
        match (groups.len(), carbons) {
            (3, 3) => Some(3.75 - 0.92 * aryls as f64),
            (3, 2) => Some(1.6),
            _ => None,
        }
    }

    /// Trimethylphosphine 8.65, dimethylphenylphosphine 6.5, methyldiphenylphosphine 4.6,
    /// triphenylphosphine 2.7; dimethylphosphine 3.9.
    fn phosphine(&self, phosphorus: usize) -> Option<f64> {
        if !self.is_saturated(phosphorus) || self.neighbors(phosphorus).count() != 3 {
            return None;
        }
        let mut pka = 8.65;
        for group in self.neighbors(phosphorus) {
            pka -= match self.element(group) {
                1 => 4.75,
                6 if self.is_aromatic(group) => 2.0 + 2.0 * self.sum_sigma(group, RingSite::Acid),
                // Tris(2-carboxyethyl)phosphine 7.7
                6 => 2.67 * self.sigma_star(group, &mut vec![phosphorus]).max(0.0),
                _ => return None,
            };
        }
        Some(pka)
    }

    /// Se-H: 2-aminoethaneselenol 5.0, selenocysteine 5.2, benzeneselenol 5.9.
    pub(super) fn selenol(&self, selenium: usize) -> f64 {
        match self.neighbors(selenium).find(|&n| self.element(n) != 1) {
            None => 3.9, // hydrogen selenide
            Some(ring) if self.is_aromatic(ring) => {
                5.9 - 1.8 * self.sum_sigma(ring, RingSite::Phenol)
            }
            Some(group) => 7.0 - 3.50 * self.sigma_star(group, &mut vec![selenium]),
        }
    }

    /// N-H of a thioamide or of a hydrazide.
    pub(super) fn thioamide_or_hydrazide(&self, nitrogen: usize) -> Option<Site> {
        if self.groups(nitrogen, nitrogen).any(|n| self.is_aromatic(n)) {
            return None;
        }
        let carbon = self
            .groups(nitrogen, nitrogen)
            .find(|&n| self.doubly_bonded(n, 16) + self.doubly_bonded(n, 8) > 0)?;
        let others: Vec<usize> = self
            .groups(carbon, nitrogen)
            .filter(|&n| {
                matches!(self.element(n), 6 | 7)
                    || self.element(n) == 8 && self.neighbors(n).count() > 1
            })
            .collect();
        let [group] = others[..] else { return None };
        if self.element(group) != 6 {
            return None; // thioureas, ureas and carbamates
        }
        if self.doubly_bonded(carbon, 16) > 0 {
            // Thioacetamide 13.4, dithiooxamide 11.0. An aryl group counts as in the hydroxamic acids.
            let pka = if self.is_ring_carbonyl(group) {
                11.0
            } else if self.is_aromatic(group) {
                12.8 - self.sum_sigma(group, RingSite::Acid)
            } else {
                13.4 - self.sigma_star(group, &mut vec![carbon])
            };
            return Some(("thioamide_nitrogen", pka, 0.4));
        }
        // Benzohydrazide 12.5, isoniazid 10.8; alkyl groups as in the hydroxamic acids
        let hydrazide = self
            .groups(nitrogen, carbon)
            .any(|n| self.element(n) == 7 && self.hydrogens(n) == 2);
        hydrazide.then(|| {
            let pka = if self.is_aromatic(group) {
                12.5 - 2.8 * self.sum_sigma(group, RingSite::Acid)
            } else {
                13.1 - self.sigma_star(group, &mut vec![carbon])
            };
            ("hydrazide_nitrogen", pka, 0.4)
        })
    }
}
