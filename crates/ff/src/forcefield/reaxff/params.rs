//! ReaxFF parameters, organised by element, pair, angle and torsion.
//!
//! The values come from a force-field file ([`Ffield`]); the combination
//! rules turn them into the constants that the energy terms use.

use super::ffield::Ffield;
use sci_form_core::io::element_from_symbol;

/// The published C/H/O combustion force field.
const FFIELD_CHO: &str = include_str!("ffield_cho.dat");

/// General parameters, with the symbols of the ReaxFF papers.
#[derive(Debug, Clone)]
pub(super) struct General {
    pub boc1: f64,
    pub boc2: f64,
    pub coa2: f64,
    pub coa3: f64,
    pub coa4: f64,
    /// Triple-bond stabilisation exponents and energy.
    pub trip2: f64,
    pub trip3: f64,
    pub trip4: f64,
    pub trip_energy: f64,
    /// C₂ correction (kcal/mol).
    pub c2: f64,
    pub ovun3: f64,
    pub ovun4: f64,
    pub ovun6: f64,
    pub ovun7: f64,
    pub ovun8: f64,
    pub val6: f64,
    pub val8: f64,
    pub val9: f64,
    pub val10: f64,
    pub lp1: f64,
    pub pen2: f64,
    pub pen3: f64,
    pub pen4: f64,
    pub tor2: f64,
    pub tor3: f64,
    pub tor4: f64,
    pub cot2: f64,
    pub vdw1: f64,
    /// Bond order below which there is no bond.
    pub bond_cut: f64,
    /// Non-bonded cutoff (Å).
    pub cutoff: f64,
}

/// Parameters of one element.
#[derive(Debug, Clone)]
pub(super) struct Atom {
    pub element: u8,
    pub valence: f64,
    pub valence_e: f64,
    pub valence_boc: f64,
    pub valence_val: f64,
    pub ovun2: f64,
    pub ovun5: f64,
    pub lp2: f64,
    pub val3: f64,
    pub val5: f64,
    /// Electronegativity (eV), half hardness (eV) and shielding (Å⁻¹).
    pub chi: f64,
    pub eta: f64,
    pub gamma: f64,
    /// Can accept (or donate through) a hydrogen bond.
    pub hbond_heavy: bool,
}

/// Bond parameters of a pair of elements.
#[derive(Debug, Clone)]
pub(super) struct Bond {
    /// `(r0, p1, p2)` of `exp(p1 (r/r0)^p2)` for σ, π and ππ, when present.
    pub orders: [Option<(f64, f64, f64)>; 3],
    pub de: [f64; 3],
    pub be1: f64,
    pub be2: f64,
    pub ovun1: f64,
    /// Over-coordination and 1–3 corrections apply to this pair.
    pub correct_over: bool,
    pub correct_13: bool,
    pub boc3: f64,
    pub boc4: f64,
    pub boc5: f64,
}

/// Parameters of a pair of elements.
#[derive(Debug, Clone)]
pub(super) struct Pair {
    pub bond: Option<Bond>,
    pub d: f64,
    pub alpha: f64,
    pub r_vdw: f64,
    pub gamma_w: f64,
}

#[derive(Debug, Clone)]
pub(super) struct Angle {
    pub theta00: f64,
    pub val1: f64,
    pub val2: f64,
    pub coa1: f64,
    pub val7: f64,
    pub pen1: f64,
    pub val4: f64,
}

#[derive(Debug, Clone)]
pub(super) struct Torsion {
    pub v: [f64; 3],
    pub tor1: f64,
    pub cot1: f64,
}

#[derive(Debug, Clone)]
pub(super) struct HydrogenBond {
    pub r0: f64,
    pub hb1: f64,
    pub hb2: f64,
    pub hb3: f64,
}

/// A complete ReaxFF parameter set.
#[derive(Debug, Clone)]
pub struct ReaxffParams {
    pub(super) general: General,
    pub(super) atoms: Vec<Atom>,
    pairs: Vec<Pair>,
    angles: Vec<Vec<Angle>>,
    torsions: Vec<Option<Torsion>>,
    hydrogen_bonds: Vec<Option<HydrogenBond>>,
}

impl ReaxffParams {
    /// The C/H/O combustion force field of Chenoweth, van Duin and Goddard,
    /// *J. Phys. Chem. A* **2008**, 112, 1040 (`ffield.reax.cho`).
    pub fn cho() -> Self {
        Ffield::parse(FFIELD_CHO)
            .and_then(|ffield| Self::from_ffield(&ffield))
            .expect("the built-in ReaxFF force field is valid")
    }

    /// Old name of [`ReaxffParams::cho`]. The set never had published nitrogen
    /// parameters, and nitrogen is now an error.
    #[deprecated(note = "use `ReaxffParams::cho`; there are no nitrogen parameters")]
    pub fn default_chon() -> Self {
        Self::cho()
    }

    /// Build the parameters from a parsed force-field file.
    ///
    /// # Errors
    ///
    /// Returns an error when a section is incomplete, or when the file asks for
    /// something this implementation does not have: elements heavier than neon
    /// (they use other lone-pair rules) or a van der Waals form other than the
    /// shielded one.
    pub fn from_ffield(ffield: &Ffield) -> Result<Self, String> {
        let g = &ffield.general;
        if g.len() < 39 {
            return Err(format!(
                "ReaxFF needs 39 general parameters, the file has {}",
                g.len()
            ));
        }
        if g[11] != 0.0 || g[12] <= 0.0 {
            return Err("ReaxFF taper radii must be 0 and a positive cutoff".into());
        }
        let general = General {
            boc1: g[0],
            boc2: g[1],
            coa2: g[2],
            trip4: g[3],
            trip3: g[4],
            c2: g[5],
            ovun6: g[6],
            trip2: g[7],
            ovun7: g[8],
            ovun8: g[9],
            trip_energy: g[10],
            cutoff: g[12],
            val6: g[14],
            lp1: g[15],
            val9: g[16],
            val10: g[17],
            pen2: g[19],
            pen3: g[20],
            pen4: g[21],
            tor2: g[23],
            tor3: g[24],
            tor4: g[25],
            cot2: g[27],
            vdw1: g[28],
            bond_cut: 0.01 * g[29],
            coa4: g[30],
            ovun4: g[31],
            ovun3: g[32],
            val8: g[33],
            coa3: g[38],
        };

        let n = ffield.atoms.len();
        let mut atoms = Vec::with_capacity(n);
        for atom in &ffield.atoms {
            let v = &atom.values;
            let element = element_from_symbol(&atom.symbol)
                .ok_or_else(|| format!("unknown element '{}' in ffield", atom.symbol))?;
            if element > 10 {
                return Err(format!(
                    "ReaxFF supports elements up to Ne; the file has {}",
                    atom.symbol
                ));
            }
            if v[9] <= 0.5 || v[29] > 0.01 {
                return Err(format!(
                    "{}: only the shielded van der Waals form is supported",
                    atom.symbol
                ));
            }
            atoms.push(Atom {
                element,
                valence: v[1],
                valence_e: v[7],
                valence_boc: v[10],
                valence_val: v[27],
                ovun2: v[24],
                ovun5: v[11],
                lp2: v[17],
                val3: v[25],
                val5: v[28],
                chi: v[13],
                eta: v[14],
                gamma: v[5],
                hbond_heavy: v[15] == 2.0,
            });
        }

        let index = |types: &[usize], wildcard: bool| -> Result<Vec<Option<usize>>, String> {
            types
                .iter()
                .map(|&t| match t {
                    0 if wildcard => Ok(None),
                    t if (1..=n).contains(&t) => Ok(Some(t - 1)),
                    t => Err(format!("atom type {t} is not defined in ffield")),
                })
                .collect()
        };
        let known = |types: &[usize]| -> Result<Vec<usize>, String> {
            Ok(index(types, false)?.into_iter().flatten().collect())
        };

        let mut pairs = Vec::with_capacity(n * n);
        for i in 0..n {
            for j in 0..n {
                let same = |types: &[usize]| {
                    types == [i + 1, j + 1].as_slice() || types == [j + 1, i + 1].as_slice()
                };
                let (a, b) = (&ffield.atoms[i].values, &ffield.atoms[j].values);
                let geometric = |k: usize| (a[k] * b[k]).sqrt();
                let mut d = geometric(4);
                let mut r_vdw = 2.0 * geometric(3);
                let mut alpha = geometric(8);
                // σ, π and ππ radii; a component needs both atoms to have it.
                let columns = [0, 6, 16];
                let mut radii = columns.map(|k| 0.5 * (a[k] + b[k]));
                if let Some(off) = ffield.off_diagonal.iter().find(|r| same(&r.atom_types)) {
                    let o = &off.values;
                    let replace = |target: &mut f64, value: f64| {
                        if value > 0.0 {
                            *target = value;
                        }
                    };
                    replace(&mut d, o[0]);
                    replace(&mut r_vdw, 2.0 * o[1]);
                    replace(&mut alpha, o[2]);
                    for (radius, &value) in radii.iter_mut().zip(&o[3..6]) {
                        replace(radius, value);
                    }
                }
                let bond = ffield.bonds.iter().find(|r| same(&r.atom_types)).map(|r| {
                    let p = &r.values;
                    let exponents = [(p[12], p[13]), (p[9], p[10]), (p[4], p[6])];
                    Bond {
                        orders: std::array::from_fn(|k| {
                            (a[columns[k]] > 0.0 && b[columns[k]] > 0.0).then_some((
                                radii[k],
                                exponents[k].0,
                                exponents[k].1,
                            ))
                        }),
                        de: [p[0], p[1], p[2]],
                        be1: p[3],
                        be2: p[8],
                        ovun1: p[7],
                        correct_over: p[14] >= 0.001,
                        correct_13: p[5] >= 0.001,
                        boc3: geometric(20),
                        boc4: geometric(19),
                        boc5: geometric(21),
                    }
                });
                pairs.push(Pair {
                    bond,
                    d,
                    alpha,
                    r_vdw,
                    gamma_w: geometric(9),
                });
            }
        }

        let mut angles = vec![Vec::new(); n * n * n];
        for record in &ffield.angles {
            let t = known(&record.atom_types)?;
            let v = &record.values;
            let angle = Angle {
                theta00: v[0],
                val1: v[1],
                val2: v[2],
                coa1: v[3],
                val7: v[4],
                pen1: v[5],
                val4: v[6],
            };
            angles[(t[0] * n + t[1]) * n + t[2]].push(angle.clone());
            if t[0] != t[2] {
                angles[(t[2] * n + t[1]) * n + t[0]].push(angle);
            }
        }

        // Records with explicit outer atoms take precedence over wildcards.
        let mut torsions = vec![None; n * n * n * n];
        for wildcard in [true, false] {
            for record in &ffield.torsions {
                let t = index(&record.atom_types, true)?;
                let (Some(j), Some(k)) = (t[1], t[2]) else {
                    return Err("ReaxFF torsion without central atoms".into());
                };
                let v = &record.values;
                let torsion = Torsion {
                    v: [v[0], v[1], v[2]],
                    tor1: v[3],
                    cot1: v[4],
                };
                let mut set = |i: usize, l: usize| {
                    torsions[((i * n + j) * n + k) * n + l] = Some(torsion.clone());
                    torsions[((l * n + k) * n + j) * n + i] = Some(torsion.clone());
                };
                match (t[0], t[3]) {
                    (Some(i), Some(l)) if !wildcard => set(i, l),
                    (None, None) if wildcard => {
                        for i in 0..n {
                            for l in 0..n {
                                set(i, l);
                            }
                        }
                    }
                    (Some(_), Some(_)) | (None, None) => {}
                    _ => return Err("ReaxFF torsion with a single wildcard".into()),
                }
            }
        }

        let mut hydrogen_bonds = vec![None; n * n * n];
        for record in &ffield.hydrogen_bonds {
            let t = known(&record.atom_types)?;
            let v = &record.values;
            hydrogen_bonds[(t[0] * n + t[1]) * n + t[2]] = Some(HydrogenBond {
                r0: v[0],
                hb1: v[1],
                hb2: v[2],
                hb3: v[3],
            });
        }

        Ok(Self {
            general,
            atoms,
            pairs,
            angles,
            torsions,
            hydrogen_bonds,
        })
    }

    /// Atomic numbers covered by the parameter set.
    pub fn elements(&self) -> Vec<u8> {
        self.atoms.iter().map(|atom| atom.element).collect()
    }

    /// Atom type of each element of a molecule.
    pub(super) fn types(&self, elements: &[u8]) -> Result<Vec<usize>, String> {
        elements
            .iter()
            .map(|&z| {
                self.atoms
                    .iter()
                    .position(|atom| atom.element == z)
                    .ok_or_else(|| {
                        format!(
                            "no ReaxFF parameters for element Z={z}; available elements: {:?}",
                            self.elements()
                        )
                    })
            })
            .collect()
    }

    pub(super) fn pair(&self, i: usize, j: usize) -> &Pair {
        &self.pairs[i * self.atoms.len() + j]
    }

    pub(super) fn angle(&self, i: usize, j: usize, k: usize) -> &[Angle] {
        let n = self.atoms.len();
        &self.angles[(i * n + j) * n + k]
    }

    pub(super) fn torsion(&self, i: usize, j: usize, k: usize, l: usize) -> Option<&Torsion> {
        let n = self.atoms.len();
        self.torsions[((i * n + j) * n + k) * n + l].as_ref()
    }

    pub(super) fn hydrogen_bond(&self, x: usize, h: usize, z: usize) -> Option<&HydrogenBond> {
        let n = self.atoms.len();
        self.hydrogen_bonds[(x * n + h) * n + z].as_ref()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cho_covers_its_three_elements() {
        let params = ReaxffParams::cho();
        assert_eq!(params.elements(), [6, 1, 8]);
        let error = params.types(&[6, 7]).unwrap_err();
        assert!(error.contains("Z=7"), "{error}");
        // Off-diagonal values replace the combination rules.
        assert_eq!(params.pair(0, 1).r_vdw, 2.8);
        assert_eq!(
            params.pair(1, 0).bond.as_ref().unwrap().orders[0],
            Some((1.1203, -0.05, 6.8315))
        );
        // Hydrogen has no π radius.
        assert!(params.pair(0, 1).bond.as_ref().unwrap().orders[1].is_none());
    }

    #[test]
    fn unsupported_files_are_rejected() {
        let mut ffield = Ffield::parse(FFIELD_CHO).unwrap();
        ffield.atoms[0].symbol = "Fe".into();
        let error = ReaxffParams::from_ffield(&ffield).unwrap_err();
        assert!(error.contains("Fe"), "{error}");
        ffield.general.truncate(10);
        assert!(ReaxffParams::from_ffield(&ffield).is_err());
    }
}
