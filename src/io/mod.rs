//! Standard chemical file formats.
//!
//! This module provides tolerant readers and writers for the formats used by
//! the wider cheminformatics and quantum-chemistry ecosystem:
//!
//! | Format | Reader | Writer | Notes |
//! | :--- | :--- | :--- | :--- |
//! | SDF / MOL | [`read_sdf`], [`read_mol`] | [`write_sdf`], [`write_mol`] | V2000 and V3000, charges, SD properties |
//! | PDB | [`read_pdb`] | [`write_pdb`] | ATOM/HETATM, CONECT, MODEL |
//! | mmCIF | [`read_mmcif`] | [`write_mmcif`] | `_atom_site` loop, cell parameters |
//! | XYZ | [`read_xyz`] | [`write_xyz`] | plain and extended (lattice, forces, charges) |
//! | QCSchema | [`read_qcschema`] | [`write_qcschema`] | `AtomicInput` / `AtomicResult` JSON |
//!
//! All functions return [`SciFormError`] instead of panicking. Readers accept
//! minor format variations (extra blank lines, CRLF, missing optional fields)
//! and reject truncated or internally inconsistent files with a parse error.
//!
//! The in-memory interchange type is [`Structure`]. It stores atomic numbers,
//! Cartesian coordinates in Å, bonds with full [`BondOrder`] information,
//! formal charges, per-atom forces/partial charges when the format carries
//! them, a periodic cell when available, and free-form SD properties.

use std::collections::BTreeMap;

use crate::error::SciFormError;
use crate::graph::{Bond, BondOrder, Molecule};

pub mod mmcif;
pub mod pdb;
pub mod qcschema;
pub mod sdf;
pub mod xyz;

pub use mmcif::{read_mmcif, write_mmcif};
pub use pdb::{read_pdb, write_pdb};
pub use qcschema::{read_qcschema, write_qcschema, write_qcschema_result};
pub use sdf::{read_mol, read_sdf, write_mol, write_mol_version, write_sdf, MolVersion};
pub use xyz::{read_xyz, write_xyz};

/// A periodic cell in Å and degrees.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Cell {
    /// `a`, `b`, `c` lengths in Å.
    pub lengths: [f64; 3],
    /// `alpha`, `beta`, `gamma` angles in degrees.
    pub angles: [f64; 3],
}

impl Cell {
    /// Construct and validate a cell.
    pub fn new(lengths: [f64; 3], angles: [f64; 3]) -> Result<Self, SciFormError> {
        let cell = Self { lengths, angles };
        cell.validate()?;
        Ok(cell)
    }

    /// Check that the cell parameters are finite and physical.
    pub fn validate(&self) -> Result<(), SciFormError> {
        if self.lengths.iter().any(|v| !v.is_finite() || *v <= 0.0) {
            return Err(SciFormError::validation(
                "cell lengths must be finite and strictly positive",
            ));
        }
        if self
            .angles
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.0 || *v >= 180.0)
        {
            return Err(SciFormError::validation(
                "cell angles must be finite and strictly between 0 and 180 degrees",
            ));
        }
        Ok(())
    }

    /// Convert fractional coordinates to Cartesian coordinates (Å).
    pub fn fractional_to_cartesian(&self, frac: [f64; 3]) -> [f64; 3] {
        let matrix = self.matrix();
        [
            matrix[0][0] * frac[0] + matrix[1][0] * frac[1] + matrix[2][0] * frac[2],
            matrix[0][1] * frac[0] + matrix[1][1] * frac[1] + matrix[2][1] * frac[2],
            matrix[0][2] * frac[0] + matrix[1][2] * frac[1] + matrix[2][2] * frac[2],
        ]
    }

    /// Row-major lattice vectors, each row a Cartesian vector in Å.
    pub fn matrix(&self) -> [[f64; 3]; 3] {
        let [a, b, c] = self.lengths;
        let [alpha, beta, gamma] = self.angles.map(f64::to_radians);
        let sin_gamma = gamma.sin();
        if sin_gamma.abs() < 1e-12 {
            return [[a, 0.0, 0.0], [0.0, b, 0.0], [0.0, 0.0, c]];
        }
        let cx = c * beta.cos();
        let cy = c * (alpha.cos() - beta.cos() * gamma.cos()) / sin_gamma;
        let cz_sq = c * c - cx * cx - cy * cy;
        let cz = cz_sq.max(0.0).sqrt();
        [
            [a, 0.0, 0.0],
            [b * gamma.cos(), b * sin_gamma, 0.0],
            [cx, cy, cz],
        ]
    }
}

/// One atom in an interchange structure.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomRecord {
    /// Atomic number (`1..=118`).
    pub element: u8,
    /// Cartesian position in Å.
    pub position: [f64; 3],
    /// Formal charge in units of the elementary charge.
    pub formal_charge: i32,
    /// Optional PDB/mmCIF atom name.
    pub name: Option<String>,
    /// Optional residue name.
    pub residue_name: Option<String>,
    /// Optional residue sequence number.
    pub residue_seq: Option<i32>,
    /// Optional chain identifier.
    pub chain_id: Option<String>,
    /// Optional per-atom force in eV/Å (extended XYZ, QCSchema).
    pub force: Option<[f64; 3]>,
    /// Optional partial charge in units of e.
    pub partial_charge: Option<f64>,
}

impl AtomRecord {
    /// Construct an atom with only the mandatory fields.
    pub fn new(element: u8, position: [f64; 3]) -> Self {
        Self {
            element,
            position,
            formal_charge: 0,
            name: None,
            residue_name: None,
            residue_seq: None,
            chain_id: None,
            force: None,
            partial_charge: None,
        }
    }
}

/// One bond in an interchange structure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BondRecord {
    /// First atom index (0-based).
    pub a: usize,
    /// Second atom index (0-based).
    pub b: usize,
    /// Bond order.
    pub order: BondOrder,
}

/// A molecule or periodic structure in a format-neutral representation.
#[derive(Debug, Clone, PartialEq)]
pub struct Structure {
    /// Atom list.
    pub atoms: Vec<AtomRecord>,
    /// Bond list.
    pub bonds: Vec<BondRecord>,
    /// Optional structure title / compound name.
    pub title: Option<String>,
    /// Optional periodic cell.
    pub cell: Option<Cell>,
    /// Free-form properties (SD fields, mmCIF metadata, QCSchema keywords).
    pub properties: BTreeMap<String, String>,
}

impl Structure {
    /// Construct an empty structure.
    pub fn new() -> Self {
        Self {
            atoms: Vec::new(),
            bonds: Vec::new(),
            title: None,
            cell: None,
            properties: BTreeMap::new(),
        }
    }

    /// Construct from parallel element/position slices.
    pub fn from_flat(
        elements: &[u8],
        positions: &[[f64; 3]],
    ) -> Result<Self, SciFormError> {
        if elements.len() != positions.len() {
            return Err(SciFormError::geometry(format!(
                "{} elements but {} positions",
                elements.len(),
                positions.len()
            )));
        }
        let mut structure = Self::new();
        for (index, (&element, &position)) in elements.iter().zip(positions).enumerate() {
            validate_element(element, index)?;
            if position.iter().any(|value| !value.is_finite()) {
                return Err(SciFormError::geometry(format!(
                    "atom {index} has a non-finite coordinate"
                )));
            }
            structure.atoms.push(AtomRecord::new(element, position));
        }
        Ok(structure)
    }

    /// Elements in atom order.
    pub fn elements(&self) -> Vec<u8> {
        self.atoms.iter().map(|atom| atom.element).collect()
    }

    /// Cartesian positions in atom order.
    pub fn positions(&self) -> Vec<[f64; 3]> {
        self.atoms.iter().map(|atom| atom.position).collect()
    }

    /// Validate atom indices, duplicate bonds and finiteness.
    pub fn validate(&self) -> Result<(), SciFormError> {
        if self.atoms.is_empty() {
            return Err(SciFormError::validation("structure contains no atoms"));
        }
        for (index, atom) in self.atoms.iter().enumerate() {
            validate_element(atom.element, index)?;
            if atom.position.iter().any(|value| !value.is_finite()) {
                return Err(SciFormError::geometry(format!(
                    "atom {index} has a non-finite coordinate"
                )));
            }
            if atom.force.is_some_and(|force| {
                force.iter().any(|value| !value.is_finite())
            }) {
                return Err(SciFormError::geometry(format!(
                    "atom {index} has a non-finite force"
                )));
            }
            if atom
                .partial_charge
                .is_some_and(|charge| !charge.is_finite())
            {
                return Err(SciFormError::validation(format!(
                    "atom {index} has a non-finite partial charge"
                )));
            }
        }
        let mut seen = std::collections::BTreeSet::new();
        for (index, bond) in self.bonds.iter().enumerate() {
            if bond.a >= self.atoms.len() || bond.b >= self.atoms.len() {
                return Err(SciFormError::parse(format!(
                    "bond {index} references atom {} or {} but the structure has {} atoms",
                    bond.a,
                    bond.b,
                    self.atoms.len()
                )));
            }
            if bond.a == bond.b {
                return Err(SciFormError::parse(format!(
                    "bond {index} connects atom {} to itself",
                    bond.a
                )));
            }
            let key = if bond.a < bond.b {
                (bond.a, bond.b)
            } else {
                (bond.b, bond.a)
            };
            if !seen.insert(key) {
                return Err(SciFormError::parse(format!(
                    "duplicate bond between atoms {} and {}",
                    key.0, key.1
                )));
            }
        }
        Ok(())
    }

    /// Convert to the crate's [`Molecule`] graph (coordinates are stored as `f32`).
    pub fn to_molecule(&self) -> Result<Molecule, SciFormError> {
        self.validate()?;
        let mut molecule = Molecule::new(self.title.as_deref().unwrap_or("structure"));
        for atom in &self.atoms {
            let mut node = crate::graph::Atom::new(
                atom.element,
                atom.position[0] as f32,
                atom.position[1] as f32,
                atom.position[2] as f32,
            );
            node.formal_charge = atom.formal_charge.clamp(i8::MIN as i32, i8::MAX as i32) as i8;
            node.charge = atom.partial_charge.unwrap_or(atom.formal_charge as f64) as f32;
            molecule.add_atom(node);
        }
        for bond in &self.bonds {
            molecule.add_bond(
                crate::graph::NodeIndex::new(bond.a),
                crate::graph::NodeIndex::new(bond.b),
                Bond {
                    order: bond.order,
                    stereo: crate::graph::BondStereo::None,
                },
            );
        }
        Ok(molecule)
    }

    /// Build a structure from a [`Molecule`] graph.
    pub fn from_molecule(molecule: &Molecule) -> Self {
        use petgraph::visit::EdgeRef;
        let mut structure = Self::new();
        structure.title = Some(molecule.name.clone());
        for index in 0..molecule.graph.node_count() {
            let atom = &molecule.graph[crate::graph::NodeIndex::new(index)];
            let mut record = AtomRecord::new(
                atom.element,
                [
                    atom.position.x as f64,
                    atom.position.y as f64,
                    atom.position.z as f64,
                ],
            );
            record.formal_charge = atom.formal_charge as i32;
            structure.atoms.push(record);
        }
        for edge in molecule.graph.edge_references() {
            structure.bonds.push(BondRecord {
                a: edge.source().index(),
                b: edge.target().index(),
                order: edge.weight().order,
            });
        }
        structure
    }

    /// Escape hatch for formats that store metadata as key/value pairs.
    pub fn set_property(&mut self, key: impl Into<String>, value: impl Into<String>) {
        self.properties.insert(key.into(), value.into());
    }
}

impl Default for Structure {
    fn default() -> Self {
        Self::new()
    }
}

/// Bond-order integer used by MOL/SDF (1, 2, 3, 4 = aromatic).
pub(crate) fn bond_order_to_int(order: BondOrder) -> u8 {
    match order {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Aromatic => 4,
        BondOrder::Unknown => 1,
    }
}

/// Convert the MOL/SDF integer bond order into a [`BondOrder`].
pub(crate) fn int_to_bond_order(value: u8) -> BondOrder {
    match value {
        1 => BondOrder::Single,
        2 => BondOrder::Double,
        3 => BondOrder::Triple,
        4 => BondOrder::Aromatic,
        _ => BondOrder::Unknown,
    }
}

fn validate_element(element: u8, index: usize) -> Result<(), SciFormError> {
    if !(1..=118).contains(&element) {
        return Err(SciFormError::validation(format!(
            "atom {index} has invalid atomic number {element}; expected 1..=118"
        )));
    }
    Ok(())
}

/// Element symbol for an atomic number (`1 -> H`).
pub fn element_symbol(element: u8) -> &'static str {
    const SYMBOLS: [&str; 119] = [
        "X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P",
        "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",
        "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re",
        "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
        "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    SYMBOLS.get(element as usize).copied().unwrap_or("X")
}

/// Atomic number for an element symbol (case-insensitive).
pub fn element_from_symbol(symbol: &str) -> Option<u8> {
    let symbol = symbol.trim();
    if symbol.is_empty() {
        return None;
    }
    let normalized = {
        let mut chars = symbol.chars();
        let first = chars.next()?.to_ascii_uppercase();
        let rest: String = chars.map(|c| c.to_ascii_lowercase()).collect();
        format!("{first}{rest}")
    };
    (1..=118u8).find(|&z| element_symbol(z).eq_ignore_ascii_case(&normalized))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn element_symbols_round_trip() {
        for z in 1..=118 {
            let symbol = element_symbol(z);
            assert_eq!(element_from_symbol(symbol), Some(z), "{symbol}");
        }
        assert_eq!(element_symbol(0), "X");
        assert_eq!(element_from_symbol("Q"), None);
    }

    #[test]
    fn structure_validation_rejects_bad_indices() {
        let mut structure = Structure::from_flat(&[6, 8], &[[0.0; 3], [1.2, 0.0, 0.0]]).unwrap();
        structure.bonds.push(BondRecord {
            a: 0,
            b: 5,
            order: BondOrder::Single,
        });
        assert!(structure.validate().is_err());
    }

    #[test]
    fn cell_matrix_is_consistent() {
        let cell = Cell::new([4.0, 5.0, 6.0], [90.0, 90.0, 90.0]).unwrap();
        let matrix = cell.matrix();
        assert!((matrix[0][0] - 4.0).abs() < 1e-12);
        assert!((matrix[1][1] - 5.0).abs() < 1e-12);
        assert!((matrix[2][2] - 6.0).abs() < 1e-12);
    }
}
