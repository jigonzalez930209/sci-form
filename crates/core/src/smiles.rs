//! SMILES parsing: a recursive-descent parser that builds a [`crate::graph::Molecule`].
//!
//! The parser follows the Daylight SMILES grammar for the subset the crate
//! needs:
//!
//! * organic-subset and bracket atoms with isotopes, formal charges and
//!   explicit hydrogen counts,
//! * ring-closure numbers (single and multi-digit),
//! * branches written with `(` and `)`,
//! * tetrahedral chirality (`@` / `@@`) and double-bond stereo (`/` / `\`),
//! * implicit-hydrogen completion and hybridisation assignment.
//!
//! The result is the crate's core data model, [`crate::graph::Molecule`],
//! which every downstream module (conformer generation, force fields,
//! electronic methods, property prediction) consumes.
//!
//! [`SmilesParser::parse`](crate::smiles::SmilesParser::parse) is the entry point; [`crate::graph::Molecule::from_smiles`]
//! is the convenience wrapper that also keeps only the largest connected
//! fragment.

use crate::canonical_smiles::element_symbol;
use crate::graph::{
    Atom, Bond, BondOrder, BondStereo, ChiralType, Hybridization, Isotopes, Molecule,
};
use nalgebra::Vector3;
use petgraph::graph::NodeIndex;
use std::collections::HashMap;

mod marks;

/// Hydrogens that an unbracketed SMILES atom takes to reach its next allowed
/// valence, given the orders of its bonds.
pub(crate) fn implicit_hydrogens(
    element: u8,
    aromatic: bool,
    orders: impl Iterator<Item = BondOrder>,
) -> usize {
    let valences: &[usize] = match element {
        5 | 7 => &[3],
        6 => &[4],
        8 => &[2],
        9 | 17 | 35 => &[1],
        15 => &[3, 5, 7],
        16 => &[2, 4, 6],
        53 => &[1, 3, 5],
        _ => return 0,
    };
    let used: usize = orders
        .map(|order| match order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => 1,
        })
        .sum();
    if aromatic {
        // One unit of the lowest valence belongs to the ring π system.
        return valences[0].saturating_sub(used + 1);
    }
    valences
        .iter()
        .find(|&&v| v >= used)
        .map_or(0, |v| v - used)
}

/// Recursive-descent parser that converts a SMILES string into a [`Molecule`] graph.
///
/// Handles:
/// - Aliphatic & aromatic atoms, brackets, isotopes, formal charges
/// - Ring closure numbers (single and double-digit)
/// - Branching via `(` / `)`
/// - Stereo: `@`/`@@` for chiral centers, `/`/`\` for double-bond E/Z
/// - Implicit hydrogen addition and hybridization assignment
pub struct SmilesParser<'a> {
    input: &'a [u8],
    pos: usize,
    rings: HashMap<u32, (NodeIndex, BondOrder, bool)>,
    marks: marks::Marks,
    isotopes: Isotopes,
    /// Atoms written in lowercase without brackets, and where.
    lowercase: Vec<(NodeIndex, usize)>,
    mol: &'a mut Molecule,
}

impl<'a> SmilesParser<'a> {
    /// Create a new parser for `smiles`, writing atoms and bonds into `mol`.
    pub fn new(smiles: &'a str, mol: &'a mut Molecule) -> Self {
        SmilesParser {
            input: smiles.as_bytes(),
            pos: 0,
            rings: HashMap::new(),
            marks: marks::Marks::default(),
            isotopes: Isotopes::new(),
            lowercase: Vec::new(),
            mol,
        }
    }

    /// The isotopes written in the string that was parsed.
    pub fn into_isotopes(self) -> Isotopes {
        self.isotopes
    }

    /// Parse the SMILES string, populating the molecule.
    ///
    /// Returns `Err` with a human-readable message on invalid input.
    pub fn parse(&mut self) -> Result<(), String> {
        self.parse_chain(None)?;
        if self.pos < self.input.len() {
            return Err(self.error_here("a '(' before this ')'"));
        }
        if !self.rings.is_empty() {
            let mut open: Vec<u32> = self.rings.keys().copied().collect();
            open.sort_unstable();
            return Err(format!(
                "Unclosed ring closure(s): {}",
                open.iter()
                    .map(|number| number.to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            ));
        }
        self.check_aromatic_atoms()?;
        // After parsing, add implicit hydrogens
        self.add_implicit_hydrogens();
        crate::rings::sanitize(self.mol);
        self.marks.apply(self.mol, &self.isotopes);
        Ok(())
    }

    /// Lowercase atoms belong in rings. Outside of one they are most often an
    /// element that needs brackets, such as tin written `Sn`.
    fn check_aromatic_atoms(&self) -> Result<(), String> {
        if self.lowercase.is_empty() {
            return Ok(());
        }
        let in_ring = crate::graph::atoms_in_rings(self.mol);
        for &(atom, position) in &self.lowercase {
            if !in_ring[atom.index()] {
                return Err(format!(
                    "Aromatic atom '{}' at position {position} is not in a ring; elements other than B, C, N, O, P, S, F, Cl, Br and I need brackets, such as [Sn]",
                    self.input[position] as char
                ));
            }
        }
        Ok(())
    }

    fn peek(&self) -> Option<u8> {
        self.input.get(self.pos).copied()
    }

    fn advance(&mut self) {
        self.pos += 1;
    }

    /// Build a parse error that points at the current position.
    ///
    /// The message names the offending character and shows a short window of
    /// the input, so the user can find the problem without counting
    /// characters by hand.
    fn error_here(&self, expected: &str) -> String {
        let ch = self
            .input
            .get(self.pos)
            .map(|c| (*c as char).to_string())
            .unwrap_or_else(|| "end of input".to_string());
        let start = self.pos.saturating_sub(8);
        let end = (self.pos + 8).min(self.input.len());
        let fragment: String = String::from_utf8_lossy(&self.input[start..end]).into_owned();
        format!(
            "Expected {expected} at position {} (found '{ch}') in \"{fragment}\"",
            self.pos
        )
    }

    fn parse_chain(&mut self, mut prev_node: Option<NodeIndex>) -> Result<(), String> {
        let mut prev_bond_order = BondOrder::Single;
        // The `/` (`true`) or `\\` written before the next atom.
        let mut prev_mark = None::<bool>;
        let mut prev_bond_explicit = false;
        // Whether this chain, or its fragment after a `.`, has an atom yet.
        let mut started = false;
        // Whether a bond symbol still waits for its atom.
        let mut bond_open = false;

        let get_bond_order = |m: &Molecule,
                              prev: NodeIndex,
                              curr: NodeIndex,
                              order: BondOrder,
                              explicit: bool|
         -> BondOrder {
            if order == BondOrder::Single
                && !explicit
                && m.graph[prev].hybridization == Hybridization::SP2
                && m.graph[curr].hybridization == Hybridization::SP2
            {
                BondOrder::Aromatic
            } else {
                order
            }
        };

        while self.pos < self.input.len() {
            let c = self
                .peek()
                .ok_or_else(|| "Unexpected end of SMILES input".to_string())?;
            let bond = matches!(c, b'-' | b'=' | b'#' | b':' | b'/' | b'\\');
            let needs_atom = match c {
                // A stray `)` is reported by `parse`.
                b')' if prev_node.is_none() && !started => false,
                b'(' | b')' | b'.' => !started || bond_open,
                b'%' | b'0'..=b'9' => !started,
                _ => bond && (prev_node.is_none() || bond_open),
            };
            if needs_atom {
                return Err(self.error_here("an atom"));
            }
            bond_open = bond;
            match c {
                b'(' => {
                    self.advance();
                    self.parse_chain(prev_node)?;
                    if self.peek() == Some(b')') {
                        self.advance();
                    } else {
                        return Err(self.error_here("')'"));
                    }
                }
                b')' => {
                    break;
                }
                b'-' => {
                    self.advance();
                    prev_bond_order = BondOrder::Single;
                    prev_bond_explicit = true;
                }
                b'=' => {
                    self.advance();
                    prev_bond_order = BondOrder::Double;
                    prev_bond_explicit = true;
                }
                b'#' => {
                    self.advance();
                    prev_bond_order = BondOrder::Triple;
                    prev_bond_explicit = true;
                }
                b':' => {
                    self.advance();
                    prev_bond_order = BondOrder::Aromatic;
                    prev_bond_explicit = true;
                }
                b'.' => {
                    // Disconnected fragment separator — no bond between previous and next atom
                    self.advance();
                    prev_node = None;
                    started = false;
                    prev_bond_order = BondOrder::Single;
                    prev_mark = None;
                    prev_bond_explicit = false;
                }
                b'/' => {
                    self.advance();
                    prev_bond_order = BondOrder::Single;
                    prev_mark = Some(true);
                }
                b'\\' => {
                    self.advance();
                    prev_bond_order = BondOrder::Single;
                    prev_mark = Some(false);
                }
                b'%' | b'0'..=b'9' => {
                    let mut ring_num = None;
                    if c == b'%' {
                        self.advance();
                        if let (Some(d1), Some(d2)) = (self.peek(), self.input.get(self.pos + 1)) {
                            if d1.is_ascii_digit() && d2.is_ascii_digit() {
                                ring_num = Some(((d1 - b'0') * 10 + (d2 - b'0')) as u32);
                                self.advance();
                                self.advance();
                            }
                        }
                    } else {
                        ring_num = Some((c - b'0') as u32);
                        self.advance();
                    }
                    let ring_num =
                        ring_num.ok_or_else(|| self.error_here("two digits after '%'"))?;
                    if let Some(prev) = prev_node {
                        if let Some((target, order, order_explicit)) = self.rings.remove(&ring_num)
                        {
                            if prev == target || self.mol.graph.contains_edge(prev, target) {
                                return Err(format!(
                                    "Ring closure {ring_num} joins an atom to itself or to one it is already bonded to"
                                ));
                            }
                            let mut final_order = if prev_bond_order != BondOrder::Single {
                                prev_bond_order
                            } else {
                                order
                            };
                            let final_explicit = prev_bond_explicit || order_explicit;
                            final_order =
                                get_bond_order(self.mol, prev, target, final_order, final_explicit);
                            self.mol.add_bond(
                                prev,
                                target,
                                Bond {
                                    order: final_order,
                                    stereo: BondStereo::None,
                                },
                            );
                            self.marks.close(ring_num, target, prev, prev_mark);
                        } else {
                            self.rings
                                .insert(ring_num, (prev, prev_bond_order, prev_bond_explicit));
                            self.marks.open(ring_num, prev, prev_mark);
                        }
                        // Reset bond state after closing/opening ring
                        prev_bond_order = BondOrder::Single;
                        prev_mark = None;
                        prev_bond_explicit = false;
                    }
                }
                b'[' => {
                    self.advance();
                    let node = self.parse_bracket_atom()?;
                    if let Some(prev) = prev_node {
                        let order = get_bond_order(
                            self.mol,
                            prev,
                            node,
                            prev_bond_order,
                            prev_bond_explicit,
                        );
                        self.mol.add_bond(
                            prev,
                            node,
                            Bond {
                                order,
                                stereo: BondStereo::None,
                            },
                        );
                    }
                    let hydrogen = self.mol.graph[node].explicit_h == 1;
                    self.marks.atom(prev_node, node, hydrogen, prev_mark);
                    prev_node = Some(node);
                    started = true;
                    prev_bond_order = BondOrder::Single;
                    prev_mark = None;
                    prev_bond_explicit = false;
                }
                _ if c.is_ascii_alphabetic() || c == b'*' => {
                    let node = self.parse_organic_subset()?;
                    if let Some(prev) = prev_node {
                        let order = get_bond_order(
                            self.mol,
                            prev,
                            node,
                            prev_bond_order,
                            prev_bond_explicit,
                        );
                        self.mol.add_bond(
                            prev,
                            node,
                            Bond {
                                order,
                                stereo: BondStereo::None,
                            },
                        );
                    }
                    let hydrogen = self.mol.graph[node].explicit_h == 1;
                    self.marks.atom(prev_node, node, hydrogen, prev_mark);
                    prev_node = Some(node);
                    started = true;
                    prev_bond_order = BondOrder::Single;
                    prev_mark = None;
                    prev_bond_explicit = false;
                }
                _ => return Err(format!("Unexpected character: {}", c as char)),
            }
        }
        if bond_open || (!started && !self.input.is_empty()) {
            return Err(self.error_here("an atom"));
        }
        Ok(())
    }

    fn parse_organic_subset(&mut self) -> Result<NodeIndex, String> {
        let mut elem_str = String::new();
        let c = self
            .peek()
            .ok_or_else(|| "Unexpected end of SMILES input".to_string())?;
        let position = self.pos;
        self.advance();
        elem_str.push(c as char);
        if let Some(nc) = self.peek() {
            // `Co` and `Cu` are a carbon and an aromatic atom: metals need brackets.
            if matches!((c, nc), (b'C', b'l') | (b'B', b'r')) {
                elem_str.push(nc as char);
                self.advance();
            }
        }

        let aromatic = matches!(c, b'b' | b'c' | b'n' | b'o' | b'p' | b's');
        if aromatic {
            elem_str = elem_str.to_uppercase();
        }

        let element = match elem_str.as_str() {
            "C" => 6,
            "N" => 7,
            "O" => 8,
            "P" => 15,
            "S" => 16,
            "F" => 9,
            "CL" | "Cl" => 17,
            "BR" | "Br" => 35,
            "I" => 53,
            "B" => 5,
            "*" => 0,
            &_ => return Err(format!("Unknown element: {}", elem_str)),
        };

        let atom = Atom {
            element,
            position: Vector3::zeros(),
            charge: 0.0,
            formal_charge: 0,
            hybridization: if aromatic {
                Hybridization::SP2
            } else {
                Hybridization::SP3
            },
            chiral_tag: ChiralType::Unspecified,
            explicit_h: 0,
            no_implicit_h: false,
        };

        let node = self.mol.add_atom(atom);
        if aromatic {
            self.lowercase.push((node, position));
        }
        Ok(node)
    }

    fn parse_bracket_atom(&mut self) -> Result<NodeIndex, String> {
        let mut isotope = 0u32;
        let mut aromatic = false;
        let mut chiral = ChiralType::Unspecified;
        let mut h_count = 0;
        let mut charge = 0;

        // Isotope
        while let Some(c) = self.peek() {
            if c.is_ascii_digit() {
                isotope = isotope
                    .saturating_mul(10)
                    .saturating_add(u32::from(c - b'0'));
                self.advance();
            } else {
                break;
            }
        }

        // Element
        let mut elem_str = String::new();
        if let Some(c) = self.peek() {
            if c.is_ascii_alphabetic() {
                elem_str.push(c as char);
                self.advance();
                if let Some(nc) = self.peek() {
                    if nc.is_ascii_lowercase()
                        && (c.is_ascii_uppercase()
                            || matches!((c, nc), (b's' | b'a', b'e' | b's') | (b't', b'e')))
                    {
                        elem_str.push(nc as char);
                        self.advance();
                    }
                }
            } else if c == b'*' {
                elem_str.push('*');
                self.advance();
            }
        }

        if elem_str
            .chars()
            .next()
            .ok_or_else(|| {
                "empty bracket atom: expected an element symbol between '[' and ']'".to_string()
            })?
            .is_lowercase()
        {
            if !matches!(
                elem_str.as_str(),
                "b" | "c" | "n" | "o" | "p" | "s" | "se" | "as" | "te"
            ) {
                return Err(format!("Unknown aromatic element: {elem_str}"));
            }
            aromatic = true;
            elem_str = elem_str.to_uppercase();
        }

        let element = if elem_str == "*" {
            0
        } else {
            (1..=118)
                .find(|&z| element_symbol(z).eq_ignore_ascii_case(&elem_str))
                .ok_or_else(|| format!("Unknown bracket element: {elem_str}"))?
        };

        // Chirality
        if let Some(c) = self.peek() {
            if c == b'@' {
                self.advance();
                chiral = ChiralType::TetrahedralCCW;
                if self.peek() == Some(b'@') {
                    self.advance();
                    chiral = ChiralType::TetrahedralCW;
                }
            }
        }

        // Hydrogens
        if let Some(c) = self.peek() {
            if c == b'H' {
                self.advance();
                h_count = 1;
                if let Some(hc) = self.peek() {
                    if hc.is_ascii_digit() {
                        h_count = hc - b'0';
                        self.advance();
                    }
                }
            }
        }

        // Charge
        if let Some(c) = self.peek() {
            if c == b'+' {
                self.advance();
                charge = 1;
                if let Some(cc) = self.peek() {
                    if cc.is_ascii_digit() {
                        charge = (cc - b'0') as i8;
                        self.advance();
                    } else if cc == b'+' {
                        charge = 2;
                        self.advance();
                        if self.peek() == Some(b'+') {
                            charge = 3;
                            self.advance();
                        }
                    }
                }
            } else if c == b'-' {
                self.advance();
                charge = -1;
                if let Some(cc) = self.peek() {
                    if cc.is_ascii_digit() {
                        charge = -((cc - b'0') as i8);
                        self.advance();
                    } else if cc == b'-' {
                        charge = -2;
                        self.advance();
                        if self.peek() == Some(b'-') {
                            charge = -3;
                            self.advance();
                        }
                    }
                }
            }
        }

        // Atom-map number: it does not change the molecule.
        if self.peek() == Some(b':') {
            self.advance();
            while self.peek().is_some_and(|c| c.is_ascii_digit()) {
                self.advance();
            }
        }

        if self.peek() == Some(b']') {
            self.advance();
        } else {
            return Err(self.error_here("']'"));
        }

        let atom = Atom {
            element,
            position: Vector3::zeros(),
            charge: charge as f32,
            formal_charge: charge,
            hybridization: match element {
                // As the hydrogens that SMILES leaves implicit.
                1 => Hybridization::Unknown,
                _ if aromatic => Hybridization::SP2,
                _ => Hybridization::SP3,
            },
            chiral_tag: chiral,
            explicit_h: h_count,
            no_implicit_h: true,
        };

        let node = self.mol.add_atom(atom);
        if isotope > 0 {
            self.isotopes
                .set(node, Some(u16::try_from(isotope).unwrap_or(u16::MAX)));
        }

        Ok(node)
    }

    /// Add the hydrogens of every atom: the ones written inside the brackets,
    /// or enough of them to reach the next allowed valence of an unbracketed
    /// atom.
    fn add_implicit_hydrogens(&mut self) {
        let mut to_add = Vec::new();
        for ni in self.mol.graph.node_indices() {
            let atom = &self.mol.graph[ni];
            if atom.no_implicit_h {
                to_add.push((ni, usize::from(atom.explicit_h)));
                continue;
            }
            // Lowercase alone does not make an atom aromatic: it needs a neighbour
            // in the same π system.
            let aromatic = self
                .mol
                .graph
                .edges(ni)
                .any(|edge| edge.weight().order == BondOrder::Aromatic);
            let orders = self.mol.graph.edges(ni).map(|edge| edge.weight().order);
            let hydrogens = implicit_hydrogens(atom.element, aromatic, orders);
            to_add.push((ni, hydrogens));
        }

        // Add all hydrogens sequentially
        for (parent, count) in to_add {
            for _ in 0..count {
                let h_node = self.mol.add_atom(Atom {
                    element: 1,
                    position: Vector3::zeros(),
                    charge: 0.0,
                    formal_charge: 0,
                    hybridization: Hybridization::Unknown,
                    chiral_tag: ChiralType::Unspecified,
                    explicit_h: 0,
                    no_implicit_h: false,
                });
                self.mol.add_bond(
                    parent,
                    h_node,
                    Bond {
                        order: BondOrder::Single,
                        stereo: BondStereo::None,
                    },
                );
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use petgraph::visit::EdgeRef;

    #[test]
    fn test_unclosed_ring_is_rejected() {
        assert!(Molecule::from_smiles("C1CC").is_err());
        assert!(Molecule::from_smiles("C%12CC").is_err());
        assert!(Molecule::from_smiles("C1CC1").is_ok());
    }

    #[test]
    fn test_parse_benzene_aliphatic() {
        let mol = Molecule::from_smiles("C1=CC=CC=C1").unwrap();
        assert_eq!(mol.graph.node_count(), 12); // 6 C, 6 implicit H
        assert_eq!(mol.graph.edge_count(), 12); // 6 ring bonds, 6 C-H bonds
    }

    #[test]
    fn test_parse_benzene_aromatic() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        assert_eq!(mol.graph.node_count(), 12); // 6 C, 6 implicit H
        assert_eq!(mol.graph.edge_count(), 12); // 6 ring bonds, 6 C-H bonds
    }

    #[test]
    fn test_parse_brackets_and_branches() {
        let mol = Molecule::from_smiles("C(C)(C)C").unwrap(); // Isobutane
        assert_eq!(mol.graph.node_count(), 14); // 4 C, 10 H
    }

    /// Cross-validation regression (F01): an explicit single bond between two
    /// aromatic atoms (biphenyl) must stay single.
    #[test]
    fn test_explicit_single_bond_between_aromatic_atoms() {
        let mol = Molecule::from_smiles("c1ccc(-c2ccccc2)cc1").unwrap();
        let aromatic = mol
            .graph
            .edge_references()
            .filter(|e| e.weight().order == crate::graph::BondOrder::Aromatic)
            .count();
        let single = mol
            .graph
            .edge_references()
            .filter(|e| e.weight().order == crate::graph::BondOrder::Single)
            .count();
        assert_eq!(aromatic, 12, "both rings keep 12 aromatic bonds");
        // 1 inter-ring C-C single bond + 10 C-H bonds
        assert_eq!(single, 11);
    }

    /// Cross-validation regression (F01): bracket atoms carry exactly the
    /// hydrogens written inside the brackets (`[Si]` -> no H, `[NH4+]` -> 4 H).
    #[test]
    fn test_bracket_atoms_have_no_implicit_hydrogens() {
        let silane = Molecule::from_smiles("[Si](C)(C)C").unwrap();
        assert_eq!(silane.graph.node_count(), 13); // Si + 3 C + 9 H

        let ammonium = Molecule::from_smiles("[NH4+]").unwrap();
        assert_eq!(ammonium.graph.node_count(), 5);

        let carbene = Molecule::from_smiles("[CH2]").unwrap();
        assert_eq!(carbene.graph.node_count(), 3);
    }

    /// Documented behavior: `Molecule::from_smiles` keeps the largest fragment
    /// (counterions are dropped), while the raw parser keeps every fragment.
    #[test]
    fn test_fragment_handling_keeps_largest_fragment() {
        let mut raw = Molecule::new("C.Cl");
        {
            let mut parser = SmilesParser::new("C.Cl", &mut raw);
            parser.parse().unwrap();
        }
        let cl = raw
            .graph
            .node_indices()
            .filter(|&i| raw.graph[i].element == 17)
            .count();
        assert_eq!(cl, 1, "raw parser keeps the counterion fragment");

        let filtered = Molecule::from_smiles("C.Cl").unwrap();
        assert!(
            filtered
                .graph
                .node_indices()
                .all(|i| filtered.graph[i].element != 17),
            "from_smiles drops the smallest fragment by design"
        );
    }

    fn formula(smiles: &str) -> std::collections::BTreeMap<u8, usize> {
        let mut counts = std::collections::BTreeMap::new();
        for atom in Molecule::from_smiles(smiles).unwrap().graph.node_weights() {
            *counts.entry(atom.element).or_insert(0) += 1;
        }
        counts
    }

    #[test]
    fn kekule_and_aromatic_input_give_the_same_graph() {
        for (kekule, aromatic) in [
            ("C1=COC=C1", "c1cocc1"),
            ("C1=CC=C2C(=C1)C=CN2", "c1ccc2c(c1)cc[nH]2"),
            ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "Cn1cnc2c1c(=O)n(c(=O)n2C)C"),
        ] {
            let a = Molecule::from_smiles(kekule).unwrap();
            let b = Molecule::from_smiles(aromatic).unwrap();
            let bonds = |m: &Molecule| {
                let mut list: Vec<_> = m
                    .graph
                    .edge_references()
                    .map(|e| {
                        let (i, j) = (e.source().index(), e.target().index());
                        (i.min(j), i.max(j), format!("{:?}", e.weight().order))
                    })
                    .collect();
                list.sort();
                list
            };
            assert_eq!(bonds(&a), bonds(&b), "{kekule}");
            for (x, y) in a.graph.node_weights().zip(b.graph.node_weights()) {
                assert_eq!((x.element, &x.hybridization), (y.element, &y.hybridization));
            }
        }
    }

    #[test]
    fn hypervalent_atoms_take_the_next_valence() {
        assert_eq!(formula("CS(=O)")[&1], 4); // CH3-S(=O)H
        assert_eq!(formula("CP(=O)O")[&1], 5); // CH3-PH(=O)-OH
        assert!(!formula("FS(F)(F)(F)(F)F").contains_key(&1));
        assert_eq!(formula("c1ccpcc1")[&1], 5);
    }

    #[test]
    fn malformed_strings_are_errors() {
        // Each of these used to give a molecule: the text after a stray `)`
        // was dropped, and `Sn` was a sulfur bonded to a nitrogen.
        for smiles in [
            ")",
            "CC)",
            "CC)CCO",
            "C#",
            "=C",
            "C=",
            "C(=)C",
            "C()C",
            "(C)O",
            "C(.C)C",
            "C.",
            ".C",
            "C..C",
            ".",
            "C==C",
            "C-=C",
            "1CC1",
            "C11",
            "C1C1",
            "C12CC12",
            "C(1CC1)C",
            "Sn",
            "CSn",
            "c1cici1",
            "C(C#)N",
            "Nb",
            "Co",
            "cc",
            "c1ccccc1c",
        ] {
            assert!(Molecule::from_smiles(smiles).is_err(), "{smiles}");
        }
        let error = Molecule::from_smiles("CSn").err().unwrap();
        assert!(error.contains("'n' at position 2"), "{error}");
        for smiles in [
            "C(C.C)C",
            "C(C)1CC1",
            "C=1CC=1",
            "C%12CC%12",
            "Cc1ncco1",
            "C/C=C/C",
            "C.C",
        ] {
            Molecule::from_smiles(smiles).unwrap();
        }
    }

    #[test]
    fn equal_substituents_have_no_e_or_z() {
        let stereo = |smiles: &str| {
            let mol = Molecule::from_smiles(smiles).unwrap();
            let marked = mol.graph.edge_weights();
            marked.filter(|b| b.stereo != BondStereo::None).count()
        };
        assert_eq!(stereo("F/C(C)=C(/C)C"), 0);
        assert_eq!(stereo("F/C(C)=C(/CC)C"), 1);
        // The two chains differ in their own double bond.
        assert_eq!(stereo("F/C=C(/C=C/C)\\C=C/C"), 3);
        assert_eq!(stereo("F/C=C(/[13CH3])C"), 1);
    }

    #[test]
    fn a_lone_lowercase_atom_is_not_aromatic() {
        assert_eq!(formula("C1CcNC1")[&1], 9);
        assert_eq!(formula("Cc1CCC=C1")[&1], 10);
    }

    #[test]
    fn arynes_keep_their_triple_bond() {
        for smiles in ["c1cc#ccc1", "C1=CC#CC=C1"] {
            let mol = Molecule::from_smiles(smiles).unwrap();
            let count = |order| {
                mol.graph
                    .edge_weights()
                    .filter(|b| b.order == order)
                    .count()
            };
            assert_eq!(count(BondOrder::Triple), 1, "{smiles}");
            assert_eq!(count(BondOrder::Aromatic), 5, "{smiles}");
        }
    }

    #[test]
    fn every_element_can_be_written_in_brackets() {
        for z in 1..=118 {
            let mol = Molecule::from_smiles(&format!("[{}]", element_symbol(z))).unwrap();
            assert_eq!(mol.graph.node_weights().next().unwrap().element, z);
        }
        assert!(Molecule::from_smiles("[Xx]").is_err());
        assert!(Molecule::from_smiles("[fe]").is_err());
    }

    #[test]
    fn written_hydrogens_match_implicit_ones() {
        let mol = Molecule::from_smiles("CO[H]").unwrap();
        for atom in mol.graph.node_weights().filter(|a| a.element == 1) {
            assert_eq!(atom.hybridization, Hybridization::Unknown);
        }
    }

    #[test]
    fn ring_number_zero_closes_a_ring() {
        let mol = Molecule::from_smiles("C0CCCCC0").unwrap();
        assert_eq!(mol.graph.edge_count(), 18);
        assert!(Molecule::from_smiles("C%1CC").is_err());
    }

    #[test]
    fn aromatic_selenium_and_atom_maps_are_read() {
        assert_eq!(formula("c1cc[se]c1"), formula("C1=C[Se]C=C1"));
        assert_eq!(formula("[CH3:1][OH:2]"), formula("CO"));
    }
}
