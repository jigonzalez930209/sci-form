//! What the parser notes for stereochemistry, applied once the molecule is complete.
//!
//! `@` and `@@` speak of the neighbours in the order the string names them, and `/` and
//! `\` of one bond relative to another, so neither can be settled atom by atom.

use std::collections::HashMap;

use crate::graph::{BondOrder, BondStereo, ChiralType, Isotopes, Molecule};
use crate::stereo::highest_priority_substituent;
use petgraph::graph::NodeIndex;

/// A neighbour of an atom, in the order the SMILES names them.
#[derive(Clone, Copy, PartialEq)]
enum Slot {
    Atom(NodeIndex),
    /// The hydrogen written inside the atom's brackets.
    Hydrogen,
    /// A ring closure whose partner has not been read yet.
    Ring(u32),
}

#[derive(Default)]
pub(super) struct Marks {
    written: HashMap<NodeIndex, Vec<Slot>>,
    /// The `/` or `\` an open ring closure carried.
    ring_marks: HashMap<u32, bool>,
    /// How many ring closures each atom takes part in.
    closures: HashMap<NodeIndex, usize>,
    /// `(first, second, rising)`: `/` says the second atom written is above the first.
    directions: Vec<(usize, usize, bool)>,
}

impl Marks {
    /// Note a new atom, bonded to `previous` through a bond carrying `mark`.
    pub fn atom(
        &mut self,
        previous: Option<NodeIndex>,
        atom: NodeIndex,
        hydrogen: bool,
        mark: Option<bool>,
    ) {
        let mut own: Vec<Slot> = previous.map(Slot::Atom).into_iter().collect();
        if hydrogen {
            own.push(Slot::Hydrogen);
        }
        self.written.insert(atom, own);
        if let Some(previous) = previous {
            self.written
                .entry(previous)
                .or_default()
                .push(Slot::Atom(atom));
            if let Some(rising) = mark {
                self.directions
                    .push((previous.index(), atom.index(), rising));
            }
        }
    }

    pub fn open(&mut self, number: u32, atom: NodeIndex, mark: Option<bool>) {
        self.written
            .entry(atom)
            .or_default()
            .push(Slot::Ring(number));
        *self.closures.entry(atom).or_default() += 1;
        if let Some(rising) = mark {
            self.ring_marks.insert(number, rising);
        }
    }

    pub fn close(&mut self, number: u32, opener: NodeIndex, atom: NodeIndex, mark: Option<bool>) {
        if let Some(slot) = self
            .written
            .entry(opener)
            .or_default()
            .iter_mut()
            .find(|slot| **slot == Slot::Ring(number))
        {
            *slot = Slot::Atom(atom);
        }
        self.written
            .entry(atom)
            .or_default()
            .push(Slot::Atom(opener));
        *self.closures.entry(atom).or_default() += 1;
        if let Some(rising) = self.ring_marks.remove(&number) {
            self.directions.push((opener.index(), atom.index(), rising));
        } else if let Some(rising) = mark {
            self.directions.push((atom.index(), opener.index(), rising));
        }
    }

    pub fn apply(&self, mol: &mut Molecule, isotopes: &Isotopes) {
        self.apply_chirality(mol);
        self.apply_double_bonds(mol, isotopes);
    }

    /// Restate each chiral tag for the order the bonds were added in.
    fn apply_chirality(&self, mol: &mut Molecule) {
        for (&atom, slots) in &self.written {
            if mol.graph[atom].chiral_tag == ChiralType::Unspecified {
                continue;
            }
            let stored = mol.tag_neighbors(atom);
            // The bracket hydrogen is the neighbour the string did not name.
            let named: Vec<usize> = slots
                .iter()
                .filter_map(|slot| match slot {
                    Slot::Atom(other) => Some(other.index()),
                    _ => None,
                })
                .collect();
            let order: Option<Vec<usize>> = slots
                .iter()
                .map(|slot| match slot {
                    Slot::Atom(other) => stored.iter().position(|&n| n == other.index()),
                    Slot::Hydrogen => stored.iter().position(|n| !named.contains(n)),
                    Slot::Ring(_) => None,
                })
                .collect();
            let Some(order) = order.filter(|order| order.len() == stored.len()) else {
                continue;
            };
            // RDKit's reading of a lone-pair centre that closes exactly one ring.
            let swapped = order.len() == 3
                && !slots.contains(&Slot::Hydrogen)
                && self.closures.get(&atom) == Some(&1)
                && mol
                    .graph
                    .edges(atom)
                    .all(|edge| edge.weight().order == BondOrder::Single);
            let inversions = usize::from(swapped)
                + (0..order.len())
                    .flat_map(|i| (i + 1..order.len()).map(move |j| (i, j)))
                    .filter(|&(i, j)| order[i] > order[j])
                    .count();
            if inversions % 2 == 1 {
                let tag = &mut mol.graph[atom].chiral_tag;
                *tag = match *tag {
                    ChiralType::TetrahedralCW => ChiralType::TetrahedralCCW,
                    ChiralType::TetrahedralCCW => ChiralType::TetrahedralCW,
                    ref other => other.clone(),
                };
            }
        }
    }

    /// Give each double bond with a marked substituent on both ends its E or Z.
    ///
    /// A bond with two equal substituents on one end has neither.
    fn apply_double_bonds(&self, mol: &mut Molecule, isotopes: &Isotopes) {
        if self.directions.is_empty() {
            return;
        }
        let classes = crate::canonical_smiles::symmetry_classes(mol, isotopes);
        let equal_substituents = |mol: &Molecule, end: usize, partner: usize| {
            let others: Vec<usize> = mol
                .graph
                .neighbors(NodeIndex::new(end))
                .map(NodeIndex::index)
                .filter(|&n| n != partner)
                .collect();
            matches!(others[..], [x, y] if classes[x] == classes[y])
                && !self.has_stereo(mol, end, partner)
        };
        // A marked neighbour of `end`, and whether it lies above it.
        let side = |end: usize, partner: usize| {
            self.directions.iter().find_map(|&(first, second, rising)| {
                if first == end && second != partner {
                    Some((second, rising))
                } else if second == end && first != partner {
                    Some((first, !rising))
                } else {
                    None
                }
            })
        };
        let edges: Vec<_> = mol.graph.edge_indices().collect();
        for edge in edges {
            if mol.graph[edge].order != BondOrder::Double {
                continue;
            }
            let Some((a, b)) = mol.graph.edge_endpoints(edge) else {
                continue;
            };
            let (a, b) = (a.index(), b.index());
            let (Some((near, near_up)), Some((far, far_up))) = (side(a, b), side(b, a)) else {
                continue;
            };
            if equal_substituents(mol, a, b) || equal_substituents(mol, b, a) {
                continue;
            }
            // E and Z compare the substituents of highest CIP priority.
            let together = (near_up == far_up)
                ^ (highest_priority_substituent(mol, a, b) != Some(near))
                ^ (highest_priority_substituent(mol, b, a) != Some(far));
            mol.graph[edge].stereo = if together {
                BondStereo::Z
            } else {
                BondStereo::E
            };
        }
    }

    /// Whether the substituents of `end`, leaving out `partner`, hold stereochemistry
    /// of their own, which can tell apart two that are otherwise equal.
    fn has_stereo(&self, mol: &Molecule, end: usize, partner: usize) -> bool {
        let mut seen = vec![false; mol.graph.node_count()];
        seen[end] = true;
        seen[partner] = true;
        let mut pending: Vec<NodeIndex> = mol
            .graph
            .neighbors(NodeIndex::new(end))
            .filter(|n| n.index() != partner)
            .collect();
        while let Some(atom) = pending.pop() {
            if std::mem::replace(&mut seen[atom.index()], true) {
                continue;
            }
            let marked = self
                .directions
                .iter()
                .any(|&(x, y, _)| [x, y].contains(&atom.index()) && ![x, y].contains(&end));
            if marked || mol.graph[atom].chiral_tag != ChiralType::Unspecified {
                return true;
            }
            pending.extend(mol.graph.neighbors(atom));
        }
        false
    }
}
