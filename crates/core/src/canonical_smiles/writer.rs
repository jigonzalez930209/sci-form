//! Turns a ranked molecule into a SMILES string: the spanning tree, the ring-closure
//! digits, `@`/`@@` for the order the neighbours end up written in, and `/`/`\`.

use std::collections::BTreeSet;

use crate::graph::{BondOrder, BondStereo, ChiralType, Isotopes, Molecule};
use crate::stereo::highest_priority_substituent;
use petgraph::graph::NodeIndex;

/// The part of one connected component that is written.
struct Tree {
    /// Heavy atoms in the order they appear.
    order: Vec<usize>,
    /// Where each atom appears, `usize::MAX` for those not written.
    position: Vec<usize>,
    parent: Vec<Option<usize>>,
    children: Vec<Vec<usize>>,
    /// Ring-closure partners, in the order their digits are written.
    closures: Vec<Vec<usize>>,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

fn heavy_neighbors(mol: &Molecule, iso: &Isotopes, atom: usize) -> Vec<usize> {
    mol.graph
        .neighbors(NodeIndex::new(atom))
        .map(|n| n.index())
        .filter(|&n| !iso.is_implicit_hydrogen(mol, NodeIndex::new(n)))
        .collect()
}

fn hydrogens(mol: &Molecule, iso: &Isotopes, atom: usize) -> usize {
    mol.graph.neighbors(NodeIndex::new(atom)).count() - heavy_neighbors(mol, iso, atom).len()
}

fn order_of(mol: &Molecule, a: usize, b: usize) -> Option<BondOrder> {
    mol.graph
        .find_edge(NodeIndex::new(a), NodeIndex::new(b))
        .map(|edge| mol.graph[edge].order)
}

fn visit(mol: &Molecule, iso: &Isotopes, ranks: &[u64], atom: usize, tree: &mut Tree) {
    tree.position[atom] = tree.order.len();
    tree.order.push(atom);
    let mut neighbors = heavy_neighbors(mol, iso, atom);
    neighbors.sort_by_key(|&n| (ranks[n], n));
    for next in neighbors {
        if tree.position[next] == usize::MAX {
            tree.parent[next] = Some(atom);
            tree.children[atom].push(next);
            visit(mol, iso, ranks, next, tree);
        } else if tree.parent[atom] != Some(next)
            && !tree.children[atom].contains(&next)
            && !tree.closures[atom].contains(&next)
        {
            tree.closures[atom].push(next);
            tree.closures[next].push(atom);
        }
    }
}

/// The E/Z marks: for each marked bond, whether its atom written second lies above
/// the first (`/`).
fn direction_marks(mol: &Molecule, iso: &Isotopes, tree: &Tree) -> Vec<((usize, usize), bool)> {
    // Each constraint says whether two marked bonds read the same way.
    let mut edges: Vec<(usize, usize)> = Vec::new();
    let mut constraints: Vec<(usize, usize, bool)> = Vec::new();
    let mut ends: Vec<usize> = Vec::new();

    let mut doubles: Vec<(usize, usize, bool)> = mol
        .graph
        .edge_indices()
        .filter_map(|edge| {
            let together = match mol.graph[edge].stereo {
                BondStereo::Z => true,
                BondStereo::E => false,
                _ => return None,
            };
            let (a, b) = mol.graph.edge_endpoints(edge)?;
            let (a, b) = (a.index(), b.index());
            (tree.position[a] != usize::MAX).then_some(if tree.position[a] < tree.position[b] {
                (a, b, together)
            } else {
                (b, a, together)
            })
        })
        .collect();
    doubles.sort_by_key(|&(a, _, _)| tree.position[a]);

    // `up(x)` of a substituent is the mark as written, inverted when `x` comes before
    // the double-bond atom.
    let flipped = |end: usize, x: usize| tree.position[x] < tree.position[end];

    for (a, b, together) in doubles {
        let pick = |end: usize, other: usize, edges: &[(usize, usize)]| {
            let mut options: Vec<usize> = heavy_neighbors(mol, iso, end)
                .into_iter()
                .filter(|&x| {
                    x != other
                        && matches!(
                            order_of(mol, end, x),
                            Some(BondOrder::Single | BondOrder::Aromatic)
                        )
                })
                .collect();
            options.sort_by_key(|&x| (!edges.contains(&key(end, x)), tree.position[x]));
            options.first().copied()
        };
        let (Some(x), Some(y)) = (pick(a, b, &edges), pick(b, a, &edges)) else {
            continue;
        };
        // E and Z name the substituents of highest priority.
        let cis = together
            ^ (highest_priority_substituent(mol, a, b) != Some(x))
            ^ (highest_priority_substituent(mol, b, a) != Some(y));
        let mut slot = |edge: (usize, usize)| {
            edges.iter().position(|&e| e == edge).unwrap_or_else(|| {
                edges.push(edge);
                edges.len() - 1
            })
        };
        let (i, j) = (slot(key(a, x)), slot(key(b, y)));
        constraints.push((i, j, (!cis) ^ flipped(a, x) ^ flipped(b, y)));
        ends.extend([a, b]);
    }

    // Two marked bonds on one double-bond atom must point to opposite sides, also
    // when one of them was marked for the double bond next door.
    for &end in &ends {
        let marked: Vec<(usize, usize)> = edges
            .iter()
            .enumerate()
            .filter_map(|(i, &(p, q))| match (p == end, q == end) {
                (true, _) => Some((i, q)),
                (_, true) => Some((i, p)),
                _ => None,
            })
            .collect();
        for (n, &(i, x)) in marked.iter().enumerate() {
            for &(j, y) in &marked[n + 1..] {
                constraints.push((i, j, !(flipped(end, x) ^ flipped(end, y))));
            }
        }
    }

    let mut value: Vec<Option<bool>> = vec![None; edges.len()];
    for first in 0..edges.len() {
        if value[first].is_some() {
            continue;
        }
        value[first] = Some(true);
        let mut pending = vec![first];
        while let Some(current) = pending.pop() {
            for &(i, j, differ) in &constraints {
                let other = if i == current {
                    j
                } else if j == current {
                    i
                } else {
                    continue;
                };
                if value[other].is_none() {
                    value[other] = value[current].map(|v| v ^ differ);
                    pending.push(other);
                }
            }
        }
    }
    edges
        .into_iter()
        .zip(value)
        .filter_map(|(edge, v)| v.map(|v| (edge, v)))
        .collect()
}

/// `@` or `@@` for the order in which the neighbours of `atom` are written.
fn chirality(mol: &Molecule, iso: &Isotopes, tree: &Tree, atom: usize) -> Option<&'static str> {
    let tag = &mol.graph[NodeIndex::new(atom)].chiral_tag;
    let mut clockwise = match tag {
        ChiralType::TetrahedralCW => true,
        ChiralType::TetrahedralCCW => false,
        _ => return None,
    };
    let stored = mol.tag_neighbors(NodeIndex::new(atom));
    if !(3..=4).contains(&stored.len()) || hydrogens(mol, iso, atom) > 1 {
        return None;
    }
    let is_hydrogen = |n: &usize| iso.is_implicit_hydrogen(mol, NodeIndex::new(*n));
    // Written order: the preceding atom, the bracket hydrogen, ring closures, branches.
    // A missing fourth neighbour (a lone pair) takes the hydrogen's place.
    const LONE_PAIR: usize = usize::MAX;
    let mut written: Vec<usize> = tree.parent[atom].into_iter().collect();
    match stored.iter().find(|n| is_hydrogen(n)) {
        Some(&h) => written.push(h),
        // As after the preceding atom; with none, it comes last, as RDKit has it.
        None if stored.len() == 3 && tree.parent[atom].is_some() => written.push(LONE_PAIR),
        None => {}
    }
    written.extend(&tree.closures[atom]);
    written.extend(&tree.children[atom]);
    let lone_pair = stored.len() == 3 && !stored.iter().any(is_hydrogen);
    if lone_pair && tree.parent[atom].is_none() {
        written.push(LONE_PAIR);
    }
    // RDKit's reading of a lone-pair centre that closes exactly one ring.
    clockwise ^= lone_pair
        && tree.closures[atom].len() == 1
        && mol
            .graph
            .edges(NodeIndex::new(atom))
            .all(|edge| edge.weight().order == BondOrder::Single);
    let mut reference = stored;
    if lone_pair {
        reference.push(LONE_PAIR);
    }
    let places: Option<Vec<usize>> = written
        .iter()
        .map(|n| reference.iter().position(|r| r == n))
        .collect();
    let places = places.filter(|p| p.len() == reference.len())?;
    let inversions = (0..places.len())
        .flat_map(|i| (i + 1..places.len()).map(move |j| (i, j)))
        .filter(|&(i, j)| places[i] > places[j])
        .count();
    clockwise ^= inversions % 2 == 1;
    Some(if clockwise { "@@" } else { "@" })
}

fn is_aromatic(mol: &Molecule, atom: usize) -> bool {
    mol.graph
        .edges(NodeIndex::new(atom))
        .any(|e| e.weight().order == BondOrder::Aromatic)
}

fn write_atom(mol: &Molecule, iso: &Isotopes, tree: &Tree, atom: usize, out: &mut String) {
    let data = &mol.graph[NodeIndex::new(atom)];
    let z = data.element;
    let aromatic = is_aromatic(mol, atom) && matches!(z, 5 | 6 | 7 | 8 | 15 | 16 | 33 | 34 | 52);
    let mut symbol = match z {
        0 => "*".to_string(),
        _ => super::element_symbol(z).to_string(),
    };
    if aromatic {
        symbol = symbol.to_lowercase();
    }
    let h = hydrogens(mol, iso, atom);
    let isotope = iso.get(NodeIndex::new(atom));
    let tag = chirality(mol, iso, tree, atom);
    // Written bare, the reader derives the hydrogens from the bonds.
    let organic = matches!(z, 0 | 5 | 6 | 7 | 8 | 9 | 15 | 16 | 17 | 35 | 53);
    let orders = heavy_neighbors(mol, iso, atom)
        .into_iter()
        .filter_map(|n| order_of(mol, atom, n));
    let bare = organic
        && tag.is_none()
        && isotope.is_none()
        && data.formal_charge == 0
        && (z == 0 && h == 0 || h == crate::smiles::implicit_hydrogens(z, aromatic, orders));
    if bare {
        out.push_str(&symbol);
        return;
    }
    out.push('[');
    if let Some(mass) = isotope {
        out.push_str(&mass.to_string());
    }
    out.push_str(&symbol);
    out.push_str(tag.unwrap_or(""));
    if h > 0 {
        out.push('H');
        if h > 1 {
            out.push_str(&h.to_string());
        }
    }
    let charge = data.formal_charge;
    if charge != 0 {
        out.push(if charge > 0 { '+' } else { '-' });
        if charge.unsigned_abs() > 1 {
            out.push_str(&charge.unsigned_abs().to_string());
        }
    }
    out.push(']');
}

struct Output<'a> {
    mol: &'a Molecule,
    iso: &'a Isotopes,
    tree: Tree,
    marks: Vec<((usize, usize), bool)>,
    /// Ring closures that are open, by digit.
    open: Vec<Option<(usize, usize)>>,
    used: BTreeSet<usize>,
    text: String,
}

impl Output<'_> {
    fn bond(&mut self, from: usize, to: usize) {
        if let Some(&(_, rising)) = self.marks.iter().find(|(e, _)| *e == key(from, to)) {
            self.text.push(if rising { '/' } else { '\\' });
            return;
        }
        match order_of(self.mol, from, to) {
            Some(BondOrder::Double) => self.text.push('='),
            Some(BondOrder::Triple) => self.text.push('#'),
            // Left out, it would read back as aromatic.
            Some(BondOrder::Single) if is_aromatic(self.mol, from) && is_aromatic(self.mol, to) => {
                self.text.push('-');
            }
            _ => {}
        }
    }

    fn digit(&mut self, number: usize) {
        if number > 9 {
            self.text.push('%');
        }
        self.text.push_str(&number.to_string());
    }

    fn atom(&mut self, atom: usize) {
        write_atom(self.mol, self.iso, &self.tree, atom, &mut self.text);
        for partner in self.tree.closures[atom].clone() {
            let ring = key(atom, partner);
            if let Some(number) = self.open.iter().position(|&o| o == Some(ring)) {
                self.open[number] = None;
                self.digit(number + 1);
                continue;
            }
            let number = match self.open.iter().position(Option::is_none) {
                Some(free) => free,
                None => {
                    self.open.push(None);
                    self.open.len() - 1
                }
            };
            self.open[number] = Some(ring);
            self.used.insert(number);
            // The bond is stated where the ring opens.
            self.bond(atom, partner);
            self.digit(number + 1);
        }
        let children = self.tree.children[atom].clone();
        for (i, &child) in children.iter().enumerate() {
            let branch = i + 1 < children.len();
            if branch {
                self.text.push('(');
            }
            self.bond(atom, child);
            self.atom(child);
            if branch {
                self.text.push(')');
            }
        }
    }
}

/// Write the component holding `start`, walking to lower ranks first.
pub(super) fn write(mol: &Molecule, iso: &Isotopes, ranks: &[u64], start: usize) -> String {
    let n = mol.graph.node_count();
    let mut tree = Tree {
        order: Vec::new(),
        position: vec![usize::MAX; n],
        parent: vec![None; n],
        children: vec![Vec::new(); n],
        closures: vec![Vec::new(); n],
    };
    visit(mol, iso, ranks, start, &mut tree);
    // Digits opened at one atom go out in the order their partners are written.
    for atom in 0..n {
        let position = &tree.position;
        tree.closures[atom].sort_by_key(|&p| position[p]);
    }
    let marks = direction_marks(mol, iso, &tree);
    let mut output = Output {
        mol,
        iso,
        tree,
        marks,
        open: Vec::new(),
        used: BTreeSet::new(),
        text: String::new(),
    };
    output.atom(start);
    output.text
}
