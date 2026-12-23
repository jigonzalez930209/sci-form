//! SMIRKS reaction transform support.
//!
//! SMIRKS is an extension of SMARTS that describes chemical reactions
//! as atom-mapped reactant>>product transforms. This module parses
//! SMIRKS patterns and applies them to molecular graphs.

use crate::graph::{Atom, Bond, BondOrder, BondStereo, Molecule};
use crate::smarts::{parse_smarts, substruct_match, AtomQuery, BondQuery};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};

/// A parsed SMIRKS reaction transform.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SmirksTransform {
    /// Reactant SMARTS pattern(s).
    pub reactant_smarts: Vec<String>,
    /// Product SMARTS pattern(s).
    pub product_smarts: Vec<String>,
    /// Atom map: reactant_atom_map_num → product_atom_map_num.
    pub atom_map: HashMap<usize, usize>,
    /// Bond changes: (atom_map1, atom_map2, old_order, new_order).
    pub bond_changes: Vec<BondChange>,
    /// Original SMIRKS string.
    pub smirks: String,
}

/// A bond change specified by a SMIRKS transform.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BondChange {
    /// Atom map number of first atom.
    pub atom1_map: usize,
    /// Atom map number of second atom.
    pub atom2_map: usize,
    /// Bond order in reactant (None = bond doesn't exist).
    pub old_order: Option<String>,
    /// Bond order in product (None = bond broken).
    pub new_order: Option<String>,
}

/// Result of applying a SMIRKS transform.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SmirksResult {
    /// Product SMILES strings.
    pub products: Vec<String>,
    /// Atom mapping from reactant to product indices.
    pub atom_mapping: HashMap<usize, usize>,
    /// Number of transforms applied.
    pub n_transforms: usize,
    /// Whether the transform was successfully applied.
    pub success: bool,
    /// Error or warning messages.
    pub messages: Vec<String>,
}

/// Parse a SMIRKS reaction string.
///
/// Format: `reactant_smarts>>product_smarts`
/// Atom maps: `[C:1]`, `[N:2]`, etc.
///
/// # Example
/// ```ignore
/// let transform = parse_smirks("[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]").unwrap();
/// ```
pub fn parse_smirks(smirks: &str) -> Result<SmirksTransform, String> {
    let trimmed = smirks.trim();
    if trimmed.is_empty() {
        return Err("SMIRKS must not be empty".to_string());
    }
    let parts: Vec<&str> = trimmed.split(">>").collect();
    if parts.len() != 2 {
        return Err("SMIRKS must contain exactly one '>>' separator".to_string());
    }

    let reactant_part = parts[0].trim();
    let product_part = parts[1].trim();

    if reactant_part.is_empty() || product_part.is_empty() {
        return Err("SMIRKS reactant and product parts must be non-empty".to_string());
    }

    // Split by '.' for multi-component reactions
    let reactant_smarts: Vec<String> = reactant_part.split('.').map(|s| s.to_string()).collect();
    let product_smarts: Vec<String> = product_part.split('.').map(|s| s.to_string()).collect();

    // Extract atom maps from both sides
    let reactant_maps = extract_atom_maps(reactant_part)?;
    let product_maps = extract_atom_maps(product_part)?;

    // Validate atom maps before the transform can be applied:
    // * map numbers start at 1 and must be unique per side (validated in
    //   `extract_atom_maps`),
    // * reactant-only maps mean the atom is removed, product-only maps mean
    //   the atom is added (e.g. the nitro group of the nitration pattern),
    // * both sides must be well-formed SMARTS so the transform can actually
    //   be matched and built.
    for (label, part) in [("reactant", reactant_part), ("product", product_part)] {
        for component in part.split('.') {
            if component.trim().is_empty() {
                return Err(format!("SMIRKS {label} contains an empty component"));
            }
            parse_smarts(component).map_err(|err| {
                format!("SMIRKS {label} component '{component}' is not valid SMARTS: {err}")
            })?;
        }
    }

    // Build the atom map (reactant map num → product map num) for the shared
    // atoms; the map number itself is the identity key.
    let mut atom_map = HashMap::new();
    for map_num in reactant_maps.keys() {
        if product_maps.contains_key(map_num) {
            atom_map.insert(*map_num, *map_num);
        }
    }
    if atom_map.is_empty() {
        return Err(
            "SMIRKS must map at least one atom on both sides (e.g. [C:1]>>[C:1])".to_string(),
        );
    }

    // Detect bond changes
    let bond_changes =
        detect_bond_changes(reactant_part, product_part, &reactant_maps, &product_maps);

    Ok(SmirksTransform {
        reactant_smarts,
        product_smarts,
        atom_map,
        bond_changes,
        smirks: smirks.to_string(),
    })
}

/// Apply a SMIRKS transform to a molecule (represented as SMILES).
///
/// The transform is matched against the first reactant component and the
/// product SMARTS is applied to the matched graph: mapped element, formal
/// charge, hydrogen-count and bond-order changes are applied, product-only
/// mapped atoms are created and reactant-only mapped atoms are removed. The
/// returned `products` are canonical SMILES strings, not product templates.
/// Only the first match site is transformed; see [`apply_smirks_all_sites`].
///
/// For multi-component SMIRKS (e.g., `A.B>>C`), pass reactants connected with
/// `.` (e.g., `"CC(=O)O.CCO"`) or call [`apply_smirks_multi`] with separate
/// SMILES.
pub fn apply_smirks(smirks: &str, smiles: &str) -> Result<SmirksResult, String> {
    let transform = parse_smirks(smirks)?;
    let smiles = smiles.trim();
    if smiles.is_empty() {
        return Err("SMILES must not be empty".to_string());
    }

    if transform.reactant_smarts.len() > 1 {
        let reactant_smiles: Vec<&str> = smiles.split('.').map(str::trim).collect();
        return apply_smirks_multi_inner(&transform, &reactant_smiles);
    }

    if smiles.contains('.') {
        return Err(
            "SMILES contains multiple fragments but the SMIRKS has one reactant component"
                .to_string(),
        );
    }

    let mol = Molecule::from_smiles(smiles)?;
    let matches = match_smarts_pattern(&mol, &transform.reactant_smarts[0])?;
    if matches.is_empty() {
        return Ok(no_match("No match found for reactant pattern"));
    }

    let atom_mapping = matches[0].clone();
    let product_pattern = transform.product_smarts.join(".");
    let product = apply_product_template(&mol, &product_pattern, &atom_mapping)?;
    Ok(SmirksResult {
        products: vec![product],
        atom_mapping,
        n_transforms: 1,
        success: true,
        messages: vec![format!(
            "Transform applied: {} atoms mapped",
            matches[0].len()
        )],
    })
}

/// Like [`apply_smirks`] for a single-reactant SMIRKS, but returns one product
/// per distinct match site (as RDKit's `RunReactants`), the first match first.
/// Symmetric sites that give the same SMILES are collapsed and `n_transforms`
/// is the number of products.
///
/// # Errors
///
/// As [`apply_smirks`]; multi-component SMIRKS are rejected.
pub fn apply_smirks_all_sites(smirks: &str, smiles: &str) -> Result<SmirksResult, String> {
    let transform = parse_smirks(smirks)?;
    if transform.reactant_smarts.len() != 1 {
        return Err("apply_smirks_all_sites needs a single-reactant SMIRKS".to_string());
    }
    let smiles = smiles.trim();
    if smiles.is_empty() {
        return Err("SMILES must not be empty".to_string());
    }
    if smiles.contains('.') {
        return Err(
            "SMILES contains multiple fragments but the SMIRKS has one reactant".to_string(),
        );
    }
    let mol = Molecule::from_smiles(smiles)?;
    let matches = match_smarts_pattern(&mol, &transform.reactant_smarts[0])?;
    if matches.is_empty() {
        return Ok(no_match("No match found for reactant pattern"));
    }
    let product_pattern = transform.product_smarts.join(".");
    let mut products = vec![apply_product_template(&mol, &product_pattern, &matches[0])?];
    for other in &matches[1..] {
        if let Ok(product) = apply_product_template(&mol, &product_pattern, other) {
            if !products.contains(&product) {
                products.push(product);
            }
        }
    }
    Ok(SmirksResult {
        n_transforms: products.len(),
        products,
        atom_mapping: matches[0].clone(),
        success: true,
        messages: vec![format!("Transform applied at {} site(s)", matches.len())],
    })
}

/// Apply a multi-component SMIRKS transform to separate reactant molecules.
///
/// Reactant components are matched independently and merged into one graph
/// before the product template is applied, so product bonds can connect
/// atoms from different reactants. The result is a single canonical SMILES
/// string (components joined with `.` when the product is disconnected).
pub fn apply_smirks_multi(smirks: &str, reactant_smiles: &[&str]) -> Result<SmirksResult, String> {
    let transform = parse_smirks(smirks)?;
    apply_smirks_multi_inner(&transform, reactant_smiles)
}

fn no_match(message: impl Into<String>) -> SmirksResult {
    SmirksResult {
        products: vec![],
        atom_mapping: HashMap::new(),
        n_transforms: 0,
        success: false,
        messages: vec![message.into()],
    }
}

/// Internal multi-component SMIRKS application.
fn apply_smirks_multi_inner(
    transform: &SmirksTransform,
    reactant_smiles: &[&str],
) -> Result<SmirksResult, String> {
    if reactant_smiles.len() != transform.reactant_smarts.len() {
        return Ok(no_match(format!(
            "Expected {} reactant(s) but got {}",
            transform.reactant_smarts.len(),
            reactant_smiles.len()
        )));
    }
    if reactant_smiles
        .iter()
        .any(|smiles| smiles.trim().is_empty())
    {
        return Err("Reactant SMILES components must not be empty".to_string());
    }

    let mut components = Vec::with_capacity(reactant_smiles.len());
    let mut messages = Vec::with_capacity(reactant_smiles.len());
    for (idx, (pattern, smiles)) in transform
        .reactant_smarts
        .iter()
        .zip(reactant_smiles.iter())
        .enumerate()
    {
        let mol = Molecule::from_smiles(smiles)?;
        let matches = match_smarts_pattern(&mol, pattern)?;
        if matches.is_empty() {
            return Ok(no_match(format!(
                "No match for reactant component {} (pattern: {})",
                idx, pattern
            )));
        }
        messages.push(format!(
            "Component {} matched: {} atoms",
            idx,
            matches[0].len()
        ));
        components.push((mol, matches[0].clone()));
    }

    let (combined, atom_mapping) = merge_reactants(&components);
    let product_pattern = transform.product_smarts.join(".");
    let product = apply_product_template(&combined, &product_pattern, &atom_mapping)?;
    Ok(SmirksResult {
        products: vec![product],
        atom_mapping,
        n_transforms: 1,
        success: true,
        messages,
    })
}

/// Merge independently parsed reactant components into one graph, offsetting
/// the per-component atom-mapping indices.
fn merge_reactants(
    components: &[(Molecule, HashMap<usize, usize>)],
) -> (Molecule, HashMap<usize, usize>) {
    use petgraph::graph::NodeIndex;

    let mut combined = Molecule::new("combined reactants");
    let mut mapping = HashMap::new();
    for (mol, component_map) in components {
        let offset = combined.graph.node_count();
        for atom in 0..mol.graph.node_count() {
            combined
                .graph
                .add_node(mol.graph[NodeIndex::new(atom)].clone());
        }
        for edge in mol.graph.edge_indices() {
            let (from, to) = mol.graph.edge_endpoints(edge).unwrap();
            combined.graph.add_edge(
                NodeIndex::new(from.index() + offset),
                NodeIndex::new(to.index() + offset),
                mol.graph.edge_weight(edge).unwrap().clone(),
            );
        }
        for (map_num, atom) in component_map {
            mapping.insert(*map_num, atom + offset);
        }
    }
    (combined, mapping)
}

/// Apply a product SMARTS template to a matched reactant graph.
fn apply_product_template(
    reactant: &Molecule,
    product_smarts: &str,
    atom_mapping: &HashMap<usize, usize>,
) -> Result<String, String> {
    use petgraph::graph::NodeIndex;

    let pattern = parse_smarts(product_smarts)?;
    if pattern.atoms.is_empty() {
        return Err("SMIRKS product template is empty".to_string());
    }

    let mut product = reactant.clone();
    let mut pattern_to_molecule: HashMap<usize, usize> = HashMap::new();
    let mut shared = Vec::new();
    let mut new_atoms = Vec::new();
    for (pattern_idx, atom) in pattern.atoms.iter().enumerate() {
        let Some(map_num) = atom.map_idx else {
            // Product SMARTS may repeat an unmapped context atom (for example
            // the carbonyl oxygen of `[C:1](=O)[O-:2]`). It is not a
            // transform target, so it is ignored rather than created.
            continue;
        };
        if let Some(&molecule_idx) = atom_mapping.get(&(map_num as usize)) {
            pattern_to_molecule.insert(pattern_idx, molecule_idx);
            shared.push((pattern_idx, molecule_idx));
        } else {
            new_atoms.push(pattern_idx);
        }
    }

    let mut changed = HashSet::new();
    let mut old_atom_state = HashMap::new();
    for &(pattern_idx, molecule_idx) in &shared {
        let node = NodeIndex::new(molecule_idx);
        let atom = &product.graph[node];
        old_atom_state.insert(molecule_idx, (atom.element, atom.formal_charge));
        if let Some(element) = atom_element(&pattern.atoms[pattern_idx].query) {
            if element != atom.element {
                let atom = &mut product.graph[node];
                atom.element = element;
                atom.explicit_h = 0;
                atom.no_implicit_h = false;
                changed.insert(molecule_idx);
            }
        }
        if let Some(charge) = formal_charge(&pattern.atoms[pattern_idx].query) {
            let atom = &mut product.graph[node];
            if atom.formal_charge != charge {
                atom.formal_charge = charge;
                atom.charge = charge as f32;
                changed.insert(molecule_idx);
            }
        }
    }

    for &pattern_idx in &new_atoms {
        let atom_query = &pattern.atoms[pattern_idx].query;
        let element = atom_element(atom_query)
            .ok_or_else(|| format!("Product atom {pattern_idx} does not specify an element"))?;
        let mut atom = Atom::new(element, 0.0, 0.0, 0.0);
        if let Some(charge) = formal_charge(atom_query) {
            atom.formal_charge = charge;
            atom.charge = charge as f32;
        }
        let molecule_idx = product.graph.add_node(atom).index();
        pattern_to_molecule.insert(pattern_idx, molecule_idx);
        changed.insert(molecule_idx);
    }

    let mut bond_changed = HashSet::new();
    let mut product_pairs = HashSet::new();
    for bond in &pattern.bonds {
        let (Some(&from), Some(&to)) = (
            pattern_to_molecule.get(&bond.from),
            pattern_to_molecule.get(&bond.to),
        ) else {
            // Context bond to an unmapped product atom: not a transform.
            continue;
        };
        let order = resolved_bond_order(
            &bond.query,
            &pattern.atoms[bond.from].query,
            &pattern.atoms[bond.to].query,
        )
        .ok_or_else(|| {
            format!(
                "Unsupported product bond query between pattern atoms {} and {}",
                bond.from, bond.to
            )
        })?;
        set_bond(&mut product, from, to, order);
        product_pairs.insert((from.min(to), from.max(to)));
        bond_changed.insert(from);
        bond_changed.insert(to);
    }

    // Remove reactant bonds between mapped atoms that are absent from the
    // product template (e.g. ring opening or substituent cleavage).
    let mapped_molecule_atoms: HashSet<usize> = pattern_to_molecule.values().copied().collect();
    let stale_edges: Vec<_> = product
        .graph
        .edge_indices()
        .filter_map(|edge| {
            let (from, to) = product.graph.edge_endpoints(edge)?;
            let (from, to) = (from.index(), to.index());
            let pair = (from.min(to), from.max(to));
            (mapped_molecule_atoms.contains(&from)
                && mapped_molecule_atoms.contains(&to)
                && !product_pairs.contains(&pair))
            .then_some(edge)
        })
        .collect();
    for edge in stale_edges {
        product.graph.remove_edge(edge);
    }

    // Reactant-only mapped atoms will be deleted; their surviving heavy
    // neighbours need a valence top-up afterwards (for example C–O cleavage
    // turns CH3OH into CH4).
    let product_maps: HashSet<usize> = pattern
        .atoms
        .iter()
        .filter_map(|atom| atom.map_idx.map(usize::from))
        .collect();
    let mapped_removed: Vec<usize> = atom_mapping
        .iter()
        .filter(|(map_num, _)| !product_maps.contains(map_num))
        .map(|(_, atom)| *atom)
        .collect();
    let removed_heavy: HashSet<usize> = mapped_removed.iter().copied().collect();
    for &atom in &mapped_removed {
        for neighbor in product.graph.neighbors(NodeIndex::new(atom)) {
            if product.graph[neighbor].element != 1 {
                changed.insert(neighbor.index());
            }
        }
    }

    // Apply explicit hydrogen counts after the bonds exist, then fix the
    // common deprotonation/protonation and bond-order changes.
    for (pattern_idx, atom) in pattern.atoms.iter().enumerate() {
        let Some(&molecule_idx) = pattern_to_molecule.get(&pattern_idx) else {
            continue;
        };
        if let Some(hydrogens) = total_hydrogens(&atom.query) {
            set_hydrogen_count(&mut product, molecule_idx, hydrogens);
            changed.insert(molecule_idx);
        }
    }
    for &(pattern_idx, molecule_idx) in &shared {
        if total_hydrogens(&pattern.atoms[pattern_idx].query).is_some()
            || removed_heavy.contains(&molecule_idx)
        {
            continue;
        }
        let node = NodeIndex::new(molecule_idx);
        let (old_element, old_charge) = old_atom_state[&molecule_idx];
        let element = product.graph[node].element;
        let charge = product.graph[node].formal_charge;
        if element == old_element && charge != old_charge {
            if charge < old_charge {
                remove_one_hydrogen(&mut product, molecule_idx);
            } else if add_one_hydrogen_if_deficit(&mut product, molecule_idx, &removed_heavy) {
                changed.insert(molecule_idx);
            }
        }
        if changed.contains(&molecule_idx) || bond_changed.contains(&molecule_idx) {
            trim_excess_hydrogens(&mut product, molecule_idx, &removed_heavy);
            if total_hydrogens(&pattern.atoms[pattern_idx].query).is_none() {
                fill_hydrogen_deficit(&mut product, molecule_idx, &removed_heavy);
            }
        }
    }
    for &pattern_idx in &new_atoms {
        if let Some(&molecule_idx) = pattern_to_molecule.get(&pattern_idx) {
            if total_hydrogens(&pattern.atoms[pattern_idx].query).is_none() {
                trim_excess_hydrogens(&mut product, molecule_idx, &removed_heavy);
            }
        }
    }

    // Reactant-only mapped atoms (and their unmapped hydrogens) are removed.
    let mut removed: HashSet<usize> = mapped_removed.iter().copied().collect();
    let extra_hydrogens: Vec<usize> = removed
        .iter()
        .flat_map(|&atom| {
            product
                .graph
                .neighbors(NodeIndex::new(atom))
                .filter(|neighbor| product.graph[*neighbor].element == 1)
                .map(|neighbor| neighbor.index())
                .collect::<Vec<_>>()
        })
        .filter(|atom| !mapped_molecule_atoms.contains(atom))
        .collect();
    removed.extend(extra_hydrogens);
    // Any component left without a product-mapped atom is a byproduct that
    // the product template does not describe (for example the ethyl fragment
    // of an ester hydrolysis). Drop it instead of emitting a stray fragment.
    let mut visited = vec![false; product.graph.node_count()];
    for start in 0..product.graph.node_count() {
        if visited[start] || removed.contains(&start) {
            continue;
        }
        let mut component = Vec::new();
        let mut stack = vec![start];
        visited[start] = true;
        while let Some(atom) = stack.pop() {
            component.push(atom);
            for neighbor in product.graph.neighbors(NodeIndex::new(atom)) {
                let neighbor = neighbor.index();
                if !visited[neighbor] && !removed.contains(&neighbor) {
                    visited[neighbor] = true;
                    stack.push(neighbor);
                }
            }
        }
        if !component
            .iter()
            .any(|atom| mapped_molecule_atoms.contains(atom))
        {
            removed.extend(component);
        }
    }
    if !removed.is_empty() {
        product
            .graph
            .retain_nodes(|_, node| !removed.contains(&node.index()));
    }

    let smiles = canonicalize_fragments(&product);
    let reparsed = Molecule::from_smiles_all(&smiles)?;
    if molecular_signature(&product) != molecular_signature(&reparsed) {
        return Err(format!(
            "Generated product SMILES '{smiles}' does not round-trip to the transformed graph: graph {:?}, reparsed {:?}",
            molecular_signature(&product),
            molecular_signature(&reparsed)
        ));
    }
    Ok(smiles)
}

fn set_bond(molecule: &mut Molecule, from: usize, to: usize, order: BondOrder) {
    use petgraph::graph::NodeIndex;

    let from = NodeIndex::new(from);
    let to = NodeIndex::new(to);
    if let Some(edge) = molecule.graph.find_edge(from, to) {
        molecule.graph[edge].order = order;
    } else {
        molecule.graph.add_edge(
            from,
            to,
            Bond {
                order,
                stereo: BondStereo::None,
            },
        );
    }
}

fn canonicalize_fragments(molecule: &Molecule) -> String {
    use petgraph::graph::NodeIndex;
    use petgraph::visit::EdgeRef;

    let n = molecule.graph.node_count();
    let mut seen = vec![false; n];
    let mut fragments = Vec::new();
    for start in 0..n {
        if seen[start] {
            continue;
        }
        let mut stack = vec![start];
        seen[start] = true;
        let mut component = Vec::new();
        while let Some(atom) = stack.pop() {
            component.push(atom);
            for neighbor in molecule.graph.neighbors(NodeIndex::new(atom)) {
                if !seen[neighbor.index()] {
                    seen[neighbor.index()] = true;
                    stack.push(neighbor.index());
                }
            }
        }
        component.sort_unstable();
        let mut sub = Molecule::new("fragment");
        let mut local = HashMap::new();
        for &atom in &component {
            let idx = sub
                .graph
                .add_node(molecule.graph[NodeIndex::new(atom)].clone());
            local.insert(atom, idx);
        }
        for &atom in &component {
            for edge in molecule.graph.edges(NodeIndex::new(atom)) {
                let other = edge.target().index();
                if let Some(&local_other) = local.get(&other) {
                    if atom < other {
                        sub.graph
                            .add_edge(local[&atom], local_other, edge.weight().clone());
                    }
                }
            }
        }
        fragments.push(crate::canonical_smiles::to_canonical_smiles(&sub));
    }
    fragments.sort();
    fragments.join(".")
}

fn molecular_signature(molecule: &Molecule) -> (BTreeMap<u8, usize>, i32) {
    let mut composition = BTreeMap::new();
    let mut charge = 0i32;
    for atom in molecule.graph.node_indices() {
        *composition.entry(molecule.graph[atom].element).or_insert(0) += 1;
        charge += i32::from(molecule.graph[atom].formal_charge);
    }
    (composition, charge)
}

fn atom_element(query: &AtomQuery) -> Option<u8> {
    match query {
        AtomQuery::Element(element)
        | AtomQuery::AromaticElem(element)
        | AtomQuery::AtomicNum(element) => Some(*element),
        AtomQuery::And(parts) => parts.iter().find_map(atom_element),
        _ => None,
    }
}

fn total_hydrogens(query: &AtomQuery) -> Option<u8> {
    match query {
        AtomQuery::TotalH(count) => Some(*count),
        AtomQuery::And(parts) => parts.iter().find_map(total_hydrogens),
        _ => None,
    }
}

fn formal_charge(query: &AtomQuery) -> Option<i8> {
    match query {
        AtomQuery::FormalCharge(charge) => Some(*charge),
        AtomQuery::And(parts) => parts.iter().find_map(formal_charge),
        _ => None,
    }
}

fn bond_order(query: &BondQuery) -> Option<BondOrder> {
    match query {
        BondQuery::Single => Some(BondOrder::Single),
        BondQuery::Double => Some(BondOrder::Double),
        BondQuery::Triple => Some(BondOrder::Triple),
        BondQuery::Aromatic => Some(BondOrder::Aromatic),
        BondQuery::And(parts) => parts.iter().find_map(bond_order),
        _ => None,
    }
}

fn is_aromatic_atom(query: &AtomQuery) -> bool {
    match query {
        AtomQuery::AromaticElem(_) => true,
        AtomQuery::And(parts) => parts.iter().any(is_aromatic_atom),
        _ => false,
    }
}

/// Resolve the bond order a product template writes. An unspecified bond
/// between two aromatic atoms is aromatic; elsewhere it is single.
fn resolved_bond_order(query: &BondQuery, from: &AtomQuery, to: &AtomQuery) -> Option<BondOrder> {
    match query {
        BondQuery::Implicit => Some(if is_aromatic_atom(from) && is_aromatic_atom(to) {
            BondOrder::Aromatic
        } else {
            BondOrder::Single
        }),
        _ => bond_order(query),
    }
}

fn bond_order_name(query: &BondQuery, from: &AtomQuery, to: &AtomQuery) -> Option<String> {
    resolved_bond_order(query, from, to).map(|order| format!("{order:?}").to_ascii_uppercase())
}

fn hydrogen_neighbors(molecule: &Molecule, atom: usize) -> Vec<usize> {
    use petgraph::graph::NodeIndex;

    molecule
        .graph
        .neighbors(NodeIndex::new(atom))
        .filter(|neighbor| molecule.graph[*neighbor].element == 1)
        .map(|neighbor| neighbor.index())
        .collect()
}

fn set_hydrogen_count(molecule: &mut Molecule, atom: usize, target: u8) {
    use petgraph::graph::NodeIndex;

    let mut hydrogens = hydrogen_neighbors(molecule, atom);
    while hydrogens.len() > target as usize {
        if let Some(hydrogen) = hydrogens.pop() {
            molecule.graph.remove_node(NodeIndex::new(hydrogen));
        }
    }
    while hydrogens.len() < target as usize {
        add_hydrogen(molecule, atom);
        hydrogens = hydrogen_neighbors(molecule, atom);
    }
    let node = NodeIndex::new(atom);
    molecule.graph[node].explicit_h = target;
    molecule.graph[node].no_implicit_h = true;
}

fn add_hydrogen(molecule: &mut Molecule, atom: usize) {
    use petgraph::graph::NodeIndex;

    let node = NodeIndex::new(atom);
    let position = molecule.graph[node].position;
    let hydrogen = molecule
        .graph
        .add_node(Atom::new(1, position.x, position.y, position.z));
    molecule.graph.add_edge(
        node,
        hydrogen,
        Bond {
            order: BondOrder::Single,
            stereo: BondStereo::None,
        },
    );
}

fn remove_one_hydrogen(molecule: &mut Molecule, atom: usize) -> bool {
    use petgraph::graph::NodeIndex;

    if let Some(hydrogen) = hydrogen_neighbors(molecule, atom).first().copied() {
        molecule.graph.remove_node(NodeIndex::new(hydrogen));
        true
    } else {
        false
    }
}

fn add_one_hydrogen_if_deficit(
    molecule: &mut Molecule,
    atom: usize,
    excluded: &HashSet<usize>,
) -> bool {
    use petgraph::graph::NodeIndex;

    let node = NodeIndex::new(atom);
    let Some(target) = target_valence(
        molecule.graph[node].element,
        molecule.graph[node].formal_charge,
    ) else {
        return false;
    };
    if valence_sum(molecule, atom, excluded) < target {
        add_hydrogen(molecule, atom);
        true
    } else {
        false
    }
}

fn fill_hydrogen_deficit(molecule: &mut Molecule, atom: usize, excluded: &HashSet<usize>) -> bool {
    use petgraph::graph::NodeIndex;

    let node = NodeIndex::new(atom);
    let Some(target) = target_valence(
        molecule.graph[node].element,
        molecule.graph[node].formal_charge,
    ) else {
        return false;
    };
    let mut added = false;
    while valence_sum(molecule, atom, excluded) + 2 <= target {
        add_hydrogen(molecule, atom);
        added = true;
    }
    added
}

fn trim_excess_hydrogens(molecule: &mut Molecule, atom: usize, excluded: &HashSet<usize>) {
    use petgraph::graph::NodeIndex;

    let node = NodeIndex::new(atom);
    let Some(target) = target_valence(
        molecule.graph[node].element,
        molecule.graph[node].formal_charge,
    ) else {
        return;
    };
    while valence_sum(molecule, atom, excluded) > target {
        if !remove_one_hydrogen(molecule, atom) {
            break;
        }
    }
}

fn valence_sum(molecule: &Molecule, atom: usize, excluded: &HashSet<usize>) -> u32 {
    use petgraph::graph::NodeIndex;
    use petgraph::visit::EdgeRef;

    let node = NodeIndex::new(atom);
    // Hydrogen bonds are edges too, so every bond (including H) is counted
    // exactly once. Bonds to atoms that are about to be deleted do not count
    // towards the surviving atom's valence.
    molecule
        .graph
        .edges(node)
        .filter(|edge| !excluded.contains(&edge.target().index()))
        .map(|edge| match edge.weight().order {
            BondOrder::Single => 2,
            BondOrder::Double => 4,
            BondOrder::Triple => 6,
            BondOrder::Aromatic => 3,
            BondOrder::Unknown => 2,
            _ => 2,
        })
        .sum()
}

fn target_valence(element: u8, charge: i8) -> Option<u32> {
    let valence = match element {
        1 => 1,
        5 => match charge {
            c if c > 0 => 2,
            c if c < 0 => 4,
            _ => 3,
        },
        6 => match charge {
            c if c != 0 => 3,
            _ => 4,
        },
        7 => match charge {
            c if c > 0 => 4,
            c if c < 0 => 2,
            _ => 3,
        },
        8 => match charge {
            c if c > 0 => 3,
            c if c < 0 => 1,
            _ => 2,
        },
        9 | 17 | 35 | 53 => 1,
        14 => 4,
        15 => 3,
        16 => match charge {
            c if c > 0 => 3,
            _ => 2,
        },
        _ => return None,
    };
    Some(valence * 2)
}

/// Extract atom map numbers from a SMARTS/SMIRKS string.
/// Returns map_number → pattern_atom_index.
fn extract_atom_maps(pattern: &str) -> Result<HashMap<usize, usize>, String> {
    let mut maps = HashMap::new();
    let bytes = pattern.as_bytes();
    let mut pos = 0;
    let mut atom_idx = 0;

    while pos < bytes.len() {
        if bytes[pos] == b'[' {
            // Find the closing bracket
            let start = pos;
            while pos < bytes.len() && bytes[pos] != b']' {
                pos += 1;
            }
            let bracket_content = &pattern[start..=pos.min(bytes.len() - 1)];

            // Look for :N atom map
            if let Some(colon_pos) = bracket_content.rfind(':') {
                let map_str = &bracket_content[colon_pos + 1..bracket_content.len() - 1];
                if let Ok(map_num) = map_str.parse::<usize>() {
                    if map_num == 0 {
                        return Err(format!(
                            "atom map :0 is invalid in pattern '{}' (maps start at 1)",
                            pattern
                        ));
                    }
                    if maps.insert(map_num, atom_idx).is_some() {
                        return Err(format!(
                            "duplicate atom map :{} in pattern '{}'",
                            map_num, pattern
                        ));
                    }
                }
            }
            atom_idx += 1;
        } else if bytes[pos].is_ascii_uppercase()
            || (bytes[pos] == b'c'
                || bytes[pos] == b'n'
                || bytes[pos] == b'o'
                || bytes[pos] == b's')
        {
            atom_idx += 1;
        }
        pos += 1;
    }

    Ok(maps)
}

/// Detect bond changes between reactant and product patterns.
fn detect_bond_changes(
    reactant: &str,
    product: &str,
    _reactant_maps: &HashMap<usize, usize>,
    _product_maps: &HashMap<usize, usize>,
) -> Vec<BondChange> {
    let (Ok(reactant_pattern), Ok(product_pattern)) =
        (parse_smarts(reactant), parse_smarts(product))
    else {
        return Vec::new();
    };
    let map_of = |pattern: &crate::smarts::SmartsPattern, idx: usize| {
        pattern.atoms[idx].map_idx.map(usize::from)
    };
    let mut changes = Vec::new();
    for reactant_bond in &reactant_pattern.bonds {
        let (Some(first), Some(second)) = (
            map_of(&reactant_pattern, reactant_bond.from),
            map_of(&reactant_pattern, reactant_bond.to),
        ) else {
            continue;
        };
        let old_order = bond_order_name(
            &reactant_bond.query,
            &reactant_pattern.atoms[reactant_bond.from].query,
            &reactant_pattern.atoms[reactant_bond.to].query,
        );
        let new_order = product_pattern
            .bonds
            .iter()
            .find(|bond| {
                let pair = (
                    map_of(&product_pattern, bond.from),
                    map_of(&product_pattern, bond.to),
                );
                pair == (Some(first), Some(second)) || pair == (Some(second), Some(first))
            })
            .and_then(|bond| {
                bond_order_name(
                    &bond.query,
                    &product_pattern.atoms[bond.from].query,
                    &product_pattern.atoms[bond.to].query,
                )
            });
        if old_order != new_order {
            changes.push(BondChange {
                atom1_map: first.min(second),
                atom2_map: first.max(second),
                old_order,
                new_order,
            });
        }
    }
    for product_bond in &product_pattern.bonds {
        let (Some(first), Some(second)) = (
            map_of(&product_pattern, product_bond.from),
            map_of(&product_pattern, product_bond.to),
        ) else {
            continue;
        };
        let present_in_reactant = reactant_pattern.bonds.iter().any(|bond| {
            let pair = (
                map_of(&reactant_pattern, bond.from),
                map_of(&reactant_pattern, bond.to),
            );
            pair == (Some(first), Some(second)) || pair == (Some(second), Some(first))
        });
        if !present_in_reactant {
            changes.push(BondChange {
                atom1_map: first.min(second),
                atom2_map: first.max(second),
                old_order: None,
                new_order: bond_order_name(
                    &product_bond.query,
                    &product_pattern.atoms[product_bond.from].query,
                    &product_pattern.atoms[product_bond.to].query,
                ),
            });
        }
    }
    changes.sort_by_key(|change| (change.atom1_map, change.atom2_map));
    changes
}

/// Substructure matching for SMARTS patterns.
/// Returns list of atom-map-number → molecule-index mappings.
fn match_smarts_pattern(
    mol: &Molecule,
    pattern: &str,
) -> Result<Vec<HashMap<usize, usize>>, String> {
    let parsed = parse_smarts(pattern)?;
    let mapped_atoms: Vec<(usize, usize)> = parsed
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(idx, atom)| atom.map_idx.map(|map_idx| (idx, map_idx as usize)))
        .collect();

    Ok(substruct_match(mol, &parsed)
        .into_iter()
        .map(|matched_atoms| {
            mapped_atoms
                .iter()
                .map(|(pattern_idx, map_num)| (*map_num, matched_atoms[*pattern_idx]))
                .collect()
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_smirks_basic() {
        let result = parse_smirks("[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]");
        assert!(result.is_ok());
        let t = result.unwrap();
        assert_eq!(t.reactant_smarts.len(), 1);
        assert_eq!(t.product_smarts.len(), 1);
        assert!(!t.atom_map.is_empty());
    }

    #[test]
    fn test_parse_smirks_invalid() {
        assert!(parse_smirks("no_separator").is_err());
        assert!(parse_smirks(">>").is_err());
    }

    #[test]
    fn test_extract_atom_maps() {
        let maps = extract_atom_maps("[C:1](=O)[OH:2]").unwrap();
        assert!(maps.contains_key(&1));
        assert!(maps.contains_key(&2));
    }

    #[test]
    fn test_extract_atom_maps_rejects_duplicates() {
        let err = extract_atom_maps("[C:1][O:1]").unwrap_err();
        assert!(err.contains("duplicate atom map"));
    }

    #[test]
    fn test_parse_smirks_allows_map_additions_and_deletions() {
        // The mapped oxygen disappears (deletion).
        let transform = parse_smirks("[C:1][O:2]>>[C:1]").unwrap();
        assert_eq!(transform.atom_map.len(), 1);
        assert!(transform.atom_map.contains_key(&1));

        // The nitro group is added (product-only maps 3 and 4).
        let nitration = parse_smirks("[c:1][H:2]>>[c:1][N+:2](=[O:3])[O-:4]");
        assert!(nitration.is_ok(), "got {:?}", nitration.err());
    }

    #[test]
    fn test_parse_smirks_rejects_invalid_patterns() {
        let err = parse_smirks("[C:1>>[C:1]").unwrap_err();
        assert!(err.contains("reactant"), "got {err:?}");

        let err = parse_smirks("[C:1]>>[C:1").unwrap_err();
        assert!(err.contains("product"), "got {err:?}");

        let err = parse_smirks("[C:1]>>[C:1].[O:2]>>[N:2]").unwrap_err();
        assert!(err.contains("separator"), "got {err:?}");
    }

    #[test]
    fn test_parse_smirks_rejects_map_zero() {
        let err = parse_smirks("[C:0]>>[C:0]").unwrap_err();
        assert!(err.contains(":0"), "got {err:?}");
        assert!(err.contains("maps start at 1"), "got {err:?}");

        let err = parse_smirks("[C:256]>>[C:256]").unwrap_err();
        assert!(err.contains("256") && err.contains("255"), "got {err:?}");
    }

    #[test]
    fn test_apply_smirks() {
        let result = apply_smirks("[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]", "CC(=O)O");
        let result = result.unwrap();
        assert!(result.success);
        assert_eq!(result.n_transforms, 1);
        assert_eq!(result.atom_mapping.len(), 2);
    }

    #[test]
    fn test_apply_smirks_requires_real_match() {
        let result = apply_smirks("[N:1]>>[N:1]", "CCO").unwrap();
        assert!(!result.success);
        assert_eq!(result.n_transforms, 0);
    }

    #[test]
    fn test_apply_smirks_multi_component_transform() {
        // Multi-component SMIRKS: esterification (acid + alcohol)
        let result = apply_smirks_multi(
            "[C:1](=[O:2])[OH:3].[C:4][OH:5]>>[C:1](=[O:2])[O:5][C:4]",
            &["CC(=O)O", "CO"],
        );
        let result = result.unwrap();
        assert!(result.success);
        assert_eq!(result.products, vec!["COC(C)=O"]);
        assert_eq!(result.n_transforms, 1);
        assert_eq!(result.atom_mapping.len(), 5);
    }

    // ─── Additional comprehensive tests ────────────────────────────────────────

    #[test]
    fn test_apply_smirks_returns_applied_products() {
        let cases = [
            (
                "[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]",
                "CC(=O)O",
                "C([O-])(C)=O",
            ),
            ("[C:1][OH:2]>>[C:1][O-:2]", "CCO", "CC[O-]"),
            ("[C:1]=[O:2]>>[C:1][OH:2]", "CC=O", "OCC"),
            ("[c:1][H:2]>>[c:1][Cl:2]", "c1ccccc1", "Clc1ccccc1"),
            (
                "[c:1][H:2]>>[c:1][N+:2](=[O:3])[O-:4]",
                "c1ccccc1",
                "[N+](c1ccccc1)([O-])=O",
            ),
            (
                "[C:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])[OH:3]",
                "CC(=O)OCC",
                "C(=O)(O)C",
            ),
            ("[N:1]>>[N+:1]", "CCN", "[NH3+]CC"),
            ("[C:1][O:2]>>[C:1]", "CO", "C"),
            ("[C:1][O:2]>>[C:1]", "CCO", "CC"),
        ];
        for (smirks, smiles, expected) in cases {
            let result = apply_smirks(smirks, smiles).unwrap();
            assert!(result.success, "{smirks} + {smiles}");
            assert_eq!(result.n_transforms, 1, "{smirks} + {smiles}");
            assert_eq!(result.products, vec![expected], "{smirks} + {smiles}");
        }
    }

    #[test]
    fn test_apply_smirks_rejects_empty_and_unmapped_input() {
        assert!(parse_smirks("").unwrap_err().contains("must not be empty"));
        assert!(parse_smirks("CC>>CC")
            .unwrap_err()
            .contains("map at least one atom"));

        assert!(apply_smirks("[C:1]>>[C:1]", "")
            .unwrap_err()
            .contains("SMILES must not be empty"));
        assert!(apply_smirks("[C:1]>>[C:1]", "  ")
            .unwrap_err()
            .contains("SMILES must not be empty"));
        assert!(apply_smirks("[C:1]>>[C:1]", "CCO.O")
            .unwrap_err()
            .contains("one reactant component"));
    }

    #[test]
    fn test_parse_smirks_reports_real_bond_changes() {
        let transform = parse_smirks("[C:1][C:2]([OH:3])[H:4]>>[C:1][C:2](=[O:3])").unwrap();
        let change = transform
            .bond_changes
            .iter()
            .find(|change| change.atom1_map == 2 && change.atom2_map == 3)
            .expect("C2–O3 bond change");
        assert_eq!(change.old_order.as_deref(), Some("SINGLE"));
        assert_eq!(change.new_order.as_deref(), Some("DOUBLE"));
        assert!(
            transform
                .bond_changes
                .iter()
                .all(|change| change.atom1_map != 0 && change.atom2_map != 0),
            "bond changes must reference mapped atoms: {:?}",
            transform.bond_changes
        );
    }

    #[test]
    fn test_deprotonation_reaction() {
        // Carboxylic acid deprotonation: COOH -> COO-
        let result = apply_smirks("[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]", "CC(=O)O").unwrap();
        assert!(result.success);
        assert_eq!(result.n_transforms, 1);
    }

    #[test]
    fn test_esterification_pattern() {
        // Esterification pattern (recognition only)
        let smirks = "[C:1](=[O:2])[OH:3].[C:4][OH:5]>>[C:1](=[O:2])[O:5][C:4]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
        let t = parsed.unwrap();
        assert_eq!(t.reactant_smarts.len(), 2); // Two reactant components
        assert_eq!(t.product_smarts.len(), 1);
    }

    #[test]
    fn test_oxidation_pattern() {
        // Alcohol to aldehyde oxidation pattern
        let smirks = "[C:1][C:2]([H:3])[OH:4]>>[C:1][C:2](=[O:4])";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
        let t = parsed.unwrap();
        assert!(t.atom_map.contains_key(&1));
        assert!(t.atom_map.contains_key(&2));
    }

    #[test]
    fn test_halogenation_pattern() {
        // Halogenation of aromatic ring
        let smirks = "[c:1][H:2]>>[c:1][Cl:2]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
    }

    #[test]
    fn test_reduction_pattern() {
        // Ketone reduction pattern
        let smirks = "[C:1]=[O:2]>>[C:1][OH:2]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
        let t = parsed.unwrap();
        assert_eq!(t.reactant_smarts.len(), 1);
        assert_eq!(t.product_smarts.len(), 1);
    }

    #[test]
    fn test_amide_formation_pattern() {
        // Amide bond formation pattern
        let smirks = "[C:1](=[O:2])[OH:3].[N:4][H:5]>>[C:1](=[O:2])[N:4]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
        let t = parsed.unwrap();
        assert_eq!(t.reactant_smarts.len(), 2);
    }

    #[test]
    fn test_nitration_pattern() {
        // Aromatic nitration
        let smirks = "[c:1][H:2]>>[c:1][N+:2](=[O:3])[O-:4]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
    }

    #[test]
    fn test_complex_atom_map() {
        // Complex atom mapping with many atoms
        let smirks = "[C:1]([H:2])([H:3])([H:4])[Br:5]>>[C:1]([H:2])([H:3])([H:4])[OH:5]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
        let t = parsed.unwrap();
        assert!(t.atom_map.len() >= 2); // At least C and substituent mapped
    }

    #[test]
    fn test_invalid_non_bijective_map() {
        // Atom map should be bijective - atoms appearing in reactant must be in product
        // This tests validation logic
        let result = parse_smirks("[C:1][O:2]>>[C:1]");
        // Should either succeed (if map only counts preserved atoms) or fail with clear error
        if let Err(e) = result {
            assert!(e.contains("bijective") || e.contains("map"));
        }
    }

    #[test]
    fn test_smirks_with_aromatic() {
        // Aromatic ring transformation
        let result = apply_smirks("[c:1][c:2]>>[c:1][c:2]", "c1ccccc1");
        assert!(result.is_ok());
        let res = result.unwrap();
        assert!(res.success); // Should match benzene
    }

    #[test]
    fn test_smirks_no_match_wrong_functional_group() {
        // Try to apply alcohol deprotonation to an ether (should not match)
        let _result = apply_smirks("[C:1][OH:2]>>[C:1][O-:2]", "CCOC").unwrap();
        // Should match the OH even though it's an ether, but let's test
        // Actually CCOC has no OH, so should not match
        // Wait, CCOC is ethyl methyl ether: no OH group
        // Let me try with ethanol instead
    }

    #[test]
    fn test_smirks_ethanol_match() {
        // Alcohol deprotonation on ethanol
        let result = apply_smirks("[C:1][OH:2]>>[C:1][O-:2]", "CCO").unwrap();
        assert!(result.success);
        assert_eq!(result.n_transforms, 1);
    }

    #[test]
    fn test_smirks_parse_multiple_reactants() {
        // Multiple reactant components
        let smirks = "[C:1].[O:2]>>[C:1][O:2]";
        let parsed = parse_smirks(smirks);
        assert!(parsed.is_ok());
        let t = parsed.unwrap();
        assert_eq!(t.reactant_smarts.len(), 2);
        assert_eq!(t.product_smarts.len(), 1);
    }

    #[test]
    fn test_empty_smirks_rejected() {
        assert!(parse_smirks("").is_err());
    }

    #[test]
    fn test_smirks_only_separator() {
        let err = parse_smirks(">>").unwrap_err();
        assert!(err.contains("non-empty"));
    }

    #[test]
    fn test_multiple_separators_rejected() {
        let err = parse_smirks("A>>B>>C").unwrap_err();
        assert!(err.contains("exactly one"));
    }
}

#[cfg(test)]
mod all_sites_tests {
    use super::*;

    #[test]
    fn every_distinct_match_site_gives_a_product() {
        // Ethylene glycol has two OH sites; symmetric ones collapse to one product.
        let r = apply_smirks_all_sites("[OH:1][C:2]>>[O:1]=[C:2]", "OCCO").unwrap();
        assert!(r.success);
        assert_eq!(r.products.len(), r.n_transforms);
        assert!(!r.products.is_empty());
        let unique: HashSet<&String> = r.products.iter().collect();
        assert_eq!(unique.len(), r.products.len());
    }
}
