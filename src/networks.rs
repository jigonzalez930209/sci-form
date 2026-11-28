//! Rule-based reaction-network discovery and kMC integration.
//!
//! The discovery engine applies user-supplied rules to a set of canonical
//! SMILES, deduplicates species and records elementary edges. It is deliberately
//! rule-based: a rule owns the chemistry, while the engine handles graph
//! closure, canonicalisation, depth limits and conversion to the existing
//! Gillespie kMC solver.
//!
//! # Units
//!
//! Barriers are in eV, prefactors in s⁻¹ and counts are integer populations.
//! The kMC time is in seconds.

use std::collections::{HashMap, HashSet};

use serde::{Deserialize, Serialize};

use crate::error::SciFormError;
use crate::graph::BondOrder;
use crate::graph::Molecule;
use crate::kinetics::{ElementaryStep, ThermodynamicState};
use crate::kmc::{KmcConfig, KmcSpecies, KmcStep};
use crate::smarts::{parse_smarts, AtomQuery, BondQuery};

/// A discovery rule.
pub trait ReactionRule {
    /// Stable rule name.
    fn name(&self) -> &str;
    /// Number of reactant species consumed by the rule.
    fn reactant_count(&self) -> usize;
    /// Activation barrier in eV.
    fn barrier_ev(&self) -> f64;
    /// Optional prefactor in s⁻¹.
    fn prefactor_s_inv(&self) -> Option<f64>;

    /// Apply the rule to canonical reactant SMILES. Returns one or more
    /// canonical product sets.
    fn apply(&self, reactants: &[&str]) -> Vec<Vec<String>>;

    /// Validate the common rule invariants before discovery.
    ///
    /// Deserialised rules bypass constructors, so discovery re-checks the
    /// name, unimolecular/bimolecular arity, barrier and prefactor instead of
    /// silently producing no edges or a negative barrier.
    fn validate(&self) -> Result<(), SciFormError> {
        if self.name().trim().is_empty() {
            return Err(SciFormError::validation("rule name must not be empty"));
        }
        let arity = self.reactant_count();
        if arity == 0 || arity > 2 {
            return Err(SciFormError::validation(
                "a rule must consume one or two reactants",
            ));
        }
        if !self.barrier_ev().is_finite() || self.barrier_ev() < 0.0 {
            return Err(SciFormError::validation(
                "barrier_ev must be finite and >= 0",
            ));
        }
        if let Some(prefactor) = self.prefactor_s_inv() {
            if !prefactor.is_finite() || prefactor <= 0.0 {
                return Err(SciFormError::validation(
                    "prefactor_s_inv must be finite and > 0",
                ));
            }
        }
        Ok(())
    }
}

/// A rule with explicit reactant and product templates.
///
/// This is the simplest useful rule: if the canonical reactant set matches,
/// return the canonical product set. It is intentionally explicit so a caller
/// can encode a known mechanism or a curated SMARTS-to-product mapping.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TemplateRule {
    /// Rule name.
    pub name: String,
    /// Reactant canonical SMILES.
    pub reactants: Vec<String>,
    /// Product canonical SMILES.
    pub products: Vec<String>,
    /// Activation barrier in eV.
    pub barrier_ev: f64,
    /// Optional prefactor in s⁻¹.
    pub prefactor_s_inv: Option<f64>,
}

impl TemplateRule {
    /// Build and canonicalize a template rule.
    pub fn new(
        name: &str,
        reactants: &[&str],
        products: &[&str],
        barrier_ev: f64,
        prefactor_s_inv: Option<f64>,
    ) -> Result<Self, SciFormError> {
        if name.trim().is_empty() {
            return Err(SciFormError::validation("rule name must not be empty"));
        }
        if reactants.is_empty() || products.is_empty() {
            return Err(SciFormError::validation(
                "a rule needs at least one reactant and one product",
            ));
        }
        if !barrier_ev.is_finite() || barrier_ev < 0.0 {
            return Err(SciFormError::validation(
                "barrier_ev must be finite and >= 0",
            ));
        }
        if let Some(prefactor) = prefactor_s_inv {
            if !prefactor.is_finite() || prefactor <= 0.0 {
                return Err(SciFormError::validation(
                    "prefactor_s_inv must be finite and > 0",
                ));
            }
        }
        let reactants = reactants
            .iter()
            .map(|smiles| canonical(smiles))
            .collect::<Result<Vec<_>, _>>()?;
        let products = products
            .iter()
            .map(|smiles| canonical(smiles))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            name: name.to_string(),
            reactants,
            products,
            barrier_ev,
            prefactor_s_inv,
        })
    }
}

impl ReactionRule for TemplateRule {
    fn validate(&self) -> Result<(), SciFormError> {
        if self.products.is_empty() {
            return Err(SciFormError::validation(
                "a rule needs at least one product",
            ));
        }
        if self.reactants.is_empty() || self.reactants.len() > 2 {
            return Err(SciFormError::validation(
                "a rule must consume one or two reactants",
            ));
        }
        if self.name.trim().is_empty() {
            return Err(SciFormError::validation("rule name must not be empty"));
        }
        if !self.barrier_ev.is_finite() || self.barrier_ev < 0.0 {
            return Err(SciFormError::validation(
                "barrier_ev must be finite and >= 0",
            ));
        }
        if let Some(prefactor) = self.prefactor_s_inv {
            if !prefactor.is_finite() || prefactor <= 0.0 {
                return Err(SciFormError::validation(
                    "prefactor_s_inv must be finite and > 0",
                ));
            }
        }
        Ok(())
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn reactant_count(&self) -> usize {
        self.reactants.len()
    }

    fn barrier_ev(&self) -> f64 {
        self.barrier_ev
    }

    fn prefactor_s_inv(&self) -> Option<f64> {
        self.prefactor_s_inv
    }

    fn apply(&self, reactants: &[&str]) -> Vec<Vec<String>> {
        if reactants.len() != self.reactants.len() {
            return Vec::new();
        }
        let mut expected = self.reactants.clone();
        let mut actual: Vec<String> = reactants.iter().map(|value| value.to_string()).collect();
        expected.sort();
        actual.sort();
        if expected == actual {
            vec![self.products.clone()]
        } else {
            Vec::new()
        }
    }
}

/// A SMARTS/SMIRKS rule that applies atom-charge and bond-order changes.
///
/// The adapter uses the existing SMIRKS matcher to locate the mapped atoms,
/// copies the reactant graph, applies the product atom charges and mapped
/// bond orders, and canonicalises the result. It supports one-component
/// transforms with mapped atoms; atom creation/removal and multi-component
/// products are explicitly unsupported.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SmirksRule {
    /// Rule name.
    pub name: String,
    /// SMIRKS transform.
    pub smirks: String,
    /// Activation barrier in eV.
    pub barrier_ev: f64,
    /// Optional prefactor in s⁻¹.
    pub prefactor_s_inv: Option<f64>,
}

impl SmirksRule {
    /// Create a SMIRKS rule.
    pub fn new(
        name: &str,
        smirks: &str,
        barrier_ev: f64,
        prefactor_s_inv: Option<f64>,
    ) -> Result<Self, SciFormError> {
        if name.trim().is_empty() || smirks.trim().is_empty() {
            return Err(SciFormError::validation(
                "SMIRKS rule name and transform must not be empty",
            ));
        }
        crate::smirks::parse_smirks(smirks).map_err(SciFormError::from)?;
        if !barrier_ev.is_finite() || barrier_ev < 0.0 {
            return Err(SciFormError::validation(
                "barrier_ev must be finite and >= 0",
            ));
        }
        if let Some(prefactor) = prefactor_s_inv {
            if !prefactor.is_finite() || prefactor <= 0.0 {
                return Err(SciFormError::validation(
                    "prefactor_s_inv must be finite and > 0",
                ));
            }
        }
        Ok(Self {
            name: name.to_string(),
            smirks: smirks.to_string(),
            barrier_ev,
            prefactor_s_inv,
        })
    }
}

impl ReactionRule for SmirksRule {
    fn validate(&self) -> Result<(), SciFormError> {
        if self.smirks.trim().is_empty() {
            return Err(SciFormError::validation(
                "SMIRKS transform must not be empty",
            ));
        }
        crate::smirks::parse_smirks(&self.smirks).map_err(SciFormError::from)?;
        if self.name.trim().is_empty() {
            return Err(SciFormError::validation("rule name must not be empty"));
        }
        if !self.barrier_ev.is_finite() || self.barrier_ev < 0.0 {
            return Err(SciFormError::validation(
                "barrier_ev must be finite and >= 0",
            ));
        }
        if let Some(prefactor) = self.prefactor_s_inv {
            if !prefactor.is_finite() || prefactor <= 0.0 {
                return Err(SciFormError::validation(
                    "prefactor_s_inv must be finite and > 0",
                ));
            }
        }
        Ok(())
    }

    fn name(&self) -> &str {
        &self.name
    }

    fn reactant_count(&self) -> usize {
        1
    }

    fn barrier_ev(&self) -> f64 {
        self.barrier_ev
    }

    fn prefactor_s_inv(&self) -> Option<f64> {
        self.prefactor_s_inv
    }

    fn apply(&self, reactants: &[&str]) -> Vec<Vec<String>> {
        if reactants.len() != 1 {
            return Vec::new();
        }
        let Ok(transform) = crate::smirks::parse_smirks(&self.smirks) else {
            return Vec::new();
        };
        if transform.reactant_smarts.len() != 1 || transform.product_smarts.len() != 1 {
            return Vec::new();
        }
        let Ok(result) = crate::smirks::apply_smirks(&self.smirks, reactants[0]) else {
            return Vec::new();
        };
        if !result.success || result.products.is_empty() {
            return Vec::new();
        }
        let Ok(product_pattern) = parse_smarts(&transform.product_smarts[0]) else {
            return Vec::new();
        };
        let Ok(mut molecule) = Molecule::from_smiles(reactants[0]) else {
            return Vec::new();
        };
        let mut pattern_to_molecule = HashMap::new();
        let mut hydrogens_to_remove = Vec::new();
        for (pattern_index, atom) in product_pattern.atoms.iter().enumerate() {
            if let Some(map_index) = atom.map_idx {
                if let Some(&molecule_index) = result.atom_mapping.get(&(map_index as usize)) {
                    pattern_to_molecule.insert(pattern_index, molecule_index);
                    if let Some(charge) = formal_charge(&atom.query) {
                        let node = petgraph::graph::NodeIndex::new(molecule_index);
                        molecule.graph[node].formal_charge = charge;
                        molecule.graph[node].charge = charge as f32;
                    }
                    if let Some(hydrogens) = total_hydrogens(&atom.query) {
                        let node = petgraph::graph::NodeIndex::new(molecule_index);
                        molecule.graph[node].explicit_h = hydrogens;
                        molecule.graph[node].no_implicit_h = true;
                    } else if let Some(charge) = formal_charge(&atom.query) {
                        if charge < 0 {
                            let node = petgraph::graph::NodeIndex::new(molecule_index);
                            molecule.graph[node].explicit_h = 0;
                            molecule.graph[node].no_implicit_h = true;
                            if let Some(hydrogen) = molecule
                                .graph
                                .neighbors(node)
                                .find(|neighbor| molecule.graph[*neighbor].element == 1)
                            {
                                hydrogens_to_remove.push(hydrogen);
                            }
                        }
                    }
                }
            }
        }
        for bond in &product_pattern.bonds {
            let (Some(&from), Some(&to)) = (
                pattern_to_molecule.get(&bond.from),
                pattern_to_molecule.get(&bond.to),
            ) else {
                continue;
            };
            let Some(order) = bond_order(&bond.query) else {
                continue;
            };
            let from_node = petgraph::graph::NodeIndex::new(from);
            let to_node = petgraph::graph::NodeIndex::new(to);
            if let Some(edge) = molecule.graph.find_edge(from_node, to_node) {
                molecule.graph[edge].order = order;
            } else {
                molecule.graph.add_edge(
                    from_node,
                    to_node,
                    crate::graph::Bond {
                        order,
                        stereo: crate::graph::BondStereo::None,
                    },
                );
            }
        }
        hydrogens_to_remove.sort();
        hydrogens_to_remove.dedup();
        for hydrogen in hydrogens_to_remove.into_iter().rev() {
            molecule.graph.remove_node(hydrogen);
        }
        vec![vec![crate::canonical_smiles::to_canonical_smiles(
            &molecule,
        )]]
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
        _ => None,
    }
}

/// One discovered species.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NetworkSpecies {
    /// Stable 0-based index.
    pub index: usize,
    /// Canonical SMILES.
    pub smiles: String,
}

/// One directed elementary edge.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NetworkEdge {
    /// Reactant species indices.
    pub reactants: Vec<usize>,
    /// Product species indices.
    pub products: Vec<usize>,
    /// Rule that generated the edge.
    pub rule: String,
    /// Activation barrier in eV.
    pub barrier_ev: f64,
    /// Optional prefactor in s⁻¹.
    pub prefactor_s_inv: Option<f64>,
}

/// Rule-based reaction network.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ReactionNetwork {
    /// Discovered species.
    pub species: Vec<NetworkSpecies>,
    /// Directed elementary edges.
    pub edges: Vec<NetworkEdge>,
    /// Discovery notes and skipped products.
    pub notes: Vec<String>,
}

/// Result of a GSM barrier refinement.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BarrierRefinementResult {
    /// Refined activation barrier in eV.
    pub barrier_ev: f64,
    /// Refined activation barrier in kcal/mol.
    pub barrier_kcal_mol: f64,
    /// Transition-state energy in kcal/mol.
    pub ts_energy_kcal_mol: f64,
    /// Number of path nodes.
    pub n_nodes: usize,
    /// Energy evaluations.
    pub energy_evaluations: usize,
}

/// Refine a barrier with the existing Growing String Method backend.
///
/// This requires a molecule with the same atom count in the reactant and
/// product geometries and a backend supported by `neb_backend_energy_kcal`
/// (`uff`, `mmff94`, `pm3`, `xtb`, `gfn1`, `gfn2`, `hf3c`). The returned
/// barrier is `E(TS) − E(reactant)` converted from kcal/mol to eV.
pub fn refine_barrier_with_gsm(
    smiles: &str,
    reactant_coords: &[f64],
    product_coords: &[f64],
    method: &str,
    config: &crate::gsm::GsmConfig,
) -> Result<BarrierRefinementResult, SciFormError> {
    config.validate().map_err(SciFormError::validation)?;
    crate::dynamics::NebBackend::from_method(method).map_err(SciFormError::validation)?;
    if smiles.trim().is_empty() {
        return Err(SciFormError::parse(
            "empty SMILES: at least one atom is required",
        ));
    }
    let mol = crate::graph::Molecule::from_smiles(smiles)?;
    let elements: Vec<u8> = mol.graph.node_weights().map(|atom| atom.element).collect();
    crate::validation::validate_flat_geometry(&elements, reactant_coords)?;
    crate::validation::validate_flat_geometry(&elements, product_coords)?;

    let first_error = std::cell::RefCell::new(None::<SciFormError>);
    let energy_fn = |coords: &[f64]| -> f64 {
        match crate::neb_backend_energy_kcal(method, smiles, coords) {
            Ok(energy) => energy,
            Err(error) => {
                let mut slot = first_error.borrow_mut();
                if slot.is_none() {
                    *slot = Some(error);
                }
                f64::INFINITY
            }
        }
    };
    let result =
        crate::gsm::find_transition_state(reactant_coords, product_coords, &energy_fn, config);
    if let Some(error) = first_error.into_inner() {
        return Err(error);
    }
    if !result.activation_energy.is_finite() || result.activation_energy.abs() > 1.0e12 {
        return Err(SciFormError::numerical(
            "GSM barrier refinement produced a non-finite or non-physical activation energy",
        ));
    }
    if !result.ts_energy.is_finite() {
        return Err(SciFormError::numerical(
            "GSM barrier refinement produced a non-finite transition-state energy",
        ));
    }
    Ok(BarrierRefinementResult {
        barrier_ev: result.activation_energy / 23.060_548_867,
        barrier_kcal_mol: result.activation_energy,
        ts_energy_kcal_mol: result.ts_energy,
        n_nodes: result.n_nodes,
        energy_evaluations: result.energy_evaluations,
    })
}

/// Discovery configuration.
pub struct NetworkDiscoveryConfig {
    /// Initial species SMILES.
    pub initial_species: Vec<String>,
    /// Rules to apply.
    pub rules: Vec<Box<dyn ReactionRule>>,
    /// Maximum BFS depth.
    pub max_depth: usize,
    /// Maximum number of species.
    pub max_species: usize,
}

/// Serialisable discovery configuration using template rules.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TemplateNetworkConfig {
    /// Initial species SMILES.
    pub initial_species: Vec<String>,
    /// Explicit template rules.
    pub rules: Vec<TemplateRule>,
    /// Maximum BFS depth.
    pub max_depth: usize,
    /// Maximum number of species.
    pub max_species: usize,
}

impl TemplateNetworkConfig {
    /// Discover the network from the serialisable template rules.
    ///
    /// Deserialized rules are canonicalised before discovery, so a rule written
    /// as `OCC` matches the canonical `CCO` species and an invalid SMILES
    /// fragment is rejected instead of silently never matching.
    pub fn discover(&self) -> Result<ReactionNetwork, SciFormError> {
        let mut rules: Vec<Box<dyn ReactionRule>> = Vec::with_capacity(self.rules.len());
        for rule in &self.rules {
            let reactants = rule
                .reactants
                .iter()
                .map(|smiles| canonical(smiles))
                .collect::<Result<Vec<_>, _>>()?;
            let products = rule
                .products
                .iter()
                .map(|smiles| canonical(smiles))
                .collect::<Result<Vec<_>, _>>()?;
            rules.push(Box::new(TemplateRule {
                name: rule.name.clone(),
                reactants,
                products,
                barrier_ev: rule.barrier_ev,
                prefactor_s_inv: rule.prefactor_s_inv,
            }) as Box<dyn ReactionRule>);
        }
        discover_reaction_network(&NetworkDiscoveryConfig {
            initial_species: self.initial_species.clone(),
            rules,
            max_depth: self.max_depth,
            max_species: self.max_species,
        })
    }
}

/// Discover a reaction network by BFS over the supplied rules.
pub fn discover_reaction_network(
    config: &NetworkDiscoveryConfig,
) -> Result<ReactionNetwork, SciFormError> {
    if config.initial_species.is_empty() {
        return Err(SciFormError::validation(
            "at least one initial species is required",
        ));
    }
    if config.rules.is_empty() {
        return Err(SciFormError::validation("at least one rule is required"));
    }
    if config.max_depth == 0 || config.max_species == 0 {
        return Err(SciFormError::validation(
            "max_depth and max_species must be >= 1",
        ));
    }
    for rule in &config.rules {
        rule.validate()?;
    }

    let mut species: Vec<NetworkSpecies> = Vec::new();
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut edges: Vec<NetworkEdge> = Vec::new();
    let mut edge_keys: HashSet<(Vec<usize>, Vec<usize>, String)> = HashSet::new();
    let mut notes = Vec::new();

    for smiles in &config.initial_species {
        let canonical = canonical(smiles)?;
        if !index.contains_key(&canonical) {
            let id = species.len();
            index.insert(canonical.clone(), id);
            species.push(NetworkSpecies {
                index: id,
                smiles: canonical,
            });
        }
    }

    for _depth in 0..config.max_depth {
        let frontier = species.len();
        let mut new_species = false;
        for i in 0..frontier {
            for rule in &config.rules {
                if rule.reactant_count() == 1 {
                    let products = rule.apply(&[&species[i].smiles]);
                    for product_set in products {
                        new_species |= add_edge(
                            &product_set,
                            vec![i],
                            rule.as_ref(),
                            &mut species,
                            &mut index,
                            &mut edges,
                            &mut edge_keys,
                            &mut notes,
                            config.max_species,
                        )?;
                    }
                } else if rule.reactant_count() == 2 {
                    for j in i..frontier {
                        let products = rule.apply(&[&species[i].smiles, &species[j].smiles]);
                        for product_set in products {
                            new_species |= add_edge(
                                &product_set,
                                vec![i, j],
                                rule.as_ref(),
                                &mut species,
                                &mut index,
                                &mut edges,
                                &mut edge_keys,
                                &mut notes,
                                config.max_species,
                            )?;
                        }
                    }
                }
            }
        }
        if !new_species {
            break;
        }
    }

    Ok(ReactionNetwork {
        species,
        edges,
        notes,
    })
}

fn add_edge(
    products: &[String],
    reactants: Vec<usize>,
    rule: &dyn ReactionRule,
    species: &mut Vec<NetworkSpecies>,
    index: &mut HashMap<String, usize>,
    edges: &mut Vec<NetworkEdge>,
    edge_keys: &mut HashSet<(Vec<usize>, Vec<usize>, String)>,
    notes: &mut Vec<String>,
    max_species: usize,
) -> Result<bool, SciFormError> {
    let mut product_indices = Vec::with_capacity(products.len());
    let mut added = false;
    for product in products {
        let canonical = canonical(product)?;
        let id = if let Some(id) = index.get(&canonical) {
            *id
        } else if species.len() >= max_species {
            notes.push(format!(
                "species limit reached; skipped product {canonical}"
            ));
            continue;
        } else {
            let id = species.len();
            index.insert(canonical.clone(), id);
            species.push(NetworkSpecies {
                index: id,
                smiles: canonical,
            });
            added = true;
            id
        };
        product_indices.push(id);
    }
    if product_indices.is_empty() {
        return Ok(added);
    }
    let key = (
        reactants.clone(),
        product_indices.clone(),
        rule.name().to_string(),
    );
    if edge_keys.insert(key) {
        edges.push(NetworkEdge {
            reactants,
            products: product_indices,
            rule: rule.name().to_string(),
            barrier_ev: rule.barrier_ev(),
            prefactor_s_inv: rule.prefactor_s_inv(),
        });
    }
    Ok(added)
}

impl ReactionNetwork {
    /// Refine one edge barrier with GSM and update the edge in place.
    ///
    /// The caller supplies the same molecule SMILES and the reactant/product
    /// geometries; GSM is only valid for a fixed atom count.
    pub fn refine_edge_barrier_gsm(
        &mut self,
        edge_index: usize,
        smiles: &str,
        reactant_coords: &[f64],
        product_coords: &[f64],
        method: &str,
        config: &crate::gsm::GsmConfig,
    ) -> Result<BarrierRefinementResult, SciFormError> {
        if edge_index >= self.edges.len() {
            return Err(SciFormError::validation(format!(
                "edge index {edge_index} is out of range"
            )));
        }
        let result =
            refine_barrier_with_gsm(smiles, reactant_coords, product_coords, method, config)?;
        self.edges[edge_index].barrier_ev = result.barrier_ev;
        Ok(result)
    }

    /// Convert the network into the existing Gillespie kMC configuration.
    ///
    /// `initial_counts` must have one value per species. Every edge becomes an
    /// irreversible step with the rule's barrier and prefactor. The reaction
    /// free energy is set to zero because the discovery layer has no
    /// thermodynamic data.
    pub fn to_kmc_config(
        &self,
        initial_counts: &[u64],
        state: ThermodynamicState,
        max_events: usize,
        max_time_s: f64,
        seed: u64,
    ) -> Result<KmcConfig, SciFormError> {
        if initial_counts.len() != self.species.len() {
            return Err(SciFormError::validation(
                "initial_counts length must match the species count",
            ));
        }
        let species = self
            .species
            .iter()
            .zip(initial_counts)
            .map(|(species, &count)| KmcSpecies {
                id: species.smiles.clone(),
                initial_count: count,
            })
            .collect();
        let steps = self
            .edges
            .iter()
            .enumerate()
            .map(|(index, edge)| {
                let reactants = edge.reactants.iter().map(|&id| (id, 1)).collect::<Vec<_>>();
                let products = edge.products.iter().map(|&id| (id, 1)).collect::<Vec<_>>();
                KmcStep {
                    step: ElementaryStep {
                        step_id: format!("edge-{index}-{}", edge.rule),
                        activation_free_energy_ev: edge.barrier_ev,
                        reaction_free_energy_ev: 0.0,
                        prefactor_s_inv: edge.prefactor_s_inv,
                    },
                    reactants,
                    products,
                }
            })
            .collect();
        Ok(KmcConfig {
            species,
            steps,
            state,
            max_events,
            max_time_s,
            seed,
            frame_stride: 100,
        })
    }
}

fn canonical(smiles: &str) -> Result<String, SciFormError> {
    let molecule = Molecule::from_smiles(smiles)?;
    Ok(crate::canonical_smiles::to_canonical_smiles(&molecule))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kinetics::ThermodynamicState;
    use crate::kmc::run_kinetic_monte_carlo;

    fn linear_rules() -> Vec<Box<dyn ReactionRule>> {
        vec![
            Box::new(TemplateRule::new("C1", &["C"], &["CC"], 0.05, Some(1.0e12)).unwrap()),
            Box::new(TemplateRule::new("C2", &["CC"], &["CCC"], 0.05, Some(1.0e12)).unwrap()),
        ]
    }

    #[test]
    fn refine_barrier_validates_inputs_and_returns_finite() {
        let config = crate::gsm::GsmConfig {
            max_nodes: 3,
            max_iter: 2,
            step_size: 0.1,
            ..Default::default()
        };
        let reactant = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
        let product = [0.0, 0.0, 0.0, 1.2, 0.0, 0.0];
        let result = refine_barrier_with_gsm("[H][H]", &reactant, &product, "uff", &config)
            .expect("H2 UFF refinement should succeed");
        assert!(result.barrier_kcal_mol.is_finite());
        assert!(result.barrier_ev.is_finite());
        assert!(result.ts_energy_kcal_mol.is_finite());
        assert!(result.n_nodes >= 2);

        assert!(refine_barrier_with_gsm("", &reactant, &product, "uff", &config).is_err());
        assert!(
            refine_barrier_with_gsm("not_a_smiles", &reactant, &product, "uff", &config).is_err()
        );
        assert!(refine_barrier_with_gsm("[H][H]", &reactant, &product, "nope", &config).is_err());
        assert!(
            refine_barrier_with_gsm("[H][H]", &reactant[..5], &product, "uff", &config).is_err()
        );
        assert!(
            refine_barrier_with_gsm("[H][H]", &reactant, &product[..5], "uff", &config).is_err()
        );
        assert!(refine_barrier_with_gsm("[H][H]", &[], &[], "uff", &config).is_err());
        assert!(refine_barrier_with_gsm(
            "[H][H]",
            &[0.0, 0.0, 0.0, f64::NAN, 0.0, 0.0],
            &product,
            "uff",
            &config
        )
        .is_err());
        let bad_config = crate::gsm::GsmConfig {
            max_nodes: 2,
            ..config
        };
        assert!(
            refine_barrier_with_gsm("[H][H]", &reactant, &product, "uff", &bad_config).is_err()
        );
    }

    #[test]
    fn template_config_canonicalises_and_rejects_invalid_rule_smiles() {
        let config = TemplateNetworkConfig {
            initial_species: vec!["CCO".into()],
            rules: vec![TemplateRule {
                name: "iso".into(),
                reactants: vec!["OCC".into()],
                products: vec!["CC=O".into()],
                barrier_ev: 0.1,
                prefactor_s_inv: None,
            }],
            max_depth: 1,
            max_species: 5,
        };
        let network = config.discover().unwrap();
        assert!(network
            .species
            .iter()
            .any(|species| species.smiles == "OCC"));
        assert!(network.edges.iter().any(|edge| edge.barrier_ev == 0.1));

        for (reactant, product) in [("Q", "CC"), ("CCO", "Q")] {
            let broken = TemplateNetworkConfig {
                initial_species: vec!["CCO".into()],
                rules: vec![TemplateRule {
                    name: "bad".into(),
                    reactants: vec![reactant.into()],
                    products: vec![product.into()],
                    barrier_ev: 0.1,
                    prefactor_s_inv: None,
                }],
                max_depth: 1,
                max_species: 5,
            };
            assert!(broken.discover().is_err());
        }
    }

    #[test]
    fn discovers_a_linear_network() {
        let config = NetworkDiscoveryConfig {
            initial_species: vec!["C".into()],
            rules: linear_rules(),
            max_depth: 3,
            max_species: 10,
        };
        let network = discover_reaction_network(&config).unwrap();
        assert_eq!(network.species.len(), 3);
        assert_eq!(network.edges.len(), 2);
        assert!(network.edges.iter().all(|edge| edge.barrier_ev == 0.05));
    }

    #[test]
    fn canonicalisation_deduplicates_species() {
        let rule = TemplateRule::new("iso", &["CCO"], &["OCC"], 0.0, None).unwrap();
        assert_eq!(rule.reactants, rule.products);
    }

    #[test]
    fn network_converts_to_kmc_and_conserves_population() {
        let config = NetworkDiscoveryConfig {
            initial_species: vec!["C".into()],
            rules: linear_rules(),
            max_depth: 3,
            max_species: 10,
        };
        let network = discover_reaction_network(&config).unwrap();
        let kmc = network
            .to_kmc_config(
                &[100, 0, 0],
                ThermodynamicState {
                    temperature_k: 500.0,
                    pressure_bar: 1.0,
                },
                1_000,
                10.0,
                7,
            )
            .unwrap();
        let result = run_kinetic_monte_carlo(&kmc).unwrap();
        assert!(!result.events.is_empty());
        assert_eq!(result.final_counts.iter().sum::<u64>(), 100);
    }

    #[test]
    fn smirks_rule_applies_a_charge_change() {
        let rule =
            SmirksRule::new("deprotonate", "[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]", 0.1, None).unwrap();
        let products = rule.apply(&["CC(=O)O"]);
        assert_eq!(products.len(), 1);
        let product = &products[0][0];
        assert!(product.contains("[O-]"), "product = {product}");
    }

    #[test]
    fn smirks_rule_rejects_non_matching_species() {
        let rule =
            SmirksRule::new("deprotonate", "[C:1](=O)[OH:2]>>[C:1](=O)[O-:2]", 0.1, None).unwrap();
        assert!(rule.apply(&["CCO"]).is_empty());
    }

    #[test]
    fn gsm_refinement_rejects_mismatched_geometries() {
        let error = refine_barrier_with_gsm(
            "C",
            &[0.0, 0.0, 0.0],
            &[0.0, 0.0, 0.0, 1.0, 0.0, 0.0],
            "uff",
            &crate::gsm::GsmConfig::default(),
        )
        .unwrap_err();
        assert!(error.is_geometry());
    }

    #[test]
    fn invalid_rule_product_is_rejected() {
        assert!(TemplateRule::new("bad", &["C"], &["Q"], 0.0, None).is_err());
    }

    #[test]
    fn deserialized_template_rules_are_validated_before_discovery() {
        let negative_barrier = serde_json::json!({
            "initial_species": ["C"],
            "rules": [{
                "name": "C1",
                "reactants": ["C"],
                "products": ["CC"],
                "barrier_ev": -1.0
            }],
            "max_depth": 1,
            "max_species": 10
        });
        let config: TemplateNetworkConfig = serde_json::from_value(negative_barrier).unwrap();
        assert!(config.discover().is_err());

        let empty_products = serde_json::json!({
            "initial_species": ["C"],
            "rules": [{
                "name": "C1",
                "reactants": ["C"],
                "products": [],
                "barrier_ev": 0.1
            }],
            "max_depth": 1,
            "max_species": 10
        });
        let config: TemplateNetworkConfig = serde_json::from_value(empty_products).unwrap();
        assert!(config.discover().is_err());

        let empty_reactants = serde_json::json!({
            "initial_species": ["C"],
            "rules": [{
                "name": "C1",
                "reactants": [],
                "products": ["CC"],
                "barrier_ev": 0.1
            }],
            "max_depth": 1,
            "max_species": 10
        });
        let config: TemplateNetworkConfig = serde_json::from_value(empty_reactants).unwrap();
        assert!(config.discover().is_err());
    }
}
