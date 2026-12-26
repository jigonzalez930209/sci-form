//! HOSE (Hierarchically Ordered Spherical description of Environment) code generation.
//!
//! Generates unique environment descriptors for each atom by traversing
//! the molecular graph in concentric spheres (radius 0 to max_radius).
//! Includes a compile-time HOSE→chemical-shift lookup database for
//! ¹H and ¹³C prediction with fallback from higher to lower radius.

use crate::graph::{BondOrder, Molecule};
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A HOSE code descriptor for a specific atom.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HoseCode {
    /// Atom index in the molecule.
    pub atom_index: usize,
    /// Atomic number of the center atom.
    pub element: u8,
    /// HOSE string at each sphere radius (0..=max_radius).
    pub spheres: Vec<String>,
    /// Full concatenated HOSE code.
    pub full_code: String,
}

fn bond_symbol(order: BondOrder) -> &'static str {
    match order {
        BondOrder::Single => "",
        BondOrder::Double => "=",
        BondOrder::Triple => "#",
        BondOrder::Aromatic => "*",
        BondOrder::Unknown => "",
        _ => "",
    }
}

fn element_symbol(z: u8) -> &'static str {
    match z {
        1 => "H",
        2 => "He",
        3 => "Li",
        4 => "Be",
        5 => "B",
        6 => "C",
        7 => "N",
        8 => "O",
        9 => "F",
        11 => "Na",
        12 => "Mg",
        13 => "Al",
        14 => "Si",
        15 => "P",
        16 => "S",
        17 => "Cl",
        19 => "K",
        20 => "Ca",
        21 => "Sc",
        22 => "Ti",
        23 => "V",
        24 => "Cr",
        25 => "Mn",
        26 => "Fe",
        27 => "Co",
        28 => "Ni",
        29 => "Cu",
        30 => "Zn",
        31 => "Ga",
        32 => "Ge",
        33 => "As",
        34 => "Se",
        35 => "Br",
        37 => "Rb",
        38 => "Sr",
        40 => "Zr",
        41 => "Nb",
        42 => "Mo",
        44 => "Ru",
        45 => "Rh",
        46 => "Pd",
        47 => "Ag",
        48 => "Cd",
        49 => "In",
        50 => "Sn",
        51 => "Sb",
        52 => "Te",
        53 => "I",
        54 => "Xe",
        55 => "Cs",
        56 => "Ba",
        74 => "W",
        78 => "Pt",
        79 => "Au",
        80 => "Hg",
        81 => "Tl",
        82 => "Pb",
        83 => "Bi",
        _ => "X",
    }
}

/// Generate HOSE codes for all atoms in a molecule.
///
/// `mol`: parsed molecular graph
/// `max_radius`: maximum sphere radius (typically 3–5)
pub fn generate_hose_codes(mol: &Molecule, max_radius: usize) -> Vec<HoseCode> {
    let n = mol.graph.node_count();
    let mut codes = Vec::with_capacity(n);

    for atom_idx in 0..n {
        let center = NodeIndex::new(atom_idx);
        let center_element = mol.graph[center].element;
        let center_sym = element_symbol(center_element);

        let mut spheres = Vec::with_capacity(max_radius + 1);
        spheres.push(center_sym.to_string());

        // BFS by sphere depth
        let mut visited = vec![false; n];
        visited[atom_idx] = true;
        let mut current_frontier: Vec<(NodeIndex, BondOrder)> = Vec::new();

        // Initial frontier: direct neighbors
        for edge in mol.graph.edges(center) {
            let neighbor = if edge.source() == center {
                edge.target()
            } else {
                edge.source()
            };
            current_frontier.push((neighbor, edge.weight().order));
        }

        for _radius in 1..=max_radius {
            if current_frontier.is_empty() {
                spheres.push(String::new());
                continue;
            }

            // Sort frontier entries for deterministic output (preserving multiplicity)
            let mut sphere_parts: Vec<String> = Vec::new();
            let mut next_frontier: Vec<(NodeIndex, BondOrder)> = Vec::new();

            for (node, bond_order) in &current_frontier {
                let node_idx = node.index();
                if visited[node_idx] {
                    continue;
                }
                visited[node_idx] = true;

                let elem = mol.graph[*node].element;
                let sym = element_symbol(elem);
                let bond_sym = bond_symbol(*bond_order);
                sphere_parts.push(format!("{}{}", bond_sym, sym));

                // Collect next frontier
                for edge in mol.graph.edges(*node) {
                    let next = if edge.source() == *node {
                        edge.target()
                    } else {
                        edge.source()
                    };
                    if !visited[next.index()] {
                        next_frontier.push((next, edge.weight().order));
                    }
                }
            }

            sphere_parts.sort();
            spheres.push(sphere_parts.join(","));
            current_frontier = next_frontier;
        }

        let full_code = format!("{}/{}", spheres[0], spheres[1..].join("/"));

        codes.push(HoseCode {
            atom_index: atom_idx,
            element: center_element,
            spheres,
            full_code,
        });
    }

    codes
}

// ─── HOSE → Chemical Shift Database ─────────────────────────────────────────
//
// Empirical database mapping HOSE code prefixes to chemical shifts (ppm).
// Based on NMRShiftDB2 reference data patterns for common organic environments.
// Uses fallback: try radius 4 → 3 → 2 → 1 match.

/// Result of a HOSE-based chemical shift lookup.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HoseShiftLookup {
    /// Atom index.
    pub atom_index: usize,
    /// Element (atomic number).
    pub element: u8,
    /// Predicted shift in ppm.
    pub shift_ppm: f64,
    /// HOSE code used for matching.
    pub matched_hose: String,
    /// Radius at which the match was found.
    pub match_radius: usize,
    /// Confidence (higher radius = higher confidence).
    pub confidence: f64,
}

/// ¹H HOSE shift database: (HOSE prefix pattern, shift_ppm).
/// Keys are simplified HOSE sphere-1 environment strings.
fn h1_hose_database() -> Vec<(&'static str, f64)> {
    vec![
        // sp3 C-H environments
        ("C/H,H,H,C", 0.90),  // methyl next to alkyl
        ("C/H,H,C,C", 1.30),  // methylene
        ("C/H,C,C,C", 1.50),  // methine
        ("C/H,H,H,O", 3.40),  // methyl next to O (methoxy)
        ("C/H,H,O", 3.50),    // CH₂ next to O
        ("C/H,H,H,N", 2.30),  // methyl next to N
        ("C/H,H,N", 2.60),    // CH₂ next to N
        ("C/H,H,H,=O", 2.10), // methyl next to carbonyl
        ("C/H,H,=O", 2.50),   // methylene next to carbonyl
        ("C/H,H,H,*C", 2.30), // methyl on aromatic
        // sp2 C-H (aromatic)
        ("C/*C,*C,H", 7.27),  // benzene-type ArH
        ("C/*C,*C,*C", 7.50), // fused aromatic ArH
        ("C/*C,*N,H", 7.80),  // pyridine-adjacent ArH
        // sp2 C-H (alkene)
        ("C/=C,H,H", 5.25),  // vinyl =CH₂
        ("C/=C,H,C", 5.40),  // internal alkene
        ("C/=C,=C,H", 6.30), // conjugated diene
        // sp C-H (alkyne)
        ("C/#C,H", 2.50), // terminal alkyne
        // Aldehyde
        ("C/=O,H,C", 9.50), // aldehyde CHO
        ("C/=O,H,H", 9.60), // formaldehyde
        // O-H
        ("O/H,C", 2.50),  // alcohol OH
        ("O/H,*C", 5.50), // phenol OH
        // N-H
        ("N/H,H,C", 1.50), // primary amine
        ("N/H,C,C", 2.20), // secondary amine
    ]
}

/// ¹³C HOSE shift database.
fn c13_hose_database() -> Vec<(&'static str, f64)> {
    vec![
        // sp3 carbon
        ("C/H,H,H,C", 15.0),  // methyl
        ("C/H,H,C,C", 25.0),  // methylene
        ("C/H,C,C,C", 35.0),  // methine
        ("C/C,C,C,C", 40.0),  // quaternary
        ("C/H,H,H,O", 55.0),  // methoxy
        ("C/H,H,O,C", 65.0),  // C-O-C
        ("C/H,H,H,N", 32.0),  // N-methyl
        ("C/H,H,N", 45.0),    // C-N
        ("C/H,H,H,=O", 30.0), // methyl next to carbonyl
        // sp2 carbon (aromatic)
        ("C/*C,*C,H", 128.0),  // unsubstituted ArC
        ("C/*C,*C,C", 137.0),  // alkyl-substituted ArC
        ("C/*C,*C,O", 155.0),  // O-substituted ArC
        ("C/*C,*C,N", 148.0),  // N-substituted ArC
        ("C/*C,*C,F", 163.0),  // F-substituted ArC
        ("C/*C,*C,Cl", 134.0), // Cl-substituted ArC
        // sp2 carbon (alkene)
        ("C/=C,H,H", 115.0), // vinyl =CH₂
        ("C/=C,H,C", 130.0), // internal alkene
        ("C/=C,C,C", 140.0), // trisubstituted alkene
        // Carbonyl
        ("C/=O,O,C", 175.0), // ester / carboxylic acid
        ("C/=O,N,C", 170.0), // amide
        ("C/=O,C,C", 205.0), // ketone
        ("C/=O,H,C", 200.0), // aldehyde
        // sp carbon
        ("C/#C,H", 70.0), // terminal alkyne
        ("C/#C,C", 85.0), // internal alkyne
    ]
}

/// Predict chemical shift from HOSE code using database lookup with fallback.
///
/// Searches the HOSE code against the database, trying the most specific
/// match first (full code), then falling back to shorter prefixes.
pub fn predict_shift_from_hose(hose_code: &HoseCode, nucleus: u8) -> Option<HoseShiftLookup> {
    let database = match nucleus {
        1 => h1_hose_database(),
        6 => c13_hose_database(),
        _ => return None,
    };

    // Pass 1: exact prefix or canonical sphere-1 multiset match.
    for radius in (1..=hose_code.spheres.len().saturating_sub(1)).rev() {
        let prefix = format!(
            "{}/{}",
            hose_code.spheres[0],
            hose_code.spheres[1..=radius].join("/")
        );
        let prefix_s1 = canonical_sphere1(&prefix);

        for &(pattern, shift) in &database {
            if prefix == pattern || (prefix_s1.is_some() && prefix_s1 == canonical_sphere1(pattern))
            {
                return Some(HoseShiftLookup {
                    atom_index: hose_code.atom_index,
                    element: nucleus,
                    shift_ppm: shift,
                    matched_hose: pattern.to_string(),
                    match_radius: radius,
                    confidence: 0.5 + 0.1 * radius as f64,
                });
            }
        }
    }

    // Pass 2: substring / fuzzy sphere-1 fallback.
    for radius in (1..=hose_code.spheres.len().saturating_sub(1)).rev() {
        let prefix = format!(
            "{}/{}",
            hose_code.spheres[0],
            hose_code.spheres[1..=radius].join("/")
        );

        for &(pattern, shift) in &database {
            if prefix.contains(pattern)
                || pattern.contains(&prefix)
                || fuzzy_hose_match(&prefix, pattern)
            {
                return Some(HoseShiftLookup {
                    atom_index: hose_code.atom_index,
                    element: nucleus,
                    shift_ppm: shift,
                    matched_hose: pattern.to_string(),
                    match_radius: radius,
                    confidence: 0.5 + 0.1 * radius as f64,
                });
            }
        }
    }

    None
}

fn canonical_sphere1(hose: &str) -> Option<(&str, Vec<&str>)> {
    let mut parts = hose.split('/');
    let center = parts.next()?;
    let sphere1 = parts.next()?;
    let mut tokens: Vec<&str> = sphere1.split(',').collect();
    tokens.sort_unstable();
    Some((center, tokens))
}

// ─── External HOSE database (NMRShiftDB2 / SDBS exports) ────────────────────

/// One entry of an external HOSE→shift database.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HoseDatabaseEntry {
    /// Full HOSE code string, e.g. `C/H,H,H,C`.
    pub hose: String,
    /// Element (atomic number) the shift refers to.
    pub element: u8,
    /// Chemical shift in ppm.
    pub shift_ppm: f64,
    /// Optional number of experimental records behind this entry.
    #[serde(default)]
    pub count: usize,
}

/// External HOSE→chemical-shift database.
///
/// The crate does not bundle NMRShiftDB2 or SDBS data (their licenses require
/// separate review).  This type reads a database exported by the user and
/// performs exact longest-prefix lookup; the built-in tables remain the
/// default when no external database is supplied.
///
/// Supported formats:
///
/// * JSON: either an array of [`HoseDatabaseEntry`] or an object with an
///   `entries` array.
/// * CSV/TSV: `hose,element,shift_ppm[,count]`, with `#` comment lines and an
///   optional header.  `element` can be an atomic number or a symbol.
#[derive(Debug, Clone, Default)]
pub struct HoseDatabase {
    entries: Vec<HoseDatabaseEntry>,
    /// First valid entry of each (element, code).
    index: HashMap<(u8, String), usize>,
}

/// Spheres kept by [`HoseDatabase::from_assigned_shifts`].
const DATABASE_RADIUS: usize = 5;

impl HoseDatabase {
    /// Create an empty database.
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of stored records.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// True when no record has been loaded.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Add one record without parsing.
    ///
    /// The record should have a non-empty HOSE code, an element in `1..=118`
    /// and a finite shift. [`HoseDatabase::lookup`] ignores malformed records,
    /// and [`HoseDatabase::validate`] reports them. Prefer
    /// [`HoseDatabase::from_json`] or [`HoseDatabase::from_csv`] for untrusted
    /// input.
    pub fn push(&mut self, entry: HoseDatabaseEntry) {
        if entry_is_valid(&entry) {
            self.index
                .entry((entry.element, entry.hose.clone()))
                .or_insert(self.entries.len());
        }
        self.entries.push(entry);
    }

    fn from_entries(entries: Vec<HoseDatabaseEntry>) -> Self {
        let mut database = Self::new();
        for entry in entries {
            database.push(entry);
        }
        database
    }

    /// Build a database from assigned spectra.
    ///
    /// Each item is a molecule with its `(atom index, shift in ppm)` pairs. An
    /// environment gets the median of its shifts, for every number of spheres
    /// up to five, so an atom without an exact match still finds its closest
    /// known environment. One sphere tells less than the built-in rules, so it
    /// is only kept for elements that have none. Pairs with an atom outside the
    /// molecule or a non-finite shift are skipped.
    pub fn from_assigned_shifts<'a>(
        spectra: impl IntoIterator<Item = (&'a Molecule, &'a [(usize, f64)])>,
    ) -> Self {
        let mut values: std::collections::BTreeMap<(u8, String), Vec<f64>> = Default::default();
        for (mol, shifts) in spectra {
            let perceived = crate::rings::perceived_aromaticity(mol);
            let codes = generate_hose_codes(perceived.as_ref().unwrap_or(mol), DATABASE_RADIUS);
            for &(atom, shift) in shifts {
                let Some(code) = codes.get(atom).filter(|_| shift.is_finite()) else {
                    continue;
                };
                let ruled = matches!(code.element, 1 | 5..=9 | 14..=16 | 34);
                for radius in if ruled { 2 } else { 1 }..=DATABASE_RADIUS {
                    values
                        .entry((code.element, prefix(code, radius)))
                        .or_default()
                        .push(shift);
                }
            }
        }
        Self::from_entries(
            values
                .into_iter()
                .map(|((element, hose), mut list)| {
                    list.sort_by(f64::total_cmp);
                    let count = list.len();
                    HoseDatabaseEntry {
                        hose,
                        element,
                        shift_ppm: 0.5 * (list[(count - 1) / 2] + list[count / 2]),
                        count,
                    }
                })
                .collect(),
        )
    }

    /// Write the CSV form that [`HoseDatabase::from_csv`] reads.
    pub fn to_csv(&self) -> String {
        let mut text = String::from("hose,element,shift_ppm,count\n");
        for e in &self.entries {
            text += &format!("{},{},{},{}\n", e.hose, e.element, e.shift_ppm, e.count);
        }
        text
    }

    /// Validate every stored record.
    ///
    /// # Errors
    ///
    /// Returns the index and reason for the first record with an empty HOSE
    /// code, an element outside `1..=118`, or a non-finite shift.
    pub fn validate(&self) -> Result<(), String> {
        validate_entries(&self.entries)
    }

    /// Load a database from a JSON or CSV/TSV file.
    ///
    /// The format is selected from the file extension; unknown extensions are
    /// tried as JSON first and then as CSV.
    pub fn from_path(path: impl AsRef<std::path::Path>) -> Result<Self, String> {
        let path = path.as_ref();
        let text = std::fs::read_to_string(path)
            .map_err(|error| format!("cannot read {}: {error}", path.display()))?;
        match path
            .extension()
            .and_then(|extension| extension.to_str())
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            Some("json") => Self::from_json(&text),
            Some("csv") | Some("tsv") => Self::from_csv(&text),
            _ => Self::from_json(&text).or_else(|_| Self::from_csv(&text)),
        }
    }

    /// Parse the JSON export format.
    pub fn from_json(text: &str) -> Result<Self, String> {
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Payload {
            Array(Vec<HoseDatabaseEntry>),
            Wrapped { entries: Vec<HoseDatabaseEntry> },
        }
        let payload: Payload =
            serde_json::from_str(text).map_err(|error| format!("invalid HOSE JSON: {error}"))?;
        let entries = match payload {
            Payload::Array(entries) => entries,
            Payload::Wrapped { entries } => entries,
        };
        validate_entries(&entries)?;
        Ok(Self::from_entries(entries))
    }

    /// Parse a CSV/TSV export (`hose,element,shift_ppm[,count]`).
    pub fn from_csv(text: &str) -> Result<Self, String> {
        let mut entries = Vec::new();
        for line in text.lines() {
            let line = line.trim();
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let tab_separated = line.contains('\t');
            let fields: Vec<&str> = if tab_separated {
                line.split('\t').map(str::trim).collect()
            } else {
                // HOSE codes themselves contain commas, so parse the numeric
                // tail from the right and keep the remaining fields as the code.
                line.split(',').map(str::trim).collect()
            };
            if fields[0].eq_ignore_ascii_case("hose") {
                continue;
            }
            if fields.len() < 3 {
                return Err(format!(
                    "invalid HOSE CSV row '{line}': expected at least 3 fields"
                ));
            }

            let (hose, element_field, shift_field, count_field) = if tab_separated {
                (
                    fields[0].to_string(),
                    fields[1],
                    fields[2],
                    fields.get(3).copied(),
                )
            } else {
                let last = fields.len() - 1;
                let last_is_count = fields.len() >= 4
                    && fields[last].parse::<usize>().is_ok()
                    && fields[last - 1].parse::<f64>().is_ok();
                if last_is_count {
                    (
                        fields[..last - 2].join(","),
                        fields[last - 2],
                        fields[last - 1],
                        Some(fields[last]),
                    )
                } else {
                    (
                        fields[..last - 1].join(","),
                        fields[last - 1],
                        fields[last],
                        None,
                    )
                }
            };

            let element = parse_element(element_field)?;
            let shift_ppm: f64 = shift_field
                .parse()
                .map_err(|error| format!("invalid shift '{shift_field}': {error}"))?;
            let count = match count_field {
                Some(value) => value
                    .parse()
                    .map_err(|error| format!("invalid count '{value}': {error}"))?,
                None => 1,
            };
            let entry = HoseDatabaseEntry {
                hose,
                element,
                shift_ppm,
                count,
            };
            validate_entry(&entry)?;
            entries.push(entry);
        }
        Ok(Self::from_entries(entries))
    }

    /// Look up a HOSE code, trying the full code and then successively shorter
    /// sphere prefixes.  Returns the most specific match.
    pub fn lookup(&self, hose_code: &HoseCode, nucleus: u8) -> Option<HoseShiftLookup> {
        for radius in (1..=hose_code.spheres.len().saturating_sub(1)).rev() {
            if let Some(&position) = self.index.get(&(nucleus, prefix(hose_code, radius))) {
                let entry = &self.entries[position];
                return Some(HoseShiftLookup {
                    atom_index: hose_code.atom_index,
                    element: nucleus,
                    shift_ppm: entry.shift_ppm,
                    matched_hose: entry.hose.clone(),
                    match_radius: radius,
                    confidence: 0.5 + 0.1 * radius as f64,
                });
            }
        }
        None
    }
}

/// The code cut after `radius` spheres.
fn prefix(code: &HoseCode, radius: usize) -> String {
    format!("{}/{}", code.spheres[0], code.spheres[1..=radius].join("/"))
}

fn validate_entry(entry: &HoseDatabaseEntry) -> Result<(), String> {
    if entry.hose.trim().is_empty() {
        return Err("HOSE code must not be empty".to_string());
    }
    if entry.element == 0 || entry.element > 118 {
        return Err(format!("element {} is out of range 1..=118", entry.element));
    }
    if !entry.shift_ppm.is_finite() {
        return Err(format!(
            "shift_ppm must be finite (got {})",
            entry.shift_ppm
        ));
    }
    Ok(())
}

fn validate_entries(entries: &[HoseDatabaseEntry]) -> Result<(), String> {
    for (index, entry) in entries.iter().enumerate() {
        validate_entry(entry).map_err(|error| format!("HOSE database entry {index}: {error}"))?;
    }
    Ok(())
}

fn entry_is_valid(entry: &HoseDatabaseEntry) -> bool {
    !entry.hose.trim().is_empty()
        && entry.element != 0
        && entry.element <= 118
        && entry.shift_ppm.is_finite()
}

fn parse_element(value: &str) -> Result<u8, String> {
    if let Ok(z) = value.parse::<u8>() {
        if (1..=118).contains(&z) {
            return Ok(z);
        }
        return Err(format!("atomic number {z} is out of range 1..=118"));
    }
    match value {
        "H" => Ok(1),
        "C" => Ok(6),
        "N" => Ok(7),
        "O" => Ok(8),
        "F" => Ok(9),
        "Si" => Ok(14),
        "P" => Ok(15),
        "S" => Ok(16),
        "Cl" => Ok(17),
        "Se" => Ok(34),
        "Br" => Ok(35),
        "I" => Ok(53),
        _ => Err(format!("unknown element symbol '{value}'")),
    }
}

/// Predict a shift from an external HOSE database.
pub fn predict_shift_from_database(
    hose_code: &HoseCode,
    nucleus: u8,
    database: &HoseDatabase,
) -> Option<HoseShiftLookup> {
    database.lookup(hose_code, nucleus)
}

/// Fuzzy matching: check if the sphere-1 fragment of the HOSE code
/// matches the sphere-1 fragment of the database pattern.
fn fuzzy_hose_match(hose: &str, pattern: &str) -> bool {
    let hose_parts: Vec<&str> = hose.split('/').collect();
    let pat_parts: Vec<&str> = pattern.split('/').collect();

    if hose_parts.len() < 2 || pat_parts.len() < 2 {
        return false;
    }

    // Match center element
    if hose_parts[0] != pat_parts[0] {
        return false;
    }

    // Multiset overlap: "C,H,H,H" and "C,C,C,H" share only two of six.
    let mut hose_neighbors: Vec<&str> = hose_parts[1].split(',').collect();
    let pat_neighbors: Vec<&str> = pat_parts[1].split(',').collect();
    let total = hose_neighbors.len() + pat_neighbors.len();
    let mut intersection = 0usize;
    for neighbor in &pat_neighbors {
        if let Some(found) = hose_neighbors.iter().position(|n| n == neighbor) {
            hose_neighbors.swap_remove(found);
            intersection += 1;
        }
    }
    let union = total - intersection;

    // Require at least 50% overlap
    (intersection as f64 / union as f64) > 0.5
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hose_codes_ethanol() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let codes = generate_hose_codes(&mol, 3);

        // Should have codes for all atoms (including H)
        assert_eq!(codes.len(), mol.graph.node_count());

        // All codes should have non-empty first sphere
        for code in &codes {
            assert!(!code.spheres[0].is_empty());
            assert!(!code.full_code.is_empty());
        }
    }

    #[test]
    fn test_hose_codes_benzene() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        let codes = generate_hose_codes(&mol, 3);

        assert_eq!(codes.len(), mol.graph.node_count());

        // All carbon atoms should have similar HOSE codes due to symmetry
        let carbon_codes: Vec<&HoseCode> = codes.iter().filter(|c| c.element == 6).collect();
        assert!(!carbon_codes.is_empty());
    }

    #[test]
    fn fuzzy_match_counts_repeated_neighbours() {
        // A methyl carbon is not a methine carbon: same set, other counts.
        assert!(!fuzzy_hose_match("C/C,H,H,H", "C/C,C,C,H"));
        assert!(fuzzy_hose_match("C/C,H,H,H", "C/C,H,H,H/H,H,H"));
        assert!(fuzzy_hose_match("C/C,C,H,H", "C/C,H,H,H"));
    }

    #[test]
    fn test_hose_codes_deterministic() {
        let mol = Molecule::from_smiles("CC(=O)O").unwrap();
        let codes1 = generate_hose_codes(&mol, 3);
        let codes2 = generate_hose_codes(&mol, 3);

        for (c1, c2) in codes1.iter().zip(codes2.iter()) {
            assert_eq!(c1.full_code, c2.full_code);
        }
    }

    #[test]
    fn external_hose_database_json_and_prefix_fallback() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let codes = generate_hose_codes(&mol, 3);
        let carbon = codes.iter().find(|code| code.element == 6).unwrap();
        let full = carbon.full_code.clone();
        let json = format!(r#"[{{"hose":"{full}","element":6,"shift_ppm":42.0,"count":3}}]"#);
        let db = HoseDatabase::from_json(&json).unwrap();
        assert_eq!(db.len(), 1);
        let hit = db.lookup(carbon, 6).expect("exact HOSE match");
        assert_eq!(hit.shift_ppm, 42.0);
        assert_eq!(hit.match_radius, 3);

        // A database entry at sphere 1 must still match through the fallback.
        let sphere1 = format!("{}/{}", carbon.spheres[0], carbon.spheres[1]);
        let db = HoseDatabase::from_json(&format!(
            r#"[{{"hose":"{sphere1}","element":6,"shift_ppm":17.5}}]"#
        ))
        .unwrap();
        let hit = db.lookup(carbon, 6).expect("sphere-1 fallback");
        assert_eq!(hit.shift_ppm, 17.5);
        assert_eq!(hit.match_radius, 1);
    }

    #[test]
    fn external_hose_database_rejects_malformed_records() {
        for csv in [
            "C/H,H,H,0,1.0",
            "C/H,H,H,119,1.0",
            "C/H,H,H,1,NaN",
            "C/H,H,H,1,inf",
            ",1,1.0",
            "C/H,1",
            "C/H,1,not-a-number",
        ] {
            assert!(
                HoseDatabase::from_csv(csv).is_err(),
                "CSV should be rejected: {csv}"
            );
        }
        assert!(HoseDatabase::from_csv("C/H\t1\tNaN").is_err());
        assert!(HoseDatabase::from_csv("C/H\t1\t1.0\tbad").is_err());

        for json in [
            r#"[{"hose":"","element":1,"shift_ppm":1.0}]"#,
            r#"[{"hose":"C/H","element":0,"shift_ppm":1.0}]"#,
            r#"[{"hose":"C/H","element":119,"shift_ppm":1.0}]"#,
            r#"[{"hose":"C/H","element":1,"shift_ppm":1e999}]"#,
        ] {
            assert!(
                HoseDatabase::from_json(json).is_err(),
                "JSON should be rejected: {json}"
            );
        }
    }

    #[test]
    fn external_hose_database_ignores_malformed_pushed_records() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let code = generate_hose_codes(&mol, 2)
            .into_iter()
            .find(|code| code.element == 6)
            .unwrap();
        let mut db = HoseDatabase::new();
        db.push(HoseDatabaseEntry {
            hose: code.full_code.clone(),
            element: 6,
            shift_ppm: f64::NAN,
            count: 1,
        });
        assert!(db.lookup(&code, 6).is_none());
        assert!(db.validate().is_err());

        db.push(HoseDatabaseEntry {
            hose: String::new(),
            element: 6,
            shift_ppm: 1.0,
            count: 1,
        });
        assert!(db.lookup(&code, 6).is_none());
    }

    #[test]
    fn external_hose_database_csv() {
        let csv = "# NMRShiftDB2 export\nhose,element,shift_ppm,count\nC/H,H,H,C,1,0.9,10\nC/*C,*C,H,C,7.27,25\n";
        let db = HoseDatabase::from_csv(csv).unwrap();
        assert_eq!(db.len(), 2);
        assert_eq!(db.entries[0].element, 1);
        assert_eq!(db.entries[0].shift_ppm, 0.9);
        assert_eq!(db.entries[1].element, 6);
        assert_eq!(db.entries[1].count, 25);
    }

    #[test]
    fn hose_preserves_neighbor_multiplicity_and_distinguishes_c13_environments() {
        let ethanol = Molecule::from_smiles("CCO").unwrap();
        let eth_codes = generate_hose_codes(&ethanol, 2);
        let c_codes: Vec<&HoseCode> = eth_codes.iter().filter(|c| c.element == 6).collect();
        assert_eq!(c_codes[0].spheres[1], "C,H,H,H");
        assert_eq!(c_codes[1].spheres[1], "C,H,H,O");

        let isobutane = Molecule::from_smiles("CC(C)C").unwrap();
        let iso_codes = generate_hose_codes(&isobutane, 2);
        let methyl_c = iso_codes
            .iter()
            .find(|c| c.element == 6 && c.spheres[1] == "C,H,H,H")
            .unwrap();
        let methine_c = iso_codes
            .iter()
            .find(|c| c.element == 6 && c.spheres[1] == "C,C,C,H")
            .unwrap();

        let propane = Molecule::from_smiles("CCC").unwrap();
        let prop_codes = generate_hose_codes(&propane, 2);
        let methylene_c = prop_codes
            .iter()
            .find(|c| c.element == 6 && c.spheres[1] == "C,C,H,H")
            .unwrap();

        let s_methyl = predict_shift_from_hose(methyl_c, 6).unwrap().shift_ppm;
        let s_methylene = predict_shift_from_hose(methylene_c, 6).unwrap().shift_ppm;
        let s_methine = predict_shift_from_hose(methine_c, 6).unwrap().shift_ppm;
        assert!((s_methyl - 15.0).abs() < 1e-12, "got {s_methyl}");
        assert!((s_methylene - 25.0).abs() < 1e-12, "got {s_methylene}");
        assert!((s_methine - 35.0).abs() < 1e-12, "got {s_methine}");
    }

    #[test]
    fn database_from_spectra_takes_the_median_and_survives_csv() {
        let read = |smiles: &str| crate::graph::Molecule::from_smiles(smiles).unwrap();
        let (ethanol, propanol) = (read("CCO"), read("CCCO"));
        let spectra: [(&crate::graph::Molecule, &[(usize, f64)]); 4] = [
            (&ethanol, &[(0, 18.0), (1, 58.0), (99, 1.0), (2, f64::NAN)]),
            (&ethanol, &[(0, 18.4)]),
            (&ethanol, &[(0, 30.0)]),
            (&propanol, &[(1, 26.0)]),
        ];
        let database = HoseDatabase::from_assigned_shifts(spectra);
        let codes = generate_hose_codes(&ethanol, 5);
        let hit = |db: &HoseDatabase, atom: usize| db.lookup(&codes[atom], 6).map(|h| h.shift_ppm);
        assert_eq!(hit(&database, 0), Some(18.4));
        assert_eq!(hit(&database, 1), Some(58.0));
        // Carbon has rules, so one shared sphere is not enough to override them.
        let methylamine = generate_hose_codes(&read("CN"), 5);
        assert!(database.lookup(&methylamine[0], 6).is_none());

        let copy = HoseDatabase::from_csv(&database.to_csv()).unwrap();
        assert_eq!(copy.entries.len(), database.entries.len());
        assert_eq!(hit(&copy, 0), Some(18.4));
    }

    #[test]
    fn database_overrides_every_nucleus() {
        let mol = crate::graph::Molecule::from_smiles("FC(F)(F)c1ccccc1").unwrap();
        let measured: &[(usize, f64)] = &[(0, -63.72)];
        let database = HoseDatabase::from_assigned_shifts([(&mol, measured)]);
        let result = crate::nmr::predict_chemical_shifts_with_hose_database(&mol, &database);
        assert_eq!(result.f_shifts[0].shift_ppm, -63.72);
    }
}
