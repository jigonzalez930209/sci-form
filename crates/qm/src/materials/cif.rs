//! CIF (Crystallographic Information File) import and export.
//!
//! Supports reading and writing CIF 1.1 format for crystal structures:
//! - Cell parameters (`_cell_length_a`, `_cell_angle_alpha`, etc.)
//! - Space group (`_symmetry_space_group_name_H-M`, `_symmetry_Int_Tables_number`)
//! - Atom sites (`_atom_site_label`, `_atom_site_fract_x/y/z`, `_atom_site_type_symbol`)
//! - Symmetry operations (`_space_group_symop_operation_xyz`, `_symmetry_equiv_pos_as_xyz`),
//!   applied by [`parse_cif_expanded`]

use serde::{Deserialize, Serialize};

use sci_form_core::io::element_from_symbol;

use super::cell::{CellParameters, UnitCell};
use super::space_groups::{settings_named, SymmetryOp};

/// A parsed CIF crystal structure.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CifStructure {
    /// Data block name (from `data_` line).
    pub data_block: String,
    /// Unit cell.
    pub cell: UnitCell,
    /// Cell parameters (a, b, c, α, β, γ).
    pub cell_params: CellParameters,
    /// Space group Hermann-Mauguin symbol (if present).
    pub space_group_hm: Option<String>,
    /// Space group ITC number (if present).
    pub space_group_number: Option<u16>,
    /// Atom sites with labels, elements, and fractional coordinates.
    pub atom_sites: Vec<CifAtomSite>,
}

/// A single atom site from a CIF file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CifAtomSite {
    /// Atom label (e.g., "Na1", "Cl2").
    pub label: String,
    /// Element symbol (e.g., "Na", "Cl").
    pub type_symbol: String,
    /// Atomic number.
    pub atomic_number: u8,
    /// Fractional x coordinate (dimensionless, in units of the lattice vector **a**).
    pub frac_x: f64,
    /// Fractional y coordinate (dimensionless, in units of the lattice vector **b**).
    pub frac_y: f64,
    /// Fractional z coordinate (dimensionless, in units of the lattice vector **c**).
    pub frac_z: f64,
    /// Site occupancy (dimensionless, 0–1; `1.0` for a fully occupied site).
    pub occupancy: f64,
}

/// Parse a CIF-format string into a crystal structure.
///
/// Handles standard CIF 1.1 tags for cell parameters, space group, and atom sites.
/// Numbers with uncertainty notation (e.g., "5.640(1)") are stripped of the parenthetical.
///
/// The atom sites are those listed in the file, usually only the symmetry-independent
/// ones; [`parse_cif_expanded`] gives the content of the whole cell.
///
/// The cell lengths are in Å and the cell angles in degrees; the atom sites
/// carry fractional (dimensionless) coordinates.
///
/// # Errors
///
/// Returns `Err` when the CIF text cannot be parsed, when the cell parameters
/// are missing or inconsistent, or when the atom-site loop is malformed.
pub fn parse_cif(input: &str) -> Result<CifStructure, String> {
    parse(input).map(|(structure, _)| structure)
}

/// Images of a site closer than this (Å) are the same atom on a special position.
const SAME_SITE_ANGSTROM: f64 = 0.05;

/// Parse a CIF and generate every atom of the unit cell from its symmetry.
///
/// The operations are those listed in the file. If it lists none, they are those of the
/// space group in the setting that its Hermann-Mauguin symbol, or else its number, names.
/// When the name leaves the axes or the origin open, the settings are discarded that do
/// not fit the cell, that put two atoms on top of each other, or that do not give the
/// number of atoms of `_chemical_formula_sum` and `_cell_formula_units_Z`.
///
/// The first image of a site keeps its label; the others get `_2`, `_3`…
/// A file that already lists the whole cell is returned without duplicates.
///
/// # Errors
///
/// Those of [`parse_cif`], and also when the symmetry is missing, malformed, incompatible
/// with the cell, or still ambiguous.
pub fn parse_cif_expanded(input: &str) -> Result<CifStructure, String> {
    let (mut structure, symmetry) = parse(input)?;
    structure.atom_sites = if symmetry.operations.is_empty() {
        atoms_from_space_group(&structure, &symmetry)?
    } else {
        let operations: Vec<SymmetryOp> = symmetry
            .operations
            .iter()
            .map(|text| parse_symmetry_operation(text))
            .collect::<Result<_, _>>()?;
        check_operations_fit_cell(&operations, &structure.cell)?;
        expand(&structure, &operations)
    };
    structure.validate()?;
    Ok(structure)
}

/// Distance (Å) between two fractional positions, for positions much closer than the cell.
fn short_distance(cell: &UnitCell, p: [f64; 3], q: [f64; 3]) -> f64 {
    let delta = [0, 1, 2].map(|k| p[k] - q[k] - (p[k] - q[k]).round());
    let d = cell.frac_to_cart(delta);
    d.iter().map(|x| x * x).sum::<f64>().sqrt()
}

fn position(site: &CifAtomSite) -> [f64; 3] {
    [site.frac_x, site.frac_y, site.frac_z]
}

/// The atoms that `operations` make from the listed sites.
fn expand(structure: &CifStructure, operations: &[SymmetryOp]) -> Vec<CifAtomSite> {
    let coincide = |p, q| short_distance(&structure.cell, p, q) < SAME_SITE_ANGSTROM;
    let mut labels: std::collections::HashSet<String> = structure
        .atom_sites
        .iter()
        .map(|site| site.label.clone())
        .collect();
    let mut atoms: Vec<CifAtomSite> = Vec::new();
    for site in &structure.atom_sites {
        let origin = position(site);
        // An equivalent atom listed before already generated this one. Two sites that
        // share a position with occupancies of up to 1 in total are both real.
        if atoms.iter().any(|other| {
            other.atomic_number == site.atomic_number
                && other.occupancy + site.occupancy > 1.0 + 1e-3
                && coincide(position(other), origin)
        }) {
            continue;
        }
        let mut images = vec![origin];
        for operation in operations {
            let image = UnitCell::wrap_frac(operation.apply(&origin));
            if !images.iter().any(|&other| coincide(image, other)) {
                images.push(image);
            }
        }
        let mut suffix = 1;
        for (index, [x, y, z]) in images.into_iter().enumerate() {
            let mut label = site.label.clone();
            while index > 0 && !labels.insert(label.clone()) {
                suffix += 1;
                label = format!("{}_{suffix}", site.label);
            }
            atoms.push(CifAtomSite {
                label,
                frac_x: x,
                frac_y: y,
                frac_z: z,
                ..site.clone()
            });
        }
    }
    atoms
}

/// The atoms of the cell when the file names its space group and lists no operations.
fn atoms_from_space_group(
    structure: &CifStructure,
    symmetry: &Symmetry,
) -> Result<Vec<CifAtomSite>, String> {
    let listed = "the CIF lists no symmetry operations";
    let (symbol, number) = (
        structure.space_group_hm.as_deref(),
        structure.space_group_number,
    );
    let name = match (symbol, number) {
        (Some(symbol), _) => format!("'{symbol}'"),
        (None, Some(number)) => format!("group {number}"),
        (None, None) => return Err(format!("{listed} and no space group")),
    };
    let settings = settings_named(symbol, number);
    if settings.is_empty() {
        return Err(format!("{listed}, and {name} is not a known space group"));
    }
    if let (Some(symbol), Some(number)) = (symbol, number) {
        let of_number = settings_named(None, Some(number));
        if !settings
            .iter()
            .any(|(full, _)| of_number.iter().any(|(other, _)| other == full))
        {
            return Err(format!(
                "{listed}, and '{symbol}' is not group {number}, the number given in the file"
            ));
        }
    }
    let mut misfit = String::new();
    let mut candidates: Vec<(&str, Vec<CifAtomSite>)> = Vec::new();
    for (full, operations) in settings {
        match check_operations_fit_cell(&operations, &structure.cell) {
            Ok(()) => candidates.push((full, expand(structure, &operations))),
            Err(error) => misfit = error,
        }
    }
    if candidates.is_empty() {
        return Err(misfit);
    }
    if candidates.len() > 1 {
        candidates.retain(|(_, atoms)| {
            !atoms_overlap(&structure.cell, atoms) && symmetry.formula_agrees(atoms)
        });
    }
    match candidates.len() {
        1 => Ok(candidates.remove(0).1),
        0 => Err(format!(
            "{listed}, and no setting of {name} gives a possible structure"
        )),
        _ => {
            let names: Vec<&str> = candidates.iter().map(|(full, _)| *full).collect();
            Err(format!(
                "{listed}, and {name} can be any of: {}",
                names.join("; ")
            ))
        }
    }
}

/// Whether two atoms that are present at the same time are closer than any bond.
fn atoms_overlap(cell: &UnitCell, atoms: &[CifAtomSite]) -> bool {
    const SHORTEST_BOND: f64 = 0.6;
    atoms.iter().enumerate().any(|(k, one)| {
        atoms[..k].iter().any(|other| {
            one.occupancy + other.occupancy > 1.0 + 1e-3
                && short_distance(cell, position(one), position(other)) < SHORTEST_BOND
        })
    })
}

/// Read one operation such as `-x+1/2, y, x-z`.
fn parse_symmetry_operation(text: &str) -> Result<SymmetryOp, String> {
    let invalid = || format!("invalid symmetry operation '{text}'");
    let clean: String = text
        .chars()
        .filter(|c| !c.is_whitespace())
        .map(|c| c.to_ascii_lowercase())
        .collect();
    let rows: Vec<&str> = clean.split(',').collect();
    if rows.len() != 3 {
        return Err(invalid());
    }
    let mut operation = SymmetryOp {
        rotation: [[0; 3]; 3],
        translation: [0.0; 3],
    };
    for (k, row) in rows.iter().enumerate() {
        // Put a separator before each sign, so that every term carries its own.
        let terms = row.replace('+', " +").replace('-', " -");
        if terms.trim().is_empty() {
            return Err(invalid());
        }
        for term in terms.split_whitespace() {
            let (sign, body) = match term.strip_prefix('-') {
                Some(body) => (-1, body),
                None => (1, term.strip_prefix('+').unwrap_or(term)),
            };
            if let Some(axis) = ["x", "y", "z"].iter().position(|name| *name == body) {
                operation.rotation[k][axis] += sign;
                continue;
            }
            let number = |s: &str| s.parse::<f64>().ok().filter(|v| v.is_finite());
            let value = match body.split_once('/') {
                Some((top, bottom)) => number(top)
                    .zip(number(bottom).filter(|v| *v != 0.0))
                    .map(|(t, b)| t / b),
                None => number(body),
            }
            .ok_or_else(invalid)?;
            operation.translation[k] += sign as f64 * value;
        }
    }
    Ok(operation)
}

/// Every operation must keep the lengths and angles of the cell (within 2 %).
fn check_operations_fit_cell(operations: &[SymmetryOp], cell: &UnitCell) -> Result<(), String> {
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(|e| cell.frac_to_cart(e));
    let dot = |p: [f64; 3], q: [f64; 3]| p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
    let length = axes.map(|a| dot(a, a).sqrt());
    for operation in operations {
        // Images of the three axes.
        let images = [0, 1, 2]
            .map(|j| cell.frac_to_cart([0, 1, 2].map(|i| f64::from(operation.rotation[i][j]))));
        for i in 0..3 {
            for j in 0..3 {
                let change = dot(images[i], images[j]) - dot(axes[i], axes[j]);
                if change.abs() > 0.02 * length[i] * length[j] {
                    return Err(format!(
                        "the symmetry operation {:?} does not fit the cell",
                        operation.rotation
                    ));
                }
            }
        }
    }
    Ok(())
}

/// What a CIF says about the content of the whole cell.
#[derive(Default)]
struct Symmetry {
    /// Operations as text, such as `-x, y+1/2, -z`.
    operations: Vec<String>,
    /// `_chemical_formula_sum`, such as `C6 H12 O6`.
    formula: String,
    /// `_cell_formula_units_Z`
    formula_units: Option<f64>,
}

impl Symmetry {
    /// Whether the atoms of the cell are those of the formula, within 2 %. Hydrogen does not
    /// count, because files often leave it out. True if the file does not say.
    fn formula_agrees(&self, atoms: &[CifAtomSite]) -> bool {
        let Some(units) = self.formula_units else {
            return true;
        };
        self.formula.split_whitespace().all(|term| {
            let digits = term
                .find(|c: char| !c.is_ascii_alphabetic())
                .unwrap_or(term.len());
            let (symbol, count) = term.split_at(digits);
            let element = symbol_to_atomic_number(symbol);
            let count = if count.is_empty() {
                Some(1.0)
            } else {
                count.parse::<f64>().ok()
            };
            let (Some(count), 2..) = (count, element) else {
                return true;
            };
            let found: f64 = atoms
                .iter()
                .filter(|atom| atom.atomic_number == element)
                .map(|atom| atom.occupancy)
                .sum();
            (found - units * count).abs() <= 0.02 * units * count
        })
    }
}

/// The structure as listed, and what the file says about the rest of the cell.
fn parse(input: &str) -> Result<(CifStructure, Symmetry), String> {
    let mut data_block = String::new();
    let mut a = None;
    let mut b = None;
    let mut c = None;
    let mut alpha = None;
    let mut beta = None;
    let mut gamma = None;
    let mut sg_hm: Option<String> = None;
    let mut sg_number: Option<u16> = None;
    let mut atom_sites = Vec::new();
    let mut symmetry = Symmetry::default();

    let lines = lines_without_text_fields(input);
    let mut i = 0;

    while i < lines.len() {
        let line = lines[i].trim();

        // Skip comments and empty lines
        if line.is_empty() || line.starts_with('#') {
            i += 1;
            continue;
        }

        // Data block
        if let Some(name) = line.strip_prefix("data_") {
            data_block = name.trim().to_string();
            i += 1;
            continue;
        }

        // Cell parameters — single-value tags
        if line.starts_with("_cell_length_a") {
            a = parse_cif_float(extract_value(line, "_cell_length_a"));
            i += 1;
            continue;
        }
        if line.starts_with("_cell_length_b") {
            b = parse_cif_float(extract_value(line, "_cell_length_b"));
            i += 1;
            continue;
        }
        if line.starts_with("_cell_length_c") {
            c = parse_cif_float(extract_value(line, "_cell_length_c"));
            i += 1;
            continue;
        }
        if line.starts_with("_cell_angle_alpha") {
            alpha = parse_cif_float(extract_value(line, "_cell_angle_alpha"));
            i += 1;
            continue;
        }
        if line.starts_with("_cell_angle_beta") {
            beta = parse_cif_float(extract_value(line, "_cell_angle_beta"));
            i += 1;
            continue;
        }
        if line.starts_with("_cell_angle_gamma") {
            gamma = parse_cif_float(extract_value(line, "_cell_angle_gamma"));
            i += 1;
            continue;
        }

        // Space group
        if line.starts_with("_symmetry_space_group_name_H-M")
            || line.starts_with("_space_group_name_H-M_alt")
        {
            let val = extract_value_quoted(line);
            if !val.is_empty() {
                sg_hm = Some(val);
            }
            i += 1;
            continue;
        }
        if line.starts_with("_symmetry_Int_Tables_number")
            || line.starts_with("_space_group_IT_number")
        {
            let val = extract_value_simple(line);
            sg_number = val.parse::<u16>().ok();
            i += 1;
            continue;
        }

        // A single operation may be given without a loop
        if SYMMETRY_TAGS.iter().any(|tag| line.starts_with(tag)) {
            let value = extract_value_quoted(line);
            if !value.is_empty() {
                symmetry.operations.push(value);
            }
            i += 1;
            continue;
        }
        if line.starts_with("_chemical_formula_sum") {
            symmetry.formula = extract_value_quoted(line);
            i += 1;
            continue;
        }
        if line.starts_with("_cell_formula_units_Z") {
            symmetry.formula_units = parse_cif_float(extract_value_simple(line));
            i += 1;
            continue;
        }

        // Atom site loop
        if line == "loop_" {
            // Collect every tag column: real-world loops mix `_atom_site_*`
            // with other tags (e.g. pormake appends
            // `_atom_type_partial_charge`). Filtering on `_atom_site_`
            // here used to abort row reading at the first foreign tag
            // (found by F68 validation: 0/53 sites parsed).
            let mut col_names = Vec::new();
            let mut j = i + 1;
            while j < lines.len() {
                let col_line = lines[j].trim();
                if col_line.starts_with("_") {
                    col_names.push(col_line.to_string());
                    j += 1;
                } else {
                    break;
                }
            }

            if !col_names.is_empty() {
                // Map column indices
                let label_col = col_names.iter().position(|c| c == "_atom_site_label");
                let type_col = col_names.iter().position(|c| c == "_atom_site_type_symbol");
                let fx_col = col_names.iter().position(|c| c == "_atom_site_fract_x");
                let fy_col = col_names.iter().position(|c| c == "_atom_site_fract_y");
                let fz_col = col_names.iter().position(|c| c == "_atom_site_fract_z");
                let occ_col = col_names.iter().position(|c| c == "_atom_site_occupancy");
                let cx_col = col_names.iter().position(|c| c == "_atom_site_Cartn_x");
                let cy_col = col_names.iter().position(|c| c == "_atom_site_Cartn_y");
                let cz_col = col_names.iter().position(|c| c == "_atom_site_Cartn_z");

                let has_frac = fx_col.is_some() && fy_col.is_some() && fz_col.is_some();
                let has_cart = cx_col.is_some() && cy_col.is_some() && cz_col.is_some();

                if let Some(column) = col_names
                    .iter()
                    .position(|c| SYMMETRY_TAGS.contains(&c.as_str()))
                {
                    while j < lines.len() && !ends_loop(lines[j].trim()) {
                        let row = lines[j].trim();
                        let fields = split_cif_fields(row);
                        // `x, y, z` without quotes is split at its spaces.
                        let value = if col_names.len() == 1 {
                            row.trim_matches(['\'', '"']).to_string()
                        } else if column + 1 == col_names.len() {
                            fields.get(column..).unwrap_or_default().join(" ")
                        } else {
                            fields.get(column).copied().unwrap_or_default().to_string()
                        };
                        symmetry.operations.push(value);
                        j += 1;
                    }
                    i = j;
                    continue;
                }

                if !has_frac && !has_cart {
                    // Tag loop without coordinates: not atom sites.
                    i = j;
                    continue;
                }

                // Read data rows
                while j < lines.len() {
                    let data_line = lines[j].trim();
                    if ends_loop(data_line) {
                        break;
                    }

                    let fields: Vec<&str> = split_cif_fields(data_line);
                    if fields.len() < col_names.len() {
                        return Err(format!(
                            "CIF atom row has {} fields but the loop declares {} columns: {}",
                            fields.len(),
                            col_names.len(),
                            data_line
                        ));
                    }

                    let label = label_col.map(|c| fields[c].to_string()).unwrap_or_default();
                    let type_sym = type_col
                        .map(|c| fields[c].to_string())
                        .or_else(|| {
                            // Extract element from label (e.g., "Na1" → "Na")
                            Some(extract_element_from_label(&label))
                        })
                        .unwrap_or_default();

                    let (fx, fy, fz) = if has_frac {
                        (
                            parse_cif_float(fields[fx_col.unwrap()]).ok_or_else(|| {
                                format!("invalid _atom_site_fract_x for '{label}'")
                            })?,
                            parse_cif_float(fields[fy_col.unwrap()]).ok_or_else(|| {
                                format!("invalid _atom_site_fract_y for '{label}'")
                            })?,
                            parse_cif_float(fields[fz_col.unwrap()]).ok_or_else(|| {
                                format!("invalid _atom_site_fract_z for '{label}'")
                            })?,
                        )
                    } else if has_cart {
                        // Will convert below after cell is built
                        (
                            parse_cif_float(fields[cx_col.unwrap()]).ok_or_else(|| {
                                format!("invalid _atom_site_Cartn_x for '{label}'")
                            })?,
                            parse_cif_float(fields[cy_col.unwrap()]).ok_or_else(|| {
                                format!("invalid _atom_site_Cartn_y for '{label}'")
                            })?,
                            parse_cif_float(fields[cz_col.unwrap()]).ok_or_else(|| {
                                format!("invalid _atom_site_Cartn_z for '{label}'")
                            })?,
                        )
                    } else {
                        (0.0, 0.0, 0.0)
                    };

                    let occ = match occ_col {
                        Some(column) => parse_cif_float(fields[column])
                            .ok_or_else(|| format!("invalid _atom_site_occupancy for '{label}'"))?,
                        None => 1.0,
                    };
                    if !occ.is_finite() || occ <= 0.0 || occ > 1.0 {
                        return Err(format!(
                            "occupancy for '{label}' must be in (0, 1], got {occ}"
                        ));
                    }

                    let z = symbol_to_atomic_number(&type_sym);
                    if z == 0 {
                        return Err(format!(
                            "unknown element symbol '{type_sym}' for atom '{label}'"
                        ));
                    }

                    atom_sites.push((
                        CifAtomSite {
                            label,
                            type_symbol: type_sym,
                            atomic_number: z,
                            frac_x: fx,
                            frac_y: fy,
                            frac_z: fz,
                            occupancy: occ,
                        },
                        has_cart && !has_frac,
                    ));

                    j += 1;
                }

                i = j;
                continue;
            }

            i += 1;
            continue;
        }

        i += 1;
    }

    // Validate cell parameters
    let a = a.ok_or("Missing _cell_length_a")?;
    let b = b.ok_or("Missing _cell_length_b")?;
    let c = c.ok_or("Missing _cell_length_c")?;
    let alpha = alpha.unwrap_or(90.0);
    let beta = beta.unwrap_or(90.0);
    let gamma = gamma.unwrap_or(90.0);

    let cell_params = CellParameters {
        a,
        b,
        c,
        alpha,
        beta,
        gamma,
    };
    cell_params.validate()?;
    let cell = UnitCell::from_parameters(&cell_params);

    // Convert Cartesian atom sites to fractional if needed, then normalize
    // the fractional coordinates into [0, 1) (CIFs are frequently written with
    // coordinates outside the cell, e.g. -0.1 or 1.05).
    let atom_sites: Vec<CifAtomSite> = atom_sites
        .into_iter()
        .map(|(mut site, is_cart)| {
            if is_cart {
                let frac = cell.cart_to_frac([site.frac_x, site.frac_y, site.frac_z]);
                site.frac_x = frac[0];
                site.frac_y = frac[1];
                site.frac_z = frac[2];
            }
            let wrapped = UnitCell::wrap_frac([site.frac_x, site.frac_y, site.frac_z]);
            site.frac_x = wrapped[0];
            site.frac_y = wrapped[1];
            site.frac_z = wrapped[2];
            site
        })
        .collect();

    if atom_sites.is_empty() {
        return Err("CIF contains no atom sites".to_string());
    }

    let structure = CifStructure {
        data_block,
        cell,
        cell_params,
        space_group_hm: sg_hm,
        space_group_number: sg_number,
        atom_sites,
    };
    structure.validate()?;
    Ok((structure, symmetry))
}

impl CifStructure {
    /// Validate the cell and atom sites.
    ///
    /// # Errors
    ///
    /// Rejects a degenerate cell, an empty data block, no atoms, empty or
    /// duplicate labels, element symbols that disagree with the atomic number,
    /// elements outside Z=1..=118, non-finite coordinates, or occupancies
    /// outside `(0, 1]`.
    pub fn validate(&self) -> Result<(), String> {
        self.cell_params.validate()?;
        if self.data_block.trim().is_empty() {
            return Err("CIF data block name must not be empty".to_string());
        }
        if self.atom_sites.is_empty() {
            return Err("CIF contains no atom sites".to_string());
        }
        let mut labels = std::collections::HashSet::new();
        for site in &self.atom_sites {
            if site.label.trim().is_empty() {
                return Err("CIF atom label must not be empty".to_string());
            }
            if !labels.insert(site.label.as_str()) {
                return Err(format!("duplicate CIF atom label '{}'", site.label));
            }
            if site.atomic_number == 0 || site.atomic_number > 118 {
                return Err(format!(
                    "atom '{}' has invalid atomic number {}",
                    site.label, site.atomic_number
                ));
            }
            let symbol_z = symbol_to_atomic_number(&site.type_symbol);
            if symbol_z != site.atomic_number {
                return Err(format!(
                    "atom '{}' has type symbol '{}' but atomic number {}",
                    site.label, site.type_symbol, site.atomic_number
                ));
            }
            if !site.frac_x.is_finite() || !site.frac_y.is_finite() || !site.frac_z.is_finite() {
                return Err(format!(
                    "atom '{}' has non-finite fractional coordinates",
                    site.label
                ));
            }
            if !site.occupancy.is_finite() || site.occupancy <= 0.0 || site.occupancy > 1.0 {
                return Err(format!(
                    "atom '{}' has occupancy {} outside (0, 1]",
                    site.label, site.occupancy
                ));
            }
        }
        Ok(())
    }
}

/// Write a CIF-format string from a crystal structure.
pub fn write_cif(structure: &CifStructure) -> String {
    let mut out = String::new();

    out.push_str(&format!("data_{}\n", structure.data_block));
    out.push_str("#\n");

    // Cell parameters
    let p = &structure.cell_params;
    out.push_str(&format!("_cell_length_a                    {:.6}\n", p.a));
    out.push_str(&format!("_cell_length_b                    {:.6}\n", p.b));
    out.push_str(&format!("_cell_length_c                    {:.6}\n", p.c));
    out.push_str(&format!(
        "_cell_angle_alpha                 {:.4}\n",
        p.alpha
    ));
    out.push_str(&format!(
        "_cell_angle_beta                  {:.4}\n",
        p.beta
    ));
    out.push_str(&format!(
        "_cell_angle_gamma                 {:.4}\n",
        p.gamma
    ));
    out.push_str("#\n");

    // Space group
    if let Some(ref hm) = structure.space_group_hm {
        out.push_str(&format!("_symmetry_space_group_name_H-M    '{}'\n", hm));
    }
    if let Some(num) = structure.space_group_number {
        out.push_str(&format!("_symmetry_Int_Tables_number       {}\n", num));
    }
    out.push_str("#\n");

    // Atom sites
    if !structure.atom_sites.is_empty() {
        out.push_str("loop_\n");
        out.push_str("_atom_site_label\n");
        out.push_str("_atom_site_type_symbol\n");
        out.push_str("_atom_site_fract_x\n");
        out.push_str("_atom_site_fract_y\n");
        out.push_str("_atom_site_fract_z\n");
        out.push_str("_atom_site_occupancy\n");
        for site in &structure.atom_sites {
            out.push_str(&format!(
                "{:<8} {:<4} {:.6} {:.6} {:.6} {:.4}\n",
                site.label, site.type_symbol, site.frac_x, site.frac_y, site.frac_z, site.occupancy
            ));
        }
    }

    out.push_str("#END\n");
    out
}

// ─── Helpers ──────────────────────────────────────────────────────────────────

const SYMMETRY_TAGS: [&str; 2] = [
    "_space_group_symop_operation_xyz",
    "_symmetry_equiv_pos_as_xyz",
];

/// The lines of a CIF without the multi-line text fields (between lines that start
/// with `;`), which often hold other files with tags and atoms of their own.
fn lines_without_text_fields(input: &str) -> Vec<&str> {
    let mut inside = false;
    input
        .lines()
        .filter(|line| {
            let delimiter = line.starts_with(';');
            let keep = !inside && !delimiter;
            inside ^= delimiter;
            keep
        })
        .collect()
}

/// Whether a trimmed line ends the rows of a loop.
fn ends_loop(line: &str) -> bool {
    line.is_empty() || line.starts_with(['#', '_']) || line == "loop_" || line.starts_with("data_")
}

/// Extract value part from a CIF tag line: `_tag  value` → `value`.
fn extract_value<'a>(line: &'a str, tag: &str) -> &'a str {
    line[tag.len()..].trim()
}

/// Extract simple (non-quoted) value from a tag line.
fn extract_value_simple(line: &str) -> &str {
    // Find first whitespace after the tag
    if let Some(pos) = line.find(char::is_whitespace) {
        line[pos..].trim()
    } else {
        ""
    }
}

/// Extract possibly-quoted value (strip single quotes).
fn extract_value_quoted(line: &str) -> String {
    let val = extract_value_simple(line);
    val.trim_matches('\'').trim_matches('"').trim().to_string()
}

/// Parse a CIF float, stripping uncertainty notation like "5.640(1)" → 5.640.
fn parse_cif_float(s: &str) -> Option<f64> {
    let s = s.trim();
    if s == "?" || s == "." {
        return None;
    }
    // Strip parenthetical uncertainty: "5.640(1)" → "5.640"
    let clean = if let Some(paren) = s.find('(') {
        &s[..paren]
    } else {
        s
    };
    clean.parse::<f64>().ok()
}

/// Split a CIF data line into fields, respecting quoted strings.
///
/// A quote closes the string only before a blank: `'5'-end'` is one field.
fn split_cif_fields(line: &str) -> Vec<&str> {
    let mut fields = Vec::new();
    let mut rest = line.trim_start();
    while let Some(first) = rest.chars().next() {
        let end = if first == '\'' || first == '"' {
            rest = &rest[1..];
            rest.char_indices()
                .find(|&(k, c)| {
                    c == first && rest[k + 1..].chars().next().is_none_or(char::is_whitespace)
                })
                .map_or(rest.len(), |(k, _)| k)
        } else {
            rest.find(char::is_whitespace).unwrap_or(rest.len())
        };
        fields.push(&rest[..end]);
        // Only a quoted field is followed by its first character again.
        let after = &rest[end..];
        rest = after.strip_prefix(first).unwrap_or(after).trim_start();
    }
    fields
}

/// Extract element symbol from an atom label (e.g., "Na1" → "Na", "Fe2+" → "Fe").
fn extract_element_from_label(label: &str) -> String {
    let mut sym = String::new();
    let mut chars = label.chars();
    if let Some(c) = chars.next() {
        if c.is_ascii_uppercase() {
            sym.push(c);
            if let Some(c2) = chars.next() {
                if c2.is_ascii_lowercase() {
                    sym.push(c2);
                }
            }
        }
    }
    if sym.is_empty() {
        "X".to_string()
    } else {
        sym
    }
}

/// Atomic number of an element symbol, with or without a charge or number after it.
///
/// Returns 0 for an unknown symbol. `D` is hydrogen.
fn symbol_to_atomic_number(symbol: &str) -> u8 {
    let lookup = |s: &str| match s {
        "D" => Some(1),
        _ => element_from_symbol(s),
    };
    lookup(symbol)
        .or_else(|| lookup(&extract_element_from_label(symbol.trim())))
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_nacl_cif() {
        let cif = r#"
data_NaCl
_cell_length_a                    5.640
_cell_length_b                    5.640
_cell_length_c                    5.640
_cell_angle_alpha                 90.000
_cell_angle_beta                  90.000
_cell_angle_gamma                 90.000
_symmetry_space_group_name_H-M    'F m -3 m'
_symmetry_Int_Tables_number       225
#
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1      Na   0.000000 0.000000 0.000000 1.0000
Cl1      Cl   0.500000 0.500000 0.500000 1.0000
"#;
        let structure = parse_cif(cif).unwrap();
        assert_eq!(structure.data_block, "NaCl");
        assert!((structure.cell_params.a - 5.640).abs() < 1e-6);
        assert_eq!(structure.space_group_hm, Some("F m -3 m".to_string()));
        assert_eq!(structure.space_group_number, Some(225));
        assert_eq!(structure.atom_sites.len(), 2);
        assert_eq!(structure.atom_sites[0].type_symbol, "Na");
        assert_eq!(structure.atom_sites[0].atomic_number, 11);
        assert_eq!(structure.atom_sites[1].type_symbol, "Cl");
        assert_eq!(structure.atom_sites[1].atomic_number, 17);
        assert!((structure.atom_sites[1].frac_x - 0.5).abs() < 1e-6);
    }

    #[test]
    fn test_parse_wraps_fractional_coordinates() {
        let cif = r#"
data_Wrap
_cell_length_a 10.0
_cell_length_b 10.0
_cell_length_c 10.0
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1  C  -0.25  1.30  2.75
"#;
        let structure = parse_cif(cif).unwrap();
        let site = &structure.atom_sites[0];
        assert!((site.frac_x - 0.75).abs() < 1e-9, "got {}", site.frac_x);
        assert!((site.frac_y - 0.30).abs() < 1e-9, "got {}", site.frac_y);
        assert!((site.frac_z - 0.75).abs() < 1e-9, "got {}", site.frac_z);
    }

    #[test]
    fn test_parse_mixed_tag_loop() {
        // pormake appends `_atom_type_partial_charge` inside the atom-site
        // loop; the parser used to stop row reading at the first foreign
        // tag and return 0 sites (found by F68 validation).
        let cif = r#"
data_pormake_like
_symmetry_space_group_name_H-M    P1
loop_
_symmetry_equiv_pos_as_xyz
'x, y, z'
_cell_length_a     13.246
_cell_length_b     13.246
_cell_length_c     13.246
_cell_angle_alpha  90.000
_cell_angle_beta   90.000
_cell_angle_gamma  90.000
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_type_partial_charge
Zn0 Zn 0.08475 0.08475 0.08475 0.00000
O4 O 0.00010 0.00010 0.00010 0.00000
"#;
        let structure = parse_cif(cif).unwrap();
        assert_eq!(structure.atom_sites.len(), 2);
        assert_eq!(structure.atom_sites[0].atomic_number, 30);
        assert!((structure.atom_sites[0].frac_x - 0.08475).abs() < 1e-6);
        assert_eq!(structure.atom_sites[1].atomic_number, 8);
    }

    #[test]
    fn test_roundtrip_cif() {
        let original = CifStructure {
            data_block: "test".to_string(),
            cell: UnitCell::from_parameters(&CellParameters {
                a: 10.0,
                b: 10.0,
                c: 10.0,
                alpha: 90.0,
                beta: 90.0,
                gamma: 90.0,
            }),
            cell_params: CellParameters {
                a: 10.0,
                b: 10.0,
                c: 10.0,
                alpha: 90.0,
                beta: 90.0,
                gamma: 90.0,
            },
            space_group_hm: Some("P m -3 m".to_string()),
            space_group_number: Some(221),
            atom_sites: vec![CifAtomSite {
                label: "Fe1".to_string(),
                type_symbol: "Fe".to_string(),
                atomic_number: 26,
                frac_x: 0.0,
                frac_y: 0.0,
                frac_z: 0.0,
                occupancy: 1.0,
            }],
        };

        let cif_text = write_cif(&original);
        let parsed = parse_cif(&cif_text).unwrap();
        assert_eq!(parsed.data_block, "test");
        assert!((parsed.cell_params.a - 10.0).abs() < 1e-4);
        assert_eq!(parsed.atom_sites.len(), 1);
        assert_eq!(parsed.atom_sites[0].type_symbol, "Fe");
        assert_eq!(parsed.atom_sites[0].atomic_number, 26);
    }

    #[test]
    fn test_parse_cif_float_uncertainty() {
        assert_eq!(parse_cif_float("5.640(1)"), Some(5.640));
        assert_eq!(parse_cif_float("90.000"), Some(90.0));
        assert_eq!(parse_cif_float("?"), None);
    }

    #[test]
    fn test_extract_element_from_label() {
        assert_eq!(extract_element_from_label("Na1"), "Na");
        assert_eq!(extract_element_from_label("Fe2+"), "Fe");
        assert_eq!(extract_element_from_label("O3"), "O");
        assert_eq!(extract_element_from_label("C12"), "C");
    }

    #[test]
    fn test_parse_cif_with_oxidation_state_symbols() {
        let cif = r#"
data_FeO
_cell_length_a 4.30
_cell_length_b 4.30
_cell_length_c 4.30
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma 90.0
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 Fe2+ 0.0 0.0 0.0
O1 O2- 0.5 0.5 0.5
"#;
        let parsed = parse_cif(cif).unwrap();
        assert_eq!(parsed.atom_sites.len(), 2);
        assert_eq!(parsed.atom_sites[0].atomic_number, 26);
        assert_eq!(parsed.atom_sites[1].atomic_number, 8);
    }

    fn cif(symmetry: &str, sites: &str) -> String {
        format!(
            "data_x\n_cell_length_a 5.64\n_cell_length_b 5.64\n_cell_length_c 5.64\n{symmetry}\n\
             loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
             _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n{sites}\n"
        )
    }

    const SALT: &str = "Na1 Na 0 0 0 1\nCl1 Cl 0.5 0.5 0.5 1";

    #[test]
    fn rock_salt_expands_to_eight_atoms_and_stays_so() {
        let text = cif("_symmetry_space_group_name_H-M 'F m -3 m'", SALT);
        assert_eq!(parse_cif(&text).unwrap().atom_sites.len(), 2);
        let full = parse_cif_expanded(&text).unwrap();
        let labels: Vec<&str> = full.atom_sites.iter().map(|s| s.label.as_str()).collect();
        assert_eq!(
            labels,
            ["Na1", "Na1_2", "Na1_3", "Na1_4", "Cl1", "Cl1_2", "Cl1_3", "Cl1_4"]
        );
        // The written cell keeps the symbol: expanding again adds nothing.
        let again = parse_cif_expanded(&write_cif(&full)).unwrap();
        assert_eq!(again.atom_sites.len(), 8);
    }

    #[test]
    fn symmetry_operations_are_read_in_every_usual_form() {
        for text in ["x+1/2, -y, x-z", "1/2+X,-Y,X-Z", "+x+0.5 , - y , -z+x"] {
            let operation = parse_symmetry_operation(text).unwrap();
            assert_eq!(operation.rotation, [[1, 0, 0], [0, -1, 0], [1, 0, -1]]);
            assert_eq!(operation.translation, [0.5, 0.0, 0.0]);
        }
        for text in ["x,y", "x,y,", "x,y,w", "x,y,z+1/0", "x,y,z,x"] {
            assert!(parse_symmetry_operation(text).is_err(), "{text}");
        }
        // Loop with a number column, without quotes, and a single value without a loop.
        for symmetry in [
            "loop_\n_symmetry_equiv_pos_site_id\n_symmetry_equiv_pos_as_xyz\n1 x,y,z\n2 '-x, -y, -z'",
            "loop_\n_space_group_symop_operation_xyz\nx, y, z\n-x, -y, -z",
            "_symmetry_equiv_pos_as_xyz '-x, -y, -z'",
        ] {
            let text = cif(symmetry, "C1 C 0.1 0.2 0.3 1");
            assert_eq!(parse_cif_expanded(&text).unwrap().atom_sites.len(), 2);
        }
    }

    #[test]
    fn symmetry_that_is_not_certain_is_an_error() {
        for (symmetry, message) in [
            ("", "no space group"),
            ("_space_group_name_H-M_alt 'P 1 21/z 1'", "not a known"),
            ("_space_group_name_H-M_alt 'P 6'", "does not fit the cell"),
            ("_space_group_IT_number 14", "can be any of: P 1 21/c 1; "),
            (
                "_space_group_name_H-M_alt 'P 1'\n_space_group_IT_number 2",
                "is not group 2",
            ),
        ] {
            let error = parse_cif_expanded(&cif(symmetry, SALT)).unwrap_err();
            assert!(error.contains(message), "{symmetry}: {error}");
        }
        let origin_1 = cif("_space_group_name_H-M_alt 'F d -3 m :1'", "Si1 Si 0 0 0 1");
        assert_eq!(parse_cif_expanded(&origin_1).unwrap().atom_sites.len(), 8);
        let by_number = cif("_space_group_IT_number 225", SALT);
        assert_eq!(parse_cif_expanded(&by_number).unwrap().atom_sites.len(), 8);
    }

    #[test]
    fn the_content_of_the_cell_decides_the_origin() {
        // Silicon at the second origin; at the first one it would have 16 atoms.
        let silicon = |formula: &str| {
            let symmetry = format!("_space_group_name_H-M_alt 'F d -3 m'\n{formula}");
            parse_cif_expanded(&cif(&symmetry, "Si1 Si 0.125 0.125 0.125 1"))
        };
        assert!(silicon("").unwrap_err().contains("F d -3 m:1; F d -3 m:2"));
        let known = "_chemical_formula_sum Si\n_cell_formula_units_Z 8";
        assert_eq!(silicon(known).unwrap().atom_sites.len(), 8);
        let wrong = "_chemical_formula_sum Si\n_cell_formula_units_Z 4";
        assert!(silicon(wrong).unwrap_err().contains("no setting"));
    }

    #[test]
    fn short_and_old_symbols_name_the_same_setting() {
        for (symbol, full) in [
            ("P21/n", "P 1 21/n 1"),
            ("P 2_1/c", "P 1 21/c 1"),
            ("C 2/c", "C 1 2/c 1"),
            ("F m 3 m", "F m -3 m"),
            ("C m c e", "C m c a"),
            ("R -3 m H", "R -3 m:H"),
            ("R-3c:R", "R -3 c:R"),
        ] {
            let found: Vec<&str> = settings_named(Some(symbol), None)
                .into_iter()
                .map(|(full, _)| full)
                .collect();
            assert_eq!(found, [full], "{symbol}");
        }
    }

    #[test]
    fn sites_that_share_a_position_are_kept() {
        let symmetry = "_symmetry_equiv_pos_as_xyz '-x, -y, -z'";
        let mixed = cif(symmetry, "Fe1 Fe2+ 0 0 0 0.4\nFe2 Fe3+ 0 0 0 0.6");
        assert_eq!(parse_cif_expanded(&mixed).unwrap().atom_sites.len(), 2);
        let whole = cif(symmetry, "C1 C .1 .2 .3 1\nC2 C .9 .8 .7 1");
        assert_eq!(parse_cif_expanded(&whole).unwrap().atom_sites.len(), 2);
    }

    #[test]
    fn fields_quotes_and_text_fields() {
        assert_eq!(
            split_cif_fields("a\t'b c'  \"d e\" O5' 'x'-y'"),
            ["a", "b c", "d e", "O5'", "x'-y"]
        );
        // A refinement file kept inside the CIF is not part of the structure.
        let text = cif(
            ";\nloop_\n_cell_length_a 1.0\n;",
            "U1 U 0 0 0 1\nD1 D .5 .5 .5 1",
        );
        let structure = parse_cif(&text).unwrap();
        assert_eq!(structure.cell_params.a, 5.64);
        let z: Vec<u8> = structure
            .atom_sites
            .iter()
            .map(|s| s.atomic_number)
            .collect();
        assert_eq!(z, [92, 1]);
    }
}
