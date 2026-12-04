//! XYZ reader and writer with extended-XYZ support.
//!
//! Plain XYZ files contain an atom count, a comment line and one
//! `symbol x y z` line per atom. Extended XYZ (EXTXYZ) encodes metadata in the
//! comment line:
//!
//! ```text
//! Lattice="a1 a2 a3 b1 b2 b3 c1 c2 c3" Properties=species:S:1:pos:R:3:forces:R:3:charges:R:1 energy=-1.0 pbc="T T T"
//! ```
//!
//! The reader accepts the `Lattice` 3×3 row-major form and the nine-value
//! `a b c alpha beta gamma` alternative, arbitrary `Properties` column order,
//! atomic-number species, and optional forces/charges. The writer always emits
//! the extended form when the structure carries forces, charges, a cell or
//! properties, and plain XYZ otherwise.

use crate::error::SciFormError;
use crate::graph::BondOrder;

use super::{element_from_symbol, element_symbol, AtomRecord, Cell, Structure};

/// Read a single XYZ frame (the first frame of a multi-frame file).
pub fn read_xyz(input: &str) -> Result<Structure, SciFormError> {
    let normalized = input.replace("\r\n", "\n").replace('\r', "\n");
    let mut lines = normalized.split('\n');
    let count_line = lines
        .next()
        .ok_or_else(|| SciFormError::parse("XYZ input is empty"))?;
    let atom_count: usize = count_line
        .trim()
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid XYZ atom count {count_line:?}")))?;
    if atom_count == 0 {
        return Err(SciFormError::parse("XYZ frame declares zero atoms"));
    }
    let comment = lines
        .next()
        .ok_or_else(|| SciFormError::parse("XYZ file is missing its comment line"))?;
    let metadata = parse_comment(comment)?;
    let elements = metadata
        .properties
        .get("Properties")
        .map(|value| parse_properties(value))
        .transpose()?;
    let mut structure = Structure::new();
    structure.title = metadata.title.clone();
    structure.cell = metadata.cell;
    structure.properties = metadata
        .properties
        .iter()
        .filter(|(key, _)| {
            key.as_str() != "Properties" && key.as_str() != "Lattice" && key.as_str() != "pbc"
        })
        .map(|(key, value)| (key.clone(), value.clone()))
        .collect();
    for index in 0..atom_count {
        let line = lines.next().ok_or_else(|| {
            SciFormError::parse(format!(
                "truncated XYZ frame: expected {atom_count} atoms, found {index}"
            ))
        })?;
        if line.trim().is_empty() {
            return Err(SciFormError::parse(format!(
                "truncated XYZ frame: atom {} is blank",
                index + 1
            )));
        }
        if let Some(properties) = &elements {
            let fields: Vec<&str> = line.split_whitespace().collect();
            let mut cursor = 0usize;
            let mut atom = AtomRecord::new(1, [0.0; 3]);
            let mut has_position = false;
            let mut seen = std::collections::BTreeSet::new();
            for property in properties {
                let width = property.columns;
                if !seen.insert(property.name.clone()) {
                    return Err(SciFormError::parse(format!(
                        "duplicate XYZ property {:?}",
                        property.name
                    )));
                }
                if cursor + width > fields.len() {
                    return Err(SciFormError::parse(format!(
                        "atom {} has fewer columns than Properties declares",
                        index + 1
                    )));
                }
                let values = &fields[cursor..cursor + width];
                cursor += width;
                match property.name.as_str() {
                    "species" | "element" | "symbol" => {
                        let text = values[0];
                        atom.element = parse_species(text)?;
                    }
                    "pos" | "positions" => {
                        if width != 3 {
                            return Err(SciFormError::parse("pos property must have width 3"));
                        }
                        atom.position = [
                            parse_number(values[0], "x")?,
                            parse_number(values[1], "y")?,
                            parse_number(values[2], "z")?,
                        ];
                        has_position = true;
                    }
                    "forces" | "force" => {
                        if width != 3 {
                            return Err(SciFormError::parse("forces property must have width 3"));
                        }
                        atom.force = Some([
                            parse_number(values[0], "force x")?,
                            parse_number(values[1], "force y")?,
                            parse_number(values[2], "force z")?,
                        ]);
                    }
                    "charges" | "charge" => {
                        if width != 1 {
                            return Err(SciFormError::parse("charges property must have width 1"));
                        }
                        atom.partial_charge = Some(parse_number(values[0], "charge")?);
                    }
                    "Z" | "atomic_number" => {
                        if width != 1 {
                            return Err(SciFormError::parse("Z property must have width 1"));
                        }
                        atom.element = values[0]
                            .parse::<u8>()
                            .map_err(|_| SciFormError::parse("invalid atomic number in XYZ"))?;
                    }
                    _ => {}
                }
            }
            if !has_position {
                return Err(SciFormError::parse(
                    "XYZ Properties line does not declare a pos column",
                ));
            }
            structure.atoms.push(atom);
        } else {
            let mut fields = line.split_whitespace();
            let symbol = fields.next().ok_or_else(|| {
                SciFormError::parse(format!("atom {} has no element symbol", index + 1))
            })?;
            let element = parse_species(symbol)?;
            let x = parse_number(
                fields
                    .next()
                    .ok_or_else(|| SciFormError::parse("atom is missing x"))?,
                "x",
            )?;
            let y = parse_number(
                fields
                    .next()
                    .ok_or_else(|| SciFormError::parse("atom is missing y"))?,
                "y",
            )?;
            let z = parse_number(
                fields
                    .next()
                    .ok_or_else(|| SciFormError::parse("atom is missing z"))?,
                "z",
            )?;
            structure.atoms.push(AtomRecord::new(element, [x, y, z]));
        }
    }
    structure.validate()?;
    Ok(structure)
}

/// Write a single XYZ frame, extended when the structure needs it.
pub fn write_xyz(structure: &Structure) -> Result<String, SciFormError> {
    structure.validate()?;
    let extended = structure.cell.is_some()
        || !structure.properties.is_empty()
        || structure
            .atoms
            .iter()
            .any(|atom| atom.force.is_some() || atom.partial_charge.is_some());
    let mut out = String::new();
    out.push_str(&format!("{}\n", structure.atoms.len()));
    if extended {
        let mut keys = Vec::new();
        if let Some(cell) = structure.cell {
            let matrix = cell.matrix();
            keys.push(format!(
                "Lattice=\"{:.10} {:.10} {:.10} {:.10} {:.10} {:.10} {:.10} {:.10} {:.10}\"",
                matrix[0][0],
                matrix[0][1],
                matrix[0][2],
                matrix[1][0],
                matrix[1][1],
                matrix[1][2],
                matrix[2][0],
                matrix[2][1],
                matrix[2][2],
            ));
            keys.push("pbc=\"T T T\"".to_string());
        }
        let mut properties = vec!["species:S:1".to_string(), "pos:R:3".to_string()];
        if structure.atoms.iter().any(|atom| atom.force.is_some()) {
            properties.push("forces:R:3".to_string());
        }
        if structure
            .atoms
            .iter()
            .any(|atom| atom.partial_charge.is_some())
        {
            properties.push("charges:R:1".to_string());
        }
        keys.push(format!("Properties={}", properties.join(":")));
        if let Some(title) = &structure.title {
            keys.push(format!("title=\"{}\"", title.replace('"', "'")));
        }
        for (key, value) in &structure.properties {
            keys.push(format!(
                "{}=\"{}\"",
                key.replace(|c: char| c.is_whitespace() || c == '=', "_"),
                value.replace('"', "'")
            ));
        }
        out.push_str(&keys.join(" "));
        out.push('\n');
        for atom in &structure.atoms {
            out.push_str(&format!(
                "{} {:.10} {:.10} {:.10}",
                element_symbol(atom.element),
                atom.position[0],
                atom.position[1],
                atom.position[2]
            ));
            if structure.atoms.iter().any(|atom| atom.force.is_some()) {
                let force = atom.force.unwrap_or([0.0; 3]);
                out.push_str(&format!(
                    " {:.10} {:.10} {:.10}",
                    force[0], force[1], force[2]
                ));
            }
            if structure
                .atoms
                .iter()
                .any(|atom| atom.partial_charge.is_some())
            {
                out.push_str(&format!(" {:.10}", atom.partial_charge.unwrap_or(0.0)));
            }
            out.push('\n');
        }
    } else {
        out.push_str(structure.title.as_deref().unwrap_or("sci-form"));
        out.push('\n');
        for atom in &structure.atoms {
            out.push_str(&format!(
                "{} {:.10} {:.10} {:.10}\n",
                element_symbol(atom.element),
                atom.position[0],
                atom.position[1],
                atom.position[2]
            ));
        }
    }
    Ok(out)
}

struct PropertyColumn {
    name: String,
    columns: usize,
}

struct XyzMetadata {
    title: Option<String>,
    cell: Option<Cell>,
    properties: std::collections::BTreeMap<String, String>,
}

fn parse_comment(comment: &str) -> Result<XyzMetadata, SciFormError> {
    let mut metadata = XyzMetadata {
        title: None,
        cell: None,
        properties: std::collections::BTreeMap::new(),
    };
    // Tokenise key="value" / key=value / bare words. Bare words form a title.
    let mut rest = comment.trim();
    let mut title_words = Vec::new();
    while !rest.is_empty() {
        if let Some(quote_start) = rest.find('=') {
            let key = rest[..quote_start].trim();
            let after = &rest[quote_start + 1..];
            if key.is_empty() {
                title_words.push(rest);
                break;
            }
            if let Some(stripped) = after.strip_prefix('"') {
                if let Some(end) = stripped.find('"') {
                    metadata
                        .properties
                        .insert(key.to_string(), stripped[..end].to_string());
                    rest = stripped[end + 1..].trim_start();
                    continue;
                }
                return Err(SciFormError::parse("unterminated quoted XYZ comment value"));
            }
            let end = after.find(char::is_whitespace).unwrap_or(after.len());
            metadata
                .properties
                .insert(key.to_string(), after[..end].to_string());
            rest = after[end..].trim_start();
        } else {
            title_words.push(rest);
            break;
        }
    }
    if !title_words.is_empty() {
        metadata.title = Some(title_words.join(" "));
    }
    if let Some(lattice) = metadata.properties.get("Lattice") {
        let values: Vec<f64> = lattice
            .split_whitespace()
            .map(|value| value.parse::<f64>())
            .collect::<Result<_, _>>()
            .map_err(|_| SciFormError::parse("invalid Lattice values in XYZ comment"))?;
        match values.len() {
            9 => {
                let matrix = [
                    [values[0], values[1], values[2]],
                    [values[3], values[4], values[5]],
                    [values[6], values[7], values[8]],
                ];
                metadata.cell = Some(cell_from_matrix(matrix)?);
            }
            6 => {
                metadata.cell = Some(Cell::new(
                    [values[0], values[1], values[2]],
                    [values[3], values[4], values[5]],
                )?);
            }
            _ => {
                return Err(SciFormError::parse(
                    "Lattice must contain 6 (a b c alpha beta gamma) or 9 (3x3) values",
                ))
            }
        }
    }
    Ok(metadata)
}

fn cell_from_matrix(matrix: [[f64; 3]; 3]) -> Result<Cell, SciFormError> {
    let a = vector_norm(matrix[0]);
    let b = vector_norm(matrix[1]);
    let c = vector_norm(matrix[2]);
    let angle = |u: [f64; 3], v: [f64; 3]| {
        let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        (dot / (vector_norm(u) * vector_norm(v)))
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    Cell::new(
        [a, b, c],
        [
            angle(matrix[1], matrix[2]),
            angle(matrix[0], matrix[2]),
            angle(matrix[0], matrix[1]),
        ],
    )
}

fn vector_norm(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn parse_properties(value: &str) -> Result<Vec<PropertyColumn>, SciFormError> {
    let fields: Vec<&str> = value.split(':').collect();
    if !fields.len().is_multiple_of(3) {
        return Err(SciFormError::parse(
            "XYZ Properties must be name:type:columns triples",
        ));
    }
    let mut columns = Vec::new();
    for triple in fields.chunks(3) {
        let width: usize = triple[2]
            .parse()
            .map_err(|_| SciFormError::parse("invalid XYZ property column width"))?;
        if width == 0 || width > 9 {
            return Err(SciFormError::parse(
                "XYZ property column width must be 1..=9",
            ));
        }
        columns.push(PropertyColumn {
            name: triple[0].to_string(),
            columns: width,
        });
    }
    Ok(columns)
}

fn parse_species(text: &str) -> Result<u8, SciFormError> {
    if let Ok(z) = text.parse::<u8>() {
        if (1..=118).contains(&z) {
            return Ok(z);
        }
    }
    element_from_symbol(text)
        .ok_or_else(|| SciFormError::parse(format!("unknown XYZ element symbol {text:?}")))
}

fn parse_number(text: &str, what: &str) -> Result<f64, SciFormError> {
    let value: f64 = text
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid XYZ {what} value {text:?}")))?;
    if !value.is_finite() {
        return Err(SciFormError::parse(format!("non-finite XYZ {what} value")));
    }
    Ok(value)
}

// Keep the bond-order import referenced even though XYZ carries no bonds;
// `BondOrder` is re-exported from this module's parent and used by callers
// that convert an XYZ structure into a MOL record.
const _: Option<BondOrder> = None;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plain_xyz_round_trip() {
        let structure = Structure::from_flat(
            &[8, 1, 1],
            &[[0.0; 3], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
        )
        .unwrap();
        let text = write_xyz(&structure).unwrap();
        let parsed = read_xyz(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 3);
        assert_eq!(parsed.elements(), vec![8, 1, 1]);
        assert!((parsed.atoms[1].position[0] - 0.757).abs() < 1e-9);
    }

    #[test]
    fn extended_xyz_round_trip() {
        let mut structure = Structure::from_flat(&[6, 6], &[[0.0; 3], [1.4, 0.0, 0.0]]).unwrap();
        structure.cell = Some(Cell::new([10.0, 11.0, 12.0], [90.0, 90.0, 90.0]).unwrap());
        structure.atoms[0].force = Some([0.1, 0.2, 0.3]);
        structure.atoms[1].partial_charge = Some(-0.25);
        let text = write_xyz(&structure).unwrap();
        assert!(text.contains("Lattice="));
        let parsed = read_xyz(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 2);
        assert!(parsed.cell.is_some());
        assert_eq!(parsed.atoms[0].force, Some([0.1, 0.2, 0.3]));
        assert_eq!(parsed.atoms[1].partial_charge, Some(-0.25));
    }

    #[test]
    fn truncated_xyz_is_an_error() {
        assert!(read_xyz("3\nwater\nO 0 0 0\nH 0 1 0\n").is_err());
        assert!(read_xyz("x\nwater\n").is_err());
        assert!(read_xyz("").is_err());
    }
}
