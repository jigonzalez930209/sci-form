//! mmCIF (macromolecular CIF) reader and writer.
//!
//! The reader handles the `_atom_site` loop in Cartesian or fractional
//! coordinates, the `_cell_*` parameters (including uncertainty notation such
//! as `10.123(4)`), and `_geom_bond` loops. Quoted and semicolon-delimited
//! multi-line values are tokenised according to the CIF grammar. The writer
//! emits a minimal, spec-compliant data block.

use crate::error::SciFormError;
use crate::graph::BondOrder;

use super::{element_from_symbol, element_symbol, AtomRecord, BondRecord, Cell, Structure};

/// Read the first data block of an mmCIF document.
pub fn read_mmcif(input: &str) -> Result<Structure, SciFormError> {
    if input.trim().is_empty() {
        return Err(SciFormError::parse("mmCIF input is empty"));
    }
    let tokens = tokenize(input)?;
    let mut index = 0;
    let mut data_name: Option<String> = None;
    let mut cell = [None; 6];
    let mut atoms: Vec<AtomRecord> = Vec::new();
    let mut labels: std::collections::BTreeMap<String, usize> = std::collections::BTreeMap::new();
    let mut label_to_index: std::collections::BTreeMap<String, usize> =
        std::collections::BTreeMap::new();
    let mut bonds: Vec<(String, String)> = Vec::new();

    while index < tokens.len() {
        let token = &tokens[index];
        if let Some(name) = token.strip_prefix("data_") {
            if data_name.is_none() {
                data_name = Some(name.to_string());
            }
            index += 1;
            continue;
        }
        if token.eq_ignore_ascii_case("loop_") {
            index += 1;
            let mut headers = Vec::new();
            while index < tokens.len() && tokens[index].starts_with('_') {
                headers.push(tokens[index].to_ascii_lowercase());
                index += 1;
            }
            if headers.is_empty() {
                return Err(SciFormError::parse("mmCIF loop_ without column names"));
            }
            let mut rows = Vec::new();
            while index < tokens.len()
                && !tokens[index].starts_with('_')
                && !tokens[index].starts_with("loop_")
                && !tokens[index].starts_with("data_")
                && !tokens[index].eq_ignore_ascii_case("stop_")
            {
                if index + headers.len() > tokens.len() {
                    return Err(SciFormError::parse(
                        "truncated mmCIF loop: row has fewer values than columns",
                    ));
                }
                rows.push(tokens[index..index + headers.len()].to_vec());
                index += headers.len();
            }
            if index < tokens.len() && tokens[index].eq_ignore_ascii_case("stop_") {
                index += 1;
            }
            process_loop(
                &headers,
                &rows,
                &mut atoms,
                &mut labels,
                &mut label_to_index,
                &mut bonds,
                &mut cell,
            )?;
            continue;
        }
        if token.starts_with('_') {
            let key = token.to_ascii_lowercase();
            index += 1;
            let value = tokens
                .get(index)
                .ok_or_else(|| SciFormError::parse(format!("mmCIF tag {key} has no value")))?
                .clone();
            index += 1;
            if let Some(slot) = cell_slot(&key) {
                cell[slot] = Some(parse_cif_number(&value)?);
            }
            if key == "_cell_volume" {
                // Kept for round-trip metadata; the value is derived on write.
                let _ = parse_cif_number(&value)?;
            }
            continue;
        }
        index += 1;
    }

    if atoms.is_empty() {
        return Err(SciFormError::parse(
            "mmCIF file contains no _atom_site records",
        ));
    }
    let mut structure = Structure::new();
    structure.title = data_name;
    if cell.iter().all(Option::is_some) {
        structure.cell = Some(Cell::new(
            [cell[0].unwrap(), cell[1].unwrap(), cell[2].unwrap()],
            [cell[3].unwrap(), cell[4].unwrap(), cell[5].unwrap()],
        )?);
    }
    structure.atoms = atoms;
    for (a, b) in bonds {
        let (Some(&a), Some(&b)) = (label_to_index.get(&a), label_to_index.get(&b)) else {
            return Err(SciFormError::parse(format!(
                "mmCIF bond references unknown atom labels {a:?} or {b:?}"
            )));
        };
        if a == b
            || structure
                .bonds
                .iter()
                .any(|bond| (bond.a == a && bond.b == b) || (bond.a == b && bond.b == a))
        {
            continue;
        }
        structure.bonds.push(BondRecord {
            a,
            b,
            order: BondOrder::Single,
        });
    }
    structure.validate()?;
    Ok(structure)
}

fn process_loop(
    headers: &[String],
    rows: &[Vec<String>],
    atoms: &mut Vec<AtomRecord>,
    _labels: &mut std::collections::BTreeMap<String, usize>,
    label_to_index: &mut std::collections::BTreeMap<String, usize>,
    bonds: &mut Vec<(String, String)>,
    cell: &mut [Option<f64>; 6],
) -> Result<(), SciFormError> {
    let column = |name: &str| headers.iter().position(|header| header == name);
    if headers
        .iter()
        .any(|header| header.starts_with("_atom_site."))
    {
        let symbol_col = column("_atom_site.type_symbol");
        let label_col = column("_atom_site.label_atom_id");
        let x_col = column("_atom_site.cartn_x");
        let y_col = column("_atom_site.cartn_y");
        let z_col = column("_atom_site.cartn_z");
        let fx_col = column("_atom_site.fract_x");
        let fy_col = column("_atom_site.fract_y");
        let fz_col = column("_atom_site.fract_z");
        if x_col.is_none() && fx_col.is_none() {
            return Err(SciFormError::parse(
                "_atom_site loop has neither Cartesian nor fractional coordinates",
            ));
        }
        let residue_name_col =
            column("_atom_site.label_comp_id").or_else(|| column("_atom_site.auth_comp_id"));
        let residue_seq_col =
            column("_atom_site.label_seq_id").or_else(|| column("_atom_site.auth_seq_id"));
        let chain_col =
            column("_atom_site.auth_asym_id").or_else(|| column("_atom_site.label_asym_id"));
        let charge_col = column("_atom_site.charge");
        for row in rows {
            let label = label_col
                .and_then(|col| row.get(col))
                .filter(|value| value.as_str() != "?" && value.as_str() != ".")
                .cloned()
                .unwrap_or_else(|| format!("atom_{}", atoms.len() + 1));
            let symbol = symbol_col
                .and_then(|col| row.get(col))
                .filter(|value| value.as_str() != "?" && value.as_str() != ".")
                .cloned()
                .or_else(|| {
                    let candidate = label.trim_matches(|c: char| c.is_ascii_digit());
                    Some(candidate.to_string())
                })
                .ok_or_else(|| SciFormError::parse("mmCIF atom has no type_symbol"))?;
            let element = element_from_symbol(&symbol).ok_or_else(|| {
                SciFormError::parse(format!("mmCIF atom has unknown element {symbol:?}"))
            })?;
            let mut position = [0.0; 3];
            if let (Some(x), Some(y), Some(z)) = (x_col, y_col, z_col) {
                position = [
                    parse_cif_number(&row[x])?,
                    parse_cif_number(&row[y])?,
                    parse_cif_number(&row[z])?,
                ];
            } else if let (Some(x), Some(y), Some(z)) = (fx_col, fy_col, fz_col) {
                if !cell.iter().all(Option::is_some) {
                    return Err(SciFormError::parse(
                        "fractional _atom_site coordinates require complete _cell_ parameters",
                    ));
                }
                let cell = Cell::new(
                    [cell[0].unwrap(), cell[1].unwrap(), cell[2].unwrap()],
                    [cell[3].unwrap(), cell[4].unwrap(), cell[5].unwrap()],
                )?;
                position = cell.fractional_to_cartesian([
                    parse_cif_number(&row[x])?,
                    parse_cif_number(&row[y])?,
                    parse_cif_number(&row[z])?,
                ]);
            }
            let mut atom = AtomRecord::new(element, position);
            atom.name = Some(label.clone());
            atom.residue_name = residue_name_col
                .and_then(|col| row.get(col))
                .filter(|value| value.as_str() != "?" && value.as_str() != ".")
                .cloned();
            atom.residue_seq = residue_seq_col
                .and_then(|col| row.get(col))
                .and_then(|value| value.parse().ok());
            atom.chain_id = chain_col
                .and_then(|col| row.get(col))
                .filter(|value| value.as_str() != "?" && value.as_str() != ".")
                .cloned();
            atom.formal_charge = charge_col
                .and_then(|col| row.get(col))
                .and_then(|value| parse_cif_number(value).ok())
                .map(|value| value.round() as i32)
                .unwrap_or(0);
            let index = atoms.len();
            label_to_index.insert(label.clone(), index);
            label_to_index
                .entry(format!(
                    "{}:{}",
                    atom.chain_id.clone().unwrap_or_default(),
                    label
                ))
                .or_insert(index);
            atoms.push(atom);
        }
    } else if headers
        .iter()
        .any(|header| header.starts_with("_geom_bond."))
    {
        let a_col = column("_geom_bond.atom_site_label_1")
            .or_else(|| column("_geom_bond.atom_site_auth_atom_id_1"));
        let b_col = column("_geom_bond.atom_site_label_2")
            .or_else(|| column("_geom_bond.atom_site_auth_atom_id_2"));
        if let (Some(a_col), Some(b_col)) = (a_col, b_col) {
            for row in rows {
                let a = row.get(a_col).cloned().unwrap_or_default();
                let b = row.get(b_col).cloned().unwrap_or_default();
                if !a.is_empty() && !b.is_empty() {
                    bonds.push((a, b));
                }
            }
        }
    }
    Ok(())
}

fn cell_slot(key: &str) -> Option<usize> {
    match key {
        "_cell_length_a" => Some(0),
        "_cell_length_b" => Some(1),
        "_cell_length_c" => Some(2),
        "_cell_angle_alpha" => Some(3),
        "_cell_angle_beta" => Some(4),
        "_cell_angle_gamma" => Some(5),
        _ => None,
    }
}

fn parse_cif_number(value: &str) -> Result<f64, SciFormError> {
    let value = value.trim();
    if value == "?" || value == "." {
        return Err(SciFormError::parse("mmCIF numeric field is unknown"));
    }
    // Uncertainty notation: 10.123(4) or 10.1234(12); the parenthesised
    // digits are the standard uncertainty and do not change the value.
    let value = match value.find('(') {
        Some(open) => {
            if value.ends_with(')') {
                &value[..open]
            } else {
                return Err(SciFormError::parse(format!(
                    "malformed mmCIF uncertainty {value:?}"
                )));
            }
        }
        None => value,
    };
    let parsed: f64 = value
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid mmCIF number {value:?}")))?;
    if !parsed.is_finite() {
        return Err(SciFormError::parse("non-finite mmCIF number"));
    }
    Ok(parsed)
}

/// Write an mmCIF data block with `_atom_site` and `_geom_bond` loops.
pub fn write_mmcif(structure: &Structure) -> Result<String, SciFormError> {
    structure.validate()?;
    let name = sanitize_data_name(structure.title.as_deref().unwrap_or("sci_form"));
    let mut out = format!("data_{name}\n#\n");
    if let Some(cell) = structure.cell {
        out.push_str(&format!("_cell_length_a {:.4}\n", cell.lengths[0]));
        out.push_str(&format!("_cell_length_b {:.4}\n", cell.lengths[1]));
        out.push_str(&format!("_cell_length_c {:.4}\n", cell.lengths[2]));
        out.push_str(&format!("_cell_angle_alpha {:.4}\n", cell.angles[0]));
        out.push_str(&format!("_cell_angle_beta {:.4}\n", cell.angles[1]));
        out.push_str(&format!("_cell_angle_gamma {:.4}\n", cell.angles[2]));
        out.push_str("#\n");
    }
    out.push_str("loop_\n");
    out.push_str("_atom_site.label_atom_id\n");
    out.push_str("_atom_site.type_symbol\n");
    out.push_str("_atom_site.label_comp_id\n");
    out.push_str("_atom_site.label_seq_id\n");
    out.push_str("_atom_site.auth_asym_id\n");
    out.push_str("_atom_site.Cartn_x\n");
    out.push_str("_atom_site.Cartn_y\n");
    out.push_str("_atom_site.Cartn_z\n");
    out.push_str("_atom_site.charge\n");
    for (index, atom) in structure.atoms.iter().enumerate() {
        let label = atom
            .name
            .clone()
            .unwrap_or_else(|| format!("{}{}", element_symbol(atom.element), index + 1));
        out.push_str(&format!(
            "{} {} {} {} {} {:.6} {:.6} {:.6} {}\n",
            quote_cif(&label),
            element_symbol(atom.element),
            quote_cif(atom.residue_name.as_deref().unwrap_or("MOL")),
            atom.residue_seq.unwrap_or(1),
            quote_cif(atom.chain_id.as_deref().unwrap_or("A")),
            atom.position[0],
            atom.position[1],
            atom.position[2],
            atom.formal_charge,
        ));
    }
    out.push_str("#\n");
    if !structure.bonds.is_empty() {
        out.push_str("loop_\n");
        out.push_str("_geom_bond.atom_site_label_1\n");
        out.push_str("_geom_bond.atom_site_label_2\n");
        out.push_str("_geom_bond.distance\n");
        for bond in &structure.bonds {
            let a = structure.atoms[bond.a].name.clone().unwrap_or_else(|| {
                format!(
                    "{}{}",
                    element_symbol(structure.atoms[bond.a].element),
                    bond.a + 1
                )
            });
            let b = structure.atoms[bond.b].name.clone().unwrap_or_else(|| {
                format!(
                    "{}{}",
                    element_symbol(structure.atoms[bond.b].element),
                    bond.b + 1
                )
            });
            let pa = structure.atoms[bond.a].position;
            let pb = structure.atoms[bond.b].position;
            let distance =
                ((pa[0] - pb[0]).powi(2) + (pa[1] - pb[1]).powi(2) + (pa[2] - pb[2]).powi(2))
                    .sqrt();
            out.push_str(&format!(
                "{} {} {:.4}\n",
                quote_cif(&a),
                quote_cif(&b),
                distance
            ));
        }
        out.push_str("#\n");
    }
    Ok(out)
}

fn quote_cif(value: &str) -> String {
    if value.is_empty() {
        return "?".to_string();
    }
    if value
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.' | '+' | '/'))
    {
        value.to_string()
    } else if value.contains('\'') {
        format!("\"{value}\"")
    } else {
        format!("'{value}'")
    }
}

fn sanitize_data_name(name: &str) -> String {
    let mut out: String = name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if out.is_empty() {
        out.push_str("sci_form");
    }
    out
}

/// CIF tokenizer with support for quoted values, semicolon text fields,
/// comments (`#`) and CRLF line endings.
fn tokenize(input: &str) -> Result<Vec<String>, SciFormError> {
    let normalized = input.replace("\r\n", "\n").replace('\r', "\n");
    let mut tokens = Vec::new();
    let mut lines = normalized.split('\n').peekable();
    while let Some(line) = lines.next() {
        if let Some(text) = line.strip_prefix(';') {
            let mut value = String::from(text);
            let mut closed = false;
            for next in lines.by_ref() {
                if let Some(stripped) = next.strip_prefix(';') {
                    if !stripped.trim().is_empty() {
                        return Err(SciFormError::parse(
                            "mmCIF semicolon text field has trailing content after the closing semicolon",
                        ));
                    }
                    closed = true;
                    break;
                }
                value.push('\n');
                value.push_str(next);
            }
            if !closed {
                return Err(SciFormError::parse(
                    "unterminated mmCIF semicolon text field",
                ));
            }
            tokens.push(value.trim_start_matches('\n').to_string());
            continue;
        }
        let mut chars = line.chars().peekable();
        while let Some(&c) = chars.peek() {
            if c.is_whitespace() {
                chars.next();
                continue;
            }
            if c == '#' {
                break;
            }
            if c == '\'' || c == '"' {
                chars.next();
                let mut value = String::new();
                let mut closed = false;
                for next in chars.by_ref() {
                    if next == c {
                        closed = true;
                        break;
                    }
                    value.push(next);
                }
                if !closed {
                    return Err(SciFormError::parse("unterminated mmCIF quoted value"));
                }
                if chars.peek().is_some_and(|next| !next.is_whitespace()) {
                    return Err(SciFormError::parse(
                        "mmCIF quoted value is followed by non-whitespace",
                    ));
                }
                tokens.push(value);
                continue;
            }
            let mut value = String::new();
            while let Some(&next) = chars.peek() {
                if next.is_whitespace() {
                    break;
                }
                value.push(next);
                chars.next();
            }
            tokens.push(value);
        }
    }
    Ok(tokens)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mmcif_round_trip() {
        let mut structure =
            Structure::from_flat(&[6, 8], &[[0.0, 0.0, 0.0], [1.43, 0.0, 0.0]]).unwrap();
        structure.title = Some("test".into());
        structure.atoms[0].name = Some("C1".into());
        structure.atoms[1].name = Some("O1".into());
        structure.atoms[1].formal_charge = -1;
        structure.bonds.push(BondRecord {
            a: 0,
            b: 1,
            order: BondOrder::Double,
        });
        let text = write_mmcif(&structure).unwrap();
        let parsed = read_mmcif(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 2);
        assert_eq!(parsed.bonds.len(), 1);
        assert_eq!(parsed.atoms[1].formal_charge, -1);
        assert!((parsed.atoms[1].position[0] - 1.43).abs() < 1e-6);
    }

    #[test]
    fn fractional_coordinates_use_cell() {
        let text = "data_x\n_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\nloop_\n_atom_site.label_atom_id\n_atom_site.type_symbol\n_atom_site.fract_x\n_atom_site.fract_y\n_atom_site.fract_z\nC1 C 0.5 0.5 0.5\n#\n";
        let parsed = read_mmcif(text).unwrap();
        assert!((parsed.atoms[0].position[0] - 5.0).abs() < 1e-9);
    }

    #[test]
    fn uncertainties_are_parsed() {
        assert_eq!(parse_cif_number("10.123(4)").unwrap(), 10.123);
        assert!(parse_cif_number("10.123(4").is_err());
        assert!(parse_cif_number("?").is_err());
    }

    #[test]
    fn truncated_loop_is_an_error() {
        let text = "data_x\nloop_\n_atom_site.label_atom_id\n_atom_site.type_symbol\nC1\n";
        assert!(read_mmcif(text).is_err());
    }
}
