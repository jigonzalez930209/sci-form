//! PDB reader and writer.
//!
//! Supports `ATOM`/`HETATM`, `CONECT`, `MODEL`/`ENDMDL` and `CRYST1`. Only the
//! first model is returned; the number of models in the file is recorded in
//! the `pdb_models` property. Element symbols are read from columns 77–78 when
//! present and derived from the atom name otherwise (the usual PDB fallback).

use crate::error::SciFormError;
use crate::graph::BondOrder;

use super::{element_from_symbol, element_symbol, AtomRecord, BondRecord, Cell, Structure};

/// Read the first model of a PDB document.
pub fn read_pdb(input: &str) -> Result<Structure, SciFormError> {
    if input.trim().is_empty() {
        return Err(SciFormError::parse("PDB input is empty"));
    }
    let mut structure = Structure::new();
    let mut serial_to_index: std::collections::BTreeMap<usize, usize> =
        std::collections::BTreeMap::new();
    let mut pending_conect: Vec<(usize, usize)> = Vec::new();
    let mut model_count = 0usize;
    let mut first_model_closed = false;
    let mut saw_atom = false;

    for (line_number, line) in input.replace("\r\n", "\n").split('\n').enumerate() {
        let record = line.get(0..6).unwrap_or("").trim();
        match record {
            "MODEL" => {
                model_count += 1;
                if model_count > 1 {
                    first_model_closed = true;
                }
            }
            "ENDMDL" => {
                if saw_atom {
                    first_model_closed = true;
                }
            }
            "CRYST1" => {
                let a = parse_column_f64(line, 6, 15, "CRYST1 a", line_number)?;
                let b = parse_column_f64(line, 15, 24, "CRYST1 b", line_number)?;
                let c = parse_column_f64(line, 24, 33, "CRYST1 c", line_number)?;
                let alpha = parse_column_f64(line, 33, 40, "CRYST1 alpha", line_number)?;
                let beta = parse_column_f64(line, 40, 47, "CRYST1 beta", line_number)?;
                let gamma = parse_column_f64(line, 47, 54, "CRYST1 gamma", line_number)?;
                structure.cell = Some(Cell::new([a, b, c], [alpha, beta, gamma])?);
            }
            "ATOM" | "HETATM" if !first_model_closed => {
                if structure.atoms.len() >= 999_999 {
                    return Err(SciFormError::parse(
                        "PDB file has an unreasonable number of atoms",
                    ));
                }
                let serial = parse_column_usize(line, 6, 11, "atom serial", line_number)?;
                let name = line
                    .get(12..16)
                    .map(str::trim)
                    .filter(|name| !name.is_empty());
                let residue_name = line
                    .get(17..20)
                    .map(str::trim)
                    .filter(|name| !name.is_empty())
                    .map(str::to_string);
                let chain_id = line
                    .get(21..22)
                    .map(str::trim)
                    .filter(|chain| !chain.is_empty())
                    .map(str::to_string);
                let residue_seq = line
                    .get(22..26)
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .and_then(|value| value.parse::<i32>().ok());
                let x = parse_column_f64(line, 30, 38, "atom x", line_number)?;
                let y = parse_column_f64(line, 38, 46, "atom y", line_number)?;
                let z = parse_column_f64(line, 46, 54, "atom z", line_number)?;
                let element = if line.len() >= 78 {
                    line.get(76..78)
                        .map(str::trim)
                        .filter(|symbol| !symbol.is_empty())
                        .and_then(element_from_symbol)
                } else {
                    None
                }
                .or_else(|| name.and_then(element_from_atom_name))
                .ok_or_else(|| {
                    SciFormError::parse(format!(
                        "line {}: cannot determine the element for atom {:?}",
                        line_number + 1,
                        name.unwrap_or("?")
                    ))
                })?;
                let formal_charge = parse_pdb_charge(line);
                let index = structure.atoms.len();
                serial_to_index.insert(serial, index);
                let mut atom = AtomRecord::new(element, [x, y, z]);
                atom.name = name.map(str::to_string);
                atom.residue_name = residue_name;
                atom.residue_seq = residue_seq;
                atom.chain_id = chain_id;
                atom.formal_charge = formal_charge;
                structure.atoms.push(atom);
                saw_atom = true;
            }
            "CONECT" => {
                // CONECT lines may appear before or after the atoms they name.
                let mut serials = Vec::new();
                let mut column = 6;
                while column + 5 <= line.len() {
                    if let Some(field) = line.get(column..column + 5) {
                        if let Ok(serial) = field.trim().parse::<usize>() {
                            serials.push(serial);
                        }
                    }
                    column += 5;
                }
                if let Some(&first) = serials.first() {
                    for &other in &serials[1..] {
                        if first != other {
                            pending_conect.push((first, other));
                        }
                    }
                }
            }
            _ => {}
        }
    }

    if !saw_atom {
        return Err(SciFormError::parse(
            "PDB file contains no ATOM or HETATM records",
        ));
    }
    if model_count > 1 {
        structure
            .properties
            .insert("pdb_models".to_string(), model_count.to_string());
    }
    for (a, b) in pending_conect {
        let (Some(&a), Some(&b)) = (serial_to_index.get(&a), serial_to_index.get(&b)) else {
            return Err(SciFormError::parse(format!(
                "CONECT references unknown atom serial {a} or {b}"
            )));
        };
        if structure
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

/// Write a PDB document. Bonds become `CONECT` records; a periodic cell is
/// written as a `CRYST1` record.
pub fn write_pdb(structure: &Structure) -> Result<String, SciFormError> {
    structure.validate()?;
    let mut out = String::new();
    if let Some(cell) = structure.cell {
        out.push_str(&format!(
            "CRYST1{:>9.3}{:>9.3}{:>9.3}{:>7.2}{:>7.2}{:>7.2} P 1           1\n",
            cell.lengths[0],
            cell.lengths[1],
            cell.lengths[2],
            cell.angles[0],
            cell.angles[1],
            cell.angles[2]
        ));
    }
    for (index, atom) in structure.atoms.iter().enumerate() {
        let serial = index + 1;
        let name = atom
            .name
            .clone()
            .unwrap_or_else(|| element_symbol(atom.element).to_string());
        let residue = atom.residue_name.as_deref().unwrap_or("MOL");
        let chain = atom.chain_id.as_deref().unwrap_or("A");
        let residue_seq = atom.residue_seq.unwrap_or(1);
        out.push_str(&format!(
            "ATOM  {:>5} {:<4} {:>3} {}{:>4}    {:>8.3}{:>8.3}{:>8.3}{:>6.2}{:>6.2}          {:>2}\n",
            serial,
            name,
            residue,
            chain,
            residue_seq,
            atom.position[0],
            atom.position[1],
            atom.position[2],
            1.0,
            0.0,
            element_symbol(atom.element),
        ));
    }
    for (index, bond) in structure.bonds.iter().enumerate() {
        // One CONECT line holds the anchor and up to four partners.
        if index == 0 {
            // Header choice is deferred to the bond loop below.
        }
        let _ = index;
        out.push_str(&format!(
            "CONECT{:>5}{:>5}\n",
            bond.a + 1,
            bond.b + 1
        ));
    }
    out.push_str("END\n");
    Ok(out)
}

fn element_from_atom_name(name: &str) -> Option<u8> {
    let trimmed = name.trim();
    if trimmed.is_empty() {
        return None;
    }
    // PDB atom names are right-justified: " CA " may be alpha carbon or
    // calcium. A two-letter element is only assumed when the first two
    // characters form a plausible element and the name has no digit.
    if trimmed.len() >= 2 && !trimmed.chars().any(|c| c.is_ascii_digit()) {
        if let Some(element) = element_from_symbol(&trimmed[..2]) {
            if element > 1 {
                return Some(element);
            }
        }
    }
    let first: String = trimmed.chars().take(1).collect();
    element_from_symbol(&first)
}

fn parse_column_f64(
    line: &str,
    start: usize,
    end: usize,
    what: &str,
    line_number: usize,
) -> Result<f64, SciFormError> {
    let field = line
        .get(start..end)
        .ok_or_else(|| {
            SciFormError::parse(format!(
                "line {}: missing {what} columns {}..{}",
                line_number + 1,
                start,
                end
            ))
        })?
        .trim();
    let value: f64 = field.parse().map_err(|_| {
        SciFormError::parse(format!(
            "line {}: invalid {what} value {field:?}",
            line_number + 1
        ))
    })?;
    if !value.is_finite() {
        return Err(SciFormError::parse(format!(
            "line {}: non-finite {what}",
            line_number + 1
        )));
    }
    Ok(value)
}

fn parse_column_usize(
    line: &str,
    start: usize,
    end: usize,
    what: &str,
    line_number: usize,
) -> Result<usize, SciFormError> {
    let field = line
        .get(start..end)
        .ok_or_else(|| {
            SciFormError::parse(format!(
                "line {}: missing {what} columns {}..{}",
                line_number + 1,
                start,
                end
            ))
        })?
        .trim();
    field.parse().map_err(|_| {
        SciFormError::parse(format!(
            "line {}: invalid {what} value {field:?}",
            line_number + 1
        ))
    })
}

fn parse_pdb_charge(line: &str) -> i32 {
    let Some(field) = line.get(78..80).map(str::trim) else {
        return 0;
    };
    if field.len() < 2 {
        return 0;
    }
    let (sign, digits) = field.split_at(1);
    let value: i32 = digits.parse().unwrap_or(0);
    match sign {
        "+" => value,
        "-" => -value,
        _ => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pdb_round_trip() {
        let mut structure =
            Structure::from_flat(&[6, 8], &[[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]]).unwrap();
        structure.atoms[0].name = Some("C1".into());
        structure.atoms[1].name = Some("O1".into());
        structure.atoms[0].residue_name = Some("LIG".into());
        structure.bonds.push(BondRecord {
            a: 0,
            b: 1,
            order: BondOrder::Single,
        });
        structure.cell = Some(Cell::new([10.0, 11.0, 12.0], [90.0, 90.0, 90.0]).unwrap());
        let text = write_pdb(&structure).unwrap();
        let parsed = read_pdb(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 2);
        assert_eq!(parsed.bonds.len(), 1);
        assert_eq!(parsed.atoms[1].element, 8);
        assert!((parsed.atoms[1].position[0] - 1.2).abs() < 1e-3);
        assert!(parsed.cell.is_some());
    }

    #[test]
    fn pdb_models_first_only() {
        let text = "MODEL        1\nATOM      1  C   MOL A   1       0.000   0.000   0.000  1.00  0.00           C\nENDMDL\nMODEL        2\nATOM      1  O   MOL A   1       5.000   0.000   0.000  1.00  0.00           O\nENDMDL\nEND\n";
        let parsed = read_pdb(text).unwrap();
        assert_eq!(parsed.atoms.len(), 1);
        assert_eq!(parsed.atoms[0].element, 6);
        assert_eq!(parsed.properties.get("pdb_models").map(String::as_str), Some("2"));
    }

    #[test]
    fn malformed_pdb_is_an_error() {
        assert!(read_pdb("ATOM  BROKEN\n").is_err());
        assert!(read_pdb("").is_err());
        assert!(read_pdb("HEADER only\nEND\n").is_err());
    }

    #[test]
    fn element_falls_back_to_atom_name() {
        assert_eq!(element_from_atom_name(" CA "), Some(20));
        assert_eq!(element_from_atom_name(" C1 "), Some(6));
        assert_eq!(element_from_atom_name("FE  "), Some(26));
    }
}
