//! SDF / MOL (V2000 and V3000) reader and writer.
//!
//! The reader accepts both V2000 and V3000 connection tables and preserves
//! bond orders, formal charges (`M  CHG`, V3000 `CHG=`), isotopes are ignored
//! but tolerated, and every SD data field after `M  END` is captured.
//! Multiple records are separated by `$$$$`.

use std::collections::BTreeMap;

use crate::error::SciFormError;

use super::{
    bond_order_to_int, element_from_symbol, element_symbol, int_to_bond_order, AtomRecord,
    BondRecord, Structure,
};

/// Connection-table flavour to emit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MolVersion {
    /// V2000 (MDL MOL, at most 999 atoms/bonds).
    V2000,
    /// V3000 (extended atom/bond counts, `M  V30` records).
    V3000,
}

/// Read the first molecule from a MOL block.
pub fn read_mol(input: &str) -> Result<Structure, SciFormError> {
    let records = parse_sdf_records(input)?;
    records
        .into_iter()
        .next()
        .ok_or_else(|| SciFormError::parse("MOL input contains no records"))
}

/// Read every record in an SDF document.
pub fn read_sdf(input: &str) -> Result<Vec<Structure>, SciFormError> {
    parse_sdf_records(input)
}

/// Write one molecule as a V2000 MOL block by default (V3000 when it does not
/// fit the V2000 atom/bond limits).
pub fn write_mol(structure: &Structure) -> Result<String, SciFormError> {
    structure.validate()?;
    let version = if structure.atoms.len() > 999 || structure.bonds.len() > 999 {
        MolVersion::V3000
    } else {
        MolVersion::V2000
    };
    write_mol_version(structure, version)
}

/// Write one molecule with an explicit connection-table version.
pub fn write_mol_version(
    structure: &Structure,
    version: MolVersion,
) -> Result<String, SciFormError> {
    structure.validate()?;
    match version {
        MolVersion::V2000 => write_v2000(structure, false),
        MolVersion::V3000 => write_v3000(structure, false),
    }
}

/// Write a multi-record SDF document. A `$$$$` separator terminates every
/// record, including the last one, as required by the SDF convention.
pub fn write_sdf(structures: &[Structure]) -> Result<String, SciFormError> {
    let mut output = String::new();
    for structure in structures {
        structure.validate()?;
        let version = if structure.atoms.len() > 999 || structure.bonds.len() > 999 {
            MolVersion::V3000
        } else {
            MolVersion::V2000
        };
        match version {
            MolVersion::V2000 => output.push_str(&write_v2000(structure, true)?),
            MolVersion::V3000 => output.push_str(&write_v3000(structure, true)?),
        }
    }
    Ok(output)
}

fn write_v2000(structure: &Structure, sdf: bool) -> Result<String, SciFormError> {
    let title = structure.title.as_deref().unwrap_or("");
    let mut out = String::new();
    out.push_str(title);
    out.push('\n');
    out.push_str("  sci-form\n");
    out.push('\n');
    out.push_str(&format!(
        "{:>3}{:>3}  0  0  0  0            999 V2000\n",
        structure.atoms.len(),
        structure.bonds.len()
    ));
    for atom in &structure.atoms {
        out.push_str(&format!(
            "{:>10.4}{:>10.4}{:>10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            atom.position[0],
            atom.position[1],
            atom.position[2],
            element_symbol(atom.element),
        ));
    }
    for bond in &structure.bonds {
        out.push_str(&format!(
            "{:>3}{:>3}{:>3}  0  0  0  0\n",
            bond.a + 1,
            bond.b + 1,
            bond_order_to_int(bond.order)
        ));
    }
    let charged: Vec<(usize, i32)> = structure
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(index, atom)| {
            (atom.formal_charge != 0).then_some((index, atom.formal_charge))
        })
        .collect();
    for chunk in charged.chunks(8) {
        out.push_str(&format!("M  CHG{:>3}", chunk.len()));
        for (index, charge) in chunk {
            out.push_str(&format!("{:>4}{:>4}", index + 1, charge));
        }
        out.push('\n');
    }
    out.push_str("M  END\n");
    for (key, value) in &structure.properties {
        out.push_str(&format!(">  <{key}>\n{value}\n\n"));
    }
    if sdf {
        out.push_str("$$$$\n");
    }
    Ok(out)
}

fn write_v3000(structure: &Structure, sdf: bool) -> Result<String, SciFormError> {
    let title = structure.title.as_deref().unwrap_or("");
    let mut out = String::new();
    out.push_str(title);
    out.push('\n');
    out.push_str("  sci-form\n");
    out.push('\n');
    out.push_str("  0  0  0  0  0  0  0  0  0  0999 V3000\n");
    out.push_str("M  V30 BEGIN CTAB\n");
    out.push_str(&format!(
        "M  V30 COUNTS {} {} 0 0 0\n",
        structure.atoms.len(),
        structure.bonds.len()
    ));
    out.push_str("M  V30 BEGIN ATOM\n");
    for (index, atom) in structure.atoms.iter().enumerate() {
        let mut line = format!(
            "M  V30 {} {} {:.6} {:.6} {:.6} 0",
            index + 1,
            element_symbol(atom.element),
            atom.position[0],
            atom.position[1],
            atom.position[2]
        );
        if atom.formal_charge != 0 {
            line.push_str(&format!(" CHG={}", atom.formal_charge));
        }
        out.push_str(&line);
        out.push('\n');
    }
    out.push_str("M  V30 END ATOM\n");
    out.push_str("M  V30 BEGIN BOND\n");
    for (index, bond) in structure.bonds.iter().enumerate() {
        out.push_str(&format!(
            "M  V30 {} {} {} {}\n",
            index + 1,
            bond_order_to_int(bond.order),
            bond.a + 1,
            bond.b + 1
        ));
    }
    out.push_str("M  V30 END BOND\n");
    out.push_str("M  V30 END CTAB\n");
    out.push_str("M  END\n");
    for (key, value) in &structure.properties {
        out.push_str(&format!(">  <{key}>\n{value}\n\n"));
    }
    if sdf {
        out.push_str("$$$$\n");
    }
    Ok(out)
}

fn parse_sdf_records(input: &str) -> Result<Vec<Structure>, SciFormError> {
    if input.trim().is_empty() {
        return Ok(Vec::new());
    }
    let normalized = input.replace("\r\n", "\n").replace('\r', "\n");
    let mut records = Vec::new();
    let mut current = Vec::new();
    for line in normalized.split('\n') {
        if line.trim() == "$$$$" {
            if !current.iter().all(|line: &&str| line.trim().is_empty()) {
                records.push(parse_record(&current)?);
            }
            current.clear();
        } else {
            current.push(line);
        }
    }
    if !current.iter().all(|line| line.trim().is_empty()) {
        records.push(parse_record(&current)?);
    }
    Ok(records)
}

fn parse_record(lines: &[&str]) -> Result<Structure, SciFormError> {
    if lines.len() < 4 {
        return Err(SciFormError::parse(
            "truncated MOL/SDF record: expected a title, program, comment and counts line",
        ));
    }
    let counts = lines[3];
    if counts.contains("V3000") {
        return parse_v3000(lines);
    }
    if !counts.contains("V2000") {
        return Err(SciFormError::parse(format!(
            "unrecognised MOL connection-table version line: {:?}",
            counts.trim()
        )));
    }
    parse_v2000(lines)
}

fn parse_counts(line: &str) -> Result<(usize, usize), SciFormError> {
    let padded = format!("{line:<39}");
    let atoms = padded
        .get(0..3)
        .ok_or_else(|| SciFormError::parse("missing atom count"))?
        .trim();
    let bonds = padded
        .get(3..6)
        .ok_or_else(|| SciFormError::parse("missing bond count"))?
        .trim();
    let atoms: usize = atoms
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid atom count {atoms:?}")))?;
    let bonds: usize = bonds
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid bond count {bonds:?}")))?;
    Ok((atoms, bonds))
}

fn parse_v2000(lines: &[&str]) -> Result<Structure, SciFormError> {
    let (atom_count, bond_count) = parse_counts(lines[3])?;
    let atom_start = 4;
    let bond_start = atom_start + atom_count;
    let chg_start = bond_start + bond_count;
    if chg_start > lines.len() {
        return Err(SciFormError::parse(format!(
            "truncated V2000 record: {atom_count} atoms and {bond_count} bonds need {} lines, found {}",
            chg_start,
            lines.len()
        )));
    }
    let mut structure = Structure::new();
    structure.title = Some(lines[0].trim_end().to_string());
    for line in &lines[atom_start..bond_start] {
        let padded = format!("{line:<69}");
        let x = parse_f64(padded.get(0..10), "atom x")?;
        let y = parse_f64(padded.get(10..20), "atom y")?;
        let z = parse_f64(padded.get(20..30), "atom z")?;
        let symbol = padded
            .get(31..34)
            .ok_or_else(|| SciFormError::parse("atom line is missing the element symbol"))?
            .trim();
        let element = element_from_symbol(symbol).ok_or_else(|| {
            SciFormError::parse(format!("unknown element symbol {symbol:?} in atom block"))
        })?;
        let charge_code = padded
            .get(36..39)
            .and_then(|v| v.trim().parse::<i32>().ok())
            .unwrap_or(0);
        let charge = decode_v2000_charge(charge_code);
        let mut atom = AtomRecord::new(element, [x, y, z]);
        atom.formal_charge = charge;
        structure.atoms.push(atom);
    }
    for line in &lines[bond_start..chg_start] {
        let padded = format!("{line:<21}");
        let a = parse_usize(padded.get(0..3), "bond atom 1")?;
        let b = parse_usize(padded.get(3..6), "bond atom 2")?;
        let order = parse_usize(padded.get(6..9), "bond order")?;
        if a == 0 || b == 0 || a > atom_count || b > atom_count {
            return Err(SciFormError::parse(format!(
                "bond references atoms {a} and {b}, but the record has {atom_count} atoms"
            )));
        }
        structure.bonds.push(BondRecord {
            a: a - 1,
            b: b - 1,
            order: int_to_bond_order(order as u8),
        });
    }
    parse_m_lines(lines, chg_start, &mut structure)?;
    structure.validate()?;
    Ok(structure)
}

fn parse_m_lines(
    lines: &[&str],
    start: usize,
    structure: &mut Structure,
) -> Result<(), SciFormError> {
    let mut index = start;
    let mut in_properties = false;
    while index < lines.len() {
        let line = lines[index];
        let trimmed = line.trim();
        if !in_properties {
            if trimmed == "M  END" || trimmed.starts_with("M  END") {
                in_properties = true;
                index += 1;
                continue;
            }
            if trimmed.starts_with("M  CHG") {
                let rest = trimmed.strip_prefix("M  CHG").unwrap_or("").trim();
                let mut fields = rest.split_whitespace();
                let count: usize = fields
                    .next()
                    .ok_or_else(|| SciFormError::parse("M  CHG without a count"))?
                    .parse()
                    .map_err(|_| SciFormError::parse("invalid M  CHG count"))?;
                for _ in 0..count {
                    let atom = fields
                        .next()
                        .ok_or_else(|| SciFormError::parse("truncated M  CHG record"))?
                        .parse::<usize>()
                        .map_err(|_| SciFormError::parse("invalid M  CHG atom index"))?;
                    let charge = fields
                        .next()
                        .ok_or_else(|| SciFormError::parse("truncated M  CHG record"))?
                        .parse::<i32>()
                        .map_err(|_| SciFormError::parse("invalid M  CHG charge"))?;
                    let atom_index = atom.saturating_sub(1);
                    let atom_count = structure.atoms.len();
                    let atom = structure.atoms.get_mut(atom_index).ok_or_else(|| {
                        SciFormError::parse(format!(
                            "M  CHG references atom {atom}, but the record has {atom_count} atoms"
                        ))
                    })?;
                    atom.formal_charge = charge;
                }
            }
            index += 1;
        } else {
            if trimmed.is_empty() {
                index += 1;
                continue;
            }
            if trimmed.starts_with('>') && trimmed.contains('<') {
                let key = trimmed
                    .split_once('<')
                    .and_then(|(_, rest)| rest.split_once('>'))
                    .map(|(key, _)| key.to_string())
                    .ok_or_else(|| SciFormError::parse("malformed SD data-field header"))?;
                index += 1;
                let mut value_lines = Vec::new();
                while index < lines.len() && !lines[index].trim().is_empty() {
                    value_lines.push(lines[index]);
                    index += 1;
                }

                structure.properties.insert(key, value_lines.join("\n"));
                continue;
            }
            index += 1;
        }
    }
    Ok(())
}

fn parse_v3000(lines: &[&str]) -> Result<Structure, SciFormError> {
    let mut structure = Structure::new();
    structure.title = Some(lines[0].trim_end().to_string());
    // Join continuation lines: a line ending with '-' continues on the next.
    let mut logical: Vec<String> = Vec::new();
    let mut pending = String::new();
    for line in lines.iter().skip(4) {
        if line.trim_end().ends_with('-') {
            pending.push_str(line.trim_end().trim_end_matches('-'));
            pending.push(' ');
            continue;
        }
        if !pending.is_empty() {
            let continuation = line
                .trim_start()
                .strip_prefix("M  V30 ")
                .unwrap_or(line.trim_start());
            pending.push_str(continuation);
            logical.push(std::mem::take(&mut pending));
        } else {
            logical.push((*line).to_string());
        }
    }
    if !pending.is_empty() {
        logical.push(pending);
    }
    let mut section = String::new();
    let mut atom_count = 0usize;
    let mut bond_count = 0usize;
    let mut seen_counts = false;
    for line in &logical {
        let trimmed = line.trim();
        if let Some(rest) = trimmed.strip_prefix("M  V30 ") {
            let rest = rest.trim();
            if rest == "BEGIN CTAB" {
                continue;
            }
            if rest == "BEGIN ATOM" {
                section = "atom".to_string();
                continue;
            }
            if rest == "BEGIN BOND" {
                section = "bond".to_string();
                continue;
            }
            if rest.starts_with("END ATOM") {
                section.clear();
                continue;
            }
            if rest.starts_with("END BOND") {
                section.clear();
                continue;
            }
            if let Some(counts) = rest.strip_prefix("COUNTS ") {
                let mut fields = counts.split_whitespace();
                atom_count = fields
                    .next()
                    .and_then(|v| v.parse().ok())
                    .ok_or_else(|| SciFormError::parse("invalid V3000 COUNTS atom field"))?;
                bond_count = fields
                    .next()
                    .and_then(|v| v.parse().ok())
                    .ok_or_else(|| SciFormError::parse("invalid V3000 COUNTS bond field"))?;
                seen_counts = true;
                continue;
            }
            match section.as_str() {
                "atom" => parse_v3000_atom(rest, &mut structure)?,
                "bond" => parse_v3000_bond(rest, &mut structure)?,
                _ => {}
            }
        } else if trimmed == "M  END" {
            // Properties follow; reuse the M-line parser with an offset.
            let position = lines
                .iter()
                .position(|candidate| candidate.trim() == trimmed)
                .unwrap_or(lines.len());
            parse_m_lines(lines, position, &mut structure)?;
            break;
        }
    }
    if !seen_counts {
        return Err(SciFormError::parse("V3000 record has no COUNTS line"));
    }
    if structure.atoms.len() != atom_count || structure.bonds.len() != bond_count {
        return Err(SciFormError::parse(format!(
            "V3000 COUNTS declares {atom_count} atoms and {bond_count} bonds, parsed {} and {}",
            structure.atoms.len(),
            structure.bonds.len()
        )));
    }
    structure.validate()?;
    Ok(structure)
}

fn parse_v3000_atom(fields: &str, structure: &mut Structure) -> Result<(), SciFormError> {
    let mut parts = fields.split_whitespace();
    let _index: usize = parts
        .next()
        .ok_or_else(|| SciFormError::parse("V3000 atom without an index"))?
        .parse()
        .map_err(|_| SciFormError::parse("invalid V3000 atom index"))?;
    let symbol = parts
        .next()
        .ok_or_else(|| SciFormError::parse("V3000 atom without an element"))?;
    let element = element_from_symbol(symbol)
        .ok_or_else(|| SciFormError::parse(format!("unknown V3000 element {symbol:?}")))?;
    let x = parse_token(parts.next(), "V3000 atom x")?;
    let y = parse_token(parts.next(), "V3000 atom y")?;
    let z = parse_token(parts.next(), "V3000 atom z")?;
    let mut atom = AtomRecord::new(element, [x, y, z]);
    for token in parts {
        if let Some(charge) = token.strip_prefix("CHG=") {
            atom.formal_charge = charge
                .parse()
                .map_err(|_| SciFormError::parse("invalid V3000 CHG value"))?;
        }
    }
    structure.atoms.push(atom);
    Ok(())
}

fn parse_v3000_bond(fields: &str, structure: &mut Structure) -> Result<(), SciFormError> {
    let mut parts = fields.split_whitespace();
    let _index: usize = parts
        .next()
        .ok_or_else(|| SciFormError::parse("V3000 bond without an index"))?
        .parse()
        .map_err(|_| SciFormError::parse("invalid V3000 bond index"))?;
    let order = parts
        .next()
        .ok_or_else(|| SciFormError::parse("V3000 bond without an order"))?
        .parse::<u8>()
        .map_err(|_| SciFormError::parse("invalid V3000 bond order"))?;
    let a = parts
        .next()
        .ok_or_else(|| SciFormError::parse("V3000 bond without atom 1"))?
        .parse::<usize>()
        .map_err(|_| SciFormError::parse("invalid V3000 bond atom 1"))?;
    let b = parts
        .next()
        .ok_or_else(|| SciFormError::parse("V3000 bond without atom 2"))?
        .parse::<usize>()
        .map_err(|_| SciFormError::parse("invalid V3000 bond atom 2"))?;
    if a == 0 || b == 0 {
        return Err(SciFormError::parse("V3000 bond indices are 1-based"));
    }
    structure.bonds.push(BondRecord {
        a: a - 1,
        b: b - 1,
        order: int_to_bond_order(order),
    });
    Ok(())
}

fn decode_v2000_charge(code: i32) -> i32 {
    match code {
        1 => 3,
        2 => 2,
        3 => 1,
        5 => -1,
        6 => -2,
        7 => -3,
        _ => 0,
    }
}

fn parse_f64(field: Option<&str>, what: &str) -> Result<f64, SciFormError> {
    let field = field.ok_or_else(|| SciFormError::parse(format!("missing {what} field")))?;
    let value: f64 = field
        .trim()
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid {what} value {field:?}")))?;
    if !value.is_finite() {
        return Err(SciFormError::parse(format!("non-finite {what} value")));
    }
    Ok(value)
}

fn parse_token(field: Option<&str>, what: &str) -> Result<f64, SciFormError> {
    parse_f64(field, what)
}

fn parse_usize(field: Option<&str>, what: &str) -> Result<usize, SciFormError> {
    let field = field.ok_or_else(|| SciFormError::parse(format!("missing {what} field")))?;
    field
        .trim()
        .parse()
        .map_err(|_| SciFormError::parse(format!("invalid {what} value {field:?}")))
}

#[allow(dead_code)]
fn properties_to_map(structure: &Structure) -> &BTreeMap<String, String> {
    &structure.properties
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::BondOrder;

    fn water() -> Structure {
        let mut structure = Structure::from_flat(
            &[8, 1, 1],
            &[[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
        )
        .unwrap();
        structure.bonds.push(BondRecord {
            a: 0,
            b: 1,
            order: BondOrder::Single,
        });
        structure.bonds.push(BondRecord {
            a: 0,
            b: 2,
            order: BondOrder::Single,
        });
        structure.atoms[0].formal_charge = -1;
        structure.set_property("ID", "water-1");
        structure
    }

    #[test]
    fn v2000_round_trip_preserves_charges_and_properties() {
        let original = water();
        let text = write_mol_version(&original, MolVersion::V2000).unwrap();
        let parsed = read_mol(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 3);
        assert_eq!(parsed.bonds.len(), 2);
        assert_eq!(parsed.atoms[0].formal_charge, -1);
        assert_eq!(
            parsed.properties.get("ID").map(String::as_str),
            Some("water-1")
        );
        assert!((parsed.atoms[1].position[0] - 0.757).abs() < 1e-4);
    }

    #[test]
    fn v3000_round_trip_preserves_charges() {
        let original = water();
        let text = write_mol_version(&original, MolVersion::V3000).unwrap();
        assert!(text.contains("V3000"));
        let parsed = read_mol(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 3);
        assert_eq!(parsed.atoms[0].formal_charge, -1);
        assert_eq!(parsed.bonds[0].order, BondOrder::Single);
    }

    #[test]
    fn sdf_multiple_records() {
        let text = write_sdf(&[water(), water()]).unwrap();
        let parsed = read_sdf(&text).unwrap();
        assert_eq!(parsed.len(), 2);
    }

    #[test]
    fn truncated_v2000_is_an_error_not_a_panic() {
        let text = "water\n  test\n\n  3  2  0  0  0  0            999 V2000\n    0.0000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n";
        assert!(read_mol(text).is_err());
    }

    #[test]
    fn v3000_continuation_lines() {
        let text = "mol\n  test\n\n  0  0  0  0  0  0  0  0  0  0999 V3000\nM  V30 BEGIN CTAB\nM  V30 COUNTS 2 1 0 0 0\nM  V30 BEGIN ATOM\nM  V30 1 C 0.0 0.0 -\nM  V30 0.0 0\nM  V30 2 O 1.2 0.0 0.0 0\nM  V30 END ATOM\nM  V30 BEGIN BOND\nM  V30 1 1 1 2\nM  V30 END BOND\nM  V30 END CTAB\nM  END\n";
        let parsed = read_mol(text).unwrap_or_else(|error| panic!("{error:?}"));
        assert_eq!(parsed.atoms.len(), 2);
    }
}
