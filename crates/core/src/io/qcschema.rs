//! QCSchema (`AtomicInput` / `AtomicResult`) JSON interoperability.
//!
//! The mapper follows the QCElemental/QCEngine models:
//!
//! * `schema_name = "qcschema_atomic_input" | "qcschema_atomic_result"`
//! * `molecule.symbols` + `molecule.geometry` (N×3 flat, Å)
//! * `molecule.connectivity` as `[i, j, order]` triples with 0-based indices
//! * `molecule.molecular_charge` / `molecular_multiplicity`
//! * `driver`, `model`, `keywords`, `extras`
//!
//! [`read_qcschema`] accepts either an `AtomicInput`, an `AtomicResult`, or a
//! bare `qcschema_molecule` document. [`write_qcschema`] emits an `AtomicInput`
//! by default; [`write_qcschema_result`] attaches the energy, forces and
//! properties of an `AtomicResult`.

use serde_json::{json, Map, Value};

use crate::error::SciFormError;
use crate::graph::BondOrder;

use super::{element_from_symbol, element_symbol, AtomRecord, BondRecord, Structure};

/// QCSchema document flavour to emit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QcSchemaKind {
    /// `qcschema_atomic_input`.
    Input,
    /// `qcschema_atomic_result`.
    Result,
}

/// Read the molecular system from a QCSchema document.
pub fn read_qcschema(input: &str) -> Result<Structure, SciFormError> {
    let value: Value = serde_json::from_str(input)
        .map_err(|error| SciFormError::parse(format!("invalid QCSchema JSON: {error}")))?;
    let object = value
        .as_object()
        .ok_or_else(|| SciFormError::parse("QCSchema document must be a JSON object"))?;
    let schema_name = object
        .get("schema_name")
        .and_then(Value::as_str)
        .ok_or_else(|| SciFormError::parse("QCSchema document is missing schema_name"))?;
    let schema_version = object
        .get("schema_version")
        .and_then(Value::as_u64)
        .ok_or_else(|| SciFormError::parse("QCSchema document is missing schema_version"))?;
    if schema_version != 1 {
        return Err(SciFormError::unsupported(format!(
            "unsupported QCSchema version {schema_version}; expected 1"
        )));
    }
    let molecule = match schema_name {
        "qc_schema_input"
        | "qc_schema_output"
        | "qcschema_atomic_input"
        | "qcschema_atomic_result" => object
            .get("molecule")
            .and_then(Value::as_object)
            .ok_or_else(|| {
                SciFormError::parse("QCSchema AtomicInput/AtomicResult is missing molecule")
            })?,
        "qcschema_molecule" => object,
        other => {
            return Err(SciFormError::unsupported(format!(
                "unsupported QCSchema schema_name {other:?}"
            )))
        }
    };

    let mut structure = Structure::new();
    structure.title = molecule
        .get("name")
        .or_else(|| object.get("id"))
        .and_then(Value::as_str)
        .map(str::to_string);

    let symbols = molecule.get("symbols").and_then(Value::as_array);
    let atomic_numbers = molecule.get("atomic_numbers").and_then(Value::as_array);
    let geometry = molecule
        .get("geometry")
        .and_then(Value::as_array)
        .ok_or_else(|| SciFormError::parse("QCSchema molecule is missing geometry"))?;
    if geometry.len() % 3 != 0 {
        return Err(SciFormError::parse(
            "QCSchema geometry must contain 3 values per atom",
        ));
    }
    let atom_count = geometry.len() / 3;
    if atom_count == 0 {
        return Err(SciFormError::parse("QCSchema molecule contains no atoms"));
    }
    let element_at = |index: usize| -> Result<u8, SciFormError> {
        if let Some(symbols) = symbols {
            let symbol = symbols.get(index).and_then(Value::as_str).ok_or_else(|| {
                SciFormError::parse(format!("QCSchema symbols is missing atom {index}"))
            })?;
            return element_from_symbol(symbol).ok_or_else(|| {
                SciFormError::parse(format!("unknown QCSchema element symbol {symbol:?}"))
            });
        }
        if let Some(numbers) = atomic_numbers {
            let z = numbers
                .get(index)
                .and_then(Value::as_u64)
                .ok_or_else(|| SciFormError::parse("QCSchema atomic_numbers is truncated"))?;
            let z = u8::try_from(z)
                .map_err(|_| SciFormError::parse("QCSchema atomic number is out of range"))?;
            if !(1..=118).contains(&z) {
                return Err(SciFormError::parse(
                    "QCSchema atomic number is out of range",
                ));
            }
            return Ok(z);
        }
        Err(SciFormError::parse(
            "QCSchema molecule needs either symbols or atomic_numbers",
        ))
    };
    if symbols.is_some_and(|symbols| symbols.len() != atom_count) {
        return Err(SciFormError::parse(
            "QCSchema symbols and geometry have different atom counts",
        ));
    }
    if atomic_numbers.is_some_and(|numbers| numbers.len() != atom_count) {
        return Err(SciFormError::parse(
            "QCSchema atomic_numbers and geometry have different atom counts",
        ));
    }
    let mut forces: Option<Vec<[f64; 3]>> = None;
    if let Some(return_result) = object.get("return_result") {
        let result = return_result
            .as_f64()
            .ok_or_else(|| SciFormError::parse("QCSchema return_result must be a number"))?;
        if !result.is_finite() {
            return Err(SciFormError::parse("QCSchema return_result is not finite"));
        }
        structure
            .properties
            .insert("return_result".to_string(), result.to_string());
    }
    if let Some(extras) = object.get("extras").and_then(Value::as_object) {
        if let Some(force_array) = extras.get("forces").and_then(Value::as_array) {
            let mut parsed = Vec::with_capacity(force_array.len());
            for item in force_array {
                let row = item
                    .as_array()
                    .filter(|row| row.len() == 3)
                    .ok_or_else(|| SciFormError::parse("QCSchema extras.forces must be N×3"))?;
                let mut force = [0.0; 3];
                for (slot, value) in row.iter().enumerate() {
                    force[slot] = value.as_f64().ok_or_else(|| {
                        SciFormError::parse("QCSchema extras.forces must be numeric")
                    })?;
                }
                parsed.push(force);
            }
            if parsed.len() != atom_count {
                return Err(SciFormError::parse(
                    "QCSchema extras.forces has a different atom count",
                ));
            }
            forces = Some(parsed);
        }
        if let Some(energy) = extras.get("energy").and_then(Value::as_f64) {
            structure
                .properties
                .insert("energy".to_string(), energy.to_string());
        }
    }
    if let Some(properties) = object.get("properties").and_then(Value::as_object) {
        for (key, value) in properties {
            if let Some(number) = value.as_f64() {
                structure.properties.insert(key.clone(), number.to_string());
            }
        }
    }
    let charge = molecule
        .get("molecular_charge")
        .and_then(Value::as_i64)
        .unwrap_or(0);
    let multiplicity = molecule
        .get("molecular_multiplicity")
        .and_then(Value::as_i64)
        .unwrap_or(1);
    structure
        .properties
        .insert("molecular_charge".to_string(), charge.to_string());
    structure.properties.insert(
        "molecular_multiplicity".to_string(),
        multiplicity.to_string(),
    );
    for index in 0..atom_count {
        let x = geometry[index * 3]
            .as_f64()
            .ok_or_else(|| SciFormError::parse("QCSchema geometry must be numeric"))?;
        let y = geometry[index * 3 + 1]
            .as_f64()
            .ok_or_else(|| SciFormError::parse("QCSchema geometry must be numeric"))?;
        let z = geometry[index * 3 + 2]
            .as_f64()
            .ok_or_else(|| SciFormError::parse("QCSchema geometry must be numeric"))?;
        if [x, y, z].iter().any(|value| !value.is_finite()) {
            return Err(SciFormError::parse("QCSchema geometry is not finite"));
        }
        let mut atom = AtomRecord::new(element_at(index)?, [x, y, z]);
        atom.force = forces.as_ref().map(|forces| forces[index]);
        if let Some(labels) = molecule.get("atom_labels").and_then(Value::as_array) {
            atom.name = labels
                .get(index)
                .and_then(Value::as_str)
                .map(str::to_string);
        }
        structure.atoms.push(atom);
    }
    if let Some(connectivity) = molecule.get("connectivity").and_then(Value::as_array) {
        for triple in connectivity {
            let row = triple
                .as_array()
                .filter(|row| row.len() == 3)
                .ok_or_else(|| {
                    SciFormError::parse("QCSchema connectivity entries must be [i, j, order]")
                })?;
            let a = row[0]
                .as_u64()
                .and_then(|v| usize::try_from(v).ok())
                .ok_or_else(|| SciFormError::parse("QCSchema connectivity index is invalid"))?;
            let b = row[1]
                .as_u64()
                .and_then(|v| usize::try_from(v).ok())
                .ok_or_else(|| SciFormError::parse("QCSchema connectivity index is invalid"))?;
            let order = row[2]
                .as_u64()
                .ok_or_else(|| SciFormError::parse("QCSchema connectivity order is invalid"))?;
            if a >= atom_count || b >= atom_count || a == b {
                return Err(SciFormError::parse(
                    "QCSchema connectivity references an out-of-range atom",
                ));
            }
            structure.bonds.push(BondRecord {
                a,
                b,
                order: match order {
                    1 => BondOrder::Single,
                    2 => BondOrder::Double,
                    3 => BondOrder::Triple,
                    4 => BondOrder::Aromatic,
                    _ => BondOrder::Unknown,
                },
            });
        }
    }
    structure.validate()?;
    Ok(structure)
}

/// Write an `AtomicInput` document.
pub fn write_qcschema(structure: &Structure) -> Result<String, SciFormError> {
    write_qcschema_document(structure, QcSchemaKind::Input, None)
}

/// Write an `AtomicResult` document with an optional total energy in Hartree.
pub fn write_qcschema_result(
    structure: &Structure,
    energy_hartree: Option<f64>,
) -> Result<String, SciFormError> {
    write_qcschema_document(structure, QcSchemaKind::Result, energy_hartree)
}

fn write_qcschema_document(
    structure: &Structure,
    kind: QcSchemaKind,
    energy_hartree: Option<f64>,
) -> Result<String, SciFormError> {
    structure.validate()?;
    if energy_hartree.is_some_and(|energy| !energy.is_finite()) {
        return Err(SciFormError::validation(
            "QCSchema result energy must be finite",
        ));
    }
    let charge: i64 = structure
        .properties
        .get("molecular_charge")
        .and_then(|value| value.parse().ok())
        .unwrap_or_else(|| {
            structure
                .atoms
                .iter()
                .map(|atom| atom.formal_charge as i64)
                .sum()
        });
    let multiplicity: i64 = structure
        .properties
        .get("molecular_multiplicity")
        .and_then(|value| value.parse().ok())
        .unwrap_or(1);
    let geometry: Vec<f64> = structure
        .atoms
        .iter()
        .flat_map(|atom| atom.position)
        .collect();
    let symbols: Vec<&str> = structure
        .atoms
        .iter()
        .map(|atom| element_symbol(atom.element))
        .collect();
    let connectivity: Vec<Value> = structure
        .bonds
        .iter()
        .map(|bond| json!([bond.a, bond.b, super::bond_order_to_int(bond.order)]))
        .collect();
    let mut molecule = Map::new();
    molecule.insert("symbols".to_string(), json!(symbols));
    molecule.insert("atomic_numbers".to_string(), json!(structure.elements()));
    molecule.insert("geometry".to_string(), json!(geometry));
    molecule.insert("molecular_charge".to_string(), json!(charge));
    molecule.insert("molecular_multiplicity".to_string(), json!(multiplicity));
    molecule.insert("connectivity".to_string(), json!(connectivity));
    molecule.insert("geometry_units".to_string(), json!("angstrom"));
    if let Some(title) = &structure.title {
        molecule.insert("name".to_string(), json!(title));
    }
    let mut document = Map::new();
    document.insert(
        "schema_name".to_string(),
        json!(match kind {
            QcSchemaKind::Input => "qc_schema_input",
            QcSchemaKind::Result => "qc_schema_output",
        }),
    );
    document.insert("schema_version".to_string(), json!(1));
    document.insert("molecule".to_string(), Value::Object(molecule));
    document.insert("driver".to_string(), json!("energy"));
    document.insert(
        "model".to_string(),
        json!({"method": "GFN2-xTB", "basis": "N/A"}),
    );
    document.insert("keywords".to_string(), json!({}));
    document.insert(
        "provenance".to_string(),
        json!({
            "creator": "sci-form",
            "version": env!("CARGO_PKG_VERSION"),
            "routine": "sci_form::io::qcschema",
        }),
    );
    document.insert("properties".to_string(), json!({}));
    let mut extras = Map::new();
    if let Some(energy) = energy_hartree {
        document.insert("return_result".to_string(), json!(energy));
        document.insert("success".to_string(), json!(true));
        let forces: Vec<[f64; 3]> = structure
            .atoms
            .iter()
            .map(|atom| atom.force.unwrap_or([0.0; 3]))
            .collect();
        extras.insert("forces".to_string(), json!(forces));
        extras.insert("energy".to_string(), json!(energy));
    } else if kind == QcSchemaKind::Result {
        document.insert("success".to_string(), json!(true));
    }
    document.insert("extras".to_string(), Value::Object(extras));
    serde_json::to_string_pretty(&Value::Object(document))
        .map_err(|error| SciFormError::other(format!("QCSchema serialization failed: {error}")))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn atomic_input_round_trip() {
        let mut structure = Structure::from_flat(
            &[8, 1, 1],
            &[[0.0; 3], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
        )
        .unwrap();
        structure.title = Some("water".into());
        structure.bonds.push(BondRecord {
            a: 0,
            b: 1,
            order: BondOrder::Single,
        });
        structure.atoms[0].formal_charge = -1;
        let text = write_qcschema(&structure).unwrap();
        let value: Value = serde_json::from_str(&text).unwrap();
        assert_eq!(value["schema_name"], "qc_schema_input");
        assert_eq!(value["molecule"]["symbols"][0], "O");
        assert_eq!(value["molecule"]["connectivity"][0][0], 0);
        let parsed = read_qcschema(&text).unwrap();
        assert_eq!(parsed.atoms.len(), 3);
        assert_eq!(parsed.bonds.len(), 1);
        assert!((parsed.atoms[1].position[0] - 0.757).abs() < 1e-12);
    }

    #[test]
    fn atomic_result_round_trip() {
        let mut structure = Structure::from_flat(
            &[8, 1, 1],
            &[[0.0; 3], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
        )
        .unwrap();
        structure.atoms[0].force = Some([0.01, 0.02, 0.03]);
        let text = write_qcschema_result(&structure, Some(-76.0)).unwrap();
        let value: Value = serde_json::from_str(&text).unwrap();
        assert_eq!(value["schema_name"], "qc_schema_output");
        assert_eq!(value["return_result"], -76.0);
        let parsed = read_qcschema(&text).unwrap();
        assert_eq!(parsed.atoms[0].force, Some([0.01, 0.02, 0.03]));
        assert_eq!(
            parsed.properties.get("return_result").map(String::as_str),
            Some("-76")
        );
    }

    #[test]
    fn invalid_qcschema_is_an_error() {
        assert!(read_qcschema("{}").is_err());
        assert!(read_qcschema("not json").is_err());
        assert!(read_qcschema(
            r#"{"schema_name":"qcschema_atomic_input","schema_version":1,"molecule":{"symbols":["H"],"geometry":[0,0]}}"#
        )
        .is_err());
        assert!(read_qcschema(
            r#"{"schema_name":"qcschema_atomic_input","schema_version":2,"molecule":{"symbols":["H"],"geometry":[0,0,0]}}"#
        )
        .is_err());
    }
}
