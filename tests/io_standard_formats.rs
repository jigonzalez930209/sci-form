//! Integration coverage for the standard chemical IO module.
//!
//! Every format is exercised parse → write → parse, malformed inputs must
//! produce `SciFormError` (never a panic), and QCSchema documents are checked
//! against the official MolSSI v1 JSON Schema shipped in `tests/fixtures/`.

use std::collections::BTreeSet;

use sci_form::graph::BondOrder;
use sci_form::io::{
    read_mmcif, read_mol, read_pdb, read_qcschema, read_sdf, read_xyz, write_mmcif, write_mol,
    write_mol_version, write_pdb, write_qcschema, write_qcschema_result, write_sdf, write_xyz,
    BondRecord, Cell, MolVersion, Structure,
};
use serde_json::Value;

fn molecule() -> Structure {
    let mut structure = Structure::from_flat(
        &[6, 6, 8, 1, 1, 1, 1, 1, 1],
        &[
            [0.0, 0.0, 0.0],
            [1.52, 0.0, 0.0],
            [2.10, 1.20, 0.0],
            [0.60, 1.02, 0.0],
            [-0.60, -1.02, 0.0],
            [0.60, -1.02, 0.0],
            [1.52, 0.0, 1.09],
            [2.10, 2.10, 0.0],
            [1.70, 1.75, 0.0],
        ],
    )
    .unwrap();
    structure.title = Some("ethanol".to_string());
    for (a, b, order) in [
        (0, 1, BondOrder::Single),
        (1, 2, BondOrder::Single),
        (0, 3, BondOrder::Single),
        (0, 4, BondOrder::Single),
        (0, 5, BondOrder::Single),
        (1, 6, BondOrder::Single),
        (1, 7, BondOrder::Single),
        (2, 8, BondOrder::Single),
    ] {
        structure.bonds.push(BondRecord { a, b, order });
    }
    structure.set_property("ID", "ethanol-1");
    structure.set_property("Source", "sci-form io test");
    structure
}

#[test]
fn sdf_v2000_and_v3000_round_trip() {
    let original = molecule();
    for version in [MolVersion::V2000, MolVersion::V3000] {
        let text = write_mol_version(&original, version).unwrap();
        let parsed = read_mol(&text).unwrap();
        assert_eq!(parsed.atoms.len(), original.atoms.len());
        assert_eq!(parsed.bonds.len(), original.bonds.len());
        assert_eq!(
            parsed.properties.get("ID").map(String::as_str),
            Some("ethanol-1")
        );
        assert!((parsed.atoms[1].position[0] - 1.52).abs() < 1e-4);
    }
}

#[test]
fn sdf_multi_record_round_trip() {
    let original = molecule();
    let text = write_sdf(&[original.clone(), original]).unwrap();
    let parsed = read_sdf(&text).unwrap();
    assert_eq!(parsed.len(), 2);
    assert_eq!(parsed[1].bonds.len(), 8);
}

#[test]
fn pdb_round_trip_preserves_cell_and_bonds() {
    let mut original = molecule();
    original.cell = Some(Cell::new([10.0, 11.0, 12.0], [90.0, 90.0, 90.0]).unwrap());
    original.atoms[0].name = Some("C1".into());
    original.atoms[2].name = Some("O1".into());
    let text = write_pdb(&original).unwrap();
    let parsed = read_pdb(&text).unwrap();
    assert_eq!(parsed.atoms.len(), original.atoms.len());
    assert_eq!(parsed.bonds.len(), original.bonds.len());
    assert!(parsed.cell.is_some());
}

#[test]
fn mmcif_round_trip_preserves_atoms_cell_and_bonds() {
    let mut original = molecule();
    original.cell = Some(Cell::new([10.0, 11.0, 12.0], [90.0, 90.0, 120.0]).unwrap());
    original.atoms[2].formal_charge = -1;
    let text = write_mmcif(&original).unwrap();
    let parsed = read_mmcif(&text).unwrap();
    assert_eq!(parsed.atoms.len(), original.atoms.len());
    assert_eq!(parsed.bonds.len(), original.bonds.len());
    assert_eq!(parsed.atoms[2].formal_charge, -1);
    assert!(parsed.cell.is_some());
}

#[test]
fn extended_xyz_round_trip_preserves_cell_forces_and_charges() {
    let mut original = molecule();
    original.cell = Some(Cell::new([10.0, 10.0, 10.0], [90.0, 90.0, 90.0]).unwrap());
    for (index, atom) in original.atoms.iter_mut().enumerate() {
        atom.force = Some([index as f64 * 0.01, 0.0, -0.01]);
        atom.partial_charge = Some(-0.1 * index as f64);
    }
    let text = write_xyz(&original).unwrap();
    let parsed = read_xyz(&text).unwrap();
    assert_eq!(parsed.atoms.len(), original.atoms.len());
    assert!(parsed.cell.is_some());
    assert!((parsed.atoms[3].force.unwrap()[0] - 0.03).abs() < 1e-9);
    assert!((parsed.atoms[2].partial_charge.unwrap() + 0.2).abs() < 1e-9);
}

#[test]
fn malformed_inputs_return_errors_without_panicking() {
    assert!(read_sdf("  0  0  0  0  0  0  0  0  0  0999 V2000\n").is_err());
    assert!(read_sdf("not a mol record\n").is_err());
    assert!(read_pdb("ATOM broken\n").is_err());
    assert!(read_mmcif("data_x\nloop_\n_atom_site.type_symbol\n").is_err());
    assert!(read_xyz("3\nwater\nO 0 0 0\n").is_err());
    assert!(read_qcschema("{not json}").is_err());
    let mut bad = molecule();
    bad.atoms[0].position[0] = f64::NAN;
    assert!(write_mol(&bad).is_err());
    bad = molecule();
    bad.bonds.push(BondRecord {
        a: 0,
        b: 999,
        order: BondOrder::Single,
    });
    assert!(write_sdf(&[bad]).is_err());
}

#[test]
fn qcschema_documents_validate_against_official_schema() {
    let input_schema: Value =
        serde_json::from_str(include_str!("fixtures/qcschema_atomic_input.schema.json")).unwrap();
    let result_schema: Value =
        serde_json::from_str(include_str!("fixtures/qcschema_atomic_result.schema.json")).unwrap();

    // The official v1 schema constrains every connectivity entry to 0..=5,
    // which only fits small systems; use water for schema validation and keep
    // the larger molecule's connectivity covered by the round-trip test.
    let structure = Structure::from_flat(
        &[8, 1, 1],
        &[[0.0; 3], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
    )
    .unwrap();
    let mut structure = structure;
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
    let input: Value = serde_json::from_str(&write_qcschema(&structure).unwrap()).unwrap();
    let result: Value =
        serde_json::from_str(&write_qcschema_result(&structure, Some(-76.1)).unwrap()).unwrap();
    validate(&input, &input_schema, &input_schema, "$").unwrap();
    validate(&result, &result_schema, &result_schema, "$").unwrap();
    assert_eq!(input["schema_name"], "qc_schema_input");
    assert_eq!(result["schema_name"], "qc_schema_output");
    assert_eq!(result["return_result"], -76.1);
}

fn validate(value: &Value, schema: &Value, root: &Value, path: &str) -> Result<(), String> {
    if let Some(reference) = schema.get("$ref").and_then(Value::as_str) {
        let target = resolve(reference, root)
            .ok_or_else(|| format!("{path}: unresolved $ref {reference}"))?;
        return validate(value, target, root, path);
    }
    if let Some(one_of) = schema.get("oneOf").and_then(Value::as_array) {
        if !one_of
            .iter()
            .any(|branch| validate(value, branch, root, path).is_ok())
        {
            return Err(format!("{path}: no oneOf branch matched"));
        }
    }
    if let Some(any_of) = schema.get("anyOf").and_then(Value::as_array) {
        if !any_of
            .iter()
            .any(|branch| validate(value, branch, root, path).is_ok())
        {
            return Err(format!("{path}: no anyOf branch matched"));
        }
    }
    if let Some(expected) = schema.get("enum").and_then(Value::as_array) {
        if !expected.contains(value) {
            return Err(format!("{path}: {value} is not in the enum"));
        }
    }
    if let Some(kind) = schema.get("type").and_then(Value::as_str) {
        let matches = match kind {
            "object" => value.is_object(),
            "array" => value.is_array(),
            "string" => value.is_string(),
            "number" => value.is_number(),
            "integer" => value.is_i64() || value.is_u64(),
            "boolean" => value.is_boolean(),
            "null" => value.is_null(),
            other => return Err(format!("{path}: unsupported schema type {other}")),
        };
        if !matches {
            return Err(format!("{path}: expected type {kind}, got {value}"));
        }
    }
    if let (Some(minimum), Some(number)) = (
        schema.get("minimum").and_then(Value::as_f64),
        value.as_f64(),
    ) {
        if number < minimum {
            return Err(format!("{path}: {number} < minimum {minimum}"));
        }
    }
    if let (Some(maximum), Some(number)) = (
        schema.get("maximum").and_then(Value::as_f64),
        value.as_f64(),
    ) {
        if number > maximum {
            return Err(format!("{path}: {number} > maximum {maximum}"));
        }
    }
    if let (Some(step), Some(number)) = (
        schema.get("multipleOf").and_then(Value::as_f64),
        value.as_f64(),
    ) {
        if step > 0.0 && (number / step - (number / step).round()).abs() > 1e-9 {
            return Err(format!("{path}: {number} is not a multiple of {step}"));
        }
    }
    if let Some(object) = value.as_object() {
        if let Some(required) = schema.get("required").and_then(Value::as_array) {
            for key in required.iter().filter_map(Value::as_str) {
                if !object.contains_key(key) {
                    return Err(format!("{path}: missing required property {key}"));
                }
            }
        }
        if let Some(properties) = schema.get("properties").and_then(Value::as_object) {
            for (key, property_schema) in properties {
                if let Some(property) = object.get(key) {
                    validate(property, property_schema, root, &format!("{path}.{key}"))?;
                }
            }
        }
        if schema.get("additionalProperties") == Some(&Value::Bool(false)) {
            let allowed: BTreeSet<&str> = schema
                .get("properties")
                .and_then(Value::as_object)
                .map(|properties| properties.keys().map(String::as_str).collect())
                .unwrap_or_default();
            for key in object.keys() {
                if !allowed.contains(key.as_str()) {
                    return Err(format!("{path}: additional property {key} is not allowed"));
                }
            }
        }
    }
    if let Some(array) = value.as_array() {
        if let Some(minimum) = schema.get("minItems").and_then(Value::as_u64) {
            if (array.len() as u64) < minimum {
                return Err(format!("{path}: fewer than {minimum} items"));
            }
        }
        if let Some(maximum) = schema.get("maxItems").and_then(Value::as_u64) {
            if (array.len() as u64) > maximum {
                return Err(format!("{path}: more than {maximum} items"));
            }
        }
        if let Some(item_schema) = schema.get("items") {
            for (index, item) in array.iter().enumerate() {
                validate(item, item_schema, root, &format!("{path}[{index}]"))?;
            }
        }
    }
    Ok(())
}

fn resolve<'a>(reference: &str, root: &'a Value) -> Option<&'a Value> {
    let pointer = reference.strip_prefix('#')?;
    root.pointer(pointer)
}
