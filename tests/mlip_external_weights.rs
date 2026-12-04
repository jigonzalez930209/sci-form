//! External-weight MLIP test.
//!
//! The checkpoint and manifest are loaded from `tests/fixtures/`; no weights
//! are embedded in the library. Run with
//! `cargo test --features mlip-safetensors --test mlip_external_weights`.

#![cfg(feature = "mlip-safetensors")]

use std::path::Path;

use sci_form::mlip::{MlipManifest, MlipModel};
use sci_form::mlip_safetensors::{sha256_hex, MlipSafetensors};

#[test]
fn manifest_and_checkpoint_are_loaded_from_disk() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let manifest = MlipManifest::from_json_path(&root.join("mlip_minimal.json")).unwrap();
    assert_eq!(manifest.name, "safetensors-minimal");
    assert_eq!(manifest.elements, vec![1, 8]);
    assert!(manifest.sha256.is_some());

    let weights = std::fs::read(root.join("mlip_minimal.safetensors")).unwrap();
    assert_eq!(sha256_hex(&weights), manifest.sha256.clone().unwrap());

    let model = MlipSafetensors::from_path(&root.join("mlip_minimal.safetensors"), manifest)
        .expect("external checkpoint must load");
    let result = model
        .evaluate(
            &[1, 1],
            &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]],
            None,
        )
        .unwrap();
    assert!(result.energy_kcal_mol.is_finite());
    assert_eq!(result.forces_kcal_mol_per_angstrom.len(), 2);
    let net_force: f64 = result
        .forces_kcal_mol_per_angstrom
        .iter()
        .map(|force| force[0])
        .sum();
    assert!(net_force.abs() < 1e-9, "net force {net_force}");
}

#[test]
fn checksum_is_enforced_before_inference() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let mut manifest = MlipManifest::from_json_path(&root.join("mlip_minimal.json")).unwrap();
    manifest.sha256 = Some("0".repeat(64));
    let error = MlipSafetensors::from_path(&root.join("mlip_minimal.safetensors"), manifest)
        .err()
        .expect("checksum mismatch must fail");
    assert!(error.to_string().contains("checksum"));
}
