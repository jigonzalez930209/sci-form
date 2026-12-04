//! Universal MLIP model contract and registry.
//!
//! The library does not bundle a trained universal potential. This module
//! defines the contract that a user-supplied model (MACE, CHGNet, Orb, eSEN or
//! a private checkpoint) must satisfy, plus a callback-backed implementation
//! for bindings and tests. The optional `mlip-onnx` adapter is the native load
//! path; no model weights are bundled.
//!
//! # Contract
//!
//! A model evaluates
//!
//! ```text
//! (elements, positions, cell?) -> (energy, forces, stress?)
//! ```
//!
//! with positions in Å, energy in kcal/mol, forces in kcal/mol/Å and stress in
//! kcal/mol/Å³. The manifest declares the element coverage, cutoff, licence and
//! whether the model predicts stress.
//!
//! # Units
//!
//! The contract uses kcal/mol because that is the native unit of the classical
//! force fields and the MD integrators. An ONNX model trained in eV must convert
//! at the adapter boundary; the conversion is not hidden in the registry.

use serde::{Deserialize, Serialize};

use crate::error::SciFormError;

/// Native energy unit of a model checkpoint.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum MlipEnergyUnit {
    /// kcal/mol; the native contract unit.
    #[default]
    KcalMol,
    /// electron-volt; the adapter converts at the boundary.
    Ev,
}

impl MlipEnergyUnit {
    /// Factor that converts an energy in this unit to kcal/mol.
    pub fn to_kcal_mol(self) -> f64 {
        match self {
            Self::KcalMol => 1.0,
            Self::Ev => 23.060_548_867,
        }
    }
}

/// Manifest that accompanies a model checkpoint.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MlipManifest {
    /// Contract version. The current version is `1`.
    pub schema_version: u32,
    /// Human-readable model name.
    pub name: String,
    /// Atomic numbers the model was trained on.
    pub elements: Vec<u8>,
    /// Neighbour cutoff in Å.
    pub cutoff_angstrom: f64,
    /// Licence identifier or a short licence note.
    pub license: String,
    /// Native energy unit of the checkpoint.
    #[serde(default)]
    pub energy_unit: MlipEnergyUnit,
    /// Whether the model returns a stress tensor.
    pub supports_stress: bool,
    /// Optional source or checkpoint provenance note.
    pub source: Option<String>,
    /// Optional expected SHA-256 of the weight file (lower- or upper-case hex).
    ///
    /// When present, every native loader verifies the checkpoint before
    /// deserialising it. Test weights are never embedded in the crate.
    #[serde(default)]
    pub sha256: Option<String>,
}

impl MlipManifest {
    /// Validate the manifest before a model is registered.
    pub fn validate(&self) -> Result<(), SciFormError> {
        if self.schema_version != 1 {
            return Err(SciFormError::unsupported(format!(
                "unsupported MLIP schema version {}; expected 1",
                self.schema_version
            )));
        }
        if self.name.trim().is_empty() {
            return Err(SciFormError::validation("MLIP name must not be empty"));
        }
        if self.elements.is_empty() {
            return Err(SciFormError::validation(
                "MLIP manifest must declare at least one element",
            ));
        }
        if self.elements.iter().any(|z| *z == 0 || *z > 118) {
            return Err(SciFormError::validation(
                "MLIP element list contains an invalid atomic number",
            ));
        }
        if !self.cutoff_angstrom.is_finite() || self.cutoff_angstrom <= 0.0 {
            return Err(SciFormError::validation(
                "MLIP cutoff must be finite and > 0",
            ));
        }
        if self.license.trim().is_empty() {
            return Err(SciFormError::validation(
                "MLIP licence must be declared; model weights are never bundled silently",
            ));
        }
        if let Some(checksum) = &self.sha256 {
            if checksum.len() != 64 || !checksum.chars().all(|c| c.is_ascii_hexdigit()) {
                return Err(SciFormError::validation(
                    "MLIP sha256 must be exactly 64 hexadecimal characters",
                ));
            }
        }
        Ok(())
    }

    /// Parse a JSON manifest (the same schema as the struct fields).
    pub fn from_json_str(json: &str) -> Result<Self, SciFormError> {
        let manifest: Self = serde_json::from_str(json)
            .map_err(|error| SciFormError::parse(format!("invalid MLIP manifest JSON: {error}")))?;
        manifest.validate()?;
        Ok(manifest)
    }

    /// Load and validate a JSON manifest from disk.
    pub fn from_json_path(path: &std::path::Path) -> Result<Self, SciFormError> {
        let json = std::fs::read_to_string(path).map_err(|error| {
            SciFormError::validation(format!(
                "could not read MLIP manifest {}: {error}",
                path.display()
            ))
        })?;
        Self::from_json_str(&json)
    }

    /// True when every element is covered by the model.
    pub fn covers(&self, elements: &[u8]) -> bool {
        elements.iter().all(|z| self.elements.contains(z))
    }
}

/// Energy, forces and optional stress from one model evaluation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MlipResult {
    /// Total energy in kcal/mol.
    pub energy_kcal_mol: f64,
    /// Forces in kcal/mol/Å, one vector per atom.
    pub forces_kcal_mol_per_angstrom: Vec<[f64; 3]>,
    /// Optional stress tensor in kcal/mol/Å³.
    pub stress_kcal_mol_per_angstrom3: Option<[[f64; 3]; 3]>,
    /// Model name copied from the manifest.
    pub model: String,
}

/// A model that satisfies the MLIP contract.
pub trait MlipModel {
    /// Model manifest.
    fn manifest(&self) -> &MlipManifest;

    /// Evaluate energy, forces and optional stress.
    fn evaluate(
        &self,
        elements: &[u8],
        positions_angstrom: &[[f64; 3]],
        cell: Option<&[[f64; 3]; 3]>,
    ) -> Result<MlipResult, SciFormError>;
}

/// A model backed by a user closure.
///
/// The closure answers in `manifest.energy_unit` (energy, forces and stress);
/// `evaluate` converts the result to the kcal/mol contract.
pub struct CallbackMlip<F>
where
    F: Fn(
        &[u8],
        &[[f64; 3]],
        Option<&[[f64; 3]; 3]>,
    ) -> Result<(f64, Vec<[f64; 3]>, Option<[[f64; 3]; 3]>), SciFormError>,
{
    manifest: MlipManifest,
    evaluator: F,
}

impl<F> CallbackMlip<F>
where
    F: Fn(
        &[u8],
        &[[f64; 3]],
        Option<&[[f64; 3]; 3]>,
    ) -> Result<(f64, Vec<[f64; 3]>, Option<[[f64; 3]; 3]>), SciFormError>,
{
    /// Create a callback-backed model after validating its manifest.
    pub fn new(manifest: MlipManifest, evaluator: F) -> Result<Self, SciFormError> {
        manifest.validate()?;
        Ok(Self {
            manifest,
            evaluator,
        })
    }
}

impl<F> MlipModel for CallbackMlip<F>
where
    F: Fn(
        &[u8],
        &[[f64; 3]],
        Option<&[[f64; 3]; 3]>,
    ) -> Result<(f64, Vec<[f64; 3]>, Option<[[f64; 3]; 3]>), SciFormError>,
{
    fn manifest(&self) -> &MlipManifest {
        &self.manifest
    }

    fn evaluate(
        &self,
        elements: &[u8],
        positions_angstrom: &[[f64; 3]],
        cell: Option<&[[f64; 3]; 3]>,
    ) -> Result<MlipResult, SciFormError> {
        crate::validation::validate_geometry(elements, positions_angstrom)?;
        if !self.manifest.covers(elements) {
            let missing: Vec<u8> = elements
                .iter()
                .copied()
                .filter(|z| !self.manifest.elements.contains(z))
                .collect();
            return Err(SciFormError::unsupported(format!(
                "model '{}' does not cover element(s) {missing:?}",
                self.manifest.name
            )));
        }
        if self.manifest.supports_stress && cell.is_none() {
            return Err(SciFormError::validation(format!(
                "model '{}' predicts stress but no cell was supplied",
                self.manifest.name
            )));
        }
        if let Some(cell) = cell {
            if cell.iter().flatten().any(|value| !value.is_finite()) {
                return Err(SciFormError::validation(
                    "MLIP cell components must be finite",
                ));
            }
            let volume = nalgebra::Matrix3::from_row_slice(&[
                cell[0][0], cell[0][1], cell[0][2], cell[1][0], cell[1][1], cell[1][2], cell[2][0],
                cell[2][1], cell[2][2],
            ])
            .determinant();
            if volume.abs() <= 1e-12 {
                return Err(SciFormError::validation(
                    "MLIP cell must have a non-zero volume",
                ));
            }
        }
        let (energy, forces, stress) = (self.evaluator)(elements, positions_angstrom, cell)?;
        // The closure answers in the manifest's unit; the contract is kcal/mol.
        let factor = self.manifest.energy_unit.to_kcal_mol();
        let energy = energy * factor;
        let forces: Vec<[f64; 3]> = forces
            .iter()
            .map(|f| [f[0] * factor, f[1] * factor, f[2] * factor])
            .collect();
        let stress = stress.map(|s| s.map(|row| row.map(|value| value * factor)));
        if !energy.is_finite() {
            return Err(SciFormError::numerical("MLIP energy is not finite"));
        }
        if forces.len() != elements.len()
            || forces
                .iter()
                .any(|force| force.iter().any(|value| !value.is_finite()))
        {
            return Err(SciFormError::numerical(
                "MLIP forces must contain one finite vector per atom",
            ));
        }
        if let Some(stress) = stress {
            if stress
                .iter()
                .any(|row| row.iter().any(|value| !value.is_finite()))
            {
                return Err(SciFormError::numerical("MLIP stress is not finite"));
            }
        } else if self.manifest.supports_stress {
            return Err(SciFormError::numerical(
                "MLIP manifest declares stress but the model returned none",
            ));
        }
        Ok(MlipResult {
            energy_kcal_mol: energy,
            forces_kcal_mol_per_angstrom: forces,
            stress_kcal_mol_per_angstrom3: stress,
            model: self.manifest.name.clone(),
        })
    }
}

/// A registry of named models.
#[derive(Default)]
pub struct MlipRegistry {
    models: Vec<Box<dyn MlipModel>>,
}

impl MlipRegistry {
    /// Create an empty registry.
    pub fn new() -> Self {
        Self { models: Vec::new() }
    }

    /// Register a model. Names must be unique.
    pub fn register<M: MlipModel + 'static>(&mut self, model: M) -> Result<(), SciFormError> {
        if self
            .models
            .iter()
            .any(|existing| existing.manifest().name == model.manifest().name)
        {
            return Err(SciFormError::validation(format!(
                "an MLIP named '{}' is already registered",
                model.manifest().name
            )));
        }
        model.manifest().validate()?;
        self.models.push(Box::new(model));
        Ok(())
    }

    /// Look up a model by name.
    pub fn get(&self, name: &str) -> Option<&dyn MlipModel> {
        self.models
            .iter()
            .find(|model| model.manifest().name == name)
            .map(|model| model.as_ref())
    }

    /// Manifest of every registered model.
    pub fn manifests(&self) -> Vec<&MlipManifest> {
        self.models.iter().map(|model| model.manifest()).collect()
    }

    /// Number of registered models.
    pub fn len(&self) -> usize {
        self.models.len()
    }

    /// True when no model is registered.
    pub fn is_empty(&self) -> bool {
        self.models.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn manifest() -> MlipManifest {
        MlipManifest {
            schema_version: 1,
            name: "test-lj".into(),
            elements: vec![1, 8],
            cutoff_angstrom: 6.0,
            license: "test-only".into(),
            energy_unit: MlipEnergyUnit::KcalMol,
            supports_stress: false,
            source: None,
            sha256: None,
        }
    }

    fn lj_model() -> impl MlipModel {
        CallbackMlip::new(
            manifest(),
            |elements: &[u8], positions: &[[f64; 3]], _cell: Option<&[[f64; 3]; 3]>| {
                let mut energy = 0.0;
                for i in 0..positions.len() {
                    for j in (i + 1)..positions.len() {
                        let dx = positions[i][0] - positions[j][0];
                        let dy = positions[i][1] - positions[j][1];
                        let dz = positions[i][2] - positions[j][2];
                        let r2 = dx * dx + dy * dy + dz * dz;
                        energy += 1.0 / r2.max(0.25);
                    }
                }
                let forces = vec![[0.0, 0.0, 0.0]; elements.len()];
                Ok((energy, forces, None))
            },
        )
        .unwrap()
    }

    #[test]
    fn callback_model_satisfies_the_contract() {
        let model = lj_model();
        let result = model
            .evaluate(&[8, 1], &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], None)
            .unwrap();
        assert!(result.energy_kcal_mol > 0.0);
        assert_eq!(result.forces_kcal_mol_per_angstrom.len(), 2);
        assert_eq!(result.model, "test-lj");
    }

    #[test]
    fn missing_element_is_rejected() {
        let model = lj_model();
        assert!(model
            .evaluate(&[6, 1], &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], None)
            .is_err());
    }

    #[test]
    fn registry_rejects_duplicate_names() {
        let mut registry = MlipRegistry::new();
        registry.register(lj_model()).unwrap();
        assert!(registry.register(lj_model()).is_err());
        assert_eq!(registry.len(), 1);
        assert!(registry.get("test-lj").is_some());
    }

    #[test]
    fn invalid_manifest_is_rejected() {
        let mut bad = manifest();
        bad.elements.clear();
        assert!(bad.validate().is_err());
    }

    #[test]
    fn ev_units_are_converted_at_the_boundary() {
        let mut ev_manifest = manifest();
        ev_manifest.energy_unit = MlipEnergyUnit::Ev;
        let model = CallbackMlip::new(
            ev_manifest,
            |_elements: &[u8], _positions: &[[f64; 3]], _cell: Option<&[[f64; 3]; 3]>| {
                Ok((1.0, vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]], None))
            },
        )
        .unwrap();
        let result =
            crate::evaluate_mlip(&model, &[1, 8], &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], None)
                .unwrap();
        assert!((result.energy_kcal_mol - 23.060_548_867).abs() < 1e-12);
        assert!((result.forces_kcal_mol_per_angstrom[0][0] - 23.060_548_867).abs() < 1e-12);
        assert!((result.forces_kcal_mol_per_angstrom[1][1] - 23.060_548_867).abs() < 1e-12);
    }

    struct RawModel {
        manifest: MlipManifest,
        energy: f64,
        forces: Vec<[f64; 3]>,
    }

    impl MlipModel for RawModel {
        fn manifest(&self) -> &MlipManifest {
            &self.manifest
        }

        fn evaluate(
            &self,
            _elements: &[u8],
            _positions_angstrom: &[[f64; 3]],
            _cell: Option<&[[f64; 3]; 3]>,
        ) -> Result<MlipResult, SciFormError> {
            Ok(MlipResult {
                energy_kcal_mol: self.energy,
                forces_kcal_mol_per_angstrom: self.forces.clone(),
                stress_kcal_mol_per_angstrom3: None,
                model: self.manifest.name.clone(),
            })
        }
    }

    #[test]
    fn root_wrapper_validates_manifest_geometry_and_result() {
        let model = lj_model();
        let positions = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        assert!(crate::evaluate_mlip(&model, &[8, 1], &positions, None).is_ok());
        assert!(crate::evaluate_mlip(&model, &[6, 1], &positions, None).is_err());
        assert!(crate::evaluate_mlip(&model, &[8, 1], &positions[..1], None).is_err());
        assert!(crate::evaluate_mlip(&model, &[], &[], None).is_err());
        assert!(crate::evaluate_mlip(&model, &[0, 1], &positions, None).is_err());

        let mut bad_manifest = manifest();
        bad_manifest.cutoff_angstrom = 0.0;
        let bad_manifest_model = RawModel {
            manifest: bad_manifest,
            energy: 0.0,
            forces: vec![[0.0; 3]; 2],
        };
        assert!(crate::evaluate_mlip(&bad_manifest_model, &[8, 1], &positions, None).is_err());

        let nan_model = RawModel {
            manifest: manifest(),
            energy: f64::NAN,
            forces: vec![[0.0; 3]; 2],
        };
        assert!(crate::evaluate_mlip(&nan_model, &[8, 1], &positions, None).is_err());

        let short_model = RawModel {
            manifest: manifest(),
            energy: 0.0,
            forces: vec![[0.0; 3]],
        };
        assert!(crate::evaluate_mlip(&short_model, &[8, 1], &positions, None).is_err());

        let nan_force_model = RawModel {
            manifest: manifest(),
            energy: 0.0,
            forces: vec![[f64::NAN, 0.0, 0.0], [0.0; 3]],
        };
        assert!(crate::evaluate_mlip(&nan_force_model, &[8, 1], &positions, None).is_err());
    }

    #[test]
    fn invalid_cells_are_rejected() {
        let model = lj_model();
        let nan_cell = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, f64::NAN]];
        assert!(model
            .evaluate(
                &[8, 1],
                &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                Some(&nan_cell)
            )
            .is_err());
        let flat_cell = [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
        assert!(model
            .evaluate(
                &[8, 1],
                &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
                Some(&flat_cell)
            )
            .is_err());
    }
}
