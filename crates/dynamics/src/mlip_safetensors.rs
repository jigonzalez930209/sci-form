//! External-weight MLIP inference from `.safetensors` checkpoints.
//!
//! This adapter keeps architecture and weights separate: no weights are
//! embedded in the library, every checkpoint is loaded from disk, and the
//! companion JSON [`MlipManifest`] must declare the element mapping, cutoff
//! and (recommended) expected SHA-256 checksum.
//!
//! # Supported architecture
//!
//! The adapter implements the portable RBF-pair model below. It is a real
//! external-weight potential (not a toy lambda) and is intentionally small
//! enough that third parties can export it from PyTorch:
//!
//! ```text
//! E = Σ_i element_energy[Z_i]
//!   + Σ_{i<j, r_ij < cutoff} c(Z_i,Z_j) Σ_k exp(-width_k (r_ij - center_k)²)
//! ```
//!
//! Required tensors (float32 or float64):
//!
//! | Tensor | Shape | Meaning |
//! | :--- | :--- | :--- |
//! | `element_energy` | `[119]` | per-element constant energy, indexed by Z |
//! | `pair_coupling` | `[119, 119]` | element-pair coefficient, row-major |
//! | `rbf_centers` | `[K]` | Gaussian centres in Å |
//! | `rbf_widths` | `[K]` | Gaussian exponents in Å⁻² |
//!
//! Forces are the analytic derivative `F = -dE/dR` and are returned in the
//! manifest's native energy unit per Å. The outer [`MlipModel`] contract
//! converts to kcal/mol/Å.

use std::collections::BTreeMap;
use std::path::Path;

use crate::error::SciFormError;
use crate::mlip::{MlipManifest, MlipModel, MlipResult};

pub use sci_form_core::safetensors::sha256_hex;
use sci_form_core::safetensors::Tensor;

/// External-weight RBF-pair MLIP.
pub struct MlipSafetensors {
    manifest: MlipManifest,
    element_energy: Vec<f64>,
    pair_coupling: Vec<f64>,
    centers: Vec<f64>,
    widths: Vec<f64>,
}

impl MlipSafetensors {
    /// Load and validate a safetensors checkpoint.
    ///
    /// If `manifest.sha256` is present, the checksum is verified before the
    /// header is parsed. Corrupt headers, out-of-bounds offsets, missing
    /// tensors and non-finite weights are rejected with [`SciFormError`].
    pub fn from_path(path: &Path, manifest: MlipManifest) -> Result<Self, SciFormError> {
        manifest.validate()?;
        let bytes = std::fs::read(path).map_err(|error| {
            SciFormError::validation(format!(
                "could not read MLIP checkpoint {}: {error}",
                path.display()
            ))
        })?;
        if let Some(expected) = &manifest.sha256 {
            let actual = sha256_hex(&bytes);
            if !actual.eq_ignore_ascii_case(expected) {
                return Err(SciFormError::validation(format!(
                    "MLIP checkpoint checksum mismatch: manifest declares {expected}, file is {actual}"
                )));
            }
        }
        let tensors = sci_form_core::safetensors::parse(&bytes)?.tensors;
        let element_energy = required_tensor(&tensors, "element_energy", &[119])?;
        let pair_coupling = required_tensor(&tensors, "pair_coupling", &[119, 119])?;
        let centers = required_tensor(&tensors, "rbf_centers", &[0])?;
        let widths = required_tensor(&tensors, "rbf_widths", &[0])?;
        let k = centers.data.len();
        if k == 0 {
            return Err(SciFormError::validation(
                "rbf_centers must contain at least one Gaussian",
            ));
        }
        if widths.data.len() != k {
            return Err(SciFormError::validation(format!(
                "rbf_widths has {} values, expected {k}",
                widths.data.len()
            )));
        }
        if widths
            .data
            .iter()
            .any(|width| !width.is_finite() || *width <= 0.0)
        {
            return Err(SciFormError::validation(
                "rbf_widths must be finite and strictly positive",
            ));
        }
        for (name, tensor) in [
            ("element_energy", &element_energy),
            ("pair_coupling", &pair_coupling),
            ("rbf_centers", &centers),
        ] {
            if tensor.data.iter().any(|value| !value.is_finite()) {
                return Err(SciFormError::validation(format!(
                    "tensor {name} contains a non-finite value"
                )));
            }
        }
        Ok(Self {
            manifest,
            element_energy: element_energy.data,
            pair_coupling: pair_coupling.data,
            centers: centers.data,
            widths: widths.data,
        })
    }

    /// Native-unit energy for one configuration (no unit conversion).
    pub fn energy_native(
        &self,
        elements: &[u8],
        positions: &[[f64; 3]],
    ) -> Result<f64, SciFormError> {
        let (energy, _) = self.energy_and_gradient(elements, positions)?;
        Ok(energy)
    }

    fn pair_coefficient(&self, a: u8, b: u8) -> f64 {
        let index_ab = a as usize * 119 + b as usize;
        let index_ba = b as usize * 119 + a as usize;
        0.5 * (self.pair_coupling[index_ab] + self.pair_coupling[index_ba])
    }

    fn rbf_and_derivative(&self, distance: f64) -> (f64, f64) {
        let mut value = 0.0;
        let mut derivative = 0.0;
        for (&center, &width) in self.centers.iter().zip(&self.widths) {
            let delta = distance - center;
            let gaussian = (-width * delta * delta).exp();
            value += gaussian;
            derivative += -2.0 * width * delta * gaussian;
        }
        (value, derivative)
    }

    fn energy_and_gradient(
        &self,
        elements: &[u8],
        positions: &[[f64; 3]],
    ) -> Result<(f64, Vec<[f64; 3]>), SciFormError> {
        crate::validation::validate_geometry(elements, positions)?;
        if !self.manifest.covers(elements) {
            return Err(SciFormError::unsupported(
                "the MLIP manifest does not cover every element in the system",
            ));
        }
        let mut energy = 0.0;
        for &z in elements {
            energy += self.element_energy[z as usize];
        }
        let mut forces = vec![[0.0; 3]; elements.len()];
        let cutoff = self.manifest.cutoff_angstrom;
        for i in 0..positions.len() {
            for j in (i + 1)..positions.len() {
                let dx = positions[i][0] - positions[j][0];
                let dy = positions[i][1] - positions[j][1];
                let dz = positions[i][2] - positions[j][2];
                let r2 = dx * dx + dy * dy + dz * dz;
                let r = r2.sqrt();
                if r <= 1e-12 || r >= cutoff {
                    continue;
                }
                let coupling = self.pair_coefficient(elements[i], elements[j]);
                if coupling == 0.0 {
                    continue;
                }
                let (rbf, drbf) = self.rbf_and_derivative(r);
                energy += coupling * rbf;
                // dE/dr_ij = coupling * drbf; force on i = -dE/dr_i.
                let scalar = -coupling * drbf / r;
                let force = [scalar * dx, scalar * dy, scalar * dz];
                for axis in 0..3 {
                    forces[i][axis] += force[axis];
                    forces[j][axis] -= force[axis];
                }
            }
        }
        Ok((energy, forces))
    }
}

impl MlipModel for MlipSafetensors {
    fn manifest(&self) -> &MlipManifest {
        &self.manifest
    }

    fn evaluate(
        &self,
        elements: &[u8],
        positions_angstrom: &[[f64; 3]],
        cell: Option<&[[f64; 3]; 3]>,
    ) -> Result<MlipResult, SciFormError> {
        if cell.is_some() {
            return Err(SciFormError::unsupported(
                "the RBF-pair safetensors adapter is non-periodic; cell input is not supported",
            ));
        }
        let (energy, forces) = self.energy_and_gradient(elements, positions_angstrom)?;
        let factor = self.manifest.energy_unit.to_kcal_mol();
        Ok(MlipResult {
            energy_kcal_mol: energy * factor,
            forces_kcal_mol_per_angstrom: forces
                .into_iter()
                .map(|force| [force[0] * factor, force[1] * factor, force[2] * factor])
                .collect(),
            stress_kcal_mol_per_angstrom3: None,
            model: self.manifest.name.clone(),
        })
    }
}

fn required_tensor(
    tensors: &BTreeMap<String, Tensor>,
    name: &str,
    shape: &[usize],
) -> Result<Tensor, SciFormError> {
    let tensor = tensors.get(name).ok_or_else(|| {
        SciFormError::validation(format!(
            "safetensors checkpoint is missing required tensor {name:?}"
        ))
    })?;
    let wildcard = shape == [0];
    if !wildcard && tensor.shape != shape {
        return Err(SciFormError::validation(format!(
            "tensor {name} has shape {:?}, expected {shape:?}",
            tensor.shape
        )));
    }
    if wildcard && tensor.shape.len() != 1 {
        return Err(SciFormError::validation(format!(
            "tensor {name} must be one-dimensional"
        )));
    }
    Ok(tensor.clone())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mlip::MlipEnergyUnit;

    fn manifest(checksum: Option<&str>) -> MlipManifest {
        MlipManifest {
            schema_version: 1,
            name: "safetensors-test".into(),
            elements: vec![1, 8],
            cutoff_angstrom: 5.0,
            license: "test-only".into(),
            energy_unit: MlipEnergyUnit::KcalMol,
            supports_stress: false,
            source: None,
            sha256: checksum.map(str::to_string),
        }
    }

    fn fixture() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/fixtures/mlip_minimal.safetensors")
    }

    #[test]
    fn safetensors_fixture_loads_and_predicts() {
        let bytes = std::fs::read(fixture()).unwrap();
        let checksum = sha256_hex(&bytes);
        let model = MlipSafetensors::from_path(&fixture(), manifest(Some(&checksum))).unwrap();
        assert_eq!(model.manifest().name, "safetensors-test");
        let result = model
            .evaluate(&[1, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]], None)
            .unwrap();
        assert!(result.energy_kcal_mol.is_finite());
        assert_eq!(result.forces_kcal_mol_per_angstrom.len(), 2);
        assert!(result.forces_kcal_mol_per_angstrom[0][0].is_finite());
        let sum: f64 = result
            .forces_kcal_mol_per_angstrom
            .iter()
            .map(|force| force[0])
            .sum();
        assert!(sum.abs() < 1e-9, "net force {sum}");
    }

    #[test]
    fn checksum_mismatch_is_rejected() {
        let wrong = "0".repeat(64);
        let error = MlipSafetensors::from_path(&fixture(), manifest(Some(&wrong)))
            .err()
            .expect("wrong checksum must fail");
        assert!(error.to_string().contains("checksum"));
    }

    #[test]
    fn missing_checkpoint_is_rejected() {
        let error = MlipSafetensors::from_path(
            Path::new("/nonexistent/weights.safetensors"),
            manifest(None),
        )
        .err()
        .expect("missing checkpoint must fail");
        assert!(error.to_string().contains("could not read"));
    }

    #[test]
    fn corrupt_header_is_rejected_without_panicking() {
        let error = sci_form_core::safetensors::parse(b"short").unwrap_err();
        assert!(error.is_parse());
        let mut bytes = 4u64.to_le_bytes().to_vec();
        bytes.extend_from_slice(b"{bad");
        assert!(sci_form_core::safetensors::parse(&bytes).is_err());
    }
}
