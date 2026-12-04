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

use sha2::{Digest, Sha256};

use crate::error::SciFormError;
use crate::mlip::{MlipManifest, MlipModel, MlipResult};

/// Safetensors header prefix: 8-byte little-endian header length.
const HEADER_LEN_BYTES: usize = 8;
const MAX_HEADER_BYTES: usize = 100 * 1024 * 1024;

/// One decoded tensor.
#[derive(Debug, Clone)]
struct Tensor {
    shape: Vec<usize>,
    data: Vec<f64>,
}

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
        let tensors = parse_safetensors(&bytes)?;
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

fn parse_safetensors(bytes: &[u8]) -> Result<BTreeMap<String, Tensor>, SciFormError> {
    if bytes.len() < HEADER_LEN_BYTES {
        return Err(SciFormError::parse(
            "safetensors file is shorter than its 8-byte header length",
        ));
    }
    let header_len = u64::from_le_bytes(
        bytes[..HEADER_LEN_BYTES]
            .try_into()
            .map_err(|_| SciFormError::parse("invalid safetensors header length"))?,
    ) as usize;
    if header_len == 0 || header_len > MAX_HEADER_BYTES {
        return Err(SciFormError::parse(format!(
            "safetensors header length {header_len} is outside 1..={MAX_HEADER_BYTES}"
        )));
    }
    let data_start = HEADER_LEN_BYTES
        .checked_add(header_len)
        .ok_or_else(|| SciFormError::parse("safetensors header length overflow"))?;
    if data_start > bytes.len() {
        return Err(SciFormError::parse(
            "safetensors header extends past the end of the file",
        ));
    }
    let header: serde_json::Value = serde_json::from_slice(&bytes[HEADER_LEN_BYTES..data_start])
        .map_err(|error| {
            SciFormError::parse(format!("invalid safetensors header JSON: {error}"))
        })?;
    let object = header
        .as_object()
        .ok_or_else(|| SciFormError::parse("safetensors header must be a JSON object"))?;
    let data = &bytes[data_start..];
    let mut tensors = BTreeMap::new();
    let mut ranges: Vec<(usize, usize, String)> = Vec::new();
    for (name, value) in object {
        if name == "__metadata__" {
            continue;
        }
        let entry = value.as_object().ok_or_else(|| {
            SciFormError::parse(format!("safetensors tensor {name:?} is not an object"))
        })?;
        let dtype = entry
            .get("dtype")
            .and_then(serde_json::Value::as_str)
            .ok_or_else(|| {
                SciFormError::parse(format!("safetensors tensor {name:?} has no dtype"))
            })?;
        let element_bytes = match dtype {
            "F64" => 8,
            "F32" => 4,
            other => {
                return Err(SciFormError::unsupported(format!(
                    "safetensors tensor {name:?} has unsupported dtype {other:?}; use F32 or F64"
                )))
            }
        };
        let shape_values = entry
            .get("shape")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| {
                SciFormError::parse(format!("safetensors tensor {name:?} has no shape"))
            })?;
        let mut shape = Vec::with_capacity(shape_values.len());
        for dimension in shape_values {
            let dimension = dimension.as_u64().ok_or_else(|| {
                SciFormError::parse(format!(
                    "safetensors tensor {name:?} has a non-integer shape"
                ))
            })?;
            shape.push(
                usize::try_from(dimension)
                    .map_err(|_| SciFormError::parse("safetensors dimension overflow"))?,
            );
        }
        let count: usize = shape.iter().try_fold(1usize, |acc, &dim| {
            acc.checked_mul(dim)
                .ok_or_else(|| SciFormError::parse("safetensors shape overflow"))
        })?;
        let offsets = entry
            .get("data_offsets")
            .and_then(serde_json::Value::as_array)
            .filter(|offsets| offsets.len() == 2)
            .ok_or_else(|| {
                SciFormError::parse(format!(
                    "safetensors tensor {name:?} has no [begin,end] data_offsets"
                ))
            })?;
        let begin = offsets[0]
            .as_u64()
            .and_then(|value| usize::try_from(value).ok())
            .ok_or_else(|| SciFormError::parse("safetensors offset is invalid"))?;
        let end = offsets[1]
            .as_u64()
            .and_then(|value| usize::try_from(value).ok())
            .ok_or_else(|| SciFormError::parse("safetensors offset is invalid"))?;
        let expected = count
            .checked_mul(element_bytes)
            .ok_or_else(|| SciFormError::parse("safetensors byte length overflow"))?;
        if end < begin || end - begin != expected || end > data.len() {
            return Err(SciFormError::parse(format!(
                "safetensors tensor {name:?} declares {} bytes but offsets [{begin},{end}] are invalid",
                expected
            )));
        }
        for (other_begin, other_end, other_name) in &ranges {
            if begin < *other_end && *other_begin < end {
                return Err(SciFormError::parse(format!(
                    "safetensors tensors {name:?} and {other_name:?} overlap"
                )));
            }
        }
        ranges.push((begin, end, name.clone()));
        let raw = &data[begin..end];
        let mut values = Vec::with_capacity(count);
        match dtype {
            "F64" => {
                for chunk in raw.chunks_exact(8) {
                    values.push(f64::from_le_bytes(chunk.try_into().map_err(|_| {
                        SciFormError::parse("safetensors F64 payload is truncated")
                    })?));
                }
            }
            "F32" => {
                for chunk in raw.chunks_exact(4) {
                    values.push(f32::from_le_bytes(
                        chunk.try_into().map_err(|_| {
                            SciFormError::parse("safetensors F32 payload is truncated")
                        })?,
                    ) as f64);
                }
            }
            _ => unreachable!(),
        }
        tensors.insert(
            name.clone(),
            Tensor {
                shape,
                data: values,
            },
        );
    }
    Ok(tensors)
}

/// Lower-case hexadecimal SHA-256 digest.
pub fn sha256_hex(bytes: &[u8]) -> String {
    let digest = Sha256::digest(bytes);
    let mut out = String::with_capacity(64);
    for byte in digest {
        out.push_str(&format!("{byte:02x}"));
    }
    out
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
        let error = parse_safetensors(b"short").unwrap_err();
        assert!(error.is_parse());
        let mut bytes = 4u64.to_le_bytes().to_vec();
        bytes.extend_from_slice(b"{bad");
        assert!(parse_safetensors(&bytes).is_err());
    }
}
