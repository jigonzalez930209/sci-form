//! Trained ANI models loaded from safetensors files.
//!
//! sci-form ships no ANI weights. The official model is TorchANI's **ANI-2x**
//! (Devereux et al., *J. Chem. Theory Comput.* 2020, 16, 4192–4202,
//! doi:10.1021/acs.jctc.0c00121), converted from `aiqm/ani-model-zoo` (MIT
//! licence, © 2020 AIQM) by `scripts/ani/convert_ani2x.py` and published as a
//! sci-form release asset; see [`official`]. A file carries its own AEV
//! constants, species order, self-atomic energies, networks, provenance,
//! licences and citations in its `sci_form_ani` metadata entry.

use std::collections::HashMap;
use std::path::Path;

use nalgebra::{DMatrix, DVector};
use serde::Deserialize;

use super::nn::{Activation, DenseLayer, FeedForwardNet};

/// The official converted ANI-2x files and where they are published.
pub mod official {
    /// Release that hosts the official files (not a `v*` tag).
    pub const WEIGHTS_RELEASE: &str =
        "https://github.com/jigonzalez930209/sci-form/releases/download/ani2x-weights-1/";
    /// `model_id` of the full 8-network ensemble.
    pub const ANI2X_8X_ID: &str = "ani2x-8x";
    /// File name of the full ensemble on [`WEIGHTS_RELEASE`].
    pub const ANI2X_8X_FILE: &str = "ani2x-8x.safetensors";
    /// SHA-256 of `ani2x-8x.safetensors`.
    pub const ANI2X_8X_SHA256: &str =
        "97dbd1be04cc48525f9de25e41281ce17f90dc713e5b80b110427b03a76cded3";
    /// `model_id` of the single-network file (member 0 of the ensemble).
    pub const ANI2X_MEMBER0_ID: &str = "ani2x-member0";
    /// File name of the single-network file on [`WEIGHTS_RELEASE`].
    pub const ANI2X_MEMBER0_FILE: &str = "ani2x-member0.safetensors";
    /// SHA-256 of `ani2x-member0.safetensors`.
    pub const ANI2X_MEMBER0_SHA256: &str =
        "056714f6e113961ca672ea5174039652f0846c69abcdeea0d9adc9f70d0b2117";
    /// Attribution appended to results of the official models.
    pub const ATTRIBUTION: &str =
        "TorchANI ANI-2x weights from aiqm/ani-model-zoo, MIT licence; cite Devereux et al., J. Chem. Theory Comput. 2020, 16, 4192";

    /// Expected SHA-256 for an official `model_id`, if it is one.
    pub fn expected_sha256(model_id: &str) -> Option<&'static str> {
        match model_id {
            ANI2X_8X_ID => Some(ANI2X_8X_SHA256),
            ANI2X_MEMBER0_ID => Some(ANI2X_MEMBER0_SHA256),
            _ => None,
        }
    }
}

const METADATA_KEY: &str = "sci_form_ani";
const FORMAT_VERSION: u32 = 1;

/// Behler–Parrinello AEV constants of a model (TorchANI naming).
#[derive(Debug, Clone, PartialEq, Deserialize)]
pub struct AevConstants {
    /// Radial cutoff (Å).
    #[serde(rename = "Rcr")]
    pub rcr: f64,
    /// Angular cutoff (Å).
    #[serde(rename = "Rca")]
    pub rca: f64,
    /// Radial Gaussian exponents (Å⁻²).
    #[serde(rename = "EtaR")]
    pub eta_r: Vec<f64>,
    /// Radial shifts (Å).
    #[serde(rename = "ShfR")]
    pub shf_r: Vec<f64>,
    /// Angular radial exponents (Å⁻²).
    #[serde(rename = "EtaA")]
    pub eta_a: Vec<f64>,
    /// Angular exponents ζ.
    #[serde(rename = "Zeta")]
    pub zeta: Vec<f64>,
    /// Angular radial shifts (Å).
    #[serde(rename = "ShfA")]
    pub shf_a: Vec<f64>,
    /// Angle sections θs (radians).
    #[serde(rename = "ShfZ")]
    pub shf_z: Vec<f64>,
}

impl AevConstants {
    /// Radial features per neighbour species.
    pub fn radial_len(&self) -> usize {
        self.eta_r.len() * self.shf_r.len()
    }

    /// Angular features per neighbour-species pair.
    pub fn angular_len(&self) -> usize {
        self.eta_a.len() * self.zeta.len() * self.shf_a.len() * self.shf_z.len()
    }

    /// Total AEV length for `n_species` species.
    pub fn aev_len(&self, n_species: usize) -> usize {
        n_species * self.radial_len() + n_species * (n_species + 1) / 2 * self.angular_len()
    }

    /// [`Self::aev_len`] with overflow checking, for untrusted files.
    fn checked_aev_len(&self, n_species: usize) -> Option<usize> {
        let radial = self.eta_r.len().checked_mul(self.shf_r.len())?;
        let angular = [self.zeta.len(), self.shf_a.len(), self.shf_z.len()]
            .iter()
            .try_fold(self.eta_a.len(), |acc, &n| acc.checked_mul(n))?;
        let pairs = n_species.checked_mul(n_species.checked_add(1)?)? / 2;
        n_species
            .checked_mul(radial)?
            .checked_add(pairs.checked_mul(angular)?)
    }

    fn validate(&self) -> Result<(), String> {
        let finite = |v: &[f64]| !v.is_empty() && v.iter().all(|x| x.is_finite());
        if !(self.rcr.is_finite() && self.rcr > 0.0 && self.rca.is_finite() && self.rca > 0.0) {
            return Err("ANI model has invalid cutoffs".into());
        }
        if self.rca > self.rcr {
            return Err("ANI model angular cutoff exceeds the radial cutoff".into());
        }
        for (name, v) in [
            ("EtaR", &self.eta_r),
            ("ShfR", &self.shf_r),
            ("EtaA", &self.eta_a),
            ("Zeta", &self.zeta),
            ("ShfA", &self.shf_a),
            ("ShfZ", &self.shf_z),
        ] {
            if !finite(v) {
                return Err(format!(
                    "ANI model AEV constant {name} is empty or not finite"
                ));
            }
            if v.len() > MAX_AEV_CONSTANTS {
                return Err(format!(
                    "ANI model AEV constant {name} has {} values (at most {MAX_AEV_CONSTANTS})",
                    v.len()
                ));
            }
        }
        Ok(())
    }
}

/// Limits on sizes read from untrusted files: generous for any ANI model
/// (ANI-2x has 16 constants per list, 8 members and a 1008-entry AEV), but
/// low enough that a small crafted file cannot request gigabytes.
const MAX_AEV_CONSTANTS: usize = 64;
const MAX_AEV_LEN: usize = 65_536;
const MAX_MEMBERS: usize = 64;

#[derive(Deserialize)]
struct LayerSpec {
    #[serde(rename = "in")]
    n_in: usize,
    out: usize,
    activation: String,
    alpha: Option<f64>,
}

#[derive(Deserialize)]
struct Metadata {
    format_version: u32,
    model_id: String,
    label: String,
    species: Vec<String>,
    atomic_numbers: Vec<u8>,
    aev: AevConstants,
    sae: HashMap<String, f64>,
    members: Vec<usize>,
    layers: HashMap<String, Vec<LayerSpec>>,
    #[serde(default)]
    citations: Vec<String>,
}

/// A trained ANI model: AEV constants, species, self energies and an
/// ensemble of per-element networks.
#[derive(Debug, Clone)]
pub struct AniModel {
    model_id: String,
    label: String,
    verified: bool,
    species: Vec<u8>,
    aev: AevConstants,
    self_energies: Vec<f64>,
    members: Vec<HashMap<u8, FeedForwardNet>>,
    citations: Vec<String>,
}

impl AniModel {
    /// Load a model from the bytes of a sci-form ANI safetensors file.
    ///
    /// A file whose `model_id` is official ([`official::expected_sha256`])
    /// must match its pinned checksum; any other file loads as unverified.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, String> {
        let file = sci_form_core::safetensors::parse(bytes)
            .map_err(|e| format!("invalid ANI weights file: {e}"))?;
        let raw = file.metadata.get(METADATA_KEY).ok_or_else(|| {
            format!("not a sci-form ANI weights file: metadata entry {METADATA_KEY:?} is missing")
        })?;
        let meta: Metadata =
            serde_json::from_str(raw).map_err(|e| format!("invalid ANI weights metadata: {e}"))?;
        if meta.format_version != FORMAT_VERSION {
            return Err(format!(
                "unsupported ANI weights format_version {} (expected {FORMAT_VERSION})",
                meta.format_version
            ));
        }
        let verified = match official::expected_sha256(&meta.model_id) {
            Some(expected) => {
                let actual = sci_form_core::safetensors::sha256_hex(bytes);
                if actual != expected {
                    return Err(format!(
                        "file claims official model {:?} but its SHA-256 is {actual}, expected {expected}; re-download it from {}",
                        meta.model_id,
                        official::WEIGHTS_RELEASE
                    ));
                }
                true
            }
            None => false,
        };
        meta.aev.validate()?;
        if meta.species.is_empty() || meta.species.len() != meta.atomic_numbers.len() {
            return Err("ANI model species and atomic_numbers differ in length".into());
        }
        let mut seen = std::collections::HashSet::new();
        if !meta
            .atomic_numbers
            .iter()
            .all(|z| *z > 0 && seen.insert(*z))
        {
            return Err("ANI model atomic_numbers must be unique and non-zero".into());
        }
        let self_energies = meta
            .species
            .iter()
            .map(|s| {
                meta.sae
                    .get(s)
                    .copied()
                    .filter(|e| e.is_finite())
                    .ok_or_else(|| format!("ANI model has no self energy for {s}"))
            })
            .collect::<Result<Vec<_>, _>>()?;
        if meta.members.is_empty() || meta.members.len() > MAX_MEMBERS {
            return Err(format!(
                "ANI model must have 1 to {MAX_MEMBERS} ensemble members, found {}",
                meta.members.len()
            ));
        }
        let mut seen_members = std::collections::HashSet::new();
        if !meta.members.iter().all(|m| seen_members.insert(*m)) {
            return Err("ANI model lists duplicate ensemble members".into());
        }
        let aev_len = meta
            .aev
            .checked_aev_len(meta.species.len())
            .filter(|&n| n <= MAX_AEV_LEN)
            .ok_or_else(|| format!("ANI model AEV length exceeds {MAX_AEV_LEN}"))?;
        let mut members = Vec::with_capacity(meta.members.len());
        for &member in &meta.members {
            let mut nets = HashMap::new();
            for (symbol, &z) in meta.species.iter().zip(&meta.atomic_numbers) {
                let specs = meta
                    .layers
                    .get(symbol)
                    .ok_or_else(|| format!("ANI model has no layer spec for {symbol}"))?;
                let net = build_net(&file.tensors, member, symbol, specs, aev_len)?;
                nets.insert(z, net);
            }
            members.push(nets);
        }
        let label = if verified || !meta.label.to_ascii_lowercase().contains("ani-2x") {
            meta.label
        } else {
            format!("custom ANI model {:?} (unverified)", meta.model_id)
        };
        Ok(Self {
            model_id: meta.model_id,
            label,
            verified,
            species: meta.atomic_numbers,
            aev: meta.aev,
            self_energies,
            members,
            citations: meta.citations,
        })
    }

    /// Load a model from a file path.
    pub fn from_path(path: &Path) -> Result<Self, String> {
        let bytes = std::fs::read(path)
            .map_err(|e| format!("cannot read ANI weights {}: {e}", path.display()))?;
        Self::from_bytes(&bytes)
    }

    /// The file's `model_id` (e.g. `ani2x-8x`).
    pub fn model_id(&self) -> &str {
        &self.model_id
    }

    /// Human-readable label; only verified official files are called ANI-2x.
    pub fn label(&self) -> &str {
        &self.label
    }

    /// Whether this is an official file whose checksum was verified.
    pub fn verified(&self) -> bool {
        self.verified
    }

    /// Provenance string attached to every result of this model.
    pub fn provenance(&self) -> String {
        if self.verified {
            format!("{} ({})", self.label, official::ATTRIBUTION)
        } else {
            format!("{} — not an official sci-form model", self.label)
        }
    }

    /// Supported atomic numbers, in the model's species order.
    pub fn species(&self) -> &[u8] {
        &self.species
    }

    /// Number of ensemble members.
    pub fn ensemble_size(&self) -> usize {
        self.members.len()
    }

    /// AEV constants.
    pub fn aev(&self) -> &AevConstants {
        &self.aev
    }

    /// Self-atomic energy (Hartree) of element `z`.
    pub fn self_energy(&self, z: u8) -> Option<f64> {
        self.species_index(z).map(|i| self.self_energies[i])
    }

    /// Index of element `z` in the species order.
    pub fn species_index(&self, z: u8) -> Option<usize> {
        self.species.iter().position(|s| *s == z)
    }

    /// Ensemble members: per-element networks.
    pub fn members(&self) -> &[HashMap<u8, FeedForwardNet>] {
        &self.members
    }

    /// Citations carried by the file.
    pub fn citations(&self) -> &[String] {
        &self.citations
    }
}

fn build_net(
    tensors: &std::collections::BTreeMap<String, sci_form_core::safetensors::Tensor>,
    member: usize,
    symbol: &str,
    specs: &[LayerSpec],
    aev_len: usize,
) -> Result<FeedForwardNet, String> {
    if specs.is_empty() {
        return Err(format!("ANI model network {symbol} has no layers"));
    }
    let mut layers = Vec::with_capacity(specs.len());
    let mut expected_in = aev_len;
    for (index, spec) in specs.iter().enumerate() {
        let n = index + 1;
        if spec.out == 0 {
            return Err(format!(
                "ANI model network {symbol} layer {n} has no outputs"
            ));
        }
        if spec.n_in != expected_in {
            return Err(format!(
                "ANI model network {symbol} layer {n}: input {} but expected {expected_in}",
                spec.n_in
            ));
        }
        let weight = tensor(
            tensors,
            &format!("m{member}.{symbol}.l{n}.weight"),
            &[spec.out, spec.n_in],
        )?;
        let bias = tensor(
            tensors,
            &format!("m{member}.{symbol}.l{n}.bias"),
            &[spec.out],
        )?;
        let activation = match (spec.activation.as_str(), spec.alpha) {
            ("celu", Some(alpha)) if alpha.is_finite() && alpha > 0.0 => Activation::Celu { alpha },
            ("gelu", _) => Activation::Gelu,
            ("identity", _) => Activation::None,
            (other, _) => {
                return Err(format!(
                    "ANI model network {symbol} layer {n}: unsupported activation {other:?}"
                ))
            }
        };
        layers.push(DenseLayer {
            weights: DMatrix::from_row_slice(spec.out, spec.n_in, weight),
            bias: DVector::from_column_slice(bias),
            activation,
        });
        expected_in = spec.out;
    }
    if expected_in != 1 {
        return Err(format!("ANI model network {symbol} must end in one output"));
    }
    Ok(FeedForwardNet::new(layers))
}

fn tensor<'a>(
    tensors: &'a std::collections::BTreeMap<String, sci_form_core::safetensors::Tensor>,
    name: &str,
    shape: &[usize],
) -> Result<&'a [f64], String> {
    let t = tensors
        .get(name)
        .ok_or_else(|| format!("ANI weights file lacks tensor {name}"))?;
    if t.shape != shape {
        return Err(format!(
            "ANI tensor {name} has shape {:?}, expected {shape:?}",
            t.shape
        ));
    }
    if !t.data.iter().all(|v| v.is_finite()) {
        return Err(format!("ANI tensor {name} contains non-finite values"));
    }
    Ok(&t.data)
}

/// Builders for small synthetic model files used by unit tests.
#[cfg(test)]
pub(crate) mod test_support {
    use std::collections::BTreeMap;

    /// Two species (H, O); AEV length 2·2 + 3·4 = 16; nets 16-4-1.
    pub fn synthetic_model_bytes(model_id: &str, label: &str, members: usize) -> Vec<u8> {
        synthetic_with(model_id, label, members, |_| {})
    }

    /// [`synthetic_model_bytes`] with the metadata edited by `edit`.
    pub fn synthetic_with(
        model_id: &str,
        label: &str,
        members: usize,
        edit: impl FnOnce(&mut serde_json::Value),
    ) -> Vec<u8> {
        let species = [("H", 1u8), ("O", 8u8)];
        let mut tensors: BTreeMap<String, (Vec<usize>, Vec<f32>)> = BTreeMap::new();
        let dims = [16usize, 4, 1];
        let mut seed = 0.37f32;
        let mut next = || {
            seed = (seed * 9.71 + 0.13).fract();
            seed - 0.5
        };
        for m in 0..members {
            for (symbol, _) in species {
                for n in 1..dims.len() {
                    let (n_in, n_out) = (dims[n - 1], dims[n]);
                    let w: Vec<f32> = (0..n_in * n_out).map(|_| next()).collect();
                    let b: Vec<f32> = (0..n_out).map(|_| 0.1 * next()).collect();
                    tensors.insert(format!("m{m}.{symbol}.l{n}.weight"), (vec![n_out, n_in], w));
                    tensors.insert(format!("m{m}.{symbol}.l{n}.bias"), (vec![n_out], b));
                }
            }
        }
        let layers = serde_json::json!([
            {"in": 16, "out": 4, "activation": "celu", "alpha": 0.1},
            {"in": 4, "out": 1, "activation": "identity", "alpha": null}
        ]);
        let mut meta = serde_json::json!({
            "format_version": 1,
            "model_id": model_id,
            "label": label,
            "species": ["H", "O"],
            "atomic_numbers": [1, 8],
            "aev": {"Rcr": 4.0, "Rca": 3.0, "EtaR": [16.0], "ShfR": [0.9, 1.5],
                    "EtaA": [8.0], "Zeta": [32.0], "ShfA": [0.9, 1.5],
                    "ShfZ": [std::f64::consts::FRAC_PI_8, 3.0 * std::f64::consts::FRAC_PI_8]},
            "sae": {"H": -0.5, "O": -75.0},
            "members": (0..members).collect::<Vec<_>>(),
            "layers": {"H": layers, "O": layers},
            "citations": ["synthetic"],
        });
        edit(&mut meta);
        write(&tensors, &meta.to_string())
    }

    /// Serialize F32 tensors with one `sci_form_ani` metadata entry.
    pub fn write(tensors: &BTreeMap<String, (Vec<usize>, Vec<f32>)>, meta: &str) -> Vec<u8> {
        let mut header = serde_json::Map::new();
        header.insert(
            "__metadata__".into(),
            serde_json::json!({ "sci_form_ani": meta }),
        );
        let mut payload = Vec::new();
        for (name, (shape, data)) in tensors {
            let begin = payload.len();
            for v in data {
                payload.extend_from_slice(&v.to_le_bytes());
            }
            header.insert(
                name.clone(),
                serde_json::json!({"dtype": "F32", "shape": shape, "data_offsets": [begin, payload.len()]}),
            );
        }
        let json = serde_json::Value::Object(header).to_string();
        let mut out = (json.len() as u64).to_le_bytes().to_vec();
        out.extend_from_slice(json.as_bytes());
        out.extend_from_slice(&payload);
        out
    }
}

#[cfg(test)]
mod tests {
    use super::test_support::*;
    use super::*;

    #[test]
    fn loads_synthetic_one_member_file() {
        let model = AniModel::from_bytes(&synthetic_model_bytes("toy", "toy model", 1)).unwrap();
        assert_eq!(model.species(), &[1, 8]);
        assert_eq!(model.ensemble_size(), 1);
        assert_eq!(model.aev().aev_len(2), 16);
        assert_eq!(model.self_energy(8), Some(-75.0));
        assert_eq!(model.self_energy(6), None);
        assert_eq!(model.members()[0][&1].input_dim(), 16);
        assert!(matches!(
            model.members()[0][&1].layers[0].activation,
            Activation::Celu { alpha } if alpha == 0.1
        ));
    }

    #[test]
    fn rejects_missing_metadata() {
        let bytes = write(&Default::default(), "{}");
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("metadata"), "{err}");
        let mut header = b"{}".to_vec();
        let mut bytes = (header.len() as u64).to_le_bytes().to_vec();
        bytes.append(&mut header);
        assert!(AniModel::from_bytes(&bytes)
            .unwrap_err()
            .contains("sci_form_ani"));
    }

    #[test]
    fn rejects_truncated_file() {
        let bytes = synthetic_model_bytes("toy", "toy", 1);
        assert!(AniModel::from_bytes(&bytes[..bytes.len() - 4]).is_err());
        assert!(AniModel::from_bytes(&bytes[..5]).is_err());
    }

    #[test]
    fn rejects_layer_shape_mismatch() {
        let bytes = synthetic_model_bytes("toy", "toy", 1);
        // Same byte length keeps offsets valid; only the declared input changes.
        let needle = br#"\"in\":16"#;
        let mut edited = bytes.clone();
        let at = edited
            .windows(needle.len())
            .position(|w| w == needle)
            .expect("layer spec in metadata");
        edited[at + needle.len() - 1] = b'5';
        let err = AniModel::from_bytes(&edited).unwrap_err();
        assert!(err.contains("input"), "{err}");
    }

    #[test]
    fn rejects_oversized_aev_constants() {
        // A long constant list would make the AEV (and every compute call)
        // allocate gigabytes from a tiny file.
        let bytes = synthetic_with("toy", "toy", 1, |m| {
            m["aev"]["ShfR"] = serde_json::json!(vec![1.0; 100_000]);
        });
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("ShfR"), "{err}");
        // Lists within the per-list cap whose product is still enormous.
        let bytes = synthetic_with("toy", "toy", 1, |m| {
            for k in ["EtaA", "Zeta", "ShfA", "ShfZ"] {
                m["aev"][k] = serde_json::json!(vec![1.0; 64]);
            }
        });
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("AEV length"), "{err}");
    }

    #[test]
    fn rejects_empty_layer() {
        let bytes = synthetic_with("toy", "toy", 1, |m| {
            m["layers"]["H"][0]["out"] = serde_json::json!(0);
        });
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("no outputs"), "{err}");
    }

    #[test]
    fn rejects_duplicate_or_too_many_members() {
        let bytes = synthetic_with("toy", "toy", 1, |m| {
            m["members"] = serde_json::json!(vec![0; 100_000]);
        });
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("members"), "{err}");
        let bytes = synthetic_with("toy", "toy", 1, |m| {
            m["members"] = serde_json::json!([0, 0]);
        });
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("duplicate"), "{err}");
    }

    #[test]
    fn official_id_with_wrong_sha_is_error() {
        let bytes = synthetic_model_bytes(official::ANI2X_8X_ID, "ANI-2x (8-model ensemble)", 1);
        let err = AniModel::from_bytes(&bytes).unwrap_err();
        assert!(err.contains("SHA-256"), "{err}");
    }

    #[test]
    fn unknown_id_loads_unverified() {
        let model =
            AniModel::from_bytes(&synthetic_model_bytes("my-net", "My ANI-2x clone", 2)).unwrap();
        assert!(!model.verified());
        assert!(!model.label().contains("ANI-2x"), "{}", model.label());
        assert!(model.provenance().contains("not an official"));
        let plain = AniModel::from_bytes(&synthetic_model_bytes("my-net", "My net", 1)).unwrap();
        assert_eq!(plain.label(), "My net");
    }
}
