//! Minimal reader for the [safetensors](https://github.com/huggingface/safetensors)
//! format: an 8-byte little-endian header length, a JSON header, then raw
//! little-endian tensor bytes. Only `F32` and `F64` tensors are supported;
//! values are widened to `f64`. String `__metadata__` is returned as-is.

use std::collections::BTreeMap;

use crate::error::SciFormError;

/// Safetensors header prefix: 8-byte little-endian header length.
const HEADER_LEN_BYTES: usize = 8;
const MAX_HEADER_BYTES: usize = 100 * 1024 * 1024;

/// One decoded tensor (values widened to `f64`).
#[derive(Debug, Clone, PartialEq)]
pub struct Tensor {
    pub shape: Vec<usize>,
    pub data: Vec<f64>,
}

/// A parsed safetensors file.
#[derive(Debug, Clone, Default)]
pub struct SafeTensors {
    pub tensors: BTreeMap<String, Tensor>,
    pub metadata: BTreeMap<String, String>,
}

/// Parse and validate a safetensors buffer (bounds, overlaps, dtypes).
pub fn parse(bytes: &[u8]) -> Result<SafeTensors, SciFormError> {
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
    let mut metadata = BTreeMap::new();
    let mut ranges: Vec<(usize, usize, String)> = Vec::new();
    for (name, value) in object {
        if name == "__metadata__" {
            let entries = value.as_object().ok_or_else(|| {
                SciFormError::parse("safetensors __metadata__ must be a JSON object")
            })?;
            for (key, entry) in entries {
                let text = entry.as_str().ok_or_else(|| {
                    SciFormError::parse(format!(
                        "safetensors __metadata__ value {key:?} must be a string"
                    ))
                })?;
                metadata.insert(key.clone(), text.to_string());
            }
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
                let (chunks, rest) = raw.as_chunks::<8>();
                if !rest.is_empty() {
                    return Err(SciFormError::parse("safetensors F64 payload is truncated"));
                }
                values.extend(chunks.iter().map(|chunk| f64::from_le_bytes(*chunk)));
            }
            "F32" => {
                let (chunks, rest) = raw.as_chunks::<4>();
                if !rest.is_empty() {
                    return Err(SciFormError::parse("safetensors F32 payload is truncated"));
                }
                values.extend(
                    chunks
                        .iter()
                        .map(|chunk| f64::from(f32::from_le_bytes(*chunk))),
                );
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
    Ok(SafeTensors { tensors, metadata })
}

/// Lower-case hexadecimal SHA-256 digest.
#[cfg(feature = "sha256")]
pub fn sha256_hex(bytes: &[u8]) -> String {
    use sha2::{Digest, Sha256};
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

    fn buffer(header: &str, payload: &[u8]) -> Vec<u8> {
        let mut out = (header.len() as u64).to_le_bytes().to_vec();
        out.extend_from_slice(header.as_bytes());
        out.extend_from_slice(payload);
        out
    }

    #[test]
    fn parse_returns_metadata() {
        let mut payload = 1.0f32.to_le_bytes().to_vec();
        payload.extend_from_slice(&2.0f32.to_le_bytes());
        let bytes = buffer(
            r#"{"__metadata__":{"k":"v"},"t":{"dtype":"F32","shape":[2],"data_offsets":[0,8]}}"#,
            &payload,
        );
        let parsed = parse(&bytes).unwrap();
        assert_eq!(parsed.metadata["k"], "v");
        assert_eq!(parsed.tensors["t"].data, vec![1.0, 2.0]);
        assert_eq!(parsed.tensors["t"].shape, vec![2]);
    }

    #[test]
    fn rejects_truncated_payload() {
        let bytes = buffer(
            r#"{"t":{"dtype":"F32","shape":[2],"data_offsets":[0,8]}}"#,
            &[0u8; 4],
        );
        assert!(parse(&bytes).is_err());
        assert!(parse(&[1, 2, 3]).is_err());
    }

    #[test]
    fn rejects_non_string_metadata() {
        let bytes = buffer(r#"{"__metadata__":{"k":1}}"#, &[]);
        assert!(parse(&bytes).is_err());
    }

    #[cfg(feature = "sha256")]
    #[test]
    fn sha256_of_empty_input() {
        assert_eq!(
            sha256_hex(b""),
            "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
        );
    }
}
