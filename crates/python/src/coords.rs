//! Zero-copy NumPy buffer and Python sequence coordinate extractors.

use pyo3::prelude::*;

use crate::buffer::{F64ReadBuffer, ReadBufferAttempt};
use crate::errors::value_error;
use crate::system::coords_to_positions;

/// Extract molecular coordinates as `Vec<[f64; 3]>` (Å).
///
/// Accepts:
/// - C-contiguous `float64` NumPy arrays of shape `(N, 3)` or `(3N,)` (zero-copy borrow),
/// - nested Python sequences `[[x, y, z], ...]`, or
/// - flat Python sequences `[x0, y0, z0, ...]`.
pub(crate) fn extract_coords(obj: &Bound<'_, PyAny>) -> PyResult<Vec<[f64; 3]>> {
    match F64ReadBuffer::try_read_f64(obj)? {
        ReadBufferAttempt::Borrowed(buf) => {
            let slice = buf.as_slice();
            if !slice.len().is_multiple_of(3) {
                return Err(value_error(format!(
                    "Coordinate buffer length {} is not a multiple of 3",
                    slice.len()
                )));
            }
            if let Some((idx, &val)) = slice.iter().enumerate().find(|(_, v)| !v.is_finite()) {
                return Err(value_error(format!(
                    "Coordinate at flat index {idx} is non-finite ({val})"
                )));
            }
            Ok(coords_to_positions(slice))
        }
        ReadBufferAttempt::NotABuffer => {
            if let Ok(triples) = obj.extract::<Vec<[f64; 3]>>() {
                for (i, xyz) in triples.iter().enumerate() {
                    if let Some(&val) = xyz.iter().find(|v| !v.is_finite()) {
                        return Err(value_error(format!(
                            "Coordinate for atom {i} is non-finite ({val})"
                        )));
                    }
                }
                return Ok(triples);
            }
            let flat = obj.extract::<Vec<f64>>().map_err(|_| {
                value_error(
                    "Expected a C-contiguous float64 NumPy array of shape (N, 3) or (3N,), \
                     or a Python sequence of floats / [x, y, z] triples.",
                )
            })?;
            if !flat.len().is_multiple_of(3) {
                return Err(value_error(format!(
                    "coords length {} is not a multiple of 3",
                    flat.len()
                )));
            }
            if let Some((idx, &val)) = flat.iter().enumerate().find(|(_, v)| !v.is_finite()) {
                return Err(value_error(format!(
                    "Coordinate at flat index {idx} is non-finite ({val})"
                )));
            }
            Ok(coords_to_positions(&flat))
        }
    }
}

/// Extract molecular coordinates as a flat `Vec<f64>` (`[x0, y0, z0, ...]`, Å).
///
/// Accepts C-contiguous `float64` NumPy arrays of shape `(3N,)` or `(N, 3)`,
/// nested Python sequences `[[x, y, z], ...]`, or flat Python sequences.
pub(crate) fn extract_coords_flat(obj: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    match F64ReadBuffer::try_read_f64(obj)? {
        ReadBufferAttempt::Borrowed(buf) => {
            let slice = buf.as_slice();
            if !slice.len().is_multiple_of(3) {
                return Err(value_error(format!(
                    "Coordinate buffer length {} is not a multiple of 3",
                    slice.len()
                )));
            }
            if let Some((idx, &val)) = slice.iter().enumerate().find(|(_, v)| !v.is_finite()) {
                return Err(value_error(format!(
                    "Coordinate at flat index {idx} is non-finite ({val})"
                )));
            }
            Ok(slice.to_vec())
        }
        ReadBufferAttempt::NotABuffer => {
            if let Ok(triples) = obj.extract::<Vec<[f64; 3]>>() {
                let mut flat = Vec::with_capacity(triples.len() * 3);
                for (i, xyz) in triples.iter().enumerate() {
                    if let Some(&val) = xyz.iter().find(|v| !v.is_finite()) {
                        return Err(value_error(format!(
                            "Coordinate for atom {i} is non-finite ({val})"
                        )));
                    }
                    flat.extend_from_slice(xyz);
                }
                return Ok(flat);
            }
            let flat = obj.extract::<Vec<f64>>().map_err(|_| {
                value_error(
                    "Expected a C-contiguous float64 NumPy array of shape (N, 3) or (3N,), \
                     or a Python sequence of floats / [x, y, z] triples.",
                )
            })?;
            if !flat.len().is_multiple_of(3) {
                return Err(value_error(format!(
                    "coords length {} is not a multiple of 3",
                    flat.len()
                )));
            }
            if let Some((idx, &val)) = flat.iter().enumerate().find(|(_, v)| !v.is_finite()) {
                return Err(value_error(format!(
                    "Coordinate at flat index {idx} is non-finite ({val})"
                )));
            }
            Ok(flat)
        }
    }
}
