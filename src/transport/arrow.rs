//! Columnar, Arrow-*like* memory layouts for zero-copy data transfer.
//!
//! This is **not** the Apache Arrow IPC format: the crate has no `arrow`
//! dependency and emits no IPC stream. The layout mirrors Arrow's columnar
//! idea (one typed column per field, `#[repr(C)]` primitives) so that a
//! consumer can build a real Arrow batch from it cheaply, but the bytes
//! are sci-form's own. The audit (reports/auditoria-total.md, P2-49) flagged
//! the previous "Arrow-compatible" wording as an overstatement.
//!
//! Native endianness is assumed; a cross-endian consumer must byte-swap.
//!
//! Provides flat, typed-array compatible buffers that can be directly
//! transferred to JavaScript TypedArrays (Float64Array, Int32Array, etc.)
//! without serialization overhead.
//!
//! **Endianness**: All buffers use **native byte order** (little-endian on x86/ARM,
//! the dominant platforms for WASM and server targets). This is consistent with
//! the Arrow IPC specification which requires little-endian. Big-endian hosts
//! would need byte-swapping before interop with Arrow consumers.
//!
//! Column organization is Arrow-like for interoperability at the schema level,
//! but this module does not emit raw Arrow IPC byte streams.
//! - Values buffer: contiguous typed array
//! - Offsets buffer: for variable-length data (strings, nested arrays)
//! - Null bitmap: optional validity buffer

use serde::{Deserialize, Serialize};

/// A columnar buffer of f64 values with shape metadata.
///
/// Designed for zero-copy transfer to JavaScript `Float64Array`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Float64Column {
    /// Column name/label.
    pub name: String,
    /// Flat f64 values.
    pub values: Vec<f64>,
    /// Shape of the data: e.g., \[n_rows\] for 1D, \[n_rows, n_cols\] for 2D.
    pub shape: Vec<usize>,
}

/// A columnar buffer of i32 values.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Int32Column {
    /// Column name/label.
    pub name: String,
    /// Flat i32 values.
    pub values: Vec<i32>,
    /// Shape of the data.
    pub shape: Vec<usize>,
}

/// A columnar buffer of u8 values (for element arrays, flags, etc.).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Uint8Column {
    /// Column name/label.
    pub name: String,
    /// Flat u8 values.
    pub values: Vec<u8>,
    /// Shape of the data.
    pub shape: Vec<usize>,
}

/// A record batch: a named collection of typed columns.
///
/// This is the primary unit for zero-copy data transfer.
/// Analogous to Arrow RecordBatch.
#[derive(Debug, Clone, Serialize, Deserialize, Default)]
pub struct RecordBatch {
    /// Number of rows in the batch.
    pub num_rows: usize,
    /// Schema: column names and types.
    pub schema: Vec<ColumnSchema>,
    /// Float64 columns.
    pub float_columns: Vec<Float64Column>,
    /// Int32 columns.
    pub int_columns: Vec<Int32Column>,
    /// Uint8 columns.
    pub uint8_columns: Vec<Uint8Column>,
}

/// Schema entry for a column.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ColumnSchema {
    /// Column name/label.
    pub name: String,
    /// Element type of the column.
    pub dtype: DataType,
    /// Shape of the column: `[n_rows]` for 1D, `[n_rows, n_cols]` for 2D.
    pub shape: Vec<usize>,
}

/// Supported data types.
///
/// These mirror the column kinds this module can carry; the variants are
/// deliberately kept in sync with [`RecordBatch::float_columns`],
/// [`RecordBatch::int_columns`] and [`RecordBatch::uint8_columns`].
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum DataType {
    /// 64-bit IEEE-754 floating point column.
    Float64,
    /// 32-bit signed integer column.
    Int32,
    /// 8-bit unsigned integer column.
    Uint8,
}

impl RecordBatch {
    /// Create an empty batch.
    pub fn new() -> Self {
        Self {
            num_rows: 0,
            schema: Vec::new(),
            float_columns: Vec::new(),
            int_columns: Vec::new(),
            uint8_columns: Vec::new(),
        }
    }

    /// Add a Float64 column.
    pub fn add_float64(&mut self, name: &str, values: Vec<f64>, shape: Vec<usize>) {
        if !shape.is_empty() {
            self.num_rows = shape[0];
        }
        self.schema.push(ColumnSchema {
            name: name.to_string(),
            dtype: DataType::Float64,
            shape: shape.clone(),
        });
        self.float_columns.push(Float64Column {
            name: name.to_string(),
            values,
            shape,
        });
    }

    /// Add an Int32 column.
    pub fn add_int32(&mut self, name: &str, values: Vec<i32>, shape: Vec<usize>) {
        if !shape.is_empty() {
            self.num_rows = shape[0];
        }
        self.schema.push(ColumnSchema {
            name: name.to_string(),
            dtype: DataType::Int32,
            shape: shape.clone(),
        });
        self.int_columns.push(Int32Column {
            name: name.to_string(),
            values,
            shape,
        });
    }

    /// Add a Uint8 column.
    pub fn add_uint8(&mut self, name: &str, values: Vec<u8>, shape: Vec<usize>) {
        if !shape.is_empty() {
            self.num_rows = shape[0];
        }
        self.schema.push(ColumnSchema {
            name: name.to_string(),
            dtype: DataType::Uint8,
            shape: shape.clone(),
        });
        self.uint8_columns.push(Uint8Column {
            name: name.to_string(),
            values,
            shape,
        });
    }

    /// Total byte size of all buffers (for transfer cost estimation).
    pub fn byte_size(&self) -> usize {
        let f64_bytes: usize = self.float_columns.iter().map(|c| c.values.len() * 8).sum();
        let i32_bytes: usize = self.int_columns.iter().map(|c| c.values.len() * 4).sum();
        let u8_bytes: usize = self.uint8_columns.iter().map(|c| c.values.len()).sum();
        f64_bytes + i32_bytes + u8_bytes
    }

    /// Number of columns.
    pub fn num_columns(&self) -> usize {
        self.schema.len()
    }
}

/// Pack conformer results into a columnar batch (Arrow-like layout).
///
/// Columns: `success` (i32), `num_atoms` (i32), `time_ms` (f64), `coords`
/// (f64, shape `[total_atoms, 3]`) and `elements` (u8, shape `[total_atoms]`).
///
/// `num_rows` is the number of conformers, not the number of atoms. The
/// per-conformer columns hold one value per row; `coords` and `elements`
/// are atom-major payload columns whose leading dimension is
/// `sum(num_atoms)`. Failed conformers (with an `error`) are packed as
/// zero-atom rows with `success = 0`.
///
/// # Errors
///
/// Returns [`SciFormError::Validation`](crate::SciFormError::Validation) when
/// a result is internally inconsistent (`coords.len() != 3 * num_atoms` or
/// `elements.len() != num_atoms`). Such a row cannot be represented without
/// silently dropping data.
pub fn pack_conformers(
    results: &[crate::ConformerResult],
) -> Result<RecordBatch, crate::SciFormError> {
    for (index, result) in results.iter().enumerate() {
        let expected_coords = result.num_atoms.saturating_mul(3);
        if result.coords.len() != expected_coords || result.elements.len() != result.num_atoms {
            return Err(crate::SciFormError::validation(format!(
                "Conformer {index} ('{}') has inconsistent shape: num_atoms {}, coords {}, elements {}. Expected coords {} and elements {}.",
                result.smiles,
                result.num_atoms,
                result.coords.len(),
                result.elements.len(),
                expected_coords,
                result.num_atoms
            )));
        }
    }

    let n = results.len();
    let mut batch = RecordBatch::new();

    // Success flag (1=ok, 0=failed)
    let success: Vec<i32> = results
        .iter()
        .map(|r| if r.error.is_none() { 1 } else { 0 })
        .collect();
    batch.add_int32("success", success, vec![n]);

    // Number of atoms per molecule
    let num_atoms: Vec<i32> = results.iter().map(|r| r.num_atoms as i32).collect();
    batch.add_int32("num_atoms", num_atoms, vec![n]);

    // Timing
    let times: Vec<f64> = results.iter().map(|r| r.time_ms).collect();
    batch.add_float64("time_ms", times, vec![n]);

    // All coordinates flattened (for successful molecules)
    let all_coords: Vec<f64> = results
        .iter()
        .flat_map(|r| r.coords.iter().copied())
        .collect();
    let total_atoms: usize = results.iter().map(|r| r.num_atoms).sum();
    batch.add_float64("coords", all_coords, vec![total_atoms, 3]);

    // All elements flattened
    let all_elements: Vec<u8> = results
        .iter()
        .flat_map(|r| r.elements.iter().copied())
        .collect();
    batch.add_uint8("elements", all_elements, vec![total_atoms]);
    // `add_*` records each column's leading shape dimension; the conformer
    // row count is what the batch-level row count means.
    batch.num_rows = n;

    Ok(batch)
}

/// Pack an ESP grid into a columnar batch (Arrow-like layout).
pub fn pack_esp_grid(grid: &crate::esp::EspGrid) -> RecordBatch {
    let mut batch = RecordBatch::new();

    batch.add_float64(
        "values",
        grid.values.clone(),
        vec![grid.dims[0], grid.dims[1], grid.dims[2]],
    );
    batch.add_float64("origin", grid.origin.to_vec(), vec![3]);
    batch.add_int32(
        "dims",
        grid.dims.iter().map(|&d| d as i32).collect(),
        vec![3],
    );
    // One row per voxel; `add_*` would otherwise leave the row count at the
    // leading dimension of the last-added three-element `dims` column.
    batch.num_rows = grid.values.len();

    batch
}

/// Pack DOS data into a columnar batch (Arrow-like layout).
pub fn pack_dos(dos: &crate::dos::DosResult) -> RecordBatch {
    let n_points = dos.energies.len();
    let n_atoms = dos.pdos.len();
    let mut batch = RecordBatch::new();

    batch.add_float64("energies", dos.energies.clone(), vec![n_points]);
    batch.add_float64("total_dos", dos.total_dos.clone(), vec![n_points]);

    // PDOS flattened: [atom0_point0, atom0_point1, ..., atom1_point0, ...]
    let flat_pdos: Vec<f64> = dos.pdos.iter().flat_map(|p| p.iter().copied()).collect();
    batch.add_float64("pdos", flat_pdos, vec![n_atoms, n_points]);
    // One row per energy point; `add_*` would otherwise leave the row count
    // at the atom count of the PDOS column.
    batch.num_rows = n_points;

    batch
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_record_batch_empty() {
        let batch = RecordBatch::new();
        assert_eq!(batch.num_rows, 0);
        assert_eq!(batch.num_columns(), 0);
        assert_eq!(batch.byte_size(), 0);
    }

    #[test]
    fn test_record_batch_add_columns() {
        let mut batch = RecordBatch::new();
        batch.add_float64("x", vec![1.0, 2.0, 3.0], vec![3]);
        batch.add_int32("id", vec![0, 1, 2], vec![3]);
        batch.add_uint8("flags", vec![1, 0, 1], vec![3]);

        assert_eq!(batch.num_rows, 3);
        assert_eq!(batch.num_columns(), 3);
        assert_eq!(batch.byte_size(), 3 * 8 + 3 * 4 + 3); // 24 + 12 + 3 = 39
    }

    #[test]
    fn test_pack_conformers() {
        let results = vec![crate::ConformerResult {
            smiles: "C".to_string(),
            num_atoms: 5,
            coords: vec![0.0; 15],
            elements: vec![6, 1, 1, 1, 1],
            bonds: vec![],
            error: None,
            time_ms: 1.5,
        }];
        let batch = pack_conformers(&results).expect("consistent conformer");
        assert_eq!(batch.num_columns(), 5);
        assert_eq!(batch.num_rows, 1);
        assert!(batch.byte_size() > 0);
    }

    #[test]
    fn test_pack_conformers_rejects_inconsistent_shapes() {
        let mut result = crate::ConformerResult {
            smiles: "C".to_string(),
            num_atoms: 2,
            coords: vec![0.0; 6],
            elements: vec![6, 1],
            bonds: vec![],
            error: None,
            time_ms: 1.0,
        };
        result.coords.pop();
        let error = pack_conformers(&[result]).expect_err("short coords");
        assert!(error.is_validation());
        assert!(error.message().contains("inconsistent shape"), "{error}");

        let result = crate::ConformerResult {
            smiles: "C".to_string(),
            num_atoms: 2,
            coords: vec![0.0; 6],
            elements: vec![6],
            bonds: vec![],
            error: None,
            time_ms: 1.0,
        };
        let error = pack_conformers(&[result]).expect_err("short elements");
        assert!(error.is_validation());
    }

    #[test]
    fn test_pack_conformers_rows_and_atom_payload() {
        let make = |num_atoms: usize, error: Option<&str>| crate::ConformerResult {
            smiles: "C".to_string(),
            num_atoms,
            coords: vec![0.0; num_atoms * 3],
            elements: vec![6; num_atoms],
            bonds: vec![],
            error: error.map(str::to_string),
            time_ms: 1.0,
        };
        let batch = pack_conformers(&[make(5, None), make(9, Some("boom"))]).expect("packed");
        assert_eq!(batch.num_rows, 2);
        assert_eq!(batch.num_columns(), 5);
        assert_eq!(
            batch
                .schema
                .iter()
                .map(|c| c.name.as_str())
                .collect::<Vec<_>>(),
            vec!["success", "num_atoms", "time_ms", "coords", "elements"]
        );
        assert_eq!(batch.int_columns[0].values, vec![1, 0]);
        assert_eq!(batch.int_columns[1].values, vec![5, 9]);
        assert_eq!(batch.float_columns[1].values.len(), 14 * 3);
        assert_eq!(batch.float_columns[1].shape, vec![14, 3]);
        assert_eq!(batch.uint8_columns[0].values.len(), 14);
        assert_eq!(batch.uint8_columns[0].shape, vec![14]);
    }

    #[test]
    fn test_pack_esp_grid() {
        let grid = crate::esp::EspGrid {
            origin: [0.0, 0.0, 0.0],
            spacing: 0.5,
            dims: [3, 3, 3],
            values: vec![0.1; 27],
        };
        let batch = pack_esp_grid(&grid);
        assert_eq!(batch.float_columns[0].values.len(), 27);
        assert_eq!(batch.num_rows, 27);
        assert_eq!(batch.schema[0].shape, vec![3, 3, 3]);
    }

    #[test]
    fn test_pack_dos_rows_are_energy_points() {
        let dos = crate::dos::DosResult {
            energies: vec![-1.0, 0.0, 1.0, 2.0],
            total_dos: vec![0.1, 0.2, 0.3, 0.4],
            pdos: vec![vec![0.1, 0.2, 0.3, 0.4], vec![0.0, 0.1, 0.1, 0.0]],
            sigma: 0.3,
        };
        let batch = pack_dos(&dos);
        assert_eq!(batch.num_rows, 4);
        assert_eq!(batch.float_columns[2].shape, vec![2, 4]);
        assert_eq!(batch.float_columns[2].values.len(), 8);
    }

    #[test]
    fn test_column_schema() {
        let mut batch = RecordBatch::new();
        batch.add_float64("coords", vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0], vec![2, 3]);
        assert_eq!(batch.schema[0].dtype, DataType::Float64);
        assert_eq!(batch.schema[0].shape, vec![2, 3]);
    }
}
