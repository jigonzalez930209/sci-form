//! Transport: columnar (Arrow-like) batch packing, worker task splitting.
//!
//! The batch layout mirrors Arrow's columnar idea but is sci-form's own; it is
//! not the Apache Arrow IPC format.

use crate::embed::ConformerResult;
use pyo3::prelude::*;

#[pyclass(name = "RecordBatch")]
#[derive(Clone)]
pub(crate) struct RecordBatchPy {
    #[pyo3(get)]
    num_rows: usize,
    #[pyo3(get)]
    num_columns: usize,
    #[pyo3(get)]
    byte_size: usize,
    #[pyo3(get)]
    column_names: Vec<String>,
    #[pyo3(get)]
    float_data: std::collections::HashMap<String, Vec<f64>>,
    #[pyo3(get)]
    int_data: std::collections::HashMap<String, Vec<i32>>,
    #[pyo3(get)]
    uint8_data: std::collections::HashMap<String, Vec<u8>>,
}

#[pyfunction]
fn pack_conformers(results: Vec<ConformerResult>) -> PyResult<RecordBatchPy> {
    let core_results: Vec<sci_form_core::ConformerResult> = results
        .iter()
        .map(|r| sci_form_core::ConformerResult {
            smiles: r.smiles.clone(),
            num_atoms: r.num_atoms,
            coords: r.coords.clone(),
            elements: r.elements.clone(),
            bonds: vec![],
            error: r.error.clone(),
            time_ms: r.time_ms,
        })
        .collect();
    let batch = sci_form_core::transport::pack_conformers(&core_results)
        .map_err(crate::errors::core_error)?;
    let mut float_data = std::collections::HashMap::new();
    let mut int_data = std::collections::HashMap::new();
    let mut uint8_data = std::collections::HashMap::new();
    let column_names: Vec<String> = batch.schema.iter().map(|s| s.name.clone()).collect();
    for c in &batch.float_columns {
        float_data.insert(c.name.clone(), c.values.clone());
    }
    for c in &batch.int_columns {
        int_data.insert(c.name.clone(), c.values.clone());
    }
    for c in &batch.uint8_columns {
        uint8_data.insert(c.name.clone(), c.values.clone());
    }
    Ok(RecordBatchPy {
        num_rows: batch.num_rows,
        num_columns: batch.num_columns(),
        byte_size: batch.byte_size(),
        column_names,
        float_data,
        int_data,
        uint8_data,
    })
}

#[pyfunction]
#[pyo3(signature = (smiles, n_workers=4, seed=42))]
fn split_worker_tasks(
    smiles: Vec<String>,
    n_workers: i64,
    seed: u64,
) -> PyResult<Vec<std::collections::HashMap<String, String>>> {
    if n_workers < 1 {
        return Err(crate::errors::value_error("n_workers must be >= 1"));
    }
    let n_workers = n_workers as usize;
    let tasks = sci_form_core::transport::split_batch(&smiles, n_workers, seed);
    Ok(tasks
        .iter()
        .map(|t| {
            let mut m = std::collections::HashMap::new();
            m.insert("id".to_string(), t.id.to_string());
            let smiles_str = serde_json::to_string(&t.smiles).unwrap_or_else(|_| "[]".to_string());
            m.insert("smiles".to_string(), smiles_str);
            m.insert("kind".to_string(), format!("{:?}", t.kind));
            m
        })
        .collect())
}

#[pyfunction]
#[pyo3(signature = (n_items, max_workers=8))]
fn estimate_workers(n_items: i64, max_workers: i64) -> PyResult<usize> {
    if n_items < 0 || max_workers < 0 {
        return Err(crate::errors::value_error(
            "n_items and max_workers must be >= 0",
        ));
    }
    Ok(sci_form_core::transport::estimate_workers(
        n_items as usize,
        max_workers as usize,
    ))
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(pack_conformers, m)?)?;
    m.add_function(wrap_pyfunction!(split_worker_tasks, m)?)?;
    m.add_function(wrap_pyfunction!(estimate_workers, m)?)?;
    m.add_class::<RecordBatchPy>()?;
    Ok(())
}
