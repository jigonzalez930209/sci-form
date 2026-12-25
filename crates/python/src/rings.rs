//! Ring detection (SSSR), ECFP fingerprints, Tanimoto similarity, and
//! Butina clustering bindings.

use pyo3::prelude::*;

// ─── SSSR ──────────────────────────────────────────────────────────────────

#[pyclass(name = "RingInfo")]
#[derive(Clone)]
pub(crate) struct RingInfoPy {
    #[pyo3(get)]
    atoms: Vec<usize>,
    #[pyo3(get)]
    size: usize,
    #[pyo3(get)]
    is_aromatic: bool,
}

#[pyclass(name = "SssrResult")]
#[derive(Clone)]
pub(crate) struct SssrResultPy {
    #[pyo3(get)]
    rings: Vec<RingInfoPy>,
    #[pyo3(get)]
    atom_ring_count: Vec<usize>,
    #[pyo3(get)]
    atom_ring_sizes: Vec<Vec<usize>>,
    #[pyo3(get)]
    ring_size_histogram: Vec<usize>,
}

/// Compute the Smallest Set of Smallest Rings (SSSR) for a SMILES string.
#[pyfunction]
fn compute_sssr(smiles: &str) -> PyResult<SssrResultPy> {
    crate::errors::warn_dropped_fragments(smiles)?;
    sci_form_core::compute_sssr(smiles)
        .map(|r| SssrResultPy {
            rings: r
                .rings
                .iter()
                .map(|ri| RingInfoPy {
                    atoms: ri.atoms.clone(),
                    size: ri.size,
                    is_aromatic: ri.is_aromatic,
                })
                .collect(),
            atom_ring_count: r.atom_ring_count,
            atom_ring_sizes: r.atom_ring_sizes,
            ring_size_histogram: r.ring_size_histogram,
        })
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))
}

// ─── ECFP Fingerprints ─────────────────────────────────────────────────────

#[pyclass(name = "ECFPFingerprint")]
#[derive(Clone)]
pub(crate) struct ECFPFingerprintPy {
    #[pyo3(get)]
    n_bits: usize,
    #[pyo3(get)]
    on_bits: Vec<usize>,
    #[pyo3(get)]
    radius: usize,
    #[pyo3(get)]
    density: f64,
    #[pyo3(get)]
    raw_features: Vec<u64>,
    /// Keep the inner rust struct for compute_tanimoto computation.
    inner: sci_form_core::rings::ecfp::ECFPFingerprint,
}

/// Compute ECFP fingerprint for a molecule.
///
/// radius=2 → ECFP4, radius=3 → ECFP6. n_bits is the folded vector length.
#[pyfunction]
#[pyo3(signature = (smiles, radius=2, n_bits=2048))]
fn compute_ecfp(smiles: &str, radius: i64, n_bits: i64) -> PyResult<ECFPFingerprintPy> {
    crate::errors::warn_dropped_fragments(smiles)?;
    if radius < 0 {
        return Err(crate::errors::value_error("radius must be >= 0"));
    }
    if n_bits < sci_form_core::rings::ecfp::MIN_ECFP_BITS as i64 {
        return Err(crate::errors::value_error(format!(
            "n_bits must be >= {}",
            sci_form_core::rings::ecfp::MIN_ECFP_BITS
        )));
    }
    let radius = radius as usize;
    let n_bits = n_bits as usize;
    sci_form_core::compute_ecfp(smiles, radius, n_bits)
        .map(|fp| {
            let on_bits: Vec<usize> = fp.on_bits.iter().copied().collect();
            let density = fp.density();
            ECFPFingerprintPy {
                n_bits: fp.n_bits,
                on_bits,
                radius: fp.radius,
                density,
                raw_features: fp.raw_features.clone(),
                inner: fp,
            }
        })
        .map_err(|error| crate::errors::core_error(sci_form_core::SciFormError::from(error)))
}

/// Compute ECFP fingerprints for a batch of SMILES strings.
///
/// Uses the parallelized core batch routine when the `parallel` feature is
/// enabled. Returns one fingerprint per input SMILES, in input order.
#[pyfunction]
#[pyo3(signature = (smiles_list, radius=2, n_bits=2048))]
fn compute_ecfp_batch(
    smiles_list: Vec<String>,
    radius: i64,
    n_bits: i64,
) -> PyResult<Vec<ECFPFingerprintPy>> {
    if radius < 0 {
        return Err(crate::errors::value_error("radius must be >= 0"));
    }
    if n_bits < sci_form_core::rings::ecfp::MIN_ECFP_BITS as i64 {
        return Err(crate::errors::value_error(format!(
            "n_bits must be >= {}",
            sci_form_core::rings::ecfp::MIN_ECFP_BITS
        )));
    }
    let radius = radius as usize;
    let n_bits = n_bits as usize;
    let refs: Vec<&str> = smiles_list.iter().map(|s| s.as_str()).collect();
    crate::errors::warn_dropped_fragments_in(&refs)?;
    sci_form_core::compute_ecfp_batch(&refs, radius, n_bits)
        .map(|fps| {
            fps.into_iter()
                .map(|fp| {
                    let on_bits: Vec<usize> = fp.on_bits.iter().copied().collect();
                    let density = fp.density();
                    ECFPFingerprintPy {
                        n_bits: fp.n_bits,
                        on_bits,
                        radius: fp.radius,
                        density,
                        raw_features: fp.raw_features.clone(),
                        inner: fp,
                    }
                })
                .collect()
        })
        .map_err(|error| crate::errors::core_error(sci_form_core::SciFormError::from(error)))
}

/// Compute Tanimoto similarity between two ECFP fingerprints.
///
/// Returns a float in [0.0, 1.0].
#[pyfunction]
fn compute_tanimoto(fp1: &ECFPFingerprintPy, fp2: &ECFPFingerprintPy) -> PyResult<f64> {
    sci_form_core::rings::ecfp::try_compute_tanimoto(&fp1.inner, &fp2.inner)
        .map_err(crate::errors::value_error)
}

// ─── Clustering ─────────────────────────────────────────────────────────────

#[pyclass(name = "ClusterResult")]
#[derive(Clone)]
pub(crate) struct ClusterResultPy {
    #[pyo3(get)]
    n_clusters: usize,
    #[pyo3(get)]
    assignments: Vec<usize>,
    #[pyo3(get)]
    centroid_indices: Vec<usize>,
    #[pyo3(get)]
    cluster_sizes: Vec<usize>,
    #[pyo3(get)]
    rmsd_cutoff: f64,
}

/// Butina (Taylor-Butina) clustering on conformers by RMSD similarity.
///
/// conformers: list of flat coordinate arrays. rmsd_cutoff in Å.
#[pyfunction]
#[pyo3(signature = (conformers, rmsd_cutoff=1.0))]
fn butina_cluster(conformers: Vec<Vec<f64>>, rmsd_cutoff: f64) -> PyResult<ClusterResultPy> {
    let r = sci_form_core::clustering::butina_cluster_checked(&conformers, rmsd_cutoff)
        .map_err(crate::errors::value_error)?;
    Ok(ClusterResultPy {
        n_clusters: r.n_clusters,
        assignments: r.assignments,
        centroid_indices: r.centroid_indices,
        cluster_sizes: r.cluster_sizes,
        rmsd_cutoff: r.rmsd_cutoff,
    })
}

/// Compute the all-pairs RMSD matrix for a set of conformers.
///
/// Returns a list-of-lists of RMSD values.
#[pyfunction]
fn compute_rmsd_matrix(conformers: Vec<Vec<f64>>) -> PyResult<Vec<Vec<f64>>> {
    sci_form_core::clustering::compute_rmsd_matrix_checked(&conformers)
        .map_err(crate::errors::value_error)
}

/// Filter conformer ensemble to keep only diverse cluster centroids.
///
/// Returns indices of representative conformers.
#[pyfunction]
#[pyo3(signature = (conformers, rmsd_cutoff=1.0))]
fn filter_diverse(conformers: Vec<Vec<f64>>, rmsd_cutoff: f64) -> PyResult<Vec<usize>> {
    sci_form_core::clustering::filter_diverse_conformers_checked(&conformers, rmsd_cutoff)
        .map_err(crate::errors::value_error)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // SSSR
    m.add_function(wrap_pyfunction!(compute_sssr, m)?)?;
    m.add_class::<RingInfoPy>()?;
    m.add_class::<SssrResultPy>()?;
    // ECFP
    m.add_function(wrap_pyfunction!(compute_ecfp, m)?)?;
    m.add_function(wrap_pyfunction!(compute_ecfp_batch, m)?)?;
    m.add_function(wrap_pyfunction!(compute_tanimoto, m)?)?;
    m.add_class::<ECFPFingerprintPy>()?;
    // Clustering
    m.add_function(wrap_pyfunction!(butina_cluster, m)?)?;
    m.add_function(wrap_pyfunction!(compute_rmsd_matrix, m)?)?;
    m.add_function(wrap_pyfunction!(filter_diverse, m)?)?;
    m.add_class::<ClusterResultPy>()?;
    Ok(())
}
