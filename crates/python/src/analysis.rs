//! UV-Vis, graph feature analysis, and topology analysis bindings.

use crate::system::coords_to_positions;
use pyo3::prelude::*;

#[pyclass(name = "UvVisPeak")]
#[derive(Clone)]
pub(crate) struct UvVisPeakPy {
    #[pyo3(get)]
    energy_ev: f64,
    #[pyo3(get)]
    wavelength_nm: f64,
    #[pyo3(get)]
    intensity: f64,
    #[pyo3(get)]
    from_mo: usize,
    #[pyo3(get)]
    to_mo: usize,
}

#[pyclass(name = "UvVisSpectrum")]
#[derive(Clone)]
pub(crate) struct UvVisSpectrumPy {
    #[pyo3(get)]
    energies_ev: Vec<f64>,
    #[pyo3(get)]
    intensities: Vec<f64>,
    #[pyo3(get)]
    peaks: Vec<UvVisPeakPy>,
    #[pyo3(get)]
    sigma: f64,
    #[pyo3(get)]
    notes: Vec<String>,
}
#[pymethods]
impl UvVisSpectrumPy {
    fn __repr__(&self) -> String {
        format!(
            "UvVisSpectrum(n_points={}, n_peaks={})",
            self.energies_ev.len(),
            self.peaks.len()
        )
    }
}

#[pyclass(name = "GraphFeatureAnalysis")]
#[derive(Clone)]
pub(crate) struct GraphFeatureAnalysisPy {
    #[pyo3(get)]
    aromatic_atoms: Vec<bool>,
    #[pyo3(get)]
    aromatic_bonds: Vec<(usize, usize)>,
    #[pyo3(get)]
    tagged_tetrahedral_centers: Vec<usize>,
    #[pyo3(get)]
    inferred_tetrahedral_centers: Vec<usize>,
}
#[pymethods]
impl GraphFeatureAnalysisPy {
    fn __repr__(&self) -> String {
        format!(
            "GraphFeatureAnalysis(aromatic_atoms={}, tagged_centers={}, inferred_centers={})",
            self.aromatic_atoms.iter().filter(|v| **v).count(),
            self.tagged_tetrahedral_centers.len(),
            self.inferred_tetrahedral_centers.len()
        )
    }
}

#[pyclass(name = "MetalCoordinationCenter")]
#[derive(Clone)]
pub(crate) struct MetalCoordinationCenterPy {
    #[pyo3(get)]
    atom_index: usize,
    #[pyo3(get)]
    element: u8,
    #[pyo3(get)]
    ligand_indices: Vec<usize>,
    #[pyo3(get)]
    coordination_number: usize,
    #[pyo3(get)]
    geometry: String,
    #[pyo3(get)]
    geometry_score: f64,
}

#[pyclass(name = "TopologyAnalysisResult")]
#[derive(Clone)]
pub(crate) struct TopologyAnalysisResultPy {
    #[pyo3(get)]
    metal_centers: Vec<MetalCoordinationCenterPy>,
    #[pyo3(get)]
    warnings: Vec<String>,
}

#[pyfunction]
#[pyo3(signature = (elements, coords, sigma=0.25, e_min=0.5, e_max=8.0, n_points=600))]
fn compute_uv_vis_spectrum(
    elements: Vec<u8>,
    coords: Vec<f64>,
    sigma: f64,
    e_min: f64,
    e_max: f64,
    n_points: usize,
) -> PyResult<UvVisSpectrumPy> {
    crate::errors::check_coords_len(&coords, elements.len())?;
    if elements.is_empty() {
        return Err(crate::errors::value_error(
            "empty geometry: at least one atom is required",
        ));
    }
    if !sigma.is_finite() || sigma <= 0.0 {
        return Err(crate::errors::value_error(format!(
            "sigma must be finite and > 0 (got {sigma})"
        )));
    }
    if !e_min.is_finite() || !e_max.is_finite() || e_max <= e_min {
        return Err(crate::errors::value_error(format!(
            "e_min/e_max must be finite with e_max > e_min (got {e_min}..{e_max})"
        )));
    }
    if n_points < 2 {
        return Err(crate::errors::value_error("n_points must be >= 2"));
    }
    let positions = coords_to_positions(&coords);
    sci_form_core::compute_uv_vis_spectrum(&elements, &positions, sigma, e_min, e_max, n_points)
        .map(|r| UvVisSpectrumPy {
            energies_ev: r.energies_ev,
            intensities: r.intensities,
            peaks: r
                .peaks
                .into_iter()
                .map(|p| UvVisPeakPy {
                    energy_ev: p.energy_ev,
                    wavelength_nm: p.wavelength_nm,
                    intensity: p.intensity,
                    from_mo: p.from_mo,
                    to_mo: p.to_mo,
                })
                .collect(),
            sigma: r.sigma,
            notes: r.notes,
        })
        .map_err(crate::errors::engine_error)
}

#[pyfunction]
fn analyze_graph_features(smiles: &str) -> PyResult<GraphFeatureAnalysisPy> {
    crate::errors::warn_dropped_fragments(smiles)?;
    sci_form_core::analyze_graph_features(smiles)
        .map(|r| GraphFeatureAnalysisPy {
            aromatic_atoms: r.aromaticity.aromatic_atoms,
            aromatic_bonds: r.aromaticity.aromatic_bonds,
            tagged_tetrahedral_centers: r.stereocenters.tagged_tetrahedral_centers,
            inferred_tetrahedral_centers: r.stereocenters.inferred_tetrahedral_centers,
        })
        .map_err(crate::errors::value_error)
}

#[pyfunction]
fn compute_topology(elements: Vec<u8>, coords: Vec<f64>) -> PyResult<TopologyAnalysisResultPy> {
    if coords.len() != elements.len() * 3 {
        return Err(crate::errors::value_error(format!(
            "coords length {} != 3 * elements {} = {}",
            coords.len(),
            elements.len(),
            elements.len() * 3
        )));
    }
    let positions = coords_to_positions(&coords);
    let result = sci_form_core::compute_topology_checked(&elements, &positions)
        .map_err(crate::errors::value_error)?;
    Ok(TopologyAnalysisResultPy {
        metal_centers: result
            .metal_centers
            .into_iter()
            .map(|c| MetalCoordinationCenterPy {
                atom_index: c.atom_index,
                element: c.element,
                ligand_indices: c.ligand_indices,
                coordination_number: c.coordination_number,
                geometry: format!("{:?}", c.geometry).to_lowercase(),
                geometry_score: c.geometry_score,
            })
            .collect(),
        warnings: result.warnings,
    })
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(compute_uv_vis_spectrum, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_graph_features, m)?)?;
    m.add_function(wrap_pyfunction!(compute_topology, m)?)?;
    m.add_class::<UvVisPeakPy>()?;
    m.add_class::<UvVisSpectrumPy>()?;
    m.add_class::<GraphFeatureAnalysisPy>()?;
    m.add_class::<MetalCoordinationCenterPy>()?;
    m.add_class::<TopologyAnalysisResultPy>()?;
    Ok(())
}
