//! HF-3c, ANI neural potential, and ESP grid bindings.

#[cfg(feature = "experimental-ani")]
use crate::system::coords_to_positions;
use pyo3::prelude::*;

#[pyclass(name = "Hf3cExcitation")]
#[derive(Clone)]
pub(crate) struct Hf3cExcitationPy {
    #[pyo3(get)]
    energy: f64,
    #[pyo3(get)]
    energy_ev: f64,
    #[pyo3(get)]
    wavelength_nm: f64,
    #[pyo3(get)]
    oscillator_strength: f64,
    #[pyo3(get)]
    dominant_transition: (usize, usize),
}

#[pyclass(name = "Hf3cCis")]
#[derive(Clone)]
pub(crate) struct Hf3cCisPy {
    #[pyo3(get)]
    excitations: Vec<Hf3cExcitationPy>,
    #[pyo3(get)]
    error: Option<String>,
}

#[pyclass(name = "Hf3cResult")]
#[derive(Clone)]
pub(crate) struct Hf3cResultPy {
    #[pyo3(get)]
    energy: f64,
    #[pyo3(get)]
    hf_energy: f64,
    #[pyo3(get)]
    nuclear_repulsion: f64,
    #[pyo3(get)]
    d3_energy: f64,
    #[pyo3(get)]
    gcp_energy: f64,
    #[pyo3(get)]
    srb_energy: f64,
    #[pyo3(get)]
    orbital_energies: Vec<f64>,
    #[pyo3(get)]
    scf_iterations: usize,
    #[pyo3(get)]
    converged: bool,
    #[pyo3(get)]
    cis: Option<Hf3cCisPy>,
    #[pyo3(get)]
    n_basis: usize,
    #[pyo3(get)]
    n_electrons: usize,
    #[pyo3(get)]
    homo_energy: f64,
    #[pyo3(get)]
    lumo_energy: Option<f64>,
    #[pyo3(get)]
    gap: f64,
    #[pyo3(get)]
    mulliken_charges: Vec<f64>,
}

/// ANI-2x result: energy (Hartree, self energies included), forces
/// (Hartree/Å), per-atom and per-member energies, their spread, and the
/// model's provenance.
#[cfg(feature = "experimental-ani")]
#[pyclass(name = "AniResult")]
#[derive(Clone)]
pub(crate) struct AniResultPy {
    #[pyo3(get)]
    energy: f64,
    #[pyo3(get)]
    forces: Vec<(f64, f64, f64)>,
    #[pyo3(get)]
    species: Vec<u8>,
    #[pyo3(get)]
    atomic_energies: Vec<f64>,
    #[pyo3(get)]
    member_energies: Vec<f64>,
    #[pyo3(get)]
    energy_std: f64,
    #[pyo3(get)]
    model: String,
    #[pyo3(get)]
    verified: bool,
}

/// A trained ANI model loaded from a sci-form safetensors file.
///
/// The official model is TorchANI's ANI-2x (Devereux et al., J. Chem. Theory
/// Comput. 2020, 16, 4192), converted from aiqm/ani-model-zoo (MIT). Use
/// ``sci_form.ani.load_ani2x()`` to download and verify it.
#[cfg(feature = "experimental-ani")]
#[pyclass(name = "AniModel", frozen)]
pub(crate) struct AniModelPy {
    inner: sci_form_core::ani::AniModel,
}

#[cfg(feature = "experimental-ani")]
#[pymethods]
impl AniModelPy {
    /// Load from the bytes of a weights file.
    #[staticmethod]
    fn from_bytes(data: &[u8]) -> PyResult<Self> {
        sci_form_core::ani::AniModel::from_bytes(data)
            .map(|inner| Self { inner })
            .map_err(crate::errors::value_error)
    }

    /// Load from a weights file path.
    #[staticmethod]
    fn from_path(path: std::path::PathBuf) -> PyResult<Self> {
        sci_form_core::ani::AniModel::from_path(&path)
            .map(|inner| Self { inner })
            .map_err(crate::errors::value_error)
    }

    #[getter]
    fn model_id(&self) -> &str {
        self.inner.model_id()
    }

    #[getter]
    fn label(&self) -> &str {
        self.inner.label()
    }

    #[getter]
    fn verified(&self) -> bool {
        self.inner.verified()
    }

    #[getter]
    fn ensemble_size(&self) -> usize {
        self.inner.ensemble_size()
    }

    #[getter]
    fn species(&self) -> Vec<u8> {
        self.inner.species().to_vec()
    }

    #[getter]
    fn provenance(&self) -> String {
        self.inner.provenance()
    }

    #[getter]
    fn citations(&self) -> Vec<String> {
        self.inner.citations().to_vec()
    }

    fn __repr__(&self) -> String {
        format!(
            "AniModel({:?}, members={})",
            self.inner.label(),
            self.inner.ensemble_size()
        )
    }
}

#[pyclass(name = "EspGrid")]
#[derive(Clone)]
pub(crate) struct EspGridPy {
    #[pyo3(get)]
    values: Vec<f64>,
    #[pyo3(get)]
    origin: (f64, f64, f64),
    #[pyo3(get)]
    spacing: f64,
    #[pyo3(get)]
    dims: (usize, usize, usize),
}

#[pyfunction]
#[pyo3(signature = (elements, coords, max_scf_iter=300, n_cis_states=5, corrections=true))]
fn compute_hf3c(
    elements: Vec<i64>,
    coords: &Bound<'_, PyAny>,
    max_scf_iter: i64,
    n_cis_states: i64,
    corrections: bool,
) -> PyResult<Hf3cResultPy> {
    if let Some(&element) = elements
        .iter()
        .find(|&&element| !(1..=118).contains(&element))
    {
        return Err(crate::errors::value_error(format!(
            "Invalid 'elements' value {element}. Supported atomic numbers: 1..=118."
        )));
    }
    let elements: Vec<u8> = elements.into_iter().map(|element| element as u8).collect();
    let positions = crate::coords::extract_coords(coords)?;
    if positions.len() != elements.len() {
        return Err(crate::errors::value_error(format!(
            "coords length {} != elements.len() * 3 = {}",
            positions.len() * 3,
            elements.len() * 3
        )));
    }
    if max_scf_iter < 1 {
        return Err(crate::errors::value_error("max_scf_iter must be >= 1"));
    }
    if n_cis_states < 0 {
        return Err(crate::errors::value_error(
            "n_cis_states must be >= 0 (0 skips CIS)",
        ));
    }
    let config = sci_form_core::hf::HfConfig {
        max_scf_iter: max_scf_iter as usize,
        diis_size: 6,
        n_cis_states: n_cis_states as usize,
        corrections,
    };
    sci_form_core::compute_hf3c(&elements, &positions, &config)
        .map(|r| Hf3cResultPy {
            energy: r.energy,
            hf_energy: r.hf_energy,
            nuclear_repulsion: r.nuclear_repulsion,
            d3_energy: r.d3_energy,
            gcp_energy: r.gcp_energy,
            srb_energy: r.srb_energy,
            orbital_energies: r.orbital_energies,
            scf_iterations: r.scf_iterations,
            converged: r.converged,
            cis: r.cis.map(|cis| Hf3cCisPy {
                excitations: cis
                    .excitations
                    .into_iter()
                    .map(|excitation| Hf3cExcitationPy {
                        energy: excitation.energy,
                        energy_ev: excitation.energy_ev,
                        wavelength_nm: excitation.wavelength_nm,
                        oscillator_strength: excitation.oscillator_strength,
                        dominant_transition: excitation.dominant_transition,
                    })
                    .collect(),
                error: cis.error,
            }),
            n_basis: r.n_basis,
            n_electrons: r.n_electrons,
            homo_energy: r.homo_energy,
            lumo_energy: r.lumo_energy,
            gap: r.gap,
            mulliken_charges: r.mulliken_charges,
        })
        .map_err(crate::errors::core_error)
}

/// ANI-2x energy and forces with a trained model (see ``AniModel``).
///
/// ``coords`` is a flat ``[x0, y0, z0, ...]`` list or an ``(N, 3)`` array in Å.
#[cfg(feature = "experimental-ani")]
#[pyfunction]
fn compute_ani(
    elements: Vec<u8>,
    coords: &Bound<'_, PyAny>,
    model: PyRef<'_, AniModelPy>,
) -> PyResult<AniResultPy> {
    let positions = crate::coords::extract_coords(coords)?;
    if positions.len() != elements.len() {
        return Err(crate::errors::value_error(format!(
            "coords length {} != elements.len() * 3 = {}",
            positions.len() * 3,
            elements.len() * 3
        )));
    }
    sci_form_core::compute_ani(&elements, &positions, &model.inner)
        .map(|r| AniResultPy {
            energy: r.energy,
            forces: r.forces.iter().map(|f| (f[0], f[1], f[2])).collect(),
            species: r.species,
            atomic_energies: r.atomic_energies,
            member_energies: r.member_energies,
            energy_std: r.energy_std,
            model: r.model,
            verified: r.verified,
        })
        .map_err(crate::errors::value_error)
}

/// Compute the ESP grid and return the full result.
///
/// `compute_esp` is the deprecated alias of this function.
#[pyfunction]
#[pyo3(signature = (elements, coords, spacing=0.5, padding=3.0))]
fn compute_esp_grid(
    elements: Vec<u8>,
    coords: &Bound<'_, PyAny>,
    spacing: f64,
    padding: f64,
) -> PyResult<EspGridPy> {
    let positions = crate::coords::extract_coords(coords)?;
    if positions.len() != elements.len() {
        return Err(crate::errors::value_error(format!(
            "coords length {} != elements.len() * 3 = {}",
            positions.len() * 3,
            elements.len() * 3
        )));
    }
    sci_form_core::compute_esp(&elements, &positions, spacing, padding)
        .map(|grid| EspGridPy {
            values: grid.values,
            origin: (grid.origin[0], grid.origin[1], grid.origin[2]),
            spacing: grid.spacing,
            dims: (grid.dims[0], grid.dims[1], grid.dims[2]),
        })
        .map_err(crate::errors::value_error)
}

#[cfg(feature = "experimental-ani")]
#[pyclass(name = "AniTmAevs")]
#[derive(Clone)]
pub(crate) struct AniTmAevsPy {
    #[pyo3(get)]
    n_atoms: usize,
    #[pyo3(get)]
    aev_length: usize,
    #[pyo3(get)]
    aevs: Vec<Vec<f64>>,
}
#[cfg(feature = "experimental-ani")]
#[pymethods]
impl AniTmAevsPy {
    fn __repr__(&self) -> String {
        format!(
            "AniTmAevs(n_atoms={}, aev_length={})",
            self.n_atoms, self.aev_length
        )
    }
}

/// Compute ANI-TM atomic environment vectors (24-element extended set).
///
/// Uses the built-in transition-metal AEV parameter set
/// (`default_ani_tm_params`): larger radial cutoff and an extra angular zeta
/// for metal coordination environments.
#[cfg(feature = "experimental-ani")]
#[pyfunction]
fn compute_aevs_tm(elements: Vec<u8>, coords: Vec<f64>) -> PyResult<AniTmAevsPy> {
    if coords.len() != elements.len() * 3 {
        return Err(crate::errors::value_error(format!(
            "coords length {} != elements.len() * 3 = {}",
            coords.len(),
            elements.len() * 3
        )));
    }
    let positions = coords_to_positions(&coords);
    let params = sci_form_core::ani::ani_tm::default_ani_tm_params();
    let aevs = sci_form_core::ani::ani_tm::compute_aevs_tm_checked(&elements, &positions, &params)
        .map_err(crate::errors::value_error)?;
    let aev_length = aevs.first().map(|a| a.len()).unwrap_or(0);
    Ok(AniTmAevsPy {
        n_atoms: elements.len(),
        aev_length,
        aevs,
    })
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(compute_hf3c, m)?)?;
    #[cfg(feature = "experimental-ani")]
    m.add_function(wrap_pyfunction!(compute_ani, m)?)?;
    #[cfg(feature = "experimental-ani")]
    m.add_function(wrap_pyfunction!(compute_aevs_tm, m)?)?;
    m.add_function(wrap_pyfunction!(compute_esp_grid, m)?)?;
    m.add_class::<Hf3cResultPy>()?;
    m.add_class::<Hf3cCisPy>()?;
    m.add_class::<Hf3cExcitationPy>()?;
    #[cfg(feature = "experimental-ani")]
    m.add_class::<AniResultPy>()?;
    #[cfg(feature = "experimental-ani")]
    {
        use sci_form_core::ani::official;
        m.add_class::<AniModelPy>()?;
        m.add("ANI2X_WEIGHTS_RELEASE", official::WEIGHTS_RELEASE)?;
        m.add("ANI2X_8X_FILE", official::ANI2X_8X_FILE)?;
        m.add("ANI2X_8X_SHA256", official::ANI2X_8X_SHA256)?;
        m.add("ANI2X_MEMBER0_FILE", official::ANI2X_MEMBER0_FILE)?;
        m.add("ANI2X_MEMBER0_SHA256", official::ANI2X_MEMBER0_SHA256)?;
    }
    #[cfg(feature = "experimental-ani")]
    m.add_class::<AniTmAevsPy>()?;
    m.add_class::<EspGridPy>()?;
    Ok(())
}
