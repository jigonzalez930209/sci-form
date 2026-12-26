//! Python bindings for all beta-tier experimental modules.
//!
//! Exposed as a sub-module of `sci_form`:
//!
//! ```python
//! from sci_form.beta import (
//!     beta_compute_kpm_dos, beta_compute_kpm_mulliken,
//!     beta_compute_mbh_frequencies,
//!     beta_solve_eht_randnla,
//!     psd_distance, psd_projection,
//!     beta_compute_cpm_charges,
//! )
//! ```

use pyo3::prelude::*;

// ─── B1: KPM ─────────────────────────────────────────────────────────────────

mod kpm_py {
    use nalgebra::DMatrix;
    use pyo3::prelude::*;
    use sci_form_core::kpm::{
        compute_kpm_dos_checked, compute_kpm_mulliken_atoms, compute_kpm_mulliken_sparse,
        estimate_spectral_bounds, KpmConfig, SparseMatrix,
    };

    /// Basis, Hamiltonian (eV) and overlap.
    type EhtMatrices = (
        Vec<sci_form_core::eht::basis::AtomicOrbital>,
        DMatrix<f64>,
        DMatrix<f64>,
    );

    fn build_eht_matrices(elements: &[u8], positions: &[[f64; 3]]) -> Result<EhtMatrices, String> {
        sci_form_core::validation::validate_molecular_geometry(elements, positions)?;
        let support = sci_form_core::eht::analyze_eht_support(elements);
        if !support.unsupported_elements.is_empty() {
            return Err(support.warnings.join(" "));
        }
        let basis = sci_form_core::eht::basis::build_basis(elements, positions);
        let overlap = sci_form_core::eht::build_overlap_matrix(&basis);
        let hamiltonian = sci_form_core::eht::build_hamiltonian(&basis, &overlap, None);
        Ok((basis, hamiltonian, overlap))
    }

    #[pyclass(name = "KpmDosResult")]
    #[derive(Clone)]
    pub struct KpmDosResultPy {
        #[pyo3(get)]
        pub energies: Vec<f64>,
        #[pyo3(get)]
        pub total_dos: Vec<f64>,
        #[pyo3(get)]
        pub e_min: f64,
        #[pyo3(get)]
        pub e_max: f64,
        #[pyo3(get)]
        pub order: usize,
    }

    #[pyclass(name = "KpmMullikenResult")]
    #[derive(Clone)]
    pub struct KpmMullikenResultPy {
        #[pyo3(get)]
        pub mulliken_charges: Vec<f64>,
        #[pyo3(get)]
        pub orbital_populations: Vec<f64>,
        #[pyo3(get)]
        pub n_electrons_kpm: f64,
        #[pyo3(get)]
        pub n_electrons_target: usize,
        #[pyo3(get)]
        pub fermi_level: f64,
    }

    /// Compute EHT KPM Density of States (O(N) scaling).
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates in Å.
    ///     order (int, default 100): Chebyshev expansion order.
    ///     temperature (float, default 0): Electronic temperature in K.
    ///     width (float, optional): Broadening of each level in eV. Replaces
    ///         `order` with the one that gives it.
    ///
    /// Returns:
    ///     KpmDosResultPy
    #[pyfunction]
    #[pyo3(signature = (elements, coords, order = 100, temperature = 0.0, width = None))]
    pub fn beta_compute_kpm_dos(
        elements: Vec<u8>,
        coords: Vec<f64>,
        order: usize,
        temperature: f64,
        width: Option<f64>,
    ) -> PyResult<KpmDosResultPy> {
        if coords.len() != elements.len() * 3 {
            return Err(crate::errors::value_error(format!(
                "coords length {} != elements.len() * 3 = {}",
                coords.len(),
                elements.len() * 3
            )));
        }
        let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let (_basis, hamiltonian, _overlap) =
            build_eht_matrices(&elements, &positions).map_err(crate::errors::value_error)?;
        let order = match width {
            Some(width) => {
                let (e_min, e_max) = estimate_spectral_bounds(&hamiltonian);
                KpmConfig::order_for_width(width, e_min, e_max)
                    .map_err(crate::errors::value_error)?
            }
            None => order,
        };
        let config = KpmConfig {
            order,
            temperature,
            n_vectors: 0,
            seed: 42,
        };
        let r = compute_kpm_dos_checked(&hamiltonian, &config, -30.0, 5.0, 500)
            .map_err(crate::errors::value_error)?;
        Ok(KpmDosResultPy {
            energies: r.energies,
            total_dos: r.total_dos,
            e_min: r.e_min,
            e_max: r.e_max,
            order: r.order,
        })
    }

    /// Compute EHT Mulliken populations from the KPM density matrix.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates in Å.
    ///     temperature (float, default 0): Electronic temperature in K.
    ///     threshold (float, optional): Work with sparse matrices and drop
    ///         elements below this value (1e-6 keeps charges to about 1e-4 e).
    ///         The cost grows linearly with the size of a system with a gap.
    ///
    /// Returns:
    ///     KpmMullikenResultPy
    #[pyfunction]
    #[pyo3(signature = (elements, coords, temperature = 0.0, threshold = None))]
    pub fn beta_compute_kpm_mulliken(
        elements: Vec<u8>,
        coords: Vec<f64>,
        temperature: f64,
        threshold: Option<f64>,
    ) -> PyResult<KpmMullikenResultPy> {
        if coords.len() != elements.len() * 3 {
            return Err(crate::errors::value_error(format!(
                "coords length {} != elements.len() * 3 = {}",
                coords.len(),
                elements.len() * 3
            )));
        }
        let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let (basis, hamiltonian, overlap) =
            build_eht_matrices(&elements, &positions).map_err(crate::errors::value_error)?;
        let config = KpmConfig {
            temperature,
            ..Default::default()
        };
        // EHT itself counts valence electrons (O contributes 6, not Z=8).
        let nuclear_charges: Vec<f64> = elements
            .iter()
            .map(|&z| sci_form_core::eht::atom_valence_electrons(z) as f64)
            .collect();
        let orbital_atom: Vec<usize> = basis.iter().map(|orbital| orbital.atom_index).collect();
        let n_electrons = nuclear_charges.iter().sum::<f64>() as usize;
        let r = match threshold {
            Some(threshold) => compute_kpm_mulliken_sparse(
                &SparseMatrix::from_dense(&hamiltonian),
                &SparseMatrix::from_dense(&overlap),
                n_electrons,
                &nuclear_charges,
                &orbital_atom,
                &config,
                threshold,
            ),
            None => compute_kpm_mulliken_atoms(
                &hamiltonian,
                &overlap,
                n_electrons,
                &nuclear_charges,
                &orbital_atom,
                &config,
            ),
        }
        .map_err(crate::errors::value_error)?;
        Ok(KpmMullikenResultPy {
            mulliken_charges: r.charges,
            orbital_populations: r.orbital_populations,
            n_electrons_kpm: r.n_electrons_kpm,
            n_electrons_target: r.n_electrons_target,
            fermi_level: r.fermi_level,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<KpmDosResultPy>()?;
        m.add_class::<KpmMullikenResultPy>()?;
        m.add_function(wrap_pyfunction!(beta_compute_kpm_dos, m)?)?;
        m.add_function(wrap_pyfunction!(beta_compute_kpm_mulliken, m)?)?;
        Ok(())
    }
}

// ─── B2: MBH ─────────────────────────────────────────────────────────────────

#[cfg(feature = "beta-mbh")]
mod mbh_py {
    use pyo3::prelude::*;
    use sci_form_core::beta::mbh::hessian::{compute_mbh_frequencies_checked, MbhConfig};

    #[pyclass(name = "MbhResult")]
    #[derive(Clone)]
    pub struct MbhResultPy {
        #[pyo3(get)]
        pub frequencies: Vec<f64>,
        #[pyo3(get)]
        pub n_blocks: usize,
        #[pyo3(get)]
        pub n_flexible: usize,
        #[pyo3(get)]
        pub n_dof_reduced: usize,
        #[pyo3(get)]
        pub n_dof_full: usize,
        #[pyo3(get)]
        pub speedup: f64,
    }

    /// Compute MBH vibrational frequencies using UFF energy.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates in Å.
    ///     smiles (str): SMILES string for topology (ring detection and force field).
    ///     fd_step (float, default 0.005): Finite difference step in Å.
    ///
    /// Returns:
    ///     MbhResultPy
    #[pyfunction]
    #[pyo3(signature = (elements, coords, smiles, fd_step = 0.005))]
    pub fn beta_compute_mbh_frequencies(
        elements: Vec<u8>,
        coords: Vec<f64>,
        smiles: &str,
        fd_step: f64,
    ) -> PyResult<MbhResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let mol = sci_form_core::graph::Molecule::from_smiles(smiles)
            .map_err(|error| crate::errors::smiles_or_engine_error(error, smiles))?;
        let smiles_elements: Vec<u8> = mol
            .graph
            .node_indices()
            .map(|index| mol.graph[index].element)
            .collect();
        if smiles_elements != elements {
            return Err(crate::errors::value_error(format!(
                "Invalid 'elements': SMILES '{smiles}' has {} atoms {:?}, got {} atoms {:?}.",
                smiles_elements.len(),
                smiles_elements,
                elements.len(),
                elements
            )));
        }
        let rings: Vec<(Vec<usize>, bool)> = sci_form_core::compute_sssr(smiles)
            .map_err(|error| crate::errors::smiles_or_engine_error(error.to_string(), smiles))?
            .rings
            .iter()
            .map(|r| (r.atoms.clone(), r.is_aromatic))
            .collect();
        let config = MbhConfig { fd_step };
        let owned_smiles = smiles.to_string();
        let energy_fn = move |c: &[f64]| -> Result<f64, String> {
            sci_form_core::compute_uff_energy(&owned_smiles, c).map_err(|error| error.to_string())
        };
        let r = compute_mbh_frequencies_checked(&elements, &positions, &rings, &energy_fn, &config)
            .map_err(crate::errors::value_error)?;
        Ok(MbhResultPy {
            frequencies: r.frequencies,
            n_blocks: r.n_blocks,
            n_flexible: r.n_flexible,
            n_dof_reduced: r.n_dof_reduced,
            n_dof_full: r.n_dof_full,
            speedup: r.speedup,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<MbhResultPy>()?;
        m.add_function(wrap_pyfunction!(beta_compute_mbh_frequencies, m)?)?;
        Ok(())
    }
}

// ─── B3: RandNLA ─────────────────────────────────────────────────────────────

mod randnla_py {
    use pyo3::prelude::*;
    use sci_form_core::rand_nla::RandNlaConfig;

    #[pyclass(name = "RandNlaResult")]
    #[derive(Clone)]
    pub struct RandNlaResultPy {
        #[pyo3(get)]
        pub orbital_energies: Vec<f64>,
        #[pyo3(get)]
        pub homo_index: usize,
        #[pyo3(get)]
        pub homo_energy: f64,
        #[pyo3(get)]
        pub lumo_energy: f64,
        #[pyo3(get)]
        pub gap: f64,
        #[pyo3(get)]
        pub k: usize,
        #[pyo3(get)]
        pub residual_error: f64,
        #[pyo3(get)]
        pub used_fallback: bool,
    }

    /// Solve EHT eigenvalue problem using randomized Nyström approximation.
    ///
    /// Scales as O(N k²) instead of O(N³), where k ≈ √N.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates in Å.
    ///     sketch_size (int, optional): Nyström rank k. Default: √N.
    ///     max_error (float, default 0.001): Max relative residual.
    ///
    /// Returns:
    ///     RandNlaResultPy
    #[pyfunction]
    #[pyo3(signature = (elements, coords, sketch_size = None, max_error = 0.001))]
    pub fn beta_solve_eht_randnla(
        elements: Vec<u8>,
        coords: Vec<f64>,
        sketch_size: Option<usize>,
        max_error: f64,
    ) -> PyResult<RandNlaResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if matches!(sketch_size, Some(0)) {
            return Err(crate::errors::value_error("sketch_size must be >= 1"));
        }
        if !max_error.is_finite() || max_error < 0.0 {
            return Err(crate::errors::value_error(format!(
                "max_error must be finite and >= 0 (got {max_error})"
            )));
        }
        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let config = RandNlaConfig {
            sketch_size,
            max_error,
            seed: 42,
            fallback_enabled: true,
            power_iterations: 2,
        };
        let (eht, info) =
            sci_form_core::eht::solve_eht_randnla(&elements, &positions, None, &config)
                .map_err(crate::errors::engine_error)?;
        Ok(RandNlaResultPy {
            orbital_energies: eht.energies,
            homo_index: eht.homo_index,
            homo_energy: eht.homo_energy,
            lumo_energy: eht.lumo_energy,
            gap: eht.gap,
            k: info.k,
            residual_error: info.residual_error,
            used_fallback: info.used_fallback,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<RandNlaResultPy>()?;
        m.add_function(wrap_pyfunction!(beta_solve_eht_randnla, m)?)?;
        Ok(())
    }
}

// ─── B4: Riemannian ──────────────────────────────────────────────────────────

#[cfg(feature = "beta-riemannian")]
mod riemannian_py {
    use nalgebra::DMatrix;
    use pyo3::prelude::*;
    use sci_form_core::beta::riemannian::{psd_distance, psd_projection};

    /// Compute Riemannian distance between two PSD matrices.
    ///
    /// Args:
    ///     matrix_a (list[float]): Row-major flat matrix.
    ///     matrix_b (list[float]): Row-major flat matrix.
    ///     dim (int): Dimension of both matrices.
    ///
    /// Returns:
    ///     float
    #[pyfunction]
    pub fn beta_psd_distance(matrix_a: Vec<f64>, matrix_b: Vec<f64>, dim: usize) -> PyResult<f64> {
        if matrix_a.len() != dim * dim || matrix_b.len() != dim * dim {
            return Err(crate::errors::value_error(
                "matrix flat length must equal dim*dim",
            ));
        }
        let a = DMatrix::from_row_slice(dim, dim, &matrix_a);
        let b = DMatrix::from_row_slice(dim, dim, &matrix_b);
        Ok(psd_distance(&a, &b))
    }

    /// Project a symmetric matrix onto the PSD cone.
    ///
    /// Args:
    ///     matrix (list[float]): Row-major flat matrix.
    ///     dim (int): Dimension.
    ///
    /// Returns:
    ///     list[float] — projected flat matrix
    #[pyfunction]
    pub fn beta_psd_projection(matrix: Vec<f64>, dim: usize) -> PyResult<Vec<f64>> {
        if matrix.len() != dim * dim {
            return Err(crate::errors::value_error(
                "matrix flat length must equal dim*dim",
            ));
        }
        let m = DMatrix::from_row_slice(dim, dim, &matrix);
        let p = psd_projection(&m);
        Ok(p.as_slice().to_vec())
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_function(wrap_pyfunction!(beta_psd_distance, m)?)?;
        m.add_function(wrap_pyfunction!(beta_psd_projection, m)?)?;
        Ok(())
    }
}

// ─── B5: CPM ─────────────────────────────────────────────────────────────────

#[cfg(feature = "beta-cpm")]
mod cpm_py {
    use pyo3::prelude::*;
    use sci_form_core::beta::cpm::grand_potential::{compute_cpm_charges_checked, CpmConfig};

    #[pyclass(name = "CpmResult")]
    #[derive(Clone)]
    pub struct CpmResultPy {
        #[pyo3(get)]
        pub charges: Vec<f64>,
        #[pyo3(get)]
        pub total_charge: f64,
        /// Legacy alias of `grand_potential`.
        #[pyo3(get)]
        pub energy: f64,
        #[pyo3(get)]
        pub grand_potential: f64,
        #[pyo3(get)]
        pub electrostatic_energy: f64,
        #[pyo3(get)]
        pub mu_ev: f64,
        #[pyo3(get)]
        pub iterations: usize,
        #[pyo3(get)]
        pub converged: bool,
    }

    /// Compute constant-potential CPM charges.
    ///
    /// This is the **beta** variant: it evaluates the charges at a fixed
    /// electrode potential with the default solvent dielectric.  The
    /// canonical, dielectric-aware entry point is
    /// `sci_form.compute_cpm_charges`.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates in Å.
    ///     potential (float): Electrode potential in eV.
    ///
    /// Returns:
    ///     CpmResult
    #[pyfunction]
    #[pyo3(signature = (elements, coords, potential = 4.44))]
    pub fn beta_compute_cpm_charges(
        elements: Vec<u8>,
        coords: Vec<f64>,
        potential: f64,
    ) -> PyResult<CpmResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        let config = CpmConfig {
            mu_ev: potential,
            mu_per_atom: None,
            ..Default::default()
        };
        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let r = compute_cpm_charges_checked(&elements, &positions, &config)
            .map_err(crate::errors::value_error)?;
        Ok(CpmResultPy {
            charges: r.charges,
            total_charge: r.total_charge,
            energy: r.grand_potential,
            grand_potential: r.grand_potential,
            electrostatic_energy: r.electrostatic_energy,
            mu_ev: r.mu_ev,
            iterations: r.iterations,
            converged: r.converged,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<CpmResultPy>()?;
        m.add_function(wrap_pyfunction!(beta_compute_cpm_charges, m)?)?;
        Ok(())
    }
}

// ─── Module registration ─────────────────────────────────────────────────────

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    // The submodule is created with the bare name so that
    // `Bound<PyModule>::add_submodule` registers it as the `sci_form.beta`
    // attribute. Using the dotted name here makes pyo3 register the
    // attribute under the invalid identifier "sci_form.beta", which
    // leaves `sci_form.beta` unreachable as an attribute.
    let m = PyModule::new(parent.py(), "beta")?;
    m.setattr("__package__", "sci_form")?;
    m.add("__doc__", "Beta-tier experimental modules for sci_form.\n\nThese APIs have passed validation but may still change before stable release.")?;

    kpm_py::register(&m)?;
    #[cfg(feature = "beta-mbh")]
    mbh_py::register(&m)?;
    randnla_py::register(&m)?;
    #[cfg(feature = "beta-riemannian")]
    riemannian_py::register(&m)?;
    #[cfg(feature = "beta-cpm")]
    cpm_py::register(&m)?;

    // The WASM surface is flat, so the beta entry points are also exported
    // from the package root under the same names.  The canonical
    // `sci_form.compute_cpm_charges` (with the `dielectric` parameter) lives
    // in the root module and is registered by `experimental::register`; the
    // beta variant keeps its own name so that there is exactly one
    // `cpm_charges` (blocker C-C3).
    #[cfg(feature = "beta-cpm")]
    parent.add_function(wrap_pyfunction!(cpm_py::beta_compute_cpm_charges, parent)?)?;

    parent.add_submodule(&m)?;
    let sys = parent.py().import("sys")?;
    sys.getattr("modules")?.set_item("sci_form.beta", &m)?;
    Ok(())
}
