//! Python bindings for all alpha-tier experimental modules.
//!
//! These are exposed as a sub-module of `sci_form`:
//!
//! ```python
//! from sci_form.alpha import (
//!     alpha_compute_dft, alpha_compute_reaxff_gradient, alpha_compute_reaxff_energy,
//!     alpha_compute_eem_charges, compute_mlff, compute_aevs,
//!     boys_function, eri_ssss,
//!     alpha_rotate_dihedral_cga, alpha_refine_torsion_cga,
//!     alpha_gsm_interpolate, alpha_gsm_backend_plan, alpha_gsm_compare_backends, alpha_gsm_find_ts,
//!     sdr_embed,
//! )
//! ```

use pyo3::prelude::*;

// ─── A1: Kohn-Sham DFT ──────────────────────────────────────────────────────

#[cfg(feature = "alpha-dft")]
mod dft_py {
    use pyo3::prelude::*;
    use sci_form_core::dft::ks_fock::{solve_ks_dft, DftConfig, DftMethod};

    #[pyclass(name = "DftResult")]
    #[derive(Clone)]
    pub struct DftResultPy {
        #[pyo3(get)]
        pub energy: f64,
        #[pyo3(get)]
        pub homo_energy: f64,
        #[pyo3(get)]
        pub lumo_energy: f64,
        #[pyo3(get)]
        pub gap: f64,
        #[pyo3(get)]
        pub converged: bool,
        #[pyo3(get)]
        pub n_basis: usize,
        #[pyo3(get)]
        pub scf_iterations: usize,
        #[pyo3(get)]
        pub mulliken_charges: Vec<f64>,
        #[pyo3(get)]
        pub orbital_energies: Vec<f64>,
        #[pyo3(get)]
        pub nuclear_repulsion: f64,
        #[pyo3(get)]
        pub xc_energy: f64,
        #[pyo3(get)]
        pub total_energy_hartree: f64,
        #[pyo3(get)]
        pub electronic_energy: f64,
        #[pyo3(get)]
        pub coulomb_energy: f64,
        #[pyo3(get)]
        pub orbital_energies_ev: Vec<f64>,
        #[pyo3(get)]
        pub method: String,
        #[pyo3(get)]
        pub n_electrons: usize,
        #[pyo3(get)]
        pub n_grid_points: usize,
        #[pyo3(get)]
        pub n_alpha: usize,
        #[pyo3(get)]
        pub n_beta: usize,
        #[pyo3(get)]
        pub unrestricted: bool,
    }

    /// Run a Kohn-Sham DFT single-point calculation.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat 3D coordinates [x0,y0,z0,...] in Å.
    ///     method (str): ``"svwn"``/``"lda"``, ``"pbe"``/``"gga"`` (default),
    ///         or ``"pbe0"``/``"hybrid"`` when built with `alpha-dft-hybrid`.
    ///
    /// Returns:
    ///     DftResultPy
    #[pyfunction]
    #[pyo3(signature = (elements, coords, method = "pbe"))]
    pub fn alpha_compute_dft(
        elements: Vec<u8>,
        coords: Vec<f64>,
        method: &str,
    ) -> PyResult<DftResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if elements.is_empty() {
            return Err(crate::errors::value_error(
                "empty geometry: at least one atom is required",
            ));
        }
        if let Some(&element) = elements.iter().find(|&&z| z == 0 || z > 118) {
            return Err(crate::errors::value_error(format!(
                "invalid atomic number Z={element}; expected 1..=118"
            )));
        }
        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let dft_method: DftMethod = method.parse().map_err(crate::errors::value_error)?;
        let config = DftConfig {
            method: dft_method,
            ..Default::default()
        };
        let r =
            solve_ks_dft(&elements, &positions, &config).map_err(crate::errors::engine_error)?;
        Ok(DftResultPy {
            energy: r.total_energy_ev,
            homo_energy: r.homo_energy,
            lumo_energy: r.lumo_energy,
            gap: r.gap,
            converged: r.converged,
            n_basis: r.n_basis,
            scf_iterations: r.scf_iterations,
            mulliken_charges: r.mulliken_charges,
            orbital_energies: r.orbital_energies,
            nuclear_repulsion: r.nuclear_repulsion,
            xc_energy: r.xc_energy,
            total_energy_hartree: r.total_energy,
            electronic_energy: r.electronic_energy,
            coulomb_energy: r.coulomb_energy,
            orbital_energies_ev: r.orbital_energies_ev,
            method: r.method,
            n_electrons: r.n_electrons,
            n_grid_points: r.n_grid_points,
            n_alpha: r.n_alpha,
            n_beta: r.n_beta,
            unrestricted: r.unrestricted,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<DftResultPy>()?;
        m.add_function(wrap_pyfunction!(alpha_compute_dft, m)?)?;
        Ok(())
    }
}

// ─── A2: ReaxFF ──────────────────────────────────────────────────────────────

#[cfg(feature = "alpha-reaxff")]
mod reaxff_py {
    use pyo3::prelude::*;
    use sci_form_core::forcefield::reaxff::{
        bond_order::compute_bond_orders_pairs, eem::solve_eem, energy::compute_bonded_energy,
        gradients::compute_reaxff_gradient, nonbonded::compute_nonbonded_energy_excluding,
        params::ReaxffParams,
    };

    #[pyclass(name = "ReaxffGradientResult")]
    #[derive(Clone)]
    pub struct ReaxffGradientResultPy {
        #[pyo3(get)]
        pub energy_kcal_mol: f64,
        #[pyo3(get)]
        pub gradient: Vec<f64>,
    }

    #[pyclass(name = "ReaxffEnergyResult")]
    #[derive(Clone)]
    pub struct ReaxffEnergyResultPy {
        #[pyo3(get)]
        pub bonded: f64,
        #[pyo3(get)]
        pub coulomb: f64,
        #[pyo3(get)]
        pub van_der_waals: f64,
        #[pyo3(get)]
        pub total: f64,
    }

    #[pyclass(name = "EemChargesResult")]
    #[derive(Clone)]
    pub struct EemChargesResultPy {
        #[pyo3(get)]
        pub charges: Vec<f64>,
        #[pyo3(get)]
        pub total_charge: f64,
    }

    /// Compute the ReaxFF analytical gradient and total energy.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates in Å.
    ///
    /// Returns:
    ///     ReaxffGradientResultPy: energy_kcal_mol, gradient
    #[pyfunction]
    pub fn alpha_compute_reaxff_gradient(
        elements: Vec<u8>,
        coords: Vec<f64>,
    ) -> PyResult<ReaxffGradientResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if elements.is_empty() {
            return Err(crate::errors::value_error(
                "empty geometry: at least one atom is required",
            ));
        }
        if coords.iter().any(|value| !value.is_finite()) {
            return Err(crate::errors::value_error("coordinates must be finite"));
        }
        let params = ReaxffParams::default_chon();
        if let Some(&element) = elements
            .iter()
            .find(|&&z| params.element_index(z).is_none())
        {
            let available: Vec<u8> = params.atom_params.iter().map(|a| a.element).collect();
            return Err(crate::errors::value_error(format!(
                "no ReaxFF parameters for element Z={element}; available elements: {available:?}"
            )));
        }
        let (energy, gradient) = compute_reaxff_gradient(&coords, &elements, &params)
            .map_err(crate::errors::engine_error)?;
        Ok(ReaxffGradientResultPy {
            energy_kcal_mol: energy,
            gradient,
        })
    }

    /// Compute ReaxFF energy breakdown (no gradient).
    ///
    /// Returns:
    ///     ReaxffEnergyResultPy: bonded, coulomb, van_der_waals, total
    #[pyfunction]
    pub fn alpha_compute_reaxff_energy(
        elements: Vec<u8>,
        coords: Vec<f64>,
    ) -> PyResult<ReaxffEnergyResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if coords.iter().any(|value| !value.is_finite()) {
            return Err(crate::errors::value_error("coordinates must be finite"));
        }
        let params = ReaxffParams::default_chon()
            .for_elements(&elements)
            .map_err(crate::errors::value_error)?;
        let eem_params: Vec<_> = elements
            .iter()
            .map(|&z| sci_form_core::forcefield::reaxff::eem::default_eem_params(z))
            .collect();
        let charges = solve_eem(&coords, &eem_params, 0.0).map_err(crate::errors::engine_error)?;
        let bo = compute_bond_orders_pairs(&coords, &params.atom_params, &params, params.cutoff);
        let bo_sigma: Vec<Vec<f64>> = bo
            .iter()
            .map(|row| row.iter().map(|bond| bond.sigma).collect())
            .collect();
        let bonded = compute_bonded_energy(&coords, &bo, &params);
        let (van_der_waals, coulomb) = compute_nonbonded_energy_excluding(
            &coords,
            &charges,
            &elements,
            params.cutoff,
            &bo_sigma,
            0.3,
        );
        Ok(ReaxffEnergyResultPy {
            bonded: bonded.total,
            coulomb,
            van_der_waals,
            total: bonded.total + coulomb + van_der_waals,
        })
    }

    /// Compute EEM equilibrium charges.
    ///
    /// Returns:
    ///     EemChargesResultPy: charges, total_charge
    #[pyfunction]
    pub fn alpha_compute_eem_charges(
        elements: Vec<u8>,
        coords: Vec<f64>,
    ) -> PyResult<EemChargesResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if elements.is_empty() {
            return Err(crate::errors::value_error("EEM requires at least one atom"));
        }
        if let Some(&element) = elements.iter().find(|&&z| z == 0 || z > 118) {
            return Err(crate::errors::value_error(format!(
                "invalid atomic number Z={element}; expected 1..=118"
            )));
        }
        if coords.iter().any(|value| !value.is_finite()) {
            return Err(crate::errors::value_error("coordinates must be finite"));
        }
        let eem_params: Vec<_> = elements
            .iter()
            .map(|&z| sci_form_core::forcefield::reaxff::eem::default_eem_params(z))
            .collect();
        let charges = solve_eem(&coords, &eem_params, 0.0).map_err(crate::errors::engine_error)?;
        let total: f64 = charges.iter().sum();
        Ok(EemChargesResultPy {
            charges,
            total_charge: total,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<ReaxffGradientResultPy>()?;
        m.add_class::<ReaxffEnergyResultPy>()?;
        m.add_class::<EemChargesResultPy>()?;
        m.add_function(wrap_pyfunction!(alpha_compute_reaxff_gradient, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_compute_reaxff_energy, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_compute_eem_charges, m)?)?;
        Ok(())
    }
}

// ─── A3: MLFF ────────────────────────────────────────────────────────────────

#[cfg(feature = "alpha-mlff")]
mod mlff_py {
    use pyo3::prelude::*;
    use sci_form_core::mlff::{
        compute_aevs_checked, compute_mlff, MlffConfig, SymmetryFunctionParams,
    };

    #[pyclass(name = "MlffResult")]
    #[derive(Clone)]
    pub struct MlffResultPy {
        #[pyo3(get)]
        pub energy: f64,
        #[pyo3(get)]
        pub atomic_energies: Vec<f64>,
        #[pyo3(get)]
        pub forces: Vec<f64>,
    }

    #[pyclass(name = "AevResult")]
    #[derive(Clone)]
    pub struct AevResultPy {
        #[pyo3(get)]
        pub n_atoms: usize,
        #[pyo3(get)]
        pub aev_length: usize,
        #[pyo3(get)]
        pub aevs: Vec<Vec<f64>>,
    }

    /// Compute MLFF energy and forces using element-specific neural networks.
    ///
    /// `config_dict` — Python dict matching `MlffConfig` (serializable to JSON).
    ///
    /// Returns:
    ///     MlffResultPy: energy, atomic_energies, forces
    #[pyfunction]
    pub fn alpha_compute_mlff(
        py: Python<'_>,
        elements: Vec<u8>,
        coords: Vec<f64>,
        config_dict: pyo3::Bound<'_, pyo3::types::PyDict>,
    ) -> PyResult<MlffResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if elements.is_empty() {
            return Err(crate::errors::value_error(
                "empty geometry: at least one atom is required",
            ));
        }
        if let Some(&element) = elements.iter().find(|&&z| z == 0 || z > 118) {
            return Err(crate::errors::value_error(format!(
                "invalid atomic number Z={element}; expected 1..=118"
            )));
        }
        let positions: Vec<[f64; 3]> = coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let json = py
            .import("json")
            .map_err(|e| crate::errors::engine_error(e.to_string()))?;
        let config_json: String = json
            .call_method1("dumps", (config_dict,))
            .and_then(|obj| obj.extract::<String>())
            .map_err(|e| crate::errors::value_error(format!("bad config: {}", e)))?;
        let config: MlffConfig = serde_json::from_str(&config_json)
            .map_err(|e| crate::errors::value_error(format!("bad config: {}", e)))?;
        let r =
            compute_mlff(&elements, &positions, &config).map_err(crate::errors::engine_error)?;
        Ok(MlffResultPy {
            energy: r.energy,
            atomic_energies: r.atomic_energies,
            forces: r.forces.into_iter().flatten().collect(),
        })
    }

    /// Compute Atomic Environment Vectors for each atom.
    ///
    /// Returns:
    ///     AevResultPy: n_atoms, aev_length, aevs
    #[pyfunction]
    #[pyo3(signature = (elements, coords, radial_cutoff = 5.2, angular_cutoff = 3.5))]
    pub fn alpha_compute_aevs(
        elements: Vec<u8>,
        coords: Vec<f64>,
        radial_cutoff: f64,
        angular_cutoff: f64,
    ) -> PyResult<AevResultPy> {
        crate::errors::check_coords_len(&coords, elements.len())?;
        if elements.is_empty() {
            return Err(crate::errors::value_error(
                "AEV computation requires at least one atom",
            ));
        }
        if let Some(&element) = elements.iter().find(|&&z| z == 0 || z > 118) {
            return Err(crate::errors::value_error(format!(
                "invalid atomic number Z={element}; expected 1..=118"
            )));
        }
        if coords.iter().any(|value| !value.is_finite()) {
            return Err(crate::errors::value_error("coordinates must be finite"));
        }
        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let params = SymmetryFunctionParams {
            radial_cutoff,
            angular_cutoff,
            ..Default::default()
        };
        let aevs = compute_aevs_checked(&elements, &positions, &params)
            .map_err(crate::errors::value_error)?;
        let aev_length = aevs.first().map(|v| v.len()).unwrap_or(0);
        let aev_arrays: Vec<Vec<f64>> = aevs.iter().map(|v| v.to_vec()).collect();
        Ok(AevResultPy {
            n_atoms: elements.len(),
            aev_length,
            aevs: aev_arrays,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<MlffResultPy>()?;
        m.add_class::<AevResultPy>()?;
        m.add_function(wrap_pyfunction!(alpha_compute_mlff, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_compute_aevs, m)?)?;
        Ok(())
    }
}

// ─── A4: Obara-Saika ERIs ───────────────────────────────────────────────────

#[cfg(feature = "alpha-obara-saika")]
mod obara_saika_py {
    use pyo3::prelude::*;
    use sci_form_core::scf::obara_saika::{
        boys_function_checked, eri_ssss_checked, schwarz_bound_checked, ShellPairData,
    };

    /// Compute the Boys function F_n(x).
    ///
    /// Returns:
    ///     float
    #[pyfunction]
    pub fn alpha_boys_function(n: usize, x: f64) -> PyResult<f64> {
        boys_function_checked(n, x).map_err(crate::errors::value_error)
    }

    /// Compute a (ss|ss) two-electron repulsion integral using Obara-Saika.
    ///
    /// Args:
    ///     alpha_a, center_a, alpha_b, center_b: shell A and B
    ///     alpha_c, center_c, alpha_d, center_d: shell C and D
    ///
    /// Returns:
    ///     float — ERI value in Hartree
    #[pyfunction]
    #[allow(clippy::too_many_arguments)]
    pub fn alpha_eri_ssss(
        alpha_a: f64,
        center_a: [f64; 3],
        alpha_b: f64,
        center_b: [f64; 3],
        alpha_c: f64,
        center_c: [f64; 3],
        alpha_d: f64,
        center_d: [f64; 3],
    ) -> PyResult<f64> {
        let sp_ab = ShellPairData::new_checked(alpha_a, center_a, alpha_b, center_b)
            .map_err(crate::errors::value_error)?;
        let sp_cd = ShellPairData::new_checked(alpha_c, center_c, alpha_d, center_d)
            .map_err(crate::errors::value_error)?;
        eri_ssss_checked(&sp_ab, &sp_cd).map_err(crate::errors::value_error)
    }

    /// Compute Schwarz pre-screening bound Q_ab = √〈ab|ab〉.
    ///
    /// Returns:
    ///     float
    #[pyfunction]
    pub fn alpha_schwarz_bound(
        alpha: f64,
        center_a: [f64; 3],
        beta: f64,
        center_b: [f64; 3],
    ) -> PyResult<f64> {
        schwarz_bound_checked(alpha, center_a, beta, center_b).map_err(crate::errors::value_error)
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_function(wrap_pyfunction!(alpha_boys_function, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_eri_ssss, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_schwarz_bound, m)?)?;
        Ok(())
    }
}

// ─── A5: CGA Motors ─────────────────────────────────────────────────────────

#[cfg(feature = "alpha-cga")]
mod cga_py {
    use pyo3::prelude::*;
    use sci_form_core::alpha::cga;

    fn rotation_subtree(
        bond_a: usize,
        bond_b: usize,
        bonds: &[(usize, usize)],
        n_atoms: usize,
    ) -> Vec<usize> {
        let mut adjacency = vec![Vec::new(); n_atoms];
        for &(i, j) in bonds {
            if i < n_atoms && j < n_atoms {
                adjacency[i].push(j);
                adjacency[j].push(i);
            }
        }

        let mut visited = vec![false; n_atoms];
        visited[bond_a] = true;
        visited[bond_b] = true;

        let mut stack = vec![bond_b];
        let mut subtree = vec![bond_b];

        while let Some(current) = stack.pop() {
            for &neighbor in &adjacency[current] {
                if !visited[neighbor] {
                    visited[neighbor] = true;
                    subtree.push(neighbor);
                    stack.push(neighbor);
                }
            }
        }

        subtree
    }

    /// Apply a dihedral rotation to a sub-tree of atoms using CGA motors.
    ///
    /// Args:
    ///     coords (list[float]): Flat coordinates [x0,y0,z0,...].
    ///     subtree_indices (list[int]): Atom indices to rotate.
    ///     axis_a, axis_b (list[float]): [x,y,z] of the two axis atoms.
    ///     angle_rad (float): Rotation angle in radians.
    ///
    /// Returns:
    ///     list[float] — new flat coordinates
    #[pyfunction]
    pub fn alpha_rotate_dihedral_cga(
        coords: Vec<f64>,
        subtree_indices: Vec<usize>,
        axis_a: [f64; 3],
        axis_b: [f64; 3],
        angle_rad: f64,
    ) -> PyResult<Vec<f64>> {
        let motor = cga::dihedral_motor_checked(axis_a, axis_b, angle_rad)
            .map_err(crate::errors::value_error)?;
        cga::apply_motor_to_subtree_checked(&coords, &subtree_indices, &motor)
            .map_err(crate::errors::value_error)
    }

    /// Refine a torsion angle to a target value using CGA.
    ///
    /// Args:
    ///     elements (list[int]): Atomic numbers.
    ///     coords (list[float]): Flat coordinates.
    ///     bonds (list[tuple[int,int]]): Bond pairs.
    ///     torsion_indices (list[int]): 4 atom indices [i,j,k,l].
    ///     target_angle_rad (float): Target dihedral in radians.
    ///
    /// Returns:
    ///     list[float] — new flat coordinates
    #[pyfunction]
    pub fn alpha_refine_torsion_cga(
        elements: Vec<u8>,
        coords: Vec<f64>,
        bonds: Vec<(usize, usize)>,
        torsion_indices: Vec<usize>,
        target_angle_rad: f64,
    ) -> PyResult<Vec<f64>> {
        if torsion_indices.len() != 4 {
            return Err(crate::errors::value_error(
                "torsion_indices must have exactly 4 elements",
            ));
        }
        if coords.len() != elements.len() * 3 {
            return Err(crate::errors::value_error(
                "coords length must equal 3 × number of elements",
            ));
        }
        if coords.iter().any(|value| !value.is_finite()) {
            return Err(crate::errors::value_error("coordinates must be finite"));
        }
        if !target_angle_rad.is_finite() {
            return Err(crate::errors::value_error(format!(
                "target_angle_rad must be finite (got {target_angle_rad})"
            )));
        }
        if let Some(&index) = torsion_indices
            .iter()
            .find(|&&index| index >= elements.len())
        {
            return Err(crate::errors::value_error(format!(
                "torsion index {index} is out of range for {} atoms",
                elements.len()
            )));
        }
        if let Some(&(u, v)) = bonds
            .iter()
            .find(|&&(u, v)| u >= elements.len() || v >= elements.len())
        {
            return Err(crate::errors::value_error(format!(
                "bond ({u}, {v}) is out of range for {} atoms",
                elements.len()
            )));
        }

        let i = torsion_indices[0];
        let j = torsion_indices[1];
        let k = torsion_indices[2];
        let l = torsion_indices[3];
        let current_angle = cga::dihedral_angle(
            [coords[i * 3], coords[i * 3 + 1], coords[i * 3 + 2]],
            [coords[j * 3], coords[j * 3 + 1], coords[j * 3 + 2]],
            [coords[k * 3], coords[k * 3 + 1], coords[k * 3 + 2]],
            [coords[l * 3], coords[l * 3 + 1], coords[l * 3 + 2]],
        );

        // A positive motor angle decreases the mirror-convention dihedral,
        // so rotate by (current - target), not (target - current).
        let mut delta = current_angle - target_angle_rad;
        while delta <= -std::f64::consts::PI {
            delta += 2.0 * std::f64::consts::PI;
        }
        while delta > std::f64::consts::PI {
            delta -= 2.0 * std::f64::consts::PI;
        }

        let subtree = rotation_subtree(j, k, &bonds, elements.len());
        let motor = cga::dihedral_motor_checked(
            [coords[j * 3], coords[j * 3 + 1], coords[j * 3 + 2]],
            [coords[k * 3], coords[k * 3 + 1], coords[k * 3 + 2]],
            delta,
        )
        .map_err(crate::errors::value_error)?;
        cga::apply_motor_to_subtree_checked(&coords, &subtree, &motor)
            .map_err(crate::errors::value_error)
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_function(wrap_pyfunction!(alpha_rotate_dihedral_cga, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_refine_torsion_cga, m)?)?;
        Ok(())
    }
}

// ─── A6: GSM ────────────────────────────────────────────────────────────────

#[cfg(feature = "alpha-gsm")]
mod gsm_py {
    use pyo3::prelude::*;
    use sci_form_core::gsm::{
        self, GsmBackendCapability, GsmBackendEvaluation, GsmConfig, GsmEnergyBackend,
    };

    #[pyclass(name = "GsmBackendCapability")]
    #[derive(Clone)]
    pub struct GsmBackendCapabilityPy {
        #[pyo3(get)]
        pub backend: String,
        #[pyo3(get)]
        pub available: bool,
        #[pyo3(get)]
        pub suitable_for_reaction_path: bool,
        #[pyo3(get)]
        pub model_family: String,
        #[pyo3(get)]
        pub energy_unit: String,
        #[pyo3(get)]
        pub support_level: Option<String>,
        #[pyo3(get)]
        pub warnings: Vec<String>,
        #[pyo3(get)]
        pub limitations: Vec<String>,
    }

    #[pyclass(name = "GsmBackendEvaluation")]
    #[derive(Clone)]
    pub struct GsmBackendEvaluationPy {
        #[pyo3(get)]
        pub backend: String,
        #[pyo3(get)]
        pub status: String,
        #[pyo3(get)]
        pub available: bool,
        #[pyo3(get)]
        pub suitable_for_reaction_path: bool,
        #[pyo3(get)]
        pub energy_kcal_mol: Option<f64>,
        #[pyo3(get)]
        pub raw_energy: Option<f64>,
        #[pyo3(get)]
        pub raw_energy_unit: Option<String>,
        #[pyo3(get)]
        pub converged: Option<bool>,
        #[pyo3(get)]
        pub warnings: Vec<String>,
        #[pyo3(get)]
        pub limitations: Vec<String>,
        #[pyo3(get)]
        pub error: Option<String>,
    }

    #[pyclass(name = "GsmResult")]
    #[derive(Clone)]
    pub struct GsmResultPy {
        #[pyo3(get)]
        pub backend: String,
        #[pyo3(get)]
        pub ts_coords: Vec<f64>,
        #[pyo3(get)]
        pub ts_energy: f64,
        #[pyo3(get)]
        pub activation_energy: f64,
        #[pyo3(get)]
        pub path_energies: Vec<f64>,
        #[pyo3(get)]
        pub reverse_barrier: f64,
        #[pyo3(get)]
        pub path_coords: Vec<Vec<f64>>,
        #[pyo3(get)]
        pub ts_node_index: usize,
        #[pyo3(get)]
        pub n_nodes: usize,
        #[pyo3(get)]
        pub energy_evaluations: usize,
    }

    /// Interpolate reaction path node at parameter t ∈ [0, 1].
    ///
    /// Returns:
    ///     list[float] — flat coordinates
    #[pyfunction]
    pub fn alpha_gsm_interpolate(
        reactant: Vec<f64>,
        product: Vec<f64>,
        t: f64,
    ) -> PyResult<Vec<f64>> {
        gsm::interpolate_node_checked(&reactant, &product, t).map_err(crate::errors::value_error)
    }

    #[pyfunction]
    pub fn alpha_gsm_backend_plan(smiles: &str) -> PyResult<Vec<GsmBackendCapabilityPy>> {
        let plan = gsm::plan_gsm_backends_for_smiles(smiles)
            .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))?;
        Ok(plan.into_iter().map(capability_to_py).collect())
    }

    #[pyfunction]
    #[pyo3(signature = (smiles, coords, methods = None))]
    pub fn alpha_gsm_compare_backends(
        smiles: &str,
        coords: Vec<f64>,
        methods: Option<Vec<String>>,
    ) -> PyResult<Vec<GsmBackendEvaluationPy>> {
        let parsed_methods = parse_methods(methods)?;
        let result = gsm::compare_gsm_backends(smiles, &coords, &parsed_methods)
            .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))?;
        Ok(result.into_iter().map(evaluation_to_py).collect())
    }

    /// Find a transition state using GSM with the selected single-point backend.
    ///
    /// Returns:
    ///     GsmResultPy
    #[pyfunction]
    #[pyo3(signature = (smiles, reactant_coords, product_coords, n_nodes = 9, method = "uff"))]
    pub fn alpha_gsm_find_ts(
        smiles: &str,
        reactant_coords: Vec<f64>,
        product_coords: Vec<f64>,
        n_nodes: usize,
        method: &str,
    ) -> PyResult<GsmResultPy> {
        if n_nodes < 3 {
            return Err(crate::errors::value_error(format!(
                "n_nodes must be >= 3 (got {n_nodes})"
            )));
        }
        let config = GsmConfig {
            max_nodes: n_nodes,
            ..Default::default()
        };
        let backend = parse_backend(method)?;
        let r = gsm::find_transition_state_with_backend(
            smiles,
            &reactant_coords,
            &product_coords,
            backend,
            &config,
        )
        .map_err(|e| crate::errors::smiles_or_engine_error(e, smiles))?;
        Ok(GsmResultPy {
            backend: backend.as_str().to_string(),
            ts_coords: r.ts_coords,
            ts_energy: r.ts_energy,
            activation_energy: r.activation_energy,
            path_energies: r.path_energies,
            reverse_barrier: r.reverse_barrier,
            path_coords: r.path_coords,
            ts_node_index: r.ts_node_index,
            n_nodes: r.n_nodes,
            energy_evaluations: r.energy_evaluations,
        })
    }

    fn capability_to_py(capability: GsmBackendCapability) -> GsmBackendCapabilityPy {
        GsmBackendCapabilityPy {
            backend: capability.backend.as_str().to_string(),
            available: capability.available,
            suitable_for_reaction_path: capability.suitable_for_reaction_path,
            model_family: capability.model_family,
            energy_unit: capability.energy_unit,
            support_level: capability
                .support_level
                .map(|value| format!("{:?}", value).to_lowercase()),
            warnings: capability.warnings,
            limitations: capability.limitations,
        }
    }

    fn evaluation_to_py(evaluation: GsmBackendEvaluation) -> GsmBackendEvaluationPy {
        GsmBackendEvaluationPy {
            backend: evaluation.backend.as_str().to_string(),
            status: format!("{:?}", evaluation.status).to_lowercase(),
            available: evaluation.available,
            suitable_for_reaction_path: evaluation.suitable_for_reaction_path,
            energy_kcal_mol: evaluation.energy_kcal_mol,
            raw_energy: evaluation.raw_energy,
            raw_energy_unit: evaluation.raw_energy_unit,
            converged: evaluation.converged,
            warnings: evaluation.warnings,
            limitations: evaluation.limitations,
            error: evaluation.error,
        }
    }

    fn parse_backend(method: &str) -> PyResult<GsmEnergyBackend> {
        method.parse().map_err(crate::errors::value_error)
    }

    fn parse_methods(methods: Option<Vec<String>>) -> PyResult<Vec<GsmEnergyBackend>> {
        methods
            .unwrap_or_default()
            .into_iter()
            .map(|method| parse_backend(&method))
            .collect()
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<GsmBackendCapabilityPy>()?;
        m.add_class::<GsmBackendEvaluationPy>()?;
        m.add_class::<GsmResultPy>()?;
        m.add_function(wrap_pyfunction!(alpha_gsm_interpolate, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_gsm_backend_plan, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_gsm_compare_backends, m)?)?;
        m.add_function(wrap_pyfunction!(alpha_gsm_find_ts, m)?)?;
        Ok(())
    }
}

// ─── A7: SDR Embedding ──────────────────────────────────────────────────────

#[cfg(feature = "alpha-sdr")]
mod sdr_py {
    use pyo3::prelude::*;
    use sci_form_core::alpha::sdr::{sdr_embed_checked, SdrConfig};

    #[pyclass(name = "SdrConvergence")]
    #[derive(Clone)]
    pub struct SdrConvergencePy {
        #[pyo3(get)]
        pub iterations: usize,
        #[pyo3(get)]
        pub converged: bool,
        #[pyo3(get)]
        pub final_residual: f64,
        #[pyo3(get)]
        pub neg_eigenvalues_removed: usize,
    }

    #[pyclass(name = "SdrResult")]
    #[derive(Clone)]
    pub struct SdrResultPy {
        #[pyo3(get)]
        pub coords: Vec<f64>,
        #[pyo3(get)]
        pub num_atoms: usize,
        #[pyo3(get)]
        pub convergence: SdrConvergencePy,
        #[pyo3(get)]
        pub max_distance_error: f64,
        #[pyo3(get)]
        pub retries_avoided: usize,
    }

    /// Embed a molecule from pairwise distances using Semidefinite Relaxation.
    ///
    /// Args:
    ///     distance_pairs (list[tuple[int, int, float]]): (i, j, d_ij) triples.
    ///     n_atoms (int): Total number of atoms.
    ///     max_iterations (int, default 500)
    ///     tolerance (float, default 1e-6)
    ///
    /// Returns:
    ///     SdrResultPy
    #[pyfunction]
    #[pyo3(signature = (distance_pairs, n_atoms, max_iterations = 500, tolerance = 1e-6))]
    pub fn alpha_sdr_embed(
        distance_pairs: Vec<(usize, usize, f64)>,
        n_atoms: usize,
        max_iterations: usize,
        tolerance: f64,
    ) -> PyResult<SdrResultPy> {
        let config = SdrConfig {
            max_iter: max_iterations,
            tol: tolerance,
            ..Default::default()
        };
        let result = sdr_embed_checked(n_atoms, &distance_pairs, &config)
            .map_err(crate::errors::value_error)?;
        Ok(SdrResultPy {
            coords: result.coords,
            num_atoms: result.num_atoms,
            convergence: SdrConvergencePy {
                iterations: result.convergence.iterations,
                converged: result.convergence.converged,
                final_residual: result.convergence.final_residual,
                neg_eigenvalues_removed: result.convergence.neg_eigenvalues_removed,
            },
            max_distance_error: result.max_distance_error,
            retries_avoided: result.retries_avoided,
        })
    }

    pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<SdrConvergencePy>()?;
        m.add_class::<SdrResultPy>()?;
        m.add_function(wrap_pyfunction!(alpha_sdr_embed, m)?)?;
        Ok(())
    }
}

// ─── Module registration ─────────────────────────────────────────────────────

pub fn register(parent: &Bound<'_, PyModule>) -> PyResult<()> {
    // The submodule is created with the bare name so that
    // `Bound<PyModule>::add_submodule` registers it as the `sci_form.alpha`
    // attribute. Using the dotted name here makes pyo3 register the
    // attribute under the invalid identifier "sci_form.alpha", which
    // leaves `sci_form.alpha` unreachable as an attribute.
    let m = PyModule::new(parent.py(), "alpha")?;
    m.setattr("__package__", "sci_form")?;
    m.add("__doc__", "Alpha-tier experimental modules for sci_form.\n\nThese APIs are early-stage and subject to breaking changes.")?;

    #[cfg(feature = "alpha-dft")]
    dft_py::register(&m)?;
    #[cfg(feature = "alpha-reaxff")]
    reaxff_py::register(&m)?;
    #[cfg(feature = "alpha-mlff")]
    mlff_py::register(&m)?;
    #[cfg(feature = "alpha-obara-saika")]
    obara_saika_py::register(&m)?;
    #[cfg(feature = "alpha-cga")]
    cga_py::register(&m)?;
    #[cfg(feature = "alpha-gsm")]
    gsm_py::register(&m)?;
    #[cfg(feature = "alpha-sdr")]
    sdr_py::register(&m)?;

    parent.add_submodule(&m)?;
    let sys = parent.py().import("sys")?;
    sys.getattr("modules")?.set_item("sci_form.alpha", &m)?;
    Ok(())
}
