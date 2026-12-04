//! Shared typed-array result types for the JSON-free WASM hot paths.
//!
//! Every field is exposed as a JavaScript `Float64Array` / `Uint8Array`
//! getter, so callers can read results directly from WebAssembly linear memory
//! without an intermediate JSON string. Input coordinates and element arrays
//! are accepted as `&[f64]` / `&[u8]` parameters, which wasm-bindgen maps to
//! zero-copy `Float64Array` / `Uint8Array` views for the duration of the call.

use js_sys::{Float64Array, Uint8Array};
use wasm_bindgen::prelude::*;

fn f64_array(values: &[f64]) -> Float64Array {
    // `Float64Array::view` is unsafe because the view aliases wasm memory and
    // must not outlive the data. Copying into a JavaScript-owned array is the
    // portable choice and still avoids JSON parsing/formatting.
    let array = Float64Array::new_with_length(values.len() as u32);
    array.copy_from(values);
    array
}

/// Typed embedding result: coordinates plus element numbers.
#[wasm_bindgen]
pub struct TypedEmbedding {
    pub(crate) coords: Vec<f64>,
    pub(crate) elements: Vec<u8>,
    pub(crate) num_atoms: usize,
}

#[wasm_bindgen]
impl TypedEmbedding {
    /// Flat coordinates `[x0,y0,z0,...]` in Å.
    #[wasm_bindgen(getter)]
    pub fn coords(&self) -> Float64Array {
        f64_array(&self.coords)
    }

    /// Atomic numbers in atom order.
    #[wasm_bindgen(getter)]
    pub fn elements(&self) -> Uint8Array {
        Uint8Array::from(self.elements.as_slice())
    }

    /// Number of atoms.
    #[wasm_bindgen(getter)]
    pub fn num_atoms(&self) -> usize {
        self.num_atoms
    }
}

/// Typed force-field result: energy and Cartesian gradient.
#[wasm_bindgen]
pub struct TypedForceField {
    pub(crate) energy: f64,
    pub(crate) gradients: Vec<f64>,
}

#[wasm_bindgen]
impl TypedForceField {
    /// Energy in kcal/mol.
    #[wasm_bindgen(getter)]
    pub fn energy(&self) -> f64 {
        self.energy
    }

    /// Flat gradient `[gx0,gy0,gz0,...]` in kcal/mol/Å.
    #[wasm_bindgen(getter)]
    pub fn gradients(&self) -> Float64Array {
        f64_array(&self.gradients)
    }
}

/// Typed EHT result.
#[wasm_bindgen]
pub struct TypedEht {
    pub(crate) energies: Vec<f64>,
    pub(crate) coefficients: Vec<f64>,
    pub(crate) homo_energy: f64,
    pub(crate) lumo_energy: f64,
    pub(crate) gap: f64,
    pub(crate) n_electrons: usize,
    pub(crate) n_basis: usize,
}

#[wasm_bindgen]
impl TypedEht {
    /// Orbital energies in eV, ascending.
    #[wasm_bindgen(getter)]
    pub fn energies(&self) -> Float64Array {
        f64_array(&self.energies)
    }

    /// MO coefficients, row-major `[ao * n_mo + mo]`.
    #[wasm_bindgen(getter)]
    pub fn coefficients(&self) -> Float64Array {
        f64_array(&self.coefficients)
    }

    /// HOMO energy in eV.
    #[wasm_bindgen(getter)]
    pub fn homo_energy(&self) -> f64 {
        self.homo_energy
    }

    /// LUMO energy in eV.
    #[wasm_bindgen(getter)]
    pub fn lumo_energy(&self) -> f64 {
        self.lumo_energy
    }

    /// HOMO-LUMO gap in eV.
    #[wasm_bindgen(getter)]
    pub fn gap(&self) -> f64 {
        self.gap
    }

    /// Number of valence electrons.
    #[wasm_bindgen(getter)]
    pub fn n_electrons(&self) -> usize {
        self.n_electrons
    }

    /// Number of basis functions (rows in `coefficients`).
    #[wasm_bindgen(getter)]
    pub fn n_basis(&self) -> usize {
        self.n_basis
    }
}

/// Typed xTB result: energies, charges and optional gradient.
#[wasm_bindgen]
pub struct TypedXtb {
    pub(crate) total_energy: f64,
    pub(crate) electronic_energy: f64,
    pub(crate) repulsive_energy: f64,
    pub(crate) orbital_energies: Vec<f64>,
    pub(crate) mulliken_charges: Vec<f64>,
    pub(crate) gradients: Option<Vec<f64>>,
    pub(crate) converged: bool,
}

#[wasm_bindgen]
impl TypedXtb {
    /// Total energy in eV.
    #[wasm_bindgen(getter)]
    pub fn total_energy(&self) -> f64 {
        self.total_energy
    }

    /// Electronic energy in eV.
    #[wasm_bindgen(getter)]
    pub fn electronic_energy(&self) -> f64 {
        self.electronic_energy
    }

    /// Repulsive energy in eV.
    #[wasm_bindgen(getter)]
    pub fn repulsive_energy(&self) -> f64 {
        self.repulsive_energy
    }

    /// Orbital energies in eV.
    #[wasm_bindgen(getter)]
    pub fn orbital_energies(&self) -> Float64Array {
        f64_array(&self.orbital_energies)
    }

    /// Mulliken charges in e.
    #[wasm_bindgen(getter)]
    pub fn mulliken_charges(&self) -> Float64Array {
        f64_array(&self.mulliken_charges)
    }

    /// Flat gradient in eV/Å; empty when the caller requested energy only.
    #[wasm_bindgen(getter)]
    pub fn gradients(&self) -> Float64Array {
        f64_array(self.gradients.as_deref().unwrap_or(&[]))
    }

    /// Whether the SCC converged.
    #[wasm_bindgen(getter)]
    pub fn converged(&self) -> bool {
        self.converged
    }
}

/// Typed MD trajectory: all frames flattened into typed arrays.
#[wasm_bindgen]
pub struct TypedTrajectory {
    pub(crate) coords: Vec<f64>,
    pub(crate) energies: Vec<f64>,
    pub(crate) temperatures: Vec<f64>,
    pub(crate) n_frames: usize,
    pub(crate) n_atoms: usize,
    pub(crate) dt_fs: f64,
}

#[wasm_bindgen]
impl TypedTrajectory {
    /// Flat coordinates `[frame][atom][xyz]`.
    #[wasm_bindgen(getter)]
    pub fn coords(&self) -> Float64Array {
        f64_array(&self.coords)
    }

    /// Potential energy per frame in kcal/mol.
    #[wasm_bindgen(getter)]
    pub fn energies(&self) -> Float64Array {
        f64_array(&self.energies)
    }

    /// Temperature per frame in K.
    #[wasm_bindgen(getter)]
    pub fn temperatures(&self) -> Float64Array {
        f64_array(&self.temperatures)
    }

    /// Number of frames.
    #[wasm_bindgen(getter)]
    pub fn n_frames(&self) -> usize {
        self.n_frames
    }

    /// Number of atoms per frame.
    #[wasm_bindgen(getter)]
    pub fn n_atoms(&self) -> usize {
        self.n_atoms
    }

    /// Timestep in femtoseconds.
    #[wasm_bindgen(getter)]
    pub fn dt_fs(&self) -> f64 {
        self.dt_fs
    }
}

/// Convert a flat `[x,y,z,...]` coordinate buffer into triples.
pub(crate) fn flat_to_positions(coords: &[f64], n_atoms: usize) -> Result<Vec<[f64; 3]>, JsValue> {
    if coords.len() != n_atoms * 3 {
        return Err(JsValue::from_str(&format!(
            "coordinate buffer has {} values; expected {} (3 per atom)",
            coords.len(),
            n_atoms * 3
        )));
    }
    if coords.iter().any(|value| !value.is_finite()) {
        return Err(JsValue::from_str("coordinates must be finite"));
    }
    Ok(coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|chunk| [chunk[0], chunk[1], chunk[2]])
        .collect())
}

/// Map a Rust error into a JavaScript exception value.
pub(crate) fn js_error(error: impl std::fmt::Display) -> JsValue {
    JsValue::from_str(&error.to_string())
}

impl TypedTrajectory {
    /// Flatten an MD trajectory into typed buffers.
    pub(crate) fn from_md(
        trajectory: &sci_form::dynamics::MdTrajectory,
    ) -> Result<Self, JsValue> {
        let n_frames = trajectory.frames.len();
        let n_atoms = trajectory
            .frames
            .first()
            .map(|frame| frame.coords.len() / 3)
            .unwrap_or(0);
        let mut coords = Vec::with_capacity(n_frames * n_atoms * 3);
        let mut energies = Vec::with_capacity(n_frames);
        let mut temperatures = Vec::with_capacity(n_frames);
        for frame in &trajectory.frames {
            if frame.coords.len() != n_atoms * 3 {
                return Err(JsValue::from_str(
                    "MD trajectory frames have inconsistent atom counts",
                ));
            }
            coords.extend_from_slice(&frame.coords);
            energies.push(frame.potential_energy_kcal_mol);
            temperatures.push(frame.temperature_k);
        }
        Ok(Self {
            coords,
            energies,
            temperatures,
            n_frames,
            n_atoms,
            dt_fs: trajectory.dt_fs,
        })
    }
}
