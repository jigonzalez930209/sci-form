//! Generic orbital mesh generation for all electronic-structure methods.
//!
//! Provides orbital volumetric grids and isosurface meshes that can be used
//! with any implemented method (EHT, PM3, xTB, HF-3c).
//!
//! The orbital shape is evaluated using the EHT basis set (STO-nG Gaussians),
//! which provides a good visual representation of molecular orbitals regardless
//! of the method used to determine the MO coefficients and energies.

use serde::{Deserialize, Serialize};

use crate::eht;

/// Which electronic-structure method to use for orbital mesh generation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum MeshMethod {
    /// Extended Hückel Theory.
    Eht,
    /// PM3 semi-empirical.
    Pm3,
    /// GFN2-xTB tight-binding (`"xtb"`).
    Xtb,
    /// HF-3c composite method.
    Hf3c,
}

impl MeshMethod {
    /// The canonical names of the supported methods.
    pub const SUPPORTED: &'static [&'static str] = &["eht", "pm3", "xtb", "hf3c"];

    /// The accepted spellings, alias → canonical name.
    const ALIASES: &'static [(&'static str, &'static str)] = &[
        ("eht", "eht"),
        ("huckel", "eht"),
        ("pm3", "pm3"),
        ("xtb", "xtb"),
        ("gfn0", "xtb"),
        ("gfn-xtb", "xtb"),
        ("hf3c", "hf3c"),
        ("hf-3c", "hf3c"),
        ("hf", "hf3c"),
    ];
}

impl std::str::FromStr for MeshMethod {
    type Err = String;

    /// Parse a method name.
    ///
    /// The comparison is case-insensitive and the usual aliases (`huckel`,
    /// `gfn0`, `hf-3c`, …) are accepted. An unknown name is an error that
    /// lists every canonical method.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let canonical = crate::method::match_method(s, Self::ALIASES, Self::SUPPORTED)?;
        Ok(match canonical {
            "eht" => Self::Eht,
            "pm3" => Self::Pm3,
            "xtb" => Self::Xtb,
            "hf3c" => Self::Hf3c,
            _ => return Err(crate::method::invalid_method(s, Self::SUPPORTED)),
        })
    }
}

/// Result of orbital mesh generation including method context.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrbitalMeshResult {
    /// The generated isosurface mesh.
    pub mesh: eht::IsosurfaceMesh,
    /// The volumetric grid (orbital values on a 3D grid).
    pub grid: eht::VolumetricGrid,
    /// Method used.
    pub method: MeshMethod,
    /// MO index that was visualized.
    pub mo_index: usize,
    /// HOMO index for reference.
    pub homo_index: usize,
    /// Orbital energies (eV) from the chosen method.
    pub orbital_energies: Vec<f64>,
    /// HOMO-LUMO gap (eV).
    pub gap: f64,
}

/// Generate an orbital mesh using EHT basis with EHT MO coefficients.
///
/// This is the standard EHT orbital visualization path.
fn compute_eht_mesh(
    elements: &[u8],
    positions: &[[f64; 3]],
    mo_index: usize,
    spacing: f64,
    padding: f64,
    isovalue: f32,
) -> Result<OrbitalMeshResult, String> {
    let result = eht::solve_eht(elements, positions, None)?;
    let basis = eht::basis::build_basis(elements, positions);
    let grid = eht::evaluate_orbital_on_grid(
        &basis,
        &result.coefficients,
        mo_index,
        positions,
        spacing,
        padding,
    )?;
    let mesh = eht::marching_cubes(&grid, isovalue);

    Ok(OrbitalMeshResult {
        mesh,
        grid,
        method: MeshMethod::Eht,
        mo_index,
        homo_index: result.homo_index,
        orbital_energies: result.energies.clone(),
        gap: result.gap,
    })
}

/// Generate an orbital mesh using PM3 orbital energies for identification,
/// but EHT basis for the spatial orbital shape.
fn compute_pm3_mesh(
    elements: &[u8],
    positions: &[[f64; 3]],
    mo_index: usize,
    spacing: f64,
    padding: f64,
    isovalue: f32,
) -> Result<OrbitalMeshResult, String> {
    let pm3 = crate::pm3::solve_pm3(elements, positions)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    let basis = eht::basis::build_basis(elements, positions);
    let grid = eht::evaluate_orbital_on_grid(
        &basis,
        &eht_result.coefficients,
        mo_index,
        positions,
        spacing,
        padding,
    )?;
    let mesh = eht::marching_cubes(&grid, isovalue);

    let homo_idx = if pm3.n_electrons > 0 {
        pm3.n_electrons / 2 - 1
    } else {
        0
    };

    Ok(OrbitalMeshResult {
        mesh,
        grid,
        method: MeshMethod::Pm3,
        mo_index,
        homo_index: homo_idx,
        orbital_energies: pm3.orbital_energies,
        gap: pm3.gap,
    })
}

/// Generate an orbital mesh using xTB orbital energies for identification,
/// but EHT basis for the spatial orbital shape.
fn compute_xtb_mesh(
    elements: &[u8],
    positions: &[[f64; 3]],
    mo_index: usize,
    spacing: f64,
    padding: f64,
    isovalue: f32,
) -> Result<OrbitalMeshResult, String> {
    let xtb = crate::xtb::gfn2::solve_gfn2(elements, positions)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    let basis = eht::basis::build_basis(elements, positions);
    let grid = eht::evaluate_orbital_on_grid(
        &basis,
        &eht_result.coefficients,
        mo_index,
        positions,
        spacing,
        padding,
    )?;
    let mesh = eht::marching_cubes(&grid, isovalue);

    let homo_idx = if xtb.n_electrons > 0 {
        xtb.n_electrons / 2 - 1
    } else {
        0
    };

    Ok(OrbitalMeshResult {
        mesh,
        grid,
        method: MeshMethod::Xtb,
        mo_index,
        homo_index: homo_idx,
        orbital_energies: xtb.orbital_energies,
        gap: xtb.gap,
    })
}

/// Generate an orbital mesh using HF-3c orbital energies for identification,
/// but EHT basis for the spatial orbital shape.
fn compute_hf3c_mesh(
    elements: &[u8],
    positions: &[[f64; 3]],
    mo_index: usize,
    spacing: f64,
    padding: f64,
    isovalue: f32,
) -> Result<OrbitalMeshResult, String> {
    let config = crate::hf::HfConfig::default();
    let hf = crate::hf::api::solve_hf3c(elements, positions, &config)?;
    let eht_result = eht::solve_eht(elements, positions, None)?;
    let basis = eht::basis::build_basis(elements, positions);
    let grid = eht::evaluate_orbital_on_grid(
        &basis,
        &eht_result.coefficients,
        mo_index,
        positions,
        spacing,
        padding,
    )?;
    let mesh = eht::marching_cubes(&grid, isovalue);

    // Count electrons for HOMO index
    let n_electrons: usize = elements.iter().map(|&z| z as usize).sum();
    let homo_idx = if n_electrons > 0 {
        n_electrons / 2 - 1
    } else {
        0
    };

    let gap = if hf.orbital_energies.len() > homo_idx + 1 {
        hf.orbital_energies[homo_idx + 1] - hf.orbital_energies[homo_idx]
    } else {
        0.0
    };

    Ok(OrbitalMeshResult {
        mesh,
        grid,
        method: MeshMethod::Hf3c,
        mo_index,
        homo_index: homo_idx,
        orbital_energies: hf.orbital_energies,
        gap,
    })
}

/// Compute an orbital isosurface mesh for the specified method.
///
/// - `elements`: atomic numbers
/// - `positions`: Cartesian coordinates in Å
/// - `method`: which electronic-structure method to use
/// - `mo_index`: which molecular orbital to visualize
/// - `spacing`: grid spacing in Å (default 0.2)
/// - `padding`: padding around molecule in Å (default 3.0)
/// - `isovalue`: isosurface threshold (default 0.02)
///
/// # Errors
///
/// Returns `Err` if the geometry is invalid, if `spacing` is not a finite
/// positive number, or if the selected method fails (unsupported element,
/// out-of-range orbital index, or an unusable grid).
pub fn compute_orbital_mesh(
    elements: &[u8],
    positions: &[[f64; 3]],
    method: MeshMethod,
    mo_index: usize,
    spacing: f64,
    padding: f64,
    isovalue: f32,
) -> Result<OrbitalMeshResult, String> {
    crate::validation::validate_geometry(elements, positions)?;
    if !spacing.is_finite() || spacing <= 0.0 {
        return Err(format!(
            "spacing must be a finite positive number (got {})",
            spacing
        ));
    }
    if !padding.is_finite() || padding < 0.0 {
        return Err(format!(
            "padding must be a finite non-negative number (got {padding})"
        ));
    }
    if !isovalue.is_finite() {
        return Err(format!("isovalue must be finite (got {isovalue})"));
    }
    match method {
        MeshMethod::Eht => {
            compute_eht_mesh(elements, positions, mo_index, spacing, padding, isovalue)
        }
        MeshMethod::Pm3 => {
            compute_pm3_mesh(elements, positions, mo_index, spacing, padding, isovalue)
        }
        MeshMethod::Xtb => {
            compute_xtb_mesh(elements, positions, mo_index, spacing, padding, isovalue)
        }
        MeshMethod::Hf3c => {
            compute_hf3c_mesh(elements, positions, mo_index, spacing, padding, isovalue)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn water_positions() -> (Vec<u8>, Vec<[f64; 3]>) {
        (
            vec![8, 1, 1],
            vec![[0.0, 0.0, 0.0], [0.0, 0.757, 0.587], [0.0, -0.757, 0.587]],
        )
    }

    #[test]
    fn test_eht_mesh_water() {
        let (elements, positions) = water_positions();
        let eht = crate::eht::solve_eht(&elements, &positions, None).unwrap();
        let result = compute_orbital_mesh(
            &elements,
            &positions,
            MeshMethod::Eht,
            eht.homo_index,
            0.2,
            3.0,
            0.02,
        );
        assert!(result.is_ok());
        let r = result.unwrap();
        assert!(r.grid.num_points() > 0);
        assert_eq!(r.method, MeshMethod::Eht);
        assert_eq!(r.mo_index, eht.homo_index);
        assert!(r.gap.is_finite());
        assert!(r.mesh.num_triangles > 0);
        assert_eq!(r.mesh.vertices.len() % 3, 0);
        assert_eq!(r.mesh.normals.len(), r.mesh.vertices.len());
        assert!(r.mesh.vertices.iter().all(|v| v.is_finite()));
        eprintln!(
            "EHT HOMO mesh: {} triangles, grid {:?}, gap {:.3} eV",
            r.mesh.num_triangles, r.grid.dims, r.gap
        );
    }

    #[test]
    fn test_pm3_mesh_water() {
        let (elements, positions) = water_positions();
        let result =
            compute_orbital_mesh(&elements, &positions, MeshMethod::Pm3, 0, 0.4, 3.0, 0.02);
        assert!(result.is_ok());
        let r = result.unwrap();
        assert!(r.grid.num_points() > 0);
        assert_eq!(r.method, MeshMethod::Pm3);
    }

    #[test]
    fn test_xtb_mesh_water() {
        let (elements, positions) = water_positions();
        let result =
            compute_orbital_mesh(&elements, &positions, MeshMethod::Xtb, 0, 0.4, 3.0, 0.02);
        assert!(result.is_ok());
        let r = result.unwrap();
        assert!(r.grid.num_points() > 0);
        assert_eq!(r.method, MeshMethod::Xtb);
    }

    #[test]
    fn test_hf3c_mesh_water() {
        let (elements, positions) = water_positions();
        let result =
            compute_orbital_mesh(&elements, &positions, MeshMethod::Hf3c, 0, 0.4, 3.0, 0.02);
        assert!(result.is_ok());
        let r = result.unwrap();
        assert!(r.grid.num_points() > 0);
        assert_eq!(r.method, MeshMethod::Hf3c);
    }

    #[test]
    fn test_orbital_mesh_rejects_invalid_padding_and_isovalue() {
        let (elements, positions) = water_positions();
        for padding in [-1.0, f64::NAN, f64::INFINITY] {
            assert!(
                compute_orbital_mesh(
                    &elements,
                    &positions,
                    MeshMethod::Eht,
                    0,
                    0.4,
                    padding,
                    0.02
                )
                .is_err(),
                "padding={padding}"
            );
        }
        for isovalue in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(
                compute_orbital_mesh(
                    &elements,
                    &positions,
                    MeshMethod::Eht,
                    0,
                    0.4,
                    3.0,
                    isovalue as f32
                )
                .is_err(),
                "isovalue={isovalue}"
            );
        }
    }
}
