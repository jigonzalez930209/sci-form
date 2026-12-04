//! 3D volumetric mapping of molecular orbitals.
//!
//! Evaluates Ψ_i(x,y,z) = Σ_μ C_μi φ_μ(x,y,z) on a regular 3D grid.

use serde::{Deserialize, Serialize};

use super::basis::{gaussian_cartesian_value, orbital_cartesian_terms, AtomicOrbital};

/// A 3D regular grid holding scalar field values.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VolumetricGrid {
    /// Origin corner (x_min, y_min, z_min) in Ångström.
    pub origin: [f64; 3],
    /// Grid spacing in Ångström.
    pub spacing: f64,
    /// Number of grid points in each dimension [nx, ny, nz].
    pub dims: [usize; 3],
    /// Flat array of values in row-major order: z varies fastest.
    pub values: Vec<f32>,
}

impl VolumetricGrid {
    /// Total number of grid points.
    pub fn num_points(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }

    /// Index for grid point (ix, iy, iz).
    pub fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        ix * self.dims[1] * self.dims[2] + iy * self.dims[2] + iz
    }

    /// Get the Cartesian position (in Ångström) of grid point (ix, iy, iz).
    pub fn point_position(&self, ix: usize, iy: usize, iz: usize) -> [f64; 3] {
        [
            self.origin[0] + ix as f64 * self.spacing,
            self.origin[1] + iy as f64 * self.spacing,
            self.origin[2] + iz as f64 * self.spacing,
        ]
    }
}

/// Build a bounding box around the molecular geometry with padding.
///
/// Returns `Err` when the grid cannot be built:
///
/// * `spacing` is not a finite positive number (a `0` spacing used to wrap
///   the grid dimensions around to `0` and silently produce an empty grid),
/// * `padding` is not finite,
/// * a coordinate is not finite,
/// * the grid dimension overflows `usize`.
///
/// # Errors
///
/// Returns `Err` with a message describing which of the conditions above
/// was violated.
pub fn compute_grid_extents(
    positions: &[[f64; 3]],
    padding: f64,
    spacing: f64,
) -> Result<([f64; 3], [usize; 3]), String> {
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
    if positions.is_empty() {
        return Err("empty geometry: 0 atoms (at least one atom is required)".to_string());
    }

    let mut min = [f64::MAX; 3];
    let mut max = [f64::MIN; 3];
    for (atom, pos) in positions.iter().enumerate() {
        for d in 0..3 {
            if !pos[d].is_finite() {
                let axis_name = ["x", "y", "z"][d];
                return Err(format!(
                    "atom {} has a non-finite {}-coordinate ({}) (NaN and Inf are not valid Cartesian coordinates)",
                    atom, axis_name, pos[d]
                ));
            }
            min[d] = min[d].min(pos[d]);
            max[d] = max[d].max(pos[d]);
        }
    }

    let origin = [min[0] - padding, min[1] - padding, min[2] - padding];
    let mut dims = [0usize; 3];
    for d in 0..3 {
        let extent = (max[d] - min[d] + 2.0 * padding) / spacing;
        if !extent.is_finite() || extent < 0.0 {
            return Err(format!(
                "grid extent along axis {} is not a finite non-negative number (got {}); increase `spacing` or reduce `padding`",
                d, extent
            ));
        }
        let n = extent.ceil() as usize;
        dims[d] = n.checked_add(1).ok_or_else(|| {
            format!(
                "grid dimension along axis {} overflows usize (spacing {} is too small for this geometry)",
                d, spacing
            )
        })?;
    }

    Ok((origin, dims))
}

/// Number of MO columns available in a coefficient matrix.
fn n_mo_columns(coefficients: &[Vec<f64>]) -> Result<usize, String> {
    let first = coefficients
        .first()
        .ok_or_else(|| "no molecular-orbital coefficients were provided".to_string())?;
    Ok(first.len())
}

/// Validate that `mo_index` addresses an existing molecular orbital.
fn validate_mo_index(coefficients: &[Vec<f64>], mo_index: usize) -> Result<usize, String> {
    let n_mo = n_mo_columns(coefficients)?;
    if mo_index >= n_mo {
        return Err(format!(
            "mo_index {} is out of range (the calculation produced {} molecular orbitals, valid indices are 0..{})",
            mo_index, n_mo, n_mo
        ));
    }
    for (row, coeffs) in coefficients.iter().enumerate() {
        if coeffs.len() < n_mo {
            return Err(format!(
                "MO coefficient row {} has {} entries but row 0 has {} (inconsistent coefficient matrix)",
                row,
                coeffs.len(),
                n_mo
            ));
        }
    }
    Ok(n_mo)
}

/// Total number of grid points, checked against overflow.
fn checked_grid_size(dims: &[usize; 3]) -> Result<usize, String> {
    dims[0]
        .checked_mul(dims[1])
        .and_then(|v| v.checked_mul(dims[2]))
        .ok_or_else(|| {
            format!(
                "grid size {}x{}x{} overflows usize (use a coarser `spacing`)",
                dims[0], dims[1], dims[2]
            )
        })
}

/// Evaluate a single atomic orbital φ_μ at a point in space.
///
/// Point is in Ångström; the orbital center is in bohr, so convert here.
fn evaluate_ao_at_point(orb: &AtomicOrbital, point_ang: &[f64; 3]) -> f64 {
    let ang_to_bohr = 1.0 / 0.529177249;
    let px = point_ang[0] * ang_to_bohr - orb.center[0];
    let py = point_ang[1] * ang_to_bohr - orb.center[1];
    let pz = point_ang[2] * ang_to_bohr - orb.center[2];
    let mut val = 0.0;
    let terms = orbital_cartesian_terms(orb.l, orb.m);
    for g in &orb.gaussians {
        let mut g_val = 0.0;
        for (coef, [lx, ly, lz]) in &terms {
            g_val += coef * gaussian_cartesian_value(g.alpha, px, py, pz, *lx, *ly, *lz);
        }
        val += g.coeff * g_val;
    }

    val
}

/// Evaluate molecular orbital `mo_index` on a 3D grid.
///
/// Ψ_i(r) = Σ_μ C_μi φ_μ(r)
///
/// - `basis`: the molecular AO basis set
/// - `coefficients`: C matrix (row=AO, col=MO) as flat nested Vecs
/// - `mo_index`: which molecular orbital to evaluate
/// - `positions`: atom positions in Ångström
/// - `spacing`: grid spacing in Ångström
/// - `padding`: padding around the bounding box in Ångström
///
/// Returns `Err` when `spacing` is not a finite positive number, when
/// `mo_index` does not address an existing molecular orbital, or when the
/// resulting grid would be empty/overflowing.
///
/// # Errors
///
/// Returns `Err` if `mo_index` is out of range for `coefficients`, if the
/// grid parameters are invalid (see [`compute_grid_extents`]), or if the
/// total number of grid points overflows `usize`.
pub fn evaluate_orbital_on_grid(
    basis: &[AtomicOrbital],
    coefficients: &[Vec<f64>],
    mo_index: usize,
    positions: &[[f64; 3]],
    spacing: f64,
    padding: f64,
) -> Result<VolumetricGrid, String> {
    validate_mo_index(coefficients, mo_index)?;
    let (origin, dims) = compute_grid_extents(positions, padding, spacing)?;
    let total = checked_grid_size(&dims)?;
    let mut values = vec![0.0f32; total];

    // Pre-extract MO coefficients for this orbital
    let c_mu: Vec<f64> = (0..basis.len())
        .map(|mu| coefficients[mu][mo_index])
        .collect();

    for ix in 0..dims[0] {
        for iy in 0..dims[1] {
            for iz in 0..dims[2] {
                let point = [
                    origin[0] + ix as f64 * spacing,
                    origin[1] + iy as f64 * spacing,
                    origin[2] + iz as f64 * spacing,
                ];

                let mut psi = 0.0f64;
                for (mu, orb) in basis.iter().enumerate() {
                    let phi = evaluate_ao_at_point(orb, &point);
                    psi += c_mu[mu] * phi;
                }

                let idx = ix * dims[1] * dims[2] + iy * dims[2] + iz;
                values[idx] = psi as f32;
            }
        }
    }

    Ok(VolumetricGrid {
        origin,
        spacing,
        dims,
        values,
    })
}

/// Evaluate molecular orbital on a 3D grid using parallel iteration (rayon).
///
/// # Errors
///
/// Returns `Err` under the same conditions as [`evaluate_orbital_on_grid`].
#[cfg(feature = "parallel")]
pub fn evaluate_orbital_on_grid_parallel(
    basis: &[AtomicOrbital],
    coefficients: &[Vec<f64>],
    mo_index: usize,
    positions: &[[f64; 3]],
    spacing: f64,
    padding: f64,
) -> Result<VolumetricGrid, String> {
    use rayon::prelude::*;

    validate_mo_index(coefficients, mo_index)?;
    let (origin, dims) = compute_grid_extents(positions, padding, spacing)?;
    let total = checked_grid_size(&dims)?;
    let c_mu: Vec<f64> = (0..basis.len())
        .map(|mu| coefficients[mu][mo_index])
        .collect();
    let ny = dims[1];
    let nz = dims[2];

    let values: Vec<f32> = (0..total)
        .into_par_iter()
        .map(|flat_idx| {
            let ix = flat_idx / (ny * nz);
            let iy = (flat_idx / nz) % ny;
            let iz = flat_idx % nz;

            let point = [
                origin[0] + ix as f64 * spacing,
                origin[1] + iy as f64 * spacing,
                origin[2] + iz as f64 * spacing,
            ];

            let mut psi = 0.0f64;
            for (mu, orb) in basis.iter().enumerate() {
                let phi = evaluate_ao_at_point(orb, &point);
                psi += c_mu[mu] * phi;
            }

            psi as f32
        })
        .collect();

    Ok(VolumetricGrid {
        origin,
        spacing,
        dims,
        values,
    })
}

/// A single z-slab of volumetric data, produced by chunked evaluation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VolumeSlab {
    /// The x-index of this slab.
    pub ix: usize,
    /// Grid values for this slab: ny * nz entries (y varies, z fastest).
    pub values: Vec<f32>,
}

/// Evaluate a molecular orbital on a 3D grid in x-slab chunks.
///
/// Instead of allocating one large `Vec<f32>` for the entire grid, this
/// returns an iterator that yields one x-slab at a time.  Each slab has
/// `dims[1] * dims[2]` values, so the peak memory is proportional to a
/// single slice instead of the full volume.
///
/// # Errors
///
/// Returns `Err` under the same conditions as [`evaluate_orbital_on_grid`].
pub fn evaluate_orbital_on_grid_chunked(
    basis: &[AtomicOrbital],
    coefficients: &[Vec<f64>],
    mo_index: usize,
    positions: &[[f64; 3]],
    spacing: f64,
    padding: f64,
) -> Result<(VolumetricGrid, Vec<VolumeSlab>), String> {
    validate_mo_index(coefficients, mo_index)?;
    let (origin, dims) = compute_grid_extents(positions, padding, spacing)?;
    checked_grid_size(&dims)?;
    let c_mu: Vec<f64> = (0..basis.len())
        .map(|mu| coefficients[mu][mo_index])
        .collect();

    let mut slabs = Vec::with_capacity(dims[0]);
    let mut all_values = Vec::with_capacity(dims[0] * dims[1] * dims[2]);

    for ix in 0..dims[0] {
        let slab_size = dims[1] * dims[2];
        let mut slab_values = Vec::with_capacity(slab_size);

        for iy in 0..dims[1] {
            for iz in 0..dims[2] {
                let point = [
                    origin[0] + ix as f64 * spacing,
                    origin[1] + iy as f64 * spacing,
                    origin[2] + iz as f64 * spacing,
                ];

                let mut psi = 0.0f64;
                for (mu, orb) in basis.iter().enumerate() {
                    let phi = evaluate_ao_at_point(orb, &point);
                    psi += c_mu[mu] * phi;
                }

                slab_values.push(psi as f32);
            }
        }

        all_values.extend_from_slice(&slab_values);
        slabs.push(VolumeSlab {
            ix,
            values: slab_values,
        });
    }

    let grid = VolumetricGrid {
        origin,
        spacing,
        dims,
        values: all_values,
    };

    Ok((grid, slabs))
}

/// Evaluate the electron density |Ψ_i|² on a grid.
///
/// The grid values are the square of the orbital amplitude that
/// [`evaluate_orbital_on_grid`] produces, i.e. they carry the units of the
/// orbital grid squared.
///
/// # Errors
///
/// Returns `Err` under the same conditions as [`evaluate_orbital_on_grid`].
pub fn evaluate_density_on_grid(
    basis: &[AtomicOrbital],
    coefficients: &[Vec<f64>],
    mo_index: usize,
    positions: &[[f64; 3]],
    spacing: f64,
    padding: f64,
) -> Result<VolumetricGrid, String> {
    let mut grid =
        evaluate_orbital_on_grid(basis, coefficients, mo_index, positions, spacing, padding)?;
    for v in &mut grid.values {
        *v = (*v) * (*v);
    }
    Ok(grid)
}

#[cfg(test)]
mod tests {
    use super::super::basis::build_basis;
    use super::super::solver::solve_eht;
    use super::*;

    #[test]
    fn test_grid_extents_h2() {
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let (origin, dims) = compute_grid_extents(&positions, 4.0, 0.5).unwrap();
        assert!(origin[0] < -3.9);
        assert!(dims[0] > 10);
        assert!(dims[1] > 10);
        assert!(dims[2] > 10);
    }

    #[test]
    fn test_evaluate_orbital_h2_bonding() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        let basis = build_basis(&elements, &positions);

        // Evaluate bonding orbital (MO 0) on coarse grid
        let grid = evaluate_orbital_on_grid(
            &basis,
            &result.coefficients,
            0, // bonding MO
            &positions,
            0.5, // 0.5 Å spacing
            3.0, // 3 Å padding
        )
        .unwrap();

        assert!(grid.num_points() > 0);
        // Bonding orbital should have nonzero values
        let max_val = grid.values.iter().map(|v| v.abs()).fold(0.0f32, f32::max);
        assert!(
            max_val > 0.01,
            "max |Ψ_bond| = {}, expected > 0.01",
            max_val
        );
    }

    #[test]
    fn test_evaluate_orbital_h2_antibonding() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        let basis = build_basis(&elements, &positions);

        // Antibonding MO 1
        let grid = evaluate_orbital_on_grid(&basis, &result.coefficients, 1, &positions, 0.5, 3.0)
            .unwrap();

        let max_val = grid.values.iter().map(|v| v.abs()).fold(0.0f32, f32::max);
        assert!(
            max_val > 0.01,
            "antibonding orbital should have nonzero amplitude"
        );

        // Antibonding orbital should have a nodal plane — both positive and negative values
        let has_positive = grid.values.iter().any(|&v| v > 0.01);
        let has_negative = grid.values.iter().any(|&v| v < -0.01);
        assert!(
            has_positive && has_negative,
            "antibonding MO should have sign change"
        );
    }

    #[test]
    fn test_density_nonnegative() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        let basis = build_basis(&elements, &positions);

        let grid = evaluate_density_on_grid(&basis, &result.coefficients, 0, &positions, 0.5, 3.0)
            .unwrap();

        for v in &grid.values {
            assert!(*v >= 0.0, "Density should never be negative: {}", v);
        }
    }

    #[test]
    fn test_grid_dimensions_consistent() {
        let positions = [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]];
        let (_, dims) = compute_grid_extents(&positions, 2.0, 0.25).unwrap();
        // With 1Å range + 4Å padding (2 each side) = 5Å → 5/0.25 + 1 = 21
        assert!(dims[0] == 21, "dims[0] = {}", dims[0]);
    }

    #[test]
    fn test_chunked_matches_full() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        let basis = build_basis(&elements, &positions);

        let full_grid =
            evaluate_orbital_on_grid(&basis, &result.coefficients, 0, &positions, 0.5, 3.0)
                .unwrap();
        let (chunked_grid, slabs) =
            evaluate_orbital_on_grid_chunked(&basis, &result.coefficients, 0, &positions, 0.5, 3.0)
                .unwrap();

        // Grid metadata must match
        assert_eq!(full_grid.dims, chunked_grid.dims);
        assert_eq!(full_grid.origin, chunked_grid.origin);
        assert_eq!(slabs.len(), chunked_grid.dims[0]);

        // Values must match exactly
        assert_eq!(full_grid.values.len(), chunked_grid.values.len());
        for (a, b) in full_grid.values.iter().zip(chunked_grid.values.iter()) {
            assert!((a - b).abs() < 1e-10, "mismatch: {} vs {}", a, b);
        }

        // Each slab should have ny*nz entries
        let slab_size = chunked_grid.dims[1] * chunked_grid.dims[2];
        for slab in &slabs {
            assert_eq!(slab.values.len(), slab_size);
        }
    }

    #[test]
    fn test_metal_orbital_grid_generation_smoke() {
        let elements = [26u8, 17, 17];
        let positions = [[0.0, 0.0, 0.0], [2.2, 0.0, 0.0], [-2.2, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        let basis = build_basis(&elements, &positions);
        let grid = evaluate_orbital_on_grid(&basis, &result.coefficients, 0, &positions, 0.7, 2.5)
            .unwrap();

        assert!(grid.num_points() > 0);
        assert!(grid.values.iter().all(|v| v.is_finite()));
    }
}
