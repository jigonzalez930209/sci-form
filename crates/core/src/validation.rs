//! Shared input validation for geometry-carrying public entry points.
//!
//! A single `NaN` or `±Inf` coordinate is enough to break a whole family of
//! solvers: sorting eigenvalues with `partial_cmp().unwrap()` panics,
//! matrix inversions silently produce `NaN`, and the resulting "energies"
//! look plausible but are wrong.  Every public entry point that accepts
//! Cartesian coordinates therefore validates them *before* doing any work.
//!
//! The helpers below are intentionally small and dependency-free so that they
//! can be used from every layer (SCF, xTB, PM3, EHT, DFT, spectroscopy, …).
//!
//! The same idea applies to the *parameters* that reach a kernel: a partial
//! charge vector of the wrong length, or a dielectric constant of zero, used
//! to abort the process or to produce a `NaN` energy. The charge, dielectric
//! and probe-radius validators live here for the same reason.
//!
//! Error-message style (kept consistent across the crate):
//!
//! * what failed,
//! * the offending value,
//! * what was expected.

/// Validate a molecular geometry given as one `[x, y, z]` triple per atom.
///
/// Checks, in order:
///
/// 1. the number of positions matches the number of elements,
/// 2. the system is not empty,
/// 3. every coordinate is finite (no `NaN`, no `±Inf`).
///
/// `elements` and `positions` may describe the same system in different
/// units (Ångström, bohr, fractional) — only the *shape* and the finiteness
/// of the coordinates are checked here.
pub fn validate_geometry(elements: &[u8], positions: &[[f64; 3]]) -> Result<(), String> {
    let n_atoms = elements.len();
    if positions.len() != n_atoms {
        return Err(format!(
            "positions has {} entries but {} atoms require {} ({} atoms x 3 coordinates)",
            positions.len(),
            n_atoms,
            n_atoms,
            n_atoms
        ));
    }
    if n_atoms == 0 {
        return Err("empty geometry: 0 atoms (at least one atom is required)".to_string());
    }
    validate_coords_finite(positions)
}

/// Validate atomic numbers for geometry-only methods that do not run EHT/SCF.
///
/// `0` and values above `118` are not elements. The SASA and non-polar
/// solvation entry points otherwise fall back to a generic vdW radius and
/// return a plausible area for a dummy/unknown species.
pub fn validate_atomic_numbers(elements: &[u8]) -> Result<(), String> {
    if let Some(value) = elements.iter().find(|value| **value == 0 || **value > 118) {
        return Err(format!("invalid atomic number Z={value}; expected 1..=118"));
    }
    Ok(())
}

/// Validate a flat coordinate array (`[x0, y0, z0, x1, …]`) against the atom
/// count.
///
/// Mirrors [`validate_geometry`] but for the flat layout used by the
/// top-level `compute_*` helpers in `crate::lib`.
pub fn validate_flat_geometry(elements: &[u8], coords: &[f64]) -> Result<(), String> {
    let n_atoms = elements.len();
    let expected = n_atoms * 3;
    if coords.len() != expected {
        return Err(format!(
            "coords has {} values but {} atoms require {} ({} atoms x 3 coordinates)",
            coords.len(),
            n_atoms,
            expected,
            n_atoms
        ));
    }
    if n_atoms == 0 {
        return Err("empty geometry: 0 atoms (at least one atom is required)".to_string());
    }
    for (i, &v) in coords.iter().enumerate() {
        if !v.is_finite() {
            let atom = i / 3;
            let axis = ["x", "y", "z"][i % 3];
            return Err(format!(
                "atom {} has a non-finite {}-coordinate ({}) (NaN and Inf are not valid Cartesian coordinates)",
                atom, axis, v
            ));
        }
    }
    Ok(())
}

/// Validate a partial-charge vector against the atom count.
///
/// Checks, in order:
///
/// 1. one charge per atom,
/// 2. every charge is finite (no `NaN`, no `±Inf`).
///
/// A short charge vector used to index past its end inside the GB and ALPB
/// kernels and abort the process; a long one silently ignored the extra
/// values.
pub fn validate_charges(n_atoms: usize, charges: &[f64]) -> Result<(), String> {
    if charges.len() != n_atoms {
        return Err(format!(
            "charges has {} values but {} atoms require {} (one partial charge per atom)",
            charges.len(),
            n_atoms,
            n_atoms
        ));
    }
    for (atom, &q) in charges.iter().enumerate() {
        if !q.is_finite() {
            return Err(format!(
                "atom {} has a non-finite partial charge ({}) (NaN and Inf are not valid charges)",
                atom, q
            ));
        }
    }
    Ok(())
}

/// Validate a dielectric constant.
///
/// The Generalized Born and ALPB prefactors contain `1/ε`. With `ε = 0` the
/// kernel returned `NaN` energies instead of an error, and with `ε < 1` it
/// returned a finite but sign-flipped number. The model is only defined for
/// `ε >= 1` (1.0 = vacuum), which is the range of every solvent and of the
/// solute-in-vacuum limit.
pub fn validate_dielectric(name: &str, value: f64) -> Result<(), String> {
    if !value.is_finite() {
        return Err(format!(
            "{name} must be a finite dielectric constant (got {value})"
        ));
    }
    if value < 1.0 {
        return Err(format!("{name} must be >= 1.0 (1.0 = vacuum); got {value}"));
    }
    Ok(())
}

/// Validate a solvent probe radius in Å.
///
/// A probe radius of 0 Å is legal — it yields the plain van der Waals
/// surface — but negative or non-finite radii are not.
pub fn validate_probe_radius(value: f64) -> Result<(), String> {
    if !value.is_finite() {
        return Err(format!("probe_radius must be finite (got {value})"));
    }
    if value < 0.0 {
        return Err(format!("probe_radius must be >= 0.0 Å (got {value})"));
    }
    Ok(())
}

/// Smallest separation accepted between two atoms by
/// [`validate_molecular_geometry`], in the unit of the coordinates.
///
/// The shortest chemical bond (H–H) is 0.74 Å, so 0.001 of either Å or bohr
/// is always an input error.
pub const MIN_ATOM_SEPARATION: f64 = 1e-3;

/// Largest coordinate magnitude accepted by [`validate_molecular_geometry`].
///
/// Beyond it the squared distances lose all precision and finally overflow.
pub const MAX_COORDINATE_MAGNITUDE: f64 = 1e6;

/// Validate a molecular geometry for a method that evaluates interatomic
/// integrals or Coulomb terms.
///
/// On top of [`validate_geometry`] it rejects atomic numbers outside
/// `1..=118`, coordinates beyond [`MAX_COORDINATE_MAGNITUDE`] and atoms closer
/// than [`MIN_ATOM_SEPARATION`]. Those inputs are finite, but the `1/r` terms
/// and the overlap matrix are singular for them and the solvers returned `NaN`
/// energies without an error.
pub fn validate_molecular_geometry(elements: &[u8], positions: &[[f64; 3]]) -> Result<(), String> {
    validate_geometry(elements, positions)?;
    validate_atomic_numbers(elements)?;
    for (atom, p) in positions.iter().enumerate() {
        if let Some(v) = p.iter().find(|v| v.abs() > MAX_COORDINATE_MAGNITUDE) {
            return Err(format!(
                "atom {atom} has a coordinate of {v:e}; the magnitude must be <= {MAX_COORDINATE_MAGNITUDE:e}"
            ));
        }
    }
    // Sweep along x: only atoms within the threshold in x can coincide, so
    // the check stays O(n log n) for ordinary molecules.
    let mut order: Vec<usize> = (0..positions.len()).collect();
    order.sort_by(|&i, &j| positions[i][0].total_cmp(&positions[j][0]));
    for (rank, &i) in order.iter().enumerate() {
        for &j in &order[rank + 1..] {
            if positions[j][0] - positions[i][0] >= MIN_ATOM_SEPARATION {
                break;
            }
            let r = (0..3)
                .map(|k| (positions[i][k] - positions[j][k]).powi(2))
                .sum::<f64>()
                .sqrt();
            if r < MIN_ATOM_SEPARATION {
                return Err(format!(
                    "atoms {} and {} coincide (separation {r:.1e}); every atom needs its own position",
                    i.min(j),
                    i.max(j)
                ));
            }
        }
    }
    Ok(())
}

/// Validate that every component of every coordinate triple is finite.
pub fn validate_coords_finite(positions: &[[f64; 3]]) -> Result<(), String> {
    for (atom, p) in positions.iter().enumerate() {
        for (axis, &v) in p.iter().enumerate() {
            if !v.is_finite() {
                let axis_name = ["x", "y", "z"][axis];
                return Err(format!(
                    "atom {} has a non-finite {}-coordinate ({}) (NaN and Inf are not valid Cartesian coordinates)",
                    atom, axis_name, v
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_validate_geometry_accepts_consistent_input() {
        assert!(validate_geometry(&[1, 8], &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]]).is_ok());
    }

    #[test]
    fn test_validate_geometry_rejects_length_mismatch() {
        let err = validate_geometry(&[1, 8], &[[0.0, 0.0, 0.0]]).unwrap_err();
        assert!(err.contains("positions has 1 entries"), "{}", err);
        assert!(err.contains("2 atoms require 2"), "{}", err);
    }

    #[test]
    fn test_validate_geometry_rejects_empty_system() {
        let err = validate_geometry(&[], &[]).unwrap_err();
        assert!(err.contains("empty geometry"), "{}", err);
    }

    #[test]
    fn test_validate_geometry_rejects_nan() {
        let err = validate_geometry(&[1, 8], &[[0.0, 0.0, 0.0], [f64::NAN, 0.0, 0.0]]).unwrap_err();
        assert!(err.contains("non-finite"), "{}", err);
        assert!(err.contains("atom 1"), "{}", err);
    }

    #[test]
    fn test_validate_geometry_rejects_inf() {
        let err =
            validate_geometry(&[1, 8], &[[0.0, 0.0, 0.0], [0.0, f64::INFINITY, 0.0]]).unwrap_err();
        assert!(err.contains("non-finite"), "{}", err);
        assert!(err.contains("y-coordinate"), "{}", err);
    }

    #[test]
    fn molecular_geometry_rejects_singular_input() {
        let ok = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]];
        assert!(validate_molecular_geometry(&[1, 1], &ok).is_ok());
        // Same x and y, as in every planar or linear molecule.
        assert!(validate_molecular_geometry(
            &[8, 1, 1],
            &[[0.0; 3], [0.0, 0.9, 0.0], [0.0, -0.9, 0.0]]
        )
        .is_ok());

        let err =
            validate_molecular_geometry(&[8, 1, 1], &[[1.0; 3], [0.0; 3], [1.0; 3]]).unwrap_err();
        assert!(err.contains("atoms 0 and 2 coincide"), "{err}");
        let err = validate_molecular_geometry(&[1, 1], &[[0.0; 3], [1e200, 0.0, 0.0]]).unwrap_err();
        assert!(err.contains("magnitude"), "{err}");
        let err = validate_molecular_geometry(&[0, 1], &ok).unwrap_err();
        assert!(err.contains("Z=0"), "{err}");
    }

    #[test]
    fn test_validate_flat_geometry_message_matches_documented_style() {
        let err = validate_flat_geometry(&[1, 1, 1], &[0.0; 8]).unwrap_err();
        assert_eq!(
            err,
            "coords has 8 values but 3 atoms require 9 (3 atoms x 3 coordinates)"
        );
    }

    #[test]
    fn test_validate_flat_geometry_rejects_nan() {
        let err =
            validate_flat_geometry(&[1, 1], &[0.0, f64::NAN, 0.0, 0.0, 0.0, 0.0]).unwrap_err();
        assert!(err.contains("atom 0"), "{}", err);
        assert!(err.contains("y-coordinate"), "{}", err);
    }
}
