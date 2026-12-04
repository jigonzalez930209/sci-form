//! Zero-cost coordinate abstractions and unified molecular geometry container.
//!
//! This module has zero dependencies on force-field or quantum-chemistry
//! subsystems so it can move directly into `sci-form-core` in `v3.0`.

use std::borrow::Cow;

use crate::error::SciFormError;
use crate::ConformerResult;

/// Borrowed view over molecular Cartesian coordinates in Ångström (Å).
///
/// Accepts both flat `[x0, y0, z0, ...]` slices and per-atom `[[x, y, z]]`
/// slices so callers never have to manually reshape coordinates between
/// force-field and quantum-chemistry entry points.
#[derive(Debug, Clone, Copy)]
pub enum CoordsRef<'a> {
    /// Flat coordinate slice `[x0, y0, z0, ...]` (length `3 * N`).
    Flat(&'a [f64]),
    /// Triple coordinate slice `[[x0, y0, z0], ...]` (length `N`).
    Triples(&'a [[f64; 3]]),
}

impl<'a> CoordsRef<'a> {
    /// Validate finiteness and length (`3 * N`) and return the atom count `N`.
    pub fn n_atoms(&self) -> Result<usize, SciFormError> {
        match self {
            CoordsRef::Flat(flat) => {
                if !flat.len().is_multiple_of(3) {
                    return Err(SciFormError::geometry(format!(
                        "coords has {} values; expected a multiple of 3 (one triple per atom)",
                        flat.len()
                    )));
                }
                if let Some((idx, &val)) = flat.iter().enumerate().find(|(_, v)| !v.is_finite()) {
                    return Err(SciFormError::geometry(format!(
                        "coordinate at flat index {idx} is non-finite ({val})"
                    )));
                }
                Ok(flat.len() / 3)
            }
            CoordsRef::Triples(triples) => {
                for (atom, xyz) in triples.iter().enumerate() {
                    if let Some(&val) = xyz.iter().find(|v| !v.is_finite()) {
                        return Err(SciFormError::geometry(format!(
                            "coordinate for atom {atom} is non-finite ({val})"
                        )));
                    }
                }
                Ok(triples.len())
            }
        }
    }

    /// Borrow or convert the coordinates into `[[f64; 3]]` triples (Å).
    pub fn as_triples(&self) -> Result<Cow<'a, [[f64; 3]]>, SciFormError> {
        self.n_atoms()?;
        match self {
            CoordsRef::Triples(triples) => Ok(Cow::Borrowed(triples)),
            CoordsRef::Flat(flat) => Ok(Cow::Owned(
                flat.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect(),
            )),
        }
    }

    /// Borrow or convert the coordinates into a flat `[f64]` slice (Å).
    pub fn as_flat(&self) -> Result<Cow<'a, [f64]>, SciFormError> {
        self.n_atoms()?;
        match self {
            CoordsRef::Flat(flat) => Ok(Cow::Borrowed(flat)),
            CoordsRef::Triples(triples) => Ok(Cow::Owned(
                triples.iter().flat_map(|c| [c[0], c[1], c[2]]).collect(),
            )),
        }
    }
}

/// Conversion trait for any flat or triple coordinate container.
pub trait IntoCoordsRef<'a> {
    /// Convert `self` into a borrowed [`CoordsRef`].
    fn into_coords_ref(self) -> CoordsRef<'a>;
}

impl<'a> IntoCoordsRef<'a> for CoordsRef<'a> {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        self
    }
}

impl<'a> IntoCoordsRef<'a> for &'a [f64] {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        CoordsRef::Flat(self)
    }
}

impl<'a> IntoCoordsRef<'a> for &'a Vec<f64> {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        CoordsRef::Flat(self.as_slice())
    }
}

impl<'a, const N: usize> IntoCoordsRef<'a> for &'a [f64; N] {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        CoordsRef::Flat(self.as_slice())
    }
}

impl<'a> IntoCoordsRef<'a> for &'a [[f64; 3]] {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        CoordsRef::Triples(self)
    }
}

impl<'a> IntoCoordsRef<'a> for &'a Vec<[f64; 3]> {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        CoordsRef::Triples(self.as_slice())
    }
}

impl<'a, const N: usize> IntoCoordsRef<'a> for &'a [[f64; 3]; N] {
    fn into_coords_ref(self) -> CoordsRef<'a> {
        CoordsRef::Triples(self.as_slice())
    }
}

/// Owned molecular geometry pairing atomic numbers with 3D coordinates in Å.
#[derive(Debug, Clone, PartialEq)]
pub struct Geometry {
    /// Atomic numbers (`u8`), length `N`.
    pub elements: Vec<u8>,
    /// Cartesian coordinates (`[x, y, z]` in Å), length `N`.
    pub coords: Vec<[f64; 3]>,
}

impl Geometry {
    /// Construct a validated [`Geometry`] from atomic numbers and a flat `[f64]` slice (Å).
    pub fn from_flat(elements: &[u8], flat_coords: &[f64]) -> Result<Self, SciFormError> {
        let triples = CoordsRef::Flat(flat_coords).as_triples()?;
        if elements.len() != triples.len() {
            return Err(SciFormError::validation(format!(
                "element count {} does not match atom count {}",
                elements.len(),
                triples.len()
            )));
        }
        Ok(Self {
            elements: elements.to_vec(),
            coords: triples.into_owned(),
        })
    }

    /// Construct a validated [`Geometry`] from atomic numbers and `[[f64; 3]]` triples (Å).
    pub fn from_triples(elements: &[u8], triples: &[[f64; 3]]) -> Result<Self, SciFormError> {
        let n = CoordsRef::Triples(triples).n_atoms()?;
        if elements.len() != n {
            return Err(SciFormError::validation(format!(
                "element count {} does not match atom count {n}",
                elements.len()
            )));
        }
        Ok(Self {
            elements: elements.to_vec(),
            coords: triples.to_vec(),
        })
    }

    /// Construct a [`Geometry`] from a [`ConformerResult`].
    pub fn from_conformer(conformer: &ConformerResult) -> Result<Self, SciFormError> {
        if let Some(ref err) = conformer.error {
            return Err(SciFormError::geometry(err.clone()));
        }
        Self::from_flat(&conformer.elements, &conformer.coords)
    }

    /// Number of atoms in the geometry.
    pub fn n_atoms(&self) -> usize {
        self.elements.len()
    }

    /// Return coordinates as `[[f64; 3]]` triples (Å).
    pub fn as_triples(&self) -> &[[f64; 3]] {
        &self.coords
    }

    /// Return coordinates as a flat `Vec<f64>` (Å).
    pub fn as_flat(&self) -> Vec<f64> {
        self.coords
            .iter()
            .flat_map(|c| [c[0], c[1], c[2]])
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coords_ref_conversions_match_and_validate() {
        let flat = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
        let triples = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];

        let c_flat = (&flat[..]).into_coords_ref();
        let c_triples = (&triples[..]).into_coords_ref();

        assert_eq!(c_flat.n_atoms().unwrap(), 2);
        assert_eq!(c_triples.n_atoms().unwrap(), 2);
        assert_eq!(c_flat.as_triples().unwrap().as_ref(), &triples);
        assert_eq!(c_triples.as_flat().unwrap().as_ref(), &flat);

        assert!(CoordsRef::Flat(&[0.0, 1.0]).n_atoms().is_err());
        assert!(CoordsRef::Flat(&[0.0, f64::NAN, 0.0]).n_atoms().is_err());
        assert!(CoordsRef::Triples(&[[0.0, f64::INFINITY, 0.0]])
            .n_atoms()
            .is_err());
    }

    #[test]
    fn geometry_constructors_validate_lengths() {
        let g1 = Geometry::from_flat(&[1, 1], &[0.0, 0.0, 0.0, 0.74, 0.0, 0.0]).unwrap();
        let g2 = Geometry::from_triples(&[1, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]]).unwrap();
        assert_eq!(g1, g2);
        assert_eq!(g1.n_atoms(), 2);
        assert!(Geometry::from_flat(&[1], &[0.0, 0.0, 0.0, 0.74, 0.0, 0.0]).is_err());
    }
}
