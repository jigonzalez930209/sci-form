//! Boundary between `sci-form` and the `xtalforge` crystallography project.
//!
//! `sci-form` keeps a small, format-agnostic view of a periodic cell. Anything
//! that needs full space-group tables, symmetry operations or framework
//! assembly is delegated behind [`PeriodicBackend`], which `xtalforge-core`
//! (or an adapter) can implement without pulling crystallography into
//! `sci-form-core`.
//!
//! The trait intentionally uses only arrays and scalars so that the boundary
//! stays dependency-free and can be implemented by an external crate.

/// Minimal periodic-cell interface consumed by `sci-form`.
pub trait PeriodicBackend {
    /// Lattice vectors as rows in Å.
    fn lattice_vectors(&self) -> [[f64; 3]; 3];

    /// International Tables space-group number (`1..=230`), or `0` when the
    /// structure is not periodic.
    fn space_group_number(&self) -> u16;

    /// Convert fractional coordinates to Cartesian coordinates in Å.
    fn fractional_to_cartesian(&self, fractional: [f64; 3]) -> [f64; 3];

    /// Convert Cartesian coordinates in Å to fractional coordinates.
    fn cartesian_to_fractional(&self, cartesian: [f64; 3]) -> [f64; 3];

    /// Unit-cell volume in Å³.
    fn volume(&self) -> f64;
}

/// A dependency-free adapter for callers that only need lattice vectors and a
/// space-group number.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SimplePeriodicCell {
    /// Lattice vectors as rows in Å.
    pub lattice: [[f64; 3]; 3],
    /// Space-group number (`1..=230`).
    pub space_group: u16,
}

impl SimplePeriodicCell {
    /// Construct and validate a cell.
    pub fn new(lattice: [[f64; 3]; 3], space_group: u16) -> Result<Self, &'static str> {
        if !(1..=230).contains(&space_group) {
            return Err("space-group number must be in 1..=230");
        }
        if lattice.iter().flatten().any(|value| !value.is_finite()) {
            return Err("lattice vectors must be finite");
        }
        if determinant(lattice).abs() < 1e-12 {
            return Err("lattice vectors must have a non-zero volume");
        }
        Ok(Self {
            lattice,
            space_group,
        })
    }

    fn inverse(&self) -> Option<[[f64; 3]; 3]> {
        let [[a, b, c], [d, e, f], [g, h, i]] = self.lattice;
        let det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
        if det.abs() < 1e-12 {
            return None;
        }
        let inv_det = 1.0 / det;
        Some([
            [
                (e * i - f * h) * inv_det,
                (c * h - b * i) * inv_det,
                (b * f - c * e) * inv_det,
            ],
            [
                (f * g - d * i) * inv_det,
                (a * i - c * g) * inv_det,
                (c * d - a * f) * inv_det,
            ],
            [
                (d * h - e * g) * inv_det,
                (b * g - a * h) * inv_det,
                (a * e - b * d) * inv_det,
            ],
        ])
    }
}

impl PeriodicBackend for SimplePeriodicCell {
    fn lattice_vectors(&self) -> [[f64; 3]; 3] {
        self.lattice
    }

    fn space_group_number(&self) -> u16 {
        self.space_group
    }

    fn fractional_to_cartesian(&self, fractional: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = fractional;
        [
            self.lattice[0][0] * x + self.lattice[1][0] * y + self.lattice[2][0] * z,
            self.lattice[0][1] * x + self.lattice[1][1] * y + self.lattice[2][1] * z,
            self.lattice[0][2] * x + self.lattice[1][2] * y + self.lattice[2][2] * z,
        ]
    }

    fn cartesian_to_fractional(&self, cartesian: [f64; 3]) -> [f64; 3] {
        let Some(inverse) = self.inverse() else {
            return [0.0; 3];
        };
        // Rows are lattice vectors: cart = frac · L, so frac = cart · L⁻¹.
        std::array::from_fn(|k| (0..3).map(|i| cartesian[i] * inverse[i][k]).sum())
    }

    fn volume(&self) -> f64 {
        determinant(self.lattice).abs()
    }
}

fn determinant(m: [[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cartesian_and_fractional_round_trip() {
        let cell = SimplePeriodicCell::new([[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 6.0]], 1)
            .unwrap();
        assert_eq!(cell.volume(), 120.0);
        let frac = [0.25, 0.5, 0.75];
        let cart = cell.fractional_to_cartesian(frac);
        assert_eq!(cart, [1.0, 2.5, 4.5]);
        assert_eq!(cell.cartesian_to_fractional(cart), frac);
    }

    #[test]
    fn triclinic_cell_round_trips() {
        let cell = SimplePeriodicCell::new([[4.0, 0.0, 0.0], [1.5, 5.0, 0.0], [0.7, -1.1, 6.0]], 1)
            .unwrap();
        let frac = [0.25, 0.5, 0.75];
        let back = cell.cartesian_to_fractional(cell.fractional_to_cartesian(frac));
        for k in 0..3 {
            assert!((back[k] - frac[k]).abs() < 1e-12, "{back:?}");
        }
    }

    #[test]
    fn rejects_invalid_cells() {
        assert!(SimplePeriodicCell::new([[1.0; 3]; 3], 1).is_err());
        assert!(
            SimplePeriodicCell::new([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 231)
                .is_err()
        );
    }
}

#[cfg(feature = "xtalforge")]
impl PeriodicBackend for xtalforge_core::Lattice {
    fn lattice_vectors(&self) -> [[f64; 3]; 3] {
        self.matrix()
    }

    fn space_group_number(&self) -> u16 {
        // `Lattice` carries cell geometry only; the space group belongs to
        // `xtalforge_core::Structure`.  Zero means "not specified here".
        0
    }

    fn fractional_to_cartesian(&self, fractional: [f64; 3]) -> [f64; 3] {
        self.to_cart(fractional)
    }

    fn cartesian_to_fractional(&self, cartesian: [f64; 3]) -> [f64; 3] {
        self.to_frac(cartesian)
    }

    fn volume(&self) -> f64 {
        xtalforge_core::Lattice::volume(self)
    }
}

#[cfg(all(test, feature = "xtalforge"))]
mod xtalforge_tests {
    use super::*;

    #[test]
    fn published_lattice_adapter_round_trips() {
        let lattice = xtalforge_core::Lattice::cubic(4.2).unwrap();
        let frac = [0.25, 0.5, 0.75];
        let cart = lattice.to_cart(frac);
        let back = lattice.to_frac(cart);
        for k in 0..3 {
            assert!((back[k] - frac[k]).abs() < 1e-12);
        }
        assert!((PeriodicBackend::volume(&lattice) - 4.2_f64.powi(3)).abs() < 1e-10);
        assert_eq!(lattice.lattice_vectors(), lattice.matrix());
    }
}
