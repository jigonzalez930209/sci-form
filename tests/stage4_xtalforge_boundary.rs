//! The `xtalforge` boundary: a foreign periodic cell must satisfy the
//! dependency-free `PeriodicBackend` contract without importing crystallography.

use sci_form::materials::{CellParameters, UnitCell};
use sci_form::periodic_boundary::PeriodicBackend;

#[test]
fn unit_cell_implements_the_boundary_trait() {
    let parameters = CellParameters {
        a: 5.0,
        b: 6.0,
        c: 7.0,
        alpha: 90.0,
        beta: 90.0,
        gamma: 90.0,
    };
    let cell = UnitCell::from_parameters(&parameters);
    assert_eq!(cell.space_group_number(), 1);
    assert!((cell.volume() - 210.0).abs() < 1e-9);
    let fractional = [0.25, 0.5, 0.75];
    let cartesian = cell.fractional_to_cartesian(fractional);
    let round_trip = cell.cartesian_to_fractional(cartesian);
    for axis in 0..3 {
        assert!((round_trip[axis] - fractional[axis]).abs() < 1e-12);
    }
}
