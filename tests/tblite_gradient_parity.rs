//! Parity of the analytic GFN1/GFN2 gradients against tblite 0.8.0.
//!
//! Fixtures were generated with `tblite.ase.TBLite` (see
//! `tests/fixtures/tblite_gradients.json`); the stored values are gradients
//! `dE/dR` in eV/Å, i.e. the negative of tblite's forces.

use sci_form::xtb::gfn1::compute_gfn1_gradient;
use sci_form::xtb::gfn2::compute_gfn2_gradient_fixed_density;
use serde::Deserialize;

#[derive(Deserialize)]
struct Fixture {
    cases: Vec<Case>,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    method: String,
    elements: Vec<u8>,
    positions: Vec<[f64; 3]>,
    energy_ev: f64,
    gradient_ev_per_angstrom: Vec<[f64; 3]>,
}

#[test]
fn gradients_match_tblite_fixtures() {
    let fixture: Fixture =
        serde_json::from_str(include_str!("fixtures/tblite_gradients.json")).unwrap();
    let mut worst = 0.0f64;
    for case in &fixture.cases {
        let result = match case.method.as_str() {
            "gfn1" => compute_gfn1_gradient(&case.elements, &case.positions).unwrap(),
            "gfn2" => compute_gfn2_gradient_fixed_density(&case.elements, &case.positions).unwrap(),
            other => panic!("unknown method {other}"),
        };
        let energy_error = (result.energy - case.energy_ev).abs();
        let gradient_error = result
            .gradients
            .iter()
            .flatten()
            .zip(case.gradient_ev_per_angstrom.iter().flatten())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0f64, f64::max);
        eprintln!(
            "{} {} energy {energy_error:.3e} gradient {gradient_error:.3e}",
            case.name, case.method
        );
        assert!(
            energy_error < 5e-5,
            "{} {} energy {energy_error:.3e}",
            case.name,
            case.method
        );
        worst = worst.max(gradient_error);
    }
    eprintln!("worst tblite gradient error {worst:.3e} eV/Å");
    assert!(worst < 1e-3, "worst tblite gradient error {worst:.3e}");
}
