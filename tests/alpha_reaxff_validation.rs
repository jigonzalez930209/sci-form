//! ReaxFF against LAMMPS `pair_style reaxff` (F78), plus the properties that
//! need no reference: exact gradient, invariance, smooth dissociation.
//!
//! The fixture is written by `scripts/validation/oracle_reaxff_lammps.py`.

use sci_form::forcefield::reaxff::eem::{default_eem_params, solve_eem};
use sci_form::forcefield::reaxff::{
    compute_reaxff_energy, compute_reaxff_energy_and_gradient, model::compute_bond_orders,
    ReaxffForceField,
};
use std::collections::BTreeMap;

#[derive(serde::Deserialize)]
struct Reference {
    name: String,
    elements: Vec<u8>,
    coords: Vec<f64>,
    energy: f64,
    terms: BTreeMap<String, f64>,
    charges: Vec<f64>,
    forces: Vec<f64>,
    bonds: Vec<(usize, usize, f64)>,
}

#[derive(serde::Deserialize)]
struct Fixture {
    systems: Vec<Reference>,
}

fn references() -> Vec<Reference> {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/validation/reaxff_lammps.json"
    );
    let text = std::fs::read_to_string(path).expect("reaxff_lammps.json");
    let fixture: Fixture = serde_json::from_str(&text).expect("parse reaxff fixture");
    fixture.systems
}

/// Largest deviation seen, and where.
#[derive(Default)]
struct Worst(f64, String);

impl Worst {
    fn see(&mut self, ours: f64, reference: f64, place: impl FnOnce() -> String) {
        let deviation = (ours - reference).abs();
        if deviation > self.0 || deviation.is_nan() {
            *self = Worst(deviation, format!("{}: {ours} vs {reference}", place()));
        }
    }
}

/// F78: every energy term, the charges and the bond orders match LAMMPS.
#[test]
fn f78_reaxff_matches_lammps() {
    let params = ReaxffForceField::cho();
    let systems = references();
    assert!(systems.len() >= 60, "only {} systems", systems.len());
    let mut terms: BTreeMap<&str, Worst> = BTreeMap::new();
    let (mut total, mut charge, mut order) = (Worst::default(), Worst::default(), Worst::default());
    for s in &systems {
        let e = compute_reaxff_energy(&s.coords, &s.elements, &params).unwrap();
        for (name, ours) in [
            ("eb", e.bond),
            ("ea", e.coordination),
            ("elp", e.lone_pair),
            ("ev", e.angle),
            ("epen", e.penalty),
            ("ecoa", e.coalition),
            ("ehb", e.hydrogen_bond),
            ("et", e.torsion),
            ("eco", e.conjugation),
            ("ew", e.van_der_waals),
            ("ep", e.coulomb),
            ("eqeq", e.polarization),
        ] {
            let worst = terms.entry(name).or_default();
            worst.see(ours, s.terms[name], || s.name.clone());
        }
        total.see(e.total(), s.energy, || s.name.clone());
        for (ours, reference) in e.charges.iter().zip(&s.charges) {
            charge.see(*ours, *reference, || s.name.clone());
        }
        let bonds = compute_bond_orders(&s.coords, &s.elements, &params).unwrap();
        for &(i, j, reference) in &s.bonds {
            let ours = bonds.bonds.iter().find(|b| (b.i, b.j) == (i, j));
            order.see(ours.map_or(0.0, |b| b.total), reference, || {
                format!("{} {i}-{j}", s.name)
            });
        }
    }
    for (name, worst) in &terms {
        eprintln!("F78 {name}: {:.2e} ({})", worst.0, worst.1);
    }
    eprintln!("F78 total {:.2e} ({})", total.0, total.1);
    eprintln!(
        "F78 charge {:.2e} ({}), order {:.2e} ({})",
        charge.0, charge.1, order.0, order.1
    );
    for (name, worst) in &terms {
        assert!(worst.0 <= 1e-5, "{name} {:.3e} ({})", worst.0, worst.1);
    }
    assert!(total.0 <= 1e-5, "total {:.3e} ({})", total.0, total.1);
    assert!(charge.0 <= 1e-9, "charge {:.3e} ({})", charge.0, charge.1);
    // LAMMPS prints bond orders with three decimals.
    assert!(order.0 <= 6e-4, "bond order {:.3e} ({})", order.0, order.1);
}

/// F78: forces. LAMMPS leaves out the response of the charges (its energy and
/// charge equations use slightly different constants), hence the tolerance.
#[test]
fn f78_reaxff_forces_match_lammps() {
    let params = ReaxffForceField::cho();
    let mut worst = Worst::default();
    for s in &references() {
        let (_, gradient) =
            compute_reaxff_energy_and_gradient(&s.coords, &s.elements, &params).unwrap();
        for (k, (g, f)) in gradient.iter().zip(&s.forces).enumerate() {
            worst.see(-g, *f, || format!("{} atom {}", s.name, k / 3));
        }
    }
    eprintln!("F78 force {:.2e} ({})", worst.0, worst.1);
    assert!(worst.0 <= 0.5, "force {:.3e} ({})", worst.0, worst.1);
}

/// The gradient is the derivative of the energy, charges included.
#[test]
fn reaxff_gradient_is_the_derivative_of_the_energy() {
    let params = ReaxffForceField::cho();
    let mut worst = Worst::default();
    for s in &references() {
        let (_, gradient) =
            compute_reaxff_energy_and_gradient(&s.coords, &s.elements, &params).unwrap();
        for k in 0..s.coords.len() {
            let energy = |step: f64| {
                let mut moved = s.coords.clone();
                moved[k] += step;
                compute_reaxff_energy(&moved, &s.elements, &params)
                    .unwrap()
                    .total()
            };
            let h = 1e-4;
            let numeric = (8.0 * (energy(h) - energy(-h)) - (energy(2.0 * h) - energy(-2.0 * h)))
                / (12.0 * h);
            worst.see(gradient[k], numeric, || {
                format!("{} coordinate {k}", s.name)
            });
        }
    }
    eprintln!("gradient {:.2e} ({})", worst.0, worst.1);
    assert!(worst.0 <= 1e-5, "gradient {:.3e} ({})", worst.0, worst.1);
}

/// Stretching one O–H bond of water only climbs, and ends at the energy of the
/// separated fragments: no barrier on the way.
#[test]
fn reaxff_water_dissociates_without_a_barrier() {
    let params = ReaxffForceField::cho();
    let angle = 104.5f64.to_radians();
    let energy = |r: f64| {
        let coords = [
            0.0,
            0.0,
            0.0,
            r,
            0.0,
            0.0,
            0.96 * angle.cos(),
            0.96 * angle.sin(),
            0.0,
        ];
        compute_reaxff_energy(&coords, &[8, 1, 1], &params)
            .unwrap()
            .total()
    };
    let curve: Vec<f64> = (0..=200).map(|k| energy(1.0 + 0.01 * k as f64)).collect();
    for pair in curve.windows(2) {
        assert!(pair[1] > pair[0] - 0.05, "drop {} -> {}", pair[0], pair[1]);
        assert!(pair[1] - pair[0] < 3.0, "jump {} -> {}", pair[0], pair[1]);
    }
    let depth = curve[200] - curve[0];
    assert!((100.0..125.0).contains(&depth), "O–H energy {depth}");
}

/// The energy is a property of the molecule, not of the atom numbering, and is
/// continuous where the coordination crosses the valence.
#[test]
fn reaxff_energy_is_independent_of_atom_order_and_continuous() {
    let params = ReaxffForceField::cho();
    let methane = |r: f64, carbon: usize| {
        let d = r / 3.0f64.sqrt();
        let mut elements = vec![1u8; 4];
        let mut coords = vec![[d, d, d], [d, -d, -d], [-d, d, -d], [-d, -d, d]];
        elements.insert(carbon, 6);
        coords.insert(carbon, [0.0; 3]);
        compute_reaxff_energy(&coords.concat(), &elements, &params)
            .unwrap()
            .total()
    };
    let reference = methane(1.09, 0);
    for carbon in 1..=4 {
        let energy = methane(1.09, carbon);
        assert!(
            (energy - reference).abs() < 1e-8,
            "C at {carbon}: {energy} vs {reference}"
        );
    }
    let mut previous = methane(0.95, 0);
    for step in 1..=5000 {
        let energy = methane(0.95 + 1e-4 * step as f64, 0);
        assert!(
            (energy - previous).abs() < 1.0,
            "energy step {previous} -> {energy} at {step}"
        );
        previous = energy;
    }
}

/// Translation and rotation leave no net force or torque.
#[test]
fn reaxff_gradient_has_no_net_force_or_torque() {
    let params = ReaxffForceField::cho();
    for s in &references() {
        let (_, g) = compute_reaxff_energy_and_gradient(&s.coords, &s.elements, &params).unwrap();
        for d in 0..3 {
            let (a, b) = ((d + 1) % 3, (d + 2) % 3);
            let force: f64 = g.iter().skip(d).step_by(3).sum();
            let torque: f64 = (0..s.elements.len())
                .map(|i| s.coords[3 * i + a] * g[3 * i + b] - s.coords[3 * i + b] * g[3 * i + a])
                .sum();
            assert!(force.abs() < 1e-8, "{}: force {force:e}", s.name);
            assert!(torque.abs() < 1e-7, "{}: torque {torque:e}", s.name);
        }
    }
}

/// Invalid geometries and elements without parameters are rejected.
#[test]
fn reaxff_rejects_invalid_inputs() {
    let params = ReaxffForceField::cho();
    let error =
        |x: &[f64], z: &[u8]| compute_reaxff_energy_and_gradient(x, z, &params).unwrap_err();
    assert!(error(&[], &[]).contains("at least one atom"));
    assert!(error(&[0.0, 0.0, 0.0, 0.74, 0.0], &[1, 1]).contains("positions length"));
    assert!(error(&[0.0, 0.0, 0.0, f64::NAN, 0.0, 0.0], &[1, 1]).contains("finite"));
    assert!(error(&[0.0; 6], &[1, 1]).contains("same position"));
    for z in [7, 26] {
        assert!(error(&[0.0, 0.0, 0.0, 1.4, 0.0, 0.0], &[z, 1]).contains("no ReaxFF parameters"));
    }
}

// ─── EEM charges ─────────────────────────────────────────────────────────────

/// Charge neutrality for neutral H₂.
#[test]
fn eem_h2_charge_neutrality() {
    let positions = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
    let eem_params = vec![default_eem_params(1), default_eem_params(1)];
    let charges = solve_eem(&positions, &eem_params, 0.0).unwrap();
    let sum: f64 = charges.iter().sum();
    assert!(
        sum.abs() < 1e-10,
        "EEM charges must sum to 0 for neutral H₂, got {:.12}",
        sum
    );
}

/// Symmetric molecule → symmetric charges.
#[test]
fn eem_h2_charges_symmetric() {
    let positions = [0.0, 0.0, 0.0, 0.74, 0.0, 0.0];
    let eem_params = vec![default_eem_params(1), default_eem_params(1)];
    let charges = solve_eem(&positions, &eem_params, 0.0).unwrap();
    assert!(
        (charges[0] - charges[1]).abs() < 1e-10,
        "Symmetric H₂ should have equal charges: {:.6} vs {:.6}",
        charges[0],
        charges[1]
    );
}

/// CO should have polarized charges (C slightly positive, O slightly negative).
/// Electronegativity: O > C.
#[test]
fn eem_co_polarized_charges() {
    let positions = [0.0, 0.0, 0.0, 1.128, 0.0, 0.0]; // experimental C-O distance
    let eem_params = vec![default_eem_params(6), default_eem_params(8)];
    let charges = solve_eem(&positions, &eem_params, 0.0).unwrap();
    let sum: f64 = charges.iter().sum();
    assert!(sum.abs() < 1e-10, "Total charge must be neutral");
    assert!(
        charges[0] > 0.0 && charges[1] < 0.0,
        "O is more electronegative than C: {charges:?}"
    );
}
