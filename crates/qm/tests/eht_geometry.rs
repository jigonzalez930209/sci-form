//! Extended Hückel geometry surface against experimental geometries.
//!
//! The fixture holds rounded experimental structures. Molecules marked
//! `held_out` did not enter the fit of the surface parameters.

use sci_form_qm::eht::gradients::{compute_eht_gradient, optimize_geometry_eht};
use serde::Deserialize;

type Point = [f64; 3];

#[derive(Deserialize)]
struct Molecule {
    name: String,
    held_out: bool,
    elements: Vec<u8>,
    positions: Vec<Point>,
    bonds: Vec<[usize; 2]>,
    angles: Vec<[usize; 3]>,
}

fn molecules() -> Vec<Molecule> {
    serde_json::from_str(include_str!("fixtures/eht_geometries.json")).unwrap()
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}

fn dot(a: Point, b: Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn bond(p: &[Point], [i, j]: [usize; 2]) -> f64 {
    let d = sub(p[i], p[j]);
    dot(d, d).sqrt()
}

fn angle(p: &[Point], [i, j, k]: [usize; 3]) -> f64 {
    let (u, v) = (sub(p[i], p[j]), sub(p[k], p[j]));
    (dot(u, v) / (dot(u, u) * dot(v, v)).sqrt())
        .clamp(-1.0, 1.0)
        .acos()
        .to_degrees()
}

/// A reproducible displacement of up to 0.06 Å on every coordinate.
fn displaced(positions: &[Point]) -> Vec<Point> {
    let mut seed = 7u64;
    let mut next = || {
        seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
        ((seed >> 33) as f64 / (1u64 << 31) as f64 - 0.5) * 0.12
    };
    positions.iter().map(|p| p.map(|x| x + next())).collect()
}

/// `(mean, max)` bond error in % and `(mean, max)` angle error in degrees.
fn errors(held_out: bool) -> [f64; 4] {
    let (mut bonds, mut angles) = (Vec::new(), Vec::new());
    for m in molecules().iter().filter(|m| m.held_out == held_out) {
        let result = optimize_geometry_eht(&m.elements, &displaced(&m.positions), None).unwrap();
        assert!(result.converged, "{} did not converge", m.name);
        for &b in &m.bonds {
            let error = 100.0 * (bond(&result.positions, b) / bond(&m.positions, b) - 1.0);
            println!("{:8} bond  {b:?} {error:+.1} %", m.name);
            bonds.push(error.abs());
        }
        for &a in &m.angles {
            let error = angle(&result.positions, a) - angle(&m.positions, a);
            println!("{:8} angle {a:?} {error:+.1}°", m.name);
            angles.push(error.abs());
        }
    }
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let max = |v: &[f64]| v.iter().copied().fold(0.0, f64::max);
    let e = [mean(&bonds), max(&bonds), mean(&angles), max(&angles)];
    println!(
        "bonds {:.1} % (max {:.1}), angles {:.1}° (max {:.1})",
        e[0], e[1], e[2], e[3]
    );
    e
}

#[test]
fn held_out_molecules_match_experiment() {
    let [bond_mean, bond_max, angle_mean, angle_max] = errors(true);
    assert!(bond_mean < 2.5 && bond_max < 8.0);
    assert!(angle_mean < 4.0 && angle_max < 10.0);
}

#[test]
fn fitted_molecules_match_experiment() {
    let [bond_mean, bond_max, angle_mean, angle_max] = errors(false);
    assert!(bond_mean < 2.5 && bond_max < 12.0);
    assert!(angle_mean < 4.0 && angle_max < 12.0);
}

#[test]
fn gradient_is_the_derivative_of_the_energy() {
    let mut cases: Vec<(String, Vec<u8>, Vec<Point>)> = molecules()
        .into_iter()
        .filter(|m| ["CH3F", "HCONH2", "CH2I2", "BF3"].contains(&m.name.as_str()))
        .map(|m| (m.name, m.elements, displaced(&m.positions)))
        .collect();
    // d orbitals, and an odd electron count
    cases.push((
        "NiCO".into(),
        vec![28, 6, 8],
        vec![[0.0; 3], [1.7, 0.1, 0.0], [2.8, 0.0, 0.2]],
    ));
    cases.push(("NO".into(), vec![7, 8], vec![[0.0; 3], [1.0, 0.5, 0.2]]));
    for (name, elements, positions) in cases {
        let analytic = compute_eht_gradient(&elements, &positions)
            .unwrap()
            .gradients;
        for atom in 0..elements.len() {
            for k in 0..3 {
                let energy = |step: f64| {
                    let mut p = positions.clone();
                    p[atom][k] += step;
                    compute_eht_gradient(&elements, &p).unwrap().energy
                };
                let numeric = (energy(1e-4) - energy(-1e-4)) / 2e-4;
                let error = (analytic[atom][k] - numeric).abs();
                assert!(
                    error < 1e-5,
                    "{name} {atom}/{k}: {} vs {numeric}",
                    analytic[atom][k]
                );
            }
        }
    }
}

#[test]
fn polar_bonds_resist_stretching() {
    // With fixed orbital energies the separated ions C+ and F- were the
    // minimum, and the optimizer reported a broken bond as converged.
    for name in ["CH3F", "CH3Cl", "CF4", "BF3", "HF"] {
        let m = molecules().into_iter().find(|m| m.name == name).unwrap();
        let direction = sub(m.positions[1], m.positions[0]);
        let mut last = f64::NEG_INFINITY;
        for stretch in [0.0, 0.2, 0.4, 0.6, 0.8] {
            let mut p = m.positions.clone();
            p[1] = std::array::from_fn(|k| p[1][k] + stretch * direction[k]);
            let energy = compute_eht_gradient(&m.elements, &p).unwrap().energy;
            assert!(energy > last, "{name} at +{:.0} %", 100.0 * stretch);
            last = energy;
        }
    }
}

#[test]
fn metals_converge_and_molecules_do_not_collapse() {
    let metal: [(&str, Vec<u8>, Vec<Point>); 6] = [
        ("LiH", vec![3, 1], vec![[0.0; 3], [1.6, 0.0, 0.0]]),
        ("NaCl", vec![11, 17], vec![[0.0; 3], [2.36, 0.0, 0.0]]),
        ("Cu2", vec![29, 29], vec![[0.0; 3], [2.22, 0.0, 0.0]]),
        ("FeO", vec![26, 8], vec![[0.0; 3], [1.62, 0.0, 0.0]]),
        ("TiCl4", vec![22, 17, 17, 17, 17], tetrahedron(2.17)),
        (
            "UO2",
            vec![92, 8, 8],
            vec![[0.0; 3], [1.79, 0.0, 0.0], [-1.79, 0.0, 0.0]],
        ),
    ];
    for (name, elements, positions) in metal {
        let g = compute_eht_gradient(&elements, &positions).unwrap();
        println!("{name}: {:.3} eV, max |g| {:.2}", g.energy, g.max_gradient);
        assert!(g.energy.is_finite() && g.max_gradient.is_finite(), "{name}");
    }
    // Two methanes: no spurious bond at contact distance.
    let methane = |x: f64| {
        let mut p = tetrahedron(1.087);
        for atom in &mut p {
            atom[0] += x;
        }
        p
    };
    let pair = |x: f64| {
        let positions = [methane(0.0), methane(x)].concat();
        compute_eht_gradient(&[6, 1, 1, 1, 1, 6, 1, 1, 1, 1], &positions)
            .unwrap()
            .energy
    };
    let far = pair(12.0);
    for x in [3.0, 3.5, 4.0, 5.0] {
        println!("CH4-CH4 {x}: {:+.3} eV", pair(x) - far);
        assert!(pair(x) - far > -0.05);
    }
}

fn tetrahedron(r: f64) -> Vec<Point> {
    let c = r / 3f64.sqrt();
    vec![[0.0; 3], [c, c, c], [c, -c, -c], [-c, c, -c], [-c, -c, c]]
}
