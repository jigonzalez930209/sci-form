//! Analytical xTB gradient validation.
//!
//! The GFN1 engine evaluates one SCC solution and then differentiates the
//! converged energy functional with fixed density; the finite-difference
//! oracle re-solves the SCC at every displacement. The two must agree for
//! neutral, polar and aromatic systems.

use sci_form::compute_gfn1;
use sci_form::compute_xtb;
use sci_form::xtb::gfn1::{
    compute_gfn1_gradient, compute_gfn1_gradient_charged, solve_gfn1_charged,
};

fn fd_gradient(elements: &[u8], positions: &[[f64; 3]], step: f64) -> Vec<[f64; 3]> {
    let mut gradient = vec![[0.0; 3]; elements.len()];
    for atom in 0..elements.len() {
        for axis in 0..3 {
            let at = |delta: f64| {
                let mut p = positions.to_vec();
                p[atom][axis] += delta;
                compute_gfn1(elements, &p).unwrap().total_energy
            };
            gradient[atom][axis] = (-at(2.0 * step) + 8.0 * at(step) - 8.0 * at(-step)
                + at(-2.0 * step))
                / (12.0 * step);
        }
    }
    gradient
}

fn check(name: &str, elements: &[u8], positions: &[[f64; 3]]) {
    let analytical = compute_gfn1_gradient(elements, positions).unwrap();
    let numerical = fd_gradient(elements, positions, 2e-4);
    let max_error = analytical
        .gradients
        .iter()
        .flatten()
        .zip(numerical.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    eprintln!("{name} analytic={:?}", analytical.gradients);
    eprintln!("{name} numerical={numerical:?}");
    eprintln!("{name}: max |g_analytic - g_fd| = {max_error:.3e} eV/Å");
    assert!(
        max_error < 1e-6,
        "{name}: max |g_analytic - g_fd| = {max_error:.3e} eV/Å"
    );
    for axis in 0..3 {
        let net: f64 = analytical.gradients.iter().map(|g| g[axis]).sum();
        assert!(
            net.abs() < 1e-3,
            "{name}: net force component {axis} = {net:.3e} eV/Å"
        );
    }
}

#[test]
fn gfn1_gradient_matches_finite_differences_on_methane() {
    let r = 1.09;
    let positions = [
        [0.0, 0.0, 0.0],
        [r, r, r],
        [r, -r, -r],
        [-r, r, -r],
        [-r, -r, r],
    ];
    check("methane", &[6, 1, 1, 1, 1], &positions);
}

#[test]
fn gfn1_gradient_matches_finite_differences_on_h2() {
    check("h2", &[1, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]]);
}

#[test]
fn gfn1_gradient_matches_finite_differences_on_water() {
    let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    check("water", &[8, 1, 1], &positions);
}

#[test]
fn gfn1_gradient_matches_finite_differences_on_ethanol() {
    let positions = [
        [-1.2, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.7, 1.2, 0.0],
        [-0.4, -0.9, 0.9],
        [-0.4, -0.9, -0.9],
        [1.0, 2.1, 0.4],
        [1.3, 2.2, -0.4],
        [-0.1, 1.8, 0.1],
        [-1.8, -0.9, 0.0],
    ];
    check("ethanol", &[6, 6, 8, 1, 1, 1, 1, 1, 1], &positions);
}

#[test]
fn gfn1_gradient_matches_finite_differences_on_benzene() {
    let mut positions = Vec::new();
    for k in 0..6 {
        let angle = std::f64::consts::PI * k as f64 / 3.0;
        positions.push([1.39 * angle.cos(), 1.39 * angle.sin(), 0.0]);
        positions.push([2.48 * angle.cos(), 2.48 * angle.sin(), 0.0]);
    }
    let elements = [6, 1, 6, 1, 6, 1, 6, 1, 6, 1, 6, 1];
    check("benzene", &elements, &positions);
}

fn check_gfn2(name: &str, elements: &[u8], positions: &[[f64; 3]]) {
    let analytical = sci_form::xtb::gradients::compute_xtb_gradient(elements, positions).unwrap();
    let h = 1e-4;
    let mut numerical = vec![[0.0; 3]; elements.len()];
    for atom in 0..elements.len() {
        for axis in 0..3 {
            let at = |delta: f64| {
                let mut p = positions.to_vec();
                p[atom][axis] += delta;
                compute_xtb(elements, &p).unwrap().total_energy
            };
            numerical[atom][axis] =
                (-at(2.0 * h) + 8.0 * at(h) - 8.0 * at(-h) + at(-2.0 * h)) / (12.0 * h);
        }
    }
    let max_error = analytical
        .gradients
        .iter()
        .flatten()
        .zip(numerical.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    assert!(
        max_error < 1e-6,
        "{name}: GFN2 max |g_engine - g_fd| = {max_error:.3e} eV/Å"
    );
    for axis in 0..3 {
        let net: f64 = analytical.gradients.iter().map(|g| g[axis]).sum();
        assert!(
            net.abs() < 1e-10,
            "{name}: GFN2 net force {axis} = {net:.3e}"
        );
    }
}

fn check_gfn1_charged(name: &str, elements: &[u8], positions: &[[f64; 3]], charge: i32) {
    let analytical = compute_gfn1_gradient_charged(elements, positions, charge).unwrap();
    let h = 2e-4;
    let mut numerical = vec![[0.0; 3]; elements.len()];
    for atom in 0..elements.len() {
        for axis in 0..3 {
            let at = |delta: f64| {
                let mut p = positions.to_vec();
                p[atom][axis] += delta;
                solve_gfn1_charged(elements, &p, charge)
                    .unwrap()
                    .total_energy
            };
            numerical[atom][axis] =
                (-at(2.0 * h) + 8.0 * at(h) - 8.0 * at(-h) + at(-2.0 * h)) / (12.0 * h);
        }
    }
    let max_error = analytical
        .gradients
        .iter()
        .flatten()
        .zip(numerical.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    eprintln!("{name} charged GFN1 max |g_analytic - g_fd| = {max_error:.3e} eV/Å");
    assert!(
        max_error < 1e-6,
        "{name}: charged GFN1 max |g_analytic - g_fd| = {max_error:.3e} eV/Å"
    );
}

fn check_gfn2_charged(name: &str, elements: &[u8], positions: &[[f64; 3]], charge: i32) {
    let analytical =
        sci_form::xtb::gradients::compute_xtb_gradient_charged(elements, positions, charge)
            .unwrap();
    let h = 2e-4;
    let mut numerical = vec![[0.0; 3]; elements.len()];
    for atom in 0..elements.len() {
        for axis in 0..3 {
            let at = |delta: f64| {
                let mut p = positions.to_vec();
                p[atom][axis] += delta;
                sci_form::xtb::gfn2::solve_gfn2_charged(elements, &p, charge)
                    .unwrap()
                    .total_energy
            };
            numerical[atom][axis] =
                (-at(2.0 * h) + 8.0 * at(h) - 8.0 * at(-h) + at(-2.0 * h)) / (12.0 * h);
        }
    }
    let max_error = analytical
        .gradients
        .iter()
        .flatten()
        .zip(numerical.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    eprintln!("{name} charged GFN2 max |g_engine - g_fd| = {max_error:.3e} eV/Å");
    assert!(
        max_error < 1e-6,
        "{name}: charged GFN2 max |g_engine - g_fd| = {max_error:.3e} eV/Å"
    );
}

#[test]
fn charged_gradients_match_finite_differences() {
    let hydronium = [
        [0.0, 0.0, 0.10],
        [0.95, 0.0, 0.0],
        [-0.475, 0.823, 0.0],
        [-0.475, -0.823, 0.0],
    ];
    let hydroxide = [[0.0, 0.0, 0.0], [0.96, 0.0, 0.0]];
    check_gfn1_charged("H3O+", &[8, 1, 1, 1], &hydronium, 1);
    check_gfn1_charged("OH-", &[8, 1], &hydroxide, -1);
    check_gfn2_charged("H3O+", &[8, 1, 1, 1], &hydronium, 1);
    check_gfn2_charged("OH-", &[8, 1], &hydroxide, -1);
}

#[test]
fn gfn1_gradient_matches_finite_differences_on_transition_metals() {
    for (name, elements, positions) in [
        (
            "ZnH",
            &[30u8, 1][..],
            &[[0.0, 0.0, 0.0], [1.6, 0.0, 0.0]][..],
        ),
        (
            "CuH",
            &[29u8, 1][..],
            &[[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]][..],
        ),
        (
            "FeO",
            &[26u8, 8][..],
            &[[0.0, 0.0, 0.0], [1.6, 0.0, 0.0]][..],
        ),
    ] {
        check(name, elements, positions);
    }
}

#[test]
fn gfn2_gradient_matches_finite_differences_on_transition_metals() {
    for (name, elements, positions) in [
        (
            "ZnH",
            &[30u8, 1][..],
            &[[0.0, 0.0, 0.0], [1.6, 0.0, 0.0]][..],
        ),
        (
            "CuH",
            &[29u8, 1][..],
            &[[0.0, 0.0, 0.0], [1.5, 0.0, 0.0]][..],
        ),
        (
            "FeO",
            &[26u8, 8][..],
            &[[0.0, 0.0, 0.0], [1.6, 0.0, 0.0]][..],
        ),
    ] {
        check_gfn2(name, elements, positions);
    }
}

#[test]
fn gfn2_gradient_matches_finite_differences_on_water() {
    let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    check_gfn2("water", &[8, 1, 1], &positions);
}

#[test]
fn gfn2_gradient_matches_finite_differences_on_benzene() {
    let mut positions = Vec::new();
    for k in 0..6 {
        let angle = std::f64::consts::PI * k as f64 / 3.0;
        positions.push([1.39 * angle.cos(), 1.39 * angle.sin(), 0.0]);
        positions.push([2.48 * angle.cos(), 2.48 * angle.sin(), 0.0]);
    }
    let elements = [6, 1, 6, 1, 6, 1, 6, 1, 6, 1, 6, 1];
    check_gfn2("benzene", &elements, &positions);
}

#[test]
fn gfn2_gradient_matches_finite_differences_on_ethanol() {
    let positions = [
        [-1.2, 0.0, 0.0],
        [0.0, 0.0, 0.0],
        [0.7, 1.2, 0.0],
        [-0.4, -0.9, 0.9],
        [-0.4, -0.9, -0.9],
        [1.0, 2.1, 0.4],
        [1.3, 2.2, -0.4],
        [-0.1, 1.8, 0.1],
        [-1.8, -0.9, 0.0],
    ];
    check_gfn2("ethanol", &[6, 6, 8, 1, 1, 1, 1, 1, 1], &positions);
}

#[test]
fn gfn2_gradient_matches_five_point_oracle() {
    let elements = [8u8, 1, 1];
    let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    let engine = sci_form::xtb::gradients::compute_xtb_gradient(&elements, &positions).unwrap();
    let h = 1e-4;
    let mut oracle = [[0.0; 3]; 3];
    for atom in 0..3 {
        for axis in 0..3 {
            let e = |delta: f64| {
                let mut p = positions.to_vec();
                p[atom][axis] += delta;
                compute_xtb(&elements, &p).unwrap().total_energy
            };
            oracle[atom][axis] =
                (-e(2.0 * h) + 8.0 * e(h) - 8.0 * e(-h) + e(-2.0 * h)) / (12.0 * h);
        }
    }
    let max = engine
        .gradients
        .iter()
        .flatten()
        .zip(oracle.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    eprintln!("gfn2 five-point max {max:.3e}");
    assert!(max < 1e-6, "{max}");
}

fn check_invariance(name: &str, elements: &[u8], positions: &[[f64; 3]]) {
    let result = sci_form::xtb::gradients::compute_xtb_gradient(elements, positions).unwrap();
    let mut center = [0.0f64; 3];
    for p in positions {
        for k in 0..3 {
            center[k] += p[k] / positions.len() as f64;
        }
    }
    let mut net = [0.0f64; 3];
    let mut torque = [0.0f64; 3];
    for (i, g) in result.gradients.iter().enumerate() {
        for k in 0..3 {
            net[k] += g[k];
        }
        let r = [
            positions[i][0] - center[0],
            positions[i][1] - center[1],
            positions[i][2] - center[2],
        ];
        torque[0] += r[1] * g[2] - r[2] * g[1];
        torque[1] += r[2] * g[0] - r[0] * g[2];
        torque[2] += r[0] * g[1] - r[1] * g[0];
    }
    for k in 0..3 {
        assert!(
            net[k].abs() < 1e-10,
            "{name}: net force {k} = {:.3e}",
            net[k]
        );
        assert!(
            torque[k].abs() < 1e-10,
            "{name}: net torque {k} = {:.3e}",
            torque[k]
        );
    }
}

#[test]
fn gfn2_invariance_laws() {
    check_invariance(
        "water",
        &[8, 1, 1],
        &[[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
    );
    check_invariance(
        "ethanol",
        &[6, 6, 8, 1, 1, 1, 1, 1, 1],
        &[
            [-1.2, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.7, 1.2, 0.0],
            [-0.4, -0.9, 0.9],
            [-0.4, -0.9, -0.9],
            [1.0, 2.1, 0.4],
            [1.3, 2.2, -0.4],
            [-0.1, 1.8, 0.1],
            [-1.8, -0.9, 0.0],
        ],
    );
    check_invariance(
        "benzene",
        &[6, 1, 6, 1, 6, 1, 6, 1, 6, 1, 6, 1],
        &[
            [1.39, 0.0, 0.0],
            [2.48, 0.0, 0.0],
            [0.695, 1.2038, 0.0],
            [1.24, 2.1478, 0.0],
            [-0.695, 1.2038, 0.0],
            [-1.24, 2.1478, 0.0],
            [-1.39, 0.0, 0.0],
            [-2.48, 0.0, 0.0],
            [-0.695, -1.2038, 0.0],
            [-1.24, -2.1478, 0.0],
            [0.695, -1.2038, 0.0],
            [1.24, -2.1478, 0.0],
        ],
    );
}

#[test]
fn probe_gfn2_fixed_density_with_pulay() {
    let elements = [8u8, 1, 1];
    let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    let analytical =
        sci_form::xtb::gfn2::compute_gfn2_gradient_fixed_density(&elements, &positions).unwrap();
    let numerical = fd_gradient_gfn2(&elements, &positions, 1e-4);
    let max = analytical
        .gradients
        .iter()
        .flatten()
        .zip(numerical.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    eprintln!("gfn2 fixed-density max {max:.3e}");
    assert!(max < 1e-6, "{max}");
}
fn fd_gradient_gfn2(elements: &[u8], positions: &[[f64; 3]], step: f64) -> Vec<[f64; 3]> {
    let mut g = vec![[0.0; 3]; elements.len()];
    for a in 0..elements.len() {
        for d in 0..3 {
            let mut p = positions.to_vec();
            let mut m = positions.to_vec();
            p[a][d] += step;
            m[a][d] -= step;
            g[a][d] = (compute_xtb(elements, &p).unwrap().total_energy
                - compute_xtb(elements, &m).unwrap().total_energy)
                / (2.0 * step);
        }
    }
    g
}
