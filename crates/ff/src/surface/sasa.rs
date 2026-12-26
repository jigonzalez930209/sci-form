//! Solvent-accessible surface area (SASA).
//!
//! Every atom is a sphere with its van der Waals radius plus the probe radius, and
//! its area is the part of the sphere outside of all the others. By default that
//! area is integrated exactly over parallel circles, as Lee and Richards did with a
//! finite number of slices, so it does not depend on the orientation of the molecule.
//! With a number of points, the Shrake-Rupley algorithm counts how many of them are
//! not buried.
//!
//! References: B. Lee & F.M. Richards, *J. Mol. Biol.* **55**, 379–400, 1971;
//! A. Shrake & J.A. Rupley, *J. Mol. Biol.* **79**, 351–371, 1973.

use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Default probe radius (water) in Ångström.
pub const DEFAULT_PROBE_RADIUS: f64 = 1.4;

/// A usual number of points per sphere for the Shrake-Rupley algorithm. It was the
/// default up to 3.5; now the area is exact unless a number of points is given.
pub const DEFAULT_NUM_POINTS: usize = 960;

/// Fallback van der Waals radius (Å) for elements without a Bondi entry.
pub const VDW_FALLBACK_RADIUS: f64 = 1.70;

/// Van der Waals radii (Å) by atomic number (Bondi radii).
///
/// Explicit table (Bondi 1964, plus Se):
///
/// | Z | element | radius (Å) |
/// |---|---------|------------|
/// | 1  | H  | 1.20 |
/// | 5  | B  | 1.92 |
/// | 6  | C  | 1.70 |
/// | 7  | N  | 1.55 |
/// | 8  | O  | 1.52 |
/// | 9  | F  | 1.47 |
/// | 14 | Si | 2.10 |
/// | 15 | P  | 1.80 |
/// | 16 | S  | 1.80 |
/// | 17 | Cl | 1.75 |
/// | 34 | Se | 1.90 |
/// | 35 | Br | 1.85 |
/// | 53 | I  | 1.98 |
///
/// All other elements (transition metals, lanthanides, etc.) use
/// [`VDW_FALLBACK_RADIUS`]; [`vdw_radius_source`] reports which case applies.
pub fn vdw_radius(z: u8) -> f64 {
    match z {
        1 => 1.20,
        5 => 1.92,
        6 => 1.70,
        7 => 1.55,
        8 => 1.52,
        9 => 1.47,
        14 => 2.10,
        15 => 1.80,
        16 => 1.80,
        17 => 1.75,
        35 => 1.85,
        53 => 1.98,
        34 => 1.90,
        _ => VDW_FALLBACK_RADIUS, // default fallback
    }
}

/// Whether `z` has an explicit Bondi radius (`"Bondi"`) or uses the
/// [`VDW_FALLBACK_RADIUS`] (`"fallback"`).
pub fn vdw_radius_source(z: u8) -> &'static str {
    match z {
        1 | 5 | 6 | 7 | 8 | 9 | 14 | 15 | 16 | 17 | 34 | 35 | 53 => "Bondi",
        _ => "fallback",
    }
}

/// Result of a SASA calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SasaResult {
    /// Total solvent-accessible surface area in Ų.
    pub total_sasa: f64,
    /// Per-atom SASA values in Ų.
    pub atom_sasa: Vec<f64>,
    /// Probe radius used (Å).
    pub probe_radius: f64,
    /// Number of test points per sphere, 0 when the area is exact.
    pub num_points: usize,
}

/// Generate approximately uniformly distributed points on a unit sphere using
/// a golden-section spiral (Fibonacci sphere).
fn generate_sphere_points(n: usize) -> Vec<[f64; 3]> {
    let golden_ratio = (1.0 + 5.0_f64.sqrt()) / 2.0;
    let angle_increment = 2.0 * PI / golden_ratio;

    (0..n)
        .map(|i| {
            let y = 1.0 - (2.0 * i as f64) / (n as f64 - 1.0);
            let radius = (1.0 - y * y).max(0.0).sqrt();
            let theta = angle_increment * i as f64;
            [radius * theta.cos(), y, radius * theta.sin()]
        })
        .collect()
}

fn compute_atom_sasa(
    atom_index: usize,
    positions: &[[f64; 3]],
    radii: &[f64],
    unit_points: &[[f64; 3]],
) -> f64 {
    let ri = radii[atom_index];
    let pi = &positions[atom_index];
    let npts = unit_points.len();
    let area_per_point = 4.0 * PI * ri * ri / npts as f64;

    let accessible = unit_points
        .iter()
        .filter(|pt| {
            let test = [pi[0] + ri * pt[0], pi[1] + ri * pt[1], pi[2] + ri * pt[2]];

            !positions.iter().enumerate().any(|(j, pos_j)| {
                if j == atom_index {
                    return false;
                }
                let rj = radii[j];
                let dx = test[0] - pos_j[0];
                let dy = test[1] - pos_j[1];
                let dz = test[2] - pos_j[2];
                let dist_sq = dx * dx + dy * dy + dz * dz;
                dist_sq < rj * rj
            })
        })
        .count();

    accessible as f64 * area_per_point
}

/// Nodes of the Gauss-Legendre rule between two breakpoints of the exact area.
const QUADRATURE_NODES: usize = 20;

/// Nodes and weights of the Gauss-Legendre rule on `[-1, 1]`.
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|k| {
            let mut x = (PI * (k as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut slope = 1.0;
            for _ in 0..10 {
                let (mut previous, mut value) = (1.0, x);
                for m in 2..=n {
                    let m = m as f64;
                    (previous, value) = (
                        value,
                        ((2.0 * m - 1.0) * x * value - (m - 1.0) * previous) / m,
                    );
                }
                slope = n as f64 * (x * value - previous) / (x * x - 1.0);
                x -= value / slope;
            }
            (x, 2.0 / ((1.0 - x * x) * slope * slope))
        })
        .collect()
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The part `axis · x > cosine` of the unit sphere, buried in a neighbour.
struct Cap {
    axis: [f64; 3],
    cosine: f64,
}

/// The caps that the other spheres cut from sphere `i`, `None` if it is completely buried.
fn buried_caps(i: usize, positions: &[[f64; 3]], radii: &[f64]) -> Option<Vec<Cap>> {
    let (center, radius) = (&positions[i], radii[i]);
    let mut caps = Vec::new();
    for (j, (other, &other_radius)) in positions.iter().zip(radii).enumerate() {
        let to = [0, 1, 2].map(|k| other[k] - center[k]);
        let distance = dot(&to, &to).sqrt();
        if j == i || distance >= radius + other_radius || distance + other_radius < radius {
            continue;
        }
        if distance + radius <= other_radius {
            // Two equal spheres at the same point count once.
            if distance > 0.0 || radius < other_radius || j < i {
                return None;
            }
            continue;
        }
        let cosine = (distance * distance + radius * radius - other_radius * other_radius)
            / (2.0 * distance * radius);
        caps.push(Cap {
            axis: to.map(|x| x / distance),
            cosine,
        });
    }
    Some(caps)
}

/// Heights at which the outline of the exposed surface starts, ends or has a corner. Between
/// two of them the exposed length of a parallel is a smooth function of the height.
fn breakpoints(caps: &[Cap]) -> Vec<f64> {
    let mut heights = vec![-1.0, 1.0];
    let mut add = |point: [f64; 3], first: usize, second: usize| {
        let buried = caps.iter().enumerate().any(|(k, cap)| {
            k != first && k != second && dot(&cap.axis, &point) > cap.cosine + 1e-9
        });
        if !buried {
            heights.push(point[2].clamp(-1.0, 1.0));
        }
    };
    for (i, a) in caps.iter().enumerate() {
        // Highest and lowest point of the edge of the cap.
        let sine = (1.0 - a.cosine * a.cosine).max(0.0).sqrt();
        let tilt = a.axis[0].hypot(a.axis[1]);
        for side in [-sine, sine] {
            let up = if tilt > 0.0 {
                [
                    -a.axis[2] * a.axis[0] / tilt,
                    -a.axis[2] * a.axis[1] / tilt,
                    tilt,
                ]
            } else {
                [1.0, 0.0, 0.0]
            };
            add([0, 1, 2].map(|k| a.cosine * a.axis[k] + side * up[k]), i, i);
        }
        // Points where two edges cross.
        for (j, b) in caps.iter().enumerate().skip(i + 1) {
            let g = dot(&a.axis, &b.axis);
            let det = 1.0 - g * g;
            if det < 1e-14 {
                continue;
            }
            let alpha = (a.cosine - g * b.cosine) / det;
            let beta = (b.cosine - g * a.cosine) / det;
            let rest = (1.0 - alpha * alpha - beta * beta - 2.0 * alpha * beta * g) / det;
            if rest < 0.0 {
                continue;
            }
            let cross = [
                a.axis[1] * b.axis[2] - a.axis[2] * b.axis[1],
                a.axis[2] * b.axis[0] - a.axis[0] * b.axis[2],
                a.axis[0] * b.axis[1] - a.axis[1] * b.axis[0],
            ];
            for gamma in [-rest.sqrt(), rest.sqrt()] {
                let point =
                    [0, 1, 2].map(|k| alpha * a.axis[k] + beta * b.axis[k] + gamma * cross[k]);
                add(point, i, j);
            }
        }
    }
    heights.sort_by(f64::total_cmp);
    heights
}

/// Angle of the parallel at `height` that no cap covers.
fn exposed_angle(caps: &[Cap], height: f64, arcs: &mut Vec<(f64, f64)>) -> f64 {
    let ring = (1.0 - height * height).max(0.0).sqrt();
    arcs.clear();
    for cap in caps {
        let reach = ring * cap.axis[0].hypot(cap.axis[1]);
        let needed = cap.cosine - height * cap.axis[2];
        if needed >= reach {
            continue;
        }
        if needed <= -reach {
            return 0.0;
        }
        let half = (needed / reach).acos();
        let start = (cap.axis[1].atan2(cap.axis[0]) - half).rem_euclid(2.0 * PI);
        let end = start + 2.0 * half;
        arcs.push((start, end.min(2.0 * PI)));
        if end > 2.0 * PI {
            arcs.push((0.0, end - 2.0 * PI));
        }
    }
    arcs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut exposed, mut reached) = (0.0, 0.0);
    for &(start, end) in arcs.iter() {
        exposed += (start - reached).max(0.0);
        reached = end.max(reached);
    }
    exposed + (2.0 * PI - reached).max(0.0)
}

/// Exact exposed area of sphere `i`: by Archimedes' theorem, the integral over the height
/// of the exposed angle of its parallels.
fn exact_atom_sasa(i: usize, positions: &[[f64; 3]], radii: &[f64], rule: &[(f64, f64)]) -> f64 {
    let Some(caps) = buried_caps(i, positions, radii) else {
        return 0.0;
    };
    let area = radii[i] * radii[i];
    if caps.is_empty() {
        return 4.0 * PI * area;
    }
    let mut arcs = Vec::new();
    let mut integral = 0.0;
    for ends in breakpoints(&caps).windows(2) {
        let (middle, half) = ((ends[0] + ends[1]) / 2.0, (ends[1] - ends[0]) / 2.0);
        if half < 1e-13 {
            continue;
        }
        // The angle starts like a square root at a breakpoint. With the height as a
        // cosine it is smooth up to the ends.
        for &(node, weight) in rule {
            let (sin, cos) = (PI / 2.0 * (node + 1.0)).sin_cos();
            let angle = exposed_angle(&caps, middle + half * cos, &mut arcs);
            integral += weight * PI / 2.0 * half * sin * angle;
        }
    }
    area * integral
}

/// The area of one atom, exact or from the points of a sphere.
fn area_of_atom<'a>(
    positions: &'a [[f64; 3]],
    radii: &'a [f64],
    num_points: Option<usize>,
) -> impl Fn(usize) -> f64 + Sync + 'a {
    let points = num_points.map(generate_sphere_points);
    let rule = gauss_legendre(QUADRATURE_NODES);
    move |i| match &points {
        Some(points) => compute_atom_sasa(i, positions, radii, points),
        None => exact_atom_sasa(i, positions, radii, &rule),
    }
}

/// Compute solvent-accessible surface area for a set of atoms.
///
/// # Arguments
/// - `elements`: atomic numbers for each atom
/// - `positions`: 3D coordinates in Å, one per atom
/// - `probe_radius`: solvent probe radius in Å (default: 1.4 for water)
/// - `num_points`: `None` for the exact area, or a number of test points per atom sphere
///   for the Shrake-Rupley algorithm
///
/// # Returns
/// `SasaResult` with total and per-atom SASA.
pub fn compute_sasa(
    elements: &[u8],
    positions: &[[f64; 3]],
    probe_radius: Option<f64>,
    num_points: Option<usize>,
) -> SasaResult {
    let probe = probe_radius.unwrap_or(DEFAULT_PROBE_RADIUS);
    let radii: Vec<f64> = elements.iter().map(|&z| vdw_radius(z) + probe).collect();
    let area = area_of_atom(positions, &radii, num_points);
    sasa_result((0..elements.len()).map(area).collect(), probe, num_points)
}

fn sasa_result(atom_sasa: Vec<f64>, probe_radius: f64, num_points: Option<usize>) -> SasaResult {
    SasaResult {
        total_sasa: atom_sasa.iter().sum(),
        atom_sasa,
        probe_radius,
        num_points: num_points.unwrap_or(0),
    }
}

/// Compute SASA using rayon to evaluate atoms independently.
#[cfg(feature = "parallel")]
pub fn compute_sasa_parallel(
    elements: &[u8],
    positions: &[[f64; 3]],
    probe_radius: Option<f64>,
    num_points: Option<usize>,
) -> SasaResult {
    use rayon::prelude::*;

    let probe = probe_radius.unwrap_or(DEFAULT_PROBE_RADIUS);
    let radii: Vec<f64> = elements.iter().map(|&z| vdw_radius(z) + probe).collect();
    let area = area_of_atom(positions, &radii, num_points);
    let atom_sasa = (0..elements.len()).into_par_iter().map(area).collect();
    sasa_result(atom_sasa, probe, num_points)
}

// ─── Tests ───────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    /// Pseudo-random numbers in `[0, 1)`.
    fn random(seed: &mut u64) -> f64 {
        *seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*seed >> 33) as f64 / (1u64 << 31) as f64
    }

    fn rotated(positions: &[[f64; 3]], seed: &mut u64) -> Vec<[f64; 3]> {
        let mut out = positions.to_vec();
        for (a, b) in [(0, 1), (1, 2), (0, 2)] {
            let (sin, cos) = (2.0 * PI * random(seed)).sin_cos();
            for p in &mut out {
                (p[a], p[b]) = (cos * p[a] - sin * p[b], sin * p[a] + cos * p[b]);
            }
        }
        out
    }

    #[test]
    fn two_spheres_have_the_area_of_the_formula() {
        let (r1, r2, d) = (vdw_radius(6) + 1.4, vdw_radius(1) + 1.4, 1.09);
        let height = |a: f64, b: f64| (d * d + a * a - b * b) / (2.0 * d);
        let expected = 2.0 * PI * (r1 * (r1 + height(r1, r2)) + r2 * (r2 + height(r2, r1)));
        for direction in [[0.0, 0.0, d], [d, 0.0, 0.0], [0.6 * d, 0.0, -0.8 * d]] {
            let result = compute_sasa(&[6, 1], &[[0.0; 3], direction], None, None);
            assert!((result.total_sasa - expected).abs() < 1e-9 * expected);
        }
    }

    #[test]
    fn exact_area_is_the_limit_of_many_points_in_any_orientation() {
        let mut seed = 7;
        for size in [3.0, 5.0, 8.0] {
            let elements: Vec<u8> = (0..24).map(|i| [6, 1, 8, 1, 7, 16][i % 6]).collect();
            let positions: Vec<[f64; 3]> = (0..24)
                .map(|_| [0; 3].map(|_| size * random(&mut seed)))
                .collect();
            let exact = compute_sasa(&elements, &positions, None, None);
            let points = compute_sasa(&elements, &positions, None, Some(100_000));
            for (a, b) in exact.atom_sasa.iter().zip(&points.atom_sasa) {
                assert!((a - b).abs() < 0.05, "{a} {b}");
            }
            for _ in 0..20 {
                let turned = rotated(&positions, &mut seed);
                let area = compute_sasa(&elements, &turned, None, None).total_sasa;
                let change = (area / exact.total_sasa - 1.0).abs();
                assert!(change < 1e-6, "{change:e}");
            }
        }
    }

    #[test]
    fn coincident_and_enclosed_spheres_count_once() {
        let one = compute_sasa(&[6], &[[0.0; 3]], None, None).total_sasa;
        for elements in [[6, 6], [6, 1], [1, 6]] {
            let two = compute_sasa(&elements, &[[0.0; 3]; 2], None, None).total_sasa;
            assert!((two - one).abs() < 1e-9);
        }
    }

    #[test]
    fn test_single_atom_sasa() {
        // Single carbon atom: SASA should be approximately 4π(r_vdw + r_probe)²
        let elems = vec![6];
        let pos = vec![[0.0, 0.0, 0.0]];
        let result = compute_sasa(&elems, &pos, Some(1.4), Some(2000));
        let r = vdw_radius(6) + 1.4;
        let expected = 4.0 * PI * r * r;
        let error = (result.total_sasa - expected).abs() / expected;
        assert!(
            error < 0.02,
            "Single atom SASA should be ~{:.1} Ų, got {:.1} (error {:.1}%)",
            expected,
            result.total_sasa,
            error * 100.0
        );
    }

    #[test]
    fn test_two_distant_atoms() {
        // Two atoms far apart: total SASA ≈ sum of individual SASAs
        let elems = vec![6, 6];
        let pos = vec![[0.0, 0.0, 0.0], [100.0, 0.0, 0.0]]; // very far apart
        let result = compute_sasa(&elems, &pos, Some(1.4), Some(2000));
        let r = vdw_radius(6) + 1.4;
        let expected_per_atom = 4.0 * PI * r * r;
        let expected_total = 2.0 * expected_per_atom;
        let error = (result.total_sasa - expected_total).abs() / expected_total;
        assert!(
            error < 0.02,
            "Far-apart atoms: expected {:.1}, got {:.1}",
            expected_total,
            result.total_sasa
        );
    }

    #[test]
    fn test_bonded_atoms_less_sasa() {
        // Two carbon atoms at bonding distance: SASA < 2× individual
        let elems = vec![6, 6];
        let pos_far = vec![[0.0, 0.0, 0.0], [100.0, 0.0, 0.0]];
        let pos_close = vec![[0.0, 0.0, 0.0], [1.54, 0.0, 0.0]]; // C-C bond ~1.54 Å
        let far_result = compute_sasa(&elems, &pos_far, Some(1.4), Some(960));
        let close_result = compute_sasa(&elems, &pos_close, Some(1.4), Some(960));
        assert!(
            close_result.total_sasa < far_result.total_sasa,
            "Bonded atoms should have less SASA ({:.1}) than distant ({:.1})",
            close_result.total_sasa,
            far_result.total_sasa
        );
    }

    #[test]
    fn test_water_sasa() {
        // H₂O: O at origin, 2 H at typical geometry
        let elems = vec![8, 1, 1];
        let pos = vec![[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = compute_sasa(&elems, &pos, Some(1.4), Some(960));
        // SASA for water should be reasonable (roughly 50–150 Ų depending on probe)
        assert!(
            result.total_sasa > 30.0 && result.total_sasa < 200.0,
            "Water SASA should be reasonable: {:.1}",
            result.total_sasa
        );
        assert_eq!(result.atom_sasa.len(), 3);
    }

    #[test]
    fn test_zero_probe_radius() {
        // With zero probe: gives van der Waals surface area
        let elems = vec![6];
        let pos = vec![[0.0, 0.0, 0.0]];
        let result = compute_sasa(&elems, &pos, Some(0.0), Some(2000));
        let r = vdw_radius(6);
        let expected = 4.0 * PI * r * r;
        let error = (result.total_sasa - expected).abs() / expected;
        assert!(
            error < 0.02,
            "Zero-probe SASA should be vdW surface area: expected {:.1}, got {:.1}",
            expected,
            result.total_sasa
        );
    }

    #[test]
    fn test_sphere_points_distribution() {
        // Points should be approximately uniformly distributed
        let points = generate_sphere_points(1000);
        assert_eq!(points.len(), 1000);
        // Check all points are on the unit sphere
        for p in &points {
            let r = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            assert!(
                (r - 1.0).abs() < 1e-10,
                "Point should be on unit sphere: r={}",
                r
            );
        }
    }

    #[test]
    fn test_sasa_symmetry() {
        // Two identical atoms equidistant from origin: should have same SASA
        let elems = vec![6, 6];
        let pos = vec![[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]];
        let result = compute_sasa(&elems, &pos, None, None);
        assert!(
            (result.atom_sasa[0] - result.atom_sasa[1]).abs() < 0.5,
            "Symmetric atoms should have similar SASA: {:.1} vs {:.1}",
            result.atom_sasa[0],
            result.atom_sasa[1]
        );
    }

    #[test]
    fn test_vdw_radius_sources_are_documented() {
        for z in [1u8, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53] {
            assert_eq!(vdw_radius_source(z), "Bondi", "Z={z}");
            assert!(vdw_radius(z) > 0.0);
        }
        // Transition metals and other unlisted elements use the fallback.
        for z in [26u8, 78, 92] {
            assert_eq!(vdw_radius_source(z), "fallback", "Z={z}");
            assert_eq!(vdw_radius(z), VDW_FALLBACK_RADIUS);
        }
    }
}
