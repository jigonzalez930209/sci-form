//! Geometric counterpoise (gCP) correction for basis set superposition error.
//!
//! $$E_{gCP} = \sigma \sum_A \sum_{B \ne A} e_A^{miss}
//!   \frac{\exp(-\alpha R_{AB}^\beta)}{\sqrt{S_{AB} N_B^{virt}}}$$
//!
//! `S_AB` is the overlap of two s-type Slater functions with the valence
//! exponents scaled by `η` and `N^virt = N_basis − N_electrons/2`. The
//! parameters are the published HF/MINIX set used by HF-3c, as tabulated in
//! the reference `s-dftd3` code. Distances are in Bohr.
//!
//! Reference: Kruse, H.; Grimme, S. J. Chem. Phys. 136 (2012): 154101.

const SIGMA: f64 = 0.1290;
const ETA: f64 = 1.1526;
const ALPHA: f64 = 1.1549;
const BETA: f64 = 1.1763;
/// Pair cutoff (Bohr); the correction is below 1e-20 Hartree beyond it.
const CUTOFF: f64 = 60.0;

/// HF/MINIX data of one element.
struct GcpElement {
    /// Energy missing from the minimal basis (Hartree).
    e_miss: f64,
    /// Number of virtual orbitals of the free atom.
    n_virtual: f64,
    /// Principal quantum number of the Slater function.
    shell: u32,
    /// Slater exponent, before the `η` scaling.
    zeta: f64,
}

fn gcp_element(z: u8) -> Option<GcpElement> {
    let (e_miss, n_basis, shell, zeta) = match z {
        1 => (0.042400, 1.0, 1, 1.2000),
        6 => (0.279950, 5.0, 2, 1.66575),
        7 => (0.357906, 5.0, 2, 1.9873),
        8 => (0.479012, 5.0, 2, 2.1438),
        9 => (0.638518, 5.0, 2, 2.4833),
        15 => (1.766610, 14.0, 3, 1.83075),
        16 => (1.988230, 14.0, 3, 1.95415),
        17 => (2.228450, 14.0, 3, 2.18965),
        _ => return None,
    };
    Some(GcpElement {
        e_miss,
        n_virtual: n_basis - 0.5 * z as f64,
        shell,
        zeta,
    })
}

/// Compute gCP correction energy (Hartree).
///
/// Elements outside the HF-3c backend (H, C, N, O, F, P, S, Cl) have no
/// parameters here and contribute nothing.
pub fn compute_gcp(elements: &[u8], positions_bohr: &[[f64; 3]]) -> f64 {
    let n = elements.len();
    let data: Vec<Option<GcpElement>> = elements.iter().map(|&z| gcp_element(z)).collect();
    let mut e_gcp = 0.0;
    for a in 0..n {
        for b in (a + 1)..n {
            let (Some(ea), Some(eb)) = (&data[a], &data[b]) else {
                continue;
            };
            let r = distance(positions_bohr, a, b);
            if !(1e-10..=CUTOFF).contains(&r) {
                continue;
            }
            let s = slater_ss_overlap(ea.shell, ETA * ea.zeta, eb.shell, ETA * eb.zeta, r);
            let decay = (-ALPHA * r.powf(BETA)).exp() / s.sqrt();
            e_gcp +=
                SIGMA * decay * (ea.e_miss / eb.n_virtual.sqrt() + eb.e_miss / ea.n_virtual.sqrt());
        }
    }
    e_gcp
}

/// Overlap of two normalised s-type Slater functions `r^{n-1} e^{-ζr}`.
///
/// Uses elliptic coordinates: the integrand `(μ+ν)^na (μ−ν)^nb` is expanded in
/// powers of `μ` and `ν` and integrated with the auxiliary `A_k`, `B_k`.
fn slater_ss_overlap(na: u32, za: f64, nb: u32, zb: f64, r: f64) -> f64 {
    let factorial = |n: u32| (1..=n).map(f64::from).product::<f64>();
    let binomial = |n: u32, k: u32| factorial(n) / (factorial(k) * factorial(n - k));
    let norm = |n: u32, z: f64| (2.0 * z).powf(n as f64 + 0.5) / factorial(2 * n).sqrt();
    let p = 0.5 * (za + zb) * r;
    let q = 0.5 * (za - zb) * r;

    let mut sum = 0.0;
    for i in 0..=na {
        for j in 0..=nb {
            let nu_power = i + j;
            let sign = if j % 2 == 0 { 1.0 } else { -1.0 };
            sum += sign
                * binomial(na, i)
                * binomial(nb, j)
                * aux_a(na + nb - nu_power, p)
                * aux_b(nu_power, q);
        }
    }
    0.5 * norm(na, za) * norm(nb, zb) * (0.5 * r).powi((na + nb + 1) as i32) * sum
}

/// `A_k(p) = ∫₁^∞ μ^k e^{-pμ} dμ`, by upward recurrence (stable, all positive).
fn aux_a(k: u32, p: f64) -> f64 {
    let base = (-p).exp() / p;
    (1..=k).fold(base, |a, m| base + m as f64 * a / p)
}

/// `B_k(q) = ∫₋₁¹ ν^k e^{-qν} dν`.
///
/// Power series: the closed form cancels catastrophically for small `q`.
fn aux_b(k: u32, q: f64) -> f64 {
    let mut term = 1.0; // (−q)^m / m!
    let mut sum = 0.0;
    for m in 0..400u32 {
        if (k + m).is_multiple_of(2) {
            sum += 2.0 * term / (k + m + 1) as f64;
        }
        term *= -q / (m + 1) as f64;
        if m as f64 > q.abs() && term.abs() < 1e-18 * sum.abs().max(1e-300) {
            break;
        }
    }
    sum
}

fn distance(positions: &[[f64; 3]], a: usize, b: usize) -> f64 {
    let dx = positions[a][0] - positions[b][0];
    let dy = positions[a][1] - positions[b][1];
    let dz = positions[a][2] - positions[b][2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[cfg(test)]
mod tests {
    use super::super::basis::ANG_TO_BOHR;
    use super::*;

    #[test]
    fn slater_overlap_matches_quadrature() {
        // scipy.integrate.dblquad in elliptic coordinates.
        for (na, za, nb, zb, r, expected) in [
            (1, 1.38, 1, 1.38, 1.4, 0.604957941088),
            (1, 1.38, 2, 1.92, 2.06, 0.422013936053),
            (2, 1.92, 2, 2.47, 2.3, 0.297459788887),
            (1, 1.38, 3, 2.52, 2.4, 0.328848650608),
            (2, 2.29, 3, 2.11, 3.3, 0.160379713431),
            (3, 2.25, 3, 2.25, 3.9, 0.125959305384),
        ] {
            let s = slater_ss_overlap(na, za, nb, zb, r);
            assert!((s - expected).abs() < 1e-9, "{na}{nb}: {s} vs {expected}");
        }
        // Coalescence: normalised functions.
        assert!((slater_ss_overlap(2, 1.7, 2, 1.7, 1e-3) - 1.0).abs() < 1e-5);
    }

    #[test]
    fn gcp_and_srb_match_an_independent_implementation() {
        // Water, embed("O", 42) geometry; formulas evaluated in Python.
        let water = [
            [-0.005_703_079_979_866_743, 0.385_158_717_632_293_7, 0.0],
            [-0.796_077_966_690_063_5, -0.194_674_998_521_804_8, 0.0],
            [0.801_780_998_706_817_6, -0.190_483_704_209_327_7, 0.0],
        ]
        .map(|p: [f64; 3]| p.map(|x| x * ANG_TO_BOHR));
        let gcp = compute_gcp(&[8, 1, 1], &water);
        let srb = super::super::srb::compute_srb(&[8, 1, 1], &water);
        assert!((gcp - 0.0273305227).abs() < 1e-8, "{gcp}");
        assert!((srb - (-0.0314578931)).abs() < 1e-8, "{srb}");
    }

    #[test]
    fn gcp_is_repulsive_and_decays() {
        let energy = |r: f64| compute_gcp(&[6, 6], &[[0.0; 3], [0.0, 0.0, r * ANG_TO_BOHR]]);
        assert!(energy(1.5) > energy(2.5));
        assert!(energy(2.5) > energy(5.0));
        assert!(energy(5.0) > 0.0);
    }
}
