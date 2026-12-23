//! Spin-polarised correlation (VWN-5, PW92, PBE) and exact spin scaling of
//! exchange.
//!
//! Correlation interpolates between the paramagnetic and ferromagnetic gas
//! with the spin stiffness `α_c`:
//!
//! ```text
//! ε_c(r_s, ζ) = ε_c⁰ + α_c f(ζ)/f''(0) (1 − ζ⁴) + (ε_c¹ − ε_c⁰) f(ζ) ζ⁴
//! ```
//!
//! Potentials are the exact derivatives of the energy per volume, evaluated
//! with forward-mode dual numbers.

use num_dual::{Dual64, DualNum};
use std::f64::consts::PI;

use super::pbe::{pbe_exchange, pbe_with_exchange_scale, BETA};
use super::svwn::slater_exchange;

/// `f''(0)` of the spin interpolation function.
const F2_ZERO: f64 = 1.709_920_934_161_365_5;
/// Smallest spin fraction seen by `ζ`: `∂φ/∂ζ` diverges at `|ζ| = 1`.
const MIN_FRACTION: f64 = 1e-12;

/// Energy density and derivatives at one grid point of a spin-polarised
/// functional. Densities in Bohr⁻³, energies in Hartree.
#[derive(Debug, Clone, Copy, Default)]
pub struct SpinXc {
    /// Exchange-correlation energy per electron.
    pub exc: f64,
    /// `∂(ρ ε)/∂ρ_σ` for alpha and beta.
    pub v_rho: [f64; 2],
    /// `∂(ρ ε)/∂σ_σσ` of the exchange part, for alpha and beta.
    pub v_sigma_same: [f64; 2],
    /// `∂(ρ ε)/∂|∇ρ|²` of the correlation part (total density gradient).
    pub v_sigma_total: f64,
}

fn spin_f(up: Dual64, down: Dual64) -> Dual64 {
    let p43 = |x: Dual64| x.powf(4.0 / 3.0);
    (p43(up) + p43(down) - 2.0) / (2.0 * (2.0f64.cbrt() - 1.0))
}

/// `(1 + ζ, 1 − ζ)` of a pair of spin densities.
fn spin_fractions(ra: Dual64, rb: Dual64) -> (Dual64, Dual64) {
    let total = ra + rb;
    let fraction = |x: Dual64| {
        let y = x * 2.0 / total;
        if y.re < MIN_FRACTION {
            Dual64::from_re(MIN_FRACTION)
        } else {
            y
        }
    };
    (fraction(ra), fraction(rb))
}

fn interpolate(up: Dual64, down: Dual64, ec0: Dual64, ec1: Dual64, alpha: Dual64) -> Dual64 {
    let f = spin_f(up, down);
    let zeta4 = ((up - down) * 0.5).powi(4);
    ec0 + alpha * f / F2_ZERO * (-zeta4 + 1.0) + (ec1 - ec0) * f * zeta4
}

fn wigner_seitz(rho: Dual64) -> Dual64 {
    (rho.recip() * (3.0 / (4.0 * PI))).cbrt()
}

/// One VWN-5 channel; `a` in Hartree.
fn vwn_channel(x: Dual64, a: f64, x0: f64, b: f64, c: f64) -> Dual64 {
    let xx = x * x + x * b + c;
    let xx0 = x0 * x0 + b * x0 + c;
    let q = (4.0 * c - b * b).sqrt();
    let atan = ((x * 2.0 + b).recip() * q).atan();
    let shifted = x - x0;
    ((x * x / xx).ln() + atan * (2.0 * b / q)
        - ((shifted * shifted / xx).ln() + atan * (2.0 * (b + 2.0 * x0) / q)) * (b * x0 / xx0))
        * a
}

fn vwn5_volume(ra: Dual64, rb: Dual64) -> Dual64 {
    let rho = ra + rb;
    let x = wigner_seitz(rho).sqrt();
    let (up, down) = spin_fractions(ra, rb);
    let ec0 = vwn_channel(x, 0.0310907, -0.10498, 3.72744, 12.9352);
    let ec1 = vwn_channel(x, 0.015_545_35, -0.32500, 7.06042, 18.0578);
    let alpha = vwn_channel(x, -1.0 / (6.0 * PI * PI), -0.004_758_4, 1.13107, 13.0045);
    rho * interpolate(up, down, ec0, ec1, alpha)
}

/// PW92 `G(r_s)`.
fn pw92_g(rs: Dual64, a: f64, a1: f64, b: [f64; 4]) -> Dual64 {
    let s = rs.sqrt();
    let poly = s * b[0] + rs * b[1] + rs * s * b[2] + rs * rs * b[3];
    (rs * a1 + 1.0) * ((poly * (2.0 * a)).recip() + 1.0).ln() * (-2.0 * a)
}

fn pbe_correlation_volume(ra: Dual64, rb: Dual64, sigma: Dual64) -> Dual64 {
    let rho = ra + rb;
    let rs = wigner_seitz(rho);
    let (up, down) = spin_fractions(ra, rb);
    // The first constant is the one of the closed-shell functional in `pbe`.
    let ec0 = pw92_g(rs, 0.031091, 0.21370, [7.5957, 3.5876, 1.6382, 0.49294]);
    let ec1 = pw92_g(
        rs,
        0.015_545_35,
        0.20548,
        [14.1189, 6.1977, 3.3662, 0.62517],
    );
    let alpha = -pw92_g(rs, 0.0168869, 0.11125, [10.357, 3.6231, 0.88026, 0.49671]);
    let ec = interpolate(up, down, ec0, ec1, alpha);

    let gamma = (1.0 - 2.0f64.ln()) / (PI * PI);
    let phi = (up.powf(2.0 / 3.0) + down.powf(2.0 / 3.0)) * 0.5;
    let gphi3 = phi.powi(3) * gamma;
    let kf = (rho * (3.0 * PI * PI)).cbrt();
    // t² = |∇ρ|² / (2 φ k_s ρ)², k_s² = 4 k_F / π.
    let t2 = sigma / (phi * phi * kf * rho * rho * (16.0 / PI));
    let a = ((-ec / gphi3).exp() - 1.0).recip() * (BETA / gamma);
    let at2 = a * t2;
    let fraction = t2 * (at2 + 1.0) / (at2 + 1.0 + at2 * at2);
    rho * (ec + gphi3 * (fraction * (BETA / gamma) + 1.0).ln())
}

/// Value and gradient of `f` with respect to its `N` arguments.
fn gradient<const N: usize>(f: impl Fn([Dual64; N]) -> Dual64, x: [f64; N]) -> (f64, [f64; N]) {
    let mut value = 0.0;
    let mut out = [0.0; N];
    for k in 0..N {
        let mut args = x.map(Dual64::from_re);
        args[k] = args[k].derivative();
        let result = f(args);
        value = result.re;
        out[k] = result.eps;
    }
    (value, out)
}

/// Spin-polarised Slater exchange plus VWN-5 correlation.
pub fn svwn_spin(rho_a: f64, rho_b: f64) -> SpinXc {
    let rho = rho_a + rho_b;
    if rho < 1e-20 {
        return SpinXc::default();
    }
    let (ec, vc) = gradient(|[a, b]| vwn5_volume(a, b), [rho_a, rho_b]);
    // E_x[ρα, ρβ] = (E_x[2ρα] + E_x[2ρβ]) / 2.
    let (exa, vxa) = slater_exchange(2.0 * rho_a);
    let (exb, vxb) = slater_exchange(2.0 * rho_b);
    SpinXc {
        exc: (ec + rho_a * exa + rho_b * exb) / rho,
        v_rho: [vxa + vc[0], vxb + vc[1]],
        ..SpinXc::default()
    }
}

/// Spin-polarised PBE.
///
/// `sigma_aa`, `sigma_bb` are `|∇ρ_σ|²` and `sigma_total` is
/// `|∇ρ_α + ∇ρ_β|²`.
pub fn pbe_spin(rho_a: f64, rho_b: f64, sigma_aa: f64, sigma_bb: f64, sigma_total: f64) -> SpinXc {
    let rho = rho_a + rho_b;
    // Below this density the A(ε_c) term loses all its digits; the closed-shell
    // functional handles it and the point carries no weight.
    if rho < 1e-14 {
        let (exc, v, vs) = pbe_with_exchange_scale(rho, sigma_total, 1.0);
        return SpinXc {
            exc,
            v_rho: [v; 2],
            v_sigma_same: [0.0; 2],
            v_sigma_total: vs,
        };
    }
    let (ec, vc) = gradient(
        |[a, b, s]| pbe_correlation_volume(a, b, s),
        [rho_a, rho_b, sigma_total],
    );
    let exchange = |r: f64, s: f64| {
        if r < 1e-20 {
            (0.0, 0.0, 0.0)
        } else {
            pbe_exchange(2.0 * r, 4.0 * s)
        }
    };
    let (exa, vxa, vsa) = exchange(rho_a, sigma_aa);
    let (exb, vxb, vsb) = exchange(rho_b, sigma_bb);
    SpinXc {
        exc: (ec + rho_a * exa + rho_b * exb) / rho,
        v_rho: [vxa + vc[0], vxb + vc[1]],
        v_sigma_same: [2.0 * vsa, 2.0 * vsb],
        v_sigma_total: vc[2],
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type Point = (f64, f64, [f64; 3], [f64; 3]);
    const POINTS: [Point; 3] = [
        (0.3, 0.1, [0.2, 0.05, 0.1], [-0.05, 0.1, 0.02]),
        (0.02, 0.0195, [0.01, 0.0, 0.01], [0.01, 0.002, 0.0]),
        (1.5, 0.2, [1.0, 2.0, 0.0], [0.1, -0.2, 0.3]),
    ];

    fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
        a.iter().zip(b).map(|(x, y)| x * y).sum()
    }

    fn close(a: f64, b: f64, tol: f64) {
        assert!((a - b).abs() < tol, "{a} vs {b}");
    }

    #[test]
    fn svwn_spin_matches_libxc() {
        let expected = [
            (-0.63377899, -0.88493822, -0.67664091),
            (-0.2982488, -0.39006458, -0.38802672),
            (-1.06312356, -1.47325342, -0.88847089),
        ];
        for ((ra, rb, _, _), (e, va, vb)) in POINTS.into_iter().zip(expected) {
            let xc = svwn_spin(ra, rb);
            close(xc.exc, e, 2e-6);
            close(xc.v_rho[0], va, 2e-6);
            close(xc.v_rho[1], vb, 2e-6);
        }
    }

    #[test]
    fn pbe_spin_matches_libxc() {
        let expected = [
            (
                -0.635881,
                [-0.88322875, -0.6670242],
                [-0.00355404, 0.02597723, -0.05568258],
            ),
            (
                -0.29912696,
                [-0.38687569, -0.38804732],
                [-0.30531681, 0.55546666, -0.34148483],
            ),
            (
                -1.06606093,
                [-1.47010888, -0.86580121],
                [-0.00034358, 0.00316894, -0.02468265],
            ),
        ];
        for ((ra, rb, ga, gb), (e, v, vs)) in POINTS.into_iter().zip(expected) {
            let total = [ga[0] + gb[0], ga[1] + gb[1], ga[2] + gb[2]];
            let xc = pbe_spin(ra, rb, dot(ga, ga), dot(gb, gb), dot(total, total));
            close(xc.exc, e, 3e-6);
            close(xc.v_rho[0], v[0], 3e-6);
            close(xc.v_rho[1], v[1], 3e-6);
            // libxc differentiates with respect to σ_αα, σ_αβ, σ_ββ.
            close(xc.v_sigma_same[0] + xc.v_sigma_total, vs[0], 3e-5);
            close(2.0 * xc.v_sigma_total, vs[1], 3e-5);
            close(xc.v_sigma_same[1] + xc.v_sigma_total, vs[2], 3e-5);
        }
    }

    #[test]
    fn unpolarised_limit_is_the_closed_shell_functional() {
        let xc = pbe_spin(0.2, 0.2, 0.01, 0.01, 0.04);
        let (exc, v, vs) = super::super::pbe::pbe(0.4, 0.04);
        close(xc.exc, exc, 1e-12);
        close(xc.v_rho[0], v, 1e-6);
        close(xc.v_rho[1], v, 1e-6);
        // ∂/∂|∇ρ|² with ∇ρ_α = ∇ρ_β = ∇ρ/2.
        close(0.5 * xc.v_sigma_same[0] + xc.v_sigma_total, vs, 1e-6);
        // A fully polarised point is finite.
        let polarised = pbe_spin(0.1, 0.0, 0.01, 0.0, 0.01);
        assert!(polarised.exc.is_finite() && polarised.v_rho[1].is_finite());
    }
}
