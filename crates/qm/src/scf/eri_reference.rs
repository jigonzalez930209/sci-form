//! Electron repulsion integrals one at a time, from the Obara-Saika recurrence.
//!
//! Slow and independent of [`super::eri_engine`], which the tests compare with it.

use std::collections::HashMap;
use std::f64::consts::PI;

use super::basis::BasisFunction;
use super::gaussian_integrals::{boys_function, distance_squared, gaussian_product_center};

/// Contracted ERI between four basis functions.
pub(super) fn contracted_eri(
    bf_a: &BasisFunction,
    bf_b: &BasisFunction,
    bf_c: &BasisFunction,
    bf_d: &BasisFunction,
) -> f64 {
    let mut eri = 0.0;

    for pa in &bf_a.primitives {
        let na = BasisFunction::normalization(
            pa.alpha,
            bf_a.angular[0],
            bf_a.angular[1],
            bf_a.angular[2],
        );
        for pb in &bf_b.primitives {
            let nb = BasisFunction::normalization(
                pb.alpha,
                bf_b.angular[0],
                bf_b.angular[1],
                bf_b.angular[2],
            );
            for pc in &bf_c.primitives {
                let nc = BasisFunction::normalization(
                    pc.alpha,
                    bf_c.angular[0],
                    bf_c.angular[1],
                    bf_c.angular[2],
                );
                for pd in &bf_d.primitives {
                    let nd = BasisFunction::normalization(
                        pd.alpha,
                        bf_d.angular[0],
                        bf_d.angular[1],
                        bf_d.angular[2],
                    );

                    let prim_eri = eri_primitive(
                        pa.alpha,
                        &bf_a.center,
                        bf_a.angular,
                        pb.alpha,
                        &bf_b.center,
                        bf_b.angular,
                        pc.alpha,
                        &bf_c.center,
                        bf_c.angular,
                        pd.alpha,
                        &bf_d.center,
                        bf_d.angular,
                    );

                    eri += na
                        * pa.coefficient
                        * nb
                        * pb.coefficient
                        * nc
                        * pc.coefficient
                        * nd
                        * pd.coefficient
                        * prim_eri;
                }
            }
        }
    }

    eri
}

/// ERI between four primitive Gaussians.
pub(super) fn eri_primitive(
    alpha: f64,
    center_a: &[f64; 3],
    la: [u32; 3],
    beta: f64,
    center_b: &[f64; 3],
    lb: [u32; 3],
    gamma: f64,
    center_c: &[f64; 3],
    lc: [u32; 3],
    delta: f64,
    center_d: &[f64; 3],
    ld: [u32; 3],
) -> f64 {
    let p = alpha + beta;
    let q = gamma + delta;
    let alpha_pq = p * q / (p + q);

    let mu_ab = alpha * beta / p;
    let mu_cd = gamma * delta / q;

    let ab2 = distance_squared(center_a, center_b);
    let cd2 = distance_squared(center_c, center_d);

    let px = gaussian_product_center(alpha, center_a[0], beta, center_b[0]);
    let py = gaussian_product_center(alpha, center_a[1], beta, center_b[1]);
    let pz = gaussian_product_center(alpha, center_a[2], beta, center_b[2]);

    let qx = gaussian_product_center(gamma, center_c[0], delta, center_d[0]);
    let qy = gaussian_product_center(gamma, center_c[1], delta, center_d[1]);
    let qz = gaussian_product_center(gamma, center_c[2], delta, center_d[2]);

    let pq2 = (px - qx).powi(2) + (py - qy).powi(2) + (pz - qz).powi(2);

    let prefactor = 2.0 * PI.powf(2.5) / (p * q * (p + q).sqrt());
    let k_ab = (-mu_ab * ab2).exp();
    let k_cd = (-mu_cd * cd2).exp();
    let pref = prefactor * k_ab * k_cd;
    let t = alpha_pq * pq2;

    let p_vec = [px, py, pz];
    let q_vec = [qx, qy, qz];
    let w = [
        gaussian_product_center(p, px, q, qx),
        gaussian_product_center(p, py, q, qy),
        gaussian_product_center(p, pz, q, qz),
    ];

    let ctx = OsCtx {
        a: *center_a,
        b: *center_b,
        c: *center_c,
        d: *center_d,
        p: p_vec,
        q: q_vec,
        w,
        zeta: p,
        eta: q,
        rho: alpha_pq,
        pref,
        t,
    };
    let mut cache = HashMap::new();
    os_cartesian(&ctx, la, lb, lc, ld, 0, &mut cache)
}

/// Shared geometry for the Obara–Saika Cartesian ERI recurrence.
struct OsCtx {
    a: [f64; 3],
    b: [f64; 3],
    c: [f64; 3],
    d: [f64; 3],
    p: [f64; 3],
    q: [f64; 3],
    w: [f64; 3],
    zeta: f64,
    eta: f64,
    rho: f64,
    pref: f64,
    t: f64,
}

#[inline]
fn dec(l: [u32; 3], axis: usize) -> [u32; 3] {
    let mut out = l;
    out[axis] -= 1;
    out
}

#[inline]
fn pack_os_key(la: [u32; 3], lb: [u32; 3], lc: [u32; 3], ld: [u32; 3], m: u32) -> u64 {
    let pack = |l: [u32; 3], shift: u32| {
        (l[0] as u64) << shift | (l[1] as u64) << (shift + 4) | (l[2] as u64) << (shift + 8)
    };
    pack(la, 0) | pack(lb, 12) | pack(lc, 24) | pack(ld, 36) | (m as u64) << 48
}

/// Cartesian Obara–Saika ERI. Valid for s/p/d Cartesian Gaussians.
fn os_cartesian(
    ctx: &OsCtx,
    la: [u32; 3],
    lb: [u32; 3],
    lc: [u32; 3],
    ld: [u32; 3],
    m: u32,
    cache: &mut HashMap<u64, f64>,
) -> f64 {
    let key = pack_os_key(la, lb, lc, ld, m);
    if let Some(&hit) = cache.get(&key) {
        return hit;
    }
    let val = os_cartesian_uncached(ctx, la, lb, lc, ld, m, cache);
    cache.insert(key, val);
    val
}

fn os_cartesian_uncached(
    ctx: &OsCtx,
    la: [u32; 3],
    lb: [u32; 3],
    lc: [u32; 3],
    ld: [u32; 3],
    m: u32,
    cache: &mut HashMap<u64, f64>,
) -> f64 {
    let lsum = la[0]
        + la[1]
        + la[2]
        + lb[0]
        + lb[1]
        + lb[2]
        + lc[0]
        + lc[1]
        + lc[2]
        + ld[0]
        + ld[1]
        + ld[2];
    if lsum == 0 {
        return ctx.pref * boys_function(m, ctx.t);
    }

    let zeta_eta = ctx.zeta + ctx.eta;
    if let Some(i) = (0..3).find(|&i| la[i] > 0) {
        let lam = dec(la, i);
        let mut val = (ctx.p[i] - ctx.a[i]) * os_cartesian(ctx, lam, lb, lc, ld, m, cache)
            + (ctx.w[i] - ctx.p[i]) * os_cartesian(ctx, lam, lb, lc, ld, m + 1, cache);
        if lam[i] > 0 {
            val += lam[i] as f64 / (2.0 * ctx.zeta)
                * (os_cartesian(ctx, dec(lam, i), lb, lc, ld, m, cache)
                    - ctx.rho / ctx.zeta
                        * os_cartesian(ctx, dec(lam, i), lb, lc, ld, m + 1, cache));
        }
        if lb[i] > 0 {
            val += lb[i] as f64 / (2.0 * ctx.zeta)
                * (os_cartesian(ctx, lam, dec(lb, i), lc, ld, m, cache)
                    - ctx.rho / ctx.zeta
                        * os_cartesian(ctx, lam, dec(lb, i), lc, ld, m + 1, cache));
        }
        if lc[i] > 0 {
            val += lc[i] as f64 / (2.0 * zeta_eta)
                * os_cartesian(ctx, lam, lb, dec(lc, i), ld, m + 1, cache);
        }
        if ld[i] > 0 {
            val += ld[i] as f64 / (2.0 * zeta_eta)
                * os_cartesian(ctx, lam, lb, lc, dec(ld, i), m + 1, cache);
        }
        return val;
    }
    if let Some(i) = (0..3).find(|&i| lb[i] > 0) {
        let lbm = dec(lb, i);
        let mut val = (ctx.p[i] - ctx.b[i]) * os_cartesian(ctx, la, lbm, lc, ld, m, cache)
            + (ctx.w[i] - ctx.p[i]) * os_cartesian(ctx, la, lbm, lc, ld, m + 1, cache);
        if la[i] > 0 {
            val += la[i] as f64 / (2.0 * ctx.zeta)
                * (os_cartesian(ctx, dec(la, i), lbm, lc, ld, m, cache)
                    - ctx.rho / ctx.zeta
                        * os_cartesian(ctx, dec(la, i), lbm, lc, ld, m + 1, cache));
        }
        if lbm[i] > 0 {
            val += lbm[i] as f64 / (2.0 * ctx.zeta)
                * (os_cartesian(ctx, la, dec(lbm, i), lc, ld, m, cache)
                    - ctx.rho / ctx.zeta
                        * os_cartesian(ctx, la, dec(lbm, i), lc, ld, m + 1, cache));
        }
        if lc[i] > 0 {
            val += lc[i] as f64 / (2.0 * zeta_eta)
                * os_cartesian(ctx, la, lbm, dec(lc, i), ld, m + 1, cache);
        }
        if ld[i] > 0 {
            val += ld[i] as f64 / (2.0 * zeta_eta)
                * os_cartesian(ctx, la, lbm, lc, dec(ld, i), m + 1, cache);
        }
        return val;
    }
    if let Some(i) = (0..3).find(|&i| lc[i] > 0) {
        let lcm = dec(lc, i);
        let mut val = (ctx.q[i] - ctx.c[i]) * os_cartesian(ctx, la, lb, lcm, ld, m, cache)
            + (ctx.w[i] - ctx.q[i]) * os_cartesian(ctx, la, lb, lcm, ld, m + 1, cache);
        if lcm[i] > 0 {
            val += lcm[i] as f64 / (2.0 * ctx.eta)
                * (os_cartesian(ctx, la, lb, dec(lcm, i), ld, m, cache)
                    - ctx.rho / ctx.eta * os_cartesian(ctx, la, lb, dec(lcm, i), ld, m + 1, cache));
        }
        if ld[i] > 0 {
            val += ld[i] as f64 / (2.0 * ctx.eta)
                * (os_cartesian(ctx, la, lb, lcm, dec(ld, i), m, cache)
                    - ctx.rho / ctx.eta * os_cartesian(ctx, la, lb, lcm, dec(ld, i), m + 1, cache));
        }
        if la[i] > 0 {
            val += la[i] as f64 / (2.0 * zeta_eta)
                * os_cartesian(ctx, dec(la, i), lb, lcm, ld, m + 1, cache);
        }
        if lb[i] > 0 {
            val += lb[i] as f64 / (2.0 * zeta_eta)
                * os_cartesian(ctx, la, dec(lb, i), lcm, ld, m + 1, cache);
        }
        return val;
    }
    let i = (0..3)
        .find(|&i| ld[i] > 0)
        .expect("ld has angular momentum");
    let ldm = dec(ld, i);
    let mut val = (ctx.q[i] - ctx.d[i]) * os_cartesian(ctx, la, lb, lc, ldm, m, cache)
        + (ctx.w[i] - ctx.q[i]) * os_cartesian(ctx, la, lb, lc, ldm, m + 1, cache);
    if lc[i] > 0 {
        val += lc[i] as f64 / (2.0 * ctx.eta)
            * (os_cartesian(ctx, la, lb, dec(lc, i), ldm, m, cache)
                - ctx.rho / ctx.eta * os_cartesian(ctx, la, lb, dec(lc, i), ldm, m + 1, cache));
    }
    if ldm[i] > 0 {
        val += ldm[i] as f64 / (2.0 * ctx.eta)
            * (os_cartesian(ctx, la, lb, lc, dec(ldm, i), m, cache)
                - ctx.rho / ctx.eta * os_cartesian(ctx, la, lb, lc, dec(ldm, i), m + 1, cache));
    }
    if la[i] > 0 {
        val += la[i] as f64 / (2.0 * zeta_eta)
            * os_cartesian(ctx, dec(la, i), lb, lc, ldm, m + 1, cache);
    }
    if lb[i] > 0 {
        val += lb[i] as f64 / (2.0 * zeta_eta)
            * os_cartesian(ctx, la, dec(lb, i), lc, ldm, m + 1, cache);
    }
    val
}
