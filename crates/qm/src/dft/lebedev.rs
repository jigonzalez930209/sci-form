//! Lebedev angular quadrature grids.
//!
//! Provides pre-computed Lebedev points on the unit sphere for numerical
//! integration of angular components.

/// A Lebedev angular quadrature point: (direction [x,y,z] on unit sphere, weight).
type AngularPoint = ([f64; 3], f64);

/// Smallest available Lebedev rule with at least `n_target` points (6, 26, 50,
/// 110, 302 or 590; the last one for anything larger).
///
/// Returns points as (unit direction, weight) pairs.
/// Weights sum to 4π.
pub fn lebedev_grid(n_target: usize) -> Vec<AngularPoint> {
    if n_target <= 6 {
        lebedev_6()
    } else if n_target <= 26 {
        lebedev_26()
    } else if n_target <= 50 {
        lebedev_50()
    } else if n_target <= 110 {
        lebedev_110()
    } else if n_target <= 302 {
        lebedev_302()
    } else {
        lebedev_590()
    }
}

/// 6-point Lebedev grid (octahedral vertices).
fn lebedev_6() -> Vec<AngularPoint> {
    let w = 4.0 * std::f64::consts::PI / 6.0;
    vec![
        ([1.0, 0.0, 0.0], w),
        ([-1.0, 0.0, 0.0], w),
        ([0.0, 1.0, 0.0], w),
        ([0.0, -1.0, 0.0], w),
        ([0.0, 0.0, 1.0], w),
        ([0.0, 0.0, -1.0], w),
    ]
}

/// Octahedral orbits of the Lebedev–Laikov construction. `weight` is the
/// normalised weight (the full grid sums to 1); points are scaled by 4π.
mod orbit {
    use super::AngularPoint;

    const FOUR_PI: f64 = 4.0 * std::f64::consts::PI;

    /// (±1, 0, 0) and permutations: 6 points.
    pub fn a1(weight: f64, out: &mut Vec<AngularPoint>) {
        for axis in 0..3 {
            for sign in [1.0, -1.0] {
                let mut p = [0.0; 3];
                p[axis] = sign;
                out.push((p, FOUR_PI * weight));
            }
        }
    }

    /// (0, ±1/√2, ±1/√2) and permutations: 12 points.
    pub fn a2(weight: f64, out: &mut Vec<AngularPoint>) {
        let e = std::f64::consts::FRAC_1_SQRT_2;
        for zero in 0..3 {
            let (i, j) = ((zero + 1) % 3, (zero + 2) % 3);
            for si in [e, -e] {
                for sj in [e, -e] {
                    let mut p = [0.0; 3];
                    p[i] = si;
                    p[j] = sj;
                    out.push((p, FOUR_PI * weight));
                }
            }
        }
    }

    /// (±1/√3, ±1/√3, ±1/√3): 8 points.
    pub fn a3(weight: f64, out: &mut Vec<AngularPoint>) {
        let c = 1.0 / 3.0f64.sqrt();
        for sx in [c, -c] {
            for sy in [c, -c] {
                for sz in [c, -c] {
                    out.push(([sx, sy, sz], FOUR_PI * weight));
                }
            }
        }
    }

    /// (±l, ±l, ±m) with m = √(1 − 2l²) and permutations: 24 points.
    pub fn bk(l: f64, weight: f64, out: &mut Vec<AngularPoint>) {
        let m = (1.0 - 2.0 * l * l).sqrt();
        for odd in 0..3 {
            for s0 in [1.0, -1.0] {
                for s1 in [1.0, -1.0] {
                    for s2 in [1.0, -1.0] {
                        let mut p = [l * s0, l * s1, l * s2];
                        p[odd] = m * [s0, s1, s2][odd];
                        out.push((p, FOUR_PI * weight));
                    }
                }
            }
        }
    }

    /// (±p, ±q, 0) with q = √(1 − p²) and permutations: 24 points.
    pub fn ck(p: f64, weight: f64, out: &mut Vec<AngularPoint>) {
        let q = (1.0 - p * p).sqrt();
        for zero in 0..3 {
            let (i, j) = ((zero + 1) % 3, (zero + 2) % 3);
            for (u, v) in [(p, q), (q, p)] {
                for su in [1.0, -1.0] {
                    for sv in [1.0, -1.0] {
                        let mut point = [0.0; 3];
                        point[i] = u * su;
                        point[j] = v * sv;
                        out.push((point, FOUR_PI * weight));
                    }
                }
            }
        }
    }

    /// (±a, ±b, ±c) with c = √(1 − a² − b²) and permutations: 48 points.
    pub fn dk(a: f64, b: f64, weight: f64, out: &mut Vec<AngularPoint>) {
        let c = (1.0 - a * a - b * b).sqrt();
        for [x, y, z] in [
            [a, b, c],
            [a, c, b],
            [b, a, c],
            [b, c, a],
            [c, a, b],
            [c, b, a],
        ] {
            for signs in 0..8 {
                let sign = |bit: u32| if signs >> bit & 1 == 0 { 1.0 } else { -1.0 };
                out.push(([sign(0) * x, sign(1) * y, sign(2) * z], weight * FOUR_PI));
            }
        }
    }
}

/// 26-point Lebedev grid (degree 7): axes, edge midpoints, cube vertices.
fn lebedev_26() -> Vec<AngularPoint> {
    let mut pts = Vec::with_capacity(26);
    orbit::a1(1.0 / 21.0, &mut pts);
    orbit::a2(4.0 / 105.0, &mut pts);
    orbit::a3(9.0 / 280.0, &mut pts);
    pts
}

/// 50-point Lebedev–Laikov grid (degree 11), generators as in PySCF
/// `LebedevGrid.MakeAngularGrid(50)`.
#[rustfmt::skip]
fn lebedev_50() -> Vec<AngularPoint> {
    let mut pts = Vec::with_capacity(50);
    orbit::a1(0.012_698_412_698_412_7, &mut pts);
    orbit::a2(0.022_574_955_908_289_24, &mut pts);
    orbit::a3(0.021_093_75, &mut pts);
    orbit::bk(0.301_511_344_577_763_6, 0.020_173_335_537_918_87, &mut pts);
    pts
}

/// 110-point Lebedev–Laikov grid (degree 17).
///
/// Generators from Lebedev & Laikov, *Dokl. Math.* **1999**, 59, 477
/// (`LD0110`), checked against PySCF `gen_grid.MakeAngularGrid(110)`.
fn lebedev_110() -> Vec<AngularPoint> {
    let mut pts = Vec::with_capacity(110);
    orbit::a1(0.003_828_270_494_937_162, &mut pts);
    orbit::a3(0.009_793_737_512_487_512, &mut pts);
    orbit::bk(0.185_115_635_344_736_2, 0.008_211_737_283_191_111, &mut pts);
    orbit::bk(0.690_421_048_382_292_2, 0.009_942_814_891_178_103, &mut pts);
    orbit::bk(0.395_689_473_055_941_9, 0.009_595_471_336_070_963, &mut pts);
    orbit::ck(0.478_369_028_812_150_2, 0.009_694_996_361_663_028, &mut pts);
    pts
}

/// 302-point Lebedev–Laikov grid (degree 29), generators as in PySCF
/// `LebedevGrid.MakeAngularGrid(302)`.
#[rustfmt::skip]
fn lebedev_302() -> Vec<AngularPoint> {
    let mut pts = Vec::with_capacity(302);
    orbit::a1(0.000_854_591_172_512_814_8, &mut pts);
    orbit::a3(0.003_599_119_285_025_571, &mut pts);
    orbit::bk(0.096_183_085_226_147_84, 0.002_352_101_413_689_164, &mut pts);
    orbit::bk(0.701_176_641_608_954_5, 0.003_650_045_807_677_255, &mut pts);
    orbit::bk(0.221_964_523_629_417_8, 0.003_108_953_122_413_675, &mut pts);
    orbit::bk(0.351_564_034_557_010_5, 0.003_449_788_424_305_883, &mut pts);
    orbit::bk(0.656_632_941_021_961_2, 0.003_604_822_601_419_882, &mut pts);
    orbit::bk(0.472_905_413_258_100_5, 0.003_576_729_661_743_367, &mut pts);
    orbit::ck(0.264_415_288_706_066_3, 0.002_982_344_963_171_804, &mut pts);
    orbit::ck(0.571_895_589_187_896_1, 0.003_600_820_932_216_46, &mut pts);
    orbit::dk(0.123_354_853_258_332_7, 0.412_772_408_316_853_1, 0.003_392_312_205_006_17, &mut pts);
    orbit::dk(0.251_003_475_177_046_5, 0.544_867_737_258_077_4, 0.003_571_540_554_273_387, &mut pts);
    pts
}

/// 590-point Lebedev–Laikov grid (degree 41), generators as in PySCF
/// `LebedevGrid.MakeAngularGrid(590)`.
#[rustfmt::skip]
fn lebedev_590() -> Vec<AngularPoint> {
    let mut pts = Vec::with_capacity(590);
    orbit::a1(0.000_309_512_129_530_618_7, &mut pts);
    orbit::a3(0.001_852_379_698_597_489, &mut pts);
    orbit::bk(0.060_950_341_155_071_96, 0.000_976_433_116_505_105, &mut pts);
    orbit::bk(0.704_095_493_822_746_9, 0.001_871_790_639_277_744, &mut pts);
    orbit::bk(0.145_903_644_915_776_3, 0.001_384_737_234_851_692, &mut pts);
    orbit::bk(0.238_473_670_142_188_7, 0.001_617_210_647_254_411, &mut pts);
    orbit::bk(0.680_774_406_645_524_4, 0.001_858_812_585_438_317, &mut pts);
    orbit::bk(0.331_792_073_647_212_3, 0.001_749_564_657_281_154, &mut pts);
    orbit::bk(0.421_576_178_401_096_7, 0.001_818_471_778_162_769, &mut pts);
    orbit::bk(0.637_254_693_925_875_2, 0.001_852_028_828_296_213, &mut pts);
    orbit::bk(0.504_441_970_780_035_8, 0.001_846_715_956_151_242, &mut pts);
    orbit::ck(0.172_478_200_990_772_4, 0.001_300_321_685_886_048, &mut pts);
    orbit::ck(0.396_475_534_819_985_8, 0.001_705_153_996_395_864, &mut pts);
    orbit::ck(0.611_684_344_200_987_6, 0.001_857_161_196_774_078, &mut pts);
    orbit::dk(0.082_130_215_819_325_11, 0.277_867_319_058_624_4, 0.001_555_213_603_396_808, &mut pts);
    orbit::dk(0.089_992_058_420_748_76, 0.503_356_427_107_511_7, 0.001_802_239_128_008_525, &mut pts);
    orbit::dk(0.172_079_522_565_687_8, 0.379_103_540_769_556_3, 0.001_713_904_507_106_709, &mut pts);
    orbit::dk(0.181_664_084_036_020_9, 0.598_412_649_788_538, 0.001_849_830_560_443_66, &mut pts);
    orbit::dk(0.263_471_665_593_795, 0.474_239_284_255_198, 0.001_802_658_934_377_451, &mut pts);
    orbit::dk(0.351_828_092_773_351_9, 0.561_026_380_862_206, 0.001_842_866_472_905_286, &mut pts);
    pts
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lebedev_6_point_weights_sum_to_4pi() {
        let pts = lebedev_grid(6);
        let w_sum: f64 = pts.iter().map(|(_, w)| w).sum();
        assert!(
            (w_sum - 4.0 * std::f64::consts::PI).abs() < 1e-10,
            "6-point weights should sum to 4π, got {w_sum}"
        );
    }

    #[test]
    fn lebedev_26_point_weights_sum_to_4pi() {
        let pts = lebedev_grid(26);
        let w_sum: f64 = pts.iter().map(|(_, w)| w).sum();
        assert!(
            (w_sum - 4.0 * std::f64::consts::PI).abs() < 1e-10,
            "26-point weights should sum to 4π, got {w_sum}"
        );
    }

    #[test]
    fn lebedev_points_are_on_unit_sphere() {
        let pts = lebedev_grid(110);
        for (xyz, _) in &pts {
            let r = (xyz[0] * xyz[0] + xyz[1] * xyz[1] + xyz[2] * xyz[2]).sqrt();
            assert!(
                (r - 1.0).abs() < 1e-10,
                "point should lie on unit sphere, r={r}"
            );
        }
    }

    /// ∫ x^a y^b z^c dΩ over the unit sphere.
    fn sphere_monomial(a: u32, b: u32, c: u32) -> f64 {
        if a % 2 == 1 || b % 2 == 1 || c % 2 == 1 {
            return 0.0;
        }
        let double_factorial = |n: i64| (1..=n).rev().step_by(2).map(|k| k as f64).product::<f64>();
        let (a, b, c) = (a as i64, b as i64, c as i64);
        4.0 * std::f64::consts::PI
            * double_factorial(a - 1)
            * double_factorial(b - 1)
            * double_factorial(c - 1)
            / double_factorial(a + b + c + 1)
    }

    fn assert_exact_to_degree(n_points: usize, degree: u32) {
        let grid = lebedev_grid(n_points);
        assert_eq!(grid.len(), n_points);
        for a in 0..=degree {
            for b in 0..=(degree - a) {
                for c in 0..=(degree - a - b) {
                    let quadrature: f64 = grid
                        .iter()
                        .map(|(p, w)| {
                            w * p[0].powi(a as i32) * p[1].powi(b as i32) * p[2].powi(c as i32)
                        })
                        .sum();
                    let exact = sphere_monomial(a, b, c);
                    assert!(
                        (quadrature - exact).abs() < 1e-12,
                        "{n_points}-point grid, x^{a} y^{b} z^{c}: {quadrature} vs {exact}"
                    );
                }
            }
        }
    }

    #[test]
    fn lebedev_grids_integrate_monomials_exactly() {
        assert_exact_to_degree(6, 3);
        assert_exact_to_degree(26, 7);
        assert_exact_to_degree(50, 11);
        assert_exact_to_degree(110, 17);
        assert_exact_to_degree(302, 29);
        assert_exact_to_degree(590, 41);
    }

    #[test]
    fn higher_order_has_more_points() {
        let p6 = lebedev_grid(6);
        let p26 = lebedev_grid(26);
        let p110 = lebedev_grid(110);
        assert!(p26.len() > p6.len());
        assert!(p110.len() > p26.len());
    }
}
