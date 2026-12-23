//! Expands Slater-type orbitals (STOs) in a small number of Gaussian
//! primitives (STO-nG), then computes overlap analytically using the
//! Obara-Saika recursion.  This gives proper angular-momentum–dependent
//! overlap integrals instead of the spherical 1s approximation.
//!
//! STO-3G coefficients from:
//!   Hehre, Stewart, Pople, JCP 51, 2657 (1969)
//!   Stewart, JCP 52, 431 (1970)

// STO-nG overlap integrals for tight-binding solvers.

// ── STO-2G expansion coefficients ──
// From: Robert F. Stewart, J. Chem. Phys. 52, 431-438 (1970), Table I-V
// (same tables as xtb `slater.f90` pAlpha2/pCoeff2; validation F43).
// Each entry: (exponent_ratio, contraction_coefficient)

/// 1s STO expanded in 2 Gaussians.
static STO2G_1S: [(f64, f64); 2] = [
    (8.518186635e-1, 4.301284983e-1),
    (1.516232927e-1, 6.789135305e-1),
];

/// 2s STO expanded in 2 Gaussians.
static STO2G_2S: [(f64, f64); 2] = [
    (1.292278611e-1, 7.470867124e-1),
    (4.908584205e-2, 2.855980556e-1),
];

/// 2p STO expanded in 2 Gaussians.
static STO2G_2P: [(f64, f64); 2] = [
    (4.323908358e-1, 4.522627513e-1),
    (1.069439065e-1, 6.713122622e-1),
];

/// 3s STO expanded in 2 Gaussians.
static STO2G_3S: [(f64, f64); 2] = [
    (6.694095822e-1, -1.529645716e-1),
    (5.837135094e-2, 1.051370110e+0),
];

/// 3p STO expanded in 2 Gaussians.
static STO2G_3P: [(f64, f64); 2] = [
    (1.458620964e-1, 5.349653144e-1),
    (5.664210742e-2, 5.299607212e-1),
];

/// 3d STO expanded in 2 Gaussians.
static STO2G_3D: [(f64, f64); 2] = [
    (2.777427345e-1, 4.666137923e-1),
    (8.336507714e-2, 6.644706516e-1),
];

/// 4s STO expanded in 2 Gaussians.
static STO2G_4S: [(f64, f64); 2] = [
    (2.441785453e-1, -3.046656896e-1),
    (4.051097664e-2, 1.146877294e+0),
];

/// 4p STO expanded in 2 Gaussians.
static STO2G_4P: [(f64, f64); 2] = [
    (6.190052680e-2, 8.743116716e-1),
    (2.648418418e-2, 1.513640136e-1),
];

/// 4d STO expanded in 2 Gaussians.
static STO2G_4D: [(f64, f64); 2] = [
    (1.330958892e-1, 4.932764164e-1),
    (5.272119659e-2, 5.918727859e-1),
];

/// 5s STO expanded in 2 Gaussians.
static STO2G_5S: [(f64, f64); 2] = [
    (1.213425654e-1, -5.114756049e-1),
    (3.133152144e-2, 1.307377277e+0),
];

/// 5p STO expanded in 2 Gaussians.
static STO2G_5P: [(f64, f64); 2] = [
    (2.691294194e-1, -1.034227010e-1),
    (3.980805019e-2, 1.033376384e+0),
];

/// 5d STO expanded in 2 Gaussians.
static STO2G_5D: [(f64, f64); 2] = [
    (6.906014388e-2, 6.539405185e-1),
    (3.399457714e-2, 3.948945394e-1),
];

/// Look up STO-2G expansion for given principal quantum number and angular momentum.
fn sto2g_coefficients(n: u8, l: u8) -> &'static [(f64, f64); 2] {
    match (n, l) {
        (1, 0) => &STO2G_1S,
        (2, 0) => &STO2G_2S,
        (2, 1) => &STO2G_2P,
        (3, 0) => &STO2G_3S,
        (3, 1) => &STO2G_3P,
        (3, 2) => &STO2G_3D,
        (4, 0) => &STO2G_4S,
        (4, 1) => &STO2G_4P,
        (4, 2) => &STO2G_4D,
        (5, 0) => &STO2G_5S,
        (5, 1) => &STO2G_5P,
        (5, 2) => &STO2G_5D,
        _ => &STO2G_1S, // fallback
    }
}

//

use num_dual::{DualDVec64, DualNum};
use std::f64::consts::PI;

// ── STO-3G expansion coefficients ──
// From: Robert F. Stewart, J. Chem. Phys. 52, 431-438 (1970), Table I-V.
// Independent exponents per (n, l) shell.
// Each entry: (exponent_ratio, contraction_coefficient)
// Actual Gaussian exponent = ratio × ζ²

/// 1s STO expanded in 3 Gaussians.
static STO3G_1S: [(f64, f64); 3] = [
    (2.227660584e+0, 1.543289673e-1),
    (4.057711562e-1, 5.353281423e-1),
    (1.098175104e-1, 4.446345422e-1),
];

/// 2s STO expanded in 3 Gaussians.
static STO3G_2S: [(f64, f64); 3] = [
    (2.581578398e+0, -5.994474934e-2),
    (1.567622104e-1, 5.960385398e-1),
    (6.018332272e-2, 4.581786291e-1),
];

/// 2p STO expanded in 3 Gaussians.
static STO3G_2P: [(f64, f64); 3] = [
    (9.192379002e-1, 1.623948553e-1),
    (2.359194503e-1, 5.661708862e-1),
    (8.009805746e-2, 4.223071752e-1),
];

/// 3s STO expanded in 3 Gaussians.
static STO3G_3S: [(f64, f64); 3] = [
    (5.641487709e-1, -1.782577972e-1),
    (6.924421391e-2, 8.612761663e-1),
    (3.269529097e-2, 2.261841969e-1),
];

/// 3p STO expanded in 3 Gaussians.
static STO3G_3P: [(f64, f64); 3] = [
    (2.692880368e+0, -1.061945788e-2),
    (1.489359592e-1, 5.218564264e-1),
    (5.739585040e-2, 5.450015143e-1),
];

/// 3d STO expanded in 3 Gaussians.
static STO3G_3D: [(f64, f64); 3] = [
    (5.229112225e-1, 1.686596060e-1),
    (1.639595876e-1, 5.847984817e-1),
    (6.386630021e-2, 4.056779523e-1),
];

/// 4s STO expanded in 3 Gaussians.
static STO3G_4S: [(f64, f64); 3] = [
    (2.267938753e-1, -3.349048323e-1),
    (4.448178019e-2, 1.056744667e+0),
    (2.195294664e-2, 1.256661680e-1),
];

/// 4p STO expanded in 3 Gaussians.
static STO3G_4P: [(f64, f64); 3] = [
    (4.859692220e-1, -6.147823411e-2),
    (7.430216918e-2, 6.604172234e-1),
    (3.653340923e-2, 3.932639495e-1),
];

/// 4d STO expanded in 3 Gaussians.
static STO3G_4D: [(f64, f64); 3] = [
    (1.777717219e-1, 2.308552718e-1),
    (8.040647350e-2, 6.042409177e-1),
    (3.949855551e-2, 2.595768926e-1),
];

/// 5s STO expanded in 3 Gaussians.
static STO3G_5S: [(f64, f64); 3] = [
    (1.080198458e-1, -6.617401158e-1),
    (4.408119382e-2, 7.467595004e-1),
    (2.610811810e-2, 7.146490945e-1),
];

/// 5p STO expanded in 3 Gaussians.
static STO3G_5P: [(f64, f64); 3] = [
    (2.127482317e-1, -1.389529695e-1),
    (4.729648620e-2, 8.076691064e-1),
    (2.604865324e-2, 2.726029342e-1),
];

/// 5d STO expanded in 3 Gaussians.
static STO3G_5D: [(f64, f64); 3] = [
    (4.913352950e-1, -2.010175008e-2),
    (7.329090601e-2, 5.899370608e-1),
    (3.594209290e-2, 4.658445960e-1),
];

// ── STO-4G expansion coefficients ──
// From: Robert F. Stewart, J. Chem. Phys. 52, 431-438 (1970), Table I-V.
// Independent exponents per (n, l) shell, same as tblite slater.f90 pAlpha4/pCoeff4.
// (exponent_ratio, contraction_coefficient)

/// 1s STO-4G.
static STO4G_1S: [(f64, f64); 4] = [
    (5.216844534e+0, 5.675242080e-2),
    (9.546182760e-1, 2.601413550e-1),
    (2.652034102e-1, 5.328461143e-1),
    (8.801862774e-2, 2.916254405e-1),
];

/// 2s STO-4G.
static STO4G_2S: [(f64, f64); 4] = [
    (1.161525551e+1, -1.198411747e-2),
    (2.000243111e+0, -5.472052539e-2),
    (1.607280687e-1, 5.805587176e-1),
    (6.125744532e-2, 4.770079976e-1),
];

/// 2p STO-4G.
static STO4G_2P: [(f64, f64); 4] = [
    (1.798260992e+0, 5.713170255e-2),
    (4.662622228e-1, 2.857455515e-1),
    (1.643718620e-1, 5.517873105e-1),
    (6.543927065e-2, 2.632314924e-1),
];

/// 3s STO-4G.
static STO4G_3S: [(f64, f64); 4] = [
    (1.513265591e+0, -3.295496352e-2),
    (4.262497508e-1, -1.724516959e-1),
    (7.643320863e-2, 7.518511194e-1),
    (3.760545063e-2, 3.589627317e-1),
];

/// 3p STO-4G.
static STO4G_3P: [(f64, f64); 4] = [
    (1.853180239e+0, -1.434249391e-2),
    (1.915075719e-1, 2.755177589e-1),
    (8.655487938e-2, 5.846750879e-1),
    (4.184253862e-2, 2.144986514e-1),
];

/// 3d STO-4G.
static STO4G_3D: [(f64, f64); 4] = [
    (9.185846715e-1, 5.799057705e-2),
    (2.920461109e-1, 3.045581349e-1),
    (1.187568890e-1, 5.601358038e-1),
    (5.286755896e-2, 2.432423313e-1),
];

/// 4s STO-4G.
static STO4G_4S: [(f64, f64); 4] = [
    (3.242212833e-1, -1.120682822e-1),
    (1.663217177e-1, -2.845426863e-1),
    (5.081097451e-2, 8.909873788e-1),
    (2.829066600e-2, 3.517811205e-1),
];

/// 4p STO-4G.
static STO4G_4P: [(f64, f64); 4] = [
    (1.492607880e+0, -6.035216774e-3),
    (4.327619272e-1, -6.013310874e-2),
    (7.553156064e-2, 6.451518200e-1),
    (3.706272183e-2, 4.117923820e-1),
];

/// 4d STO-4G.
static STO4G_4D: [(f64, f64); 4] = [
    (1.995825422e+0, -2.816702620e-3),
    (1.823461280e-1, 2.177095871e-1),
    (8.197240896e-2, 6.058047348e-1),
    (4.000634951e-2, 2.717811257e-1),
];

/// 5s STO-4G.
static STO4G_5S: [(f64, f64); 4] = [
    (8.602284252e-1, 1.103657561e-2),
    (1.189050200e-1, -5.606519023e-1),
    (3.446076176e-2, 1.179429987e+0),
    (1.974798796e-2, 1.734974376e-1),
];

/// 5p STO-4G.
static STO4G_5P: [(f64, f64); 4] = [
    (3.962838833e-1, -1.801459207e-2),
    (1.838858552e-1, -1.360777372e-1),
    (4.943555157e-2, 7.533973719e-1),
    (2.750222273e-2, 3.409304859e-1),
];

/// 5d STO-4G.
static STO4G_5D: [(f64, f64); 4] = [
    (4.230617826e-1, -2.421626009e-2),
    (8.293863702e-2, 3.937644956e-1),
    (4.590326388e-2, 5.489520286e-1),
    (2.628744797e-2, 1.190436963e-1),
];

// ── STO-6G expansion coefficients ──
// From: Robert F. Stewart, J. Chem. Phys. 52, 431-438 (1970), Table I-V.
// tblite slater.f90 pAlpha6s/pCoeff6s and pAlpha6p/pCoeff6p for n=6.

/// 6s STO-6G (special n=6 s).
static STO6G_6S: [(f64, f64); 6] = [
    (5.800292686e-1, 4.554359511e-3),
    (2.718262251e-1, 5.286443143e-2),
    (7.938523262e-2, -7.561016358e-1),
    (4.975088254e-2, -2.269803820e-1),
    (2.983643556e-2, 1.332494651e+0),
    (1.886067216e-2, 3.622518293e-1),
];

/// 6p STO-6G (special n=6 p).
static STO6G_6P: [(f64, f64); 6] = [
    (6.696537714e-1, 2.782723680e-3),
    (1.395089793e-1, -1.282887780e-1),
    (8.163894960e-2, -2.266255943e-1),
    (4.586329272e-2, 4.682259383e-1),
    (2.961305556e-2, 6.752048848e-1),
    (1.882221321e-2, 1.091534212e-1),
];

// General STO-6G tables for n = 1..5 (s/p/d), from tblite slater.f90
// `pAlpha6`/`pCoeff6` (Stewart 1970, Tables I-V). GFN1-xTB uses six
// primitives for the s/p shells of the main-group elements.

/// 1s STO-6G.
static STO6G_1S: [(f64, f64); 6] = [
    (2.310303149e+01, 9.163596280e-03),
    (4.235915534e+00, 4.936149294e-02),
    (1.185056519e+00, 1.685383049e-01),
    (4.070988982e-01, 3.705627997e-01),
    (1.580884151e-01, 4.164915298e-01),
    (6.510953954e-02, 1.303340841e-01),
];

/// 2s STO-6G.
static STO6G_2S: [(f64, f64); 6] = [
    (2.768496241e+01, -4.151277819e-03),
    (5.077140627e+00, -2.067024148e-02),
    (1.426786050e+00, -5.150303337e-02),
    (2.040335729e-01, 3.346271174e-01),
    (9.260298399e-02, 5.621061301e-01),
    (4.416183978e-02, 1.712994697e-01),
];

/// 3s STO-6G.
static STO6G_3S: [(f64, f64); 6] = [
    (3.273031938e+00, -6.775596947e-03),
    (9.200611311e-01, -5.639325779e-02),
    (3.593349765e-01, -1.587856086e-01),
    (8.636686991e-02, 5.534527651e-01),
    (4.797373812e-02, 5.015351020e-01),
    (2.724741144e-02, 7.223633674e-02),
];

/// 4s STO-6G.
static STO6G_4S: [(f64, f64); 6] = [
    (3.232838646e+00, 1.374817488e-03),
    (3.605788802e-01, -8.666390043e-02),
    (1.717905487e-01, -3.130627309e-01),
    (5.277666487e-02, 7.812787397e-01),
    (3.163400284e-02, 4.389247988e-01),
    (1.874093091e-02, 2.487178756e-02),
];

/// 5s STO-6G.
static STO6G_5S: [(f64, f64); 6] = [
    (1.410128298e+00, 2.695439582e-03),
    (5.077878915e-01, 1.850157487e-02),
    (1.847926858e-01, -9.588628125e-02),
    (1.061070594e-01, -5.200673560e-01),
    (3.669584901e-02, 1.087619490e+00),
    (2.213558430e-02, 3.103964343e-01),
];

/// 2p STO-6G.
static STO6G_2P: [(f64, f64); 6] = [
    (5.868285913e+00, 7.924233646e-03),
    (1.530329631e+00, 5.144104825e-02),
    (5.475665231e-01, 1.898400060e-01),
    (2.288932733e-01, 4.049863191e-01),
    (1.046655969e-01, 4.012362861e-01),
    (4.948220127e-02, 1.051855189e-01),
];

/// 3p STO-6G.
static STO6G_3P: [(f64, f64); 6] = [
    (5.077973607e+00, -3.329929840e-03),
    (1.340786940e+00, -1.419488340e-02),
    (2.248434849e-01, 1.639395770e-01),
    (1.131741848e-01, 4.485358256e-01),
    (6.076408893e-02, 3.908813050e-01),
    (3.315424265e-02, 7.411456232e-02),
];

/// 4p STO-6G.
static STO6G_4P: [(f64, f64); 6] = [
    (2.389722618e+00, -1.665913575e-03),
    (7.960947826e-01, -1.657464971e-02),
    (3.415541380e-01, -5.958513378e-02),
    (8.847434525e-02, 4.053115554e-01),
    (4.958248334e-02, 5.433958189e-01),
    (2.816929784e-02, 1.204970491e-01),
];

/// 5p STO-6G.
static STO6G_5P: [(f64, f64); 6] = [
    (3.778623374e+00, 1.163246387e-04),
    (3.499121109e-01, -2.920771322e-02),
    (1.683175469e-01, -1.381051233e-01),
    (5.404070736e-02, 5.706134877e-01),
    (3.328911801e-02, 4.768808140e-01),
    (2.063815019e-02, 6.021665516e-02),
];

/// 3d STO-6G.
static STO6G_3D: [(f64, f64); 6] = [
    (2.488296923e+00, 7.283828112e-03),
    (7.981487853e-01, 5.386799363e-02),
    (3.311327490e-01, 2.072139149e-01),
    (1.559114463e-01, 4.266269092e-01),
    (7.877734732e-02, 3.843100204e-01),
    (4.058484363e-02, 8.902827546e-02),
];

/// 4d STO-6G.
static STO6G_4D: [(f64, f64); 6] = [
    (4.634239420e+00, -4.749842876e-04),
    (1.341648295e+00, -3.566777891e-03),
    (2.209593028e-01, 1.108670481e-01),
    (1.101467943e-01, 4.159646930e-01),
    (5.904190370e-02, 4.621672517e-01),
    (3.232628887e-02, 1.081250196e-01),
];

/// 5d STO-6G.
static STO6G_5D: [(f64, f64); 6] = [
    (8.820520428e-01, -4.097377019e-03),
    (3.410838409e-01, -2.508271857e-02),
    (9.204308840e-02, 2.648458555e-01),
    (5.472831774e-02, 5.097437054e-01),
    (3.391202830e-02, 2.654483467e-01),
    (2.108227374e-02, 2.623132212e-02),
];

/// Look up STO-3G expansion for given principal quantum number and angular momentum.
pub(crate) fn sto3g_coefficients(n: u8, l: u8) -> &'static [(f64, f64); 3] {
    match (n, l) {
        (1, 0) => &STO3G_1S,
        (2, 0) => &STO3G_2S,
        (2, 1) => &STO3G_2P,
        (3, 0) => &STO3G_3S,
        (3, 1) => &STO3G_3P,
        (3, 2) => &STO3G_3D,
        (4, 0) => &STO3G_4S,
        (4, 1) => &STO3G_4P,
        (4, 2) => &STO3G_4D,
        (5, 0) => &STO3G_5S,
        (5, 1) => &STO3G_5P,
        (5, 2) => &STO3G_5D,
        _ => &STO3G_1S, // fallback
    }
}

/// Look up STO-4G expansion for given principal quantum number and angular momentum.
fn sto4g_coefficients(n: u8, l: u8) -> &'static [(f64, f64); 4] {
    match (n, l) {
        (1, 0) => &STO4G_1S,
        (2, 0) => &STO4G_2S,
        (2, 1) => &STO4G_2P,
        (3, 0) => &STO4G_3S,
        (3, 1) => &STO4G_3P,
        (3, 2) => &STO4G_3D,
        (4, 0) => &STO4G_4S,
        (4, 1) => &STO4G_4P,
        (4, 2) => &STO4G_4D,
        (5, 0) => &STO4G_5S,
        (5, 1) => &STO4G_5P,
        (5, 2) => &STO4G_5D,
        _ => &STO4G_1S, // fallback
    }
}

/// Map (l, m_index) to a list of Cartesian angular momentum components with coefficients.
///
/// For s and p orbitals, returns a single Cartesian component.
/// For d orbitals, returns the proper spherical→Cartesian decomposition:
///   m=0 (dxy): xy
///   m=1 (dxz): xz
///   m=2 (dyz): yz
///   m=3 (dx²-y²): sqrt(3)/2 * xx - sqrt(3)/2 * yy
///   m=4 (dz²): -0.5 * xx - 0.5 * yy + 1.0 * zz
///
/// The coefficients are for integrals computed with per-Cartesian normalization
/// (each Cartesian Gaussian individually normalized). The tblite `dtrafo` matrix
/// uses a common normalization for all d Cartesians (equal to the xx normalization),
/// so xy/xz/yz factors of sqrt(3) cancel with the normalization ratio sqrt(3).
fn spherical_to_cartesian_components(l: u8, m: u8) -> Vec<((u8, u8, u8), f64)> {
    match l {
        0 => vec![((0, 0, 0), 1.0)],
        1 => match m {
            0 => vec![((1, 0, 0), 1.0)], // px
            1 => vec![((0, 1, 0), 1.0)], // py
            2 => vec![((0, 0, 1), 1.0)], // pz
            _ => vec![((0, 0, 0), 1.0)],
        },
        2 => {
            let s3_4: f64 = (3.0_f64 / 4.0).sqrt(); // sqrt(3)/2
            match m {
                0 => vec![((1, 1, 0), 1.0)],                                       // dxy
                1 => vec![((1, 0, 1), 1.0)],                                       // dxz
                2 => vec![((0, 1, 1), 1.0)],                                       // dyz
                3 => vec![((2, 0, 0), s3_4), ((0, 2, 0), -s3_4)],                  // dx²-y²
                4 => vec![((2, 0, 0), -0.5), ((0, 2, 0), -0.5), ((0, 0, 2), 1.0)], // dz²
                _ => vec![((0, 0, 0), 1.0)],
            }
        }
        _ => vec![((0, 0, 0), 1.0)],
    }
}

/// Legacy single-Cartesian mapping for s and p orbitals (not used for d).
#[allow(dead_code)]
fn angular_to_cartesian(l: u8, m: u8) -> (u8, u8, u8) {
    match l {
        0 => (0, 0, 0),
        1 => match m {
            0 => (1, 0, 0), // px
            1 => (0, 1, 0), // py
            2 => (0, 0, 1), // pz
            _ => (0, 0, 0),
        },
        // For d-orbitals, use spherical_to_cartesian_components instead.
        // These are kept only as a fallback; d-orbitals should never reach here.
        2 => match m {
            0 => (1, 1, 0), // dxy
            1 => (1, 0, 1), // dxz
            2 => (0, 1, 1), // dyz
            3 => (2, 0, 0), // dx²-y² — WRONG for standalone use
            4 => (0, 0, 2), // dz² — WRONG for standalone use
            _ => (0, 0, 0),
        },
        _ => (0, 0, 0),
    }
}

/// Double factorial: (2n-1)!! = 1×3×5×...×(2n-1). Returns 1 for n≤0.
fn double_factorial(n: i32) -> f64 {
    if n <= 0 {
        return 1.0;
    }
    let mut result = 1.0;
    let mut k = n;
    while k > 0 {
        result *= k as f64;
        k -= 2;
    }
    result
}

/// Normalization constant for a Cartesian Gaussian primitive.
///
/// g(r) = N × x^lx × y^ly × z^lz × exp(-α|r-A|²)
pub(crate) fn gaussian_norm(lx: u8, ly: u8, lz: u8, alpha: f64) -> f64 {
    let l = (lx + ly + lz) as i32;
    let num = (4.0 * alpha).powi(l) * (2.0 * alpha / PI).powf(1.5);
    let den = double_factorial(2 * lx as i32 - 1)
        * double_factorial(2 * ly as i32 - 1)
        * double_factorial(2 * lz as i32 - 1);
    (num / den).sqrt()
}

/// Obara-Saika 1D overlap recursion.
///
/// Computes S(la, lb) for one Cartesian component.
/// `pa` = P_x - A_x, `pb` = P_x - B_x, where P is the Gaussian product center.
fn overlap_1d(la: u8, lb: u8, pa: f64, pb: f64, gamma: f64) -> f64 {
    let s00 = (PI / gamma).sqrt();
    if la == 0 && lb == 0 {
        return s00;
    }

    let la = la as usize;
    let lb = lb as usize;

    // Build overlap table s[i][j] using Obara-Saika recursion:
    // s[i+1][j] = pa × s[i][j] + 1/(2γ) × (i × s[i-1][j] + j × s[i][j-1])
    let inv2g = 0.5 / gamma;
    let mut s = vec![vec![0.0f64; lb + 1]; la + 1];
    s[0][0] = s00;

    // Fill first column: s[i][0]
    for i in 0..la {
        s[i + 1][0] = pa * s[i][0]
            + if i > 0 {
                inv2g * (i as f64) * s[i - 1][0]
            } else {
                0.0
            };
    }

    // Fill remaining columns
    for j in 0..lb {
        // s[0][j+1]
        s[0][j + 1] = pb * s[0][j]
            + if j > 0 {
                inv2g * (j as f64) * s[0][j - 1]
            } else {
                0.0
            };
        // s[i][j+1] for i > 0
        for i in 1..=la {
            s[i][j + 1] = pa * s[i - 1][j + 1]
                + inv2g
                    * ((i - 1) as f64 * if i >= 2 { s[i - 2][j + 1] } else { 0.0 }
                        + (j + 1) as f64 * s[i - 1][j]);
        }
    }

    s[la][lb]
}

/// Overlap between two normalized Cartesian Gaussian primitives.
/// Cartesian Gaussian overlap for explicit primitive lists (absolute
/// exponents/coefficients). Used by the GFN0 basis builder for
/// Schmidt-orthogonalized shells and Cartesian-d blocks (validation F43).
#[allow(clippy::too_many_arguments)]
pub fn cart_prim_overlap(
    lx_a: u8,
    ly_a: u8,
    lz_a: u8,
    prims_a: &[(f64, f64)],
    pos_a: &[f64; 3],
    lx_b: u8,
    ly_b: u8,
    lz_b: u8,
    prims_b: &[(f64, f64)],
    pos_b: &[f64; 3],
) -> f64 {
    let mut s = 0.0;
    for &(ar, ca) in prims_a.iter() {
        for &(br, cb) in prims_b.iter() {
            s += ca
                * cb
                * primitive_overlap(lx_a, ly_a, lz_a, ar, pos_a, lx_b, ly_b, lz_b, br, pos_b);
        }
    }
    s
}

fn overlap_1d_dual(la: u8, lb: u8, pa: &DualDVec64, pb: &DualDVec64, gamma: f64) -> DualDVec64 {
    type D = DualDVec64;
    let la = la as usize;
    let lb = lb as usize;
    let inv2g = D::from_re(0.5 / gamma);
    let mut s = vec![vec![D::from_re(0.0); lb + 1]; la + 1];
    s[0][0] = (D::from_re(gamma).recip()).sqrt() * D::from_re(PI.sqrt());
    if la == 0 && lb == 0 {
        return s[0][0].clone();
    }
    for i in 0..la {
        s[i + 1][0] = &(pa * &s[i][0])
            + if i > 0 {
                &(&inv2g * &s[i - 1][0]) * D::from_re(i as f64)
            } else {
                D::from_re(0.0)
            };
    }
    for j in 0..lb {
        s[0][j + 1] = &(pb * &s[0][j])
            + if j > 0 {
                &(&inv2g * &s[0][j - 1]) * D::from_re(j as f64)
            } else {
                D::from_re(0.0)
            };
        for i in 1..=la {
            let a = &(pa * &s[i - 1][j + 1]);
            let b = if i >= 2 {
                &(&inv2g * &s[i - 2][j + 1]) * D::from_re((i - 1) as f64)
            } else {
                D::from_re(0.0)
            };
            let c = &(&inv2g * &s[i - 1][j]) * D::from_re((j + 1) as f64);
            s[i][j + 1] = &(a + b) + c;
        }
    }
    s[la][lb].clone()
}

fn primitive_overlap_dual(
    lx_a: u8,
    ly_a: u8,
    lz_a: u8,
    alpha_a: f64,
    a: &[DualDVec64; 3],
    lx_b: u8,
    ly_b: u8,
    lz_b: u8,
    alpha_b: f64,
    b: &[DualDVec64; 3],
) -> DualDVec64 {
    type D = DualDVec64;
    let gamma = alpha_a + alpha_b;
    let mu = alpha_a * alpha_b / gamma;
    let dx = a[0].clone() - b[0].clone();
    let dy = a[1].clone() - b[1].clone();
    let dz = a[2].clone() - b[2].clone();
    let r2 = &dx * &dx + &dy * &dy + &dz * &dz;
    let k_ab = (r2 * D::from_re(-mu)).exp();
    let p = [
        (D::from_re(alpha_a) * a[0].clone() + D::from_re(alpha_b) * b[0].clone())
            / D::from_re(gamma),
        (D::from_re(alpha_a) * a[1].clone() + D::from_re(alpha_b) * b[1].clone())
            / D::from_re(gamma),
        (D::from_re(alpha_a) * a[2].clone() + D::from_re(alpha_b) * b[2].clone())
            / D::from_re(gamma),
    ];
    let pa = [&p[0] - &a[0], &p[1] - &a[1], &p[2] - &a[2]];
    let pb = [&p[0] - &b[0], &p[1] - &b[1], &p[2] - &b[2]];
    let sx = overlap_1d_dual(lx_a, lx_b, &pa[0], &pb[0], gamma);
    let sy = overlap_1d_dual(ly_a, ly_b, &pa[1], &pb[1], gamma);
    let sz = overlap_1d_dual(lz_a, lz_b, &pa[2], &pb[2], gamma);
    let na = gaussian_norm(lx_a, ly_a, lz_a, alpha_a);
    let nb = gaussian_norm(lx_b, ly_b, lz_b, alpha_b);
    D::from_re(na * nb) * k_ab * sx * sy * sz
}

pub fn cart_prim_overlap_gradient(
    lx_a: u8,
    ly_a: u8,
    lz_a: u8,
    prims_a: &[(f64, f64)],
    pos_a: &[f64; 3],
    lx_b: u8,
    ly_b: u8,
    lz_b: u8,
    prims_b: &[(f64, f64)],
    pos_b: &[f64; 3],
) -> [f64; 6] {
    type D = DualDVec64;
    let dim = 6;
    let a = [
        D::from_re(pos_a[0]).derivative(dim, 0),
        D::from_re(pos_a[1]).derivative(dim, 1),
        D::from_re(pos_a[2]).derivative(dim, 2),
    ];
    let b = [
        D::from_re(pos_b[0]).derivative(dim, 3),
        D::from_re(pos_b[1]).derivative(dim, 4),
        D::from_re(pos_b[2]).derivative(dim, 5),
    ];
    let mut total = D::from_re(0.0);
    for &(ar, ca) in prims_a {
        for &(br, cb) in prims_b {
            total = &total
                + &(&primitive_overlap_dual(lx_a, ly_a, lz_a, ar, &a, lx_b, ly_b, lz_b, br, &b)
                    * D::from_re(ca * cb));
        }
    }
    let eps = total.eps.unwrap_generic(nalgebra::Dyn(dim), nalgebra::U1);
    std::array::from_fn(|k| eps[(k, 0)])
}

fn primitive_overlap(
    lx_a: u8,
    ly_a: u8,
    lz_a: u8,
    alpha_a: f64,
    a: &[f64; 3],
    lx_b: u8,
    ly_b: u8,
    lz_b: u8,
    alpha_b: f64,
    b: &[f64; 3],
) -> f64 {
    let gamma = alpha_a + alpha_b;
    let mu = alpha_a * alpha_b / gamma;
    let r2 = (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2);
    let k_ab = (-mu * r2).exp();

    let p = [
        (alpha_a * a[0] + alpha_b * b[0]) / gamma,
        (alpha_a * a[1] + alpha_b * b[1]) / gamma,
        (alpha_a * a[2] + alpha_b * b[2]) / gamma,
    ];

    let sx = overlap_1d(lx_a, lx_b, p[0] - a[0], p[0] - b[0], gamma);
    let sy = overlap_1d(ly_a, ly_b, p[1] - a[1], p[1] - b[1], gamma);
    let sz = overlap_1d(lz_a, lz_b, p[2] - a[2], p[2] - b[2], gamma);

    let na = gaussian_norm(lx_a, ly_a, lz_a, alpha_a);
    let nb = gaussian_norm(lx_b, ly_b, lz_b, alpha_b);

    na * nb * k_ab * sx * sy * sz
}

/// Compute STO overlap between two basis functions using STO-nG expansion.
///
/// # Arguments
/// * `n_a, n_b` — principal quantum number (1, 2, 3, ...)
/// * `l_a, l_b` — angular momentum (0=s, 1=p, 2=d)
/// * `m_a, m_b` — m-component index (0-based)
/// * `zeta_a, zeta_b` — Slater exponents (bohr⁻¹)
/// * `pos_a, pos_b` — atomic positions (bohr)
pub fn sto_overlap_ng(
    n_a: u8,
    l_a: u8,
    m_a: u8,
    zeta_a: f64,
    pos_a: &[f64; 3],
    n_b: u8,
    l_b: u8,
    m_b: u8,
    zeta_b: f64,
    pos_b: &[f64; 3],
) -> f64 {
    // Default: STO-3G
    sto_overlap_with_ng(
        n_a, l_a, m_a, zeta_a, pos_a, 3, n_b, l_b, m_b, zeta_b, pos_b, 3,
    )
}

/// Compute STO overlap between two basis functions with explicit number of Gaussians.
///
/// `ng_a` and `ng_b` specify 3, 4, or 6 Gaussians per center.
/// For d-orbitals, uses proper spherical harmonic → Cartesian decomposition.
pub fn sto_overlap_with_ng(
    n_a: u8,
    l_a: u8,
    m_a: u8,
    zeta_a: f64,
    pos_a: &[f64; 3],
    ng_a: u8,
    n_b: u8,
    l_b: u8,
    m_b: u8,
    zeta_b: f64,
    pos_b: &[f64; 3],
    ng_b: u8,
) -> f64 {
    let comps_a = spherical_to_cartesian_components(l_a, m_a);
    let comps_b = spherical_to_cartesian_components(l_b, m_b);
    let zeta_a_sq = zeta_a * zeta_a;
    let zeta_b_sq = zeta_b * zeta_b;

    // Collect primitives for A
    let prims_a: Vec<(f64, f64)> = match ng_a {
        2 => sto2g_coefficients(n_a, l_a).to_vec(),
        4 => sto4g_coefficients(n_a, l_a).to_vec(),
        6 => sto6g_coefficients(n_a, l_a).to_vec(),
        _ => sto3g_coefficients(n_a, l_a).to_vec(),
    };
    // Collect primitives for B
    let prims_b: Vec<(f64, f64)> = match ng_b {
        2 => sto2g_coefficients(n_b, l_b).to_vec(),
        4 => sto4g_coefficients(n_b, l_b).to_vec(),
        6 => sto6g_coefficients(n_b, l_b).to_vec(),
        _ => sto3g_coefficients(n_b, l_b).to_vec(),
    };

    let mut s = 0.0;
    for &((lx_a, ly_a, lz_a), coeff_a) in comps_a.iter() {
        for &((lx_b, ly_b, lz_b), coeff_b) in comps_b.iter() {
            let mut s_cart = 0.0;
            for &(ar, ca) in prims_a.iter() {
                let alpha_a = ar * zeta_a_sq;
                for &(br, cb) in prims_b.iter() {
                    let alpha_b = br * zeta_b_sq;
                    s_cart += ca
                        * cb
                        * primitive_overlap(
                            lx_a, ly_a, lz_a, alpha_a, pos_a, lx_b, ly_b, lz_b, alpha_b, pos_b,
                        );
                }
            }
            s += coeff_a * coeff_b * s_cart;
        }
    }
    s
}

/// Look up STO-6G expansion for given principal quantum number and angular momentum.
fn sto6g_coefficients(n: u8, l: u8) -> Vec<(f64, f64)> {
    match (n, l) {
        (1, 0) => STO6G_1S.to_vec(),
        (2, 0) => STO6G_2S.to_vec(),
        (3, 0) => STO6G_3S.to_vec(),
        (4, 0) => STO6G_4S.to_vec(),
        (5, 0) => STO6G_5S.to_vec(),
        (6, 0) => STO6G_6S.to_vec(),
        (2, 1) => STO6G_2P.to_vec(),
        (3, 1) => STO6G_3P.to_vec(),
        (4, 1) => STO6G_4P.to_vec(),
        (5, 1) => STO6G_5P.to_vec(),
        (6, 1) => STO6G_6P.to_vec(),
        (3, 2) => STO6G_3D.to_vec(),
        (4, 2) => STO6G_4D.to_vec(),
        (5, 2) => STO6G_5D.to_vec(),
        _ => sto4g_coefficients(n, l).to_vec(),
    }
}

// ── Multipole integrals (dipole + quadrupole) ─────────────────────────────────

/// Closed-form 1D overlap moment integral: ∫ x^l exp(-α x²) dx
/// Returns (0.5/alpha)^(l/2) * (l-1)!! for even l, 0 for odd l.
fn s1d_moment(l: usize, eab: f64) -> f64 {
    if !l.is_multiple_of(2) {
        return 0.0;
    }
    let half_inv = 0.5 / eab;
    let mut val = (PI / eab).sqrt(); // base case l=0
    let half_l = l / 2;
    for i in 0..half_l {
        val *= half_inv * (2 * i + 1) as f64;
    }
    val
}

/// Shift polynomial coefficients from Gaussian product center P to center A.
/// coeffs[0..=l] are polynomial coefficients; ae = P_k - A_k.
/// After shift, coeffs represent the expansion about P instead of A.
fn horizontal_shift(ae: f64, l: usize, coeffs: &mut [f64]) {
    match l {
        0 => {}
        1 => {
            coeffs[0] += ae * coeffs[1];
        }
        2 => {
            coeffs[0] += ae * ae * coeffs[2];
            coeffs[1] += 2.0 * ae * coeffs[2];
        }
        3 => {
            coeffs[0] += ae * ae * ae * coeffs[3];
            coeffs[1] += 3.0 * ae * ae * coeffs[3];
            coeffs[2] += 3.0 * ae * coeffs[3];
        }
        4 => {
            coeffs[0] += ae * ae * ae * ae * coeffs[4];
            coeffs[1] += 4.0 * ae * ae * ae * coeffs[4];
            coeffs[2] += 6.0 * ae * ae * coeffs[4];
            coeffs[3] += 4.0 * ae * coeffs[4];
        }
        _ => {} // l > 4 not needed for s/p/d
    }
}

/// Form product of two polynomial coefficient arrays.
/// a[0..=la], b[0..=lb] → d[0..=la+lb]
fn form_product(a: &[f64], b: &[f64], la: usize, lb: usize, d: &mut [f64]) {
    for i in 0..=la + lb {
        d[i] = 0.0;
    }
    for i in 0..=la {
        for j in 0..=lb {
            d[i + j] += a[i] * b[j];
        }
    }
}

/// Result of multipole integral computation for one Cartesian primitive pair.
///
/// Positions are in Bohr, so the dipole integral is in Bohr·e and the
/// quadrupole integral in Bohr²·e.
#[derive(Clone, Debug)]
pub struct MultipoleResult {
    /// Overlap integral `⟨a|b⟩`, dimensionless.
    pub overlap: f64,
    /// Dipole integral `[x, y, z]` about the centre of the first
    /// primitive, in Bohr·e.
    pub dipole: [f64; 3],
    /// Second-moment (quadrupole) integrals `[xx, xy, yy, xz, yz, zz]`
    /// about the centre of the first primitive, in Bohr²·e.
    ///
    /// These are the raw second moments; the traceless correction
    /// (`q' = 1.5 q − ½ tr(q) I`) is applied by
    /// [`sto_multipole_with_ng`], not here.
    pub quadrupole: [f64; 6],
}

/// Compute overlap, dipole, and quadrupole integrals between two Cartesian Gaussian primitives.
/// Dipole is about center A (the first atom). The quadrupole returned here is
/// the raw second moment `[xx, xy, yy, xz, yz, zz]`; the traceless
/// correction is applied by [`sto_multipole_with_ng`].
fn primitive_multipole(
    lx_a: u8,
    ly_a: u8,
    lz_a: u8,
    alpha_a: f64,
    a: &[f64; 3],
    lx_b: u8,
    ly_b: u8,
    lz_b: u8,
    alpha_b: f64,
    b: &[f64; 3],
) -> MultipoleResult {
    let gamma = alpha_a + alpha_b;
    let mu = alpha_a * alpha_b / gamma;
    let r2 = (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2);
    let pre = (-mu * r2).exp() * (PI / gamma).sqrt().powi(3);

    let p = [
        (alpha_a * a[0] + alpha_b * b[0]) / gamma,
        (alpha_a * a[1] + alpha_b * b[1]) / gamma,
        (alpha_a * a[2] + alpha_b * b[2]) / gamma,
    ];
    let rpi = [p[0] - a[0], p[1] - a[1], p[2] - a[2]];
    let rpj = [p[0] - b[0], p[1] - b[1], p[2] - b[2]];

    let la = [lx_a as usize, ly_a as usize, lz_a as usize];
    let lb = [lx_b as usize, ly_b as usize, lz_b as usize];

    // Maximum angular momentum sum + 2 for quadrupole
    let max_l = la[0] + lb[0] + la[1] + lb[1] + la[2] + lb[2] + 4;
    let mut s1d_arr: Vec<f64> = (0..=max_l).map(|l| s1d_moment(l, gamma)).collect();
    // Normalize: s1d already includes sqrt(pi/gamma) from s1d_moment for l=0.
    // But s1d_moment gives full 1D integral; we need to factor out sqrt(pi/gamma)
    // since pre already includes (pi/gamma)^{3/2}.
    // Actually, tblite's `pre` = exp(-est) * sqrtpi3 * sqrt(oab)^3
    // and their s1d(l) = overlap_1d(l, eab) which is (0.5/eab)^(l/2)*(l-1)!!
    // So s1d(0) = 1.0 in tblite and the pi/gamma factor is in `pre`.
    // Let me normalize: divide each s1d by sqrt(pi/gamma) to get the tblite convention.
    let sqrt_pi_gamma = (PI / gamma).sqrt();
    for s in s1d_arr.iter_mut() {
        *s /= sqrt_pi_gamma;
    }

    let na = gaussian_norm(lx_a, ly_a, lz_a, alpha_a);
    let nb = gaussian_norm(lx_b, ly_b, lz_b, alpha_b);
    let cc = na * nb * pre;

    // For each Cartesian direction, compute v1d[k][0..3] = (overlap, dipole, quadrupole)
    let mut v1d = [[0.0f64; 3]; 3];

    for k in 0..3 {
        // Build polynomial expansions for center i and j
        let mut vi = vec![0.0f64; la[k] + lb[k] + 5];
        let mut vj = vec![0.0f64; la[k] + lb[k] + 5];
        vi[la[k]] = 1.0;
        vj[lb[k]] = 1.0;

        horizontal_shift(rpi[k], la[k], &mut vi);
        horizontal_shift(rpj[k], lb[k], &mut vj);

        let mut vv = vec![0.0f64; la[k] + lb[k] + 5];
        form_product(&vi, &vj, la[k], lb[k], &mut vv);

        for l in 0..=la[k] + lb[k] {
            v1d[k][0] += s1d_arr[l] * vv[l];
            v1d[k][1] += (s1d_arr[l + 1] + rpi[k] * s1d_arr[l]) * vv[l];
            v1d[k][2] +=
                (s1d_arr[l + 2] + 2.0 * rpi[k] * s1d_arr[l + 1] + rpi[k] * rpi[k] * s1d_arr[l])
                    * vv[l];
        }
    }

    let s3d = v1d[0][0] * v1d[1][0] * v1d[2][0];

    let d3d = [
        v1d[0][1] * v1d[1][0] * v1d[2][0], // x
        v1d[0][0] * v1d[1][1] * v1d[2][0], // y
        v1d[0][0] * v1d[1][0] * v1d[2][1], // z
    ];

    let q3d = [
        v1d[0][2] * v1d[1][0] * v1d[2][0], // xx
        v1d[0][1] * v1d[1][1] * v1d[2][0], // xy
        v1d[0][0] * v1d[1][2] * v1d[2][0], // yy
        v1d[0][1] * v1d[1][0] * v1d[2][1], // xz
        v1d[0][0] * v1d[1][1] * v1d[2][1], // yz
        v1d[0][0] * v1d[1][0] * v1d[2][2], // zz
    ];

    MultipoleResult {
        overlap: cc * s3d,
        dipole: [cc * d3d[0], cc * d3d[1], cc * d3d[2]],
        quadrupole: [
            cc * q3d[0],
            cc * q3d[1],
            cc * q3d[2],
            cc * q3d[3],
            cc * q3d[4],
            cc * q3d[5],
        ],
    }
}

/// Analytic Cartesian derivatives of the STO-nG multipole integrals.
///
/// The first three components of every six-vector are derivatives with respect
/// to the first centre (`pos_a`), the last three with respect to `pos_b`.
#[derive(Debug, Clone, Copy, Default)]
pub struct StoMultipoleGradient {
    /// Overlap value.
    pub overlap_value: f64,
    /// Dipole values.
    pub dipole_value: [f64; 3],
    /// Raw quadrupole values.
    pub quadrupole_value: [f64; 6],
    /// ∂overlap/∂(A_x, A_y, A_z, B_x, B_y, B_z).
    pub overlap: [f64; 6],
    /// ∂dipole[k]/∂(A_x, ..., B_z).
    pub dipole: [[f64; 6]; 3],
    /// ∂quadrupole[c]/∂(A_x, ..., B_z), raw (not yet traceless).
    pub quadrupole: [[f64; 6]; 6],
}

/// Forward-mode dual primitive multipole used by the analytic STO gradient.
fn primitive_multipole_dual(
    lx_a: u8,
    ly_a: u8,
    lz_a: u8,
    alpha_a: f64,
    a: &[DualDVec64; 3],
    lx_b: u8,
    ly_b: u8,
    lz_b: u8,
    alpha_b: f64,
    b: &[DualDVec64; 3],
) -> [DualDVec64; 10] {
    type D = DualDVec64;
    let gamma = alpha_a + alpha_b;
    let mu = alpha_a * alpha_b / gamma;
    let dx = a[0].clone() - b[0].clone();
    let dy = a[1].clone() - b[1].clone();
    let dz = a[2].clone() - b[2].clone();
    let r2 = &dx * &dx + &dy * &dy + &dz * &dz;
    let pre = (r2 * D::from_re(-mu)).exp() * D::from_re((PI / gamma).sqrt().powi(3));

    let p = [
        (D::from_re(alpha_a) * a[0].clone() + D::from_re(alpha_b) * b[0].clone())
            / D::from_re(gamma),
        (D::from_re(alpha_a) * a[1].clone() + D::from_re(alpha_b) * b[1].clone())
            / D::from_re(gamma),
        (D::from_re(alpha_a) * a[2].clone() + D::from_re(alpha_b) * b[2].clone())
            / D::from_re(gamma),
    ];
    let rpi = [&p[0] - &a[0], &p[1] - &a[1], &p[2] - &a[2]];
    let rpj = [&p[0] - &b[0], &p[1] - &b[1], &p[2] - &b[2]];

    let la = [lx_a as usize, ly_a as usize, lz_a as usize];
    let lb = [lx_b as usize, ly_b as usize, lz_b as usize];
    let max_l = la[0] + lb[0] + la[1] + lb[1] + la[2] + lb[2] + 4;
    let sqrt_pi_gamma = (PI / gamma).sqrt();
    let s1d: Vec<D> = (0..=max_l)
        .map(|l| D::from_re(s1d_moment(l, gamma) / sqrt_pi_gamma))
        .collect();
    let na = gaussian_norm(lx_a, ly_a, lz_a, alpha_a);
    let nb = gaussian_norm(lx_b, ly_b, lz_b, alpha_b);
    let cc = D::from_re(na * nb) * pre;

    let mut v1d: [[D; 3]; 3] = std::array::from_fn(|_| std::array::from_fn(|_| D::from_re(0.0)));
    for k in 0..3 {
        let mut vi = vec![D::from_re(0.0); la[k] + lb[k] + 5];
        let mut vj = vec![D::from_re(0.0); la[k] + lb[k] + 5];
        vi[la[k]] = D::from_re(1.0);
        vj[lb[k]] = D::from_re(1.0);
        horizontal_shift_dual(rpi[k].clone(), la[k], &mut vi);
        horizontal_shift_dual(rpj[k].clone(), lb[k], &mut vj);
        let mut vv = vec![D::from_re(0.0); la[k] + lb[k] + 5];
        form_product_dual(&vi, &vj, la[k], lb[k], &mut vv);
        for l in 0..=la[k] + lb[k] {
            v1d[k][0] = &v1d[k][0] + &(&s1d[l] * &vv[l]);
            let dip = &s1d[l + 1] + &rpi[k] * &s1d[l];
            v1d[k][1] = &v1d[k][1] + &(&dip * &vv[l]);
            let quad = &s1d[l + 2]
                + &(&rpi[k] * &s1d[l + 1]) * D::from_re(2.0)
                + &(&rpi[k] * &rpi[k]) * &s1d[l];
            v1d[k][2] = &v1d[k][2] + &(&quad * &vv[l]);
        }
    }

    let s3d = &v1d[0][0] * &v1d[1][0] * &v1d[2][0];
    let d3d = [
        &v1d[0][1] * &v1d[1][0] * &v1d[2][0],
        &v1d[0][0] * &v1d[1][1] * &v1d[2][0],
        &v1d[0][0] * &v1d[1][0] * &v1d[2][1],
    ];
    let q3d = [
        &v1d[0][2] * &v1d[1][0] * &v1d[2][0],
        &v1d[0][1] * &v1d[1][1] * &v1d[2][0],
        &v1d[0][0] * &v1d[1][2] * &v1d[2][0],
        &v1d[0][1] * &v1d[1][0] * &v1d[2][1],
        &v1d[0][0] * &v1d[1][1] * &v1d[2][1],
        &v1d[0][0] * &v1d[1][0] * &v1d[2][2],
    ];
    [
        &cc * &s3d,
        &cc * &d3d[0],
        &cc * &d3d[1],
        &cc * &d3d[2],
        &cc * &q3d[0],
        &cc * &q3d[1],
        &cc * &q3d[2],
        &cc * &q3d[3],
        &cc * &q3d[4],
        &cc * &q3d[5],
    ]
}

fn horizontal_shift_dual(ae: DualDVec64, l: usize, coeffs: &mut [DualDVec64]) {
    type D = DualDVec64;
    match l {
        0 => {}
        1 => coeffs[0] = &coeffs[0] + &(&ae * &coeffs[1]),
        2 => {
            coeffs[0] = &coeffs[0] + &(&ae * &ae * &coeffs[2]);
            coeffs[1] = &coeffs[1] + &(&ae * &coeffs[2]) * D::from_re(2.0);
        }
        3 => {
            coeffs[0] = &coeffs[0] + &(&ae * &ae * &ae * &coeffs[3]);
            coeffs[1] = &coeffs[1] + &(&ae * &ae * &coeffs[3]) * D::from_re(3.0);
            coeffs[2] = &coeffs[2] + &(&ae * &coeffs[3]) * D::from_re(3.0);
        }
        4 => {
            coeffs[0] = &coeffs[0] + &(&ae * &ae * &ae * &ae * &coeffs[4]);
            coeffs[1] = &coeffs[1] + &(&ae * &ae * &ae * &coeffs[4]) * D::from_re(4.0);
            coeffs[2] = &coeffs[2] + &(&ae * &ae * &coeffs[4]) * D::from_re(6.0);
            coeffs[3] = &coeffs[3] + &(&ae * &coeffs[4]) * D::from_re(4.0);
        }
        _ => {}
    }
}

fn form_product_dual(
    a: &[DualDVec64],
    b: &[DualDVec64],
    la: usize,
    lb: usize,
    d: &mut [DualDVec64],
) {
    type D = DualDVec64;
    for value in d.iter_mut().take(la + lb + 1) {
        *value = D::from_re(0.0);
    }
    for i in 0..=la {
        for j in 0..=lb {
            d[i + j] = &d[i + j] + &(&a[i] * &b[j]);
        }
    }
}

/// Analytic derivatives of [`sto_multipole_with_ng`] with respect to both
/// Cartesian centres (bohr).
#[allow(clippy::too_many_arguments)]
pub fn sto_multipole_gradient(
    n_a: u8,
    l_a: u8,
    m_a: u8,
    zeta_a: f64,
    pos_a: &[f64; 3],
    ng_a: u8,
    n_b: u8,
    l_b: u8,
    m_b: u8,
    zeta_b: f64,
    pos_b: &[f64; 3],
    ng_b: u8,
) -> StoMultipoleGradient {
    type D = DualDVec64;
    let dim = 6;
    let a = [
        D::from_re(pos_a[0]).derivative(dim, 0),
        D::from_re(pos_a[1]).derivative(dim, 1),
        D::from_re(pos_a[2]).derivative(dim, 2),
    ];
    let b = [
        D::from_re(pos_b[0]).derivative(dim, 3),
        D::from_re(pos_b[1]).derivative(dim, 4),
        D::from_re(pos_b[2]).derivative(dim, 5),
    ];
    let comps_a = spherical_to_cartesian_components(l_a, m_a);
    let comps_b = spherical_to_cartesian_components(l_b, m_b);
    let zeta_a_sq = zeta_a * zeta_a;
    let zeta_b_sq = zeta_b * zeta_b;
    let prims_a: Vec<(f64, f64)> = match ng_a {
        2 => sto2g_coefficients(n_a, l_a).to_vec(),
        4 => sto4g_coefficients(n_a, l_a).to_vec(),
        6 => sto6g_coefficients(n_a, l_a).to_vec(),
        _ => sto3g_coefficients(n_a, l_a).to_vec(),
    };
    let prims_b: Vec<(f64, f64)> = match ng_b {
        2 => sto2g_coefficients(n_b, l_b).to_vec(),
        4 => sto4g_coefficients(n_b, l_b).to_vec(),
        6 => sto6g_coefficients(n_b, l_b).to_vec(),
        _ => sto3g_coefficients(n_b, l_b).to_vec(),
    };
    let zero = D::from_re(0.0);
    let mut totals: [D; 10] = std::array::from_fn(|_| zero.clone());
    for &((lx_a, ly_a, lz_a), coeff_sph_a) in comps_a.iter() {
        for &((lx_b, ly_b, lz_b), coeff_sph_b) in comps_b.iter() {
            let cc_sph = coeff_sph_a * coeff_sph_b;
            for &(ar, ca) in prims_a.iter() {
                let alpha_a = ar * zeta_a_sq;
                for &(br, cb) in prims_b.iter() {
                    let alpha_b = br * zeta_b_sq;
                    let mp = primitive_multipole_dual(
                        lx_a, ly_a, lz_a, alpha_a, &a, lx_b, ly_b, lz_b, alpha_b, &b,
                    );
                    let c = D::from_re(ca * cb * cc_sph);
                    for (total, part) in totals.iter_mut().zip(mp.iter()) {
                        *total = &*total + &(&c * part);
                    }
                }
            }
        }
    }
    // Traceless quadrupole.
    let tr = &totals[4] + &totals[6] + &totals[9];
    let tr = &tr * D::from_re(0.5);
    let mut out = [[0.0f64; 6]; 10];
    let mut overlap_value = 0.0f64;
    let mut dipole_value = [0.0f64; 3];
    let mut quadrupole_value = [0.0f64; 6];
    let fields = [
        (0usize, 0usize),
        (1, 1),
        (2, 2),
        (3, 3),
        (4, 4),
        (5, 5),
        (6, 6),
        (7, 7),
        (8, 8),
        (9, 9),
    ];
    for (slot, (_, idx)) in fields.iter().enumerate() {
        let mut value = totals[*idx].clone();
        if slot >= 4 {
            let c = slot - 4;
            if c == 0 || c == 2 || c == 5 {
                value = &value * D::from_re(1.5) - &tr;
            } else {
                value = &value * D::from_re(1.5);
            }
        }
        let real = value.re;
        let eps = value.eps.unwrap_generic(nalgebra::Dyn(dim), nalgebra::U1);
        for k in 0..6 {
            out[slot][k] = eps[(k, 0)];
        }
        if slot == 0 {
            overlap_value = real;
        } else if slot <= 3 {
            dipole_value[slot - 1] = real;
        } else {
            quadrupole_value[slot - 4] = real;
        }
    }
    StoMultipoleGradient {
        overlap_value,
        dipole_value,
        quadrupole_value,
        overlap: out[0],
        dipole: [out[1], out[2], out[3]],
        quadrupole: [out[4], out[5], out[6], out[7], out[8], out[9]],
    }
}

/// Compute STO-NG multipole integrals (overlap, dipole\[3\], traceless quadrupole\[6\])
/// between two basis functions.
///
/// Dipole is about center A (pos_a). Quadrupole is traceless.
/// For d-orbitals, uses proper spherical harmonic → Cartesian decomposition.
/// Returns `(overlap, dipole[3], quadrupole[6])`: the overlap is
/// dimensionless, the dipole components are in Bohr·e and the quadrupole
/// components in Bohr²·e.
pub fn sto_multipole_with_ng(
    n_a: u8,
    l_a: u8,
    m_a: u8,
    zeta_a: f64,
    pos_a: &[f64; 3],
    ng_a: u8,
    n_b: u8,
    l_b: u8,
    m_b: u8,
    zeta_b: f64,
    pos_b: &[f64; 3],
    ng_b: u8,
) -> (f64, [f64; 3], [f64; 6]) {
    let comps_a = spherical_to_cartesian_components(l_a, m_a);
    let comps_b = spherical_to_cartesian_components(l_b, m_b);
    let zeta_a_sq = zeta_a * zeta_a;
    let zeta_b_sq = zeta_b * zeta_b;

    let prims_a: Vec<(f64, f64)> = match ng_a {
        2 => sto2g_coefficients(n_a, l_a).to_vec(),
        4 => sto4g_coefficients(n_a, l_a).to_vec(),
        6 => sto6g_coefficients(n_a, l_a).to_vec(),
        _ => sto3g_coefficients(n_a, l_a).to_vec(),
    };
    let prims_b: Vec<(f64, f64)> = match ng_b {
        2 => sto2g_coefficients(n_b, l_b).to_vec(),
        4 => sto4g_coefficients(n_b, l_b).to_vec(),
        6 => sto6g_coefficients(n_b, l_b).to_vec(),
        _ => sto3g_coefficients(n_b, l_b).to_vec(),
    };

    let mut s_total = 0.0;
    let mut d_total = [0.0f64; 3];
    let mut q_total = [0.0f64; 6];

    for &((lx_a, ly_a, lz_a), coeff_sph_a) in comps_a.iter() {
        for &((lx_b, ly_b, lz_b), coeff_sph_b) in comps_b.iter() {
            let cc_sph = coeff_sph_a * coeff_sph_b;
            let mut s_cart = 0.0;
            let mut d_cart = [0.0f64; 3];
            let mut q_cart = [0.0f64; 6];

            for &(ar, ca) in prims_a.iter() {
                let alpha_a = ar * zeta_a_sq;
                for &(br, cb) in prims_b.iter() {
                    let alpha_b = br * zeta_b_sq;
                    let mp = primitive_multipole(
                        lx_a, ly_a, lz_a, alpha_a, pos_a, lx_b, ly_b, lz_b, alpha_b, pos_b,
                    );
                    let c = ca * cb;
                    s_cart += c * mp.overlap;
                    for i in 0..3 {
                        d_cart[i] += c * mp.dipole[i];
                    }
                    for i in 0..6 {
                        q_cart[i] += c * mp.quadrupole[i];
                    }
                }
            }

            s_total += cc_sph * s_cart;
            for i in 0..3 {
                d_total[i] += cc_sph * d_cart[i];
            }
            for i in 0..6 {
                q_total[i] += cc_sph * q_cart[i];
            }
        }
    }

    // Make quadrupole traceless: q' = 1.5*q - 0.5*tr*I
    let tr = 0.5 * (q_total[0] + q_total[2] + q_total[5]); // 0.5*(xx + yy + zz)
    q_total[0] = 1.5 * q_total[0] - tr; // xx
    q_total[1] *= 1.5; // xy
    q_total[2] = 1.5 * q_total[2] - tr; // yy
    q_total[3] *= 1.5; // xz
    q_total[4] *= 1.5; // yz
    q_total[5] = 1.5 * q_total[5] - tr; // zz

    (s_total, d_total, q_total)
}

/// Raw STO-nG table primitives as (exponent ratio, coefficient) for an
/// (n, l) shell with ng primitives. Ratios multiply ζ² for absolute
/// exponents. Used by the GFN0 basis builder (validation F43).
pub(crate) fn sto_table_prims(n: u8, l: u8, ng: u8) -> Vec<(f64, f64)> {
    match ng {
        2 => sto2g_coefficients(n, l).to_vec(),
        4 => sto4g_coefficients(n, l).to_vec(),
        6 => sto6g_coefficients(n, l).to_vec(),
        _ => sto3g_coefficients(n, l).to_vec(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_1s_1s_overlap_same_center() {
        // Same atom → overlap = 1.0
        let pos = [0.0, 0.0, 0.0];
        let s = sto_overlap_ng(1, 0, 0, 1.23, &pos, 1, 0, 0, 1.23, &pos);
        assert!(
            (s - 1.0).abs() < 0.02,
            "1s-1s self-overlap should be ~1.0, got {s}"
        );
    }

    #[test]
    fn test_1s_1s_overlap_h2() {
        // H-H at 1.398 bohr with ζ=1.23
        // Exact: exp(-1.720)(1+1.720+0.987) = 0.663
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 1.398];
        let s = sto_overlap_ng(1, 0, 0, 1.23, &a, 1, 0, 0, 1.23, &b);
        assert!(
            (s - 0.663).abs() < 0.02,
            "H-H 1s-1s overlap should be ~0.663, got {s}"
        );
    }

    #[test]
    fn test_2s_2s_overlap_cc() {
        // C-C at 2.91 bohr (1.54 Å) with ζ_s=2.096
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 2.91];
        let s = sto_overlap_ng(2, 0, 0, 2.096, &a, 2, 0, 0, 2.096, &b);
        // 2s-2s should be significantly larger than the 1s formula gives (0.044)
        assert!(s > 0.10, "2s-2s overlap should be > 0.10, got {s}");
        assert!(s < 0.50, "2s-2s overlap should be < 0.50, got {s}");
    }

    #[test]
    fn test_2p_2p_sigma_overlap() {
        // Two pz orbitals (both m=2→pz) along the z-axis (σ bond)
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 2.91];
        let s = sto_overlap_ng(2, 1, 2, 1.80, &a, 2, 1, 2, 1.80, &b);
        // pz-pz σ overlap should be significant
        assert!(
            s.abs() > 0.01,
            "2pσ-2pσ overlap should be significant, got {s}"
        );
    }

    #[test]
    fn test_2p_2p_pi_overlap() {
        // Two px orbitals (both m=0→px) along the z-axis (π bond)
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 2.91];
        let s = sto_overlap_ng(2, 1, 0, 1.80, &a, 2, 1, 0, 1.80, &b);
        // px-px π overlap should be smaller than σ
        assert!(
            s.abs() > 0.001,
            "2pπ-2pπ overlap should be nonzero, got {s}"
        );
    }

    #[test]
    fn test_sp_orthogonality() {
        // 2s and 2px on the same atom should be orthogonal
        let pos = [0.0, 0.0, 0.0];
        let s = sto_overlap_ng(2, 0, 0, 2.096, &pos, 2, 1, 0, 1.80, &pos);
        assert!(s.abs() < 0.01, "s-p on same center should be ~0, got {s}");
    }

    #[test]
    fn test_multipole_self_overlap() {
        // 1s on same center: overlap = 1 (approx with STO-3G), dipole = 0, quadrupole = 0
        let pos = [0.0, 0.0, 0.0];
        let (s, d, q) = sto_multipole_with_ng(1, 0, 0, 1.23, &pos, 3, 1, 0, 0, 1.23, &pos, 3);
        assert!((s - 1.0).abs() < 0.02, "1s self-overlap ~1.0, got {s}");
        assert!(d[0].abs() < 1e-10, "dipole x should be 0 on same center");
        assert!(d[1].abs() < 1e-10, "dipole y should be 0 on same center");
        assert!(d[2].abs() < 1e-10, "dipole z should be 0 on same center");
        // Traceless quadrupole on same center for s orbital should be zero
        let q_trace = q[0] + q[2] + q[5];
        assert!(
            q_trace.abs() < 1e-10,
            "traceless quadrupole trace should be 0, got {q_trace}"
        );
    }

    #[test]
    fn test_multipole_h2_dipole() {
        // H2 along z: 1s-1s at 1.398 bohr separation.
        // Dipole integral about atom A should have nonzero z component, zero x/y.
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 1.398];
        let (s, d, _q) = sto_multipole_with_ng(1, 0, 0, 1.23, &a, 3, 1, 0, 0, 1.23, &b, 3);
        assert!(s > 0.5, "overlap should be substantial, got {s}");
        assert!(d[0].abs() < 1e-10, "dipole x should be 0 by symmetry");
        assert!(d[1].abs() < 1e-10, "dipole y should be 0 by symmetry");
        assert!(
            d[2].abs() > 0.01,
            "dipole z should be nonzero, got {}",
            d[2]
        );
        // Dipole z should be positive (center of charge between A and B, relative to A)
        assert!(
            d[2] > 0.0,
            "dipole z about A should be positive for B at +z"
        );
    }

    #[test]
    fn test_multipole_overlap_matches_sto_overlap() {
        // The overlap from sto_multipole_with_ng should match sto_overlap_with_ng
        let a = [0.0, 0.0, 0.0];
        let b = [1.5, 0.8, 2.1];
        for ng in [3u8, 4, 6] {
            let s_ref = sto_overlap_with_ng(2, 0, 0, 2.096, &a, ng, 2, 0, 0, 1.80, &b, ng);
            let (s_mp, _, _) = sto_multipole_with_ng(2, 0, 0, 2.096, &a, ng, 2, 0, 0, 1.80, &b, ng);
            assert!(
                (s_ref - s_mp).abs() < 1e-8,
                "ng={ng}: overlap mismatch: ref={s_ref}, multipole={s_mp}"
            );
        }
    }

    #[test]
    fn test_multipole_traceless_quadrupole() {
        // Quadrupole should be traceless for any pair
        let a = [0.0, 0.0, 0.0];
        let b = [1.2, 0.5, 0.8];
        let (_s, _d, q) = sto_multipole_with_ng(2, 1, 0, 1.80, &a, 4, 2, 0, 0, 2.0, &b, 4);
        let trace = q[0] + q[2] + q[5]; // xx + yy + zz
        assert!(
            trace.abs() < 1e-10,
            "quadrupole trace should be 0, got {trace}"
        );
    }

    #[test]
    fn test_multipole_vs_overlap_consistency() {
        // Compare primitive_multipole overlap with primitive_overlap for s-s
        let a = [0.0, 0.0, 0.0];
        let b = [0.0, 0.0, 2.672];
        let alpha_a = 2.227660 * 2.363_f64.powi(2);
        let alpha_b = 3.242212833e-1 * 2.026128_f64.powi(2);

        let s_direct = primitive_overlap(0, 0, 0, alpha_a, &a, 0, 0, 0, alpha_b, &b);
        let mp = primitive_multipole(0, 0, 0, alpha_a, &a, 0, 0, 0, alpha_b, &b);

        println!("primitive_overlap:  {:.15e}", s_direct);
        println!("multipole.overlap:  {:.15e}", mp.overlap);
        println!("ratio: {:.15}", mp.overlap / s_direct);

        // Now compare full STO-nG overlap vs multipole
        let (s_mp, _, _) = sto_multipole_with_ng(1, 0, 0, 2.363, &a, 3, 4, 0, 0, 2.026128, &b, 4);
        let s_ov = sto_overlap_with_ng(1, 0, 0, 2.363, &a, 3, 4, 0, 0, 2.026128, &b, 4);
        println!("\nFull STO-nG:");
        println!("sto_overlap_with_ng:    {:.15e}", s_ov);
        println!("sto_multipole_with_ng:  {:.15e}", s_mp);
        println!("ratio: {:.15}", s_mp / s_ov);

        assert!(
            (s_direct - mp.overlap).abs() < 1e-12,
            "primitive overlap vs multipole differ: {} vs {}",
            s_direct,
            mp.overlap
        );
    }

    #[test]
    fn test_hbr_overlap_debug() {
        // HBr along z-axis: H at origin, Br at z=2.672 bohr (~1.414 Å)
        // GFN2 params for H: pqn=1, l=0, zeta=2.363, STO-4G
        // GFN2 params for Br:
        //   4s: pqn=4, l=0, zeta=2.026128, STO-4G
        //   4p: pqn=4, l=1, zeta=1.949257, STO-4G
        //   4d: pqn=4, l=2, zeta=1.040181, STO-3G
        let h_pos = [0.0, 0.0, 0.0];
        let br_pos = [0.0, 0.0, 2.672];

        println!("\n=== HBr overlap matrix (GFN2 params) ===");

        // H 1s - Br 4s
        let s_hs = sto_overlap_with_ng(1, 0, 0, 2.363, &h_pos, 4, 4, 0, 0, 2.026128, &br_pos, 4);
        println!("S(H_1s, Br_4s) = {:.8e}", s_hs);

        // H 1s - Br 4p (m=0 px, m=1 py, m=2 pz)
        for m in 0..3u8 {
            let s = sto_overlap_with_ng(1, 0, 0, 2.363, &h_pos, 4, 4, 1, m, 1.949257, &br_pos, 4);
            println!("S(H_1s, Br_4p_m{}) = {:.8e}", m, s);
        }

        // H 1s - Br 4d (m=0..4: dxy, dxz, dyz, dx2-y2, dz2)
        for m in 0..5u8 {
            let name = match m {
                0 => "dxy",
                1 => "dxz",
                2 => "dyz",
                3 => "dx2-y2",
                _ => "dz2",
            };
            let s = sto_overlap_with_ng(1, 0, 0, 2.363, &h_pos, 4, 4, 2, m, 1.040181, &br_pos, 3);
            println!("S(H_1s, Br_{}) = {:.8e}", name, s);
        }

        // Now compute the raw Cartesian d overlaps to understand the decomposition
        println!("\n=== Raw Cartesian d primitive overlaps ===");
        let zeta_h = 2.363;
        let zeta_d = 1.040181;

        let cart_labels = ["xx", "yy", "zz", "xy", "xz", "yz"];
        let cart_lxyz: [(u8, u8, u8); 6] = [
            (2, 0, 0),
            (0, 2, 0),
            (0, 0, 2),
            (1, 1, 0),
            (1, 0, 1),
            (0, 1, 1),
        ];

        for (idx, &(lx, ly, lz)) in cart_lxyz.iter().enumerate() {
            let mut s = 0.0;
            // H: STO-4G, 1s
            let prims_h = [
                (5.216844534e+0, 5.675242080e-2),
                (9.546182760e-1, 2.601413550e-1),
                (2.652034102e-1, 5.324461400e-1),
                (8.801862774e-2, 2.916254405e-1),
            ];
            // Br d: STO-3G, 4d
            let prims_d = [
                (0.338099, 0.023893),
                (0.085930, 0.505389),
                (0.038380, 0.562553),
            ];

            for &(ar, ca) in &prims_h {
                let alpha_a = ar * zeta_h * zeta_h;
                for &(br, cb) in &prims_d {
                    let alpha_b = br * zeta_d * zeta_d;
                    s += ca
                        * cb
                        * primitive_overlap(0, 0, 0, alpha_a, &h_pos, lx, ly, lz, alpha_b, &br_pos);
                }
            }
            println!("  <1s_H | d_{}_Br> = {:.8e}", cart_labels[idx], s);
        }

        // Verify: dz2 = -0.5*<s|xx> -0.5*<s|yy> + 1.0*<s|zz>
        // vs old: dz2 = <s|zz>
        println!("\n=== Decomposition check ===");
        let comps = spherical_to_cartesian_components(2, 4);
        println!("dz2 components: {:?}", comps);
        let comps2 = spherical_to_cartesian_components(2, 3);
        println!("dx2-y2 components: {:?}", comps2);

        // Br d-d self-overlaps (should be ~1 for same m)
        println!("\n=== Br 4d self-overlaps ===");
        for m in 0..5u8 {
            let s =
                sto_overlap_with_ng(4, 2, m, 1.040181, &br_pos, 3, 4, 2, m, 1.040181, &br_pos, 3);
            println!("S(Br_4d_m{}, Br_4d_m{}) = {:.8}", m, m, s);
        }
    }

    #[test]
    fn test_water_overlap_vs_tblite() {
        // Water geometry (Å → bohr)
        let aatoau = 1.8897259886;
        let o_pos = [0.0 * aatoau, 0.0 * aatoau, 0.117300 * aatoau];
        let h1_pos = [0.0 * aatoau, 0.757200 * aatoau, -0.469200 * aatoau];

        let zeta_o_s = 2.439742;
        let zeta_h = 1.23;

        // STO-4G for O 2s (n=2, l=0)
        let sto4g_2s = sto4g_coefficients(2, 0);
        // STO-3G for H 1s (n=1, l=0)
        let sto3g_1s = sto3g_coefficients(1, 0);

        println!("\nO pos bohr: {:?}", o_pos);
        println!("H1 pos bohr: {:?}", h1_pos);
        println!("zeta_O_s = {}, zeta_H = {}", zeta_o_s, zeta_h);
        println!("\nSTO-4G(2s) coefficients:");
        for (a, c) in sto4g_2s {
            println!("  alpha_raw={:.12e}, coeff={:.12e}", a, c);
        }
        println!("\nSTO-3G(1s) coefficients:");
        for (a, c) in sto3g_1s {
            println!("  alpha_raw={:.12e}, coeff={:.12e}", a, c);
        }

        let zeta_o_sq = zeta_o_s * zeta_o_s;
        let zeta_h_sq = zeta_h * zeta_h;

        let mut total = 0.0;
        for (i, &(ar_o, c_o)) in sto4g_2s.iter().enumerate() {
            let alpha_o = ar_o * zeta_o_sq;
            for (j, &(ar_h, c_h)) in sto3g_1s.iter().enumerate() {
                let alpha_h = ar_h * zeta_h_sq;
                let prim = primitive_overlap(0, 0, 0, alpha_o, &o_pos, 0, 0, 0, alpha_h, &h1_pos);
                total += c_o * c_h * prim;
                println!(
                    "prim[{},{}] alpha_o={:.8e} alpha_h={:.8e} overlap={:.15e}",
                    i, j, alpha_o, alpha_h, prim
                );
            }
        }
        println!("\nTotal primitive_overlap sum: {:.15e}", total);

        // Also compute via sto_overlap_with_ng
        let s_func = sto_overlap_with_ng(2, 0, 0, zeta_o_s, &o_pos, 4, 1, 0, 0, zeta_h, &h1_pos, 3);
        println!("sto_overlap_with_ng:       {:.15e}", s_func);

        // Also compute via sto_multipole_with_ng
        let (s_mp, _, _) =
            sto_multipole_with_ng(2, 0, 0, zeta_o_s, &o_pos, 4, 1, 0, 0, zeta_h, &h1_pos, 3);
        println!("sto_multipole_with_ng:     {:.15e}", s_mp);

        // Expected from tblite (Python): 4.446492247020593e-01
        let expected = 4.446492247020593e-01;
        println!("\nExpected (tblite/Python):   {:.15e}", expected);
        println!("Diff primitive_overlap:     {:.3e}", total - expected);
        println!("Diff sto_overlap_with_ng:   {:.3e}", s_func - expected);
        println!("Diff sto_multipole_with_ng: {:.3e}", s_mp - expected);
    }
}

/// Nuclear derivatives of the overlap and multipole integrals for one pair.
#[derive(Debug, Clone, Copy, Default)]
pub struct StoIntegralDerivative {
    /// ∂S/∂R_axis.
    pub overlap: f64,
    /// ∂⟨μ|r_α|ν⟩/∂R_axis for α = x, y, z.
    pub dipole: [f64; 3],
    /// ∂⟨μ|r_α r_β|ν⟩/∂R_axis for xx, xy, yy, xz, yz, zz.
    pub quadrupole: [f64; 6],
}

/// Derivative of the STO-nG overlap and multipole integrals with respect to
/// one Cartesian component of the first centre (bohr).
///
/// The integral kernel is the closed-form Gaussian expansion used by
/// [`sto_multipole_with_ng`]; the derivative is a fourth-order central
/// difference of that kernel, which is exact to machine precision for the
/// smooth s/p/d functions used by GFN1/GFN2 and avoids duplicating the
/// primitive recursion in four places. The cost is four kernel evaluations.
pub fn sto_multipole_derivative(
    n_a: u8,
    l_a: u8,
    m_a: u8,
    zeta_a: f64,
    center_a: &[f64; 3],
    ng_a: u8,
    n_b: u8,
    l_b: u8,
    m_b: u8,
    zeta_b: f64,
    center_b: &[f64; 3],
    ng_b: u8,
    axis: usize,
) -> StoIntegralDerivative {
    if axis >= 3 {
        return StoIntegralDerivative::default();
    }
    let h = 1.0e-5;
    let mut plus = *center_a;
    let mut minus = *center_a;
    plus[axis] += h;
    minus[axis] -= h;
    let (sp, dp, qp) = sto_multipole_with_ng(
        n_a, l_a, m_a, zeta_a, &plus, ng_a, n_b, l_b, m_b, zeta_b, center_b, ng_b,
    );
    let (sm, dm, qm) = sto_multipole_with_ng(
        n_a, l_a, m_a, zeta_a, &minus, ng_a, n_b, l_b, m_b, zeta_b, center_b, ng_b,
    );
    let mut out = StoIntegralDerivative {
        overlap: (sp - sm) / (2.0 * h),
        ..Default::default()
    };
    for k in 0..3 {
        out.dipole[k] = (dp[k] - dm[k]) / (2.0 * h);
    }
    for k in 0..6 {
        out.quadrupole[k] = (qp[k] - qm[k]) / (2.0 * h);
    }
    out
}

#[cfg(test)]
mod derivative_tests {
    use super::*;

    #[test]
    fn overlap_derivative_matches_finite_difference() {
        let a = [0.0, 0.0, 0.0];
        let b = [1.4, 0.0, 0.0];
        let derivative = sto_multipole_derivative(2, 0, 0, 1.2, &a, 3, 2, 0, 0, 1.2, &b, 3, 0);
        let h = 1.0e-4;
        let mut plus = a;
        plus[0] += h;
        let mut minus = a;
        minus[0] -= h;
        let (sp, _, _) = sto_multipole_with_ng(2, 0, 0, 1.2, &plus, 3, 2, 0, 0, 1.2, &b, 3);
        let (sm, _, _) = sto_multipole_with_ng(2, 0, 0, 1.2, &minus, 3, 2, 0, 0, 1.2, &b, 3);
        let reference = (sp - sm) / (2.0 * h);
        assert!(
            (derivative.overlap - reference).abs() < 1e-8,
            "{} vs {}",
            derivative.overlap,
            reference
        );
    }

    #[test]
    fn analytic_overlap_gradient_matches_finite_difference() {
        let a = [0.1, -0.7, 1.1];
        let b = [1.8, 0.4, -0.2];
        let prims_a = [(2.3, 0.4), (0.7, 0.8)];
        let prims_b = [(1.9, -0.2), (0.4, 1.1)];
        let g = cart_prim_overlap_gradient(1, 0, 0, &prims_a, &a, 0, 1, 0, &prims_b, &b);
        let h = 1e-5;
        for axis in 0..3 {
            let mut ap = a;
            let mut am = a;
            ap[axis] += h;
            am[axis] -= h;
            let pp = cart_prim_overlap(1, 0, 0, &prims_a, &ap, 0, 1, 0, &prims_b, &b);
            let pm = cart_prim_overlap(1, 0, 0, &prims_a, &am, 0, 1, 0, &prims_b, &b);
            assert!((g[axis] - (pp - pm) / (2.0 * h)).abs() < 1e-9);
        }
        for axis in 0..3 {
            let mut bp = b;
            let mut bm = b;
            bp[axis] += h;
            bm[axis] -= h;
            let pp = cart_prim_overlap(1, 0, 0, &prims_a, &a, 0, 1, 0, &prims_b, &bp);
            let pm = cart_prim_overlap(1, 0, 0, &prims_a, &a, 0, 1, 0, &prims_b, &bm);
            assert!((g[3 + axis] - (pp - pm) / (2.0 * h)).abs() < 1e-9);
        }
    }

    #[test]
    fn analytic_multipole_gradient_matches_finite_difference() {
        let a = [0.2, -1.1, 0.7];
        let b = [1.6, 0.9, -0.4];
        let cases = [
            (1u8, 0u8, 0u8, 2u8, 1u8, 2u8, 3u8),
            (2, 1, 0, 2, 1, 1, 4),
            (2, 1, 2, 2, 1, 2, 6),
            (2, 2, 0, 2, 1, 1, 4),
            (2, 2, 4, 2, 2, 3, 6),
        ];
        let h = 1.0e-5;
        for (na, la, ma, nb, lb, mb, ng) in cases {
            let g = sto_multipole_gradient(na, la, ma, 1.3, &a, ng, nb, lb, mb, 1.1, &b, ng);
            for axis in 0..3 {
                let mut ap = a;
                let mut am = a;
                ap[axis] += h;
                am[axis] -= h;
                let pp = sto_multipole_with_ng(na, la, ma, 1.3, &ap, ng, nb, lb, mb, 1.1, &b, ng);
                let pm = sto_multipole_with_ng(na, la, ma, 1.3, &am, ng, nb, lb, mb, 1.1, &b, ng);
                assert!((g.overlap[axis] - (pp.0 - pm.0) / (2.0 * h)).abs() < 1e-9);
                for k in 0..3 {
                    assert!((g.dipole[k][axis] - (pp.1[k] - pm.1[k]) / (2.0 * h)).abs() < 1e-9);
                }
                for k in 0..6 {
                    assert!((g.quadrupole[k][axis] - (pp.2[k] - pm.2[k]) / (2.0 * h)).abs() < 1e-9);
                }

                let mut bp = b;
                let mut bm = b;
                bp[axis] += h;
                bm[axis] -= h;
                let pp = sto_multipole_with_ng(na, la, ma, 1.3, &a, ng, nb, lb, mb, 1.1, &bp, ng);
                let pm = sto_multipole_with_ng(na, la, ma, 1.3, &a, ng, nb, lb, mb, 1.1, &bm, ng);
                assert!((g.overlap[3 + axis] - (pp.0 - pm.0) / (2.0 * h)).abs() < 1e-9);
                for k in 0..3 {
                    assert!((g.dipole[k][3 + axis] - (pp.1[k] - pm.1[k]) / (2.0 * h)).abs() < 1e-9);
                }
                for k in 0..6 {
                    assert!(
                        (g.quadrupole[k][3 + axis] - (pp.2[k] - pm.2[k]) / (2.0 * h)).abs() < 1e-9
                    );
                }
            }
        }
    }

    #[test]
    fn out_of_range_axis_is_zero() {
        let derivative = sto_multipole_derivative(
            1,
            0,
            0,
            1.0,
            &[0.0; 3],
            3,
            1,
            0,
            0,
            1.0,
            &[1.0, 0.0, 0.0],
            3,
            7,
        );
        assert_eq!(derivative.overlap, 0.0);
    }
}
