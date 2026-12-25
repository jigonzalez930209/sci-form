//! Born Radii and GB Kernel — Core
//!
//! Hawkins-Cramer-Truhlar (HCT) Born radii with Onufriev-Bashford-Case
//! corrections, and the generalized Born f_GB kernel.

/// Per-atom intrinsic radii (Å) by atomic number (Bondi radii).
pub fn intrinsic_radius(z: u8) -> f64 {
    match z {
        1 => 1.20,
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
        _ => 1.70,
    }
}

/// Radii convention behind the effective Born radii.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
#[non_exhaustive]
pub enum BornRadiiSet {
    /// Bondi radii, OpenMM's per-element descreening scales and the 0.09 Å
    /// offset of OBC-II (Onufriev, Bashford, Case 2004). The default.
    #[default]
    Obc2,
    /// The conventions of tblite's generic GB model: COSMO radii (Klamt), a
    /// uniform descreening scale of 0.8 and no offset. Use it to compare with
    /// xtb/tblite solvation energies.
    Cosmo,
}

/// COSMO atomic radius (Å) of Klamt et al. as used by tblite/xtb.
pub fn cosmo_radius(z: u8) -> f64 {
    match z {
        1 => 1.30,
        6 => 2.00,
        7 => 1.83,
        8 | 9 => 1.72,
        14 => 2.48,
        15 => 2.11,
        16 => 2.16,
        17 => 2.05,
        35 => 2.16,
        53 => 2.32,
        _ => 2.00,
    }
}

/// Result of Born radii calculation.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct AlpbBornRadii {
    /// Effective Born radii per atom (Å).
    pub radii: Vec<f64>,
    /// Intrinsic radii used (Å).
    pub intrinsic: Vec<f64>,
}

/// Element-specific HCT descreening factor `S_x` (dimensionless), as tabulated
/// by OpenMM for the OBC models.
///
/// It corrects the pairwise sum for the overlap between neighbouring spheres.
pub fn descreening_scale(z: u8) -> f64 {
    match z {
        1 => 0.85,
        6 => 0.72,
        7 => 0.79,
        8 => 0.85,
        9 => 0.88,
        15 => 0.86,
        16 => 0.96,
        _ => 0.80,
    }
}

/// OBC offset (Å) subtracted from the intrinsic radii (0.009 nm in OpenMM).
pub const OBC_OFFSET: f64 = 0.09;

/// Compute effective Born radii with the OBC-II model.
///
/// The pairwise descreening integral is the analytical expression of Hawkins,
/// Cramer and Truhlar, with the parameters of Onufriev, Bashford and Case
/// (Proteins 2004, 55, 383) as used by OpenMM's OBC-II model:
///
/// ```text
/// or_i  = radius_i - 0.09 Å
/// I_ij  = 0.5 * ( 1/L - 1/U
///                + 0.25*(1/U^2 - 1/L^2)*(r - sr2^2/r)
///                + 0.5*ln(L/U)/r + C )
/// U     = r + sr2            sr2 = S_j * or_j
/// L     = max(or_i, |r - sr2|)
/// C     = 2*(1/or_i - 1/L)   if sr2 >= r + or_i else 0
/// psi_i = sum_j I_ij
/// 1/R_i = 1/or_i - tanh(a*psi - b*psi^2 + c*psi^3)/radius_i   with psi = psi_i*or_i
/// ```
///
/// `probe_radius` is validated but does not enter the model: it only matters
/// for the surface-area term of the solvation energies.
///
/// # Errors
///
/// Returns `Err` when the geometry is invalid (mismatched lengths, empty
/// system, non-finite coordinates) or when the probe radius is negative or
/// non-finite.
pub fn compute_born_radii(
    elements: &[u8],
    positions: &[[f64; 3]],
    probe_radius: f64,
) -> Result<AlpbBornRadii, String> {
    compute_born_radii_with(elements, positions, probe_radius, BornRadiiSet::Obc2)
}

/// [`compute_born_radii`] with an explicit radii convention.
///
/// # Errors
///
/// As [`compute_born_radii`].
pub fn compute_born_radii_with(
    elements: &[u8],
    positions: &[[f64; 3]],
    probe_radius: f64,
    set: BornRadiiSet,
) -> Result<AlpbBornRadii, String> {
    crate::validation::validate_molecular_geometry(elements, positions)?;
    crate::validation::validate_atomic_numbers(elements)?;
    crate::validation::validate_probe_radius(probe_radius)?;
    let (intrinsic, scale, offset): (Vec<f64>, Vec<f64>, f64) = match set {
        BornRadiiSet::Cosmo => (
            elements.iter().map(|&z| cosmo_radius(z)).collect(),
            vec![0.8; elements.len()],
            0.0,
        ),
        _ => (
            elements.iter().map(|&z| intrinsic_radius(z)).collect(),
            elements.iter().map(|&z| descreening_scale(z)).collect(),
            OBC_OFFSET,
        ),
    };
    Ok(AlpbBornRadii {
        radii: obc_radii(&intrinsic, &scale, offset, positions),
        intrinsic,
    })
}

/// OBC-II effective radii for explicit intrinsic radii, scales and offset.
fn obc_radii(radius: &[f64], scale: &[f64], offset: f64, positions: &[[f64; 3]]) -> Vec<f64> {
    let n = radius.len();
    let orad: Vec<f64> = radius.iter().map(|&r| (r - offset).max(0.1)).collect();

    let alpha = 1.0;
    let beta = 0.8;
    let gamma = 4.85;

    // Adaptive Born radius cap: largest intrinsic radius + 2× max pairwise
    // distance, with a floor of 50 Å. This prevents non-physical clamping
    // for large molecular systems.
    let mut max_dist: f64 = 0.0;
    for i in 0..n {
        for j in (i + 1)..n {
            let dx = positions[i][0] - positions[j][0];
            let dy = positions[i][1] - positions[j][1];
            let dz = positions[i][2] - positions[j][2];
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            if d > max_dist {
                max_dist = d;
            }
        }
    }
    let born_cap = (max_dist + 10.0).max(50.0);

    let mut born_radii = vec![0.0; n];

    for i in 0..n {
        let or_i = orad[i];
        let mut psi = 0.0f64;

        for j in 0..n {
            if i == j {
                continue;
            }
            let dx = positions[i][0] - positions[j][0];
            let dy = positions[i][1] - positions[j][1];
            let dz = positions[i][2] - positions[j][2];
            let r = (dx * dx + dy * dy + dz * dz).sqrt();
            if r < 1e-10 {
                continue;
            }
            let sr2 = scale[j] * orad[j];
            if r + sr2 < or_i {
                // The pair does not reach the descreening sphere of atom i.
                continue;
            }
            let u = r + sr2;
            let d = (r - sr2).abs();
            let l = or_i.max(d);
            let inv_l = 1.0 / l;
            let inv_u = 1.0 / u;
            // Atom j completely inside the descreening sphere of atom i.
            let c = if sr2 >= r + or_i {
                2.0 * (1.0 / or_i - inv_l)
            } else {
                0.0
            };
            let integral = 0.5
                * (inv_l - inv_u
                    + 0.25 * (inv_u * inv_u - inv_l * inv_l) * (r - sr2 * sr2 / r)
                    + 0.5 * (l / u).ln() / r
                    + c);
            psi += integral;
        }

        let psi_scaled = psi * or_i;
        let tanh_val =
            (alpha * psi_scaled - beta * psi_scaled.powi(2) + gamma * psi_scaled.powi(3)).tanh();

        let inv_r_eff = 1.0 / or_i - tanh_val / radius[i];
        born_radii[i] = if inv_r_eff > 1e-10 {
            (1.0 / inv_r_eff).min(born_cap)
        } else {
            born_cap
        };
    }

    born_radii
}

/// Generalized Born kernel f_GB.
///
/// f_GB = sqrt(r_ij² + R_i R_j exp(-r_ij²/(4 R_i R_j)))
pub fn gb_kernel(r_ij: f64, r_i: f64, r_j: f64) -> f64 {
    let ri_rj = r_i * r_j;
    if ri_rj < 1e-15 {
        return r_ij;
    }
    (r_ij * r_ij + ri_rj * (-r_ij * r_ij / (4.0 * ri_rj)).exp()).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_born_radii_positive() {
        let elements = [8, 1, 1];
        let pos = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = compute_born_radii(&elements, &pos, 1.4).expect("valid input");
        for &r in &result.radii {
            assert!(r > 0.0 && r < 100.0, "Born radius = {}", r);
        }
    }

    #[test]
    fn c_m1_born_radii_reject_a_short_position_list() {
        let elements = [8, 1, 1];
        let pos = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0]];
        let err = compute_born_radii(&elements, &pos, 1.4)
            .expect_err("a short position list must be rejected, not panic");
        assert!(err.contains("positions has 2 entries"), "{}", err);
    }

    #[test]
    fn c_h4_born_radii_reject_a_negative_probe_radius() {
        let elements = [8, 1, 1];
        let pos = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let err = compute_born_radii(&elements, &pos, -1.0)
            .expect_err("a negative probe radius must be rejected");
        assert!(err.contains("probe_radius"), "{}", err);
    }

    #[test]
    fn test_gb_kernel_asymptotic() {
        let f = gb_kernel(10.0, 1.5, 1.5);
        assert!((f - 10.0).abs() < 0.1, "f_GB at r=10: {}", f);
    }

    #[test]
    fn test_gb_kernel_self() {
        let f = gb_kernel(0.0, 1.5, 1.5);
        assert!((f - 1.5).abs() < 0.01, "f_GB self: {}", f);
    }

    /// With tblite's generic conventions (COSMO radii, a uniform scale of 0.8
    /// and no offset) the same code reproduces its `gb-solvation` energy
    /// (ε = 78.5, Still kernel, GFN2-xTB) to 0.002 kcal/mol. With self-consistent
    /// charges the energy difference is ½·qᵥ·Φ·qₛ.
    #[test]
    fn obc_radii_reproduce_tblite_gb_energies() {
        type Case = (
            &'static [u8],
            &'static [[f64; 3]],
            &'static [f64],
            &'static [f64],
            f64,
        );
        // Elements, positions (Å), vacuum charges, solvated charges, ΔE (kcal/mol).
        let cases: [Case; 3] = [
            (
                &[8, 1, 1],
                &[
                    [0.005345, 0.397779, 0.000000],
                    [-0.766071, -0.188633, 0.000000],
                    [0.760727, -0.209147, 0.000000],
                ],
                &[-0.560957, 0.280479, 0.280479],
                &[-0.609332, 0.304666, 0.304666],
                -3.3147,
            ),
            (
                &[6, 6, 6, 8, 1, 1, 1, 1, 1, 1],
                &[
                    [-1.241700, 0.185363, -0.305641],
                    [-0.088461, -0.193596, 0.583600],
                    [1.289571, -0.080595, -0.010183],
                    [-0.263624, -0.576943, 1.739202],
                    [-1.143272, 1.230987, -0.607473],
                    [-1.253654, -0.462103, -1.185848],
                    [-2.182612, 0.061151, 0.237539],
                    [2.035963, -0.382092, 0.729944],
                    [1.368703, -0.737631, -0.879758],
                    [1.479084, 0.955459, -0.301381],
                ],
                &[
                    -0.136494, 0.240476, -0.136494, -0.367726, 0.065818, 0.065818, 0.068484,
                    0.068484, 0.065818, 0.065818,
                ],
                &[
                    -0.136234, 0.243143, -0.136234, -0.409466, 0.077211, 0.077211, 0.064974,
                    0.064974, 0.077211, 0.077211,
                ],
                -2.4280,
            ),
            (
                &[7, 6, 7, 8, 1, 1, 1, 1],
                &[
                    [-1.124060, -0.272726, -0.003077],
                    [-0.002172, 0.478238, -0.019301],
                    [1.126469, -0.261409, 0.024574],
                    [-0.007698, 1.696045, -0.068381],
                    [-1.090570, -1.089001, 0.590801],
                    [-1.965245, 0.281655, 0.101198],
                    [1.962665, 0.290353, -0.124236],
                    [1.100611, -1.123155, -0.501577],
                ],
                &[
                    -0.311000, 0.348604, -0.310993, -0.474788, 0.182213, 0.191875, 0.191874,
                    0.182214,
                ],
                &[
                    -0.304787, 0.346384, -0.304779, -0.532375, 0.204586, 0.193191, 0.193192,
                    0.204588,
                ],
                -4.8134,
            ),
        ];
        let cosmo = |z: u8| match z {
            1 => 1.30,
            6 => 2.00,
            7 => 1.83,
            _ => 1.72,
        };
        for (elements, positions, q_vac, q_solv, reference) in cases {
            let radius: Vec<f64> = elements.iter().map(|&z| cosmo(z)).collect();
            let radii = obc_radii(&radius, &vec![0.8; elements.len()], 0.0, positions);
            let mut sum = 0.0;
            for i in 0..elements.len() {
                for j in 0..elements.len() {
                    let d: f64 = (0..3)
                        .map(|k| (positions[i][k] - positions[j][k]).powi(2))
                        .sum::<f64>()
                        .sqrt();
                    sum += q_vac[i] * q_solv[j] / gb_kernel(d, radii[i], radii[j]);
                }
            }
            let energy = -0.5 * 332.0637 * (1.0 - 1.0 / 78.5) * sum;
            assert!((energy - reference).abs() < 2e-3, "{energy} vs {reference}");
        }
    }

    /// An isolated atom keeps its intrinsic radius minus the 0.09 Å offset.
    #[test]
    fn isolated_atom_radius_is_offset_by_nine_hundredths() {
        let r = compute_born_radii(&[8], &[[0.0; 3]], 1.4).unwrap().radii[0];
        assert!((r - 1.43).abs() < 1e-12, "{r}");
    }
}
