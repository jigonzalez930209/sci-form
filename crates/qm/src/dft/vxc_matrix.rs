//! V_XC matrix assembly: evaluate basis functions on grid, contract with XC kernel.

use nalgebra::DMatrix;

use super::functionals::spin::{pbe_spin, svwn_spin};
use super::functionals::{pbe, svwn};
use super::grid::MolecularGrid;
use super::ks_fock::DftMethod;
use crate::scf::basis::{BasisFunction, BasisSet};

/// Evaluate all basis functions at a single point.
///
/// Returns a vector of φ_μ(r) for each basis function μ.
fn evaluate_basis_at_point(basis: &BasisSet, point: &[f64; 3]) -> Vec<f64> {
    basis
        .functions
        .iter()
        .map(|bf| bf.evaluate(point[0], point[1], point[2]))
        .collect()
}

/// Evaluate basis function gradients at a single point (for GGA).
fn evaluate_basis_gradient_at_point(basis: &BasisSet, point: &[f64; 3]) -> Vec<[f64; 3]> {
    let n = basis.functions.len();
    let mut gradients = vec![[0.0; 3]; n];

    for (mu, bf) in basis.functions.iter().enumerate() {
        let dx = point[0] - bf.center[0];
        let dy = point[1] - bf.center[1];
        let dz = point[2] - bf.center[2];
        let r2 = dx * dx + dy * dy + dz * dz;

        let [lx, ly, lz] = bf.angular;
        for prim in &bf.primitives {
            let exp_val = (-prim.alpha * r2).exp();
            let a = prim.alpha;
            let amp = BasisFunction::normalization(a, lx, ly, lz) * prim.coefficient * exp_val;
            let ax = if lx == 0 {
                0.0
            } else {
                lx as f64 * dx.powi(lx as i32 - 1)
            };
            let ay = if ly == 0 {
                0.0
            } else {
                ly as f64 * dy.powi(ly as i32 - 1)
            };
            let az = if lz == 0 {
                0.0
            } else {
                lz as f64 * dz.powi(lz as i32 - 1)
            };
            let px = dx.powi(lx as i32);
            let py = dy.powi(ly as i32);
            let pz = dz.powi(lz as i32);
            // ∂/∂x of x^lx exp(-a r²) = (lx x^{lx-1} - 2 a x^{lx+1}) exp, times the other powers.
            gradients[mu][0] += amp * (ax * py * pz - 2.0 * a * dx * px * py * pz);
            gradients[mu][1] += amp * (px * ay * pz - 2.0 * a * dy * px * py * pz);
            gradients[mu][2] += amp * (px * py * az - 2.0 * a * dz * px * py * pz);
        }
    }

    gradients
}

/// Compute electron density at a grid point from the density matrix.
fn compute_density_at_point(phi: &[f64], density: &DMatrix<f64>) -> f64 {
    let n = phi.len();
    let mut rho = 0.0;
    for mu in 0..n {
        for nu in 0..n {
            rho += density[(mu, nu)] * phi[mu] * phi[nu];
        }
    }
    rho.max(0.0)
}

/// Density gradient ∇ρ. σ = |∇ρ|² is the GGA ingredient.
fn compute_density_gradient(phi: &[f64], dphi: &[[f64; 3]], density: &DMatrix<f64>) -> [f64; 3] {
    let n = phi.len();
    let mut grad = [0.0f64; 3];

    for mu in 0..n {
        for nu in 0..n {
            let d = density[(mu, nu)];
            for dim in 0..3 {
                grad[dim] += d * (dphi[mu][dim] * phi[nu] + phi[mu] * dphi[nu][dim]);
            }
        }
    }

    grad
}

/// Build the V_XC matrix from the density matrix on the molecular grid.
///
/// Returns (V_xc, E_xc) where V_xc is the XC potential matrix (in Hartree)
/// and E_xc is the XC energy (in Hartree).
pub fn build_vxc_matrix(
    basis: &BasisSet,
    density: &DMatrix<f64>,
    grid: &MolecularGrid,
    method: DftMethod,
) -> (DMatrix<f64>, f64) {
    let n = basis.functions.len();
    let mut vxc = DMatrix::zeros(n, n);
    let mut exc_total = 0.0;

    for gp in &grid.points {
        let phi = evaluate_basis_at_point(basis, &gp.xyz);
        let rho = compute_density_at_point(&phi, density);

        if rho < 1e-20 {
            continue;
        }

        match method {
            DftMethod::Svwn => {
                let (exc, vxc_val) = svwn::svwn(rho);
                exc_total += gp.weight * rho * exc;

                for mu in 0..n {
                    for nu in mu..n {
                        let contrib = gp.weight * vxc_val * phi[mu] * phi[nu];
                        vxc[(mu, nu)] += contrib;
                        if mu != nu {
                            vxc[(nu, mu)] += contrib;
                        }
                    }
                }
            }
            // `DftMethod` is `#[non_exhaustive]` and PBE0 is feature-gated, so
            // every GGA variant shares this arm and only the exchange scale
            // differs: a hybrid keeps `1 - a` of the PBE exchange.
            gga => {
                let exchange_scale = 1.0 - gga.exact_exchange_fraction();
                let dphi = evaluate_basis_gradient_at_point(basis, &gp.xyz);
                let grad_rho = compute_density_gradient(&phi, &dphi, density);
                let sigma = grad_rho[0] * grad_rho[0]
                    + grad_rho[1] * grad_rho[1]
                    + grad_rho[2] * grad_rho[2];

                let (exc, vxc_rho, vxc_sigma) =
                    pbe::pbe_with_exchange_scale(rho, sigma, exchange_scale);
                exc_total += gp.weight * rho * exc;

                for mu in 0..n {
                    for nu in mu..n {
                        let mut contrib = gp.weight * vxc_rho * phi[mu] * phi[nu];

                        // ∫ 2 v_σ ∇ρ · (φ_ν ∇φ_μ + φ_μ ∇φ_ν)
                        for d in 0..3 {
                            contrib += gp.weight
                                * 2.0
                                * vxc_sigma
                                * grad_rho[d]
                                * (dphi[mu][d] * phi[nu] + phi[mu] * dphi[nu][d]);
                        }

                        vxc[(mu, nu)] += contrib;
                        if mu != nu {
                            vxc[(nu, mu)] += contrib;
                        }
                    }
                }
            }
        }
    }

    (vxc, exc_total)
}

/// Spin-polarised V_XC for SVWN-5 and PBE.
///
/// Returns `(V_XC^α, V_XC^β, E_XC)`: the two AO-basis potential matrices in
/// Hartree and the total exchange-correlation energy in Hartree. The semilocal
/// functional is unscaled: hybrids have no unrestricted path.
pub fn build_vxc_uks(
    basis: &BasisSet,
    density_a: &DMatrix<f64>,
    density_b: &DMatrix<f64>,
    grid: &MolecularGrid,
    method: DftMethod,
) -> (DMatrix<f64>, DMatrix<f64>, f64) {
    let n = basis.functions.len();
    let mut vxc = [DMatrix::zeros(n, n), DMatrix::zeros(n, n)];
    let mut exc_total = 0.0;
    for gp in &grid.points {
        let phi = evaluate_basis_at_point(basis, &gp.xyz);
        let rho_a = compute_density_at_point(&phi, density_a);
        let rho_b = compute_density_at_point(&phi, density_b);
        let rho = rho_a + rho_b;
        if rho < 1e-20 {
            continue;
        }

        // `field[σ]` is ∂(ρε)/∂∇ρ_σ; it vanishes for the LDA.
        let (xc, dphi, field) = if method == DftMethod::Svwn {
            (svwn_spin(rho_a, rho_b), None, [[0.0; 3]; 2])
        } else {
            let dphi = evaluate_basis_gradient_at_point(basis, &gp.xyz);
            let ga = compute_density_gradient(&phi, &dphi, density_a);
            let gb = compute_density_gradient(&phi, &dphi, density_b);
            let total = [ga[0] + gb[0], ga[1] + gb[1], ga[2] + gb[2]];
            let norm2 = |g: &[f64; 3]| g.iter().map(|x| x * x).sum::<f64>();
            let xc = pbe_spin(rho_a, rho_b, norm2(&ga), norm2(&gb), norm2(&total));
            let field = [(ga, xc.v_sigma_same[0]), (gb, xc.v_sigma_same[1])].map(|(g, v)| {
                std::array::from_fn(|d| 2.0 * (v * g[d] + xc.v_sigma_total * total[d]))
            });
            (xc, Some(dphi), field)
        };
        exc_total += gp.weight * rho * xc.exc;

        for (spin, matrix) in vxc.iter_mut().enumerate() {
            for mu in 0..n {
                for nu in mu..n {
                    let mut value = xc.v_rho[spin] * phi[mu] * phi[nu];
                    if let Some(dphi) = &dphi {
                        for d in 0..3 {
                            value +=
                                field[spin][d] * (dphi[mu][d] * phi[nu] + phi[mu] * dphi[nu][d]);
                        }
                    }
                    matrix[(mu, nu)] += gp.weight * value;
                    if mu != nu {
                        matrix[(nu, mu)] += gp.weight * value;
                    }
                }
            }
        }
    }
    let [alpha, beta] = vxc;
    (alpha, beta, exc_total)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dft::grid::{GridQuality, MolecularGrid};
    use crate::dft::ks_fock::DftMethod;
    use crate::scf::basis::BasisSet;
    use crate::scf::density_matrix::build_density_matrix;
    use crate::scf::types::MolecularSystem;
    use nalgebra::DMatrix;

    fn h2_vxc_setup() -> (BasisSet, DMatrix<f64>, MolecularGrid) {
        let system =
            MolecularSystem::from_angstrom(&[1, 1], &[[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]], 0, 1);
        let basis = BasisSet::sto3g(&system.atomic_numbers, &system.positions_bohr);
        let n = basis.functions.len();
        // Simple identity-like density
        let c = DMatrix::identity(n, n);
        let density = build_density_matrix(&c, 1);
        let grid = MolecularGrid::build(
            &system.atomic_numbers,
            &system.positions_bohr,
            GridQuality::Coarse,
        );
        (basis, density, grid)
    }

    #[test]
    fn vxc_matrix_is_symmetric_svwn() {
        let (basis, density, grid) = h2_vxc_setup();
        let (vxc, _exc) = build_vxc_matrix(&basis, &density, &grid, DftMethod::Svwn);
        let n = vxc.nrows();
        for i in 0..n {
            for j in 0..n {
                assert!(
                    (vxc[(i, j)] - vxc[(j, i)]).abs() < 1e-12,
                    "V_XC should be symmetric"
                );
            }
        }
    }

    #[test]
    fn vxc_xc_energy_negative_for_svwn() {
        let (basis, density, grid) = h2_vxc_setup();
        let (_vxc, exc) = build_vxc_matrix(&basis, &density, &grid, DftMethod::Svwn);
        assert!(exc < 0.0, "XC energy should be negative, got {exc}");
    }

    #[test]
    fn vxc_pbe_runs_without_panic() {
        let (basis, density, grid) = h2_vxc_setup();
        let (_vxc, _exc) = build_vxc_matrix(&basis, &density, &grid, DftMethod::Pbe);
    }
}
