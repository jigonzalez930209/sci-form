//! V_XC matrix assembly: evaluate basis functions on grid, contract with XC kernel.

use nalgebra::DMatrix;

use super::functionals::spin::{pbe_spin, svwn_spin};
use super::functionals::{pbe, svwn};
use super::grid::{GridPoint, MolecularGrid};
use super::ks_fock::DftMethod;
use crate::scf::basis::{BasisFunction, BasisSet};

/// Grid points handled together.
const BATCH: usize = 128;

/// Basis functions and their gradients at a batch of points, one column per point.
struct BasisValues<'a> {
    basis: &'a BasisSet,
    /// Normalised coefficients of the primitives of each function.
    amplitudes: Vec<Vec<f64>>,
    /// Whether each function has the centre and the exponents of the one before it.
    same_radial: Vec<bool>,
    phi: DMatrix<f64>,
    gradient: [DMatrix<f64>; 3],
}

impl<'a> BasisValues<'a> {
    fn new(basis: &'a BasisSet) -> Self {
        let functions = &basis.functions;
        let amplitudes = functions
            .iter()
            .map(|f| {
                let [x, y, z] = f.angular;
                f.primitives
                    .iter()
                    .map(|p| BasisFunction::normalization(p.alpha, x, y, z) * p.coefficient)
                    .collect()
            })
            .collect();
        let same = |a: &BasisFunction, b: &BasisFunction| {
            a.center == b.center
                && a.primitives.len() == b.primitives.len()
                && a.primitives
                    .iter()
                    .zip(&b.primitives)
                    .all(|(p, q)| p.alpha == q.alpha)
        };
        let same_radial = (0..functions.len())
            .map(|i| i > 0 && same(&functions[i - 1], &functions[i]))
            .collect();
        let empty = || DMatrix::zeros(functions.len(), BATCH);
        Self {
            basis,
            amplitudes,
            same_radial,
            phi: empty(),
            gradient: [empty(), empty(), empty()],
        }
    }

    fn evaluate(&mut self, points: &[GridPoint], with_gradient: bool) {
        let mut exponentials: Vec<f64> = Vec::new();
        for (g, point) in points.iter().enumerate() {
            for (mu, f) in self.basis.functions.iter().enumerate() {
                let d: [f64; 3] = std::array::from_fn(|k| point.xyz[k] - f.center[k]);
                if !self.same_radial[mu] {
                    let r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
                    exponentials.clear();
                    exponentials.extend(f.primitives.iter().map(|p| (-p.alpha * r2).exp()));
                }
                // Radial part and its derivative with respect to r²/2.
                let (mut radial, mut slope) = (0.0, 0.0);
                for ((p, amplitude), e) in f
                    .primitives
                    .iter()
                    .zip(&self.amplitudes[mu])
                    .zip(&exponentials)
                {
                    radial += amplitude * e;
                    slope -= 2.0 * p.alpha * amplitude * e;
                }
                let powers: [f64; 3] = std::array::from_fn(|k| d[k].powi(f.angular[k] as i32));
                let angular = powers[0] * powers[1] * powers[2];
                self.phi[(mu, g)] = angular * radial;
                if with_gradient {
                    for k in 0..3 {
                        let l = f.angular[k];
                        let mut value = d[k] * angular * slope;
                        if l > 0 {
                            value += l as f64
                                * d[k].powi(l as i32 - 1)
                                * powers[(k + 1) % 3]
                                * powers[(k + 2) % 3]
                                * radial;
                        }
                        self.gradient[k][(mu, g)] = value;
                    }
                }
            }
        }
    }
}

/// Exchange-correlation at one point, for `N` densities.
struct XcPoint<const N: usize> {
    /// Energy per electron.
    energy: f64,
    /// Derivative of the energy density with respect to each density.
    potential: [f64; N],
    /// Derivative with respect to the gradient of each density. Zero for the LDA.
    field: [[f64; 3]; N],
}

/// Integrate the potential matrices of `N` densities and the energy.
fn integrate<const N: usize>(
    basis: &BasisSet,
    densities: [&DMatrix<f64>; N],
    grid: &MolecularGrid,
    with_gradient: bool,
    kernel: impl Fn([f64; N], [[f64; 3]; N]) -> XcPoint<N>,
) -> ([DMatrix<f64>; N], f64) {
    let n = basis.functions.len();
    let symmetric = densities.map(|d| (d + d.transpose()) * 0.5);
    let mut values = BasisValues::new(basis);
    // Half of each matrix: the other half is its transpose.
    let mut halves: [DMatrix<f64>; N] = std::array::from_fn(|_| DMatrix::zeros(n, n));
    let mut weighted: [DMatrix<f64>; N] = std::array::from_fn(|_| DMatrix::zeros(n, BATCH));
    let mut energy = 0.0;
    for points in grid.points.chunks(BATCH) {
        let size = points.len();
        values.evaluate(points, with_gradient);
        let phi = values.phi.columns(0, size);
        let contracted = symmetric.each_ref().map(|d| d * phi);
        for (g, point) in points.iter().enumerate() {
            let rho: [f64; N] =
                std::array::from_fn(|s| phi.column(g).dot(&contracted[s].column(g)).max(0.0));
            let total: f64 = rho.iter().sum();
            if total < 1e-20 {
                weighted.iter_mut().for_each(|w| w.column_mut(g).fill(0.0));
                continue;
            }
            let mut slope = [[0.0; 3]; N];
            if with_gradient {
                for (slope, contracted) in slope.iter_mut().zip(&contracted) {
                    for (value, gradient) in slope.iter_mut().zip(&values.gradient) {
                        *value = 2.0 * gradient.column(g).dot(&contracted.column(g));
                    }
                }
            }
            let xc = kernel(rho, slope);
            energy += point.weight * total * xc.energy;
            for (s, weighted) in weighted.iter_mut().enumerate() {
                let mut column = weighted.column_mut(g);
                column.axpy(0.5 * point.weight * xc.potential[s], &phi.column(g), 0.0);
                if with_gradient {
                    for (field, gradient) in xc.field[s].iter().zip(&values.gradient) {
                        column.axpy(point.weight * field, &gradient.column(g), 1.0);
                    }
                }
            }
        }
        for (half, weighted) in halves.iter_mut().zip(&weighted) {
            half.gemm(1.0, &phi, &weighted.columns(0, size).transpose(), 1.0);
        }
    }
    (halves.map(|half| &half + half.transpose()), energy)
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
    // A hybrid keeps `1 - a` of the PBE exchange.
    let exchange_scale = 1.0 - method.exact_exchange_fraction();
    let lda = method == DftMethod::Svwn;
    let ([vxc], energy) = integrate(basis, [density], grid, !lda, |[rho], [slope]| {
        if lda {
            let (energy, potential) = svwn::svwn(rho);
            return XcPoint {
                energy,
                potential: [potential],
                field: [[0.0; 3]],
            };
        }
        let (energy, potential, v_sigma) =
            pbe::pbe_with_exchange_scale(rho, norm2(&slope), exchange_scale);
        XcPoint {
            energy,
            potential: [potential],
            field: [slope.map(|g| 2.0 * v_sigma * g)],
        }
    });
    (vxc, energy)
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
    let lda = method == DftMethod::Svwn;
    let densities = [density_a, density_b];
    let ([alpha, beta], energy) = integrate(basis, densities, grid, !lda, |[a, b], [ga, gb]| {
        if lda {
            let xc = svwn_spin(a, b);
            return XcPoint {
                energy: xc.exc,
                potential: xc.v_rho,
                field: [[0.0; 3]; 2],
            };
        }
        let total: [f64; 3] = std::array::from_fn(|k| ga[k] + gb[k]);
        let xc = pbe_spin(a, b, norm2(&ga), norm2(&gb), norm2(&total));
        let field = [(ga, xc.v_sigma_same[0]), (gb, xc.v_sigma_same[1])]
            .map(|(g, v)| std::array::from_fn(|k| 2.0 * (v * g[k] + xc.v_sigma_total * total[k])));
        XcPoint {
            energy: xc.exc,
            potential: xc.v_rho,
            field,
        }
    });
    (alpha, beta, energy)
}

fn norm2(v: &[f64; 3]) -> f64 {
    v.iter().map(|x| x * x).sum()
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
