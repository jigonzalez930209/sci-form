//! Mulliken populations from sparse matrices, at a cost that grows linearly
//! with the size of a system with a gap or a finite temperature.
//!
//! Every matrix is kept sparse by dropping elements below a threshold after
//! each product. The density matrix of an insulator, or of any system at a
//! finite electronic temperature, decays exponentially with distance, so the
//! number of elements kept per row stops growing with the size.
//!
//! 1. `Z = S^(-1/2)` by iterative refinement (Niklasson, *Phys. Rev. B* 2004,
//!    70, 193102).
//! 2. At zero temperature, second-order spectral projection of `Z H Z`
//!    (Niklasson, *Phys. Rev. B* 2002, 66, 155115). At finite temperature, a
//!    Fermi operator at a high temperature, cooled by repeated doubling of
//!    `1/kT`.
//! 3. Populations `(P S)_{mu mu}` from row products.

use super::density::{fermi_dirac_coefficients, validate_atom_map, KpmMullikenResult};
use super::SparseMatrix;

/// Boltzmann constant in eV/K.
const KB_EV: f64 = 8.617333262e-5;

/// Symmetric matrix stored as sorted rows of `(column, value)`.
#[derive(Clone)]
struct Rows(Vec<Vec<(usize, f64)>>);

/// Apply `f` to every row index, in parallel when the feature is on.
fn build_rows<F>(n: usize, f: F) -> Rows
where
    F: Fn(usize, &mut Accumulator) -> Vec<(usize, f64)> + Sync + Send,
{
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        Rows(
            (0..n)
                .into_par_iter()
                .map_init(|| Accumulator::new(n), |work, i| f(i, work))
                .collect(),
        )
    }
    #[cfg(not(feature = "parallel"))]
    {
        let mut work = Accumulator::new(n);
        Rows((0..n).map(|i| f(i, &mut work)).collect())
    }
}

/// Dense scratch row with the list of the columns in use.
struct Accumulator {
    values: Vec<f64>,
    used: Vec<bool>,
    columns: Vec<usize>,
}

impl Accumulator {
    fn new(n: usize) -> Self {
        Self {
            values: vec![0.0; n],
            used: vec![false; n],
            columns: Vec::new(),
        }
    }

    fn add(&mut self, column: usize, value: f64) {
        if !std::mem::replace(&mut self.used[column], true) {
            self.columns.push(column);
        }
        self.values[column] += value;
    }

    /// Take the row out, dropping off-diagonal elements up to `threshold`.
    fn take(&mut self, row: usize, threshold: f64) -> Vec<(usize, f64)> {
        self.columns.sort_unstable();
        let mut out = Vec::new();
        for &j in &self.columns {
            let value = std::mem::take(&mut self.values[j]);
            self.used[j] = false;
            if j == row || value.abs() > threshold {
                out.push((j, value));
            }
        }
        self.columns.clear();
        out
    }
}

impl Rows {
    fn from_sparse(m: &SparseMatrix) -> Self {
        Self(
            (0..m.n)
                .map(|i| {
                    let range = m.row_offsets[i]..m.row_offsets[i + 1];
                    let columns = m.col_indices[range.clone()].iter().copied();
                    columns.zip(m.values[range].iter().copied()).collect()
                })
                .collect(),
        )
    }

    fn identity(n: usize, scale: f64) -> Self {
        Self((0..n).map(|i| vec![(i, scale)]).collect())
    }

    fn len(&self) -> usize {
        self.0.len()
    }

    fn multiply(&self, other: &Self, threshold: f64) -> Self {
        build_rows(self.len(), |i, work| {
            for &(k, a) in &self.0[i] {
                for &(j, b) in &other.0[k] {
                    work.add(j, a * b);
                }
            }
            work.take(i, threshold)
        })
    }

    /// `x * self + y * other + z * I`.
    fn combine(&self, x: f64, other: &Self, y: f64, z: f64) -> Self {
        build_rows(self.len(), |i, work| {
            for &(j, a) in &self.0[i] {
                work.add(j, x * a);
            }
            for &(j, b) in &other.0[i] {
                work.add(j, y * b);
            }
            work.add(i, z);
            work.take(i, 0.0)
        })
    }

    fn shifted(&self, scale: f64, shift: f64) -> Self {
        self.combine(scale, &Self(vec![Vec::new(); self.len()]), 0.0, shift)
    }

    fn trace(&self) -> f64 {
        let diagonal = |(i, row): (usize, &Vec<(usize, f64)>)| {
            row.iter().find(|&&(j, _)| j == i).map_or(0.0, |&(_, v)| v)
        };
        self.0.iter().enumerate().map(diagonal).sum()
    }

    /// Row-wise products `sum_j A_ij B_ij`.
    fn row_products<'a>(&'a self, other: &'a Self) -> impl Iterator<Item = f64> + 'a {
        self.0.iter().zip(&other.0).map(|(a, b)| {
            let (mut p, mut q, mut sum) = (0, 0, 0.0);
            while p < a.len() && q < b.len() {
                match a[p].0.cmp(&b[q].0) {
                    std::cmp::Ordering::Less => p += 1,
                    std::cmp::Ordering::Greater => q += 1,
                    std::cmp::Ordering::Equal => {
                        sum += a[p].1 * b[q].1;
                        p += 1;
                        q += 1;
                    }
                }
            }
            sum
        })
    }

    /// Gershgorin bounds of the spectrum.
    fn bounds(&self) -> (f64, f64) {
        let mut range = (f64::INFINITY, f64::NEG_INFINITY);
        for (i, row) in self.0.iter().enumerate() {
            let (mut center, mut radius) = (0.0, 0.0);
            for &(j, v) in row {
                if i == j {
                    center = v;
                } else {
                    radius += v.abs();
                }
            }
            range = (range.0.min(center - radius), range.1.max(center + radius));
        }
        range
    }

    /// Largest deviation from the identity, by element.
    fn distance_to_identity(&self) -> f64 {
        let off = |(i, row): (usize, &Vec<(usize, f64)>)| {
            row.iter()
                .map(|&(j, v)| (v - f64::from(u8::from(i == j))).abs())
                .fold(0.0, f64::max)
        };
        self.0.iter().enumerate().map(off).fold(0.0, f64::max)
    }
}

/// Mulliken charges by atom from sparse Hamiltonian and overlap matrices.
///
/// Gives the charges of [`super::compute_kpm_mulliken_atoms`] with an error set
/// by `threshold`, the size below which matrix elements are dropped: `1e-6`
/// keeps charges good to about 1e-4 e. No dense matrix is formed.
///
/// `config.order` and `config.n_vectors` are not used. `h` is in eV.
///
/// # Errors
///
/// Returns an error for the invalid inputs of the dense function, a threshold
/// outside `0..0.01`, an overlap matrix that is not positive definite, and at
/// zero temperature for a system without a gap at the given electron count,
/// whose density matrix is not sparse: give it a temperature, or use the dense
/// function.
///
/// # Example
///
/// ```
/// use sci_form_qm::kpm::{compute_kpm_mulliken_sparse, KpmConfig, SparseMatrix};
///
/// // Sixty H₂ molecules in a row, one orbital per atom.
/// let n = 120;
/// let (mut h, mut s) = (Vec::new(), Vec::new());
/// for i in 0..n {
///     h.push((i, i, -13.6));
///     s.push((i, i, 1.0));
///     if i % 2 == 0 {
///         h.extend([(i, i + 1, -14.0), (i + 1, i, -14.0)]);
///         s.extend([(i, i + 1, 0.6), (i + 1, i, 0.6)]);
///     }
/// }
/// let (h, s) = (SparseMatrix::from_triplets(n, &h), SparseMatrix::from_triplets(n, &s));
/// let owner: Vec<usize> = (0..n).collect();
/// let result = compute_kpm_mulliken_sparse(
///     &h, &s, n, &vec![1.0; n], &owner, &KpmConfig::default(), 1e-7,
/// ).unwrap();
/// assert!(result.charges.iter().all(|q| q.abs() < 1e-5));
/// ```
pub fn compute_kpm_mulliken_sparse(
    h: &SparseMatrix,
    s: &SparseMatrix,
    n_electrons: usize,
    nuclear_charges: &[f64],
    orbital_atom: &[usize],
    config: &super::KpmConfig,
    threshold: f64,
) -> Result<KpmMullikenResult, String> {
    let n = h.n;
    if n == 0 || s.n != n {
        return Err(format!(
            "Hamiltonian and overlap must be non-empty and of one size, got {n} and {}",
            s.n
        ));
    }
    if h.values.iter().chain(&s.values).any(|v| !v.is_finite()) {
        return Err("Hamiltonian and overlap matrices must be finite".into());
    }
    if !(0.0..0.01).contains(&threshold) {
        return Err(format!(
            "drop threshold must be between 0 and 0.01, got {threshold}"
        ));
    }
    if !config.temperature.is_finite() || config.temperature < 0.0 {
        return Err(format!(
            "KPM temperature must be finite and >= 0 (got {})",
            config.temperature
        ));
    }
    if n_electrons == 0 || n_electrons > 2 * n {
        return Err(format!(
            "{n_electrons} electrons do not fit in {n} spatial orbitals (at least 1 is needed)"
        ));
    }
    validate_atom_map(n, nuclear_charges, orbital_atom)?;

    let s = Rows::from_sparse(s);
    let z = inverse_square_root(&s, threshold)?;
    let h_orth = z
        .multiply(&Rows::from_sparse(h), threshold)
        .multiply(&z, threshold);
    let target = n_electrons as f64 / 2.0;
    let (p, fermi_level) = if config.temperature < 1e-10 {
        spectral_projection(&h_orth, target, threshold)?
    } else {
        thermal(
            &h_orth,
            target,
            1.0 / (KB_EV * config.temperature),
            threshold,
        )?
    };

    // (P_AO S)_mm = sum_k (Z P)_mk (S Z)_mk, with a factor 2 for spin.
    let zp = z.multiply(&p, threshold);
    let sz = s.multiply(&z, threshold);
    let orbital_populations: Vec<f64> = zp.row_products(&sz).map(|v| 2.0 * v).collect();
    let mut charges = nuclear_charges.to_vec();
    for (&atom, population) in orbital_atom.iter().zip(&orbital_populations) {
        charges[atom] -= population;
    }
    Ok(KpmMullikenResult {
        charges,
        n_electrons_kpm: orbital_populations.iter().sum(),
        orbital_populations,
        n_electrons_target: n_electrons,
        fermi_level,
    })
}

/// `S^(-1/2)` by third-order refinement from a scaled identity.
fn inverse_square_root(s: &Rows, threshold: f64) -> Result<Rows, String> {
    let n = s.len();
    let (_, largest) = s.bounds();
    if largest <= 0.0 {
        return Err("overlap matrix is not positive definite".into());
    }
    // Puts every eigenvalue of Z S Z in (0, 1].
    let mut z = Rows::identity(n, largest.powf(-0.5));
    let mut previous = f64::INFINITY;
    for _ in 0..100 {
        let x = z.multiply(s, threshold).multiply(&z, threshold);
        let error = x.distance_to_identity();
        if !error.is_finite() {
            break;
        }
        // Dropping elements stops the iteration at about the threshold.
        if error < 1e-12 || (error < 100.0 * threshold.max(1e-12) && error > 0.5 * previous) {
            return Ok(z);
        }
        previous = error;
        // Z (15 − 10 X + 3 X²) / 8
        let square = x.multiply(&x, threshold);
        let step = x.combine(-1.25, &square, 0.375, 1.875);
        let next = z.multiply(&step, threshold);
        // Z commutes with S; averaging with the transpose removes the
        // asymmetry that dropping leaves, which would otherwise grow.
        z = symmetrised(&next);
    }
    Err("overlap matrix is singular or not positive definite: S^(-1/2) did not converge".into())
}

fn symmetrised(m: &Rows) -> Rows {
    let mut transpose = vec![Vec::new(); m.len()];
    for (i, row) in m.0.iter().enumerate() {
        for &(j, v) in row {
            transpose[j].push((i, v));
        }
    }
    m.combine(0.5, &Rows(transpose), 0.5, 0.0)
}

/// Projector on the lowest `target` states, and an energy inside the gap.
fn spectral_projection(h: &Rows, target: f64, threshold: f64) -> Result<(Rows, f64), String> {
    let n = h.len() as f64;
    let (low, high) = h.bounds();
    let width = (high - low).max(1e-9);
    if target >= n {
        return Ok((Rows::identity(h.len(), 1.0), high));
    }
    // Spectrum mapped to [0, 1] with the lowest states at 1.
    let mut p = h.shifted(-1.0 / width, high / width);
    let mut squared = Vec::new();
    let mut previous = f64::INFINITY;
    let tolerance = (threshold * n).max(1e-10 * n);
    for _ in 0..100 {
        let p2 = p.multiply(&p, threshold);
        let (trace, trace2) = (p.trace(), p2.trace());
        let idempotency = (trace - trace2).abs();
        if idempotency < tolerance && idempotency > 0.5 * previous
            || idempotency < 1e-12 * n.max(1.0)
        {
            if (trace - target).abs() > 0.01 {
                break;
            }
            // Undo the sequence of maps for the occupation 1/2.
            let mut x: f64 = 0.5;
            for &square in squared.iter().rev() {
                x = if square {
                    x.sqrt()
                } else {
                    1.0 - (1.0 - x).sqrt()
                };
            }
            return Ok((p, high - x * width));
        }
        previous = idempotency;
        // x² lowers the trace and 2x − x² raises it: take the closer one.
        let square = (trace2 - target).abs() < (2.0 * trace - trace2 - target).abs();
        squared.push(square);
        p = if square {
            p2
        } else {
            p.combine(2.0, &p2, -1.0, 0.0)
        };
    }
    Err(format!(
        "no gap found after {target} filled orbitals, so the zero-temperature density matrix is not sparse; set a temperature or use the dense function"
    ))
}

/// Fermi operator at `beta = 1/kT` (1/eV) with the chemical potential that
/// holds `target` states.
fn thermal(h: &Rows, target: f64, beta: f64, threshold: f64) -> Result<(Rows, f64), String> {
    let (low, high) = h.bounds();
    let margin = 0.01 * (high - low).max(1e-6);
    let (low, high) = (low - margin, high + margin);
    let (a, b) = ((high - low) / 2.0, (high + low) / 2.0);
    if target >= h.len() as f64 {
        return Err("a full set of orbitals has no finite chemical potential".into());
    }
    // Halve beta until twelve Chebyshev terms are exact at that temperature.
    let doublings = (beta * a).log2().ceil().max(0.0) as i32;
    let hot = beta / 2f64.powi(doublings);
    let scaled = h.shifted(1.0 / a, -b / a);

    // The electron count is monotonic in mu: Newton steps inside a bracket.
    let reach = 40.0 / beta;
    let (mut floor, mut ceiling) = (low - reach, high + reach);
    let mut mu = b;
    for _ in 0..80 {
        let coefficients = fermi_dirac_coefficients(24, a, b, mu, 1.0 / (KB_EV * hot));
        let mut p = chebyshev(&scaled, &coefficients, threshold);
        for _ in 0..doublings {
            p = doubled(&p, threshold);
        }
        let square_trace: f64 = p.row_products(&p).sum();
        let count = p.trace();
        if (count - target).abs() < 1e-9 * h.len() as f64 + 1e-8 {
            return Ok((p, mu));
        }
        if count < target {
            floor = mu;
        } else {
            ceiling = mu;
        }
        if ceiling - floor < 1e-10 * a {
            // Dropped elements leave the count this close, and no closer.
            return Ok((p, mu));
        }
        let slope = beta * (count - square_trace);
        let newton = mu + (target - count) / slope;
        mu = if slope > 1e-6 && newton > floor && newton < ceiling {
            newton
        } else {
            (floor + ceiling) / 2.0
        };
    }
    Err("the chemical potential did not converge".into())
}

fn chebyshev(h: &Rows, coefficients: &[f64], threshold: f64) -> Rows {
    let mut previous = Rows::identity(h.len(), 1.0);
    let mut current = h.clone();
    let mut sum = current.combine(coefficients[1], &previous, coefficients[0], 0.0);
    for &c in &coefficients[2..] {
        let next = h
            .multiply(&current, threshold)
            .combine(2.0, &previous, -1.0, 0.0);
        sum = sum.combine(1.0, &next, c, 0.0);
        previous = std::mem::replace(&mut current, next);
    }
    sum
}

/// Fermi operator at half the temperature: `f² / (f² + (1 − f)²)`.
fn doubled(f: &Rows, threshold: f64) -> Rows {
    let square = f.multiply(f, threshold);
    // 1 − 2f + 2f², with eigenvalues between 1/2 and 1.
    let denominator = square.combine(2.0, f, -2.0, 1.0);
    // Newton iteration for the inverse from the best constant, 4/3.
    let mut inverse = denominator.shifted(-16.0 / 9.0, 8.0 / 3.0);
    for _ in 0..4 {
        let product = inverse
            .multiply(&denominator, threshold)
            .multiply(&inverse, threshold);
        inverse = inverse.combine(2.0, &product, -1.0, 0.0);
    }
    symmetrised(&square.multiply(&inverse, threshold))
}

#[cfg(test)]
mod tests {
    use super::super::{compute_kpm_mulliken_atoms, KpmConfig};
    use super::*;
    use nalgebra::DMatrix;

    /// Alternating chain with an overlap, two kinds of atom and a gap.
    fn chain(n: usize) -> (SparseMatrix, SparseMatrix, Vec<f64>, Vec<usize>) {
        let (mut h, mut s) = (Vec::new(), Vec::new());
        for i in 0..n {
            h.push((i, i, if i % 2 == 0 { -11.4 } else { -14.8 }));
            s.push((i, i, 1.0));
            if i + 1 < n {
                let (t, o) = if i % 2 == 0 {
                    (-6.0, 0.30)
                } else {
                    (-3.5, 0.18)
                };
                h.extend([(i, i + 1, t), (i + 1, i, t)]);
                s.extend([(i, i + 1, o), (i + 1, i, o)]);
            }
        }
        (
            SparseMatrix::from_triplets(n, &h),
            SparseMatrix::from_triplets(n, &s),
            vec![1.0; n],
            (0..n).collect(),
        )
    }

    fn dense(m: &SparseMatrix) -> DMatrix<f64> {
        let mut out = DMatrix::zeros(m.n, m.n);
        for i in 0..m.n {
            for k in m.row_offsets[i]..m.row_offsets[i + 1] {
                out[(i, m.col_indices[k])] = m.values[k];
            }
        }
        out
    }

    fn worst_difference(temperature: f64, electrons: usize, threshold: f64) -> f64 {
        let (h, s, z, owner) = chain(80);
        let config = KpmConfig {
            temperature,
            ..Default::default()
        };
        let sparse =
            compute_kpm_mulliken_sparse(&h, &s, electrons, &z, &owner, &config, threshold).unwrap();
        let exact =
            compute_kpm_mulliken_atoms(&dense(&h), &dense(&s), electrons, &z, &owner, &config)
                .unwrap();
        assert!((sparse.n_electrons_kpm - electrons as f64).abs() < 1e-2);
        let pairs = sparse.charges.iter().zip(&exact.charges);
        pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
    }

    #[test]
    fn matches_the_dense_charges() {
        for (temperature, electrons) in [(0.0, 80), (300.0, 80), (5000.0, 80), (5000.0, 60)] {
            let tight = worst_difference(temperature, electrons, 1e-10);
            assert!(tight < 1e-6, "{temperature} K, {electrons} e: {tight}");
            let loose = worst_difference(temperature, electrons, 1e-6);
            assert!(loose < 1e-4, "{temperature} K, {electrons} e: {loose}");
        }
    }

    #[test]
    fn fermi_level_lies_in_the_gap() {
        let (h, s, z, owner) = chain(40);
        let result =
            compute_kpm_mulliken_sparse(&h, &s, 40, &z, &owner, &KpmConfig::default(), 1e-9)
                .unwrap();
        let metric = nalgebra::SymmetricEigen::new(dense(&s));
        let root = &metric.eigenvectors
            * DMatrix::from_diagonal(&metric.eigenvalues.map(|v| v.powf(-0.5)))
            * metric.eigenvectors.transpose();
        let mut levels: Vec<f64> = nalgebra::SymmetricEigen::new(&root * dense(&h) * &root)
            .eigenvalues
            .iter()
            .copied()
            .collect();
        levels.sort_by(f64::total_cmp);
        assert!(levels[19] < result.fermi_level && result.fermi_level < levels[20]);
    }

    #[test]
    fn reports_a_missing_gap_and_a_singular_overlap() {
        // Uniform ring of 4n atoms: two degenerate levels at the Fermi energy.
        let n = 24;
        let mut h = Vec::new();
        for i in 0..n {
            h.extend([(i, (i + 1) % n, -1.0), ((i + 1) % n, i, -1.0)]);
        }
        let h = SparseMatrix::from_triplets(n, &h);
        let unit = SparseMatrix::from_dense(&DMatrix::identity(n, n));
        let (z, owner) = (vec![1.0; n], (0..n).collect::<Vec<_>>());
        let run = |s: &SparseMatrix, temperature| {
            let config = KpmConfig {
                temperature,
                ..Default::default()
            };
            compute_kpm_mulliken_sparse(&h, s, n, &z, &owner, &config, 1e-8)
        };
        assert!(run(&unit, 0.0).unwrap_err().contains("no gap"));
        let warm = run(&unit, 1000.0).unwrap();
        assert!(warm.charges.iter().all(|q| q.abs() < 1e-5));
        let singular = SparseMatrix::from_dense(&DMatrix::from_element(n, n, 1.0));
        assert!(run(&singular, 0.0).is_err());
    }
}
