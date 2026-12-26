//! Electron repulsion integrals over blocks of basis functions.
//!
//! McMurchie-Davidson scheme: the product of two Gaussians is a sum of Hermite Gaussians, and
//! the repulsion of two Hermite Gaussians is a derivative of the Boys function. The functions of
//! one centre with the same exponents (an s and a p shell, for example) form a block, so all
//! their integrals share the exponentials, the Boys function and its derivatives.
//!
//! Reference: L.E. McMurchie & E.R. Davidson, *J. Comput. Phys.* **26**, 218-231, 1978.

use std::f64::consts::PI;
use std::sync::OnceLock;

use super::basis::{BasisFunction, BasisSet};

/// Consecutive functions with the same centre and exponents.
struct Block<'a> {
    first: usize,
    functions: &'a [BasisFunction],
    l_max: usize,
}

fn blocks(basis: &BasisSet) -> Vec<Block<'_>> {
    let mut out = Vec::new();
    let mut first = 0;
    for functions in basis.functions.chunk_by(|a, b| {
        a.center == b.center
            && a.primitives.len() == b.primitives.len()
            && a.primitives
                .iter()
                .zip(&b.primitives)
                .all(|(p, q)| p.alpha == q.alpha)
    }) {
        out.push(Block {
            first,
            functions,
            l_max: functions.iter().map(|f| f.l_total).max().unwrap_or(0) as usize,
        });
        first += functions.len();
    }
    out
}

/// Hermite Gaussians up to some order, sorted by order.
struct Hermite {
    /// Derivatives along x, y and z.
    orders: Vec<[usize; 3]>,
    /// `index[t][u][v]` is the place in `orders`.
    index: Vec<Vec<Vec<usize>>>,
    /// How to get each one from those of lower order: the axis, the place with one derivative
    /// less along it, the number of derivatives left and the place with two less.
    recipes: Vec<(usize, usize, f64, usize)>,
}

impl Hermite {
    fn new(order: usize) -> Self {
        let mut orders = Vec::new();
        let mut index = vec![vec![vec![0; order + 1]; order + 1]; order + 1];
        let mut recipes = Vec::new();
        for total in 0..=order {
            for t in 0..=total {
                for u in 0..=total - t {
                    let powers = [t, u, total - t - u];
                    index[t][u][powers[2]] = orders.len();
                    orders.push(powers);
                    let Some(axis) = powers.iter().position(|&p| p > 0) else {
                        recipes.push((0, 0, 0.0, 0));
                        continue;
                    };
                    let mut lower = powers;
                    lower[axis] -= 1;
                    let one = index[lower[0]][lower[1]][lower[2]];
                    let left = lower[axis];
                    let two = if left > 0 {
                        lower[axis] -= 1;
                        index[lower[0]][lower[1]][lower[2]]
                    } else {
                        0
                    };
                    recipes.push((axis, one, left as f64, two));
                }
            }
        }
        Self {
            orders,
            index,
            recipes,
        }
    }

    /// Number of Hermite Gaussians up to `order`.
    fn count(order: usize) -> usize {
        (order + 1) * (order + 2) * (order + 3) / 6
    }

    /// Place of the product of each pair of the first `rows` and `columns`.
    fn sums(&self, rows: usize, columns: usize) -> Vec<usize> {
        let mut out = Vec::with_capacity(rows * columns);
        for a in &self.orders[..rows] {
            for b in &self.orders[..columns] {
                out.push(self.index[a[0] + b[0]][a[1] + b[1]][a[2] + b[2]]);
            }
        }
        out
    }
}

/// Product of one primitive of a block with one of another.
struct PrimitivePair {
    exponent: f64,
    center: [f64; 3],
    /// Contribution of each Hermite Gaussian to each pair of functions, `[hermite][pair]`.
    expansion: Vec<f64>,
    /// Largest value in `expansion`.
    largest: f64,
}

/// All the products of the functions of two blocks.
struct BlockPair {
    first: [usize; 2],
    len: [usize; 2],
    order: usize,
    primitives: Vec<PrimitivePair>,
}

/// Primitive products whose expansion is smaller than this do not count. The largest repulsion
/// of a product with another is a few hartree.
const NEGLIGIBLE: f64 = 1e-18;

/// Coefficients of the Hermite Gaussians in the product of two one-dimensional Gaussians with
/// up to `l` powers each, as `[i][j][t]`. The exponential prefactor is not included.
fn hermite_expansion(l: [usize; 2], pa: f64, pb: f64, p: f64) -> Vec<Vec<Vec<f64>>> {
    let size = l[0] + l[1] + 2;
    let raise = |from: &[f64], shift: f64| -> Vec<f64> {
        (0..size)
            .map(|t| {
                let below = if t > 0 { from[t - 1] / (2.0 * p) } else { 0.0 };
                let above = from.get(t + 1).map_or(0.0, |x| (t + 1) as f64 * x);
                below + shift * from[t] + above
            })
            .collect()
    };
    let mut out: Vec<Vec<Vec<f64>>> = Vec::with_capacity(l[0] + 1);
    for i in 0..=l[0] {
        let mut row = Vec::with_capacity(l[1] + 1);
        row.push(match out.last() {
            Some(previous) => raise(&previous[0], pa),
            None => {
                let mut start = vec![0.0; size];
                start[0] = 1.0;
                start
            }
        });
        for j in 0..l[1] {
            let next = raise(&row[j], pb);
            row.push(next);
        }
        debug_assert_eq!(out.len(), i);
        out.push(row);
    }
    out
}

impl BlockPair {
    fn new(a: &Block, b: &Block, hermite: &Hermite) -> Self {
        let order = a.l_max + b.l_max;
        let count = Hermite::count(order);
        let (center_a, center_b) = (&a.functions[0].center, &b.functions[0].center);
        let distance: f64 = (0..3).map(|k| (center_a[k] - center_b[k]).powi(2)).sum();
        // The normalisation depends on the primitive and the function only.
        let weights = |block: &Block| -> Vec<Vec<f64>> {
            (0..block.functions[0].primitives.len())
                .map(|p| {
                    let weight = |f: &BasisFunction| {
                        let [x, y, z] = f.angular;
                        let primitive = &f.primitives[p];
                        BasisFunction::normalization(primitive.alpha, x, y, z)
                            * primitive.coefficient
                    };
                    block.functions.iter().map(weight).collect()
                })
                .collect()
        };
        let (weights_a, weights_b) = (weights(a), weights(b));
        let len = [a.functions.len(), b.functions.len()];
        let mut primitives = Vec::new();
        for (pa, weight_a) in a.functions[0].primitives.iter().zip(&weights_a) {
            for (pb, weight_b) in b.functions[0].primitives.iter().zip(&weights_b) {
                let p = pa.alpha + pb.alpha;
                let scale = (-pa.alpha * pb.alpha / p * distance).exp();
                let center =
                    [0, 1, 2].map(|k| (pa.alpha * center_a[k] + pb.alpha * center_b[k]) / p);
                let axes = [0, 1, 2].map(|k| {
                    let (to_a, to_b) = (center[k] - center_a[k], center[k] - center_b[k]);
                    hermite_expansion([a.l_max, b.l_max], to_a, to_b, p)
                });
                let mut expansion = Vec::with_capacity(count * len[0] * len[1]);
                for h in &hermite.orders[..count] {
                    for (f, wa) in a.functions.iter().zip(weight_a) {
                        for (g, wb) in b.functions.iter().zip(weight_b) {
                            let product: f64 = (0..3)
                                .map(|k| {
                                    axes[k][f.angular[k] as usize][g.angular[k] as usize][h[k]]
                                })
                                .product();
                            expansion.push(scale * wa * wb * product);
                        }
                    }
                }
                let largest = expansion.iter().fold(0.0, |m: f64, x| m.max(x.abs()));
                if largest > NEGLIGIBLE {
                    primitives.push(PrimitivePair {
                        exponent: p,
                        center,
                        expansion,
                        largest,
                    });
                }
            }
        }
        Self {
            first: [a.first, b.first],
            len,
            order,
            primitives,
        }
    }
}

/// Highest order of the Boys function in the table.
const BOYS_ORDERS: usize = 32;
const BOYS_TERMS: usize = 8;
const BOYS_STEP: f64 = 0.1;
/// Above this argument the integral to infinity is exact to double precision.
const BOYS_LIMIT: f64 = 40.0;

/// `values[m] = F_m(x)` for every `m` up to the length of `values`.
fn boys(x: f64, values: &mut [f64]) {
    static TABLE: OnceLock<Vec<f64>> = OnceLock::new();
    let last = values.len() - 1;
    if x > BOYS_LIMIT {
        let decay = (-x).exp();
        values[0] = 0.5 * (PI / x).sqrt();
        for m in 0..last {
            values[m + 1] = ((2 * m + 1) as f64 * values[m] - decay) / (2.0 * x);
        }
        return;
    }
    assert!(last <= BOYS_ORDERS, "angular momentum is too high");
    let columns = BOYS_ORDERS + BOYS_TERMS;
    let table = TABLE.get_or_init(|| {
        let rows = (BOYS_LIMIT / BOYS_STEP) as usize + 2;
        (0..rows)
            .flat_map(|row| (0..columns).map(move |m| boys_series(m, row as f64 * BOYS_STEP)))
            .collect()
    });
    let row = (x / BOYS_STEP + 0.5) as usize;
    let delta = row as f64 * BOYS_STEP - x;
    let nearest = &table[row * columns..][last..last + BOYS_TERMS];
    let mut sum = 0.0;
    for (k, value) in nearest.iter().enumerate().rev() {
        sum = value + sum * delta / (k + 1) as f64;
    }
    values[last] = sum;
    if last > 0 {
        let decay = (-x).exp();
        for m in (0..last).rev() {
            values[m] = (2.0 * x * values[m + 1] + decay) / (2 * m + 1) as f64;
        }
    }
}

/// `F_m(x)` from its series, whose terms are all positive.
fn boys_series(m: usize, x: f64) -> f64 {
    let mut term = 1.0 / (2 * m + 1) as f64;
    let mut sum = term;
    let mut k = 1;
    while term > 1e-17 * sum {
        term *= 2.0 * x / (2 * (m + k) + 1) as f64;
        sum += term;
        k += 1;
    }
    (-x).exp() * sum
}

/// Buffers that the quartets of one pair of blocks reuse.
#[derive(Default)]
struct Scratch {
    boys: Vec<f64>,
    repulsion: Vec<f64>,
    half: Vec<f64>,
}

/// Integrals `(ab|cd)` of two pairs of blocks, as `[ab][cd]`.
fn quartet(
    bra: &BlockPair,
    ket: &BlockPair,
    hermite: &Hermite,
    sums: &[usize],
    scratch: &mut Scratch,
    out: &mut Vec<f64>,
) {
    let order = bra.order + ket.order;
    let (n_bra, n_ket) = (Hermite::count(bra.order), Hermite::count(ket.order));
    let (pairs_bra, pairs_ket) = (bra.len[0] * bra.len[1], ket.len[0] * ket.len[1]);
    out.clear();
    out.resize(pairs_bra * pairs_ket, 0.0);
    scratch.boys.resize(order + 1, 0.0);
    scratch.repulsion.resize(Hermite::count(order), 0.0);
    for p in &bra.primitives {
        scratch.half.clear();
        scratch.half.resize(n_bra * pairs_ket, 0.0);
        for q in &ket.primitives {
            let total = p.exponent + q.exponent;
            let product = p.exponent * q.exponent;
            let prefactor = 2.0 * PI.powi(2) * PI.sqrt() / (product * total.sqrt());
            if prefactor * p.largest * q.largest < NEGLIGIBLE {
                continue;
            }
            let reduced = product / total;
            let to = [0, 1, 2].map(|k| p.center[k] - q.center[k]);
            let distance = to[0] * to[0] + to[1] * to[1] + to[2] * to[2];
            boys(reduced * distance, &mut scratch.boys);
            let mut factor = prefactor;
            for value in &mut scratch.boys {
                *value *= factor;
                factor *= -2.0 * reduced;
            }
            // Derivatives of the repulsion, from the highest auxiliary order down.
            let repulsion = &mut scratch.repulsion;
            repulsion[0] = scratch.boys[order];
            for level in 1..=order {
                for h in (1..Hermite::count(level)).rev() {
                    let (axis, one, left, two) = hermite.recipes[h];
                    repulsion[h] = to[axis] * repulsion[one] + left * repulsion[two];
                }
                repulsion[0] = scratch.boys[order - level];
            }
            for (half, places) in scratch
                .half
                .chunks_exact_mut(pairs_ket)
                .zip(sums.chunks_exact(n_ket))
            {
                for ((&place, h), expansion) in places
                    .iter()
                    .zip(&hermite.orders)
                    .zip(q.expansion.chunks_exact(pairs_ket))
                {
                    // The ket depends on its centre with the opposite sign.
                    let odd = (h[0] + h[1] + h[2]) % 2 == 1;
                    let value = if odd {
                        -repulsion[place]
                    } else {
                        repulsion[place]
                    };
                    for (sum, x) in half.iter_mut().zip(expansion) {
                        *sum += value * x;
                    }
                }
            }
        }
        for (half, expansion) in scratch
            .half
            .chunks_exact(pairs_ket)
            .zip(p.expansion.chunks_exact(pairs_bra))
        {
            for (row, &x) in out.chunks_exact_mut(pairs_ket).zip(expansion) {
                if x != 0.0 {
                    for (sum, y) in row.iter_mut().zip(half) {
                        *sum += x * y;
                    }
                }
            }
        }
    }
}

/// Integrals of one pair of blocks with itself and those before it.
type Row = Vec<f64>;

/// All the integrals `(ij|kl)`, as a dense array of `n⁴` values.
pub(super) fn all_integrals(basis: &BasisSet, parallel: bool) -> Vec<f64> {
    let n = basis.n_basis;
    let blocks = blocks(basis);
    let l_max = blocks.iter().map(|b| b.l_max).max().unwrap_or(0);
    let hermite = Hermite::new(4 * l_max);
    let mut pairs = Vec::new();
    for (i, a) in blocks.iter().enumerate() {
        for b in &blocks[..=i] {
            let pair = BlockPair::new(a, b, &hermite);
            if !pair.primitives.is_empty() {
                pairs.push(pair);
            }
        }
    }
    let sums: Vec<Vec<Vec<usize>>> = (0..=2 * l_max)
        .map(|bra| {
            (0..=2 * l_max)
                .map(|ket| hermite.sums(Hermite::count(bra), Hermite::count(ket)))
                .collect()
        })
        .collect();

    let row = |bra: usize| -> Row {
        let (mut scratch, mut values, mut out) = (Scratch::default(), Vec::new(), Vec::new());
        for ket in &pairs[..=bra] {
            let sums = &sums[pairs[bra].order][ket.order];
            quartet(&pairs[bra], ket, &hermite, sums, &mut scratch, &mut values);
            out.extend_from_slice(&values);
        }
        out
    };
    let mut data = vec![0.0; n * n * n * n];
    let mut store = |bra: usize, values: &Row| {
        let mut values = values.iter();
        let bra_pair = &pairs[bra];
        for ket in &pairs[..=bra] {
            for i in bra_pair.first[0]..bra_pair.first[0] + bra_pair.len[0] {
                for j in bra_pair.first[1]..bra_pair.first[1] + bra_pair.len[1] {
                    for k in ket.first[0]..ket.first[0] + ket.len[0] {
                        for l in ket.first[1]..ket.first[1] + ket.len[1] {
                            let value = *values.next().expect("one value per integral");
                            for (a, b, c, d) in [(i, j, k, l), (k, l, i, j)] {
                                data[((a * n + b) * n + c) * n + d] = value;
                                data[((b * n + a) * n + c) * n + d] = value;
                                data[((a * n + b) * n + d) * n + c] = value;
                                data[((b * n + a) * n + d) * n + c] = value;
                            }
                        }
                    }
                }
            }
        }
    };

    #[cfg(feature = "parallel")]
    if parallel {
        use rayon::prelude::*;
        // Some rows at a time, so that the integrals are not all in memory twice.
        for start in (0..pairs.len()).step_by(256) {
            let end = (start + 256).min(pairs.len());
            let rows: Vec<Row> = (start..end).into_par_iter().map(row).collect();
            for (bra, values) in (start..end).zip(&rows) {
                store(bra, values);
            }
        }
        return data;
    }
    let _ = parallel;
    for bra in 0..pairs.len() {
        store(bra, &row(bra));
    }
    data
}

#[cfg(test)]
mod tests {
    use super::super::basis::{ContractedShell, GaussianPrimitive};
    use super::super::eri_reference::contracted_eri;
    use super::*;

    #[test]
    fn boys_function_matches_its_series() {
        for step in 0..4000 {
            let x = step as f64 * 0.0137;
            let mut values = [0.0; 13];
            boys(x, &mut values);
            for (m, value) in values.iter().enumerate() {
                let exact = boys_series(m, x);
                assert!(
                    (value / exact - 1.0).abs() < 2e-13,
                    "F_{m}({x}): {value} {exact}"
                );
            }
        }
    }

    #[test]
    fn integrals_match_the_obara_saika_recurrence() {
        let shell = |atom_index: usize, center, l, primitives: &[(f64, f64)]| ContractedShell {
            atom_index,
            center,
            l,
            primitives: primitives
                .iter()
                .map(|&(alpha, coefficient)| GaussianPrimitive { alpha, coefficient })
                .collect(),
        };
        let mixed = BasisSet::from_shells(vec![
            shell(0, [0.1, -0.2, 0.3], 0, &[(7.1, 0.2), (0.4, 0.9)]),
            shell(0, [0.1, -0.2, 0.3], 1, &[(7.1, 0.5), (0.4, 0.6)]),
            shell(0, [0.1, -0.2, 0.3], 2, &[(0.8, 1.0)]),
            shell(1, [1.3, 0.7, -1.9], 1, &[(1.7, 0.3), (0.15, 0.8)]),
            shell(2, [-4.0, 9.0, 2.0], 0, &[(30.0, 0.4), (2.0, 0.6)]),
        ]);
        let water = BasisSet::sto3g(
            &[8, 1, 1],
            &[[0.0, 0.0, 0.2], [0.0, 1.43, -0.9], [0.0, -1.43, -0.9]],
        );
        for basis in [mixed, water] {
            let n = basis.n_basis;
            let data = all_integrals(&basis, false);
            let f = &basis.functions;
            for i in 0..n {
                for j in 0..=i {
                    for k in 0..=i {
                        for l in 0..=k {
                            let exact = contracted_eri(&f[i], &f[j], &f[k], &f[l]);
                            for (a, b, c, d) in [(i, j, k, l), (l, k, i, j), (j, i, l, k)] {
                                let value = data[((a * n + b) * n + c) * n + d];
                                assert!((value - exact).abs() < 1e-12, "{value} {exact}");
                            }
                        }
                    }
                }
            }
            #[cfg(feature = "parallel")]
            assert_eq!(data, all_integrals(&basis, true));
        }
    }
}
