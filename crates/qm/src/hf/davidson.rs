//! Lowest eigenpairs of large symmetric matrices, for the CI methods.

use nalgebra::{DMatrix, DMatrixView, DVector, SymmetricEigen};

use super::map_indices;

/// Matrices up to this size are diagonalised completely; it is also the size of the model
/// space that starts the iteration.
pub(super) const DENSE_SIZE: usize = 300;

/// Rows of each part of a product of tall matrices, on every core when possible.
const PART: usize = 4096;

/// `aᵀ b` for matrices with many rows.
fn tall_tr_mul(a: DMatrixView<f64>, b: DMatrixView<f64>) -> DMatrix<f64> {
    map_indices(a.nrows().div_ceil(PART), |part| {
        let start = part * PART;
        let rows = PART.min(a.nrows() - start);
        a.rows(start, rows).tr_mul(&b.rows(start, rows))
    })
    .into_iter()
    .sum()
}

/// `a b` for `a` with many rows.
fn tall_mul(a: DMatrixView<f64>, b: &DMatrix<f64>) -> DMatrix<f64> {
    let parts = map_indices(a.nrows().div_ceil(PART), |part| {
        let start = part * PART;
        a.rows(start, PART.min(a.nrows() - start)) * b
    });
    let mut out = DMatrix::zeros(a.nrows(), b.ncols());
    for (part, block) in parts.iter().enumerate() {
        out.rows_mut(part * PART, block.nrows()).copy_from(block);
    }
    out
}

/// All eigenvalues in ascending order, with their eigenvectors as columns.
pub(super) fn sorted_eigen(matrix: DMatrix<f64>) -> (Vec<f64>, DMatrix<f64>) {
    let eigen = SymmetricEigen::new(matrix);
    let mut order: Vec<usize> = (0..eigen.eigenvalues.len()).collect();
    order.sort_by(|&a, &b| eigen.eigenvalues[a].total_cmp(&eigen.eigenvalues[b]));
    let values = order.iter().map(|&k| eigen.eigenvalues[k]).collect();
    (values, eigen.eigenvectors.select_columns(&order))
}

/// Lowest `count` eigenpairs of a symmetric matrix by block Davidson iteration; `None` if it
/// does not converge. The matrix is given by its diagonal, any of its submatrices and its
/// product with a vector.
///
/// It starts from the exact eigenvectors in the space of the lowest diagonal
/// elements, so that every symmetry and spin with a low state is present, and follows
/// some more states than asked so that none is skipped.
pub(super) fn davidson(
    diagonal: &[f64],
    submatrix: impl Fn(&[usize]) -> DMatrix<f64>,
    multiply: impl Fn(&[f64]) -> DVector<f64> + Sync + Send,
    count: usize,
) -> Option<(Vec<f64>, DMatrix<f64>)> {
    // The error of an eigenvalue is about the square of its residual.
    const TOLERANCE: f64 = 1e-7;
    const TOLERANCE_OF_THE_REST: f64 = 1e-4;
    const MAX_ITERATIONS: usize = 100;
    let n = diagonal.len();
    let followed = count + 5;

    let mut lowest: Vec<usize> = (0..n).collect();
    lowest.sort_by(|&a, &b| diagonal[a].total_cmp(&diagonal[b]));
    let model_size = DENSE_SIZE.max(2 * followed).min(n);
    lowest.truncate(model_size);
    let (_, start) = sorted_eigen(submatrix(&lowest));
    // The trial vectors and their products with the matrix are the first `size` columns.
    let capacity = 13 * followed;
    let mut basis = DMatrix::zeros(n, capacity);
    let mut images = DMatrix::zeros(n, capacity);
    let mut projected = DMatrix::zeros(capacity, capacity);
    for state in 0..followed {
        for (k, &det) in lowest.iter().enumerate() {
            basis[(det, state)] = start[(k, state)];
        }
    }
    let mut done = 0;
    let mut size = followed;

    for _ in 0..MAX_ITERATIONS {
        let new = map_indices(size - done, |k| multiply(basis.column(done + k).as_slice()));
        for (k, image) in new.iter().enumerate() {
            images.set_column(done + k, image);
        }
        let block = tall_tr_mul(basis.columns(0, size), images.columns(done, size - done));
        for row in 0..size {
            for column in done..size {
                projected[(row, column)] = block[(row, column - done)];
                projected[(column, row)] = block[(row, column - done)];
            }
        }

        let (values, rotation) = sorted_eigen(projected.view((0, 0), (size, size)).into());
        let rotation = rotation.columns(0, followed).into_owned();
        let states = tall_mul(basis.columns(0, size), &rotation);
        let state_images = tall_mul(images.columns(0, size), &rotation);
        let mut residuals = state_images.clone();
        for (k, mut residual) in residuals.column_iter_mut().enumerate() {
            residual.axpy(-values[k], &states.column(k), 1.0);
        }
        let open: Vec<usize> = (0..followed)
            .filter(|&k| {
                let tolerance = if k < count {
                    TOLERANCE
                } else {
                    TOLERANCE_OF_THE_REST
                };
                residuals.column(k).norm() >= tolerance
            })
            .collect();
        if open.is_empty() {
            return Some((
                values[..count].to_vec(),
                states.columns(0, count).into_owned(),
            ));
        }
        if size + followed > 12 * followed {
            basis.columns_mut(0, followed).copy_from(&states);
            images.columns_mut(0, followed).copy_from(&state_images);
            projected.fill(0.0);
            for k in 0..followed {
                projected[(k, k)] = values[k];
            }
            size = followed;
        }
        done = size;

        let mut corrections = residuals.select_columns(&open);
        for (mut correction, &k) in corrections.column_iter_mut().zip(&open) {
            for (element, &own) in correction.iter_mut().zip(diagonal) {
                let gap = values[k] - own;
                *element /= if gap.abs() < 1e-3 {
                    1e-3_f64.copysign(gap)
                } else {
                    gap
                };
            }
            correction.normalize_mut();
        }
        for _ in 0..2 {
            let known = basis.columns(0, size);
            let overlap = tall_tr_mul(known, corrections.columns(0, open.len()));
            corrections -= tall_mul(known, &overlap);
        }
        for correction in corrections.column_iter() {
            let mut new = correction.into_owned();
            for _ in 0..2 {
                // Only the vectors added in this iteration are not orthogonal yet.
                let added = basis.columns(done, size - done);
                new -= added * added.tr_mul(&new);
            }
            let norm = new.norm();
            if norm > 1e-8 {
                basis.set_column(size, &(new / norm));
                size += 1;
            }
        }
        if size == done {
            return None;
        }
    }
    None
}
