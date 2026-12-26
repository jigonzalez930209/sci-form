//! Time and error of the sparse KPM populations against diagonalisation, for
//! all-anti alkanes with the EHT Hamiltonian.
//!
//! ```bash
//! cargo run --profile numeric --example kpm_scaling
//! ```

use sci_form::kpm::{
    compute_kpm_mulliken_atoms, compute_kpm_mulliken_sparse, KpmConfig, SparseMatrix,
};
use std::time::Instant;

/// C(n)H(2n+2) in the all-anti conformation.
fn alkane(n: usize) -> (Vec<u8>, Vec<[f64; 3]>) {
    let (mut elements, mut positions) = (Vec::new(), Vec::new());
    for i in 0..n {
        let side = if i % 2 == 0 { 1.0 } else { -1.0 };
        let (x, y) = (1.257 * i as f64, 0.443 * side);
        elements.extend([6, 1, 1]);
        positions.push([x, y, 0.0]);
        positions.push([x, y + 0.629 * side, 0.890]);
        positions.push([x, y + 0.629 * side, -0.890]);
    }
    let last = (n - 1) as f64;
    let side = if n % 2 == 1 { 1.0 } else { -1.0 };
    elements.extend([1, 1]);
    positions.push([-0.890, 0.443 - 0.629, 0.0]);
    positions.push([1.257 * last + 0.890, (0.443 - 0.629) * side, 0.0]);
    (elements, positions)
}

fn main() {
    println!("carbons orbitals  T/K  sparse s   dense s   largest charge error (e)");
    for (n, temperature) in [
        (25, 0.0),
        (50, 0.0),
        (100, 0.0),
        (200, 0.0),
        (400, 0.0),
        (100, 3000.0),
    ] {
        let (elements, positions) = alkane(n);
        let basis = sci_form::eht::basis::build_basis(&elements, &positions);
        let s = sci_form::eht::build_overlap_matrix(&basis);
        let h = sci_form::eht::build_hamiltonian(&basis, &s, None);
        let owner: Vec<usize> = basis.iter().map(|o| o.atom_index).collect();
        let z: Vec<f64> = elements
            .iter()
            .map(|&z| sci_form::eht::atom_valence_electrons(z) as f64)
            .collect();
        let electrons = z.iter().sum::<f64>() as usize;
        let config = KpmConfig {
            temperature,
            ..Default::default()
        };
        let (hs, ss) = (SparseMatrix::from_dense(&h), SparseMatrix::from_dense(&s));
        let start = Instant::now();
        let sparse = compute_kpm_mulliken_sparse(&hs, &ss, electrons, &z, &owner, &config, 1e-6);
        let sparse_time = start.elapsed().as_secs_f64();
        let sparse = match sparse {
            Ok(result) => result,
            Err(error) => {
                println!(
                    "{n:7} {:8} {temperature:5} {sparse_time:9.3} {error}",
                    basis.len()
                );
                continue;
            }
        };
        if n > 100 {
            println!("{n:7} {:8} {temperature:5} {sparse_time:9.3}", basis.len());
            continue;
        }
        let start = Instant::now();
        let dense =
            compute_kpm_mulliken_atoms(&h, &s, electrons, &z, &owner, &config).expect("dense");
        let dense_time = start.elapsed().as_secs_f64();
        let pairs = sparse.charges.iter().zip(&dense.charges);
        let error = pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        println!(
            "{n:7} {:8} {temperature:5} {sparse_time:9.3} {dense_time:9.3}   {error:.1e}",
            basis.len()
        );
    }
}
