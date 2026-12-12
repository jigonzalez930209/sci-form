//! Wall-clock gate for the xTB gradient engine.
//!
//! Run with:
//! `cargo test --release --test xtb_gradient_speed -- --ignored --nocapture`
//!
//! The gate compares the engine against the finite-difference oracle on an
//! N >= 30 atom molecule and requires a >= 10x speedup.

#![cfg(not(debug_assertions))]

use std::time::Instant;

use sci_form::xtb::gradients::{compute_xtb_gradient, compute_xtb_gradient_fd};

#[test]
#[ignore = "wall-clock benchmark; run with --release --ignored"]
fn xtb_gradient_is_at_least_10x_faster_than_finite_differences() {
    // Ibuprofen: 33 atoms including hydrogens.
    let conformer = sci_form::embed("CCCCCCCCCCCCCCCC", 42);
    assert!(conformer.error.is_none(), "{:?}", conformer.error);
    assert!(
        conformer.num_atoms >= 30,
        "expected N >= 30, got {}",
        conformer.num_atoms
    );
    let positions: Vec<[f64; 3]> = conformer
        .coords
        .as_chunks::<3>()
        .0
        .iter()
        .map(|c| [c[0], c[1], c[2]])
        .collect();

    // Warm up caches and thread pool.
    let _ = compute_xtb_gradient(&conformer.elements, &positions).unwrap();

    let start = Instant::now();
    let engine = compute_xtb_gradient(&conformer.elements, &positions).unwrap();
    let engine_time = start.elapsed().as_secs_f64();

    let start = Instant::now();
    let oracle = compute_xtb_gradient_fd(&conformer.elements, &positions).unwrap();
    let fd_time = start.elapsed().as_secs_f64();

    let max_error = engine
        .gradients
        .iter()
        .flatten()
        .zip(oracle.gradients.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0.0f64, f64::max);
    let speedup = fd_time / engine_time;
    println!(
        "N={} engine={engine_time:.4}s fd={fd_time:.4}s speedup={speedup:.2}x max|Δg|={max_error:.3e}",
        conformer.num_atoms
    );
    assert!(max_error < 1e-6, "parity lost: {max_error:.3e}");
    assert!(
        speedup >= 10.0,
        "gradient engine speedup {speedup:.2}x is below the 10x gate"
    );
}
