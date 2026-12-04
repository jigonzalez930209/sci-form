//! RandNLA for EHT — Track E2
//!
//! Replaces the O(N³) EHT diagonalization with randomized Nyström
//! approximation for O(N² k) cost, enabling larger molecular systems.
//!
//! # Stability tier
//!
//! **Beta** — tested tier, approaching core readiness. Gated behind the
//! `beta-randnla` feature flag (alias: `experimental-randnla`). The
//! validation gate is `tests/beta_randnla_validation.rs` (F93): the
//! rank-N/4 approximation error is characterised against the exact
//! solution. The accuracy criterion is met with subspace iterations at a
//! high cost; the optional EHT backend is exposed as
//! [`crate::eht::solve_eht_randnla`].  The Lanczos-based
//! [`solve_eht_randnla_lowrank`] path avoids the full N×N diagonalization and
//! demonstrates an N=600 speedup while keeping the lowest states accurate.
//! See [`crate::experimental_status`].
//!
//! # Units
//!
//! Hamiltonian and overlap matrices in **eV** (the EHT convention of this
//! crate); the sketch and Nyström factors are dimensionless.

mod nystrom;
mod solver;

pub use nystrom::{GaussianSketch, NystromApprox};
pub use solver::{
    solve_eht_randnla, solve_eht_randnla_checked, solve_eht_randnla_lowrank, RandNlaConfig,
    RandNlaInfo, RandNlaLowRank,
};
