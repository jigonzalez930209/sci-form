//! HF-3c: Minimal Hartree-Fock with composite corrections.
//!
//! Implements restricted Hartree-Fock with a minimal basis set (STO-3G by default, or MINIX through
//! [`Hf3cBasis`])
//! plus three empirical corrections:
//! - D3: Grimme dispersion for van der Waals interactions
//! - gCP: Geometric counterpoise for basis set superposition error
//! - SRB: Short-range basis correction for basis incompleteness
//!
//! Also includes CIS (Configuration Interaction Singles) for UV-Vis excitations.
//!
//! Reference: Sure, R.; Grimme, S. "Corrected small basis set Hartree-Fock method
//! for large systems." J. Comput. Chem. 34 (2013): 1672–1685.

pub mod api;
pub mod basis;
pub mod cis;
pub mod cisd;
pub mod d3;
mod davidson;
pub mod fock;
pub mod gcp;
pub mod integrals;
mod minix_data;
pub mod mo_transform;
pub mod nuclear;
pub mod overlap_kin;
pub mod scf;
pub mod scf_trait;
pub mod srb;

pub use api::{
    compute_cisd_from_geometry, hf3c_supports_element, solve_hf3c, solve_hf3c_with_basis,
    CisdGeometryResult, Hf3cResult, HfConfig,
};
pub use basis::Hf3cBasis;
pub use cisd::{compute_cisd, CisdExcitation, CisdResult};
pub use scf_trait::{
    HfScfSolver, Pm3ScfSolver, ScfConvergenceConfig, ScfOutput, ScfSolver, XtbScfSolver,
};

/// `f` of every index below `n`, in order, on every core when possible.
#[cfg(feature = "parallel")]
fn map_indices<T: Send>(n: usize, f: impl Fn(usize) -> T + Sync + Send) -> Vec<T> {
    use rayon::prelude::*;
    (0..n).into_par_iter().map(f).collect()
}

#[cfg(not(feature = "parallel"))]
fn map_indices<T>(n: usize, f: impl Fn(usize) -> T) -> Vec<T> {
    (0..n).map(f).collect()
}
