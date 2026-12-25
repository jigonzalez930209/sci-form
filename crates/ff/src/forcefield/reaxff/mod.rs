//! ReaxFF reactive force field.
//!
//! The full energy expression of Chenoweth, van Duin and Goddard (2008): bonds
//! follow continuous bond orders, so they can break and form, and the charges
//! are equilibrated at every geometry. Each term is checked against LAMMPS
//! `pair_style reaxff` (F78).
//!
//! # Modules
//!
//! - [`model`] — energy terms, charges, gradient, bond orders and parameters
//!   (C/H/O built in, others from a file)
//! - [`builtin`] — evaluation with the built-in parameters, H/C/N/O
//! - [`eem`] — electronegativity equalization charges
//! - [`ffield`] — `ffield.reax.*` parser
//! - [`taper`] — smooth cutoff
//!
//! `analytic`, `bond_order`, `energy`, `gradients`, `nonbonded` and `params` are
//! the simplified model of 3.4.0. They are deprecated and keep their signatures.
//!
//! `alpha-reaxff` survives as a no-op feature alias.

pub mod analytic;
pub mod bond_order;
pub mod builtin;
pub mod eem;
pub mod energy;
pub mod ffield;
pub mod gradients;
pub mod model;
pub mod nonbonded;
pub mod params;
pub mod taper;

pub use builtin::{evaluate_builtin, BuiltinEvaluation};
pub use ffield::{Ffield, FfieldAtom, FfieldRecord};
pub use model::{
    compute_reaxff_energy, compute_reaxff_energy_and_gradient, ReaxffForceField, ReaxffTerms,
};

#[allow(deprecated)]
pub use bond_order::compute_bond_orders;
#[allow(deprecated)]
pub use energy::ReaxffEnergy;
#[allow(deprecated)]
pub use gradients::compute_reaxff_gradient;
#[allow(deprecated)]
pub use params::ReaxffParams;
