//! ReaxFF reactive force field.
//!
//! The full energy expression of Chenoweth, van Duin and Goddard (2008): bonds
//! follow continuous bond orders, so they can break and form, and the charges
//! are equilibrated at every geometry. Each term is checked against LAMMPS
//! `pair_style reaxff` (F78).
//!
//! # Modules
//!
//! - [`energy`] — energy terms, charges and analytical gradient
//! - [`bond_order`] — bond orders from distances, with their corrections
//! - [`eem`] — electronegativity equalization charges
//! - [`params`] — parameters of the energy terms (C/H/O built in)
//! - [`ffield`] — `ffield.reax.*` parser
//! - [`taper`] — smooth cutoff
//!
//! `alpha-reaxff` survives as a no-op feature alias.

pub mod bond_order;
mod bonded;
mod dual;
pub mod eem;
pub mod energy;
pub mod ffield;
mod nonbonded;
pub mod params;
pub mod taper;

pub use bond_order::compute_bond_orders;
pub use energy::{compute_reaxff_energy, compute_reaxff_gradient, ReaxffEnergy};
pub use ffield::{Ffield, FfieldAtom, FfieldRecord};
pub use params::ReaxffParams;
