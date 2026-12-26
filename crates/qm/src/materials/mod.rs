//! Crystallographic materials: unit cells, space groups, framework assembly,
//! and periodic geometry optimization.
//!
//! - [`cell`] — Unit cell construction from lattice parameters (a, b, c, α, β, γ).
//! - [`space_groups`] — All 230 ITC space groups with symmetry operations.
//! - [`sbu`] — Secondary Building Unit definitions for framework assembly.
//! - [`assembly`] — MOF/COF framework assembly from topology + SBU + cell.
//! - [`geometry_opt`] — BFGS and steepest-descent optimization with PBC.

pub mod assembly;
pub mod cell;
pub mod cif;
pub mod geometry_opt;
pub mod sbu;
// Waasmaier-Kirfel coefficients occasionally approximate `1/π` (clippy
// `approx_constant` is deny-by-default); they are reference data, not math.
#[allow(clippy::approx_constant)]
pub mod scattering_factors;
mod space_group_settings;
pub(crate) mod space_group_table;
pub mod space_groups;
pub mod topology_data;
pub mod variable_cell;

pub use assembly::*;
pub use cell::*;
pub use cif::*;
pub use sbu::*;
