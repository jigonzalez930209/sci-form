//! E10: Constant Potential Method (CPM)
//!
//! Couples molecular charge equilibration to a virtual electrode potential μ,
//! enabling electrochemical property predictions: quantum capacitance,
//! charge-potential curves, and conformer ranking under applied voltage.

pub mod grand_potential;
pub mod surface;
pub mod window;

pub use grand_potential::{
    compute_cpm_charges, compute_cpm_charges_checked, compute_cpm_charges_with_parameters,
    is_cpm_supported, CpmConfig, CpmResult,
};
pub use surface::{
    compute_cpm_surface, compute_cpm_surface_checked, validate_cpm_surface_params, CpmSurface,
};
pub use window::{compute_cpm_charges_in_window, compute_cpm_surface_in_window, NeutralWindow};
