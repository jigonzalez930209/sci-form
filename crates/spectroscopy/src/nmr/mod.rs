//! NMR Spectroscopy module: chemical shift prediction and spectrum generation.
//!
//! Implements Phase D3 of the spectroscopy roadmap:
//! - HOSE code generation for atomic environment characterization
//! - Empirical chemical shift prediction for ¹H, ¹³C and eight heteronuclei
//! - J-coupling estimation via Karplus equation
//! - Lorentzian-broadened NMR spectrum generation

mod additivity;
mod conditions;
pub mod coupling;
mod heteronuclei;
pub mod hose;
/// NMR-active nuclides and their tabulated reference data.
///
/// See [`nucleus::NmrNucleus`] for the nuclide enumeration, the Larmor
/// frequencies (MHz), the natural line widths (Hz), the empirical chemical
/// shift windows (ppm) and the reference shielding constants (ppm).
pub mod nucleus;
mod parents;
pub mod second_order;
pub mod shifts;
pub mod spectrum;

pub use conditions::{predict_chemical_shifts_with_conditions, NmrSolvent, ShiftConditions};
#[cfg(feature = "parallel")]
pub use coupling::ensemble_averaged_j_couplings_parallel;
pub use coupling::{ensemble_averaged_j_couplings, predict_j_couplings, JCoupling, KarplusParams};
pub use hose::{HoseCode, HoseDatabase, HoseDatabaseEntry, HoseShiftLookup};
pub use nucleus::NmrNucleus;
pub use second_order::{
    ab_reference, strong_coupling_note, ExactLine, SpinSystem, StrongCouplingPair,
    STRONG_COUPLING_RATIO,
};
pub use shifts::{
    predict_chemical_shifts, predict_chemical_shifts_for_nucleus,
    predict_chemical_shifts_with_hose_database, ChemicalShift, NmrShiftResult, NucleusShiftSeries,
};
pub use spectrum::{
    compute_nmr_spectrum, validate_nmr_spectrum_params, NmrPeak, NmrSpectrum, PeakIntegration,
};
