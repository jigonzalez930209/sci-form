//! Symmetry-function parameters for the ANI-TM descriptors
//! ([`super::ani_tm`]). ANI-2x models carry their own constants
//! ([`super::model::AevConstants`]).

use serde::{Deserialize, Serialize};

/// AEV hyperparameters.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AevParams {
    /// Cutoff radius for radial terms (Å).
    pub radial_cutoff: f64,
    /// Cutoff radius for angular terms (Å).
    pub angular_cutoff: f64,
    /// η values for radial symmetry functions.
    pub radial_eta: Vec<f64>,
    /// Shifted center Rs values for radial symmetry functions.
    pub radial_rs: Vec<f64>,
    /// η values for angular symmetry functions.
    pub angular_eta: Vec<f64>,
    /// Shifted center Rs values for angular symmetry functions.
    pub angular_rs: Vec<f64>,
    /// ζ values for angular symmetry functions.
    pub angular_zeta: Vec<f64>,
    /// θs angular shift values (radians).
    pub angular_theta_s: Vec<f64>,
}

impl AevParams {
    /// Validate the symmetry-function parameters.
    ///
    /// # Errors
    ///
    /// Rejects non-positive/non-finite cutoffs and empty or non-finite
    /// parameter lists; a malformed parameter set would otherwise produce
    /// all-zero or NaN AEVs.
    pub fn validate(&self) -> Result<(), String> {
        for (name, cutoff) in [
            ("radial_cutoff", self.radial_cutoff),
            ("angular_cutoff", self.angular_cutoff),
        ] {
            if !cutoff.is_finite() || cutoff <= 0.0 {
                return Err(format!("{name} must be finite and > 0 (got {cutoff})"));
            }
        }
        let lists: [(&str, &[f64]); 6] = [
            ("radial_eta", &self.radial_eta),
            ("radial_rs", &self.radial_rs),
            ("angular_eta", &self.angular_eta),
            ("angular_rs", &self.angular_rs),
            ("angular_zeta", &self.angular_zeta),
            ("angular_theta_s", &self.angular_theta_s),
        ];
        for (name, values) in lists {
            if values.is_empty() {
                return Err(format!("{name} must not be empty"));
            }
            if let Some((index, value)) = values
                .iter()
                .enumerate()
                .find(|(_, value)| !value.is_finite())
            {
                return Err(format!("{name}[{index}] must be finite (got {value})"));
            }
        }
        Ok(())
    }

    /// Dimension of the radial sub-vector per species pair.
    pub fn radial_length(&self) -> usize {
        self.radial_eta.len() * self.radial_rs.len()
    }

    /// Dimension of the angular sub-vector per species-pair combination.
    pub fn angular_length(&self) -> usize {
        self.angular_eta.len()
            * self.angular_rs.len()
            * self.angular_zeta.len()
            * self.angular_theta_s.len()
    }
}
