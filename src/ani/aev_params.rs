//! ANI-2x symmetry function parameter tables.
//!
//! Defines the radial (η, Rs) and angular (η, Rs, ζ, θs) parameters
//! that characterize the Behler-Parrinello atomic environment vectors.

use serde::{Deserialize, Serialize};

/// Supported chemical elements for ANI potentials.
pub const ANI_ELEMENTS: [u8; 7] = [1, 6, 7, 8, 9, 16, 17]; // H,C,N,O,F,S,Cl

/// Number of supported element types.
pub const N_SPECIES: usize = ANI_ELEMENTS.len();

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

    /// Total AEV length for one atom.
    pub fn total_aev_length(&self) -> usize {
        // Radial: N_SPECIES components × radial_length
        // Angular: N_SPECIES*(N_SPECIES+1)/2 components × angular_length
        let n_rad = N_SPECIES * self.radial_length();
        let n_ang = N_SPECIES * (N_SPECIES + 1) / 2 * self.angular_length();
        n_rad + n_ang
    }
}

/// Map atomic number to species index for AEV computation.
pub fn species_index(z: u8) -> Option<usize> {
    ANI_ELEMENTS.iter().position(|&e| e == z)
}

/// Default ANI-2x-like parameters.
///
/// These are representative values inspired by the ANI-2x publication:
/// Devereux et al., JCTC 16 (2020) 4192.
pub fn default_ani2x_params() -> AevParams {
    use std::f64::consts::PI;

    // 1 radial eta × 16 radial shifts = 16 radial features per species (7 * 16 = 112)
    let radial_eta = vec![19.7];
    let radial_rs: Vec<f64> = (0..16).map(|i| 0.8 + 0.275 * i as f64).collect();

    // 1 angular eta × 4 angular shifts × 1 zeta × 8 theta_s = 32 angular features per pair (28 * 32 = 896)
    let angular_eta = vec![12.5];
    let angular_rs: Vec<f64> = (0..4).map(|i| 0.8 + 0.95 * i as f64).collect();
    let angular_zeta = vec![14.1; 1];
    let angular_theta_s: Vec<f64> = (0..8).map(|i| PI * i as f64 / 8.0).collect();

    AevParams {
        radial_cutoff: 5.2,
        angular_cutoff: 3.5,
        radial_eta,
        radial_rs,
        angular_eta,
        angular_rs,
        angular_zeta,
        angular_theta_s,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_species_index() {
        assert_eq!(species_index(1), Some(0)); // H
        assert_eq!(species_index(6), Some(1)); // C
        assert_eq!(species_index(8), Some(3)); // O
        assert_eq!(species_index(26), None); // Fe not supported
    }

    #[test]
    fn test_aev_dimensions() {
        let params = default_ani2x_params();
        assert_eq!(params.radial_length(), 16);
        assert_eq!(params.angular_length(), 32);
        assert_eq!(params.total_aev_length(), 1008);
    }
}
