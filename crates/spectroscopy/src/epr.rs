//! Isotropic EPR hyperfine coupling from the UHF spin density.
//!
//! This is the first EPR prototype: it evaluates the Fermi-contact spin density
//! at each selected nucleus and converts it to MHz. The g-tensor, anisotropic
//! hyperfine tensor, relativistic corrections and paramagnetic shifts are
//! documented follow-ups.
//!
//! # Units
//!
//! Spin density is in electrons per Bohr³, hyperfine coupling in MHz and
//! positions in Å. The conversion uses the proton as the reference:
//! `A(H) = 1420.405751 MHz` for one unpaired electron in a hydrogen 1s orbital.
//!
//! # Reference
//!
//! Fermi, *Z. Phys.* **1930**, 60, 320; Neese, *Chem. Rev.* **2012**, 112, 108.

use serde::{Deserialize, Serialize};

use crate::error::SciFormError;
use crate::scf::basis::BasisSet;

const ANGSTROM_TO_BOHR: f64 = 1.889_726_031_269_39;
const PROTON_G_FACTOR: f64 = 5.585_694_689_3;
const PROTON_HYPERFINE_MHZ: f64 = 1_420.405_751;

/// Configuration for an isotropic hyperfine calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EprConfig {
    /// Target atomic number. `None` evaluates every atom with a known g-factor.
    pub nucleus: Option<u8>,
    /// Total molecular charge.
    pub charge: i32,
    /// Spin multiplicity; the default is a doublet.
    pub multiplicity: u32,
}

impl Default for EprConfig {
    fn default() -> Self {
        Self {
            nucleus: None,
            charge: 0,
            multiplicity: 2,
        }
    }
}

/// One nucleus with its isotropic hyperfine coupling.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HyperfineEntry {
    /// Atom index in the input arrays.
    pub atom_index: usize,
    /// Atomic number.
    pub element: u8,
    /// Nuclear g-factor used.
    pub g_factor: f64,
    /// Fermi-contact spin density at the nucleus, electrons/Bohr³.
    pub spin_density_au: f64,
    /// Isotropic hyperfine coupling in MHz.
    pub a_iso_mhz: f64,
}

/// Result of an isotropic hyperfine calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EprHyperfineResult {
    /// One entry per selected nucleus.
    pub entries: Vec<HyperfineEntry>,
    /// Spin multiplicity used.
    pub multiplicity: u32,
    /// Notes and caveats.
    pub notes: Vec<String>,
}

/// Nuclear g-factors `g_N = μ / (I·μ_N)` of the usual EPR-active isotope of
/// each element (³He, ⁷Li, ¹¹B, ¹³C, ¹⁴N, ¹⁷O, …, ⁷⁹Br, ¹⁰⁷Ag, ¹⁹⁵Pt, ¹⁹⁹Hg, ²⁰⁷Pb).
pub fn nuclear_g_factor(z: u8) -> Option<f64> {
    Some(match z {
        1 => 5.585_694_689_3,
        2 => -4.255_250,
        3 => 2.170_951,
        5 => 1.792_4,
        6 => 1.404_823_6,
        7 => 0.403_760_7,
        8 => -0.757_516,
        9 => 5.257_736,
        11 => 1.478_4,
        13 => 1.456_6,
        14 => -1.110_58,
        15 => 2.263_20,
        16 => 0.429_1,
        17 => 0.547_9,
        19 => 0.261_0,
        23 => 1.471_0,
        25 => 1.381_3,
        26 => 0.180_9,
        27 => 1.317_0,
        29 => 1.482_0,
        31 => 1.344_0,
        33 => 0.959_0,
        35 => 1.404_267,
        47 => -0.227_14,
        53 => 1.125_0,
        55 => 0.737_721,
        78 => 1.219_04,
        82 => 1.185_17,
        80 => 1.011_771,
        _ => return None,
    })
}

/// Compute isotropic hyperfine coupling from the UHF spin density.
pub fn compute_epr_hyperfine(
    elements: &[u8],
    positions_angstrom: &[[f64; 3]],
    config: &EprConfig,
) -> Result<EprHyperfineResult, SciFormError> {
    crate::validation::validate_molecular_geometry(elements, positions_angstrom)?;
    if config.multiplicity == 0 {
        return Err(SciFormError::validation("multiplicity must be >= 1"));
    }
    let scf = crate::compute_uhf(
        elements,
        positions_angstrom,
        config.charge,
        config.multiplicity,
    )?;
    if !scf.converged {
        return Err(SciFormError::numerical(
            "UHF did not converge for the hyperfine calculation",
        ));
    }
    let positions_bohr: Vec<[f64; 3]> = positions_angstrom
        .iter()
        .map(|position| {
            [
                position[0] * ANGSTROM_TO_BOHR,
                position[1] * ANGSTROM_TO_BOHR,
                position[2] * ANGSTROM_TO_BOHR,
            ]
        })
        .collect();
    let basis = BasisSet::sto3g(elements, &positions_bohr);
    let spin_density = &scf.alpha_density - &scf.beta_density;
    // A is defined per unit of S_z: ρ(N) is divided by 2S. A singlet has no
    // spin density, so the divisor is irrelevant there.
    let unpaired = f64::from((config.multiplicity - 1).max(1));
    let mut entries = Vec::new();
    let mut skipped = Vec::new();

    for (atom_index, &element) in elements.iter().enumerate() {
        if let Some(target) = config.nucleus {
            if element != target {
                continue;
            }
        }
        let Some(g_factor) = nuclear_g_factor(element) else {
            skipped.push(element);
            continue;
        };
        let center = positions_bohr[atom_index];
        let mut density = 0.0;
        for i in 0..basis.n_basis {
            let value_i = basis.functions[i].evaluate(center[0], center[1], center[2]);
            if value_i == 0.0 {
                continue;
            }
            for j in 0..basis.n_basis {
                let value_j = basis.functions[j].evaluate(center[0], center[1], center[2]);
                if value_j != 0.0 {
                    density += spin_density[(i, j)] * value_i * value_j;
                }
            }
        }
        let a_iso = PROTON_HYPERFINE_MHZ
            * (g_factor / PROTON_G_FACTOR)
            * (density / proton_reference_density())
            / unpaired;
        entries.push(HyperfineEntry {
            atom_index,
            element,
            g_factor,
            spin_density_au: density,
            a_iso_mhz: a_iso,
        });
    }

    let mut notes = vec![
        "Isotropic Fermi-contact term only; the anisotropic tensor and g-tensor are not implemented."
            .to_string(),
        "The conversion uses the proton 1s reference and scales by the nuclear g-factor."
            .to_string(),
        "Spin polarization is taken from the UHF/STO-3G density difference.".to_string(),
    ];
    if !skipped.is_empty() {
        notes.push(format!(
            "No nuclear g-factor table entry for element(s) {skipped:?}; they were skipped."
        ));
    }
    if entries.is_empty() {
        return Err(SciFormError::unsupported(
            "no selected nucleus has a known g-factor",
        ));
    }

    Ok(EprHyperfineResult {
        entries,
        multiplicity: config.multiplicity,
        notes,
    })
}

fn proton_reference_density() -> f64 {
    let basis = BasisSet::sto3g(&[1], &[[0.0, 0.0, 0.0]]);
    basis
        .functions
        .iter()
        .map(|function| function.evaluate(0.0, 0.0, 0.0))
        .sum::<f64>()
        .powi(2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hydrogen_atom_hyperfine_is_near_1420_mhz() {
        let result = compute_epr_hyperfine(
            &[1],
            &[[0.0, 0.0, 0.0]],
            &EprConfig {
                nucleus: Some(1),
                multiplicity: 2,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(result.entries.len(), 1);
        let value = result.entries[0].a_iso_mhz;
        assert!((value - 1_420.405_751).abs() < 5.0, "A_iso = {value} MHz");
    }

    #[test]
    fn coupling_is_per_unpaired_electron() {
        // Two hydrogen atoms far apart, triplet coupled: S = 1 shares the
        // hyperfine interaction, A = A(H) / 2 at each nucleus.
        let result = compute_epr_hyperfine(
            &[1, 1],
            &[[0.0, 0.0, 0.0], [12.0, 0.0, 0.0]],
            &EprConfig {
                multiplicity: 3,
                ..Default::default()
            },
        )
        .unwrap();
        for entry in &result.entries {
            assert!((entry.a_iso_mhz - 710.2).abs() < 5.0, "{entry:?}");
        }
    }

    #[test]
    fn nuclear_g_factors_match_the_magnetic_moments() {
        // μ/μ_N and I from the IAEA table (Stone 2014).
        for (z, moment, spin) in [
            (1, 2.792_847, 0.5),
            (2, -2.127_625, 0.5),
            (3, 3.256_427, 1.5),
            (6, 0.702_412, 0.5),
            (7, 0.403_761, 1.0),
            (35, 2.106_400, 1.5),
            (47, -0.113_570, 0.5),
            (55, 2.582_025, 3.5),
            (78, 0.609_520, 0.5),
            (80, 0.505_885, 0.5),
            (82, 0.592_583, 0.5),
        ] {
            let g = nuclear_g_factor(z).unwrap();
            assert!((g - moment / spin).abs() < 2e-3, "Z={z}: {g}");
        }
    }

    #[test]
    fn closed_shell_water_has_near_zero_spin_density() {
        let water = [
            [0.0, 0.0, 0.0],
            [0.9572, 0.0, 0.0],
            [-0.239_987, 0.927_297, 0.0],
        ];
        let result = compute_epr_hyperfine(
            &[8, 1, 1],
            &water,
            &EprConfig {
                nucleus: Some(1),
                multiplicity: 1,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(result
            .entries
            .iter()
            .all(|entry| entry.a_iso_mhz.abs() < 1.0));
    }

    #[test]
    fn unknown_g_factor_is_reported() {
        let result = compute_epr_hyperfine(
            &[1],
            &[[0.0, 0.0, 0.0]],
            &EprConfig {
                nucleus: Some(99),
                multiplicity: 2,
                ..Default::default()
            },
        );
        assert!(result.is_err());
    }
}
