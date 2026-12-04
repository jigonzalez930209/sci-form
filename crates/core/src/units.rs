//! Typed physical quantities and centralized CODATA unit conversions.
//!
//! `Energy` stores **electronvolts (eV)** internally by default while providing
//! zero-cost explicit conversions to Hartree, kcal/mol, kJ/mol, and cm⁻¹.
//! This module has zero dependencies on QM/FF subsystems so it moves cleanly
//! into `sci-form-core` in `v3.0`.

/// 1 Hartree in electronvolts (CODATA 2018/2022).
pub const HARTREE_TO_EV: f64 = 27.211386245988;
/// 1 kcal/mol in electronvolts (exact thermochemical calorie: 4184 / 96485.33212).
pub const KCAL_MOL_TO_EV: f64 = 0.0433641153087705;
/// 1 kJ/mol in electronvolts (1000 / 96485.33212).
pub const KJ_MOL_TO_EV: f64 = 0.010364269656262174;
/// 1 eV in reciprocal centimeters (cm⁻¹).
pub const EV_TO_CM1: f64 = 8065.54393734921;
/// 1 Bohr radius in Ångström (CODATA).
pub const BOHR_TO_ANGSTROM: f64 = 0.529177210903;

/// Selectable energy unit for output conversion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnergyUnit {
    /// Electronvolts (`eV`).
    Ev,
    /// Hartree atomic units (`Ha`).
    Hartree,
    /// Kilocalories per mole (`kcal/mol`).
    KcalMol,
    /// Kilojoules per mole (`kJ/mol`).
    KjMol,
}

/// Physical energy quantity stored internally in **electronvolts (eV)**.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Energy(pub f64);

impl Energy {
    /// Create an [`Energy`] from electronvolts (eV).
    pub const fn from_ev(ev: f64) -> Self {
        Self(ev)
    }

    /// Create an [`Energy`] from Hartree (Ha).
    pub fn from_hartree(ha: f64) -> Self {
        Self(ha * HARTREE_TO_EV)
    }

    /// Create an [`Energy`] from kcal/mol.
    pub fn from_kcal_mol(kcal: f64) -> Self {
        Self(kcal * KCAL_MOL_TO_EV)
    }

    /// Create an [`Energy`] from kJ/mol.
    pub fn from_kj_mol(kj: f64) -> Self {
        Self(kj * KJ_MOL_TO_EV)
    }

    /// Value in electronvolts (eV).
    pub const fn as_ev(self) -> f64 {
        self.0
    }

    /// Value in Hartree (Ha).
    pub fn as_hartree(self) -> f64 {
        self.0 / HARTREE_TO_EV
    }

    /// Value in kcal/mol.
    pub fn as_kcal_mol(self) -> f64 {
        self.0 / KCAL_MOL_TO_EV
    }

    /// Value in kJ/mol.
    pub fn as_kj_mol(self) -> f64 {
        self.0 / KJ_MOL_TO_EV
    }

    /// Value in reciprocal centimeters (cm⁻¹).
    pub fn as_cm1(self) -> f64 {
        self.0 * EV_TO_CM1
    }

    /// Convert to the caller-selected [`EnergyUnit`].
    pub fn in_unit(self, unit: EnergyUnit) -> f64 {
        match unit {
            EnergyUnit::Ev => self.as_ev(),
            EnergyUnit::Hartree => self.as_hartree(),
            EnergyUnit::KcalMol => self.as_kcal_mol(),
            EnergyUnit::KjMol => self.as_kj_mol(),
        }
    }
}

/// Physical length stored internally in **Ångström (Å)**.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Length(pub f64);

impl Length {
    /// Create a [`Length`] from Ångström (Å).
    pub const fn from_angstrom(angstrom: f64) -> Self {
        Self(angstrom)
    }

    /// Create a [`Length`] from Bohr radii (`a₀`).
    pub fn from_bohr(bohr: f64) -> Self {
        Self(bohr * BOHR_TO_ANGSTROM)
    }

    /// Value in Ångström (Å).
    pub const fn as_angstrom(self) -> f64 {
        self.0
    }

    /// Value in Bohr (`a₀`).
    pub fn as_bohr(self) -> f64 {
        self.0 / BOHR_TO_ANGSTROM
    }
}

/// Per-atom Cartesian gradient (`dE/dR`) stored internally in **eV/Å**.
#[derive(Debug, Clone, PartialEq)]
pub struct Gradient(pub Vec<[f64; 3]>);

impl Gradient {
    /// Create a [`Gradient`] from `eV/Å` vectors.
    pub fn from_ev_per_angstrom(grad: Vec<[f64; 3]>) -> Self {
        Self(grad)
    }

    /// Create a [`Gradient`] from `Hartree/Bohr` vectors.
    pub fn from_hartree_per_bohr(grad: &[[f64; 3]]) -> Self {
        let scale = HARTREE_TO_EV / BOHR_TO_ANGSTROM;
        Self(
            grad.iter()
                .map(|g| [g[0] * scale, g[1] * scale, g[2] * scale])
                .collect(),
        )
    }

    /// Create a [`Gradient`] from `kcal/mol/Å` vectors.
    pub fn from_kcal_mol_per_angstrom(grad: &[[f64; 3]]) -> Self {
        Self(
            grad.iter()
                .map(|g| {
                    [
                        g[0] * KCAL_MOL_TO_EV,
                        g[1] * KCAL_MOL_TO_EV,
                        g[2] * KCAL_MOL_TO_EV,
                    ]
                })
                .collect(),
        )
    }

    /// Borrow the gradient in `eV/Å`.
    pub fn as_ev_per_angstrom(&self) -> &[[f64; 3]] {
        &self.0
    }

    /// Convert to `Hartree/Bohr`.
    pub fn as_hartree_per_bohr(&self) -> Vec<[f64; 3]> {
        let scale = BOHR_TO_ANGSTROM / HARTREE_TO_EV;
        self.0
            .iter()
            .map(|g| [g[0] * scale, g[1] * scale, g[2] * scale])
            .collect()
    }

    /// Convert to `kcal/mol/Å`.
    pub fn as_kcal_mol_per_angstrom(&self) -> Vec<[f64; 3]> {
        self.0
            .iter()
            .map(|g| {
                [
                    g[0] / KCAL_MOL_TO_EV,
                    g[1] / KCAL_MOL_TO_EV,
                    g[2] / KCAL_MOL_TO_EV,
                ]
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn energy_round_trips_within_machine_precision() {
        let e = Energy::from_ev(-12.3456789);
        assert!((Energy::from_hartree(e.as_hartree()).as_ev() - e.as_ev()).abs() < 1e-12);
        assert!((Energy::from_kcal_mol(e.as_kcal_mol()).as_ev() - e.as_ev()).abs() < 1e-12);
        assert!((Energy::from_kj_mol(e.as_kj_mol()).as_ev() - e.as_ev()).abs() < 1e-12);
        assert!((e.in_unit(EnergyUnit::Hartree) - e.as_hartree()).abs() < 1e-15);
        assert!((e.in_unit(EnergyUnit::KcalMol) - e.as_kcal_mol()).abs() < 1e-15);
        assert!((e.in_unit(EnergyUnit::KjMol) - e.as_kj_mol()).abs() < 1e-15);
    }

    #[test]
    fn length_and_gradient_round_trips_match_codata() {
        let l = Length::from_bohr(1.0);
        assert!((l.as_angstrom() - 0.529177210903).abs() < 1e-12);
        assert!((Length::from_angstrom(l.as_angstrom()).as_bohr() - 1.0).abs() < 1e-12);

        let g = Gradient::from_hartree_per_bohr(&[[0.1, -0.2, 0.3]]);
        let back = g.as_hartree_per_bohr();
        assert!((back[0][0] - 0.1).abs() < 1e-12);
        assert!((back[0][1] + 0.2).abs() < 1e-12);
        assert!((back[0][2] - 0.3).abs() < 1e-12);
    }
}
