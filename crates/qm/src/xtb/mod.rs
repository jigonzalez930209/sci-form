//! GFN-xTB tight-binding methods (GFN0, GFN1 and GFN2).
//!
//! Self-consistent-charge tight-binding methods of Grimme's GFN family,
//! covering H–Rn with valence-shell parameters:
//!
//! - [`gfn0`] — GFN0-xTB: the simplest member of the family, used for
//!   large systems and for qualitative orbital pictures.
//! - [`gfn1`] — GFN1-xTB: adds shell-resolved electrostatics and a
//!   classical halogen-bond correction.
//! - [`gfn2`] — GFN2-xTB: adds multipole electrostatics (dipole and
//!   quadrupole shells) and the charge-dependent D4 dispersion correction.
//!
//! Energies are reported in eV throughout this module.
//!
//! References:
//! - Pracht, P.; Caldeweyher, E.; Ehlert, S.; Grimme, S. "A Robust
//!   Non-Self-Consistent Tight-Binding Quantum Chemistry Method for Large
//!   Molecules." ChemRxiv (2019). (GFN0-xTB.)
//! - Grimme, S.; Bannwarth, C.; Shushkov, P. "A Robust and Accurate
//!   Tight-Binding Quantum Chemical Method for Structures, Vibrational
//!   Frequencies, and Noncovalent Interactions of Large Molecular Systems
//!   Parametrized for All spd-Block Elements (Z = 1–86)." *JCTC* 13 (2017):
//!   1989. (GFN1-xTB.)
//! - Bannwarth, C.; Ehlert, S.; Grimme, S. "GFN2-xTB: A Robust and Accurate
//!   Self-Consistent Tight-Binding Quantum Chemical Method for Large
//!   Molecular Systems." *JCTC* 15 (2019): 1652. (GFN2-xTB.)

pub mod broyden;
pub mod d4;
pub mod d4_data;
pub mod gfn0;
pub mod gfn0_params;
pub mod gfn1;
pub mod gfn1_params;
pub mod gfn2;
pub mod gfn2_params;
#[cfg(feature = "experimental-gpu")]
pub mod gpu;
pub mod gradients;
pub mod params;
pub mod relax;
pub mod solver;
pub mod spin_params;
pub mod sto_overlap;
pub mod uks;

pub use gfn0::{solve_gfn0, Gfn0Result};
pub use gfn1::{solve_gfn1, Gfn1Result};
pub use gfn2::{solve_gfn2, Gfn2Result};
pub use gradients::{compute_xtb_gradient, XtbGradientResult};
pub use params::{get_xtb_params, is_xtb_supported, XtbParams};
pub use solver::{solve_xtb, XtbResult};
pub use uks::{solve_gfn1_unrestricted, solve_gfn2_unrestricted, Gfn1UksResult, UksResult};

#[cfg(test)]
mod tblite_reference_tests {
    use super::gfn1::solve_gfn1_charged;
    use super::gfn2::solve_gfn2_charged;
    use super::uks::{solve_gfn1_unrestricted, solve_gfn2_unrestricted};

    const HARTREE: f64 = 27.211_386_245_988;

    struct Reference {
        name: &'static str,
        elements: &'static [u8],
        positions: &'static [[f64; 3]],
        charge: i32,
        unpaired: u32,
        /// tblite energies in Hartree: GFN1, spin-polarised GFN1, GFN2,
        /// spin-polarised GFN2.
        energies: [f64; 4],
    }

    /// tblite 0.7 with accuracy 0.001 (radicals, ions and d-block elements).
    const REFERENCES: &[Reference] = &[
        Reference {
            name: "OH",
            elements: &[8, 1],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.0, 0.97]],
            charge: 0,
            unpaired: 1,
            energies: [-5.06866023, -5.08336619, -4.42833911, -4.44320581],
        },
        Reference {
            name: "NO",
            elements: &[7, 8],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.15]],
            charge: 0,
            unpaired: 1,
            energies: [-7.73574676, -7.7435003, -6.82828332, -6.83547755],
        },
        Reference {
            name: "H2O+",
            elements: &[8, 1, 1],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.8, 0.58], [0.0, -0.8, 0.58]],
            charge: 1,
            unpaired: 1,
            energies: [-5.01428147, -5.02955202, -4.4013849, -4.41694287],
        },
        Reference {
            name: "Fe",
            elements: &[26],
            positions: &[[0.0, 0.0, 0.0]],
            charge: 0,
            unpaired: 0,
            energies: [-2.84908376, -2.84908376, -2.94679548, -2.94679548],
        },
        Reference {
            name: "Cu",
            elements: &[29],
            positions: &[[0.0, 0.0, 0.0]],
            charge: 0,
            unpaired: 1,
            energies: [-4.39088961, -4.39921461, -3.74800613, -3.75633113],
        },
        Reference {
            name: "CuCl",
            elements: &[29, 17],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.0, 2.05]],
            charge: 0,
            unpaired: 0,
            energies: [-8.7606457, -8.7606457, -8.4411216, -8.4411216],
        },
        Reference {
            name: "ZnCl2",
            elements: &[30, 17, 17],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.0, 2.07], [0.0, 0.0, -2.07]],
            charge: 0,
            unpaired: 0,
            energies: [-9.37996415, -9.37996415, -9.70090651, -9.70090651],
        },
        Reference {
            name: "AgH",
            elements: &[47, 1],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.62]],
            charge: 0,
            unpaired: 0,
            energies: [-4.32849696, -4.32849696, -4.40924932, -4.40924932],
        },
        Reference {
            name: "TiCl4",
            elements: &[22, 17, 17, 17, 17],
            positions: &[
                [0.0, 0.0, 0.0],
                [1.25285, 1.25285, 1.25285],
                [1.25285, -1.25285, -1.25285],
                [-1.25285, 1.25285, -1.25285],
                [-1.25285, -1.25285, 1.25285],
            ],
            charge: 0,
            unpaired: 0,
            energies: [-18.48229217, -18.48229217, -20.04943085, -20.04943085],
        },
        Reference {
            name: "ClNO",
            elements: &[17, 7, 8],
            positions: &[[0.0, 0.0, 0.0], [0.0, 0.0, 1.97], [0.0, 1.0, 2.5]],
            charge: 0,
            unpaired: 0,
            energies: [-12.01068896, -12.01068896, -11.41566693, -11.41566693],
        },
    ];

    fn check(what: &str, name: &str, energy_ev: f64, converged: bool, reference: f64) {
        let error = energy_ev / HARTREE - reference;
        assert!(converged, "{what} {name} did not converge");
        assert!(error.abs() < 1e-5, "{what} {name}: error {error:.2e} Ha");
    }

    #[test]
    fn restricted_energies_match_tblite() {
        for r in REFERENCES {
            let e = solve_gfn1_charged(r.elements, r.positions, r.charge).unwrap();
            check("GFN1", r.name, e.total_energy, e.converged, r.energies[0]);
            let e = solve_gfn2_charged(r.elements, r.positions, r.charge).unwrap();
            check("GFN2", r.name, e.total_energy, e.converged, r.energies[2]);
        }
    }

    #[test]
    fn spin_polarised_energies_match_tblite() {
        for r in REFERENCES.iter().filter(|r| r.charge == 0) {
            let e = solve_gfn1_unrestricted(r.elements, r.positions, r.unpaired);
            let e = e.unwrap();
            check("GFN1", r.name, e.total_energy, e.converged, r.energies[1]);
            let e = solve_gfn2_unrestricted(r.elements, r.positions, r.unpaired);
            let e = e.unwrap();
            check("GFN2", r.name, e.total_energy, e.converged, r.energies[3]);
        }
    }
}
