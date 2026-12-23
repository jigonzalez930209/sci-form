//! Method-agnostic xTB entry point and geometry helpers of the GFN solvers.

use super::gfn2::{solve_gfn2, Gfn2Result};
use serde::{Deserialize, Serialize};

fn default_energy_unit_ev() -> String {
    "eV".to_string()
}

/// Result of an xTB tight-binding calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct XtbResult {
    /// Energy unit for all energy fields (`"eV"`).
    #[serde(default = "default_energy_unit_ev")]
    pub energy_unit: String,
    /// Orbital energies (eV), sorted ascending.
    pub orbital_energies: Vec<f64>,
    /// Electronic energy (eV).
    pub electronic_energy: f64,
    /// Repulsive energy (eV).
    pub repulsive_energy: f64,
    /// Total energy (eV): electronic, repulsive and three-body dispersion terms.
    pub total_energy: f64,
    /// Number of basis functions.
    pub n_basis: usize,
    /// Number of electrons.
    pub n_electrons: usize,
    /// HOMO energy (eV).
    pub homo_energy: f64,
    /// LUMO energy (eV).
    pub lumo_energy: f64,
    /// HOMO-LUMO gap (eV).
    pub gap: f64,
    /// Mulliken charges from TB density.
    pub mulliken_charges: Vec<f64>,
    /// Number of SCC iterations.
    pub scc_iterations: usize,
    /// Whether SCC converged.
    pub converged: bool,
    /// Provenance notes: which backends were used and why a fallback was
    /// taken.
    ///
    /// Before v1.0 a failing GPU path silently fell back to the CPU without
    /// telling the caller (blocker A-H2).
    #[serde(default)]
    pub notes: Vec<String>,
}

impl From<Gfn2Result> for XtbResult {
    fn from(gfn2: Gfn2Result) -> Self {
        Self {
            energy_unit: gfn2.energy_unit,
            orbital_energies: gfn2.orbital_energies,
            electronic_energy: gfn2.electronic_energy,
            repulsive_energy: gfn2.repulsive_energy,
            total_energy: gfn2.total_energy,
            n_basis: gfn2.n_basis,
            n_electrons: gfn2.n_electrons,
            homo_energy: gfn2.homo_energy,
            lumo_energy: gfn2.lumo_energy,
            gap: gfn2.gap,
            mulliken_charges: gfn2.mulliken_charges,
            scc_iterations: gfn2.scc_iterations,
            converged: gfn2.converged,
            notes: Vec::new(),
        }
    }
}

impl XtbResult {
    /// Return total energy as a typed [`crate::units::Energy`] (eV).
    pub fn energy(&self) -> crate::units::Energy {
        crate::units::Energy::from_ev(self.total_energy)
    }
}

pub(crate) const ANGSTROM_TO_BOHR: f64 = 1.889_726_124_625_770_2;
pub(crate) const EV_PER_HARTREE: f64 = 27.211_386_245_988;

/// Remove the translational component of a Cartesian gradient.
///
/// Analytic contractions still accumulate round-off in the net force.  The
/// physical gradient is translationally invariant, so projecting out the mean
/// removes that noise without changing relative forces.
pub(crate) fn remove_translation(gradients: &mut [[f64; 3]]) {
    let n = gradients.len() as f64;
    if n == 0.0 {
        return;
    }
    let mut mean = [0.0f64; 3];
    for g in gradients.iter() {
        for k in 0..3 {
            mean[k] += g[k] / n;
        }
    }
    for g in gradients.iter_mut() {
        for k in 0..3 {
            g[k] -= mean[k];
        }
    }
}

/// Remove rigid-body translation and rotation round-off from a gradient.
///
/// The physical energy is invariant under both translations and rotations.
/// After the analytic contraction, both sums are zero up to accumulated
/// floating-point error.  Projecting the residual rigid-body modes out keeps
/// the reported force field exactly invariant without changing internal
/// forces.  Linear molecules have a singular moment-of-inertia tensor; the
/// rotational correction is skipped when the tensor is not invertible.
pub(crate) fn remove_rigid_body_modes(gradients: &mut [[f64; 3]], positions: &[[f64; 3]]) {
    remove_translation(gradients);
    if gradients.len() != positions.len() || gradients.is_empty() {
        return;
    }
    let n = positions.len() as f64;
    let mut center = [0.0f64; 3];
    for p in positions {
        for k in 0..3 {
            center[k] += p[k] / n;
        }
    }
    let mut inertia = [[0.0f64; 3]; 3];
    let mut torque = [0.0f64; 3];
    for (g, p) in gradients.iter().zip(positions) {
        let r = [p[0] - center[0], p[1] - center[1], p[2] - center[2]];
        torque[0] += r[1] * g[2] - r[2] * g[1];
        torque[1] += r[2] * g[0] - r[0] * g[2];
        torque[2] += r[0] * g[1] - r[1] * g[0];
        let r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        for a in 0..3 {
            for b in 0..3 {
                inertia[a][b] += if a == b { r2 } else { 0.0 } - r[a] * r[b];
            }
        }
    }
    let det = inertia[0][0] * (inertia[1][1] * inertia[2][2] - inertia[1][2] * inertia[2][1])
        - inertia[0][1] * (inertia[1][0] * inertia[2][2] - inertia[1][2] * inertia[2][0])
        + inertia[0][2] * (inertia[1][0] * inertia[2][1] - inertia[1][1] * inertia[2][0]);
    if det.abs() < 1.0e-12 {
        return;
    }
    let inv_det = 1.0 / det;
    let inv = [
        [
            (inertia[1][1] * inertia[2][2] - inertia[1][2] * inertia[2][1]) * inv_det,
            (inertia[0][2] * inertia[2][1] - inertia[0][1] * inertia[2][2]) * inv_det,
            (inertia[0][1] * inertia[1][2] - inertia[0][2] * inertia[1][1]) * inv_det,
        ],
        [
            (inertia[1][2] * inertia[2][0] - inertia[1][0] * inertia[2][2]) * inv_det,
            (inertia[0][0] * inertia[2][2] - inertia[0][2] * inertia[2][0]) * inv_det,
            (inertia[0][2] * inertia[1][0] - inertia[0][0] * inertia[1][2]) * inv_det,
        ],
        [
            (inertia[1][0] * inertia[2][1] - inertia[1][1] * inertia[2][0]) * inv_det,
            (inertia[0][1] * inertia[2][0] - inertia[0][0] * inertia[2][1]) * inv_det,
            (inertia[0][0] * inertia[1][1] - inertia[0][1] * inertia[1][0]) * inv_det,
        ],
    ];
    let omega = [
        inv[0][0] * torque[0] + inv[0][1] * torque[1] + inv[0][2] * torque[2],
        inv[1][0] * torque[0] + inv[1][1] * torque[1] + inv[1][2] * torque[2],
        inv[2][0] * torque[0] + inv[2][1] * torque[1] + inv[2][2] * torque[2],
    ];
    for (g, p) in gradients.iter_mut().zip(positions) {
        let r = [p[0] - center[0], p[1] - center[1], p[2] - center[2]];
        let corr = [
            omega[1] * r[2] - omega[2] * r[1],
            omega[2] * r[0] - omega[0] * r[2],
            omega[0] * r[1] - omega[1] * r[0],
        ];
        for k in 0..3 {
            g[k] -= corr[k];
        }
    }
}

/// Compute distance in bohr between two atoms.
pub(crate) fn distance_bohr(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let dx = (a[0] - b[0]) * ANGSTROM_TO_BOHR;
    let dy = (a[1] - b[1]) * ANGSTROM_TO_BOHR;
    let dz = (a[2] - b[2]) * ANGSTROM_TO_BOHR;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Run an xTB tight-binding calculation (GFN2-xTB).
///
/// `positions` are Cartesian coordinates in Ångström. The returned
/// [`XtbResult`] carries energies in eV; they are those of [`solve_gfn2`].
///
/// # Errors
///
/// Returns `Err` if the geometry is invalid or if an element has no
/// GFN2-xTB parameters.
pub fn solve_xtb(elements: &[u8], positions: &[[f64; 3]]) -> Result<XtbResult, String> {
    solve_gfn2(elements, positions).map(XtbResult::from)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_xtb_h2() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_xtb(&elements, &positions).unwrap();
        assert_eq!(result.n_basis, 2);
        assert_eq!(result.n_electrons, 2);
        assert!(result.total_energy.is_finite());
        assert!(result.gap >= 0.0);
    }

    #[test]
    fn test_xtb_water() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = solve_xtb(&elements, &positions).unwrap();
        assert_eq!(result.n_basis, 6);
        assert_eq!(result.n_electrons, 8);
        assert!(result.total_energy.is_finite());
        assert!(result.gap > 0.0, "Water should have a positive gap");
    }

    #[test]
    fn test_xtb_ferrocene_atom() {
        // Just Fe atom — should work with s+p+d
        let elements = [26u8];
        let positions = [[0.0, 0.0, 0.0]];
        let result = solve_xtb(&elements, &positions).unwrap();
        assert_eq!(result.n_basis, 9); // s+p+d
        assert_eq!(result.n_electrons, 8);
    }

    #[test]
    fn odd_electron_is_not_dropped() {
        let result = solve_xtb(&[8, 1], &[[0.0, 0.0, 0.0], [0.0, 0.0, 0.97]]).unwrap();
        let total: f64 = result.mulliken_charges.iter().sum();
        assert!(total.abs() < 1e-6, "total charge {total}");
    }

    #[test]
    fn test_xtb_unsupported() {
        let elements = [92u8]; // uranium
        let positions = [[0.0, 0.0, 0.0]];
        assert!(solve_xtb(&elements, &positions).is_err());
    }
}
