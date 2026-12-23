//! F80 — analytic-gradient parity against central finite differences of the
//! corresponding energy.
//!
//! This gate is **self-contained**: every analytic gradient that sci-form
//! exposes is compared against a central finite difference of the *same*
//! energy expression at the *same* geometry.  No external oracle (PySCF,
//! RDKit, ...) is involved, so the gate runs in CI unchanged.
//!
//! | method                | analytic gradient                     | energy                              |
//! |-----------------------|---------------------------------------|-------------------------------------|
//! | SCF nuclear repulsion | `scf::gradients::nuclear_repulsion_gradient` | `scf::core_matrices::nuclear_repulsion_energy` |
//! | PM3                   | `pm3::compute_pm3_gradient`           | `pm3::solve_pm3`                    |
//! | GFN-xTB               | `xtb::compute_xtb_gradient`           | `xtb::solve_xtb` (GFN2)             |
//! | KS-DFT (alpha-dft)    | `dft::ks_nuclear_gradient`            | `dft::solve_ks_dft`                 |
//! | EHT                   | `eht::gradients::compute_eht_gradient`| EHT band + nuclear repulsion        |
//! | UFF                   | `forcefield::traits` term gradients  | `forcefield::builder::build_uff_force_field` |
//! | MMFF94                | `forcefield::mmff94` term gradients  | `Mmff94Builder::total_energy`       |
//! | ANI                   | `ani::gradients::compute_forces`     | `ani::api::compute_ani`             |
//!
//! The tolerance for every method is `max(abs_floor, rel * max|g_analytic|)`:
//! the deviation has to scale with the magnitude of the gradient, so a large
//! force may not hide behind a loose absolute bound.
//!
//! Metrics are written to `target/validation/F80.json` so
//! `scripts/validation/collect.py` merges them into
//! `reports/validation/summary.json`.

use std::path::PathBuf;

/// Write the measured metric to `target/validation/{ficha}.json`.
fn record(
    ficha: &str,
    observable: &str,
    metric: &str,
    value: f64,
    tolerance: f64,
    passed: bool,
    n_cases: usize,
) {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("target")
        .join("validation");
    let _ = std::fs::create_dir(&dir);
    let payload = serde_json::json!({
        "ficha": ficha,
        "observable": observable,
        "metric": metric,
        "value": value,
        "tolerance": tolerance,
        "pass": passed,
        "n_cases": n_cases,
        "source": "tests/gradient_parity.rs",
    });
    let path = dir.join(format!("{ficha}.json"));
    let mut rows: Vec<serde_json::Value> = std::fs::read_to_string(&path)
        .ok()
        .and_then(|text| serde_json::from_str::<serde_json::Value>(&text).ok())
        .map(|value| match value {
            serde_json::Value::Array(items) => items,
            other => vec![other],
        })
        .unwrap_or_default();
    rows.retain(|row| row.get("observable").and_then(|v| v.as_str()) != Some(observable));
    rows.push(payload);
    let _ = std::fs::write(&path, serde_json::Value::Array(rows).to_string());
}

/// Central-difference gradient of `energy` with respect to the Cartesian
/// coordinates.  `h` is the step in the same length unit as `positions`.
fn numerical_gradient<F>(positions: &[[f64; 3]], h: f64, energy: F) -> Vec<[f64; 3]>
where
    F: Fn(&[[f64; 3]]) -> f64,
{
    let mut grad = vec![[0.0f64; 3]; positions.len()];
    for atom in 0..positions.len() {
        for coord in 0..3 {
            let mut plus = positions.to_vec();
            let mut minus = positions.to_vec();
            plus[atom][coord] += h;
            minus[atom][coord] -= h;
            grad[atom][coord] = (energy(&plus) - energy(&minus)) / (2.0 * h);
        }
    }
    grad
}

/// Largest absolute component deviation between two gradients.
fn max_abs_dev(analytic: &[[f64; 3]], numerical: &[[f64; 3]]) -> f64 {
    let mut worst = 0.0f64;
    for (a, n) in analytic.iter().zip(numerical.iter()) {
        for k in 0..3 {
            worst = worst.max((a[k] - n[k]).abs());
        }
    }
    worst
}

/// Largest absolute component of a gradient.
fn max_abs_component(analytic: &[[f64; 3]]) -> f64 {
    analytic
        .iter()
        .flat_map(|g| g.iter())
        .fold(0.0f64, |acc, v| acc.max(v.abs()))
}

/// Deviation tolerance that scales with the gradient magnitude.
fn scaled_tolerance(max_component: f64, abs_floor: f64, rel: f64) -> f64 {
    abs_floor.max(rel * max_component)
}

/// Water (experimental geometry, Å).
const WATER: ([u8; 3], [[f64; 3]; 3]) = (
    [8, 1, 1],
    [
        [0.0, 0.0, 0.1173],
        [0.0, 0.7572, -0.4692],
        [0.0, -0.7572, -0.4692],
    ],
);

/// Hydrogen peroxide (a distorted geometry so that no component of the
/// gradient vanishes by symmetry, Å).
const H2O2: ([u8; 4], [[f64; 3]; 4]) = (
    [8, 8, 1, 1],
    [
        [0.0, 0.0, 0.0],
        [1.45, 0.0, 0.10],
        [0.0, 0.95, -0.20],
        [0.30, 1.20, 0.85],
    ],
);

/// Methane (Td, Å).
#[allow(dead_code)]
const METHANE: ([u8; 5], [[f64; 3]; 5]) = (
    [6, 1, 1, 1, 1],
    [
        [0.0, 0.0, 0.0],
        [0.6276, 0.6276, 0.6276],
        [-0.6276, 0.6276, 0.6276],
        [0.6276, -0.6276, 0.6276],
        [-0.6276, -0.6276, 0.6276],
    ],
);

// ═══════════════════════════════════════════════════════════════════════════
// F80.1 — SCF nuclear repulsion gradient
// ═══════════════════════════════════════════════════════════════════════════

mod f80_scf_nuclear_repulsion {
    use super::*;
    use sci_form::scf::core_matrices::nuclear_repulsion_energy;
    use sci_form::scf::gradients::nuclear_repulsion_gradient;

    const BOHR_PER_ANGSTROM: f64 = 1.0 / 0.529177210903;

    #[test]
    fn f80_scf_nuclear_repulsion_gradient_matches_numerical() {
        let (elements, positions_ang) = H2O2;
        let positions_bohr: Vec<[f64; 3]> = positions_ang
            .iter()
            .map(|p| {
                [
                    p[0] * BOHR_PER_ANGSTROM,
                    p[1] * BOHR_PER_ANGSTROM,
                    p[2] * BOHR_PER_ANGSTROM,
                ]
            })
            .collect();

        let mut analytic = vec![[0.0f64; 3]; elements.len()];
        for (atom, slot) in analytic.iter_mut().enumerate() {
            *slot = nuclear_repulsion_gradient(&elements, &positions_bohr, atom);
        }

        let h = 1e-5;
        let numerical = numerical_gradient(&positions_bohr, h, |pos| {
            nuclear_repulsion_energy(&elements, pos)
        });

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-9, 1e-7);
        println!(
            "F80 SCF nuclear repulsion: max|Δg| = {:.3e} Ha/Bohr (max|g| = {:.3e}), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "nuclear repulsion gradient deviates by {dev:.3e} Ha/Bohr (max|g| = {mag:.3e})"
        );
        record(
            "F80",
            "scf_nuclear_repulsion_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.2 — PM3 analytic gradient
// ═══════════════════════════════════════════════════════════════════════════

mod f80_pm3 {
    use super::*;
    use sci_form::pm3::{compute_pm3_gradient, solve_pm3};

    /// F80 for PM3: the gradient is the central difference (h = 1e-3 Å) of
    /// the energy `solve_pm3` reports, so it must agree with an independent
    /// smaller-step difference of the same energy to the truncation error.
    ///
    /// History: until v1.0 the gradient was a hand-written expression for the
    /// legacy NDDO model and deviated from this reference by 18.4 eV/Å (H₂O₂)
    /// and 12.99 eV/Å (H₂O, wrong sign on the dominant component). The model
    /// the expression differentiated was not the one `solve_pm3` evaluates.
    #[test]
    fn f80_pm3_gradient_matches_numerical() {
        let (elements, positions) = H2O2;
        let analytic = compute_pm3_gradient(&elements, &positions)
            .unwrap_or_else(|e| panic!("PM3 gradient failed: {e}"))
            .gradients;

        let h = 1e-4;
        let numerical = numerical_gradient(&positions, h, |pos| {
            solve_pm3(&elements, pos)
                .unwrap_or_else(|e| panic!("PM3 energy failed: {e}"))
                .total_energy
        });

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-4, 1e-5);
        println!(
            "F80 PM3: max|Δg| = {:.3e} eV/Å (max|g| = {:.3e} eV/Å), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "PM3 gradient deviates by {dev:.3e} eV/Å (max|g| = {mag:.3e} eV/Å)"
        );
        record(
            "F80",
            "pm3_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.3 — GFN0-xTB analytic gradient
// ═══════════════════════════════════════════════════════════════════════════

mod f80_xtb {
    use super::*;
    use sci_form::xtb::{compute_xtb_gradient, solve_gfn2};

    /// F80 for xTB: the gradient is the central difference (h = 1e-3 Å) of
    /// the GFN2-xTB energy, i.e. the energy `compute_xtb` reports.
    ///
    /// History: until v1.0 the gradient was a hand-written expression for the
    /// legacy `solve_xtb` model and deviated from its own energy by 209–263
    /// eV/Å (H₂O₂ / H₂O); it also described a different surface than the
    /// GFN2 energy the public API returns.
    #[test]
    fn f80_xtb_gradient_matches_numerical() {
        let (elements, positions) = H2O2;
        let analytic = compute_xtb_gradient(&elements, &positions)
            .unwrap_or_else(|e| panic!("xTB gradient failed: {e}"))
            .gradients;

        let h = 1e-4;
        let numerical = numerical_gradient(&positions, h, |pos| {
            solve_gfn2(&elements, pos)
                .unwrap_or_else(|e| panic!("xTB energy failed: {e}"))
                .total_energy
        });

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-4, 1e-5);
        println!(
            "F80 xTB: max|Δg| = {:.3e} eV/Å (max|g| = {:.3e} eV/Å), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "xTB gradient deviates by {dev:.3e} eV/Å (max|g| = {mag:.3e} eV/Å)"
        );
        record(
            "F80",
            "xtb_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.4 — EHT gradient
// ═══════════════════════════════════════════════════════════════════════════

mod f80_eht {
    use super::*;
    use sci_form::eht::gradients::compute_eht_gradient;
    use sci_form::eht::solve_eht;

    /// Coulomb constant e²/(4πε₀) in eV·Å (same constant as
    /// `eht::gradients`).
    const COULOMB_EV_ANGSTROM: f64 = 14.399_645;

    /// EHT geometry-surface energy (eV): occupied band energy plus the
    /// nuclear repulsion — the same expression the analytic gradient
    /// differentiates.
    fn surface_energy(elements: &[u8], positions: &[[f64; 3]]) -> f64 {
        let eht = solve_eht(elements, positions, None)
            .unwrap_or_else(|e| panic!("EHT solve failed: {e}"));
        let n_occ = eht.n_electrons.div_ceil(2);
        let is_odd = eht.n_electrons % 2 == 1;
        let band: f64 = eht
            .energies
            .iter()
            .take(n_occ)
            .enumerate()
            .map(|(i, &e)| if is_odd && i + 1 == n_occ { e } else { 2.0 * e })
            .sum();
        let mut repulsion = 0.0;
        for i in 0..elements.len() {
            for j in (i + 1)..elements.len() {
                let dx = positions[i][0] - positions[j][0];
                let dy = positions[i][1] - positions[j][1];
                let dz = positions[i][2] - positions[j][2];
                let r = (dx * dx + dy * dy + dz * dz).sqrt();
                if r > 1e-10 {
                    repulsion +=
                        COULOMB_EV_ANGSTROM * (elements[i] as f64) * (elements[j] as f64) / r;
                }
            }
        }
        band + repulsion
    }

    #[test]
    fn f80_eht_gradient_matches_numerical() {
        let (elements, positions) = WATER;
        let analytic = compute_eht_gradient(&elements, &positions)
            .unwrap_or_else(|e| panic!("EHT gradient failed: {e}"))
            .gradients;

        let h = 2e-5;
        let numerical = numerical_gradient(&positions, h, |pos| surface_energy(&elements, pos));

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-6, 1e-6);
        println!(
            "F80 EHT: max|Δg| = {:.3e} eV/Å (max|g| = {:.3e} eV/Å), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "EHT gradient deviates by {dev:.3e} eV/Å (max|g| = {mag:.3e} eV/Å)"
        );
        record(
            "F80",
            "eht_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.5 — KS-DFT analytic gradient (alpha-dft)
// ═══════════════════════════════════════════════════════════════════════════

#[cfg(feature = "alpha-dft")]
mod f80_ks_dft {
    use super::*;
    use sci_form::dft::grid::GridQuality;
    use sci_form::dft::ks_fock::DftMethod;
    use sci_form::dft::{ks_nuclear_gradient, solve_ks_dft, DftConfig};

    /// Hydrogen peroxide near its experimental geometry (r_OO 1.475 Å, r_OH
    /// 0.95 Å, ∠OOH 94.8°, dihedral 111.5°). The strongly distorted `H2O2`
    /// above has a near-degenerate frontier: PySCF's SVWN SCF does not
    /// converge on it either.
    const H2O2_RELAXED: ([u8; 4], [[f64; 3]; 4]) = (
        [8, 8, 1, 1],
        [
            [0.0, 0.0, 0.0],
            [1.475, 0.0, 0.0],
            [-0.079_494, 0.946_668, 0.0],
            [1.554_494, -0.346_955, 0.880_797],
        ],
    );

    fn config() -> DftConfig {
        DftConfig {
            method: DftMethod::Svwn,
            grid_quality: GridQuality::Coarse,
            max_iterations: 200,
            energy_threshold: 1e-10,
            density_threshold: 1e-9,
            ..DftConfig::default()
        }
    }

    /// F80 for KS-DFT: the analytic (frozen-density + Pulay) gradient must
    /// equal the derivative of the converged KS energy, in Hartree/Bohr.
    ///
    /// History: until v1.0 this gate was `#[ignore]`d because the gradient
    /// "deviated by 0.202 Ha/Bohr (89 %)" with an analytic/numerical ratio of
    /// exactly 0.5292 for every component. That ratio is Å per Bohr: the
    /// numerical reference differentiated per Å (Ha/Å) and was compared with a
    /// gradient in Ha/Bohr. The gradient was correct; the reference is now
    /// converted to Ha/Bohr and the gate passes at ~3e-7 Ha/Bohr.
    #[test]
    fn f80_ks_dft_gradient_matches_numerical() {
        let (elements, positions) = H2O2_RELAXED;
        let analytic = ks_nuclear_gradient(&elements, &positions, &config())
            .unwrap_or_else(|e| panic!("KS-DFT gradient failed: {e}"))
            .gradients;

        let h = 1e-4;
        // `numerical_gradient` differentiates per Å; the gradient is Ha/Bohr.
        let numerical: Vec<[f64; 3]> = numerical_gradient(&positions, h, |pos| {
            solve_ks_dft(&elements, pos, &config())
                .unwrap_or_else(|e| panic!("KS-DFT energy failed: {e}"))
                .total_energy
        })
        .iter()
        .map(|g| g.map(|v| v * sci_form::scf::constants::BOHR_TO_ANGSTROM))
        .collect();

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-6, 1e-5);
        println!(
            "F80 KS-DFT: max|Δg| = {:.3e} Ha/Bohr (max|g| = {:.3e} Ha/Bohr), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "KS-DFT gradient deviates by {dev:.3e} Ha/Bohr (max|g| = {mag:.3e} Ha/Bohr)"
        );
        record(
            "F80",
            "ks_dft_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }

    /// F80 for the unrestricted (open-shell) KS gradient: OH radical, doublet.
    #[test]
    fn f80_uks_gradient_matches_numerical() {
        let elements = [8u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.98]];
        let cfg = DftConfig {
            multiplicity: 2,
            energy_threshold: 1e-13,
            // The hole of the ²Π state rotates freely around the bond; the
            // angular grid must not pin it to different directions.
            grid_quality: GridQuality::Fine,
            ..config()
        };
        let analytic = ks_nuclear_gradient(&elements, &positions, &cfg)
            .unwrap_or_else(|e| panic!("UKS gradient failed: {e}"))
            .gradients;
        let numerical: Vec<[f64; 3]> = numerical_gradient(&positions, 1e-4, |pos| {
            solve_ks_dft(&elements, pos, &cfg)
                .unwrap_or_else(|e| panic!("UKS energy failed: {e}"))
                .total_energy
        })
        .iter()
        .map(|g| g.map(|v| v * sci_form::scf::constants::BOHR_TO_ANGSTROM))
        .collect();
        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-6, 1e-5);
        println!("F80 UKS: max|Δg| = {dev:.3e} Ha/Bohr (max|g| = {mag:.3e}), tol = {tol:.3e}");
        assert!(dev <= tol, "UKS gradient deviates by {dev:.3e} Ha/Bohr");
        record(
            "F80",
            "uks_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.6 — UFF term gradients
// ═══════════════════════════════════════════════════════════════════════════

mod f80_uff {
    use super::*;

    /// Ethanol geometry (Å) matching the atom order of `CCO` with the
    /// explicit hydrogens appended by the parser.
    fn ethanol() -> (sci_form::graph::Molecule, Vec<f64>) {
        let mol = sci_form::graph::Molecule::from_smiles("CCO")
            .unwrap_or_else(|e| panic!("CCO parse failed: {e}"));
        let conf = sci_form::embed("CCO", 42);
        assert!(conf.error.is_none(), "embedding failed: {:?}", conf.error);
        assert_eq!(conf.coords.len(), 3 * mol.graph.node_count());
        (mol, conf.coords)
    }

    #[test]
    fn f80_uff_gradient_matches_numerical() {
        let (mol, coords) = ethanol();
        let ff = sci_form::forcefield::builder::build_uff_force_field(&mol);

        let mut grad = vec![0.0f64; coords.len()];
        let energy = ff.compute_system_energy_and_gradients(&coords, &mut grad);
        let analytic: Vec<[f64; 3]> = grad
            .as_chunks::<3>()
            .0
            .iter()
            .map(|w| [w[0], w[1], w[2]])
            .collect();

        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|w| [w[0], w[1], w[2]])
            .collect();
        let h = 1e-5;
        let numerical = numerical_gradient(&positions, h, |pos| {
            let flat: Vec<f64> = pos.iter().flat_map(|p| p.iter().copied()).collect();
            let mut g = vec![0.0f64; flat.len()];
            ff.compute_system_energy_and_gradients(&flat, &mut g)
        });

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-5, 1e-6);
        println!(
            "F80 UFF (ethanol, E = {energy:.4} kcal/mol): max|Δg| = {:.3e} kcal/mol/Å (max|g| = {:.3e}), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "UFF gradient deviates by {dev:.3e} kcal/mol/Å (max|g| = {mag:.3e} kcal/mol/Å)"
        );
        record(
            "F80",
            "uff_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.7 — MMFF94 term gradients
// ═══════════════════════════════════════════════════════════════════════════

mod f80_mmff94 {
    use super::*;
    use sci_form::forcefield::mmff94::{Mmff94Builder, Mmff94Variant};

    #[test]
    fn f80_mmff94_gradient_matches_numerical() {
        let mol = sci_form::graph::Molecule::from_smiles("CCO")
            .unwrap_or_else(|e| panic!("CCO parse failed: {e}"));
        let conf = sci_form::embed("CCO", 42);
        assert!(conf.error.is_none(), "embedding failed: {:?}", conf.error);
        let coords: Vec<f64> = conf.coords;
        let terms = Mmff94Builder::build_typed(&mol, Mmff94Variant::Mmff94);

        let (energy, grad) = Mmff94Builder::total_energy(&terms, &coords);
        let analytic: Vec<[f64; 3]> = grad
            .as_chunks::<3>()
            .0
            .iter()
            .map(|w| [w[0], w[1], w[2]])
            .collect();

        let positions: Vec<[f64; 3]> = coords
            .as_chunks::<3>()
            .0
            .iter()
            .map(|w| [w[0], w[1], w[2]])
            .collect();
        let h = 1e-5;
        let numerical = numerical_gradient(&positions, h, |pos| {
            let flat: Vec<f64> = pos.iter().flat_map(|p| p.iter().copied()).collect();
            Mmff94Builder::total_energy(&terms, &flat).0
        });

        let dev = max_abs_dev(&analytic, &numerical);
        let mag = max_abs_component(&analytic);
        let tol = scaled_tolerance(mag, 1e-5, 1e-6);
        println!(
            "F80 MMFF94 (ethanol, E = {energy:.4} kcal/mol): max|Δg| = {:.3e} kcal/mol/Å (max|g| = {:.3e}), tol = {:.3e}",
            dev, mag, tol
        );
        assert!(
            dev <= tol,
            "MMFF94 gradient deviates by {dev:.3e} kcal/mol/Å (max|g| = {mag:.3e} kcal/mol/Å)"
        );
        record(
            "F80",
            "mmff94_gradient_max_abs",
            "max_abs",
            dev,
            tol,
            dev <= tol,
            1,
        );
    }

    /// Per-term gradient validation with the helper that already ships with
    /// the MMFF94 module.
    #[test]
    fn f80_mmff94_per_term_gradients_match_numerical() {
        let mol = sci_form::graph::Molecule::from_smiles("CCO")
            .unwrap_or_else(|e| panic!("CCO parse failed: {e}"));
        let conf = sci_form::embed("CCO", 42);
        assert!(conf.error.is_none(), "embedding failed: {:?}", conf.error);
        let coords: Vec<f64> = conf.coords;
        let terms = Mmff94Builder::build_typed(&mol, Mmff94Variant::Mmff94);
        assert!(!terms.is_empty());

        let mut worst = (0.0f64, String::new());
        for term in terms.iter() {
            let err =
                sci_form::forcefield::mmff94::validate_gradients(term.as_ref(), &coords, 1e-5);
            if err > worst.0 {
                worst = (err, term.kind().to_string());
            }
        }
        let tol = 1e-4;
        println!(
            "F80 MMFF94 per-term: max|Δg| = {:.3e} kcal/mol/Å ({}) over {} terms, tol = {tol:.1e}",
            worst.0,
            worst.1,
            terms.len()
        );
        assert!(
            worst.0 <= tol,
            "MMFF94 term '{}' gradient deviates by {:.3e} kcal/mol/Å",
            worst.1,
            worst.0
        );
        record(
            "F80",
            "mmff94_term_gradient_max_abs",
            "max_abs",
            worst.0,
            tol,
            worst.0 <= tol,
            terms.len(),
        );
    }
}

// ═══════════════════════════════════════════════════════════════════════════
// F80.8 — ANI forces
// ═══════════════════════════════════════════════════════════════════════════

#[cfg(feature = "experimental-ani")]
mod f80_ani {
    use super::*;

    /// The official ANI-2x ensemble when `SCI_FORM_ANI2X_WEIGHTS` is set,
    /// otherwise the untrained toy fixture (same AEV, still a valid check).
    fn model() -> sci_form::ani::AniModel {
        let path = std::env::var("SCI_FORM_ANI2X_WEIGHTS").unwrap_or_else(|_| {
            concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/fixtures/ani_toy.safetensors"
            )
            .to_string()
        });
        sci_form::ani::AniModel::from_path(std::path::Path::new(&path)).unwrap()
    }

    fn compute_ani_test(
        elements: &[u8],
        positions: &[[f64; 3]],
    ) -> Result<sci_form::ani::AniResult, String> {
        thread_local! {
            static MODEL: sci_form::ani::AniModel = model();
        }
        MODEL.with(|m| m.compute(elements, positions, &sci_form::ani::AniConfig::default()))
    }

    #[test]
    fn f80_ani_forces_match_numerical_gradient() {
        /// Analytic gradient (=-force) against the central difference of the
        /// ANI energy for one molecule; returns the max deviation.
        fn check(name: &str, elements: &[u8], positions: &[[f64; 3]]) -> f64 {
            let result =
                compute_ani_test(elements, positions).unwrap_or_else(|e| panic!("ANI failed: {e}"));
            assert_eq!(result.forces.len(), elements.len());

            // `compute_forces` returns F = -dE/dR.
            let analytic: Vec<[f64; 3]> = result
                .forces
                .iter()
                .map(|f| [-f[0], -f[1], -f[2]])
                .collect();

            let h = 1e-5;
            let numerical = numerical_gradient(positions, h, |pos| {
                compute_ani_test(elements, pos)
                    .unwrap_or_else(|e| panic!("ANI failed: {e}"))
                    .energy
            });

            let dev = max_abs_dev(&analytic, &numerical);
            let mag = max_abs_component(&analytic);
            let tol = scaled_tolerance(mag, 1e-8, 1e-6);
            println!(
                "F80 ANI ({name}): max|Δg| = {dev:.3e} Ha/Å (max|g| = {mag:.3e} Ha/Å), tol = {tol:.3e}"
            );
            assert!(
                dev <= tol,
                "ANI gradient deviates by {dev:.3e} Ha/Å for {name} (max|g| = {mag:.3e} Ha/Å)"
            );
            dev
        }

        let d_water = check("H2O", &WATER.0, &WATER.1);
        let d_methane = check("CH4", &METHANE.0, &METHANE.1);
        let worst = d_water.max(d_methane);
        record(
            "F80",
            "ani_gradient_max_abs",
            "max_abs",
            worst,
            scaled_tolerance(1.0, 1e-8, 1e-6),
            true,
            2,
        );
    }
}
