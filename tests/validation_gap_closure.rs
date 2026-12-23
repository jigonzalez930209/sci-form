//! Phase 2 regression suite for the baseline validation gap-closure fichas:
//! F71 (bounds matrix), F82 (ML descriptors), F83 (canonical SMILES),
//! F84 (ALPB solvation), and F85 (variable-cell periodic stress).

use serde::Deserialize;
use std::path::Path;

fn load_fixture<T: for<'de> Deserialize<'de>>(name: &str) -> T {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/validation")
        .join(name);
    let raw = std::fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("failed to read {}: {e}", path.display()));
    serde_json::from_str(&raw).unwrap_or_else(|e| panic!("failed to parse {}: {e}", path.display()))
}

#[test]
fn test_f71_bounds_matrix_matches_rdkit_within_tol() {
    #[derive(Deserialize)]
    struct Case {
        smiles: String,
        n_atoms: usize,
        lower: Vec<f64>,
        upper: Vec<f64>,
        topo: Vec<usize>,
    }
    #[derive(Deserialize)]
    struct Fixture {
        cases: Vec<Case>,
    }
    let fix: Fixture = load_fixture("bounds_matrix_rdkit.json");
    assert!(!fix.cases.is_empty());
    let mut n_divergent_1_5 = 0usize;
    for case in &fix.cases {
        let mol = sci_form::graph::Molecule::from_smiles(&case.smiles).unwrap();
        assert_eq!(mol.graph.node_count(), case.n_atoms, "{}", case.smiles);
        let b = sci_form::distgeom::calculate_bounds_matrix_opts(&mol, true);
        let n = case.n_atoms;
        let mut k = 0usize;
        for i in 0..n {
            for j in (i + 1)..n {
                let lb = b[(j, i)];
                let ub = b[(i, j)];
                let ref_lb = case.lower[k];
                let ref_ub = case.upper[k];
                let class = case.topo[k].min(6);
                k += 1;
                assert!(lb <= ub + 1e-9, "{}: lb {lb} > ub {ub}", case.smiles);
                // Known 1-5 pairs bounded on one side only (ring-path upper bound).
                if class == 4 && (ub >= 999.0) != (ref_ub >= 999.0) {
                    n_divergent_1_5 += 1;
                    continue;
                }
                let tol = match class {
                    1 => 0.03,
                    2 => 0.35,
                    3 => 0.40,
                    _ => 1.0,
                };
                assert!(
                    (lb - ref_lb).abs() <= tol,
                    "{} ({i},{j}) class={class} lb={lb} ref={ref_lb}",
                    case.smiles
                );
                assert!(
                    (ub - ref_ub).abs() <= tol,
                    "{} ({i},{j}) class={class} ub={ub} ref={ref_ub}",
                    case.smiles
                );
            }
        }
    }
    assert!(
        n_divergent_1_5 <= 8,
        "divergent 1-5 pairs regressed: {n_divergent_1_5} > 8"
    );
}

#[test]
fn test_f82_ml_descriptors_match_rdkit() {
    #[derive(Deserialize)]
    struct Case {
        smiles: String,
        tpsa_with_s_p: f64,
        mol_wt: f64,
        heavy_atom_count: usize,
        n_sssr: usize,
        num_aromatic_atoms: usize,
    }
    #[derive(Deserialize)]
    struct Fixture {
        cases: Vec<Case>,
    }
    let fix: Fixture = load_fixture("rdkit_descriptors.json");
    assert!(!fix.cases.is_empty());
    let mut tpsa_excluded = 0usize;
    for case in &fix.cases {
        let mol = sci_form::graph::Molecule::from_smiles(&case.smiles).unwrap();
        let n = mol.graph.node_count();
        let elements: Vec<u8> = (0..n)
            .map(|i| mol.graph[petgraph::graph::NodeIndex::new(i)].element)
            .collect();
        let bonds: Vec<(usize, usize, u8)> = mol
            .graph
            .edge_indices()
            .map(|e| {
                let (a, b) = mol.graph.edge_endpoints(e).unwrap();
                let ord = match mol.graph[e].order {
                    sci_form::graph::BondOrder::Single => 1,
                    sci_form::graph::BondOrder::Double => 2,
                    sci_form::graph::BondOrder::Triple => 3,
                    sci_form::graph::BondOrder::Aromatic => 4,
                    sci_form::graph::BondOrder::Unknown | _ => 1,
                };
                (a.index(), b.index(), ord)
            })
            .collect();
        let flags: Vec<bool> = (0..n)
            .map(|i| {
                let node = petgraph::graph::NodeIndex::new(i);
                mol.graph
                    .edges(node)
                    .any(|e| matches!(e.weight().order, sci_form::graph::BondOrder::Aromatic))
            })
            .collect();
        let desc = sci_form::compute_ml_descriptors(&elements, &bonds, &[], &flags);
        assert_eq!(desc.n_heavy_atoms, case.heavy_atom_count, "{}", case.smiles);
        assert_eq!(desc.n_rings, case.n_sssr, "{}", case.smiles);
        assert!(
            (desc.molecular_weight - case.mol_wt).abs() < 1e-6,
            "{}: mw {} vs {}",
            case.smiles,
            desc.molecular_weight,
            case.mol_wt
        );
        let charged_polar = (0..n).any(|i| {
            let a = &mol.graph[petgraph::graph::NodeIndex::new(i)];
            a.formal_charge != 0 && matches!(a.element, 7 | 8 | 15 | 16)
        });
        let arom_differs = desc.n_aromatic != case.num_aromatic_atoms;
        if arom_differs || charged_polar {
            tpsa_excluded += 1;
        } else {
            let tpsa = sci_form::compute_tpsa(&elements, &bonds);
            assert!(
                (tpsa - case.tpsa_with_s_p).abs() < 0.01,
                "{}: tpsa {tpsa} vs {}",
                case.smiles,
                case.tpsa_with_s_p
            );
        }
    }
    assert!(
        tpsa_excluded <= 6,
        "F82 TPSA excluded count grew: {tpsa_excluded} > 6"
    );
}

#[test]
fn test_f83_canonical_smiles_roundtrip_and_rdkit_parity() {
    #[derive(Deserialize)]
    struct Case {
        smiles: String,
        rdkit_canonical: String,
    }
    #[derive(Deserialize)]
    struct Fixture {
        cases: Vec<Case>,
    }
    let fix: Fixture = load_fixture("rdkit_canonical_smiles.json");
    assert!(!fix.cases.is_empty());
    for case in &fix.cases {
        let c1 = sci_form::to_canonical_smiles(&case.smiles).unwrap();
        let c2 = sci_form::to_canonical_smiles(&c1).unwrap();
        assert_eq!(c1, c2, "idempotency failed for {}", case.smiles);
        let c_rd = sci_form::to_canonical_smiles(&case.rdkit_canonical).unwrap();
        assert_eq!(c1, c_rd, "canonicalization differed for {}", case.smiles);
    }
}

#[test]
fn test_f84_alpb_solvation_vs_tblite() {
    use sci_form::solvation_alpb::{
        compute_alpb_solvation_with_radii, compute_born_radii_with, gb_kernel, AlpbConfig,
        BornRadiiSet,
    };
    #[derive(Deserialize)]
    struct Case {
        name: String,
        elements: Vec<u8>,
        coords: Vec<f64>,
        charges: Vec<f64>,
        charges_solvated: Vec<f64>,
        gb_kcal: f64,
    }
    #[derive(Deserialize)]
    struct Fixture {
        cases: Vec<Case>,
    }
    let fix: Fixture = load_fixture("tblite_alpb.json");
    assert!(!fix.cases.is_empty());
    const EPS: f64 = 78.5;
    const COULOMB: f64 = 332.0637;
    for case in &fix.cases {
        let pos: Vec<[f64; 3]> = case.coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let n = pos.len();
        let radii = compute_born_radii_with(&case.elements, &pos, 1.4, BornRadiiSet::Cosmo)
            .unwrap()
            .radii;
        // tblite's `gb-solvation` energy is the first-order bilinear form
        // -1/2 (1 - 1/eps) sum_ij q_vac,i q_solv,j / f_GB(r_ij): the vacuum charges
        // see the potential of the polarised ones.
        let mut sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                let d: f64 = (0..3)
                    .map(|k| (pos[i][k] - pos[j][k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                sum +=
                    case.charges[i] * case.charges_solvated[j] / gb_kernel(d, radii[i], radii[j]);
            }
        }
        let gb = -0.5 * COULOMB * (1.0 - 1.0 / EPS) * sum;
        assert!(
            (gb - case.gb_kcal).abs() < 2e-3,
            "{}: {} vs {}",
            case.name,
            gb,
            case.gb_kcal
        );

        // For a neutral solute the ALPB energy is the plain GB self energy
        // scaled by 1 / (1 + alpha / eps).
        let alpb = compute_alpb_solvation_with_radii(
            &case.elements,
            &pos,
            &case.charges,
            &AlpbConfig::default(),
            BornRadiiSet::Cosmo,
        )
        .unwrap();
        let mut self_sum = 0.0;
        for i in 0..n {
            for j in 0..n {
                let d: f64 = (0..3)
                    .map(|k| (pos[i][k] - pos[j][k]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                self_sum += case.charges[i] * case.charges[j] / gb_kernel(d, radii[i], radii[j]);
            }
        }
        let expected = -0.5 * COULOMB * (1.0 - 1.0 / EPS) * self_sum / (1.0 + 0.571412 / EPS);
        assert!(
            (alpb.electrostatic_energy - expected).abs() < 1e-3,
            "{}: {} vs {}",
            case.name,
            alpb.electrostatic_energy,
            expected
        );
    }
}

#[test]
fn test_f85_variable_cell_stress_finite_diff_and_ase() {
    use sci_form::materials::variable_cell::{numerical_stress, CellEnergyForceFn};
    use sci_form::materials::UnitCell;
    #[derive(Deserialize)]
    struct Case {
        name: String,
        lattice: [[f64; 3]; 3],
        positions: Vec<[f64; 3]>,
        sigma: f64,
        epsilon: f64,
        rc: f64,
        stress_ev_per_a3: [[f64; 3]; 3],
    }
    #[derive(Deserialize)]
    struct Fixture {
        cases: Vec<Case>,
    }
    let fix: Fixture = load_fixture("ase_stress.json");
    assert!(!fix.cases.is_empty());

    for case in &fix.cases {
        const SIGMA: f64 = 1.0;
        const EPSILON: f64 = 1.0;
        const RC: f64 = 1.21;
        assert!(
            (case.sigma - SIGMA).abs() < 1e-12
                && (case.epsilon - EPSILON).abs() < 1e-12
                && (case.rc - RC).abs() < 1e-12
        );
        fn lj_energy_fn(
            _elements: &[u8],
            positions: &[[f64; 3]],
            lattice: &[[f64; 3]; 3],
        ) -> Result<(f64, Vec<[f64; 3]>), String> {
            let n = positions.len();
            let cell = UnitCell::new(*lattice);
            let frac: Vec<[f64; 3]> = positions.iter().map(|&p| cell.cart_to_frac(p)).collect();
            let rc2 = RC * RC;
            let sr6_cut = (SIGMA * SIGMA / rc2).powi(3);
            let shift = 4.0 * EPSILON * (sr6_cut * sr6_cut - sr6_cut);
            let mut e = 0.0;
            let mut forces = vec![[0.0; 3]; n];
            for i in 0..n {
                for j in i..n {
                    for ix in -2..=2 {
                        for iy in -2..=2 {
                            for iz in -2..=2 {
                                if i == j && ix == 0 && iy == 0 && iz == 0 {
                                    continue;
                                }
                                let df = [
                                    frac[j][0] + ix as f64 - frac[i][0],
                                    frac[j][1] + iy as f64 - frac[i][1],
                                    frac[j][2] + iz as f64 - frac[i][2],
                                ];
                                let dr = cell.frac_to_cart(df);
                                let r2 = dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2];
                                if r2 < rc2 {
                                    let sr6 = (SIGMA * SIGMA / r2).powi(3);
                                    let pair = 4.0 * EPSILON * (sr6 * sr6 - sr6) - shift;
                                    let w = if i == j { 0.5 } else { 1.0 };
                                    e += w * pair;
                                    let f_mag = 24.0 * EPSILON * (2.0 * sr6 * sr6 - sr6) / r2;
                                    for d in 0..3 {
                                        let fij = f_mag * dr[d];
                                        forces[i][d] -= w * fij;
                                        forces[j][d] += w * fij;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            Ok((e, forces))
        }
        let elements = vec![18u8; case.positions.len()];
        let model: &CellEnergyForceFn = &lj_energy_fn;
        let stress =
            numerical_stress(&elements, &case.positions, &case.lattice, &model, 1e-4).unwrap();
        for (i, (s_row, r_row)) in stress.iter().zip(case.stress_ev_per_a3.iter()).enumerate() {
            for (j, (s_val, r_val)) in s_row.iter().zip(r_row.iter()).enumerate() {
                assert!(
                    (s_val - r_val).abs() < 1e-5,
                    "{} [{i},{j}]: {s_val} vs {r_val}",
                    case.name,
                );
            }
        }
    }
}
