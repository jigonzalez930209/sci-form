//! Code written for 3.4.0 must compile and run with every later 3.x.
#![allow(deprecated)]

use sci_form::cpm::{compute_cpm_charges_checked, compute_cpm_surface_checked, CpmConfig};
use sci_form::forcefield::reaxff::{
    analytic::compute_reaxff_gradient_analytic,
    bond_order::{compute_bond_orders, compute_bond_orders_pairs, BondOrder},
    eem::{default_eem_params, solve_eem, solve_eem_with_inverse, EemSolution},
    energy::{compute_bonded_energy, compute_pi_bond_energy, compute_torsion_energy},
    gradients::{compute_reaxff_gradient, compute_reaxff_gradient_numerical},
    nonbonded::{compute_nonbonded_energy, compute_nonbonded_energy_excluding},
    params::{ReaxffAtomParams, ReaxffPairParams, ReaxffParams},
    ReaxffEnergy,
};

const WATER: [f64; 9] = [0.0, 0.0, 0.0, 0.9572, 0.0, 0.0, -0.239987, 0.927297, 0.0];
const METHYLAMINE_CORE: [f64; 9] = [0.0, 0.0, 0.0, 1.47, 0.0, 0.0, 1.8, 0.95, 0.0];

#[test]
fn the_reaxff_functions_of_3_4_keep_their_signatures() {
    let mut table = ReaxffParams::default_chon();
    table.p_ovun1 = 50.0;
    assert_eq!(table.element_index(7), Some(2));
    let pair: Option<&ReaxffPairParams> = table.pair_params(8, 1);
    assert_eq!(pair.unwrap().r_sigma, 0.9013);

    for (elements, x) in [([8u8, 1, 1], WATER), ([6, 7, 1], METHYLAMINE_CORE)] {
        let params = table.for_elements(&elements).unwrap();
        let atoms: Vec<ReaxffAtomParams> = params.atom_params.clone();
        let raw: Vec<Vec<BondOrder>> = compute_bond_orders(&x, &atoms, params.cutoff);
        assert!(raw[0][1].total > 0.1);
        let orders = compute_bond_orders_pairs(&x, &atoms, &params, params.cutoff);
        let sigma: Vec<Vec<f64>> = orders
            .iter()
            .map(|row| row.iter().map(|bond| bond.sigma).collect())
            .collect();

        let eem: Vec<_> = elements.iter().map(|&z| default_eem_params(z)).collect();
        let solution: EemSolution = solve_eem_with_inverse(&x, &eem, 0.0).unwrap();
        for (a, b) in solution
            .charges
            .iter()
            .zip(solve_eem(&x, &eem, 0.0).unwrap())
        {
            assert!((a - b).abs() < 1e-12);
        }

        let bonded: ReaxffEnergy = compute_bonded_energy(&x, &orders, &params);
        assert!(bonded.bond_energy < 0.0);
        assert!(compute_torsion_energy(&x, &orders).is_finite());
        assert!(compute_pi_bond_energy(&orders, &params).is_finite());
        let (vdw, coulomb) = compute_nonbonded_energy_excluding(
            &x,
            &solution.charges,
            &elements,
            params.cutoff,
            &sigma,
            0.3,
        );
        assert!(
            compute_nonbonded_energy(&x, &solution.charges, &elements, 10.0)
                .0
                .is_finite()
        );

        let (energy, gradient) = compute_reaxff_gradient(&x, &elements, &table).unwrap();
        assert!((energy - (bonded.total + vdw + coulomb)).abs() < 1e-9);
        let (_, analytic) = compute_reaxff_gradient_analytic(&x, &elements, &table).unwrap();
        assert_eq!(gradient, analytic);
        let (_, numerical) = compute_reaxff_gradient_numerical(&x, &elements, &table).unwrap();
        for (a, b) in gradient.iter().zip(&numerical) {
            assert!((a - b).abs() < 1e-4, "{a} {b}");
        }
    }
}

#[test]
fn the_potentials_of_3_4_are_accepted() {
    let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    let config = CpmConfig {
        mu_ev: -4.44,
        dielectric: 78.5,
        max_iter: 100,
        charge_tol: 1e-6,
        mu_per_atom: None,
    };
    let old = compute_cpm_charges_checked(&[8, 1, 1], &positions, &config).unwrap();
    let new = compute_cpm_charges_checked(&[8, 1, 1], &positions, &CpmConfig::default()).unwrap();
    assert_eq!(old.charges, new.charges);
    let scan = compute_cpm_surface_checked(&[8, 1, 1], &positions, -5.5, -3.5, 10, 78.5).unwrap();
    assert_eq!(scan.mu_values.len(), 10);
    assert!(scan.capacitance.iter().all(|&c| c > 0.0));
}
