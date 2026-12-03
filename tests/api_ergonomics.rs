//! Ergonomics contract tests for `CoordsRef`, `Geometry`, `Energy`, `EnergyUnit`,
//! `Length`, and `Gradient` (Stage 3 Phase 3).

use sci_form::{
    compute_hf3c, compute_mmff94_energy, compute_pm3, compute_population, compute_uff_energy,
    compute_xtb, embed, Energy, EnergyUnit, Geometry, Gradient, Length,
};

#[test]
fn flat_and_triple_coords_produce_bit_identical_results() {
    let conf = embed("O", 42);
    assert!(conf.error.is_none());
    let geom = Geometry::from_conformer(&conf).unwrap();

    let uff_flat = compute_uff_energy("O", &conf.coords).unwrap();
    let uff_triples = compute_uff_energy("O", geom.as_triples()).unwrap();
    assert_eq!(uff_flat.to_bits(), uff_triples.to_bits());

    let mmff_flat = compute_mmff94_energy("O", &conf.coords).unwrap();
    let mmff_triples = compute_mmff94_energy("O", geom.as_triples()).unwrap();
    assert_eq!(mmff_flat.to_bits(), mmff_triples.to_bits());

    let pop_flat = compute_population(&geom.elements, &conf.coords).unwrap();
    let pop_triples = compute_population(&geom.elements, geom.as_triples()).unwrap();
    assert_eq!(pop_flat.mulliken_charges, pop_triples.mulliken_charges);

    let xtb_flat = compute_xtb(&geom.elements, &conf.coords).unwrap();
    let xtb_triples = compute_xtb(&geom.elements, geom.as_triples()).unwrap();
    assert_eq!(
        xtb_flat.total_energy.to_bits(),
        xtb_triples.total_energy.to_bits()
    );

    let pm3_flat = compute_pm3(&geom.elements, &conf.coords).unwrap();
    let pm3_triples = compute_pm3(&geom.elements, geom.as_triples()).unwrap();
    assert_eq!(
        pm3_flat.total_energy.to_bits(),
        pm3_triples.total_energy.to_bits()
    );
}

#[test]
fn invalid_coordinates_return_deterministic_errors() {
    assert!(compute_uff_energy("O", &[0.0, 0.0]).is_err());
    assert!(compute_mmff94_energy("O", &[0.0, f64::NAN, 0.0]).is_err());
    assert!(compute_xtb(&[8, 1, 1], &[0.0, 0.0, 0.0, f64::INFINITY, 0.0, 0.0]).is_err());
    assert!(Geometry::from_flat(&[8, 1], &[0.0, 0.0, 0.0]).is_err());
}

#[test]
fn typed_energy_units_and_codata_conversions_are_consistent() {
    let conf = embed("O", 42);
    let geom = Geometry::from_conformer(&conf).unwrap();

    let pm3 = compute_pm3(&geom.elements, geom.as_triples()).unwrap();
    assert!((pm3.energy().as_ev() - pm3.total_energy).abs() < 1e-12);
    assert!((pm3.energy().in_unit(EnergyUnit::Hartree) - pm3.energy().as_hartree()).abs() < 1e-15);

    let xtb = compute_xtb(&geom.elements, geom.as_triples()).unwrap();
    assert!((xtb.energy().as_ev() - xtb.total_energy).abs() < 1e-12);

    let hf = compute_hf3c(&geom.elements, geom.as_triples(), &Default::default()).unwrap();
    assert!((hf.energy().as_hartree() - hf.energy).abs() < 1e-12);

    let e = Energy::from_hartree(-1.0);
    assert!((e.as_ev() - (-27.211386245988)).abs() < 1e-12);
    let l = Length::from_bohr(1.0);
    assert!((l.as_angstrom() - 0.529177210903).abs() < 1e-12);
    let g = Gradient::from_ev_per_angstrom(vec![[1.0, 0.0, 0.0]]);
    assert!(g.as_kcal_mol_per_angstrom()[0][0] > 20.0);
}
