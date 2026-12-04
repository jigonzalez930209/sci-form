//! Facade re-export parity for the v3.0 workspace.
//!
//! The public paths that existed before the split must remain usable from the
//! umbrella crate, and must be *type-identical* to the sub-crate items rather
//! than copies.

#[test]
fn facade_reexports_the_same_types_as_subcrates() {
    let mol: sci_form::graph::Molecule =
        sci_form_core::graph::Molecule::from_smiles("CCO").unwrap();
    assert_eq!(mol.graph.node_count(), 9);

    let coords: sci_form::geometry::CoordsRef<'_> =
        sci_form_core::geometry::CoordsRef::Flat(&[0.0; 3]);
    assert_eq!(coords.n_atoms().unwrap(), 1);

    let structure = sci_form::io::Structure::from_flat(
        &[8, 1, 1],
        &[[0.0; 3], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]],
    )
    .unwrap();
    let text = sci_form::io::write_sdf(&[structure]).unwrap();
    assert_eq!(sci_form::io::read_sdf(&text).unwrap().len(), 1);

    let ion: sci_form::units::Energy = sci_form_core::units::Energy::from_ev(1.0);
    assert!((ion.as_ev() - 1.0).abs() < 1e-12);
}

#[test]
fn facade_wrappers_agree_with_subcrate_entry_points() {
    let umbrella = sci_form::embed("CCO", 42);
    let direct = sci_form_conformer::embed("CCO", 42);
    assert_eq!(umbrella.coords, direct.coords);
    assert_eq!(umbrella.elements, direct.elements);

    let elements = [8u8, 1, 1];
    let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    let umbrella_xtb = sci_form::compute_xtb(&elements, &positions).unwrap();
    let direct_xtb = sci_form_qm::compute_xtb(&elements, &positions).unwrap();
    assert_eq!(umbrella_xtb.total_energy, direct_xtb.total_energy);
    assert_eq!(umbrella_xtb.orbital_energies, direct_xtb.orbital_energies);

    let umbrella_uff = sci_form::compute_uff_energy("CCO", &umbrella.coords).unwrap();
    let direct_uff = sci_form_ff::compute_uff_energy_flat("CCO", &umbrella.coords).unwrap();
    assert_eq!(umbrella_uff, direct_uff);
}
