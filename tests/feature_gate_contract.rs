//! Feature-gate contract tests verifying the Stage 3 Phase 1 stability boundary.
//!
//! - Default build (`!experimental-ani`): stable core APIs work without ANI.
//! - Opt-in build (`experimental-ani`): `sci_form::ani` and `sci_form::compute_ani`
//!   are exposed and functional.

#[test]
fn stable_core_apis_work_in_all_feature_configurations() {
    let conf = sci_form::embed("O", 42);
    assert!(conf.error.is_none(), "{:?}", conf.error);
    let pos: Vec<[f64; 3]> = conf.coords.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();

    let pm3 = sci_form::compute_pm3(&conf.elements, &pos).unwrap();
    assert!(pm3.converged);
    assert_eq!(pm3.energy_unit, "eV");

    let xtb = sci_form::compute_xtb(&conf.elements, &pos).unwrap();
    assert!(xtb.converged);
    assert_eq!(xtb.energy_unit, "eV");

    let uff = sci_form::compute_uff_energy("O", &conf.coords).unwrap();
    assert!(uff.is_finite());
}

#[cfg(feature = "experimental-ani")]
#[test]
fn experimental_ani_is_available_when_opted_in() {
    let model = sci_form::ani::AniModel::from_path(std::path::Path::new(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/ani_toy.safetensors"
    )))
    .unwrap();
    assert_eq!(model.aev().aev_len(model.species().len()), 1008);
    let water = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
    let res = sci_form::compute_ani(&[8, 1, 1], &water, &model).unwrap();
    assert!(res.energy.is_finite());
    assert_eq!(res.forces.len(), 3);
}
