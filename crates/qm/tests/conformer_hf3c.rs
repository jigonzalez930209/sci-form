//! Cross-layer check kept in the QM crate so `sci-form-conformer` does not
//! need a dev-dependency on `sci-form-qm` (which would create a publish-time
//! dependency cycle between the two crates).

#[test]
fn allene_embedding_supports_a_physical_hf3c_homo() {
    let result = sci_form_conformer::embed("C=C=C", 42);
    assert!(result.error.is_none(), "{:?}", result.error);
    let pos: Vec<[f64; 3]> = result
        .coords
        .chunks(3)
        .map(|c| [c[0], c[1], c[2]])
        .collect();
    let hf = sci_form_qm::compute_hf3c(
        &result.elements,
        &pos,
        &sci_form_qm::hf::HfConfig {
            n_cis_states: 0,
            ..Default::default()
        },
    )
    .unwrap();
    let homo_ev = hf.homo_energy * 27.211386;
    assert!(
        (-10.5..=-7.5).contains(&homo_ev),
        "allene HF-3c HOMO = {homo_ev} eV (expected ~ -8.6 eV)"
    );
}
