//! ANI-2x parity with TorchANI 2.16 (`tests/fixtures/ani2x_parity.json`).
//!
//! Needs the converted weights: `SCI_FORM_ANI2X_WEIGHTS` (ensemble) and
//! `SCI_FORM_ANI2X_MEMBER0` (member 0); `scripts/release-check.sh` sets them.
//! Without them the tests print a skip note and pass.

use sci_form::ani::engine::AniConfig;
use sci_form::ani::AniModel;

const ENERGY_TOL: f64 = 1e-7; // Hartree
const FORCE_TOL: f64 = 1e-6; // Hartree/Å

struct Molecule {
    name: String,
    elements: Vec<u8>,
    positions: Vec<[f64; 3]>,
    energy: f64,
    member_energies: Vec<f64>,
    forces: Vec<[f64; 3]>,
}

fn fixtures() -> Vec<Molecule> {
    let text = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/ani2x_parity.json"
    ))
    .unwrap();
    let doc: serde_json::Value = serde_json::from_str(&text).unwrap();
    let triples = |v: &serde_json::Value| -> Vec<[f64; 3]> {
        v.as_array()
            .unwrap()
            .iter()
            .map(|p| {
                let p = p.as_array().unwrap();
                [
                    p[0].as_f64().unwrap(),
                    p[1].as_f64().unwrap(),
                    p[2].as_f64().unwrap(),
                ]
            })
            .collect()
    };
    doc["molecules"]
        .as_array()
        .unwrap()
        .iter()
        .map(|m| Molecule {
            name: m["name"].as_str().unwrap().to_string(),
            elements: m["elements"]
                .as_array()
                .unwrap()
                .iter()
                .map(|z| z.as_u64().unwrap() as u8)
                .collect(),
            positions: triples(&m["positions"]),
            energy: m["energy"].as_f64().unwrap(),
            member_energies: m["member_energies"]
                .as_array()
                .unwrap()
                .iter()
                .map(|e| e.as_f64().unwrap())
                .collect(),
            forces: triples(&m["forces"]),
        })
        .collect()
}

fn load(var: &str) -> Option<AniModel> {
    match std::env::var(var) {
        Ok(path) => Some(AniModel::from_path(std::path::Path::new(&path)).unwrap()),
        Err(_) => {
            eprintln!("skipped: {var} not set");
            None
        }
    }
}

#[test]
fn parity_with_torchani() {
    let Some(model) = load("SCI_FORM_ANI2X_WEIGHTS") else {
        return;
    };
    assert!(model.verified());
    assert_eq!(model.model_id(), "ani2x-8x");
    assert_eq!(model.ensemble_size(), 8);
    let mut worst_e: f64 = 0.0;
    let mut worst_f: f64 = 0.0;
    for m in fixtures() {
        let r = model
            .compute(&m.elements, &m.positions, &AniConfig::default())
            .unwrap();
        let de = (r.energy - m.energy).abs();
        worst_e = worst_e.max(de);
        assert!(
            de <= ENERGY_TOL,
            "{}: energy {} vs TorchANI {} (Δ {de:e})",
            m.name,
            r.energy,
            m.energy
        );
        for (k, (ours, theirs)) in r.member_energies.iter().zip(&m.member_energies).enumerate() {
            assert!(
                (ours - theirs).abs() <= ENERGY_TOL,
                "{} member {k}: {ours} vs {theirs}",
                m.name
            );
        }
        for (a, (f, t)) in r.forces.iter().zip(&m.forces).enumerate() {
            for c in 0..3 {
                let df = (f[c] - t[c]).abs();
                worst_f = worst_f.max(df);
                assert!(
                    df <= FORCE_TOL,
                    "{} atom {a} comp {c}: {} vs {} (Δ {df:e})",
                    m.name,
                    f[c],
                    t[c]
                );
            }
        }
        assert!(
            r.model.contains("ANI-2x") && r.model.contains("MIT"),
            "{}",
            r.model
        );
    }
    eprintln!("ANI-2x parity: max |ΔE| = {worst_e:e} Ha, max |ΔF| = {worst_f:e} Ha/Å");
}

#[test]
fn member0_matches_member_energy() {
    let Some(model) = load("SCI_FORM_ANI2X_MEMBER0") else {
        return;
    };
    assert!(model.verified());
    assert!(model.label().contains("not the ensemble"));
    for m in fixtures() {
        let r = model
            .compute(&m.elements, &m.positions, &AniConfig::default())
            .unwrap();
        let d = (r.energy - m.member_energies[0]).abs();
        assert!(
            d <= ENERGY_TOL,
            "{}: {} vs member 0 {} (Δ {d:e})",
            m.name,
            r.energy,
            m.member_energies[0]
        );
    }
}
