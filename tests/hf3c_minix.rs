//! HF-3c with the MINIX basis (`Hf3cBasis::Minix`) against PySCF.
//!
//! The reference is a PySCF RHF calculation with the same `minix.txt` basis
//! and Cartesian d functions (`scripts/validation/oracle_minix_pyscf.py`).
//! The 2e-7 Ha tolerance covers the Å→Bohr constant (1.8897259886 here, 1/0.529177210903 in PySCF).

use sci_form::hf::{solve_hf3c, solve_hf3c_with_basis, Hf3cBasis, HfConfig};
use serde::Deserialize;
use std::collections::BTreeMap;

#[derive(Deserialize)]
struct Mol {
    atom: String,
    n_basis: usize,
    e_rhf: f64,
}
#[derive(Deserialize)]
struct Fixture {
    molecules: BTreeMap<String, Mol>,
}

fn parse(atom: &str) -> (Vec<u8>, Vec<[f64; 3]>) {
    let mut z = Vec::new();
    let mut p = Vec::new();
    for site in atom.split(';') {
        let f: Vec<&str> = site.split_whitespace().collect();
        z.push(match f[0] {
            "H" => 1,
            "C" => 6,
            "N" => 7,
            "O" => 8,
            "F" => 9,
            "P" => 15,
            "S" => 16,
            "Cl" => 17,
            other => panic!("{other}"),
        });
        p.push([
            f[1].parse().unwrap(),
            f[2].parse().unwrap(),
            f[3].parse().unwrap(),
        ]);
    }
    (z, p)
}

#[test]
fn minix_hf_energy_matches_pyscf() {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/fixtures/validation/hf3c_minix_pyscf.json"
    );
    let fixture: Fixture = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let config = HfConfig {
        corrections: false,
        n_cis_states: 0,
        ..HfConfig::default()
    };
    for (name, mol) in &fixture.molecules {
        let (z, pos) = parse(&mol.atom);
        let r = solve_hf3c_with_basis(&z, &pos, &config, Hf3cBasis::Minix).unwrap();
        assert!(r.converged, "{name}");
        assert_eq!(r.n_basis, mol.n_basis, "{name}: basis size");
        assert!(
            (r.hf_energy - mol.e_rhf).abs() < 2e-7,
            "{name}: {} vs {}",
            r.hf_energy,
            mol.e_rhf
        );
    }
}

#[test]
fn default_basis_is_still_sto3g() {
    let (z, pos) = parse("O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469");
    let config = HfConfig::default();
    let a = solve_hf3c(&z, &pos, &config).unwrap();
    let b = solve_hf3c_with_basis(&z, &pos, &config, Hf3cBasis::Sto3g).unwrap();
    assert_eq!(a.energy, b.energy);
    assert_eq!(a.n_basis, 7);
}

#[test]
fn minix_full_hf3c_runs_with_d_shells() {
    // PH3 and H2S use the [3s2p1d] shells of P and S.
    let config = HfConfig::default();
    for atom in [
        "P 0 0 0.12; H 0 1.19 -0.67; H 1.03 -0.595 -0.67; H -1.03 -0.595 -0.67",
        "S 0 0 0.103; H 0 0.962 -0.824; H 0 -0.962 -0.824",
    ] {
        let (z, pos) = parse(atom);
        let minix = solve_hf3c_with_basis(&z, &pos, &config, Hf3cBasis::Minix).unwrap();
        let sto = solve_hf3c(&z, &pos, &config).unwrap();
        assert!(minix.converged && minix.energy.is_finite());
        assert!(minix.n_basis > sto.n_basis);
        // The empirical corrections depend on geometry only, not on the basis.
        assert_eq!(minix.d3_energy, sto.d3_energy);
        assert_eq!(minix.gcp_energy, sto.gcp_energy);
        assert_eq!(minix.srb_energy, sto.srb_energy);
    }
}
