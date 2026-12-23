//! Graph perception against RDKit: aromaticity, hybridisation, MMFF94 types,
//! charges and force-field energies of distorted geometries.
//!
//! Fixture: `scripts/validation/gen_perception_rdkit.py`.

use sci_form::forcefield::mmff94::{assign_all_mmff94_types, mmff94_partial_charges};
use sci_form::graph::{BondOrder, Molecule};
use serde::Deserialize;

#[derive(Deserialize)]
struct Fixture {
    molecules: Vec<Reference>,
}

#[derive(Deserialize)]
struct Reference {
    smiles: String,
    elements: Vec<u8>,
    coords: Vec<f64>,
    aromatic_bonds: Vec<(usize, usize)>,
    hybridization: Vec<String>,
    canonical: String,
    mmff_types: Option<Vec<u8>>,
    mmff_charges: Option<Vec<f64>>,
    mmff_energy: Option<f64>,
    uff_energy: Option<f64>,
    gasteiger: Vec<f64>,
}

fn references() -> Vec<Reference> {
    let text = include_str!("fixtures/validation/perception_rdkit.json");
    let fixture: Fixture = serde_json::from_str(text).expect("valid fixture");
    assert!(fixture.molecules.len() > 100);
    fixture.molecules
}

fn assert_close(got: &[f64], want: &[f64], tolerance: f64, what: &str) {
    assert_eq!(got.len(), want.len(), "{what}");
    for (i, (g, w)) in got.iter().zip(want).enumerate() {
        assert!((g - w).abs() < tolerance, "{what}, atom {i}: {g} vs {w}");
    }
}

#[test]
fn bond_orders_and_hybridization_match_rdkit() {
    for reference in references() {
        let smiles = &reference.smiles;
        let mol = Molecule::from_smiles(smiles).unwrap();
        let elements: Vec<u8> = mol.graph.node_weights().map(|a| a.element).collect();
        assert_eq!(elements, reference.elements, "{smiles}");
        let mut aromatic: Vec<(usize, usize)> = mol
            .graph
            .edge_indices()
            .filter(|&e| mol.graph[e].order == BondOrder::Aromatic)
            .map(|e| {
                let (a, b) = mol.graph.edge_endpoints(e).unwrap();
                (a.index().min(b.index()), a.index().max(b.index()))
            })
            .collect();
        aromatic.sort_unstable();
        assert_eq!(aromatic, reference.aromatic_bonds, "{smiles}");
        let hybridization: Vec<String> = mol
            .graph
            .node_weights()
            .filter(|a| a.element > 1)
            .map(|a| format!("{:?}", a.hybridization))
            .collect();
        assert_eq!(hybridization, reference.hybridization, "{smiles}");
    }
}

#[test]
fn canonical_smiles_does_not_depend_on_the_input_form() {
    for reference in references() {
        assert_eq!(
            sci_form::to_canonical_smiles(&reference.smiles).unwrap(),
            sci_form::to_canonical_smiles(&reference.canonical).unwrap(),
            "{} and {}",
            reference.smiles,
            reference.canonical
        );
    }
}

#[test]
fn charges_match_rdkit() {
    for reference in references() {
        let smiles = &reference.smiles;
        let gasteiger = sci_form::compute_charges(smiles).unwrap().charges;
        assert_close(&gasteiger, &reference.gasteiger, 1e-3, smiles);
        if let Some(charges) = &reference.mmff_charges {
            let mol = Molecule::from_smiles(smiles).unwrap();
            assert_close(&mmff94_partial_charges(&mol), charges, 1e-5, smiles);
        }
    }
}

#[test]
fn force_fields_match_rdkit() {
    for reference in references() {
        let smiles = &reference.smiles;
        if let (Some(types), Some(energy)) = (&reference.mmff_types, reference.mmff_energy) {
            let mol = Molecule::from_smiles(smiles).unwrap();
            let assigned: Vec<u8> = assign_all_mmff94_types(&mol)
                .into_iter()
                .map(|t| t as u8)
                .collect();
            assert_eq!(&assigned, types, "{smiles}");
            let got = sci_form::compute_mmff94_energy(smiles, &reference.coords).unwrap();
            assert!(
                (got - energy).abs() < 1e-4,
                "MMFF94 {smiles}: {got} vs {energy}"
            );
        }
        if let Some(energy) = reference.uff_energy {
            let got = sci_form::compute_uff_energy(smiles, &reference.coords).unwrap();
            let tolerance = 1e-3 + 1e-5 * energy.abs();
            assert!(
                (got - energy).abs() < tolerance,
                "UFF {smiles}: {got} vs {energy}"
            );
        }
    }
}
