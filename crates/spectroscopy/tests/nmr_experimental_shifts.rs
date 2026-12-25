//! ¹H and ¹³C predictions against measured shifts in CDCl₃.
//!
//! Reference: G. R. Fulmer et al., Organometallics 2010, 29, 2176, tables 1
//! and 2. O–H and N–H signals are left out: they depend on concentration.

use sci_form_spectroscopy::graph::Molecule;
use sci_form_spectroscopy::nmr::predict_chemical_shifts;

/// (name, SMILES, ¹³C as (atom, ppm), ¹H as (parent atom, ppm)).
type Reference = (
    &'static str,
    &'static str,
    &'static [(usize, f64)],
    &'static [(usize, f64)],
);

#[rustfmt::skip]
const FULMER: &[Reference] = &[
    ("acetic acid", "CC(=O)O", &[(0, 20.81), (1, 175.99)], &[(0, 2.10)]),
    ("acetone", "CC(=O)C", &[(0, 30.92), (1, 207.07)], &[(0, 2.17)]),
    ("acetonitrile", "CC#N", &[(0, 1.89), (1, 116.43)], &[(0, 2.10)]),
    ("benzene", "c1ccccc1", &[(0, 128.37)], &[(0, 7.36)]),
    ("tert-butanol", "CC(C)(C)O", &[(0, 31.25), (1, 69.15)], &[(0, 1.28)]),
    ("carbon dioxide", "O=C=O", &[(1, 124.99)], &[]),
    ("carbon tetrachloride", "ClC(Cl)(Cl)Cl", &[(1, 96.34)], &[]),
    ("chloroform", "ClC(Cl)Cl", &[(1, 77.36)], &[(1, 7.26)]),
    ("cyclohexane", "C1CCCCC1", &[(0, 26.94)], &[(0, 1.43)]),
    ("1,2-dichloroethane", "ClCCCl", &[(1, 43.50)], &[(1, 3.73)]),
    ("dichloromethane", "ClCCl", &[(1, 53.52)], &[(1, 5.30)]),
    ("diethyl ether", "CCOCC", &[(0, 15.20), (1, 65.91)], &[(0, 1.21), (1, 3.48)]),
    ("dimethylformamide", "CN(C)C=O", &[(3, 162.62)], &[(0, 2.92), (3, 8.02)]),
    ("1,4-dioxane", "C1COCCO1", &[(0, 67.14)], &[(0, 3.71)]),
    ("1,2-dimethoxyethane", "COCCOC", &[(0, 59.08), (2, 71.84)], &[(0, 3.40), (2, 3.55)]),
    ("ethane", "CC", &[(0, 6.89)], &[(0, 0.87)]),
    ("ethanol", "CCO", &[(0, 18.41), (1, 58.28)], &[(0, 1.25), (1, 3.72)]),
    ("ethyl acetate", "CCOC(=O)C", &[(0, 14.19), (1, 60.49), (3, 171.36), (5, 21.04)],
        &[(0, 1.26), (1, 4.12), (5, 2.05)]),
    ("ethylene", "C=C", &[(0, 123.13)], &[(0, 5.40)]),
    ("ethylene glycol", "OCCO", &[(1, 63.79)], &[(1, 3.76)]),
    ("hexamethylbenzene", "Cc1c(C)c(C)c(C)c(C)c1C", &[(0, 16.98), (1, 132.21)], &[(0, 2.24)]),
    ("n-hexane", "CCCCCC", &[(0, 14.14), (1, 22.70), (2, 31.64)], &[(0, 0.88), (1, 1.26)]),
    ("hexamethyldisiloxane", "C[Si](C)(C)O[Si](C)(C)C", &[(0, 1.97)], &[(0, 0.07)]),
    ("imidazole", "c1nc[nH]c1", &[(2, 135.38), (0, 122.00)], &[(2, 7.67), (0, 7.10)]),
    ("methane", "C", &[(0, -4.63)], &[(0, 0.22)]),
    ("methanol", "CO", &[(0, 50.41)], &[(0, 3.49)]),
    ("nitromethane", "C[N+](=O)[O-]", &[(0, 62.50)], &[(0, 4.33)]),
    ("n-pentane", "CCCCC", &[(0, 14.08), (1, 22.38), (2, 34.16)], &[(0, 0.88), (1, 1.27)]),
    ("propane", "CCC", &[(0, 16.63), (1, 16.37)], &[(0, 0.90), (1, 1.32)]),
    ("2-propanol", "CC(O)C", &[(0, 25.14), (1, 64.50)], &[(0, 1.22), (1, 4.04)]),
    ("propylene", "CC=C", &[(0, 19.50), (1, 133.91), (2, 115.74)],
        &[(0, 1.73), (1, 5.83), (2, 4.985)]),
    ("pyridine", "c1ccncc1", &[(2, 149.90), (1, 123.75), (0, 135.96)],
        &[(2, 8.62), (1, 7.29), (0, 7.68)]),
    ("pyrrole", "c1cc[nH]c1", &[(2, 117.77), (0, 107.98)], &[(2, 6.83), (0, 6.26)]),
    ("pyrrolidine", "C1CCNC1", &[(2, 46.93), (0, 25.56)], &[(2, 2.87), (0, 1.68)]),
    ("tetrahydrofuran", "C1CCOC1", &[(2, 67.97), (0, 25.62)], &[(2, 3.76), (0, 1.85)]),
    ("toluene", "Cc1ccccc1", &[(0, 21.46), (2, 129.07), (3, 128.26), (4, 125.33)],
        &[(0, 2.36), (2, 7.17), (3, 7.25), (4, 7.17)]),
    ("triethylamine", "CCN(CC)CC", &[(0, 11.61), (1, 46.25)], &[(0, 1.03), (1, 2.53)]),
];

#[test]
fn shifts_match_published_cdcl3_values() {
    let (mut carbon, mut proton) = (Vec::new(), Vec::new());
    for &(name, smiles, c_ref, h_ref) in FULMER {
        let mol = Molecule::from_smiles(smiles).unwrap();
        let result = predict_chemical_shifts(&mol);
        for &(atom, expected) in c_ref {
            let got = result
                .c_shifts
                .iter()
                .find(|s| s.atom_index == atom)
                .unwrap_or_else(|| panic!("{name}: atom {atom} is not a carbon"));
            carbon.push((
                got.shift_ppm - expected,
                name,
                atom,
                got.shift_ppm,
                expected,
            ));
        }
        for &(parent, expected) in h_ref {
            let got = result
                .h_shifts
                .iter()
                .find(|s| {
                    mol.graph
                        .neighbors(petgraph::graph::NodeIndex::new(s.atom_index))
                        .any(|n| n.index() == parent)
                })
                .unwrap_or_else(|| panic!("{name}: atom {parent} carries no hydrogen"));
            proton.push((
                got.shift_ppm - expected,
                name,
                parent,
                got.shift_ppm,
                expected,
            ));
        }
    }
    for (nucleus, errors, mean_limit, max_limit) in
        [("13C", &carbon, 2.0, 8.0), ("1H", &proton, 0.15, 0.55)]
    {
        let mut sorted = errors.clone();
        sorted.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
        for (error, name, atom, got, expected) in sorted.iter().take(12) {
            println!("{nucleus} {name} atom {atom}: {got:.2} vs {expected:.2} ({error:+.2})");
        }
        let mean = errors.iter().map(|e| e.0.abs()).sum::<f64>() / errors.len() as f64;
        println!("{nucleus}: MAE {mean:.3} ppm over {} signals", errors.len());
        assert!(mean < mean_limit, "{nucleus} MAE {mean:.3}");
        assert!(
            sorted[0].0.abs() < max_limit,
            "{nucleus} worst {:?}",
            sorted[0]
        );
    }
}

/// Worked examples of the reference book, which exercise the steric, γ/δ and
/// aromatic multi-substituent terms.
#[test]
fn reproduces_the_worked_examples_of_the_tables() {
    let shift = |smiles: &str, atom: usize| {
        let mol = Molecule::from_smiles(smiles).unwrap();
        predict_chemical_shifts(&mol)
            .c_shifts
            .iter()
            .find(|s| s.atom_index == atom)
            .unwrap()
            .shift_ppm
    };
    // N-(tert-butoxycarbonyl)alanine.
    let boc_ala = "CC(NC(=O)OC(C)(C)C)C(=O)O";
    for (atom, expected) in [(1, 53.8), (0, 16.2), (6, 72.2), (7, 28.7)] {
        let got = shift(boc_ala, atom);
        assert!(
            (got - expected).abs() < 0.11,
            "atom {atom}: {got} vs {expected}"
        );
    }
    // 3,5-Dimethylnitrobenzene, C-1 and C-2.
    let nitro = "Cc1cc(C)cc([N+](=O)[O-])c1";
    for (atom, expected) in [(6, 148.2), (5, 121.3)] {
        let got = shift(nitro, atom);
        assert!(
            (got - expected).abs() < 0.11,
            "atom {atom}: {got} vs {expected}"
        );
    }
    // Substituents that used to have the wrong sign or class.
    assert!((shift("Oc1ccccc1", 1) - 155.0).abs() < 3.0);
    assert!((shift("Cc1ccccc1", 1) - 137.9).abs() < 1.0);
    assert!((shift("c1ccc2ccccc2c1", 3) - 133.6).abs() < 3.0);
    assert_eq!(shift("C[Si](C)(C)C", 0), 0.0);
}
