//! Heteronuclear shifts against measured values.
//!
//! Sources are listed in `src/nmr/heteronuclei.rs`. Many of these compounds
//! are also the parents of the rules, so the errors tell how well the rules
//! reproduce the tables, not how they extrapolate.

use sci_form_spectroscopy::graph::Molecule;
use sci_form_spectroscopy::nmr::{predict_chemical_shifts_for_nucleus, NmrNucleus};

/// (SMILES, atom, measured ppm).
type Row = (&'static str, usize, f64);

#[rustfmt::skip]
const F19: &[Row] = &[
    ("CF", 1, -271.9), ("CCF", 2, -213.0), ("FCF", 0, -143.6), ("FC(F)F", 0, -78.0),
    ("FC(F)(F)F", 0, -62.5), ("FC(F)(F)C(=O)O", 0, -76.55), ("FC(F)(F)c1ccccc1", 0, -63.72),
    ("FC(F)(F)Cl", 0, -28.6), ("N#CCF", 3, -251.0), ("FC(Cl)(Cl)C(F)(Cl)Cl", 0, -67.8),
    ("FC(Cl)(Cl)Cl", 0, 0.0), ("FC(F)(Cl)Cl", 0, -8.0), ("FCc1ccccc1", 0, -207.0),
    ("FC(F)(F)C(=O)C(F)(F)F", 0, -84.6), ("OCC(F)(F)F", 3, -78.0),
    ("CC(F)(F)F", 2, -62.0), ("CC(F)F", 2, -110.0), ("CC(C)F", 3, -165.0),
    ("CC(C)(C)F", 4, -131.0), ("FC(F)(F)C(F)(F)F", 0, -89.0), ("FC(F)(F)C(F)(F)C(F)(F)F", 5, -131.0),
    ("Fc1ccccc1", 0, -113.15), ("Fc1ccc(F)cc1", 0, -120.0), ("Fc1c(F)c(F)c(F)c(F)c1F", 0, -163.0),
    ("Fc1ccccn1", 0, -66.1), ("Fc1c(F)c(F)c(C(F)(F)F)c(F)c1F", 0, -147.0),
    ("Fc1c(F)c(F)c(C(F)(F)F)c(F)c1F", 1 + 1 + 1, -160.0),
    ("FC=C", 0, -114.0), ("C=C(F)F", 2, -81.3), ("FC(F)=C(F)F", 0, -135.0),
    ("CC(=O)F", 3, 49.0), ("O=C(F)c1ccccc1", 2, 17.0), ("O=C(F)F", 2, -23.0), ("CC(C)(C)C(=O)F", 6, 22.0),
    ("O=S(=O)(F)c1ccccc1", 3, 65.0), ("FS(F)(F)(F)(F)F", 0, 57.42), ("F[Si](F)(F)F", 0, -163.3),
    ("C[Si](C)(C)F", 4, -160.0), ("FB(F)F", 0, -131.3), ("F[B-](F)(F)F", 0, -151.0),
    ("FP(F)F", 0, -34.0), ("F[P-](F)(F)(F)(F)F", 0, -71.0), ("FF", 0, 422.92), ("F", 0, -204.0),
];

#[rustfmt::skip]
const P31: &[Row] = &[
    ("P", 0, -238.0), ("CP", 1, -164.0), ("CPC", 1, -99.0), ("CCP", 2, -127.0), ("CCPCC", 2, -55.0),
    ("Pc1ccccc1", 0, -124.0), ("c1ccccc1Pc1ccccc1", 6, -41.0),
    ("CP(C)C", 1, -62.0), ("CCP(CC)CC", 2, -20.0), ("CCCP(CCC)CCC", 3, -33.0),
    ("CC(C)P(C(C)C)C(C)C", 3, 20.0), ("CC(C)(C)P(C(C)(C)C)C(C)(C)C", 4, 62.0),
    ("CCCCP(CCCC)CCCC", 4, -32.5),
    ("CP(C)c1ccccc1", 1, -48.0), ("CP(c1ccccc1)c1ccccc1", 1, -28.0),
    ("c1ccccc1P(c1ccccc1)c1ccccc1", 6, -5.3),
    ("ClP(Cl)Cl", 1, 219.8), ("BrP(Br)Br", 1, 227.0), ("FP(F)F", 1, 97.0), ("CP(C)Cl", 1, 92.0),
    ("CP(Cl)Cl", 1, 192.0), ("CP(F)F", 1, 244.0), ("COP(OC)OC", 2, 141.4), ("CCOP(OCC)OCC", 3, 138.0),
    ("COP(C)OC", 2, 183.0), ("COPOC", 2, 171.0), ("CN(C)P(N(C)C)N(C)C", 3, 123.0),
    ("CN(C)P(c1ccccc1)c1ccccc1", 3, 65.0),
    ("CP(C)(C)=O", 1, 41.0), ("CCP(=O)(CC)CC", 2, 48.0), ("O=P(c1ccccc1)(c1ccccc1)c1ccccc1", 1, 29.1),
    ("O=P(Cl)(Cl)Cl", 1, 2.0), ("O=P(Br)(Br)Br", 1, -103.0), ("CCP(=O)(Cl)Cl", 2, 55.0),
    ("CP(=O)(O)O", 1, 31.0), ("COP(C)(=O)OC", 2, 32.0), ("COP(=O)(OC)c1ccccc1", 2, 21.0),
    ("COP(=O)OC", 2, 11.0), ("COP(C)(C)=O", 2, 52.0), ("CP(C)(=O)O", 1, 31.0),
    ("OP(=O)(O)O", 1, 0.0), ("COP(=O)(OC)OC", 2, 0.0), ("CC(C)OP(=O)(OC(C)C)OC(C)C", 4, -13.0),
    ("O=P(Oc1ccccc1)(Oc1ccccc1)Oc1ccccc1", 1, -18.0), ("CCOP(=O)(Cl)OCC", 3, 3.0),
    ("CN(C)P(=O)(N(C)C)N(C)C", 3, 24.0),
    ("CP(C)(C)=S", 1, 59.0), ("S=P(c1ccccc1)(c1ccccc1)c1ccccc1", 1, 43.0), ("CCOP(=S)(OCC)OCC", 3, 68.0),
    ("S=P(Cl)(Cl)Cl", 1, 29.0),
    ("C[P+](C)(C)C", 1, 25.0), ("CC[P+](CC)(CC)CC", 2, 41.0),
    ("c1ccccc1[P+](c1ccccc1)(c1ccccc1)c1ccccc1", 6, 23.0),
    ("CC(C)OP(=O)OC(C)C", 4, 4.54), ("CC(C)OP(C)(=O)OC(C)C", 4, 28.61),
    ("FP(F)(F)(F)F", 1, -80.0), ("F[P-](F)(F)(F)(F)F", 1, -144.0),
];

/// Arkivoc 2020 values on the liquid ammonia scale (nitromethane 380.5).
///
/// The figure swaps the labels of N1 and the other nitrogen in N-methylpyrazole,
/// N-methylimidazole and 2-methyltriazole (its own dimethyl derivatives show the
/// right order: the methylated nitrogen is the shielded one). N2 and N3 of
/// 1-methyl-1,2,3-triazole are left out because their labels cannot be checked.
#[rustfmt::skip]
const N15: &[Row] = &[
    ("C[N+](=O)[O-]", 1, 380.5), ("O=[N+]([O-])c1ccccc1", 1, 376.8),
    ("c1ccncc1", 3, 311.8), ("c1ccnnc1", 3, 400.9), ("c1cncnc1", 2, 295.7), ("c1ncncn1", 1, 283.5),
    ("O=[n+]1ccccc1", 1, 296.5),
    ("Cn1cccn1", 1, 199.7), ("Cn1cccn1", 5, 304.0), ("Cn1ccnc1", 1, 159.2), ("Cn1ccnc1", 4, 255.0),
    ("Cn1nccn1", 1, 247.7), ("Cn1nccn1", 2, 329.5), ("Cn1ccnn1", 1, 236.0),
    ("Cn1cnnn1", 1, 225.9), ("Cn1cnnn1", 3, 330.8), ("Cn1cnnn1", 4, 395.1),
    ("Cn1cnnn1", 5, 370.6),
    ("Cn1ncnn1", 1, 282.1), ("Cn1ncnn1", 2, 311.8), ("Cn1ncnn1", 4, 338.1), ("Cn1ncnn1", 5, 384.9), ("c1cnoc1", 2, 384.8), ("c1cocn1", 4, 256.8), ("c1cnsc1", 2, 299.0),
    ("c1cscn1", 4, 325.5), ("c1ccn2cccc2c1", 3, 190.7), ("CN(C)C=O", 1, 103.8),
    ("CN(C)N=O", 1, 239.3), ("CN(C)N=O", 3, 543.9), ("O=Nc1ccccc1", 1, 925.0),
];

#[rustfmt::skip]
const O17: &[Row] = &[
    ("O", 0, 0.0), ("CO", 1, -36.0), ("CCO", 2, 6.3), ("CCCO", 3, -0.1), ("CC(C)O", 3, 39.4),
    ("CC(C)(C)O", 4, 64.5), ("OCC(F)(F)F", 0, -23.3), ("OCCO", 0, -8.6), ("OCc1ccccc1", 0, 4.8), ("C=CCO", 3, -1.2),
    ("OC1CCCC1", 0, 33.9), ("O=Cc1ccco1", 0, 527.6), ("O=CC=Cc1ccccc1", 0, 566.1), ("COC(=O)C(C)C", 1, 131.1),
    ("OC1CCC1", 0, 42.2),
    ("CCOCC", 2, 14.0), ("CC(C)OC(C)C", 3, 60.5), ("COC(C)(C)C", 1, 16.8), ("C1CCOC1", 3, 16.4),
    ("C1CCOCC1", 3, 9.0), ("C1COCCO1", 2, -0.7), ("COCCOC", 1, -24.3), ("COc1ccccc1", 1, 47.5),
    ("COCC(F)(F)F", 1, -38.7), ("FC(F)(F)Oc1ccccc1", 4, 110.5), ("c1ccoc1", 3, 237.0),
    ("Oc1cccc(Cl)c1", 0, 71.4), ("CC(=O)O", 2, 255.0), ("CC(C)C(=O)O", 4, 245.8),
    ("CC(=O)OC(C)=O", 3, 270.7), ("CC(=O)Cl", 2, 506.6), ("O=C(Cl)c1ccccc1", 0, 484.2),
    ("CCOC(=O)Cl", 2, 169.8), ("CCOC(=O)Cl", 4, 348.1),
    ("COC(C)=O", 1, 137.9), ("COC(C)=O", 4, 360.2), ("CCOC(C)=O", 2, 168.7), ("CCOC(C)=O", 5, 361.6),
    ("CC(=O)OC(C)(C)C", 3, 202.0), ("CC(=O)OC(C)(C)C", 2, 374.7), ("CC(=O)Oc1ccccc1", 3, 198.9),
    ("COC(=O)OC", 1, 89.6), ("COC(=O)OC", 3, 237.5), ("CN(C)C=O", 4, 323.3), ("CC(=O)N(C)C", 2, 342.3),
    ("CN1CCCC1=O", 6, 298.2), ("CCC=O", 3, 584.5), ("O=Cc1ccccc1", 0, 559.4), ("CC(C)=O", 3, 572.4),
    ("CCC(=O)CC", 3, 548.8), ("CC(=O)c1ccccc1", 2, 550.2), ("O=C1CCCCC1", 0, 560.6),
    ("CS(C)=O", 3, 15.3), ("C[N+](=O)[O-]", 2, 606.9), ("O=[N+]([O-])c1ccccc1", 0, 570.7),
    ("CC(C)(C)OOC(C)(C)C", 4, 267.2), ("COP(OC)OC", 1, 43.3), ("COP(=O)(OC)OC", 1, 19.9),
    ("COP(=O)(OC)OC", 3, 72.4), ("O=C=Nc1ccccc1", 0, 112.8), ("CCN=C=O", 4, 88.0),
];

#[rustfmt::skip]
const S33: &[Row] = &[
    ("O=C=S", 2, -594.0), ("CCSSCC", 2, -501.0), ("c1ccsc1", 3, -119.0), ("S", 0, -503.0),
    ("CS", 1, -458.0), ("CSC", 1, -428.0), ("CCN=C=S", 4, -340.0), ("S=C=S", 0, -332.0),
    ("FS(F)(F)(F)(F)F", 1, -177.0), ("CS(C)=O", 1, -101.0), ("O=S(=O)(Cl)Cl", 1, -46.0),
    ("CS(C)(=O)=O", 1, -12.0), ("CN(C)S(C)(=O)=O", 3, -9.0), ("CS(=O)(=O)O", 1, -6.0),
    ("COS(C)(=O)=O", 2, 2.0), ("O=S(Cl)Cl", 1, 224.0), ("O=S=Nc1ccccc1", 1, 261.0), ("O=S=O", 1, 375.0),
    ("CS(=O)(=O)c1ccccc1", 1, -17.0), ("CCS(=O)(=O)c1ccccc1", 2, -9.0), ("CCS(=O)(=O)CC", 2, 10.0),
    ("CCCS(=O)(=O)CCC", 3, 7.0), ("C=CS(=O)(=O)C=C", 2, -26.0),
    ("O=S(=O)(c1ccccc1)c1ccccc1", 1, -23.0), ("OS(=O)(=O)O", 1, 0.0),
];

#[rustfmt::skip]
const B11: &[Row] = &[
    ("FB(F)F", 1, 9.4), ("ClB(Cl)Cl", 1, 41.9), ("BrB(Br)Br", 1, 38.5), ("IB(I)I", 1, -7.1),
    ("FB(F)Cl", 1, 20.0), ("FB(Cl)Cl", 1, 31.2), ("ClB(Cl)Br", 1, 44.2), ("BrB(Br)I", 1, 26.5),
    ("CB(C)C", 1, 86.2), ("CCCCB(CCCC)CCCC", 4, 86.9), ("OB(O)c1ccccc1", 1, 29.3),
    ("[BH4-]", 0, -40.0), ("c1ccccc1[B-](c1ccccc1)(c1ccccc1)c1ccccc1", 6, -6.2),
    ("C[N+](C)(C)[B-](Cl)(Cl)Cl", 4, 10.2), ("C[N+](C)(C)[B-](F)(F)F", 4, 0.6),
    ("C[N+](C)(C)[B-](Br)(Br)Br", 4, -4.5),
];

#[rustfmt::skip]
const SI29: &[Row] = &[
    ("C[Si](C)(C)C", 1, 0.0), ("CC[Si](CC)(CC)CC", 2, 7.1), ("C[Si](C)(C)Cl", 1, 30.0),
    ("C[Si](C)(C)Br", 1, 26.0), ("C[Si](C)(C)I", 1, 8.7), ("C[Si](C)(C)F", 1, 31.0),
    ("C#C[Si](C)(C)C", 2, -17.5), ("C[Si](C)(Cl)Cl", 1, 32.0), ("C[Si](Cl)(Cl)Cl", 1, 12.0),
    ("Cl[Si](Cl)(Cl)Cl", 1, -18.0), ("Br[Si](Br)(Br)Br", 1, -92.0), ("F[Si](F)(F)F", 1, -112.0),
    ("Cl[Si](c1ccccc1)(c1ccccc1)c1ccccc1", 1, 1.5), ("Cl[Si](Cl)(c1ccccc1)c1ccccc1", 1, 6.2),
    ("Cl[Si](Cl)(Cl)c1ccccc1", 1, -0.8), ("Cl[SiH](Cl)Cl", 1, -9.4), ("Cl[SiH2]Cl", 1, -11.3),
    ("C=C[Si](Cl)(Cl)Cl", 2, -3.0), ("[SiH3]c1ccccc1", 0, -60.0), ("c1ccccc1[SiH2]c1ccccc1", 6, -34.0),
    ("C[SiH2]C", 1, -42.5), ("C[SiH3]", 1, -65.0), ("C[SiH](C)C", 1, -17.0), ("CC[SiH](CC)CC", 2, 0.2),
    ("CCO[SiH](OCC)OCC", 3, -62.5), ("CCO[Si](OCC)(OCC)OCC", 3, -82.0), ("CO[Si](OC)(OC)OC", 2, -79.5),
    ("CO[Si](Cl)(OC)OC", 2, -66.6), ("CO[Si](Cl)(Cl)OC", 2, -52.6), ("CO[Si](Cl)(Cl)Cl", 2, -36.1),
    ("O[Si](O)(c1ccccc1)c1ccccc1", 1, -33.9), ("CC[Si](O)(CC)CC", 2, 19.3),
    ("C[Si](C)(C)O[Si](C)(C)C", 1, 6.0), ("C[Si](C)(C)O[Si](C)(C)O[Si](C)(C)C", 5, -22.0),
    ("C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O1", 1, -9.0),
    ("C[Si]1(C)O[Si](C)(C)O[Si](C)(C)O[Si](C)(C)O1", 1, -20.0),
    ("CN(C)[Si](N(C)C)(N(C)C)N(C)C", 3, -28.1), ("CN(C)[Si](C)(C)C", 3, -6.0),
    ("C[Si](C)(C)N[Si](C)(C)C", 1, 2.2), ("C[Si](C)(C)S[Si](C)(C)C", 1, 13.0),
    ("C[Si](C)(C)[Si](C)(C)C", 1, -19.5),
];

/// Mean and largest absolute error; prints every deviation above `show`.
fn errors(nucleus: NmrNucleus, rows: &[Row], show: f64) -> (f64, f64) {
    let mut sum = 0.0;
    let mut worst: f64 = 0.0;
    for &(smiles, atom, expected) in rows {
        let mol = Molecule::from_smiles(smiles).unwrap_or_else(|e| panic!("{smiles}: {e}"));
        let shifts = predict_chemical_shifts_for_nucleus(&mol, nucleus);
        let got = shifts
            .iter()
            .find(|s| s.atom_index == atom)
            .unwrap_or_else(|| panic!("{smiles}: no {nucleus:?} at atom {atom}"));
        let error = (got.shift_ppm - expected).abs();
        if error > show {
            println!(
                "{nucleus:?} {smiles} {atom}: {:.1} vs {expected} ({})",
                got.shift_ppm, got.environment
            );
        }
        sum += error;
        worst = worst.max(error);
    }
    let mean = sum / rows.len() as f64;
    println!(
        "{nucleus:?}: MAE {mean:.2}, worst {worst:.1}, n {}",
        rows.len()
    );
    (mean, worst)
}

macro_rules! accuracy {
    ($($name:ident: $nucleus:ident, $rows:ident, $mean:expr, $worst:expr;)*) => {$(
        #[test]
        fn $name() {
            let (mean, worst) = errors(NmrNucleus::$nucleus, $rows, 0.5 * $worst);
            assert!(mean < $mean, "mean error {mean}");
            assert!(worst < $worst, "largest error {worst}");
        }
    )*};
}

accuracy! {
    fluorine_19: F19, F19, 5.0, 25.0;
    phosphorus_31: P31, P31, 5.0, 20.0;
    nitrogen_15: N15, N15, 9.0, 40.0;
    // Furfural, whose carbonyl is conjugated with an electron-rich ring.
    oxygen_17: O17, O17, 5.0, 35.0;
    sulfur_33: S33, S33, 5.0, 20.0;
    boron_11: B11, B11, 3.0, 10.0;
    silicon_29: Si29, SI29, 5.0, 20.0;
}

#[test]
fn isotopes_of_one_element_share_the_shift() {
    // A shift in ppm depends on the electrons: isotope effects are below 1 ppm.
    for (smiles, a, b) in [
        ("c1ccncc1", NmrNucleus::N14, NmrNucleus::N15),
        ("CB(C)C", NmrNucleus::B10, NmrNucleus::B11),
    ] {
        let mol = Molecule::from_smiles(smiles).unwrap();
        let shift = |nucleus| predict_chemical_shifts_for_nucleus(&mol, nucleus)[0].shift_ppm;
        assert_eq!(shift(a), shift(b));
    }
}
