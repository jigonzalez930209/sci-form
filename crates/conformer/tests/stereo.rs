//! The stereochemistry a SMILES states, measured on the embedded coordinates.

use sci_form_conformer::conformer::generate_3d_conformer;
use sci_form_core::graph::Molecule;

type Point = [f64; 3];

fn embed(smiles: &str, seed: u64) -> Vec<Point> {
    let mol = Molecule::from_smiles(smiles).expect(smiles);
    let coords = generate_3d_conformer(&mol, seed).expect(smiles);
    (0..mol.graph.node_count())
        .map(|i| [0, 1, 2].map(|k| f64::from(coords[(i, k)])))
        .collect()
}

fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[test]
fn chiral_centres_have_the_hand_the_smiles_states() {
    // (SMILES, neighbours of the centre in written order, is `@@`). Implicit and bracket
    // hydrogens are numbered after the written atoms, in the order of their parents.
    let cases: &[(&str, [usize; 4], bool)] = &[
        ("C[C@H](N)C(=O)O", [0, 9, 2, 3], false),
        ("C[C@@H](N)C(=O)O", [0, 9, 2, 3], true),
        ("F[C@](Cl)(Br)I", [0, 2, 3, 4], false),
        ("F[C@@](Cl)(Br)I", [0, 2, 3, 4], true),
        // The centre opens the string: its hydrogen comes first.
        ("[C@@H](F)(Cl)Br", [4, 1, 2, 3], true),
        // A ring closure is written before the branch it is bonded after.
        ("[C@@]1(C)(F)CCCO1", [6, 1, 2, 3], true),
        ("O[C@H]1CCCC1", [0, 7, 5, 2], false),
    ];
    for &(smiles, neighbors, clockwise) in cases {
        for seed in 0..3 {
            let at = embed(smiles, 42 + seed);
            let first = at[neighbors[0]];
            let [b, c, d] = [1, 2, 3].map(|i| sub(at[neighbors[i]], first));
            let volume = dot(b, cross(c, d));
            assert_eq!(volume > 0.0, clockwise, "{smiles} seed {seed}: {volume}");
        }
    }
}

#[test]
fn double_bonds_keep_cis_and_trans() {
    // (SMILES, a dihedral a-b=c-d, whether a and d are on the same side)
    let cases: &[(&str, [usize; 4], bool)] = &[
        ("F/C=C/F", [0, 1, 2, 3], false),
        ("F/C=C\\F", [0, 1, 2, 3], true),
        ("F\\C=C\\F", [0, 1, 2, 3], false),
        // Written after its carbon, the same mark means the opposite side.
        ("C(/F)=C/F", [1, 0, 2, 3], true),
        ("C/C=C/C", [0, 1, 2, 3], false),
        ("C/C=C\\C", [0, 1, 2, 3], true),
        // The marked chlorine is not the higher priority on its end.
        ("Cl/C(F)=C(/Br)I", [0, 1, 3, 4], false),
        ("OC(=O)/C=C\\C(=O)O", [1, 3, 4, 5], true),
    ];
    for &(smiles, [a, b, c, d], together) in cases {
        for seed in 0..5 {
            let at = embed(smiles, 42 + seed);
            let axis = sub(at[c], at[b]);
            let side = dot(
                cross(sub(at[a], at[b]), axis),
                cross(sub(at[d], at[c]), axis),
            );
            assert_eq!(side > 0.0, together, "{smiles} seed {seed}");
        }
    }
}
