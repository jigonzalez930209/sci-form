//! Extended-Connectivity Fingerprints (ECFP / Morgan fingerprints).
//!
//! Circular fingerprints of Rogers & Hahn (2010) with the invariants, the hash and
//! the removal of repeated environments of RDKit's Morgan fingerprint, so that the
//! bits are the same as those of its `GetMorganGenerator(radius, fpSize)`:
//! 1. Hash of each heavy atom: element, degree, hydrogens, charge, ring
//! 2. Combine it with those of its neighbours, up to a given radius
//! 3. Fold into a fixed-length bit vector

use crate::graph::{BondOrder, Isotopes, Molecule};
use petgraph::graph::{EdgeIndex, NodeIndex};
use petgraph::visit::EdgeRef;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeSet, HashSet};

/// An ECFP fingerprint represented as a set of on-bits in a folded bit vector.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ECFPFingerprint {
    /// Number of bits in the fingerprint.
    pub n_bits: usize,
    /// Set of on-bit positions.
    pub on_bits: BTreeSet<usize>,
    /// Radius used for generation.
    pub radius: usize,
    /// Raw feature identifiers (before folding).
    pub raw_features: Vec<u64>,
}

impl ECFPFingerprint {
    /// Get the density (fraction of on-bits).
    pub fn density(&self) -> f64 {
        self.on_bits.len() as f64 / self.n_bits as f64
    }

    /// Convert to a dense bit vector.
    pub fn to_bitvec(&self) -> Vec<bool> {
        let mut bv = vec![false; self.n_bits];
        for &bit in &self.on_bits {
            bv[bit] = true;
        }
        bv
    }
}

/// `boost::hash_combine` on 32 bits, as RDKit uses it.
fn hash_combine(seed: u32, value: u32) -> u32 {
    seed ^ value
        .wrapping_add(0x9e37_79b9)
        .wrapping_add(seed << 6)
        .wrapping_add(seed >> 2)
}

fn hash_all(values: impl IntoIterator<Item = u32>) -> u32 {
    values.into_iter().fold(0, hash_combine)
}

/// Difference between the mass of an isotope and the atomic weight of its element,
/// without the decimals.
fn mass_difference(element: u8, mass_number: Option<u16>) -> i32 {
    #[rustfmt::skip]
    const WEIGHTS: [f64; 118] = [1.008, 4.003, 6.941, 9.012, 10.812, 12.011, 14.007, 15.999, 18.998, 20.18, 22.99, 24.305, 26.982, 28.086, 30.974, 32.067, 35.453, 39.948, 39.098, 40.078, 44.956, 47.867, 50.944, 51.996, 54.938, 55.845, 58.933, 58.693, 63.546, 65.39, 69.723, 72.61, 74.922, 78.96, 79.904, 83.8, 85.468, 87.62, 88.906, 91.224, 92.906, 95.94, 98.0, 101.07, 102.906, 106.42, 107.868, 112.412, 114.818, 118.711, 121.76, 127.6, 126.904, 131.29, 132.905, 137.328, 138.906, 140.116, 140.908, 144.24, 145.0, 150.36, 151.964, 157.25, 158.925, 162.5, 164.93, 167.26, 168.934, 173.04, 174.967, 178.49, 180.948, 183.84, 186.207, 190.23, 192.217, 195.078, 196.967, 200.59, 204.383, 207.2, 208.98, 209.0, 210.0, 222.0, 223.0, 226.0, 227.0, 232.038, 231.036, 238.029, 237.0, 244.0, 243.0, 247.0, 247.0, 251.0, 252.0, 257.0, 258.0, 259.0, 262.0, 267.0, 268.0, 269.0, 270.0, 269.0, 278.0, 281.0, 281.0, 285.0, 284.0, 289.0, 288.0, 293.0, 292.0, 294.0];
    /// Natural isotopes and common radioactive labels whose mass defect takes the
    /// difference past an integer: element, mass number, difference.
    #[rustfmt::skip]
    const BY_DEFECT: &[(u8, u16, i32)] = &[(1,2,1),(1,3,2),(2,3,0),(6,11,0),(15,32,0),(15,33,1),(21,46,0),(21,47,1),(24,50,-2),(24,51,-1),(24,53,0),(24,54,1),(34,73,-6),(34,74,-5),(34,75,-4),(34,76,-3),(34,77,-2),(34,78,-1),(34,80,0),(34,82,2),(42,92,-4),(42,94,-2),(42,95,-1),(42,97,0),(42,98,1),(42,99,2),(42,100,3),(43,99,0),(45,105,1),(63,151,-1),(63,153,0),(65,149,-10),(71,176,0),(71,177,1),(73,180,-1),(85,211,0),(88,223,-2),(89,225,-1),(92,234,-3),(92,235,-2)];
    let Some(mass) = mass_number else { return 0 };
    if let Some(&(.., difference)) = BY_DEFECT.iter().find(|x| (x.0, x.1) == (element, mass)) {
        return difference;
    }
    let weight = WEIGHTS.get(usize::from(element).wrapping_sub(1));
    weight.map_or(0, |w| (f64::from(mass) - w) as i32)
}

/// Metals that RDKit lets accept a dative bond.
fn is_metal(element: u8) -> bool {
    !matches!(element, 0..=2 | 5..=10 | 14..=18 | 33..=36 | 52..=54 | 85 | 86)
}

/// Bonds from the lone pair of a neutral atom that already has all its bonds, such as
/// the nitrogen of an amine on platinum. RDKit gives them a type of their own.
fn dative_bonds(mol: &Molecule) -> BTreeSet<EdgeIndex> {
    let mut dative = BTreeSet::new();
    if !mol.graph.node_weights().any(|a| is_metal(a.element)) {
        return dative;
    }
    let kekule = super::aromaticity::kekulized(mol);
    let graph = kekule.as_ref().map_or(&mol.graph, |m| &m.graph);
    let mut accepted = vec![0usize; graph.node_count()];
    for atom in graph.node_indices() {
        let data = &graph[atom];
        // The highest valence of the neutral element with as many electrons.
        let most = match i32::from(data.element) - i32::from(data.formal_charge) {
            6 => 4,
            7 => 3,
            8 => 2,
            9 | 17 | 35 => 1,
            10 | 18 | 36 => 0,
            15 => 5,
            16 => 6,
            _ => continue,
        };
        let valence: i32 = graph
            .edges(atom)
            .map(|e| match e.weight().order {
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                _ => 1,
            })
            .sum();
        if is_metal(data.element) || valence <= most {
            continue;
        }
        let metals = graph
            .edges(atom)
            .filter(|e| is_metal(graph[e.target()].element));
        let best = metals.min_by_key(|e| {
            let metal = e.target();
            let element = graph[metal].element;
            (accepted[metal.index()], std::cmp::Reverse(element))
        });
        if let Some(bond) = best {
            accepted[bond.target().index()] += 1;
            dative.insert(bond.id());
        }
    }
    dative
}

/// A hydrogen counted on its heavy atom instead of being an atom of its own.
fn is_implicit(mol: &Molecule, isotopes: &Isotopes, atom: NodeIndex) -> bool {
    let mut neighbors = mol.graph.neighbors(atom);
    isotopes.is_implicit_hydrogen(mol, atom)
        && matches!((neighbors.next(), neighbors.next()), (Some(n), None) if mol.graph[n].element != 1)
}

/// Hash of element, degree, hydrogens, charge, isotope and ring membership.
fn atom_invariant(mol: &Molecule, isotopes: &Isotopes, atom: NodeIndex, in_ring: bool) -> u32 {
    let data = &mol.graph[atom];
    let neighbors = mol.graph.neighbors(atom);
    let hydrogens = neighbors.filter(|&n| mol.graph[n].element == 1).count();
    let mut parts = vec![
        u32::from(data.element),
        mol.graph.edges(atom).count() as u32,
        hydrogens as u32,
        i32::from(data.formal_charge) as u32,
        mass_difference(data.element, isotopes.get(atom)) as u32,
    ];
    if in_ring {
        parts.push(1);
    }
    hash_all(parts)
}

/// Compute ECFP fingerprint for a molecule.
///
/// The bits are those of RDKit's Morgan fingerprint with its default options.
/// Like it, stereochemistry is not included. A [`Molecule`] does not know its isotopes:
/// see [`compute_ecfp_with_isotopes`].
///
/// # Arguments
/// - `mol`: parsed molecular graph
/// - `radius`: maximum radius (ECFP4 = radius 2, ECFP6 = radius 3)
/// - `n_bits`: bit vector length (typically 1024 or 2048)
///
/// # Returns
/// `ECFPFingerprint` with on-bits and raw features.
pub fn compute_ecfp(mol: &Molecule, radius: usize, n_bits: usize) -> ECFPFingerprint {
    compute_ecfp_with_isotopes(mol, &Isotopes::new(), radius, n_bits)
}

/// [`compute_ecfp`] for a molecule whose atoms carry `isotopes`.
pub fn compute_ecfp_with_isotopes(
    mol: &Molecule,
    isotopes: &Isotopes,
    radius: usize,
    n_bits: usize,
) -> ECFPFingerprint {
    let n_bits = n_bits.max(64);
    let dative = dative_bonds(mol);
    // RDKit does not count the rings that a dative bond closes.
    let in_ring = if dative.is_empty() {
        crate::graph::atoms_in_rings(mol)
    } else {
        let mut covalent = mol.clone();
        covalent
            .graph
            .retain_edges(|_, bond| !dative.contains(&bond));
        crate::graph::atoms_in_rings(&covalent)
    };
    let atoms: Vec<NodeIndex> = mol
        .graph
        .node_indices()
        .filter(|&atom| !is_implicit(mol, isotopes, atom))
        .collect();
    let mut invariants = vec![0u32; mol.graph.node_count()];
    for &atom in &atoms {
        invariants[atom.index()] = atom_invariant(mol, isotopes, atom, in_ring[atom.index()]);
    }
    let mut features: Vec<u32> = atoms.iter().map(|a| invariants[a.index()]).collect();

    // The bonds that the environment of each atom covers. An environment that covers
    // the same bonds as an earlier one adds nothing, and its atom stops growing.
    // Sorted lists.
    let mut covered: Vec<Vec<usize>> = vec![Vec::new(); mol.graph.node_count()];
    let mut known: HashSet<Vec<usize>> = HashSet::new();
    let mut growing = atoms;
    for layer in 0..radius {
        // As in RDKit, an atom that no longer grows counts as 0 for its neighbours.
        let mut next = vec![0u32; invariants.len()];
        let mut next_covered = covered.clone();
        let mut environments = Vec::new();
        for &atom in &growing {
            let bonds: Vec<_> = mol
                .graph
                .edges(atom)
                .filter(|e| !is_implicit(mol, isotopes, e.target()))
                .collect();
            if bonds.is_empty() {
                continue;
            }
            let mut around: Vec<(u32, u32)> = Vec::with_capacity(bonds.len());
            for bond in bonds {
                let other = bond.target().index();
                next_covered[atom.index()].push(bond.id().index());
                next_covered[atom.index()].extend_from_slice(&covered[other]);
                // RDKit's numbers for the bond types.
                let order = match bond.weight().order {
                    _ if dative.contains(&bond.id()) => 17,
                    BondOrder::Single => 1,
                    BondOrder::Double => 2,
                    BondOrder::Triple => 3,
                    BondOrder::Aromatic => 12,
                    BondOrder::Unknown => 0,
                };
                around.push((order, invariants[other]));
            }
            next_covered[atom.index()].sort_unstable();
            next_covered[atom.index()].dedup();
            around.sort_unstable();
            let own = hash_combine(layer as u32, invariants[atom.index()]);
            let hash = around.into_iter().fold(own, |seed, (order, neighbor)| {
                hash_combine(seed, hash_all([order, neighbor]))
            });
            next[atom.index()] = hash;
            environments.push((next_covered[atom.index()].clone(), hash, atom));
        }
        environments.sort_unstable();
        growing.clear();
        for (bonds, hash, atom) in environments {
            if known.insert(bonds) {
                features.push(hash);
                growing.push(atom);
            }
        }
        if growing.is_empty() {
            break;
        }
        invariants = next;
        covered = next_covered;
    }

    ECFPFingerprint {
        n_bits,
        on_bits: features.iter().map(|&f| f as usize % n_bits).collect(),
        radius,
        raw_features: features.into_iter().map(u64::from).collect(),
    }
}

/// Minimum folded fingerprint width.
pub const MIN_ECFP_BITS: usize = 64;
/// Maximum folded fingerprint width (1,048,576 bits).
pub const MAX_ECFP_BITS: usize = 1 << 20;
/// Maximum Morgan refinement radius accepted by the public entry points.
pub const MAX_ECFP_RADIUS: usize = 100;

/// Validate the public ECFP controls.
///
/// # Errors
///
/// Returns a message when `radius > 100`, `n_bits < 64`, or
/// `n_bits > 1,048,576`.
pub fn validate_ecfp_params(radius: usize, n_bits: usize) -> Result<(), String> {
    if radius > MAX_ECFP_RADIUS {
        return Err(format!(
            "radius must be <= {MAX_ECFP_RADIUS} (got {radius})"
        ));
    }
    if n_bits < MIN_ECFP_BITS {
        return Err(format!("n_bits must be >= {MIN_ECFP_BITS} (got {n_bits})"));
    }
    if n_bits > MAX_ECFP_BITS {
        return Err(format!("n_bits must be <= {MAX_ECFP_BITS} (got {n_bits})"));
    }
    Ok(())
}

/// Tanimoto similarity with fingerprint compatibility checks.
///
/// # Errors
///
/// Returns a message when the fingerprints use different radii or widths, or
/// when a fingerprint is malformed (width outside the public range or an
/// on-bit outside `0..n_bits`).
pub fn try_compute_tanimoto(fp1: &ECFPFingerprint, fp2: &ECFPFingerprint) -> Result<f64, String> {
    if fp1.n_bits != fp2.n_bits {
        return Err(format!(
            "cannot compare fingerprints with different n_bits: {} vs {}",
            fp1.n_bits, fp2.n_bits
        ));
    }
    if fp1.radius != fp2.radius {
        return Err(format!(
            "cannot compare fingerprints with different radii: {} vs {}",
            fp1.radius, fp2.radius
        ));
    }
    validate_ecfp_params(fp1.radius, fp1.n_bits)?;
    for (label, fp) in [("fp1", fp1), ("fp2", fp2)] {
        if let Some(&bit) = fp.on_bits.iter().find(|&&bit| bit >= fp.n_bits) {
            return Err(format!(
                "{label} has an on-bit {bit} outside 0..{}",
                fp.n_bits
            ));
        }
    }
    Ok(compute_tanimoto(fp1, fp2))
}

/// Compute ECFP fingerprints for a batch of molecules in parallel.
///
/// Uses rayon when the `parallel` feature is enabled.
pub fn compute_ecfp_batch(mols: &[Molecule], radius: usize, n_bits: usize) -> Vec<ECFPFingerprint> {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        mols.par_iter()
            .map(|mol| compute_ecfp(mol, radius, n_bits))
            .collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        mols.iter()
            .map(|mol| compute_ecfp(mol, radius, n_bits))
            .collect()
    }
}

/// Compute the Tanimoto similarity between two ECFP fingerprints.
///
/// $$T(A,B) = \frac{|A \cap B|}{|A \cup B|}$$
///
/// Returns a value in [0.0, 1.0] where 1.0 = identical fingerprints.
pub fn compute_tanimoto(fp1: &ECFPFingerprint, fp2: &ECFPFingerprint) -> f64 {
    let intersection = fp1.on_bits.intersection(&fp2.on_bits).count();
    let union = fp1.on_bits.union(&fp2.on_bits).count();

    if union == 0 {
        return 1.0; // both empty
    }

    intersection as f64 / union as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bits_are_those_of_rdkit() {
        // GetMorganGenerator(radius=2, fpSize=2048)
        for (smiles, bits) in [
            ("CCO", vec![80, 222, 294, 807, 1057, 1410]),
            ("c1ccccc1", vec![389, 1088, 1873]),
            (
                "CC(=O)Oc1ccccc1C(=O)O",
                vec![
                    389, 456, 650, 695, 807, 909, 1017, 1035, 1047, 1057, 1088, 1199, 1380, 1410,
                    1447, 1468, 1616, 1729, 1750, 1775, 1873, 1917, 1970, 1991,
                ],
            ),
            (
                "C[N+](C)(C)CC([O-])=O",
                vec![
                    80, 319, 414, 511, 628, 650, 715, 785, 807, 1057, 1226, 1402, 1546, 1592, 1917,
                ],
            ),
        ] {
            let fp = compute_ecfp(&Molecule::from_smiles(smiles).unwrap(), 2, 2048);
            assert_eq!(fp.on_bits.into_iter().collect::<Vec<_>>(), bits, "{smiles}");
        }
    }

    #[test]
    fn isotopes_and_dative_bonds_match_rdkit() {
        for (smiles, bits) in [
            ("[2H]C", vec![1250, 1264, 1643]),
            ("[13CH4]", vec![1264]),
            ("[81Br]C", vec![729, 1057, 1117]),
            (
                "[Pt]1(NCCN1(C)C)(Cl)Cl",
                vec![
                    80, 195, 200, 511, 562, 598, 657, 667, 775, 1044, 1057, 1152, 1196, 1244, 1484,
                    1683, 1816, 1996,
                ],
            ),
        ] {
            let fp = crate::compute_ecfp(smiles, 2, 2048).unwrap();
            assert_eq!(fp.on_bits.into_iter().collect::<Vec<_>>(), bits, "{smiles}");
        }
    }

    #[test]
    fn ring_membership_matches_the_search_per_atom() {
        for smiles in [
            "CCO",
            "C1CC1CCC1CCCCCCCCCCC1",
            "c1ccc2ccccc2c1-c1ccccc1",
            "C1CC2CCC1C2.CC",
        ] {
            let mol = Molecule::from_smiles_all(smiles).unwrap();
            let each: Vec<bool> = mol
                .graph
                .node_indices()
                .map(|a| crate::graph::atom_in_ring(&mol, a))
                .collect();
            assert_eq!(crate::graph::atoms_in_rings(&mol), each, "{smiles}");
        }
    }

    #[test]
    fn ecfp_params_and_tanimoto_compatibility_are_validated() {
        assert!(validate_ecfp_params(2, 1024).is_ok());
        assert!(validate_ecfp_params(0, 64).is_ok());
        assert!(validate_ecfp_params(101, 1024).is_err());
        assert!(validate_ecfp_params(2, 63).is_err());
        assert!(validate_ecfp_params(2, MAX_ECFP_BITS + 1).is_err());

        let mol = Molecule::from_smiles("CCO").unwrap();
        let small = compute_ecfp(&mol, 2, 1024);
        let large = compute_ecfp(&mol, 2, 2048);
        assert!(try_compute_tanimoto(&small, &small).is_ok());
        assert!(try_compute_tanimoto(&small, &large).is_err());
        let wider_radius = compute_ecfp(&mol, 3, 1024);
        assert!(try_compute_tanimoto(&small, &wider_radius).is_err());

        let mut malformed = small.clone();
        malformed.on_bits.insert(1024);
        assert!(try_compute_tanimoto(&malformed, &small).is_err());

        assert!(crate::compute_ecfp("", 2, 1024).is_err());
        assert!(crate::compute_ecfp("CCO", 101, 1024).is_err());
        assert!(crate::compute_ecfp("CCO", 2, 63).is_err());
        assert!(crate::compute_ecfp_batch(&["CCO"], 2, 63).is_err());
        assert!(crate::compute_ecfp_batch(&[""], 2, 1024).is_err());
    }

    #[test]
    fn test_ecfp_benzene() {
        let mol = Molecule::from_smiles("c1ccccc1").unwrap();
        let fp = compute_ecfp(&mol, 2, 1024);

        assert_eq!(fp.n_bits, 1024);
        assert_eq!(fp.radius, 2);
        assert!(!fp.on_bits.is_empty(), "Benzene should have on-bits");
        assert!(fp.density() > 0.0 && fp.density() < 1.0);
    }

    #[test]
    fn test_self_similarity() {
        let mol = Molecule::from_smiles("CCO").unwrap();
        let fp = compute_ecfp(&mol, 2, 1024);
        let tanimoto = compute_tanimoto(&fp, &fp);
        assert!(
            (tanimoto - 1.0).abs() < 1e-10,
            "Self-similarity should be 1.0, got {}",
            tanimoto
        );
    }

    #[test]
    fn test_tanimoto_similar_molecules() {
        let benzene = Molecule::from_smiles("c1ccccc1").unwrap();
        let toluene = Molecule::from_smiles("Cc1ccccc1").unwrap();
        let fp1 = compute_ecfp(&benzene, 2, 2048);
        let fp2 = compute_ecfp(&toluene, 2, 2048);
        let tanimoto = compute_tanimoto(&fp1, &fp2);

        // RDKit's value.
        assert!((tanimoto - 3.0 / 11.0).abs() < 1e-12, "{tanimoto}");
    }

    #[test]
    fn test_tanimoto_dissimilar_molecules() {
        let benzene = Molecule::from_smiles("c1ccccc1").unwrap();
        let hexane = Molecule::from_smiles("CCCCCC").unwrap();
        let fp1 = compute_ecfp(&benzene, 2, 2048);
        let fp2 = compute_ecfp(&hexane, 2, 2048);
        let tanimoto = compute_tanimoto(&fp1, &fp2);

        // Dissimilar molecules should have lower Tanimoto
        assert!(
            tanimoto < 0.5,
            "Benzene-hexane similarity should be <0.5, got {}",
            tanimoto
        );
    }

    #[test]
    fn test_deterministic_fingerprint() {
        let mol = Molecule::from_smiles("CC(=O)O").unwrap();
        let fp1 = compute_ecfp(&mol, 2, 1024);
        let fp2 = compute_ecfp(&mol, 2, 1024);
        assert_eq!(fp1.on_bits, fp2.on_bits, "ECFP should be deterministic");
        assert_eq!(fp1.raw_features, fp2.raw_features);
    }

    #[test]
    fn test_different_radii() {
        let mol = Molecule::from_smiles("c1ccc(O)cc1").unwrap();
        let fp2 = compute_ecfp(&mol, 1, 1024);
        let fp4 = compute_ecfp(&mol, 2, 1024);
        let fp6 = compute_ecfp(&mol, 3, 1024);

        // Higher radius should produce more features
        assert!(
            fp4.raw_features.len() >= fp2.raw_features.len(),
            "ECFP4 should have >= features than ECFP2"
        );
        assert!(
            fp6.raw_features.len() >= fp4.raw_features.len(),
            "ECFP6 should have >= features than ECFP4"
        );
    }
}
