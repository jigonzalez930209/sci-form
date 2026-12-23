//! Natural Population Analysis (NPA) and Natural Bond Orbital (NBO) analysis.
//!
//! NPA provides basis-independent atomic charges by constructing Natural
//! Atomic Orbitals (NAOs) that diagonalize the on-atom density blocks.
//! NBO extends this to identify Lewis structure bonding patterns.
//!
//! Reference: Reed, A. E.; Weinstock, R. B.; Weinhold, F.
//! "Natural population analysis." JCP 83 (1985): 735.

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

/// Natural Population Analysis result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NpaResult {
    /// Natural charges per atom (e).
    pub natural_charges: Vec<f64>,
    /// Natural electron configuration per atom (s, p, d contributions).
    pub natural_config: Vec<NaturalConfig>,
    /// Total Rydberg population (electron count in diffuse/Rydberg NAOs).
    pub rydberg_population: f64,
}

/// Natural electron configuration for one atom.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NaturalConfig {
    /// Atom index.
    pub atom_index: usize,
    /// Element atomic number.
    pub element: u8,
    /// s-orbital population.
    pub s_pop: f64,
    /// p-orbital population.
    pub p_pop: f64,
    /// d-orbital population.
    pub d_pop: f64,
    /// Total natural population.
    pub total: f64,
}

/// Natural Bond Orbital result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NboResult {
    /// NPA charges.
    pub npa: NpaResult,
    /// Lewis-structure bond orbitals.
    pub bond_orbitals: Vec<NboBond>,
    /// Lone pair orbitals.
    pub lone_pairs: Vec<NboLonePair>,
    /// Percentage of electrons in the natural Lewis structure.
    pub lewis_population_pct: f64,
}

/// An NBO bonding orbital.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NboBond {
    /// Atom A index.
    pub atom_a: usize,
    /// Atom B index.
    pub atom_b: usize,
    /// Occupancy (ideally ~2.0).
    pub occupancy: f64,
    /// Polarization coefficient on A.
    pub coeff_a: f64,
    /// Polarization coefficient on B.
    pub coeff_b: f64,
    /// Bond type: "sigma", "pi", "delta".
    pub bond_type: String,
}

/// An NBO lone pair orbital.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NboLonePair {
    /// Atom index.
    pub atom_index: usize,
    /// Occupancy (ideally ~2.0).
    pub occupancy: f64,
    /// Orbital type: "s", "p", "sp", "sp2", "sp3".
    pub orbital_type: String,
}

/// Compute Natural Population Analysis from density and overlap matrices.
///
/// The NPA algorithm:
/// 1. Take the density matrix D = C·n·C^T
/// 2. Orthogonalize the basis symmetrically: P = S^{1/2}·D·S^{1/2}, so that the
///    populations add up to the number of electrons
/// 3. Diagonalize the block P_AA of each atom to get its natural occupancies
/// 4. Sum the occupancies per atom → natural charges
///
/// The charges are relative to the full nuclear charge when the density holds
/// all the electrons, and to the core charge when it only holds the valence
/// ones (EHT and other valence-only bases).
///
/// The interface carries no angular momentum per basis function, so
/// `s_pop`/`p_pop`/`d_pop` are assigned by filling order and are approximate;
/// `total` is exact.
pub fn compute_npa(
    elements: &[u8],
    overlap: &DMatrix<f64>,
    density: &DMatrix<f64>,
    basis_atom_map: &[usize],
) -> Result<NpaResult, String> {
    let n_atoms = elements.len();
    let n_basis = overlap.nrows();

    if density.nrows() != n_basis || density.ncols() != n_basis {
        return Err("Density matrix dimension mismatch".to_string());
    }
    if basis_atom_map.len() != n_basis {
        return Err("basis_atom_map length must match basis size".to_string());
    }
    if let Some((mu, &atom)) = basis_atom_map
        .iter()
        .enumerate()
        .find(|(_, &atom)| atom >= n_atoms)
    {
        return Err(format!(
            "basis_atom_map[{}] = {} references an atom outside 0..{}",
            mu, atom, n_atoms
        ));
    }

    // Steps 1-2: density in the symmetrically orthogonalized basis.
    let d_orth = orthogonal_density(overlap, density);
    let valence_only = is_valence_only(elements, d_orth.trace());

    // Step 3: Compute per-atom natural populations
    let mut natural_charges = vec![0.0; n_atoms];
    let mut natural_configs = Vec::with_capacity(n_atoms);
    let mut total_rydberg = 0.0;

    for atom in 0..n_atoms {
        // Find basis functions on this atom
        let atom_basis: Vec<usize> = (0..n_basis)
            .filter(|&mu| basis_atom_map[mu] == atom)
            .collect();

        // Extract atomic density sub-block
        let n_atom_basis = atom_basis.len();
        if n_atom_basis == 0 {
            natural_configs.push(NaturalConfig {
                atom_index: atom,
                element: elements[atom],
                s_pop: 0.0,
                p_pop: 0.0,
                d_pop: 0.0,
                total: 0.0,
            });
            continue;
        }

        let mut d_aa = DMatrix::zeros(n_atom_basis, n_atom_basis);
        for (ii, &mu) in atom_basis.iter().enumerate() {
            for (jj, &nu) in atom_basis.iter().enumerate() {
                d_aa[(ii, jj)] = d_orth[(mu, nu)];
            }
        }

        // Diagonalize atomic block → pre-NAO occupancies
        let eigen_aa = nalgebra::SymmetricEigen::new(d_aa);
        let total_pop: f64 = eigen_aa.eigenvalues.iter().sum();

        // Classify occupancies by angular momentum (simplified)
        let z = elements[atom];
        let shells = Shells::of(z);
        let (populations, rydberg) = shells.classify(eigen_aa.eigenvalues.as_slice(), valence_only);
        let [s_pop, p_pop, d_pop] = populations;
        total_rydberg += rydberg;

        let reference = if valence_only {
            shells.valence_electrons
        } else {
            z as usize
        };
        natural_charges[atom] = reference as f64 - total_pop;

        natural_configs.push(NaturalConfig {
            atom_index: atom,
            element: z,
            s_pop,
            p_pop,
            d_pop,
            total: total_pop,
        });
    }

    Ok(NpaResult {
        natural_charges,
        natural_config: natural_configs,
        rydberg_population: total_rydberg,
    })
}

/// Compute NBO analysis (NPA + bond/lone-pair identification).
///
/// Starting from NPA results, identifies Lewis-structure bonding patterns
/// by analyzing the inter-atomic density blocks.
pub fn compute_nbo(
    elements: &[u8],
    overlap: &DMatrix<f64>,
    density: &DMatrix<f64>,
    basis_atom_map: &[usize],
    bonds: &[(usize, usize)],
) -> Result<NboResult, String> {
    let npa = compute_npa(elements, overlap, density, basis_atom_map)?;
    let n_basis = overlap.nrows();

    // Work on the orthogonalized density and remove every orbital once it is
    // assigned, so that no electron is counted twice.
    let mut p = orthogonal_density(overlap, density);
    let valence_only = is_valence_only(elements, p.trace());
    let functions_of = |atom: usize| -> Vec<usize> {
        (0..n_basis)
            .filter(|&mu| basis_atom_map[mu] == atom)
            .collect()
    };
    let mut bond_orbitals = Vec::new();
    let mut lone_pairs = Vec::new();
    let mut core_population = 0.0;

    // One-center orbitals: the core first, then the lone pairs.
    for (atom, &z) in elements.iter().enumerate() {
        let indices = functions_of(atom);
        let n_core = if valence_only {
            0
        } else {
            Shells::of(z).core.iter().map(|&(_, count)| count).sum()
        };
        let mut found = 0;
        for (k, (occupancy, vector)) in block_orbitals(&p, &indices).into_iter().enumerate() {
            if k < n_core {
                core_population += occupancy;
            } else if occupancy > 1.9 {
                let orbital_type = match (indices.len(), found) {
                    (1, _) => "s",
                    (_, 0) => "sp",
                    _ => "p",
                };
                found += 1;
                lone_pairs.push(NboLonePair {
                    atom_index: atom,
                    occupancy,
                    orbital_type: orbital_type.to_string(),
                });
            } else {
                break;
            }
            deplete(&mut p, &indices, occupancy, &vector);
        }
    }

    // Two-center orbitals of the remaining density.
    for &(a, b) in bonds {
        let mut indices = functions_of(a);
        let na = indices.len();
        indices.extend(functions_of(b));
        if na == 0 || na == indices.len() {
            continue;
        }
        for (k, (occupancy, vector)) in block_orbitals(&p, &indices).into_iter().enumerate() {
            if occupancy <= 1.5 {
                break;
            }
            let a_weight: f64 = vector.rows(0, na).norm_squared();
            bond_orbitals.push(NboBond {
                atom_a: a,
                atom_b: b,
                occupancy,
                coeff_a: a_weight.sqrt(),
                coeff_b: (1.0 - a_weight).max(0.0).sqrt(),
                // At most one σ bond joins a pair of atoms.
                bond_type: if k == 0 { "sigma" } else { "pi" }.to_string(),
            });
            deplete(&mut p, &indices, occupancy, &vector);
        }
    }

    // Lewis population percentage
    let total_electrons: f64 = npa.natural_config.iter().map(|c| c.total).sum();
    let lewis_pop: f64 = bond_orbitals.iter().map(|b| b.occupancy).sum::<f64>()
        + lone_pairs.iter().map(|l| l.occupancy).sum::<f64>()
        + core_population;
    let lewis_pct = if total_electrons > 0.0 {
        100.0 * lewis_pop / total_electrons
    } else {
        0.0
    };

    Ok(NboResult {
        npa,
        bond_orbitals,
        lone_pairs,
        lewis_population_pct: lewis_pct,
    })
}

/// Density in the Löwdin-orthogonalized basis, `S^{1/2}·D·S^{1/2}`.
fn orthogonal_density(overlap: &DMatrix<f64>, density: &DMatrix<f64>) -> DMatrix<f64> {
    let mut eigen = nalgebra::SymmetricEigen::new(overlap.clone());
    eigen
        .eigenvalues
        .apply(|value| *value = value.max(0.0).sqrt());
    let s_half = eigen.recompose();
    &s_half * density * &s_half
}

/// Whether `n_electrons` is closer to the number of valence electrons than to
/// the total number of electrons of the neutral molecule.
fn is_valence_only(elements: &[u8], n_electrons: f64) -> bool {
    let all: f64 = elements.iter().map(|&z| f64::from(z)).sum();
    let valence: f64 = elements
        .iter()
        .map(|&z| Shells::of(z).valence_electrons as f64)
        .sum();
    (n_electrons - valence).abs() < (n_electrons - all).abs()
}

/// Eigenpairs of a diagonal block of the density, most occupied first.
fn block_orbitals(p: &DMatrix<f64>, indices: &[usize]) -> Vec<(f64, nalgebra::DVector<f64>)> {
    let n = indices.len();
    let block = DMatrix::from_fn(n, n, |i, j| p[(indices[i], indices[j])]);
    let eigen = nalgebra::SymmetricEigen::new(block);
    let mut pairs: Vec<_> = (0..n)
        .map(|k| {
            (
                eigen.eigenvalues[k],
                eigen.eigenvectors.column(k).into_owned(),
            )
        })
        .collect();
    pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
    pairs
}

/// Remove `occupancy · |v⟩⟨v|` from the density.
fn deplete(p: &mut DMatrix<f64>, indices: &[usize], occupancy: f64, v: &nalgebra::DVector<f64>) {
    for (i, &mu) in indices.iter().enumerate() {
        for (j, &nu) in indices.iter().enumerate() {
            p[(mu, nu)] -= occupancy * v[i] * v[j];
        }
    }
}

/// Minimal-basis shells of an element as `(l, number of orbitals)`, in the
/// order of decreasing occupancy.
struct Shells {
    core: &'static [(usize, usize)],
    valence: &'static [(usize, usize)],
    valence_electrons: usize,
}

impl Shells {
    fn of(z: u8) -> Self {
        const S: (usize, usize) = (0, 1);
        const P: (usize, usize) = (1, 3);
        const D: (usize, usize) = (2, 5);
        let (core, valence): (&'static [_], &'static [_]) = match z {
            0..=2 => (&[], &[S]),
            3..=10 => (&[S], &[S, P]),
            11..=18 => (&[S, S, P], &[S, P]),
            19..=20 => (&[S, S, P, S, P], &[S, P]),
            21..=30 => (&[S, S, P, S, P], &[D, S, P]),
            31..=36 => (&[S, S, P, S, P, D], &[S, P]),
            37..=38 => (&[S, S, P, S, P, D, S, P], &[S, P]),
            39..=48 => (&[S, S, P, S, P, D, S, P], &[D, S, P]),
            49..=54 => (&[S, S, P, S, P, D, S, P, D], &[S, P]),
            _ => (&[], &[S, P, D]),
        };
        Self {
            core,
            valence,
            valence_electrons: crate::eht::atom_valence_electrons(z),
        }
    }

    /// Split occupancies into `[s, p, d]` populations and the rest (Rydberg).
    fn classify(&self, occupancies: &[f64], valence_only: bool) -> ([f64; 3], f64) {
        let mut sorted = occupancies.to_vec();
        sorted.sort_by(|a, b| b.total_cmp(a));
        let core = if valence_only { &[][..] } else { self.core };
        let order = core
            .iter()
            .chain(self.valence)
            .flat_map(|&(l, count)| std::iter::repeat_n(Some(l), count))
            .chain(std::iter::repeat(None));
        let mut populations = [0.0; 3];
        let mut rydberg = 0.0;
        for (occupancy, l) in sorted.into_iter().zip(order) {
            match l {
                Some(l) => populations[l] += occupancy,
                None => rydberg += occupancy,
            }
        }
        (populations, rydberg)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_npa_simple() {
        // 2-basis system: one function on each atom
        let elements = vec![1u8, 1];
        let overlap = DMatrix::from_row_slice(2, 2, &[1.0, 0.5, 0.5, 1.0]);
        let density = DMatrix::from_row_slice(2, 2, &[0.5, 0.4, 0.4, 0.5]);
        let basis_atom_map = vec![0, 1];

        let result = compute_npa(&elements, &overlap, &density, &basis_atom_map);
        assert!(result.is_ok());
        let npa = result.unwrap();
        assert_eq!(npa.natural_charges.len(), 2);
        // H2: symmetric → charges should be near zero
        assert!((npa.natural_charges[0] - npa.natural_charges[1]).abs() < 0.01);
    }

    #[test]
    fn shells_cover_the_minimal_basis() {
        let count = |z| {
            let shells = Shells::of(z);
            let total = |list: &[(usize, usize)]| list.iter().map(|s| s.1).sum::<usize>();
            (
                total(shells.core),
                total(shells.valence),
                shells.valence_electrons,
            )
        };
        assert_eq!(count(1), (0, 1, 1));
        assert_eq!(count(6), (1, 4, 4));
        assert_eq!(count(8), (1, 4, 6));
        assert_eq!(count(14), (5, 4, 4));
        assert_eq!(count(26), (9, 9, 8));
    }

    /// Water in the valence-only EHT basis: 8 electrons, polar O-H bonds, two
    /// lone pairs on oxygen.
    #[test]
    fn water_populations_add_up_to_the_valence_electrons() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let basis = crate::eht::basis::build_basis(&elements, &positions);
        let overlap = crate::eht::overlap::build_overlap_matrix(&basis);
        let eht = crate::eht::solve_eht(&elements, &positions, None).unwrap();
        let n = basis.len();
        let density = DMatrix::from_fn(n, n, |i, j| {
            2.0 * (0..4)
                .map(|mo| eht.coefficients[i][mo] * eht.coefficients[j][mo])
                .sum::<f64>()
        });
        let atoms: Vec<usize> = basis.iter().map(|orbital| orbital.atom_index).collect();
        let nbo = compute_nbo(&elements, &overlap, &density, &atoms, &[(0, 1), (0, 2)]).unwrap();
        let total: f64 = nbo.npa.natural_config.iter().map(|c| c.total).sum();
        assert!((total - 8.0).abs() < 1e-8, "{total} electrons");
        let q = &nbo.npa.natural_charges;
        assert!(q.iter().sum::<f64>().abs() < 1e-8, "{q:?}");
        assert!(q[0] < -0.1 && (q[1] - q[2]).abs() < 1e-8, "{q:?}");
        assert_eq!(nbo.bond_orbitals.len(), 2, "{nbo:?}");
        assert_eq!(nbo.lone_pairs.len(), 2, "{nbo:?}");
        let pct = nbo.lewis_population_pct;
        assert!(pct > 95.0 && pct < 100.0 + 1e-6, "{pct}%");
    }
}
