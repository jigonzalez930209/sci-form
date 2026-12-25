//! Generalized eigenproblem solver for EHT: HC = SCE.
//!
//! Uses Löwdin orthogonalization:
//! 1. Diagonalize S → eigenvalues λ, eigenvectors U
//! 2. Build S^{-1/2} = U diag(1/√λ) U^T
//! 3. Transform H' = S^{-1/2} H S^{-1/2}
//! 4. Diagonalize H' → eigenvalues E, eigenvectors C'
//! 5. Back-transform C = S^{-1/2} C'

use nalgebra::{DMatrix, DVector, SymmetricEigen};
use serde::{Deserialize, Serialize};

use super::params::{analyze_eht_support, EhtSupport};

fn default_energy_unit_ev() -> String {
    "eV".to_string()
}

/// Result of an EHT calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EhtResult {
    /// Energy unit for all energy fields (`"eV"`).
    #[serde(default = "default_energy_unit_ev")]
    pub energy_unit: String,
    /// Orbital energies (eigenvalues) in eV, sorted ascending.
    pub energies: Vec<f64>,
    /// MO coefficient matrix C (rows = AO index, cols = MO index),
    /// dimensionless.
    /// Each column is one molecular orbital.
    pub coefficients: Vec<Vec<f64>>,
    /// Total number of valence electrons.
    pub n_electrons: usize,
    /// Index of the HOMO (0-based).
    pub homo_index: usize,
    /// Index of the LUMO (0-based).
    pub lumo_index: usize,
    /// HOMO energy in eV.
    pub homo_energy: f64,
    /// LUMO energy in eV.
    pub lumo_energy: f64,
    /// HOMO-LUMO gap in eV.
    pub gap: f64,
    /// Capability and confidence metadata for this element set.
    pub support: EhtSupport,
}

/// Solve the generalized eigenproblem HC = SCE using Löwdin orthogonalization.
///
/// Returns eigenvalues (sorted ascending) and the coefficient matrix C.
///
/// The eigenvalues are the orbital energies in eV (the Hamiltonian is built
/// from eV diagonal elements); the coefficient matrix is dimensionless.
pub fn solve_generalized_eigenproblem(
    h: &DMatrix<f64>,
    s: &DMatrix<f64>,
) -> (DVector<f64>, DMatrix<f64>) {
    let n = h.nrows();

    // Step 1: Diagonalize S
    let s_eigen = SymmetricEigen::new(s.clone());
    let s_vals = &s_eigen.eigenvalues;
    let s_vecs = &s_eigen.eigenvectors;

    // Step 2: Build S^{-1/2}
    let mut s_inv_sqrt_diag = DMatrix::zeros(n, n);
    for i in 0..n {
        let val = s_vals[i];
        if val > 1e-10 {
            s_inv_sqrt_diag[(i, i)] = 1.0 / val.sqrt();
        }
    }
    let s_inv_sqrt = s_vecs * &s_inv_sqrt_diag * s_vecs.transpose();

    // Step 3: Transform Hamiltonian: H' = S^{-1/2} H S^{-1/2}
    let h_prime = &s_inv_sqrt * h * &s_inv_sqrt;

    // Step 4: Diagonalize H'
    let h_eigen = SymmetricEigen::new(h_prime);
    let energies = h_eigen.eigenvalues.clone();
    let c_prime = h_eigen.eigenvectors.clone();

    // Step 5: Back-transform C = S^{-1/2} C'
    let c = &s_inv_sqrt * c_prime;

    // Sort by energy (ascending)
    let mut indices: Vec<usize> = (0..n).collect();
    indices.sort_by(|&a, &b| {
        energies[a]
            .partial_cmp(&energies[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut sorted_energies = DVector::zeros(n);
    let mut sorted_c = DMatrix::zeros(n, n);
    for (new_idx, &old_idx) in indices.iter().enumerate() {
        sorted_energies[new_idx] = energies[old_idx];
        for row in 0..n {
            sorted_c[(row, new_idx)] = c[(row, old_idx)];
        }
    }

    (sorted_energies, sorted_c)
}

/// Valence electron count used by the EHT basis and electron count.
///
/// Returns 0 for elements without EHT parameters. Transition metals follow
/// the periodic-table group convention used by
/// [`metal_fallback::valence_electrons`](super::metal_fallback::valence_electrons).
pub fn atom_valence_electrons(z: u8) -> usize {
    match z {
        1 => 1,             // H
        5 => 3,             // B
        6 => 4,             // C
        7 => 5,             // N
        8 => 6,             // O
        9 => 7,             // F
        14 => 4,            // Si
        15 => 5,            // P
        16 => 6,            // S
        17 => 7,            // Cl
        35 => 7,            // Br
        53 => 7,            // I
        21 | 39 => 3,       // group 3: Sc, Y
        22 | 40 | 72 => 4,  // group 4: Ti, Zr, Hf
        23 | 41 | 73 => 5,  // group 5: V, Nb, Ta
        24 | 42 | 74 => 6,  // group 6: Cr, Mo, W
        25 | 43 | 75 => 7,  // group 7: Mn, Tc, Re
        26 | 44 | 76 => 8,  // group 8: Fe, Ru, Os
        27 | 45 | 77 => 9,  // group 9: Co, Rh, Ir
        28 | 46 | 78 => 10, // group 10: Ni, Pd, Pt
        29 | 47 | 79 => 11, // group 11: Cu, Ag, Au
        30 | 48 | 80 => 12, // group 12: Zn, Cd, Hg
        z => super::metal_fallback::valence_electrons(z),
    }
}

/// Count valence electrons for a set of atomic numbers.
fn count_valence_electrons(elements: &[u8]) -> usize {
    elements.iter().map(|&z| atom_valence_electrons(z)).sum()
}

/// Rows of the MO matrix with a fixed orbital phase.
///
/// An eigenvector is defined up to its sign. The largest coefficient of every
/// orbital (the first one among equals) is made positive, so an isosurface at
/// a positive value does not appear or vanish with the eigensolver's choice.
fn coefficient_rows(c: &nalgebra::DMatrix<f64>) -> Vec<Vec<f64>> {
    let signs: Vec<f64> = c
        .column_iter()
        .map(|column| {
            let largest = column.amax();
            column
                .iter()
                .find(|value| value.abs() >= largest * (1.0 - 1e-6))
                .map_or(1.0, |value| if *value < 0.0 { -1.0 } else { 1.0 })
        })
        .collect();
    c.row_iter()
        .map(|row| row.iter().zip(&signs).map(|(v, s)| v * s).collect())
        .collect()
}

/// Validate the Wolfsberg-Helmholtz constant.
///
/// `None` selects the default 1.75. An explicit constant must be finite and
/// strictly positive: `NaN`/`Inf` propagate into every matrix element, and a
/// non-positive constant is unphysical and used to be silently accepted by the
/// Python binding while the WASM binding replaced it with the default.
fn validate_k(k: Option<f64>) -> Result<(), String> {
    if let Some(value) = k {
        if !value.is_finite() || value <= 0.0 {
            return Err(format!(
                "Wolfsberg-Helmholtz k must be finite and > 0 (got {value})"
            ));
        }
    }
    Ok(())
}

/// Run the full EHT calculation pipeline.
///
/// - `elements`: atomic numbers
/// - `positions`: Cartesian coordinates in Ångström
/// - `k`: Wolfsberg-Helmholtz constant (None = 1.75)
///
/// The orbital energies in the returned [`EhtResult`] are in eV.
///
/// # Errors
///
/// Returns `Err` if the geometry is invalid, if one of the elements has no
/// Extended Hückel parameter set (the support warnings are joined into the
/// error message), if no valence orbital could be built for the element
/// set, or if the basis is empty.
pub fn solve_eht(
    elements: &[u8],
    positions: &[[f64; 3]],
    k: Option<f64>,
) -> Result<EhtResult, String> {
    use super::basis::build_basis;
    use super::hamiltonian::build_hamiltonian;
    use super::overlap::build_overlap_matrix;

    validate_k(k)?;
    crate::validation::validate_molecular_geometry(elements, positions)?;

    let support = analyze_eht_support(elements);
    if !support.unsupported_elements.is_empty() {
        return Err(support.warnings.join(" "));
    }

    let basis = build_basis(elements, positions);
    if basis.is_empty() {
        return Err("No valence orbitals found for given elements".to_string());
    }

    let s = build_overlap_matrix(&basis);
    let h = build_hamiltonian(&basis, &s, k);
    let (energies, c) = solve_generalized_eigenproblem(&h, &s);

    let n_electrons = count_valence_electrons(elements);
    let n_orbitals = basis.len();

    // HOMO is the last occupied orbital (include SOMO for odd electrons)
    let n_occupied = n_electrons.div_ceil(2); // ceil division for odd-electron systems
    let homo_idx = if n_occupied > 0 && n_occupied <= n_orbitals {
        n_occupied - 1
    } else if n_orbitals > 0 {
        0
    } else {
        return Err("No orbitals in EHT basis".to_string());
    };
    let lumo_idx = if n_occupied < n_orbitals {
        n_occupied
    } else {
        homo_idx
    };

    let homo_energy = energies[homo_idx];
    let lumo_energy = energies[lumo_idx];

    // Convert nalgebra matrices to Vec<Vec<f64>>
    let coefficients = coefficient_rows(&c);

    Ok(EhtResult {
        energy_unit: default_energy_unit_ev(),
        energies: energies.iter().copied().collect(),
        coefficients,
        n_electrons,
        homo_index: homo_idx,
        lumo_index: lumo_idx,
        homo_energy,
        lumo_energy,
        gap: lumo_energy - homo_energy,
        support,
    })
}

/// Solve the EHT generalized eigenproblem with the randomized Nyström
/// backend.
///
/// This is the optional EHT backend promised by the RandNLA promotion
/// criteria: the Hamiltonian and overlap matrices are assembled exactly as in
/// [`solve_eht`], then the generalized eigenproblem is solved by
/// [`crate::rand_nla::solve_eht_randnla`]. The returned [`EhtResult`]
/// carries the usual orbital metadata and the [`RandNlaInfo`] records the
/// sketch rank, residual and whether the exact fallback fired.
///
/// The feature must be enabled (`beta-randnla`); callers that do not need the
/// randomized path should keep using [`solve_eht`].
///
/// # Errors
///
/// Same as [`solve_eht`], plus any error from the geometry/EHT basis setup.
pub fn solve_eht_randnla(
    elements: &[u8],
    positions: &[[f64; 3]],
    k: Option<f64>,
    config: &crate::rand_nla::RandNlaConfig,
) -> Result<(EhtResult, crate::rand_nla::RandNlaInfo), String> {
    use super::basis::build_basis;
    use super::hamiltonian::build_hamiltonian;
    use super::overlap::build_overlap_matrix;
    use crate::rand_nla::solve_eht_randnla_checked as solve_randnla;

    validate_k(k)?;
    crate::validation::validate_molecular_geometry(elements, positions)?;

    let support = analyze_eht_support(elements);
    if !support.unsupported_elements.is_empty() {
        return Err(support.warnings.join(" "));
    }

    let basis = build_basis(elements, positions);
    if basis.is_empty() {
        return Err("No valence orbitals found for given elements".to_string());
    }

    let s = build_overlap_matrix(&basis);
    let h = build_hamiltonian(&basis, &s, k);
    let (energies, c, info) = solve_randnla(&h, &s, config)?;

    let n_electrons = count_valence_electrons(elements);
    let n_orbitals = basis.len();
    let n_occupied = n_electrons.div_ceil(2);
    let homo_idx = if n_occupied > 0 && n_occupied <= n_orbitals {
        n_occupied - 1
    } else if n_orbitals > 0 {
        0
    } else {
        return Err("No orbitals in EHT basis".to_string());
    };
    let lumo_idx = if n_occupied < n_orbitals {
        n_occupied
    } else {
        homo_idx
    };
    let homo_energy = energies[homo_idx];
    let lumo_energy = energies[lumo_idx];
    let coefficients = coefficient_rows(&c);

    Ok((
        EhtResult {
            energy_unit: default_energy_unit_ev(),
            energies: energies.iter().copied().collect(),
            coefficients,
            n_electrons,
            homo_index: homo_idx,
            lumo_index: lumo_idx,
            homo_energy,
            lumo_energy,
            gap: lumo_energy - homo_energy,
            support,
        },
        info,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_wolfsberg_helmholtz_constant_is_validated() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        for k in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let err =
                solve_eht(&elements, &positions, Some(k)).expect_err("invalid k must be rejected");
            assert!(err.contains("Wolfsberg-Helmholtz"), "got {err}");
        }
        let default = solve_eht(&elements, &positions, None).unwrap();
        let explicit = solve_eht(&elements, &positions, Some(1.75)).unwrap();
        assert_eq!(default.gap, explicit.gap);
    }

    #[test]
    fn test_h2_two_eigenvalues() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        assert_eq!(result.energies.len(), 2);
        // Bonding orbital lower than anti-bonding
        assert!(result.energies[0] < result.energies[1]);
        // HOMO should be the bonding orbital (index 0)
        assert_eq!(result.homo_index, 0);
        assert_eq!(result.lumo_index, 1);
        assert!(result.gap > 0.0, "H2 HOMO-LUMO gap should be positive");
    }

    #[test]
    fn test_h2_energies_sorted() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        for i in 1..result.energies.len() {
            assert!(
                result.energies[i] >= result.energies[i - 1],
                "Energies not sorted: E[{}]={} < E[{}]={}",
                i,
                result.energies[i],
                i - 1,
                result.energies[i - 1]
            );
        }
    }

    #[test]
    fn test_h2_coefficients_shape() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        assert_eq!(result.coefficients.len(), 2);
        assert_eq!(result.coefficients[0].len(), 2);
    }

    #[test]
    fn test_h2o_six_orbitals() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        // O(2s,2px,2py,2pz) + 2×H(1s) = 6 basis functions
        assert_eq!(result.energies.len(), 6);
        // H2O: 8 valence electrons → 4 occupied orbitals → HOMO index 3
        assert_eq!(result.n_electrons, 8);
        assert_eq!(result.homo_index, 3);
        assert_eq!(result.lumo_index, 4);
    }

    #[test]
    fn test_h2o_gap_positive() {
        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        assert!(
            result.gap > 0.0,
            "H2O HOMO-LUMO gap = {} should be > 0",
            result.gap
        );
    }

    #[test]
    fn test_lowdin_preserves_orthogonality() {
        // After Löwdin: C^T S C should be identity
        use super::super::basis::build_basis;
        use super::super::hamiltonian::build_hamiltonian;
        use super::super::overlap::build_overlap_matrix;

        let elements = [8u8, 1, 1];
        let positions = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let basis = build_basis(&elements, &positions);
        let s = build_overlap_matrix(&basis);
        let h = build_hamiltonian(&basis, &s, None);
        let (_, c) = solve_generalized_eigenproblem(&h, &s);

        // C^T S C should be approximately identity
        let ct_s_c = c.transpose() * &s * &c;
        let n = ct_s_c.nrows();
        for i in 0..n {
            for j in 0..n {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!(
                    (ct_s_c[(i, j)] - expected).abs() < 1e-8,
                    "C^T S C[{},{}] = {}, expected {}",
                    i,
                    j,
                    ct_s_c[(i, j)],
                    expected,
                );
            }
        }
    }

    #[test]
    fn test_error_mismatched_arrays() {
        let elements = [1u8, 1];
        let positions = [[0.0, 0.0, 0.0]]; // Only 1 position for 2 elements
        assert!(solve_eht(&elements, &positions, None).is_err());
    }

    #[test]
    fn test_valence_electron_count() {
        assert_eq!(count_valence_electrons(&[1, 1]), 2); // H2
        assert_eq!(count_valence_electrons(&[8, 1, 1]), 8); // H2O
        assert_eq!(count_valence_electrons(&[6, 1, 1, 1, 1]), 8); // CH4
        assert_eq!(count_valence_electrons(&[7, 1, 1, 1]), 8); // NH3
    }

    #[test]
    fn test_valence_electron_count_transition_metals() {
        // 3d series
        assert_eq!(count_valence_electrons(&[21]), 3); // Sc group 3
        assert_eq!(count_valence_electrons(&[22]), 4); // Ti group 4
        assert_eq!(count_valence_electrons(&[26]), 8); // Fe group 8
        assert_eq!(count_valence_electrons(&[28]), 10); // Ni group 10
        assert_eq!(count_valence_electrons(&[29]), 11); // Cu group 11
        assert_eq!(count_valence_electrons(&[30]), 12); // Zn group 12
                                                        // 4d series
        assert_eq!(count_valence_electrons(&[39]), 3); // Y group 3
        assert_eq!(count_valence_electrons(&[46]), 10); // Pd group 10
        assert_eq!(count_valence_electrons(&[47]), 11); // Ag group 11
        assert_eq!(count_valence_electrons(&[48]), 12); // Cd group 12
                                                        // 5d series (Hf=72 is group 4, NOT group 3)
        assert_eq!(count_valence_electrons(&[72]), 4); // Hf group 4
        assert_eq!(count_valence_electrons(&[73]), 5); // Ta group 5
        assert_eq!(count_valence_electrons(&[74]), 6); // W group 6
        assert_eq!(count_valence_electrons(&[76]), 8); // Os group 8
        assert_eq!(count_valence_electrons(&[77]), 9); // Ir group 9
        assert_eq!(count_valence_electrons(&[78]), 10); // Pt group 10
        assert_eq!(count_valence_electrons(&[79]), 11); // Au group 11
        assert_eq!(count_valence_electrons(&[80]), 12); // Hg group 12
    }

    #[test]
    fn test_cisplatin_has_even_electron_count() {
        // Pt(10) + 2×Cl(7) + 2×N(5) + 6×H(1) = 40
        let elements = [78u8, 17, 17, 7, 7, 1, 1, 1, 1, 1, 1];
        assert_eq!(count_valence_electrons(&elements), 40);
    }

    #[test]
    fn test_transition_metal_support_metadata() {
        let elements = [26u8];
        let positions = [[0.0, 0.0, 0.0]];
        let result = solve_eht(&elements, &positions, None).unwrap();
        assert!(result.support.has_transition_metals);
        assert_eq!(result.support.provisional_elements, vec![26]);
        assert!(!result.support.warnings.is_empty());
    }

    #[test]
    fn test_unsupported_element_reports_capability_error() {
        let elements = [118u8];
        let positions = [[0.0, 0.0, 0.0]];
        let error = solve_eht(&elements, &positions, None).unwrap_err();
        assert!(error.contains("No EHT parameters are available"));
    }
}
