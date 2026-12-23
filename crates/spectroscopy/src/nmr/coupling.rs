//! J-coupling constant estimation via Karplus equation and topological rules.
//!
//! Implements ³J(H,H) prediction using the Karplus equation:
//! ³J = A cos²φ + B cosφ + C
//!
//! where φ is the H-C-C-H dihedral angle.

use serde::{Deserialize, Serialize};

/// A predicted spin-spin coupling constant.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JCoupling {
    /// First hydrogen atom index.
    pub h1_index: usize,
    /// Second hydrogen atom index.
    pub h2_index: usize,
    /// Coupling constant in Hz.
    pub j_hz: f64,
    /// Number of bonds separating the two H atoms.
    pub n_bonds: usize,
    /// Coupling type description.
    pub coupling_type: String,
}

// Karplus equation parameters for ³J(H,H)
// Standard Karplus: A=7.76, B=-1.10, C=1.40 (Altona & Sundaralingam, JACS 1972)
const KARPLUS_A: f64 = 7.76;
const KARPLUS_B: f64 = -1.10;
const KARPLUS_C: f64 = 1.40;

/// Karplus parameters for a specific coupling pathway.
///
/// The three coefficients parameterise the Karplus relation
/// `³J = a·cos²φ + b·cosφ + c` for a given H–X–Y–H pathway. `a`, `b` and
/// `c` all carry the unit of the resulting coupling constant, i.e. **Hz**;
/// `φ` is the torsion angle in **radians**.
///
/// The pathway-dependent values are tabulated in `get_karplus_params`:
/// H–C–C–H uses the Altona & Sundaralingam (1972) set, H–C–N–H the Bystrov
/// peptide set, H–C–O–H the glycosidic set and H–C–S–H the thiol set.
#[derive(Debug, Clone, Copy)]
pub struct KarplusParams {
    /// Quadratic coefficient of the cos²φ term, in **Hz**.
    pub a: f64,
    /// Linear coefficient of the cosφ term, in **Hz**.
    pub b: f64,
    /// Constant offset, in **Hz**.
    pub c: f64,
}

impl KarplusParams {
    /// Evaluate Karplus equation: ³J = A cos²φ + B cosφ + C
    pub fn evaluate(&self, phi_rad: f64) -> f64 {
        let cos_phi = phi_rad.cos();
        self.a * cos_phi * cos_phi + self.b * cos_phi + self.c
    }
}

// ─── Haasnoot–de Leeuw–Altona (HLA) refinement ──────────────────────────────
//
// Generalized Karplus equation for H-C-C-H:
//
//   ³J = P1 cos²φ + P2 cosφ + P3
//        + Σ_i Δχ_i [P4 + P5 cos²(ξ_i φ + P6 |Δχ_i|)]
//
// where Δχ_i are Huggins-scale electronegativity differences (relative to H)
// and ξ_i = +1 for a substituent anti to the coupled proton, −1 for gauche.
//
// Parameters fitted to the reference implementation (R. Stenutz's HLA
// calculator, implementing Haasnoot, de Leeuw, Altona, Tetrahedron 36 (1980)
// 2783) via `scripts/validation/oracle_hla.py`: the all-H baseline
// reproduces the reference curve to 3e-3 Hz and the single-substituent
// corrections to 0.5 Hz RMS (the reference switches to its pattern-specific
// equations C/D/E, whose difference from the general form is documented as
// small by the same source). The Δχ values recover the Huggins ordering
// (Si 0.0 < C/S 0.59 < N 1.26 < Cl 1.40 < O 1.92 < F 2.0).

/// HLA base coefficient P1: the quadratic (cos²φ) term, in **Hz**.
///
/// Part of the Haasnoot–de Leeuw–Altona generalised Karplus equation
/// `³J = P1 cos²φ + P2 cosφ + P3 + Σᵢ Δχᵢ [P4 + P5 cos²(ξᵢφ + P6·|Δχᵢ|)]`.
/// Fitted to the reference all-H curve (13.893 Hz).
pub const HLA_P1: f64 = 13.893;
/// HLA base coefficient P2: the linear (cosφ) term, in **Hz**.
///
/// Fitted to the reference all-H curve (−0.981 Hz).
pub const HLA_P2: f64 = -0.981;
/// HLA base coefficient P3: the constant offset, in **Hz**.
///
/// The reference all-H curve has no offset (0.0 Hz).
pub const HLA_P3: f64 = 0.0;
/// HLA substituent coefficient P4: the constant part of the Δχ correction, in **Hz**.
///
/// Multiplies the dimensionless Huggins electronegativity difference Δχ of
/// one substituent.
pub const HLA_P4: f64 = 0.637;
/// HLA substituent coefficient P5: the amplitude of the cos² phase term, in **Hz**.
///
/// Multiplies the dimensionless Huggins electronegativity difference Δχ of
/// one substituent.
pub const HLA_P5: f64 = -2.243;
/// HLA phase scale P6: the Δχ-dependent phase shift of the substituent
/// correction, in **degrees**.
///
/// The argument of the cosine is `ξᵢ·φ [deg] + P6·|Δχᵢ|`, so P6 sets how
/// strongly the substituent correction is shifted by the electronegativity
/// difference.
pub const HLA_P6: f64 = 5.0;

/// Huggins-scale electronegativity difference Δχ relative to hydrogen.
///
/// Values fitted to the reference HLA implementation; elements outside the
/// table contribute 0 (no refinement).
pub fn huggins_dchi(z: u8) -> f64 {
    match z {
        1 => 0.0,       // H
        6 | 16 => 0.59, // C, S
        7 => 1.26,      // N
        8 => 1.92,      // O
        9 => 2.0,       // F
        14 => 0.0,      // Si
        17 => 1.40,     // Cl
        _ => 0.0,
    }
}

/// HLA substituent correction (Hz) for a set of `(Δχ, ξ)` pairs.
pub fn hla_substituent_correction(substituents: &[(f64, f64)]) -> f64 {
    let mut sum = 0.0;
    for &(dchi, xi) in substituents {
        if dchi == 0.0 {
            continue;
        }
        let arg = (xi * 180.0 + HLA_P6 * dchi.abs()).to_radians();
        sum += dchi * (HLA_P4 + HLA_P5 * arg.cos().powi(2));
    }
    sum
}

/// HLA ³J(H,H) for H-C-C-H with substituent electronegativity corrections.
///
/// `phi_rad` is the H-C-C-H dihedral; `substituents` are the `(Δχ, ξ)` pairs
/// of the remaining substituents (use [`huggins_dchi`] for Δχ and +1 for
/// anti / −1 for gauche).
pub fn hla_coupling(phi_rad: f64, substituents: &[(f64, f64)]) -> f64 {
    let cos_phi = phi_rad.cos();
    let mut j = HLA_P1 * cos_phi * cos_phi + HLA_P2 * cos_phi + HLA_P3;
    for &(dchi, xi) in substituents {
        if dchi == 0.0 {
            continue;
        }
        let phi_deg = phi_rad.to_degrees();
        let arg = (xi * phi_deg + HLA_P6 * dchi.abs()).to_radians();
        j += dchi * (HLA_P4 + HLA_P5 * arg.cos().powi(2));
    }
    j
}

/// Get Karplus parameters based on the coupled pathway atoms.
/// Returns pathway-specific parameters for H-X-Y-H coupling.
fn get_karplus_params_for_bond(
    x_elem: u8,
    y_elem: u8,
    order: crate::graph::BondOrder,
) -> KarplusParams {
    use crate::graph::BondOrder;
    // Ethylene-like H-C=C-H: cis (φ=0) ≈ 11.7 Hz and trans (φ=180) ≈ 19.0 Hz.
    // Fitting those two anchors with the usual cos²/cos form gives
    // a=15.35, b=−3.65, c=0. Aromatic C-C keeps the generic H-C-C-H set,
    // which reproduces the benzene ortho coupling (8.06 vs 7.54 Hz).
    if matches!(order, BondOrder::Double) && matches!((x_elem, y_elem), (6, 6)) {
        return KarplusParams {
            a: 15.35,
            b: -3.65,
            c: 0.0,
        };
    }
    get_karplus_params(x_elem, y_elem)
}

fn get_karplus_params(x_elem: u8, y_elem: u8) -> KarplusParams {
    match (x_elem, y_elem) {
        // H-C-C-H: Standard Altona & Sundaralingam (1972)
        (6, 6) => KarplusParams {
            a: 7.76,
            b: -1.10,
            c: 1.40,
        },
        // H-C-N-H: Bystrov parameters for peptides
        (6, 7) | (7, 6) => KarplusParams {
            a: 6.40,
            b: -1.40,
            c: 1.90,
        },
        // H-C-O-H: Parameters for glycosidic/hydroxyl couplings
        (6, 8) | (8, 6) => KarplusParams {
            a: 5.80,
            b: -1.20,
            c: 1.50,
        },
        // H-C-S-H: Thiol coupling
        (6, 16) | (16, 6) => KarplusParams {
            a: 6.00,
            b: -1.00,
            c: 1.30,
        },
        // Default: use standard H-C-C-H parameters
        _ => KarplusParams {
            a: KARPLUS_A,
            b: KARPLUS_B,
            c: KARPLUS_C,
        },
    }
}

/// Compute dihedral angle (in radians) from four 3D positions.
fn dihedral_angle(p1: &[f64; 3], p2: &[f64; 3], p3: &[f64; 3], p4: &[f64; 3]) -> f64 {
    let b1 = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]];
    let b2 = [p3[0] - p2[0], p3[1] - p2[1], p3[2] - p2[2]];
    let b3 = [p4[0] - p3[0], p4[1] - p3[1], p4[2] - p3[2]];

    // n1 = b1 × b2
    let n1 = cross(&b1, &b2);
    // n2 = b2 × b3
    let n2 = cross(&b2, &b3);

    let m1 = cross(&n1, &normalize(&b2));

    let x = dot(&n1, &n2);
    let y = dot(&m1, &n2);

    (-y).atan2(x)
}

fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn normalize(v: &[f64; 3]) -> [f64; 3] {
    let len = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if len < 1e-10 {
        return [0.0, 0.0, 0.0];
    }
    [v[0] / len, v[1] / len, v[2] / len]
}

/// Typical magnitude of ²J(H,H) in Hz by the geminal centre.
///
/// The geminal coupling depends strongly on the hybridisation of the carbon
/// that carries both protons: about 12–14 Hz on sp³ carbon, 0–3 Hz on an
/// sp² methylene (`=CH₂`, taken as 2 Hz). Other centres keep the generic 12 Hz.
fn geminal_coupling_hz(mol: &crate::graph::Molecule, centre: petgraph::graph::NodeIndex) -> f64 {
    let atom = &mol.graph[centre];
    if atom.element == 6 {
        let has_pi = mol
            .graph
            .edges(centre)
            .any(|e| !matches!(e.weight().order, crate::graph::BondOrder::Single));
        if has_pi {
            return 2.0;
        }
    }
    12.0
}

/// Predict all J-coupling constants for a molecule.
///
/// `mol`: parsed molecular graph
/// `positions`: 3D coordinates (one per atom, or empty for topology-only estimate)
///
/// Currently supports:
/// - ²J (geminal): topological estimate (typically 2–12 Hz)
/// - ³J (vicinal): Karplus equation if 3D coords available, else topological estimate (6–8 Hz)
///   Uses pathway-specific parameters (H-C-C-H, H-C-N-H, H-C-O-H, etc.)
pub fn predict_j_couplings(mol: &crate::graph::Molecule, positions: &[[f64; 3]]) -> Vec<JCoupling> {
    let n = mol.graph.node_count();
    let has_3d = positions.len() == n;
    let mut couplings = Vec::new();

    // Find all hydrogen atoms
    let h_atoms: Vec<usize> = (0..n)
        .filter(|&i| mol.graph[petgraph::graph::NodeIndex::new(i)].element == 1)
        .collect();

    // For each pair of H atoms, determine coupling pathway
    for i in 0..h_atoms.len() {
        for j in (i + 1)..h_atoms.len() {
            let h1 = h_atoms[i];
            let h2 = h_atoms[j];
            let h1_idx = petgraph::graph::NodeIndex::new(h1);
            let h2_idx = petgraph::graph::NodeIndex::new(h2);

            // Find parent heavy atom for each H
            let parent1: Vec<petgraph::graph::NodeIndex> = mol
                .graph
                .neighbors(h1_idx)
                .filter(|n| mol.graph[*n].element != 1)
                .collect();
            let parent2: Vec<petgraph::graph::NodeIndex> = mol
                .graph
                .neighbors(h2_idx)
                .filter(|n| mol.graph[*n].element != 1)
                .collect();

            if parent1.is_empty() || parent2.is_empty() {
                continue;
            }

            let p1 = parent1[0];
            let p2 = parent2[0];

            if p1 == p2 {
                // ²J geminal coupling (both H on same carbon)
                let j_hz = geminal_coupling_hz(mol, p1);
                couplings.push(JCoupling {
                    h1_index: h1,
                    h2_index: h2,
                    j_hz: j_hz.abs(), // report magnitude
                    n_bonds: 2,
                    coupling_type: "geminal_2J".to_string(),
                });
            } else if let Some(bond) = mol.graph.find_edge(p1, p2) {
                // ³J vicinal coupling (H-X-Y-H pathway)
                let x_elem = mol.graph[p1].element;
                let y_elem = mol.graph[p2].element;
                let bond_order = mol.graph[bond].order;
                let params = get_karplus_params_for_bond(x_elem, y_elem, bond_order);

                let j_hz = if has_3d {
                    let phi = dihedral_angle(
                        &positions[h1],
                        &positions[p1.index()],
                        &positions[p2.index()],
                        &positions[h2],
                    );
                    if x_elem == 6
                        && y_elem == 6
                        && matches!(bond_order, crate::graph::BondOrder::Single)
                    {
                        let mut substituents = Vec::new();
                        for (center, other_center, exclude_h, other_h) in
                            [(p1, p2, h1_idx, h2), (p2, p1, h2_idx, h1)]
                        {
                            for nb in mol.graph.neighbors(center) {
                                if nb == other_center || nb == exclude_h {
                                    continue;
                                }
                                let dchi = huggins_dchi(mol.graph[nb].element);
                                if dchi == 0.0 {
                                    continue;
                                }
                                let sub_phi = dihedral_angle(
                                    &positions[nb.index()],
                                    &positions[center.index()],
                                    &positions[other_center.index()],
                                    &positions[other_h],
                                );
                                // +1 for anti (|dihedral| > 90°), -1 for gauche.
                                let xi = if sub_phi.cos() < 0.0 { 1.0 } else { -1.0 };
                                substituents.push((dchi, xi));
                            }
                        }
                        hla_coupling(phi, &substituents)
                    } else {
                        params.evaluate(phi)
                    }
                } else {
                    // Fallback: average vicinal value
                    7.0
                };

                couplings.push(JCoupling {
                    h1_index: h1,
                    h2_index: h2,
                    j_hz,
                    n_bonds: 3,
                    coupling_type: format!(
                        "vicinal_3J_H-{}-{}-H",
                        element_symbol(x_elem),
                        element_symbol(y_elem)
                    ),
                });
            } else {
                // ⁴J long-range coupling: check for H-X-Y-Z-H (4-bond path)
                // Includes W-coupling and allylic coupling patterns
                let p1_neighbors: Vec<petgraph::graph::NodeIndex> = mol
                    .graph
                    .neighbors(p1)
                    .filter(|&nb| nb != h1_idx && mol.graph[nb].element != 1)
                    .collect();
                for &mid in &p1_neighbors {
                    if mol.graph.find_edge(mid, p2).is_some() {
                        // Found 4-bond path: H1-p1-mid-p2-H2
                        let mid_elem = mol.graph[mid].element;
                        let is_sp2_mid =
                            mol.graph[mid].hybridization == crate::graph::Hybridization::SP2;
                        let is_sp2_p1 =
                            mol.graph[p1].hybridization == crate::graph::Hybridization::SP2;
                        let is_sp2_p2 =
                            mol.graph[p2].hybridization == crate::graph::Hybridization::SP2;

                        // Allylic ⁴J: sp3-sp2=sp2-sp3 pattern, typically 1-3 Hz
                        // W-coupling: rigid W-shaped path, typically 1-3 Hz
                        let j_hz = if is_sp2_mid && (is_sp2_p1 || is_sp2_p2) {
                            2.0 // allylic coupling
                        } else {
                            1.0 // generic long-range
                        };

                        couplings.push(JCoupling {
                            h1_index: h1,
                            h2_index: h2,
                            j_hz,
                            n_bonds: 4,
                            coupling_type: format!(
                                "long_range_4J_H-{}-{}-{}-H",
                                element_symbol(mol.graph[p1].element),
                                element_symbol(mid_elem),
                                element_symbol(mol.graph[p2].element)
                            ),
                        });
                        break; // only report one 4-bond path per pair
                    }
                }

                // ⁵J long-range coupling: H-X-Y-Z-W-H (5-bond path)
                // Observed in aromatic systems and extended conjugation, typically 0.2–1.0 Hz
                if couplings
                    .last()
                    .is_none_or(|c| c.n_bonds != 4 || c.h1_index != h1 || c.h2_index != h2)
                {
                    'five_bond: for &mid1 in &p1_neighbors {
                        let mid1_neighbors: Vec<petgraph::graph::NodeIndex> = mol
                            .graph
                            .neighbors(mid1)
                            .filter(|&nb| nb != p1 && nb != h1_idx && mol.graph[nb].element != 1)
                            .collect();
                        for &mid2 in &mid1_neighbors {
                            if mol.graph.find_edge(mid2, p2).is_some() {
                                // Found 5-bond path: H1-p1-mid1-mid2-p2-H2
                                let is_aromatic_path = [p1, mid1, mid2, p2].iter().all(|&n| {
                                    mol.graph[n].hybridization == crate::graph::Hybridization::SP2
                                });

                                let j_hz = if is_aromatic_path {
                                    0.7 // aromatic ⁵J
                                } else {
                                    0.3 // generic five-bond
                                };

                                couplings.push(JCoupling {
                                    h1_index: h1,
                                    h2_index: h2,
                                    j_hz,
                                    n_bonds: 5,
                                    coupling_type: format!(
                                        "long_range_5J_H-{}-{}-{}-{}-H",
                                        element_symbol(mol.graph[p1].element),
                                        element_symbol(mol.graph[mid1].element),
                                        element_symbol(mol.graph[mid2].element),
                                        element_symbol(mol.graph[p2].element)
                                    ),
                                });
                                break 'five_bond;
                            }
                        }
                    }
                }
            }
        }
    }

    couplings
}

fn element_symbol(z: u8) -> &'static str {
    match z {
        6 => "C",
        7 => "N",
        8 => "O",
        16 => "S",
        _ => "X",
    }
}

/// Compute Boltzmann-weighted ensemble-averaged J-couplings from multiple conformers.
///
/// Given conformer coordinates and their energies, compute the Boltzmann-weighted
/// average of ³J coupling constants:
///
/// $\langle {}^3J \rangle = \frac{\sum_i J_i \cdot e^{-E_i / k_B T}}{\sum_i e^{-E_i / k_B T}}$
///
/// # Arguments
/// - `mol`: parsed molecular graph
/// - `conformer_positions`: list of 3D coordinate sets (one per conformer)
/// - `energies_kcal`: relative energies in kcal/mol for each conformer
/// - `temperature_k`: temperature in Kelvin (default 298.15)
pub fn ensemble_averaged_j_couplings(
    mol: &crate::graph::Molecule,
    conformer_positions: &[Vec<[f64; 3]>],
    energies_kcal: &[f64],
    temperature_k: f64,
) -> Vec<JCoupling> {
    if conformer_positions.is_empty() {
        return Vec::new();
    }
    if conformer_positions.len() != energies_kcal.len() {
        return predict_j_couplings(mol, &conformer_positions[0]);
    }

    // k_B in kcal/(mol·K)
    const KB_KCAL: f64 = 0.001987204;
    let beta = 1.0 / (KB_KCAL * temperature_k);

    // Find minimum energy for numerical stability
    let e_min = energies_kcal.iter().cloned().fold(f64::INFINITY, f64::min);

    // Compute Boltzmann weights
    let weights: Vec<f64> = energies_kcal
        .iter()
        .map(|&e| (-(e - e_min) * beta).exp())
        .collect();
    let weight_sum: f64 = weights.iter().sum();

    if weight_sum < 1e-30 {
        return predict_j_couplings(mol, &conformer_positions[0]);
    }

    // Compute J-couplings for each conformer
    let all_couplings: Vec<Vec<JCoupling>> = conformer_positions
        .iter()
        .map(|pos| predict_j_couplings(mol, pos))
        .collect();

    // Average over conformers
    if all_couplings.is_empty() {
        return Vec::new();
    }

    let n_couplings = all_couplings[0].len();
    let mut averaged = all_couplings[0].clone();

    for k in 0..n_couplings {
        let mut weighted_j = 0.0;
        for (conf_idx, couplings) in all_couplings.iter().enumerate() {
            if k < couplings.len() {
                weighted_j += couplings[k].j_hz * weights[conf_idx];
            }
        }
        averaged[k].j_hz = weighted_j / weight_sum;
    }

    averaged
}

/// Parallel ensemble-averaged J-couplings via rayon.
///
/// Each conformer's J-coupling prediction is independent, making
/// this embarrassingly parallel over conformers.
#[cfg(feature = "parallel")]
pub fn ensemble_averaged_j_couplings_parallel(
    mol: &crate::graph::Molecule,
    conformer_positions: &[Vec<[f64; 3]>],
    energies_kcal: &[f64],
    temperature_k: f64,
) -> Vec<JCoupling> {
    use rayon::prelude::*;

    if conformer_positions.is_empty() {
        return Vec::new();
    }
    if conformer_positions.len() != energies_kcal.len() {
        return predict_j_couplings(mol, &conformer_positions[0]);
    }

    const KB_KCAL: f64 = 0.001987204;
    let beta = 1.0 / (KB_KCAL * temperature_k);
    let e_min = energies_kcal.iter().cloned().fold(f64::INFINITY, f64::min);

    let weights: Vec<f64> = energies_kcal
        .iter()
        .map(|&e| (-(e - e_min) * beta).exp())
        .collect();
    let weight_sum: f64 = weights.iter().sum();

    if weight_sum < 1e-30 {
        return predict_j_couplings(mol, &conformer_positions[0]);
    }

    // Parallel J-coupling evaluation per conformer
    let all_couplings: Vec<Vec<JCoupling>> = conformer_positions
        .par_iter()
        .map(|pos| predict_j_couplings(mol, pos))
        .collect();

    if all_couplings.is_empty() {
        return Vec::new();
    }

    let n_couplings = all_couplings[0].len();
    let mut averaged = all_couplings[0].clone();

    for k in 0..n_couplings {
        let mut weighted_j = 0.0;
        for (conf_idx, couplings) in all_couplings.iter().enumerate() {
            if k < couplings.len() {
                weighted_j += couplings[k].j_hz * weights[conf_idx];
            }
        }
        averaged[k].j_hz = weighted_j / weight_sum;
    }

    averaged
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Karplus equation: ³J = A cos²φ + B cosφ + C
    fn karplus_3j(phi_rad: f64) -> f64 {
        let cos_phi = phi_rad.cos();
        KARPLUS_A * cos_phi * cos_phi + KARPLUS_B * cos_phi + KARPLUS_C
    }

    #[test]
    fn test_karplus_equation_values() {
        // At φ = 0° (eclipsed): ³J should be large (~9.06 Hz)
        let j_0 = karplus_3j(0.0);
        assert!(
            j_0 > 8.0 && j_0 < 10.0,
            "³J(0°) = {} Hz, expected ~9 Hz",
            j_0
        );

        // At φ = 90°: ³J should be small (~1.4 Hz)
        let j_90 = karplus_3j(std::f64::consts::FRAC_PI_2);
        assert!(
            j_90 > 0.0 && j_90 < 3.0,
            "³J(90°) = {} Hz, expected ~1.4 Hz",
            j_90
        );

        // At φ = 180° (antiperiplanar): ³J should be large (~10.26 Hz with A-S params)
        let j_180 = karplus_3j(std::f64::consts::PI);
        assert!(
            j_180 > 6.0 && j_180 < 12.0,
            "³J(180°) = {} Hz, expected ~10 Hz",
            j_180
        );
    }

    #[test]
    fn test_dihedral_angle_basic() {
        // Simple planar dihedral
        let p1 = [1.0, 0.0, 0.0];
        let p2 = [0.0, 0.0, 0.0];
        let p3 = [0.0, 1.0, 0.0];
        let p4 = [-1.0, 1.0, 0.0];
        let angle = dihedral_angle(&p1, &p2, &p3, &p4);
        // Should be 0° (all in same plane)
        assert!(angle.abs() < 0.1 || (angle.abs() - std::f64::consts::PI).abs() < 0.1);
    }

    #[test]
    fn test_ethane_j_couplings() {
        let mol = crate::graph::Molecule::from_smiles("CC").unwrap();
        let couplings = predict_j_couplings(&mol, &[]);

        // Ethane should have geminal ²J and vicinal ³J couplings
        assert!(
            !couplings.is_empty(),
            "Ethane should have J-coupling predictions"
        );

        // Check that we find vicinal couplings
        let vicinal: Vec<&JCoupling> = couplings.iter().filter(|c| c.n_bonds == 3).collect();
        assert!(
            !vicinal.is_empty(),
            "Ethane should have ³J vicinal couplings"
        );

        // Vicinal coupling type should include pathway info
        for c in &vicinal {
            assert!(
                c.coupling_type.contains("vicinal_3J"),
                "Coupling type should be vicinal_3J, got {}",
                c.coupling_type
            );
        }
    }

    #[test]
    fn test_karplus_pathway_specific() {
        // H-C-C-H vs H-C-N-H should have different parameters
        let cc_params = get_karplus_params(6, 6);
        let cn_params = get_karplus_params(6, 7);

        // At φ = 0, different pathways should give different J values
        let j_cc = cc_params.evaluate(0.0);
        let j_cn = cn_params.evaluate(0.0);
        assert!(
            (j_cc - j_cn).abs() > 0.1,
            "H-C-C-H and H-C-N-H should have different J at φ=0: {} vs {}",
            j_cc,
            j_cn
        );
    }

    #[test]
    fn geminal_coupling_depends_on_the_centre() {
        let geminal = |smiles: &str| -> f64 {
            let mol = crate::graph::Molecule::from_smiles(smiles).unwrap();
            predict_j_couplings(&mol, &[])
                .iter()
                .find(|c| c.coupling_type == "geminal_2J")
                .map(|c| c.j_hz)
                .unwrap()
        };
        assert!((geminal("CC") - 12.0).abs() < 1e-12);
        assert!((geminal("C=C") - 2.0).abs() < 1e-12);
    }

    #[test]
    fn test_ensemble_averaging() {
        let mol = crate::graph::Molecule::from_smiles("CC").unwrap();
        // Single conformer: result should be same as regular prediction
        let n = mol.graph.node_count();
        let positions = vec![[0.0, 0.0, 0.0]; n];
        let result = ensemble_averaged_j_couplings(&mol, &[positions], &[0.0], 298.15);
        assert!(!result.is_empty());
    }

    #[test]
    fn test_methane_j_couplings() {
        let mol = crate::graph::Molecule::from_smiles("C").unwrap();
        let couplings = predict_j_couplings(&mol, &[]);

        // Methane: all H on same C → geminal ²J only
        for c in &couplings {
            assert_eq!(c.n_bonds, 2, "Methane H-H should be 2-bond (geminal)");
        }
    }

    #[test]
    fn test_predict_j_couplings_uses_hla_substituents_in_3d() {
        let ethane = crate::graph::Molecule::from_smiles("CC").unwrap();
        let chloroethane = crate::graph::Molecule::from_smiles("CCCl").unwrap();

        let pos_ethane = crate::embed("CC", 42).coords;
        let pos_chloro = crate::embed("CCCl", 42).coords;
        let pts_e: Vec<[f64; 3]> = pos_ethane
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();
        let pts_c: Vec<[f64; 3]> = pos_chloro
            .as_chunks::<3>()
            .0
            .iter()
            .map(|c| [c[0], c[1], c[2]])
            .collect();

        let j_eth: Vec<f64> = predict_j_couplings(&ethane, &pts_e)
            .into_iter()
            .filter(|c| c.n_bonds == 3)
            .map(|c| c.j_hz)
            .collect();
        let j_chl: Vec<f64> = predict_j_couplings(&chloroethane, &pts_c)
            .into_iter()
            .filter(|c| c.n_bonds == 3)
            .map(|c| c.j_hz)
            .collect();

        let mean_eth = j_eth.iter().sum::<f64>() / j_eth.len() as f64;
        let mean_chl = j_chl.iter().sum::<f64>() / j_chl.len() as f64;
        assert!(
            (mean_eth - mean_chl).abs() > 0.05,
            "expected HLA substituent shift between ethane ({mean_eth}) and chloroethane ({mean_chl})"
        );
    }
}
