//! Molecular descriptors for ML property prediction.
//!
//! Computes a vector of constitutional, topological, and electronic
//! descriptors from molecular graph and (optionally) 3D coordinates.

use serde::{Deserialize, Serialize};

/// Molecular descriptor vector.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MolecularDescriptors {
    /// Molecular weight (Daltons).
    pub molecular_weight: f64,
    /// Number of heavy atoms (non-H).
    pub n_heavy_atoms: usize,
    /// Number of hydrogen atoms.
    pub n_hydrogens: usize,
    /// Number of bonds.
    pub n_bonds: usize,
    /// Number of rotatable bonds: acyclic single bonds between two heavy atoms
    /// that each have another neighbour, **hydrogens included**. Bonds to CH₃,
    /// OH and NH₂ therefore count; see [`rotatable_bonds_heavy`] for the usual
    /// definition without them.
    pub n_rotatable_bonds: usize,
    /// Number of H-bond donors (N-H, O-H).
    pub n_hbd: usize,
    /// Number of H-bond acceptors (N, O).
    pub n_hba: usize,
    /// Fraction of sp3 carbons.
    pub fsp3: f64,
    /// Total partial charge magnitude (sum of |q_i|).
    pub total_abs_charge: f64,
    /// Max partial charge.
    pub max_charge: f64,
    /// Min partial charge.
    pub min_charge: f64,
    /// Wiener index (sum of shortest-path distances for all pairs) over every
    /// atom of the graph passed in, **hydrogens included** when it has them;
    /// see [`wiener_index_heavy`] for the hydrogen-suppressed value.
    pub wiener_index: f64,
    /// Number of rings (from graph cycles, approximate).
    pub n_rings: usize,
    /// Number of aromatic atoms.
    pub n_aromatic: usize,
    /// Balaban J index (bond-order weighted, RDKit-compatible definition).
    pub balaban_j: f64,
    /// Sum of atomic electronegativities (Pauling).
    pub sum_electronegativity: f64,
    /// Sum of atomic polarizabilities (empirical, Å³).
    pub sum_polarizability: f64,
}

/// 3D molecular shape descriptors computed from atomic coordinates.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Descriptors3D {
    /// Radius of gyration (Å).
    pub radius_of_gyration: f64,
    /// Asphericity (0 = sphere, 1 = rod).
    pub asphericity: f64,
    /// Eccentricity (0 = sphere).
    pub eccentricity: f64,
    /// Principal moments of inertia ratios (NPR1 = I1/I3, NPR2 = I2/I3).
    pub npr1: f64,
    /// Second normalised principal moment of inertia, NPR2 = I2/I3
    /// (dimensionless; 0 for a rod, 1 for a disc).
    pub npr2: f64,
    /// Sphericity (0 = asymmetric, 1 = sphere).
    pub sphericity: f64,
    /// Molecular span: max distance between any two atoms (Å).
    pub span: f64,
}

/// Standard atomic weights (IUPAC 2021 conventional values, in Da).
///
/// The table covers the whole periodic table so that the molecular weight
/// of a metal-containing molecule is not silently replaced by the old
/// `z * 1.5` fallback.
fn atomic_weight(z: u8) -> f64 {
    match z {
        1 => 1.008,
        2 => 4.003,
        3 => 6.941,
        4 => 9.012,
        5 => 10.812,
        6 => 12.011,
        7 => 14.007,
        8 => 15.999,
        9 => 18.998,
        10 => 20.18,
        11 => 22.99,
        12 => 24.305,
        13 => 26.982,
        14 => 28.086,
        15 => 30.974,
        16 => 32.067,
        17 => 35.453,
        18 => 39.948,
        19 => 39.098,
        20 => 40.078,
        21 => 44.956,
        22 => 47.867,
        23 => 50.944,
        24 => 51.996,
        25 => 54.938,
        26 => 55.845,
        27 => 58.933,
        28 => 58.693,
        29 => 63.546,
        30 => 65.39,
        31 => 69.723,
        32 => 72.61,
        33 => 74.922,
        34 => 78.96,
        35 => 79.904,
        36 => 83.8,
        37 => 85.468,
        38 => 87.62,
        39 => 88.906,
        40 => 91.224,
        41 => 92.906,
        42 => 95.94,
        43 => 98.0,
        44 => 101.07,
        45 => 102.906,
        46 => 106.42,
        47 => 107.868,
        48 => 112.412,
        49 => 114.818,
        50 => 118.711,
        51 => 121.76,
        52 => 127.6,
        53 => 126.904,
        54 => 131.29,
        55 => 132.905,
        56 => 137.328,
        57 => 138.906,
        58 => 140.116,
        59 => 140.908,
        60 => 144.24,
        61 => 145.0,
        62 => 150.36,
        63 => 151.964,
        64 => 157.25,
        65 => 158.925,
        66 => 162.5,
        67 => 164.93,
        68 => 167.26,
        69 => 168.934,
        70 => 173.04,
        71 => 174.967,
        72 => 178.49,
        73 => 180.948,
        74 => 183.84,
        75 => 186.207,
        76 => 190.23,
        77 => 192.217,
        78 => 195.078,
        79 => 196.967,
        80 => 200.59,
        81 => 204.383,
        82 => 207.2,
        83 => 208.98,
        84 => 209.0,
        85 => 210.0,
        86 => 222.0,
        87 => 223.0,
        88 => 226.0,
        89 => 227.0,
        90 => 232.038,
        91 => 231.036,
        92 => 238.029,
        93 => 237.0,
        94 => 244.0,
        95 => 243.0,
        96 => 247.0,
        97 => 247.0,
        98 => 251.0,
        99 => 252.0,
        100 => 257.0,
        101 => 258.0,
        102 => 259.0,
        103 => 262.0,
        104 => 267.0,
        105 => 268.0,
        106 => 269.0,
        107 => 270.0,
        108 => 269.0,
        109 => 278.0,
        110 => 281.0,
        111 => 281.0,
        112 => 285.0,
        113 => 284.0,
        114 => 289.0,
        115 => 288.0,
        116 => 293.0,
        117 => 292.0,
        118 => 294.0,
        _ => 0.0,
    }
}

/// Pauling electronegativity.
fn electronegativity(z: u8) -> f64 {
    match z {
        1 => 2.20,
        5 => 2.04,
        6 => 2.55,
        7 => 3.04,
        8 => 3.44,
        9 => 3.98,
        14 => 1.90,
        15 => 2.19,
        16 => 2.58,
        17 => 3.16,
        35 => 2.96,
        53 => 2.66,
        _ => 1.80,
    }
}

/// Empirical atomic polarizability (Å³).
fn atomic_polarizability(z: u8) -> f64 {
    match z {
        1 => 0.667,
        5 => 3.03,
        6 => 1.76,
        7 => 1.10,
        8 => 0.802,
        9 => 0.557,
        14 => 5.38,
        15 => 3.63,
        16 => 2.90,
        17 => 2.18,
        35 => 3.05,
        53 => 5.35,
        _ => 2.0,
    }
}

/// Bond-order weight used by the Balaban J index.
///
/// The topological distances are bond-order weighted (`1 / order`), which is
/// the convention used by RDKit's `Descriptors.BalabanJ`.
fn balaban_bond_weight(order: u8) -> f64 {
    match order {
        1 => 1.0,
        2 => 0.5,
        3 => 1.0 / 3.0,
        4 => 2.0 / 3.0, // aromatic (order 1.5)
        _ => 1.0,
    }
}

/// Balaban J index.
///
/// ```text
/// J = (m / (m - n + 2)) * sum_bonds 1 / sqrt(S_i * S_j)
/// ```
///
/// with `m` the number of bonds, `n` the number of atoms and `S_i` the sum
/// of the bond-order weighted topological distances from atom `i` to every
/// other atom.
///
/// The bond-order convention of the `bonds` argument is 1 = single,
/// 2 = double, 3 = triple, 4 = aromatic.
fn balaban_j(n: usize, bonds: &[(usize, usize, u8)]) -> f64 {
    if n < 2 || bonds.is_empty() {
        return 0.0;
    }
    let m = bonds.len();
    let denom = m as f64 - n as f64 + 2.0;
    if denom.abs() < 1e-12 {
        return 0.0;
    }

    // Adjacency with bond-order weights.
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for &(i, j, order) in bonds {
        if i >= n || j >= n || i == j {
            continue;
        }
        let w = balaban_bond_weight(order);
        adj[i].push((j, w));
        adj[j].push((i, w));
    }

    // All-pairs shortest paths (Dijkstra, O(n^2) per source).
    let mut s_sum = vec![0.0f64; n];
    for start in 0..n {
        let mut dist = vec![f64::INFINITY; n];
        let mut visited = vec![false; n];
        dist[start] = 0.0;
        for _ in 0..n {
            let mut best = usize::MAX;
            let mut best_d = f64::INFINITY;
            for v in 0..n {
                if !visited[v] && dist[v] < best_d {
                    best_d = dist[v];
                    best = v;
                }
            }
            if best == usize::MAX {
                break;
            }
            visited[best] = true;
            for &(nb, w) in &adj[best] {
                let cand = best_d + w;
                if cand < dist[nb] {
                    dist[nb] = cand;
                }
            }
        }
        let total: f64 = dist.iter().filter(|d| d.is_finite()).sum();
        s_sum[start] = total;
    }

    let mut sum = 0.0f64;
    for &(i, j, _) in bonds {
        if i >= n || j >= n || s_sum[i] <= 0.0 || s_sum[j] <= 0.0 {
            continue;
        }
        sum += 1.0 / (s_sum[i] * s_sum[j]).sqrt();
    }

    (m as f64 / denom) * sum
}

/// Neighbour lists of the hydrogen-suppressed graph, indexed like `elements`.
fn heavy_adjacency(elements: &[u8], bonds: &[(usize, usize, u8)]) -> Vec<Vec<usize>> {
    let mut adj = vec![Vec::new(); elements.len()];
    for &(i, j, _) in bonds {
        if i < elements.len() && j < elements.len() && elements[i] != 1 && elements[j] != 1 {
            adj[i].push(j);
            adj[j].push(i);
        }
    }
    adj
}

/// Rotatable bonds in the usual (Daylight) sense: acyclic single bonds between
/// two non-terminal heavy atoms, neither of them in a triple bond.
///
/// Terminal groups (CH₃, OH, NH₂, halogens) do not count, unlike in
/// [`MolecularDescriptors::n_rotatable_bonds`]. Amide and ester C–N and C–O
/// bonds do.
///
/// ```
/// use sci_form_dynamics::ml::rotatable_bonds_heavy;
///
/// // Butane without hydrogens: only the central bond.
/// let bonds = [(0, 1, 1), (1, 2, 1), (2, 3, 1)];
/// assert_eq!(rotatable_bonds_heavy(&[6, 6, 6, 6], &bonds), 1);
/// ```
pub fn rotatable_bonds_heavy(elements: &[u8], bonds: &[(usize, usize, u8)]) -> usize {
    let adj = heavy_adjacency(elements, bonds);
    let mut linear = vec![false; elements.len()];
    for &(i, j, order) in bonds {
        if order == 3 && i < elements.len() && j < elements.len() {
            linear[i] = true;
            linear[j] = true;
        }
    }
    bonds
        .iter()
        .filter(|&&(i, j, order)| {
            order == 1
                && i < elements.len()
                && j < elements.len()
                && elements[i] != 1
                && elements[j] != 1
                && adj[i].len() >= 2
                && adj[j].len() >= 2
                && !linear[i]
                && !linear[j]
                && !is_bond_in_ring(i, j, &adj)
        })
        .count()
}

/// Wiener index of the hydrogen-suppressed graph, the definition used in the
/// QSAR literature (n-butane = 10).
///
/// Pairs in different fragments do not contribute.
///
/// ```
/// use sci_form_dynamics::ml::wiener_index_heavy;
///
/// let bonds = [(0, 1, 1), (1, 2, 1), (2, 3, 1)];
/// assert_eq!(wiener_index_heavy(&[6, 6, 6, 6], &bonds), 10.0);
/// ```
pub fn wiener_index_heavy(elements: &[u8], bonds: &[(usize, usize, u8)]) -> f64 {
    wiener_index(&heavy_adjacency(elements, bonds))
}

/// Sum of the topological distances over all connected atom pairs.
fn wiener_index(adj: &[Vec<usize>]) -> f64 {
    let n = adj.len();
    let mut wiener = 0.0;
    for start in 0..n {
        let mut dist = vec![u32::MAX; n];
        dist[start] = 0;
        let mut queue = std::collections::VecDeque::new();
        queue.push_back(start);
        while let Some(u) = queue.pop_front() {
            for &v in &adj[u] {
                if dist[v] == u32::MAX {
                    dist[v] = dist[u] + 1;
                    wiener += dist[v] as f64;
                    queue.push_back(v);
                }
            }
        }
    }
    wiener / 2.0 // each pair counted twice
}

/// Compute molecular descriptors from elements, bonds, and partial charges.
///
/// `elements`: atomic numbers.
/// `bonds`: (atom_i, atom_j, bond_order) list. The bond order uses the
///   encoding 1 = single, 2 = double, 3 = triple, 4 = aromatic.
/// `charges`: partial charges (same length as elements), or empty.
/// `aromatic_atoms`: boolean flags per atom, or empty.
pub fn compute_descriptors(
    elements: &[u8],
    bonds: &[(usize, usize, u8)],
    charges: &[f64],
    aromatic_atoms: &[bool],
) -> MolecularDescriptors {
    let n = elements.len();
    let n_heavy = elements.iter().filter(|&&z| z != 1).count();
    let n_h = n - n_heavy;

    let mw: f64 = elements.iter().map(|&z| atomic_weight(z)).sum();

    // Build adjacency
    let mut adj = vec![vec![]; n];
    for &(i, j, _) in bonds {
        if i < n && j < n {
            adj[i].push(j);
            adj[j].push(i);
        }
    }

    // Rotatable bonds: acyclic single bonds between two heavy atoms with ≥2 neighbors each.
    // Bonds referencing an atom outside `0..n` are ignored (the adjacency
    // matrix above already skips them) instead of panicking on `elements[i]`.
    let n_rot = bonds
        .iter()
        .filter(|&&(i, j, ord)| {
            i < n
                && j < n
                && ord == 1
                && elements[i] != 1
                && elements[j] != 1
                && adj[i].len() >= 2
                && adj[j].len() >= 2
                && !is_bond_in_ring(i, j, &adj)
        })
        .count();

    // H-bond donors: N-H or O-H
    let n_hbd = (0..n)
        .filter(|&i| {
            (elements[i] == 7 || elements[i] == 8) && adj[i].iter().any(|&j| elements[j] == 1)
        })
        .count();

    // H-bond acceptors: N or O
    let n_hba = elements.iter().filter(|&&z| z == 7 || z == 8).count();

    // Fsp3: fraction of sp3 carbons, i.e. carbons whose bonds are all single.
    // (Counting four neighbours missed every carbon with implicit hydrogens.)
    let n_c = elements.iter().filter(|&&z| z == 6).count();
    let mut has_pi = vec![false; n];
    for &(i, j, ord) in bonds {
        if ord != 1 && i < n && j < n {
            has_pi[i] = true;
            has_pi[j] = true;
        }
    }
    let n_c_sp3 = (0..n).filter(|&i| elements[i] == 6 && !has_pi[i]).count();
    let fsp3 = if n_c > 0 {
        n_c_sp3 as f64 / n_c as f64
    } else {
        0.0
    };

    // Charges
    let (total_abs, max_q, min_q) = if !charges.is_empty() && charges.len() == n {
        let abs_sum: f64 = charges.iter().map(|q| q.abs()).sum();
        let max = charges.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let min = charges.iter().cloned().fold(f64::INFINITY, f64::min);
        (abs_sum, max, min)
    } else {
        (0.0, 0.0, 0.0)
    };

    let wiener = wiener_index(&adj);

    // Ring count (approximate): n_bonds - n_atoms + n_components
    let n_components = {
        let mut visited = vec![false; n];
        let mut count = 0usize;
        for start in 0..n {
            if visited[start] {
                continue;
            }
            count += 1;
            let mut stack = vec![start];
            while let Some(u) = stack.pop() {
                if visited[u] {
                    continue;
                }
                visited[u] = true;
                for &v in &adj[u] {
                    if !visited[v] {
                        stack.push(v);
                    }
                }
            }
        }
        count
    };
    let n_rings = if bonds.len() + n_components > n {
        bonds.len() + n_components - n
    } else {
        0
    };

    let n_aromatic = if !aromatic_atoms.is_empty() {
        aromatic_atoms.iter().filter(|&&a| a).count()
    } else {
        0
    };

    // Balaban J index (real definition, see `balaban_j`).
    let balaban_j = balaban_j(n, bonds);

    let sum_en: f64 = elements.iter().map(|&z| electronegativity(z)).sum();
    let sum_pol: f64 = elements.iter().map(|&z| atomic_polarizability(z)).sum();

    MolecularDescriptors {
        molecular_weight: mw,
        n_heavy_atoms: n_heavy,
        n_hydrogens: n_h,
        n_bonds: bonds.len(),
        n_rotatable_bonds: n_rot,
        n_hbd,
        n_hba,
        fsp3,
        total_abs_charge: total_abs,
        max_charge: max_q,
        min_charge: min_q,
        wiener_index: wiener,
        n_rings,
        n_aromatic,
        balaban_j,
        sum_electronegativity: sum_en,
        sum_polarizability: sum_pol,
    }
}

fn is_bond_in_ring(u: usize, v: usize, adj: &[Vec<usize>]) -> bool {
    let mut visited = vec![false; adj.len()];
    let mut stack = vec![u];
    visited[u] = true;
    while let Some(cur) = stack.pop() {
        for &nb in &adj[cur] {
            if (cur == u && nb == v) || (cur == v && nb == u) {
                continue;
            }
            if nb == v {
                return true;
            }
            if !visited[nb] {
                visited[nb] = true;
                stack.push(nb);
            }
        }
    }
    false
}

/// Compute 3D shape descriptors from atomic coordinates and masses.
///
/// `elements`: atomic numbers (used for mass weighting).
/// `positions`: 3D coordinates as flat [x0,y0,z0,x1,y1,z1,...].
///
/// Returns `Err` when the coordinate array does not match the atom count or
/// contains a non-finite value: a silent all-zero descriptor is a wrong
/// number, not an error report.
pub fn compute_3d_descriptors(elements: &[u8], positions: &[f64]) -> Result<Descriptors3D, String> {
    let n = elements.len();
    if n == 0 && positions.is_empty() {
        return Ok(Descriptors3D {
            radius_of_gyration: 0.0,
            asphericity: 0.0,
            eccentricity: 0.0,
            npr1: 0.0,
            npr2: 0.0,
            sphericity: 0.0,
            span: 0.0,
        });
    }
    crate::validation::validate_flat_geometry(elements, positions)?;

    let masses: Vec<f64> = elements.iter().map(|&z| atomic_weight(z)).collect();
    let total_mass: f64 = masses.iter().sum();

    // Center of mass
    let mut com = [0.0f64; 3];
    for i in 0..n {
        for k in 0..3 {
            com[k] += masses[i] * positions[i * 3 + k];
        }
    }
    for k in 0..3 {
        com[k] /= total_mass;
    }

    // Radius of gyration
    let mut rg2 = 0.0f64;
    for i in 0..n {
        let mut d2 = 0.0;
        for k in 0..3 {
            let d = positions[i * 3 + k] - com[k];
            d2 += d * d;
        }
        rg2 += masses[i] * d2;
    }
    rg2 /= total_mass;
    let rg = rg2.sqrt();

    // Gyration tensor (3x3 symmetric)
    let mut gt = [[0.0f64; 3]; 3];
    for i in 0..n {
        let r = [
            positions[i * 3] - com[0],
            positions[i * 3 + 1] - com[1],
            positions[i * 3 + 2] - com[2],
        ];
        for a in 0..3 {
            for b in 0..3 {
                gt[a][b] += masses[i] * r[a] * r[b];
            }
        }
    }
    for a in 0..3 {
        for b in 0..3 {
            gt[a][b] /= total_mass;
        }
    }

    // Eigenvalues of 3x3 symmetric matrix (analytical Cardano's method)
    let evals = eigenvalues_3x3_symmetric(&gt);
    let mut sorted = evals;
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let (l1, l2, l3) = (sorted[0].max(0.0), sorted[1].max(0.0), sorted[2].max(0.0));
    let sum_l = l1 + l2 + l3;

    let asphericity = if sum_l > 1e-14 {
        ((l1 - l2).powi(2) + (l2 - l3).powi(2) + (l1 - l3).powi(2)) / (2.0 * sum_l * sum_l)
    } else {
        0.0
    };

    let eccentricity = if l3 > 1e-14 {
        (1.0 - l1 / l3).sqrt().clamp(0.0, 1.0)
    } else {
        0.0
    };

    let (npr1, npr2) = if l3 > 1e-14 {
        (l1 / l3, l2 / l3)
    } else {
        (0.0, 0.0)
    };

    let sphericity = if l3 > 1e-14 {
        let prod = (l1 * l2 * l3).powf(1.0 / 3.0);
        (prod / l3).min(1.0)
    } else {
        0.0
    };

    // Molecular span: max pairwise distance
    let mut span = 0.0f64;
    for i in 0..n {
        for j in (i + 1)..n {
            let mut d2 = 0.0;
            for k in 0..3 {
                let d = positions[i * 3 + k] - positions[j * 3 + k];
                d2 += d * d;
            }
            span = span.max(d2.sqrt());
        }
    }

    Ok(Descriptors3D {
        radius_of_gyration: rg,
        asphericity,
        eccentricity,
        npr1,
        npr2,
        sphericity,
        span,
    })
}

/// Eigenvalues of a 3x3 symmetric matrix using Cardano's formula.
fn eigenvalues_3x3_symmetric(m: &[[f64; 3]; 3]) -> [f64; 3] {
    let p1 = m[0][1] * m[0][1] + m[0][2] * m[0][2] + m[1][2] * m[1][2];

    if p1.abs() < 1e-30 {
        // Already diagonal
        return [m[0][0], m[1][1], m[2][2]];
    }

    let q = (m[0][0] + m[1][1] + m[2][2]) / 3.0;
    let p2 = (m[0][0] - q).powi(2) + (m[1][1] - q).powi(2) + (m[2][2] - q).powi(2) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();

    // B = (1/p) * (A - q*I)
    let b = [
        [(m[0][0] - q) / p, m[0][1] / p, m[0][2] / p],
        [m[1][0] / p, (m[1][1] - q) / p, m[1][2] / p],
        [m[2][0] / p, m[2][1] / p, (m[2][2] - q) / p],
    ];

    let det_b = b[0][0] * (b[1][1] * b[2][2] - b[1][2] * b[2][1])
        - b[0][1] * (b[1][0] * b[2][2] - b[1][2] * b[2][0])
        + b[0][2] * (b[1][0] * b[2][1] - b[1][1] * b[2][0]);

    let r = det_b / 2.0;
    let r_clamped = r.clamp(-1.0, 1.0);
    let phi = r_clamped.acos() / 3.0;

    let eig1 = q + 2.0 * p * phi.cos();
    let eig3 = q + 2.0 * p * (phi + 2.0 * std::f64::consts::FRAC_PI_3).cos();
    let eig2 = 3.0 * q - eig1 - eig3;

    [eig1, eig2, eig3]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fsp3_counts_carbons_with_implicit_hydrogens() {
        // Heavy-atom ethene-less skeleton of propene: C-C=C, no explicit H.
        let desc = compute_descriptors(&[6, 6, 6], &[(0, 1, 1), (1, 2, 2)], &[], &[]);
        assert!((desc.fsp3 - 1.0 / 3.0).abs() < 1e-12, "{}", desc.fsp3);
    }

    #[test]
    fn test_descriptors_water() {
        let elements = [8u8, 1, 1];
        let bonds = [(0, 1, 1u8), (0, 2, 1)];
        let desc = compute_descriptors(&elements, &bonds, &[], &[]);
        assert_eq!(desc.n_heavy_atoms, 1);
        assert_eq!(desc.n_hydrogens, 2);
        assert_eq!(desc.n_bonds, 2);
        assert_eq!(desc.n_hbd, 1); // O-H
        assert_eq!(desc.n_hba, 1); // O
        assert!((desc.molecular_weight - 18.015).abs() < 0.01);
    }

    #[test]
    fn test_descriptors_methane() {
        let elements = [6u8, 1, 1, 1, 1];
        let bonds = [(0, 1, 1u8), (0, 2, 1), (0, 3, 1), (0, 4, 1)];
        let desc = compute_descriptors(&elements, &bonds, &[], &[]);
        assert_eq!(desc.n_heavy_atoms, 1);
        assert_eq!(desc.fsp3, 1.0); // all C are sp3
        assert_eq!(desc.n_rotatable_bonds, 0);
    }
}
