//! ANI inference with TorchANI conventions: AEVs, ensemble energy and
//! analytic forces for an [`AniModel`].
//!
//! For atom *i* with neighbours *j*, *k* (TorchANI / NeuroChem form):
//!
//! ```text
//! radial   G = 0.25 · exp(-η_R (r_ij - s_R)²) · f_c(r_ij; R_cr)
//! angular  G = 2 · ((1 + cos(θ_ijk - θ_s)) / 2)^ζ · exp(-η_A ((r_ij + r_ik)/2 - s_A)²)
//!              · f_c(r_ij; R_ca) · f_c(r_ik; R_ca),   θ_ijk = acos(0.95 · cos θ)
//! ```
//!
//! Radial features are grouped by neighbour species (η_R, s_R); angular
//! features by unordered species pair in row-major upper-triangle order
//! (η_A, ζ, s_A, θ_s). Every unordered neighbour pair counts once. The
//! energy is the ensemble mean of Σ_i net_{Z_i}(AEV_i) plus Σ_i SAE(Z_i), in
//! Hartree; forces are its exact negative gradient, in Hartree/Å.

use nalgebra::DVector;
use serde::{Deserialize, Serialize};

use super::cutoff::{cosine_cutoff, cosine_cutoff_deriv};
use super::model::{AevConstants, AniModel};
use super::neighbor::CellList;

/// The scale TorchANI applies to cos θ before `acos` (keeps it off ±1).
const COS_SCALE: f64 = 0.95;
/// Pairs closer than this are rejected as coincident atoms (Å).
const MIN_DISTANCE: f64 = 1e-8;

/// What to compute.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct AniConfig {
    /// Compute analytic forces (default `true`).
    pub compute_forces: bool,
    /// Return the per-atom AEVs (default `false`).
    pub output_aevs: bool,
}

impl Default for AniConfig {
    fn default() -> Self {
        Self {
            compute_forces: true,
            output_aevs: false,
        }
    }
}

/// Result of an ANI calculation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AniResult {
    /// Total energy (Hartree), self-atomic energies included.
    pub energy: f64,
    /// Forces −∂E/∂r (Hartree/Å); empty when not requested.
    pub forces: Vec<[f64; 3]>,
    /// Atomic numbers, as given.
    pub species: Vec<u8>,
    /// Per-atom energies (Hartree): ensemble-mean network output plus SAE.
    pub atomic_energies: Vec<f64>,
    /// Total energy of each ensemble member (Hartree).
    pub member_energies: Vec<f64>,
    /// Unbiased standard deviation of the member energies (Hartree); 0 for one member.
    pub energy_std: f64,
    /// Which model produced this result, with its attribution.
    pub model: String,
    /// Whether the model is an official file with a verified checksum.
    pub verified: bool,
    /// Per-atom AEVs, when requested.
    pub aevs: Option<Vec<Vec<f64>>>,
}

/// A neighbour seen from a centre atom.
struct Neighbor {
    index: usize,
    species: usize,
    r: f64,
    /// Vector from the centre atom to the neighbour (Å).
    v: [f64; 3],
}

impl AniModel {
    /// Energy (and forces) of a molecule. Positions in Å.
    ///
    /// # Errors
    /// Mismatched lengths, non-finite coordinates, elements the model does
    /// not cover, or coincident atoms.
    pub fn compute(
        &self,
        elements: &[u8],
        positions: &[[f64; 3]],
        config: &AniConfig,
    ) -> Result<AniResult, String> {
        if elements.len() != positions.len() {
            return Err(format!(
                "elements ({}) and positions ({}) differ in length",
                elements.len(),
                positions.len()
            ));
        }
        if elements.is_empty() {
            return Err("ANI needs at least one atom".into());
        }
        if positions.iter().flatten().any(|x| !x.is_finite()) {
            return Err("ANI positions must be finite".into());
        }
        let species = self.species_indices(elements)?;
        let aev = self.aev();
        let neighbors = neighbor_lists(positions, &species, aev.rcr)?;
        let aevs: Vec<DVector<f64>> = (0..elements.len())
            .map(|i| atom_aev(aev, self.species().len(), &neighbors[i]))
            .collect();

        let n_members = self.ensemble_size();
        let mut member_energies = vec![0.0; n_members];
        let mut atomic = vec![0.0; elements.len()];
        let mut d_e_d_aev: Vec<DVector<f64>> = Vec::new();
        for (i, &z) in elements.iter().enumerate() {
            let mut grad = DVector::zeros(aevs[i].len());
            for (m, nets) in self.members().iter().enumerate() {
                let net = &nets[&z];
                let out = if config.compute_forces {
                    let (out, g) = net.forward_and_gradient(&aevs[i]);
                    grad += g;
                    out
                } else {
                    net.forward(&aevs[i])
                };
                member_energies[m] += out;
                atomic[i] += out;
            }
            atomic[i] = atomic[i] / n_members as f64 + self.self_energy(z).unwrap_or(0.0);
            if config.compute_forces {
                d_e_d_aev.push(grad / n_members as f64);
            }
        }
        let sae_total: f64 = elements
            .iter()
            .map(|z| self.self_energy(*z).unwrap_or(0.0))
            .sum();
        for e in &mut member_energies {
            *e += sae_total;
        }
        let energy = member_energies.iter().sum::<f64>() / n_members as f64;
        let energy_std = if n_members > 1 {
            let var = member_energies
                .iter()
                .map(|e| (e - energy).powi(2))
                .sum::<f64>()
                / (n_members - 1) as f64;
            var.sqrt()
        } else {
            0.0
        };

        let forces = if config.compute_forces {
            let mut grad = vec![[0.0; 3]; elements.len()];
            for i in 0..elements.len() {
                accumulate_gradient(
                    aev,
                    self.species().len(),
                    i,
                    &neighbors[i],
                    &d_e_d_aev[i],
                    &mut grad,
                );
            }
            grad.iter().map(|g| [-g[0], -g[1], -g[2]]).collect()
        } else {
            Vec::new()
        };

        Ok(AniResult {
            energy,
            forces,
            species: elements.to_vec(),
            atomic_energies: atomic,
            member_energies,
            energy_std,
            model: self.provenance(),
            verified: self.verified(),
            aevs: config
                .output_aevs
                .then(|| aevs.iter().map(|a| a.as_slice().to_vec()).collect()),
        })
    }

    /// Per-atom AEVs (TorchANI layout) for a molecule.
    pub fn aevs(&self, elements: &[u8], positions: &[[f64; 3]]) -> Result<Vec<Vec<f64>>, String> {
        let config = AniConfig {
            compute_forces: false,
            output_aevs: true,
        };
        Ok(self
            .compute(elements, positions, &config)?
            .aevs
            .unwrap_or_default())
    }

    fn species_indices(&self, elements: &[u8]) -> Result<Vec<usize>, String> {
        elements
            .iter()
            .enumerate()
            .map(|(atom, &z)| {
                self.species_index(z).ok_or_else(|| {
                    let supported: Vec<&str> = self.species().iter().map(|z| symbol(*z)).collect();
                    format!(
                        "{} does not cover {} (Z={z}) at atom {atom}; supported elements: {}",
                        self.label(),
                        symbol(z),
                        supported.join(", ")
                    )
                })
            })
            .collect()
    }
}

fn symbol(z: u8) -> &'static str {
    const SYMBOLS: [&str; 119] = [
        "?", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P",
        "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",
        "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
        "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re",
        "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
        "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db",
        "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",
    ];
    SYMBOLS.get(z as usize).copied().unwrap_or("?")
}

/// Neighbours within `rcr` of every atom (both directions).
fn neighbor_lists(
    positions: &[[f64; 3]],
    species: &[usize],
    rcr: f64,
) -> Result<Vec<Vec<Neighbor>>, String> {
    let mut lists: Vec<Vec<Neighbor>> = (0..positions.len()).map(|_| Vec::new()).collect();
    if positions.len() < 2 {
        return Ok(lists);
    }
    let cells = CellList::try_new(positions, rcr)?;
    for pair in cells.find_neighbors(positions) {
        let (i, j) = (pair.i, pair.j);
        let v = [
            positions[j][0] - positions[i][0],
            positions[j][1] - positions[i][1],
            positions[j][2] - positions[i][2],
        ];
        let r = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if r < MIN_DISTANCE {
            return Err(format!(
                "atoms {i} and {j} coincide; ANI needs distinct positions"
            ));
        }
        if r > rcr {
            continue;
        }
        lists[i].push(Neighbor {
            index: j,
            species: species[j],
            r,
            v,
        });
        lists[j].push(Neighbor {
            index: i,
            species: species[i],
            r,
            v: [-v[0], -v[1], -v[2]],
        });
    }
    Ok(lists)
}

/// Row-major upper-triangle index of the unordered species pair (a, b).
fn pair_index(a: usize, b: usize, n: usize) -> usize {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    a * n - a * a.saturating_sub(1) / 2 + (b - a)
}

fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Angular quantities shared by the AEV and its gradient.
struct Triple {
    cos: f64,
    theta: f64,
    r_mean: f64,
    fc_j: f64,
    fc_k: f64,
}

fn triple(aev: &AevConstants, j: &Neighbor, k: &Neighbor) -> Triple {
    let cos = dot(&j.v, &k.v) / (j.r * k.r).max(1e-10);
    Triple {
        cos,
        theta: (COS_SCALE * cos).acos(),
        r_mean: 0.5 * (j.r + k.r),
        fc_j: cosine_cutoff(j.r, aev.rca),
        fc_k: cosine_cutoff(k.r, aev.rca),
    }
}

fn atom_aev(aev: &AevConstants, n_species: usize, neighbors: &[Neighbor]) -> DVector<f64> {
    let radial_len = aev.radial_len();
    let angular_len = aev.angular_len();
    let mut out = DVector::zeros(aev.aev_len(n_species));
    for nb in neighbors {
        let fc = cosine_cutoff(nb.r, aev.rcr);
        let base = nb.species * radial_len;
        let mut f = 0;
        for &eta in &aev.eta_r {
            for &shift in &aev.shf_r {
                out[base + f] += 0.25 * (-eta * (nb.r - shift).powi(2)).exp() * fc;
                f += 1;
            }
        }
    }
    let angular: Vec<&Neighbor> = neighbors.iter().filter(|n| n.r <= aev.rca).collect();
    let angular_start = n_species * radial_len;
    for (a, j) in angular.iter().enumerate() {
        for k in &angular[a + 1..] {
            let t = triple(aev, j, k);
            let base = angular_start + pair_index(j.species, k.species, n_species) * angular_len;
            let mut f = 0;
            for &eta in &aev.eta_a {
                for &zeta in &aev.zeta {
                    for &shift in &aev.shf_a {
                        let radial = (-eta * (t.r_mean - shift).powi(2)).exp();
                        for &section in &aev.shf_z {
                            let ang = ((1.0 + (t.theta - section).cos()) / 2.0).powf(zeta);
                            out[base + f] += 2.0 * ang * radial * t.fc_j * t.fc_k;
                            f += 1;
                        }
                    }
                }
            }
        }
    }
    out
}

/// Add ∂(Σ_f g_f G_f(i))/∂r to `grad` for the AEV of centre atom `i`.
fn accumulate_gradient(
    aev: &AevConstants,
    n_species: usize,
    i: usize,
    neighbors: &[Neighbor],
    g: &DVector<f64>,
    grad: &mut [[f64; 3]],
) {
    let radial_len = aev.radial_len();
    let angular_len = aev.angular_len();
    for nb in neighbors {
        let fc = cosine_cutoff(nb.r, aev.rcr);
        let dfc = cosine_cutoff_deriv(nb.r, aev.rcr);
        let base = nb.species * radial_len;
        let mut d_dr = 0.0;
        let mut f = 0;
        for &eta in &aev.eta_r {
            for &shift in &aev.shf_r {
                let e = 0.25 * (-eta * (nb.r - shift).powi(2)).exp();
                d_dr += g[base + f] * e * (-2.0 * eta * (nb.r - shift) * fc + dfc);
                f += 1;
            }
        }
        // ∂r/∂r_nb = v/r, ∂r/∂r_i = −v/r.
        for c in 0..3 {
            let d = d_dr * nb.v[c] / nb.r;
            grad[nb.index][c] += d;
            grad[i][c] -= d;
        }
    }
    let angular: Vec<&Neighbor> = neighbors.iter().filter(|n| n.r <= aev.rca).collect();
    let angular_start = n_species * radial_len;
    for (a, j) in angular.iter().enumerate() {
        for k in &angular[a + 1..] {
            let t = triple(aev, j, k);
            let dfc_j = cosine_cutoff_deriv(j.r, aev.rca);
            let dfc_k = cosine_cutoff_deriv(k.r, aev.rca);
            let scaled = COS_SCALE * t.cos;
            // dθ/dcos for θ = acos(0.95 cos).
            let dtheta_dcos = -COS_SCALE / (1.0 - scaled * scaled).max(1e-300).sqrt();
            let base = angular_start + pair_index(j.species, k.species, n_species) * angular_len;
            let (mut d_cos, mut d_rj, mut d_rk) = (0.0, 0.0, 0.0);
            let mut f = 0;
            for &eta in &aev.eta_a {
                for &zeta in &aev.zeta {
                    for &shift in &aev.shf_a {
                        let radial = (-eta * (t.r_mean - shift).powi(2)).exp();
                        // dR/dr_j = dR/dr_k = R · (−2η(r̄ − s)) · ½.
                        let d_radial = radial * (-eta * (t.r_mean - shift));
                        for &section in &aev.shf_z {
                            let w = g[base + f];
                            f += 1;
                            if w == 0.0 {
                                continue;
                            }
                            let base_a = (1.0 + (t.theta - section).cos()) / 2.0;
                            let ang = base_a.powf(zeta);
                            let d_ang_dtheta = if base_a > 0.0 {
                                zeta * base_a.powf(zeta - 1.0) * (-(t.theta - section).sin() / 2.0)
                            } else {
                                0.0
                            };
                            d_cos +=
                                w * 2.0 * d_ang_dtheta * dtheta_dcos * radial * t.fc_j * t.fc_k;
                            d_rj += w * 2.0 * ang * (d_radial * t.fc_j + radial * dfc_j) * t.fc_k;
                            d_rk += w * 2.0 * ang * (d_radial * t.fc_k + radial * dfc_k) * t.fc_j;
                        }
                    }
                }
            }
            let inv = 1.0 / (j.r * k.r);
            for c in 0..3 {
                // cos = v_j·v_k/(r_j r_k)
                let dcos_dvj = k.v[c] * inv - t.cos * j.v[c] / (j.r * j.r);
                let dcos_dvk = j.v[c] * inv - t.cos * k.v[c] / (k.r * k.r);
                let gj = d_cos * dcos_dvj + d_rj * j.v[c] / j.r;
                let gk = d_cos * dcos_dvk + d_rk * k.v[c] / k.r;
                grad[j.index][c] += gj;
                grad[k.index][c] += gk;
                grad[i][c] -= gj + gk;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::model::test_support::synthetic_model_bytes;
    use super::*;

    fn toy(members: usize) -> AniModel {
        AniModel::from_bytes(&synthetic_model_bytes("toy", "toy", members)).unwrap()
    }

    fn water() -> (Vec<u8>, Vec<[f64; 3]>) {
        (
            vec![8, 1, 1, 8, 1],
            vec![
                [0.0, 0.0, 0.1173],
                [0.0, 0.7572, -0.4692],
                [0.0, -0.7572, -0.4692],
                [2.1, 0.3, 0.2],
                [2.6, 1.0, 0.5],
            ],
        )
    }

    #[test]
    fn pair_index_matches_torchani_triu() {
        // torchani triu_index for 7 species, first rows.
        let n = 7;
        assert_eq!(pair_index(0, 0, n), 0);
        assert_eq!(pair_index(0, 6, n), 6);
        assert_eq!(pair_index(1, 1, n), 7);
        assert_eq!(pair_index(2, 1, n), 8);
        assert_eq!(pair_index(2, 2, n), 13);
        assert_eq!(pair_index(6, 6, n), 27);
    }

    #[test]
    fn forces_match_five_point_fd() {
        let model = toy(3);
        let (z, pos) = water();
        let r = model.compute(&z, &pos, &AniConfig::default()).unwrap();
        let h = 1e-4;
        for a in 0..pos.len() {
            for c in 0..3 {
                let e = |d: f64| {
                    let mut p = pos.clone();
                    p[a][c] += d;
                    model
                        .compute(
                            &z,
                            &p,
                            &AniConfig {
                                compute_forces: false,
                                output_aevs: false,
                            },
                        )
                        .unwrap()
                        .energy
                };
                let fd = -(-e(2.0 * h) + 8.0 * e(h) - 8.0 * e(-h) + e(-2.0 * h)) / (12.0 * h);
                assert!(
                    (fd - r.forces[a][c]).abs() < 1e-6,
                    "atom {a} comp {c}: fd {fd} vs {}",
                    r.forces[a][c]
                );
            }
        }
    }

    #[test]
    fn ensemble_energy_is_member_mean() {
        let model = toy(3);
        let (z, pos) = water();
        let r = model.compute(&z, &pos, &AniConfig::default()).unwrap();
        assert_eq!(r.member_energies.len(), 3);
        let mean = r.member_energies.iter().sum::<f64>() / 3.0;
        assert!((mean - r.energy).abs() < 1e-12);
        assert!((r.atomic_energies.iter().sum::<f64>() - r.energy).abs() < 1e-10);
        assert!(r.energy_std > 0.0);
    }

    #[test]
    fn unsupported_element_is_error() {
        let err = toy(1)
            .compute(
                &[8, 26],
                &[[0.0; 3], [2.0, 0.0, 0.0]],
                &AniConfig::default(),
            )
            .unwrap_err();
        assert!(err.contains("Fe") && err.contains("Z=26"), "{err}");
        assert!(err.contains("H, O"), "{err}");
    }

    #[test]
    fn isolated_atom_energy_is_sae_plus_net() {
        let model = toy(2);
        let r = model
            .compute(&[1], &[[0.0; 3]], &AniConfig::default())
            .unwrap();
        let zero = DVector::zeros(16);
        let net: f64 = model
            .members()
            .iter()
            .map(|m| m[&1].forward(&zero))
            .sum::<f64>()
            / 2.0;
        assert!((r.energy - (net - 0.5)).abs() < 1e-12);
        assert_eq!(r.forces, vec![[0.0, 0.0, 0.0]]);
        // A distant second atom (beyond Rcr = 4 Å) changes nothing for the first.
        let far = model
            .compute(&[1, 1], &[[0.0; 3], [9.0, 0.0, 0.0]], &AniConfig::default())
            .unwrap();
        assert!((far.atomic_energies[0] - r.atomic_energies[0]).abs() < 1e-12);
    }

    #[test]
    fn coincident_atoms_are_rejected() {
        let err = toy(1)
            .compute(&[1, 1], &[[0.0; 3], [0.0; 3]], &AniConfig::default())
            .unwrap_err();
        assert!(err.contains("coincide"), "{err}");
    }

    #[test]
    fn aev_layout_and_radial_prefactor() {
        let model = toy(1);
        // H–H at 0.9 Å: radial term for shift 0.9 is 0.25·fc(0.9; 4.0).
        let aevs = model.aevs(&[1, 1], &[[0.0; 3], [0.9, 0.0, 0.0]]).unwrap();
        let fc = 0.5 * (std::f64::consts::PI * 0.9 / 4.0).cos() + 0.5;
        assert!((aevs[0][0] - 0.25 * fc).abs() < 1e-14);
        assert_eq!(aevs[0][2], 0.0); // no O neighbour
        assert_eq!(aevs[0].len(), 16);
    }
}
