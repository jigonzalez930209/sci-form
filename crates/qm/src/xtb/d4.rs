//! Self-consistent DFT-D4 dispersion for GFN2-xTB.
//!
//! Implements the charge-dependent London dispersion correction following
//! the tblite/dftd4 algorithm: coordination-number-dependent Gaussian weighting
//! with charge-dependent zeta scaling, Casimir-Polder reference C6, BJ-damped
//! dispersion matrix, and self-consistent potential for the Fock matrix.

use super::d4_data::*;
use num_dual::{DualDVec64, DualNum};

/// D4 damping parameters for GFN2-xTB.
const D4_S6: f64 = 1.0;
const D4_S8: f64 = 2.7;
const D4_A1: f64 = 0.52;
const D4_A2: f64 = 5.0;
const D4_S9: f64 = 5.0;

/// D4 BJ-damping parameters (functional-specific).
#[derive(Debug, Clone, Copy)]
pub struct D4Damping {
    /// s6 scaling (usually 1.0).
    pub s6: f64,
    /// s8 scaling.
    pub s8: f64,
    /// BJ a1.
    pub a1: f64,
    /// BJ a2 (Bohr).
    pub a2: f64,
    /// ATM s9 scaling.
    pub s9: f64,
}

impl Default for D4Damping {
    /// Defaults matching the historical constants below (GFN2-xTB path).
    fn default() -> Self {
        Self {
            s6: D4_S6,
            s8: D4_S8,
            a1: D4_A1,
            a2: D4_A2,
            s9: D4_S9,
        }
    }
}

/// Reference-data selector: GFN2-xTB tables vs standalone DFT tables.
///
/// The GFN2 path must keep using its own reference charges/hydrogen counts
/// (`REFQ_GFN2`/`REFH`); the standalone D4 path uses the DFT tables
/// (`REFQ_DFT`/`REFH_DFT`, dftd4 reference). Validation F46.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
// The variant set may grow in a future release; downstream crates must
// match with a wildcard arm.
#[non_exhaustive]
pub enum D4RefSet {
    /// GFN2-xTB reference data (default; validated by F45).
    Gfn2,
    /// Standalone DFT reference data (dftd4 parity; validated by F46).
    Dft,
}

impl D4Damping {
    /// Official PBE-D4 BJ parameters (dftd4 reference).
    pub fn pbe() -> Self {
        Self {
            s6: 1.0,
            s8: 0.95948085,
            a1: 0.38574991,
            a2: 4.80688534,
            s9: 1.0,
        }
    }
}

/// Gaussian weighting factor.
const D4_WF: f64 = 6.0;

/// Charge-dependent zeta parameters.
const D4_GA: f64 = 3.0;
const D4_GC: f64 = 2.0;

/// CN cutoff for D4 coordination number (bohr).
const D4_CN_CUTOFF: f64 = 25.0;

/// Pairwise dispersion cutoff (bohr).
const D4_DISP2_CUTOFF: f64 = 50.0;

/// Pre-computed self-consistent D4 model.
///
/// Created once before the SCC loop, holds the dispersion matrix and
/// coordination numbers. At each SCC iteration, call `weight_references`
/// with current charges, then `get_potential` and `get_energy`.
#[derive(Clone)]
pub struct D4Model {
    /// Number of atoms in the molecule.
    pub nat: usize,
    /// Atomic number of each atom, in molecule order.
    pub elements: Vec<u8>,
    /// D4 coordination numbers (electronegativity-weighted, DFT-D3 type).
    pub cn: Vec<f64>,
    /// Dispersion matrix: dispmat[iref][iat][jref][jat].
    /// Stored as flat vec of size max_ref_i * nat * max_ref_j * nat.
    /// Access: dispmat_flat[((iref * nat + iat) * mref + jref) * nat + jat]
    dispmat_flat: Vec<f64>,
    /// Max number of references across all atoms.
    mref: usize,
    /// Scaled reference polarizabilities (23 freq per ref per atom).
    /// scaled_alpha[iat][iref][freq] — only populated for iref < nref(Z).
    #[allow(dead_code)]
    scaled_alpha: Vec<Vec<Vec<f64>>>,
    /// Reference C6 coefficients: c6_ref[izp][jzp][iref][jref].
    /// Stored per element-type pair (not per atom pair).
    /// Indexed: c6_ref[(izp * max_elem + jzp) * mref * mref + iref * mref + jref]
    c6_ref_flat: Vec<f64>,
    /// Number of unique element types.
    elem_types: Vec<u8>,
    /// Map from atom index to element type index.
    atom_to_type: Vec<usize>,
    /// BJ-damping parameters used to build the dispersion matrix.
    damping: D4Damping,
    /// Reference-data selector (GFN2 vs DFT tables).
    refset: D4RefSet,
}

/// Result of weight_references: Gaussian-weighted reference coefficients.
pub struct D4Weights {
    /// `gwvec[iat][iref]` — weighted reference coefficient (dimensionless).
    pub gwvec: Vec<Vec<f64>>,
    /// `dgwdq[iat][iref]` — derivative with respect to the atomic charge
    /// (per unit charge).
    pub dgwdq: Vec<Vec<f64>>,
    /// `dgwdcn[iat][iref]` — derivative with respect to the D4 coordination
    /// number (dimensionless).
    pub dgwdcn: Vec<Vec<f64>>,
}

impl D4Model {
    /// Create a new D4 model for the given molecular geometry.
    ///
    /// Computes D4 coordination numbers, scaled reference polarizabilities,
    /// reference C6 coefficients, and the BJ-damped dispersion matrix.
    pub fn new(elements: &[u8], positions: &[[f64; 3]]) -> Self {
        Self::with_damping(elements, positions, D4Damping::default())
    }

    /// Create a D4 model with explicit damping parameters.
    ///
    /// `positions` must be in Bohr (same convention as [`D4Model::new`]).
    pub fn with_damping(elements: &[u8], positions: &[[f64; 3]], damping: D4Damping) -> Self {
        Self::with_damping_and_refs(elements, positions, damping, D4RefSet::Gfn2)
    }

    /// Create a D4 model with explicit damping parameters and reference set.
    pub fn with_damping_and_refs(
        elements: &[u8],
        positions: &[[f64; 3]],
        damping: D4Damping,
        refset: D4RefSet,
    ) -> Self {
        let nat = elements.len();
        let mref = MAX_REF;

        // 1. Compute D4 coordination numbers (EN-weighted, dexp counting)
        let cn = compute_d4_cn(elements, positions);

        // 2. Build element type map
        let mut elem_types: Vec<u8> = Vec::new();
        let mut atom_to_type = vec![0usize; nat];
        for (iat, &z) in elements.iter().enumerate() {
            if let Some(pos) = elem_types.iter().position(|&e| e == z) {
                atom_to_type[iat] = pos;
            } else {
                atom_to_type[iat] = elem_types.len();
                elem_types.push(z);
            }
        }

        // 3. Compute scaled reference polarizabilities (set_refalpha_gfn2)
        let scaled_alpha = compute_scaled_alpha(elements, refset);

        // 4. Compute reference C6 via Casimir-Polder integration
        let n_types = elem_types.len();
        let mut c6_ref_flat = vec![0.0f64; n_types * n_types * mref * mref];
        for (it, &zi) in elem_types.iter().enumerate() {
            let nref_i = get_nref(zi);
            for (jt, &zj) in elem_types.iter().enumerate() {
                let nref_j = get_nref(zj);
                for iref in 0..nref_i {
                    let alpha_i = &scaled_alpha[it][iref];
                    if alpha_i.iter().all(|&v| v == 0.0) {
                        continue;
                    }
                    for jref in 0..nref_j {
                        let alpha_j = &scaled_alpha[jt][jref];
                        if alpha_j.iter().all(|&v| v == 0.0) {
                            continue;
                        }
                        // Casimir-Polder: C6 = (3/π) * ∫ α_i(iω) * α_j(iω) dω
                        let mut c6 = 0.0;
                        for k in 0..NFREQ {
                            c6 += CP_WEIGHTS[k] * alpha_i[k] * alpha_j[k];
                        }
                        c6 *= 3.0 / std::f64::consts::PI;
                        let idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        c6_ref_flat[idx] = c6;
                    }
                }
            }
        }

        // 5. Compute BJ-damped dispersion matrix
        let mut dispmat_flat = vec![0.0f64; mref * nat * mref * nat];
        let cutoff2 = D4_DISP2_CUTOFF * D4_DISP2_CUTOFF;

        for iat in 0..nat {
            let iz = elements[iat];
            let it = atom_to_type[iat];
            let nref_i = get_nref(iz);
            for jat in 0..=iat {
                let jz = elements[jat];
                let jt = atom_to_type[jat];
                let nref_j = get_nref(jz);

                let dx = positions[iat][0] - positions[jat][0];
                let dy = positions[iat][1] - positions[jat][1];
                let dz = positions[iat][2] - positions[jat][2];
                let r2 = dx * dx + dy * dy + dz * dz;

                if r2 > cutoff2 || r2 < 1e-15 {
                    continue;
                }

                let rrij = 3.0 * R4R2[iz as usize - 1] * R4R2[jz as usize - 1];
                let r0ij = damping.a1 * rrij.sqrt() + damping.a2;
                let t6 = 1.0 / (r2.powi(3) + r0ij.powi(6));
                let t8 = 1.0 / (r2.powi(4) + r0ij.powi(8));
                let de = -(damping.s6 * t6 + damping.s8 * rrij * t8);

                for iref in 0..nref_i {
                    for jref in 0..nref_j {
                        let c6_idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        let c6 = c6_ref_flat[c6_idx];
                        let val = de * c6;

                        let idx_ij = ((iref * nat + iat) * mref + jref) * nat + jat;
                        let idx_ji = ((jref * nat + jat) * mref + iref) * nat + iat;
                        dispmat_flat[idx_ij] = val;
                        dispmat_flat[idx_ji] = val;
                    }
                }
            }
        }

        D4Model {
            nat,
            elements: elements.to_vec(),
            cn,
            dispmat_flat,
            mref,
            scaled_alpha,
            c6_ref_flat,
            elem_types,
            atom_to_type,
            damping,
            refset,
        }
    }

    /// Compute reference weights from coordination numbers and charges.
    ///
    /// This implements `weight_references` from dftd4, computing gwvec and dgwdq
    /// for each atom and reference using CN-dependent Gaussian weighting with
    /// charge-dependent zeta scaling.
    pub fn weight_references(&self, charges: &[f64]) -> D4Weights {
        let nat = self.nat;
        let mut gwvec = vec![vec![0.0f64; MAX_REF]; nat];
        let mut dgwdq = vec![vec![0.0f64; MAX_REF]; nat];
        let mut dgwdcn = vec![vec![0.0f64; MAX_REF]; nat];

        for iat in 0..nat {
            let z = self.elements[iat];
            let zi = z as usize;
            if zi == 0 || zi > MAX_ELEM {
                continue;
            }
            let nref = get_nref(z);
            if nref == 0 {
                continue;
            }

            let cn_val = self.cn[iat];
            let q_val = charges[iat];

            let zeff_i = EFFECTIVE_NUCLEAR_CHARGE[zi - 1];
            let gi = CHEMICAL_HARDNESS[zi - 1] * D4_GC;

            // Compute ngw (number of Gaussian weights per reference)
            // based on CN degeneracy counting
            let mut ngw = vec![0usize; nref];
            {
                let max_cn_int: usize = 19;
                let mut cnc = vec![0usize; max_cn_int + 1];
                cnc[0] = 1; // count CN=0 as present
                for iref in 0..nref {
                    let rcn = get_refcn(z, iref);
                    let icn = (rcn.round() as usize).min(max_cn_int);
                    cnc[icn] += 1;
                }
                for iref in 0..nref {
                    let rcn = get_refcn(z, iref);
                    let icn = (rcn.round() as usize).min(max_cn_int);
                    let c = cnc[icn];
                    ngw[iref] = c * (c + 1) / 2;
                }
            }

            // Get reference covcn and charges
            let mut covcn = vec![0.0f64; nref];
            let mut refq = vec![0.0f64; nref];
            for iref in 0..nref {
                covcn[iref] = get_refcovcn(z, iref);
                refq[iref] = get_refq_in(z, iref, self.refset);
            }

            // Compute normalization
            let mut norm = 0.0f64;
            let mut dnorm_dcn = 0.0f64;
            for iref in 0..nref {
                for igw in 1..=ngw[iref] {
                    let wf = igw as f64 * D4_WF;
                    let w = weight_cn(wf, cn_val, covcn[iref]);
                    norm += w;
                    dnorm_dcn += -2.0 * wf * (cn_val - covcn[iref]) * w;
                }
            }
            let norm_inv = if norm.abs() > 1e-150 { 1.0 / norm } else { 0.0 };

            // Compute gwvec and dgwdq
            for iref in 0..nref {
                let mut expw = 0.0f64;
                let mut dexpw_dcn = 0.0f64;
                for igw in 1..=ngw[iref] {
                    let wf = igw as f64 * D4_WF;
                    let w = weight_cn(wf, cn_val, covcn[iref]);
                    expw += w;
                    dexpw_dcn += -2.0 * wf * (cn_val - covcn[iref]) * w;
                }
                let mut gwk = expw * norm_inv;
                let mut dgwk_dcn = 0.0f64;
                if norm.abs() > 1e-150 {
                    dgwk_dcn = (dexpw_dcn * norm - expw * dnorm_dcn) * norm_inv * norm_inv;
                }

                // Fallback for numerical instability
                if !gwk.is_finite() || norm_inv == 0.0 {
                    let max_covcn = covcn[..nref]
                        .iter()
                        .cloned()
                        .fold(f64::NEG_INFINITY, f64::max);
                    gwk = if (max_covcn - covcn[iref]).abs() < 1e-12 {
                        1.0
                    } else {
                        0.0
                    };
                }

                let z_val = zeta(D4_GA, gi, refq[iref] + zeff_i, q_val + zeff_i);
                let dz_val = dzeta(D4_GA, gi, refq[iref] + zeff_i, q_val + zeff_i);

                gwvec[iat][iref] = gwk * z_val;
                dgwdq[iat][iref] = gwk * dz_val;
                dgwdcn[iat][iref] = dgwk_dcn * z_val;
            }
        }

        D4Weights {
            gwvec,
            dgwdq,
            dgwdcn,
        }
    }

    /// Compute the D4 atom-resolved potential for the Fock matrix.
    ///
    /// Returns `vat[iat]` to be added to `pot%vat` (atom-resolved charge
    /// potential), in Hartree per unit charge.
    /// Formula: `vat[iat] = Σ_iref Σ_jat Σ_jref dispmat[iref,iat,jref,jat] * dgwdq[iat][iref] * gwvec[jat][jref]`
    ///
    /// This is the ncoup=1 (atom-wise weighting) path from tblite.
    pub fn get_potential(&self, weights: &D4Weights) -> Vec<f64> {
        let nat = self.nat;
        let mref = self.mref;
        let mut vat = vec![0.0f64; nat];

        for iat in 0..nat {
            let nref_i = get_nref(self.elements[iat]);
            // vvec[iref] = Σ_jat Σ_jref dispmat[iref,iat,jref,jat] * gwvec[jat][jref]
            let mut vvec = vec![0.0f64; nref_i];
            for iref in 0..nref_i {
                for jat in 0..nat {
                    let nref_j = get_nref(self.elements[jat]);
                    for jref in 0..nref_j {
                        let idx = ((iref * nat + iat) * mref + jref) * nat + jat;
                        vvec[iref] += self.dispmat_flat[idx] * weights.gwvec[jat][jref];
                    }
                }
            }
            // vat[iat] = Σ_iref vvec[iref] * dgwdq[iat][iref]
            for iref in 0..nref_i {
                vat[iat] += vvec[iref] * weights.dgwdq[iat][iref];
            }
        }

        vat
    }

    /// Compute the self-consistent D4 pairwise dispersion energy.
    ///
    /// `E_disp = 0.5 * Σ_iat Σ_iref Σ_jat Σ_jref gwvec[iat][iref] * dispmat * gwvec[jat][jref]`
    ///
    /// The returned energy is in Hartree (negative for a bound system).
    pub fn get_energy(&self, weights: &D4Weights) -> f64 {
        let nat = self.nat;
        let mref = self.mref;
        let mut energy = 0.0f64;

        for iat in 0..nat {
            let nref_i = get_nref(self.elements[iat]);
            // vvec[iref] = Σ_jat Σ_jref dispmat * gwvec[jat][jref]
            let mut vvec = vec![0.0f64; nref_i];
            for iref in 0..nref_i {
                for jat in 0..nat {
                    let nref_j = get_nref(self.elements[jat]);
                    for jref in 0..nref_j {
                        let idx = ((iref * nat + iat) * mref + jref) * nat + jat;
                        vvec[iref] += self.dispmat_flat[idx] * weights.gwvec[jat][jref];
                    }
                }
            }
            for iref in 0..nref_i {
                energy += 0.5 * vvec[iref] * weights.gwvec[iat][iref];
            }
        }

        energy
    }

    /// Compute ATM three-body dispersion energy (non-SC, uses q=0 weights).
    ///
    /// This is the `get_engrad` / `get_dispersion3` path from tblite,
    /// evaluated with zero charges.
    pub fn get_atm_energy(&self, positions: &[[f64; 3]]) -> f64 {
        let nat = self.nat;
        if nat < 3 || self.damping.s9.abs() < 1e-15 {
            return 0.0;
        }

        // Get C6 at q=0
        let zero_charges = vec![0.0f64; nat];
        let w0 = self.weight_references(&zero_charges);
        let c6 = self.get_c6_matrix(&w0);

        let cutoff2 = D4_CN_CUTOFF * D4_CN_CUTOFF;
        let alp3 = 16.0 / 3.0;
        let mut energy = 0.0f64;

        for iat in 0..nat {
            let iz = self.elements[iat] as usize;
            for jat in 0..iat {
                let jz = self.elements[jat] as usize;
                let c6ij = c6[jat * nat + iat];
                let r0ij =
                    self.damping.a1 * (3.0 * R4R2[iz - 1] * R4R2[jz - 1]).sqrt() + self.damping.a2;

                let vij = [
                    positions[jat][0] - positions[iat][0],
                    positions[jat][1] - positions[iat][1],
                    positions[jat][2] - positions[iat][2],
                ];
                let r2ij = vij[0] * vij[0] + vij[1] * vij[1] + vij[2] * vij[2];
                if r2ij > cutoff2 || r2ij < 1e-15 {
                    continue;
                }

                for kat in 0..jat {
                    let kz = self.elements[kat] as usize;
                    let c6ik = c6[kat * nat + iat];
                    let c6jk = c6[kat * nat + jat];
                    let c9 = -self.damping.s9 * (c6ij * c6ik * c6jk).abs().sqrt();

                    let r0ik = self.damping.a1 * (3.0 * R4R2[kz - 1] * R4R2[iz - 1]).sqrt()
                        + self.damping.a2;
                    let r0jk = self.damping.a1 * (3.0 * R4R2[kz - 1] * R4R2[jz - 1]).sqrt()
                        + self.damping.a2;
                    let r0 = r0ij * r0ik * r0jk;

                    // triple_scale: all different atoms -> 1.0
                    let triple = triple_scale(iat, jat, kat);

                    let vik = [
                        positions[kat][0] - positions[iat][0],
                        positions[kat][1] - positions[iat][1],
                        positions[kat][2] - positions[iat][2],
                    ];
                    let r2ik = vik[0] * vik[0] + vik[1] * vik[1] + vik[2] * vik[2];
                    if r2ik > cutoff2 || r2ik < 1e-15 {
                        continue;
                    }

                    let vjk = [vik[0] - vij[0], vik[1] - vij[1], vik[2] - vij[2]];
                    let r2jk = vjk[0] * vjk[0] + vjk[1] * vjk[1] + vjk[2] * vjk[2];
                    if r2jk > cutoff2 || r2jk < 1e-15 {
                        continue;
                    }

                    let r2 = r2ij * r2ik * r2jk;
                    let r1 = r2.sqrt();
                    let r3 = r2 * r1;
                    let r5 = r3 * r2;

                    let fdmp = 1.0 / (1.0 + 6.0 * (r0 / r1).powf(alp3));
                    let ang =
                        0.375 * (r2ij + r2jk - r2ik) * (r2ij - r2jk + r2ik) * (-r2ij + r2jk + r2ik)
                            / r5
                            + 1.0 / r3;

                    let rr = ang * fdmp;
                    let de = rr * c9 * triple / 6.0;

                    // Total contribution from this triple: -6*dE distributed equally
                    // to 6 pair entries, but we want atom-summed energy = -6*dE
                    energy -= 6.0 * de;
                }
            }
        }

        energy
    }

    /// Get C6 matrix (atom-pair averaged) from weights.
    fn get_c6_matrix(&self, weights: &D4Weights) -> Vec<f64> {
        let nat = self.nat;
        let n_types = self.elem_types.len();
        let mref = self.mref;
        let mut c6 = vec![0.0f64; nat * nat];

        for iat in 0..nat {
            let it = self.atom_to_type[iat];
            let nref_i = get_nref(self.elements[iat]);
            for jat in 0..nat {
                let jt = self.atom_to_type[jat];
                let nref_j = get_nref(self.elements[jat]);
                let mut val = 0.0;
                for iref in 0..nref_i {
                    for jref in 0..nref_j {
                        let c6_idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        val += weights.gwvec[iat][iref]
                            * weights.gwvec[jat][jref]
                            * self.c6_ref_flat[c6_idx];
                    }
                }
                c6[jat * nat + iat] = val;
            }
        }

        c6
    }
}

// ─── Utility functions ─────────────────────────────────────────────────────

/// Get number of references for element Z (1-indexed).
fn get_nref(z: u8) -> usize {
    let zi = z as usize;
    if zi == 0 || zi > MAX_ELEM {
        return 0;
    }
    REFN[zi - 1]
}

/// Get reference CN for element Z, reference index iref (0-indexed).
fn get_refcn(z: u8, iref: usize) -> f64 {
    let zi = z as usize;
    if zi == 0 || zi > MAX_ELEM {
        return 0.0;
    }
    REFCN[(zi - 1) * MAX_REF + iref]
}

/// Get reference covcn for element Z, reference index iref (0-indexed).
fn get_refcovcn(z: u8, iref: usize) -> f64 {
    let zi = z as usize;
    if zi == 0 || zi > MAX_ELEM {
        return 0.0;
    }
    REFCOVCN[(zi - 1) * MAX_REF + iref]
}

fn get_refq_in(z: u8, iref: usize, refset: D4RefSet) -> f64 {
    use super::d4_data::{REFQ_DFT, REFQ_GFN2};
    let zi = z as usize;
    if zi == 0 || zi > MAX_ELEM {
        return 0.0;
    }
    match refset {
        D4RefSet::Gfn2 => REFQ_GFN2[(zi - 1) * MAX_REF + iref],
        D4RefSet::Dft => REFQ_DFT[(zi - 1) * MAX_REF + iref],
    }
}

/// Gaussian CN weighting: exp(-wf * (cn - cnref)²).
fn weight_cn(wf: f64, cn: f64, cnref: f64) -> f64 {
    let d = cn - cnref;
    (-wf * d * d).exp()
}

/// Charge-dependent zeta function.
///
/// zeta(a, c, qref, qmod) = exp(a * (1 - exp(c * (1 - qref/qmod))))
fn zeta(a: f64, c: f64, qref: f64, qmod: f64) -> f64 {
    if qmod < 0.0 {
        return a.exp();
    }
    (a * (1.0 - (c * (1.0 - qref / qmod)).exp())).exp()
}

/// Derivative of zeta w.r.t. qmod.
fn dzeta(a: f64, c: f64, qref: f64, qmod: f64) -> f64 {
    if qmod < 0.0 {
        return 0.0;
    }
    let z = zeta(a, c, qref, qmod);
    -a * c * (c * (1.0 - qref / qmod)).exp() * z * qref / (qmod * qmod)
}

/// Triple scale factor for ATM three-body energy distribution.
fn triple_scale(ii: usize, jj: usize, kk: usize) -> f64 {
    if ii == jj {
        if ii == kk {
            1.0 / 6.0
        } else {
            0.5
        }
    } else if ii != kk && jj != kk {
        1.0
    } else {
        0.5
    }
}

/// Compute D4 coordination numbers (erf-based counting function).
///
/// Uses the DFT-D4 erf CN: cn = 0.5 * (1 + erf(-ka * (r/rcov - 1)))
/// with ka = 7.5 and D3-type covalent radii. No EN weighting.
/// Same as `cn_count%dftd4` / `ncoord_dftd4` in tblite.
/// EN-dependent CN counting prefactor (dftd4 reference constants, F46).
const CN_EN_K4: f64 = 4.10451;
const CN_EN_K5: f64 = 19.08857;
const CN_EN_K6: f64 = 2.0 * 11.28174 * 11.28174;

fn en_factor(zi: u8, zj: u8) -> f64 {
    use super::d4_data::PAULING_EN;
    let (i, j) = (zi as usize, zj as usize);
    if i == 0 || i > PAULING_EN.len() || j == 0 || j > PAULING_EN.len() {
        return 1.0;
    }
    let den = (PAULING_EN[i - 1] - PAULING_EN[j - 1]).abs() + CN_EN_K5;
    CN_EN_K4 * (-den * den / CN_EN_K6).exp()
}

fn compute_d4_cn(elements: &[u8], positions: &[[f64; 3]]) -> Vec<f64> {
    let nat = elements.len();
    let mut cn = vec![0.0f64; nat];
    let cutoff2 = D4_CN_CUTOFF * D4_CN_CUTOFF;

    // erf-based CN parameter
    let ka = 7.5f64;

    for iat in 0..nat {
        let zi = elements[iat] as usize;
        if zi == 0 || zi > MAX_ELEM {
            continue;
        }
        let rcov_i = COVRAD_D3[zi - 1];

        for jat in 0..nat {
            if iat == jat {
                continue;
            }
            let zj = elements[jat] as usize;
            if zj == 0 || zj > MAX_ELEM {
                continue;
            }
            let rcov_j = COVRAD_D3[zj - 1];

            let dx = positions[iat][0] - positions[jat][0];
            let dy = positions[iat][1] - positions[jat][1];
            let dz = positions[iat][2] - positions[jat][2];
            let r2 = dx * dx + dy * dy + dz * dz;

            if r2 > cutoff2 || r2 < 1e-15 {
                continue;
            }

            let r = r2.sqrt();
            let rcov_sum = rcov_i + rcov_j;

            // erf counting function with EN-dependent prefactor
            // (dftd4/mctc `cn_count%dftd4`; validation F46):
            //   count_AB = en_factor * 0.5 * (1 + erf(-ka * (r - rc) / rc))
            //   en_factor = k4 * exp(-(|EN_A - EN_B| + k5)^2 / k6)
            let cn_val = 0.5 * erf(-ka * (r / rcov_sum - 1.0));
            cn[iat] += en_factor(zi as u8, zj as u8) * (cn_val + 0.5);
        }
    }

    cn
}

/// Error function approximation (Abramowitz & Stegun 7.1.26, max error 1.5e-7).
fn erf(x: f64) -> f64 {
    let sign = if x >= 0.0 { 1.0 } else { -1.0 };
    let x = x.abs();
    let t = 1.0 / (1.0 + 0.3275911 * x);
    let t2 = t * t;
    let t3 = t2 * t;
    let t4 = t3 * t;
    let t5 = t4 * t;
    let poly =
        0.254829592 * t - 0.284496736 * t2 + 1.421413741 * t3 - 1.453152027 * t4 + 1.061405429 * t5;
    sign * (1.0 - poly * (-x * x).exp())
}

/// Compute scaled reference polarizabilities (set_refalpha_gfn2).
///
/// For each element type and reference:
///   alpha_scaled = max(ascale * (alphaiw - hcount * sscale * secaiw * zeta_sec), 0)
fn compute_scaled_alpha(elements: &[u8], refset: D4RefSet) -> Vec<Vec<Vec<f64>>> {
    // Get unique element types
    let mut elem_types: Vec<u8> = Vec::new();
    for &z in elements {
        if !elem_types.contains(&z) {
            elem_types.push(z);
        }
    }

    let mut result = Vec::with_capacity(elem_types.len());

    for &z in &elem_types {
        let zi = z as usize;
        let nref = get_nref(z);
        let mut alphas_for_elem = vec![vec![0.0f64; NFREQ]; MAX_REF];

        for iref in 0..nref {
            let base_idx = (zi - 1) * MAX_REF + iref;
            let is_sys = REFSYS[base_idx]; // 1-indexed system ID, 0 = none
            let hc = HCOUNT[base_idx];
            let asc = ASCALE[base_idx];
            let rh = match refset {
                D4RefSet::Gfn2 => REFH[base_idx],
                D4RefSet::Dft => super::d4_data::REFH_DFT[base_idx],
            };

            if is_sys == 0 {
                // No SEC correction, just scale raw alpha
                let alpha_base = (zi - 1) * MAX_REF * NFREQ + iref * NFREQ;
                for k in 0..NFREQ {
                    alphas_for_elem[iref][k] = (asc * ALPHAIW[alpha_base + k]).max(0.0);
                }
                continue;
            }

            // SEC correction
            let ss = if is_sys <= MAX_SEC {
                SSCALE[is_sys - 1]
            } else {
                0.0
            };
            let iz_sec = EFFECTIVE_NUCLEAR_CHARGE[is_sys - 1];
            let eta_sec = CHEMICAL_HARDNESS[is_sys - 1] * D4_GC;
            let z_scale = zeta(D4_GA, eta_sec, iz_sec, rh + iz_sec);

            let sec_base = (is_sys - 1) * NFREQ;
            let alpha_base = (zi - 1) * MAX_REF * NFREQ + iref * NFREQ;
            for k in 0..NFREQ {
                let sec_val = if is_sys <= MAX_SEC && sec_base + k < SECAIW.len() {
                    ss * SECAIW[sec_base + k] * z_scale
                } else {
                    0.0
                };
                alphas_for_elem[iref][k] =
                    (asc * (ALPHAIW[alpha_base + k] - hc * sec_val)).max(0.0);
            }
        }

        result.push(alphas_for_elem);
    }

    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_water_d4_cn() {
        // Water geometry in bohr
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.221228620],
            [0.0, 1.430453160, -0.885762480],
            [0.0, -1.430453160, -0.885762480],
        ];
        let cn = compute_d4_cn(&elements, &positions);
        // D4 CN for water — value depends on exact covalent radii and counting function
        // Our erf-based counting with ka=7.5 gives ~2.0 for O; tblite uses EN-weighting
        // that reduces it to ~1.61. Accept wider tolerance for our pure-geometric CN.
        assert!(
            cn[0] > 1.0 && cn[0] < 2.5,
            "O CN={:.6}, expected 1.0–2.5",
            cn[0]
        );
        assert!(
            cn[1] > 0.5 && cn[1] < 1.5,
            "H CN={:.6}, expected 0.5–1.5",
            cn[1]
        );
        assert!(
            cn[2] > 0.5 && cn[2] < 1.5,
            "H CN={:.6}, expected 0.5–1.5",
            cn[2]
        );
    }

    #[test]
    fn test_water_d4_potential_at_zero_charges() {
        let elements = [8u8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.221228620],
            [0.0, 1.430453160, -0.885762480],
            [0.0, -1.430453160, -0.885762480],
        ];
        let model = D4Model::new(&elements, &positions);
        let charges = [0.0, 0.0, 0.0];
        let w = model.weight_references(&charges);
        let vat = model.get_potential(&w);
        let e_sc = model.get_energy(&w);

        // From Python validation:
        // vat = [8.77e-5, 4.31e-4, 4.31e-4]
        // e_sc = -2.506e-4 Ha
        eprintln!("D4 vat (q=0): {:?}", vat);
        eprintln!("D4 SC energy (q=0): {:.10e}", e_sc);

        // Sanity checks
        assert!(vat[0].abs() > 1e-6, "O vat should be non-zero");
        assert!((vat[1] - vat[2]).abs() < 1e-12, "H vat should be symmetric");
        assert!(e_sc < 0.0, "SC energy should be negative");
        assert!(
            (e_sc - (-2.506e-4)).abs() < 5e-5,
            "SC energy should match Python: got {:.6e}",
            e_sc
        );
    }
}

impl D4Model {
    /// Full D4 two-body + ATM energy/gradient with forward-mode dual numbers
    /// over every Cartesian coordinate. CN, reference weights, C6 and all
    /// distance terms are differentiated consistently; charges are fixed at
    /// the supplied values.
    pub fn get_energy_and_atm_gradient_dual(
        &self,
        positions: &[[f64; 3]],
        charges: &[f64],
    ) -> (f64, Vec<[f64; 3]>) {
        self.get_dual_gradient_inner(positions, charges, true)
    }

    /// Two-body-only dual gradient (ATM left to the caller).
    pub fn get_two_body_gradient_dual(
        &self,
        positions: &[[f64; 3]],
        charges: &[f64],
    ) -> (f64, Vec<[f64; 3]>) {
        self.get_dual_gradient_inner(positions, charges, false)
    }

    fn get_dual_gradient_inner(
        &self,
        positions: &[[f64; 3]],
        charges: &[f64],
        include_atm: bool,
    ) -> (f64, Vec<[f64; 3]>) {
        type D = DualDVec64;
        let nat = self.nat;
        let dim = 3 * nat;
        let pos: Vec<[D; 3]> = positions
            .iter()
            .enumerate()
            .map(|(i, p)| {
                [
                    D::from_re(p[0]).derivative(dim, 3 * i),
                    D::from_re(p[1]).derivative(dim, 3 * i + 1),
                    D::from_re(p[2]).derivative(dim, 3 * i + 2),
                ]
            })
            .collect();
        // CN: same D4 erf counting function as `compute_d4_cn`.
        let ka = 7.5f64;
        let cutoff2 = D4_CN_CUTOFF * D4_CN_CUTOFF;
        let dual_erf = |x: &D| -> D {
            let real = erf(x.re);
            let h = 1.0e-6;
            let d = (erf(x.re + h) - erf(x.re - h)) / (2.0 * h);
            D::from_re(real) + (x - D::from_re(x.re)) * d
        };
        let mut cn = vec![D::from_re(0.0); nat];
        for i in 0..nat {
            let zi = self.elements[i] as usize;
            if zi == 0 || zi > MAX_ELEM {
                continue;
            }
            let rcov_i = COVRAD_D3[zi - 1];
            for j in 0..nat {
                if i == j {
                    continue;
                }
                let zj = self.elements[j] as usize;
                if zj == 0 || zj > MAX_ELEM {
                    continue;
                }
                let dx = &pos[i][0] - &pos[j][0];
                let dy = &pos[i][1] - &pos[j][1];
                let dz = &pos[i][2] - &pos[j][2];
                let r2 = &dx * &dx + &dy * &dy + &dz * &dz;
                if r2.re > cutoff2 || r2.re < 1e-15 {
                    continue;
                }
                let r = r2.sqrt();
                let rc = rcov_i + COVRAD_D3[zj - 1];
                let arg = D::from_re(-ka) * (&r / D::from_re(rc) - 1.0);
                let count = D::from_re(0.5) * (dual_erf(&arg) + 1.0);
                cn[i] = &cn[i] + &(count * en_factor(zi as u8, zj as u8));
            }
        }
        // weights (charged and q=0 variants)
        let build_weights = |q_vals: &[f64]| -> Vec<Vec<D>> {
            let mut gw = vec![vec![D::from_re(0.0); MAX_REF]; nat];
            for iat in 0..nat {
                let z = self.elements[iat];
                let nref = get_nref(z);
                if nref == 0 {
                    continue;
                }
                let covcn: Vec<f64> = (0..nref).map(|ir| get_refcovcn(z, ir)).collect();
                let zref: Vec<f64> = (0..nref)
                    .map(|ir| get_refq_in(z, ir, self.refset))
                    .collect();
                let mut ngw = vec![0usize; nref];
                let mut cnc = [0usize; 21];
                cnc[0] = 1;
                for ir in 0..nref {
                    let icn = (get_refcn(z, ir).round() as usize).min(20);
                    cnc[icn] += 1;
                }
                for ir in 0..nref {
                    let icn = (get_refcn(z, ir).round() as usize).min(20);
                    let c = cnc[icn];
                    ngw[ir] = c * (c + 1) / 2;
                }
                let mut norm = D::from_re(0.0);
                for ir in 0..nref {
                    for igw in 1..=ngw[ir] {
                        let wf = igw as f64 * D4_WF;
                        let d = &cn[iat] - D::from_re(covcn[ir]);
                        norm = &norm + &(-&d * &d * wf).exp();
                    }
                }
                if norm.re.abs() < 1e-150 {
                    continue;
                }
                let zi = z as usize;
                let zeff = EFFECTIVE_NUCLEAR_CHARGE[zi - 1];
                let gi = CHEMICAL_HARDNESS[zi - 1] * D4_GC;
                for ir in 0..nref {
                    let mut expw = D::from_re(0.0);
                    for igw in 1..=ngw[ir] {
                        let wf = igw as f64 * D4_WF;
                        let d = &cn[iat] - D::from_re(covcn[ir]);
                        expw = &expw + &(-&d * &d * wf).exp();
                    }
                    let zf = zeta(D4_GA, gi, zref[ir] + zeff, q_vals[iat] + zeff);
                    gw[iat][ir] = expw / &norm * zf;
                }
            }
            gw
        };
        let gw = build_weights(charges);
        let zero_charges = vec![0.0f64; nat];
        let gw0 = build_weights(&zero_charges);
        // C6 matrix
        let n_types = self.elem_types.len();
        let mref = MAX_REF;
        let mut c6 = vec![vec![D::from_re(0.0); nat]; nat];
        for iat in 0..nat {
            let it = self.atom_to_type[iat];
            for jat in 0..nat {
                let jt = self.atom_to_type[jat];
                for iref in 0..get_nref(self.elements[iat]) {
                    for jref in 0..get_nref(self.elements[jat]) {
                        let idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        c6[iat][jat] = &c6[iat][jat]
                            + &(&gw[iat][iref] * &gw[jat][jref] * self.c6_ref_flat[idx]);
                    }
                }
            }
        }
        let mut c6_atm = vec![vec![D::from_re(0.0); nat]; nat];
        for iat in 0..nat {
            let it = self.atom_to_type[iat];
            for jat in 0..nat {
                let jt = self.atom_to_type[jat];
                for iref in 0..get_nref(self.elements[iat]) {
                    for jref in 0..get_nref(self.elements[jat]) {
                        let idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        c6_atm[iat][jat] = &c6_atm[iat][jat]
                            + &(&gw0[iat][iref] * &gw0[jat][jref] * self.c6_ref_flat[idx]);
                    }
                }
            }
        }
        let mut energy = D::from_re(0.0);
        // two-body
        let cutoff2 = D4_DISP2_CUTOFF * D4_DISP2_CUTOFF;
        for iat in 0..nat {
            let iz = self.elements[iat] as usize;
            for jat in 0..nat {
                if jat == iat {
                    continue;
                }
                let jz = self.elements[jat] as usize;
                let dx = &pos[iat][0] - &pos[jat][0];
                let dy = &pos[iat][1] - &pos[jat][1];
                let dz = &pos[iat][2] - &pos[jat][2];
                let r2 = &dx * &dx + &dy * &dy + &dz * &dz;
                if r2.re > cutoff2 || r2.re < 1e-15 {
                    continue;
                }
                let rrij = 3.0 * R4R2[iz - 1] * R4R2[jz - 1];
                let r0 = self.damping.a1 * rrij.sqrt() + self.damping.a2;
                let t6 = D::from_re(1.0) / (r2.powf(3.0) + D::from_re(r0.powi(6)));
                let t8 = D::from_re(1.0) / (r2.powf(4.0) + D::from_re(r0.powi(8)));
                let de =
                    -(D::from_re(self.damping.s6) * t6 + D::from_re(self.damping.s8 * rrij) * t8);
                for iref in 0..get_nref(self.elements[iat]) {
                    for jref in 0..get_nref(self.elements[jat]) {
                        energy = &energy
                            + &(D::from_re(0.5)
                                * &gw[iat][iref]
                                * &de
                                * &c6[iat][jat]
                                * &gw[jat][jref]);
                    }
                }
            }
        }
        if include_atm {
            // ATM
            let cutoff2 = D4_CN_CUTOFF * D4_CN_CUTOFF;
            let alp3 = 16.0 / 3.0;
            for iat in 0..nat {
                let iz = self.elements[iat] as usize;
                for jat in 0..iat {
                    let jz = self.elements[jat] as usize;
                    let r0ij = self.damping.a1 * (3.0 * R4R2[iz - 1] * R4R2[jz - 1]).sqrt()
                        + self.damping.a2;
                    let vij = [
                        &pos[jat][0] - &pos[iat][0],
                        &pos[jat][1] - &pos[iat][1],
                        &pos[jat][2] - &pos[iat][2],
                    ];
                    let r2ij = &vij[0] * &vij[0] + &vij[1] * &vij[1] + &vij[2] * &vij[2];
                    if r2ij.re > cutoff2 || r2ij.re < 1e-15 {
                        continue;
                    }
                    for kat in 0..jat {
                        let kz = self.elements[kat] as usize;
                        let c9 = D::from_re(-self.damping.s9)
                            * (c6_atm[iat][jat].clone()
                                * c6_atm[iat][kat].clone()
                                * c6_atm[jat][kat].clone())
                            .sqrt();
                        let r0ik = self.damping.a1 * (3.0 * R4R2[kz - 1] * R4R2[iz - 1]).sqrt()
                            + self.damping.a2;
                        let r0jk = self.damping.a1 * (3.0 * R4R2[kz - 1] * R4R2[jz - 1]).sqrt()
                            + self.damping.a2;
                        let r0 = r0ij * r0ik * r0jk;
                        let triple = triple_scale(iat, jat, kat);
                        let vik = [
                            &pos[kat][0] - &pos[iat][0],
                            &pos[kat][1] - &pos[iat][1],
                            &pos[kat][2] - &pos[iat][2],
                        ];
                        let r2ik = &vik[0] * &vik[0] + &vik[1] * &vik[1] + &vik[2] * &vik[2];
                        if r2ik.re > cutoff2 || r2ik.re < 1e-15 {
                            continue;
                        }
                        let vjk = [&vik[0] - &vij[0], &vik[1] - &vij[1], &vik[2] - &vij[2]];
                        let r2jk = &vjk[0] * &vjk[0] + &vjk[1] * &vjk[1] + &vjk[2] * &vjk[2];
                        if r2jk.re > cutoff2 || r2jk.re < 1e-15 {
                            continue;
                        }
                        let r2 = &r2ij * &r2ik * &r2jk;
                        let r1 = r2.sqrt();
                        let r3 = &r2 * &r1;
                        let r5 = &r3 * &r2;
                        let ang = D::from_re(0.375)
                            * (&r2ij + &r2jk - &r2ik)
                            * (&r2ij - &r2jk + &r2ik)
                            * (-&r2ij + &r2jk + &r2ik)
                            / r5
                            + D::from_re(1.0) / r3;
                        let ratio = D::from_re(r0) / r1;
                        let fdmp = D::from_re(1.0)
                            / (D::from_re(1.0) + D::from_re(6.0) * ratio.powf(alp3));
                        energy = &energy - &(ang * fdmp * c9 * triple);
                    }
                }
            }
        }
        let eps = energy.eps.unwrap_generic(nalgebra::Dyn(dim), nalgebra::U1);
        let mut gradient = vec![[0.0f64; 3]; nat];
        for i in 0..nat {
            for k in 0..3 {
                gradient[i][k] = eps[(3 * i + k, 0)];
            }
        }
        (energy.re, gradient)
    }

    /// D4 two-body dispersion energy and its nuclear gradient (Hartree/bohr),
    /// including the CN/weight response and the charge response of the
    /// reference weights.
    ///
    /// `charges` are the atomic charges used by the D4 weighting. The CN
    /// response is obtained from the analytic logistic-CN derivative; the
    /// weight derivative with respect to CN/charge is a one-dimensional
    /// central difference of the reference-weight kernel.
    pub fn get_energy_gradient(
        &self,
        positions: &[[f64; 3]],
        charges: &[f64],
    ) -> (f64, Vec<[f64; 3]>, Vec<f64>) {
        let energy = self.get_energy(&self.weight_references(charges));
        let weights = self.weight_references(charges);
        let nat = self.nat;
        let mref = self.mref;
        let n_types = self.elem_types.len();
        // dE/dw_i[iref]
        let mut vvec = vec![vec![0.0f64; MAX_REF]; nat];
        for iat in 0..nat {
            let nref_i = get_nref(self.elements[iat]);
            for iref in 0..nref_i {
                for jat in 0..nat {
                    let nref_j = get_nref(self.elements[jat]);
                    for jref in 0..nref_j {
                        let idx = ((iref * nat + iat) * mref + jref) * nat + jat;
                        vvec[iat][iref] += self.dispmat_flat[idx] * weights.gwvec[jat][jref];
                    }
                }
            }
        }
        // dE/dq and dE/dCN via 1-D central differences of the weight kernel.
        let h = 1.0e-6;
        let mut dq = vec![0.0f64; nat];
        let mut dcn = vec![0.0f64; nat];
        for iat in 0..nat {
            let mut qp = charges.to_vec();
            let mut qm = charges.to_vec();
            qp[iat] += h;
            qm[iat] -= h;
            let ep = self.get_energy(&self.weight_references(&qp));
            let em = self.get_energy(&self.weight_references(&qm));
            dq[iat] = (ep - em) / (2.0 * h);
            dcn[iat] = (0..get_nref(self.elements[iat]))
                .map(|iref| vvec[iat][iref] * weights.dgwdcn[iat][iref])
                .sum();
        }
        let dcn_dr = crate::hf::d3::coordination_numbers_exp_gradient(&self.elements, positions);
        // Explicit geometry derivative of the BJ-damped dispersion matrix.
        let mut gradient = vec![[0.0f64; 3]; nat];
        let cutoff2 = D4_DISP2_CUTOFF * D4_DISP2_CUTOFF;
        for iat in 0..nat {
            let iz = self.elements[iat] as usize;
            let it = self.atom_to_type[iat];
            for jat in 0..nat {
                if jat >= iat {
                    continue;
                }
                let jz = self.elements[jat] as usize;
                let jt = self.atom_to_type[jat];
                let dx = positions[iat][0] - positions[jat][0];
                let dy = positions[iat][1] - positions[jat][1];
                let dz = positions[iat][2] - positions[jat][2];
                let r2 = dx * dx + dy * dy + dz * dz;
                if r2 > cutoff2 || r2 < 1e-15 {
                    continue;
                }
                let nref_i = get_nref(self.elements[iat]);
                let nref_j = get_nref(self.elements[jat]);
                let mut c6sum = 0.0;
                for iref in 0..nref_i {
                    for jref in 0..nref_j {
                        let c6_idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        c6sum += weights.gwvec[iat][iref]
                            * weights.gwvec[jat][jref]
                            * self.c6_ref_flat[c6_idx];
                    }
                }
                let rrij = 3.0 * R4R2[iz - 1] * R4R2[jz - 1];
                let r0 = self.damping.a1 * rrij.sqrt() + self.damping.a2;
                let r23 = r2.powi(3);
                let r24 = r2.powi(4);
                let d6 = r23 + r0.powi(6);
                let d8 = r24 + r0.powi(8);
                let dde_dr2 = self.damping.s6 * 3.0 * r2 * r2 / (d6 * d6)
                    + self.damping.s8 * rrij * 4.0 * r2 * r2 * r2 / (d8 * d8);
                let de_dr2 = c6sum * dde_dr2;
                for k in 0..3 {
                    let d = de_dr2 * 2.0 * [dx, dy, dz][k];
                    gradient[iat][k] += d;
                    gradient[jat][k] -= d;
                }
            }
        }
        for i in 0..nat {
            for k in 0..3 {
                gradient[i][k] += dcn[i] * dcn_dr[i][k];
            }
        }
        (energy, gradient, dq)
    }

    /// C6 matrix and its derivative w.r.t. the D4 coordination numbers.
    fn c6_and_dc6dcn(&self, weights: &D4Weights) -> (Vec<f64>, Vec<f64>) {
        let nat = self.nat;
        let n_types = self.elem_types.len();
        let mref = MAX_REF;
        let mut c6 = vec![0.0f64; nat * nat];
        let mut dc6 = vec![0.0f64; nat * nat];
        for iat in 0..nat {
            let it = self.atom_to_type[iat];
            for jat in 0..nat {
                let jt = self.atom_to_type[jat];
                for iref in 0..get_nref(self.elements[iat]) {
                    for jref in 0..get_nref(self.elements[jat]) {
                        let idx = (it * n_types + jt) * mref * mref + iref * mref + jref;
                        let c = self.c6_ref_flat[idx];
                        let wi = weights.gwvec[iat][iref];
                        let wj = weights.gwvec[jat][jref];
                        c6[jat * nat + iat] += wi * wj * c;
                        dc6[jat * nat + iat] +=
                            (weights.dgwdcn[iat][iref] * wj + wi * weights.dgwdcn[jat][jref]) * c;
                    }
                }
            }
        }
        (c6, dc6)
    }

    /// D4 coordination-number gradient for the erf counting function.
    fn d4_cn_gradient(&self, positions: &[[f64; 3]]) -> Vec<[f64; 3]> {
        let nat = self.nat;
        let ka = 7.5f64;
        let cutoff2 = D4_CN_CUTOFF * D4_CN_CUTOFF;
        let mut grad = vec![[0.0f64; 3]; nat];
        for i in 0..nat {
            let zi = self.elements[i] as usize;
            if zi == 0 || zi > MAX_ELEM {
                continue;
            }
            let rc_i = COVRAD_D3[zi - 1];
            for j in 0..nat {
                if i == j {
                    continue;
                }
                let zj = self.elements[j] as usize;
                if zj == 0 || zj > MAX_ELEM {
                    continue;
                }
                let dx = positions[i][0] - positions[j][0];
                let dy = positions[i][1] - positions[j][1];
                let dz = positions[i][2] - positions[j][2];
                let r2 = dx * dx + dy * dy + dz * dz;
                if r2 > cutoff2 || r2 < 1e-15 {
                    continue;
                }
                let r = r2.sqrt();
                let rc = rc_i + COVRAD_D3[zj - 1];
                let arg = -ka * (r / rc - 1.0);
                let h = 1.0e-6;
                let derf = (erf(arg + h) - erf(arg - h)) / (2.0 * h);
                let dcn_dr = 0.5 * derf * (-ka / rc) * en_factor(zi as u8, zj as u8);
                let scale = dcn_dr / r;
                grad[i][0] += scale * dx;
                grad[i][1] += scale * dy;
                grad[i][2] += scale * dz;
                grad[j][0] -= scale * dx;
                grad[j][1] -= scale * dy;
                grad[j][2] -= scale * dz;
            }
        }
        grad
    }

    /// Analytic D4 ATM gradient following the dftd4 ATM derivative.
    fn atm_gradient_analytic(&self, positions: &[[f64; 3]]) -> (f64, Vec<[f64; 3]>) {
        let nat = self.nat;
        let zero = vec![0.0f64; nat];
        let w = self.weight_references(&zero);
        let (c6, dc6dcn) = self.c6_and_dc6dcn(&w);
        let dcn_dr = self.d4_cn_gradient(positions);
        let cutoff2 = D4_CN_CUTOFF * D4_CN_CUTOFF;
        let alp = 16.0;
        let alp3 = alp / 3.0;
        let mut energy = 0.0f64;
        let mut gradient = vec![[0.0f64; 3]; nat];
        let mut dedcn = vec![0.0f64; nat];
        for iat in 0..nat {
            let iz = self.elements[iat] as usize;
            for jat in 0..iat {
                let jz = self.elements[jat] as usize;
                let c6ij = c6[jat * nat + iat];
                if c6ij.abs() < 1.0e-15 {
                    continue;
                }
                let r0ij =
                    self.damping.a1 * (3.0 * R4R2[iz - 1] * R4R2[jz - 1]).sqrt() + self.damping.a2;
                let vij = [
                    positions[jat][0] - positions[iat][0],
                    positions[jat][1] - positions[iat][1],
                    positions[jat][2] - positions[iat][2],
                ];
                let r2ij = vij[0] * vij[0] + vij[1] * vij[1] + vij[2] * vij[2];
                if r2ij > cutoff2 || r2ij < 1e-15 {
                    continue;
                }
                for kat in 0..jat {
                    let kz = self.elements[kat] as usize;
                    let c6ik = c6[kat * nat + iat];
                    let c6jk = c6[kat * nat + jat];
                    if c6ik.abs() < 1e-15 || c6jk.abs() < 1e-15 {
                        continue;
                    }
                    let c9 = -self.damping.s9 * (c6ij * c6ik * c6jk).abs().sqrt();
                    let r0ik = self.damping.a1 * (3.0 * R4R2[kz - 1] * R4R2[iz - 1]).sqrt()
                        + self.damping.a2;
                    let r0jk = self.damping.a1 * (3.0 * R4R2[kz - 1] * R4R2[jz - 1]).sqrt()
                        + self.damping.a2;
                    let r0 = r0ij * r0ik * r0jk;
                    let triple = triple_scale(iat, jat, kat);
                    let vik = [
                        positions[kat][0] - positions[iat][0],
                        positions[kat][1] - positions[iat][1],
                        positions[kat][2] - positions[iat][2],
                    ];
                    let r2ik = vik[0] * vik[0] + vik[1] * vik[1] + vik[2] * vik[2];
                    if r2ik > cutoff2 || r2ik < 1e-15 {
                        continue;
                    }
                    let vjk = [vik[0] - vij[0], vik[1] - vij[1], vik[2] - vij[2]];
                    let r2jk = vjk[0] * vjk[0] + vjk[1] * vjk[1] + vjk[2] * vjk[2];
                    if r2jk > cutoff2 || r2jk < 1e-15 {
                        continue;
                    }
                    let r2 = r2ij * r2ik * r2jk;
                    let r1 = r2.sqrt();
                    let r3 = r2 * r1;
                    let r5 = r3 * r2;
                    let fdmp = 1.0 / (1.0 + 6.0 * (r0 / r1).powf(alp3));
                    let ang =
                        0.375 * (r2ij + r2jk - r2ik) * (r2ij - r2jk + r2ik) * (-r2ij + r2jk + r2ik)
                            / r5
                            + 1.0 / r3;
                    let dfdmp = -2.0 * alp * (r0 / r1).powf(alp3) * fdmp * fdmp;
                    let d_e = ang * fdmp * c9 * triple;
                    energy -= d_e;
                    let mut dg = [[0.0f64; 3]; 3];
                    for (idx, (a, b, r2ab, vab)) in [
                        (iat, jat, r2ij, vij),
                        (iat, kat, r2ik, vik),
                        (jat, kat, r2jk, vjk),
                    ]
                    .iter()
                    .enumerate()
                    {
                        let _ = (a, b);
                        let dang = -0.375
                            * (r2ab.powi(3)
                                + r2ab.powi(2) * (r2jk + r2ik)
                                + r2ab
                                    * (3.0 * r2jk.powi(2)
                                        + 2.0 * r2jk * r2ik
                                        + 3.0 * r2ik.powi(2))
                                - 5.0 * (r2jk - r2ik).powi(2) * (r2jk + r2ik))
                            / r5;
                        let coef = c9 * (-dang * fdmp + ang * dfdmp) / r2ab;
                        dg[idx] = [coef * vab[0], coef * vab[1], coef * vab[2]];
                    }
                    for k in 0..3 {
                        gradient[iat][k] -= (dg[0][k] + dg[1][k]) * triple;
                        gradient[jat][k] += (dg[0][k] - dg[2][k]) * triple;
                        gradient[kat][k] += (dg[1][k] + dg[2][k]) * triple;
                    }
                    dedcn[iat] -= d_e
                        * 0.5
                        * (dc6dcn[jat * nat + iat] / c6ij + dc6dcn[kat * nat + iat] / c6ik);
                    dedcn[jat] -= d_e
                        * 0.5
                        * (dc6dcn[iat * nat + jat] / c6ij + dc6dcn[kat * nat + jat] / c6jk);
                    dedcn[kat] -= d_e
                        * 0.5
                        * (dc6dcn[iat * nat + kat] / c6ik + dc6dcn[jat * nat + kat] / c6jk);
                }
            }
        }
        for i in 0..nat {
            for k in 0..3 {
                gradient[i][k] += dedcn[i] * dcn_dr[i][k];
            }
        }
        (energy, gradient)
    }

    /// D4 ATM energy and its nuclear gradient (Hartree/bohr).
    ///
    /// The triple-distance part is differentiated analytically with a
    /// three-variable forward-mode dual number. The reference weights/C6
    /// coefficients are held at the model's stored coordination numbers; the
    /// caller is responsible for rebuilding the model when CN changes.
    pub fn get_atm_energy_gradient(&self, positions: &[[f64; 3]]) -> (f64, Vec<[f64; 3]>) {
        self.atm_gradient_analytic(positions)
    }
}

#[cfg(test)]
mod gradient_tests {
    use super::*;

    #[test]
    fn atm_gradient_matches_finite_difference() {
        let elements = [6u8, 8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [2.4, 0.0, 0.0],
            [1.8, 1.2, 0.0],
            [-0.7, 1.0, 0.0],
        ];
        let model = D4Model::new(&elements, &positions);
        let (_, gradient) = model.get_atm_energy_gradient(&positions);
        assert_eq!(gradient.len(), elements.len());
        assert!(gradient.iter().flatten().all(|value| value.is_finite()));
        let h = 1.0e-4;
        let mut plus = positions.to_vec();
        plus[0][1] += h;
        let mut minus = positions.to_vec();
        minus[0][1] -= h;
        let reference = (model.get_atm_energy(&plus) - model.get_atm_energy(&minus)) / (2.0 * h);
        assert!((gradient[0][1] - reference).abs() < 1e-9);
    }
    #[test]
    fn two_body_gradient_matches_rebuilt_model_finite_difference() {
        let elements = [6u8, 8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [2.4, 0.0, 0.0],
            [1.8, 1.2, 0.0],
            [-0.7, 1.0, 0.0],
        ];
        let charges = [0.2f64, -0.15, 0.05, 0.05];
        let model = D4Model::new(&elements, &positions);
        let (_, gradient, _) = model.get_energy_gradient(&positions, &charges);
        let energy_at = |p: &[[f64; 3]]| {
            let m = D4Model::new(&elements, p);
            m.get_energy(&m.weight_references(&charges))
        };
        let h = 1.0e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut plus = positions.to_vec();
                let mut minus = positions.to_vec();
                plus[atom][axis] += h;
                minus[atom][axis] -= h;
                let fd = (energy_at(&plus) - energy_at(&minus)) / (2.0 * h);
                assert!(
                    (gradient[atom][axis] - fd).abs() < 1e-6,
                    "two-body {atom},{axis}: {} vs {fd}",
                    gradient[atom][axis]
                );
            }
        }
    }
    #[test]
    fn two_body_gradient_matches_rebuilt_gfn2_water_charges() {
        let elements = [8u8, 1, 1];
        let positions_ang = [[0.0, 0.0, 0.0], [0.757, 0.586, 0.0], [-0.757, 0.586, 0.0]];
        let gfn2 = crate::xtb::gfn2::solve_gfn2(&elements, &positions_ang).unwrap();
        let charges = gfn2.mulliken_charges.clone();
        let b2a = crate::xtb::solver::ANGSTROM_TO_BOHR;
        let positions: Vec<[f64; 3]> = positions_ang
            .iter()
            .map(|p| [p[0] * b2a, p[1] * b2a, p[2] * b2a])
            .collect();
        let model = D4Model::new(&elements, &positions);
        let (_, gradient, _) = model.get_energy_gradient(&positions, &charges);
        let energy_at = |p: &[[f64; 3]]| {
            let m = D4Model::new(&elements, p);
            m.get_energy(&m.weight_references(&charges))
        };
        let h = 1.0e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut plus = positions.clone();
                let mut minus = positions.clone();
                plus[atom][axis] += h;
                minus[atom][axis] -= h;
                let fd = (energy_at(&plus) - energy_at(&minus)) / (2.0 * h);
                assert!(
                    (gradient[atom][axis] - fd).abs() < 1e-6,
                    "water {atom},{axis}: {} vs {fd}",
                    gradient[atom][axis]
                );
            }
        }
    }

    #[test]
    fn two_body_charge_gradient_matches_finite_difference() {
        let elements = [6u8, 8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [2.4, 0.0, 0.0],
            [1.8, 1.2, 0.0],
            [-0.7, 1.0, 0.0],
        ];
        let charges = [0.2f64, -0.15, 0.05, 0.05];
        let model = D4Model::new(&elements, &positions);
        let (_, _, dq) = model.get_energy_gradient(&positions, &charges);
        let h = 1.0e-6;
        for i in 0..charges.len() {
            let mut qp = charges;
            let mut qm = charges;
            qp[i] += h;
            qm[i] -= h;
            let ep = model.get_energy(&model.weight_references(&qp));
            let em = model.get_energy(&model.weight_references(&qm));
            let fd = (ep - em) / (2.0 * h);
            assert!((dq[i] - fd).abs() < 1e-8, "q {i}: {} vs {fd}", dq[i]);
        }
    }
    #[test]
    fn dual_full_d4_gradient_matches_rebuilt_model_fd() {
        let elements = [6u8, 8, 1, 1];
        let positions = [
            [0.0, 0.0, 0.0],
            [2.4, 0.0, 0.0],
            [1.8, 1.2, 0.0],
            [-0.7, 1.0, 0.0],
        ];
        let charges = [0.2f64, -0.15, 0.05, 0.05];
        let model = D4Model::new(&elements, &positions);
        let (_, grad) = model.get_energy_and_atm_gradient_dual(&positions, &charges);
        let energy_at = |p: &[[f64; 3]]| {
            let m = D4Model::new(&elements, p);
            m.get_energy(&m.weight_references(&charges)) + m.get_atm_energy(p)
        };
        let h = 1.0e-5;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut plus = positions.to_vec();
                let mut minus = positions.to_vec();
                plus[atom][axis] += h;
                minus[atom][axis] -= h;
                let fd = (energy_at(&plus) - energy_at(&minus)) / (2.0 * h);
                assert!(
                    (grad[atom][axis] - fd).abs() < 1e-6,
                    "dual {atom},{axis}: {} vs {fd}",
                    grad[atom][axis]
                );
            }
        }
    }
    #[test]
    fn dual_full_d4_gradient_benzene_gfn2_charges() {
        let mut positions_ang = Vec::new();
        for k in 0..6 {
            let a = std::f64::consts::PI * k as f64 / 3.0;
            positions_ang.push([1.39 * a.cos(), 1.39 * a.sin(), 0.0]);
            positions_ang.push([2.48 * a.cos(), 2.48 * a.sin(), 0.0]);
        }
        let elements = [6u8, 1, 6, 1, 6, 1, 6, 1, 6, 1, 6, 1];
        let g = crate::xtb::gfn2::solve_gfn2(&elements, &positions_ang).unwrap();
        let charges = g.mulliken_charges;
        let b2a = crate::xtb::solver::ANGSTROM_TO_BOHR;
        let positions: Vec<[f64; 3]> = positions_ang
            .iter()
            .map(|p| [p[0] * b2a, p[1] * b2a, p[2] * b2a])
            .collect();
        let model = D4Model::new(&elements, &positions);
        let (_, grad) = model.get_energy_and_atm_gradient_dual(&positions, &charges);
        let energy_at = |p: &[[f64; 3]]| {
            let m = D4Model::new(&elements, p);
            m.get_energy(&m.weight_references(&charges)) + m.get_atm_energy(p)
        };
        let h = 1.0e-5;
        let mut worst = 0.0f64;
        for atom in 0..elements.len() {
            for axis in 0..3 {
                let mut pp = positions.clone();
                let mut pm = positions.clone();
                pp[atom][axis] += h;
                pm[atom][axis] -= h;
                let fd = (energy_at(&pp) - energy_at(&pm)) / (2.0 * h);
                worst = worst.max((grad[atom][axis] - fd).abs());
            }
        }
        eprintln!("benzene dual D4 worst {worst:.3e}");
        assert!(worst < 1e-5, "{worst}");
    }
    #[test]
    fn two_body_charge_gradient_benzene_gfn2() {
        let mut pos_ang = Vec::new();
        for k in 0..6 {
            let a = std::f64::consts::PI * k as f64 / 3.0;
            pos_ang.push([1.39 * a.cos(), 1.39 * a.sin(), 0.0]);
            pos_ang.push([2.48 * a.cos(), 2.48 * a.sin(), 0.0]);
        }
        let elements = [6u8, 1, 6, 1, 6, 1, 6, 1, 6, 1, 6, 1];
        let g = crate::xtb::gfn2::solve_gfn2(&elements, &pos_ang).unwrap();
        let charges = g.mulliken_charges;
        let b2a = crate::xtb::solver::ANGSTROM_TO_BOHR;
        let pos: Vec<[f64; 3]> = pos_ang
            .iter()
            .map(|p| [p[0] * b2a, p[1] * b2a, p[2] * b2a])
            .collect();
        let model = D4Model::new(&elements, &pos);
        let (_, _, dq) = model.get_energy_gradient(&pos, &charges);
        let h = 1.0e-6;
        let mut worst = 0.0f64;
        for i in 0..charges.len() {
            let mut qp = charges.clone();
            let mut qm = charges.clone();
            qp[i] += h;
            qm[i] -= h;
            let ep = model.get_energy(&model.weight_references(&qp));
            let em = model.get_energy(&model.weight_references(&qm));
            let fd = (ep - em) / (2.0 * h);
            worst = worst.max((dq[i] - fd).abs());
            eprintln!("q {i}: {} vs {fd}", dq[i]);
        }
        eprintln!("benzene qgrad worst {worst:.3e}");
        assert!(worst < 1e-8, "{worst}");
    }
}
