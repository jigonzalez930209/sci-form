//! Short-range basis (SRB) correction for basis set incompleteness.
//!
//! Attractive pair potential of HF-3c that compensates the too long bonds of
//! a minimal basis:
//! $$E_{SRB} = -s \sum_{A>B} (Z_A Z_B)^{3/2}
//!   \exp\left(-\gamma (R^{0,D3}_{AB})^{3/4} R_{AB}\right)$$
//!
//! with `s = 0.03`, `γ = 0.7`, distances in Bohr and the D3 pair cutoff radii
//! `R0`. This is the expression used by the reference `gcp`/`s-dftd3` codes.
//!
//! Reference: Sure, R.; Grimme, S. J. Comput. Chem. 34 (2013): 1672.

use super::d3::d3_vdwrad;

const S_SRB: f64 = 0.03;
const GAMMA_SRB: f64 = 0.7;

/// Compute SRB correction energy (Hartree, never positive).
pub fn compute_srb(elements: &[u8], positions_bohr: &[[f64; 3]]) -> f64 {
    let n = elements.len();
    let mut e_srb = 0.0;
    for a in 0..n {
        for b in (a + 1)..n {
            let Some(r0) = d3_vdwrad(elements[a], elements[b]) else {
                continue;
            };
            let r = distance(positions_bohr, a, b);
            let zz = elements[a] as f64 * elements[b] as f64;
            e_srb -= S_SRB * zz.powf(1.5) * (-GAMMA_SRB * r0.powf(0.75) * r).exp();
        }
    }
    e_srb
}

fn distance(positions: &[[f64; 3]], a: usize, b: usize) -> f64 {
    let dx = positions[a][0] - positions[b][0];
    let dy = positions[a][1] - positions[b][1];
    let dz = positions[a][2] - positions[b][2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[cfg(test)]
mod tests {
    use super::super::basis::ANG_TO_BOHR;
    use super::*;

    #[test]
    fn srb_is_a_monotonic_attraction() {
        let energy = |r: f64| compute_srb(&[6, 6], &[[0.0; 3], [0.0, 0.0, r * ANG_TO_BOHR]]);
        assert!(energy(1.54) < 0.0);
        // Too long bonds must be pulled in: no spurious minimum near R_cov.
        for pair in [1.2, 1.4, 1.54, 1.7, 2.0, 3.0].windows(2) {
            assert!(energy(pair[0]) < energy(pair[1]));
        }
        assert!(energy(5.0).abs() < 1e-6);
    }
}
