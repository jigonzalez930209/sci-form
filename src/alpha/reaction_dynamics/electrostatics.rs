//! Electrostatic steering for reaction approach direction.
//!
//! Uses the partial charges of the two fragments to compute a Coulombic
//! interaction and determine the electrostatic approach direction.

/// Result of electrostatic approach analysis.
pub struct ElectrostaticApproachInfo {
    /// Unit vector for the optimal electrostatic approach direction.
    pub direction: [f64; 3],
    /// Electrostatic interaction energy at the approach configuration (kcal/mol).
    pub interaction_energy: f64,
    /// Index of the most negative atom on fragment A (nucleophilic site).
    pub nucleophilic_atom: usize,
    /// Index of the most positive atom on fragment B (electrophilic site).
    pub electrophilic_atom: usize,
}

/// Compute optimal approach direction based on electrostatic complementarity.
///
/// Finds the most nucleophilic atom on fragment A (most negative charge)
/// and the most electrophilic atom on fragment B (most positive charge),
/// then returns the direction from A→B that maximises favourable interaction.
///
/// The charges are EEQ charges at the given geometry for neutral fragments.
/// Use [`compute_electrostatic_approach_with_charges`] for ions, or when
/// charges from another method are at hand.
///
/// Returns `None` for an empty or inconsistent fragment and for elements EEQ
/// does not cover.
pub fn compute_electrostatic_approach(
    elements_a: &[u8],
    coords_a: &[f64],
    elements_b: &[u8],
    coords_b: &[f64],
) -> Option<ElectrostaticApproachInfo> {
    let charges = |elements: &[u8], coords: &[f64]| {
        crate::validation::validate_flat_geometry(elements, coords).ok()?;
        let positions = coords.as_chunks::<3>().0;
        let config = crate::charges_eeq::EeqConfig::default();
        crate::charges_eeq::compute_eeq_charges_checked(elements, positions, &config)
            .ok()
            .map(|result| result.charges)
    };
    compute_electrostatic_approach_with_charges(
        &charges(elements_a, coords_a)?,
        coords_a,
        &charges(elements_b, coords_b)?,
        coords_b,
    )
}

/// [`compute_electrostatic_approach`] with caller-supplied partial charges
/// (in **e**, one per atom).
///
/// Returns `None` when a fragment is empty or its coordinates do not hold
/// three values per charge.
pub fn compute_electrostatic_approach_with_charges(
    charges_a: &[f64],
    coords_a: &[f64],
    charges_b: &[f64],
    coords_b: &[f64],
) -> Option<ElectrostaticApproachInfo> {
    let n_a = charges_a.len();
    let n_b = charges_b.len();
    if coords_a.len() != n_a * 3 || coords_b.len() != n_b * 3 {
        return None;
    }

    // Find most negative atom on A (nucleophilic site)
    let (nuc_idx, _nuc_charge) = charges_a
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal))?;

    // Find most positive atom on B (electrophilic site)
    let (elec_idx, _elec_charge) = charges_b
        .iter()
        .enumerate()
        .max_by(|(_, a), (_, b)| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal))?;

    // If fragments aren't close, use COM→COM direction with charge-biased weighting
    let com_a = charge_weighted_centroid(coords_a, charges_a, true);
    let com_b = charge_weighted_centroid(coords_b, charges_b, false);

    let dx = com_b[0] - com_a[0];
    let dy = com_b[1] - com_a[1];
    let dz = com_b[2] - com_a[2];
    let len = (dx * dx + dy * dy + dz * dz).sqrt();

    let direction = if len > 1e-10 {
        [dx / len, dy / len, dz / len]
    } else {
        [1.0, 0.0, 0.0]
    };

    // Estimate interaction energy (Coulombic sum between fragments)
    let mut e_int = 0.0f64;
    let kcal_au = 332.0637; // conversion eÅ → kcal/mol
    for i in 0..n_a {
        let qi = charges_a[i];
        for j in 0..n_b {
            let qj = charges_b[j];
            let dxx = coords_a[i * 3] - coords_b[j * 3];
            let dyy = coords_a[i * 3 + 1] - coords_b[j * 3 + 1];
            let dzz = coords_a[i * 3 + 2] - coords_b[j * 3 + 2];
            let r = (dxx * dxx + dyy * dyy + dzz * dzz).sqrt().max(0.5);
            e_int += kcal_au * qi * qj / r;
        }
    }

    Some(ElectrostaticApproachInfo {
        direction,
        interaction_energy: e_int,
        nucleophilic_atom: nuc_idx,
        electrophilic_atom: elec_idx,
    })
}

/// Charge-weighted centroid of a fragment.
///
/// If `negative_bias` is true, emphasises negative charges (nucleophilic centers).
/// If false, emphasises positive charges (electrophilic centers).
fn charge_weighted_centroid(coords: &[f64], charges: &[f64], negative_bias: bool) -> [f64; 3] {
    let n = charges.len();
    let mut c = [0.0; 3];
    let mut w_total = 0.0f64;

    for i in 0..n {
        let q = charges[i];
        // Weight: for nucleophile, larger weight for more negative charges
        // For electrophile, larger weight for more positive charges
        let w = if negative_bias {
            (-q + 1.0).max(0.01)
        } else {
            (q + 1.0).max(0.01)
        };
        c[0] += w * coords[i * 3];
        c[1] += w * coords[i * 3 + 1];
        c[2] += w * coords[i * 3 + 2];
        w_total += w;
    }

    if w_total > 1e-14 {
        c[0] /= w_total;
        c[1] /= w_total;
        c[2] /= w_total;
    }

    c
}
