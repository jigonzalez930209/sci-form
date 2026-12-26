//! KPM Density, DOS and Mulliken Populations — E4.2
//!
//! Compute DOS, Fermi-Dirac occupation, and Mulliken charges
//! from Chebyshev expansion without diagonalization.

use super::chebyshev::{
    estimate_spectral_bounds, jackson_kernel, rescale_matrix, ChebyshevExpansion,
};
use nalgebra::DMatrix;

/// Configuration for KPM calculations.
#[derive(Debug, Clone)]
pub struct KpmConfig {
    /// Chebyshev expansion order.
    pub order: usize,
    /// Number of stochastic trace vectors (0 = exact).
    pub n_vectors: usize,
    /// RNG seed.
    pub seed: u64,
    /// Electronic temperature for Fermi-Dirac smearing (K). 0 = zero temperature.
    pub temperature: f64,
}

impl Default for KpmConfig {
    fn default() -> Self {
        Self {
            order: 100,
            n_vectors: 0, // exact by default for small systems
            seed: 42,
            temperature: 0.0,
        }
    }
}

impl KpmConfig {
    /// Expansion order that broadens each level of the DOS by `width_ev`.
    ///
    /// The Jackson kernel turns a level into a peak of standard deviation
    /// `π a / order`, with `a` half the spectral width, so the broadening is a
    /// choice and not a property of the method: a tenth of the width costs ten
    /// times the order. `e_min` and `e_max` are the bounds that
    /// [`estimate_spectral_bounds`] gives, in eV.
    pub fn order_for_width(width_ev: f64, e_min: f64, e_max: f64) -> Result<usize, String> {
        /// Beyond this the recursion takes minutes on a small matrix.
        const MAX_ORDER: f64 = 100_000.0;
        let order = (std::f64::consts::PI * (e_max - e_min) / 2.0 / width_ev).ceil();
        if !(width_ev > 0.0 && order.is_finite()) {
            return Err(format!(
                "DOS width must be finite and > 0 eV, got {width_ev}"
            ));
        }
        if order > MAX_ORDER {
            return Err(format!(
                "a DOS width of {width_ev} eV over {:.0} eV needs order {order}; the limit is {MAX_ORDER}",
                e_max - e_min
            ));
        }
        Ok((order as usize).max(2))
    }
}

/// Result of KPM DOS calculation.
#[derive(Debug, Clone)]
pub struct KpmDosResult {
    /// Energy grid (eV).
    pub energies: Vec<f64>,
    /// Total DOS at each energy point, in **states/eV**.
    pub total_dos: Vec<f64>,
    /// Spectral bounds [E_min, E_max] in eV.
    pub e_min: f64,
    /// Upper spectral bound of the rescaled Hamiltonian, in **eV**.
    pub e_max: f64,
    /// Expansion order used.
    pub order: usize,
}

/// Result of KPM Mulliken charge calculation.
#[derive(Debug, Clone)]
pub struct KpmMullikenResult {
    /// Mulliken charges in units of elementary charge (e).
    ///
    /// One entry per atom for [`compute_kpm_mulliken_atoms`], and one entry
    /// per basis function for the legacy one-orbital-per-atom
    /// [`compute_kpm_mulliken`].
    pub charges: Vec<f64>,
    /// Mulliken orbital populations `(P S)_{mu mu}` per basis function.
    pub orbital_populations: Vec<f64>,
    /// Estimated electron count (dimensionless number of electrons).
    pub n_electrons_kpm: f64,
    /// Target electron count.
    pub n_electrons_target: usize,
    /// Fermi level (eV): the energy at which the expansion holds the target
    /// electron count. Inside a gap it is only defined to the KPM resolution.
    pub fermi_level: f64,
}

/// Compute Fermi-Dirac Chebyshev expansion coefficients.
///
/// c_k = (2/pi) * integral_{-1}^{1} f_FD(a*x+b, mu, T) * T_k(x) / sqrt(1-x^2) dx
pub fn fermi_dirac_coefficients(
    order: usize,
    a: f64,
    b: f64,
    mu: f64,
    temperature: f64,
) -> Vec<f64> {
    let mut coeffs = vec![0.0; order];

    if temperature < 1e-10 {
        // Step function: the integral is elementary. Quadrature of a
        // discontinuous integrand only resolved mu to one node spacing.
        let theta = ((mu - b) / a).clamp(-1.0, 1.0).acos();
        for (k, c) in coeffs.iter_mut().enumerate() {
            *c = if k == 0 {
                1.0 - theta / std::f64::consts::PI
            } else {
                let k = k as f64;
                -2.0 * (k * theta).sin() / (k * std::f64::consts::PI)
            };
        }
        return coeffs;
    }

    let n_quad = order * 4; // Quadrature points

    for q in 0..n_quad {
        let theta = std::f64::consts::PI * (q as f64 + 0.5) / n_quad as f64;
        let x = theta.cos();
        let energy = a * x + b;

        // Fermi-Dirac distribution
        let kt = temperature * 8.617333262e-5; // K to eV (kB in eV/K)
        let f_fd = 1.0 / (1.0 + ((energy - mu) / kt).exp());

        // Chebyshev polynomials at x via recurrence
        let mut t_prev = 1.0;
        let mut t_curr = x;
        coeffs[0] += f_fd * t_prev;
        if order > 1 {
            coeffs[1] += f_fd * t_curr;
        }
        for k in 2..order {
            let t_next = 2.0 * x * t_curr - t_prev;
            coeffs[k] += f_fd * t_next;
            t_prev = t_curr;
            t_curr = t_next;
        }
    }

    // Normalize: Chebyshev quadrature weight = pi/n_quad, and normalization factor 2/pi
    let factor = 2.0 / n_quad as f64;
    for c in coeffs.iter_mut() {
        *c *= factor;
    }
    // c_0 has a factor 1/2 in Chebyshev expansion
    coeffs[0] *= 0.5;

    coeffs
}

/// Compute KPM DOS on an energy grid.
pub fn compute_kpm_dos(
    h: &DMatrix<f64>,
    config: &KpmConfig,
    e_min_out: f64,
    e_max_out: f64,
    n_points: usize,
) -> KpmDosResult {
    let expansion = if config.n_vectors == 0 {
        ChebyshevExpansion::from_matrix_exact(h, config.order)
    } else {
        ChebyshevExpansion::from_matrix(h, config.order, config.n_vectors, config.seed)
    };

    let gk = jackson_kernel(config.order);

    let step = (e_max_out - e_min_out) / (n_points - 1).max(1) as f64;
    let energies: Vec<f64> = (0..n_points).map(|i| e_min_out + i as f64 * step).collect();
    let total_dos: Vec<f64> = energies
        .iter()
        .map(|&e| expansion.dos_at_energy(e, &gk))
        .collect();

    KpmDosResult {
        energies,
        total_dos,
        e_min: expansion.b - expansion.a,
        e_max: expansion.b + expansion.a,
        order: config.order,
    }
}

/// Checked KPM DOS for external surfaces.
///
/// Validates the Hamiltonian shape, Chebyshev order, output grid and
/// temperature before calling [`compute_kpm_dos`]. Negative, NaN or reversed
/// energy windows and a zero order are rejected instead of panicking in the
/// Chebyshev recursion.
pub fn compute_kpm_dos_checked(
    h: &DMatrix<f64>,
    config: &KpmConfig,
    e_min_out: f64,
    e_max_out: f64,
    n_points: usize,
) -> Result<KpmDosResult, String> {
    if h.nrows() == 0 || h.nrows() != h.ncols() {
        return Err("Hamiltonian must be a non-empty square matrix".into());
    }
    if config.order == 0 {
        return Err("KPM order must be >= 1".into());
    }
    if n_points < 2 {
        return Err("KPM DOS requires at least 2 energy points".into());
    }
    if !e_min_out.is_finite() || !e_max_out.is_finite() || e_max_out <= e_min_out {
        return Err(format!(
            "KPM DOS energy window must be finite with e_max > e_min (got {e_min_out}..{e_max_out})"
        ));
    }
    if !config.temperature.is_finite() || config.temperature < 0.0 {
        return Err(format!(
            "KPM temperature must be finite and >= 0 (got {})",
            config.temperature
        ));
    }
    if h.iter().any(|value| !value.is_finite()) {
        return Err("Hamiltonian contains a non-finite value".into());
    }
    Ok(compute_kpm_dos(h, config, e_min_out, e_max_out, n_points))
}

/// Compute KPM Mulliken charges for a model with **one basis function per
/// atom** (for example a Hückel chain).
///
/// The density matrix is P = f(H), where f is the Fermi-Dirac function.
/// In the orthogonal basis (S=I), P_ij = sum_k c_k (T_k(H_tilde))_ij.
/// Mulliken charge: q_i = Z_i - (PS)_ii.
///
/// `nuclear_charges` is per basis function here. For atom-resolved EHT
/// populations, where an atom owns several basis functions, use
/// [`compute_kpm_mulliken_atoms`].
///
/// If `nuclear_charges.len() != h.nrows()` the legacy fallback returns the
/// nuclear charges unchanged; the checked atom-aware function returns an
/// error instead.
pub fn compute_kpm_mulliken(
    h: &DMatrix<f64>,
    s: &DMatrix<f64>,
    n_electrons: usize,
    nuclear_charges: &[f64],
    config: &KpmConfig,
) -> KpmMullikenResult {
    let n = h.nrows();
    if nuclear_charges.len() != n || s.nrows() != n || s.ncols() != n {
        return KpmMullikenResult {
            charges: nuclear_charges.to_vec(),
            orbital_populations: vec![0.0; n],
            n_electrons_kpm: 0.0,
            n_electrons_target: n_electrons,
            fermi_level: 0.0,
        };
    }
    match kpm_orbital_populations(h, s, n_electrons, config) {
        Ok((orbital_populations, n_electrons_kpm, fermi_level)) => {
            let charges = (0..n)
                .map(|i| nuclear_charges[i] - orbital_populations[i])
                .collect();
            KpmMullikenResult {
                charges,
                orbital_populations,
                n_electrons_kpm,
                n_electrons_target: n_electrons,
                fermi_level,
            }
        }
        Err(_) => KpmMullikenResult {
            charges: nuclear_charges.to_vec(),
            orbital_populations: vec![0.0; n],
            n_electrons_kpm: 0.0,
            n_electrons_target: n_electrons,
            fermi_level: 0.0,
        },
    }
}

/// Atom-resolved KPM Mulliken charge analysis with explicit validation.
///
/// `nuclear_charges` holds the valence electron count of every atom and
/// `orbital_atom[mu]` is the atom index that owns basis function `mu`. The
/// returned [`KpmMullikenResult::charges`] has one entry per atom:
///
/// `q_A = Z_A - sum_{mu in A} (P S)_{mu mu}`
///
/// The density matrix uses the closed-shell (spin-degenerate) Fermi-Dirac
/// projector; odd electron counts therefore use a fractional occupation.
///
/// The expansion is only the starting point: at zero temperature it is purified
/// to the projector on the occupied states, and at finite temperature it is
/// sharpened with the doubling identity of the Fermi function. The charges
/// equal those from diagonalisation in both cases, whatever `config.order` is.
/// Electrons that do not fill a degenerate level are spread evenly over it.
///
/// # Errors
///
/// Returns an error for empty/non-square matrices, mismatched `h`/`s` sizes,
/// non-finite matrix or charge values, `n_electrons == 0`, a Chebyshev order
/// below 1, a negative/non-finite temperature, an out-of-range orbital atom
/// index, or a zero/negative nuclear charge.
pub fn compute_kpm_mulliken_atoms(
    h: &DMatrix<f64>,
    s: &DMatrix<f64>,
    n_electrons: usize,
    nuclear_charges: &[f64],
    orbital_atom: &[usize],
    config: &KpmConfig,
) -> Result<KpmMullikenResult, String> {
    let n = h.nrows();
    validate_atom_map(n, nuclear_charges, orbital_atom)?;

    let (orbital_populations, n_electrons_kpm, fermi_level) =
        kpm_orbital_populations(h, s, n_electrons, config)?;
    let mut charges = nuclear_charges.to_vec();
    for (mu, &atom) in orbital_atom.iter().enumerate() {
        charges[atom] -= orbital_populations[mu];
    }
    Ok(KpmMullikenResult {
        charges,
        orbital_populations,
        n_electrons_kpm,
        n_electrons_target: n_electrons,
        fermi_level,
    })
}

/// Check the atom that owns each of `n` basis functions and the charges.
pub(super) fn validate_atom_map(
    n: usize,
    nuclear_charges: &[f64],
    orbital_atom: &[usize],
) -> Result<(), String> {
    if nuclear_charges.is_empty() {
        return Err("nuclear_charges must not be empty".into());
    }
    if orbital_atom.len() != n {
        return Err(format!(
            "orbital_atom must have one entry per basis function ({n}), got {}",
            orbital_atom.len()
        ));
    }
    for &atom in orbital_atom {
        if atom >= nuclear_charges.len() {
            return Err(format!(
                "orbital_atom index {atom} is out of range for {} atoms",
                nuclear_charges.len()
            ));
        }
    }
    for (atom, &charge) in nuclear_charges.iter().enumerate() {
        if !charge.is_finite() || charge <= 0.0 {
            return Err(format!(
                "nuclear charge for atom {atom} must be finite and > 0 (got {charge})"
            ));
        }
    }
    Ok(())
}

/// Shared KPM density-matrix evaluation. Returns the diagonal Mulliken
/// populations `(P S)_{mu mu}`, the KPM electron count and the Fermi level.
fn kpm_orbital_populations(
    h: &DMatrix<f64>,
    s: &DMatrix<f64>,
    n_electrons: usize,
    config: &KpmConfig,
) -> Result<(Vec<f64>, f64, f64), String> {
    let n = h.nrows();
    if n == 0 || h.ncols() != n {
        return Err("Hamiltonian must be a non-empty square matrix".into());
    }
    if s.nrows() != n || s.ncols() != n {
        return Err(format!(
            "overlap matrix must be {n}x{n}, got {}x{}",
            s.nrows(),
            s.ncols()
        ));
    }
    if h.iter().any(|value| !value.is_finite()) || s.iter().any(|value| !value.is_finite()) {
        return Err("Hamiltonian and overlap matrices must be finite".into());
    }
    if n_electrons == 0 {
        return Err("n_electrons must be > 0".into());
    }
    if config.order == 0 {
        return Err("KPM order must be >= 1".into());
    }
    if !config.temperature.is_finite() || config.temperature < 0.0 {
        return Err(format!(
            "KPM temperature must be finite and >= 0 (got {})",
            config.temperature
        ));
    }

    // Step 1: Löwdin orthogonalization S^{-1/2} H S^{-1/2}
    let s_eigen = nalgebra::SymmetricEigen::new(s.clone());
    let mut s_inv_sqrt = DMatrix::zeros(n, n);
    for i in 0..n {
        let v = s_eigen.eigenvalues[i];
        if v > 1e-10 {
            s_inv_sqrt[(i, i)] = 1.0 / v.sqrt();
        }
    }
    let s_inv_sqrt = &s_eigen.eigenvectors * &s_inv_sqrt * s_eigen.eigenvectors.transpose();
    let h_orth = &s_inv_sqrt * h * &s_inv_sqrt;

    // Step 2: density matrix in the orthogonal basis. Closed shell: each
    // spatial orbital holds 2 electrons, so n_electrons/2 states are filled
    // and the result is doubled (spin degeneracy).
    let target = n_electrons as f64 / 2.0;
    if target > n as f64 {
        return Err(format!(
            "{n_electrons} electrons do not fit in {n} spatial orbitals"
        ));
    }
    let (p_orth, mu) = if config.temperature < 1e-10 {
        ground_state_density(&h_orth, target, config)
    } else {
        thermal_density(&h_orth, target, config)?
    };

    // Step 3: Transform back + spin degeneracy: P_AO = 2 S^{-1/2} P_orth S^{-1/2}
    let p_ao = (&s_inv_sqrt * &p_orth * &s_inv_sqrt) * 2.0;

    // Step 4: Mulliken orbital populations (P S)_{mu mu}
    let ps = &p_ao * s;
    let orbital_populations: Vec<f64> = (0..n).map(|i| ps[(i, i)]).collect();
    let n_elec_kpm: f64 = orbital_populations.iter().sum();

    Ok((orbital_populations, n_elec_kpm, mu))
}

/// `sum_k c_k T_k(H_tilde)` for coefficients that already include any damping.
fn chebyshev_sum(h_tilde: &DMatrix<f64>, coeffs: &[f64]) -> DMatrix<f64> {
    let n = h_tilde.nrows();
    let mut t_prev = DMatrix::identity(n, n);
    let mut t_curr = h_tilde.clone();
    let mut sum = &t_prev * coeffs[0];
    if let Some(&c1) = coeffs.get(1) {
        sum += &t_curr * c1;
    }
    for &c in coeffs.iter().skip(2) {
        let t_next = h_tilde * &t_curr * 2.0 - &t_prev;
        sum += &t_next * c;
        t_prev = t_curr;
        t_curr = t_next;
    }
    sum
}

/// Zero-temperature density matrix and Fermi level (eV) for `target` filled
/// states.
fn ground_state_density(
    h_orth: &DMatrix<f64>,
    target: f64,
    config: &KpmConfig,
) -> (DMatrix<f64>, f64) {
    let n = h_orth.nrows();
    let (e_min, e_max) = estimate_spectral_bounds(h_orth);
    let a = (e_max - e_min) / 2.0;
    let b = (e_max + e_min) / 2.0;
    let h_tilde = rescale_matrix(h_orth, e_min, e_max);

    // The moments Tr[T_k(H)] do not depend on mu, so the matrix recursion runs
    // once and every bisection step is a scalar sum.
    let moments: Vec<f64> = ChebyshevExpansion::from_matrix_exact(h_orth, config.order)
        .moments
        .iter()
        .map(|moment| moment * n as f64)
        .collect();
    let (mut mu_lo, mut mu_hi) = (e_min, e_max);
    for _ in 0..60 {
        let mu = (mu_lo + mu_hi) / 2.0;
        if electron_count(&moments, a, b, mu, config) < target {
            mu_lo = mu;
        } else {
            mu_hi = mu;
        }
    }
    let mu = (mu_lo + mu_hi) / 2.0;

    let gk = jackson_kernel(config.order);
    let coeffs: Vec<f64> = fermi_dirac_coefficients(config.order, a, b, mu, 0.0)
        .iter()
        .zip(&gk)
        .map(|(c, g)| c * g)
        .collect();
    let smeared = chebyshev_sum(&h_tilde, &coeffs);

    // A finite expansion smears the step over ~pi*a/order, several eV for an
    // EHT spectrum: wider than most HOMO-LUMO gaps. Purification removes it.
    (fill_states(&smeared, target), mu)
}

/// Fill `target` states of a smeared density matrix.
///
/// Where the filling ends inside a degenerate level (or leaves an odd
/// electron), the level is occupied evenly: a weighted mean of the projectors
/// below and above it.
fn fill_states(smeared: &DMatrix<f64>, target: f64) -> DMatrix<f64> {
    let n = smeared.nrows();
    let projector = |states: usize| match states {
        0 => Some(DMatrix::zeros(n, n)),
        s if s >= n => Some(DMatrix::identity(n, n)),
        s => purify_projector(smeared, s as f64),
    };
    let (below, lower) = (0..=target.floor() as usize)
        .rev()
        .find_map(|states| Some((states, projector(states)?)))
        .expect("the empty projector always exists");
    if below as f64 == target {
        return lower;
    }
    let (above, upper) = (below + 1..=n)
        .skip_while(|&states| (states as f64) < target)
        .find_map(|states| Some((states, projector(states)?)))
        .expect("the full projector always exists");
    let weight = (target - below as f64) / (above - below) as f64;
    lower * (1.0 - weight) + upper * weight
}

/// Finite-temperature density matrix and Fermi level (eV).
///
/// The Fermi function `f(x) = 1/(1 + e^x)` obeys two exact identities,
///
/// ```text
/// f(2x)    = f^2 / (f^2 + (1 - f)^2)
/// f(x - d) = f / (f + e^-d (1 - f))
/// ```
///
/// The expansion is done once at a temperature high enough for it to converge;
/// the second identity moves the Fermi level and repeated use of the first
/// one cools the matrix to `config.temperature`.
fn thermal_density(
    h_orth: &DMatrix<f64>,
    target: f64,
    config: &KpmConfig,
) -> Result<(DMatrix<f64>, f64), String> {
    const KB_EV: f64 = 8.617333262e-5;
    let n = h_orth.nrows();
    if target >= n as f64 {
        // Every state is full at any temperature.
        return Ok((DMatrix::identity(n, n), f64::INFINITY));
    }
    let (e_min, e_max) = estimate_spectral_bounds(h_orth);
    let a = (e_max - e_min) / 2.0;
    let center = (e_max + e_min) / 2.0;
    let kt = config.temperature * KB_EV;

    // The poles of f at ±i·pi·kT set the convergence rate of the series:
    // exp(-order * asinh(pi kT / a)) reaches 1e-15 at this temperature.
    let order = config.order.max(32);
    let kt_converged = a * (35.0 / order as f64).sinh() / std::f64::consts::PI;
    let doublings = (kt_converged / kt).log2().ceil().max(0.0) as i32;
    let kt_hot = kt * 2f64.powi(doublings);
    let coeffs = fermi_dirac_coefficients(order, a, center, center, kt_hot / KB_EV);
    let hot = chebyshev_sum(&rescale_matrix(h_orth, e_min, e_max), &coeffs);
    let identity = DMatrix::<f64>::identity(n, n);
    let hole = &identity - &hot;

    // numerator · denominator^-1; both commute, and the denominator is
    // positive definite.
    let quotient = |numerator: &DMatrix<f64>, denominator: DMatrix<f64>| {
        nalgebra::Cholesky::new(denominator)
            .map(|factor| {
                let q = factor.solve(numerator);
                (&q + q.transpose()) * 0.5
            })
            .ok_or_else(|| "KPM thermal density: singular Fermi quotient".to_string())
    };
    let density_at = |mu: f64| -> Result<DMatrix<f64>, String> {
        let shift = (mu - center) / kt_hot;
        // Scaled so that neither exponential overflows.
        let (up, down) = ((shift / 2.0).exp(), (-shift / 2.0).exp());
        let filled = &hot * up;
        let mut f = quotient(&filled, &filled + &hole * down)?;
        for _ in 0..doublings {
            let f2 = &f * &f;
            // f^2 + (1 - f)^2 = 1 - 2f + 2f^2
            let denominator = &identity - &f * 2.0 + &f2 * 2.0;
            f = quotient(&f2, denominator)?;
        }
        Ok(f)
    };

    // Safeguarded Newton on Tr f = target, with dN/dmu = Tr f(1 - f) / kT.
    // Outside these bounds every state is empty or full to 1e-17.
    let (mut lo, mut hi) = (e_min - 40.0 * kt, e_max + 40.0 * kt);
    let mut mu = lo + (hi - lo) * target / n as f64;
    let mut density = density_at(mu)?;
    for _ in 0..80 {
        let excess = density.trace() - target;
        if excess.abs() < 1e-11 * n as f64 {
            break;
        }
        if excess > 0.0 {
            hi = mu;
        } else {
            lo = mu;
        }
        let slope = (density.trace() - density.norm_squared()) / kt;
        let newton = mu - excess / slope;
        // Far from a level the slope vanishes: bisect instead.
        mu = if slope > 1e-3 * n as f64 / a && newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
        if hi - lo < 1e-14 * (1.0 + mu.abs()) {
            break;
        }
        density = density_at(mu)?;
    }
    Ok((density, mu))
}

/// States occupied at a given Fermi level, from the moments `Tr[T_k(H)]`.
fn electron_count(moments: &[f64], a: f64, b: f64, mu: f64, config: &KpmConfig) -> f64 {
    let coeffs = fermi_dirac_coefficients(config.order, a, b, mu, config.temperature);
    let gk = jackson_kernel(config.order);
    moments
        .iter()
        .zip(coeffs.iter().zip(&gk))
        .map(|(moment, (c, g))| moment * c * g)
        .sum()
}

/// Turn a smeared density matrix into the idempotent projector on `n_occupied`
/// states with trace-correcting purification (Niklasson 2002, SP2).
///
/// `P -> P^2` lowers the trace and `P -> 2P - P^2` raises it; both keep the
/// eigenvectors and the order of the occupations. The Jackson-damped step is
/// monotone in the energy, so the limit is the projector on the lowest
/// `n_occupied` states. Returns `None` when there is no gap at that filling
/// (degenerate frontier levels), where no such projector exists.
fn purify_projector(p: &DMatrix<f64>, n_occupied: f64) -> Option<DMatrix<f64>> {
    let mut p = p.clone();
    for _ in 0..100 {
        let p2 = &p * &p;
        if (&p2 - &p).amax() < 1e-12 {
            return ((p.trace() - n_occupied).abs() < 1e-8).then_some(p);
        }
        let trace = p.trace();
        let trace_sq = p2.trace();
        // Take the branch whose trace lands closer to the target.
        p = if (trace_sq - n_occupied).abs() < (2.0 * trace - trace_sq - n_occupied).abs() {
            p2
        } else {
            &p * 2.0 - p2
        };
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    fn huckel_chain(n: usize, alpha: f64, beta: f64) -> DMatrix<f64> {
        let mut h = DMatrix::zeros(n, n);
        for i in 0..n {
            h[(i, i)] = alpha;
            if i + 1 < n {
                h[(i, i + 1)] = beta;
                h[(i + 1, i)] = beta;
            }
        }
        h
    }

    #[test]
    fn test_fermi_dirac_coefficients_step_function() {
        // At T=0, f_FD is a step function at mu
        let coeffs = fermi_dirac_coefficients(50, 5.0, -5.0, -5.0, 0.0);
        // c_0 should correspond to half-filling
        assert!(coeffs[0].abs() < 2.0, "c_0 = {}", coeffs[0]);
    }

    #[test]
    fn order_for_width_gives_the_width_asked_for() {
        // One level at the centre of the spectrum of a chain.
        let h = huckel_chain(21, 0.0, -1.0);
        let (e_min, e_max) = super::super::estimate_spectral_bounds(&h);
        let width = 0.05;
        let config = KpmConfig {
            order: KpmConfig::order_for_width(width, e_min, e_max).unwrap(),
            n_vectors: 0,
            ..Default::default()
        };
        let reach = 0.13;
        let dos = compute_kpm_dos(&h, &config, -reach, reach, 401);
        let peak = dos.total_dos.iter().copied().fold(0.0, f64::max);
        let inside = dos.total_dos.iter().filter(|&&d| d > 0.5 * peak).count();
        let fwhm = inside as f64 * 2.0 * reach / 400.0;
        assert!((fwhm / 2.355 - width).abs() < 0.15 * width, "{fwhm} eV");
        assert!(KpmConfig::order_for_width(0.0, -1.0, 1.0).is_err());
        assert!(KpmConfig::order_for_width(1e-7, -1.0, 1.0).is_err());
    }

    #[test]
    fn test_kpm_dos_shape() {
        let h = huckel_chain(20, 0.0, -1.0);
        let config = KpmConfig {
            order: 80,
            n_vectors: 0,
            ..Default::default()
        };
        let dos = compute_kpm_dos(&h, &config, -3.0, 3.0, 100);

        // DOS should be non-negative
        for &d in &dos.total_dos {
            assert!(d >= -1e-10, "Negative DOS: {}", d);
        }

        // DOS should be nonzero near band center
        let mid_idx = dos.total_dos.len() / 2;
        assert!(
            dos.total_dos[mid_idx] > 0.0,
            "DOS at band center = {}",
            dos.total_dos[mid_idx]
        );
    }

    #[test]
    fn test_kpm_mulliken_charge_conservation() {
        let n = 10;
        let h = huckel_chain(n, -10.0, -2.0);
        let s = DMatrix::identity(n, n);
        let n_electrons = n; // half-filling
        let nuclear_charges: Vec<f64> = vec![1.0; n];

        let config = KpmConfig {
            order: 60,
            n_vectors: 0,
            ..Default::default()
        };

        let result = compute_kpm_mulliken(&h, &s, n_electrons, &nuclear_charges, &config);

        // Total charge should sum to ~0 (neutral)
        let total: f64 = result.charges.iter().sum();
        assert!(
            total.abs() < 1.0,
            "Total Mulliken charge = {:.4}, expected ~0",
            total
        );
    }

    #[test]
    fn test_kpm_mulliken_atoms_aggregates_per_atom() {
        // Three basis functions on two atoms: atom 0 owns the first two,
        // atom 1 owns the third. With S=I and 2 electrons, only the lowest
        // orbital is occupied, so atom 0 has zero charge and atom 1 keeps
        // its one valence electron. The old per-basis-function aggregation
        // would have produced charges [0, 2, 1].
        let h = DMatrix::from_diagonal(&nalgebra::DVector::from_vec(vec![-1.0, -0.5, -0.2]));
        let s = DMatrix::identity(3, 3);
        let config = KpmConfig {
            order: 80,
            n_vectors: 0,
            ..Default::default()
        };
        let result =
            compute_kpm_mulliken_atoms(&h, &s, 2, &[2.0, 1.0], &[0, 0, 1], &config).unwrap();
        assert_eq!(result.charges.len(), 2);
        assert_eq!(result.orbital_populations.len(), 3);
        assert!((result.charges[0]).abs() < 0.05, "{:?}", result.charges);
        assert!(
            (result.charges[1] - 1.0).abs() < 0.05,
            "{:?}",
            result.charges
        );
        let total: f64 = result.charges.iter().sum();
        assert!((total - 1.0).abs() < 0.05, "total = {total}");
        assert!((result.n_electrons_kpm - 2.0).abs() < 0.05);

        assert!(compute_kpm_mulliken_atoms(&h, &s, 2, &[2.0, 1.0], &[0, 0], &config).is_err());
        assert!(compute_kpm_mulliken_atoms(&h, &s, 2, &[2.0, 1.0], &[0, 0, 2], &config).is_err());
        assert!(compute_kpm_mulliken_atoms(&h, &s, 2, &[0.0, 1.0], &[0, 0, 1], &config).is_err());
        assert!(compute_kpm_mulliken_atoms(&h, &s, 0, &[2.0, 1.0], &[0, 0, 1], &config).is_err());
        let bad_config = KpmConfig {
            order: 0,
            ..config.clone()
        };
        assert!(
            compute_kpm_mulliken_atoms(&h, &s, 2, &[2.0, 1.0], &[0, 0, 1], &bad_config).is_err()
        );
        let cold = KpmConfig {
            temperature: -1.0,
            ..config
        };
        assert!(compute_kpm_mulliken_atoms(&h, &s, 2, &[2.0, 1.0], &[0, 0, 1], &cold).is_err());
    }

    #[test]
    fn test_electron_count_at_fermi_level() {
        let n = 10;
        let h = huckel_chain(n, 0.0, -1.0);
        let (e_min, e_max) = estimate_spectral_bounds(&h);
        let a = (e_max - e_min) / 2.0;
        let b_val = (e_max + e_min) / 2.0;

        let config = KpmConfig {
            order: 80,
            n_vectors: 0,
            ..Default::default()
        };

        // At mu = 0 (band center), should give ~N/2 electrons
        let moments: Vec<f64> = ChebyshevExpansion::from_matrix_exact(&h, config.order)
            .moments
            .iter()
            .map(|m| m * n as f64)
            .collect();
        let ne = electron_count(&moments, a, b_val, 0.0, &config);
        assert!(
            (ne - n as f64 / 2.0).abs() < 1e-9,
            "Expected ~{} electrons at mu=0, got {:.2}",
            n / 2,
            ne
        );
    }

    /// Charges must match diagonalisation at the default order even when the
    /// gap (0.4) is far below the KPM resolution of the spectrum (width 60).
    #[test]
    fn purified_populations_match_diagonalization() {
        let n = 12;
        let h = DMatrix::from_fn(n, n, |i, j| {
            if i == j {
                match i {
                    0..=5 => -12.0 + 0.3 * i as f64,
                    11 => 50.0,
                    _ => -10.1 + 0.3 * (i - 6) as f64,
                }
            } else {
                0.05 / (1.0 + i.abs_diff(j) as f64)
            }
        });
        let s = DMatrix::identity(n, n);
        let eigen = nalgebra::SymmetricEigen::new(h.clone());
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| eigen.eigenvalues[i].total_cmp(&eigen.eigenvalues[j]));
        let exact: Vec<f64> = (0..n)
            .map(|mu| {
                order[..6]
                    .iter()
                    .map(|&k| 2.0 * eigen.eigenvectors[(mu, k)].powi(2))
                    .sum()
            })
            .collect();
        let (got, n_electrons, _) =
            kpm_orbital_populations(&h, &s, 12, &KpmConfig::default()).unwrap();
        assert!((n_electrons - 12.0).abs() < 1e-7, "{n_electrons}");
        for (a, b) in got.iter().zip(&exact) {
            assert!((a - b).abs() < 1e-7, "{a} vs {b}");
        }
    }

    #[test]
    fn purification_reports_a_missing_gap() {
        // Two degenerate levels, one electron pair: no unique projector.
        let p = DMatrix::from_diagonal_element(2, 2, 0.5);
        assert!(purify_projector(&p, 1.0).is_none());
    }

    /// Occupations `occupation(energy)` of the eigenstates, as populations.
    fn populations(h: &DMatrix<f64>, occupation: impl Fn(usize, f64) -> f64) -> Vec<f64> {
        let eigen = nalgebra::SymmetricEigen::new(h.clone());
        let n = h.nrows();
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&i, &j| eigen.eigenvalues[i].total_cmp(&eigen.eigenvalues[j]));
        (0..n)
            .map(|mu| {
                order
                    .iter()
                    .enumerate()
                    .map(|(rank, &k)| {
                        2.0 * occupation(rank, eigen.eigenvalues[k])
                            * eigen.eigenvectors[(mu, k)].powi(2)
                    })
                    .sum()
            })
            .collect()
    }

    fn assert_close(got: &[f64], exact: &[f64]) {
        for (a, b) in got.iter().zip(exact) {
            assert!((a - b).abs() < 1e-7, "{a} vs {b}");
        }
    }

    #[test]
    fn degenerate_frontier_level_is_filled_evenly() {
        // A 4-ring at half filling: levels -2, 0, 0, 2 with one pair in the
        // degenerate middle one.
        let mut h = DMatrix::zeros(4, 4);
        for i in 0..4 {
            h[(i, (i + 1) % 4)] = -1.0;
            h[((i + 1) % 4, i)] = -1.0;
        }
        let s = DMatrix::identity(4, 4);
        let (got, n, _) = kpm_orbital_populations(&h, &s, 4, &KpmConfig::default()).unwrap();
        assert!((n - 4.0).abs() < 1e-9);
        assert_close(&got, &[1.0; 4]);

        // The triangular ring cation-radical: levels -2, 1, 1 with 3 electrons.
        let h = DMatrix::from_fn(3, 3, |i, j| if i == j { 0.0 } else { -1.0 });
        let s = DMatrix::identity(3, 3);
        let (got, _, _) = kpm_orbital_populations(&h, &s, 3, &KpmConfig::default()).unwrap();
        assert_close(&got, &[1.0; 3]);
    }

    #[test]
    fn odd_electron_count_half_fills_one_level() {
        let mut h = huckel_chain(5, -10.0, -2.0);
        h[(0, 0)] = -11.0;
        let s = DMatrix::identity(5, 5);
        let exact = populations(&h, |rank, _| match rank {
            0 | 1 => 1.0,
            2 => 0.5,
            _ => 0.0,
        });
        let (got, _, _) = kpm_orbital_populations(&h, &s, 5, &KpmConfig::default()).unwrap();
        assert_close(&got, &exact);
    }

    #[test]
    fn thermal_populations_match_diagonalization() {
        let mut h = huckel_chain(9, -10.0, -0.3);
        h[(0, 0)] = -40.0;
        h[(8, 8)] = 30.0;
        h[(3, 3)] = -10.4;
        let s = DMatrix::identity(9, 9);
        for temperature in [1.0, 300.0, 5000.0, 1e6] {
            for order in [1, 100] {
                for n_electrons in [2, 7, 8, 16] {
                    let config = KpmConfig {
                        order,
                        temperature,
                        ..Default::default()
                    };
                    let (got, n, mu) =
                        kpm_orbital_populations(&h, &s, n_electrons, &config).unwrap();
                    assert!(
                        (n - n_electrons as f64).abs() < 1e-8,
                        "{n} at {temperature} K"
                    );
                    let kt = temperature * 8.617333262e-5;
                    let exact = populations(&h, |_, e| 1.0 / (1.0 + ((e - mu) / kt).exp()));
                    assert_close(&got, &exact);
                }
            }
        }
    }

    #[test]
    fn too_many_electrons_are_an_error() {
        let h = huckel_chain(3, 0.0, -1.0);
        let s = DMatrix::identity(3, 3);
        assert!(kpm_orbital_populations(&h, &s, 7, &KpmConfig::default()).is_err());
        let hot = KpmConfig {
            temperature: 300.0,
            ..Default::default()
        };
        assert!(kpm_orbital_populations(&h, &s, 6, &hot).is_ok());
    }
}
