# Electrical double layer

**Module:** `sci_form::edl` (core since 2026-10-14; `alpha::edl` re-export)
**Feature flag:** none (core)

---

## Validation and limits

| Question | Answer |
|---|---|
| Compared with | analytic Gouy-Chapman and Stern closed forms |
| Measured separation | worst deviation 2.0e-14 |
| Confidence region | 3 temperatures × 3 ionic strengths × 6 potentials/charges |
| Main limitation | 1:1 electrolyte, mean-field model, no finite ion size beyond the Stern layer |

The raw rows and the exact tolerances are in the
[full validation matrix](/validation/full-matrix).

---

## Overview

Continuum models of the electrochemical double layer at charged interfaces:
Helmholtz compact layer, Gouy-Chapman diffuse layer, and the combined
Gouy-Chapman-Stern (GCS) model, plus coupling adapters to CPM (`cpm`),
EEQ charges (`charges_eeq`), and ALPB solvation (`solvation_alpb`).

---

## Theory

### Gouy-Chapman (1:1 electrolyte)

$$\phi(x) = \frac{2kT}{ze}\ln\frac{1+\gamma e^{-\kappa x}}{1-\gamma e^{-\kappa x}}, \quad \gamma = \tanh\frac{ze\phi_0}{4kT}$$

with Debye parameter $\kappa^{-1} = \sqrt{\varepsilon_0\varepsilon_r kT / 2c_0 z^2 e^2 N_A}$.

### Grahame equation

$$\sigma = \sqrt{8c_0\varepsilon_0\varepsilon_r kT}\,\sinh\frac{ze\phi_d}{2kT}$$

inverted for the Stern split $\phi_d = (2kT/ze)\,\mathrm{asinh}(\sigma/\sqrt{\cdots})$.

### Stern series capacitance

$$C^{-1} = C_H^{-1} + C_\mathit{diff}^{-1}, \quad C_H = \varepsilon_0\varepsilon_c/d, \quad C_\mathit{diff} = \varepsilon_0\varepsilon_r\kappa\cosh\frac{ze\phi_d}{2kT}$$

---

## API

- `compute_edl_profile(φ, config)` — canonical dispatcher; the argument is a
  **surface potential in V** for every model.
- `compute_edl_profile_from_charge(σ, config)` — same schemas from a surface
  charge density in C/m².
- `surface_charge_from_potential(φ, config)` and
  `surface_potential_from_charge(σ, config)` — explicit conversions, including
  the numerical inversion of the GCS relation.
- `compute_helmholtz_profile(σ, config)` — compact capacitor (charge input).
- `compute_gouy_chapman_profile(φ₀, config)` — diffuse layer (potential input).
- `compute_gcs_profile(σ, config)` — Stern split + series capacitance (charge
  input).
- `scan_edl_capacitance(φmin, φmax, n, config)` — C(φ) curve over potentials
  (even, minimum at φ=0).
- `scan_edl_capacitance_from_charge(σmin, σmax, n, config)` — C(σ) curve.
- Couples: `compute_alpb_stern_correction`, `compute_eeq_edl_profile`,
  `compute_cpm_helmholtz_scan`, `couple_cpm_eeq_edl`.

The JSON/Python EDL profile wrappers require a finite surface potential,
positive finite ionic strength and temperature, and (for GCS) a positive finite
Stern thickness. Every returned distance/potential/field/charge series and every
drop/capacitance must be finite; physically extreme but finite inputs such as
`1e-300 Å` Stern thickness, `1e300 M` ionic strength, `1e-300 K` temperature or
`1e308 V` potential return `ValueError` / `{"error": ...}` instead of `inf`/`null`.
The Helmholtz, Gouy-Chapman and GCS WASM payloads all expose
`field_strength_v_per_m`, and each accepts an optional `temperature_k`
(`298.15 K` when omitted) so existing calls remain valid. Invalid Python inputs
are `ValueError`, including Gouy-Chapman potential/ionic/temperature errors
(previously surfaced as `RuntimeError`).

---

## Validation (F86, 2026-10-14)

External gate `tests/alpha_edl_validation.rs` (no feature needed) vs
`scripts/validation/oracle_edl.py` (independent numpy implementation of the
textbook closed forms in SI): 3 temperatures × 3 ionic strengths × 6
potentials/charges — profiles (φ, E, ρ), Stern split, all three
capacitances, worst 2.0e-14 (tolerance 1e-9). Fixture
`tests/fixtures/validation/edl_analytic.json`.

Invalid profiles are input errors: `n_points < 2`, non-finite/non-positive
`extent_angstrom`, temperature, ionic strength, Stern thickness, compact
dielectric or bulk dielectric are rejected. Python raises `ValueError`; WASM
returns `{"error": "..."}`. This also closes the previous NaN capacitance from
`bulk_dielectric = 0` in the Gouy-Chapman and GCS solvers.

---

## Tests

```bash
cargo test --test alpha_edl_validation
```

4 tests in `tests/alpha_edl_validation.rs` (gate F86) comparing the Gouy-Chapman, Grahame-inverted Stern split, Helmholtz compact capacitor and Stern series capacitance against the analytic closed forms in the fixture `tests/fixtures/validation/edl_analytic.json` (oracle `scripts/validation/oracle_edl.py`).
