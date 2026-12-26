# Raman spectroscopy from response polarizability

Raman activities for the GFN2-xTB normal modes. The scope is limited: the polarizability is an
uncoupled HF/STO-3G sum-over-states tensor and the Raman intensity is a finite
difference along each normal mode. VCD and ROA are separate screening models
documented in [VCD and ROA](/algorithm/vcd-roa).

> **Status.** Implemented and exposed on the Rust, Python, WASM and CLI
> surfaces. This is a screening prototype, not a calibrated Raman
> cross-section. See the [v2.x roadmap](/v2-roadmap).
>
> **Feature.** `alpha-raman` (included in `alpha-v2`).

<SvgDiagram src="/svg/raman-flow.svg" alt="Raman activities for GFN2-xTB normal modes" />

## Why a response polarizability

IR intensities need the derivative of the dipole moment along a normal mode.
Raman needs the derivative of the **polarizability** tensor. The two spectra
therefore share the normal modes but not the response property.

The first implementation avoids a new coupled-perturbed SCF by using the
uncoupled sum-over-states expression

$$
\alpha_{ij} =
2\sum_{\mathrm{spin}}
\sum_{a}^{\mathrm{occ}}
\sum_{b}^{\mathrm{vir}}
\frac{
\langle a|\mu_i|b\rangle
\langle b|\mu_j|a\rangle
}{
\epsilon_b-\epsilon_a
}.
$$

The factor 2 follows from $\alpha = -\partial^2 E/\partial F^2$ with the
second-order energy $-\sum |F\cdot\mu_{ab}|^2/\Delta\epsilon$; ficha F105 checks
it against PySCF and a finite-difference derivative. The dipole integrals are
evaluated in the existing STO-3G basis and transformed to the UHF molecular
orbitals. The result is in Å³ after the Bohr³ conversion.
This is the uncoupled HF approximation; electron correlation and coupled
response are not included.

## Geometry and normal modes

The geometry you pass is relaxed first, because harmonic modes only exist at a minimum. The modes
and the polarizability are both evaluated at that minimum. GFN2-xTB gives the minimum and the
modes. Charged molecules, and those with an element that GFN2-xTB lacks, use UFF instead. The
second entry of `notes` says which one was used.

The charge of the molecule comes from its SMILES. A molecule with an odd number of electrons is
treated as a doublet.

## Raman activity

For each real normal mode, displace the geometry by `±δ` along the normalized
mass-weighted mode, compute the polarizability at both points, and form

$$
\alpha_k' = \frac{\alpha(\delta)-\alpha(-\delta)}{2\delta},
\qquad
\beta_k' = \frac{\beta(\delta)-\beta(-\delta)}{2\delta}.
$$

The Placzek activity is

$$
A_k = 45(\alpha_k')^2 + 7(\beta_k')^2,
$$

and the depolarization ratio is

$$
\rho_k =
\frac{3(\beta_k')^2}
{45(\alpha_k')^2 + 4(\beta_k')^2}.
$$

Relative activities are meaningful. Absolute cross-sections are not calibrated.

## API

```rust
use sci_form::raman::RamanConfig;
use sci_form::compute_raman_spectrum;

let water = [
    [0.0, 0.0, 0.0],
    [0.9572, 0.0, 0.0],
    [-0.239987, 0.927297, 0.0],
];

let spectrum = compute_raman_spectrum(
    "O",
    &[8, 1, 1],
    &water,
    &RamanConfig::default(),
)?;

for mode in spectrum.modes {
    println!("{:.1} cm^-1  activity={:.3}", mode.frequency_cm1, mode.activity);
}
```

### Output

| Type | Meaning |
|---|---|
| `Polarizability` | 3×3 tensor in Å³, isotropic and anisotropic invariants |
| `RamanMode` | Mode index, frequency cm⁻¹, activity and depolarization |
| `RamanSpectrum` | Modes, input polarizability, step and notes |

## Validation

| Gate | Observable | Result |
|---|---|---|
| Tensor symmetry | `α_ij = α_ji` | < 1e-10 |
| Water polarizability | Isotropic value | positive and finite |
| Water Raman smoke | Real modes and finite activities | passes |
| Invalid step | `δ = 0` | rejected |
| Band positions (F130) | Mean error against measured fundamentals of H₂O, NH₃, CH₄ and CH₃OH | 69 cm⁻¹; the target is 10 |

Two errors make up most of the 69 cm⁻¹: a harmonic frequency is higher than the measured one,
which is anharmonic, and GFN2-xTB is off by 211 cm⁻¹ for the umbrella mode of ammonia.

The water test checks that the response path runs and produces a symmetric
tensor. A quantitative benchmark against ORCA/Gaussian Raman intensities is
still required before promotion.

## Bindings

| Surface | Entry point |
|---|---|
| CLI | `sci-form raman <smiles> '<elements>' '<coords>' [--step 0.01]` |
| WASM | `compute_raman_spectrum(smiles, elements, coords, step)` |
| Python | `compute_raman_spectrum(smiles, elements, coords, step_angstrom=0.01)` |

All three return the same spectrum; Python returns the JSON encoding of
`RamanSpectrum`. `step_angstrom` must be finite and > 0; malformed coordinates
or SMILES raise `ValueError` in Python and return `{"error": "..."}` in WASM.

## Limitations

- The polarizability is uncoupled HF/STO-3G, not a coupled-perturbed or
  correlated response.
- The normal modes come from GFN2-xTB, not from the electronic method of the polarizability.
- VCD and ROA use separate screening models documented in
  [VCD and ROA](/algorithm/vcd-roa); they do not feed back into this Raman
  tensor.
- The finite-difference step defaults to 0.01 Å but is configurable; a step
  convergence study is required for production.
- Absolute Raman cross-sections are not calibrated; only relative activities
  are meaningful.
- The polarizability does not depend on the origin, also for ions: it only has transitions between
  orthogonal orbitals.

## Next steps

1. Replace the uncoupled sum-over-states tensor with a coupled-perturbed HF
   response.
2. Use the same electronic method for the Hessian and the polarizability.
3. Add VCD and ROA magnetic-dipole response.
4. Add a step-size convergence study.
5. Benchmark against ORCA/Gaussian for a small molecule set.
