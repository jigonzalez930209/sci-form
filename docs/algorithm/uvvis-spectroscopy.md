# UV-Vis Spectroscopy (sTDA)

sci-form implements a simplified Tamm-Dancoff approximation (sTDA) for UV-Vis absorption spectra using EHT molecular orbital transitions with oscillator strength weighting and configurable broadening.

> The reference, measured deviation, confidence region and limitations for this
> method are recorded in [Scientific validation](/validation/scientific-validation).

## Two related entry points

This page documents the sTDA-style workflow (`compute_stda_uvvis`). The root
function `compute_uv_vis_spectrum` is a lower-cost **exploratory EHT-like**
spectrum, not the same method:

| | `compute_stda_uvvis` | `compute_uv_vis_spectrum` |
|---|---|---|
| Transition model | sTDA-style enumeration | EHT MO energy differences |
| Intensity | oscillator strengths | oscillator strengths |
| Default window | 0.5–12 eV | 0.5–8 eV |
| Default σ | 0.3 eV | 0.25 eV |
| Default points | 500 | 600 |
| Returned peaks | all excitations | dominant 24 at most |

`compute_uv_vis_spectrum` validates `sigma > 0`, finite `e_min < e_max` and
`n_points >= 2`. It returns `energies_ev`, `intensities`, `peaks`, `sigma`
and `notes`; each peak carries `energy_ev`, `wavelength_nm`, `intensity`,
`from_mo` and `to_mo`. It is a qualitative visualization aid (no CI/TDDFT).
For water at the defaults it returns 600 points and 8 peaks, all above the
window (the lowest is at 14.55 eV), so the curve is zero; with `e_max=20` the
maximum intensity is 0.475.

## sTDA on a Hartree-Fock reference (Rust) {#stda-hf}

Both functions above work on EHT orbitals and do not mix the excitations. In Rust,
`spectroscopy::compute_stda_with_basis` solves the sTDA of Grimme
([J. Chem. Phys. 138, 244104](https://doi.org/10.1063/1.4811331)) on a converged SCF:

$$
A_{ia,jb} = \delta_{ij}\delta_{ab}(\varepsilon_a - \varepsilon_i) + 2(ia|jb) - a_x(ij|ab)
$$

The integrals are interactions between the Löwdin charges of the orbital products, damped with the
chemical hardness of each element. The oscillator strengths use exact dipole integrals.

```rust
use sci_form::scf::{basis::BasisSet, scf_loop::{run_scf, ScfConfig}, types::MolecularSystem};
use sci_form::spectroscopy::{compute_stda_with_basis, ScfInput, StdaConfig};

let system = MolecularSystem::from_angstrom(&elements, &positions, 0, 1);
let basis = BasisSet::sto3g(&elements, &system.positions_bohr);
let scf = ScfInput::from(run_scf(&system, &ScfConfig::default()));
let spectrum = compute_stda_with_basis(
    &scf, &basis, &elements, &system.positions_bohr, &StdaConfig::default(),
);
```

| Function | Integrals | Error against the TDA of PySCF, 8 molecules |
|---|---|---|
| `compute_stda_with_basis` | atomic charges | mean 1.15 eV, maximum 2.35 |
| `compute_stda` | the same, without the elements: hardness of carbon | mean 2.10 eV, maximum 5.81 |
| `compute_stda_with_exchange` | exact, O(N⁵) | 3·10⁻⁶ eV |
| CIS of `compute_hf3c` | exact, every orbital, exact dipoles | 3·10⁻⁶ eV |

**For accurate energies use CIS**, which is the Tamm-Dancoff approximation on a Hartree-Fock
reference without the charge model. It is available everywhere: `n_cis_states` of `compute_hf3c`
in Python and WASM, `hf::cis::compute_cis_with_ao_dipoles` in Rust. sTDA is only worth its error
when the SCF does not provide the two-electron integrals.

These errors are those of the integrals. STO-3G orbitals add their own: absolute energies are several eV
above experiment.

## Overview

<SvgDiagram src="/svg/spectroscopy-overview.svg" alt="One embedded geometry feeding UV-Vis, IR and 1H NMR tracks, each with real sci-form output." />

## sTDA Pipeline

<SvgDiagram src="/svg/uvvis-stda-pipeline.svg" alt="Real sTDA output for benzaldehyde: frontier orbitals, enumerated transitions, oscillator strengths and broadened spectrum." />

## Theory

### Molecular Orbital Transitions

Starting from a converged EHT calculation with $N_\text{occ}$ occupied and $N_\text{virt}$ virtual orbitals, all single-excitation transitions $i \to a$ are enumerated:

$$
\Delta E_{ia} = \varepsilon_a - \varepsilon_i \quad (\text{HOMO-LUMO and all sub-gap excitations})
$$

The energy is converted to wavelength:

$$
\lambda_{ia} = \frac{hc}{\Delta E_{ia}} = \frac{1239.84}{\Delta E_{ia}[\text{eV}]} \; \text{nm}
$$

### Oscillator Strength

The oscillator strength $f_{ia}$ accounts for the transition probability via the electric dipole matrix element:

$$
f_{ia} = \frac{2 m_e \Delta E_{ia}}{3 \hbar^2} |\langle \psi_i | \mathbf{r} | \psi_a \rangle|^2
$$

In the sTDA approximation, the transition dipole moment is evaluated as a sum over orbital coefficients:

$$
|\mu_{ia}|^2 = \left| \sum_{\mu\nu} C_{\mu i} \, C_{\nu a} \, \langle \phi_\mu | \mathbf{r} | \phi_\nu \rangle \right|^2
$$

### Broadened Absorption Spectrum

The molar extinction coefficient $\varepsilon(\lambda)$ is built by summing Gaussian or Lorentzian line shapes centred at each transition:

**Gaussian broadening** (default):

$$
\varepsilon(\lambda) = \sum_{ia} f_{ia} \cdot G(\lambda - \lambda_{ia}, \sigma)
$$

$$
G(x, \sigma) = \frac{1}{\sigma\sqrt{2\pi}} \exp\!\left(-\frac{x^2}{2\sigma^2}\right)
$$

**Lorentzian broadening**:

$$
\varepsilon(\lambda) = \sum_{ia} f_{ia} \cdot L(\lambda - \lambda_{ia}, \gamma)
$$

$$
L(x, \gamma) = \frac{\gamma/\pi}{x^2 + \gamma^2}
$$

### Broadening Functions Compared

<SvgDiagram src="/svg/broadening-functions.svg" alt="Gaussian vs Lorentzian with width 0.3 eV: FWHM, peak heights and tails on a log scale." />

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `sigma` | `f64` | `0.3` (Python) | Broadening width in eV (Gaussian σ or Lorentzian γ) |
| `e_min` | `f64` | `1.0` (Python) | Minimum grid energy in eV |
| `e_max` | `f64` | `8.0` (Python) | Maximum grid energy in eV |
| `n_points` | `usize` | `500` (Python) | Number of grid points in the energy axis |
| `broadening` | `BroadeningType` | `Gaussian` | `BroadeningType::Gaussian` or `BroadeningType::Lorentzian` |

The Rust function has no defaults; callers pass every argument. The Python
defaults are the values above. Excitations are collected up to
`e_max + 2σ`, so an excitation can lie slightly above `e_max` while the
reported grid stops at `e_max`.

## Output Types

### `StdaUvVisSpectrum`

| Field | Type | Description |
|-------|------|-------------|
| `energies_ev` | `Vec<f64>` | Energy grid (eV) |
| `wavelengths_nm` | `Vec<f64>` | Wavelength grid (nm) |
| `absorptivity` | `Vec<f64>` | ε (L mol⁻¹ cm⁻¹), semi-quantitative |
| `excitations` | `Vec<StdaExcitation>` | Top 50 excitations by oscillator strength |
| `sigma` | `f64` | Broadening width (eV) |
| `broadening` | `BroadeningType` | Applied line shape |
| `notes` | `Vec<String>` | Method caveats |

### `StdaExcitation`

| Field | Type | Description |
|-------|------|-------------|
| `energy_ev` | `f64` | Vertical excitation energy (eV) |
| `wavelength_nm` | `f64` | Corresponding wavelength (nm) |
| `oscillator_strength` | `f64` | Dimensionless oscillator strength $f$ |
| `from_mo` | `usize` | Occupied MO index |
| `to_mo` | `usize` | Virtual MO index |
| `transition_dipole` | `f64` | Transition dipole magnitude (Debye) |

## Validation and measured example

`compute_stda_uvvis` rejects `sigma <= 0`, non-finite `e_min`/`e_max`,
`e_max <= e_min`, `n_points < 2`, invalid broadening names and invalid
geometry. The Python binding raises `ValueError`; WASM returns `{error}`.

Water has no EHT excitation inside the default 1–8 eV window, so `excitations` is
empty there. With `e_max=20` (`σ=0.3`, 500 points, Gaussian):

```text
500 grid points, 3 excitations
max absorptivity = 11357.613944813142 L mol⁻¹ cm⁻¹
lowest bright excitation: 15.2134 eV / 81.50 nm, f=0.165567
Lorentzian broadening changes the absorptivity curve
```

## API

### Rust

```rust
use sci_form::{embed, compute_stda_uvvis};
use sci_form::reactivity::BroadeningType;

let conf = embed("c1ccc(cc1)C=O", 42);
let pos: Vec<[f64;3]> = conf.coords.chunks(3).map(|c| [c[0],c[1],c[2]]).collect();

let spectrum = compute_stda_uvvis(
    &conf.elements,
    &pos,
    0.3,             // sigma in eV
    1.0,             // e_min eV
    8.0,             // e_max eV
    500,             // n_points
    BroadeningType::Gaussian,
).unwrap();

println!("HOMO-LUMO gap: {:.2} eV", spectrum.gap);
println!("Strongest transition: {:.1} nm, f={:.4}",
    spectrum.excitations.iter()
        .max_by(|a,b| a.oscillator_strength.partial_cmp(&b.oscillator_strength).unwrap())
        .map(|e| e.wavelength_nm).unwrap_or(0.0),
    spectrum.excitations.iter()
        .map(|e| e.oscillator_strength).fold(0.0_f64, f64::max),
);
```

### Python

```python
from sci_form import stda_uvvis, embed

conf = embed("c1ccc(cc1)C=O", seed=42)
spec = stda_uvvis(conf.elements, conf.coords, sigma=0.3, e_min=1.0, e_max=8.0)
print(f"Gap: {spec.gap:.2f} eV, {spec.n_transitions} transitions")
print(f"λ_max ≈ {spec.wavelengths_nm[spec.intensities.index(max(spec.intensities))]:.1f} nm")
```

### TypeScript/WASM

```typescript
import init, { embed, compute_stda_uvvis } from 'sci-form-wasm';
await init();

const r = JSON.parse(embed('c1ccc(cc1)C=O', 42));
const elements = JSON.stringify(r.elements);
const coords   = JSON.stringify(r.coords);

const spec = JSON.parse(compute_stda_uvvis(elements, coords, 0.3, 1.0, 8.0, 500, 'gaussian'));
console.log(`Gap: ${spec.gap.toFixed(2)} eV`);
const maxIdx = spec.intensities.indexOf(Math.max(...spec.intensities));
console.log(`λ_max ≈ ${spec.wavelengths_nm[maxIdx].toFixed(1)} nm`);
```

## Limitations

- Excitation energies from EHT are systematically blue-shifted compared to TDDFT or experimental values; use for **trends and fingerprinting**, not absolute accuracy.
- Transition dipole moments are computed in the minimal STO basis; heavy elements may have reduced accuracy.
- No solvent effects are included.
- Every metal through Z = 103 has an EHT valence basis. The d-block already in the parameter table keeps its literature VSIP and ζ. The rest (alkali, alkaline earth, Al–Bi outside that table, lanthanides, actinides) use H_ii = −IP and ζ = sqrt(IP / 13.6 eV). f electrons stay in the core. Open-shell singlets are counted with the SOMO occupied. The result is still an EHT screening spectrum, not TD-DFT. Fluorescence on these singlets is documented in [fluorescence.md](fluorescence.md).
