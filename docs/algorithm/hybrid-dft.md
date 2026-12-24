# Hybrid DFT: PBE0 exact exchange

The v2.x electronic-structure prototype adds **PBE0** to the gated KS-DFT
engine. PBE0 is PBE exchange-correlation plus 25 % exact Hartree–Fock exchange.
The exact-exchange path is currently restricted to closed-shell systems.

> **Status.** Implemented behind `alpha-dft-hybrid` and exposed on the Rust,
> Python, WASM and CLI surfaces. Total energies agree with PySCF to
> 4.1 × 10⁻⁵ Ha on seven closed-shell molecules. Range-separated hybrids and
> unrestricted exact exchange are still pending. See the
> [v2.x roadmap](/v2-roadmap).
>
> **Feature.** `alpha-dft-hybrid` (included in `alpha-v2`).

<SvgDiagram src="/svg/hybrid-dft-flow.svg" alt="PBE0: PBE plus 25 % exact exchange (closed shell)" />

## Theory

The hybrid exchange-correlation energy is

$$
E_{xc} = aE_x^{\mathrm{HF}} + (1-a)E_x^{\mathrm{PBE}} + E_c^{\mathrm{PBE}},
\qquad a = 0.25,
$$

with

$$
E_x^{\mathrm{HF}} = -\frac{1}{4}
\sum_{\mu\nu\lambda\sigma}
P_{\mu\nu}P_{\lambda\sigma}(\mu\lambda|\nu\sigma).
$$

The corresponding Fock matrix is

$$
F = H_{\mathrm{core}} + J + V_{xc} - \frac{a}{2}K,
$$

where

$$
K_{\mu\nu} =
\sum_{\lambda\sigma}P_{\lambda\sigma}(\mu\lambda|\nu\sigma).
$$

The implementation reuses the existing DFT ERI tensor and adds the exchange
matrix once per SCF iteration. The semilocal PBE exchange is scaled by
$1-a$ on the grid, so exact and semilocal exchange are never double-counted.

## API

```rust
use sci_form::dft::ks_fock::{solve_ks_dft, DftConfig, DftMethod};

let config = DftConfig {
    method: DftMethod::Pbe0,
    ..DftConfig::default()
};
let result = solve_ks_dft(&elements, &positions, &config)?;
println!("E = {} Hartree", result.total_energy);
```

PBE0 is available through `DftMethod::Pbe0`; `pbe0`, `pbe-0` and `hybrid` are
accepted aliases. The variant and its aliases exist only with the
`alpha-dft-hybrid` feature, which also enables `alpha-dft`.

The standalone Rust/Python/WASM/CLI entry points use
`DftConfig::default()`, i.e. the **Minimal/STO-3G** Kohn–Sham basis. The
pKa workflow in [redox and pKa](/algorithm/redox-pka) is a separate path that
explicitly selects the split-valence 3-21G basis.

For water at
`[0,0,0, 0.9572,0,0, -0.239987,0.927297,0]` with `max_iterations=50`:

```text
total_energy = -75.24554704189438 Ha
gap          = 14.491445021611185 eV
n_basis      = 7
n_electrons  = 10
scf_iterations = 8
converged    = true
```

The SCF result is only returned when it converged. A smaller iteration cap is
an error (`NotConvergedError` in Python, `{error}` in WASM, exit code 1 in the
CLI), and `max_iterations` must be an integer ≥ 1.

## Scope

| Capability | Status |
|---|---|
| Restricted closed-shell PBE0 | implemented |
| Unrestricted/open-shell PBE0 | returns `Unsupported` |
| Range-separated hybrids | not implemented |
| B3LYP | not implemented |
| Analytical hybrid gradient | not implemented |

The current gradient path is for the pure DFT functional; PBE0 gradients are a
follow-up.

## Validation

| Gate | Observable | Result |
|---|---|---|
| Water PBE0 SCF | Convergence | passes |
| Water PBE0 energy | Finite and negative | passes |
| Electron count | 10 electrons | passes |
| Unrestricted PBE0 | Explicit error | guarded |
| PySCF parity (F101) | Total energy, 7 closed-shell H/C/N/O/F molecules, `GridQuality::VeryFine` | PBE 5.2 × 10⁻⁵ Ha, PBE0 4.1 × 10⁻⁵ Ha (limit 10⁻³) |

The comparison uses the minimal basis; larger basis sets are not covered. See
[scientific validation](/validation/scientific-validation).

## Bindings

| Surface | Entry point |
|---|---|
| CLI | `sci-form pbe0 <elements> <coords> [--max-iterations N]` |
| WASM | `compute_pbe0_energy(elements, coords, max_iterations)`, or `alpha_compute_dft(elements, coords, "pbe0")` |
| Python | `compute_pbe0_energy(elements, coords, max_iterations=100)` |

All three are built only with `alpha-dft-hybrid` (or `alpha-v2`).
## Limitations

- The exact-exchange matrix is built with the existing `O(N^4)` ERI loop; no RI
  or Cholesky exchange yet.
- Restricted closed-shell only.
- PBE0 uses the existing PBE evaluator with the exchange scaled by 0.75; no B3LYP.
- No range separation, no exact-exchange gradient and no response properties.
- Native builds and bindings need the `alpha-dft-hybrid` feature.
- The PySCF comparison covers seven small molecules in a minimal basis.

## Next steps

1. Add an unrestricted exact-exchange path.
2. Add RI/Cholesky exact exchange for larger systems.
3. Add range-separated hybrids.
4. Add the analytical PBE0 gradient.
5. Add a 20-molecule reaction-energy benchmark.
