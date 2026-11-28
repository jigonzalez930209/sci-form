# HF-3c Quantum Engine

The Hartree-Fock-3c (HF-3c) method is an extended semi-empirical minimal-basis quantum chemistry approach designed for extremely fast geometric evaluation and rapid electronic property predictions. Leveraging the MINIX (STO-3G) basis set, it runs natively in Rust via `sci-form`.
The backend supports H, C, N, O, F, P, S and Cl; other elements are rejected
with a validation error because no STO-3G contraction is defined for them. It is
a **closed-shell RHF** backend: an odd total electron count is rejected with a
pointer to `compute_rohf`/`compute_uhf` instead of silently dropping the unpaired
electron. `HfConfig::validate` requires `max_scf_iter >= 1`; `n_cis_states = 0`
skips CIS. A non-finite SCF or CIS output is a numerical error, never a returned
`NaN`/`null`. Python raises `ValueError` for invalid input and `RuntimeError` for
a non-finite engine result; WASM returns `{"error": ...}`.

## Architecture & Algorithm

`sci-form` fully controls its quantum computations without external C++ or Fortran dependencies, implementing every fundamental component of the Hartree-Fock theory cycle from scratch.

<SvgDiagram src="/svg/hf3c-architecture.svg" alt="HF-3c for water from compute_hf3c: integrals, 9-iteration SCF, D3/gCP/SRB corrections and the −74.79141 Ha total." />

### 1. Minimal Basis Integral Engine
The HF-3c pipeline mandates computing exact analytical overlap, kinetic, nuclear attraction, and multi-center electron repulsion integrals (ERIs).
- **Evaluating Integrals**: Uses the renowned Obara-Saika recurrence formulas recursively mapped up to Angular Momentum $L = 1$ (supporting $s$, $p$ orbital shells).
- **ERI Symmetric Exploitation**: For $O(N^4)$ interactions, a full loop directly populates an 8-fold index symmetry filter natively, preserving unyielding stability for cross-shell terms.

### 2. Self-Consistent Field (SCF) Cycle
A classic Roothaan-Hall Self-Consistent Field (SCF) solver is driven to convergence:
- **Matrix Operations**: Solves the generalized eigenvalue problem $F' C = S' C E$ via Löwdin orthogonalization.
- **Convergence Acceleration**: Employs Direct Inversion of the Iterative Subspace (DIIS) to heavily penalize slow iterative convergence via extrapolation.
- **Electronic Energy**: Given by the evaluation $E_{elec} = \frac{1}{2} \text{Tr}(P(H + F))$.

### 3. Empirical Corrections
Because a minimal STO-3G basis inevitably carries systemic constraints, exactly three fundamental empirical corrections are dynamically injected linearly on top of the base HF evaluation to restore full density-functional accuracy:
- **Grimme D3-BJ**: Standard dispersion limits van der Waals forces.
- **gCP Correction**: Geometric Counterpoise rectifies extreme basis set superposition errors (BSSE).
- **SRB Correction**: A Short-Range Basis term enforces tight electronegativity bindings across non-metals.

## Usage & Parallelization

HF-3c scales horizontally over conformer pools by dispatching entire SCF evaluations completely lock-free via the Rayon threading backbone.

### Rust API
```rust
use sci_form::hf::api::{solve_hf3c_batch, HfConfig};

let config = HfConfig {
    max_scf_iter: 300,
    corrections: true, // D3 + gCP + SRB
    ..Default::default()
};
config.validate()?;

let results = solve_hf3c_batch(&[(&elements, &positions)], &config);
```

### Python and WASM
```python
hf = sci_form.compute_hf3c(elements, coords, max_scf_iter=300, n_cis_states=5)
print(hf.energy, hf.cis.excitations if hf.cis else None)
```

```typescript
const hf = JSON.parse(
  compute_hf3c_custom(JSON.stringify(elements), JSON.stringify(coords), 300, 0, true),
);
```

Water at the `embed("O", 42)` geometry converges in **10 SCF iterations**:
`E_HF = −74.96293224449488 Ha`, D3 `−0.0026317759655851217`, gCP
`+0.001826132468671334`, SRB `+0.17233190248316532`, total
`−74.79140598550863 Ha`.

### Python API
```python
import sci_form

res = sci_form.compare_methods(
    smiles="CC",
    elements=[6, 6, 1, 1, 1, 1, 1, 1],
    coords=[...],
)

print(res.plan.geometry.recommended) # EHT or Embed
# Evaluates and benchmarks immediately without manual intervention
```

## Validation
The HF/STO-3G layer shares the PySCF gate (F36–F39): total energy 1.2e-8 Ha,
ERI 2.1e-11, and AO→MO 1.8e-14. The D3(BJ) component matches dftd4 to
6.8e-9 Ha. There is **no independent full-HF-3c energy oracle** in the current
campaign: the gCP and SRB corrections and the complete HF-3c energy are covered
by unit and integration tests, not by an external parity gate. The measured
state and the limitation are recorded in
[Scientific validation](/validation/scientific-validation).
