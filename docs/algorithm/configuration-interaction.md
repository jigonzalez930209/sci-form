# Configuration interaction (CISD)

`sci-form cisd` computes excited states with configuration interaction singles
and doubles (CISD) on top of an internal STO-3G restricted Hartree–Fock
reference.

<SvgDiagram src="/svg/configuration-interaction-flow.svg" alt="CISD excited states on a closed-shell RHF/STO-3G reference" />

## Pipeline

1. Validate the geometry and the element set.
2. Run RHF in the STO-3G basis. A non-converged reference is an error.
3. Transform the AO two-electron integrals to the MO basis.
4. Build the determinant space: the reference, all singly excited
   determinants, and the doubles required by the selected spin coupling.
5. Build the CI matrix with the Slater rules and diagonalise it.
6. Report the lowest eigenvalue as the CI ground state and the following
   eigenvalues as excited states.

The reference must be closed-shell: the electron count has to be even. Systems
with an odd electron count must use [`uhf`/`rohf`](/algorithm/open-shell-hf)
instead.

## Energies

The ground-state correlation energy is

$$
E_{\mathrm{corr}} = E_{\mathrm{CI,0}} - E_{\mathrm{RHF}},
$$

in Hartree. Each excited state is reported **relative to the CI ground state**,
not relative to the RHF reference:

$$
\Delta E_k = E_{\mathrm{CI},k} - E_{\mathrm{CI,0}}.
$$

`wavelength_nm` is `1239.84193 / energy_ev`, and `dominant_transition` lists
pairs of **zero-based spatial orbital indices** `[occupied, virtual]` taken from
the determinant with the largest coefficient in that eigenvector.

## Full and perturbative paths

| Condition | Path | `approximation` |
|---|---|---|
| Determinants ≤ 200 000 and basis ≤ 64 | Exact determinant CISD | `full` |
| Larger space | CIS excitations + MP2 correlation energy | `perturbative` |

The perturbative path keeps the CIS excitation energies and uses the MP2
correlation energy for the ground state, so `correlation_energy` and the
excitation energies come from different approximations. This is reported
explicitly through the `approximation` field.

The Hamiltonian is never stored: its product with a vector is a few products of
matrices of MO integrals and CI coefficients (direct CI). Spaces of up to 300
determinants are diagonalised completely. Larger ones use a block Davidson
iteration that finds only the requested states. It starts from the exact states
of the 300 determinants of lowest energy, converges the residuals to 1e-7,
which leaves errors near 1e-14 Ha in the energies, and falls back to the
complete diagonalisation if it does not converge.

Above 5000 determinants there is no complete diagonalisation. The perturbative
path is then used if the iteration does not converge, if more than 5 % of the
states are requested, or if determinants × (states + 5) exceeds 5 million: 20
states of benzene, 130 of acetone.

| Molecule | Determinants | Time, five states, one thread | Correlation energy − PySCF |
|---|---|---|---|
| Ethanol | 15 393 | 2.0 s | 3.0e-8 Ha |
| Acetone | 36 721 | 5.8 s | 3.2e-8 Ha |
| Benzene | 143 956 | 13 s on 28 threads, 0.65 GB | 4.0e-8 Ha |

## Oscillator strengths

`compute_cisd_from_geometry` (and the `cisd` command) report oscillator
strengths from the CI transition dipole,

$$
f = \tfrac{2}{3}\,\Delta E\,|\langle 0|\hat\mu|n\rangle|^2,
$$

with the AO dipole integrals of the STO-3G basis (Bohr, origin at zero).
`compute_cisd` without dipole integrals reports zero. Roots without bright
character (for example the lowest, triplet-like root of water, or
symmetry-forbidden transitions) have `f` of order 1e-27. Water at the geometry
below gives a bright root at 0.4791 Ha with f = 0.0034, against 0.4846 Ha and
0.0035 from PySCF TDA/STO-3G (singles only, so a small difference is expected).

## Example

```bash
$ WATER='[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'
$ sci-form cisd "[8,1,1]" "$WATER" --n-states 2
{
  "excitations": [
    {
      "energy": 0.4191404324575245,
      "energy_ev": 11.405392104191437,
      "wavelength_nm": 108.70664670479528,
      "oscillator_strength": 1.9991114563340457e-27,
      "dominant_transition": [[4, 5]],
      "character": "singles",
      "singles_weight": 0.9643154491140016
    },
    {
      "energy": 0.4790943143547537,
      "energy_ev": 13.03682032789443,
      "wavelength_nm": 95.10309253454643,
      "oscillator_strength": 0.003367576495392154,
      "dominant_transition": [[4, 5]],
      "character": "singles",
      "singles_weight": 0.9493813005233537
    }
  ],
  "correlation_energy": -0.04885002271124961,
  "n_csfs": 141,
  "approximation": "full"
}
```

## Input validation

- `--n-states` must be a positive integer. Python rejects zero and negative
  values with `ValueError`; WASM rejects zero, negative, fractional, `NaN` and
  infinite values with `{"error": ...}`. Values larger than the CI space report
  only the states that exist.
- every element must have an STO-3G contraction in the HF backend
  (H, C, N, O, F, P, S, Cl).
- the electron count must be even (closed-shell reference).
- coordinates must contain three finite values per atom and the molecule must
  be non-empty.
- a non-converged RHF reference is rejected instead of being used silently.

## Validation

- F41 compares the ground-state CISD correlation energy against PySCF
  `ci.cisd.CISD` for the fixture set in
  `tests/fixtures/validation/pyscf_tda.json`; the tolerance is
  `1e-6 Ha` and the gate passes.
- Water/STO-3G: `E_corr = -0.0488500227 Ha` versus PySCF
  `-0.0488500312 Ha` (difference `8.4e-9 Ha`).

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form cisd "<elements>" "<coords>" --n-states N` |
| Rust (geometry) | `sci_form::hf::compute_cisd_from_geometry` |
| Rust (low level) | `sci_form::hf::cisd::compute_cisd` |
| Python | `sci_form.compute_cisd(elements, coords, n_states)` |
| WASM | `compute_cisd(elements_json, coords_flat_json, n_states)` |

The Python binding exposes the reference metadata as well
(`scf_energy`, `scf_converged`, `n_basis`, `n_occupied`). The CLI and WASM
payloads contain the CISD result (`excitations`, `correlation_energy`,
`n_csfs`, `approximation`).
