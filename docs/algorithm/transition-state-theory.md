# Transition-state theory (HTST)

`htst-rate` evaluates a harmonic transition-state-theory rate from an
activation free energy and a reaction free energy.

```mermaid
flowchart LR
    A[Delta G‡, Delta G_rxn, T] --> B[Eyring forward rate]
    A --> C[Equilibrium constant]
    C --> D[Reverse rate = forward / K]
    B --> E[Rate pair]
    D --> E
```

<SvgDiagram src="/svg/transition-state-theory-flow.svg" alt="Harmonic transition-state theory rate" />

## Equations

The forward rate uses the Eyring form with a transmission coefficient of one:

$$
k_f = \frac{k_B T}{h} \exp\!\left(-\frac{\Delta G^\ddagger}{RT}\right),
$$

where $\Delta G^\ddagger$ is the activation free energy in eV, $T$ is the
temperature in K, and $k_B/h$ is evaluated with CODATA constants. The
equilibrium constant follows from the reaction free energy:

$$
K = \exp\!\left(-\frac{\Delta G_\mathrm{rxn}}{RT}\right),
\qquad
k_r = \frac{k_f}{K}.
$$

For the catalogue input ($\Delta G^\ddagger = 0.5$ eV,
$\Delta G_\mathrm{rxn} = 0.1$ eV, $T = 298.15$ K):

```json
{
  "step_id": "cli",
  "forward_rate_s_inv": 21953.948275021547,
  "reverse_rate_s_inv": 1076124.5091206536,
  "equilibrium_constant": 0.020400936963103865,
  "temperature_k": 298.15
}
```

## Input rules

- `activation_free_energy` must be finite and **non-negative**.
- `reaction_free_energy` must be finite; it can be negative (exergonic) or
  positive (endergonic).
- `temperature` must be finite and **positive**.
- An explicit `prefactor_s_inv` (Python) must be finite and **> 0**; when
  omitted the Eyring prefactor `k_B T / h` is used.
- The thermodynamic-state pressure must be finite and positive. The CLI fixes
  it at 1 bar; it does not enter the Eyring expression.

## GSM + MBH -> HTST adapter

`analyze_gsm_mbh_htst_step` chains a GSM transition-state search, MBH
frequencies at the found TS and the HTST rate evaluation. Both endpoints must
be finite, distinct, flat `3N` arrays with exactly the molecule's atom count;
temperature and pressure must be finite and positive. Invalid input raises
`ValueError` in Python and returns `{"error": "..."}` in WASM.

`compute_thermal_prop_chart` reuses the same HTST sweep and plots `ln(k)` and
`ln(K_eq)`. If the reaction free energy makes `K_eq` underflow to zero (or
overflow to infinity), `ln(K)` is not finite and the chart is rejected with
`ValueError`/`{"error": "..."}` instead of emitting an infinite series.

Measured ethane torsion (`CC`, UFF, endpoints from seeds 1/2, 298.15 K):
barrier 2.3296949072539617 kcal/mol, reverse 2.5448965043172294 kcal/mol, TS
energy 4.077237307738234 kcal/mol, imaginary mode −123.05798463964997 cm⁻¹,
11 nodes, 3600 energy evaluations, `k_f = 7.231890603820995e10 s⁻¹`.

## Validation and limits

- **F87a**: Eyring rates and the equilibrium constant match a CODATA closed
  form to 1.9e-16 (rates) and 8e-16 (equilibrium).
- **F87b**: microkinetic traces match `scipy.solve_ivp`.
- **F87c**: the steady state of `A ⇌ B` honours the equilibrium constant.
- Harmonic TST with unit transmission coefficient: no tunnelling, no
  variational TST, no recrossing correction, no pressure-dependent
  activation volume, and no solvation contribution unless it is already
  folded into the supplied free energies.
- The command does not compute $\Delta G^\ddagger$ or $\Delta G_\mathrm{rxn}$;
  they are inputs from another method (GSM/MBH, electronic structure, etc.).

## Surfaces

| Surface | Entry point |
|---|---|
| CLI | `sci-form htst-rate --activation-free-energy <eV> --reaction-free-energy <eV> [-t K]` |
| Rust | `kinetics::evaluate_htst_rate`, `evaluate_htst_temperature_sweep` |
| Python | `alpha.htst_rate`, `alpha.htst_temperature_sweep` |
