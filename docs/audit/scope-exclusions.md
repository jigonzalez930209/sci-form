# Scope exclusions

Some alpha surfaces are intentionally **outside the quantitative validation
scope**. They remain tested for self-consistency, input validation and finite
outputs, but the project does not claim agreement with an external reference
implementation. This file records those exclusions explicitly so a green test
suite is not over-read.

| ID | Surface | Status | Rationale | What is validated |
|---|---|---|---|---|
| EXC-001 | `compute_reaction_dynamics_3d` and `compute_approach_dynamics` (Rust, `alpha-reaction-dynamics`) | **EXCLUDED from quantitative reaction-path validation** | The CI-NEB uses the *reactant* topology for every image, starts from embedded rather than experimentally minimised endpoints, and has no ASE NEB parity gate. It is an alpha geometric exploration, not a quantitative barrier source. | Config/geometry validation, finite frames and energies, CI-NEB convergence fields (`neb_converged`, `neb_iterations`, `neb_max_force_kcal_mol_per_a`), post-relaxation energy guard, 37 `alpha_reaction_dynamics_3d` tests and 4 robustness tests. |

## Boundary

- Do not report `activation_energy_kcal_mol` or `reaction_energy_kcal_mol` from
  the 3D path as quantitative results; inspect `neb_converged` and the frame
  energies, and use a dedicated NEB/DFT workflow for production barriers.
- The 3D path is Rust-only. Python/WASM expose the 1D `compute_reaction_dynamics`
  path, whose scope is documented in [molecular dynamics](/algorithm/molecular-dynamics#1d-reaction-dynamics-wasm).
- Promoting this surface requires an ASE NEB (or equivalent) parity gate with
  endpoint minimisation and a topology that is valid on both sides of the
  reaction. That work is not claimed here.

The exclusion is referenced by LIB-180 and by
[alpha](/experimental/alpha#reaction-dynamics-alpha-reaction-dynamics-gated).
