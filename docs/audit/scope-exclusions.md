# Scope exclusions

Some alpha surfaces are intentionally **outside the quantitative validation
scope**. They remain tested for self-consistency, input validation and finite
outputs, but the project does not claim agreement with an external reference
implementation. This file records those exclusions explicitly so a green test
suite is not over-read.

| ID | Surface | Status | Rationale | What is validated |
|---|---|---|---|---|
| EXC-001 | `compute_approach_dynamics` and the approach/departure frames of `compute_reaction_dynamics_3d` (Rust, `alpha-reaction-dynamics`) | **EXCLUDED from external barrier parity** | These frames are geometric scans between `far_distance` and `reactive_distance`; they do not define a transition state or a reaction barrier, so there is no ASE NEB observable to compare. | Frame count and order (far → contact for approach), finite `3N` coordinates and energies, non-overlapping final separation, monotonic separation, `reaction_energy_kcal_mol = 0` for approach-only scans, `neb_* = None`, and input/config rejection via `approach_dynamics_contract`. |
| EXC-002 | Connectivity-changing reactions in `compute_reaction_dynamics_3d` (Rust, `alpha-reaction-dynamics`) | **EXCLUDED from quantitative barrier validation** | Every CI-NEB image is evaluated with the **reactant** topology. Same-topology conformational paths are parity-validated (see below), but a path that forms or breaks bonds is not represented by one force-field topology. | Config/geometry validation, finite frames and energies, CI-NEB convergence fields, post-relaxation energy guard, and the self-consistency `CC -> CC`, `CCN -> NCC` and SN2 cases. |

## Validated reaction segment

`compute_reaction_dynamics_3d` is no longer excluded for same-topology
conformational paths with minimised endpoints. The regression
`reaction_dynamics_3d_matches_ase_butane_reference` compares the Rust CI-NEB
against ASE 3.30 (`improvedtangent` + FIRE) on the shared UFF energy and
analytic gradient:

| Quantity | Rust | ASE | Difference |
|---|---|---|---|
| Butane torsion barrier (kcal/mol) | 3.231756647224 | 3.248789188474 | 0.017032541250 |
| Start endpoint max force (kcal/mol/Å) | — | 0.002907909176 | — |
| End endpoint max force (kcal/mol/Å) | — | 0.005253184483 | — |

The gate is `0.05 kcal/mol`. The fixture and generator are
`tests/fixtures/reaction_dynamics_3d/butane_torsion_ase.json` and
`scripts/validation/ase_neb_reference.py`. Endpoint relaxation is covered
separately by `reaction_dynamics_3d_endpoint_relaxation_reaches_ase_minimum`.

## Boundary

- Do not report `activation_energy_kcal_mol` or `reaction_energy_kcal_mol`
  from an **approach-only** scan as a reaction barrier or reaction energy.
  For a full same-topology path with `neb_converged=true`, the NEB barrier is
  covered by the ASE gate above.
- Do not use a **connectivity-changing** 3D path as a quantitative barrier:
  the band still uses the reactant topology on both sides.
- The 3D path is Rust-only. Python/WASM expose the 1D `compute_reaction_dynamics`
  path, whose scope is documented in [molecular dynamics](/algorithm/molecular-dynamics#1d-reaction-dynamics-wasm).
- Promoting EXC-002 requires a mixed-topology energy surface (bond-order or
  reactive force field) evaluated on both endpoints and every image.

The exclusions are referenced by LIB-180 and LIB-182 and by
[alpha](/experimental/alpha#reaction-dynamics-alpha-reaction-dynamics-gated).
