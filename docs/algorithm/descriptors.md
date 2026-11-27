# Charges, TPSA and fingerprints

This page covers the fast 2D descriptors that share only the molecular graph:
Gasteiger–Marsili charges, topological polar surface area (TPSA) and ECFP
fingerprints with Tanimoto similarity.

## Gasteiger–Marsili charges

Each atom starts with its formal charge and an electronegativity polynomial
`χ(q) = a + b q + c q²`. Every iteration transfers charge along each bond
towards the more electronegative atom, damped by a factor that halves each
step. The loop stops when the largest transfer falls below the convergence
threshold (default `1e-10`) or after the iteration cap (default 100).

```mermaid
flowchart LR
    A[Molecular graph] --> B[Formal charges]
    B --> C[Electronegativity polynomials]
    C --> D[Bond charge transfer]
    D --> E[Apply damping]
    E --> F{max transfer < tol?}
    F -- no --> C
    F -- yes --> G[Converged charges]
```

For ethanol the result sums to zero, the oxygen carries about −0.397 e and the
hydroxyl hydrogen about +0.210 e. `charges` uses the converging default;
`charges-configured --max-iter N` exposes the cap for experiments.

## TPSA

TPSA sums tabulated polar-fragment contributions (Ertl et al.) over N and O
atoms and their attached hydrogens. It is reported in Å² and needs no 3D
coordinates.

| Molecule | TPSA (Å²) |
|---|---|
| Ethanol | 20.23 |
| Benzene | 0.00 |
| Acetic acid | 37.30 |

## ECFP and Tanimoto

The Extended-Connectivity Fingerprint hashes Morgan-style atom environments:

```mermaid
flowchart LR
    A[Molecular graph] --> B[Initial atom invariants]
    B --> C[Neighbourhood refinement]
    C --> D[Hash each environment]
    D --> E[Set bits modulo n_bits]
    E --> F[ECFP fingerprint]
    F --> G[Tanimoto: |A∩B| / |A∪B|]
```

Radius 2 is ECFP4 and radius 3 is ECFP6. Hashes are deterministic and the
output keeps the raw feature hashes alongside the on-bit indices. Tanimoto is
dimensionless in `[0, 1]`: identical fingerprints give 1, disjoint fingerprints
give 0, and the metric is symmetric.

## Surfaces

| Capability | CLI | Rust / Python |
|---|---|---|
| Charges | `sci-form charges "<SMILES>"` | `compute_charges` |
| Configured charges | `sci-form charges-configured "<SMILES>" --max-iter N` | `compute_charges_configured` |
| TPSA | `sci-form tpsa "<SMILES>"` | `compute_tpsa` |
| ECFP | `sci-form ecfp "<SMILES>" -r 2 -n 2048` | `compute_ecfp` |
| ECFP batch | `sci-form ecfp-batch '["CCO","c1ccccc1"]'` | `compute_ecfp_batch` |
| Tanimoto | `sci-form tanimoto "CCO" "CCN"` | `compute_tanimoto` |

## Validation

- Gasteiger charges sum to zero and match the RDKit fixture (F21).
- TPSA reproduces the Ertl fragment values above.
- ECFP is deterministic for a fixed radius and bit width; Tanimoto is 1 for
  identical molecules and 0 for disjoint fingerprints.
- `compute_ecfp_batch` preserves input order and matches the single-molecule
  fingerprints. `n_bits` must be at least 64; an empty SMILES list returns an
  empty list. An invalid SMILES rejects the whole batch.
- RMSD/Kabsch alignment is documented separately in
  [molecular alignment](./molecular-alignment).
